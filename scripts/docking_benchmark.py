"""A small, deterministic public redocking benchmark for BioAgent.

The benchmark deliberately uses holo crystal receptors and their annotated
ligands.  It measures pose reproduction, rather than affinity prediction or
cross-docking.  The structures are fetched from RCSB on the compute host so a
job record contains the exact public source and checksum used for the run.
"""

from __future__ import annotations

import base64
import csv
from dataclasses import dataclass
from hashlib import sha256
from importlib.metadata import version
from io import BytesIO
from math import dist, fsum, isfinite, sqrt
from pathlib import Path
import socket
import subprocess
import sys
from urllib.parse import urlencode
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import BLUE, INK, ORANGE, REPORT_STYLE, save_figure
    from .public_source import download, write_record
else:
    from figure_export import BLUE, INK, ORANGE, REPORT_STYLE, save_figure
    from public_source import download, write_record


WORKFLOW_ID = "protein-ligand-docking-benchmark"
TITLE = "Public protein–ligand redocking benchmark"
DEFAULT_REQUEST = "Run the public four-structure protein–ligand redocking benchmark"
ARCHIVE = "docking-benchmark.zip"
OUTPUTS = ("report.html", "plot.png", ARCHIVE, "run.json")
METHOD = "Rigid-receptor redocking with AutoDock Vina against four public RCSB holo complexes."
LIMITS = ("This is a pose-reproduction pilot on the listed holo structures. It does not estimate "
          "experimental affinity, rank unseen ligands, or validate cross-docking.")
RMSD_THRESHOLD = 2.0
BOX_WIDTH = 20.0
# The public pilot keeps nine poses but uses a fixed moderate search budget so
# four structures finish within a normal interactive job window. This setting
# is recorded in run.json and is separate from the single-case 2XHT workflow.
EXHAUSTIVENESS = 4
POSE_LIMIT = 9
SEED = 20261222
MAX_PDB_BYTES = 8 * 1024 * 1024
MAX_SDF_BYTES = 512 * 1024
CONTACT_CUTOFF = 4.0


@dataclass(frozen=True)
class BenchmarkCase:
    case_id: str
    pdb: str
    ligand: str
    chain: str
    auth_seq_id: int
    label: str


CASES = (
    BenchmarkCase("2XHT_C0Y", "2XHT", "C0Y", "A", 1224, "Human Hsp90α"),
    BenchmarkCase("1IEP_STI", "1IEP", "STI", "A", 201, "c-Abl kinase"),
    BenchmarkCase("1HSG_MK1", "1HSG", "MK1", "B", 902, "HIV-1 protease"),
    BenchmarkCase("1M17_AQ4", "1M17", "AQ4", "A", 999, "EGFR kinase"),
)


class DockingBenchmarkError(ValueError):
    """A public benchmark structure or docking result failed validation."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "RCSB / Meeko / AutoDock Vina / RDKit",
             "input_modes": ["demo"], "outputs": list(OUTPUTS), "description": METHOD}]


def prepare_plan(request, *, custom=False):
    if custom:
        raise DockingBenchmarkError("该基准固定使用四个公开 RCSB 共晶结构，不接受上传文件。")
    return {"id": WORKFLOW_ID, "title": TITLE,
            "engine": "RCSB / Meeko / AutoDock Vina / RDKit", "request": request,
            "input_mode": "demo", "outputs": list(OUTPUTS), "method": METHOD,
            "limitations": LIMITS, "input_summary": "4 public holo complexes · top-1 and best-of-9 RMSD",
            "compute": "计算主机 CPU"}


def require_analysis_dependencies():
    try:
        import meeko  # noqa: F401
        import rdkit  # noqa: F401
        import vina  # noqa: F401
        from matplotlib.backends.backend_agg import FigureCanvasAgg  # noqa: F401
    except (ImportError, OSError) as error:
        raise DockingBenchmarkError('计算主机须安装 ".[hsp90]"，或启动 Hsp90 Docker Compose 工具包。') from error


def _pdb_url(case):
    return f"https://files.rcsb.org/download/{case.pdb}.pdb"


def _crystal_url(case):
    query = urlencode({"auth_asym_id": case.chain, "auth_seq_id": case.auth_seq_id,
                       "auth_comp_id": case.ligand, "encoding": "sdf"})
    return f"https://models.rcsb.org/v1/{case.pdb.lower()}/ligand?{query}"


def _ideal_url(case):
    return f"https://files.rcsb.org/ligands/download/{case.ligand}_ideal.sdf"


def _write_bytes(path, data):
    path.write_bytes(data)
    return {"sha256": sha256(data).hexdigest(), "bytes": len(data)}


def _read_sdf(raw, label):
    from rdkit import Chem

    supplier = Chem.ForwardSDMolSupplier(BytesIO(raw), removeHs=True, strictParsing=True)
    molecules = [mol for mol in supplier if mol is not None]
    if len(molecules) != 1:
        raise DockingBenchmarkError(f"{label} 应包含且只包含一个有效小分子。")
    molecule = molecules[0]
    if molecule.GetNumConformers() != 1 or not molecule.GetConformer().Is3D():
        raise DockingBenchmarkError(f"{label} 没有可用的三维构象。")
    points = molecule.GetConformer().GetPositions()
    if not all(isfinite(float(value)) and abs(float(value)) <= 9000 for point in points for value in point):
        raise DockingBenchmarkError(f"{label} 含有无效坐标。")
    return molecule


def _chemical_key(molecule):
    from rdkit import Chem

    return Chem.MolToSmiles(Chem.RemoveHs(molecule), isomericSmiles=False)


def _atom_element(line):
    element = line[76:78].strip().upper() if len(line) >= 78 else ""
    if element:
        return element
    name = line[12:16].strip().upper().lstrip("0123456789")
    return name[:2] if name[:2] in {"CL", "BR"} else name[:1]


def _receptor_atoms(pdb_text, chain, exclude_residues=()):
    atoms, lines = [], []
    model_count = sum(line.startswith("MODEL ") for line in pdb_text.splitlines())
    if model_count > 1:
        raise DockingBenchmarkError("公开 PDB 含有多个结构模型，基准只接受单一晶体模型。")
    for line in pdb_text.splitlines():
        if not line.startswith("ATOM  ") or len(line) < 54 or line[21] != chain:
            continue
        if line[16] not in (" ", "A") or line[26] != " ":
            continue
        try:
            xyz = tuple(float(line[i:i + 8]) for i in (30, 38, 46))
            residue_number = int(line[22:26])
        except ValueError as error:
            raise DockingBenchmarkError("公开 PDB 的蛋白原子记录无法解析。") from error
        element = _atom_element(line)
        if (chain, residue_number) in exclude_residues:
            continue
        if not element or element in ("H", "D"):
            continue
        if not all(isfinite(value) and abs(value) <= 9000 for value in xyz):
            raise DockingBenchmarkError("公开 PDB 含有无效蛋白坐标。")
        clean = line[:16] + " " + line[17:]
        lines.append(clean)
        atoms.append((chain, residue_number, line[17:20].strip(), line[12:16].strip(), element, xyz))
    if len(atoms) < 100:
        raise DockingBenchmarkError(f"{chain} 链没有足够的蛋白重原子用于对接。")
    return lines, atoms


def _contacts(ligand, protein):
    from collections import defaultdict

    points = ligand.GetConformer().GetPositions()
    groups = defaultdict(list)
    for atom in protein:
        for index, point in enumerate(points):
            separation = dist(tuple(point), atom[5])
            if separation <= CONTACT_CUTOFF:
                groups[(atom[0], atom[1], atom[2])].append((separation, atom, index))
    rows = []
    for residue, pairs in groups.items():
        closest, receptor_atom, ligand_index = min(pairs, key=lambda item: item[0])
        polar = sum(d <= 3.5 and a[4] in ("N", "O") and ligand.GetAtomWithIdx(i).GetSymbol().upper() in ("N", "O")
                    for d, a, i in pairs)
        rows.append((*residue, receptor_atom[3], ligand_index + 1, closest, len(pairs), polar))
    return sorted(rows, key=lambda row: (row[5], row[0], row[1]))


def _prepare_receptor(directory, lines, case):
    from meeko.cli import mk_prepare_receptor

    (directory / "receptor.pdb").write_text("\n".join([*lines, "TER", "END", ""]), encoding="ascii")
    result = subprocess.run([sys.executable, str(Path(mk_prepare_receptor.__file__)), "--read_pdb", "receptor.pdb",
                             "-o", "prepared", "-p"], cwd=directory, capture_output=True, encoding="utf-8",
                            errors="replace", timeout=120, check=False)
    path = directory / "prepared.pdbqt"
    if result.returncode != 0 or not path.is_file() or path.stat().st_size < 1000:
        detail = (result.stderr or result.stdout).strip()[-1800:]
        raise DockingBenchmarkError(f"{case.pdb} 受体准备失败。{detail}")
    return path


def _dock(directory, ligand, receptor_path, center, seed, progress):
    from meeko import MoleculePreparation, PDBQTMolecule, PDBQTWriterLegacy, RDKitMolCreate
    from rdkit import Chem
    from vina import Vina

    setups = MoleculePreparation().prepare(ligand)
    if len(setups) != 1:
        raise DockingBenchmarkError("Meeko 未生成唯一的配体参数。")
    ligand_text, succeeded, _ = PDBQTWriterLegacy.write_string(setups[0])
    if not succeeded:
        raise DockingBenchmarkError("Meeko 无法生成配体 PDBQT。")
    (directory / "ligand.pdbqt").write_text(ligand_text, encoding="ascii")
    docking = Vina(sf_name="vina", cpu=1, seed=seed, verbosity=0)
    docking.set_receptor(str(receptor_path))
    docking.set_ligand_from_string(ligand_text)
    docking.compute_vina_maps(center=list(center), box_size=[BOX_WIDTH] * 3)
    progress(54, "Running deterministic Vina redocking")
    docking.dock(exhaustiveness=EXHAUSTIVENESS, n_poses=POSE_LIMIT)
    scores = [float(row[0]) for row in docking.energies(n_poses=POSE_LIMIT)]
    poses = docking.poses(n_poses=POSE_LIMIT)
    (directory / "docked-poses.pdbqt").write_text(poses, encoding="ascii")
    molecules = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(poses, skip_typing=True))
    if len(molecules) != 1 or molecules[0] is None:
        raise DockingBenchmarkError("无法按配体化学连接重建预测构象。")
    heavy = Chem.RemoveHs(molecules[0])
    if (len(scores) != heavy.GetNumConformers() or not 1 <= len(scores) <= POSE_LIMIT
            or heavy.GetNumHeavyAtoms() != Chem.RemoveHs(ligand).GetNumHeavyAtoms()
            or _chemical_key(heavy) != _chemical_key(ligand)
            or not all(isfinite(score) for score in scores)):
        raise DockingBenchmarkError("预测构象数量、评分或化学组成与输入配体不一致。")
    return heavy, scores


def _direct_rmsd(moving, reference, conformer_id):
    points = moving.GetConformer(conformer_id).GetPositions()
    ref_points = reference.GetConformer().GetPositions()
    matches = moving.GetSubstructMatches(reference, uniquify=False, useChirality=False, maxMatches=4096)
    if not matches:
        raise DockingBenchmarkError("预测配体与共晶配体的化学连接无法建立原子对应。")
    best = float("inf")
    for match in matches:
        squared = fsum(sum((float(points[match[index]][axis]) - float(ref_points[index][axis])) ** 2
                           for axis in range(3)) for index in range(len(match)))
        best = min(best, sqrt(squared / len(match)))
    return best


def _pose_validity(molecule, conformer_id, protein):
    points = molecule.GetConformer(conformer_id).GetPositions()
    if not all(isfinite(float(value)) and abs(float(value)) <= 9000 for point in points for value in point):
        return False, "non-finite coordinates"
    for bond in molecule.GetBonds():
        separation = dist(tuple(points[bond.GetBeginAtomIdx()]), tuple(points[bond.GetEndAtomIdx()]))
        if not .55 <= separation <= 3.6:
            return False, "invalid internal bond length"
    if protein:
        closest = min(dist(tuple(point), atom[5]) for point in points for atom in protein)
        if closest < .60:
            return False, "severe protein clash"
    return True, ""


def _write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]) if rows else [])
        writer.writeheader()
        writer.writerows(rows)


def _plot(path, records):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(7.25, 3.25), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    y = list(range(len(records)))
    labels = [record["label"] for record in records]
    top = [record["top_rmsd_angstrom"] for record in records]
    best = [record["best_rmsd_angstrom"] if record["best_rmsd_angstrom"] is not None else float("nan") for record in records]
    axis.plot(top, y, marker="D", linestyle="none", color=BLUE, markersize=5, label="Rank 1")
    axis.plot(best, y, marker="o", linestyle="none", color=ORANGE, markersize=5, label="Best of 9")
    for index, (top_rmsd, best_rmsd) in enumerate(zip(top, best, strict=True)):
        if isfinite(best_rmsd):
            axis.hlines(index, 0, max(best_rmsd, top_rmsd), color="#b9c6d1", linewidth=.8, zorder=0)
    axis.axvline(RMSD_THRESHOLD, color=INK, linestyle=(0, (4, 3)), linewidth=.9, label="2 Å criterion")
    axis.set(yticks=y, yticklabels=labels, ylim=(len(y) - .5, -.5), xlabel="Heavy-atom RMSD to crystal pose (Å)",
             title="Public holo-complex redocking")
    finite = [value for value in [*top, *best] if isfinite(value)]
    axis.set_xlim(left=0, right=max([RMSD_THRESHOLD, *finite]) * 1.1)
    axis.grid(axis="x", color="#d7e0e7", linewidth=.45)
    axis.legend(loc="upper center", bbox_to_anchor=(.5, -.16), ncols=3, frameon=False)
    save_figure(figure, path, path.with_name("figure.svg"), pdf=path.with_name("figure.pdf"))


def _report(directory, records, summary):
    image = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    def format_rmsd(value):
        return "NA" if value is None else f"{value:.2f}"
    rows = "".join(
        f"<tr><td>{record['pdb']}</td><td>{record['ligand']}</td><td>{record['label']}</td>"
        f"<td>{format_rmsd(record['top_rmsd_angstrom'])}</td><td>{format_rmsd(record['best_rmsd_angstrom'])}</td>"
        f"<td>{record['valid_pose_count']}/{record['poses']}</td>"
        f"<td>{'Pass' if record['best_pose_success'] else 'Fail'}</td></tr>" for record in records)
    (directory / "report.html").write_text(f'''<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{TITLE}</title>
<style>{REPORT_STYLE} body{{max-width:920px;margin:32px auto;padding:0 18px}} .summary{{background:#f1f5f7;padding:.7rem 1rem;border-left:3px solid #1453a1}} code{{font-family:ui-monospace,monospace}}</style>
<h1>{TITLE}</h1>
<p>This reproducible pilot redocks the annotated ligand into the rigid receptor from four public RCSB holo complexes. It reports the Vina rank-1 pose and the closest pose among nine predictions.</p>
<p class="summary"><strong>Pass criterion</strong> best valid pose heavy-atom RMSD ≤ {RMSD_THRESHOLD:.1f} Å. {summary['best_pose_success']}/{summary['cases']} cases pass the best-of-nine criterion; {summary['top1_success']}/{summary['cases']} pass at rank 1.</p>
<img src="data:image/png;base64,{image}" alt="Rank-one and best-pose RMSD across four public complexes">
<h2>Benchmark results</h2><table><thead><tr><th>PDB</th><th>Ligand</th><th>Target</th><th>Rank 1 RMSD (Å)</th><th>Best of 9 RMSD (Å)</th><th>Valid poses</th><th>Best-pose criterion</th></tr></thead><tbody>{rows}</tbody></table>
<h2>Interpretation</h2><p>RMSD is measured directly in the crystal coordinate frame after symmetry-equivalent atom mappings. The receptor is rigid and the ligand is regenerated from the public ideal CCD conformer. A pass supports pose reproduction for that complex only. It is not evidence of affinity, prospective hit ranking, or cross-docking performance.</p>
<p>Sources: <a href="https://github.com/degrado-lab/PoseBusters-Benchmark">PoseBusters-Benchmark</a>, <a href="https://rcsbapi.readthedocs.io/en/latest/model_api/quickstart.html">RCSB Model Server API</a>, and <a href="https://autodock-vina.readthedocs.io/en/stable/docking_basic.html">AutoDock Vina documentation</a>.</p>
</html>''', encoding="utf-8")


def _run_case(root, case, progress, index):
    from rdkit import Chem

    directory = root / case.case_id
    directory.mkdir()
    pdb_raw = download(_pdb_url(case), MAX_PDB_BYTES)
    crystal_raw = download(_crystal_url(case), MAX_SDF_BYTES)
    ideal_raw = download(_ideal_url(case), MAX_SDF_BYTES)
    source_info = {
        "pdb": {"url": _pdb_url(case), **_write_bytes(directory / "complex.pdb", pdb_raw)},
        "crystal_ligand": {"url": _crystal_url(case), **_write_bytes(directory / "crystal-ligand.sdf", crystal_raw)},
        "ideal_ligand": {"url": _ideal_url(case), **_write_bytes(directory / "ideal-ligand.sdf", ideal_raw)},
    }
    crystal = Chem.RemoveHs(_read_sdf(crystal_raw, f"{case.case_id} 共晶配体"))
    ideal = Chem.RemoveHs(_read_sdf(ideal_raw, f"{case.case_id} CCD 理想配体"))
    if crystal.GetNumHeavyAtoms() != ideal.GetNumHeavyAtoms() or _chemical_key(crystal) != _chemical_key(ideal):
        raise DockingBenchmarkError(f"{case.case_id} 共晶配体与 CCD 理想配体的化学连接不一致。")
    text = pdb_raw.decode("ascii", errors="strict")
    # 2XHT contains an incomplete terminal Lys224. The fixed Hsp90 case omits it
    # for the same reason, while the other public complexes retain their chain.
    excluded = {(case.chain, 224)} if case.pdb == "2XHT" else set()
    receptor_lines, protein = _receptor_atoms(text, case.chain, excluded)
    center_points = crystal.GetConformer().GetPositions()
    center = tuple(float(sum(float(point[axis]) for point in center_points) / len(center_points)) for axis in range(3))
    receptor_path = _prepare_receptor(directory, receptor_lines, case)
    progress(18 + index * 18, f"Prepared {case.pdb} {case.ligand}")
    docked, scores = _dock(directory, Chem.AddHs(ideal, addCoords=True), receptor_path, center, SEED + index, progress)
    rows, valid_count = [], 0
    with Chem.SDWriter(str(directory / "poses.sdf")) as writer:
        for rank, (score, conformer) in enumerate(zip(scores, docked.GetConformers(), strict=True), start=1):
            rmsd = _direct_rmsd(docked, crystal, conformer.GetId())
            valid, reason = _pose_validity(docked, conformer.GetId(), protein)
            valid_count += int(valid)
            row = {"rank": rank, "vina_score_kcal_mol": score, "rmsd_angstrom": rmsd, "valid": valid, "invalid_reason": reason}
            rows.append(row)
            docked.SetProp("_Name", f"{case.pdb} {case.ligand} pose {rank}")
            docked.SetDoubleProp("VinaScore_kcal_mol", score)
            docked.SetDoubleProp("CrystalHeavyAtomRMSD_A", rmsd)
            docked.SetProp("ValidPose", "true" if valid else "false")
            writer.write(docked, confId=conformer.GetId())
    _write_csv(directory / "poses.csv", rows)
    contacts = _contacts(crystal, protein)
    _write_csv(directory / "contacts.csv", [
        {"chain": row[0], "residue_number": row[1], "residue_name": row[2], "protein_atom": row[3],
         "ligand_atom": row[4], "min_distance_angstrom": f"{row[5]:.6f}", "heavy_atom_pairs": row[6],
         "polar_proximity_pairs": row[7]} for row in contacts])
    best_valid = min((row for row in rows if row["valid"]), key=lambda row: row["rmsd_angstrom"], default=None)
    top = rows[0]
    record = {"case_id": case.case_id, "pdb": case.pdb, "ligand": case.ligand, "chain": case.chain,
              "auth_seq_id": case.auth_seq_id, "label": case.label, "poses": len(rows),
              "valid_pose_count": valid_count, "contact_residues": len(contacts),
              "top_score_kcal_mol": top["vina_score_kcal_mol"], "top_rmsd_angstrom": top["rmsd_angstrom"],
              "best_rmsd_angstrom": best_valid["rmsd_angstrom"] if best_valid else None,
              "top1_success": bool(top["valid"] and top["rmsd_angstrom"] <= RMSD_THRESHOLD),
              "best_pose_success": bool(best_valid and best_valid["rmsd_angstrom"] <= RMSD_THRESHOLD),
              "sources": source_info}
    write_record(directory, {"workflow": WORKFLOW_ID, "case": record, "poses": rows})
    return record


def run_analysis(directory, mode, progress):
    if mode != "demo":
        raise DockingBenchmarkError("该基准只支持公开结构演示模式。")
    require_analysis_dependencies()
    root = directory / "cases"
    root.mkdir()
    records = []
    for index, case in enumerate(CASES):
        progress(8 + index * 20, f"Fetching public RCSB case {case.pdb}/{case.ligand}")
        records.append(_run_case(root, case, progress, index))
    summary = {"cases": len(records), "poses_per_case": POSE_LIMIT,
               "top1_success": sum(record["top1_success"] for record in records),
               "best_pose_success": sum(record["best_pose_success"] for record in records),
               "valid_top1": sum(record["valid_pose_count"] > 0 and record["top1_success"] for record in records),
               "threshold_angstrom": RMSD_THRESHOLD}
    _write_csv(directory / "benchmark.csv", records)
    _plot(directory / "plot.png", records)
    _report(directory, records, summary)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             "summary": summary, "cases": records,
                             "settings": {"seed": SEED, "exhaustiveness": EXHAUSTIVENESS, "cpu": 1,
                                          "box_width_angstrom": BOX_WIDTH, "pose_limit": POSE_LIMIT,
                                          "rmsd_threshold_angstrom": RMSD_THRESHOLD},
                             "versions": {name: version(name) for name in ("vina", "meeko", "rdkit")}})
    with ZipFile(directory / ARCHIVE, "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "plot.png", "figure.svg", "figure.pdf", "benchmark.csv", "run.json"):
            archive.write(directory / name, name)
        for path in sorted(root.rglob("*")):
            if path.is_file():
                archive.write(path, path.relative_to(directory).as_posix())
    progress(94, "Writing the benchmark report and downloadable archive")
    return list(OUTPUTS)
