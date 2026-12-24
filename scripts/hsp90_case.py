"""Fixed human 2XHT/C0Y structure analysis and redocking case."""

import base64
from collections import defaultdict
import csv
from dataclasses import dataclass
from hashlib import sha256
from importlib.metadata import version
from math import dist, isfinite
from pathlib import Path
import socket
import subprocess
import sys
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import BLUE, INK, ORANGE, REPORT_STYLE, save_figure
    from .public_source import write_record
else:
    from figure_export import BLUE, INK, ORANGE, REPORT_STYLE, save_figure
    from public_source import write_record


WORKFLOW_ID = "hsp90-structure-case"
TITLE = "Hsp90 2XHT 相互作用与重对接"
DEFAULT_REQUEST = "分析人源 Hsp90 2XHT 共晶并重对接 C0Y"
ARCHIVE = "hsp90-case.zip"
OUTPUTS = ("report.html", "plot.png", ARCHIVE, "run.json")
DATA_DIR = Path(__file__).resolve().parent / "hsp90_data"
ENTRY = "https://www.rcsb.org/structure/2XHT"
SOURCES = {
    "2xht.pdb": "https://files.rcsb.org/download/2XHT.pdb",
    "crystal-c0y.sdf": "https://models.rcsb.org/v1/2xht/ligand?label_asym_id=B&encoding=sdf",
    "ideal-c0y.sdf": "https://files.rcsb.org/ligands/download/C0Y_ideal.sdf",
}
METHOD = "从公开共晶坐标汇总重原子接触，再用 AutoDock Vina 重对接同一已知配体 C0Y。"
LIMITS = "固定人源 Hsp90 2XHT 与公开配体 C0Y。重对接面向姿势复现评估。"
CONTACT_CUTOFF, POLAR_CUTOFF, RMSD_THRESHOLD = 4.0, 3.5, 2.0
BOX_WIDTH, SEED, EXHAUSTIVENESS, POSE_LIMIT = 20.0, 20261222, 16, 9


class StructureCaseError(ValueError):
    """Public structural assets or docking engine results failed validation."""


@dataclass(frozen=True)
class Atom:
    name: str
    element: str
    position: tuple
    residue: tuple


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "Meeko / AutoDock Vina / RDKit",
             "input_modes": ["demo"], "outputs": list(OUTPUTS), "description": METHOD}]


def prepare_plan(request, *, custom=False):
    if custom:
        raise StructureCaseError("本案例固定使用公开的 2XHT 和 C0Y。")
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "Meeko / AutoDock Vina / RDKit",
            "request": request, "input_mode": "demo", "outputs": list(OUTPUTS),
            "input_summary": "人源 Hsp90 共晶 2XHT · 已知小分子 C0Y", "method": METHOD,
            "limitations": LIMITS, "compute": "计算主机 CPU"}


def require_analysis_dependencies():
    try:
        import meeko
        import rdkit
        import vina
        from matplotlib.backends.backend_agg import FigureCanvasAgg
    except (ImportError, OSError) as error:
        raise StructureCaseError('计算主机须安装 ".[hsp90]"，或启动 Hsp90 Docker Compose 工具包。') from error


def _atom(line):
    return Atom(line[12:16].strip(), line[76:78].strip().upper(),
                tuple(float(line[i:i + 8]) for i in (30, 38, 46)),
                (line[21], line[22:27].strip(), line[17:20].strip()))


def _observed_structure(directory):
    lines = (DATA_DIR / "2xht.pdb").read_text(encoding="ascii").splitlines()
    protein_lines = [line for line in lines if line.startswith("ATOM  ") and line[21] == "A"]
    ligand = [_atom(line) for line in lines if line.startswith("HETATM") and line[17:27] == "C0Y A1224 "]
    ligand = [atom for atom in ligand if atom.element != "H"]
    protein = [_atom(line) for line in protein_lines]
    if len(ligand) != 19 or len(protein) < 1_600 or not lines[0].rstrip().endswith("2XHT"):
        raise StructureCaseError("2XHT 或 C0Y 的结构数据与预期不符。")
    (directory / "2xht-complex.pdb").write_text("\n".join(lines) + "\n", encoding="ascii")
    # REMARK 470 lists an incomplete terminal Lys224. Omit that residue from the docking receptor.
    receptor = [line for line in protein_lines if line[22:27].strip() != "224"]
    (directory / "receptor.pdb").write_text("\n".join(receptor) + "\nTER\nEND\n", encoding="ascii")
    return ligand, [atom for atom in protein if atom.element != "H"]


def _contacts(ligand, protein):
    groups = defaultdict(list)
    for receptor_atom in protein:
        for ligand_atom in ligand:
            separation = dist(ligand_atom.position, receptor_atom.position)
            if separation <= CONTACT_CUTOFF:
                groups[receptor_atom.residue].append((separation, receptor_atom, ligand_atom))

    rows = []
    for (chain, resnum, resname), pairs in groups.items():
        closest, receptor_atom, ligand_atom = min(pairs, key=lambda item: item[0])
        polar = sum(d <= POLAR_CUTOFF and a.element in ("N", "O") and b.element in ("N", "O") for d, a, b in pairs)
        rows.append((chain, resnum, resname, receptor_atom.name, ligand_atom.name, closest, len(pairs), polar))
    return sorted(rows, key=lambda row: (row[5], row[0], row[1]))


def _parse_ligands(ligand):
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    crystal, ideal = (Chem.MolFromMolFile(str(DATA_DIR / filename), removeHs=True)
                      for filename in ("crystal-c0y.sdf", "ideal-c0y.sdf"))
    if any(mol is None or not mol.GetNumConformers() or mol.GetNumHeavyAtoms() != 19
           or rdMolDescriptors.CalcMolFormula(mol) != "C15H21NO3" for mol in (crystal, ideal)):
        raise StructureCaseError("C0Y 的化学组成或构象与预期不符。")
    if Chem.MolToSmiles(crystal) != Chem.MolToSmiles(ideal):
        raise StructureCaseError("理想和共晶 C0Y 的化学连接不一致。")
    positions = crystal.GetConformer().GetPositions()
    for atom, xyz in zip(crystal.GetAtoms(), positions, strict=True):
        if not any(atom.GetSymbol().upper() == item.element and dist(xyz, item.position) < .002 for item in ligand):
            raise StructureCaseError("C0Y 的 SDF 坐标与 2XHT 共晶不一致。")
    return crystal, Chem.AddHs(ideal, addCoords=True)


def _receptor_pdbqt(directory, *, show_details=True):
    from meeko.cli import mk_prepare_receptor

    result = subprocess.run([sys.executable, str(Path(mk_prepare_receptor.__file__)), "--read_pdb", "receptor.pdb",
                             "-o", "prepared", "-p"], cwd=directory, capture_output=True, encoding="utf-8",
                            errors="replace", timeout=90, check=False)
    path = directory / "prepared.pdbqt"
    if result.returncode != 0 or not path.is_file() or path.stat().st_size < 25_000:
        detail = (result.stderr or result.stdout).strip()[-1600:] if show_details else ""
        raise StructureCaseError(f"Meeko 受体准备失败。{detail}")
    return path


def _dock(directory, ligand, receptor_path, center, progress, message):
    from meeko import MoleculePreparation, PDBQTMolecule, PDBQTWriterLegacy, RDKitMolCreate
    from rdkit import Chem
    from vina import Vina

    setups = MoleculePreparation().prepare(ligand)
    if len(setups) != 1:
        raise StructureCaseError("Meeko 未生成唯一的配体参数。")
    ligand_text, succeeded, _ = PDBQTWriterLegacy.write_string(setups[0])
    if not succeeded:
        raise StructureCaseError("Meeko 无法生成配体 PDBQT。")
    (directory / "ligand.pdbqt").write_text(ligand_text, encoding="ascii")
    docking = Vina(sf_name="vina", cpu=1, seed=SEED, verbosity=0)
    docking.set_receptor(str(receptor_path))
    docking.set_ligand_from_string(ligand_text)
    docking.compute_vina_maps(center=list(center), box_size=[BOX_WIDTH] * 3)
    progress(54, message)
    docking.dock(exhaustiveness=EXHAUSTIVENESS, n_poses=POSE_LIMIT)
    scores = docking.energies(n_poses=POSE_LIMIT)
    poses = docking.poses(n_poses=POSE_LIMIT)
    (directory / "docked-poses.pdbqt").write_text(poses, encoding="ascii")
    pdbqt = PDBQTMolecule(poses, skip_typing=True)
    molecules = RDKitMolCreate.from_pdbqt_mol(pdbqt)
    if len(molecules) != 1 or molecules[0] is None:
        raise StructureCaseError("无法按配体化学连接重建预测构象。")
    heavy = Chem.RemoveHs(molecules[0])
    energies = [float(row[0]) for row in scores]
    if (Chem.MolToSmiles(heavy) != Chem.MolToSmiles(Chem.RemoveHs(ligand))
            or not 1 <= len(energies) == heavy.GetNumConformers() <= POSE_LIMIT
            or not all(isfinite(score) for score in energies)):
        raise StructureCaseError("预测构象的数量、评分或化学组成与计算记录不符。")
    return heavy, energies


def _redock(directory, crystal, ideal, receptor_path, center, progress):
    from rdkit import Chem
    from rdkit.Chem import rdMolAlign

    heavy, scores = _dock(directory, ideal, receptor_path, center, progress,
                          "正在对公开配体 C0Y 执行固定参数的 CPU 重对接。")
    rows = []
    with Chem.SDWriter(str(directory / "docked-poses.sdf")) as writer:
        for rank, (score, conformer) in enumerate(zip(scores, heavy.GetConformers(), strict=True), start=1):
            rmsd = rdMolAlign.CalcRMS(heavy, crystal, prbId=conformer.GetId())
            if not isfinite(rmsd) or rmsd < 0:
                raise StructureCaseError("重对接姿势的评分或 RMSD 无效。")
            rows.append((rank, score, rmsd))
            heavy.SetProp("_Name", f"C0Y pose {rank}")
            heavy.SetDoubleProp("VinaScore_kcal_mol", score)
            heavy.SetDoubleProp("CrystalHeavyAtomRMSD_A", rmsd)
            writer.write(heavy, confId=conformer.GetId())
    return rows


def _write_tsv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def _plot(path, rows):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(7.2, 2.2 + .24 * len(rows)), layout="constrained")
    FigureCanvasAgg(figure)
    scores, distances = figure.subplots(1, 2, sharey=True)
    closest = min(rows, key=lambda row: row[2])[0]
    for rank, score, rmsd in rows:
        color, marker = ((BLUE, "D") if rank == 1 else (ORANGE, "^") if rank == closest else ("#526882", "o"))
        for axis, value in ((scores, score), (distances, rmsd)):
            if rank % 2:
                axis.axhspan(rank - .5, rank + .5, color="#eef2f7", linewidth=0, zorder=0)
            axis.scatter(value, rank, color=color, marker=marker, edgecolors="white",
                         linewidths=.65, s=53 if rank in (1, closest) else 29, zorder=3)
            axis.text(1.02, rank, f"{value:.2f}", color=color, va="center", ha="left",
                      fontweight="semibold", fontsize=7, transform=axis.get_yaxis_transform())
    scores.set(yticks=[row[0] for row in rows], ylim=(len(rows) + .5, .5), ylabel="Pose rank",
               xlabel="Vina score (kcal/mol)", title="2XHT redocking score")
    scores.margins(x=.10)
    distances.set(title="Deviation from the crystal pose", xlabel="Heavy-atom RMSD (Å)",
                  xlim=(-.03, max(RMSD_THRESHOLD, max(row[2] for row in rows)) * 1.09))
    for axis in (scores, distances):
        axis.spines[["top", "left", "right"]].set_visible(False)
        axis.tick_params(axis="y", length=0)
        axis.xaxis.set_major_locator(MaxNLocator(nbins=5))
    reference = distances.axvline(RMSD_THRESHOLD, color=INK, linestyle="--", linewidth=.9,
                                  label=f"{RMSD_THRESHOLD:.1f} Å reference", zorder=1)
    def key(color, marker, label):
        return Line2D([], [], linestyle="none", color=color, marker=marker, markersize=5, label=label)
    first = key(BLUE, "D", "Rank 1 (lowest RMSD)" if closest == 1 else "Rank 1")
    keys = [first] if closest == 1 else [first, key(ORANGE, "^", "Lowest RMSD")]
    scores.legend(handles=keys, loc="upper center", bbox_to_anchor=(.5, -.22), ncols=2, frameon=False)
    distances.legend(handles=[reference], loc="upper center", bbox_to_anchor=(.5, -.22), frameon=False)
    save_figure(figure, path)


def _report(directory, contacts, poses, summary):
    image = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    contact_rows = "".join(f"<tr><td>{chain}:{resname}{resnum}</td><td>{receptor}–{ligand}</td>"
                           f"<td>{closest:.2f}</td><td>{pairs}</td><td>{polar}</td></tr>"
                           for chain, resnum, resname, receptor, ligand, closest, pairs, polar in contacts)
    pose_rows = "".join(f"<tr><td>{rank}</td><td>{score:.3f}</td><td>{rmsd:.2f}</td></tr>" for rank, score, rmsd in poses)
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{TITLE}</title>
<style>body{{font:16px/1.6 system-ui,sans-serif;max-width:800px;margin:32px auto;padding:0 16px;color:#193442}}
table{{border-collapse:collapse;width:100%}}th,td{{padding:.35rem;border-bottom:1px solid #ccd4dd;text-align:left}}img{{max-width:100%}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><p>人源 Hsp90 α 链 A · 已知配体 C0Y · X 射线晶体结构，分辨率 2.27 Å。</p>
<h2>晶体结构中的接触</h2>
<p>共 {summary["contact_residues"]} 个蛋白残基与 C0Y 有 ≤ {CONTACT_CUTOFF:g} Å 的重原子接触。极性近邻按照 N/O 间 ≤ {POLAR_CUTOFF:g} Å 统计，氢键仍需角度和供受体核查。</p>
<table><thead><tr><th>残基</th><th>最近原子对</th><th>距离 Å</th><th>接触对</th><th>极性近邻对</th></tr></thead>
<tbody>{contact_rows}</tbody></table>
<h2>计算得到的重对接姿势</h2>
<p>Vina 最高排名姿势的 RMSD 为 {summary["top_rmsd_angstrom"]:.2f} Å。最低 RMSD 为 {summary["best_rmsd_angstrom"]:.2f} Å，出现在第 {summary["best_pose_rank"]} 名。图中虚线标示 2.0 Å 参考阈值。</p>
<img src="data:image/png;base64,{image}" alt="重对接评分与对共晶结构的 RMSD">
<table><thead><tr><th>Vina 排名</th><th>评分 kcal/mol</th><th>RMSD Å</th></tr></thead><tbody>{pose_rows}</tbody></table>
<p>使用独立的 CCD 理想配体构象、刚性受体和已知结合口袋。受体剔除水和不完整的末端 Lys224。RMSD 在同一蛋白坐标系比较重原子并考虑对称性。Vina 评分用于排序预测姿势，实验亲和力需查看原始实验记录。</p>
<p><a href="{ENTRY}">RCSB 结构与三维查看</a> · <a href="https://doi.org/10.1021/jm100059d">结构原始论文</a> ·
<a href="https://autodock-vina.readthedocs.io/en/latest/docking_basic.html">Vina 文档</a></p>
</html>''', encoding="utf-8")


def run_analysis(directory, mode, progress):
    if mode != "demo":
        raise StructureCaseError("只支持 2XHT 固定案例。")
    progress(10, "正在读取公开共晶结构并统计接触。")
    ligand, protein = _observed_structure(directory)
    contacts = _contacts(ligand, protein)
    if not contacts:
        raise StructureCaseError("共晶没有找到蛋白与 C0Y 的接触。")
    crystal, ideal = _parse_ligands(ligand)
    center = tuple(sum(axis) / len(axis) for axis in zip(*(atom.position for atom in ligand)))
    progress(31, "正在准备固定的受体模型与 C0Y 配体。")
    receptor = _receptor_pdbqt(directory)
    poses = _redock(directory, crystal, ideal, receptor, center, progress)

    progress(84, "正在核对共晶与预测姿势并生成可下载报告。")
    best = min(poses, key=lambda row: row[2])
    summary = {"contact_residues": len(contacts), "poses": len(poses), "top_score_kcal_mol": poses[0][1],
               "top_rmsd_angstrom": poses[0][2], "best_rmsd_angstrom": best[2], "best_pose_rank": best[0],
               "within_2a": sum(row[2] <= RMSD_THRESHOLD for row in poses)}
    _write_tsv(directory / "contacts.tsv", ("chain", "residue_number", "residue_name", "protein_atom", "ligand_atom",
                                          "min_distance_angstrom", "heavy_atom_pairs", "polar_proximity_pairs"),
               ((*row[:5], f"{row[5]:.6f}", *row[6:]) for row in contacts))
    _write_tsv(directory / "poses.tsv", ("rank", "vina_score_kcal_mol", "crystal_heavy_atom_rmsd_angstrom"), poses)
    _plot(directory / "plot.png", poses)
    _report(directory, contacts, poses, summary)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             "pdb": "2XHT", "ligand": "C0Y", "summary": summary,
                             "settings": {"seed": SEED, "exhaustiveness": EXHAUSTIVENESS, "cpu": 1,
                                          "box_center_angstrom": center, "box_width_angstrom": BOX_WIDTH,
                                          "contact_cutoff_angstrom": CONTACT_CUTOFF, "polar_cutoff_angstrom": POLAR_CUTOFF},
                             "sources": {name: {"url": url, "sha256": sha256((DATA_DIR / name).read_bytes()).hexdigest()}
                                         for name, url in SOURCES.items()},
                             "versions": {name: version(name) for name in ("vina", "meeko", "rdkit")}})
    with ZipFile(directory / ARCHIVE, "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "plot.png", "run.json", "contacts.tsv", "poses.tsv", "2xht-complex.pdb",
                     "receptor.pdb", "prepared.pdbqt", "ligand.pdbqt", "docked-poses.pdbqt", "docked-poses.sdf"):
            archive.write(directory / name, name)
        for name in ("crystal-c0y.sdf", "ideal-c0y.sdf"):
            archive.write(DATA_DIR / name, name)
    return list(OUTPUTS)
