"""Four frozen holo complexes. All docking uses the same engine as the 2XHT case."""

from __future__ import annotations

import base64
import csv
from dataclasses import dataclass
from hashlib import sha256
from importlib.metadata import version
import json
from math import dist, isfinite
from pathlib import Path
import socket
import subprocess
import sys
import time
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from . import hsp90_case as engine
    from .figure_export import BLUE, INK, ORANGE, REPORT_STYLE, save_figure
    from .public_source import write_record
else:
    import hsp90_case as engine
    from figure_export import BLUE, INK, ORANGE, REPORT_STYLE, save_figure
    from public_source import write_record


WORKFLOW_ID = "protein-ligand-docking-benchmark"
TITLE = "公开蛋白-小分子多结构重对接基准"
DEFAULT_REQUEST = "运行四个公开蛋白-小分子共晶的重对接基准"
ARCHIVE, TABLE = "docking-benchmark.zip", "benchmark.csv"
OUTPUTS = ("report.html", "plot.png", TABLE, ARCHIVE, "run.json")
METHOD = "已知刚性口袋重对接。3MXF/JQ1 保留 CCD 电荷，用显式氢、ETKDGv3 和 MMFF94s 选择低能起始构象。其余三例使用原始 CCD 理想构象。按 Vina 排序后核对共晶 RMSD 与 PoseBusters 检查结果。"
LIMITS = "四个共晶各计一次。最佳构象需借助已知答案选出。结果只反映已知姿势复现，不能用于亲和力或新配体命中率估计。"
ENGINE = "Meeko / AutoDock Vina / RDKit / PoseBusters"
DATA = Path(__file__).resolve().with_name("docking_data")
POSE_LIMIT, RMSD_THRESHOLD = engine.POSE_LIMIT, engine.RMSD_THRESHOLD
START_SEED, START_COUNT, MMFF_STEPS = 20261222, 32, 1000


@dataclass(frozen=True)
class Case:
    pdb: str
    ligand: str
    auth_seq_id: int
    label: str
    heavy_atoms: int
    omit_lys: int | None = None
    sample_ring: bool = False

    @property
    def case_id(self):
        return f"{self.pdb}_{self.ligand}"


# All ligand instances and receptors use author chain A. See REMARK 470 for the two omissions.
CASES = (
    Case("2XHT", "C0Y", 1224, "Human Hsp90α", 19, 224),
    Case("3MXF", "JQ1", 1, "Human BRD4", 31, 141, sample_ring=True),
    Case("1M17", "AQ4", 999, "Human EGFR", 29),
    Case("1IEP", "STI", 201, "Mouse c-Abl", 37),
)


class DockingBenchmarkError(ValueError):
    """A reference or a required result failed verification."""


def _relaxed_ligand(mol):
    """Select a starting geometry with ligand-only energy, before docking."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    # Keep explicit H throughout embedding AND minimization. Never pass a
    # crystal pose, bound coordinates or receptor contacts to the generator.
    ensemble = Chem.AddHs(mol)
    ensemble.RemoveAllConformers()
    if not AllChem.MMFFHasAllMoleculeParams(ensemble):
        raise DockingBenchmarkError("MMFF94s 缺少配体参数。")
    params = AllChem.ETKDGv3()
    params.randomSeed = START_SEED
    params.numThreads = 1
    ids = list(AllChem.EmbedMultipleConfs(ensemble, numConfs=START_COUNT, params=params))
    if not ids:
        raise DockingBenchmarkError("ETKDGv3 未能生成配体起始构象。")
    results = AllChem.MMFFOptimizeMoleculeConfs(ensemble, numThreads=1, maxIters=MMFF_STEPS,
                                                mmffVariant="MMFF94s")
    choices = [(energy, cid) for cid, (code, energy) in zip(ids, results, strict=True)
               if code == 0 and isfinite(energy)]
    if not choices:
        raise DockingBenchmarkError("配体没有得到有效的 ETKDGv3/MMFF94s 起始构象。")
    energy, cid = min(choices)
    selected = Chem.Mol(ensemble, confId=cid)
    return selected, {"method": "ETKDGv3 + MMFF94s", "seed": START_SEED, "explicit_h": True,
                      "requested": START_COUNT, "embedded": len(ids), "converged": len(choices),
                      "max_iterations": MMFF_STEPS, "selected_id": cid, "energy_kcal_mol": energy}


def _starting_ligand(directory, case, ideal):
    from rdkit import Chem

    start, info = _relaxed_ligand(ideal) if case.sample_ring else (ideal, {"method": "CCD ideal"})
    if (start.GetNumConformers() != 1 or not start.GetConformer().Is3D()
            or Chem.MolToSmiles(Chem.RemoveHs(start)) != Chem.MolToSmiles(Chem.RemoveHs(ideal))):
        raise DockingBenchmarkError(f"{case.pdb} 起始配体连接、电荷、立体化学或三维构象与预期不符。")
    path = directory / "starting-ligand.sdf"
    with Chem.SDWriter(str(path)) as writer:
        writer.write(start)
    info.update(formal_charge=Chem.GetFormalCharge(start), sha256=sha256(path.read_bytes()).hexdigest())
    return start, info


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": ENGINE, "input_modes": ["demo"],
             "outputs": list(OUTPUTS), "description": METHOD}]


def prepare_plan(request, *, custom=False):
    if custom:
        raise DockingBenchmarkError("公开重对接基准不接受上传文件。")
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": ENGINE, "request": request,
            "input_mode": "demo", "outputs": list(OUTPUTS), "method": METHOD,
            "limitations": LIMITS, "input_summary": " · ".join(c.pdb + "/" + c.ligand for c in CASES),
            "compute": "计算主机 CPU，依次处理四个结构"}


def require_analysis_dependencies():
    engine.require_analysis_dependencies()
    try:
        import posebusters
    except (ImportError, OSError) as error:
        raise DockingBenchmarkError('计算主机缺少 PoseBusters，请更新 .[hsp90] 或重建工作台镜像。') from error


def _inputs(directory, case):
    from rdkit import Chem

    source = engine.DATA_DIR if case.pdb == "2XHT" else DATA
    manifest = json.loads((DATA / "sources.json").read_text(encoding="utf-8"))
    sources = {}
    for name, target in ((case.pdb.lower() + ".pdb", "complex.pdb"),
                         (f"crystal-{case.ligand.lower()}.sdf", "crystal-ligand.sdf"),
                         (f"ideal-{case.ligand.lower()}.sdf", "ideal-ligand.sdf")):
        raw = (source / name).read_bytes()
        if sha256(raw).hexdigest() != manifest[name]["sha256"]:
            raise DockingBenchmarkError(f"{case.pdb} 参考文件校验失败。")
        (directory / target).write_bytes(raw)
        sources[target] = manifest[name]

    lines = (directory / "complex.pdb").read_text(encoding="ascii").splitlines()
    receptor, ligand = [], []
    for line in lines:
        if (not line.startswith(("ATOM  ", "HETATM")) or line[21] != "A"
                or line[16] not in " A" or line[76:78].strip() in ("H", "D")):
            continue
        residue = int(line[22:26])
        if line.startswith("ATOM  "):
            if residue != case.omit_lys:
                receptor.append(line[:16] + " " + line[17:])
        elif residue == case.auth_seq_id and line[17:20].strip() == case.ligand:
            ligand.append(engine._atom(line))
    if not lines[0].endswith(case.pdb) or len(ligand) != case.heavy_atoms or not receptor:
        raise DockingBenchmarkError(f"{case.pdb} 共晶实例与登记信息不一致。")
    crystal, ideal = (Chem.MolFromMolFile(str(directory / f"{kind}-ligand.sdf"), removeHs=True)
                      for kind in ("crystal", "ideal"))
    if (any(mol is None or mol.GetNumHeavyAtoms() != case.heavy_atoms or mol.GetNumConformers() != 1
            or not mol.GetConformer().Is3D() for mol in (crystal, ideal))
            or Chem.MolToSmiles(crystal) != Chem.MolToSmiles(ideal)):
        raise DockingBenchmarkError(f"{case.pdb} 配体连接、立体化学或三维构象不一致。")
    remaining = list(ligand)
    for atom, point in zip(crystal.GetAtoms(), crystal.GetConformer().GetPositions(), strict=True):
        match = next((a for a in remaining if a.element == atom.GetSymbol().upper()
                      and dist(a.position, point) < .002), None)
        if match is None:
            raise DockingBenchmarkError(f"{case.pdb} 共晶 SDF 坐标与 PDB 实例不符。")
        remaining.remove(match)
    contacts = engine._contacts(ligand, [engine._atom(line) for line in receptor])
    if not contacts:
        raise DockingBenchmarkError(f"{case.pdb} 没有找到登记口袋中的蛋白接触。")
    (directory / "receptor.pdb").write_text("\n".join([*receptor, "TER", "END", ""]), encoding="ascii")
    engine._write_tsv(directory / "contacts.tsv",
                      ("chain", "residue_number", "residue_name", "protein_atom", "ligand_atom",
                       "min_distance_angstrom", "heavy_atom_pairs", "polar_proximity_pairs"), contacts)
    center = [sum(axis) / len(ligand) for axis in zip(*(a.position for a in ligand))]
    return crystal, Chem.AddHs(ideal, addCoords=True), center, sources


def _csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _check_poses(directory, rows):
    from posebusters import PoseBusters

    # Keep the independent geometry/chemistry checks separate from the RMSD endpoint.
    frame = PoseBusters(config="redock", max_workers=0).bust(
        directory / "poses.sdf", directory / "crystal-ligand.sdf", directory / "receptor.pdb")
    if (len(frame) != len(rows) or frame.isna().any().any() or "rmsd_≤_2å" not in frame
            or not {"tetrahedral_chirality", "bond_lengths", "minimum_distance_to_protein",
                    "volume_overlap_with_protein", "internal_energy"} <= set(frame)):
        raise DockingBenchmarkError("PoseBusters 未返回完整的逐构象核查结果。")
    checks = []
    for (key, tests), row in zip(frame.iterrows(), rows, strict=True):
        if key[1] != row["pose_id"]:
            raise DockingBenchmarkError("PoseBusters 与预测构象的顺序不一致。")
        flags = {k: bool(value) for k, value in tests.items()}
        checks.append({"rank": row["rank"], **flags})
        failures = [k for k, passed in flags.items() if k != "rmsd_≤_2å" and not passed]
        valid = not failures
        within = row["rmsd_angstrom"] <= RMSD_THRESHOLD
        row.update(valid=valid, within_2a=within, success=valid and within, failed_checks="|".join(failures))
    _csv(directory / "pose-checks.csv", checks)
    _csv(directory / "poses.csv", rows)


def _run_case(directory, case):
    from rdkit import Chem
    from rdkit.Chem import rdMolAlign

    crystal, ideal, center, sources = _inputs(directory, case)
    start, preparation = _starting_ligand(directory, case, ideal)
    receptor = engine._receptor_pdbqt(directory)
    docked, scores = engine._dock(directory, start, receptor, center, lambda *_: None, "")
    rows = []
    with Chem.SDWriter(str(directory / "poses.sdf")) as writer:
        for rank, (score, conf) in enumerate(zip(scores, docked.GetConformers(), strict=True), start=1):
            # CalcRMS compares in place. A rigid ligand fit would erase translation errors.
            rmsd = rdMolAlign.CalcRMS(docked, crystal, prbId=conf.GetId())
            if not isfinite(rmsd) or rmsd < 0:
                raise DockingBenchmarkError("构象 RMSD 无效。")
            name = f"{case.case_id}_{rank}"
            docked.SetProp("_Name", name)
            docked.SetDoubleProp("VinaScore_kcal_mol", score)
            docked.SetDoubleProp("CrystalHeavyAtomRMSD_A", rmsd)
            writer.write(docked, confId=conf.GetId())
            rows.append({"rank": rank, "pose_id": name, "vina_score_kcal_mol": score, "rmsd_angstrom": rmsd})
    _check_poses(directory, rows)
    first, closest = rows[0], min(rows, key=lambda row: row["rmsd_angstrom"])
    result = {"case_id": case.case_id, "pdb": case.pdb, "ligand": case.ligand, "label": case.label,
              "chain": "A", "auth_seq_id": case.auth_seq_id, "poses": len(rows),
              "top_rmsd_angstrom": first["rmsd_angstrom"], "best_rmsd_angstrom": closest["rmsd_angstrom"],
              "best_pose_rank": closest["rank"], "top1_valid": first["valid"],
              "valid_pose_count": sum(r["valid"] for r in rows),
              "top1_success": first["success"], "best_pose_success": any(r["success"] for r in rows)}
    write_record(directory, {"case": result, "sources": sources, "box_center_angstrom": center,
                             "omitted_incomplete_lys": case.omit_lys, "starting_ligand": preparation, "poses": rows})


def _execute(directory, index, progress):
    # A Vina extension call can monopolise the interpreter. Leave the job heartbeat
    # and cancellation checks in the parent, without changing other jobs' timeout.
    case = CASES[index]
    directory.mkdir()
    message = f"正在核对 {index + 1}/{len(CASES)} · {case.pdb}/{case.ligand}"
    percent = 4 + index * 22
    progress(percent, message)
    args = [sys.executable, "-E", str(Path(__file__).resolve()), "--case", case.pdb]
    deadline = time.monotonic() + 1800
    with subprocess.Popen(args, cwd=directory, stdin=subprocess.DEVNULL) as worker:
        try:
            while True:
                try:
                    code = worker.wait(timeout=5)
                    break
                except subprocess.TimeoutExpired:
                    progress(percent, message)
                    if time.monotonic() > deadline:
                        raise DockingBenchmarkError(f"{case.pdb} 运行超时，未计入任何通过数。")
        finally:
            if worker.poll() is None:
                worker.kill()
                worker.wait()
    if code:
        raise DockingBenchmarkError(f"{case.pdb} 结构准备、对接或构象核查失败，请检查计算主机日志。")
    return json.loads((directory / "run.json").read_text(encoding="utf-8"))


def summarize(records):
    return {"cases": len(records), "pose_limit": POSE_LIMIT, "threshold_angstrom": RMSD_THRESHOLD,
            "valid_top1": sum(r["top1_valid"] for r in records),
            "top1_within_2a": sum(r["top_rmsd_angstrom"] <= RMSD_THRESHOLD for r in records),
            "best_within_2a": sum(r["best_rmsd_angstrom"] <= RMSD_THRESHOLD for r in records),
            "top1_success": sum(r["top1_success"] for r in records),
            "best_pose_success": sum(r["best_pose_success"] for r in records)}


def _plot(directory, details):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator

    fig = Figure(figsize=(7.2, 3.0), layout="constrained")
    FigureCanvasAgg(fig)
    axis, table = fig.subplots(1, 2, width_ratios=(1.85, 1))
    axis.set(title="Deviation from the crystal pose", xlabel="Ligand heavy-atom RMSD (Å)")
    table.set_title("Pose recovery")
    limit = max(RMSD_THRESHOLD, *(row["rmsd_angstrom"] for d in details for row in d["poses"])) * 1.08
    axis.set(xlim=(-.03 * limit, limit), yticks=list(range(len(details))),
             yticklabels=[f"{d['case']['label']}\n{d['case']['pdb']}  ·  {d['case']['ligand']}" for d in details])
    axis.axvspan(0, RMSD_THRESHOLD, color="#e4f2ed", zorder=0)
    axis.axvline(RMSD_THRESHOLD, color="#407665", lw=.9, ls=(0, (3, 2)))
    axis.grid(axis="x")
    axis.tick_params(axis="y", length=0, pad=6)
    axis.xaxis.set_major_locator(MaxNLocator(nbins=6))
    axis.spines[["left", "right", "top"]].set_visible(False)
    table.set_xlim(0, 1)
    table.set_axis_off()
    for panel in axis, table:
        panel.set_ylim(len(details) - .52, -1.12)
        for i in range(len(details)):
            panel.axhline(i - .5, color="#ced7e0", lw=.45)
    axis.text(RMSD_THRESHOLD, -.75, "  2 Å threshold", ha="left", va="center", fontsize=7, color="#245c4c")
    columns = (.16, .51, .85)
    for x, label in zip(columns, ("Rank 1 (Å)", "Min. (Å)", "Valid / n")):
        table.text(x, -.75, label, ha="center", va="center", fontsize=7, fontweight="semibold")
    for i, item in enumerate(details):
        case = item["case"]
        for pose in reversed(item["poses"]):
            first = pose["rank"] == 1
            color = BLUE if first else "#657a91"
            axis.scatter(pose["rmsd_angstrom"], i + (.12 if first else -.12),
                         s=41 if first else 19, marker="D" if first else "o",
                         edgecolors="white" if pose["valid"] else ORANGE,
                         facecolors=color if pose["valid"] else "white", lw=.7, zorder=3)
        labels = (f"{case['top_rmsd_angstrom']:.2f}", f"{case['best_rmsd_angstrom']:.2f}",
                  f"{case['valid_pose_count']} / {case['poses']}")
        for x, label in zip(columns, labels):
            table.text(x, i, label, ha="center", va="center", fontsize=8,
                       color=BLUE if x == columns[0] else INK, fontweight="semibold")
    keys = [Line2D([], [], ls="none", marker=marker, color=color, markersize=4.8, label=label,
                   markerfacecolor="white" if color == ORANGE else color)
            for marker, color, label in (("D", BLUE, "Rank 1"), ("o", "#657a91", "Other poses"),
                                         ("o", ORANGE, "Flagged by PoseBusters"))]
    axis.legend(handles=keys, loc="upper center", bbox_to_anchor=(.5, -.20), ncols=3,
                handletextpad=.35, columnspacing=.95, frameon=False)
    save_figure(fig, directory / "plot.png", directory / "figure.svg", pdf=directory / "figure.pdf")


def _report(directory, records, summary):
    image = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    rows = []
    for case in records:
        pdb = case["pdb"]
        rows.append(f"""<tr><td><a href="https://www.rcsb.org/structure/{pdb}">{pdb}</a> · {case['ligand']}</td>
<td>{case['label']}</td><td>{case['top_rmsd_angstrom']:.2f}</td><td>{case['best_rmsd_angstrom']:.2f}</td>
<td>{case['best_pose_rank']}</td><td>{case['valid_pose_count']} / {case['poses']}</td>
<td>{'Pass' if case['top1_success'] else 'Miss'}</td><td>{'Pass' if case['best_pose_success'] else 'Miss'}</td></tr>""")
    n = summary["cases"]
    (directory / "report.html").write_text(f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Public holo-complex redocking</title>
<style>{REPORT_STYLE}
body{{max-width:920px;margin:2rem auto;padding:0 1rem}}header{{border-top:4px solid #1453a1;padding-top:1.2rem}}
aside{{display:flex;gap:1rem;flex-wrap:wrap}}aside div{{border-left:2px solid #abc4d6;padding:0 1rem}}
strong{{color:#1453a1;font-size:1.4em;display:block}}section{{overflow-x:auto}}table{{width:100%;text-align:right}}
td:first-child,th:first-child,td:nth-child(2),th:nth-child(2){{text-align:left;white-space:nowrap}}
small{{color:#44566a}}@media print{{body{{margin:0}}table{{font-size:8pt}}}}</style>
<header><h1>Public holo-complex redocking</h1>
<aside><div>Rank 1 · primary<strong>{summary['top1_success']} / {n}</strong></div>
<div>Any returned pose<strong>{summary['best_pose_success']} / {n}</strong></div>
<div>Rank 1 · RMSD only<strong>{summary['top1_within_2a']} / {n}</strong></div>
<div>Any pose · RMSD only<strong>{summary['best_within_2a']} / {n}</strong></div></aside></header>
<p><b>Pass criterion</b> · The same pose must have heavy-atom RMSD ≤ {RMSD_THRESHOLD:.1f} Å and pass
all non-RMSD PoseBusters redocking checks. Each structure counts once. The minimum RMSD uses the
known crystal answer and measures sampling, not the ability to select a pose.</p>
<img src="data:image/png;base64,{image}" alt="RMSD for every pose with rank 1 highlighted">
<section><table><thead><tr><th>PDB · ligand</th><th>Target</th><th>First<br>Å</th><th>Min.<br>Å</th>
<th>Min.<br>rank</th><th>Valid<br>of total</th><th>First<br>joint</th><th>Any<br>joint</th></tr></thead>
<tbody>{''.join(rows)}</tbody></table></section>
<p><small>First and minimum distances include flagged poses. Thresholds use unrounded values.
Each case folder contains pose-level metrics, chemical and geometric checks, and the predicted SDF.</small></p>
<h2>Protocol and scope</h2>
<p>Author chain A, major alternative A where present, protein atoms only. Incomplete Lys224 in 2XHT and Lys141 in
3MXF were omitted. The search cube ({engine.BOX_WIDTH:g} Å per side) was centred on the crystal ligand's
heavy-atom centroid in the rigid receptor.</p>
<p>2XHT, 1M17 and 1IEP used CCD ideal coordinates. After a missed pose in 3MXF, we revised the JQ1
starting geometry. We kept the CCD charge (+1) and explicit hydrogens, generated up to {START_COUNT} conformers
with ETKDGv3 (seed {START_SEED}) and selected the lowest-energy converged MMFF94s conformer before docking.
This case informed protocol development. The archive includes the starting ligand for each complex.</p>
<p>Vina used one CPU thread, seed {engine.SEED},
exhaustiveness {engine.EXHAUSTIVENESS} and up to {POSE_LIMIT} poses. RDKit CalcRMS accounts for symmetry
without fitting the ligand. PoseBusters checked the exported poses against the prepared receptor and reference ligand.</p>
<p>These four selected complexes form a small reproducibility panel. The results cannot estimate affinity,
screening accuracy, blind docking or performance on other complexes.</p>
<p><a href="https://doi.org/10.1002/jcc.21334">AutoDock Vina</a> ·
<a href="https://doi.org/10.1021/acs.jcim.0c00025">ETKDG</a> ·
<a href="https://doi.org/10.1039/D3SC04185A">PoseBusters</a> ·
<a href="https://www.rcsb.org/pages/policies">RCSB PDB data</a></p></html>""", encoding="utf-8")


def run_analysis(directory, mode, progress):
    if mode != "demo":
        raise DockingBenchmarkError("重对接基准只支持固定共晶。")
    root = directory / "cases"
    root.mkdir()
    details = [_execute(root / case.case_id, i, progress) for i, case in enumerate(CASES)]
    progress(94, "正在生成逐结构结果和英文报告。")
    records = [detail["case"] for detail in details]
    summary = summarize(records)
    _csv(directory / TABLE, records)
    _plot(directory, details)
    _report(directory, records, summary)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             "summary": summary, "cases": records,
                             "references": {d["case"]["case_id"]: {key: d[key] for key in
                                            ("sources", "box_center_angstrom", "omitted_incomplete_lys", "starting_ligand")}
                                            for d in details},
                             "settings": {"seed": engine.SEED, "exhaustiveness": engine.EXHAUSTIVENESS, "cpu": 1,
                                          "box_width_angstrom": engine.BOX_WIDTH, "pose_limit": POSE_LIMIT,
                                          "rmsd_threshold_angstrom": RMSD_THRESHOLD, "posebusters": "redock",
                                          "ligand_preparation": "CCD ideal; 3MXF/JQ1 ETKDGv3 + MMFF94s"},
                             "versions": {k: version(k) for k in ("bioagent-skills", "vina", "meeko", "rdkit",
                                                                 "posebusters", "gemmi")}})
    with ZipFile(directory / ARCHIVE, "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "plot.png", "figure.svg", "figure.pdf", TABLE, "run.json"):
            archive.write(directory / name, name)
        for path in sorted(root.rglob("*")):
            if path.is_file():
                archive.write(path, path.relative_to(directory).as_posix())
    return list(OUTPUTS)


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] != "--case" or sys.argv[2] not in {case.pdb for case in CASES}:
        raise SystemExit("Internal public benchmark worker only.")
    _run_case(Path.cwd(), next(c for c in CASES if c.pdb == sys.argv[2]))
