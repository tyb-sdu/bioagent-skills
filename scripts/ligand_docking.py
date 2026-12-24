"""Uploaded small-molecule docking against the human Hsp90α N-terminal domain."""

import base64
from hashlib import sha256
from importlib.metadata import version
from io import BytesIO
from math import dist, isfinite
from pathlib import Path
import re
import socket
from subprocess import TimeoutExpired
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import BLUE, INK, REPORT_STYLE, save_figure
    from . import hsp90_case as hsp90
    from .public_source import write_record
else:
    from figure_export import BLUE, INK, REPORT_STYLE, save_figure
    import hsp90_case as hsp90
    from public_source import write_record


WORKFLOW_ID = "human-hsp90-ligand-docking"
TITLE = "人源 Hsp90 · 上传结构与小分子对接"
DEFAULT_REQUEST = "分析上传的人源 Hsp90 结构与小分子的接触并预测结合构象"
TARGET = "human Hsp90 alpha N-terminal domain"
ARCHIVE = "hsp90-ligand-docking.zip"
POSES = "predicted-poses.sdf"
OUTPUTS = ("report.html", "plot.png", POSES, ARCHIVE, "run.json")
PROTEIN_UPLOAD, LIGAND_UPLOAD = "upload-protein.pdb", "upload-ligand.sdf"
MAX_PROTEIN, MAX_LIGAND = 512 * 1024, 128 * 1024
FIRST_RESIDUE, LAST_RESIDUE = 12, 223
RESIDUES = LAST_RESIDUE - FIRST_RESIDUE + 1
METHOD = "校验上传受体并将 2XHT 结合口袋映射到其坐标系，在固定口袋运行 Vina，汇总输入构象和最高排名姿势的重原子接触。"
LIMITS = "支持人源 Hsp90α N 端 12–223 单链 PDB 和单个 3D 小分子 SDF。上传者声明同坐标系时统计输入构象接触。Vina 分值用于姿势排序。"
require_analysis_dependencies = hsp90.require_analysis_dependencies
CONTACT_COLUMNS = ("chain", "residue_number", "residue_name", "protein_atom", "ligand_atom",
                   "min_distance_angstrom", "heavy_atom_pairs", "polar_proximity_pairs")


class DockingInputError(ValueError):
    """An uploaded receptor or ligand falls outside the supported inputs."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "Meeko / AutoDock Vina / RDKit",
             "input_modes": ["custom"], "outputs": list(OUTPUTS), "description": METHOD}]


def text_upload(text, limit, kind):
    if not isinstance(text, str) or not 0 < len(text) <= limit or not text.isascii():
        raise DockingInputError(f"请提交有效的 {kind} 文本，最多 {limit // 1024} KiB，使用 ASCII 编码。")
    return text.encode("ascii")


def prepare_plan(request, *, protein, ligand, shared_frame):
    for upload, limit, kind in ((protein, MAX_PROTEIN, "PDB"), (ligand, MAX_LIGAND, "SDF")):
        if not isinstance(upload, bytes) or not 0 < len(upload) <= limit or not upload.isascii() or b"\x00" in upload:
            raise DockingInputError(f"请上传有效的 {kind} 文件，最多 {limit // 1024} KiB，使用 ASCII 编码。")
    if type(shared_frame) is not bool:
        raise DockingInputError("同坐标系选项须为布尔值。")
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "Meeko / AutoDock Vina / RDKit", "request": request,
            "input_mode": "custom", "outputs": list(OUTPUTS), "method": METHOD, "limitations": LIMITS,
            "input_summary": "上传单链 PDB 和单个 3D SDF · " + ("输入坐标系一致" if shared_frame else "只分析预测接触"),
            "shared_frame": shared_frame, "compute": "计算主机 CPU"}


def _read_receptor(text):
    residues = {}
    chain = None
    if sum(row.startswith("MODEL ") for row in text.splitlines()) > 1:
        raise DockingInputError("PDB 只支持单个结构模型。")
    for line in text.splitlines():
        if not line.startswith("ATOM  "):
            continue
        if len(line) < 78 or line[16] != " " or line[26] != " ":
            raise DockingInputError("PDB 的 ATOM 记录需包含元素列，且使用单一构象和无插入码的残基编号。")
        try:
            atom = hsp90._atom(line)
            number = int(atom.residue[1])
        except ValueError as error:
            raise DockingInputError("PDB 原子坐标或残基编号无效。") from error
        if chain is None:
            chain = atom.residue[0]
        if chain != atom.residue[0]:
            raise DockingInputError("请在 PDB 中保留单条人源 Hsp90α N 端链。")
        if not re.fullmatch(r"[A-Z]{3}", atom.residue[2]):
            raise DockingInputError("PDB 残基名称无效。")
        name, atoms = residues.setdefault(number, (atom.residue[2], {}))
        if (name != atom.residue[2] or atom.name in atoms
                or not all(-999.999 <= value <= 9_000 for value in atom.position)):
            raise DockingInputError("PDB 有重复原子、不一致的残基名或无效坐标。")
        if atom.element not in ("H", "D") and atom.name != "OXT":
            atoms[atom.name] = atom
    if not residues:
        raise DockingInputError("PDB 中找不到受体 ATOM 记录。")
    return [(number, *residues[number]) for number in sorted(residues)]


def _prepare_receptor(directory: Path, raw: bytes):
    import numpy as np

    reference_text = (hsp90.DATA_DIR / "2xht.pdb").read_text(encoding="ascii")
    reference = _read_receptor(reference_text)[:-1]  # The final Lys224 is incomplete in 2XHT.
    uploaded = _read_receptor(raw.decode("ascii"))
    if (len(uploaded) == RESIDUES + 1 and uploaded[-1][1] == "LYS"
            and uploaded[-1][0] == uploaded[-2][0] + 1):
        uploaded = uploaded[:-1]
    if [name for _, name, _ in uploaded] != [name for _, name, _ in reference]:
        raise DockingInputError("受体须与人源 Hsp90α N 端 12–223 残基序列一致。请截取该完整单链区段。")

    mobile_ca, reference_ca, mobile_heavy, reference_heavy, receptor, lines = [], [], [], [], [], []
    for (number, residue, expected), (_, _, actual) in zip(reference, uploaded, strict=True):
        if set(actual) != set(expected) or any(actual[name].element != atom.element for name, atom in expected.items()):
            raise DockingInputError(f"受体的 Hsp90α 第 {number} 位残基重原子不全，或原子名称、元素与标准结构不符。")
        reference_ca.append(expected["CA"].position)
        mobile_ca.append(actual["CA"].position)
        for name, atom in expected.items():
            pos = actual[name].position
            reference_heavy.append(atom.position)
            mobile_heavy.append(pos)
            receptor.append(hsp90.Atom(name, atom.element, pos, ("A", str(number), residue)))
            x, y, z = pos
            serial = len(receptor)
            atom_field = f" {name:<3}" if len(name) < 4 else name
            lines.append(f"ATOM  {serial:5d} {atom_field} {residue} A{number:4d}    "
                         f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {atom.element:>2}")

    # Superpose the pinned reference onto the uploaded frame. Match the fold and atom inventory
    # before using the uploaded geometry for preparation or docking.
    ref, mob = np.asarray(reference_ca), np.asarray(mobile_ca)
    ref_center, mob_center = ref.mean(axis=0), mob.mean(axis=0)
    left, _, right = np.linalg.svd((ref - ref_center).T @ (mob - mob_center))
    left[:, -1] *= np.sign(np.linalg.det(left @ right))
    rotation = left @ right

    def align(points):
        return (np.asarray(points) - ref_center) @ rotation + mob_center

    ca_rmsd = float(np.sqrt(np.mean(np.sum((align(ref) - mob) ** 2, axis=1))))
    deviations = np.linalg.norm(align(reference_heavy) - mobile_heavy, axis=1)
    if ca_rmsd > 3 or np.sqrt(np.mean(deviations ** 2)) > 4 or np.max(deviations) > 15:
        raise DockingInputError("上传受体无法与 2XHT 的人源 Hsp90α N 端构象匹配。")
    pocket = [hsp90._atom(line).position for line in reference_text.splitlines()
              if line.startswith("HETATM") and line[17:27] == "C0Y A1224 " and line[76:78].strip() != "H"]
    center = tuple(float(value) for value in align(np.mean(pocket, axis=0)))
    if any(abs(value) > 9_000 for value in center) or min(dist(center, atom.position) for atom in receptor) > 6:
        raise DockingInputError("无法在上传受体的坐标系内定位 2XHT 对应的结合口袋。")
    (directory / "receptor.pdb").write_text("\n".join([*lines, "TER", "END", ""]), encoding="ascii")
    return receptor, center, ca_rmsd


def _read_ligand(raw):
    from rdkit import Chem

    records = raw.split(b"$$$$")
    if len(records) != 2 or records[1].strip() or not records[0].strip():
        raise DockingInputError("请上传仅含一个分子、以 $$$$ 结束的 3D SDF 文件。")
    supplier = Chem.ForwardSDMolSupplier(BytesIO(raw), removeHs=True, strictParsing=True)
    mol = next(supplier, None)
    if (mol is None or len(Chem.GetMolFrags(mol)) != 1 or not 5 <= mol.GetNumHeavyAtoms() <= 50
            or mol.GetNumAtoms() != mol.GetNumHeavyAtoms()
            or any(atom.GetAtomicNum() not in (5, 6, 7, 8, 9, 15, 16, 17, 35, 53)
                   or atom.GetNumRadicalElectrons() or abs(atom.GetFormalCharge()) > 1 for atom in mol.GetAtoms())
            or any(bond.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE,
                                              Chem.BondType.TRIPLE, Chem.BondType.AROMATIC) for bond in mol.GetBonds())):
        raise DockingInputError("SDF 须包含一种有明确成键关系的小分子，不含盐或金属，且含有 5–50 个重原子。")
    if mol.GetNumConformers() != 1 or not mol.GetConformer().Is3D():
        raise DockingInputError("SDF 需要一个带三维坐标的构象。")
    points = mol.GetConformer().GetPositions()
    if (not all(isfinite(value) and abs(value) <= 9_000 for point in points for value in point)
            or any(not 0.65 <= dist(points[bond.GetBeginAtomIdx()], points[bond.GetEndAtomIdx()]) <= 3.0
                   for bond in mol.GetBonds())):
        raise DockingInputError("SDF 的三维坐标或成键原子间距无效。")
    for name in mol.GetPropNames(includePrivate=True):
        mol.ClearProp(name)
    mol.SetProp("_Name", "Uploaded ligand")
    return mol


def _pose_atoms(molecule, conformer):
    return [hsp90.Atom(f"{atom.GetSymbol()}{atom.GetIdx() + 1}", atom.GetSymbol().upper(), tuple(point), ())
            for atom, point in zip(molecule.GetAtoms(), conformer.GetPositions(), strict=True)]


def _contact_table(contacts):
    if not contacts:
        return ""
    rows = "".join(f"<tr><td>{chain}:{residue}{number}</td><td>{a}–{b}</td><td>{distance:.2f}</td>"
                   f"<td>{pairs}</td><td>{polar}</td></tr>"
                   for chain, number, residue, a, b, distance, pairs, polar in contacts)
    return ("<table><thead><tr><th>残基</th><th>最近原子对</th><th>距离 Å</th>"
            "<th>接触对数</th><th>极性近邻对数</th></tr></thead>" + f"<tbody>{rows}</tbody></table>")


def _report(directory, scores, input_contacts, top_contacts):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    rank = list(range(1, len(scores) + 1))
    fig = Figure(figsize=(7.2, 3.6), layout="constrained")
    FigureCanvasAgg(fig)
    axis, contacts = fig.subplots(1, 2, width_ratios=(1, 1.1))
    if len(rank) > 1:
        axis.scatter(rank[1:], scores[1:], color="#526882", s=32)
    axis.scatter(rank[0], scores[0], color=BLUE, s=54, marker="D")
    axis.set(xticks=rank, xlabel="Pose rank", ylabel="Vina score (kcal/mol)", title="Human Hsp90α · predicted poses")
    axis.margins(.13)
    axis.grid(axis="y")
    contacts.set_title("Rank 1 · nearest contacts")
    subset = top_contacts[:10]
    if subset:
        labels = [f"{chain}  {residue}{number}" for chain, number, residue, *_ in subset]
        for i, row in enumerate(subset):
            distance = row[5]
            contacts.hlines(i, 0, distance, color="#92b5ce", linewidth=1.6)
            contacts.scatter(distance, i, color=BLUE, s=24, zorder=3)
            contacts.annotate(f"{distance:.2f}", (distance, i), xytext=(6, 0), textcoords="offset points",
                              fontsize=7, color=INK, va="center")
        contacts.set(yticks=range(len(subset)), yticklabels=labels, ylim=(len(subset) - .5, -.5),
                     xlim=(0, 1.22 * hsp90.CONTACT_CUTOFF), xlabel="Minimum heavy-atom distance (Å)")
        contacts.tick_params(axis="y", length=0)
    else:
        contacts.text(.5, .5, "No contacts within the cutoff", ha="center", va="center", transform=contacts.transAxes)
        contacts.set_axis_off()
    save_figure(fig, directory / "plot.png")

    image = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    table = "".join(f"<tr><td>{i}</td><td>{score:.3f}</td></tr>" for i, score in zip(rank, scores, strict=True))
    input_text = ("未声明输入坐标系一致，因此只统计预测姿势的接触。" if input_contacts is None else
                  f"输入构象与 {len(input_contacts)} 个受体残基有重原子接触，依据上传坐标。")
    (directory / "report.html").write_text(f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{TITLE}</title>
<style>body{{font:16px/1.6 system-ui,sans-serif;max-width:800px;margin:32px auto;padding:0 16px;color:#193442}}
img{{max-width:100%}}table{{border-collapse:collapse}}
th,td{{border-bottom:1px solid #ccd4dd;padding:.35rem .8rem;text-align:left}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><p>将公开 2XHT 的结合口袋映射到上传受体，使用刚性受体预测 {len(scores)} 个构象。</p>
<h2>输入构象接触</h2><p>{input_text}</p>{_contact_table(input_contacts)}
<h2>最高排名姿势接触</h2><p>{len(top_contacts)} 个残基与最高排名姿势有重原子接触。</p>{_contact_table(top_contacts)}
<p>重原子接触阈值为 {hsp90.CONTACT_CUTOFF:g} Å，N/O 间极性近邻阈值为 {hsp90.POLAR_CUTOFF:g} Å。
氢键需要另行核对供受体和角度。结果包包含逐残基表，编号采用 2XHT 链 A。</p>
<h2>预测构象排名</h2><img src="data:image/png;base64,{image}" alt="构象排名与 Vina 分值">
<table><thead><tr><th>排名</th><th>Vina 分值 kcal/mol</th></tr></thead><tbody>{table}</tbody></table>
<p>分值用于预测构象排序。实验亲和力和姿势准确度需要独立实验数据。SDF 保持上传受体坐标系。</p>
<p><a href="{hsp90.ENTRY}">RCSB 2XHT</a> · <a href="https://autodock-vina.readthedocs.io/en/latest/docking_basic.html">Vina 对接说明</a></p></html>""",
                                          encoding="utf-8")


def run_analysis(directory, mode, progress, *, shared_frame):
    if mode != "custom":
        raise DockingInputError("请上传受体和配体文件。")
    require_analysis_dependencies()
    from rdkit import Chem

    progress(10, "正在校验人源 Hsp90α 受体与 3D 小分子。")
    raw_protein, raw_ligand = ((directory / name).read_bytes() for name in (PROTEIN_UPLOAD, LIGAND_UPLOAD))
    receptor, center, ca_rmsd = _prepare_receptor(directory, raw_protein)
    ligand = _read_ligand(raw_ligand)
    ligand_atoms = _pose_atoms(ligand, ligand.GetConformer())
    input_contacts = hsp90._contacts(ligand_atoms, receptor) if shared_frame else None

    progress(31, "正在准备受体和配体，并将 2XHT 口袋映射到受体坐标系。")
    try:
        prepared = hsp90._receptor_pdbqt(directory, show_details=False)
        poses, scores = hsp90._dock(directory, Chem.AddHs(ligand, addCoords=True), prepared, center, progress,
                                   "正在计算上传配体在 Hsp90 口袋内的预测姿势。")
    except (ValueError, RuntimeError, TimeoutExpired) as error:
        raise DockingInputError("受体或配体参数化或对接失败。请核对结构质量和配体成键及电荷。") from error

    progress(84, "正在生成接触表、构象和报告。")
    top_contacts = hsp90._contacts(_pose_atoms(poses, poses.GetConformer()), receptor)
    summary = {"poses": len(scores), "top_score_kcal_mol": scores[0], "top_contact_residues": len(top_contacts),
               "input_contact_residues": None if input_contacts is None else len(input_contacts)}

    with Chem.SDWriter(str(directory / POSES)) as writer:
        writer.SetProps(["PoseRank", "VinaScore_kcal_mol"])
        for rank, (pose, score) in enumerate(zip(poses.GetConformers(), scores, strict=True), start=1):
            if not all(isfinite(value) for point in pose.GetPositions() for value in point):
                raise DockingInputError("对接生成了无效坐标。")
            poses.SetProp("_Name", f"Predicted pose {rank}")
            poses.SetIntProp("PoseRank", rank)
            poses.SetDoubleProp("VinaScore_kcal_mol", score)
            writer.write(poses, confId=pose.GetId())
    with Chem.SDWriter(str(directory / "input-ligand.sdf")) as writer:
        writer.write(ligand)
    contact_tables = [("top-pose-contacts.tsv", top_contacts)]
    if input_contacts is not None:
        contact_tables.append(("input-contacts.tsv", input_contacts))
    for name, rows in contact_tables:
        hsp90._write_tsv(directory / name, CONTACT_COLUMNS, ((*r[:5], f"{r[5]:.6f}", *r[6:]) for r in rows))
    hsp90._write_tsv(directory / "poses.tsv", ("rank", "vina_score_kcal_mol"), enumerate(scores, start=1))
    _report(directory, scores, input_contacts, top_contacts)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             "target": TARGET, "reference": hsp90.ENTRY, "receptor_ca_rmsd_angstrom": ca_rmsd,
                             "summary": summary, "shared_frame": shared_frame,
                             "input_sha256": {PROTEIN_UPLOAD: sha256(raw_protein).hexdigest(),
                                              LIGAND_UPLOAD: sha256(raw_ligand).hexdigest()},
                             "settings": {"seed": hsp90.SEED, "cpu": 1, "exhaustiveness": hsp90.EXHAUSTIVENESS,
                                          "box_center_angstrom": center, "box_width_angstrom": hsp90.BOX_WIDTH,
                                          "contact_cutoff_angstrom": hsp90.CONTACT_CUTOFF,
                                          "polar_cutoff_angstrom": hsp90.POLAR_CUTOFF},
                             "versions": {name: version(name) for name in ("vina", "meeko", "rdkit")}})
    with ZipFile(directory / ARCHIVE, "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "plot.png", "run.json", POSES, "poses.tsv", "receptor.pdb", "input-ligand.sdf",
                     "prepared.pdbqt", "docked-poses.pdbqt", *(name for name, _ in contact_tables)):
            archive.write(directory / name, name)
    return list(OUTPUTS)
