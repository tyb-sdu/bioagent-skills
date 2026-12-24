"""Analyze the geometry of a teaching trajectory or an existing local PDB/DCD pair."""

from __future__ import annotations

import base64
import csv
import hashlib
import json
import re
import socket
import struct
import unicodedata
import warnings
from pathlib import Path
from typing import Callable


if __package__:
    from .figure_export import REPORT_STYLE, save_figure
else:
    from figure_export import REPORT_STYLE, save_figure


WORKFLOW_ID = "trajectory-geometry"
DEFAULT_REQUEST = "分析这条教学轨迹，给我一份报告"
OUTPUTS = ("report.html", "metrics.csv", "plot.png", "run.json")
MAX_TOPOLOGY_BYTES = 4 * 1024 * 1024
MAX_TRAJECTORY_BYTES = 12 * 1024 * 1024
MAX_ATOMS = 20_000
MAX_FRAMES = 1_000
LIMITATION = "使用全部匹配原子和第一帧作为参考。自带轨迹需事先处理周期边界并保证分子完整。横轴为帧编号。"


class TrajectoryError(ValueError):
    pass


def describe_workflows() -> list[dict]:
    return [{
        "id": WORKFLOW_ID,
        "title": "已有轨迹几何分析",
        "engine": "MDAnalysis",
        "description": "对已有坐标轨迹计算逐帧 RMSD 和等权几何回转半径。",
        "example_request": DEFAULT_REQUEST,
        "input_modes": ["demo", "pdb-dcd"],
        "outputs": list(OUTPUTS),
    }]


def prepare_plan(request: str, *, custom: bool = False) -> dict:
    if not isinstance(request, str) or not 1 <= len(request.strip()) <= 400:
        raise TrajectoryError("请输入 1 至 400 个字符的分析请求。")
    request = request.strip()
    query = unicodedata.normalize("NFKC", request).casefold()
    has_trajectory = "轨迹" in query or bool(re.search(r"\btrajector(?:y|ies)\b", query))
    has_analysis = bool(re.search(r"分析|计算|报告|绘制|rmsd|回转半径|analy[sz]|report|plot", query))
    other_work = bool(re.search(
        r"对接|生成轨迹|合成轨迹|(?:运行|启动|执行|做一次).{0,12}模拟|"
        r"预测结构|多肽设计|蛋白设计|自由能|rmsf|docking|\bsimulate\b|"
        r"\b(?:run|start|perform)\s+(?:(?:a|an|md|molecular|dynamics)\s+){0,4}simulation\b|"
        r"generate\s+(?:a\s+)?trajectory|free energy",
        query,
    ))
    if not (has_trajectory and has_analysis) or other_work:
        raise TrajectoryError(f"当前入口支持已有轨迹的 RMSD 和几何回转半径分析。可以输入「{DEFAULT_REQUEST}」。")
    explicit_demo = bool(re.search(r"教学|示例|演示|\bdemo\b|\bsample\b|\btutorial\b", query))
    explicit_local = bool(re.search(r"我的|本机|本地|上传|自带|\bmy\b|\blocal\b|\bupload", query))
    if custom and explicit_demo:
        raise TrajectoryError("请求指定了教学轨迹。请改选教学示例，或把请求改为「分析这条已有轨迹」。")
    if not custom and explicit_local:
        raise TrajectoryError("请在本机页面选取一份 PDB 和一份 DCD，再生成分析计划。")
    workflow = describe_workflows()[0]
    return {
        "id": workflow["id"], "title": workflow["title"], "engine": workflow["engine"],
        "request": request, "input_mode": "pdb-dcd" if custom else "demo", "outputs": list(OUTPUTS),
        "method": "全部匹配原子等权计算，每帧刚体对齐至第一帧后计算 RMSD，并计算几何回转半径。",
        "input_summary": "本机选取的 PDB 与 DCD" if custom else "内置教学坐标（6 个点、60 帧）",
        "limitations": LIMITATION,
        "compute": "计算主机 CPU",
    }


def require_analysis_dependencies() -> None:
    try:
        import MDAnalysis
        import matplotlib
        import numpy
    except (ImportError, OSError) as exc:
        raise TrajectoryError('缺少可用的轨迹分析依赖。请用 Python 3.12 在独立环境中运行 python -m pip install ".[trajectory]"。') from exc


def _demo_universe(mda, np):
    base = np.array([[1, 1, 0], [2, -1, 0], [-1, 2, 1], [-2, -2, 1], [0, 0, -2], [0, 1, 2]], dtype=float)
    frames = []
    for angle in np.linspace(0, 2 * np.pi, 60):
        frame = base.copy()
        frame[:, 0] *= 1 + 0.2 * np.sin(angle)
        c, s = np.cos(angle), np.sin(angle)
        rotation = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        frames.append(frame @ rotation + [angle, 0.4 * angle, 0])
    universe = mda.Universe.empty(len(base))
    universe.load_new(np.asarray(frames, dtype=np.float32), order="fac")
    return universe


def _bounded_dcd(path: Path) -> int:
    """Check the standard DCD record header before passing the file to MDAnalysis."""
    size = path.stat().st_size
    if not 1 <= size <= MAX_TRAJECTORY_BYTES:
        raise TrajectoryError("DCD 文件须小于等于 12 MiB 且包含坐标。")
    with path.open("rb") as stream:
        header = stream.read(96)
        if len(header) != 96 or header[4:8] != b"CORD":
            raise TrajectoryError("文件没有受支持的 DCD 坐标头。")
        marker = header[:4]
        if marker == b"\x54\0\0\0":
            endian = "<"
        elif marker == b"\0\0\0\x54":
            endian = ">"
        else:
            raise TrajectoryError("DCD 需要标准的 32 位记录标记。")
        frame_hint = struct.unpack_from(endian + "i", header, 8)[0]
        title_length = struct.unpack_from(endian + "i", header, 92)[0]
        if header[88:92] != marker or not 4 <= title_length <= size - 112 or not 0 <= frame_hint <= MAX_FRAMES:
            raise TrajectoryError("DCD 头无效或帧数超出首版上限（1,000 帧）。")
        stream.seek(96 + title_length)
        title_end, atom_length, n_atoms, atom_end = struct.unpack(endian + "iiii", stream.read(16))
        if (title_end, atom_length, atom_end) != (title_length, 4, 4) or not 3 <= n_atoms <= MAX_ATOMS:
            raise TrajectoryError("DCD 原子记录无效或超出首版范围（3 至 20,000 个原子）。")
    return n_atoms


def _local_universe(job_dir: Path, mda):
    topology, trajectory = job_dir / "input.pdb", job_dir / "input.dcd"
    try:
        n_atoms = _bounded_dcd(trajectory)
        if not 1 <= topology.stat().st_size <= MAX_TOPOLOGY_BYTES:
            raise TrajectoryError("PDB 文件须小于等于 4 MiB 且包含坐标。")
        raw = topology.read_bytes()
        lines = raw.splitlines()
        if sum(line.startswith(b"MODEL ") for line in lines) > 1:
            raise TrajectoryError("请选择单模型 PDB 作为拓扑文件。")
        if sum(line.startswith((b"ATOM  ", b"HETATM")) for line in lines) != n_atoms:
            raise TrajectoryError("PDB 与 DCD 的原子数不一致。请选取原子数及排序一致的文件。")
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=DeprecationWarning, module=r"MDAnalysis\.coordinates\.DCD")
            universe = mda.Universe(str(topology), str(trajectory), topology_format="PDB", format="DCD")
    except TrajectoryError:
        raise
    except (OSError, ValueError, EOFError, IndexError, struct.error, OverflowError) as exc:
        raise TrajectoryError("无法读取 PDB/DCD。请检查文件格式，以及两者是否来自同一组原子。") from exc
    return universe, {"pdb": hashlib.sha256(raw).hexdigest(), "dcd": hashlib.sha256(trajectory.read_bytes()).hexdigest()}


def _geometry(positions, reference, np) -> tuple[float, float]:
    centered = positions - positions.mean(axis=0)
    left, _, right = np.linalg.svd(centered.T @ reference)
    if np.linalg.det(left @ right) < 0:
        left[:, -1] *= -1
    displacement = centered @ (left @ right) - reference
    rmsd = np.sqrt(np.mean(np.sum(displacement ** 2, axis=1)))
    gyration = np.sqrt(np.mean(np.sum(centered ** 2, axis=1)))
    return float(rmsd), float(gyration)


def _write_plot(path: Path, rows: list[tuple[int, float, float]]) -> None:
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    frames, rmsd, gyration = zip(*rows)
    figure = Figure(figsize=(8, 4.5), layout="constrained")
    FigureCanvasAgg(figure)
    axes = figure.subplots(2, 1, sharex=True)
    for axis, values, label, color in zip(axes, (rmsd, gyration), ("RMSD (Å)", "Radius of gyration (Å)"), ("#127b73", "#2c5a91")):
        axis.plot(frames, values, color=color, linewidth=2)
        axis.set_ylabel(label)
        axis.grid(alpha=0.22)
    axes[-1].set_xlabel("Frame index (0-based)")
    save_figure(figure, path)


def _write_report(job_dir: Path, rows: list[tuple[int, float, float]], metadata: dict) -> None:
    last_frame, last_rmsd, last_gyration = rows[-1]
    png = base64.b64encode((job_dir / "plot.png").read_bytes()).decode("ascii")
    display_input = "教学坐标" if metadata["input_mode"] == "demo" else "本机 PDB 与 DCD"
    report = f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>轨迹几何分析报告</title><style>
body {{font: 16px/1.65 system-ui, sans-serif; max-width: 52rem; margin: 2rem auto; padding: 0 1rem; color: #17313a;}}
h1 {{margin-bottom: 0.3rem;}} img {{max-width: 100%; height: auto;}} dt {{font-weight: 700;}} dd {{margin-bottom: 0.65rem;}}
{REPORT_STYLE}</style><main><h1>轨迹几何分析报告</h1>
<p>{display_input} · {metadata['frames']} 帧 · {metadata['atoms']} 个原子或坐标点</p>
<img src="data:image/png;base64,{png}" alt="逐帧 RMSD 和等权几何回转半径折线图">
<dl><dt>第 {last_frame} 帧 RMSD</dt><dd>{last_rmsd:.4f} Å</dd>
<dt>第 {last_frame} 帧几何回转半径</dt><dd>{last_gyration:.4f} Å</dd></dl>
<h2>计算方法</h2><p>全部匹配原子等权。每帧以最小平方偏差刚体对齐第一帧，随后计算 RMSD。
几何回转半径为各坐标到几何中心距离的均方根。{LIMITATION}</p>
<p>坐标由 MDAnalysis {metadata['versions']['MDAnalysis']} 读取。逐帧数据和运行记录可单独下载。</p>
</main></html>\n"""
    (job_dir / "report.html").write_text(report, encoding="utf-8")


def run_analysis(job_dir: Path, mode: str, progress: Callable[[int, str], None]) -> list[str]:
    require_analysis_dependencies()
    import MDAnalysis as mda
    import matplotlib
    import numpy as np

    progress(5, "读取轨迹和拓扑")
    if mode == "demo":
        universe, hashes = _demo_universe(mda, np), {}
    elif mode == "pdb-dcd":
        universe, hashes = _local_universe(job_dir, mda)
    else:
        raise TrajectoryError("未知的轨迹来源。")

    rows = []
    with universe.trajectory as trajectory:
        n_atoms, n_frames = universe.atoms.n_atoms, len(trajectory)
        if not 3 <= n_atoms <= MAX_ATOMS or not 2 <= n_frames <= MAX_FRAMES:
            raise TrajectoryError("首版要求 3 至 20,000 个原子、2 至 1,000 帧。")
        reference = None
        for frame in trajectory:
            positions = np.asarray(frame.positions, dtype=np.float64)
            if not np.all(np.isfinite(positions)):
                raise TrajectoryError("轨迹包含非有限坐标，无法计算几何指标。")
            if reference is None:
                reference = positions - positions.mean(axis=0)
            rows.append((frame.frame, *_geometry(positions, reference, np)))
            if frame.frame % max(1, n_frames // 20) == 0:
                progress(10 + 75 * (frame.frame + 1) // n_frames, f"已分析 {frame.frame + 1}/{n_frames} 帧")

    progress(88, "生成报告和图表")
    with (job_dir / "metrics.csv").open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["frame", "rmsd_angstrom", "geometric_radius_angstrom"])
        writer.writerows((frame, f"{rmsd:.8f}", f"{radius:.8f}") for frame, rmsd, radius in rows)
    metadata = {
        "workflow": WORKFLOW_ID, "workflow_version": 1, "input_mode": mode,
        "atoms": n_atoms, "frames": n_frames, "reference_frame": 0, "weighting": "uniform", "length_unit": "angstrom",
        "periodic_boundary_processing": False, "input_sha256": hashes,
        "compute_host": socket.gethostname(),
        "summary": {
            "mean_rmsd_angstrom": sum(row[1] for row in rows) / len(rows),
            "max_rmsd_angstrom": max(row[1] for row in rows),
            "mean_geometric_radius_angstrom": sum(row[2] for row in rows) / len(rows),
        },
        "versions": {"MDAnalysis": mda.__version__, "numpy": np.__version__, "matplotlib": matplotlib.__version__},
    }
    _write_plot(job_dir / "plot.png", rows)
    _write_report(job_dir, rows, metadata)
    (job_dir / "run.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    progress(98, "报告和文件已生成")
    return list(OUTPUTS)
