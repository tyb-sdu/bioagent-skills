"""Descriptive quality control for an existing feature-by-sample count matrix."""

from __future__ import annotations

import base64
import csv
import hashlib
import html
import io
import json
import re
import socket
import unicodedata
from pathlib import Path
from typing import Callable


if __package__:
    from .figure_export import REPORT_STYLE, save_figure
else:
    from figure_export import REPORT_STYLE, save_figure


WORKFLOW_ID = "expression-matrix-qc"
DEFAULT_REQUEST = "质控这份教学表达计数矩阵，给我一份报告"
OUTPUTS = ("report.html", "metrics.csv", "similarity.csv", "plot.png", "run.json")
MAX_MATRIX_BYTES = 4 * 1024 * 1024
MAX_SAMPLES = 64
MAX_FEATURES = 50_000
MAX_CELLS = 1_000_000
MAX_COUNT = 1_000_000_000
METHOD = "按样本计算总计数、非零特征数和零值比例，并以 log1p(CPM) 计算样本间 Pearson 相关。"
LIMITS = "此报告用于描述性质控。零计数样本和归一化后恒定的样本没有可定义的相关系数。"
DEMO = (
    "feature_id\tDemo_A1\tDemo_A2\tDemo_B1\tDemo_B2\n"
    "Feature_01\t301\t280\t80\t88\n"
    "Feature_02\t140\t136\t21\t26\n"
    "Feature_03\t2\t4\t297\t278\n"
    "Feature_04\t19\t21\t151\t145\n"
    "Feature_05\t60\t57\t49\t46\n"
    "Feature_06\t0\t0\t33\t38\n"
    "Feature_07\t88\t96\t82\t90\n"
    "Feature_08\t36\t30\t4\t3\n"
    "Feature_09\t0\t1\t0\t0\n"
    "Feature_10\t7\t8\t5\t5\n"
    "Feature_11\t21\t18\t0\t1\n"
    "Feature_12\t4\t6\t46\t43\n"
).encode("utf-8")


class ExpressionError(ValueError):
    pass


def describe_workflows() -> list[dict]:
    return [{
        "id": WORKFLOW_ID,
        "title": "表达计数矩阵质控",
        "engine": "NumPy",
        "description": METHOD,
        "example_request": DEFAULT_REQUEST,
        "input_modes": ["demo", "counts-tsv"],
        "outputs": list(OUTPUTS),
    }]


def prepare_plan(request: str, *, custom: bool = False) -> dict:
    if not isinstance(request, str) or not 1 <= len(request.strip()) <= 400:
        raise ExpressionError("请输入 1 至 400 个字符的表达计数质控请求。")
    request = request.strip()
    query = unicodedata.normalize("NFKC", request).casefold()
    matrix = re.search(r"表达|计数矩阵|\b(?:expression|counts?)\b", query)
    qc = re.search(r"质控|质量|概览|报告|样本相关|\b(?:qc|quality|report|correlation)\b", query)
    other = re.search(r"差异表达|富集|测序读段|序列|轨迹|诊断|\b(?:differential|enrichment|fastq|trajectory|diagnos\w*)\b", query)
    if not (matrix and qc) or other:
        raise ExpressionError(f"当前工作流支持表达计数矩阵的描述性质控。可以输入「{DEFAULT_REQUEST}」。")
    demo = re.search(r"教学|示例|演示|\b(?:demo|example|tutorial)\b", query)
    local = re.search(r"我的|上传|自带|本地|本机|\b(?:my|upload|local)\b", query)
    if custom and demo:
        raise ExpressionError("已选取本机 TSV，请将请求改为「质控这份表达计数矩阵」。")
    if not custom and local:
        raise ExpressionError("请先在网页选择自己的表达计数 TSV，或者改用内置教学矩阵。")
    return {
        "id": WORKFLOW_ID, "title": "表达计数矩阵质控", "engine": "NumPy", "request": request,
        "input_mode": "counts-tsv" if custom else "demo", "outputs": list(OUTPUTS), "method": METHOD,
        "input_summary": "用户选取的表达计数 TSV" if custom else "内置教学计数（4 个样本、12 个特征）",
        "limitations": LIMITS, "compute": "计算主机 CPU",
    }


def require_analysis_dependencies() -> None:
    try:
        import matplotlib
        import numpy
    except (ImportError, OSError) as exc:
        raise ExpressionError('计算主机缺少质控依赖。请在独立环境中安装 ".[expression]"。') from exc


def read_counts(raw: bytes) -> tuple[list[str], list[list[int]]]:
    labels, _, values = read_labeled_counts(raw)
    return labels, values


def read_labeled_counts(raw: bytes) -> tuple[list[str], list[str], list[list[int]]]:
    if not 0 < len(raw) <= MAX_MATRIX_BYTES:
        raise ExpressionError("表达计数 TSV 必须非空，且不超过 4 MiB。")
    try:
        stream = io.StringIO(raw.decode("utf-8-sig"), newline=None)
    except UnicodeError as exc:
        raise ExpressionError("请选择 UTF-8 编码的 TSV。") from exc
    header = stream.readline().rstrip("\n").split("\t")
    labels = header[1:]
    if header[0] != "feature_id" or not 2 <= len(labels) <= MAX_SAMPLES:
        raise ExpressionError("首列必须是 feature_id，后面须有 2 至 64 个样本列。")
    if len(set(labels)) != len(labels) or any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}", label) for label in labels):
        raise ExpressionError("样本名应唯一，以字母或数字开头，可使用字母、数字、点、下划线和连字符（最多 64 个字符）。")
    row_limit = min(MAX_FEATURES, MAX_CELLS // len(labels))
    features = set()
    ordered_features = []
    values = []
    for line_no, line in enumerate(stream, start=2):
        cells = line.rstrip("\n").split("\t")
        feature = cells[0]
        if len(values) >= row_limit:
            raise ExpressionError("TSV 超出首版上限（50,000 个特征且总计不超过 1,000,000 个计数）。")
        if len(cells) != len(header) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,95}", feature) or feature in features:
            raise ExpressionError(f"第 {line_no} 行的列数或特征编号无效，特征编号应唯一。")
        if any(not re.fullmatch(r"[0-9]{1,10}", value) for value in cells[1:]):
            raise ExpressionError(f"第 {line_no} 行包含非整数、空值或负数，请输入原始非负整数计数。")
        counts = [int(value) for value in cells[1:]]
        if any(count > MAX_COUNT for count in counts):
            raise ExpressionError(f"第 {line_no} 行有计数超过单元格上限（10 亿）。")
        features.add(feature)
        ordered_features.append(feature)
        values.append(counts)
    if len(values) < 2:
        raise ExpressionError("TSV 至少需要 2 个特征行。")
    return labels, ordered_features, values


def _statistics(values, np):
    totals = values.sum(axis=0)
    detected = (values > 0).sum(axis=0)
    cpm = np.divide(values * 1_000_000.0, totals, out=np.zeros_like(values, dtype=float), where=totals != 0)
    log_cpm = np.log1p(cpm)
    valid = (totals > 0) & (np.ptp(log_cpm, axis=0) > 1e-12)
    similarity = np.full((len(totals), len(totals)), np.nan)
    if valid.any():
        standardized = log_cpm[:, valid]
        standardized -= standardized.mean(axis=0)
        standardized /= np.sqrt((standardized ** 2).sum(axis=0))
        similarity[np.ix_(valid, valid)] = np.clip(standardized.T @ standardized, -1.0, 1.0)
    return totals, detected, similarity


def _plot(path: Path, totals, similarity, np) -> None:
    from matplotlib import colormaps
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(10, 4.5), layout="constrained")
    FigureCanvasAgg(figure)
    bars, heatmap = figure.subplots(1, 2)
    ranks = np.arange(len(totals))
    ticks = ranks[::max(1, (len(totals) + 11) // 12)]
    labels = [f"S{index + 1}" for index in ticks]
    bars.bar(ranks, totals, color="#168279")
    bars.set_title("Library size")
    bars.set_ylabel("Total count")
    bars.set_xticks(ticks, labels=labels, rotation=45)
    bars.grid(axis="y", alpha=.25)
    colors = colormaps["coolwarm"].copy()
    colors.set_bad("#c7cdd1")
    image = heatmap.imshow(np.ma.masked_invalid(similarity), vmin=-1, vmax=1, cmap=colors, interpolation="nearest")
    heatmap.set_title("Sample similarity (log1p CPM)")
    heatmap.set_xticks(ticks, labels=labels, rotation=45)
    heatmap.set_yticks(ticks, labels=labels)
    figure.colorbar(image, ax=heatmap, label="Pearson r", fraction=.06, shrink=.9)
    save_figure(figure, path)


def _write_report(job_dir: Path, rows: list[tuple], summary: dict, mode: str) -> None:
    png = base64.b64encode((job_dir / "plot.png").read_bytes()).decode("ascii")
    title = "内置教学计数" if mode == "demo" else "提供的表达计数 TSV"
    table = "\n".join(
        f"<tr><td>{index}</td><td>{html.escape(sample)}</td><td>{total:,}</td><td>{detected:,}</td><td>{fraction:.2%}</td></tr>"
        for index, sample, total, detected, fraction in rows
    )
    (job_dir / "report.html").write_text(f"""<!doctype html>
<html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>表达计数矩阵质控报告</title><style>
body {{font: 16px/1.65 system-ui, sans-serif; max-width: 58rem; margin: 2rem auto; padding: 0 1rem; color: #17313a;}}
img {{max-width: 100%; height: auto;}} table {{border-collapse: collapse;}} td, th {{padding: .4rem .65rem; border-bottom: 1px solid #d6dfe1;}}
{REPORT_STYLE}</style><main><h1>表达计数矩阵质控报告</h1>
<p>{title} · {summary['samples']} 个样本 · {summary['features']} 个特征 · {summary['zero_depth_samples']} 个零计数样本</p>
<img src="data:image/png;base64,{png}" alt="每个样本的总计数与样本间 Pearson 相关性热图">
<p>热图的灰色格表示相关系数不可定义。图中的 S 编号与下表对应。完整相关矩阵可在 similarity.csv 查看。</p>
<table><thead><tr><th>编号</th><th>样本</th><th>总计数</th><th>非零特征</th><th>零值比例</th></tr></thead>
<tbody>{table}</tbody></table>
<h2>方法</h2><p>{METHOD} CPM 表示每百万计数。{LIMITS} 相关性只能用于初步查看样本相似度。</p>
</main></html>\n""", encoding="utf-8")


def run_analysis(job_dir: Path, mode: str, progress: Callable[[int, str], None]) -> list[str]:
    require_analysis_dependencies()
    import matplotlib
    import numpy as np

    progress(10, "读取并检查计数矩阵")
    if mode == "demo":
        raw = DEMO
    elif mode == "counts-tsv":
        with (job_dir / "input.tsv").open("rb") as source:
            raw = source.read(MAX_MATRIX_BYTES + 1)
    else:
        raise ExpressionError("未知的表达矩阵来源。")
    labels, counts = read_counts(raw)
    progress(35, "汇总样本计数和相似度")
    totals, detected, similarity = _statistics(np.asarray(counts, dtype=np.int64), np)
    features = len(counts)
    rows = [(f"S{index}", sample, int(total), int(nonzero), (features - int(nonzero)) / features)
            for index, (sample, total, nonzero) in enumerate(zip(labels, totals, detected), start=1)]
    summary = {
        "samples": len(labels), "features": features,
        "lowest_library_total": int(totals.min()), "highest_library_total": int(totals.max()),
        "zero_depth_samples": int((totals == 0).sum()),
    }
    metadata = {
        "workflow": WORKFLOW_ID, "workflow_version": 1, "input_mode": mode, "compute_host": socket.gethostname(),
        "input_sha256": hashlib.sha256(raw).hexdigest(), "summary": summary,
        "method": {"detection": "count > 0", "similarity": "Pearson across features on log1p(count / sample_total * 1e6)"},
        "versions": {"numpy": np.__version__, "matplotlib": matplotlib.__version__},
    }
    progress(72, "生成报告和图表")
    with (job_dir / "metrics.csv").open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["plot_id", "sample", "library_total", "detected_features", "zero_fraction"])
        writer.writerows((index, sample, total, nonzero, f"{fraction:.8f}") for index, sample, total, nonzero, fraction in rows)
    with (job_dir / "similarity.csv").open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["sample", *labels])
        writer.writerows([sample, *[f"{value:.8f}" if np.isfinite(value) else "NA" for value in values]]
                         for sample, values in zip(labels, similarity))
    _plot(job_dir / "plot.png", totals, similarity, np)
    _write_report(job_dir, rows, summary, mode)
    (job_dir / "run.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    progress(98, "报告和文件已生成")
    return list(OUTPUTS)
