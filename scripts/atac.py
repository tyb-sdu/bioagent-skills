"""Quality control for human single-cell ATAC per-barcode summaries."""

import base64
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import version
from io import BytesIO, TextIOWrapper
import math
import re
import socket
from statistics import median
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import CATEGORIES, REPORT_STYLE, save_figure
    from .expression import require_analysis_dependencies
    from .public_source import write_record
else:
    from figure_export import CATEGORIES, REPORT_STYLE, save_figure
    from expression import require_analysis_dependencies
    from public_source import write_record


WORKFLOW_ID = "human-scatac-qc"
TITLE = "人类单细胞 ATAC-seq 质控"
DEFAULT_REQUEST = "演示单细胞 ATAC 的片段数、FRiP 和 TSS 富集质控"
OUTPUTS = ("report.html", "plot.png", "cell-qc.csv", "scatac.zip", "run.json")
INPUT_NAME = "atac-cells.tsv"
MAX_TABLE_BYTES = 32 * 1024 * 1024
MAX_CELLS, MAX_SAMPLES, MAX_POINTS = 50_000, 12, 800
MAX_FRAGMENTS, MAX_TSS = 1_000_000_000, 1_000_000
LABEL = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,63}")
COUNT = re.compile(r"[0-9]{1,10}")
NUMBER = re.compile(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]{1,4})?")
STANDARD = ("barcode", "sample_id", "total_fragments", "frip", "tss_enrichment")
CELLRANGER = ("barcode", "passed_filters", "peak_region_fragments", "is_cell_barcode")
THRESHOLDS = ("min_fragments", "min_frip", "min_tss")
METRICS = STANDARD[2:]
STATUS_COLORS = {"pass": "#006f67", "fail": "#bf401d", "unavailable": "#d2941b", "unfiltered": "#58677e"}
STATUS_LABELS = {"pass": "通过", "fail": "低于阈值", "unavailable": "指标缺失", "unfiltered": "未筛查"}
METHOD = "按样本汇总高质量片段数、FRiP 和可用的 TSS 富集。启用阈值时逐细胞记录失败和缺失指标。"
LIMITS = "输入为上游的逐细胞质控表。Cell Ranger ATAC 模式仅汇总已判为细胞的条形码，TSS 富集来自标准表。"
SOURCES = {
    "Signac 单细胞染色质分析论文": "https://doi.org/10.1038/s41592-021-01282-5",
    "Signac PBMC 单细胞 ATAC 教程": "https://stuartlab.org/signac/articles/pbmc_vignette.html",
    "10x Cell Ranger ATAC 逐条形码指标": "https://www.10xgenomics.com/support/software/cell-ranger-atac/2.1/analysis/outputs/per-barcode-qc-atac-signal-and-cell-calling",
}
DEMO_THRESHOLDS = {"min_fragments": 1000, "min_frip": .20, "min_tss": 4.0}
DEMO = b"""barcode\tsample_id\ttotal_fragments\tfrip\ttss_enrichment
A01\tLibA\t1500\t.30\t5
A02\tLibA\t600\t.12\t3
A03\tLibA\t1000\t.20\t4
A04\tLibA\t4500\t.45\tNA
B01\tLibB\t3500\t.50\t8
B02\tLibB\t1200\t.10\tNA
B03\tLibB\t1800\tNA\t4.5
B04\tLibB\t0\tNA\tNA
"""


class AtacError(ValueError):
    """The per-cell QC table or thresholds are invalid."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "NumPy", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "cellranger-csv", "metrics-table"], "description": METHOD}]


def _table(raw):
    if not isinstance(raw, bytes) or not 0 < len(raw) <= MAX_TABLE_BYTES:
        raise AtacError("质控表须非空且不超过 32 MiB。")
    try:
        with TextIOWrapper(BytesIO(raw), encoding="utf-8-sig", newline="") as stream:
            header = stream.readline(16 * 1024)
            if not header or (len(header) == 16 * 1024 and not header.endswith(("\n", "\r"))):
                raise AtacError("质控表表头无效。")
            dialect = "\t" if "\t" in header else ","
            yield next(csv.reader([header], delimiter=dialect, strict=True))
            yield from csv.reader(stream, delimiter=dialect, strict=True)
    except (UnicodeError, csv.Error) as error:
        raise AtacError("质控表须为有效的 UTF-8 CSV 或 TSV。") from error


def _layout(rows):
    header = ["is_cell_barcode" if name == "is__cell_barcode" else name for name in next(rows)]
    if len(set(header)) != len(header):
        raise AtacError("质控表的列名须唯一。")
    for mode, fields in (("metrics-table", STANDARD), ("cellranger-csv", CELLRANGER)):
        if set(fields) <= set(header):
            return mode, len(header), tuple(header.index(field) for field in fields)
    raise AtacError("请选择 Cell Ranger ATAC singlecell.csv 或包含 barcode、sample_id、total_fragments、frip、tss_enrichment 的表。")


def _thresholds(options):
    if not isinstance(options, dict) or not options.keys() <= set(THRESHOLDS):
        raise AtacError("质控阈值设置无效。")
    result = {}
    for name, limit in zip(THRESHOLDS, (MAX_FRAGMENTS, 1, MAX_TSS)):
        value = options.get(name)
        numeric = (int,) if name == "min_fragments" else (int, float)
        if value is not None and (type(value) not in numeric or not 0 <= value <= limit):
            raise AtacError(f"{name} 须为 0 至 {limit:,} 范围内的数值，片段数须为整数。")
        result[name] = value
    return result


def prepare_plan(request, *, table=None, options=None):
    demo = table is None
    if demo and options is not None:
        raise AtacError("设置阈值前请上传逐细胞质控表。")
    rows = _table(DEMO if demo else table)
    try:
        mode, _, _ = _layout(rows)
    finally:
        rows.close()
    thresholds = _thresholds(DEMO_THRESHOLDS if demo else ({} if options is None else options))
    if mode == "cellranger-csv" and thresholds["min_tss"] is not None:
        raise AtacError("Cell Ranger ATAC singlecell.csv 没有逐细胞 TSS 富集得分。请留空 TSS 阈值，或上传标准表。")
    source = "合成示例" if demo else ("Cell Ranger ATAC 细胞条形码" if mode == "cellranger-csv" else "逐细胞质控表")
    active = "、".join(f"{label} ≥ {value:g}" for label, value in
                      zip(("片段数", "FRiP", "TSS 富集"), thresholds.values()) if value is not None)
    return {"id": WORKFLOW_ID, "title": TITLE, "request": request, "engine": "NumPy", "outputs": list(OUTPUTS),
            "input_mode": "demo" if demo else mode, "input_summary": f"{source} · {active or '未启用阈值'}",
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU", "thresholds": thresholds}


def _count(token, name, line):
    if COUNT.fullmatch(token):
        value = int(token)
        if value <= MAX_FRAGMENTS:
            return value
    raise AtacError(f"第 {line} 行的 {name} 须为 0 至 {MAX_FRAGMENTS:,} 的整数。")


def _numeric(token, metric, limit, line):
    token = token.strip()
    if token.upper() in ("", "NA", "NAN"):
        return None
    if len(token) <= 48 and NUMBER.fullmatch(token):
        value = float(token)
        if 0 <= value <= limit:
            return value
    raise AtacError(f"第 {line} 行的 {metric} 须在 0 至 {limit:,} 范围内，或填 NA。")


def _read(raw, mode):
    rows = _table(raw)
    reported, width, indices = _layout(rows)
    if reported != mode:
        raise AtacError("输入表格式与已确认方案不符。")
    cells, by_sample, ignored = [], defaultdict(set), 0
    for line, row in enumerate(rows, 2):
        if len(row) != width:
            raise AtacError(f"第 {line} 行的列数与表头不一致。")
        fields = [row[index] for index in indices]
        if mode == "cellranger-csv":
            barcode, passed, peaks, is_cell = fields
            if is_cell not in ("0", "1"):
                raise AtacError(f"第 {line} 行的 is_cell_barcode 须为 0 或 1。")
            if is_cell == "0":
                ignored += 1
                continue
            sample, tss = "Library1", None
            depth = _count(passed, "passed_filters", line)
            in_peaks = _count(peaks, "peak_region_fragments", line)
            if in_peaks > depth:
                raise AtacError(f"第 {line} 行的峰内片段数超过通过过滤的片段数。")
            frip = in_peaks / depth if depth else None
        else:
            barcode, sample, total, fraction, enrichment = fields
            depth = _count(total, "total_fragments", line)
            frip = _numeric(fraction, "FRiP", 1, line)
            tss = _numeric(enrichment, "TSS 富集", MAX_TSS, line)
            if depth == 0 and frip is not None:
                raise AtacError(f"第 {line} 行的片段数为零，FRiP 须留空或填 NA。")
        if not LABEL.fullmatch(barcode) or not LABEL.fullmatch(sample) or barcode in by_sample[sample]:
            raise AtacError(f"第 {line} 行的样本或条形码无效。同一样本内的条形码须唯一。")
        by_sample[sample].add(barcode)
        cells.append((sample, barcode, depth, frip, tss))
        if len(cells) > MAX_CELLS or len(by_sample) > MAX_SAMPLES:
            raise AtacError(f"每次任务最多分析 {MAX_CELLS:,} 个细胞和 {MAX_SAMPLES} 个样本。")
    if not cells:
        raise AtacError("表中没有可分析的细胞。")
    return cells, ignored


def _assessment(metrics, gates):
    missing, failed = [], []
    for name, index, cutoff in gates:
        value = metrics[index]
        if value is None:
            missing.append(name)
        elif value < cutoff:
            failed.append(name)
    status = "unfiltered"
    if gates:
        status = "fail" if failed else "unavailable" if missing else "pass"
    return status, "|".join(failed), "|".join(missing)


def _sample_summary(cells, assessments):
    grouped = defaultdict(list)
    for (sample, _, *metrics), (status, _, _) in zip(cells, assessments):
        grouped[sample].append((*metrics, status))
    summaries = []
    for index, (sample, values) in enumerate(grouped.items(), 1):
        depths, frip, tss, statuses = zip(*values)
        frip = [value for value in frip if value is not None]
        tss = [value for value in tss if value is not None]
        counts = Counter(statuses)
        summaries.append((sample, f"L{index:02d}", len(values), median(depths), len(frip), median(frip) if frip else None,
                          len(tss), median(tss) if tss else None, *(counts[name] for name in STATUS_COLORS)))
    return summaries


def _csv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(fields)
        writer.writerows(rows)


def _plot(directory, cells, samples, thresholds):
    import numpy as np
    shapes = ("o", "s", "^", "D", "v", "P", "X", "h", "<", ">", "p", "*")
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator, PercentFormatter

    figure = Figure(figsize=(10.8, 7.4), layout="constrained")
    FigureCanvasAgg(figure)
    axes = figure.add_gridspec(2, 2, height_ratios=(1.5, 1))
    scatter = [(figure.add_subplot(axes[0, 0]), "FRiP", 1, "min_frip"),
               (figure.add_subplot(axes[0, 1]), "TSS enrichment", 2, "min_tss")]
    outcome = figure.add_subplot(axes[1, :])
    grouped = defaultdict(list)
    for sample, _, *metrics in cells:
        grouped[sample].append(metrics)
    # Keep both panels on the same scale, including the screening threshold.
    depths = [row[2] for row in cells if row[3] is not None or row[4] is not None]
    if thresholds["min_fragments"] is not None:
        depths.append(thresholds["min_fragments"])
    maximum = max(depths + [1])
    log_depth = maximum > 40 * max(1, min(depths, default=1))
    rng = np.random.default_rng(53)
    for axis, label, col, key in scatter:
        for index, (sample, plot_id, *_) in enumerate(samples):
            points = [(metrics[0], metrics[col]) for metrics in grouped[sample] if metrics[col] is not None]
            if not points:
                continue
            selected = np.asarray(points)
            if len(selected) > MAX_POINTS:
                selected = selected[rng.choice(len(selected), MAX_POINTS, replace=False)]
            sparse = len(cells) <= 150
            axis.scatter(*selected.T, color=CATEGORIES[index], label=plot_id, marker=shapes[index],
                         s=42 if sparse else 10, alpha=.94 if sparse else .52, linewidths=.55 if sparse else 0,
                         edgecolors="white", zorder=3)
        axis.set(title=f"{label} vs fragment depth", xlabel="High-quality fragments", ylabel=label)
        if log_depth:
            axis.set(xscale="symlog", xlim=(-.15, maximum * 1.4), xlabel="High-quality fragments (symlog)")
        else:
            axis.set_xlim(-.025 * maximum, maximum * 1.05)
            axis.xaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
        # A mathtext exponent at column width can shrink below 5 pt.
        axis.xaxis.set_major_formatter(lambda value, _: f"{value:g}")
        handles, legend = axis.get_legend_handles_labels()
        if handles:
            axis.legend(handles, legend, loc="best", frameon=False, fontsize=7, ncols=min(3, len(handles)))
            if thresholds["min_fragments"] is not None:
                axis.axvline(thresholds["min_fragments"], color="#5e6871", linestyle="--", linewidth=.8)
            if thresholds[key] is not None:
                axis.axhline(thresholds[key], color="#5e6871", linestyle="--", linewidth=.8)
        else:
            axis.text(.5, .5, f"No per-cell {label} supplied", transform=axis.transAxes, ha="center")
        axis.grid(alpha=.18)
        if key == "min_frip":
            axis.set_ylim(-.035, 1.035)
            axis.yaxis.set_major_formatter(PercentFormatter(1))
    x = np.arange(len(samples))
    bottom = np.zeros(len(samples))
    for column, (status, color) in enumerate(STATUS_COLORS.items(), 8):
        share = np.asarray([row[column] / row[2] for row in samples])
        if share.any():
            outcome.bar(x, share, bottom=bottom, color=color, label=status.capitalize(),
                        width=.65, edgecolor="white", linewidth=.55)
            for pos, offset, fraction in zip(x, bottom, share):
                if fraction >= .15:
                    outcome.text(pos, offset + fraction / 2, f"{fraction:.0%}", ha="center", va="center",
                                 color="#142239" if status == "unavailable" else "white",
                                 fontsize=8, fontweight="semibold")
            bottom += share
    outcome.set(title="Per-library screening status", ylabel="Fraction of cells", xticks=x,
                xticklabels=[row[1] for row in samples], ylim=(0, 1.04))
    outcome.yaxis.set_major_formatter(PercentFormatter(1))
    outcome.legend(loc="upper center", bbox_to_anchor=(.5, -.12), frameon=False, ncols=4, fontsize=8)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")


def _report(directory, record, samples):
    chart = base64.b64encode((directory / "plot.png").read_bytes()).decode()
    rows = "".join("<tr>" + "".join(f"<td>{escape(str(value))}</td>" for value in
                   (row[1], row[0], row[2], f"{row[3]:g}", f"{row[5]:.1%}" if row[5] is not None else "—",
                    f"{row[7]:.2f}" if row[7] is not None else "—", *row[8:])) + "</tr>" for row in samples)
    links = "".join(f'<li><a href="{url}">{label}</a></li>' for label, url in SOURCES.items())
    summary, thresholds = record["summary"], record["thresholds"]
    thresholds_text = "、".join(f"{label} ≥ {value:g}" for label, value in
                              zip(("片段数", "FRiP", "TSS 富集"), thresholds.values()) if value is not None)
    native = (f"Cell Ranger 判为非细胞的 {summary['ignored_noncells']:,} 条记录不进入统计。"
              "FRiP 使用峰内片段数除以通过过滤的片段数。"
              if record["input_format"] == "cellranger-csv" else "FRiP 和 TSS 富集来自输入的逐细胞指标。")
    headings = "".join(f"<th>{label}</th>" for label in STATUS_LABELS.values())
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:1000px;padding:0 16px;color:#18313e}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{padding:.35rem .45rem;border-bottom:1px solid #d4dbe1;text-align:left}}
.scroll{{overflow-x:auto}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><p>{summary["samples"]} 个样本，共 {summary["cells"]:,} 个细胞。{native}</p>
<p>{f'启用阈值为 {thresholds_text}。' if thresholds_text else '本次未启用阈值。'}
任一启用指标低于阈值时记为失败。其余缺少启用指标的细胞记为指标缺失。</p>
<img alt="各样本片段数与 FRiP、TSS 富集关系及筛查状态" src="data:image/png;base64,{chart}">
<p>散点图每个样本每项指标最多展示 {MAX_POINTS} 个有观测的细胞。表格和筛查状态图使用全部细胞。</p>
<div class="scroll"><table><thead><tr><th>图编号</th><th>样本</th><th>细胞数</th><th>片段数中位数</th>
<th>FRiP 中位数</th><th>TSS 富集中位数</th>{headings}</tr></thead><tbody>{rows}</tbody></table></div>
<h2>方法参考</h2><ul>{links}</ul></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, thresholds):
    input_format = "metrics-table" if mode == "demo" else mode
    progress(8, "正在读取逐条形码质控指标。")
    if mode == "demo":
        raw = DEMO
    else:
        with (directory / INPUT_NAME).open("rb") as stream:
            raw = stream.read(MAX_TABLE_BYTES + 1)
    cells, ignored = _read(raw, input_format)
    progress(48, "正在汇总样本并应用已选阈值。")
    gates = [(metric, i, thresholds[key]) for i, (key, metric) in enumerate(zip(THRESHOLDS, METRICS))
             if thresholds[key] is not None]
    assessments = [_assessment(cell[2:], gates) for cell in cells]
    samples = _sample_summary(cells, assessments)
    _csv(directory / "cell-qc.csv", ("sample_id", "barcode", *METRICS, "status", "below_threshold", "missing_requested"),
         ((*cell, *assessment) for cell, assessment in zip(cells, assessments)))
    _csv(directory / "sample-qc.csv", ("sample_id", "plot_id", "cells", "median_fragments", "cells_with_frip",
         "median_frip", "cells_with_tss", "median_tss_enrichment", *STATUS_COLORS), samples)
    statuses = Counter(row[0] for row in assessments)
    summary = {"cells": len(cells), "samples": len(samples), "ignored_noncells": ignored,
               "cells_with_frip": sum(row[4] for row in samples), "cells_with_tss": sum(row[6] for row in samples),
               **{status: statuses[status] for status in STATUS_COLORS}}
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "input_format": input_format, "compute_host": socket.gethostname(),
              "summary": summary, "thresholds": thresholds, "source_sha256": {"table": sha256(raw).hexdigest()},
              "plot": {"max_points_per_library_per_metric": MAX_POINTS, "seed": 53},
              "versions": {name: version(name) for name in ("numpy", "matplotlib")}, "citations": SOURCES}
    progress(76, "正在绘制质控图并打包结果。")
    _plot(directory, cells, samples, thresholds)
    _report(directory, record, samples)
    write_record(directory, record)
    with ZipFile(directory / "scatac.zip", "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "plot.png", "figure.svg", "run.json", "cell-qc.csv", "sample-qc.csv"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
