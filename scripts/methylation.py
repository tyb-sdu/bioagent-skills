"""Descriptive QC for processed human Infinium CpG beta-value matrices."""

import base64
import csv
from decimal import Decimal
from hashlib import sha256
from html import escape
from importlib.metadata import version
from io import StringIO
import math
import re
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from .expression import require_analysis_dependencies
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    from expression import require_analysis_dependencies
    from public_source import write_record


WORKFLOW_ID = "human-methylation-qc"
TITLE = "人类 DNA 甲基化芯片质控"
DEFAULT_REQUEST = "演示甲基化 β 值分布、缺失和检测 p 值筛查"
OUTPUTS = ("report.html", "plot.png", "sample-qc.csv", "methylation.zip", "run.json")
BETA_NAME = "beta.tsv"
DETECTION_NAME = "detection.tsv"
MAX_TABLE_BYTES = 12 * 1024 * 1024
MAX_SAMPLES, MAX_PROBES, MAX_VALUES = 32, 600_000, 2_000_000
DETECTION_CUTOFF = .01
SAMPLE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}")
PROBE = re.compile(r"cg[0-9]{8}(?:_[A-Za-z0-9]{1,16})?")
NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]{1,4})?")
METHOD = "逐样本查看 β 值分布，逐样本和探针汇总缺失，以及可选的检测 p 值筛查。"
LIMITS = "输入为处理后的 Infinium CpG β 值。筛查用于描述性质控，当前流程不含 IDAT 预处理或差异甲基化分析。"
SOURCES = {
    "Bioconductor 甲基化芯片分析工作流": "https://bioconductor.org/packages/release/workflows/vignettes/methylationArrayAnalysis/inst/doc/methylationArrayAnalysis.html",
    "minfi detectionP 文档": "https://rdrr.io/bioc/minfi/man/detectionP.html",
}
DEMO = (
    b"probe_id\tS1\tS2\tS3\n"
    b"cg00000001\t0\t.2\t.3\ncg00000002\t.95\tNA\t.80\n"
    b"cg00000003\t.50\t.52\t.6\ncg00000004\t.1\t.96\t1\n"
)
# Both axes are intentionally reordered to exercise identifier-based alignment.
DEMO_DETECTION = (
    b"probe_id\tS3\tS1\tS2\n"
    b"cg00000004\t0\t.001\t.01\ncg00000003\tNA\t.011\t.001\n"
    b"cg00000002\t.02\t.001\t.05\ncg00000001\t.001\t.001\t.001\n"
)


class MethylationError(ValueError):
    """The input cannot be interpreted as a methylation matrix."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "NumPy", "input_modes": ["demo", "beta-tsv"],
             "outputs": list(OUTPUTS), "description": METHOD}]


def _matrix_reader(data, label):
    if not isinstance(data, bytes) or not 0 < len(data) <= MAX_TABLE_BYTES:
        raise MethylationError(f"{label}须为非空 TSV，大小上限为 12 MiB。")
    try:
        rows = csv.reader(StringIO(data.decode("utf-8-sig"), newline=""), delimiter="\t", quoting=csv.QUOTE_NONE)
        first = next(rows, [])
    except (UnicodeError, csv.Error) as error:
        raise MethylationError(f"{label}须使用有效的 UTF-8 TSV。") from error
    samples = first[1:]
    if (first[:1] != ["probe_id"] or not 2 <= len(samples) <= MAX_SAMPLES
            or len(set(samples)) != len(samples) or any(not SAMPLE.fullmatch(name) for name in samples)):
        raise MethylationError(f"{label}首列应为 probe_id，后接 2 至 {MAX_SAMPLES} 个有效且唯一的样本编号。")
    return samples, rows


def prepare_plan(request, *, table=None, detection=None):
    demo = table is None
    if demo and detection is not None:
        raise MethylationError("上传检测 p 值表时须同时上传 β 值表。")
    if demo:
        table, detection = DEMO, DEMO_DETECTION
    samples, _ = _matrix_reader(table, "β 值表")
    if detection is not None:
        detection_samples, _ = _matrix_reader(detection, "检测 p 值表")
        if set(samples) != set(detection_samples):
            raise MethylationError("检测 p 值表的样本编号须与 β 值表完全一致。")
    source = "合成示例" if demo else "β 值表"
    quality = "含检测 p 值" if detection is not None else "仅 β 值"
    return {"id": WORKFLOW_ID, "title": TITLE, "request": request, "engine": "NumPy",
            "outputs": list(OUTPUTS), "input_mode": "demo" if demo else "beta-tsv",
            "input_summary": f"{source} · {len(samples)} 个样本 · {quality}",
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU"}


def _value(token, label, lineno):
    token = token.strip()
    if token.upper() in ("", "NA", "NAN"):
        return math.nan
    if len(token) <= 48 and NUMBER.fullmatch(token):
        value = float(token)
        if 0 < value < 1 or value in (0, 1) and 0 <= Decimal(token) <= 1:
            return value
    raise MethylationError(f"{label}第 {lineno} 行含无效数值。请使用 0 至 1 的数值、空白或 NA。")


def _read(data, label):
    import numpy as np

    samples, reader = _matrix_reader(data, label)
    probes, seen, values = [], set(), []
    limit = min(MAX_PROBES, MAX_VALUES // len(samples))
    try:
        for lineno, row in enumerate(reader, 2):
            if len(probes) >= limit:
                raise MethylationError(f"{label}超出 {MAX_PROBES:,} 个探针或 {MAX_VALUES:,} 个表格数值的上限。")
            if len(row) != len(samples) + 1 or not PROBE.fullmatch(row[0]) or row[0] in seen:
                raise MethylationError(f"{label}第 {lineno} 行列数或 CpG 编号无效，编号须唯一。")
            probes.append(row[0])
            seen.add(row[0])
            values.extend(_value(token, label, lineno) for token in row[1:])
    except csv.Error as error:
        raise MethylationError(f"{label}须使用有效的 TSV。") from error
    if not probes:
        raise MethylationError(f"{label}没有探针数据。")
    return samples, probes, np.asarray(values).reshape(len(probes), len(samples))


def _aligned_detection(data, samples, probes):
    import numpy as np

    other_samples, other_probes, values = _read(data, "检测 p 值表")
    if set(other_samples) != set(samples) or set(other_probes) != set(probes):
        raise MethylationError("检测 p 值表须与 β 值表使用完全相同的样本及探针编号。")
    positions = {probe: i for i, probe in enumerate(other_probes)}
    return values[np.ix_([positions[probe] for probe in probes], [other_samples.index(sample) for sample in samples])]


def _qc_rows(names, observed, usable, tested, failed, *, axis):
    size = observed.shape[axis]
    raw_count = observed.sum(axis=axis)
    usable_count = usable.sum(axis=axis)
    tested_count = tested.sum(axis=axis) if tested is not None else [None] * len(names)
    failed_count = failed.sum(axis=axis) if failed is not None else [None] * len(names)
    for name, raw, kept, scored, lost in zip(names, raw_count, usable_count, tested_count, failed_count):
        yield (name, size, int(raw), (size - int(raw)) / size, int(kept), int(scored) if scored is not None else None,
               size - int(scored) if scored is not None else None, int(lost) if lost is not None else None,
               int(lost) / int(scored) if scored else None)


QC_FIELDS = ("total", "beta_observed", "beta_missing_fraction", "beta_usable", "detection_tested",
             "detection_missing", "detection_failed", "detection_failure_fraction")


def _write_csv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def _plot(directory, samples, beta, usable, sample_rows, with_detection):
    import numpy as np
    from matplotlib import colormaps
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    figure = Figure(figsize=(11, max(4.3, .26 * len(samples) + 1.5)), layout="constrained")
    FigureCanvasAgg(figure)
    histogram, quality = figure.subplots(1, 2, gridspec_kw={"width_ratios": [1.05, 1]})
    edges = np.linspace(0, 1, 21)
    midpoint = (edges[:-1] + edges[1:]) / 2
    for i, sample in enumerate(samples):
        selected = beta[usable[:, i], i]
        if selected.size:
            fractions = np.histogram(selected, bins=edges)[0] / selected.size
            histogram.plot(midpoint, fractions, alpha=.78 if len(samples) <= 8 else .35,
                           color=colormaps["tab10"](i % 10), label=sample)
    handles, labels = histogram.get_legend_handles_labels()
    if handles and len(samples) <= 8:
        histogram.legend(handles, labels, frameon=False, fontsize=8)
    if not handles:
        histogram.text(.5, .5, "No usable beta values", ha="center", transform=histogram.transAxes)
    histogram.set(title="Usable beta-value distributions", xlabel="Beta value", ylabel="Fraction per bin", xlim=(0, 1))
    histogram.yaxis.set_major_formatter(PercentFormatter(1))
    positions = np.arange(len(samples))
    quality.scatter([row[3] for row in sample_rows], positions, label="Beta missing", color="#27637e", marker="o")
    if with_detection:
        fail_rows = [(i, row[8]) for i, row in enumerate(sample_rows) if row[8] is not None]
        if fail_rows:
            quality.scatter([fraction for _, fraction in fail_rows], [i for i, _ in fail_rows],
                            label="Detection failed (of tested)", color="#a84f33", marker="x")
        quality.scatter([row[6] / row[1] for row in sample_rows], positions, label="Detection missing",
                        color="#665695", marker="+")
    quality.set(title="Sample coverage and detection QC", xlabel="Fraction", xlim=(-.035, 1.035), yticks=positions,
                yticklabels=samples)
    quality.invert_yaxis()
    quality.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(.5, -.12))
    quality.xaxis.set_major_formatter(PercentFormatter(1))
    for axis in (histogram, quality):
        axis.grid(alpha=.18)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")


def _report(directory, summary, samples):
    chart = base64.b64encode((directory / "plot.png").read_bytes()).decode()
    rows = "".join("<tr>" + "".join(f"<td>{escape(str(value if value is not None else '—'))}</td>" for value in
                   (row[0], f"{row[3]:.1%}", row[4], row[5], row[6], f"{row[8]:.1%}" if row[8] is not None else None))
                   + "</tr>" for row in samples)
    links = "".join(f'<li><a href="{url}">{label}</a></li>' for label, url in SOURCES.items())
    mode = ("已应用检测 p 值筛查。p ≤ 0.01 且存在 β 值的单元纳入分布图。"
            if summary["has_detection"] else "未提供检测 p 值，分布图使用全部已观测 β 值。")
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:980px;padding:0 16px;color:#18313e}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{padding:.35rem .45rem;border-bottom:1px solid #d4dbe1;text-align:left}}
.scroll{{overflow-x:auto}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><p>{summary["samples"]} 个样本，{summary["probes"]} 个 CpG 探针，{summary["beta_usable"]} 个可用 β 值。
{mode}β = 0 和 β = 1 都是有效值，空白和 NA 记为缺失。</p>
<img alt="各样本 β 值分布及样本质控指标" src="data:image/png;base64,{chart}">
<div class="scroll"><table><thead><tr><th>样本</th><th>β 缺失比例</th><th>可用 β 值</th><th>有检测 p 值</th>
<th>缺检测 p 值</th><th>检测失败比例</th></tr></thead><tbody>{rows}</tbody></table></div>
<p>β 值缺失比例的分母是该样本的全部探针。检测失败比例的分母是有检测 p 值的探针，失败计为 p &gt; 0.01。
缺失的检测 p 值另计。检测统计覆盖全部检测 p 值，包括对应 β 值缺失的单元。</p>
<p>完整数值保存在结果包的 sample-qc.csv、probe-qc.csv 和 run.json。</p>
<h2>方法参考</h2><ul>{links}</ul></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress):
    import numpy as np

    progress(8, "正在读取甲基化矩阵。")
    if mode == "demo":
        raw, detection = DEMO, DEMO_DETECTION
    else:
        with (directory / BETA_NAME).open("rb") as stream:
            raw = stream.read(MAX_TABLE_BYTES + 1)
        detection_path = directory / DETECTION_NAME
        detection = None
        if detection_path.is_file():
            with detection_path.open("rb") as stream:
                detection = stream.read(MAX_TABLE_BYTES + 1)
    samples, probes, beta = _read(raw, "β 值表")
    observed = np.isfinite(beta)
    tested, failed, usable = None, None, observed
    if detection is not None:
        p_values = _aligned_detection(detection, samples, probes)
        tested = np.isfinite(p_values)
        failed = p_values > DETECTION_CUTOFF
        usable = observed & tested & ~failed
    progress(44, "正在生成逐样本和逐探针的缺失与检测统计。")
    sample_rows = list(_qc_rows(samples, observed, usable, tested, failed, axis=0))
    _write_csv(directory / "sample-qc.csv", ("sample_id", *QC_FIELDS), sample_rows)
    _write_csv(directory / "probe-qc.csv", ("probe_id", *QC_FIELDS), _qc_rows(probes, observed, usable, tested, failed, axis=1))
    progress(75, "正在绘制 β 值分布图并打包质控结果。")
    _plot(directory, samples, beta, usable, sample_rows, detection is not None)
    summary = {"samples": len(samples), "probes": len(probes), "beta_observed": int(observed.sum()),
               "beta_usable": int(usable.sum()), "has_detection": detection is not None}
    hashes = {"beta": sha256(raw).hexdigest()}
    if detection is not None:
        hashes["detection"] = sha256(detection).hexdigest()
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             "summary": summary, "settings": {"detection_cutoff": DETECTION_CUTOFF if detection is not None else None,
                             "zero_is_missing": False, "histogram_bins": 20}, "source_sha256": hashes,
                             "versions": {name: version(name) for name in ("numpy", "matplotlib")}, "citations": SOURCES})
    _report(directory, summary, sample_rows)
    with ZipFile(directory / "methylation.zip", "w", compression=ZIP_DEFLATED) as archive:
        for name in (*OUTPUTS[:3], "figure.svg", "run.json", "probe-qc.csv"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
