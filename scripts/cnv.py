"""Summarize existing log2 copy-number segments in a human cohort."""

import base64
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from hashlib import sha256
from importlib.metadata import version
from math import isfinite
import re
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from .plots import require_analysis_dependencies
    from .public_source import write_record
    from .table_input import streamed_table
else:
    from figure_export import REPORT_STYLE, save_figure
    from plots import require_analysis_dependencies
    from public_source import write_record
    from table_input import streamed_table


WORKFLOW_ID = "human-cnv-overview"
TITLE = "人类拷贝数变异分段概览"
DEFAULT_REQUEST = "演示已有拷贝数分段的增益、缺失和覆盖比例"
INPUT_NAME = "cnv-input.txt"
SAMPLES, CHROMOSOME_TABLE, SEGMENTS, ARCHIVE = "cnv-samples.csv", "cnv-chromosomes.csv", "cnv-segments.tsv", "cnv-overview.zip"
OUTPUTS = ("report.html", "plot.png", SAMPLES, CHROMOSOME_TABLE, SEGMENTS, ARCHIVE, "run.json")
MAX_UPLOAD_BYTES, MAX_EXPANDED_BYTES, MAX_MCP_BYTES = 16 * 1024 * 1024, 64 * 1024 * 1024, 512 * 1024
MAX_SEGMENTS, MAX_SAMPLES, MAX_COORDINATE = 200_000, 1_000, 999_999_999
DEFAULT_THRESHOLD, MAX_ABS_LOG2 = .2, 100
CHROMOSOMES = (*map(str, range(1, 23)), "X", "Y", "MT")
CHROM_INDEX = {chrom: index for index, chrom in enumerate(CHROMOSOMES)}
CHROM_ALIASES = {"23": "X", "24": "Y", "M": "MT", "26": "MT"}
SAMPLE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,79}")
POSITION = re.compile(r"[0-9]{1,9}")
SEG_MEAN = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
COLUMN_ALIASES = {
    "sample_id": ("sample_id", "sample", "id", "gdc_aliquot"),
    "chromosome": ("chromosome", "chrom", "chr"),
    "start": ("start", "loc.start", "start_position"),
    "end": ("end", "loc.end", "end_position"),
    "segment_mean": ("segment_mean", "seg.mean", "log2_ratio", "segmentmean"),
}
STATES = ("gain", "neutral", "loss")
BP_FIELDS = ("covered_bp", "gain_bp", "neutral_bp", "loss_bp")
SUMMARY_INTS = ("samples", "chromosomes", "segments", "shared_boundaries",
                *(f"{state}_segments" for state in STATES), *BP_FIELDS)
SOURCES = {
    "NCI GDC · copy number variation analysis": "https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/CNV_Pipeline/",
    "cBioPortal · segmented data format": "https://docs.cbioportal.org/file-formats/#segmented-data",
    "IGV · segment coordinates and tracks": "https://igv.org/doc/desktop/FileFormats/DataTracks/#seg",
    "Oza et al. · CINmetrics": "https://pmc.ncbi.nlm.nih.gov/articles/PMC10143595/",
}
METHOD = "按分段的 log₂ 比值划分增益、中性和缺失，按样本与染色体计算覆盖碱基数和各类比例。"
LIMITS = ("输入使用同一人类参考组装、1 基闭区间和已经归一化的 log₂ 比值。相邻分段共用一个端点时，该碱基计入前段。"
          "碱基比例使用实际分段覆盖范围。")
DEMO = b"""sample_id\tchromosome\tstart\tend\tsegment_mean
Demo-A\tchr2\t10000001\t18000000\t-0.50
Demo-B\tchr1\t12000001\t27000000\t0.20
Demo-A\t1\t1000001\t11000000\t0.25
Demo-A\t1\t11000001\t31000000\t0.01
Demo-A\tchr2\t18000001\t25000000\t0
Demo-B\t2\t2000001\t15000000\t0.16
Demo-B\tchr8\t10000001\t33000000\t0.45
Demo-C\t1\t5000001\t14000000\t-0.20
Demo-C\t2\t15000001\t25000000\t-0.03
Demo-C\t8\t33000001\t59000000\t-0.30
Demo-D\tchr1\t1000001\t20000000\t0
Demo-D\tchr8\t6000001\t38000000\t0.12
"""


class CnvError(ValueError):
    """Invalid copy-number segmentation input or threshold."""


@dataclass(frozen=True, slots=True)
class Segment:
    sample: str
    chromosome: str
    start: int
    end: int
    mean: float
    line: int


@dataclass(slots=True)
class Burden:
    segments: int = 0
    gain_bp: int = 0
    neutral_bp: int = 0
    loss_bp: int = 0

    def add(self, state, length):
        self.segments += 1
        if state == "gain":
            self.gain_bp += length
        elif state == "loss":
            self.loss_bp += length
        else:
            self.neutral_bp += length

    @property
    def covered_bp(self):
        return self.gain_bp + self.neutral_bp + self.loss_bp

    @property
    def altered_fraction(self):
        return (self.gain_bp + self.loss_bp) / self.covered_bp

    def values(self):
        return (self.segments, self.covered_bp, self.gain_bp, self.neutral_bp, self.loss_bp,
                self.gain_bp / self.covered_bp, self.loss_bp / self.covered_bp, self.altered_fraction)


BURDEN_FIELDS = ("segments", *BP_FIELDS, "gain_fraction", "loss_fraction", "altered_fraction")


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "Python / Matplotlib", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "cnv-segments"], "description": METHOD}]


def _threshold(value):
    if value is None:
        return DEFAULT_THRESHOLD
    if type(value) not in (int, float) or not 0 < value <= MAX_ABS_LOG2:
        raise CnvError(f"log₂ 阈值须大于 0 且不超过 {MAX_ABS_LOG2}。")
    return float(value)


def _columns(header):
    columns = []
    for field, aliases in COLUMN_ALIASES.items():
        matches = [index for index, name in enumerate(header) if name.replace(" ", "_") in aliases]
        if len(matches) != 1:
            raise CnvError(f"分段表须有且仅有一个 {field} 列。")
        columns.append(matches[0])
    return columns


def prepare_plan(request, *, table=None, threshold=None):
    cutoff = _threshold(threshold)
    demo = table is None
    with streamed_table(DEMO if demo else table, "拷贝数分段表", MAX_UPLOAD_BYTES, MAX_EXPANDED_BYTES, error=CnvError) as data:
        _columns(data[0])
    source = "内置教学分段" if demo else "上传的拷贝数分段表"
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "Python / Matplotlib", "request": request,
            "input_mode": "demo" if demo else "cnv-segments", "outputs": list(OUTPUTS),
            "input_summary": f"{source} · log₂ 阈值 ±{cutoff:g}", "threshold": cutoff,
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU"}


def _read_segments(raw):
    segments, samples = [], set()
    with streamed_table(raw, "拷贝数分段表", MAX_UPLOAD_BYTES, MAX_EXPANDED_BYTES, error=CnvError) as data:
        header, reader, first = data
        indices = _columns(header)
        for row in reader:
            if not row or not any(field.strip() for field in row):
                continue
            lineno = first + reader.line_num - 1
            if len(row) != len(header):
                raise CnvError(f"第 {lineno} 行的列数与表头不符。")
            sample, chromosome, start, end, mean_text = (row[index].strip() for index in indices)
            if not SAMPLE_ID.fullmatch(sample):
                raise CnvError(f"第 {lineno} 行的样本编号须以字母或数字开头，最多 80 个字符。")
            chromosome = chromosome.upper().removeprefix("CHR")
            chromosome = CHROM_ALIASES.get(chromosome, chromosome)
            if chromosome not in CHROM_INDEX:
                raise CnvError(f"第 {lineno} 行须使用人类主染色体 1–22、X、Y 或 MT。")
            if not POSITION.fullmatch(start) or not POSITION.fullmatch(end) or not 1 <= int(start) <= int(end):
                raise CnvError(f"第 {lineno} 行须使用正整数的 1 基闭区间坐标，且起点不超过终点。")
            if len(mean_text) > 48 or not SEG_MEAN.fullmatch(mean_text):
                raise CnvError(f"第 {lineno} 行须提供有限的 log₂ 分段值。")
            mean = float(mean_text)
            if not isfinite(mean) or abs(mean) > MAX_ABS_LOG2:
                raise CnvError(f"第 {lineno} 行的 log₂ 分段值须介于 −{MAX_ABS_LOG2} 至 {MAX_ABS_LOG2}。")
            samples.add(sample)
            if len(samples) > MAX_SAMPLES or len(segments) == MAX_SEGMENTS:
                raise CnvError(f"分段表最多允许 {MAX_SAMPLES:,} 个样本和 {MAX_SEGMENTS:,} 个分段。")
            segments.append(Segment(sample, chromosome, int(start), int(end), mean, lineno))
    if not segments:
        raise CnvError("分段表没有可分析的分段。")
    return sorted(segments, key=lambda row: (row.sample, CHROM_INDEX[row.chromosome], row.start, row.end, row.line))


def _measure(directory, segments, threshold):
    by_sample, by_chr, samples_in_chromosome, counts = defaultdict(Burden), defaultdict(Burden), Counter(), Counter()
    pooled = Burden()
    previous = None
    shared_boundaries = 0
    with (directory / SEGMENTS).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("sample_id", "chromosome", "start_1based", "end_inclusive", "segment_mean",
                         "counted_start_1based", "length_bp", "state", "source_line"))
        for row in segments:
            same_group = previous is not None and (row.sample, row.chromosome) == (previous.sample, previous.chromosome)
            counted_start = row.start
            if same_group and row.start <= previous.end:
                if row.start < previous.end or row.start == row.end:
                    raise CnvError(f"分段表第 {previous.line} 行和第 {row.line} 行属于同一样本及染色体，坐标存在重叠。")
                counted_start += 1
                shared_boundaries += 1
            if not same_group:
                samples_in_chromosome[row.chromosome] += 1
            previous = row
            state = "gain" if row.mean >= threshold else "loss" if row.mean <= -threshold else "neutral"
            length = row.end - counted_start + 1
            counts[state] += 1
            by_sample[row.sample].add(state, length)
            by_chr[row.chromosome].add(state, length)
            pooled.add(state, length)
            writer.writerow((row.sample, row.chromosome, row.start, row.end, row.mean, counted_start, length, state, row.line))

    samples = sorted(by_sample.items(), key=lambda item: (-item[1].altered_fraction, item[0]))
    chromosomes = [(chrom, by_chr[chrom]) for chrom in CHROMOSOMES if chrom in by_chr]
    with (directory / SAMPLES).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("sample_id", *BURDEN_FIELDS))
        writer.writerows((sample, *burden.values()) for sample, burden in samples)
    with (directory / CHROMOSOME_TABLE).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("chromosome", "samples_with_coverage", *BURDEN_FIELDS))
        writer.writerows((chrom, samples_in_chromosome[chrom], *burden.values()) for chrom, burden in chromosomes)
    summary = {"samples": len(samples), "chromosomes": len(chromosomes), "segments": len(segments),
               "shared_boundaries": shared_boundaries, **{f"{state}_segments": counts[state] for state in STATES},
               **{field: getattr(pooled, field) for field in BP_FIELDS}, "altered_fraction": pooled.altered_fraction}
    return summary, samples, chromosomes


def _plot(directory, samples, chromosomes):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import FuncFormatter, PercentFormatter

    figure = Figure(figsize=(12.8, 5.1), layout="constrained")
    FigureCanvasAgg(figure)
    sample_axis, chrom_axis = figure.subplots(1, 2, width_ratios=(1, 1.55))
    gain_color, loss_color, neutral_color = "#b95337", "#306c91", "#dae3e8"
    shown = samples[:12]
    sample_rows = range(len(shown))
    gain = [burden.gain_bp / burden.covered_bp for _, burden in shown]
    loss = [burden.loss_bp / burden.covered_bp for _, burden in shown]
    sample_axis.barh(sample_rows, gain, color=gain_color, label="Gain")
    sample_axis.barh(sample_rows, loss, left=gain, color=loss_color, label="Loss")
    altered = [g + l for g, l in zip(gain, loss)]
    sample_axis.barh(sample_rows, [1 - value for value in altered], left=altered, color=neutral_color, label="Neutral")
    caption = "Top 12 samples by altered coverage" if len(samples) > 12 else "Coverage by sample"
    sample_axis.set(title=caption, xlabel="Share of observed bases", xlim=(0, 1), yticks=sample_rows,
                    yticklabels=[sample if len(sample) <= 24 else f"{sample[:12]}…{sample[-8:]}" for sample, _ in shown])
    sample_axis.invert_yaxis()
    sample_axis.xaxis.set_major_formatter(PercentFormatter(1))
    sample_axis.legend(loc="upper center", bbox_to_anchor=(.5, -.16), frameon=False, ncols=3)

    positions = range(len(chromosomes))
    gain = [burden.gain_bp / burden.covered_bp for _, burden in chromosomes]
    loss = [burden.loss_bp / burden.covered_bp for _, burden in chromosomes]
    chrom_axis.bar(positions, gain, color=gain_color)
    chrom_axis.bar(positions, [-value for value in loss], color=loss_color)
    chrom_axis.axhline(0, color="#6b7a82", linewidth=.8)
    limit = min(1.05, max(.1, max(max(gain), max(loss)) * 1.1))
    chrom_axis.set(title="Pooled coverage by chromosome", xlabel="Chromosome", ylabel="Share of observed sample-bases",
                   xticks=positions, xticklabels=[chrom for chrom, _ in chromosomes], ylim=(-limit, limit))
    chrom_axis.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{abs(value):.0%}"))
    chrom_axis.tick_params(axis="x", labelsize=8)
    for axis, grid in ((sample_axis, "x"), (chrom_axis, "y")):
        axis.set_axisbelow(True)
        axis.grid(axis=grid, alpha=.19)
        axis.spines[["top", "right"]].set_visible(False)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")


def _report(directory, summary, samples, threshold):
    png = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    rows = "".join(f"<tr><th>{sample}</th><td>{burden.covered_bp:,}</td><td>{burden.gain_bp:,}</td>"
                   f"<td>{burden.loss_bp:,}</td><td>{burden.altered_fraction:.1%}</td></tr>" for sample, burden in samples[:12])
    references = " · ".join(f'<a href="{url}">{label}</a>' for label, url in SOURCES.items())
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:1020px;padding:0 16px;color:#193442}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{text-align:left;padding:.35rem .65rem;border-bottom:1px solid #ccd4dd}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1>
<p>{summary["samples"]:,} 个样本，{summary["chromosomes"]} 条染色体，{summary["segments"]:,} 个分段。
增益 {summary["gain_segments"]:,} 段，缺失 {summary["loss_segments"]:,} 段，中性 {summary["neutral_segments"]:,} 段。
合计覆盖 {summary["covered_bp"]:,} 样本碱基，增益和缺失合占 {summary["altered_fraction"]:.1%}。</p>
<img alt="逐样本和逐染色体的拷贝数增益与缺失覆盖比例" src="data:image/png;base64,{png}">
<table><caption>按增益与缺失占比排列的样本（最多 12 个）</caption><thead>
<tr><th>样本</th><th>覆盖 bp</th><th>增益 bp</th><th>缺失 bp</th><th>增益与缺失占比</th></tr></thead><tbody>{rows}</tbody></table>
<p>log₂ 比值 ≥ {threshold:g} 为增益，≤ −{threshold:g} 为缺失，其余为中性。每段长度为终点减有效起点加 1。
发现 {summary["shared_boundaries"]:,} 个相邻分段共用的端点，这些碱基计入前段。
样本以自己的覆盖碱基数为分母。逐染色体比例汇总该染色体在各样本中的覆盖碱基，各样本的碱基分别计数。</p>
<p>{references}</p></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, threshold):
    progress(12, "正在读取拷贝数分段表。")
    cutoff = _threshold(threshold)
    raw = DEMO
    if mode != "demo":
        with (directory / INPUT_NAME).open("rb") as stream:
            raw = stream.read(MAX_UPLOAD_BYTES + 1)
    segments = _read_segments(raw)
    progress(39, "正在按样本和染色体汇总增益、缺失与覆盖长度。")
    summary, samples, chromosomes = _measure(directory, segments, cutoff)
    progress(76, "正在绘制拷贝数覆盖图和整理报告。")
    _plot(directory, samples, chromosomes)
    _report(directory, summary, samples, cutoff)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             "summary": summary, "threshold": cutoff, "coordinate_system": "1-based inclusive",
                             "source_sha256": sha256(raw).hexdigest(), "versions": {"matplotlib": version("matplotlib")},
                             "citations": SOURCES})
    with ZipFile(directory / ARCHIVE, "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "plot.png", "figure.svg", SAMPLES, CHROMOSOME_TABLE, SEGMENTS, "run.json"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
