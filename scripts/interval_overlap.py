"""Compare two genomic interval sets using 0-based, half-open BED coordinates."""

import base64
from bisect import bisect_left
from collections import Counter, defaultdict
from contextlib import closing
import csv
from dataclasses import dataclass
from hashlib import sha256
from html import escape
from importlib.metadata import version
from itertools import accumulate
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from .bed_input import bed_records
    from .plots import require_analysis_dependencies
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    from bed_input import bed_records
    from plots import require_analysis_dependencies
    from public_source import write_record


WORKFLOW_ID = "genomic-interval-overlap"
TITLE = "基因组区间交集与覆盖"
DEFAULT_REQUEST = "演示两组基因组区间的交集与覆盖"
INPUT_A, INPUT_B = "intervals-a.bed", "intervals-b.bed"
SHARED_BED, COVERAGE_TSV, CONTIG_CSV = "shared-regions.bed", "interval-coverage.tsv", "chromosome-overlap.csv"
ARCHIVE = "interval-overlap.zip"
OUTPUTS = ("report.html", "plot.png", SHARED_BED, COVERAGE_TSV, CONTIG_CSV, ARCHIVE, "run.json")
MAX_UPLOAD_BYTES, MAX_MCP_BYTES, MAX_EXPANDED_BYTES = 8 * 1024 * 1024, 512 * 1024, 32 * 1024 * 1024
MAX_INTERVALS, MAX_COORDINATE = 200_000, 999_999_999
COUNT_FIELDS = ("a_intervals", "b_intervals", "a_with_overlap", "b_with_overlap",
                "a_covered_bp", "b_covered_bp", "shared_bp", "union_bp")
SOURCES = {
    "BED coordinate specification": "https://samtools.github.io/hts-specs/BEDv1.pdf",
    "BEDTools (Quinlan and Hall, 2010)": "https://pubmed.ncbi.nlm.nih.gov/20110278/",
    "BEDTools coverage": "https://bedtools.readthedocs.io/en/stable/content/tools/coverage.html",
    "BEDTools jaccard": "https://bedtools.readthedocs.io/en/stable/content/tools/jaccard.html",
}
METHOD = ("按染色体名称和 BED 的 0 基半开坐标比较两组区间。相交至少 1 bp 时计为重叠。"
          "碱基覆盖先在各组内合并，Jaccard 等于交集碱基数除以并集碱基数。")
LIMITS = ("请使用同一参考基因组组装，两表的染色体命名须一致。按前三列定义的完整区间比较，忽略链和其他列。"
          "重复行分别计入区间数，各组的碱基覆盖去重。")
DEMO_A = b"""track name=demo_a
chr2\t20\t25
chr1\t10\t20
chr1\t30\t35
chr1\t0\t10
chr1\t10\t20
chr3\t0\t4
"""
DEMO_B = b"""# Unsorted intervals with both adjacent and nested features
chr1\t19\t25
chr1\t0\t5
chr1\t17\t22
chr4\t0\t4
chr1\t5\t12
chr1\t35\t40
chr2\t24\t26
"""


class IntervalError(ValueError):
    """Invalid genomic intervals or incompatible input options."""


@dataclass(frozen=True, slots=True)
class Coverage:
    starts: list[int]
    ends: list[int]
    prefix: list[int]

    @classmethod
    def from_intervals(cls, intervals):
        starts, ends = [], []
        for start, end in sorted(intervals):
            if ends and start <= ends[-1]:
                ends[-1] = max(ends[-1], end)
            else:
                starts.append(start)
                ends.append(end)
        prefix = list(accumulate((end - start for start, end in zip(starts, ends)), initial=0))
        return cls(starts, ends, prefix)

    def before(self, position):
        """Count covered bases with coordinate strictly below position."""
        index = bisect_left(self.starts, position)
        return self.prefix[index] - max(0, self.ends[index - 1] - position) if index else 0


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "Python / Matplotlib", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "bed-files"], "description": METHOD}]


def _intervals(raw, label):
    if not isinstance(raw, bytes) or not 0 < len(raw) <= MAX_UPLOAD_BYTES:
        raise IntervalError(f"{label}须非空且不超过 8 MiB。")
    count = 0
    with closing(bed_records(raw, label, MAX_EXPANDED_BYTES, error=IntervalError)) as records:
        for count, (line, chrom, start, end, _) in enumerate(records, 1):
            if start >= end:
                raise IntervalError(f"{label}第 {line} 行的终点须大于起点。")
            if count > MAX_INTERVALS:
                raise IntervalError(f"{label}超过 {MAX_INTERVALS:,} 条区间。")
            yield line, chrom, start, end
    if count == 0:
        raise IntervalError(f"{label}没有可读取的 BED 区间。")


def prepare_plan(request, *, bed_a=None, bed_b=None):
    if (bed_a is None) != (bed_b is None):
        raise IntervalError("请同时提供区间文件 A 和 B。")
    demo = bed_a is None
    raw_a, raw_b = (DEMO_A, DEMO_B) if demo else (bed_a, bed_b)
    for raw, label in ((raw_a, "区间文件 A"), (raw_b, "区间文件 B")):
        with closing(_intervals(raw, label)) as records:
            next(records)
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "Python / Matplotlib", "request": request,
            "input_mode": "demo" if demo else "bed-files", "outputs": list(OUTPUTS),
            "input_summary": "内置两组教学区间" if demo else "上传的区间文件 A 和 B",
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU"}


def _coverage_index(rows):
    by_contig = defaultdict(list)
    for _, chrom, start, end in rows:
        by_contig[chrom].append((start, end))
    return ({chrom: Coverage.from_intervals(intervals) for chrom, intervals in by_contig.items()},
            {chrom: len(intervals) for chrom, intervals in by_contig.items()})


def _intersection(a, b):
    """Return the intersection of two sorted and internally disjoint sets."""
    i = j = 0
    while i < len(a.starts) and j < len(b.starts):
        end_a, end_b = a.ends[i], b.ends[j]
        start, end = max(a.starts[i], b.starts[j]), min(end_a, end_b)
        if start < end:
            yield start, end
        if end_a <= end_b:
            i += 1
        if end_b <= end_a:
            j += 1


def _compare(directory, rows_a, rows_b):
    index_a, counts_a = _coverage_index(rows_a)
    index_b, counts_b = _coverage_index(rows_b)
    empty = Coverage([], [], [0])
    hits = Counter()
    with (directory / COVERAGE_TSV).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("set", "source_line", "chromosome", "start_0based", "end_exclusive", "overlap_bp", "overlap_fraction"))
        for side, rows, other in (("A", rows_a, index_b), ("B", rows_b, index_a)):
            for line, chrom, start, end in rows:
                cover = other.get(chrom, empty)
                covered = cover.before(end) - cover.before(start)
                hits[side, chrom] += covered > 0
                writer.writerow((side, line, chrom, start, end, covered, covered / (end - start)))

    contigs, total = [], Counter()
    with (directory / SHARED_BED).open("w", encoding="utf-8", newline="") as bed:
        for chrom in sorted(index_a.keys() | index_b.keys()):
            a, b = index_a.get(chrom, empty), index_b.get(chrom, empty)
            shared = 0
            for start, end in _intersection(a, b):
                bed.write(f"{chrom}\t{start}\t{end}\n")
                shared += end - start
            a_bp, b_bp = a.prefix[-1], b.prefix[-1]
            union = a_bp + b_bp - shared
            counts = dict(zip(COUNT_FIELDS, (counts_a.get(chrom, 0), counts_b.get(chrom, 0),
                                             hits["A", chrom], hits["B", chrom], a_bp, b_bp, shared, union)))
            contigs.append({"chromosome": chrom, **counts, "jaccard": shared / union})
            total.update(counts)

    with (directory / CONTIG_CSV).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=("chromosome", *COUNT_FIELDS, "jaccard"))
        writer.writeheader()
        writer.writerows(contigs)
    return dict(total, contigs=len(contigs), jaccard=total["shared_bp"] / total["union_bp"]), contigs


def _plot(directory, summary, contigs):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import EngFormatter, PercentFormatter

    top = sorted(contigs, key=lambda row: (-row["union_bp"], row["chromosome"]))[:10]
    figure = Figure(figsize=(10.5, max(4.1, 1.9 + .39 * len(top))), layout="constrained")
    FigureCanvasAgg(figure)
    left, right = figure.subplots(1, 2, width_ratios=(1, 1.52))
    color_a, color_b, color_shared, color_empty = "#2e708f", "#be6039", "#6b5797", "#dce5ed"
    for index, (side, color) in enumerate((("a", color_a), ("b", color_b))):
        hit, count = summary[f"{side}_with_overlap"], summary[f"{side}_intervals"]
        rate = hit / count
        left.barh(index, rate, height=.45, color=color)
        left.barh(index, 1 - rate, left=rate, height=.45, color=color_empty)
        left.text(.02, index - .32, f"{hit:,} / {count:,} intervals", color="#2d3b48", va="center", fontsize=9)
    left.set(title="Intervals overlapping the other set", xlabel="Share of input intervals",
             yticks=range(2), yticklabels=("A", "B"), xlim=(0, 1), ylim=(1.6, -.65))
    left.xaxis.set_major_formatter(PercentFormatter(1))

    shared = [row["shared_bp"] for row in top]
    a_only = [row["a_covered_bp"] - row["shared_bp"] for row in top]
    b_only = [row["b_covered_bp"] - row["shared_bp"] for row in top]
    axis_rows = range(len(top))
    right.barh(axis_rows, a_only, color=color_a, label="A only")
    right.barh(axis_rows, shared, left=a_only, color=color_shared, label="Shared")
    right.barh(axis_rows, b_only, left=[a + both for a, both in zip(a_only, shared)], color=color_b, label="B only")
    labels = [row["chromosome"] for row in top]
    right.set(title=f"Base coverage by contig{' (top 10)' if len(contigs) > 10 else ''}",
              xlabel="Unique covered bases", yticks=axis_rows,
              yticklabels=[name if len(name) <= 24 else name[:21] + "..." for name in labels])
    right.invert_yaxis()
    right.xaxis.set_major_formatter(EngFormatter(unit="bp", places=0))
    right.legend(loc="upper center", bbox_to_anchor=(.5, -.20), ncols=3, frameon=False)
    for axis in (left, right):
        axis.set_axisbelow(True)
        axis.grid(axis="x", alpha=.18)
        axis.spines[["top", "right"]].set_visible(False)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")


def _report(directory, summary):
    png = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    rows = "".join(f'<tr><th>{label}</th><td>{summary[f"{side}_intervals"]:,}</td>'
                   f'<td>{summary[f"{side}_with_overlap"]:,}</td><td>{summary[f"{side}_covered_bp"]:,}</td></tr>'
                   for side, label in (("a", "A"), ("b", "B")))
    refs = " · ".join(f'<a href="{url}">{escape(name)}</a>' for name, url in SOURCES.items())
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:970px;padding:0 16px;color:#193442}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{text-align:left;padding:.35rem .65rem;border-bottom:1px solid #ccd4dd}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1>
<p>两组共有 {summary["shared_bp"]:,} bp，并集覆盖 {summary["union_bp"]:,} bp，Jaccard = {summary["jaccard"]:.6g}。</p>
<table><thead><tr><th>区间组</th><th>输入区间</th><th>与另一组相交</th><th>去重覆盖（bp）</th></tr></thead>
<tbody>{rows}</tbody></table>
<img alt="两组相交区间的比例与逐染色体碱基覆盖情况" src="data:image/png;base64,{png}">
<p>{METHOD}{LIMITS}</p>
<p>结果包包含交集 BED、按源文件行号排列的逐区间覆盖表、逐染色体统计和运行记录。</p>
<p>{refs}</p></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress):
    progress(10, "正在读取两组基因组区间。")
    a, b = DEMO_A, DEMO_B
    if mode != "demo":
        with (directory / INPUT_A).open("rb") as stream:
            a = stream.read(MAX_UPLOAD_BYTES + 1)
        with (directory / INPUT_B).open("rb") as stream:
            b = stream.read(MAX_UPLOAD_BYTES + 1)
    rows_a, rows_b = list(_intervals(a, "区间文件 A")), list(_intervals(b, "区间文件 B"))
    progress(39, "正在计算逐区间覆盖、交集和并集。")
    summary, contigs = _compare(directory, rows_a, rows_b)
    progress(76, "正在绘制覆盖图和整理分析报告。")
    _plot(directory, summary, contigs)
    _report(directory, summary)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             "coordinate_system": "0-based half-open BED", "summary": summary, "citations": SOURCES,
                             "source_sha256": {"a": sha256(a).hexdigest(), "b": sha256(b).hexdigest()},
                             "versions": {"matplotlib": version("matplotlib")}})
    with ZipFile(directory / ARCHIVE, "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "plot.png", "figure.svg", SHARED_BED, COVERAGE_TSV, CONTIG_CSV, "run.json"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
