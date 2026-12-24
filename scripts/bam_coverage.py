"""Summarize read depth and coverage from a coordinate-sorted BAM."""

import csv
from heapq import heappop, heappush
from importlib.metadata import version
from itertools import groupby
from pathlib import Path
import socket
from tempfile import TemporaryDirectory

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from . import fastq_qc
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    import fastq_qc
    from public_source import write_record


WORKFLOW_ID = "bam-coverage-qc"
TITLE = "BAM 深度与覆盖质控"
DEFAULT_REQUEST = "演示 BAM 深度与覆盖质控"
TABLE = "bam-coverage.csv"
OUTPUTS = ("report.html", "plot.png", TABLE, "run.json")
DEPTHS = (1, 10, 30)
EXCLUDED_FLAGS = 0xF04
METHOD = "从坐标排序 BAM 统计逐参考序列平均深度和达到 1×、10×、30× 的碱基比例。"
LIMITS = "以 BAM 文件头中的完整参考序列长度为分母。双端重叠处按两条读段计数。"
CITATION = "https://www.htslib.org/doc/samtools-depth.html"


class CoverageError(ValueError):
    """Invalid or unsorted alignment input."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "pysam / Matplotlib",
             "outputs": list(OUTPUTS), "input_modes": ["demo", "alignment"], "description": METHOD}]


def require_analysis_dependencies():
    fastq_qc.require_analysis_dependencies()
    try:
        import pysam
    except (ImportError, OSError) as error:
        raise CoverageError('计算主机须安装 ".[read-alignment]"。') from error


def prepare_plan(request, parent=None):
    plan = {"id": WORKFLOW_ID, "title": TITLE, "engine": "pysam / Matplotlib", "request": request,
            "input_mode": "demo" if parent is None else "alignment", "outputs": list(OUTPUTS),
            "input_summary": "内置 BAM 教学数据" if parent is None else "已完成的参考基因组比对任务",
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU"}
    if parent is not None:
        plan["source_job_id"] = parent
    return plan


class Depth:
    """Aggregate intervals as a coordinate sweep without a per-base array."""

    def __init__(self):
        self.pending = []
        self.changes = {}
        self.position = self.depth = self.aligned_bases = 0
        self.covered = [0] * len(DEPTHS)

    def _span(self, end):
        length = end - self.position
        self.aligned_bases += length * self.depth
        for index, threshold in enumerate(DEPTHS):
            if self.depth >= threshold:
                self.covered[index] += length
        self.position = end

    def advance(self, end):
        while self.pending and self.pending[0] < end:
            position = heappop(self.pending)
            self._span(position)
            self.depth += self.changes.pop(position)
        self._span(end)

    def _event(self, position, delta):
        if position not in self.changes:
            heappush(self.pending, position)
            self.changes[position] = 0
        self.changes[position] += delta

    def add(self, start, end):
        self._event(start, 1)
        self._event(end, -1)


def coverage_counts(length, aligned_bases, covered):
    return {"reference_bases": length, "aligned_bases": aligned_bases, "mean_depth": aligned_bases / length,
            **{f"bases_ge_{threshold}x": count for threshold, count in zip(DEPTHS, covered)},
            **{f"fraction_ge_{threshold}x": count / length for threshold, count in zip(DEPTHS, covered)}}


def _measure(bam):
    import pysam

    try:
        with pysam.AlignmentFile(bam, "rb", check_sq=True) as handle:
            if handle.header.to_dict().get("HD", {}).get("SO") != "coordinate":
                raise CoverageError("请使用按参考坐标排序的 BAM。")
            references, lengths = handle.references, handle.lengths
            if not lengths or any(length <= 0 for length in lengths):
                raise CoverageError("BAM 参考序列长度无效。")
            depths = {}
            last_reference = -1
            records = (read for read in handle.fetch(until_eof=True) if not read.flag & EXCLUDED_FLAGS)
            for ref_id, reads in groupby(records, key=lambda read: read.reference_id):
                if not last_reference < ref_id < len(lengths):
                    raise CoverageError("BAM 的参考序列顺序无效。")
                last_reference = ref_id
                length = lengths[ref_id]
                depth = Depth()
                for read in reads:
                    if not depth.position <= read.reference_start < length:
                        raise CoverageError("BAM 坐标顺序无效，或读段坐标超出参考序列。")
                    depth.advance(read.reference_start)
                    # Only M, = and X consume an aligned base on both sequences.
                    for start, end in read.get_blocks():
                        if not read.reference_start <= start < end <= length:
                            raise CoverageError("BAM 含超出参考范围的比对区间。")
                        depth.add(start, end)
                depth.advance(length)
                depths[ref_id] = coverage_counts(length, depth.aligned_bases, depth.covered)

            return [{"reference": name, **(depths[index] if index in depths else coverage_counts(length, 0, (0, 0, 0)))}
                    for index, (name, length) in enumerate(zip(references, lengths))]
    except CoverageError:
        raise
    except (OSError, ValueError) as error:
        raise CoverageError("无法读取 BAM 或 BAM 已损坏。") from error


def _demo(path):
    import pysam

    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "demo-a", "LN": 120}, {"SN": "demo-b", "LN": 80}, {"SN": "demo-empty", "LN": 60}]}
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for ref_id, start, count in ((0, 10, 30), (0, 25, 10), (0, 90, 1), (1, 30, 3)):
            for index in range(count):
                read = pysam.AlignedSegment(bam.header)
                read.query_name = f"demo-{ref_id}-{start}-{index}"
                read.query_sequence = "A" * 20
                read.query_qualities = [30] * 20
                read.reference_id = ref_id
                read.reference_start = start
                read.cigarstring = "20M"
                read.mapping_quality = 60
                bam.write(read)


def _plot(rows, output):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    shown = sorted(rows, key=lambda row: row["reference_bases"], reverse=True)[:15][::-1]
    figure = Figure(figsize=(9, max(3.1, .31 * len(shown) + 1.5)), layout="constrained")
    FigureCanvasAgg(figure)
    depth, breadth = figure.subplots(1, 2, sharey=True)
    positions = range(len(shown))
    depth.barh(positions, [row["mean_depth"] for row in shown], color="#18786d")
    depth.set_yticks(positions, [row["reference"][:42] for row in shown])
    depth.set(xlabel="Mean read depth")
    breadth.barh(positions, [row["fraction_ge_1x"] for row in shown], color="#5381a3")
    breadth.set(xlabel="Reference covered at 1× or higher", xlim=(0, 1))
    breadth.xaxis.set_major_formatter(PercentFormatter(1))
    for axis in (depth, breadth):
        axis.spines[["top", "right"]].set_visible(False)
    save_figure(figure, output)


def _report(directory, total):
    coverage = "".join(f'<li>≥ {threshold}× 覆盖比例 {total[f"fraction_ge_{threshold}x"]:.2%}</li>'
                       for threshold in DEPTHS)
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{TITLE}</title>
<style>body{{font:16px/1.6 system-ui;margin:32px auto;max-width:780px;padding:0 16px;color:#193442}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1>
<p>参考序列 {total["references"]:,} 条，共 {total["reference_bases"]:,} bp。</p>
<ul><li>平均读段深度 {total["mean_depth"]:.3f}×</li>{coverage}</ul>
<p>{LIMITS} 未比对、次要、补充、重复及未通过质控的读段不计入。仅计入 CIGAR 中和参考对齐的碱基。图展示长度最大的 15 条参考序列，汇总表包含全部序列。</p>
<p>深度定义参照 <a href="{CITATION}">SAMtools depth 文档</a>。</p></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, source, parent):
    progress(15, "正在读取坐标排序 BAM。")
    if mode == "demo":
        with TemporaryDirectory(dir=directory) as temporary:
            bam = Path(temporary) / "demo.bam"
            _demo(bam)
            rows = _measure(bam)
    else:
        rows = _measure(source)
    progress(75, "正在生成深度和覆盖报告。")
    summary = coverage_counts(sum(row["reference_bases"] for row in rows), sum(row["aligned_bases"] for row in rows),
                      tuple(sum(row[f"bases_ge_{threshold}x"] for row in rows) for threshold in DEPTHS))
    summary["references"] = len(rows)
    with (directory / TABLE).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    _plot(rows, directory / "plot.png")
    _report(directory, summary)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "summary": summary,
                             "compute_host": socket.gethostname(), "pysam_version": version("pysam"),
                             "excluded_flags": EXCLUDED_FLAGS, "mate_overlap": "count both",
                             "source_job_id": parent, "citation": CITATION})
    return list(OUTPUTS)
