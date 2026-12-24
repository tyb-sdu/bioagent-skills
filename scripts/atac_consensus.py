"""Build shared ATAC peaks and count sample fragments over those intervals."""

from array import array
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
from pathlib import Path
import re
import socket
from tempfile import TemporaryDirectory

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from . import atac_peaks, bam_coverage, chip_peaks, interval_overlap, read_alignment
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    import atac_peaks
    import bam_coverage
    import chip_peaks
    import interval_overlap
    import read_alignment
    from public_source import write_record


WORKFLOW_ID = "bulk-atac-consensus"
TITLE = "多样本 ATAC-seq 共识峰与计数矩阵"
DEFAULT_REQUEST = "演示多样本 ATAC-seq 共识峰与原始片段计数"
BED, MATRIX, SAMPLES = "atac-consensus.bed", "atac-counts.tsv", "atac-consensus-samples.tsv"
OUTPUTS = ("report.html", "plot.png", BED, MATRIX, SAMPLES, "run.json")
MAX_SAMPLES, MAX_PEAKS, MAX_TOTAL_PEAKS = 16, 200_000, 750_000
JOB_ID = re.compile(r"[0-9a-f]{32}")
LABEL = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}")
METHOD = "保留覆盖样本数达到阈值的区间，合并相邻的保留区间，再对每个样本统计相交的去重片段。"
LIMITS = "使用 2 至 16 个不同的 GRCh38 双端 ATAC-seq 样本。矩阵包含原始计数。"
CITATION = "https://bedtools.readthedocs.io/en/latest/content/tools/multiinter.html"


class ConsensusError(ValueError):
    """Invalid or incompatible ATAC-seq cohort."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "pysam / Matplotlib",
             "input_modes": ["demo", "peak-jobs"], "outputs": list(OUTPUTS), "description": METHOD}]


def require_analysis_dependencies():
    bam_coverage.require_analysis_dependencies()


def validate_ids(ids):
    if (not isinstance(ids, list) or not 2 <= len(ids) <= MAX_SAMPLES
            or any(not isinstance(key, str) or not JOB_ID.fullmatch(key) for key in ids)
            or len(set(ids)) != len(ids)):
        raise ConsensusError("请选择 2 至 16 个不同的 bulk ATAC-seq 峰检测任务。")


def prepare_plan(request, *, ids, alignments, records, options):
    demo = ids is None
    if options is None:
        options = {}
    if not isinstance(options, dict) or options.keys() - {"min_samples", "sample_ids"}:
        raise ConsensusError("ATAC 共识峰参数无效。")
    size = 2 if demo else len(ids)
    minimum = options.get("min_samples", 2)
    labels = options.get("sample_ids")
    if labels is None:
        labels = [f"S{i + 1:02d}" for i in range(size)]
    if type(minimum) is not int or not 1 <= minimum <= size:
        raise ConsensusError("支持同一区间的最低样本数须介于 1 与样本总数之间。")
    if (not isinstance(labels, list) or len(labels) != size
            or any(not isinstance(name, str) or not LABEL.fullmatch(name) for name in labels)
            or len(set(labels)) != len(labels)):
        raise ConsensusError("样本编号须与任务数对应、各不相同，并使用字母、数字、点、下划线或连字符。")
    reference = None
    if not demo:
        if len(set(alignments)) != size:
            raise ConsensusError("同一比对任务不能作为多个样本。")
        digests = set()
        for record in records:
            source = record.get("reference")
            reads = record.get("read_sha256")
            if (record.get("workflow") != read_alignment.WORKFLOW_ID or record.get("layout") != "paired-end"
                    or not isinstance(source, dict) or source.get("source") not in ("uploaded", "host-index")
                    or not isinstance(reads, list) or len(reads) != 2
                    or any(not isinstance(item, str) or not item for item in reads)):
                raise ConsensusError("计数需要带完整参考和读段记录的双端比对任务。")
            if tuple(reads) in digests:
                raise ConsensusError("同一组 FASTQ 读段不能作为多个样本。")
            digests.add(tuple(reads))
            if reference is None:
                reference = source
            elif source != reference:
                raise ConsensusError("各样本须使用同一份 GRCh38 参考或同一预建索引编号。")
    plan = {"id": WORKFLOW_ID, "title": TITLE, "engine": "pysam / Matplotlib", "request": request,
            "input_mode": "demo" if demo else "peak-jobs", "outputs": list(OUTPUTS),
            "input_summary": f"{size} 个样本 · 至少 {minimum} 个样本支持",
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU",
            "samples": labels, "min_samples": minimum}
    if not demo:
        plan.update(source_job_ids=ids, alignment_job_ids=alignments, reference=reference)
    return plan


def _peak_columns(path, sizes, total_before):
    groups = defaultdict(list)
    n = 0
    with path.open(encoding="ascii") as stream:
        for line in stream:
            if not line.strip():
                continue
            fields = line.split("\t", 3)
            if len(fields) < 3:
                raise ConsensusError("峰文件缺少区间坐标。")
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            if not 0 <= start < end <= sizes.get(chrom, 0):
                raise ConsensusError("峰区间超出了参考序列长度。")
            n += 1
            if n > MAX_PEAKS or n + total_before > MAX_TOTAL_PEAKS:
                raise ConsensusError("峰区间超过每样本 200,000 或总计 750,000 的上限。")
            groups[chrom].append((start, end))
    return groups, n


def _consensus(paths, sizes, minimum):
    events = defaultdict(Counter)
    n = 0
    for path in paths:
        groups, length = _peak_columns(path, sizes, n)
        n += length
        for chrom, spans in groups.items():
            union = interval_overlap.Coverage.from_intervals(spans)
            for start, end in zip(union.starts, union.ends, strict=True):
                events[chrom][start] += 1
                events[chrom][end] -= 1
    result = {}
    for chrom in sizes:
        intervals = []
        depth = 0
        start = None
        for position, delta in sorted(events.pop(chrom, {}).items()):
            before, depth = depth, depth + delta
            if before < minimum <= depth:
                start = position
            elif depth < minimum <= before:
                intervals.append((start, position))
        if intervals:
            result[chrom] = intervals
    return result


def _count(path, index, size):
    counts = array("I", [0]) * size
    total = inside = 0
    for chrom, start, end in atac_peaks.fragments(path):
        total += 1
        if chrom not in index:
            continue
        starts, ends, offset = index[chrom]
        position = bisect_right(ends, start)
        inside += position < len(starts) and starts[position] < end
        while position < len(starts) and starts[position] < end:
            counts[offset + position] += 1
            position += 1
    return counts, total, inside


def _demo_inputs(work):
    peaks, bams = [], []
    for i, delta in enumerate((0, 30)):
        bed = work / f"demo-{i}.bed"
        bed.write_text(f"chr1\t{19_940 + delta}\t{20_310 + delta}\nchr1\t{500 + 500*i}\t{650 + 500*i}\n",
                       encoding="ascii")
        bam = work / f"demo-{i}.bam"
        chip_peaks.write_demo_bam(bam, treatment=True, signal_offset=delta)
        peaks.append(bed)
        bams.append(bam)
    return peaks, bams


def _render(directory, labels, sample_stats, summary, minimum):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    figure = Figure(figsize=(8, max(3.2, .3 * len(labels) + 1.5)), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    axis.barh(list(reversed(labels)), [row[4] for row in reversed(sample_stats)], color="#17766f")
    axis.xaxis.set_major_formatter(PercentFormatter(1))
    axis.set(xlabel="Fraction of fragments overlapping the consensus", xlim=(0, 1))
    axis.spines[["top", "right"]].set_visible(False)
    save_figure(figure, directory / "plot.png")
    with (directory / SAMPLES).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("sample_id", "fragments", "fragments_in_consensus", "detected_peaks", "consensus_frip"))
        writer.writerows(sample_stats)
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{TITLE}</title>
<style>body{{font:16px/1.6 system-ui;margin:32px auto;max-width:800px;padding:0 16px;color:#193442}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1>
<p>{summary["samples"]} 个样本在至少 {minimum} 个样本支持的阈值下，形成 {summary["peaks"]:,} 个共识峰，
总长度 {summary["consensus_bp"]:,} bp。</p>
<p>同一片段可计入其相交的多个共识峰。在样本 FRiP 中，每个片段最多计一次。</p>
<p>矩阵为原始整数计数，可与样本分组表配合开展后续分析。<a href="{CITATION}">多文件区间交集定义</a></p></html>''',
                                           encoding="utf-8")


def run_analysis(directory, mode, progress, *, plan, peaks, bams):
    demo = mode == "demo"
    labels = plan["samples"]
    minimum = plan["min_samples"]
    try:
        with TemporaryDirectory(prefix="atac-consensus-", dir=directory) as temporary:
            work = Path(temporary)
            if demo:
                peaks, bams = _demo_inputs(work)
            progress(15, "正在按样本计算共识区间。")
            regions = _consensus(peaks, {"chr1": 80_000} if demo else chip_peaks.AUTOSOMES, minimum)
            size = sum(map(len, regions.values()))
            if not size:
                raise ConsensusError("没有区间达到设定的样本支持阈值。")
            if size > MAX_PEAKS:
                raise ConsensusError("共识峰超过 200,000 条，请提高最低样本阈值。")
            table = []
            lookup = {}
            for chrom, spans in regions.items():
                starts, ends = zip(*spans, strict=True)
                lookup[chrom] = starts, ends, len(table)
                table.extend((chrom, start, end, f"Peak_{i:06d}")
                             for i, (start, end) in enumerate(spans, len(table) + 1))
            count_columns, sample_stats = [], []
            for i, (label, bam) in enumerate(zip(labels, bams, strict=True), 1):
                progress(30 + 55 * (i - 1) // len(labels), f"正在统计样本 {i} / {len(labels)} 的片段。")
                raw, unique = work / "fragments.bed", work / "unique.bed"
                chip_peaks.stage_bed(bam, raw, paired=True, demo=demo)
                atac_peaks.write_unique_fragments(raw, unique)
                counts, total, inside = _count(unique, lookup, size)
                count_columns.append(counts)
                sample_stats.append((label, total, inside, sum(value > 0 for value in counts), inside / total))
        with (directory / BED).open("w", newline="", encoding="ascii") as bed, \
                (directory / MATRIX).open("w", newline="", encoding="ascii") as matrix:
            bed_writer = csv.writer(bed, delimiter="\t", lineterminator="\n")
            writer = csv.writer(matrix, delimiter="\t", lineterminator="\n")
            writer.writerow(("peak_id", *labels))
            for region, row in zip(table, zip(*count_columns, strict=True), strict=True):
                bed_writer.writerow(region)
                writer.writerow((region[3], *row))
    except (ConsensusError, chip_peaks.ChipPeakError):
        raise
    except (OSError, ValueError) as error:
        raise ConsensusError("无法读取来源 BAM 或峰区间。") from error
    progress(88, "正在生成多样本片段计数报告。")
    summary = {"samples": len(labels), "peaks": size, "consensus_bp": sum(end - start for _, start, end, _ in table),
               "min_samples": minimum}
    _render(directory, labels, sample_stats, summary, minimum)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "summary": summary,
                             "genome": "synthetic" if demo else "GRCh38", "compute_host": socket.gethostname(),
                             "samples": labels, "source_job_ids": plan.get("source_job_ids", []),
                             "alignment_job_ids": plan.get("alignment_job_ids", []),
                             "reference": plan.get("reference"), "citation": CITATION})
    return list(OUTPUTS)
