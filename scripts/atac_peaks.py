"""Call bulk ATAC-seq peaks and summarize paired-end fragment coverage."""

from bisect import bisect_right
from collections import Counter, defaultdict
import csv
from pathlib import Path
import socket
from tempfile import TemporaryDirectory

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from . import chip_peaks
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    import chip_peaks
    from public_source import write_record


WORKFLOW_ID = "bulk-atac-narrow-peaks"
TITLE = "bulk ATAC-seq 开放染色质峰检测"
DEFAULT_REQUEST = "演示 bulk ATAC-seq 峰检测与片段质控"
PEAKS, LENGTHS = "atac-peaks.narrowpeak", "atac-fragment-lengths.tsv"
OUTPUTS = ("report.html", "plot.png", PEAKS, LENGTHS, "run.json")
DEFAULT_QVALUE = .01
METHOD = "从双端 GRCh38 BAM 提取完整的常染色体片段，用 MACS3 调用开放染色质窄峰并统计 FRiP。"
LIMITS = "每次处理一个 bulk ATAC-seq 样本。FRiP 以通过过滤且按坐标去重的片段作为分母。"


class AtacPeakError(ValueError):
    """Invalid or incomplete ATAC-seq peak data."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "MACS3 / pysam",
             "input_modes": ["demo", "paired-end"], "outputs": list(OUTPUTS), "description": METHOD}]


def require_analysis_dependencies():
    chip_peaks.require_analysis_dependencies()


def prepare_plan(request, *, parent, layout, options):
    if options is None:
        options = {}
    if not isinstance(options, dict) or options.keys() - {"qvalue"}:
        raise AtacPeakError("ATAC-seq 峰检测参数无效。")
    qvalue = options.get("qvalue", DEFAULT_QVALUE)
    if type(qvalue) not in (int, float) or not .001 <= qvalue <= .1:
        raise AtacPeakError("q 值阈值须在 0.001 至 0.1 之间。")
    if parent is not None and layout != "paired-end":
        raise AtacPeakError("bulk ATAC-seq 峰检测使用双端比对任务。")
    plan = {"id": WORKFLOW_ID, "title": TITLE, "engine": "MACS3 / pysam", "request": request,
            "input_mode": "demo" if parent is None else "paired-end", "outputs": list(OUTPUTS),
            "input_summary": "内置合成 ATAC-seq 双端片段" if parent is None else "已完成的双端 ATAC-seq 比对任务",
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU", "qvalue": qvalue}
    if parent is not None:
        plan["source_job_id"] = parent
    return plan


def fragments(path):
    with path.open(encoding="ascii") as stream:
        for line in stream:
            chrom, start, end = line.rstrip("\n").split("\t")
            yield chrom, int(start), int(end)


def write_unique_fragments(source, target):
    lengths = Counter()
    last_start = None
    observed_ends = set()
    with target.open("w", encoding="ascii") as out:
        for chrom, start, end in fragments(source):
            key = (chrom, start)
            if key != last_start:
                observed_ends.clear()
                last_start = key
            if end not in observed_ends:
                observed_ends.add(end)
                lengths[end - start] += 1
                out.write(f"{chrom}\t{start}\t{end}\n")
    return lengths


def _index_peaks(path):
    groups = defaultdict(list)
    with path.open(encoding="ascii") as rows:
        for row in rows:
            chrom, start, end, *_ = row.split("\t")
            groups[chrom].append((int(start), int(end)))
    index = {}
    for chrom, spans in groups.items():
        starts, ends = [], []
        for start, end in sorted(spans):
            if not ends or start > ends[-1]:
                starts.append(start)
                ends.append(end)
            else:
                ends[-1] = max(ends[-1], end)
        index[chrom] = starts, ends
    return index


def _fragments_in_peaks(fragments_path, peaks_path):
    index = _index_peaks(peaks_path)
    occupied = 0
    for chrom, start, end in fragments(fragments_path):
        starts, ends = index.get(chrom, ((), ()))
        next_peak = bisect_right(ends, start)
        occupied += next_peak < len(starts) and starts[next_peak] < end
    return occupied


def _report(directory, lengths, summary, qvalue):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(8.6, 3.25), layout="constrained")
    FigureCanvasAgg(figure)
    length_plot, overlap = figure.subplots(1, 2, width_ratios=(1.65, 1))
    bins = range(1, max(lengths) + 1)
    length_plot.plot(list(bins), [lengths[n] for n in bins], color="#15796f")
    length_plot.set(xlabel="Fragment length (bp)", ylabel="Fragments", xlim=(0, max(lengths) + 5))
    total = summary["fragments"]
    within = summary["fragments_in_peaks"]
    overlap.bar(("In peaks", "Outside"), (within, total - within), color=("#18786d", "#a7b4bf"))
    overlap.set(ylabel="Fragments", title=f"FRiP {summary['frip']:.1%}")
    overlap.yaxis.set_major_locator(MaxNLocator(integer=True))
    for axis in (length_plot, overlap):
        axis.spines[["top", "right"]].set_visible(False)
    save_figure(figure, directory / "plot.png")

    with (directory / LENGTHS).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("fragment_length_bp", "fragments"))
        writer.writerows(sorted(lengths.items()))
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{TITLE}</title>
<style>body{{font:16px/1.6 system-ui;margin:32px auto;max-width:780px;padding:0 16px;color:#193442}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1>
<ul><li>候选峰 {summary["peaks"]:,}</li><li>通过过滤的去重片段 {total:,}</li>
<li>与任一峰至少相交 1 bp 的片段 {within:,}</li><li>FRiP {summary["frip"]:.2%}</li>
<li>去除同坐标片段 {summary["coordinate_duplicates"]:,}</li><li>q 值阈值 {qvalue:g}</li></ul>
<p>{LIMITS} 峰检测使用实际片段边界，不做 Tn5 切点偏移。FRiP 会随调用阈值改变。</p>
<p><a href="{chip_peaks.CITATION}">MACS3 callpeak 文档</a></p></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, plan, source, timeout=240):
    demo = mode == "demo"
    with TemporaryDirectory(prefix="atac-peaks-", dir=directory) as scratch:
        work = Path(scratch)
        if demo:
            source = work / "demo.bam"
            chip_peaks.write_demo_bam(source, treatment=True)
        progress(18, "正在过滤双端比对，并按片段坐标去重。")
        staged = work / "fragments.bed"
        _, contigs, candidates = chip_peaks.stage_bed(source, staged, paired=True, demo=demo)
        deduplicated = work / "unique.bed"
        lengths = write_unique_fragments(staged, deduplicated)
        total = sum(lengths.values())
        progress(45, "正在用 MACS3 检测开放染色质候选峰。")
        chip_peaks.run_macs(["macs3", "callpeak", "-t", "unique.bed", "-n", "atac", "-f", "BEDPE",
                             "-g", "80000" if demo else "hs", "-q", str(plan["qvalue"]), "--keep-dup", "all"], work, timeout=timeout)
        narrowpeak = directory / PEAKS
        counts = chip_peaks.write_narrowpeak(work / "atac_peaks.narrowPeak", narrowpeak, contigs)
        progress(75, "正在计算 FRiP 和片段长度分布。")
        in_peaks = _fragments_in_peaks(deduplicated, narrowpeak)
        summary = {"peaks": sum(counts.values()), "fragments": total, "fragments_in_peaks": in_peaks,
                   "frip": in_peaks / total, "coordinate_duplicates": candidates - total}
        version = chip_peaks.run_macs(["macs3", "--version"], work)
    _report(directory, lengths, summary, plan["qvalue"])
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "summary": summary,
                             "source_job_id": plan.get("source_job_id"), "compute_host": socket.gethostname(),
                             "genome": "synthetic" if demo else "GRCh38", "macs3": version, "qvalue": plan["qvalue"],
                             "min_mapq": chip_peaks.MIN_MAPQ, "max_fragment_bp": chip_peaks.MAX_PILEUP_FRAGMENT,
                             "citation": chip_peaks.CITATION})
    return list(OUTPUTS)
