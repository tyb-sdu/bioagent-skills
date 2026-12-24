"""Call human ChIP-seq narrow peaks from matched treatment and Input BAM."""

from collections import Counter
from math import isfinite
from pathlib import Path
from shutil import which
import socket
import subprocess
from tempfile import TemporaryDirectory

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from . import bam_coverage, peak_annotation, read_alignment
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    import bam_coverage
    import peak_annotation
    import read_alignment
    from public_source import write_record


WORKFLOW_ID = "chipseq-narrow-peaks"
TITLE = "ChIP-seq 窄峰检测"
DEFAULT_REQUEST = "演示 ChIP-seq 窄峰检测"
PEAKS = "chip-peaks.narrowpeak"
OUTPUTS = ("report.html", "plot.png", PEAKS, "run.json")
AUTOSOMES = {f"chr{i}": peak_annotation.CHROM_SIZES[f"chr{i}"] for i in range(1, 23)}
MIN_MAPQ, DEFAULT_FRAGMENT, MAX_PILEUP_FRAGMENT = 20, 150, 2_000
CITATION = "https://macs3-project.github.io/MACS/docs/callpeak.html"
METHOD = "使用 MACS3 比较 ChIP 样本与 Input 对照，在人类 GRCh38 常染色体上检测窄峰。"
LIMITS = "每次比较一对 ChIP 与 Input 样本。双端用观察到的片段边界，单端从读段 5′ 端按设定长度延伸。"


class ChipPeakError(ValueError):
    """Mismatched ChIP-seq inputs or a failed peak call."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "MACS3 / pysam",
             "input_modes": ["demo", *read_alignment.MODES], "outputs": list(OUTPUTS), "description": METHOD}]


def require_analysis_dependencies():
    bam_coverage.require_analysis_dependencies()
    if not which("macs3"):
        raise ChipPeakError("计算主机须安装 MACS3 并将 macs3 加入 PATH。")


def prepare_plan(request, *, treatment, control, records, options):
    if options is None:
        options = {}
    if not isinstance(options, dict) or options.keys() - {"qvalue", "fragment_length"}:
        raise ChipPeakError("峰检测参数无效。")
    qvalue = options.get("qvalue", .05)
    fragment = options.get("fragment_length", DEFAULT_FRAGMENT)
    if type(qvalue) not in (int, float) or not 0.001 <= qvalue <= .1:
        raise ChipPeakError("q 值阈值须在 0.001 至 0.1 之间。")
    if type(fragment) is not int or not 50 <= fragment <= 500:
        raise ChipPeakError("单端延伸长度须为 50 至 500 bp 的整数。")
    demo = treatment is None and control is None
    if not demo and (treatment is None or control is None or treatment == control):
        raise ChipPeakError("请选择两个不同的已完成比对任务，分别用作 ChIP 和 Input。")
    layout = "paired-end"
    reference = None
    if not demo:
        first, second = records
        reference, layout = first.get("reference"), first.get("layout")
        if not isinstance(reference, dict) or reference.get("source") not in ("uploaded", "host-index"):
            raise ChipPeakError("ChIP 与 Input 须使用同一实际 GRCh38 参考。")
        if first.get("read_sha256") and first["read_sha256"] == second.get("read_sha256"):
            raise ChipPeakError("ChIP 和 Input 不能引用同一套读段。")
        if layout not in read_alignment.MODES or reference != second.get("reference") or layout != second.get("layout"):
            raise ChipPeakError("ChIP 与 Input 的参考和单端或双端布局须一致。")
    plan = {"id": WORKFLOW_ID, "title": TITLE, "engine": "MACS3 / pysam", "request": request,
            "input_mode": "demo" if demo else layout, "layout": layout, "outputs": list(OUTPUTS),
            "input_summary": "内置合成 ChIP 与 Input" if demo else "已完成的 ChIP 与 Input 短读段比对任务",
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU",
            "qvalue": qvalue, "fragment_length": fragment if layout == "single-end" else None}
    if not demo:
        plan.update(treatment_job_id=treatment, control_job_id=control, reference=reference)
    return plan


def _canonical(chrom):
    return chrom if chrom.startswith("chr") else "chr" + chrom


def _header(handle, demo):
    header = handle.header.to_dict()
    if header.get("HD", {}).get("SO") != "coordinate":
        raise ChipPeakError("请使用按坐标排序的 BAM。")
    reference = dict(zip(handle.references, handle.lengths))
    if demo:
        return reference, reference
    canonical = {_canonical(name): size for name, size in reference.items() if _canonical(name) in AUTOSOMES}
    if canonical != AUTOSOMES or sum(_canonical(name) in AUTOSOMES for name in reference) != len(AUTOSOMES):
        raise ChipPeakError("BAM 须包含长度与编号匹配的 GRCh38 1–22 号常染色体。")
    return reference, {name: length for name, length in reference.items() if _canonical(name) in AUTOSOMES}


def stage_bed(source, target, paired, demo):
    import pysam

    units = 0
    with pysam.AlignmentFile(source, "rb", check_sq=True) as bam, target.open("w", encoding="ascii") as out:
        reference, contigs = _header(bam, demo)
        for read in bam.fetch(until_eof=True):
            if read.flag & bam_coverage.EXCLUDED_FLAGS or read.reference_name not in contigs or read.mapping_quality < MIN_MAPQ:
                continue
            chrom = read.reference_name
            start = read.reference_start
            if paired:
                if not (read.is_proper_pair and read.next_reference_id == read.reference_id
                        and 0 < read.template_length <= MAX_PILEUP_FRAGMENT):
                    continue
                end = start + read.template_length
                extra = ""
            else:
                if read.is_paired or read.reference_end is None:
                    continue
                end = read.reference_end
                extra = "\t.\t0\t-" if read.is_reverse else "\t.\t0\t+"
            if not 0 <= start < end <= contigs[chrom]:
                raise ChipPeakError("BAM 中存在超出参考范围的读段或片段。")
            out.write(f"{_canonical(chrom)}\t{start}\t{end}{extra}\n")
            units += 1
    if units == 0:
        raise ChipPeakError("BAM 没有满足筛选条件的常染色体比对。")
    return reference, {_canonical(name): size for name, size in contigs.items()}, units


def write_demo_bam(path, *, treatment, paired=True, human_header=False, signal_offset=0):
    import pysam

    lengths = AUTOSOMES if human_header else {"chr1": 80_000}
    header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": name, "LN": size} for name, size in lengths.items()]}
    background = list(range(400, 78_000, 160 if treatment else 105))
    signal = list(range(19_920 + signal_offset, 20_121 + signal_offset)) if treatment else []
    segments = []
    for i, start in enumerate(sorted(background + signal)):
        if paired:
            length = 140 + (i % 21)
            segments.extend(((start, i, 99, start + length - 45, length),
                             (start + length - 45, i, 147, start, -length)))
        else:
            segments.append((start, i, 16 if i % 2 else 0, -1, 0))
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for start, index, flag, mate, length in sorted(segments):
            read = pysam.AlignedSegment(bam.header)
            read.query_name = f"chip-{index}"
            read.query_sequence = "A" * 45
            read.query_qualities = [35] * 45
            read.flag = flag
            read.reference_id, read.reference_start = 0, start
            read.cigarstring = "45M"
            read.mapping_quality = 60
            read.template_length = length
            if mate >= 0:
                read.next_reference_id, read.next_reference_start = 0, mate
            bam.write(read)


def run_macs(command, work, *, timeout=240):
    try:
        result = subprocess.run(command, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                timeout=timeout, check=False)
    except subprocess.TimeoutExpired as error:
        raise ChipPeakError("MACS3 峰检测超时。") from error
    except OSError as error:
        raise ChipPeakError("无法启动计算主机上的 MACS3。") from error
    if result.returncode:
        raise ChipPeakError("MACS3 未完成峰检测。请核对输入和安装环境。")
    return result.stdout.decode("utf-8", errors="replace").strip()


def write_narrowpeak(source, target, contigs):
    counts = Counter()
    with source.open(encoding="ascii") as stream, target.open("w", encoding="ascii") as out:
        for line in stream:
            if not line.strip():
                continue
            fields = line.strip().split("\t")
            if len(fields) != 10:
                raise ChipPeakError("MACS3 未输出预期的 narrowPeak 格式。")
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            if not 0 <= start < end <= contigs.get(chrom, 0):
                raise ChipPeakError("MACS3 返回超出参考范围的峰坐标。")
            if not all(isfinite(float(value)) for value in fields[6:9]):
                raise ChipPeakError("MACS3 返回了无效的峰统计。")
            out.write("\t".join(fields) + "\n")
            counts[chrom] += 1
    return counts


def _report(directory, counts, treatment, control, plan):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(7.5, 2.9), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    top = sorted(counts, key=counts.get, reverse=True)[:12]
    if top:
        axis.bar(top, [counts[name] for name in top], color="#1e7970")
    else:
        axis.text(.5, .55, "No peaks at the selected threshold", ha="center", transform=axis.transAxes)
    axis.set(ylabel="Narrow peaks", ylim=(0, max(1, max(counts.values(), default=0)) * 1.15))
    axis.yaxis.set_major_locator(MaxNLocator(integer=True))
    save_figure(figure, directory / "plot.png")
    unit = "片段" if plan["layout"] == "paired-end" else "读段"
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{TITLE}</title>
<style>body{{font:16px/1.6 system-ui;margin:32px auto;max-width:780px;padding:0 16px;color:#193442}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><ul><li>窄峰 {sum(counts.values()):,}</li><li>ChIP 进入 MACS3 的{unit} {treatment:,}</li>
<li>Input 进入 MACS3 的{unit} {control:,}</li><li>q 值阈值 {plan["qvalue"]:g}</li></ul>
<p>计入 MAPQ ≥ {MIN_MAPQ} 的主比对，排除重复标记和质控失败记录。MACS3 对同坐标的输入仅保留一个。</p>
<p>当前结果是单对样本的候选峰。<a href="{CITATION}">MACS3 callpeak 文档</a></p></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, plan, sources):
    demo = mode == "demo"
    paired = plan["layout"] == "paired-end"
    try:
        with TemporaryDirectory(prefix="chip-peaks-", dir=directory) as scratch:
            work = Path(scratch)
            if demo:
                sources = [work / "chip.bam", work / "input.bam"]
                for treatment, source in zip((True, False), sources):
                    write_demo_bam(source, treatment=treatment)
            progress(18, "正在核对比对参考，并准备 ChIP 和 Input 信号。")
            targets = [work / "chip.bed", work / "input.bed"]
            staged = [stage_bed(source, target, paired, demo) for source, target in zip(sources, targets, strict=True)]
            (first, sizes, treatment), (second, _, control) = staged
            if first != second:
                raise ChipPeakError("ChIP 与 Input 的 BAM 头参考序列或长度不一致。")
            progress(45, "正在运行 MACS3 窄峰检测。")
            cmd = ["macs3", "callpeak", "-t", "chip.bed", "-c", "input.bed", "-n", "chip",
                   "-f", "BEDPE" if paired else "BED", "-g", "80000" if demo else "hs",
                   "-q", str(plan["qvalue"]), "--keep-dup", "1"]
            if not paired:
                cmd.extend(("--nomodel", "--extsize", str(plan["fragment_length"])))
            run_macs(cmd, work)
            counts = write_narrowpeak(work / "chip_peaks.narrowPeak", directory / PEAKS, sizes)
            version = run_macs(["macs3", "--version"], work)
    except (OSError, ValueError) as error:
        if isinstance(error, ChipPeakError):
            raise
        raise ChipPeakError("无法读取 BAM 或峰检测输出。") from error
    progress(83, "正在生成窄峰摘要。")
    _report(directory, counts, treatment, control, plan)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "layout": plan["layout"],
                             "genome": "synthetic" if demo else "GRCh38", "compute_host": socket.gethostname(),
                             "treatment_job_id": plan.get("treatment_job_id"), "control_job_id": plan.get("control_job_id"),
                             "summary": {"peaks": sum(counts.values()), "chromosomes": len(counts),
                                         "treatment_units": treatment, "control_units": control},
                             "thresholds": {"qvalue": plan["qvalue"], "min_mapq": MIN_MAPQ,
                                            "single_end_fragment_length": plan["fragment_length"]},
                             "macs3": version, "citation": CITATION})
    return list(OUTPUTS)
