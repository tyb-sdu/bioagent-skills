"""Summarize sequencing read length, composition and Phred+33 quality."""

import base64
from collections import Counter
from contextlib import closing
import csv
from hashlib import sha256
from importlib.metadata import version
import re
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from .plots import require_analysis_dependencies
    from .public_source import write_record
    from .table_input import GZIP_MAGIC, decoded_lines
else:
    from figure_export import REPORT_STYLE, save_figure
    from plots import require_analysis_dependencies
    from public_source import write_record
    from table_input import GZIP_MAGIC, decoded_lines


WORKFLOW_ID = "fastq-read-qc"
TITLE = "FASTQ 读段质控"
DEFAULT_REQUEST = "演示 FASTQ 读长和碱基质量质控"
INPUT_NAME = "reads.fastq"
LENGTHS, CYCLES, ARCHIVE = "fastq-lengths.csv", "fastq-cycles.csv", "fastq-qc.zip"
OUTPUTS = ("report.html", "plot.png", LENGTHS, CYCLES, ARCHIVE, "run.json")
MAX_UPLOAD_BYTES, MAX_EXPANDED_BYTES, MAX_MCP_BYTES = 16 * 1024**2, 64 * 1024**2, 512 * 1024
MAX_READ_LENGTH, MAX_PROFILE_POSITIONS = 100_000, 300
NUCLEOTIDES = re.compile(r"[ACGTURYKMSWBDHVN]+", re.IGNORECASE | re.ASCII)
QUALITY = re.compile(r"[!-~]+")
PHRED_OFFSET = 33
SUMMARY_INTS = ("reads", "bases", "min_length", "max_length", "called_acgt_bases", "gc_bases",
                "n_bases", "q20_bases", "q30_bases", "profile_positions")
METHOD = "统计读段和碱基数、读长、GC、N、平均 Phred 质量及 Q20/Q30。"
LIMITS = f"每次分析一个文件，采用 Phred+33 编码。全文件参与汇总，逐位置曲线展示前 {MAX_PROFILE_POSITIONS} 个位置。"
REFERENCES = {
    "FastQC · Per Base Sequence Quality": "https://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/3%20Analysis%20Modules/2%20Per%20Base%20Sequence%20Quality.html",
    "Biopython · FASTQ and quality scores": "https://biopython.org/docs/latest/api/Bio.SeqIO.QualityIO.html",
}
DEMO = b"""@demo-1
AACCGGTN
+
IIIII?5!
@demo-2
ACGTACGT
+
IIII5555
@demo-3
NNACGT
+
!!??55
"""


class FastqError(ValueError):
    """Invalid, truncated or unsupported FASTQ input."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "Python / Matplotlib", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "fastq"], "description": METHOD}]


def _sequence(lines, header, start_line):
    pieces, length = [], 0
    for line_number, value in lines:
        if value.startswith("+"):
            repeated = value[1:].rstrip()
            if repeated and repeated != header:
                raise FastqError(f"第 {line_number} 行的 + 标识与读段头不一致。")
            if not length:
                raise FastqError(f"第 {start_line} 行的读段没有序列。")
            return "".join(pieces).upper(), length
        if not NUCLEOTIDES.fullmatch(value):
            raise FastqError(f"第 {line_number} 行须为有效的 IUPAC 核苷酸字符。")
        length += len(value)
        if length > MAX_READ_LENGTH:
            raise FastqError(f"第 {start_line} 行的读段超过 {MAX_READ_LENGTH:,} 个碱基。")
        pieces.append(value)
    raise FastqError(f"第 {start_line} 行起始的读段缺少 + 分隔行。")


def _qualities(lines, length, start_line):
    pieces, observed = [], 0
    for line_number, value in lines:
        if not QUALITY.fullmatch(value):
            raise FastqError(f"第 {line_number} 行含无效的 Phred+33 质量字符。")
        observed += len(value)
        if observed > length:
            raise FastqError(f"第 {start_line} 行起始的读段序列与质量长度不一致。")
        pieces.append(value)
        if observed == length:
            return "".join(pieces).encode("ascii")
    raise FastqError(f"第 {start_line} 行起始的读段质量被截断，序列与质量长度不一致。")


def read_records(raw, *, cleaned=False):
    """Read validated FASTQ records, allowing downstream tools to emit zero reads."""
    upload_limit = MAX_EXPANDED_BYTES * 2 if cleaned else MAX_UPLOAD_BYTES
    expanded_limit = MAX_EXPANDED_BYTES + int(cleaned)
    if not isinstance(raw, bytes) or not 0 < len(raw) <= upload_limit:
        raise FastqError(f"FASTQ 文件须非空且不超过 {upload_limit // 1024**2} MiB。")
    with closing(decoded_lines(raw, "FASTQ 文件", expanded_limit, error=FastqError)) as lines:
        yield from records_from_lines(lines, allow_empty=cleaned)


def records_from_lines(lines, *, allow_empty=False):
    found = False
    for line_number, value in lines:
        if not value.startswith("@") or not value[1:].strip():
            raise FastqError(f"第 {line_number} 行须以 @ 开头并包含读段标识。")
        header = value[1:].rstrip()
        sequence, length = _sequence(lines, header, line_number)
        quality = _qualities(lines, length, line_number)
        found = True
        yield header, sequence, quality
    if not found and not allow_empty:
        raise FastqError("FASTQ 文件没有读段。")


def check_input(raw):
    with closing(read_records(raw)) as records:
        next(records)


def prepare_plan(request, *, table=None):
    demo = table is None
    raw = DEMO if demo else table
    check_input(raw)
    label = "内置 FASTQ 示例" if demo else "上传的压缩 FASTQ" if raw.startswith(GZIP_MAGIC) else "上传的 FASTQ"
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "Python / Matplotlib", "request": request,
            "input_mode": "demo" if demo else "fastq", "outputs": list(OUTPUTS), "input_summary": label,
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU"}


def summarize(records):
    lengths, quality_counts = Counter(), Counter()
    coverage = [0] * MAX_PROFILE_POSITIONS
    quality_sum = [0] * MAX_PROFILE_POSITIONS
    q30_counts = [0] * MAX_PROFILE_POSITIONS
    gc = called = n_bases = 0
    for _, sequence, quality in records:
        lengths[len(sequence)] += 1
        gc_here = sequence.count("G") + sequence.count("C")
        gc += gc_here
        called += gc_here + sequence.count("A") + sequence.count("T")
        n_bases += sequence.count("N")
        quality_counts.update(quality)
        for position, code in enumerate(quality[:MAX_PROFILE_POSITIONS]):
            score = code - PHRED_OFFSET
            coverage[position] += 1
            quality_sum[position] += score
            q30_counts[position] += score >= 30

    reads, bases = sum(lengths.values()), sum(quality_counts.values())
    min_length, max_length = min(lengths, default=0), max(lengths, default=0)
    positions = min(max_length, MAX_PROFILE_POSITIONS)
    q20 = sum(count for code, count in quality_counts.items() if code - PHRED_OFFSET >= 20)
    q30 = sum(count for code, count in quality_counts.items() if code - PHRED_OFFSET >= 30)
    summary = {"reads": reads, "bases": bases, "min_length": min_length, "max_length": max_length,
               "mean_length": bases / reads if reads else None, "called_acgt_bases": called, "gc_bases": gc,
               "gc_fraction": gc / called if called else None, "n_bases": n_bases, "n_fraction": n_bases / bases if bases else None,
               "mean_phred": sum((code - PHRED_OFFSET) * count for code, count in quality_counts.items()) / bases if bases else None,
               "q20_bases": q20, "q30_bases": q30, "q20_fraction": q20 / bases if bases else None,
               "q30_fraction": q30 / bases if bases else None,
               "profile_positions": positions}
    cycles = [(index + 1, coverage[index], quality_sum[index] / coverage[index], q30_counts[index] / coverage[index])
              for index in range(positions)]
    return summary, sorted(lengths.items()), cycles


def write_csv(directory, name, fields, rows):
    with (directory / name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(fields)
        writer.writerows(rows)


def _plot(directory, lengths, cycles):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(10.8, 4.3), layout="constrained")
    FigureCanvasAgg(figure)
    length_axis, quality_axis = figure.subplots(1, 2)
    lengths_bp, counts = zip(*lengths)
    start, end = lengths_bp[0], lengths_bp[-1]
    color = "#286c8b"
    if end - start <= 35:
        length_axis.bar(lengths_bp, counts, color=color, width=.8)
    else:
        length_axis.hist(lengths_bp, bins=36, weights=counts, color=color, edgecolor="white")
    length_axis.set(title="Read length distribution", xlabel="Read length (bp)", ylabel="Reads")
    length_axis.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=7))
    length_axis.yaxis.set_major_locator(MaxNLocator(integer=True))
    positions, _, quality, _ = zip(*cycles)
    quality_axis.plot(positions, quality, color=color, linewidth=2, marker="." if len(positions) < 30 else None)
    quality_axis.axhline(20, linestyle="--", color="#b06a45", linewidth=1, label="Q20")
    quality_axis.axhline(30, linestyle=":", color="#55697b", linewidth=1.1, label="Q30")
    quality_axis.set(title="Mean base quality by position", xlabel="Position in read",
                     ylabel="Mean Phred score", ylim=(0, max(35, max(quality) * 1.12)))
    quality_axis.xaxis.set_major_locator(MaxNLocator(integer=True))
    quality_axis.legend(frameon=False, fontsize=8)
    for axis in (length_axis, quality_axis):
        axis.set_axisbelow(True)
        axis.grid(axis="y", alpha=.2)
        axis.spines[["top", "right"]].set_visible(False)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")


def _report(directory, summary):
    png = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    gc = f'{summary["gc_fraction"]:.2%}' if summary["gc_fraction"] is not None else "无 A/C/G/T 碱基"
    metrics = [
        ("读段数", f'{summary["reads"]:,}'), ("总碱基数", f'{summary["bases"]:,}'),
        ("读长范围", f'{summary["min_length"]:,}–{summary["max_length"]:,} bp'),
        ("平均读长", f'{summary["mean_length"]:.2f} bp'), ("GC 比例", gc),
        ("N 比例", f'{summary["n_fraction"]:.2%}'), ("平均 Phred 质量", f'{summary["mean_phred"]:.2f}'),
        ("Q20", f'{summary["q20_fraction"]:.2%}'), ("Q30", f'{summary["q30_fraction"]:.2%}'),
    ]
    rows = "".join(f'<tr><th scope="row">{label}</th><td>{value}</td></tr>' for label, value in metrics)
    sources = " · ".join(f'<a href="{url}">{label}</a>' for label, url in REFERENCES.items())
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:960px;padding:0 16px;color:#193442}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{padding:.3rem 1rem;text-align:left;border-bottom:1px solid #ccd4dd}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1>
<table><tbody>{rows}</tbody></table>
<img alt="读长分布与逐位置平均 Phred 质量" src="data:image/png;base64,{png}">
<p>GC 比例以 A/C/G/T 碱基为分母。N 比例及 Q20/Q30 以全部碱基为分母，Q20/Q30 分别统计 Phred ≥20 和 ≥30 的碱基。
逐位置统计以覆盖该位置的读段为分母。{LIMITS}</p>
<p>{sources}</p></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress):
    progress(15, "正在检查 FASTQ 记录并汇总碱基质量。")
    raw = DEMO
    if mode != "demo":
        with (directory / INPUT_NAME).open("rb") as stream:
            raw = stream.read(MAX_UPLOAD_BYTES + 1)
    summary, lengths, cycles = summarize(read_records(raw))
    progress(72, "正在绘制读长与碱基质量图。")
    write_csv(directory, LENGTHS, ("length_bp", "reads"), lengths)
    write_csv(directory, CYCLES, ("position", "reads_with_base", "mean_phred", "q30_fraction"), cycles)
    _plot(directory, lengths, cycles)
    _report(directory, summary)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             "summary": summary, "quality_encoding": "Phred+33", "source_sha256": sha256(raw).hexdigest(),
                             "input_compression": "gzip" if raw.startswith(GZIP_MAGIC) else "plain",
                             "versions": {"matplotlib": version("matplotlib")}, "citations": REFERENCES})
    with ZipFile(directory / ARCHIVE, "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "plot.png", "figure.svg", LENGTHS, CYCLES, "run.json"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
