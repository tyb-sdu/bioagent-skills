"""Align cleaned short-read DNA FASTQ to a reference with Bowtie 2."""

import base64
from contextlib import ExitStack, closing
from gzip import BadGzipFile, GzipFile
from hashlib import sha256
from importlib.metadata import version
from io import BytesIO
from itertools import zip_longest
import os
from pathlib import Path
from random import Random
import re
from shutil import which
import socket
import subprocess
from tempfile import TemporaryDirectory
from zipfile import BadZipFile, ZipFile
from zlib import error as ZlibError

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from . import fastq_qc
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    import fastq_qc
    from public_source import write_record


WORKFLOW_ID = "short-read-alignment"
TITLE = "短读段参考基因组比对"
DEFAULT_REQUEST = "演示清洗后的双端 DNA 读段比对与 BAM 排序"
BAM, BAI = "alignment.bam", "alignment.bam.bai"
OUTPUTS = ("report.html", "plot.png", BAM, BAI, "run.json")
INPUT_R1, INPUT_R2, REFERENCE = "alignment-r1.upload", "alignment-r2.upload", "reference.upload"
MAX_REFERENCE_BYTES, MAX_REFERENCE_EXPANDED = 8 * 1024**2, 64 * 1024**2
MODES = ("single-end", "paired-end")
ALIAS = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]{0,59}")
CONTIG = re.compile(rb"[A-Za-z0-9_.:-]{1,120}")
DNA = re.compile(rb"[ACGTRYKMSWBDHVN]+", re.IGNORECASE)
INDEX_PARTS = ("1", "2", "3", "4", "rev.1", "rev.2")
CITATIONS = {
    "Bowtie 2 使用手册": "https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml",
    "SAMtools 排序说明": "https://www.htslib.org/doc/samtools-sort.html",
}
METHOD = "Bowtie 2 将 DNA 短读段比对到参考基因组，再按参考坐标排序并生成 BAM 索引。"
LIMITS = "使用基因组 DNA 短读段。双端按 FR 方向协同比对。RNA 剪接比对需要专用流程。"


class AlignmentError(ValueError):
    """Invalid read inputs, reference or alignment result."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "Bowtie 2 / pysam", "outputs": list(OUTPUTS),
             "input_modes": ["demo", *MODES], "description": METHOD}]


def require_analysis_dependencies():
    fastq_qc.require_analysis_dependencies()
    try:
        import pysam
    except (ImportError, OSError) as error:
        raise AlignmentError('计算主机须安装 ".[read-alignment]"。') from error
    if not which("bowtie2") or not which("bowtie2-build"):
        raise AlignmentError("计算主机须安装 Bowtie 2，并在 PATH 上提供 bowtie2 和 bowtie2-build。")


def _index_prefix(alias):
    if not isinstance(alias, str) or not ALIAS.fullmatch(alias):
        raise AlignmentError("参考索引编号须为 1 至 60 个字母、数字、下划线或连字符，并以字母或数字开头。")
    root = os.environ.get("BIOAGENT_BOWTIE2_REFERENCE_DIR")
    if not root:
        raise AlignmentError("计算主机尚未配置预建参考索引。")
    prefix = Path(root).expanduser().resolve() / alias
    for suffix in ("bt2", "bt2l"):
        if all(prefix.with_name(f"{alias}.{part}.{suffix}").is_file() for part in INDEX_PARTS):
            return prefix
    raise AlignmentError("计算主机找不到该参考编号的完整 Bowtie 2 索引。")


def prepare_plan(request, *, r1=None, r2=None, reference=None, reference_alias=None, parent=None, layout=None):
    if r2 is not None and r1 is None:
        raise AlignmentError("双端比对请同时提供 R1 和 R2。")
    if parent is not None and r1 is not None:
        raise AlignmentError("请从清洗任务或上传文件中选择一种读段来源。")
    demo = parent is None and r1 is None and reference is None and reference_alias is None
    if not demo and ((parent is None and r1 is None) or (reference is None) == (reference_alias is None)):
        raise AlignmentError("请提供清洗后的读段，并选择上传参考 FASTA 或使用一个预建索引。")
    if reference is not None and (not isinstance(reference, bytes) or not 0 < len(reference) <= MAX_REFERENCE_BYTES):
        raise AlignmentError("参考 FASTA 须非空且不超过 8 MiB。")
    if reference_alias is not None:
        _index_prefix(reference_alias)
    if r1 is not None:
        fastq_qc.check_input(r1)
        if r2 is not None:
            fastq_qc.check_input(r2)
    layout = layout or ("paired-end" if demo or r2 is not None else "single-end")
    ref_label = "内置合成参考" if demo else f"索引 {reference_alias}" if reference_alias else "上传参考 FASTA"
    source_label = "教学读段" if demo else "来自清洗任务" if parent is not None else "上传的清洗读段"
    read_label = "双端" if layout == "paired-end" else "单端"
    plan = {"id": WORKFLOW_ID, "title": TITLE, "engine": "Bowtie 2 / pysam", "request": request,
            "input_mode": "demo" if demo else layout, "layout": layout, "outputs": list(OUTPUTS),
            "input_summary": f"{read_label}{source_label} · {ref_label}", "method": METHOD,
            "limitations": LIMITS, "compute": "计算主机 CPU"}
    if parent is not None:
        plan["source_job_id"] = parent
    if reference_alias is not None:
        plan["reference_alias"] = reference_alias
    return plan


def _synthetic():
    rng = Random(279)
    sequence = "".join(rng.choices("ACGT", k=720))
    reference = f">synthetic-chr\n{sequence}\n".encode("ascii")
    complement = str.maketrans("ACGT", "TGCA")
    reads = [[], []]
    for number, start in enumerate((320, 40, 180), 1):
        for mate, insert in enumerate((sequence[start:start + 55],
                                       sequence[start + 105:start + 160].translate(complement)[::-1])):
            reads[mate].append(f"@read-{number}/{mate + 1}\n{insert}\n+\n{'I' * 55}\n")
    return reference, tuple("".join(records).encode("ascii") for records in reads)


def stage_reference(raw, target):
    source = BytesIO(raw)
    stream = GzipFile(fileobj=source) if raw.startswith(fastq_qc.GZIP_MAGIC) else source
    seen, size, bases, record_bases = set(), 0, 0, 0
    try:
        with source, stream, target.open("wb") as output:
            while line := stream.readline(MAX_REFERENCE_EXPANDED + 1):
                size += len(line)
                if size > MAX_REFERENCE_EXPANDED:
                    raise AlignmentError("参考 FASTA 展开后不能超过 64 MiB。")
                line = line.strip()
                if not line:
                    continue
                if line.startswith(b">"):
                    if seen and not record_bases:
                        raise AlignmentError("参考 FASTA 含空序列。")
                    parts = line[1:].split(maxsplit=1)
                    if not parts or not CONTIG.fullmatch(parts[0]) or parts[0] in seen or len(seen) >= 10_000:
                        raise AlignmentError("参考 FASTA 的序列编号须唯一、简短，且序列数最多 10,000。")
                    seen.add(parts[0])
                    output.write(b">" + parts[0] + b"\n")
                    record_bases = 0
                else:
                    if not seen or not DNA.fullmatch(line):
                        raise AlignmentError("参考文件须为有效的 DNA FASTA。")
                    output.write(line.upper() + b"\n")
                    record_bases += len(line)
                    bases += len(line)
    except (BadGzipFile, EOFError, ZlibError) as error:
        raise AlignmentError("参考 FASTA 的 gzip 文件已损坏。") from error
    if not seen or not record_bases:
        raise AlignmentError("参考 FASTA 含空序列或没有序列。")
    return {"sha256": sha256(raw).hexdigest(), "contigs": len(seen), "bases": bases}


def _read_bounded(stream, limit):
    raw = stream.read(limit + 1)
    if len(raw) > limit:
        raise AlignmentError("读段文件超过大小限制。")
    return raw


def _read_inputs(directory, paths, source, demo):
    if demo is not None:
        return demo[:len(paths)]
    if source is not None:
        return read_cleaned_archive(source, len(paths) == 2)
    return tuple((directory / name).read_bytes() for name in (INPUT_R1, INPUT_R2)[:len(paths)])


def read_cleaned_archive(source, paired):
    filenames = ("cleaned-r1.fastq.gz", "cleaned-r2.fastq.gz") if paired else ("cleaned.fastq.gz",)
    try:
        with ZipFile(source) as archive:
            return tuple(_read_bounded_file(archive, name) for name in filenames)
    except (OSError, KeyError, BadZipFile, ZlibError) as error:
        raise AlignmentError("清洗任务的 FASTQ 结果无法读取。") from error


def _read_bounded_file(archive, name):
    with archive.open(name) as stream:
        return _read_bounded(stream, 2 * fastq_qc.MAX_EXPANDED_BYTES)


def _mate_id(header):
    return re.sub(r"/[12]$", "", header.split()[0])


def stage_reads(raw_files, paths, *, from_archive):
    with ExitStack() as stack:
        records = [stack.enter_context(closing(fastq_qc.read_records(raw, cleaned=from_archive))) for raw in raw_files]
        total, _ = stage_records(records, paths)
    return total


def stage_records(records, paths, *, checkpoint=None):
    with ExitStack() as stack:
        streams = [stack.enter_context(path.open("wb")) for path in paths]
        hashes = [sha256() for _ in paths]
        total = 0
        batches = zip(*records) if len(records) == 1 else _paired_records(*records)
        for batch in batches:
            for stream, digest, (header, sequence, quality) in zip(streams, hashes, batch, strict=True):
                identifier = header.split()[0]
                try:
                    prefix = f"@{identifier}\n{sequence}\n+\n".encode("ascii")
                except UnicodeEncodeError as error:
                    raise AlignmentError("比对使用 ASCII 读段编号。") from error
                row = prefix + quality + b"\n"
                stream.write(row)
                digest.update(row)
            total += len(batch)
            if checkpoint is not None and total % 100_000 == 0:
                checkpoint()
    if not total:
        raise AlignmentError("FASTQ 中没有可用于比对的读段。")
    return total, [digest.hexdigest() for digest in hashes]


def _paired_records(forward, reverse):
    for r1, r2 in zip_longest(forward, reverse):
        if r1 is None or r2 is None or _mate_id(r1[0]) != _mate_id(r2[0]):
            raise AlignmentError("R1 和 R2 的读段标识、顺序或数量不匹配。")
        yield r1, r2


def _command(args, failure, *, timeout=240):
    try:
        result = subprocess.run(args, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, timeout=timeout, check=False)
    except subprocess.TimeoutExpired as error:
        raise AlignmentError("比对或参考索引构建超时。对于较大的参考请使用预建索引。") from error
    except OSError as error:
        raise AlignmentError("无法启动计算主机上的 Bowtie 2。") from error
    if result.returncode:
        raise AlignmentError(failure)


def _align(prefix, paths, sam, *, timeout=240):
    args = ["bowtie2", "--threads", "1", "--seed", "0", "--very-sensitive", "-x", str(prefix), "-S", str(sam)]
    if len(paths) == 2:
        args.extend(("--fr", "-X", "1000", "-1", str(paths[0]), "-2", str(paths[1])))
    else:
        args.extend(("-U", str(paths[0])))
    _command(args, "Bowtie 2 未完成。请检查参考索引、输入 FASTQ 和计算主机。", timeout=timeout)


def _sort_and_measure(directory, work, sam, expected):
    import pysam

    bam = directory / BAM
    try:
        pysam.sort("-@", "1", "-m", "128M", "-T", str(work / "sort"), "-o", str(bam), str(sam))
        pysam.index(str(bam))
        mapped, proper, total = 0, 0, 0
        with pysam.AlignmentFile(bam, "rb") as handle:
            for read in handle.fetch(until_eof=True):
                if not read.is_secondary and not read.is_supplementary:
                    total += 1
                    mapped += not read.is_unmapped
                    proper += read.is_proper_pair and not read.is_unmapped
    except (OSError, ValueError, pysam.SamtoolsError) as error:
        raise AlignmentError("无法生成可索引的坐标排序 BAM。") from error
    if total != expected:
        raise AlignmentError("BAM 的主记录数与输入读段数不一致。")
    return {"reads": total, "mapped": mapped, "unmapped": total - mapped, "properly_paired": proper,
            "mapped_fraction": mapped / total}


def _report(directory, stats, layout):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(7.3, 2.3), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    axis.barh(["Primary reads"], [stats["mapped"]], color="#177a74", label="Mapped")
    axis.barh(["Primary reads"], [stats["unmapped"]], left=stats["mapped"], color="#aebac4", label="Unmapped")
    axis.set(xlim=(0, stats["reads"]), xlabel="Read count")
    axis.legend(frameon=False, loc="upper right")
    save_figure(figure, directory / "plot.png")
    chart = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    citations = " · ".join(f'<a href="{url}">{label}</a>' for label, url in CITATIONS.items())
    paired = (f'<li>正确配对的读段 {stats["properly_paired"]:,}</li>' if layout == "paired-end" else "")
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.6 system-ui;margin:32px auto;max-width:800px;padding:0 16px;color:#193442}}
img{{width:100%;height:auto}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1>
<ul><li>输入读段 {stats["reads"]:,}</li><li>已比对 {stats["mapped"]:,}（{stats["mapped_fraction"]:.2%}）</li>
<li>未比对 {stats["unmapped"]:,}</li>{paired}</ul>
<img alt="已比对和未比对读段数" src="data:image/png;base64,{chart}">
<p>统计按主记录计数。双端数据每端单独计数。正确配对使用 BAM 的 proper pair 标志。</p>
<p>{METHOD}{LIMITS} 双端最大插入片段 1,000 bp。</p><p>{citations}</p></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, plan, source, staged=None, timeout=240):
    demo_ref, demo_reads = _synthetic() if mode == "demo" else (None, None)
    layout = plan["layout"]
    with TemporaryDirectory(prefix="bowtie2-", dir=directory) as temporary:
        work = Path(temporary)
        progress(12, "正在检查清洗后的读段。")
        if staged is None:
            reads = [work / f"reads-{index}.fastq" for index in range(2 if layout == "paired-end" else 1)]
            raw_reads = _read_inputs(directory, reads, source, demo_reads)
            expected = stage_reads(raw_reads, reads, from_archive=source is not None)
            read_hashes = [sha256(raw).hexdigest() for raw in raw_reads]
            del raw_reads
        else:
            reads, expected, read_hashes = staged

        progress(28, "正在准备参考基因组索引。")
        alias = plan.get("reference_alias")
        if alias is not None:
            prefix = _index_prefix(alias)
            provenance = {"source": "host-index", "alias": alias}
        else:
            fasta, prefix = work / "reference.fasta", work / "reference"
            raw_reference = demo_ref if demo_ref is not None else (directory / REFERENCE).read_bytes()
            provenance = {"source": "synthetic" if demo_ref is not None else "uploaded",
                          **stage_reference(raw_reference, fasta)}
            _command(["bowtie2-build", "--quiet", "--threads", "1", str(fasta), str(prefix)],
                     "Bowtie 2 索引构建失败。请检查参考 FASTA 或使用预建索引。")

        progress(55, "正在运行 Bowtie 2 短读段比对。")
        sam = work / "alignments.sam"
        _align(prefix, reads, sam, timeout=timeout)
        progress(78, "正在按坐标排序 BAM 并生成索引。")
        summary = _sort_and_measure(directory, work, sam, expected)
    _report(directory, summary, layout)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "layout": layout,
                             "compute_host": socket.gethostname(), "reference": provenance, "summary": summary,
                             "read_sha256": read_hashes, "source_job_id": plan.get("source_job_id"),
                             "versions": {"pysam": version("pysam")}, "citations": CITATIONS})
    return list(OUTPUTS)
