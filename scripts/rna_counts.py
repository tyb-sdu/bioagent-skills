"""Align cleaned bulk RNA reads and count reads or fragments by gene."""

from contextlib import closing
import csv
from hashlib import sha256
import os
from pathlib import Path
from random import Random
import re
from shutil import which
import socket
import subprocess
from tempfile import TemporaryDirectory

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from . import bam_coverage, read_alignment, table_input
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    import bam_coverage
    import read_alignment
    import table_input
    from public_source import write_record


WORKFLOW_ID = "bulk-rnaseq-gene-counts"
TITLE = "bulk RNA-seq 基因计数"
DEFAULT_REQUEST = "演示从清洗后的 RNA-seq 读段生成基因计数"
COUNTS, ASSIGNMENT = "rna-gene-counts.tsv", "rna-assignment.tsv"
OUTPUTS = ("report.html", "plot.png", COUNTS, ASSIGNMENT, "run.json")
FASTA, GTF = "rna-reference.upload", "rna-annotation.upload"
MAX_GTF_BYTES, MAX_GTF_EXPANDED = 8 * 1024**2, 384 * 1024**2
MAX_GENES = 100_000
SAMPLE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}")
GENE_ID = re.compile(r"[A-Za-z0-9_.:-]{1,128}")
GENE_ATTR = re.compile(r'(?:^|;)\s*gene_id\s+"([^"]+)"\s*(?=;|$)')
STRANDS = {"unstranded": 0, "forward": 1, "reverse": 2}
METHOD = "HISAT2 进行剪接感知基因组比对，featureCounts 按 GTF 的外显子及 gene_id 生成原始计数。"
LIMITS = "每次处理一个 bulk RNA-seq 样本。单端按读段计数，双端按片段计数。"
CITATIONS = {"HISAT2": "https://daehwankimlab.github.io/hisat2/manual/",
             "featureCounts": "https://subread.sourceforge.net/featureCounts.html"}


class RnaCountsError(ValueError):
    """Invalid RNA-seq inputs or incomplete counting."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "HISAT2 / featureCounts",
             "outputs": list(OUTPUTS), "input_modes": ["demo", "single-end", "paired-end"], "description": METHOD}]


def require_analysis_dependencies():
    bam_coverage.require_analysis_dependencies()
    if not all(which(binary) for binary in ("hisat2", "hisat2-build", "featureCounts")):
        raise RnaCountsError("计算主机须安装 HISAT2 和 Subread，并将 hisat2、hisat2-build、featureCounts 加入 PATH。")


def _host_reference(alias):
    if not isinstance(alias, str) or not read_alignment.ALIAS.fullmatch(alias):
        raise RnaCountsError("参考编号须使用字母、数字、下划线或连字符。")
    root = os.environ.get("BIOAGENT_HISAT2_REFERENCE_DIR")
    if not root:
        raise RnaCountsError("计算主机尚未配置 HISAT2 参考目录。")
    prefix = Path(root).expanduser().resolve() / alias
    gtf = prefix.with_name(f"{alias}.gtf")
    if not gtf.is_file() or not any(all(prefix.with_name(f"{alias}.{i}.{suffix}").is_file() for i in range(1, 9))
                                    for suffix in ("ht2", "ht2l")):
        raise RnaCountsError("参考目录缺少完整 HISAT2 索引或同前缀的 GTF。")
    return prefix, gtf


def prepare_plan(request, *, parent, layout, options, reference, annotation):
    if options is None:
        options = {}
    if not isinstance(options, dict) or options.keys() - {"sample_id", "strand", "reference_alias"}:
        raise RnaCountsError("RNA-seq 计数参数无效。")
    sample_id, strand, alias = options.get("sample_id", "sample"), options.get("strand", "unstranded"), options.get("reference_alias")
    if not isinstance(sample_id, str) or not SAMPLE_ID.fullmatch(sample_id):
        raise RnaCountsError("样本编号须为 1 至 64 个字母、数字、点、下划线或连字符。")
    if not isinstance(strand, str) or strand not in STRANDS:
        raise RnaCountsError("请选择非链特异、正向链特异或反向链特异。")
    demo = parent is None
    uploaded = reference is not None or annotation is not None
    if demo and (uploaded or alias is not None):
        raise RnaCountsError("提供参考时也须提供已完成的 FASTQ 清洗任务。")
    if not demo:
        if (alias is not None) == uploaded or uploaded and (reference is None or annotation is None):
            raise RnaCountsError("请选择预建参考编号，或同时提供同一组装的 FASTA 和 GTF。")
        if alias is not None:
            _host_reference(alias)
        elif not (0 < len(reference) <= read_alignment.MAX_REFERENCE_BYTES and 0 < len(annotation) <= MAX_GTF_BYTES):
            raise RnaCountsError("FASTA 和 GTF 上传须非空，每份最多 8 MiB。")
    plan = {"id": WORKFLOW_ID, "title": TITLE, "engine": "HISAT2 / featureCounts", "request": request,
            "input_mode": "demo" if demo else layout, "outputs": list(OUTPUTS),
            "input_summary": "内置双端合成读段与注释" if demo else "已完成的 FASTQ 清洗任务与指定参考",
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU",
            "layout": "paired-end" if demo else layout, "sample_id": sample_id, "strand": strand}
    if parent is not None:
        plan["source_job_id"] = parent
    if alias is not None:
        plan["reference_alias"] = alias
    return plan


def _demo():
    rng = Random(112)
    ref = list(rng.choices("ACGT", k=930))
    ref[140:142], ref[298:300] = "GT", "AG"
    ref = "".join(ref)
    genomic = f">demo-rna\n{ref}\n".encode("ascii")
    exons = (("GeneA", 21, 140), ("GeneA", 301, 460), ("GeneB", 601, 850), ("GeneZero", 875, 920))
    gtf = "".join(f'demo-rna\tDemo\texon\t{start}\t{end}\t.\t+\t.\tgene_id "{gene}"; transcript_id "{gene}.1";\n'
                  for gene, start, end in exons).encode("ascii")
    complements = str.maketrans("ACGT", "TGCA")
    reads = [[], []]
    for i in range(7):
        if i < 4:
            r1 = ref[100 + i:140] + ref[300:340 + i]
            r2 = ref[355 + i:435 + i]
        else:
            r1, r2 = ref[601 + i:681 + i], ref[710 + i:790 + i]
        for mate, sequence in enumerate((r1, r2.translate(complements)[::-1])):
            reads[mate].append(f"@rna-{i}/{mate + 1}\n{sequence}\n+\n{'I' * len(sequence)}\n")
    return genomic, gtf, tuple("".join(mate).encode("ascii") for mate in reads)


def _execute(work, command, seconds=240):
    try:
        result = subprocess.run(command, cwd=work, capture_output=True, timeout=seconds, check=False)
    except subprocess.TimeoutExpired as error:
        raise RnaCountsError(f"{command[0]} 运行超时。") from error
    except OSError as error:
        raise RnaCountsError(f"无法启动 {command[0]}。") from error
    if result.returncode:
        raise RnaCountsError(f"{command[0]} 未完成。请核对 FASTQ、参考与注释是否匹配。")
    return (result.stdout or result.stderr).decode("utf-8", errors="replace").strip()


def _write_annotation(lines, target, contigs):
    observed = set()
    with target.open("w", newline="\n", encoding="utf-8") as stream:
        for line in lines:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise RnaCountsError("注释须为九列 GTF。")
            if fields[2] != "exon":
                continue
            chrom, strand = fields[0], fields[6]
            gene = GENE_ATTR.search(fields[8])
            try:
                start, end = int(fields[3]), int(fields[4])
            except ValueError as error:
                raise RnaCountsError("GTF 的外显子坐标须为整数。") from error
            if chrom not in contigs or not 1 <= start <= end <= contigs[chrom]:
                raise RnaCountsError("GTF 的外显子名称或坐标与 FASTA 或索引不一致。")
            if strand not in ("+", "-") or gene is None or not GENE_ID.fullmatch(gene[1]):
                raise RnaCountsError("GTF 的外显子须有方向及有效的 gene_id。")
            observed.add(gene[1])
            if len(observed) > MAX_GENES:
                raise RnaCountsError("GTF 的基因数量超过 100,000。")
            stream.write(line.rstrip("\r\n") + "\n")
    if not observed:
        raise RnaCountsError("GTF 中没有可用于计数的外显子。")
    return observed


def _reference(work, directory, demo_ref, plan):
    alias = plan.get("reference_alias")
    if alias is not None:
        prefix, gtf = _host_reference(alias)
        return prefix, gtf, {"alias": alias}
    raw = demo_ref if demo_ref is not None else (directory / FASTA).read_bytes()
    path, prefix = work / "reference.fa", work / "index"
    record = read_alignment.stage_reference(raw, path)
    _execute(work, ["hisat2-build", "-q", "-p", "1", str(path), str(prefix)])
    return prefix, None, record


def _align(work, prefix, reads, sam, *, timeout=240):
    command = ["hisat2", "-p", "1", "--seed", "0", "-x", str(prefix), "-S", str(sam)]
    if len(reads) == 1:
        command.extend(("-U", str(reads[0])))
    else:
        command.extend(("-1", str(reads[0]), "-2", str(reads[1])))
    _execute(work, command, seconds=timeout)


def _alignment_stats(sam):
    import pysam

    spliced = 0
    with pysam.AlignmentFile(str(sam), "r") as records:
        contigs = dict(zip(records.references, records.lengths))
        for read in records:
            if not (read.is_unmapped or read.is_secondary or read.is_supplementary):
                spliced += any(operation == 3 for operation, _ in read.cigartuples or ())
    return contigs, spliced


def _count(work, out, sam, genes, sample_id, strand, paired, expected_units, *, timeout=240):
    count_path = work / "counts.tsv"
    command = ["featureCounts", "-T", "1", "-t", "exon", "-g", "gene_id",
               "-a", "exons.gtf", "-s", str(STRANDS[strand]), "--primary", "-o", str(count_path)]
    if paired:
        command.extend(("-p", "--countReadPairs", "-B"))
    _execute(work, [*command, str(sam)], seconds=timeout)
    assigned = 0
    statuses = {}
    with (work / "counts.tsv.summary").open(encoding="utf-8", newline="") as stream:
        records = csv.reader(stream, delimiter="\t")
        next(records)
        for status, value in records:
            statuses[status] = int(value)
    with count_path.open(encoding="utf-8", newline="") as stream, (out / COUNTS).open("w", encoding="utf-8", newline="") as output:
        records = csv.reader(stream, delimiter="\t")
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(("feature_id", sample_id))
        header = next(row for row in records if not row[0].startswith("#"))
        if len(header) != 7 or header[0] != "Geneid":
            raise RnaCountsError("featureCounts 未生成预期的单样本计数。")
        observed = set()
        for row in records:
            gene, value = row[0], int(row[-1])
            if gene not in genes or gene in observed or value < 0:
                raise RnaCountsError("featureCounts 返回了无效的基因计数。")
            observed.add(gene)
            assigned += value
            writer.writerow((gene, value))
    if genes != observed or statuses.get("Assigned") != assigned or not 0 <= assigned <= expected_units:
        raise RnaCountsError("基因计数总量与 featureCounts 汇总不符。")
    with (out / ASSIGNMENT).open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(("status", "count"))
        writer.writerows(statuses.items())
    return assigned


def _report(directory, stats, paired):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(7.5, 2.5), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    axis.barh(("Assigned", "Not assigned"), (stats["assigned"], stats["input_units"] - stats["assigned"]),
              color=("#187971", "#a3b0bb"))
    axis.xaxis.set_major_locator(MaxNLocator(integer=True))
    axis.set(xlabel="Fragments" if paired else "Reads")
    save_figure(figure, directory / "plot.png")
    unit = "片段" if paired else "读段"
    links = " · ".join(f'<a href="{url}">{name}</a>' for name, url in CITATIONS.items())
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.6 system-ui;margin:32px auto;max-width:780px;padding:0 16px;color:#193442}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1>
<ul><li>输入{unit} {stats["input_units"]:,}</li><li>分配至基因 {stats["assigned"]:,}（{stats["assigned_fraction"]:.2%}）</li>
<li>含剪接缺口的主比对读段 {stats["spliced_reads"]:,}</li><li>计数表基因 {stats["genes"]:,}</li></ul>
<p>{METHOD}{LIMITS} 保留零计数基因。</p><p>{links}</p></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, plan, source, staged=None, timeout=240):
    demo_ref, demo_gtf, demo_reads = _demo() if mode == "demo" else (None, None, None)
    paired = plan["layout"] == "paired-end"
    with TemporaryDirectory(prefix="rna-counts-", dir=directory) as scratch:
        work = Path(scratch)
        progress(12, "正在读取清洗后的 RNA-seq。")
        if staged is None:
            paths = [work / f"reads-{i}.fastq" for i in range(2 if paired else 1)]
            inputs = demo_reads if demo_reads is not None else read_alignment.read_cleaned_archive(source, paired)
            n_reads = read_alignment.stage_reads(inputs, paths, from_archive=source is not None)
            del inputs
            read_hashes = None
        else:
            paths, n_reads, read_hashes = staged
        units = n_reads // 2 if paired else n_reads
        progress(28, "正在准备 HISAT2 参考索引。")
        prefix, host_gtf, provenance = _reference(work, directory, demo_ref, plan)
        progress(47, "正在进行剪接感知比对。")
        sam = work / "alignment.sam"
        _align(work, prefix, paths, sam, timeout=timeout)
        contigs, spliced = _alignment_stats(sam)
        progress(72, "正在按外显子归集基因计数。")
        if host_gtf is None:
            raw = demo_gtf if demo_gtf is not None else (directory / GTF).read_bytes()
            provenance["annotation_sha256"] = sha256(raw).hexdigest()
            with closing(table_input.decoded_lines(raw, "GTF", MAX_GTF_EXPANDED, error=RnaCountsError)) as lines:
                genes = _write_annotation((line for _, line in lines), work / "exons.gtf", contigs)
        else:
            with host_gtf.open(encoding="utf-8") as lines:
                genes = _write_annotation(lines, work / "exons.gtf", contigs)
        assigned = _count(work, directory, sam, genes, plan["sample_id"], plan["strand"], paired, units, timeout=timeout)
        versions = {"hisat2": _execute(work, ["hisat2", "--version"]).splitlines()[0],
                    "featureCounts": _execute(work, ["featureCounts", "-v"]).splitlines()[0]}
    summary = {"input_units": units, "assigned": assigned, "assigned_fraction": assigned / units,
               "genes": len(genes), "spliced_reads": spliced}
    _report(directory, summary, paired)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "layout": plan["layout"],
                             "sample_id": plan["sample_id"], "strand": plan["strand"], "summary": summary,
                             "source_job_id": plan.get("source_job_id"), "reference": provenance,
                             "read_sha256": read_hashes,
                             "compute_host": socket.gethostname(), "versions": versions, "citations": CITATIONS})
    return list(OUTPUTS)
