"""Call small single-sample germline variants on autosomes."""

from hashlib import sha256
from pathlib import Path
import re
from shutil import which
import socket
import subprocess
from tempfile import TemporaryDirectory

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from . import bam_coverage, read_alignment
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    import bam_coverage
    import read_alignment
    from public_source import write_record


WORKFLOW_ID = "germline-small-variants"
TITLE = "单样本胚系小变异检测"
DEFAULT_REQUEST = "演示从 BAM 检测 SNP 和短 INDEL"
VCF, INDEX = "small-variants.vcf.gz", "small-variants.vcf.gz.tbi"
OUTPUTS = ("report.html", "plot.png", VCF, INDEX, "run.json")
MIN_MAPQ, MIN_BASEQ, MAX_DEPTH, MAX_INDEL = 20, 20, 250, 50
AUTOSOME = re.compile(r"(?:chr)?(?:[1-9]|1[0-9]|2[0-2])")
ALLELE = re.compile(r"[ACGT]+")
METHOD = "使用 BCFtools 对人类常染色体进行单样本二倍体胚系变异检测，输出 SNP 和短 INDEL。"
LIMITS = "科研探索用途。仅处理人类常染色体的单样本基因组 DNA 数据，使用对应的参考序列。"
CITATION = "https://samtools.github.io/bcftools/bcftools.html"


class VariantError(ValueError):
    """Invalid input or an incomplete variant-calling run."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "BCFtools / pysam",
             "outputs": list(OUTPUTS), "input_modes": ["demo", "alignment"], "description": METHOD}]


def require_analysis_dependencies():
    bam_coverage.require_analysis_dependencies()
    if not which("bcftools"):
        raise VariantError("计算主机须安装 BCFtools，并在 PATH 上提供 bcftools。")


def prepare_plan(request, parent, reference):
    plan = {"id": WORKFLOW_ID, "title": TITLE, "engine": "BCFtools / pysam", "request": request,
            "input_mode": "demo" if parent is None else "alignment", "outputs": list(OUTPUTS),
            "input_summary": "内置合成参考和 BAM" if parent is None else "已完成的比对任务及其原始参考",
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU"}
    if parent is not None:
        plan.update(source_job_id=parent, reference=reference)
    return plan


def _run(directory, args):
    try:
        result = subprocess.run(["bcftools", *args], cwd=directory, capture_output=True, timeout=240, check=False)
    except subprocess.TimeoutExpired as error:
        raise VariantError(f"BCFtools {args[0]} 超时。") from error
    except OSError as error:
        raise VariantError("无法启动 BCFtools。") from error
    if result.returncode:
        raise VariantError(f"BCFtools {args[0]} 未完成。请检查输入和计算主机环境。")
    return result.stdout


def _demo(directory):
    import pysam

    reference_raw, _ = read_alignment._synthetic()
    sequence = reference_raw.decode("ascii").splitlines()[1]
    reference = directory / "reference.fa"
    reference.write_text(f">chr1\n{sequence}\n", encoding="ascii")
    bam = directory / "demo.bam"
    header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": len(sequence)}]}
    with pysam.AlignmentFile(bam, "wb", header=header) as handle:
        for event, position in (("snp", 90), ("deletion", 338)):
            for i in range(32):
                start = position - 29 + i // 4
                if event == "snp":
                    alt = next(base for base in "ACGT" if base != sequence[position])
                    bases = sequence[start:position] + alt + sequence[position + 1:start + 65]
                    cigar = "65M"
                else:
                    before = position - start
                    bases = sequence[start:position] + sequence[position + 2:start + 67]
                    cigar = f"{before}M2D{65 - before}M"
                read = pysam.AlignedSegment(handle.header)
                read.query_name = f"{event}-{i}"
                read.query_sequence = bases
                read.query_qualities = [40] * len(bases)
                read.reference_id = 0
                read.reference_start = start
                read.mapping_quality = 60
                read.flag = 16 if i % 2 else 0
                read.cigarstring = cigar
                handle.write(read)
    pysam.index(str(bam))
    return bam, reference


def _reference(directory, provenance, source_reference):
    import pysam

    if provenance["source"] == "host-index":
        prefix = read_alignment._index_prefix(provenance["alias"])
        fasta = prefix.with_name(prefix.name + ".fa")
        if not fasta.is_file() or not fasta.with_suffix(".fa.fai").is_file():
            raise VariantError("请在计算主机的预建索引目录放置同前缀的 .fa 及 .fa.fai 文件。")
        return fasta
    if provenance["source"] == "synthetic":
        raw = read_alignment._synthetic()[0]
    else:
        try:
            with source_reference.open("rb") as stream:
                raw = stream.read(read_alignment.MAX_REFERENCE_BYTES + 1)
        except OSError as error:
            raise VariantError("无法读取原比对任务的参考 FASTA。") from error
    if len(raw) > read_alignment.MAX_REFERENCE_BYTES or sha256(raw).hexdigest() != provenance["sha256"]:
        raise VariantError("原比对任务的参考 FASTA 与运行记录不一致。")
    fasta = directory / "reference.fa"
    read_alignment.stage_reference(raw, fasta)
    pysam.faidx(str(fasta))
    return fasta


def _autosomes(bam, fasta):
    import pysam

    with pysam.AlignmentFile(bam, "rb", require_index=True) as source, pysam.FastaFile(str(fasta)) as reference:
        if source.header.to_dict().get("HD", {}).get("SO") != "coordinate":
            raise VariantError("比对结果须为坐标排序的 BAM。")
        if dict(zip(source.references, source.lengths)) != dict(zip(reference.references, reference.lengths)):
            raise VariantError("原参考与 BAM 的序列编号或长度不一致。")
        contigs = [name for name in source.references if AUTOSOME.fullmatch(name)]
    if not contigs or len({name.removeprefix("chr") for name in contigs}) != len(contigs):
        raise VariantError("参考须包含编号为 1–22 或 chr1–chr22 的常染色体，且同一编号只能出现一次。")
    return contigs


def _write_calls(work, output):
    import pysam

    summary = {"snps": 0, "indels": 0}
    with pysam.VariantFile(str(work / "normalized.vcf")) as calls:
        with pysam.VariantFile(str(output), "wz", header=calls.header) as vcf:
            for record in calls:
                if record.alts is None or len(record.alts) != 1:
                    continue
                ref, alt = record.ref, record.alts[0]
                if not ALLELE.fullmatch(ref) or not ALLELE.fullmatch(alt):
                    continue
                genotype = record.samples["sample"]["GT"]
                if genotype is None or 1 not in genotype:
                    continue
                if len(ref) == len(alt) == 1:
                    kind = "snps"
                elif min(len(ref), len(alt)) == 1 and 0 < abs(len(ref) - len(alt)) <= MAX_INDEL:
                    kind = "indels"
                else:
                    continue
                vcf.write(record)
                summary[kind] += 1
    summary["records"] = sum(summary.values())
    return summary


def _report(directory, summary):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(6.8, 2.6), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    values = (summary["snps"], summary["indels"])
    axis.barh(("SNP", "Short INDEL"), values, color=("#167972", "#687aaa"))
    axis.set(xlabel="Variant records", xlim=(0, max(1, max(values) * 1.12)))
    axis.xaxis.set_major_locator(MaxNLocator(integer=True))
    save_figure(figure, directory / "plot.png")
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{TITLE}</title>
<style>body{{font:16px/1.6 system-ui;margin:32px auto;max-width:780px;padding:0 16px;color:#193442}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><ul><li>SNP {summary["snps"]:,}</li><li>短 INDEL {summary["indels"]:,}</li></ul>
<p>{LIMITS} INDEL 长度差上限 {MAX_INDEL} bp。最低 MAPQ 和碱基质量均为 {MIN_MAPQ}，每个位点的最大输入深度为 {MAX_DEPTH}。</p>
<p>VCF 仅包含检测到的变异位点。候选结果未经过临床验证或致病性解读。<a href="{CITATION}">BCFtools 文档</a></p></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, plan, bam, source_reference):
    import pysam

    with TemporaryDirectory(prefix="variants-", dir=directory) as temporary:
        work = Path(temporary)
        progress(15, "正在确认 BAM 与参考 FASTA。")
        try:
            if mode == "demo":
                bam, fasta = _demo(work)
                pysam.faidx(str(fasta))
            else:
                fasta = _reference(work, plan["reference"], source_reference)
            contigs = _autosomes(bam, fasta)
            progress(35, "正在统计常染色体比对证据。")
            _run(work, ["mpileup", "--no-version", "-Ob", "-o", "evidence.bcf", "-f", str(fasta),
                        "-r", ",".join(contigs), "-q", str(MIN_MAPQ), "-Q", str(MIN_BASEQ),
                        "-a", "FORMAT/DP,FORMAT/AD", "-d", str(MAX_DEPTH), "--ff", "0xF04", "--ignore-RG", str(bam)])
            progress(60, "正在检测并规范化胚系小变异。")
            (work / "ploidy.txt").write_text("* * * F 2\n", encoding="ascii")
            _run(work, ["call", "--no-version", "-mv", "--ploidy-file", "ploidy.txt", "-Ob",
                        "-o", "calls.bcf", "evidence.bcf"])
            (work / "sample.txt").write_text("sample\n", encoding="ascii")
            _run(work, ["reheader", "-s", "sample.txt", "-o", "renamed.bcf", "calls.bcf"])
            _run(work, ["norm", "--no-version", "-f", str(fasta), "-m", "-any", "-Ov",
                        "-o", "normalized.vcf", "renamed.bcf"])
            summary = _write_calls(work, directory / VCF)
            _run(work, ["index", "--tbi", str(directory / VCF)])
            build = _run(work, ["--version"]).decode("ascii", errors="replace").splitlines()[0]
        except (OSError, pysam.SamtoolsError) as error:
            raise VariantError("无法读取或索引 BAM、参考 FASTA 或 VCF。") from error
    progress(86, "正在生成小变异报告。")
    _report(directory, summary)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "summary": summary,
                             "compute_host": socket.gethostname(),
                             "source_job_id": plan.get("source_job_id"),
                             "reference": plan.get("reference", {"source": "synthetic-demo"}),
                             "autosomes": len(contigs), "bcftools": build,
                             "min_mapq": MIN_MAPQ, "min_baseq": MIN_BASEQ, "max_depth": MAX_DEPTH,
                             "max_indel_bp": MAX_INDEL, "citation": CITATION})
    return list(OUTPUTS)
