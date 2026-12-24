"""Summarize sequence variants in bounded human VCF files."""

import base64
from collections import Counter
from contextlib import closing, nullcontext
import csv
import gzip
from hashlib import sha256
from html import escape
from importlib.metadata import version
from io import BytesIO
from math import isfinite
import re
import socket
from zipfile import ZIP_DEFLATED, ZipFile
from zlib import error as ZlibError

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from .plots import require_analysis_dependencies
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    from plots import require_analysis_dependencies
    from public_source import write_record


WORKFLOW_ID = "human-vcf-overview"
TITLE = "人类 VCF 变异概览"
DEFAULT_REQUEST = "演示 VCF 变异概览与样本缺失率"
INPUT_NAME = "input.vcf"
OUTPUTS = ("report.html", "plot.png", "variant-samples.csv", "filtered-variants.tsv", "vcf-overview.zip", "run.json")
MAX_UPLOAD_BYTES, MAX_MCP_BYTES = 8 * 1024 * 1024, 512 * 1024
MAX_EXPANDED_BYTES, MAX_LINE_BYTES = 32 * 1024 * 1024, 512 * 1024
MAX_SAMPLES, MAX_RECORDS, MAX_SAMPLE_FIELDS = 128, 100_000, 2_000_000
CHROMOSOMES = (*map(str, range(1, 23)), "X", "Y", "MT")
KINDS = ("SNV", "MNV", "INDEL", "MIXED")
DEFAULTS = {"pass_only": False, "min_qual": None}
SUMMARY_FIELDS = ("records", "variants", "selected", "samples", "gt_records", "pass_records",
                  "other_contig_records", "reference_records", "non_sequence_records")
EXCLUDED_FIELDS = SUMMARY_FIELDS[-3:]
VCF_COLUMNS = ("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")
VARIANT_COLUMNS = ("chromosome", "position_1based", "variant_id", "ref", "alt", "variant_type", "qual",
                   "filter_status", "called_genotypes", "missing_genotypes")
SAMPLE_COLUMNS = ("sample_id", "gt_records", "called_genotypes", "missing_genotypes", "missing_fraction")
SOURCES = {"GA4GH VCF specification": "https://samtools.github.io/hts-specs/VCFv4.5.pdf"}
LIMITS = "统计人类主染色体上的序列型变异。参考块、符号等位基因和其他 contig 单独计数。坐标沿用输入文件。"
GZIP_MAGIC = b"\x1f\x8b"
FILE_FORMAT = re.compile(r"##fileformat=(VCFv4\.[1-5])")
SAMPLE_ID = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.:-]{0,63}")
BASES = re.compile(r"[ACGTNacgtn]+")
POSITION = re.compile(r"[0-9]{1,10}")
QUAL = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
GT = re.compile(r"[/|]?(?:[0-9]{1,8}|\.)(?:[/|](?:[0-9]{1,8}|\.)){0,31}")
PHASE_SEPARATOR = re.compile(r"[/|]")
DEMO = b"""##fileformat=VCFv4.3
##FILTER=<ID=LowQual,Description="Low quality">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S01	S02	S03
chr1	101	rs101	A	G	50	PASS	.	GT:DP	0|1:24	./.:.	1/1:31
chr1	103	.	C	CT	10	LowQual	.	GT	0/0	1/.	0/1
chr1	110	.	TC	GA	.	.	.	GT	1|0	0/0	./.
chr2	207	.	A	C,AT	35	PASS	.	GT	2/1	0/2	0/0
chr2	211	.	A	G,T	35	PASS	.	DP	26	44	37
chr2	219	.	G	<NON_REF>	.	.	.	GT	0/0	0/0	0/0
chr2	226	.	C	<DEL>	50	PASS	.	GT	0/1	0/1	0/0
chrM	38	.	G	A	25	PASS	.	GT	1	.	0
chrUn_example	101	.	A	T	50	PASS	.	GT	0/1	0/0	1/1
"""


class VcfError(ValueError):
    """Invalid or out-of-scope VCF input."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "Python / Matplotlib", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "vcf"], "description": "统计人类 VCF 的变异构成、染色体分布和样本基因型缺失率。"}]


def _settings(options):
    if options is None:
        return DEFAULTS.copy()
    if not isinstance(options, dict) or options.keys() - DEFAULTS.keys():
        raise VcfError("可设置仅保留 PASS 和最低 QUAL。")
    result = {**DEFAULTS, **options}
    minimum = result["min_qual"]
    if type(result["pass_only"]) is not bool:
        raise VcfError("仅保留 PASS 应使用布尔值。")
    if minimum is not None and (type(minimum) not in (int, float) or not 0 <= minimum <= 1e100):
        raise VcfError("最低 QUAL 应为有限的非负数字，最多 1e100。")
    return result


def _lines(raw):
    source = BytesIO(raw)
    stream = gzip.GzipFile(fileobj=source) if raw.startswith(GZIP_MAGIC) else nullcontext(source)
    try:
        consumed = 0
        with source, stream as reader:
            lineno = 0
            while line := reader.readline(MAX_LINE_BYTES + 1):
                lineno += 1
                consumed += len(line)
                if len(line) > MAX_LINE_BYTES or consumed > MAX_EXPANDED_BYTES:
                    raise VcfError("VCF 展开后不能超过 32 MiB，单行上限 512 KiB。")
                yield lineno, line.decode("utf-8").rstrip("\r\n")
    except (gzip.BadGzipFile, EOFError, ZlibError) as error:
        raise VcfError("gzip 或 BGZF 压缩格式无效或文件不完整。") from error
    except UnicodeError as error:
        raise VcfError("请提供 UTF-8 文本 VCF 或其 gzip 压缩文件。") from error


def _header(lines):
    _, first = next(lines, (0, ""))
    match = FILE_FORMAT.fullmatch(first)
    if not match:
        raise VcfError("首行须声明 VCFv4.1 至 VCFv4.5。")
    for lineno, line in lines:
        if lineno > 8192:
            raise VcfError("VCF 表头超过 8192 行。请上传所需的变异子集。")
        if line.startswith("##"):
            continue
        fields = line.split("\t")
        if tuple(fields[:8]) != VCF_COLUMNS or (len(fields) > 8 and (len(fields) < 10 or fields[8] != "FORMAT")):
            raise VcfError("VCF 须包含标准 #CHROM 表头。有基因型数据时请提供 FORMAT 和样本名。")
        samples = fields[9:]
        if len(samples) > MAX_SAMPLES or len(set(samples)) != len(samples) or any(not SAMPLE_ID.fullmatch(s) for s in samples):
            raise VcfError("VCF 最多支持 128 个样本。样本名须为唯一、最长 64 字符的编码。")
        return match.group(1), samples
    raise VcfError("找不到 VCF 的 #CHROM 表头。")


def _filter_text(settings):
    status = "仅保留 FILTER 为 PASS 的记录" if settings["pass_only"] else "保留各 FILTER 状态"
    minimum = settings["min_qual"]
    return status if minimum is None else f"{status}，且 QUAL ≥ {minimum:g}，排除缺少 QUAL 的记录"


def prepare_plan(request, *, upload=None, options=None):
    settings = _settings(options)
    demo = upload is None
    raw = DEMO if demo else upload
    if not isinstance(raw, bytes) or not 0 < len(raw) <= MAX_UPLOAD_BYTES:
        raise VcfError("VCF 上传须非空且不超过 8 MiB。")
    with closing(_lines(raw)) as lines:
        file_format, samples = _header(lines)
    source = "内置合成数据" if demo else "上传的 VCF"
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "Python / Matplotlib", "request": request,
            "input_mode": "demo" if demo else "vcf", "outputs": list(OUTPUTS), "settings": settings,
            "input_summary": f"{source} · {file_format} · {len(samples)} 个样本",
            "method": f"按输入记录统计染色体和变异类型。筛选表{_filter_text(settings)}。"
                      "样本缺失率在筛选前计算，以有 GT 字段的序列型变异记录为分母。",
            "limitations": LIMITS, "compute": "计算主机 CPU"}


def _chromosome(raw):
    name = raw.upper().removeprefix("CHR")
    return "MT" if name == "M" else name


def _variant_type(ref, alternatives):
    kinds = {"INDEL" if len(alt) != len(ref) else ("SNV" if len(ref) == 1 else "MNV") for alt in alternatives}
    return next(iter(kinds)) if len(kinds) == 1 else "MIXED"


def _quality(token, lineno):
    if token == ".":
        return None
    if len(token) <= 48 and QUAL.fullmatch(token):
        score = float(token)
        if isfinite(score) and score >= 0:
            return score
    raise VcfError(f"第 {lineno} 行的 QUAL 须为有限的非负数或点号。")


def _missing_genotype(field, alt_count, lineno):
    genotype = field.split(":", 1)[0]
    if GT.fullmatch(genotype):
        alleles = PHASE_SEPARATOR.split(genotype.lstrip("/|"))
        if all(allele == "." or int(allele) <= alt_count for allele in alleles):
            return "." in alleles
    raise VcfError(f"第 {lineno} 行的 GT 语法无效，或等位基因编号超出 ALT 范围。")


def _scan(lines, samples, settings, output, progress):
    summary = Counter(dict.fromkeys(SUMMARY_FIELDS, 0))
    summary["samples"] = len(samples)
    chromosomes, selected_chromosomes = Counter(), Counter()
    kinds, selected_kinds = Counter(), Counter()
    missing = [0] * len(samples)
    width = 9 + len(samples) if samples else 8
    minimum = settings["min_qual"]
    for lineno, line in lines:
        if not line:
            continue
        summary["records"] += 1
        records = summary["records"]
        if records > MAX_RECORDS or records * len(samples) > MAX_SAMPLE_FIELDS:
            raise VcfError("VCF 超过 100,000 条记录或 200 万个样本数据单元。请缩小输入范围。")
        if records % 5000 == 0:
            progress(35, f"已读取 {records:,} 条 VCF 记录。")
        fields = line.split("\t")
        if len(fields) != width or not fields[0] or fields[0].startswith("#"):
            raise VcfError(f"第 {lineno} 行的列数与 VCF 表头不一致，或染色体字段无效。")
        chrom = _chromosome(fields[0])
        if chrom not in CHROMOSOMES:
            summary["other_contig_records"] += 1
            continue
        pos, identifier, ref, alt, qual, filters = fields[1:7]
        alternatives = alt.split(",")
        if alt == "." or all(value in ("<NON_REF>", "<*>") for value in alternatives):
            summary["reference_records"] += 1
            continue
        if any(not BASES.fullmatch(value) for value in alternatives):
            summary["non_sequence_records"] += 1
            continue
        if (not BASES.fullmatch(ref) or not POSITION.fullmatch(pos) or not 1 <= int(pos) <= 2_147_483_647
                or not identifier or not identifier.isprintable() or any(char.isspace() for char in identifier) or not filters):
            raise VcfError(f"第 {lineno} 行的 POS、ID、REF 或 FILTER 无效。")
        variant_type = _variant_type(ref, alternatives)
        qual = _quality(qual, lineno)
        passed = filters == "PASS"
        summary["variants"] += 1
        summary["pass_records"] += passed
        chromosomes[chrom] += 1
        kinds[variant_type] += 1

        called_count = missing_count = None
        formats = fields[8].split(":") if samples else []
        if "GT" in formats:
            if formats[0] != "GT":
                raise VcfError(f"第 {lineno} 行须将 GT 放在 FORMAT 首位。")
            summary["gt_records"] += 1
            missing_count = 0
            for i, value in enumerate(fields[9:]):
                unavailable = _missing_genotype(value, len(alternatives), lineno)
                missing[i] += unavailable
                missing_count += unavailable
            called_count = len(samples) - missing_count

        if (settings["pass_only"] and not passed) or (minimum is not None and (qual is None or qual < minimum)):
            continue
        summary["selected"] += 1
        selected_chromosomes[chrom] += 1
        selected_kinds[variant_type] += 1
        filter_status = "pass" if passed else "not_applied" if filters == "." else "filtered"
        if identifier.startswith(("=", "+", "-", "@")):
            identifier = "'" + identifier
        output.writerow((chrom, int(pos), identifier, ref, alt, variant_type, qual, filter_status, called_count, missing_count))

    counts = {"chromosomes": {name: {"variants": chromosomes[name], "selected": selected_chromosomes[name]}
                              for name in CHROMOSOMES if chromosomes[name]},
              "variant_types": {name: {"variants": kinds[name], "selected": selected_kinds[name]} for name in KINDS}}
    sample_rows = [(name, summary["gt_records"], summary["gt_records"] - n, n,
                    n / summary["gt_records"] if summary["gt_records"] else None) for name, n in zip(samples, missing)]
    return dict(summary), counts, sample_rows


def _plot(directory, counts):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(10, 4.5), layout="constrained")
    FigureCanvasAgg(figure)
    panels = ((counts["chromosomes"], "Chromosome"), (counts["variant_types"], "Variant type"))
    for axis, (records, label) in zip(figure.subplots(1, 2), panels):
        if any(row["variants"] for row in records.values()):
            axis.bar(list(records), [row["variants"] for row in records.values()], color="#c5d4e2", label="Before filters")
            axis.bar(list(records), [row["selected"] for row in records.values()], color="#1a6673", label="Selected")
            if len(records) > 12:
                axis.tick_params(axis="x", labelrotation=45)
            axis.legend(frameon=False)
        else:
            axis.text(.5, .5, "No sequence variants in scope", ha="center", va="center", transform=axis.transAxes)
            axis.set_xticks([])
        axis.set(xlabel=label, ylabel="VCF records")
        axis.yaxis.set_major_locator(MaxNLocator(integer=True))
        axis.grid(axis="y", alpha=.18)
        axis.set_axisbelow(True)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")


def _report(directory, record, samples):
    summary = record["summary"]
    chart = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    rows = []
    for name, gt_records, called, missing, rate in samples:
        percent = f"{rate:.1%}" if rate is not None else "—"
        rows.append(f"<tr><th>{escape(name)}</th><td>{gt_records}</td><td>{called}</td><td>{missing}</td><td>{percent}</td></tr>")
    sample_section = ("<table><thead><tr><th>样本</th><th>含 GT 记录</th><th>完整</th><th>缺失</th><th>缺失率</th>"
                      f"</tr></thead><tbody>{''.join(rows)}</tbody></table>" if rows else "<p>输入为位点 VCF，没有样本列。</p>")
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:950px;padding:0 16px;color:#203849}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{padding:.4rem .7rem;text-align:left;border-bottom:1px solid #ccd4dd}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1>
<p>读取 {summary["records"]:,} 条记录，纳入 {summary["variants"]:,} 条序列型变异。筛选后保留 {summary["selected"]:,} 条。</p>
<p>{escape(_filter_text(record["settings"]))}。主染色体之外 {summary["other_contig_records"]:,} 条，
参考记录 {summary["reference_records"]:,} 条，含非序列 ALT 的记录 {summary["non_sequence_records"]:,} 条。</p>
<img alt="按染色体和变异类型展示筛选前后的记录数" src="data:image/png;base64,{chart}">
<h2>样本基因型缺失率</h2>
<p>分母为筛选前符合条件且含 GT 字段的记录。任一 GT 等位基因缺失即记为该样本在该记录上缺失。</p>
{sample_section}
<p>类型按 REF 与各 ALT 长度划分。多等位记录计一次，ALT 类型不一致时归为 MIXED。{LIMITS}</p>
<p><a href="{SOURCES['GA4GH VCF specification']}">GA4GH VCF 规范</a></p></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, settings):
    if mode == "demo":
        raw = DEMO
    else:
        with (directory / INPUT_NAME).open("rb") as source:
            raw = source.read(MAX_UPLOAD_BYTES + 1)
        if not 0 < len(raw) <= MAX_UPLOAD_BYTES:
            raise VcfError("VCF 上传须非空且不超过 8 MiB。")
    progress(15, "正在读取 VCF 表头和变异记录。")
    with closing(_lines(raw)) as lines, (directory / "filtered-variants.tsv").open("w", encoding="utf-8", newline="") as stream:
        file_format, samples = _header(lines)
        output = csv.writer(stream, delimiter="\t")
        output.writerow(VARIANT_COLUMNS)
        summary, counts, sample_rows = _scan(lines, samples, settings, output, progress)

    progress(72, "正在绘制变异分布及整理样本质控。")
    with (directory / "variant-samples.csv").open("w", encoding="utf-8", newline="") as stream:
        output = csv.writer(stream)
        output.writerow(SAMPLE_COLUMNS)
        output.writerows(sample_rows)
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(), "format": file_format,
              "input_encoding": "gzip" if raw.startswith(GZIP_MAGIC) else "text", "source_sha256": sha256(raw).hexdigest(),
              "settings": settings, "summary": summary, **counts, "versions": {"matplotlib": version("matplotlib")},
              "citations": SOURCES}
    write_record(directory, record)
    _plot(directory, counts)
    _report(directory, record, sample_rows)
    with ZipFile(directory / "vcf-overview.zip", "w", compression=ZIP_DEFLATED) as archive:
        for name in (*OUTPUTS[:4], "run.json", "figure.svg"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
