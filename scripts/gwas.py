"""Summarize human GWAS association statistics supplied as a delimited table."""

import base64
from collections import defaultdict
from contextlib import closing, contextmanager
import csv
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from hashlib import sha256
from html import escape
from importlib.metadata import version
from itertools import chain
from math import log10
import re
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .plots import require_analysis_dependencies
    from .public_source import write_record
    from .table_input import decoded_lines
else:
    from plots import require_analysis_dependencies
    from public_source import write_record
    from table_input import decoded_lines


WORKFLOW_ID = "human-gwas-overview"
TITLE = "人类 GWAS 汇总结果概览"
DEFAULT_REQUEST = "演示 GWAS Manhattan 图、Q–Q 图和位点筛选"
INPUT_NAME = "gwas-summary.txt"
HITS, COUNTS, QQ, ARCHIVE = "gwas-hits.tsv", "gwas-chromosomes.csv", "gwas-qq.tsv", "gwas-overview.zip"
OUTPUTS = ("report.html", "plot.png", HITS, COUNTS, ARCHIVE, "run.json")
MAX_UPLOAD_BYTES = 16 * 1024 * 1024
MAX_EXPANDED_BYTES = 64 * 1024 * 1024
MAX_MCP_BYTES = 512 * 1024
MAX_RECORDS, MAX_SCORE = 500_000, 1_000_000
DEFAULT_THRESHOLD = 5e-8
CHROMOSOMES = (*map(str, range(1, 23)), "X", "Y", "MT")
CHROM_INDEX = {chrom: index for index, chrom in enumerate(CHROMOSOMES)}
SUMMARY_FIELDS = ("rows", "tested", "missing_p", "zero_p", "hits", "chromosomes")
P_FIELDS = ("p_value", "p", "pvalue")
LOG_FIELDS = ("neg_log_10_p_value", "neg_log10_p", "log10_p")
MISSING = {"", ".", "NA", "NAN"}
NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
POSITION = re.compile(r"[0-9]{1,9}")
SOURCES = {
    "NHGRI-EBI GWAS Catalog · Summary statistics": "https://www.ebi.ac.uk/gwas/docs/methods/summary-statistics/",
    "Turner (2018) · qqman": "https://joss.theoj.org/papers/10.21105/joss.00731",
    "R stats::ppoints": "https://stat.ethz.ch/R-manual/R-devel/library/stats/html/ppoints.html",
    "Genome-wide reference thresholds": "https://pmc.ncbi.nlm.nih.gov/articles/PMC4970684/",
}
METHOD = "用上传表的染色体、1 基位置和 P 值绘制 Manhattan 图及 Q–Q 图，并列出达到指定 P 值阈值的检验。"
LIMITS = ("每次使用一个性状的一套检验结果。Q–Q 图应使用未经 P 值筛选的完整结果。"
          "位点表按检验行统计，同一坐标可有多条记录。默认阈值是常见变异 GWAS 的参考线。")
DEMO = b"""chromosome\tbase_pair_location\tp_value\tvariant_id
chr2\t9500000\t0.22\tdemo_a
chr1\t12000000\t5e-8\tdemo_threshold
1\t63000000\t1e-18\tdemo_top
chrX\t8000000\t0.90\tdemo_b
2\t26800000\t4e-10\tdemo_hit
X\t36000000\t1\tdemo_one
chr1\t26000000\t0\tdemo_zero
22\t6400000\tNA\tdemo_missing
MT\t200\t0.015\tdemo_mt
"""


class GwasError(ValueError):
    """Invalid GWAS summary data or analysis options."""


@dataclass(frozen=True, slots=True)
class Variant:
    chromosome: str
    position: int
    variant_id: str
    p_value: str
    score: float
    line: int


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "Python / Matplotlib", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "summary-stats"], "description": METHOD}]


def _threshold(value):
    if value is None:
        return DEFAULT_THRESHOLD
    if type(value) not in (float, int) or not 0 < value <= 1:
        raise GwasError("P 值阈值须大于 0 且不超过 1。")
    return float(value)


def _column(header, names, label, *, required=True):
    indices = [index for index, field in enumerate(header) if field in names]
    if len(indices) > 1 or required and not indices:
        raise GwasError(f"汇总表须有一个可识别的{label}列。")
    return indices[0] if indices else None


@contextmanager
def _table(raw):
    if not isinstance(raw, bytes) or not 0 < len(raw) <= MAX_UPLOAD_BYTES:
        raise GwasError("GWAS 汇总表须非空且不超过 16 MiB。")
    with closing(decoded_lines(raw, "GWAS 汇总表", MAX_EXPANDED_BYTES, error=GwasError)) as lines:
        first = next(((number, line) for number, line in lines if line.strip() and not line.startswith("##")), None)
        if first is None:
            raise GwasError("GWAS 汇总表没有表头。")
        first_line, header_line = first
        delimiter = "\t" if "\t" in header_line else ","
        reader = csv.reader(chain((header_line,), (line + "\n" for _, line in lines)), delimiter=delimiter, strict=True)
        try:
            header = [cell.strip().lower().removeprefix("#") for cell in next(reader)]
            chrom = _column(header, ("chromosome", "chrom", "chr"), "染色体")
            pos = _column(header, ("base_pair_location", "bp", "pos", "position"), "位置")
            id_fields = ("variant_id", "hm_variant_id", "rs_id", "rsid", "snp", "id")
            identifier = next((header.index(name) for name in id_fields if name in header), None)
            score = _column(header, LOG_FIELDS, "负对数 P 值", required=False)
            is_log = score is not None
            if not is_log:
                score = _column(header, P_FIELDS, "P 值")
            yield reader, first_line, len(header), (chrom, pos, identifier, score), is_log, header[chrom] == "chromosome"
        except csv.Error as exc:
            raise GwasError("请使用结构有效的 UTF-8 CSV 或 TSV。") from exc


def _chromosome(value, catalog_column):
    label = value.upper().removeprefix("CHR")
    if label in ("25" if catalog_column else "26", "M"):
        return "MT"
    return {"23": "X", "24": "Y"}.get(label, label)


def _negative_log(value):
    # Keep positive P values representable in scientific notation even below float range.
    exponent = value.adjusted()
    if exponent < -MAX_SCORE:
        return float("inf")
    return -(exponent + log10(float(value.scaleb(-exponent))))


def _parse_score(token, is_log, lineno):
    try:
        if len(token) <= 48 and NUMBER.fullmatch(token):
            value = Decimal(token)
            if is_log and 0 <= value <= MAX_SCORE:
                return float(value)
            if not is_log and 0 <= value <= 1:
                if value.is_zero():
                    return None
                result = _negative_log(value)
                if result <= MAX_SCORE:
                    return result
    except InvalidOperation:
        pass
    raise GwasError(f"第 {lineno} 行的 P 值无效。P 须在 0–1 之间，−log₁₀(P) 须在 0–{MAX_SCORE:,} 之间。")


def prepare_plan(request, *, table=None, p_threshold=None):
    threshold = _threshold(p_threshold)
    demo = table is None
    with _table(DEMO if demo else table) as (_, _, _, _, is_log, _):
        input_scale = "neg_log_10_p_value" if is_log else "p_value"
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "Python / Matplotlib", "request": request,
            "input_mode": "demo" if demo else "summary-stats", "outputs": list(OUTPUTS),
            "input_summary": f"{'内置教学结果' if demo else '上传的 GWAS 汇总表'} · {input_scale} · P ≤ {threshold:g}",
            "p_threshold": threshold, "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU"}


def _read_variants(raw):
    variants, rows, missing, zeros = [], 0, 0, 0
    with _table(raw) as (reader, first, width, columns, is_log, catalog_column):
        chr_col, pos_col, id_col, score_col = columns
        for row in reader:
            if not row or not any(part.strip() for part in row):
                continue
            line = first + reader.line_num - 1
            rows += 1
            if rows > MAX_RECORDS:
                raise GwasError(f"汇总表超过 {MAX_RECORDS:,} 条检验记录。")
            if len(row) != width:
                raise GwasError(f"第 {line} 行的列数与表头不符。")
            chrom = _chromosome(row[chr_col].strip(), catalog_column)
            pos_text, token = row[pos_col].strip(), row[score_col].strip()
            if chrom not in CHROM_INDEX or not POSITION.fullmatch(pos_text) or int(pos_text) < 1:
                raise GwasError(f"第 {line} 行须提供人类主染色体和正整数位置。")
            if token.upper() in MISSING:
                missing += 1
                continue
            score = _parse_score(token, is_log, line)
            if score is None:
                zeros += 1
                continue
            identifier = row[id_col].strip() if id_col is not None else ""
            if identifier.upper() in MISSING:
                identifier = f"{chrom}:{int(pos_text)}"
            if len(identifier) > 128 or not identifier.isprintable() or not identifier[0].isalnum():
                raise GwasError(f"第 {line} 行的位点标识须以字母或数字开头，最多 128 个可显示字符。")
            variants.append(Variant(chrom, int(pos_text), identifier, "" if is_log else token, score, line))
    if not variants:
        raise GwasError("没有可用的检验记录。原始 P 为 0 时，可改用 neg_log_10_p_value 列。")
    return variants, rows, missing, zeros, is_log


def _write_table(path, fields, rows, delimiter="\t"):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter=delimiter, lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def _plot(directory, groups, expected, observed, cutoff, threshold):
    from matplotlib import rc_context
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(12.8, 4.7), layout="constrained")
    FigureCanvasAgg(figure)
    manhattan, qq = figure.subplots(1, 2, width_ratios=(2.3, 1))
    alternating = ("#246f91", "#586993")
    tick_positions, tick_labels, offset = [], [], 0
    for index, (chrom, variants) in enumerate(groups.items()):
        coordinates = [row.position + offset for row in variants]
        scores = [row.score for row in variants]
        manhattan.scatter(coordinates, scores, s=8 if len(observed) < 30_000 else 4, linewidths=0,
                          color=alternating[index % len(alternating)], rasterized=True, alpha=.8)
        hits = [(x, score) for x, score in zip(coordinates, scores) if score >= cutoff]
        if hits:
            xs, ys = zip(*hits)
            manhattan.scatter(xs, ys, s=13, linewidths=0, color="#a94c32", rasterized=True, zorder=3)
        tick_positions.append((min(coordinates) + max(coordinates)) / 2)
        tick_labels.append(chrom)
        offset = max(coordinates) + 3_000_000
    manhattan.axhline(cutoff, color="#a94c32", linestyle="--", linewidth=1, label=f"P = {threshold:g}")
    manhattan.set(title="Manhattan plot", xlabel="Chromosome", ylabel="−log₁₀(P)",
                  xticks=tick_positions, xticklabels=tick_labels, ylim=(0, None))
    manhattan.legend(frameon=False, loc="upper right", fontsize=8)
    for index in range(len(tick_positions) - 1):
        if abs(tick_positions[index + 1] - tick_positions[index]) < offset * .011:
            manhattan.tick_params(axis="x", labelrotation=60, labelsize=8)
            break
    qq.plot([0, expected[0]], [0, expected[0]], color="#a94c32", linestyle="--", linewidth=1, label="Null expectation")
    qq.scatter(expected, observed, s=9 if len(observed) < 30_000 else 5, linewidths=0, color="#246f91",
               rasterized=True, alpha=.72)
    qq.set(title="Q–Q plot", xlabel="Expected −log₁₀(P)", ylabel="Observed −log₁₀(P)",
           xlim=(0, expected[0] * 1.06), ylim=(0, None))
    qq.legend(frameon=False, loc="upper left", fontsize=8)
    for axis in (manhattan, qq):
        axis.yaxis.set_major_locator(MaxNLocator(6))
        axis.spines[["top", "right"]].set_visible(False)
        axis.set_axisbelow(True)
        axis.grid(axis="y", alpha=.19)
    figure.savefig(directory / "plot.png", dpi=175)
    with rc_context({"svg.fonttype": "none"}):
        figure.savefig(directory / "figure.svg", dpi=175)


def _report(directory, summary, threshold, ranked):
    png = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    shown = "".join(f"<tr><th>{escape(row.variant_id)}</th><td>{row.chromosome}:{row.position:,}</td>"
                    f"<td>{row.score:.6g}</td></tr>" for row in ranked[:10])
    refs = " · ".join(f'<a href="{url}">{escape(name)}</a>' for name, url in SOURCES.items())
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:1000px;padding:0 16px;color:#193442}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{text-align:left;padding:.35rem .65rem;border-bottom:1px solid #ccd4dd}}</style>
<h1>{TITLE}</h1>
<p>读取 {summary["rows"]:,} 条记录，使用 {summary["tested"]:,} 条有效检验，覆盖 {summary["chromosomes"]} 条染色体。
达到 P ≤ {threshold:g} 的检验有 {summary["hits"]:,} 条。P 值缺失 {summary["missing_p"]:,} 条，原始 P = 0 有 {summary["zero_p"]:,} 条。</p>
<img alt="按染色体绘制的 Manhattan 图及理论零假设下的 Q–Q 图" src="data:image/png;base64,{png}">
<table><caption>最小 P 值对应的检验（最多 10 条）</caption><thead>
<tr><th>位点</th><th>染色体及位置</th><th>−log₁₀(P)</th></tr></thead><tbody>{shown}</tbody></table>
<p>{LIMITS} 原始 P = 0 的记录未纳入图表，可提供对应的负对数 P 值以保留这些检验。</p>
<p>{refs}</p></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, p_threshold):
    progress(12, "正在读取 GWAS 汇总表。")
    raw = DEMO
    if mode != "demo":
        with (directory / INPUT_NAME).open("rb") as stream:
            raw = stream.read(MAX_UPLOAD_BYTES + 1)
    variants, rows, missing, zeros, is_log = _read_variants(raw)
    threshold = _threshold(p_threshold)
    cutoff = _negative_log(Decimal(str(threshold)))
    progress(39, "正在汇总染色体、筛选位点并计算 Q–Q 坐标。")
    by_chromosome = defaultdict(list)
    for row in variants:
        by_chromosome[row.chromosome].append(row)
    groups = {chrom: by_chromosome[chrom] for chrom in CHROMOSOMES if chrom in by_chromosome}
    ranked = sorted(variants, key=lambda row: (-row.score, CHROM_INDEX[row.chromosome], row.position, row.line))
    hits = [row for row in ranked if row.score >= cutoff]
    n = len(ranked)
    # R's ppoints convention gives expected ranks under a uniform P-value distribution.
    a = .375 if n <= 10 else .5
    expected = [-log10((rank - a) / (n + 1 - 2 * a)) for rank in range(1, n + 1)]
    observed = [row.score for row in ranked]
    summary = {"rows": rows, "tested": n, "missing_p": missing, "zero_p": zeros, "hits": len(hits),
               "chromosomes": len(groups)}
    _write_table(directory / HITS, ("variant_id", "chromosome", "position_1based", "p_value", "neg_log_10_p_value", "source_line"),
                 ((row.variant_id, row.chromosome, row.position, row.p_value, row.score, row.line) for row in hits))
    _write_table(directory / COUNTS, ("chromosome", "tested", "hits"),
                 ((chrom, len(group), sum(row.score >= cutoff for row in group)) for chrom, group in groups.items()), ",")
    _write_table(directory / QQ, ("rank", "expected_neg_log_10_p", "observed_neg_log_10_p"),
                 ((rank, e, o) for rank, (e, o) in enumerate(zip(expected, observed), 1)))

    progress(76, "正在绘制 Manhattan 图、Q–Q 图并生成报告。")
    _plot(directory, groups, expected, observed, cutoff, threshold)
    _report(directory, summary, threshold, ranked)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             "summary": summary, "p_threshold": threshold,
                             "input_statistic": "neg_log_10_p_value" if is_log else "p_value",
                             "coordinate_system": "1-based", "source_sha256": sha256(raw).hexdigest(),
                             "versions": {"matplotlib": version("matplotlib")}, "citations": SOURCES})
    with ZipFile(directory / ARCHIVE, "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "plot.png", "figure.svg", HITS, COUNTS, QQ, "run.json"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
