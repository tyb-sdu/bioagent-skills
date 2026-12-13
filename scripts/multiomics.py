"""Summarize gene-level RNA–protein co-variation across matched samples."""

import base64
from collections import Counter
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import version
from math import isfinite
import re
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .public_source import write_record
    from .table_input import delimited_rows
else:
    from public_source import write_record
    from table_input import delimited_rows


WORKFLOW_ID = "transcriptome-proteome-overview"
TITLE = "转录组与蛋白组联合分析"
DEFAULT_REQUEST = "演示转录组与蛋白组的样本匹配和共同变化"
RNA_INPUT, PROTEIN_INPUT = "rna.txt", "proteins.txt"
RESULTS_CSV, JOINT_CSV, ARCHIVE = "gene-correlations.csv", "co-varying-genes.csv", "multiomics.zip"
OUTPUTS = ("report.html", "plot.png", RESULTS_CSV, JOINT_CSV, ARCHIVE, "run.json")
MAX_TABLE_BYTES, MAX_MCP_BYTES = 4 * 1024 * 1024, 512 * 1024
MAX_SAMPLES, MAX_GENES, MAX_VALUES = 128, 20_000, 500_000
MIN_PAIRED, RHO_THRESHOLD = 5, .60
GENE_HEADERS = ("gene_id", "gene_symbol", "feature_id", "protein_id")
SAMPLE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,63}")
GENE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,127}")
NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
FIELDS = ("gene_id", "paired_samples", "spearman_rho", "status", "pattern")
SUMMARY_FIELDS = ("matched_samples", "shared_genes", "correlated_genes", "co_varying_genes", "opposite_genes",
                  "insufficient_pairs", "constant_input")
SOURCES = {
    "Spearman rank correlation": "https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.spearmanr.html",
    "Average ranks for ties": "https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.rankdata.html",
    "Matched CPTAC transcript and protein profiles": "https://pubmed.ncbi.nlm.nih.gov/34534465/",
}
METHOD = (f"按样本编号和基因标识精确匹配，每个基因使用至少 {MIN_PAIRED} 个双侧有观测的样本，计算 Spearman 秩相关。"
          f"ρ ≥ {RHO_THRESHOLD:.2f} 的基因列为共同变化候选。")
LIMITATIONS = ("请提供各自已归一化的丰度表，两表用同一套基因标识，每个基因一行。"
               "用空白或 NA 标记缺失。相关性用于探索跨样本的丰度变化。")
DEMO_RNA = b"""gene_id\tA1\tA2\tA3\tA4\tA5\tA6\tA7\tRNA-only
G_UP\t1\t2\t3\t4\t5\t6\t7\t100
G_REVERSE\t1\t2\t3\t4\t5\t6\t7\t10
G_TIES\t0\t0\t2\t2\t4\t4\t8\t9
G_PATCHY\t0\t1\t2\t3\t4\tNA\t6\t7
G_FEW\tNA\tNA\t3\tNA\t5\t6\t7\t8
G_CONSTANT\t1\t1\t1\t1\t1\t1\t1\t1
G_RNA_ONLY\t1\t2\t3\t4\t5\t6\t7\t8
"""
DEMO_PROTEIN = b"""gene_id\tA7\tA3\tP-only\tA1\tA6\tA5\tA2\tA4
G_REVERSE\t0\t4\t99\t6\t1\t2\t5\t3
G_PATCHY\t8\t2\t99\t0\t5\t4\t1\tNA
G_UP\t.9\t.3\t99\t.1\t.8\t.7\t.2\t.4
G_CONSTANT\t7\t3\t99\t1\t6\t5\t2\t4
G_TIES\t3\t1\t99\t0\t2\t2\t0\t1
G_FEW\t7\t3\t99\t1\t6\t5\t2\t4
G_PROTEIN_ONLY\t7\t3\t99\t1\t6\t5\t2\t4
"""


class MultiomicsError(ValueError):
    """Invalid RNA or protein abundance input."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "SciPy", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "abundance-tables"], "description": METHOD}]


def require_analysis_dependencies():
    try:
        import matplotlib
        import numpy
        from scipy.stats import rankdata
    except (ImportError, OSError) as error:
        raise MultiomicsError('计算主机缺少多组学分析依赖。请安装 ".[expression,study]"。') from error


def _samples(rows, label):
    first = next(rows, [])
    samples = first[1:]
    if (not first or first[0] not in GENE_HEADERS or not 1 <= len(samples) <= MAX_SAMPLES
            or len(set(samples)) != len(samples) or any(not SAMPLE.fullmatch(name) for name in samples)):
        raise MultiomicsError(f"{label}首列须为基因标识列，随后是 1 至 {MAX_SAMPLES} 个唯一的样本编码。")
    return samples


def _shared_samples(rna, proteins):
    protein_set = set(proteins)
    matched = [sample for sample in rna if sample in protein_set]
    if len(matched) < MIN_PAIRED:
        raise MultiomicsError(f"两张表共有 {len(matched)} 个同名样本，至少需要 {MIN_PAIRED} 个匹配样本。")
    return matched


def prepare_plan(request, *, rna=None, proteins=None, protein_zero_is_missing=False):
    if (rna is None) != (proteins is None):
        raise MultiomicsError("请同时提供转录组和蛋白组丰度表。")
    if type(protein_zero_is_missing) is not bool:
        raise MultiomicsError("蛋白组零值设置须为布尔值。")
    demo = rna is None
    raw_rna, raw_proteins = (DEMO_RNA, DEMO_PROTEIN) if demo else (rna, proteins)
    sample_rna = _samples(delimited_rows(raw_rna, MAX_TABLE_BYTES, error=MultiomicsError), "转录组表")
    sample_protein = _samples(delimited_rows(raw_proteins, MAX_TABLE_BYTES, error=MultiomicsError), "蛋白组表")
    matched = _shared_samples(sample_rna, sample_protein)
    source = "内置教学丰度表" if demo else "上传的转录组与蛋白组丰度表"
    zero = "蛋白组零值按缺失处理。" if protein_zero_is_missing else "两张表的零值均作为观测。"
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "SciPy", "request": request,
            "input_mode": "demo" if demo else "abundance-tables", "outputs": list(OUTPUTS),
            "protein_zero_is_missing": protein_zero_is_missing,
            "input_summary": f"{source} · {len(matched)} 个匹配样本",
            "method": METHOD + zero, "limitations": LIMITATIONS, "compute": "计算主机 CPU"}


def _value(raw, label, lineno, zero_is_missing):
    token = raw.strip()
    if token.upper() in ("", "NA", "NAN"):
        return float("nan")
    if len(token) <= 48 and NUMBER.fullmatch(token):
        value = float(token)
        if isfinite(value) and abs(value) <= 1e100:
            if value or not any(char in "123456789" for char in token.lower().split("e")[0]):
                return float("nan") if zero_is_missing and value == 0 else value
    raise MultiomicsError(f"{label}第 {lineno} 行含无效丰度。请使用有限数字，缺失值可用空白或 NA。")


def _matrix(raw, label, *, zero_is_missing=False):
    import numpy as np

    rows = delimited_rows(raw, MAX_TABLE_BYTES, error=MultiomicsError)
    samples = _samples(rows, label)
    genes, values = {}, []
    limit = min(MAX_GENES, MAX_VALUES // len(samples))
    for lineno, row in enumerate(rows, 2):
        if len(values) >= limit:
            raise MultiomicsError(f"{label}超过 {MAX_GENES:,} 个基因或 {MAX_VALUES:,} 个数值。")
        if len(row) != len(samples) + 1 or not GENE.fullmatch(row[0]) or row[0] in genes:
            raise MultiomicsError(f"{label}第 {lineno} 行列数或基因标识无效。每个基因须有唯一一行。")
        genes[row[0]] = len(values)
        values.append([_value(cell, label, lineno, zero_is_missing) for cell in row[1:]])
    if not values:
        raise MultiomicsError(f"{label}没有基因丰度数据。")
    return samples, genes, np.asarray(values)


def _correlate(gene, rna, proteins):
    import numpy as np
    from scipy.stats import rankdata

    keep = np.isfinite(rna) & np.isfinite(proteins)
    count = int(keep.sum())
    if count < MIN_PAIRED:
        return gene, count, None, "insufficient_pairs", None
    values = np.vstack((rna[keep], proteins[keep]))
    if (np.ptp(values, axis=1) == 0).any():
        return gene, count, None, "constant_input", None
    ranks = rankdata(values, method="average", axis=1)
    a, b = ranks - ranks.mean(axis=1, keepdims=True)
    rho = float(np.clip(np.dot(a, b) / np.sqrt(np.dot(a, a) * np.dot(b, b)), -1, 1))
    pattern = "co_varying" if rho >= RHO_THRESHOLD else "opposite" if rho <= -RHO_THRESHOLD else "below_threshold"
    return gene, count, rho, "correlated", pattern


def _example_points(example, samples, rna, proteins):
    import numpy as np
    from scipy.stats import rankdata

    gene = example[0]
    a, b = rna[gene], proteins[gene]
    observed = np.isfinite(a) & np.isfinite(b)
    return [(sample, x, y, rank_a, rank_b) for sample, x, y, rank_a, rank_b in
            zip(np.asarray(samples)[observed], a[observed], b[observed], rankdata(a[observed]), rankdata(b[observed]))]


def _plot(directory, measured, example, points):
    import numpy as np
    from matplotlib import rc_context
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(10.8, 4.5), layout="constrained")
    FigureCanvasAgg(figure)
    histogram, example_axis = figure.subplots(1, 2)
    histogram.set(title="RNA–protein correlations", xlabel="Spearman ρ", ylabel="Genes", xlim=(-1.05, 1.05))
    histogram.yaxis.set_major_locator(MaxNLocator(integer=True))
    example_axis.set(title="Example matched gene", xlabel="RNA rank", ylabel="Protein rank")
    if measured:
        histogram.hist([row[2] for row in measured], bins=np.linspace(-1, 1, 21), color="#417989", edgecolor="white")
        histogram.axvline(RHO_THRESHOLD, color="#9d4a1f", linestyle="--", label="Co-variation cutoff")
        histogram.legend(frameon=False, fontsize=8)
        gene, count, rho, *_ = example
        label = gene if len(gene) <= 32 else gene[:29] + "…"
        example_axis.scatter([row[3] for row in points], [row[4] for row in points],
                             s=41, alpha=.80, color="#226b7b", edgecolors="white", linewidth=.6)
        example_axis.set(xlim=(.4, count + .6), ylim=(.4, count + .6),
                         title=f"{label}   ρ = {rho:.2f}   n = {count}")
        example_axis.set_aspect("equal", adjustable="box")
    else:
        for axis in (histogram, example_axis):
            axis.text(.5, .5, "No eligible genes", ha="center", va="center", transform=axis.transAxes)
    for axis in (histogram, example_axis):
        axis.grid(alpha=.18)
        axis.set_axisbelow(True)
    figure.savefig(directory / "plot.png", dpi=170)
    with rc_context({"svg.fonttype": "none"}):
        figure.savefig(directory / "figure.svg")


def _csv(directory, name, header, rows):
    with (directory / name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def _report(directory, record, joint):
    summary, matching = record["summary"], record["matching"]
    png = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    links = "".join(f'<li><a href="{url}">{label}</a></li>' for label, url in SOURCES.items())
    rows = "".join(f"<tr><th>{escape(gene)}</th><td>{n}</td><td>{rho:.3f}</td></tr>" for gene, n, rho, *_ in joint[:10])
    candidates = ("<table><thead><tr><th>基因</th><th>有效样本</th><th>Spearman ρ</th></tr></thead>"
                  f"<tbody>{rows}</tbody></table>" if rows else "<p>当前表中没有达到共同变化阈值的候选。</p>")
    zero = "蛋白组零值按缺失处理。" if record["protein_zero_is_missing"] else "两个组学的零值均作为观测。"
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:960px;padding:0 16px;color:#192e3a}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{text-align:left;padding:.32rem .7rem;border-bottom:1px solid #ccd4dd}}</style>
<h1>{TITLE}</h1><p>匹配 {summary["matched_samples"]} 个样本、{summary["shared_genes"]} 个基因。
转录组独有 {matching["rna_only_samples"]} 个样本，蛋白组独有 {matching["protein_only_samples"]} 个样本。</p>
<p>计算了 {summary["correlated_genes"]} 个基因的相关性，共同变化候选 {summary["co_varying_genes"]} 个，
较强反向变化 {summary["opposite_genes"]} 个。配对观测不足 {summary["insufficient_pairs"]} 个，
至少一侧恒定 {summary["constant_input"]} 个。</p>
<img alt="逐基因相关系数分布及示例基因的配对丰度秩散点图" src="data:image/png;base64,{png}">
<h2>共同变化候选</h2>{candidates}
<p>{METHOD}{zero}完整候选、逐基因配对数、样本匹配记录和示例秩数据均可下载。{LIMITATIONS}</p>
<h2>参考资料</h2><ul>{links}</ul></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, protein_zero_is_missing):
    progress(10, "正在读取转录组和蛋白组丰度表。")
    if mode == "demo":
        rna, proteins = DEMO_RNA, DEMO_PROTEIN
    else:
        with (directory / RNA_INPUT).open("rb") as stream:
            rna = stream.read(MAX_TABLE_BYTES + 1)
        with (directory / PROTEIN_INPUT).open("rb") as stream:
            proteins = stream.read(MAX_TABLE_BYTES + 1)
    rna_samples, rna_genes, rna_values = _matrix(rna, "转录组表")
    protein_samples, protein_genes, protein_values = _matrix(proteins, "蛋白组表", zero_is_missing=protein_zero_is_missing)
    samples = _shared_samples(rna_samples, protein_samples)
    genes = sorted(rna_genes.keys() & protein_genes.keys())
    if not genes:
        raise MultiomicsError("两张表没有共有基因，请统一两表的基因标识后重新提交。")
    rna_columns = [rna_samples.index(sample) for sample in samples]
    protein_columns = [protein_samples.index(sample) for sample in samples]
    rna_matched = {gene: rna_values[rna_genes[gene], rna_columns] for gene in genes}
    proteins_matched = {gene: protein_values[protein_genes[gene], protein_columns] for gene in genes}
    progress(37, "正在按匹配样本计算逐基因相关性。")
    rows = [_correlate(gene, rna_matched[gene], proteins_matched[gene]) for gene in genes]
    measured = [row for row in rows if row[3] == "correlated"]
    joint = sorted((row for row in measured if row[4] == "co_varying"), key=lambda row: (-row[2], -row[1], row[0]))
    example = joint[0] if joint else min(measured, key=lambda row: (-abs(row[2]), -row[1], row[0]), default=None)
    points = _example_points(example, samples, rna_matched, proteins_matched) if example else []
    counts = Counter(row[3] for row in rows)
    matching = {"rna_samples": len(rna_samples), "protein_samples": len(protein_samples),
                "rna_only_samples": len(rna_samples) - len(samples), "protein_only_samples": len(protein_samples) - len(samples),
                "rna_genes": len(rna_genes), "protein_genes": len(protein_genes)}
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(), "matching": matching,
              "summary": {"matched_samples": len(samples), "shared_genes": len(genes), "correlated_genes": len(measured),
                          "co_varying_genes": len(joint), "opposite_genes": sum(row[4] == "opposite" for row in measured),
                          "insufficient_pairs": counts["insufficient_pairs"], "constant_input": counts["constant_input"]},
              "example_gene": example[0] if example else None, "analysis": "spearman_pairwise_complete",
              "min_paired_samples": MIN_PAIRED, "co_variation_rho_min": RHO_THRESHOLD,
              "protein_zero_is_missing": protein_zero_is_missing,
              "source_sha256": {"rna": sha256(rna).hexdigest(), "proteins": sha256(proteins).hexdigest()},
              "versions": {name: version(name) for name in ("numpy", "scipy", "matplotlib")}, "citations": SOURCES}
    progress(76, "正在绘制跨组学相关性并整理联合报告。")
    _csv(directory, RESULTS_CSV, FIELDS, rows)
    _csv(directory, JOINT_CSV, FIELDS, joint)
    rna_set, protein_set = set(rna_samples), set(protein_samples)
    _csv(directory, "sample-matching.csv", ("sample_id", "in_rna", "in_protein", "matched"),
         ((sample, sample in rna_set, sample in protein_set, sample in rna_set and sample in protein_set)
          for sample in sorted(rna_set | protein_set)))
    _csv(directory, "example-pairs.csv", ("sample_id", "rna_abundance", "protein_abundance", "rna_rank", "protein_rank"), points)
    _plot(directory, measured, example, points)
    write_record(directory, record)
    _report(directory, record, joint)
    with ZipFile(directory / ARCHIVE, "w", compression=ZIP_DEFLATED) as archive:
        for name in (*OUTPUTS[:4], "run.json", "figure.svg", "sample-matching.csv", "example-pairs.csv"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
