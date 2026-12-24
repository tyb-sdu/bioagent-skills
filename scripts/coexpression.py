"""Rank genes by their expression correlation with a selected gene."""

import base64
from collections import Counter
from contextlib import closing
import csv
from hashlib import sha256
from importlib.metadata import version
from math import isclose
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import BLUE, ORANGE, REPORT_STYLE, save_figure
    from . import expression_matrix as matrix
    from .plots import require_analysis_dependencies as require_plot_dependencies
    from .public_source import write_record
    from .table_input import delimited_rows
else:
    from figure_export import BLUE, ORANGE, REPORT_STYLE, save_figure
    import expression_matrix as matrix
    from plots import require_analysis_dependencies as require_plot_dependencies
    from public_source import write_record
    from table_input import delimited_rows


WORKFLOW_ID = "target-gene-coexpression"
TITLE = "目标基因共表达分析"
DEFAULT_REQUEST = "演示目标基因的正、负共表达"
INPUT_NAME = "coexpression-input.txt"
RANKING, CANDIDATES, ARCHIVE = "coexpression-ranking.csv", "coexpression-candidates.csv", "coexpression.zip"
OUTPUTS = ("report.html", "plot.png", RANKING, CANDIDATES, ARCHIVE, "run.json")
MIN_ABS_RHO = .60
FIELDS = ("gene_id", "paired_samples", "spearman_rho", "status", "direction")
SUMMARY_INTS = ("samples", "compared_genes", "correlated", "positive", "negative", "insufficient_pairs", "constant_input")
SOURCES = {
    "Spearman rank correlation": "https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.spearmanr.html",
    "RNA-seq co-expression and normalization": "https://doi.org/10.1186/s13059-021-02568-9",
}
METHOD = (f"用每对基因共有的至少 {matrix.MIN_PAIRED} 个样本计算 Spearman 秩相关。"
          f"按 |ρ| 排序，|ρ| ≥ {MIN_ABS_RHO:.2f} 的基因列入候选表。")
LIMITS = "上传各样本已归一化的表达量。缺失用空白或 NA，零值按观测处理。结果用于探索表达趋势，可能受样本组成和批次影响。"
DEMO_GENE = "TARGET"
DEMO = b"""gene_id\tS1\tS2\tS3\tS4\tS5\tS6\tS7\tS8
TARGET\t1\t2\t2\t3\t5\t6\t7\tNA
UP\t1\t2\t2\t3\t5\t6\t7\t100
DOWN\t7\t6\t6\t5\t3\t2\t1\t1
WEAK\t2\t6\t0\t5\t3\t1\t4\t6
PATCHY\t1\t2\t2\tNA\t5\tNA\t7\t8
LOW_N\t1\t2\tNA\t3\tNA\tNA\t7\t8
FLAT\t4\t4\t4\t4\t4\t4\t4\t4
"""


class CoexpressionError(ValueError):
    """Invalid expression table or target gene."""


def require_analysis_dependencies():
    require_plot_dependencies()
    try:
        from scipy.stats import rankdata
    except (ImportError, OSError) as exc:
        raise CoexpressionError('计算主机须安装 SciPy 依赖。请安装 ".[study]"。') from exc


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "SciPy", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "expression-table"], "description": METHOD}]


def prepare_plan(request, *, table=None, target_gene=None):
    demo = table is None
    if demo and target_gene is None:
        target_gene = DEMO_GENE
    if not isinstance(target_gene, str) or not matrix.GENE.fullmatch(target_gene.strip()):
        raise CoexpressionError("请填写一个与表达矩阵一致的目标基因编号。")
    target_gene = target_gene.strip()
    if demo and target_gene != DEMO_GENE:
        raise CoexpressionError(f"内置示例的目标基因为 {DEMO_GENE}。分析其他基因时请上传表达矩阵。")
    with closing(delimited_rows(DEMO if demo else table, matrix.MAX_TABLE_BYTES, error=CoexpressionError)) as rows:
        samples = matrix.read_samples(rows, "表达矩阵", error=CoexpressionError)
    if len(samples) < matrix.MIN_PAIRED:
        raise CoexpressionError(f"表达矩阵至少须有 {matrix.MIN_PAIRED} 个样本。")
    label = "内置教学表达矩阵" if demo else "上传的表达矩阵"
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "SciPy", "request": request,
            "input_mode": "demo" if demo else "expression-table", "outputs": list(OUTPUTS),
            "input_summary": f"{label} · 目标基因 {target_gene} · {len(samples)} 个样本",
            "target_gene": target_gene, "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU"}


def _rank(raw, target_gene):
    samples, genes, values = matrix.read_matrix(raw, "表达矩阵", error=CoexpressionError)
    if target_gene not in genes:
        raise CoexpressionError("表达矩阵中找不到目标基因。请核对基因编号和大小写。")
    if len(genes) < 2:
        raise CoexpressionError("表达矩阵须包含目标基因及至少一个其他基因。")
    target = values[genes[target_gene]]
    _, _, target_status = matrix.paired_spearman(target, target)
    if target_status != "correlated":
        raise CoexpressionError("目标基因须至少有 5 个有效观测，且表达值有变化。")

    valid, excluded, counts = [], [], Counter()
    for gene, index in genes.items():
        if gene == target_gene:
            continue
        count, rho, status = matrix.paired_spearman(target, values[index])
        counts[status] += 1
        if rho is None:
            excluded.append((gene, count, None, status, None))
            continue
        if isclose(abs(rho), MIN_ABS_RHO, rel_tol=0, abs_tol=1e-12):
            rho = MIN_ABS_RHO if rho >= 0 else -MIN_ABS_RHO
        direction = "positive" if rho >= MIN_ABS_RHO else "negative" if rho <= -MIN_ABS_RHO else "below_cutoff"
        counts[direction] += 1
        valid.append((gene, count, rho, status, direction))
    valid.sort(key=lambda row: (-abs(row[2]), -row[1], row[0]))
    summary = {"samples": len(samples), "compared_genes": len(genes) - 1,
               **{key: counts[key] for key in SUMMARY_INTS[2:]}}
    return summary, valid, sorted(excluded)


def _plot(directory, target_gene, valid):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(11.5, 4.8), layout="constrained")
    FigureCanvasAgg(figure)
    distribution, top = figure.subplots(1, 2)
    positive, negative = BLUE, ORANGE
    distribution.set(title="Distribution across genes", xlabel="Spearman ρ", ylabel="Genes", xlim=(-1.02, 1.02))
    distribution.yaxis.set_major_locator(MaxNLocator(integer=True))
    top.set(title="Strongest correlations", xlabel="Spearman ρ", xlim=(-1.08, 1.08))
    if valid:
        _, edges, bars = distribution.hist([row[2] for row in valid], bins=20, range=(-1, 1), edgecolor="white")
        for edge, bar in zip(edges, bars):
            bar.set_facecolor(positive if edge >= 0 else negative)
        for cutoff in (-MIN_ABS_RHO, MIN_ABS_RHO):
            distribution.axvline(cutoff, color="#52616d", linewidth=1, linestyle="--")
        shown = valid[:8]
        for i, row in enumerate(shown):
            rho = row[2]
            color = positive if rho >= 0 else negative
            top.hlines(i, 0, rho, color=color, linewidth=2.15)
            top.scatter(rho, i, color=color, edgecolors="white", linewidths=.6, s=58, zorder=3)
            top.text(-.07 if rho >= 0 else .07, i, f"{rho:+.2f}", ha="right" if rho >= 0 else "left",
                     va="center", color=color, fontsize=8, fontweight="semibold")
        top.set(ylim=(-.5, len(shown) - .5), xticks=[-1, -.5, 0, .5, 1])
        top.spines["left"].set_visible(False)
        top.tick_params(axis="y", length=0)
        labels = [gene if len(gene) <= 24 else f"{gene[:12]}…{gene[-9:]}" for gene, *_ in shown]
        top.set_yticks(range(len(shown)), labels)
        top.invert_yaxis()
    else:
        top.set_yticks([])
        distribution.text(.5, .5, "No comparable genes", transform=distribution.transAxes, ha="center")
    top.axvline(0, color="#52616d", linewidth=.8)
    display = target_gene if len(target_gene) <= 60 else f"{target_gene[:35]}…{target_gene[-20:]}"
    figure.suptitle(f"Target gene   {display}", fontsize=13)
    for axis, grid in ((distribution, "y"), (top, "x")):
        axis.grid(axis=grid, alpha=.18)
        axis.set_axisbelow(True)
        axis.spines[["top", "right"]].set_visible(False)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")


def _report(directory, target_gene, summary):
    png = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    references = " · ".join(f'<a href="{url}">{label}</a>' for label, url in SOURCES.items())
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:980px;padding:0 16px;color:#193442}}
img{{width:100%;height:auto}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1>
<p>目标基因 <strong>{target_gene}</strong>。表达矩阵含 {summary["samples"]} 个样本，与 {summary["compared_genes"]:,} 个其他基因比较。</p>
<p>得到 {summary["correlated"]:,} 个相关系数，达到阈值的正相关基因 {summary["positive"]:,} 个、负相关基因 {summary["negative"]:,} 个。
样本数不足的基因有 {summary["insufficient_pairs"]:,} 个，配对后其中一侧表达恒定的基因有 {summary["constant_input"]:,} 个。</p>
<img alt="Spearman 相关系数分布与相关程度最高的基因" src="data:image/png;base64,{png}">
<p>{METHOD}{LIMITS}完整排名保留每个基因的有效样本数和计算状态。</p>
<p>{references}</p></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, target_gene):
    progress(12, "正在读取基因表达矩阵。")
    raw = DEMO
    if mode != "demo":
        with (directory / INPUT_NAME).open("rb") as stream:
            raw = stream.read(matrix.MAX_TABLE_BYTES + 1)
    progress(39, "正在计算目标基因与其他基因的秩相关。")
    summary, valid, excluded = _rank(raw, target_gene)
    for name, rows in ((RANKING, (*valid, *excluded)),
                       (CANDIDATES, (row for row in valid if row[-1] != "below_cutoff"))):
        with (directory / name).open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(FIELDS)
            writer.writerows(rows)
    progress(76, "正在绘制共表达图并生成简报。")
    _plot(directory, target_gene, valid)
    _report(directory, target_gene, summary)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             "target_gene": target_gene, "summary": summary,
                             "min_paired_samples": matrix.MIN_PAIRED, "min_abs_rho": MIN_ABS_RHO,
                             "source_sha256": sha256(raw).hexdigest(), "citations": SOURCES,
                             "versions": {name: version(name) for name in ("numpy", "scipy", "matplotlib")}})
    with ZipFile(directory / ARCHIVE, "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "plot.png", "figure.svg", RANKING, CANDIDATES, "run.json"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
