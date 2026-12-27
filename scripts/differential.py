"""Two-group differential expression on human RNA-seq counts."""

from __future__ import annotations

import base64
from collections import Counter
import csv
from dataclasses import dataclass
from fractions import Fraction
import hashlib
import html
from importlib.metadata import version
import json
import math
from pathlib import Path
import random
import re
import socket
from typing import Callable

if __package__:
    from .figure_export import REPORT_STYLE, save_figure, volcano
    from .expression import ExpressionError, MAX_MATRIX_BYTES, read_labeled_counts
else:
    from figure_export import REPORT_STYLE, save_figure, volcano
    from expression import ExpressionError, MAX_MATRIX_BYTES, read_labeled_counts


WORKFLOW_ID = "bulk-rnaseq-de"
DEFAULT_REQUEST = "运行教学 RNA-seq 差异表达分析"
OUTPUTS = ("report.html", "differential.csv", "plot.png", "run.json")
MAX_GROUP_BYTES = 16 * 1024
MAX_DE_SAMPLES = 32
MAX_DE_FEATURES = 20_000
MIN_TEST_FEATURES = 20
ALPHA = .05
LIMITS = "仅适用于两个独立样本组的单因素比较。重复测量、配对、批次或混杂因素需要另行设计。"
ADJUSTED_LIMITS = "适用于两个条件的加性固定效应设计。配对时每对在两个条件下各有一个样本。"
METHOD = "负二项模型和双侧 Wald 检验。每个基因须在至少 3 个样本中计数不低于 10。以 BH 校正控制 FDR。"
GROUP_LABEL = re.compile(r"[A-Za-z][A-Za-z0-9_.-]{0,31}")
COVARIATE_LABEL = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,31}")
COVARIATES = ("pair_id", "batch")
HUMAN_GENE = re.compile(r"ENSG[0-9]{11}(?:\.[0-9]{1,6})?")
RESULT_COLUMNS = ("baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")
RNA_COLUMNS = (*RESULT_COLUMNS, "log2FoldChange_shrunk")
DESIGN_DOC = "https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html"
METHOD_PAPER = "https://doi.org/10.1186/s13059-014-0550-8"


class DifferentialError(ValueError):
    pass


@dataclass
class Design:
    columns: list[str]
    values: list[list[int]]
    covariates: dict[str, list[str]]
    summary: dict


@dataclass
class Inputs:
    samples: list[str]
    features: list[str]
    counts: list[list[int]]
    groups: list[str]
    contrast: dict
    design: Design


def describe_workflows() -> list[dict]:
    return [{"id": WORKFLOW_ID, "title": "批量 RNA-seq 差异表达", "engine": "PyDESeq2",
             "description": "两组 RNA-seq 差异表达。上传分组表可指定完整配对、批次或可估计的配对加批次设计。",
             "example_request": DEFAULT_REQUEST, "input_modes": ["demo", "bulk-tsv"], "outputs": list(OUTPUTS)}]


def prepare_plan(request: str, *, files: tuple[bytes, bytes] | None = None,
                 comparison: str | None = None, reference: str | None = None) -> dict:
    if not isinstance(request, str) or not 1 <= len(request.strip()) <= 400:
        raise DifferentialError("请输入 1 至 400 个字符的分析需求。")
    request = request.strip()
    if not re.search(r"差异表达|差异基因|\bdifferential expression\b|\bbulk[- ]rna[- ]?seq\b", request, re.IGNORECASE):
        raise DifferentialError(f"可以输入「{DEFAULT_REQUEST}」。")
    if not files:
        if comparison is not None or reference is not None:
            raise DifferentialError("教学示例使用固定的分组和比较方向。")
        if re.search(r"我的|上传|自带|本机|\bmy\b|\bupload\b", request, re.IGNORECASE):
            raise DifferentialError("请通过网页上传计数及分组文件，并指定比较组与参考组。")
        contrast = {"comparison": "treatment", "reference": "control", "n_comparison": 4, "n_reference": 4}
        design = _build_design(["control"] * 4 + ["treatment"] * 4, {}, "treatment", "control")
        description = "内置教学数据（8 个样本、96 个特征）"
    else:
        if re.search(r"教学|示例|演示|\b(?:demo|example|tutorial)\b", request, re.IGNORECASE):
            raise DifferentialError("已选上传文件，请将请求改为「进行差异表达分析」。")
        inputs = read_inputs(*files, comparison, reference)
        contrast = inputs.contrast
        design = inputs.design
        description = f"上传的计数和分组表（{len(inputs.samples)} 个样本、{len(inputs.features)} 个基因）"
    return {"id": WORKFLOW_ID, "title": "批量 RNA-seq 差异表达", "engine": "PyDESeq2", "request": request,
            "input_mode": "bulk-tsv" if files else "demo", "outputs": list(OUTPUTS), "contrast": contrast,
            "design": design.summary,
            "method": (f"比较 {contrast['comparison']} 相对 {contrast['reference']}。模型 {design.summary['formula']}。"
                       f"设计矩阵秩 {design.summary['rank']}，剩余自由度 {design.summary['residual_df']}。{METHOD}"
                       "在 BH 校正前按标准化平均计数独立过滤。另列 apeGLM 收缩估计，仅供描述。"),
            "input_summary": description, "limitations": ADJUSTED_LIMITS if design.covariates else LIMITS,
            "compute": "计算主机 CPU"}


def _rank(rows: list[list[int]]) -> int:
    # The matrix has at most 32 samples. Exact elimination avoids a numerical threshold
    # and lets the workbench validate designs without loading the analysis libraries.
    matrix = [[Fraction(value) for value in row] for row in rows]
    rank = 0
    for column in range(len(rows[0])):
        pivot = next((idx for idx in range(rank, len(matrix)) if matrix[idx][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        leading = matrix[rank]
        for idx in range(rank + 1, len(matrix)):
            row = matrix[idx]
            if row[column]:
                factor = row[column] / leading[column]
                matrix[idx] = [a - factor * b for a, b in zip(row, leading)]
        rank += 1
    return rank


def _build_design(labels: list[str], covariates: dict[str, list[str]], comparison: str, reference: str) -> Design:
    pairs = covariates.get("pair_id", [])
    matched = Counter(zip(pairs, labels))
    if pairs and any(matched[pair, group] != 1 for pair in set(pairs) for group in (comparison, reference)):
        raise DifferentialError("每个 pair_id 必须包含恰好一个比较组样本和一个参考组样本。请核对缺失配对或重复样本。")
    batches = covariates.get("batch", [])
    batch_levels = sorted(set(batches))
    if batches and len(batch_levels) < 2:
        raise DifferentialError("批次列只包含一个水平。单批次设计可省略 batch 列。")
    stratified = Counter(zip(batches, labels))
    by_batch = [{"batch": batch, "n_reference": stratified[batch, reference],
                 "n_comparison": stratified[batch, comparison]} for batch in batch_levels]
    if by_batch and all(not (item["n_reference"] and item["n_comparison"]) for item in by_batch):
        raise DifferentialError("批次与分组完全混杂。各批次只包含一种条件，无法区分分组效应和批次效应。")
    if pairs and batches and len(set(zip(pairs, batches))) == len(set(pairs)):
        raise DifferentialError("批次在每对内恒定，配对固定效应已包含该批次差异。可省略 batch 列，保留 pair_id。")

    columns = ["Intercept"]
    rows = [[1] for _ in labels]
    baselines = {"condition": reference} if covariates else {}
    for factor, values in covariates.items():
        baseline, *levels = sorted(set(values))
        baselines[factor] = baseline
        columns.extend(f"{factor}[{level}]" for level in levels)
        for row, value in zip(rows, values):
            row.extend(int(value == level) for level in levels)
    columns.append(f"condition[{comparison}]")
    for row, label in zip(rows, labels):
        row.append(int(label == comparison))
    rank = _rank(rows)
    if rank != len(columns):
        raise DifferentialError(f"设计矩阵不是满秩（{rank}/{len(columns)}）。配对、批次或分组中存在无法独立估计的效应。")
    residual = len(rows) - rank
    if residual < 1:
        raise DifferentialError("设计没有剩余自由度，无法估计离散度。请增加重复或减少有充分依据的模型项。")
    summary = {"formula": "~" + " + ".join((*covariates, "condition")), "n_parameters": len(columns), "rank": rank,
               "residual_df": residual, "n_pairs": len(set(pairs)), "n_batches": len(batch_levels),
               "batch_by_group": by_batch, "reference_levels": baselines}
    return Design(columns, rows, covariates, summary)


def read_inputs(counts: bytes, groups: bytes, comparison: str, reference: str, *, demo: bool = False) -> Inputs:
    try:
        samples, features, values = read_labeled_counts(counts)
    except ExpressionError as exc:
        raise DifferentialError(str(exc)) from exc
    if not 6 <= len(samples) <= MAX_DE_SAMPLES or not MIN_TEST_FEATURES <= len(features) <= MAX_DE_FEATURES:
        raise DifferentialError("支持 6 至 32 个样本、20 至 20,000 个基因。")
    if not demo:
        if any(not HUMAN_GENE.fullmatch(gene) for gene in features):
            raise DifferentialError("自带计数表当前使用人类 Ensembl 基因编号，如 ENSG 加 11 位数字，可附版本号。")
        if len({gene.split('.')[0] for gene in features}) != len(features):
            raise DifferentialError("同一 Ensembl 基因的多个版本不能作为不同基因行输入。")
    mapping, covariate_names = read_sample_groups(groups, comparison, reference)
    labels, contrast, design = sample_design(samples, mapping, covariate_names, comparison, reference)
    return Inputs(samples, features, values, labels, contrast, design)


def read_sample_groups(groups, comparison, reference, *, sample_pattern=re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}")):
    for label in (comparison, reference):
        if not isinstance(label, str) or not GROUP_LABEL.fullmatch(label):
            raise DifferentialError("参考组和比较组必须以字母开头，只使用字母、数字、点、下划线或连字符。")
    if comparison == reference:
        raise DifferentialError("比较组和参考组应不同。")
    if not isinstance(groups, bytes) or not 0 < len(groups) <= MAX_GROUP_BYTES:
        raise DifferentialError("样本分组 TSV 必须非空，且不超过 16 KiB。")
    try:
        lines = groups.decode("utf-8-sig").splitlines()
    except UnicodeError as exc:
        raise DifferentialError("样本分组表须为 UTF-8 TSV。") from exc
    names = lines[0].split("\t") if lines else []
    allowed = {"sample_id", "group", *COVARIATES}
    if not {"sample_id", "group"} <= set(names) <= allowed or len(names) != len(set(names)):
        raise DifferentialError("分组表须包含 sample_id 和 group，另可提供 pair_id、batch。表头不可重复。")
    sample_idx, group_idx = names.index("sample_id"), names.index("group")
    covariate_idx = {name: names.index(name) for name in COVARIATES if name in names}
    mapping = {}
    for line in lines[1:]:
        cols = line.split("\t")
        if (len(cols) != len(names) or cols[sample_idx] in mapping
                or not sample_pattern.fullmatch(cols[sample_idx])
                or cols[group_idx] not in (reference, comparison)):
            raise DifferentialError("分组表必须为每个样本指定一次分组，且只包含指定的比较组和参考组。")
        if any(not COVARIATE_LABEL.fullmatch(cols[idx]) for idx in covariate_idx.values()):
            raise DifferentialError("pair_id 和 batch 须完整填写为 1 至 32 位字母、数字、点、下划线或连字符编码。")
        mapping[cols[sample_idx]] = {"group": cols[group_idx], **{key: cols[idx] for key, idx in covariate_idx.items()}}
    return mapping, tuple(covariate_idx)


def sample_design(samples, mapping, covariate_names, comparison, reference):
    if set(mapping) != set(samples):
        raise DifferentialError("样本分组表的样本编号必须与计数表列名完全一致。")
    labels = [mapping[sample]["group"] for sample in samples]
    sizes = Counter(labels)
    if min(sizes[comparison], sizes[reference]) < 3:
        raise DifferentialError("参考组和比较组均须至少有 3 个样本。独立设计使用生物学重复，配对设计至少有 3 个完整配对。")
    covariates = {name: [mapping[sample][name] for sample in samples] for name in covariate_names}
    design = _build_design(labels, covariates, comparison, reference)
    return labels, {"comparison": comparison, "reference": reference, "n_comparison": sizes[comparison],
                    "n_reference": sizes[reference]}, design


def demo_inputs(*, human_ids: bool = False) -> tuple[bytes, bytes]:
    rng = random.Random(119)
    samples = [f"S{i}" for i in range(1, 9)]
    counts = ["feature_id\t" + "\t".join(samples)]
    for feature in range(1, 97):
        base = 55 + ((feature * 137) % 420)
        fold = 5 if feature <= 10 else .2 if feature <= 20 else 1
        levels = [max(1, round(base * (fold if i >= 4 else 1) * rng.lognormvariate(0, .19))) for i in range(8)]
        label = f"ENSG{feature:011d}" if human_ids else f"DEMO_{feature:03d}"
        counts.append("\t".join([label, *map(str, levels)]))
    groups = ["sample_id\tgroup", *[f"{sample}\t{'control' if i < 4 else 'treatment'}" for i, sample in enumerate(samples)]]
    return ("\n".join(counts) + "\n").encode(), ("\n".join(groups) + "\n").encode()


def require_analysis_dependencies() -> None:
    try:
        from pydeseq2.dds import DeseqDataSet
        from pydeseq2.ds import DeseqStats
        from matplotlib.backends.backend_agg import FigureCanvasAgg
    except (ImportError, OSError) as exc:
        raise DifferentialError('计算主机缺少差异表达依赖。请在 Python 3.12 或以上的独立环境安装 ".[bulk]"。') from exc


def plot_volcano(path: Path, rows: list[dict], *, title="Bulk RNA-seq differential expression") -> str:
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(7.2, 3.75), layout="constrained")
    FigureCanvasAgg(figure)
    plotted = [r for r in rows if r["status"] in ("up", "down", "not_significant")]
    use_shrunk = bool(plotted) and all(r.get("log2FoldChange_shrunk") is not None
                                      and (r["status"] == "not_significant" or
                                           r["log2FoldChange"] * r["log2FoldChange_shrunk"] > 0) for r in plotted)
    key = "log2FoldChange_shrunk" if use_shrunk else "log2FoldChange"
    if use_shrunk:
        title += " · apeGLM"
    points = ((r[key], r["padj"], r["feature_id"], None, None) for r in plotted)
    volcano(figure, points, title, ALPHA)
    save_figure(figure, path)
    return key


def render_report(job_dir: Path, contrast: dict, summary: dict, model: dict, *,
                  title="批量 RNA-seq 差异表达报告", context="", feature_label="基因",
                  directions=("上调", "下调"), plot_alt="比较组相对参考组的差异表达火山图", settings=None) -> None:
    x = html.escape(contrast['comparison'])
    y = html.escape(contrast['reference'])
    formula = html.escape(model["formula"])
    label = html.escape(feature_label)
    estimation = ""
    if settings and settings["independent_filter"]:
        display = ("apeGLM 收缩估计" if settings["plot_effect"] == "log2FoldChange_shrunk" else "原始效应估计")
        estimation = (f"按标准化平均计数独立过滤 {summary['independent_filtered']} 个低信息特征"
                      "（independent_filtered），它们保留原始 p 值，未纳入 BH 校正。"
                      f"图中统一使用{display}。原始倍数变化及其标准误用于推断，收缩值仅供描述，"
                      "无法稳定估计时收缩列留为 NA。小效应也可能被过度收缩，复核时请对照原始估计及其标准误。")
    increased, decreased = map(html.escape, directions)
    design_details = []
    if model["n_pairs"]:
        design_details.append(f"{model['n_pairs']} 个完整配对")
    if model["n_batches"]:
        design_details.append(f"{model['n_batches']} 个批次")
    factors = ("纳入" + "和".join(design_details) + "。") if design_details else ""
    batch_table = ""
    if model["batch_by_group"]:
        rows = "".join(f"<tr><th scope='row'>{html.escape(batch['batch'])}</th><td>{batch['n_reference']}</td>"
                       f"<td>{batch['n_comparison']}</td></tr>" for batch in model["batch_by_group"])
        batch_table = f"<table><thead><tr><th>批次</th><th>参考组</th><th>比较组</th></tr></thead><tbody>{rows}</tbody></table>"
    sizes = [sample["size_factor"] for sample in model["samples"]]
    image = base64.b64encode((job_dir / "plot.png").read_bytes()).decode("ascii")
    (job_dir / "report.html").write_text(f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1"><title>{html.escape(title)}</title>
<style>body {{font: 16px/1.65 system-ui,sans-serif;max-width:56rem;margin:2rem auto;padding:0 1rem;color:#17313a}} img {{max-width:100%;height:auto}}
table {{border-collapse:collapse}} th,td {{text-align:left;padding:.3rem .8rem;border-bottom:1px solid #ccd4dd}}{REPORT_STYLE}</style>
<main><h1>{html.escape(title)}</h1>
{context}
<p>比较组 <strong>{x}</strong>（{contrast['n_comparison']} 个样本）相对参考组 <strong>{y}</strong>（{contrast['n_reference']} 个样本）。</p>
<p>共输入 {summary['total_features']} 个{label}，其中 {summary['tested']} 个取得校正后 p 值。按 FDR ≤ 0.05 判定，{increased} {summary['up']} 个，{decreased} {summary['down']} 个。</p>
<img src="data:image/png;base64,{image}" alt="{html.escape(plot_alt)}">
<p>{METHOD.replace("基因", label)} 采用正计数大小因子和 Cook’s distance 异常值检查。{estimation}火山图将小于 1e−300 的校正值画在 300 处。</p>
<h2>模型与样本诊断</h2>
<p>设计公式 <code>{formula}</code>。{factors}设计矩阵秩 {model['rank']}，剩余自由度 {model['residual_df']}。
大小因子范围 {min(sizes):.3g}–{max(sizes):.3g}。离散度趋势 {html.escape(model['dispersion_fit'])}。</p>
{batch_table}
<p><code>run.json</code> 保存模型实际使用的设计矩阵、对比向量和逐样本大小因子。未进入统计或无法估计的{label}在差异表中保留并标注状态。</p>
<p><a href="{DESIGN_DOC}">DESeq2 模型与配对设计</a> · <a href="{METHOD_PAPER}">DESeq2 方法论文</a></p></main></html>\n""",
                                         encoding="utf-8")


def run_analysis(job_dir: Path, mode: str, progress: Callable[[int, str], None], *, contrast: dict) -> list[str]:
    require_analysis_dependencies()

    progress(8, "正在核对计数及样本分组")
    if mode == "demo":
        counts, groups = demo_inputs()
    elif mode == "bulk-tsv":
        with (job_dir / "input.tsv").open("rb") as stream:
            counts = stream.read(MAX_MATRIX_BYTES + 1)
        with (job_dir / "groups.tsv").open("rb") as stream:
            groups = stream.read(MAX_GROUP_BYTES + 1)
    else:
        raise DifferentialError("未知差异表达输入类型。")
    inputs = read_inputs(counts, groups, contrast['comparison'], contrast['reference'], demo=mode == "demo")
    fitted = fit_inputs(job_dir, inputs, progress)
    render_report(job_dir, fitted["contrast"], fitted["summary"], fitted["model"], settings=fitted["settings"])
    run = {"workflow": WORKFLOW_ID, "workflow_version": 3, "input_mode": mode, "compute_host": socket.gethostname(),
           **fitted, "input_sha256": {"counts": hashlib.sha256(counts).hexdigest(), "groups": hashlib.sha256(groups).hexdigest()}}
    (job_dir / "run.json").write_text(json.dumps(run, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    progress(98, "结果已生成")
    return list(OUTPUTS)


def fit_inputs(job_dir, inputs, progress, *, bulk=True):
    rows, result = fit_model(inputs, progress, independent_filter=bulk, shrink=bulk)
    progress(90, "正在写入差异基因表和报告")
    with (job_dir / "differential.csv").open("w", encoding="utf-8", newline="") as stream:
        columns = RNA_COLUMNS if bulk else RESULT_COLUMNS
        out = csv.DictWriter(stream, fieldnames=("feature_id", *columns, "status"))
        out.writeheader()
        out.writerows({key: "NA" if value is None else value for key, value in row.items()} for row in rows)
    result["settings"]["plot_effect"] = plot_volcano(job_dir / "plot.png", rows)
    return result


def _verify_bh(rows):
    """Independently recalculate BH over the exact family of available Wald P values."""
    family = []
    for row in rows:
        p, q = row["pvalue"], row["padj"]
        if p is None and q is None:
            continue
        # Independent filtering deliberately leaves padj undefined for a subset
        # of low-information genes. Those p-values are not part of the BH family.
        if p is not None and q is None and row.get("status") == "independent_filtered":
            if not 0 <= p <= 1:
                raise DifferentialError("原始 P 值超出范围，已停止生成结果。")
            continue
        if p is None or q is None or not (0 <= p <= 1 and 0 <= q <= 1):
            raise DifferentialError("原始与校正 P 值不完整或超出范围，已停止生成结果。")
        family.append((p, q))
    running = 1.
    for rank, (p, q) in enumerate(sorted(family, reverse=True)):
        running = min(running, p * len(family) / (len(family) - rank))
        if not math.isclose(q, running, rel_tol=1e-9, abs_tol=1e-14):
            raise DifferentialError("BH 多重校正与独立复核不一致，已停止生成结果。")
    return len(family)


def fit_model(inputs, progress, *, feature_label="基因", max_test_features=None,
              independent_filter=True, shrink=True):
    import numpy as np
    import pandas as pd
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    contrast = inputs.contrast
    matrix = np.asarray(inputs.counts, dtype=np.int64)
    eligible = (matrix >= 10).sum(axis=1) >= 3
    candidate_count = int(eligible.sum())
    if candidate_count < MIN_TEST_FEATURES:
        raise DifferentialError(f"低计数过滤后少于 {MIN_TEST_FEATURES} 个合格{feature_label}，无法执行该流程。")
    if max_test_features is not None and candidate_count > max_test_features:
        raise DifferentialError(f"低计数过滤后合格{feature_label}超过 {max_test_features:,} 个。")
    selected = matrix[eligible]
    if np.any((selected > 0).sum(axis=0) < MIN_TEST_FEATURES):
        raise DifferentialError(f"至少一个样本在合格{feature_label}中只有少量非零计数，无法可靠估计大小因子。")
    features = [gene for gene, keep in zip(inputs.features, eligible) if keep]
    table = pd.DataFrame(selected.T, index=inputs.samples, columns=features)
    definition = inputs.design
    metadata = pd.DataFrame({"condition": inputs.groups, **definition.covariates}, index=inputs.samples)
    design = "~condition"
    test_contrast = ["condition", contrast["comparison"], contrast["reference"]]
    if definition.covariates:
        design = pd.DataFrame(definition.values, index=inputs.samples, columns=definition.columns, dtype=float)
        test_contrast = np.zeros(len(definition.columns))
        test_contrast[-1] = 1
    progress(25, "正在拟合负二项模型")
    dds = DeseqDataSet(counts=table, metadata=metadata, design=design, size_factors_fit_type="poscounts",
                      refit_cooks=False, n_cpus=1, quiet=True)
    dds.deseq2()
    progress(70, "正在进行 Wald 检验与多重校正")
    stats = DeseqStats(dds, contrast=test_contrast,
                       alpha=ALPHA, cooks_filter=True, independent_filter=independent_filter,
                       n_cpus=1, quiet=True)
    stats.summary()
    # Keep the MLE in the canonical column for compatibility and add an
    # adaptive apeGLM estimate for ranking and visualisation. Shrinkage leaves
    # the Wald p-values and BH decisions unchanged, while reducing unstable
    # fold changes from low-count genes.
    estimates = stats.results_df.copy()
    shrinkage_error = None
    columns = RNA_COLUMNS if shrink else RESULT_COLUMNS
    if shrink:
        estimates["log2FoldChange_shrunk"] = np.nan
        try:
            # With two conditions the only nonzero contrast element is +1 or
            # -1. PyDESeq2 returns the coefficient in the design's orientation.
            vector = np.asarray(stats.contrast_vector)
            index, = np.flatnonzero(vector)
            if abs(vector[index]) != 1 or index == 0:
                raise ValueError("Expected a single signed condition coefficient")
            stats.lfc_shrink(coeff=stats.LFC.columns[index], adapt=True)
            shrunk = stats.results_df["log2FoldChange"] * vector[index]
            converged = getattr(stats, "_LFC_shrink_converged", None)
            if converged is not None:
                shrunk = shrunk.where(converged.fillna(False))
            estimates["log2FoldChange_shrunk"] = shrunk.where(np.isfinite(shrunk))
        except (ValueError, KeyError, RuntimeError, FloatingPointError, np.linalg.LinAlgError) as exc:
            shrinkage_error = type(exc).__name__
    results = estimates.to_dict(orient="index")
    rows = []
    for gene in inputs.features:
        record = results.get(gene)
        values = {column: None for column in columns}
        status = "low_count"
        if record is not None:
            for column in columns:
                value = float(record[column])
                values[column] = value if math.isfinite(value) else None
            padj, effect = values["padj"], values["log2FoldChange"]
            status = ("independent_filtered" if independent_filter and padj is None and values["pvalue"] is not None
                      else "unavailable" if padj is None or effect is None else "not_significant")
            if status == "not_significant" and padj <= ALPHA:
                status = "up" if effect > 0 else "down" if effect < 0 else "not_significant"
        rows.append({"feature_id": gene, **values, "status": status})
    family_size = _verify_bh(rows)
    buckets = Counter(row["status"] for row in rows)
    tested = len(rows) - buckets["low_count"] - buckets["unavailable"] - buckets["independent_filtered"]
    if tested == 0:
        raise DifferentialError("这批数据没有得到可用的差异检验结果。")
    summary = {"samples": len(inputs.samples), "total_features": len(rows), "tested": tested,
               "up": buckets["up"], "down": buckets["down"], "filtered": buckets["low_count"],
               "unavailable": buckets["unavailable"]}
    if independent_filter:
        summary["independent_filtered"] = buckets["independent_filtered"]
    fitted = dds.obsm["design_matrix"].loc[inputs.samples]
    size_factors = dds.obs.loc[inputs.samples, "size_factors"].to_numpy(dtype=float)
    if not np.isfinite(size_factors).all() or np.any(size_factors <= 0):
        raise DifferentialError("部分样本没有有效的正计数大小因子。请核对样本计数。")
    model = {**definition.summary, "design_columns": list(fitted.columns), "contrast_vector": stats.contrast_vector.tolist(),
             "dispersion_fit": dds.uns["disp_function_type"],
             "samples": [
                 {"sample_id": name, "group": inputs.groups[i],
                  **{key: values[i] for key, values in definition.covariates.items()},
                  "design_row": row, "size_factor": float(size_factors[i])}
                 for i, (name, row) in enumerate(zip(inputs.samples, fitted.to_numpy(dtype=float).tolist()))
             ]}
    rows.sort(key=lambda row: (row["padj"] is None, row["padj"] or 0, row["feature_id"]))
    settings = {"design": definition.summary["formula"], "size_factors": "poscounts", "fdr_method": "BH", "alpha": ALPHA,
                "bh_family_size": family_size, "bh_recomputed": True,
                "low_count_filter": "count>=10 in at least 3 samples", "cooks_filter": True,
                "refit_cooks": False, "independent_filter": bool(independent_filter),
                "independent_filtered": buckets["independent_filtered"],
                "lfc_shrinkage": "apeglm_adaptive_cauchy" if shrink and shrinkage_error is None else False,
                "shrunk_estimates": int(estimates["log2FoldChange_shrunk"].notna().sum()) if shrink else 0,
                "lfc_shrinkage_error": shrinkage_error}
    return rows, {"contrast": contrast, "summary": summary, "settings": settings, "model": model,
                  "versions": {name: version(name) for name in ("numpy", "pandas", "matplotlib", "pydeseq2")}}
