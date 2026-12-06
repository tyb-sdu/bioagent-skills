"""Two-group differential expression on existing aggregate human RNA-seq counts."""

from __future__ import annotations

import base64
from collections import Counter
import csv
from dataclasses import dataclass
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
    from .expression import ExpressionError, MAX_MATRIX_BYTES, read_labeled_counts
else:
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
METHOD = "负二项模型和双侧 Wald 检验。每个基因须在至少 3 个样本中计数不低于 10。以 BH 校正控制 FDR。"
GROUP_LABEL = re.compile(r"[A-Za-z][A-Za-z0-9_.-]{0,31}")
HUMAN_GENE = re.compile(r"ENSG[0-9]{11}(?:\.[0-9]{1,6})?")
RESULT_COLUMNS = ("baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")


class DifferentialError(ValueError):
    pass


@dataclass
class Inputs:
    samples: list[str]
    features: list[str]
    counts: list[list[int]]
    groups: list[str]
    contrast: dict


def describe_workflows() -> list[dict]:
    return [{"id": WORKFLOW_ID, "title": "批量 RNA-seq 差异表达", "engine": "PyDESeq2",
             "description": "两组独立样本的差异表达表、火山图和报告。",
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
        description = "内置教学数据（8 个样本、96 个特征）"
    else:
        if re.search(r"教学|示例|演示|\b(?:demo|example|tutorial)\b", request, re.IGNORECASE):
            raise DifferentialError("已选上传文件，请将请求改为「进行差异表达分析」。")
        inputs = read_inputs(*files, comparison, reference)
        contrast = inputs.contrast
        description = f"上传的计数和分组表（{len(inputs.samples)} 个样本、{len(inputs.features)} 个基因）"
    return {"id": WORKFLOW_ID, "title": "批量 RNA-seq 差异表达", "engine": "PyDESeq2", "request": request,
            "input_mode": "bulk-tsv" if files else "demo", "outputs": list(OUTPUTS), "contrast": contrast,
            "method": f"比较 {contrast['comparison']} 相对 {contrast['reference']}。{METHOD}",
            "input_summary": description, "limitations": LIMITS, "compute": "计算主机 CPU"}


def read_inputs(counts: bytes, groups: bytes, comparison: str, reference: str, *, demo: bool = False) -> Inputs:
    for label in (comparison, reference):
        if not isinstance(label, str) or not GROUP_LABEL.fullmatch(label):
            raise DifferentialError("参考组和比较组必须以字母开头，只使用字母、数字、点、下划线或连字符。")
    if comparison == reference:
        raise DifferentialError("比较组和参考组应不同。")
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
    if not 0 < len(groups) <= MAX_GROUP_BYTES:
        raise DifferentialError("样本分组 TSV 必须非空，且不超过 16 KiB。")
    try:
        lines = groups.decode("utf-8-sig").splitlines()
    except UnicodeError as exc:
        raise DifferentialError("样本分组表须为 UTF-8 TSV。") from exc
    if not lines or lines[0] != "sample_id\tgroup":
        raise DifferentialError("样本分组表表头须为 sample_id 和 group 两列。")
    mapping = {}
    for line in lines[1:]:
        cols = line.split("\t")
        if len(cols) != 2 or cols[0] in mapping or cols[1] not in (reference, comparison):
            raise DifferentialError("分组表必须为每个样本指定一次分组，且只包含指定的比较组和参考组。")
        mapping[cols[0]] = cols[1]
    if set(mapping) != set(samples):
        raise DifferentialError("样本分组表的样本编号必须与计数表列名完全一致。")
    labels = [mapping[sample] for sample in samples]
    sizes = Counter(labels)
    if min(sizes[comparison], sizes[reference]) < 3:
        raise DifferentialError("参考组和比较组均须至少有 3 个独立的生物学重复。")
    return Inputs(samples, features, values, labels,
                  {"comparison": comparison, "reference": reference, "n_comparison": sizes[comparison], "n_reference": sizes[reference]})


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


def _volcano(path: Path, rows: list[dict]) -> None:
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(8, 5), layout="constrained")
    FigureCanvasAgg(figure)
    ax = figure.subplots()
    for label, color in (("up", "#9e4330"), ("down", "#146b77"), ("not_significant", "#879291")):
        points = [(r["log2FoldChange"], -math.log10(max(r["padj"], 1e-300))) for r in rows if r["status"] == label]
        if points:
            ax.scatter(*zip(*points), color=color, label=label.replace("_", " "), s=15, alpha=.75)
    ax.axhline(-math.log10(ALPHA), color="#788", linestyle="--", linewidth=1)
    ax.axvline(0, color="#788", linewidth=1)
    ax.set(xlabel="log2 fold change (comparison / reference)", ylabel="-log10(BH adjusted p-value)", title="Bulk RNA-seq differential expression")
    ax.grid(alpha=.18)
    ax.legend(frameon=False)
    figure.savefig(path, dpi=140)


def _report(job_dir: Path, contrast: dict, summary: dict) -> None:
    x = html.escape(contrast['comparison'])
    y = html.escape(contrast['reference'])
    image = base64.b64encode((job_dir / "plot.png").read_bytes()).decode("ascii")
    (job_dir / "report.html").write_text(f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1"><title>批量 RNA-seq 差异表达报告</title>
<style>body {{font: 16px/1.65 system-ui,sans-serif;max-width:56rem;margin:2rem auto;padding:0 1rem;color:#17313a}} img {{max-width:100%;height:auto}}</style>
<main><h1>批量 RNA-seq 差异表达报告</h1>
<p>比较组 <strong>{x}</strong>（{contrast['n_comparison']} 个样本）相对参考组 <strong>{y}</strong>（{contrast['n_reference']} 个样本）。</p>
<p>共输入 {summary['total_features']} 个基因，其中 {summary['tested']} 个取得校正后 p 值。按 FDR ≤ 0.05 判定，上调 {summary['up']} 个，下调 {summary['down']} 个。</p>
<img src="data:image/png;base64,{image}" alt="比较组相对参考组的差异表达火山图">
<p>{METHOD} 采用正计数大小因子、Cook’s distance 标记异常值，并对有可用 p 值的基因做 BH 校正。log₂ 倍数变化为未收缩估计。火山图将小于 1e−300 的校正值画在 300 处。</p>
<p>{LIMITS} 未进入统计或无法估计的行在差异表中保留，并标注状态。</p></main></html>\n""", encoding="utf-8")


def run_analysis(job_dir: Path, mode: str, progress: Callable[[int, str], None], *, contrast: dict) -> list[str]:
    require_analysis_dependencies()
    import numpy as np
    import pandas as pd
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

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
    contrast = inputs.contrast
    matrix = np.asarray(inputs.counts, dtype=np.int64)
    eligible = (matrix >= 10).sum(axis=1) >= 3
    if int(eligible.sum()) < MIN_TEST_FEATURES:
        raise DifferentialError("低计数过滤后少于 20 个合格基因，无法执行该流程。")
    selected = matrix[eligible]
    if np.any((selected > 0).sum(axis=0) < MIN_TEST_FEATURES):
        raise DifferentialError("至少一个样本在合格基因中只有少量非零计数，无法可靠估计大小因子。")
    features = [gene for gene, keep in zip(inputs.features, eligible) if keep]
    table = pd.DataFrame(selected.T, index=inputs.samples, columns=features)
    metadata = pd.DataFrame({"condition": inputs.groups}, index=inputs.samples)
    progress(25, "正在拟合负二项模型")
    dds = DeseqDataSet(counts=table, metadata=metadata, design="~condition", size_factors_fit_type="poscounts",
                      refit_cooks=False, n_cpus=1, quiet=True)
    dds.deseq2()
    progress(70, "正在进行 Wald 检验与多重校正")
    stats = DeseqStats(dds, contrast=["condition", contrast["comparison"], contrast["reference"]],
                       alpha=ALPHA, cooks_filter=True, independent_filter=False, n_cpus=1, quiet=True)
    stats.summary()
    results = stats.results_df.to_dict(orient="index")
    rows = []
    for gene in inputs.features:
        record = results.get(gene)
        values = {column: None for column in RESULT_COLUMNS}
        status = "low_count"
        if record is not None:
            for column in RESULT_COLUMNS:
                value = float(record[column])
                values[column] = value if math.isfinite(value) else None
            padj, effect = values["padj"], values["log2FoldChange"]
            status = "unavailable" if padj is None or effect is None else "not_significant"
            if status == "not_significant" and padj <= ALPHA:
                status = "up" if effect > 0 else "down" if effect < 0 else "not_significant"
        rows.append({"feature_id": gene, **values, "status": status})
    buckets = Counter(row["status"] for row in rows)
    tested = len(rows) - buckets["low_count"] - buckets["unavailable"]
    if tested == 0:
        raise DifferentialError("这批数据没有得到可用的差异检验结果。")
    summary = {"samples": len(inputs.samples), "total_features": len(rows), "tested": tested,
               "up": buckets["up"], "down": buckets["down"], "filtered": buckets["low_count"], "unavailable": buckets["unavailable"]}
    progress(90, "正在写入差异基因表和报告")
    rows.sort(key=lambda row: (row["padj"] is None, row["padj"] or 0, row["feature_id"]))
    with (job_dir / "differential.csv").open("w", encoding="utf-8", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=("feature_id", *RESULT_COLUMNS, "status"))
        out.writeheader()
        out.writerows({key: "NA" if value is None else value for key, value in row.items()} for row in rows)
    _volcano(job_dir / "plot.png", rows)
    _report(job_dir, contrast, summary)
    settings = {"design": "~condition", "size_factors": "poscounts", "fdr_method": "BH", "alpha": ALPHA,
                "low_count_filter": "count>=10 in at least 3 samples", "cooks_filter": True,
                "refit_cooks": False, "independent_filter": False, "lfc_shrinkage": False}
    run = {"workflow": WORKFLOW_ID, "workflow_version": 1, "input_mode": mode, "compute_host": socket.gethostname(),
           "contrast": contrast, "summary": summary, "settings": settings,
           "input_sha256": {"counts": hashlib.sha256(counts).hexdigest(), "groups": hashlib.sha256(groups).hexdigest()},
           "versions": {name: version(name) for name in ("numpy", "pandas", "matplotlib", "pydeseq2")}}
    (job_dir / "run.json").write_text(json.dumps(run, indent=2) + "\n", encoding="utf-8")
    progress(98, "结果已生成")
    return list(OUTPUTS)
