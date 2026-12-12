"""Two-group differential abundance on protein-level log2 intensities."""

import base64
from collections import Counter
from hashlib import sha256
from html import escape
from importlib.metadata import version
from math import hypot, log10, sqrt
import socket
from statistics import mean, stdev
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from . import differential, proteomics
    from .expression import ExpressionError
    from .public_source import write_record
else:
    import differential
    import proteomics
    from expression import ExpressionError
    from public_source import write_record


WORKFLOW_ID = "human-proteomics-differential"
TITLE = "定量蛋白组差异丰度分析"
DEFAULT_REQUEST = "演示配对蛋白组差异丰度分析"
INPUT_NAME, GROUP_NAME = "protein.tsv", "protein-groups.tsv"
OUTPUTS = ("report.html", "plot.png", "protein-differential.csv", "proteomics-differential.zip", "run.json")
MIN_REPLICATES, ALPHA = 3, .05
SUMMARY_FIELDS = ("samples", "proteins", "tested", "insufficient_observations", "zero_variance", "up", "down")
METHODS = {"welch": "Welch 双侧 t 检验", "paired": "配对双侧 t 检验"}
LIMITATIONS = ("请提供已质控、尺度一致且适合样本间比较的蛋白强度。缺失值保留，分析基于观测强度。"
               "丰度相关缺失可能造成偏倚。当前模型只支持两组独立或一对一配对设计。")
SOURCES = {
    "Welch t-test": "https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_ind.html",
    "Paired t-test": "https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_rel.html",
    "Proteomics missing values benchmark": "https://doi.org/10.1038/s41598-017-03650-8",
    "Benjamini–Hochberg correction": "https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.false_discovery_control.html",
}
DEMO = b"""protein_id	A1	B3	B1	A3	A2	B2	A4	B4
P_UP	0	9.2	7	2	1	9.1	3	10
P_DOWN	7	2	0	9	8	.9	10	3.1
P_SHARED	5	6	5	6	5.5	5.9	6.5	6.1
P_PARTIAL	1	4.3	3.1	2	NA	3.3	2.5	4.7
P_FEW_PAIRS	NA	5	4	2	1	NA	3	6
P_CONSTANT	2	3	3	2	2	3	2	3
"""
DEMO_GROUPS = b"""sample_id	group	pair_id
A1	control	D1
A2	control	D2
A3	control	D3
A4	control	D4
B1	treatment	D1
B2	treatment	D2
B3	treatment	D3
B4	treatment	D4
"""
FIELDS = ("protein_id", "status", "n_comparison_observed", "n_reference_observed", "n_complete_pairs",
          "mean_comparison_log2", "mean_reference_log2", "log2_fold_change", "ci95_lower", "ci95_upper",
          "p_value", "fdr_bh", "direction")


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "SciPy", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "abundance-tsv"], "description": "使用独立组或配对设计比较定量蛋白组丰度。"}]


def require_analysis_dependencies():
    try:
        import matplotlib
        import numpy
        from scipy.stats import false_discovery_control, t
    except (ImportError, OSError) as error:
        raise ExpressionError('计算主机缺少蛋白组差异分析依赖。请安装 ".[expression,study]"。') from error


def _design(samples, groups, comparison, reference):
    mapping, covariates = differential.read_sample_groups(groups, comparison, reference, sample_pattern=proteomics.ID)
    if "batch" in covariates:
        raise ExpressionError("蛋白组差异分析尚未支持 batch 模型。请使用适合两组直接比较的数据。")
    if set(samples) != set(mapping):
        raise ExpressionError("分组表的样本编号须与丰度表列名完全一致。")
    ordered = [[i for i, sample in enumerate(samples) if mapping[sample]["group"] == label]
               for label in (comparison, reference)]
    n_comparison, n_reference = map(len, ordered)
    if min(n_comparison, n_reference) < MIN_REPLICATES:
        raise ExpressionError("两组各须至少有 3 个生物学样本。")
    paired = "pair_id" in covariates
    pairs = []
    if paired:
        by_pair = [{mapping[samples[i]]["pair_id"]: i for i in indices} for indices in ordered]
        if (len(by_pair[0]) != n_comparison or len(by_pair[1]) != n_reference
                or by_pair[0].keys() != by_pair[1].keys()):
            raise ExpressionError("每个 pair_id 须恰有一个比较组样本和一个参考组样本。")
        pairs = sorted(by_pair[0])
        ordered = [[indices[pair] for pair in pairs] for indices in by_pair]
    contrast = {"comparison": comparison, "reference": reference, "n_comparison": n_comparison,
                "n_reference": n_reference, "model": "paired" if paired else "welch", "pairs": len(pairs)}
    return contrast, ordered, [mapping[sample] for sample in samples]


def prepare_plan(request, *, matrix=None, groups=None, scale=None, comparison=None, reference=None):
    demo = matrix is None
    if demo:
        if any(value is not None for value in (groups, scale, comparison, reference)):
            raise ExpressionError("请同时提供蛋白丰度、分组、强度尺度及比较方向。")
        matrix, groups, scale, comparison, reference = DEMO, DEMO_GROUPS, "log2", "treatment", "control"
    if not isinstance(matrix, bytes) or not 0 < len(matrix) <= proteomics.MAX_TABLE_BYTES:
        raise ExpressionError("蛋白丰度 TSV 必须非空且不超过 4 MiB。")
    if not isinstance(scale, str) or scale not in proteomics.SCALE:
        raise ExpressionError("请选择线性强度或已取 log₂ 的强度。")
    samples = proteomics._header(proteomics._table(matrix, proteomics.MAX_TABLE_BYTES))
    contrast, _, _ = _design(samples, groups, comparison, reference)
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "SciPy", "request": request,
            "input_mode": "demo" if demo else "abundance-tsv", "outputs": list(OUTPUTS), "scale": scale, "contrast": contrast,
            "input_summary": f"{'内置教学数据' if demo else '蛋白丰度与分组 TSV'} · {len(samples)} 个样本",
            "method": (f"{comparison} 相对 {reference}。{proteomics.SCALE[scale]}。"
                       f"{METHODS[contrast['model']]}，逐蛋白报告有效观测数、log₂ 倍数变化与 95% 置信区间，"
                       "在实际检验的蛋白中做 BH 多重校正。"),
            "limitations": LIMITATIONS, "compute": "计算主机 CPU"}


def _protein_row(protein, comparison, reference, paired):
    import numpy as np
    from scipy.stats import t

    observed_a, observed_b = np.isfinite(comparison), np.isfinite(reference)
    complete = observed_a & observed_b if paired else None
    row = dict.fromkeys(FIELDS)
    row.update(protein_id=protein, n_comparison_observed=int(observed_a.sum()),
               n_reference_observed=int(observed_b.sum()), n_complete_pairs=int(complete.sum()) if paired else None)
    a, b = comparison[complete if paired else observed_a].tolist(), reference[complete if paired else observed_b].tolist()
    row.update(mean_comparison_log2=mean(a) if a else None, mean_reference_log2=mean(b) if b else None)
    if min(len(a), len(b)) < MIN_REPLICATES:
        return {**row, "status": "insufficient_observations"}
    if paired:
        differences = [x - y for x, y in zip(a, b)]
        effect = mean(differences)
        se = stdev(differences) / sqrt(len(a))
        df = len(a) - 1
    else:
        effect = row["mean_comparison_log2"] - row["mean_reference_log2"]
        sa, sb = stdev(a) / sqrt(len(a)), stdev(b) / sqrt(len(b))
        se = hypot(sa, sb)
        df = 1 / ((sa / se)**4 / (len(a) - 1) + (sb / se)**4 / (len(b) - 1)) if se else None
    row["log2_fold_change"] = effect
    if not se:
        return {**row, "status": "zero_variance"}
    half_width = float(t.ppf(.975, df)) * se
    return {**row, "status": "tested", "ci95_lower": effect - half_width, "ci95_upper": effect + half_width,
            "p_value": float(2 * t.sf(abs(effect / se), df))}


def _plot(directory, tested):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(7.8, 4.8), layout="constrained")
    FigureCanvasAgg(figure)
    ax = figure.subplots()
    for direction, label, color in (("up", "Higher in comparison", "#a42350"),
                                    ("down", "Lower in comparison", "#147d86"),
                                    ("none", "FDR > 0.05 or zero effect", "#7d8992")):
        points = [row for row in tested if row["direction"] == direction]
        if points:
            ax.scatter([row["log2_fold_change"] for row in points],
                       [-log10(max(row["fdr_bh"], 1e-300)) for row in points],
                       s=18, alpha=.65, color=color, label=label, linewidths=0)
    if tested:
        ax.axhline(-log10(ALPHA), color="#606a74", linestyle=":", linewidth=1)
        ax.axvline(0, color="#606a74", linestyle=":", linewidth=1)
        ax.legend(frameon=False, fontsize=8)
    else:
        ax.text(.5, .5, "No proteins met the testing criteria", ha="center", va="center", transform=ax.transAxes)
    ax.set(xlabel="Log2 fold change (comparison − reference)", ylabel="−log10(BH-adjusted p-value)",
           title="Protein differential abundance")
    ax.grid(alpha=.17)
    figure.savefig(directory / "plot.png", dpi=160)
    figure.savefig(directory / "figure.svg")


def _report(directory, record):
    summary, contrast = record["summary"], record["contrast"]
    chart = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    links = "".join(f'<li><a href="{url}">{label}</a></li>' for label, url in SOURCES.items())
    observation = ("配对设计中，组均值、变化量和检验均使用该蛋白两侧都有观测的配对。"
                   if contrast["model"] == "paired" else "独立设计按蛋白使用每组的有效观测。")
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:860px;padding:0 16px;color:#192e3a}}
img{{width:100%;height:auto}}</style>
<h1>{TITLE}</h1><p>{escape(contrast["comparison"])}（{contrast["n_comparison"]} 个样本）相对
{escape(contrast["reference"])}（{contrast["n_reference"]} 个样本）。{METHODS[contrast["model"]]}。</p>
<p>{summary["proteins"]} 个蛋白中检验了 {summary["tested"]} 个。
BH 校正后 FDR ≤ {ALPHA:.0%}，丰度较高 {summary["up"]} 个，丰度较低 {summary["down"]} 个。
观测数不足 {summary["insufficient_observations"]} 个，检验标准误为零 {summary["zero_variance"]} 个。</p>
<img alt="横轴为 log₂ 倍数变化、纵轴为负 log₁₀ 校正 p 值的火山图" src="data:image/png;base64,{chart}">
<p>{proteomics.SCALE[record["scale"]]}。{observation}
检验至少需要每组 3 个观测或 3 个完整配对。CSV 保留所有蛋白及检验状态。
95% 置信区间为逐蛋白的区间。图上将极小的校正 p 值截到 10⁻³⁰⁰。</p>
<p>{LIMITATIONS}</p><h2>方法参考</h2><ul>{links}</ul></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, scale, contrast, parent=None):
    from scipy.stats import false_discovery_control

    progress(10, "正在读取蛋白丰度及样本设计。")
    if mode == "demo":
        raw, groups = DEMO, DEMO_GROUPS
    else:
        with (directory / INPUT_NAME).open("rb") as stream:
            raw = stream.read(proteomics.MAX_TABLE_BYTES + 1)
        with (directory / GROUP_NAME).open("rb") as stream:
            groups = stream.read(proteomics.MAX_GROUP_BYTES + 1)
    samples, proteins, values = proteomics._read(raw, scale)
    contrast, (a, b), metadata = _design(samples, groups, contrast["comparison"], contrast["reference"])
    paired = contrast["model"] == "paired"
    progress(30, "正在按蛋白比较两组的观测丰度。")
    rows = [_protein_row(protein, cmp, ref, paired) for protein, cmp, ref in zip(proteins, values[:, a], values[:, b])]
    tested = [row for row in rows if row["status"] == "tested"]
    if tested:
        for row, q in zip(tested, false_discovery_control([row["p_value"] for row in tested], method="bh")):
            row["fdr_bh"] = float(q)
            effect = row["log2_fold_change"]
            row["direction"] = ("up" if effect > 0 else "down") if effect and q <= ALPHA else "none"
    statuses = Counter(row["status"] for row in rows)
    directions = Counter(row["direction"] for row in tested)
    summary = {"samples": len(samples), "proteins": len(proteins), **{key: statuses[key] for key in SUMMARY_FIELDS[2:5]},
               "up": directions["up"], "down": directions["down"]}
    progress(75, "正在绘制火山图并写入差异丰度结果。")
    proteomics._csv(directory / OUTPUTS[2], FIELDS, ([row[key] for key in FIELDS] for row in rows))
    proteomics._csv(directory / "sample-design.csv", ("sample_id", "group", "pair_id"),
                    ((sample, item["group"], item.get("pair_id")) for sample, item in zip(samples, metadata)))
    _plot(directory, tested)
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(), "scale": scale,
              "contrast": contrast, "summary": summary, "min_replicates": MIN_REPLICATES,
              "fdr_threshold": ALPHA, "zero_is_missing": scale == "linear", "imputation": False,
              "source_sha256": {"protein": sha256(raw).hexdigest(), "groups": sha256(groups).hexdigest()},
              "source_job_id": parent, "versions": {name: version(name) for name in ("numpy", "scipy", "matplotlib")},
              "citations": SOURCES}
    write_record(directory, record)
    _report(directory, record)
    with ZipFile(directory / OUTPUTS[3], "w", compression=ZIP_DEFLATED) as archive:
        for name in (*OUTPUTS[:3], "run.json", "figure.svg", "sample-design.csv"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
