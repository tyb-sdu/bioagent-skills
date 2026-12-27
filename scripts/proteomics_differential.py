"""Two-group differential abundance on protein-level log2 intensities."""

import base64
from collections import Counter
from hashlib import sha256
from html import escape
from importlib.metadata import version
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import REPORT_STYLE, BLUE, ORANGE, save_figure
    from . import differential, intensity_statistics, protein_multiplicity, protein_treat, proteomics
    from .expression import ExpressionError
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, BLUE, ORANGE, save_figure
    import differential
    import intensity_statistics
    import protein_multiplicity
    import protein_treat
    import proteomics
    from expression import ExpressionError
    from public_source import write_record


WORKFLOW_ID = "human-proteomics-differential"
TITLE = "定量蛋白组差异丰度分析"
DEFAULT_REQUEST = "演示配对蛋白组差异丰度分析"
INPUT_NAME, GROUP_NAME = "protein.tsv", "protein-groups.tsv"
OUTPUTS = ("report.html", "plot.png", "protein-differential.csv", "proteomics-differential.zip", "run.json")
MIN_REPLICATES, ALPHA = intensity_statistics.MIN_REPLICATES, intensity_statistics.ALPHA
# Require at least half of the biological samples in each group to be
# observed. With the minimum three replicates this is equivalent to the
# existing rule, while preventing sparse proteins from entering larger studies.
MIN_DETECTION_FRACTION = 0.5
SUMMARY_FIELDS = ("samples", "proteins", "tested", "insufficient_observations", "zero_variance", "up", "down")
MODERATED_ALPHA = .025
METHODS = {"welch": "Welch 双侧 t 检验", "paired": "配对双侧 t 检验",
           "limma_independent": "limma 独立样本模型", "limma_paired": "limma 配对固定效应模型"}
LIMITATIONS = ("请提供已质控、尺度一致且适合样本间比较的蛋白强度。缺失值保留，分析基于观测强度。"
               "丰度相关缺失可能造成偏倚。当前模型只支持两组独立或一对一配对设计。")
SOURCES = {
    "Welch t-test": "https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_ind.html",
    "Paired t-test": "https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_rel.html",
    "Proteomics missing values benchmark": "https://doi.org/10.1038/s41598-017-03650-8",
    "Interval null hypothesis · McCarthy & Smyth": "https://doi.org/10.1093/bioinformatics/btp053",
    "Benjamini–Hochberg correction": "https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.false_discovery_control.html",
    "Holm · family-wise error control": "https://www.jstor.org/stable/4615733",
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
FIELDS = ("protein_id", *intensity_statistics.FIELDS, "detection_pattern", "comparison_fraction",
          "reference_fraction", "exclusion_reason", "min_abs_log2fc", "ci95_abs_lower_bound", "review_rank",
          "exploratory_rank", "p_holm", "holm_direction")
EXCLUSIONS = {"neither": "两组均未检出", "comparison_only": "仅比较组检出", "reference_only": "仅参考组检出",
              "too_few_per_group": "至少一组观测不足", "too_few_pairs": "两侧观测数足够，完整配对不足",
              "low_detection_fraction": "有效观测或完整配对比例低于 50%", "zero_variance": "标准误为零"}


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


def _margin(value):
    if type(value) not in (int, float) or not 0 <= value <= 10:
        raise ExpressionError("最小绝对 log₂ 倍数变化须为 0 至 10 的数值。")
    return float(value)


def _configure(contrast, demo, margin, limma_treat, primary):
    contrast["min_abs_log2fc"] = _margin(margin)
    protein_treat.validate(limma_treat, contrast, demo, primary=primary)
    if limma_treat:
        contrast["limma_treat"] = True
    if primary:
        contrast["moderated_primary"] = True
        contrast["model"] = "limma_paired" if contrast["pairs"] else "limma_independent"


def prepare_plan(request, *, matrix=None, groups=None, scale=None, comparison=None, reference=None,
                 min_abs_log2fc=0.0, limma_treat=False, moderated_primary=False):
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
    _configure(contrast, demo, min_abs_log2fc, limma_treat, moderated_primary)
    engine = "limma" if moderated_primary else "SciPy + limma TREAT" if limma_treat else "SciPy"
    eligibility = ("仅检验完整观测且方差可估的蛋白，至少 100 个。须有 R、limma 与 statmod。"
                   "采用稳健经验贝叶斯方差估计和丰度趋势，零门槛用 eBayes，正门槛用 TREAT。"
                   "每个蛋白只检验一次，Holm 严格门槛 2.5%。独立样本假设组间残差方差相近。"
                   if moderated_primary else f"每组至少保留 {MIN_DETECTION_FRACTION:.0%} 的观测。")
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": engine, "request": request,
            "input_mode": "demo" if demo else "abundance-tsv", "outputs": list(OUTPUTS), "scale": scale, "contrast": contrast,
            "input_summary": f"{'内置教学数据' if demo else '蛋白丰度与分组 TSV'} · {len(samples)} 个样本",
            "method": (f"{comparison} 相对 {reference}。{proteomics.SCALE[scale]}。"
                       f"{METHODS[contrast['model']]}，逐蛋白报告有效观测数、log₂ 倍数变化与 95% 置信区间，"
                       f"检验绝对 log₂ 倍数变化是否超过 {min_abs_log2fc:g}。{eligibility}"
                       "仅在实际检验的蛋白中做 BH 校正。"
                       "通过筛查的候选按 95% 区间距零的距离排序。另对本次比较的全部检验一起做 Holm 严格复核。" +
                       (" 同时在至少 100 个无缺失的受检蛋白上分别复核 Welch 和 limma TREAT，独立校正，不合并结果。"
                        if limma_treat else "")),
            "limitations": LIMITATIONS, "compute": "计算主机 CPU"}


def _diagnose(row, contrast):
    a, b = row["n_comparison_observed"], row["n_reference_observed"]
    pattern = ("both" if a and b else "comparison_only" if a else "reference_only" if b else "neither")
    reason = ""
    if row["status"] == "zero_variance":
        reason = "zero_variance"
    elif row["status"] == "insufficient_observations":
        complete = row["n_complete_pairs"]
        reason = (pattern if pattern != "both" else
                  "too_few_per_group" if min(a, b) < MIN_REPLICATES else
                  "too_few_pairs" if complete is not None and complete < MIN_REPLICATES else
                  "low_detection_fraction")
    row.update(detection_pattern=pattern, comparison_fraction=a / contrast["n_comparison"],
               reference_fraction=b / contrast["n_reference"], exclusion_reason=reason,
               min_abs_log2fc=contrast["min_abs_log2fc"])


def rank_candidates(tested):
    """Order only BH hits. This changes neither the tested family nor its p values."""
    for row in tested:
        row["ci95_abs_lower_bound"] = max(0., row["ci95_lower"], -row["ci95_upper"])
    ordered = sorted(tested, key=lambda r: (-r["ci95_abs_lower_bound"], r["p_value"], r["protein_id"]))
    for rank, row in enumerate(ordered, 1):
        row["exploratory_rank"] = rank
    selected = [r for r in ordered if r["direction"] in ("up", "down")]
    for rank, row in enumerate(selected, 1):
        row["review_rank"] = rank
    return selected


def _strict_review(directory, tested, model, eligible=(), sensitivity=(), *, alpha=ALPHA):
    """Calibrate all requested tests in one family before any filtering by BH or rank."""
    primary, secondary = protein_multiplicity.holm([r["p_value"] for r in tested], sensitivity)
    hits = []
    for row, adjusted in zip(tested, primary, strict=True):
        row["p_holm"] = float(adjusted)
        row["holm_direction"] = row["direction"] if adjusted <= alpha else "none"
        if adjusted <= alpha:
            hits.append((model, row["protein_id"], row["log2_fold_change"], row["p_value"], adjusted))
    n_primary = len(hits)
    for row, raw, adjusted in zip(eligible, sensitivity, secondary, strict=True):
        if adjusted <= alpha:
            hits.append(("limma_treat", row["protein_id"], row["log2_fold_change"], raw, adjusted))
    hits.sort(key=lambda r: (r[0], r[4], r[3], r[1]))
    proteomics._csv(directory / "protein-holm.csv",
                    ("method", "protein_id", "log2_fold_change", "p_value", "p_holm"), hits)
    return {"alpha": alpha, "tests": len(primary) + len(secondary), "primary_hits": n_primary,
            "treat_hits": len(hits) - n_primary, "scope": "all primary and requested TREAT tests in this contrast"}, secondary


def _coverage_figure(directory, rows, contrast):
    import numpy as np
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator
    from matplotlib.colors import LogNorm

    figure = Figure(figsize=(8.2, 3.65), layout="constrained")
    FigureCanvasAgg(figure)
    axis, bars = figure.subplots(1, 2, width_ratios=(1, 1.18))
    counts = np.zeros((contrast["n_comparison"] + 1, contrast["n_reference"] + 1), dtype=int)
    for row in rows:
        counts[row["n_comparison_observed"], row["n_reference_observed"]] += 1
    heat = axis.imshow(np.ma.masked_equal(counts, 0), cmap="viridis", origin="lower", aspect="auto",
                       interpolation="nearest", norm=LogNorm(vmin=1, vmax=max(2, counts.max())))
    axis.set(title="Observed samples", xlabel="Reference group", ylabel="Comparison group")
    for scale in (axis.xaxis, axis.yaxis):
        scale.set_major_locator(MaxNLocator(nbins=6, integer=True))
    if max(counts.shape) <= 8:
        for i, j in zip(*np.nonzero(counts)):
            axis.text(j, i, f"{counts[i,j]:,}", ha="center", va="center", fontsize=8,
                      color="white" if heat.norm(counts[i,j]) < .53 else "#162434")
    else:
        figure.colorbar(heat, ax=axis, label="Proteins", shrink=.8)
    reasons = Counter(row["exclusion_reason"] for row in rows)
    values = [reasons[key] for key in ("", *EXCLUSIONS)]
    bars.barh(range(len(values)), values, color=[BLUE, "#8796a8", ORANGE, "#007761", "#8796a8", "#8796a8", "#bb6d2a", "#8796a8"], height=.65)
    bars.set_yticks(range(len(values)), ["Tested", "Neither group", "Comparison only", "Reference only",
                                         "Too few samples", "Too few pairs",
                                         "Incomplete" if contrast.get("moderated_primary") else "Low detection", "Zero SE"])
    bars.invert_yaxis()
    bars.set(title="Testing eligibility", xlabel="Proteins", xlim=(0, max(values) * 1.25))
    bars.xaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
    for i, n in enumerate(values):
        bars.text(n + .02 * max(values), i, f"{n:,}", va="center", fontsize=8)
    save_figure(figure, directory / "coverage.png", directory / "coverage.svg")


def _report(directory, record):
    summary, contrast = record["summary"], record["contrast"]
    chart = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    coverage = base64.b64encode((directory / "coverage.png").read_bytes()).decode("ascii")
    exclusions = EXCLUSIONS.copy()
    primary = contrast.get("moderated_primary")
    if primary:
        exclusions["low_detection_fraction"] = "未达到完整观测要求"
    reasons = "，".join(f"{label} {record['exclusions'][key]} 个" for key, label in exclusions.items()
                       if record["exclusions"][key]) or "所有蛋白均可检验"
    warning = ("<p>至少一组仅 3 个样本。小样本下的方差估计可能不稳定。先核对技术重复、样本批次和强度分布，"
               "结合效应区间和独立样本复核候选。技术重复不能代替独立生物学样本。</p>"
               if min(contrast["n_comparison"], contrast["n_reference"]) == MIN_REPLICATES else "")
    margin = contrast["min_abs_log2fc"]
    sensitivity = ""
    check = record.get("limma_treat")
    strict = record["holm"]
    extra = (f'，严格命中 {strict["primary_hits"]} 个' if contrast.get("moderated_primary")
             else f'，TREAT 通过 {strict["treat_hits"]} 个' if check else "")
    scope = ("主分析和 TREAT 的原始 P 值合在一起校正。完整观测子集中的 Welch 检验不重复计数。"
             if check else "只纳入本次主分析中实际检验的蛋白。")
    if check:
        image = base64.b64encode((directory / "protein-treat.png").read_bytes()).decode("ascii")
        sensitivity = (f'<h2>完整观测蛋白的敏感性分析</h2><p>仅保留全部样本都有观测的 {check["tested"]} 个受检蛋白。'
                       f'在相同的 |log₂ FC| &gt; {margin:g} 门槛下，按各自 BH 校正，两种检验均通过 {check["both"]} 个，'
                       f'仅 Welch 通过 {check["welch_only"]} 个，仅 TREAT 通过 {check["treat_only"]} 个。</p>'
                       f'<img alt="Complete-case Welch and limma TREAT" src="data:image/png;base64,{image}">'
                       '<p>彩色点通过该子集的 BH 筛查，深色外圈表示同时通过全任务 Holm 复核。'
                       'limma TREAT 使用随平均丰度变化的方差趋势和稳健经验贝叶斯估计。两组采用共同的残差方差模型。'
                       '两种检验各自在此子集中重新做 BH 校正，结果可能与主表不同。仅供复核，不合并显著名单。'
                       '若缺失与丰度相关，完整观测子集仍可能有选择偏倚。详见压缩包内的 protein-treat.csv。</p>')
    links = "".join(f'<li><a href="{url}">{label}</a></li>' for label, url in record["citations"].items())
    observation = ("配对设计中，组均值、变化量和检验均使用该蛋白两侧都有观测的配对。"
                   if contrast["pairs"] else "独立设计按蛋白使用每组的有效观测。")
    inference = "以预先指定的幅度为边界，按双侧 t 置信区间反演计算 p 值。"
    required = "独立设计每组至少有 3 个且不少于半数的有效观测。配对设计至少有 3 个且不少于半数的完整配对。"
    if primary:
        inference = (f'主检验采用 limma {record["moderation"]["test"]}。稳健经验贝叶斯估计按平均丰度调整方差，'
                     '逐蛋白区间采用调整后的标准误及自由度。每个蛋白只检验一次。')
        required = ("仅检验各样本均有观测的蛋白，未填补缺失值。完整观测筛选可能偏向丰度较高的蛋白。"
                    "配对设计控制配对编号。独立设计假设两组残差方差相近。请在分析前选定方法，避免事后挑选结果。")
    duplicate = "同一蛋白可以出现两次，不能把两列命中数相加作为蛋白总数。" if check else ""
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:860px;padding:0 16px;color:#192e3a}}
img{{width:100%;height:auto}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><p>{escape(contrast["comparison"])}（{contrast["n_comparison"]} 个样本）相对
{escape(contrast["reference"])}（{contrast["n_reference"]} 个样本）。{METHODS[contrast["model"]]}。</p>
<p>{summary["proteins"]} 个蛋白中检验了 {summary["tested"]} 个（{summary["tested"]/summary["proteins"]:.1%}）。
检验的零假设为 |log₂ FC| ≤ {margin:g}。{inference}
BH 校正 P ≤ {ALPHA:g}，丰度较高 {summary["up"]} 个，丰度较低 {summary["down"]} 个。
观测数不足 {summary["insufficient_observations"]} 个，检验标准误为零 {summary["zero_variance"]} 个。</p>
{warning}<img alt="横轴为 log₂ 倍数变化、纵轴为负 log₁₀ 校正 p 值的火山图" src="data:image/png;base64,{chart}">
<p>protein-review.csv 和 review_rank 仅列通过 BH 筛查的候选。按 95% 置信区间距零的距离从大到小排列，跨零时记为 0。
右图最多展示前 8 个。完整清单见 protein-review.csv。排序不改变检验或校正结果，
区间未对多重比较和筛选做调整，不能把前几名的假阳性比例视为已知。</p>
<p>全表的 exploratory_rank 按同一规则为所有可检验蛋白排序，供设计独立复核时参考。
{record["review"]["intervals_crossing_zero"]} 个受检蛋白的区间包含零。探索排名不改变显著性或方向判定。</p>
<h2>Holm 严格复核</h2>
<p>共校正 {strict["tests"]} 项检验。主分析通过 {strict["primary_hits"]} 个{extra}。{scope}
Holm 校正 P ≤ {strict["alpha"]:g}。在模型和 P 值有效的前提下，本次比较出现至少一次假阳性的名义上限为 {strict["alpha"]:.1%}。
这一标准可能增加漏检，无法消除批次偏差或缺失偏倚。不同任务不合并校正。</p>
<p>压缩包中 protein-holm.csv 按方法列出通过的检验。{duplicate}
全表中的 p_holm 为严格校正值。原 BH 筛查和排名保留。</p>
{sensitivity}<h2>检出覆盖和排除原因</h2><p>{reasons}。仅一组检出时不推断变化方向。图中左侧按两组检出样本数统计蛋白，右侧按互斥原因统计。</p>
<img alt="两组检出样本数和蛋白检验资格" src="data:image/png;base64,{coverage}">
<p>{proteomics.SCALE[record["scale"]]}。{observation}
{required}CSV 保留所有蛋白及检验状态。
95% 置信区间为逐蛋白的区间。图上将极小的校正 p 值截到 10⁻³⁰⁰。</p>
<p>{LIMITATIONS}</p><h2>方法参考</h2><ul>{links}</ul></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, scale, contrast, parent=None):
    progress(10, "正在读取蛋白丰度及样本设计。")
    if mode == "demo":
        raw, groups = DEMO, DEMO_GROUPS
    else:
        with (directory / INPUT_NAME).open("rb") as stream:
            raw = stream.read(proteomics.MAX_TABLE_BYTES + 1)
        with (directory / GROUP_NAME).open("rb") as stream:
            groups = stream.read(proteomics.MAX_GROUP_BYTES + 1)
    samples, proteins, values = proteomics._read(raw, scale)
    margin = _margin(contrast.get("min_abs_log2fc", 0.0))
    limma_treat = contrast.get("limma_treat", False)
    primary = contrast.get("moderated_primary", False)
    contrast, (a, b), metadata = _design(samples, groups, contrast["comparison"], contrast["reference"])
    _configure(contrast, mode == "demo", margin, limma_treat, primary)
    paired = bool(contrast["pairs"])
    detection = 1.0 if primary else MIN_DETECTION_FRACTION
    progress(30, "正在按蛋白比较两组的观测丰度。")
    rows = [{"protein_id": protein, **intensity_statistics.compare_log2(
                cmp, ref, paired=paired, min_abs_log2fc=margin,
                min_detection_fraction=detection, estimate_only=primary)}
            for protein, cmp, ref in zip(proteins, values[:, a], values[:, b])]
    for row in rows:
        _diagnose(row, contrast)
    reasons = Counter(row["exclusion_reason"] for row in rows)
    if primary:
        progress(50, "正在拟合完整观测蛋白的 limma 主模型。")
        versions = protein_treat.primary_fit(rows, values, a, b, margin, paired)
    tested = intensity_statistics.adjust_p_values(rows)
    candidates = rank_candidates(tested)
    statuses = Counter(row["status"] for row in rows)
    directions = Counter(row["direction"] for row in tested)
    summary = {"samples": len(samples), "proteins": len(proteins), **{key: statuses[key] for key in SUMMARY_FIELDS[2:5]},
               "up": directions["up"], "down": directions["down"]}
    if limma_treat:
        progress(60, "正在用 limma TREAT 复核完整观测的蛋白。")
        eligible, raw_treat, q_treat, versions = protein_treat.complete_fit(rows, values, a, b, margin)
    else:
        eligible, raw_treat = (), ()
    strict, adjusted = _strict_review(directory, tested, contrast["model"], eligible, raw_treat,
                                       alpha=MODERATED_ALPHA if primary else ALPHA)
    progress(75, "正在绘制火山图并写入差异丰度结果。")
    for filename, data in ((OUTPUTS[2], rows), ("protein-review.csv", candidates)):
        proteomics._csv(directory / filename, FIELDS, ([row.get(key) for key in FIELDS] for row in data))
    proteomics._csv(directory / "sample-design.csv", ("sample_id", "group", "pair_id"),
                    ((sample, item["group"], item.get("pair_id")) for sample, item in zip(samples, metadata)))
    title = f"Protein abundance · |log₂ FC| > {margin:g}" if margin else "Protein differential abundance"
    if primary:
        title = f"limma TREAT · |log₂ FC| > {margin:g}" if margin else "limma · moderated t"
    intensity_statistics.save_volcano(tested, directory / "plot.png", directory / "figure.svg",
                                     title=title, empty_message="No proteins met the testing criteria",
                                     review_ids=[row["protein_id"] for row in candidates[:8]])
    _coverage_figure(directory, rows, contrast)
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(), "scale": scale,
              "contrast": contrast, "summary": summary, "min_replicates": MIN_REPLICATES, "holm": strict,
              "exclusions": {key: reasons[key] for key in EXCLUSIONS},
              "review": {"count": len(candidates), "ranking": "ci95_distance_from_zero",
                         "exploratory_rank_scope": "all_tested",
                         "intervals_crossing_zero": sum(r["ci95_abs_lower_bound"] == 0 for r in tested),
                         "ties": "raw p, then protein ID", "selection_adjusted": False},
              "test": "Two-sided t interval inversion for |log2 FC| above the prespecified margin, no variance moderation",
              "min_detection_fraction": detection,
              "fdr_threshold": ALPHA, "zero_is_missing": scale == "linear", "imputation": False,
              "source_sha256": {"protein": sha256(raw).hexdigest(), "groups": sha256(groups).hexdigest()},
              "source_job_id": parent, "versions": {name: version(name) for name in ("numpy", "scipy", "matplotlib")},
              "citations": SOURCES}
    if primary:
        method = "TREAT" if margin else "eBayes"
        record["moderation"] = {"test": method, "trend": True, "robust": True, "complete_cases": True,
                                "design": "~pair + group" if paired else "~group"}
        record["test"] = f"limma {method}, complete proteins, robust trend, single prespecified primary model"
        record["versions"].update(versions)
        record["citations"] = {**SOURCES, "limma · Bioconductor": "https://bioconductor.org/packages/limma/",
                               "Kammers et al. · proteomics": "https://pmc.ncbi.nlm.nih.gov/articles/PMC4373093/"}
    if limma_treat:
        record["limma_treat"] = protein_treat.export(directory, eligible, raw_treat, q_treat, versions, adjusted, margin)
        record["citations"] = {**SOURCES, "limma · Bioconductor": "https://bioconductor.org/packages/limma/"}
    write_record(directory, record)
    _report(directory, record)
    with ZipFile(directory / OUTPUTS[3], "w", compression=ZIP_DEFLATED) as archive:
        for name in (*OUTPUTS[:3], "run.json", "figure.svg", "sample-design.csv", "coverage.png", "coverage.svg",
                     "protein-review.csv", "protein-holm.csv"):
            archive.write(directory / name, name)
        if limma_treat:
            for name in protein_treat.FILES:
                archive.write(directory / name, name)
    return list(OUTPUTS)
