"""Explore two-group peak-area differences in untargeted metabolomics."""

import base64
from collections import Counter
from hashlib import sha256
from html import escape
from importlib.metadata import version
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from . import differential, intensity_statistics, metabolomics
    from .metabolomics import MetabolomicsError
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    import differential
    import intensity_statistics
    import metabolomics
    from metabolomics import MetabolomicsError
    from public_source import write_record


WORKFLOW_ID = "metabolomics-peak-differential"
TITLE = "非靶向代谢组两组差异分析"
DEFAULT_REQUEST = "演示两组代谢组峰面积差异分析"
INPUT_NAME, GROUPS_NAME = "peaks.tsv", "groups.tsv"
RESULTS_CSV, OUTPUT_ZIP = "metabolomics-differential.csv", "metabolomics-differential.zip"
OUTPUTS = ("report.html", "volcano.png", "heatmap.png", RESULTS_CSV, OUTPUT_ZIP, "run.json")
MIN_REPLICATES, ALPHA = intensity_statistics.MIN_REPLICATES, intensity_statistics.ALPHA
MAX_GROUP_BYTES, MAX_HEATMAP_FEATURES = differential.MAX_GROUP_BYTES, 30
STATUSES = ("tested", "insufficient_observations", "zero_variance")
SUMMARY_FIELDS = ("samples", "features", *STATUSES, "up", "down", "heatmap_features")
FIELDS = ("feature_id", *(field for field in intensity_statistics.FIELDS if field != "n_complete_pairs"))
METHOD = "正峰面积取 log₂，逐特征做双侧 Welch t 检验。仅在实际检验的特征中做 BH 多重校正。"
LIMITATIONS = ("请提供已质控、适合样本间直接比较的线性峰面积，并使用两组独立生物学样本。"
               "模型仅包含分组。零、空白和 NA 按缺失处理。")
SOURCES = {
    "LC/MS untargeted metabolomics univariate analysis": "https://doi.org/10.3390/metabo2040775",
    "Metabolomics visualization": "https://pmc.ncbi.nlm.nih.gov/articles/PMC11610048/",
    "Welch t-test": "https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_ind.html",
    "Benjamini–Hochberg correction": "https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.false_discovery_control.html",
}
DEMO = b"""feature_id\tC1\tQC1\tT3\tT1\tBlank1\tC3\tC2\tT2\tT4\tC4
F_UP\t100\t5400\t845\t810\t0\t94\t105\t820\t790\t98
F_DOWN\t800\t16\t108\t97\t0\t790\t835\t100\t102\t810
F_SHARED\t100\t106\t120\t105\t0\t120\t110\t110\t90\t95
F_PARTIAL\t80\t94\t0\t360\t0\t82\t90\t370\t385\t92
F_FEW\t70\t99\t0\t150\t0\t72\t68\tNA\t170\t76
F_CONSTANT\t30\t36\t40\t40\t0\t30\t30\t40\t40\t30
"""
DEMO_GROUPS = b"""sample_id\tgroup
C1\tcontrol
C2\tcontrol
C3\tcontrol
C4\tcontrol
T1\ttreatment
T2\ttreatment
T3\ttreatment
T4\ttreatment
"""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "SciPy", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "peak-tsv"], "description": "比较两组独立样本的峰面积，输出差异特征、火山图和热图。"}]


def require_analysis_dependencies():
    try:
        import matplotlib
        import numpy
        from scipy.stats import false_discovery_control, t
    except (ImportError, OSError) as error:
        raise MetabolomicsError('计算主机缺少代谢组差异分析依赖。请安装 ".[expression,study]"。') from error


def _design(samples, groups, comparison, reference, *, injections=None):
    mapping, covariates = differential.read_sample_groups(groups, comparison, reference, sample_pattern=metabolomics.CODE)
    if covariates:
        raise MetabolomicsError("两组独立比较使用 sample_id 和 group，不接收 pair_id 或 batch。")
    if mapping.keys() - set(samples):
        raise MetabolomicsError("分组表出现峰面积表中没有的样本编号。")
    if injections is not None:
        study = {sample for sample, kind, *_ in metabolomics._metadata(injections, samples) if kind == "study"}
        if mapping.keys() - study:
            raise MetabolomicsError("引用质控任务时只可给 study 样本分组。请移除混合 QC 和空白样本。")
    indices = [[i for i, sample in enumerate(samples) if mapping.get(sample, {}).get("group") == label]
               for label in (comparison, reference)]
    n_comparison, n_reference = map(len, indices)
    if min(n_comparison, n_reference) < MIN_REPLICATES:
        raise MetabolomicsError("比较组和参考组各须至少有 3 个独立生物学样本。")
    contrast = {"comparison": comparison, "reference": reference, "n_comparison": n_comparison,
                "n_reference": n_reference, "excluded_columns": len(samples) - n_comparison - n_reference}
    return contrast, indices


def prepare_plan(request, *, table=None, groups=None, comparison=None, reference=None, injections=None):
    demo = table is None
    if demo:
        if any(value is not None for value in (groups, comparison, reference, injections)):
            raise MetabolomicsError("请同时提供峰面积表、样本分组和比较方向。")
        table, groups, comparison, reference = DEMO, DEMO_GROUPS, "treatment", "control"
    samples = metabolomics._header(metabolomics._tsv(table, metabolomics.MAX_TABLE_BYTES))
    contrast, _ = _design(samples, groups, comparison, reference, injections=injections)
    source = "教学峰面积表" if demo else "峰面积与样本分组 TSV"
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "SciPy", "request": request,
            "input_mode": "demo" if demo else "peak-tsv", "outputs": list(OUTPUTS), "contrast": contrast,
            "input_summary": (f"{source} · 比较组 {contrast['n_comparison']} 个样本 · 参考组 {contrast['n_reference']} 个样本"
                              f" · 未分组列 {contrast['excluded_columns']}"),
            "method": f"比较 {comparison} 相对 {reference}。{METHOD}", "limitations": LIMITATIONS,
            "compute": "计算主机 CPU"}


def _heatmap(directory, tested, matrix, features, order, samples, contrast):
    import numpy as np
    from matplotlib import colormaps
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.colors import ListedColormap
    from matplotlib.figure import Figure
    from matplotlib.patches import Patch

    ranked = sorted(tested, key=lambda row: (row["fdr_bh"], -abs(row["log2_fold_change"]), row["feature_id"]))
    labels = [row["feature_id"] for row in ranked[:MAX_HEATMAP_FEATURES]]
    by_id = {feature: i for i, feature in enumerate(features)}
    data = matrix[np.ix_([by_id[label] for label in labels], order)]
    if labels:
        data = (data - np.nanmean(data, axis=1, keepdims=True)) / np.nanstd(data, axis=1, ddof=1, keepdims=True)
    names = [samples[i] for i in order]
    metabolomics._write(directory / "heatmap.csv", ("feature_id", *names),
                        ((label, *(float(value) if np.isfinite(value) else None for value in row))
                         for label, row in zip(labels, data)))

    width = min(17, max(7.8, 4 + .2 * len(names)))
    height = max(4.2, 2.5 + .2 * len(labels))
    figure = Figure(figsize=(width, height), layout="constrained")
    FigureCanvasAgg(figure)
    figure.suptitle("Peak areas of top tested features", fontweight="bold")
    if labels:
        layout = figure.add_gridspec(2, 2, height_ratios=(.26, max(3, len(labels) / 5)), width_ratios=(24, 1))
        track, axis, key = (figure.add_subplot(layout[position]) for position in ((0, 0), (1, 0), (1, 1)))
        colors = ("#6190ad", "#d88f6b")
        roles = [0] * contrast["n_reference"] + [1] * contrast["n_comparison"]
        track.imshow([roles], aspect="auto", interpolation="nearest", cmap=ListedColormap(colors), vmin=0, vmax=1)
        track.set_axis_off()
        track.legend(handles=[Patch(facecolor=colors[0], label=contrast["reference"]),
                              Patch(facecolor=colors[1], label=contrast["comparison"]),
                              Patch(facecolor="#d8dade", label="Missing")],
                     loc="lower center", bbox_to_anchor=(.5, 1.), ncols=3, frameon=False, fontsize=8)
        palette = colormaps["RdBu_r"].with_extremes(bad="#d8dade")
        heat = axis.imshow(data, aspect="auto", interpolation="nearest", cmap=palette, vmin=-3, vmax=3)
        axis.set_yticks(range(len(labels)), [label if len(label) <= 30 else label[:23] + "…" + label[-6:]
                                           for label in labels], fontsize=8)
        if len(names) <= 32:
            axis.set_xticks(range(len(names)), [name if len(name) <= 22 else name[:17] + "…" for name in names],
                            rotation=90, fontsize=7)
        else:
            axis.set_xticks([])
        axis.set_xlabel("Samples ordered by group")
        axis.tick_params(length=0)
        figure.colorbar(heat, cax=key, label="Feature z-score", extend="both")
    else:
        axis = figure.subplots()
        axis.text(.5, .5, "No features met the testing criteria", ha="center", va="center", transform=axis.transAxes)
        axis.set_axis_off()
    save_figure(figure, directory / "heatmap.png", directory / "heatmap.svg")
    return len(labels)


def _report(directory, record):
    summary, contrast = record["summary"], record["contrast"]
    volcano, heatmap = (base64.b64encode((directory / name).read_bytes()).decode("ascii")
                        for name in ("volcano.png", "heatmap.png"))
    links = "".join(f'<li><a href="{url}">{label}</a></li>' for label, url in SOURCES.items())
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:960px;padding:0 16px;color:#192e3a}}
img{{display:block;max-width:100%;height:auto;margin:0 auto}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1>
<p>{escape(contrast["comparison"])}（{contrast["n_comparison"]} 个样本）相对
{escape(contrast["reference"])}（{contrast["n_reference"]} 个样本）。
分组表之外的 {contrast["excluded_columns"]} 个样本列排除。</p>
<p>共 {summary["features"]} 个特征，检验 {summary["tested"]} 个。
在 BH 校正后 FDR ≤ {ALPHA:.0%} 时，峰面积较高 {summary["up"]} 个、较低 {summary["down"]} 个。
观测不足 {summary["insufficient_observations"]} 个，检验标准误为零 {summary["zero_variance"]} 个。</p>
<img alt="比较组相对参考组的差异特征火山图" src="data:image/png;base64,{volcano}">
<img alt="按样本分组显示的代谢组特征热图" src="data:image/png;base64,{heatmap}">
<p>{METHOD}每个特征在两组中各需要至少 {MIN_REPLICATES} 个有效观测。
log₂ 倍数变化为比较组与参考组的平均 log₂ 峰面积差。结果表保留各特征的检验状态和观测数。</p>
<p>热图展示 {summary["heatmap_features"]} 个受检特征。按校正 p 值和变化幅度排序，
逐特征将观测值转换为 z 分数。灰格标记缺失，供探索样本模式。{LIMITATIONS}</p>
<h2>方法参考</h2><ul>{links}</ul></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, contrast, parent=None):
    import numpy as np

    progress(10, "正在读取代谢组峰面积和样本分组。")
    if mode == "demo":
        raw, groups = DEMO, DEMO_GROUPS
    else:
        with (directory / INPUT_NAME).open("rb") as stream:
            raw = stream.read(metabolomics.MAX_TABLE_BYTES + 1)
        with (directory / GROUPS_NAME).open("rb") as stream:
            groups = stream.read(MAX_GROUP_BYTES + 1)
    samples, features, areas = metabolomics._read(raw)
    contrast, (a, b) = _design(samples, groups, contrast["comparison"], contrast["reference"])
    values = np.log2(areas)
    progress(30, "正在计算两组差异与校正 p 值。")
    rows = [{"feature_id": feature, **intensity_statistics.compare_log2(comparison, reference)}
            for feature, comparison, reference in zip(features, values[:, a], values[:, b])]
    tested = intensity_statistics.adjust_p_values(rows)
    counts = Counter(row["status"] for row in rows)
    directions = Counter(row["direction"] for row in tested)
    progress(70, "正在绘制火山图和热图。")
    intensity_statistics.save_volcano(tested, directory / "volcano.png", directory / "volcano.svg",
                                     title="Untargeted metabolomics differential features",
                                     empty_message="No features met the testing criteria")
    n_heatmap = _heatmap(directory, tested, values, features, b + a, samples, contrast)
    metabolomics._write(directory / RESULTS_CSV, FIELDS, ([row[field] for field in FIELDS] for row in rows))
    metabolomics._write(directory / "sample-design.csv", ("sample_id", "group"),
                        ((samples[i], contrast[role]) for role, indices in (("reference", b), ("comparison", a)) for i in indices))
    summary = {"samples": len(a) + len(b), "features": len(features), **{key: counts[key] for key in STATUSES},
               "up": directions["up"], "down": directions["down"], "heatmap_features": n_heatmap}
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
              "contrast": contrast, "summary": summary, "method": "welch_on_log2_peak_areas", "fdr_threshold": ALPHA,
              "min_replicates": MIN_REPLICATES, "imputation": False, "zero_is_missing": True, "source_job_id": parent,
              "source_sha256": {"peaks": sha256(raw).hexdigest(), "groups": sha256(groups).hexdigest()},
              "versions": {name: version(name) for name in ("numpy", "scipy", "matplotlib")}, "citations": SOURCES}
    write_record(directory, record)
    _report(directory, record)
    with ZipFile(directory / OUTPUT_ZIP, "w", compression=ZIP_DEFLATED) as archive:
        for name in (*OUTPUTS[:4], "run.json", "volcano.svg", "heatmap.svg", "heatmap.csv", "sample-design.csv"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
