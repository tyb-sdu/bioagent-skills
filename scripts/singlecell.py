"""Sample-level QC and exploratory UMAP for human single-cell RNA counts."""

import base64
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import PackageNotFoundError, version
from importlib.util import find_spec
import math
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from .public_source import write_record
    from .singlecell_input import COLUMN, MAX_GENES, MAX_UPLOAD_BYTES, SingleCellError, read_h5ad
else:
    from figure_export import REPORT_STYLE, save_figure
    from public_source import write_record
    from singlecell_input import COLUMN, MAX_GENES, MAX_UPLOAD_BYTES, SingleCellError, read_h5ad


WORKFLOW_ID = "human-singlecell-qc"
TITLE = "人类单细胞 RNA 表达质控"
DEFAULT_REQUEST = "演示人类单细胞 RNA 表达质控与 UMAP"
INPUT_NAME = "input.h5ad"
OUTPUTS = ("report.html", "plot.png", "cell-qc.csv", "sample-qc.csv", "run.json", "singlecell.zip")
DEFAULTS = {"counts_source": "layers/counts", "sample_column": "sample_id", "gene_symbols": "",
            "min_genes": 0, "max_mt_percent": None}
DEMO = {**DEFAULTS, "counts_source": "synthetic", "min_genes": 8, "max_mt_percent": 35}
SEED = 42
MIN_CELLS_UMAP = 12
MAX_FEATURES_UMAP = 1_000
SAMPLE_FIELDS = ("sample_id", "cells", "retained", "excluded", "median_total_counts",
                 "median_detected_genes", "median_mt_percent")
SOURCES = {
    "单细胞分析最佳实践": "https://doi.org/10.1038/s41576-023-00586-w",
    "AnnData 文件规范": "https://anndata.scverse.org/en/stable/fileformat-prose.html",
    "UMAP 方法": "https://doi.org/10.21105/joss.00861",
}


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "BioAgent",
             "input_modes": ["demo", "h5ad"], "outputs": list(OUTPUTS),
             "description": "读取人类单细胞 RNA 原始计数，按样本报告质控，并用保留的细胞绘制 UMAP。"}]


def require_analysis_dependencies():
    try:
        import h5py
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from sklearn.decomposition import PCA
        if find_spec("umap") is None:
            raise ImportError("umap-learn")
    except (ImportError, OSError) as error:
        raise SingleCellError('计算主机缺少单细胞分析依赖，请安装 ".[singlecell]"。') from error


def prepare_settings(upload, options, *, limit=MAX_UPLOAD_BYTES):
    if upload is None:
        if options is not None:
            raise SingleCellError("请同时提供 H5AD 文件及其质控设置。")
        settings = DEMO.copy()
    else:
        if not isinstance(upload, bytes) or not 0 < len(upload) <= limit:
            raise SingleCellError(f"H5AD 文件必须非空且不超过 {limit // (1024 * 1024)} MiB。")
        if not isinstance(options, dict) or options.keys() != DEFAULTS.keys():
            raise SingleCellError("请确认计数位置、样本列和过滤设置。")
        settings = options.copy()
        sample, symbols = settings["sample_column"], settings["gene_symbols"]
        if (settings["counts_source"] not in ("layers/counts", "X")
                or not isinstance(sample, str) or not COLUMN.fullmatch(sample)
                or not isinstance(symbols, str) or symbols and not COLUMN.fullmatch(symbols)):
            raise SingleCellError("请选择 layers/counts 或 X，并填写有效的样本列和可选的基因符号列。")
        minimum, maximum = settings["min_genes"], settings["max_mt_percent"]
        if type(minimum) is not int or not 0 <= minimum <= MAX_GENES:
            raise SingleCellError("最低检测基因数须为 0 至 40,000 的整数。")
        if maximum is not None and (type(maximum) not in (int, float) or not 0 <= maximum <= 100):
            raise SingleCellError("线粒体计数比例上限须为 0 至 100，或留空。")
    return settings


def prepare_plan(request, *, upload=None, options=None):
    settings = prepare_settings(upload, options)
    mt = settings["max_mt_percent"]
    threshold = f"检测基因数 ≥ {settings['min_genes']}" + (f"，线粒体计数比例 ≤ {mt:g}%" if mt is not None else "")
    source = "内置合成数据" if upload is None else f"H5AD · {settings['counts_source']} · 样本列 {settings['sample_column']}"
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "BioAgent", "request": request,
            "input_mode": "demo" if upload is None else "h5ad", "input_summary": source,
            "method": f"按样本汇总质控。排除零计数细胞。其余细胞进入概览的条件为 {threshold}。",
            "compute": "计算主机 CPU", "outputs": list(OUTPUTS), "singlecell": settings,
            "limitations": "适用于已去标识的人类单细胞 RNA 原始计数。UMAP 用于探索样本结构和潜在技术差异。"}


def demo_counts():
    import numpy as np
    from scipy import sparse

    rng = np.random.default_rng(SEED)
    counts = rng.poisson(2, (120, 48))
    counts[:60, 10:23] += rng.poisson(4, (60, 13))
    counts[60:, 25:38] += rng.poisson(4, (60, 13))
    counts[0] = 0
    counts[1] = 0
    counts[1, 5] = 4
    counts[-1, 0] = 400
    return sparse.csr_matrix(counts.astype(float)), np.repeat(["S01", "S02"], 60), np.arange(48) == 0


def qc_metrics(counts, mt, settings):
    import numpy as np

    totals = np.asarray(counts.sum(axis=1)).ravel()
    detected = np.diff(counts.indptr)
    percent = np.full(len(totals), np.nan)
    if mt.any():
        mt_total = np.asarray(counts[:, mt].sum(axis=1)).ravel()
        np.divide(100 * mt_total, totals, where=totals > 0, out=percent)
    elif settings["max_mt_percent"] is not None:
        raise SingleCellError("未找到带 MT- 前缀的人类基因符号。请指定正确的符号列，或清空线粒体比例阈值。")
    zero = totals == 0
    low = ~zero & (detected < settings["min_genes"])
    high = np.zeros(len(totals), dtype=bool) if settings["max_mt_percent"] is None else percent > settings["max_mt_percent"]
    return totals, detected, percent, {"zero_counts": zero, "low_detected_genes": low, "high_mt_percent": high}


def log_normalize(counts, totals):
    import numpy as np

    if not len(totals):
        return counts
    normalized = counts.multiply((10_000 / totals)[:, None]).tocsr()
    normalized.data = np.log1p(normalized.data)
    return normalized


def fit_embedding(normalized, *, feature_mask=None, keep_graph=False):
    import numpy as np
    from sklearn.decomposition import PCA

    n_cells, n_genes = normalized.shape
    if n_cells < MIN_CELLS_UMAP:
        return None, {"status": "too_few_cells"}, None
    means = np.asarray(normalized.mean(axis=0)).ravel()
    variances = np.asarray(normalized.power(2).mean(axis=0)).ravel() - means ** 2
    detected = np.bincount(normalized.indices, minlength=n_genes)
    valid = (variances > 1e-10) & (detected >= 3)
    if feature_mask is not None:
        valid &= feature_mask
    eligible = np.flatnonzero(valid)
    selected = eligible[np.argsort(-variances[eligible], kind="stable")][:MAX_FEATURES_UMAP]
    if len(selected) < 3:
        return None, {"status": "too_few_variable_genes"}, None
    from umap import UMAP

    components = min(30, n_cells - 1, len(selected) - 1)
    coords = PCA(n_components=components, svd_solver="arpack", random_state=SEED).fit_transform(normalized[:, selected])
    neighbors = min(15, n_cells - 1)
    model = UMAP(n_neighbors=neighbors, min_dist=.3, metric="euclidean", init="random", random_state=SEED, n_jobs=1)
    projected = model.fit_transform(coords)
    if not np.isfinite(projected).all():
        return None, {"status": "nonfinite_embedding"}, model.graph_ if keep_graph else None
    return projected, {"status": "computed", "selected_gene_columns": (selected + 1).tolist(), "pca_components": components,
                       "neighbors": neighbors, "min_dist": .3, "random_state": SEED}, model.graph_ if keep_graph else None


def write_table(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(fields)
        writer.writerows(rows)


def _plot(directory, groups, qc_values, retained, coords):
    import numpy as np
    from matplotlib import colormaps
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(11, 7.2), layout="constrained")
    FigureCanvasAgg(figure)
    depths, genes = qc_values
    axes = figure.subplots(2, 2).ravel()
    labels = [f"S{i}" for i in range(1, len(groups) + 1)]
    colors = colormaps["tab20"].colors
    for ax, values, title in zip(axes[:2], (np.log10(depths + 1), genes),
                                ("log10(total counts + 1)", "Detected genes per cell")):
        boxes = ax.boxplot([values[mask] for mask in groups.values()], patch_artist=True, tick_labels=labels, showfliers=False)
        for box, color in zip(boxes["boxes"], colors):
            box.set_facecolor(color)
            box.set_alpha(.75)
        ax.set_title(title, loc="left")
    for ax in axes[:3]:
        ax.grid(axis="y", alpha=.2)
        ax.set_axisbelow(True)
        ax.tick_params(axis="x", labelrotation=40 if len(labels) > 10 else 0)
    ax = axes[2]
    passed = [int((mask & retained).sum()) for mask in groups.values()]
    excluded = [int((mask & ~retained).sum()) for mask in groups.values()]
    ax.bar(labels, passed, color="#367b80", label="Retained")
    ax.bar(labels, excluded, bottom=passed, color="#d3a070", label="Excluded")
    ax.set_title("Cells after QC", loc="left")
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.legend(frameon=False, fontsize=8)
    ax = axes[3]
    ax.set_title("UMAP of retained cells", loc="left")
    if coords is None:
        ax.text(.5, .5, "Embedding unavailable for this input", ha="center", va="center", transform=ax.transAxes)
        ax.set_axis_off()
    else:
        for (mask, label, color) in zip(groups.values(), labels, colors):
            points = coords[mask[retained]]
            if len(points):
                ax.scatter(points[:, 0], points[:, 1], s=7, alpha=.65, linewidths=0, color=color, label=label)
        ax.set(xlabel="UMAP 1", ylabel="UMAP 2", xticks=[], yticks=[])
        ax.legend(loc="best", frameon=True, fontsize=7, ncol=2 if len(labels) > 6 else 1, markerscale=1.4)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")


def _render_report(directory, record, samples):
    totals, embed = record["summary"], record["embedding"]
    notice = {
        "too_few_cells": "过滤后不足 12 个细胞，图中省略 UMAP。",
        "too_few_variable_genes": "有效变化的基因不足，图中省略 UMAP。",
        "nonfinite_embedding": "降维坐标无有效数值，图中省略 UMAP。",
        "computed": (f"UMAP 输入为 {embed.get('pca_components')} 个主成分。邻居数 {embed.get('neighbors')}，"
                     "细胞颜色表示样本。图中的分组和距离用于探索。"),
    }[embed["status"]]
    rows = []
    for idx, values in enumerate(samples, 1):
        fields = [escape(values[0]), *values[1:4], *(f"{x:.1f}" if x is not None else "无" for x in values[4:])]
        rows.append(f'<tr><th scope="row">S{idx}</th>' + "".join(f"<td>{field}</td>" for field in fields) + "</tr>")
    figure = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    links = "".join(f'<li><a href="{url}">{title}</a></li>' for title, url in SOURCES.items())
    mt = "有 MT- 注释的基因计入线粒体比例。" if totals["mt_genes"] else "未识别到 MT- 基因符号，线粒体比例留空。"
    settings = record["options"]
    filter_text = f"排除零计数细胞。最低检测基因数 {settings['min_genes']}。"
    if settings["max_mt_percent"] is not None:
        filter_text += f"线粒体比例上限 {settings['max_mt_percent']:g}%。"
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>{TITLE}</title>
<style>body{{font:16px/1.6 system-ui;margin:30px auto;max-width:960px;padding:0 18px;color:#182535}}
img{{width:100%;height:auto}}table{{border-collapse:collapse;font-size:.9rem}}td,th{{padding:6px 10px;border-bottom:1px solid #ccd4dd;text-align:left}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><p>{totals['samples']} 个样本，{totals['cells']} 个细胞，{totals['genes']} 个基因。筛选后保留 {totals['retained']} 个细胞。</p>
<p>{filter_text} {mt}</p><p>{notice}</p><img alt="按样本质控、保留与排除数量及 UMAP" src="data:image/png;base64,{figure}">
<h2>按样本汇总</h2><p>中位数以筛选前的细胞计算。线粒体比例只在总计数大于零时计算。</p>
<table><thead><tr><th>图例</th><th>样本</th><th>细胞数</th><th>保留</th><th>排除</th><th>计数中位数</th><th>基因数中位数</th><th>线粒体比例中位数 (%)</th></tr></thead>
<tbody>{''.join(rows)}</tbody></table>
<p>细胞表中的 1 起始行号对应输入矩阵行序。归档包括图表、坐标和运行参数。</p><h2>参考资料</h2><ul>{links}</ul></html>''',
                                          encoding="utf-8")


def write_qc_tables(directory, samples, totals, detected, percent, reasons):
    import numpy as np

    retained = ~np.logical_or.reduce(list(reasons.values()))
    groups = {sample: samples == sample for sample in sorted(set(samples))}
    sample_rows = []
    for sample, mask in groups.items():
        observed_mt = percent[mask & np.isfinite(percent)]
        sample_rows.append((sample, int(mask.sum()), int((mask & retained).sum()), int((mask & ~retained).sum()),
                            float(np.median(totals[mask])), float(np.median(detected[mask])),
                            float(np.median(observed_mt)) if len(observed_mt) else None))
    write_table(directory / "sample-qc.csv", SAMPLE_FIELDS, sample_rows)
    write_table(directory / "cell-qc.csv",
                 ("cell_index", "sample_id", "total_counts", "detected_genes", "mt_percent", "retained", "exclusion_reasons"),
                 ((i + 1, sample, int(totals[i]), int(detected[i]), float(percent[i]) if math.isfinite(percent[i]) else "",
                   int(retained[i]), ";".join(reason for reason, flags in reasons.items() if flags[i]))
                  for i, sample in enumerate(samples)))
    return retained, groups, sample_rows


def run_analysis(directory, mode, progress, *, settings):
    import numpy as np

    progress(8, "正在读取原始计数和样本标签。")
    source_hash = None
    if mode == "demo":
        counts, samples, mt = demo_counts()
    else:
        path = directory / INPUT_NAME
        counts, samples, mt = read_h5ad(path, settings)
        source_hash = sha256(path.read_bytes()).hexdigest()
    progress(30, "正在计算逐细胞和逐样本质量指标。")
    totals, detected, percent, reasons = qc_metrics(counts, mt, settings)
    retained, groups, sample_rows = write_qc_tables(directory, samples, totals, detected, percent, reasons)
    progress(52, "正在生成降维概览，首次运行需初始化 UMAP。")
    coords, embed, _ = fit_embedding(log_normalize(counts[retained], totals[retained]))
    if coords is not None:
        write_table(directory / "cell-umap.csv", ("cell_index", "sample_id", "umap_1", "umap_2"),
                     ((row + 1, samples[row], float(x), float(y)) for row, (x, y) in zip(np.flatnonzero(retained), coords)))
    progress(86, "正在生成图表和归档。")
    _plot(directory, groups, (totals, detected), retained, coords)
    try:
        release = version("bioagent-skills")
    except PackageNotFoundError:
        release = "source-tree"
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
              "source_sha256": source_hash, "options": settings, "embedding": embed, "citations": SOURCES,
              "preprocessing": {"normalization_target": 10_000, "transform": "log1p", "min_cells_per_gene": 3,
                                "gene_selection": "up to 1000 highest-variance genes with positive variance"},
              "software": {"bioagent-skills": release, **{name: version(name) for name in
                            ("h5py", "numpy", "scipy", "scikit-learn", "umap-learn", "matplotlib")}},
              "summary": {"cells": counts.shape[0], "genes": counts.shape[1], "samples": len(groups),
                          "retained": int(retained.sum()), "mt_genes": int(mt.sum())},
              "exclusion_counts": {reason: int(flags.sum()) for reason, flags in reasons.items()}}
    write_record(directory, record)
    _render_report(directory, record, sample_rows)
    with ZipFile(directory / "singlecell.zip", "w", compression=ZIP_DEFLATED) as archive:
        files = [name for name in OUTPUTS if name != "singlecell.zip"] + ["figure.svg"]
        if coords is not None:
            files.append("cell-umap.csv")
        for name in files:
            archive.write(directory / name, name)
    return list(OUTPUTS)
