"""Leiden clusters, descriptive RNA markers and curated marker-panel annotation."""

import base64
from collections import Counter
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import version
from io import StringIO
import re
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import CATEGORIES, REPORT_STYLE, save_figure
    from . import pbmc_reference, pbmc_review, singlecell
    from .gene_annotation import SYMBOL
    from .public_source import write_record
    from .singlecell_input import SingleCellError, read_h5ad
else:
    from figure_export import CATEGORIES, REPORT_STYLE, save_figure
    import pbmc_reference
    import pbmc_review
    import singlecell
    from gene_annotation import SYMBOL
    from public_source import write_record
    from singlecell_input import SingleCellError, read_h5ad


WORKFLOW_ID = "human-singlecell-clustering"
TITLE = "人类单细胞 RNA 聚类与细胞注释"
DEFAULT_REQUEST = "演示单细胞 Leiden 聚类、标记基因与 PBMC 类型注释"
INPUT_NAME = singlecell.INPUT_NAME
MARKER_INPUT = "marker-panel.tsv"
MAX_UPLOAD_BYTES = singlecell.MAX_UPLOAD_BYTES
MAX_MARKER_BYTES = 64 * 1024
OUTPUTS = ("report.html", "plot.png", "cell-clusters.csv", "cluster-markers.csv", "run.json", "cell-clustering.zip")
METHOD = "先进行质控、归一化及 PCA，再对 UMAP 使用的邻居图做 Leiden 聚类，逐群计算标记基因和候选细胞类型。"
LIMITS = "面板标签属于探索性注释。无适用标记或证据冲突时保留未定状态。群标记用于描述表达差异。"
SOURCES = {**singlecell.SOURCES, "Leiden 方法": "https://doi.org/10.1038/s41598-019-41695-z",
           "Ding et al. · PBMC reference": "https://doi.org/10.1038/s41587-020-0465-8",
           "Local label consistency · CellTypist tutorial": "https://celltypist.readthedocs.io/en/stable/notebook/celltypist_tutorial_cv.html",
           "Azimuth · PBMC marker reference": "https://azimuth.hubmapconsortium.org/references/human_pbmc/",
           "Single-cell best practices · annotation": "https://www.sc-best-practices.org/cellular-structure/annotation/",
           "Seurat PBMC3k 标记": "https://satijalab.org/seurat/articles/pbmc3k_tutorial",
           "Scanpy PBMC3k 教学": "https://scanpy.scverse.org/en/latest/tutorials/basics/clustering-2017.html",
           "Allen Institute · T cell markers": "https://apps.allenimmunology.org/aifi/resources/imm-health-atlas/cell-type-descriptions/cd8-t-cells-gdt-cells-and-mait-cells/"}
PBMC = {
    "T cell": ("CD3D", "CD3E", "TRAC"),
    "B cell": ("MS4A1", "CD79A", "CD79B", "CD19"),
    "NK cell": ("GNLY", "NKG7", "KLRD1"),
    "Monocyte": ("LYZ", "LST1", "CTSS", "FCN1"),
    "Dendritic cell": ("FCER1A", "CD1C", "CLEC10A"),
    "Platelet": ("PPBP", "PF4", "NRGN"),
}
PANEL_LABELS = {"none": "不做细胞类型注释", "pbmc": "人类 PBMC 标记面板", "custom": "自定义标记面板"}
TYPE_NAME = re.compile(r"[^\W_][\w .()+/\-]{0,63}")
DEFAULT_RESOLUTION = .6
MIN_MARKER_CELLS, MAX_MARKERS = 5, 25
MIN_TYPE_CELLS, MIN_SUPPORTING_MARKERS = 10, 2
MIN_DETECTION, MIN_DETECTION_DELTA, MIN_SCORE, MIN_MARGIN = .15, .10, .08, .07


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "Leiden / UMAP", "input_modes": ["demo", "h5ad"],
             "outputs": list(OUTPUTS), "description": METHOD}]


def require_analysis_dependencies():
    singlecell.require_analysis_dependencies()
    try:
        import igraph
        import leidenalg
    except (ImportError, OSError) as error:
        raise SingleCellError('计算主机缺少 Leiden 依赖，请安装 ".[singlecell-cluster]"。') from error


def _read_panel(raw):
    if not isinstance(raw, bytes) or not 0 < len(raw) <= MAX_MARKER_BYTES:
        raise SingleCellError("自定义标记面板须为不超过 64 KiB 的 UTF-8 TSV。")
    try:
        rows = csv.reader(StringIO(raw.decode("utf-8-sig"), newline=""), delimiter="\t", strict=True)
        if next(rows, []) != ["cell_type", "gene_symbol"]:
            raise SingleCellError("标记面板的表头须为 cell_type 和 gene_symbol。")
        panel = {}
        for line, row in enumerate(rows, 2):
            if len(row) != 2:
                raise SingleCellError(f"标记面板第 {line} 行须有两列。")
            name, gene = (value.strip() for value in row)
            if (not TYPE_NAME.fullmatch(name) or name.casefold() in ("unassigned", "ambiguous")
                    or not SYMBOL.fullmatch(gene)):
                raise SingleCellError(f"标记面板第 {line} 行的类型或人类基因符号无效。")
            genes = panel.setdefault(name, [])
            gene = gene.upper()
            if gene in genes:
                raise SingleCellError(f"标记面板第 {line} 行重复。")
            genes.append(gene)
            if len(panel) > 32 or len(genes) > 40:
                raise SingleCellError("标记面板最多 32 类，每类最多 40 个基因。")
    except (UnicodeError, csv.Error) as error:
        raise SingleCellError("标记面板须为有效的 UTF-8 TSV。") from error
    if not panel or any(len(genes) < MIN_SUPPORTING_MARKERS for genes in panel.values()):
        raise SingleCellError("标记面板每种细胞类型至少需要两个不同的标记基因。")
    return panel


def prepare_plan(request, *, upload=None, options=None, markers=None):
    demo = upload is None
    opts = {} if options is None else options
    expected = {"resolution", "panel"}
    if not isinstance(opts, dict) or not opts.keys() <= (expected if demo else expected | singlecell.DEFAULTS.keys()):
        raise SingleCellError("单细胞聚类设置无效。")
    resolution = opts.get("resolution", DEFAULT_RESOLUTION)
    if type(resolution) not in (int, float) or not .1 <= resolution <= 2:
        raise SingleCellError("Leiden 分辨率须为 0.1 至 2 的数值。")
    panel = opts.get("panel", "pbmc" if demo else "none")
    if not isinstance(panel, str) or panel not in PANEL_LABELS:
        raise SingleCellError("请选择 PBMC、上传标记面板或跳过细胞类型注释。")
    if (panel == "custom") != (markers is not None) or (demo and markers is not None):
        raise SingleCellError("请在上传 H5AD 时同时选择并上传自定义标记面板。")
    if markers is not None:
        _read_panel(markers)
    qc = singlecell.prepare_settings(upload, None if demo else {key: opts[key] for key in singlecell.DEFAULTS if key in opts})
    source = "内置合成数据" if demo else f"H5AD · {qc['counts_source']} · 样本列 {qc['sample_column']}"
    return {"id": WORKFLOW_ID, "title": TITLE, "request": request, "engine": "Leiden / UMAP",
            "input_mode": "demo" if demo else "h5ad", "input_summary": f"{source} · 分辨率 {resolution:g} · {PANEL_LABELS[panel]}",
            "method": METHOD + (" 逐细胞参考候选另做近邻与稀有标记复核，证据不足单列，保留原始候选。"
                                if not demo and panel == "pbmc" else ""),
            "limitations": LIMITS, "compute": "计算主机 CPU", "outputs": list(OUTPUTS),
            "settings": {"qc": qc, "resolution": resolution, "panel": panel}}


def demo_counts():
    import numpy as np
    from scipy.sparse import csr_matrix

    rng = np.random.default_rng(singlecell.SEED)
    backgrounds = [f"DEMO{i:03d}" for i in range(72)]
    markers = [gene for genes in PBMC.values() for gene in genes]
    symbols = np.asarray(["MT-CO1", *markers, *backgrounds])
    matrix = rng.poisson(.04, (240, len(symbols)))
    matrix[:, 1 + len(markers):] = rng.poisson(1.5, (len(matrix), len(backgrounds)))
    for index, name in enumerate(("T cell", "B cell", "Monocyte")):
        columns = np.flatnonzero(np.isin(symbols, PBMC[name]))
        matrix[index * 80:(index + 1) * 80, columns] += rng.poisson(12, (80, len(columns)))
    matrix[0] = 0
    return csr_matrix(matrix.astype(float)), np.tile(["S01", "S02"], 120), symbols == "MT-CO1", symbols, symbols


def _cluster(graph, resolution):
    import igraph
    import leidenalg
    import numpy as np
    from scipy.sparse import triu

    edges = triu(graph, k=1, format="coo")
    if not edges.nnz:
        return None
    network = igraph.Graph(n=graph.shape[0], edges=list(zip(edges.row.tolist(), edges.col.tolist())), directed=False)
    partition = leidenalg.find_partition(network, leidenalg.RBConfigurationVertexPartition,
                                         weights=edges.data.astype(float).tolist(), resolution_parameter=resolution,
                                         seed=singlecell.SEED, n_iterations=-1)
    sizes = Counter(partition.membership)
    order = sorted(sizes, key=lambda label: (-sizes[label], label))
    labels = {label: f"C{index:02d}" for index, label in enumerate(order, 1)}
    return np.asarray([labels[label] for label in partition.membership])


def _symbol_index(symbols):
    normalized = [symbol.strip().upper() for symbol in symbols]
    counts = Counter(normalized)
    return {symbol: index for index, symbol in enumerate(normalized) if counts[symbol] == 1}, counts


def _annotation(cluster, subset, panel, symbol_index, symbol_counts, inside, difference):
    size = subset.shape[0]
    rows, candidates = [], []
    for label, markers in panel.items():
        unique = [symbol for symbol in markers if symbol in symbol_index]
        ambiguous = [symbol for symbol in markers if symbol_counts[symbol] > 1]
        missing = [symbol for symbol in markers if not symbol_counts[symbol]]
        indices = [symbol_index[symbol] for symbol in unique]
        supporting = [symbol for symbol, index in zip(unique, indices)
                      if inside[index] >= MIN_DETECTION and difference[index] >= MIN_DETECTION_DELTA]
        score = float(difference[indices].mean()) if indices else None
        eligible = (size >= MIN_TYPE_CELLS and score is not None and score >= MIN_SCORE
                    and len(supporting) >= MIN_SUPPORTING_MARKERS)
        if eligible:
            candidates.append((score, label))
        rows.append((cluster, label, ";".join(unique), ";".join(missing), ";".join(ambiguous),
                     ";".join(supporting), score, int(eligible)))
    candidates.sort(key=lambda entry: (-entry[0], entry[1]))
    top = candidates[0][1] if candidates else ""
    second = candidates[1][1] if len(candidates) > 1 else ""
    gap = candidates[0][0] - candidates[1][0] if second else None
    label, reason, co_detected = top, "panel", None
    if not candidates:
        reason = "too_small" if size < MIN_TYPE_CELLS else "insufficient_evidence"
    elif gap is not None and gap < MIN_MARGIN:
        label, reason = "", "ambiguous"
        # Only resolve a two-way PBMC conflict with independent same-cell evidence.
        # CD8B is outside both scoring panels. Missing/duplicated genes cannot break a tie.
        required = ("CD3D", "CD3E", "CD8B", "GNLY")
        if (panel is PBMC and len(candidates) == 2 and (top, second) == ("T cell", "NK cell")
                and gap > 0 and all(symbol in symbol_index for symbol in required)):
            d, e, cd8b, gnly = (symbol_index[symbol] for symbol in required)
            co_detected = int((subset[:, d] > 0).multiply(subset[:, cd8b] > 0).nnz)
            if (all(inside[j] >= MIN_DETECTION and difference[j] >= MIN_DETECTION_DELTA for j in (d, e, cd8b))
                    and inside[gnly] - difference[gnly] > 0 and difference[gnly] < MIN_DETECTION_DELTA
                    and co_detected / size >= MIN_DETECTION):
                label, reason = top, "pbmc_cd3d_cd8b"
    decision = (cluster, top, second, gap, co_detected, size, reason)
    return label, "candidate" if label else reason, rows, decision


def _literal(value):
    return "'" + value if value.lstrip().startswith(("=", "+", "-", "@")) or value.startswith(("\t", "\n", "\r")) else value


def _summaries(matrix, clusters, samples, genes, symbols, mt, panel):
    import numpy as np

    total = np.asarray(matrix.sum(axis=0)).ravel()
    detections = matrix.getnnz(axis=0)
    symbol_index, symbol_counts = _symbol_index(symbols)
    summary, markers, evidence, composition, decisions = [], [], [], [], []
    for cluster in dict.fromkeys(clusters):
        mask = clusters == cluster
        inside_n, outside_n = int(mask.sum()), int((~mask).sum())
        by_sample = sorted(Counter(samples[mask]).items())
        label, status, picked = "", "not_requested" if not panel else "insufficient_contrast", []
        if min(inside_n, outside_n) >= MIN_MARKER_CELLS:
            subset = matrix[mask]
            inside_counts = subset.getnnz(axis=0)
            inside = inside_counts / inside_n
            outside = (detections - inside_counts) / outside_n
            delta_fraction = inside - outside
            summed = np.asarray(subset.sum(axis=0)).ravel()
            mean_in, mean_out = summed / inside_n, (total - summed) / outside_n
            effect = mean_in - mean_out
            eligible = np.flatnonzero((inside >= .10) & (delta_fraction > 0) & (effect > 0) & ~mt)
            picked = eligible[np.lexsort((eligible, -delta_fraction[eligible], -effect[eligible]))[:MAX_MARKERS]]
            for rank, gene in enumerate(picked, 1):
                markers.append((cluster, rank, int(gene) + 1, _literal(genes[gene]), _literal(symbols[gene]),
                                float(mean_in[gene]), float(mean_out[gene]), float(effect[gene]),
                                float(inside[gene]), float(outside[gene]), float(delta_fraction[gene])))
            if panel:
                label, status, details, decision = _annotation(cluster, subset, panel, symbol_index, symbol_counts, inside, delta_fraction)
                evidence.extend(details)
                decisions.append(decision)
        summary.append((cluster, inside_n, len(by_sample), len(picked), label, status))
        composition.extend((cluster, sample, count, count / inside_n) for sample, count in by_sample)
    return sorted(summary), markers, evidence, composition, sorted(decisions)


def _plot(directory, coords, clusters, summary, panel):
    import numpy as np
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(11.5, 5.7), layout="constrained")
    FigureCanvasAgg(figure)
    axes = figure.subplots(1, 2 if panel else 1, squeeze=False).ravel()
    colors = CATEGORIES
    mapping = {cluster: label for cluster, _, _, _, label, _ in summary}
    types = sorted(set(mapping.values()) - {""})
    type_ids = {label: label if panel is PBMC else f"T{index:02d}" for index, label in enumerate(types, 1)}
    for index, (axis, title) in enumerate(zip(axes, ("Leiden clusters", "Cell-type candidates"))):
        axis.set(title=title, xlabel="UMAP 1", ylabel="UMAP 2", xticks=[], yticks=[])
        if coords is None or clusters is None:
            axis.text(.5, .5, "Clustering overview unavailable", ha="center", transform=axis.transAxes)
            continue
        labels = clusters if index == 0 else np.asarray([type_ids.get(mapping[cluster], "Unassigned") for cluster in clusters])
        groups = sorted(set(labels))
        for position, label in enumerate(groups):
            points = coords[labels == label]
            color = "#a2acb4" if label == "Unassigned" else colors[position % len(colors)]
            axis.scatter(*points.T, color=color, s=9, alpha=.68, linewidths=0, label=label)
        axis.set_aspect("equal", adjustable="box")
        if len(groups) <= 20:
            axis.legend(loc="upper center", bbox_to_anchor=(.5, -.10), ncols=min(2 if index else 4, len(groups)),
                        frameon=False, fontsize=8, columnspacing=.85, handletextpad=.25)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")
    return type_ids


def _pbmc_markers(directory, matrix, symbols, clusters, summaries):
    """Plot measured marker expression even for lineages without an assigned cluster."""
    import numpy as np
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    index, counts = _symbol_index(symbols)
    groups = [("T", (*PBMC["T cell"], "CD8B")), ("B", PBMC["B cell"]), ("NK", PBMC["NK cell"]),
              ("Monocyte", PBMC["Monocyte"]), ("DC", PBMC["Dendritic cell"]), ("Platelet", PBMC["Platelet"])]
    genes = [gene for _, markers in groups for gene in markers]
    available = [gene for gene in genes if gene in index]
    columns = [index[gene] for gene in available]
    data = matrix[:, columns]
    rows, x, y, size, color = [], [], [], [], []
    for i, (cluster, n, *_) in enumerate(summaries):
        block = data[clusters == cluster]
        fractions = block.getnnz(axis=0) / n
        means = np.asarray(block.sum(axis=0)).ravel() / n
        measurements = dict(zip(available, zip(fractions, means)))
        for j, gene in enumerate(genes):
            fraction, mean = measurements.get(gene, (None, None))
            state = "measured" if gene in index else "duplicate" if counts[gene] else "missing"
            rows.append((cluster, gene, state, fraction, mean))
            if i < 16 and fraction:
                x.append(j)
                y.append(i)
                size.append(108 * fraction)
                color.append(mean)
    singlecell.write_table(directory / "pbmc-markers.csv",
                           ("cluster", "gene_symbol", "status", "fraction_detected", "mean_log1p"), rows)
    shown = summaries[:16]
    figure = Figure(figsize=(7.2, 1.95 + .24 * len(shown)), layout="constrained")
    FigureCanvasAgg(figure)
    axis, key = figure.subplots(2, 1, gridspec_kw={"height_ratios": (len(shown)+1, 1.8)})
    key.set_axis_off()
    axis.set(xlim=(-.5, len(genes)-.5), ylim=(len(shown)-.5, -1.55), title="PBMC marker expression")
    axis.set_yticks(range(len(shown)), [row[0] for row in shown])
    axis.set_xticks(range(len(genes)), genes, rotation=50, ha="right", rotation_mode="anchor")
    axis.tick_params(length=0)
    for i in range(0, len(shown), 2):
        axis.axhspan(i-.5, i+.5, color="#f1f5f8", zorder=0)
    for j, gene in enumerate(genes):
        if gene not in index:
            axis.fill_between([j-.5, j+.5], -.5, len(shown)-.5, color="#cbd3dd", zorder=1)
    pos = 0
    for label, markers in groups:
        end = pos + len(markers)
        axis.text((pos+end-1)/2, -1, label, ha="center", va="center", fontsize=7, fontweight="semibold")
        if pos:
            axis.axvline(pos-.5, color="#b7c5d1", linewidth=.55)
        pos = end
    if color:
        dots = axis.scatter(x, y, s=size, c=color, cmap="viridis", linewidths=0, vmin=0)
        figure.colorbar(dots, ax=axis, label="Mean log1p expression", shrink=.84)
    handles = [Line2D([], [], linestyle="", marker="o", markeredgewidth=0, color="#38556b",
                      markersize=(108*f)**.5, label=f"{f:.0%}") for f in (.1, .25, .5, 1.)]
    handles.append(Line2D([], [], linestyle="", marker="s", color="#cbd3dd", label="Unavailable"))
    key.legend(handles=handles, title="Cells with detected transcripts", title_fontsize=7, ncols=5,
               frameon=False, loc="center", handletextpad=.3)
    save_figure(figure, directory / "pbmc-markers.png", directory / "pbmc-markers.svg")


def _review_pbmc(directory, counts, symbols, graph, retained, samples, coords, clusters, labels):
    import numpy as np
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    index, _ = _symbol_index(symbols)
    review = pbmc_review.examine(counts[retained], graph, index, samples[retained])
    def detected(key, i):
        return ";".join(gene for gene, count in zip(review[key+"_genes"], review[key+"_expression"][i]) if count > 0)
    def evidence():
        for i, original in enumerate(np.flatnonzero(retained)):
            tag = next((key for key in ("dc", "platelet", "conflict") if review[key][i]), "")
            yield (int(original)+1, samples[original], clusters[i], labels[clusters[i]][0], tag,
                   detected("dc", i), int(review["dc_neighbors"][i]), float(review["dc_support"][i]), int(review["dc_screen"][i]),
                   detected("platelet", i), float(review["platelet_fraction"][i]))
    singlecell.write_table(directory / "pbmc-review.csv",
                           ("cell_index", "sample_id", "cluster", "cluster_candidate", "review_flag",
                            "dc_detected", "dc_positive_neighbors", "dc_neighbor_weight_fraction", "dc_preliminary",
                            "platelet_detected", "platelet_count_fraction"), evidence())
    def rare_rescue():
        """Export a cell-level rare-lineage review without changing clusters."""
        for i, original in enumerate(np.flatnonzero(retained)):
            if review["rescue_conflict"][i]:
                suggestion, level = "Conflict", "review"
            elif review["dc_rescue"][i]:
                suggestion = "Dendritic cell"
                level = "high" if review["dc"][i] else "candidate"
            elif review["platelet_rescue"][i]:
                suggestion = "Platelet"
                level = "high" if review["platelet"][i] else "candidate"
            else:
                suggestion, level = "", "none"
            yield (int(original) + 1, samples[original], clusters[i], labels[clusters[i]][0],
                   suggestion, level, int(review["dc_marker_count"][i]),
                   int(review["dc_neighbors"][i]), float(review["dc_support"][i]),
                   int(review["platelet_marker_count"][i]), float(review["platelet_fraction"][i]))
    singlecell.write_table(directory / "rare-cell-rescue.csv",
                           ("cell_index", "sample_id", "cluster", "cluster_candidate",
                            "rare_type_suggestion", "rescue_level", "dc_marker_count",
                            "dc_positive_neighbors", "dc_neighbor_weight_fraction",
                            "platelet_marker_count", "platelet_count_fraction"), rare_rescue())
    summary = {"dc_flags": int(review["dc"].sum()), "platelet_flags": int(review["platelet"].sum()),
               "conflicting_flags": int(review["conflict"].sum()), "dc_preliminary": review["background"]["screened"],
               "dc_rescue_candidates": int(review["dc_rescue"].sum()),
               "platelet_rescue_candidates": int(review["platelet_rescue"].sum()),
               "rescue_conflicts": int(review["rescue_conflict"].sum()),
               "dc_mapped_genes": len(review["dc_genes"]), "platelet_mapped_genes": len(review["platelet_genes"])}
    settings = {"dc_genes": review["dc_genes"], "platelet_genes": review["platelet_genes"], "dc_background": review["background"],
                "min_dc_support": pbmc_review.MIN_DC_SUPPORT, "min_platelet_fraction": pbmc_review.MIN_PLATELET_FRACTION,
                "min_rescue_dc_support": pbmc_review.MIN_DC_SUPPORT,
                "direct_dc_markers": 2,
                "min_rescue_platelet_fraction": pbmc_review.MIN_RESCUE_PLATELET_FRACTION,
                "min_dc_positive_neighbors": 2, "min_markers_available": 2, "changes_cluster_labels": False}
    figure = Figure(figsize=(8.4, 3.95), layout="constrained")
    FigureCanvasAgg(figure)
    for axis, key, title, color in zip(figure.subplots(1, 2), ("dc", "platelet"),
                                       ("Dendritic cell markers", "Platelet markers"), ("#a33154", "#045e9b")):
        positive = review[key]
        count = f"n = {int(positive.sum()):,}" if len(review[key+"_genes"]) >= 2 else "Insufficient markers"
        axis.set(title=f"{title}  ·  {count}", xlabel="UMAP 1", ylabel="UMAP 2", xticks=[], yticks=[])
        if coords is None:
            axis.text(.5, .5, "UMAP unavailable", transform=axis.transAxes, ha="center")
            continue
        axis.scatter(*coords.T, color="#c8d2da", s=6, linewidths=0, alpha=.62)
        if positive.any():
            axis.scatter(*coords[positive].T, color=color, s=20, edgecolors="white", linewidths=.24)
        axis.set_aspect("equal", adjustable="box")
    save_figure(figure, directory / "pbmc-review.png", directory / "pbmc-review.svg")
    return summary, settings, review


def _report(directory, record, clusters, type_ids, decisions):
    chart = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    counts = record["summary"]
    notes = {cluster: (f"{top} / {second}，差 {gap:.1%}" if second else top or "—")
             + (f"，CD3D 与 CD8B 共检 {joint}/{size}" if joint is not None else "")
             for cluster, top, second, gap, joint, size, reason in decisions}
    display = {key: key if code == key else f"{code} {key}" for key, code in type_ids.items()}
    plot_rows = "".join("<tr>" + "".join(f"<td>{escape(str(value))}</td>" for value in
                        (cluster, n, samples, markers, display.get(label, "—"), status, notes.get(cluster, "—")))
                        + "</tr>" for cluster, n, samples, markers, label, status in clusters)
    coverage = ("本次未请求细胞类型注释。" if record["settings"]["panel"] == "none" else
                f'其中 {counts["annotated_cells"]} 个细胞获得群候选标签，{counts["ambiguous_cells"]} 个细胞所在群存在未解决的标记冲突。')
    rule = ("仅在内置 PBMC 面板中，若仅 T 和 NK 合格、T 略高且分差小于 7 个百分点，"
            "还要求 CD3D、CD3E 和 CD8B 均富集，CD3D 与 CD8B 在至少 15% 的群内细胞共同检出，"
            "且 GNLY 在群外有检出、群内检出率增幅低于 10 个百分点，才保留 T 候选。此规则仍需外部队列验证。"
            if record["settings"]["panel"] == "pbmc" else "")
    panel = ""
    if record["settings"]["panel"] == "pbmc" and clusters:
        unmapped = [name for name in PBMC if name not in type_ids]
        warning = (f"未形成独立候选群的类型包括 {'、'.join(unmapped)}。未获候选标签不能说明样本中没有这些细胞。"
                   if unmapped else "")
        dots = base64.b64encode((directory / "pbmc-markers.png").read_bytes()).decode("ascii")
        overlay = base64.b64encode((directory / "pbmc-review.png").read_bytes()).decode("ascii")
        checks = record["pbmc_review"]
        background = checks["dc_background"]
        baseline = ""
        if background["shuffles"]:
            decision = ("超过背景参考值。" if background["above_background"] else
                        "未超过背景参考值，图中不突出显示树突状细胞，原始初筛保留在 dc_preliminary 列。")
            baseline = (f'树突状细胞初筛 {background["screened"]} 个。固定邻接图，在每个样本内随机打乱阳性标记 '
                        f'{background["shuffles"]} 次，初筛数的第 95 百分位为 {background["upper_95"]}。{decision}'
                        "这项对照反映整批细胞的背景水平，不能给单个细胞赋予显著性。")
        def marker_text(key):
            genes = checks[key+"_genes"]
            return (f'{counts[key+"_flags"]} 个细胞，使用 ' + "、".join(genes)) if len(genes) >= 2 else "唯一匹配的标记不足两个，未评估"
        panel = (f"<h2>逐群标记表达</h2><p>{warning}少数细胞类型可能并入较大群。点面积表示群内检出比例，颜色表示群内"
                 "平均 log1p 表达。灰色列为基因缺失或符号不唯一。图中最多显示最大的 16 群，完整记录见 pbmc-markers.csv。</p>"
                 f'<img alt="PBMC 各群标记表达及检出比例" src="data:image/png;base64,{dots}">'
                 f'<h2>稀有标记复核</h2><p>树突状细胞相关信号见 {marker_text("dc")}。血小板相关信号见 {marker_text("platelet")}。'
                 f'下图仅显示保守复核信号，排除保守标记冲突的 {counts["conflicting_flags"]} 个细胞。</p>'
                 f'<p>{baseline}</p><img alt="保留原始嵌入坐标的两类标记复核图" src="data:image/png;base64,{overlay}">'
                 '<p>树突状细胞复核要求自身检出至少一个标记，且至少两个阳性近邻合计占邻边权重的 25% 或以上。'
                 '血小板复核要求同一细胞检出至少两个标记，合计占原始计数至少 2%。'
                 '项目阈值仅用于筛查，不能排除环境 RNA、双细胞或血小板黏附，也不能区分巨核细胞与血小板。'
                 '逐细胞依据见 pbmc-review.csv。</p>'
                 f'<h2>扩展复核</h2><p>树突状细胞候选 {counts["dc_rescue_candidates"]} 个，'
                 f'血小板候选 {counts["platelet_rescue_candidates"]} 个，另有 {counts["rescue_conflicts"]} 个冲突。'
                 '扩展复核与上图的保守复核有重叠，计数不可相加。'
                 '树突状细胞候选需同一细胞检出至少两个标记，或在整批通过背景复核后，'
                 '自身检出一个标记且至少两个阳性近邻合计占邻边权重的 25% 或以上。'
                 '血小板候选需至少两个标记合计占原始计数的 1% 或以上。'
                 '原群标签不变。逐细胞依据见 rare-cell-rescue.csv，high 表示同时通过保守复核，不能解读为概率。</p>')
    reference_html = ""
    ref = record.get("pbmc_reference")
    if ref:
        reference_html = (f'<h2>逐细胞参考注释</h2><p>人类 PBMC · Ding 等。匹配 {ref["matched"]} / {ref["genes"]} 个参考基因。')
        if ref["status"] == "computed":
            image = base64.b64encode((directory / "pbmc-reference.png").read_bytes()).decode("ascii")
            reference_html += (f'给出候选 {counts["reference_assigned"]} 个，留空 {counts["reference_unassigned"]} 个。'
                               f'其中 {counts["reference_supported"]} 个通过复核，{counts["reference_withheld"]} 个转入待查。'
                               f'通过者中有 {counts["reference_recovered"]} 个由补充标记找回。'
                               f'原始逐细胞候选和群标签都有值但不一致的细胞有 {counts["reference_disagreements"]} 个。</p>'
                               f'<img alt="Reviewed PBMC candidates" src="data:image/png;base64,{image}">'
                               '<p>先看 reviewed_candidate。深灰色 Review 对应 pbmc-needs-review.csv，浅灰色 Unassigned 表示原模型已留空。'
                               '复核只保留原候选，不改成近邻的类别。去掉自身后，至少两个同类近邻合计达到总边权的 25%，'
                               '或原候选与树突状细胞、血小板的扩展标记一致时通过首轮。两类稀有标记冲突时转入待查。'
                               '邻居和模型来自同一表达数据，复核不构成独立验证。稀有或孤立细胞更容易被搁置。</p>'
                               '<p>pbmc-recovered.csv 单列找回的血小板类候选，UMAP 中用深色圆圈标出。'
                               '仅当近邻支持不足、原分值 ≥ 0.90，且同一细胞检出至少两个血小板标记（含一个核心标记），'
                               '合计占总计数至少 0.5% 时才考虑找回。白细胞、红细胞或树突状细胞信号提示混杂时保留待查。'
                               f'混杂检查面板覆盖{"满足要求" if ref["review"]["recovery"]["countermarkers_covered"] else "不足，跳过找回"}。'
                               'pre_recovery_candidate 保留首轮结果。找回者仍需核对环境 RNA 和双细胞。</p>'
                               '<p>六类候选单独列在压缩包的 pbmc-reference.csv，不改变聚类或群标签。血小板类含巨核细胞。'
                               '至少检出 2 个支持基因、最高分 ≥ 0.60 且领先 ≥ 0.20 才报告。分值未经概率校准。'
                               '模型无法可靠识别参考集以外的细胞类型，需结合标记表达复核。</p>')
        else:
            reference_html += '基因覆盖不足，跳过参考注释。须匹配至少 70% 的参考基因，且各类均匹配至少 10 个支持基因。</p>'
    links = "".join(f'<li><a href="{url}">{label}</a></li>' for label, url in SOURCES.items())
    note = {"too_few_cells": "质控保留细胞不足 12 个。", "too_few_variable_genes": "有效变化的非线粒体基因不足。",
            "nonfinite_embedding": "UMAP 坐标不可用。", "computed": ""}[record["embedding"]["status"]]
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:1000px;padding:0 16px;color:#18313e}}
img{{width:100%;height:auto}}th,td{{text-align:left;padding:.4rem .55rem;border-bottom:1px solid #d4dbe1}}table{{border-collapse:collapse}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><p>{counts["samples"]} 个样本，共 {counts["cells"]} 个细胞。质控后保留 {counts["retained"]} 个，
得到 {counts["clusters"]} 个群。{coverage}{note}</p>
<p>Leiden 分辨率 {record["settings"]["resolution"]:g}。{PANEL_LABELS[record["settings"]["panel"]]}。</p>
<img alt="按 Leiden 群和候选细胞类型着色的 UMAP" src="data:image/png;base64,{chart}">
<table><thead><tr><th>群</th><th>细胞数</th><th>样本数</th><th>标记数</th><th>候选类型</th><th>状态</th><th>合格候选与分差</th></tr></thead>
<tbody>{plot_rows}</tbody></table>
<p>标记按群内与群外平均 log1p 表达差排序，并报告两边的检出比例。可用逐群样本构成检查样本偏倚。
类型注释要求多个标记同时支持。分差为前两类的平均检出率差之差，不代表分类概率。一个群的标签统一用于该群细胞。</p><p>{rule}</p>
{reference_html}{panel}<h2>方法参考</h2><ul>{links}</ul></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, settings):
    import numpy as np

    progress(8, "正在读取 H5AD 计数、样本和基因符号。")
    qc, hashes = settings["qc"], {}
    if mode == "demo":
        counts, samples, mt, genes, symbols = demo_counts()
    else:
        path = directory / INPUT_NAME
        counts, samples, mt, genes, symbols = read_h5ad(path, qc, with_genes=True)
        hashes["h5ad"] = sha256(path.read_bytes()).hexdigest()
    panel = PBMC if settings["panel"] == "pbmc" else {}
    if settings["panel"] == "custom":
        with (directory / MARKER_INPUT).open("rb") as stream:
            raw = stream.read(MAX_MARKER_BYTES + 1)
        panel = _read_panel(raw)
        hashes["panel"] = sha256(raw).hexdigest()
    totals, detected, percent, reasons = singlecell.qc_metrics(counts, mt, qc)
    retained, groups, _ = singlecell.write_qc_tables(directory, samples, totals, detected, percent, reasons)
    progress(33, "正在计算主成分、近邻图和 UMAP。")
    normalized = singlecell.log_normalize(counts[retained], totals[retained])
    coords, embed, graph = singlecell.fit_embedding(normalized, feature_mask=~mt, keep_graph=True)
    progress(62, "正在执行 Leiden 聚类和逐群标记分析。")
    clusters = _cluster(graph, settings["resolution"]) if graph is not None else None
    summaries, markers, evidence, composition, decisions = (
        _summaries(normalized, clusters, samples[retained], genes, symbols, mt, panel)
        if clusters is not None else ([], [], [], [], []))
    labels = {cluster: (label, status) for cluster, _, _, _, label, status in summaries}
    rows = [(index + 1, sample, int(retained[index]), "", "", "no_cluster" if retained[index] else "excluded_qc", "", "")
            for index, sample in enumerate(samples)]
    if clusters is not None:
        for offset, index in enumerate(np.flatnonzero(retained)):
            cluster = clusters[offset]
            xy = tuple(map(float, coords[offset])) if coords is not None else ("", "")
            rows[index] = (index + 1, samples[index], 1, cluster, *labels[cluster], *xy)
    writer = singlecell.write_table
    writer(directory / "cell-clusters.csv",
           ("cell_index", "sample_id", "retained", "cluster", "cell_type_candidate", "annotation_status", "umap_1", "umap_2"), rows)
    writer(directory / "cluster-summary.csv", ("cluster", "cells", "samples", "marker_genes", "cell_type_candidate", "status"), summaries)
    writer(directory / "cluster-markers.csv",
           ("cluster", "rank", "gene_index", "gene_id", "gene_symbol", "mean_log1p_in", "mean_log1p_rest",
            "delta_mean_log1p", "fraction_in", "fraction_rest", "delta_fraction"), markers)
    writer(directory / "annotation-evidence.csv", ("cluster", "cell_type", "mapped_symbols", "missing_symbols", "duplicate_symbols",
           "supporting_symbols", "mean_detection_delta", "eligible"), evidence)
    writer(directory / "cluster-samples.csv", ("cluster", "sample_id", "cells", "fraction_of_cluster"), composition)
    writer(directory / "annotation-decisions.csv", ("cluster", "leading_type", "runner_up", "score_gap",
           "cd3d_cd8b_codetected", "cells", "decision_rule"), decisions)
    writer(directory / "annotation-panel.csv", ("cell_type", "gene_symbol"),
           ((label, marker) for label, entries in panel.items() for marker in entries))
    progress(87, "正在打包聚类坐标、标记基因和注释依据。")
    type_ids = _plot(directory, coords, clusters, summaries, panel)
    flags, settings_review, reference = {}, None, None
    if panel is PBMC and summaries:
        _pbmc_markers(directory, normalized, symbols, clusters, summaries)
        flags, settings_review, signals = _review_pbmc(directory, counts, symbols, graph, retained, samples, coords, clusters, labels)
        if mode == "h5ad":
            reference, metrics = pbmc_reference.export(directory, normalized, _symbol_index(symbols)[0],
                                                       retained, samples, coords, clusters, labels, writer,
                                                       graph=graph, signals=signals)
            flags.update(metrics)
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(), "settings": settings,
              "source_sha256": hashes, "embedding": embed,
              "summary": {"cells": int(counts.shape[0]), "genes": int(counts.shape[1]), "samples": len(groups),
                          "retained": int(retained.sum()), "clusters": len(summaries),
                          "annotated_clusters": sum(bool(row[4]) for row in summaries), "marker_rows": len(markers),
                          "annotated_cells": sum(row[1] for row in summaries if row[4]),
                          "ambiguous_cells": sum(row[1] for row in summaries if row[5] == "ambiguous"),
                          "tie_resolved_cells": sum(row[5] for row in decisions if row[6] == "pbmc_cd3d_cd8b"), **flags},
              "pbmc_review": settings_review, "pbmc_reference": reference,
              "annotation": {"min_cells": MIN_TYPE_CELLS, "min_supporting_markers": MIN_SUPPORTING_MARKERS,
                             "min_detection": MIN_DETECTION, "min_detection_delta": MIN_DETECTION_DELTA,
                             "min_score": MIN_SCORE, "min_margin": MIN_MARGIN},
              "methods": {"normalization_target": 10000, "clustering": "Leiden RBConfiguration on UMAP fuzzy neighbor graph",
                          "seed": singlecell.SEED, "markers": "positive mean log1p and detection differences versus rest"},
              "versions": {name: version(name) for name in ("h5py", "scikit-learn", "umap-learn", "igraph", "leidenalg")},
              "citations": SOURCES}
    write_record(directory, record)
    _report(directory, record, summaries, type_ids, decisions)
    with ZipFile(directory / "cell-clustering.zip", "w", compression=ZIP_DEFLATED) as archive:
        if panel is PBMC and summaries:
            for suffix in ("png", "svg", "csv"):
                archive.write(directory / f"pbmc-markers.{suffix}", f"pbmc-markers.{suffix}")
                archive.write(directory / f"pbmc-review.{suffix}", f"pbmc-review.{suffix}")
        for name in (*OUTPUTS[:-1], "figure.svg", "cell-qc.csv", "sample-qc.csv", "cluster-summary.csv",
                     "annotation-evidence.csv", "annotation-panel.csv", "annotation-decisions.csv", "cluster-samples.csv"):
            archive.write(directory / name, name)
        if panel is PBMC and summaries:
            archive.write(directory / "rare-cell-rescue.csv", "rare-cell-rescue.csv")
        if reference and reference["status"] == "computed":
            for name in pbmc_reference.FILES:
                archive.write(directory / name, name)
    return list(OUTPUTS)
