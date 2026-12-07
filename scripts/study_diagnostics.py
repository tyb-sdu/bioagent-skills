"""Exploratory sample diagnostics from the exact matrix packaged with a GEO report."""

import csv
from heapq import heappush, heapreplace
from importlib.metadata import version

if __package__:
    from . import expression, plots
    from .public_source import SourceError
else:
    import expression
    import plots
    from public_source import SourceError


PCA_LIMIT = 500
HEATMAP_LIMIT = 40
ROLE_LABELS = {"reference": "Reference", "comparison": "Comparison"}


def require_dependencies():
    plots.require_analysis_dependencies()
    try:
        import scipy.cluster.hierarchy  # noqa: F401
    except (ImportError, OSError) as error:
        raise SourceError('GEO 样本诊断需要 SciPy。请在计算主机安装 ".[study]"。') from error


def _retain_variable(rows):
    import numpy as np

    stats = {"input_features": 0, "missing_features": 0, "constant_features": 0, "variable_features": 0}
    top = []
    for index, (feature, values) in enumerate(rows):
        stats["input_features"] += 1
        vector = np.asarray(values, dtype=float)
        if not np.isfinite(vector).all():
            stats["missing_features"] += 1
            continue
        variance = float(np.var(vector))
        if variance == 0:
            stats["constant_features"] += 1
            continue
        stats["variable_features"] += 1
        item = (variance, -index, feature, vector)
        if len(top) < PCA_LIMIT:
            heappush(top, item)
        elif item[:2] > top[0][:2]:
            heapreplace(top, item)
    top.sort(reverse=True)
    return [item[2] for item in top], np.asarray([item[3] for item in top]), stats


def _read_matrix(path, *, raw_counts):
    import numpy as np

    if raw_counts:
        samples, features, values = expression.read_labeled_counts(path.read_bytes())
        counts = np.asarray(values, dtype=float)
        totals = counts.sum(axis=0)
        if (totals == 0).any():
            raise SourceError("选定计数矩阵中有总计数为 0 的样本，无法计算样本诊断。")
        values = np.log1p(counts * (1_000_000 / totals))
        return samples, _retain_variable(zip(features, values)), "log1p(CPM)"
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        samples = next(reader)[1:]
        rows = ((row[0], [float(cell) if cell != "NA" else np.nan for cell in row[1:]]) for row in reader)
        return samples, _retain_variable(rows), "series-matrix-values"


def _principal_components(features):
    import numpy as np

    centered = features.T - features.mean(axis=1)
    u, singular, vectors = np.linalg.svd(centered, full_matrices=False)
    tolerance = singular[0] * max(centered.shape) * np.finfo(float).eps
    count = min(2, int(np.count_nonzero(singular > tolerance)))
    if not count:
        return np.empty((len(centered), 0)), []
    scores = u[:, :count] * singular[:count]
    # Fix the arbitrary sign of each axis using its largest absolute loading.
    for component in range(count):
        loadings = vectors[component]
        if loadings[np.argmax(np.abs(loadings))] < 0:
            scores[:, component] *= -1
    power = (singular / singular[0]) ** 2
    return scores, (power[:count] / power.sum()).tolist()


def _save(figure, directory, name):
    from matplotlib import rc_context

    figure.savefig(directory / f"{name}.png", dpi=180, facecolor="white")
    with rc_context({"svg.fonttype": "none"}):
        figure.savefig(directory / f"{name}.svg", facecolor="white")
    return [f"{name}.png", f"{name}.svg"]


def _pca(directory, samples, selection, scores, explained):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    with (directory / "pca.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["sample_id", "group", *(f"PC{i+1}" for i in range(len(explained)))])
        for index, sample in enumerate(samples):
            writer.writerow([sample, selection[sample], *scores[index]])
    figure = Figure(figsize=(6.9, 4.2) if len(explained) == 2 else (6.9, 2.8), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    for index, (role, label) in enumerate(ROLE_LABELS.items()):
        positions = [i for i, sample in enumerate(samples) if selection[sample] == role]
        y = scores[positions, 1] if len(explained) == 2 else [0] * len(positions)
        axis.scatter(scores[positions, 0], y, c=plots.COLORS[index], marker=plots.MARKERS[index], s=52, alpha=.84,
                     edgecolors="white", linewidths=.7, label=label, zorder=3)
    axis.set(xlabel=f"PC1 ({explained[0]:.1%} of variance)", title="Sample principal components")
    if len(explained) == 2:
        axis.set(ylabel=f"PC2 ({explained[1]:.1%} of variance)")
    else:
        axis.set(yticks=[], ylim=(-.4, .4))
    axis.grid(alpha=.22)
    axis.legend(frameon=False)
    return ["pca.csv", *_save(figure, directory, "pca")]


def _heatmap(directory, samples, selection, features, matrix):
    import numpy as np
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.colors import ListedColormap
    from matplotlib.figure import Figure
    from matplotlib.patches import Patch
    from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage

    centered = matrix - matrix.mean(axis=1, keepdims=True)
    z = centered / matrix.std(axis=1, keepdims=True)
    sample_tree = linkage(z.T, method="average", metric="euclidean", optimal_ordering=True)
    row_order = leaves_list(linkage(z, method="average", metric="euclidean", optimal_ordering=True)) if len(z) > 1 else [0]
    col_order = leaves_list(sample_tree)
    sorted_samples = [samples[index] for index in col_order]
    sorted_features = [features[index] for index in row_order]
    values = z[np.ix_(row_order, col_order)]
    with (directory / "heatmap.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["feature_id", *sorted_samples])
        writer.writerows([feature, *row] for feature, row in zip(sorted_features, values))

    width = min(19.2, max(7.1, 3 + .24 * len(samples)))
    height = max(4, 2.5 + .16 * len(features))
    figure = Figure(figsize=(width, height), layout="constrained")
    FigureCanvasAgg(figure)
    layout = figure.add_gridspec(3, 2, height_ratios=(1.5, .19, max(3, len(features) / 4)), width_ratios=(25, 1))
    tree, group_track, heat, key = (figure.add_subplot(layout[position]) for position in ((0, 0), (1, 0), (2, 0), (2, 1)))
    dendrogram(sample_tree, ax=tree, no_labels=True, link_color_func=lambda _: "#738295")
    tree.set_axis_off()
    tree.legend(handles=[Patch(facecolor=plots.COLORS[i], label=label) for i, label in enumerate(ROLE_LABELS.values())],
                loc="upper right", frameon=False, fontsize=8)
    groups = [0 if selection[sample] == "reference" else 1 for sample in sorted_samples]
    group_track.imshow([groups], aspect="auto", interpolation="nearest", cmap=ListedColormap(plots.COLORS[:2]), vmin=0, vmax=1)
    group_track.set_axis_off()
    color = heat.imshow(values, aspect="auto", cmap="RdBu_r", vmin=-3, vmax=3, interpolation="nearest")
    heat.set_xticks(range(len(samples)), sorted_samples, rotation=90, fontsize=7)
    heat.set_yticks(range(len(features)), sorted_features, fontsize=7)
    heat.tick_params(length=0)
    figure.colorbar(color, cax=key, label="Feature z-score", extend="both")
    figure.suptitle("Clustered expression heatmap", fontweight="bold")
    return ["heatmap.tsv", *_save(figure, directory, "heatmap")]


def create_diagnostics(directory, selection, *, raw_counts):
    samples, (features, vectors, counts), transform = _read_matrix(directory / "matrix.tsv", raw_counts=raw_counts)
    report = {**counts, "transform": transform, "pca_features": len(features), "pca_feature_limit": PCA_LIMIT,
              "heatmap_feature_limit": HEATMAP_LIMIT, "pca_explained_variance_ratio": [], "heatmap_features": 0,
              "missing_policy": "exclude features with any missing selected value", "feature_selection": "highest variance",
              "cluster": {"method": "average", "metric": "euclidean", "scale": "feature z-score"},
              "versions": {module: version(module) for module in ("numpy", "scipy", "matplotlib")}}
    if not features:
        return report, []
    scores, explained = _principal_components(vectors)
    files = _pca(directory, samples, selection, scores, explained) if explained else []
    used_features = features[:HEATMAP_LIMIT]
    files += _heatmap(directory, samples, selection, used_features, vectors[:HEATMAP_LIMIT])
    report.update(pca_explained_variance_ratio=explained, heatmap_features=len(used_features))
    with (directory / "diagnostic-features.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["variance_rank", "feature_id", "in_pca", "in_heatmap"])
        writer.writerows((rank, feature, int(bool(explained)), int(rank <= len(used_features))) for rank, feature in enumerate(features, 1))
    return report, [*files, "diagnostic-features.tsv"]
