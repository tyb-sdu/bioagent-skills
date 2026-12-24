"""Descriptive QC for protein-group abundance matrices from human proteomics."""

import base64
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import version
from io import StringIO
import math
import re
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import CATEGORIES, INK, REPORT_STYLE, save_figure
    from . import expression
    from .public_source import write_record
else:
    from figure_export import CATEGORIES, INK, REPORT_STYLE, save_figure
    import expression
    from public_source import write_record


WORKFLOW_ID = "human-proteomics-qc"
TITLE = "人类定量蛋白组质控"
DEFAULT_REQUEST = "演示定量蛋白组缺失率、样本相关性与 PCA"
OUTPUTS = ("report.html", "plot.png", "sample-qc.csv", "proteomics.zip", "run.json")
MAX_TABLE_BYTES = 4 * 1024 * 1024
MAX_GROUP_BYTES = 16 * 1024
MAX_SAMPLES, MAX_PROTEINS, MAX_VALUES = 32, 20_000, 500_000
SCALE = {"linear": "线性强度，0 视为缺失，正值取 log₂", "log2": "已取 log₂ 的强度，0 保留为有效观测"}
ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,63}")
PROTEIN_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:;|+\-]{0,511}")
NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
SOURCES = {
    "Bioconductor DEP": "https://bioconductor.org/packages/release/bioc/html/DEP.html",
    "LFQ-Analyst": "https://doi.org/10.1021/acs.jproteome.9b00496",
}
DEMO = b"""protein_id\tA1\tA2\tB1\tB2
P01\t256\t300\t800\t900
P02\t3000\t2700\t3100\t2800
P03\t100\t121\t80\t83
P04\t220\t230\t500\t498
P05\t4500\t4700\t3550\t3250
P06\t1200\t1500\t1550\t1300
P07\t0\t240\tNA\t220
P08\t6000\t\tNA\t6120
"""
DEMO_GROUPS = b"sample_id\tgroup\nA1\tA\nA2\tA\nB1\tB\nB2\tB\n"


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "NumPy", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "abundance-tsv"], "description": "质控蛋白组丰度表，查看缺失率、强度分布、相关性和 PCA。"}]


require_analysis_dependencies = expression.require_analysis_dependencies


def prepare_plan(request, *, matrix=None, groups=None, scale=None):
    if matrix is None:
        if groups is not None or scale is not None:
            raise expression.ExpressionError("请同时上传蛋白丰度 TSV 并选择强度尺度。")
        scale = "linear"
    else:
        if not isinstance(matrix, bytes) or not 0 < len(matrix) <= MAX_TABLE_BYTES:
            raise expression.ExpressionError("蛋白丰度 TSV 必须非空且不超过 4 MiB。")
        if not isinstance(scale, str) or scale not in SCALE:
            raise expression.ExpressionError("请选择线性强度或已取 log₂ 的强度。")
        if groups is not None and (not isinstance(groups, bytes) or not 0 < len(groups) <= MAX_GROUP_BYTES):
            raise expression.ExpressionError("分组 TSV 必须非空且不超过 16 KiB。")
        samples = _header(_table(matrix, MAX_TABLE_BYTES))
        _groups(groups, samples)
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "NumPy", "request": request, "outputs": list(OUTPUTS),
            "input_mode": "demo" if matrix is None else "abundance-tsv", "scale": scale,
            "input_summary": "内置合成蛋白丰度表" if matrix is None else f"蛋白丰度 TSV · {len(samples)} 个样本",
            "method": SCALE[scale] + "。相关性使用各样本对共同观测的蛋白，PCA 使用完整观测的蛋白。",
            "limitations": "缺失值保留。质控图用于检查样本，分组用于标记。", "compute": "计算主机 CPU"}


def _table(raw, limit):
    if not 0 < len(raw) <= limit:
        raise expression.ExpressionError("TSV 为空或超过大小限制。")
    try:
        return csv.reader(StringIO(raw.decode("utf-8-sig"), newline=""), delimiter="\t", quoting=csv.QUOTE_NONE)
    except UnicodeError as error:
        raise expression.ExpressionError("请选择 UTF-8 编码的 TSV。") from error


def _header(rows):
    first = next(rows, [])
    samples = first[1:]
    if (first[:1] != ["protein_id"] or not 2 <= len(samples) <= MAX_SAMPLES
            or len(set(samples)) != len(samples) or any(not ID.fullmatch(name) for name in samples)):
        raise expression.ExpressionError("首列须为 protein_id，随后是 2 至 32 个唯一的样本编号。")
    return samples


def _groups(raw, samples):
    if raw is None:
        return ["All"] * len(samples)
    rows = _table(raw, MAX_GROUP_BYTES)
    if next(rows, []) != ["sample_id", "group"]:
        raise expression.ExpressionError("分组表头须为 sample_id 和 group。")
    mapped = {}
    for row in rows:
        if len(row) != 2 or row[0] in mapped or not ID.fullmatch(row[1]):
            raise expression.ExpressionError("分组表须为每个样本提供一个有效的分组编码。")
        mapped[row[0]] = row[1]
    if set(mapped) != set(samples) or len(set(mapped.values())) > 12:
        raise expression.ExpressionError("分组表须与丰度表样本列一一对应，最多 12 组。")
    return [mapped[name] for name in samples]


def _value(value, scale, lineno):
    token = value.strip()
    if token.upper() in ("", "NA", "NAN"):
        return math.nan
    if len(token) > 48 or not NUMBER.fullmatch(token):
        raise expression.ExpressionError(f"第 {lineno} 行含无效强度。缺失值请用空白或 NA。")
    numeric = float(token)
    if not math.isfinite(numeric) or abs(numeric) > 1e100 or (scale == "linear" and numeric < 0):
        raise expression.ExpressionError(f"第 {lineno} 行强度超出范围，或线性值为负。")
    if scale == "linear":
        if not numeric and any(digit in "123456789" for digit in re.split("[eE]", token)[0]):
            raise expression.ExpressionError(f"第 {lineno} 行的正值过小，无法按线性尺度读取。")
        return math.log2(numeric) if numeric else math.nan
    return numeric


def _read(raw, scale):
    import numpy as np

    rows = _table(raw, MAX_TABLE_BYTES)
    samples = _header(rows)
    values, proteins, seen = [], [], set()
    for index, row in enumerate(rows, 2):
        if len(values) >= min(MAX_PROTEINS, MAX_VALUES // len(samples)):
            raise expression.ExpressionError("丰度表超过 20,000 行或 500,000 个强度值。")
        if len(row) != len(samples) + 1 or not PROTEIN_ID.fullmatch(row[0]) or row[0] in seen:
            raise expression.ExpressionError(f"第 {index} 行列数或蛋白编号无效，编号须唯一。")
        seen.add(row[0])
        proteins.append(row[0])
        values.append([_value(token, scale, index) for token in row[1:]])
    if not proteins:
        raise expression.ExpressionError("丰度表没有蛋白数据。")
    return samples, proteins, np.asarray(values)


def _correlations(values, available):
    import numpy as np

    n = values.shape[1]
    observed = available.astype(int)
    overlap = observed.T @ observed
    matrix = np.full((n, n), np.nan)
    for i in range(n):
        for j in range(i + 1):
            if overlap[i, j] < 3:
                continue
            include = available[:, i] & available[:, j]
            a, b = values[include, i], values[include, j]
            if np.ptp(a) > 0 and np.ptp(b) > 0:
                matrix[i, j] = matrix[j, i] = np.corrcoef(a, b)[0, 1]
    return matrix, overlap


def _pca(values, available):
    import numpy as np

    complete = np.flatnonzero(available.all(axis=1))
    data = values[complete].T
    centered = data - data.mean(axis=0)
    keep = np.any(data != data[:1], axis=0)
    indices = complete[keep]
    if values.shape[1] < 3 or len(indices) < 3:
        return None, [], indices, len(complete)
    vectors, singular, axes = np.linalg.svd(centered[:, keep], full_matrices=False)
    if singular[1] <= singular[0] * max(centered.shape) * np.finfo(float).eps:
        return None, [], indices, len(complete)
    signs = np.sign(axes[np.arange(2), np.argmax(np.abs(axes[:2]), axis=1)])
    coordinates = vectors[:, :2] * singular[:2] * signs
    relative = singular / singular[0]
    variance = (relative[:2] ** 2 / (relative ** 2).sum()).tolist()
    return coordinates, variance, indices, len(complete)


def _csv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        output = csv.writer(stream)
        output.writerow(header)
        output.writerows(rows)


def _write_matrices(directory, samples, correlation, overlap):
    _csv(directory / "sample-correlation.csv", ["sample_id", *samples],
         ([name, *(float(x) if math.isfinite(x) else "" for x in row)] for name, row in zip(samples, correlation)))
    _csv(directory / "shared-proteins.csv", ["sample_id", *samples],
         ([name, *row] for name, row in zip(samples, overlap)))


def _plot(directory, values, sample_rows, correlation, coordinates, variance):
    import numpy as np
    from matplotlib import colormaps
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    from matplotlib.colors import to_rgba
    figure = Figure(figsize=(7.2, 5.65), layout="constrained")
    FigureCanvasAgg(figure)
    missing, distribution, similarity, pca = figure.subplots(2, 2).ravel()
    n = len(sample_rows)
    ticks = np.arange(1, n + 1)
    labels = [f"S{i}" for i in ticks]
    groups = sorted({row[1] for row in sample_rows})
    palette = dict(zip(groups, CATEGORIES))
    colors = [palette[row[1]] for row in sample_rows]
    shapes = ("o", "s", "^", "D", "v", "P", "X", "h", "<", ">", "p", "*")
    markers = dict(zip(groups, shapes))
    rates = [100 * row[4] for row in sample_rows]
    upper = max(5, max(rates) * 1.22)
    missing.vlines(ticks, 0, rates, color=colors, linewidth=2.2 if n <= 12 else 1.15)
    for x, y, row, color in zip(ticks, rates, sample_rows, colors):
        missing.scatter(x, y, s=40 if n <= 12 else 16, color=color, marker=markers[row[1]],
                        zorder=3, edgecolors="white", linewidths=.55)
        if n <= 8:
            missing.annotate(f"{y:.1f}%", (x, y), xytext=(0, 6), textcoords="offset points",
                             ha="center", color=color, fontsize=7, fontweight="semibold")
    missing.set(title="Missing protein measurements", ylabel="Missing values (%)",
                ylim=(-.035 * upper, upper), xlim=(.5, n + .5))
    boxes = [col[np.isfinite(col)] for col in values.T]
    small = sum(map(len, boxes)) <= 250
    artists = distribution.boxplot(boxes, tick_labels=labels, showfliers=not small, patch_artist=True,
                                   widths=.52, medianprops={"color": INK, "linewidth": 1.6},
                                   flierprops={"markersize": 1.5, "markeredgewidth": .35, "alpha": .55})
    for i, (tick, observed, color) in enumerate(zip(ticks, boxes, colors)):
        artists["boxes"][i].set(facecolor=to_rgba(color, .22), edgecolor=color, linewidth=1)
        for key in ("whiskers", "caps"):
            for line in artists[key][2*i:2*i+2]:
                line.set_color(color)
        if small:
            offset = ((np.arange(len(observed)) * 53 % 101) / 100 - .5) * .37
            distribution.scatter(tick + offset, observed, color=color, edgecolors="white",
                                 linewidths=.4, s=19 if n <= 12 else 8, zorder=3)
    distribution.set(title="Observed protein abundance", ylabel="Log₂ abundance")
    step = max(1, (n + 15) // 16)
    for axis in (missing, distribution):
        axis.set(xticks=ticks[::step], xticklabels=labels[::step])
        axis.tick_params(axis="x", labelrotation=55 if n > 9 else 0)
        axis.grid(axis="y")
    valid_r = correlation[np.isfinite(correlation)]
    positive = valid_r.size > 0 and valid_r.min() > .5
    floor = min(.9, math.floor(10 * valid_r.min()) / 10) if positive else -1
    cmap = colormaps["Blues" if positive else "RdBu_r"].with_extremes(bad="#e2e5e7")
    heat = similarity.imshow(np.ma.masked_invalid(correlation), vmin=floor, vmax=1, interpolation="nearest",
                             cmap=cmap)
    similarity.set(title="Pairwise Pearson correlation", xticks=range(0, n, step), xticklabels=labels[::step],
                   yticks=range(0, n, step), yticklabels=labels[::step])
    similarity.tick_params(axis="both", length=0)
    similarity.tick_params(axis="x", labelrotation=55 if n > 9 else 0)
    if n <= 8:
        for i, j in np.ndindex((n, n)):
            r = correlation[i, j]
            red, green, blue, _ = cmap(heat.norm(r))
            dark = .213 * red + .715 * green + .072 * blue < .50
            digits = 3 if positive and n <= 6 else 2
            similarity.text(j, i, f"{r:.{digits}f}" if np.isfinite(r) else "NA", ha="center", va="center",
                            color="white" if dark else INK, fontsize=7 if n <= 6 else 6)
        similarity.set_xticks(np.arange(.5, n - 1), minor=True)
        similarity.set_yticks(np.arange(.5, n - 1), minor=True)
        similarity.tick_params(which="minor", length=0)
        similarity.grid(which="minor", color="white", linewidth=.8)
    bar = figure.colorbar(heat, ax=similarity, label="Pearson r", shrink=.84, pad=.05, ticks=np.linspace(floor, 1, 6 if positive else 5))
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=7, length=2)
    pca.set_title("PCA of complete proteins")
    if coordinates is not None:
        for g, name in enumerate(groups):
            selected = [i for i, row in enumerate(sample_rows) if row[1] == name]
            label = name if len(name) <= 12 else f"G{g + 1} · {name[:6]}…"
            pca.scatter(*coordinates[selected].T, color=palette[name], marker=markers[name], label=label,
                        edgecolors="white", linewidths=.65, s=54, zorder=3)
        pca.margins(.18)
        pca.set(xlabel=f"PC1 ({variance[0]:.1%})", ylabel=f"PC2 ({variance[1]:.1%})")
        pca.axhline(0, color="#96a4b3", linewidth=.65, linestyle="--")
        pca.axvline(0, color="#96a4b3", linewidth=.65, linestyle="--")
    else:
        for name in groups:
            pca.scatter([], [], color=palette[name], marker=markers[name], label=name[:12])
        pca.text(.5, .5, "Insufficient complete observations for two PCs", ha="center", va="center", transform=pca.transAxes)
        pca.set_axis_off()
    pca.legend(loc="upper center", bbox_to_anchor=(.5, -.23), frameon=False, fontsize=7, ncols=min(3, len(groups)),
               handletextpad=.2, columnspacing=.65, markerscale=.85)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")


def _report(directory, record, rows):
    summary = record["summary"]
    image = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    table = "".join(f"<tr><th>S{i}</th><td>{escape(sample)}</td><td>{escape(group)}</td>"
                    f"<td>{measured}</td><td>{missing}</td><td>{rate:.1%}</td></tr>"
                    for i, (sample, group, measured, missing, rate, _) in enumerate(rows, 1))
    variance = record["pca"]["explained_variance_ratio"]
    pca = (f"PC1 和 PC2 的解释方差分别为 {variance[0]:.1%} 和 {variance[1]:.1%}。"
           if variance else "样本数、完整可变蛋白数或矩阵秩不足，未绘制两个主成分。")
    links = "".join(f'<li><a href="{url}">{label}</a></li>' for label, url in SOURCES.items())
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:980px;padding:0 16px;color:#192e3a}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{padding:.35rem .65rem;text-align:left;border-bottom:1px solid #ccd4dd}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><p>{summary["samples"]} 个样本，{summary["proteins"]} 个蛋白条目。
全部样本均有观测的蛋白有 {summary["complete_proteins"]} 个。总体缺失率 {summary["missing_fraction"]:.1%}。</p>
<p>{SCALE[record["scale"]]}。强度分布和相关性基于观测值。Pearson 相关至少要求 3 个共同观测的蛋白及非恒定强度。
样本对可能使用不同蛋白集合，共同观测数见归档。PCA 用完整观测且非恒定的蛋白，按蛋白中心化。{pca}</p>
<img alt="按样本的缺失率、强度箱图、相关矩阵和 PCA" src="data:image/png;base64,{image}">
<h2>逐样本质控</h2><table><thead><tr><th>图例</th><th>样本</th><th>分组</th><th>观测蛋白</th>
<th>缺失蛋白</th><th>缺失率</th></tr></thead><tbody>{table}</tbody></table>
<p>低丰度或某些样本特异的蛋白可能更常缺失。请结合缺失率解读 PCA 和样本相关性。</p>
<h2>方法参考</h2><ul>{links}</ul></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, scale):
    import numpy as np

    progress(10, "正在读取蛋白丰度及样本分组。")
    if mode == "demo":
        raw, groups_file = DEMO, DEMO_GROUPS
    else:
        with (directory / "protein.tsv").open("rb") as stream:
            raw = stream.read(MAX_TABLE_BYTES + 1)
        path = directory / "protein-groups.tsv"
        groups_file = None
        if path.is_file():
            with path.open("rb") as stream:
                groups_file = stream.read(MAX_GROUP_BYTES + 1)
    samples, proteins, values = _read(raw, scale)
    groups = _groups(groups_file, samples)
    available = np.isfinite(values)
    if not available.any():
        raise expression.ExpressionError("丰度表没有有效的观测值，请核对输入尺度和缺失编码。")
    n_samples, n_proteins = len(samples), len(proteins)
    metrics = []
    for sample, group, col in zip(samples, groups, values.T):
        observed = col[np.isfinite(col)]
        missing = n_proteins - len(observed)
        metrics.append((sample, group, len(observed), missing, missing / n_proteins,
                        float(np.median(observed)) if len(observed) else None))
    _csv(directory / "sample-qc.csv", ["sample_id", "group", "observed_proteins", "missing_proteins",
                                       "missing_fraction", "median_log2_abundance"], metrics)
    _csv(directory / "protein-qc.csv", ["protein_id", "observed_samples", "missing_fraction"],
         ([protein, int(n), 1 - n / n_samples] for protein, n in zip(proteins, available.sum(axis=1))))
    progress(35, "正在计算共同观测相关性和样本 PCA。")
    correlation, overlap = _correlations(values, available)
    _write_matrices(directory, samples, correlation, overlap)
    coordinates, variance, indices, complete = _pca(values, available)
    optional = []
    if coordinates is not None:
        _csv(directory / "pca.csv", ["sample_id", "group", "PC1", "PC2"],
             ([sample, group, *point] for sample, group, point in zip(samples, groups, coordinates)))
        _csv(directory / "pca-proteins.csv", ["protein_id"], ([proteins[i]] for i in indices))
        optional = ["pca.csv", "pca-proteins.csv"]
    progress(70, "正在绘制质控报告并写入结果包。")
    _plot(directory, values, metrics, correlation, coordinates, variance)
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(), "scale": scale,
              "missing_tokens": ["", "NA", "NaN"], "zero_is_missing": scale == "linear",
              "source_sha256": {"protein": sha256(raw).hexdigest(),
                                "groups": sha256(groups_file).hexdigest() if groups_file is not None else None},
              "pca": {"explained_variance_ratio": variance, "candidate_proteins": len(indices),
                      "used_proteins": len(indices) if coordinates is not None else 0, "centered": True},
              "summary": {"samples": n_samples, "groups": len(set(groups)), "proteins": n_proteins,
                          "complete_proteins": complete, "missing_fraction": float(1 - available.mean())},
              "versions": {name: version(name) for name in ("numpy", "matplotlib")}, "citations": SOURCES}
    write_record(directory, record)
    _report(directory, record, metrics)
    with ZipFile(directory / "proteomics.zip", "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "plot.png", "figure.svg", "run.json", "sample-qc.csv", "protein-qc.csv",
                     "sample-correlation.csv", "shared-proteins.csv", *optional):
            archive.write(directory / name, name)
    return list(OUTPUTS)
