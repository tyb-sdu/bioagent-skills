"""Summarize community composition and diversity from existing abundance tables."""

import base64
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import version
from io import StringIO
from math import isfinite
import re
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .public_source import write_record
else:
    from public_source import write_record


WORKFLOW_ID = "microbiome-community-overview"
TITLE = "微生物组组成与多样性分析"
DEFAULT_REQUEST = "演示微生物组组成、α 和 β 多样性"
INPUT_NAME, GROUPS_NAME = "abundance.txt", "sample-groups.txt"
ALPHA_CSV, BETA_CSV, ARCHIVE = "alpha-diversity.csv", "bray-curtis.csv", "microbiome.zip"
OUTPUTS = ("report.html", "plot.png", ALPHA_CSV, BETA_CSV, ARCHIVE, "run.json")
MAX_TABLE_BYTES, MAX_GROUP_BYTES, MAX_MCP_BYTES = 4 * 1024 * 1024, 16 * 1024, 512 * 1024
MAX_SAMPLES, MAX_TAXA, MAX_VALUES, MAX_GROUPS = 128, 20_000, 500_000, 8
TOP_TAXA, MIN_PERMUTATION_GROUP, PERMUTATIONS, SEED = 8, 3, 999, 42
SUMMARY_FIELDS = ("samples", "taxa", "observed_taxa", "groups")
TEST_STATUS = {
    "descriptive": "组间报告为描述性概览。",
    "too_few_samples": "全局置换检验至少需要每组 3 个独立样本。",
    "identical_compositions": "所有样本的组成相同，组间检验无可用变异。",
    "tested": "已完成全局 PERMANOVA。",
    "zero_within_group_distance": "组内距离在数值精度内为零。已计算置换 p 值。",
}
SAMPLE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,63}")
GROUP = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,31}")
NUMBER = re.compile(r"[+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
SOURCES = {
    "Shannon diversity": "https://scikit.bio/docs/latest/generated/skbio.diversity.alpha.shannon.html",
    "Bray–Curtis distance": "https://docs.scipy.org/doc/scipy/reference/generated/scipy.spatial.distance.braycurtis.html",
    "Principal coordinate analysis": "https://scikit.bio/docs/latest/generated/skbio.stats.ordination.pcoa.html",
    "PERMANOVA": "https://scikit.bio/docs/latest/generated/skbio.stats.distance.permanova.html",
}
METHOD = ("按样本归一化为相对丰度，汇总物种组成、观测物种数和 Shannon 指数，"
          "计算 Bray–Curtis 距离、PCoA 及组内和组间距离。")
LIMITATIONS = ("请使用同一分类层级、检测口径可比较的丰度表。观测物种数与测序深度和检出阈值有关。"
               "全局置换检验适用于独立且可交换的样本，结果也受组内离散度影响。")
DEMO = b"""species_id\tA1\tB1\tA2\tB2\tA3\tB3\tA4\tB4
Taxon_A\t75\t4\t70\t5\t80\t3\t77\t8
Taxon_B\t5\t80\t7\t73\t4\t80\t5\t68
Taxon_C\t20\t14\t18\t17\t16\t12\t15\t16
Taxon_D\t0\t2\t5\t5\t0\t5\t3\t8
Taxon_E\t0\t0\t0\t0\t0\t0\t0\t0
"""
DEMO_GROUPS = b"""sample_id\tgroup
A1\tGroup-A
A2\tGroup-A
A3\tGroup-A
A4\tGroup-A
B1\tGroup-B
B2\tGroup-B
B3\tGroup-B
B4\tGroup-B
"""


class MicrobiomeError(ValueError):
    """Invalid abundance or group input."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "SciPy", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "abundance-table"], "description": METHOD}]


def require_analysis_dependencies():
    try:
        import matplotlib
        import numpy
        from scipy.spatial.distance import pdist, squareform
        from scipy.special import xlogy
    except (ImportError, OSError) as error:
        raise MicrobiomeError('计算主机缺少微生物组分析依赖。请安装 ".[expression,study]"。') from error


def _rows(raw, limit):
    if not isinstance(raw, bytes) or not 0 < len(raw) <= limit:
        raise MicrobiomeError(f"输入表须非空且不超过 {limit:,} 字节。")
    try:
        stream = StringIO(raw.decode("utf-8-sig"), newline="")
        delimiter = "\t" if "\t" in stream.readline() else ","
        stream.seek(0)
        yield from csv.reader(stream, delimiter=delimiter, strict=True)
    except (UnicodeError, csv.Error) as error:
        raise MicrobiomeError("请使用结构有效的 UTF-8 CSV 或 TSV。") from error


def _samples(rows):
    first = next(rows, [])
    keys = first[1:]
    if (first[:1] not in (["species_id"], ["taxon_id"], ["feature_id"]) or not 2 <= len(keys) <= MAX_SAMPLES
            or len(set(keys)) != len(keys) or any(not SAMPLE.fullmatch(name) for name in keys)):
        raise MicrobiomeError("首列须为 species_id、taxon_id 或 feature_id，随后是 2 至 128 个唯一的样本编码。")
    return keys


def _groups(raw, samples):
    rows = _rows(raw, MAX_GROUP_BYTES)
    if next(rows, []) != ["sample_id", "group"]:
        raise MicrobiomeError("分组表须包含 sample_id、group 两列。")
    mapped = {}
    for row in rows:
        if len(row) != 2 or row[0] in mapped or not GROUP.fullmatch(row[1]):
            raise MicrobiomeError("分组表的样本编号须唯一，组名须为最长 32 字符的编码。")
        mapped[row[0]] = row[1]
    if mapped.keys() != set(samples) or not 2 <= len(set(mapped.values())) <= MAX_GROUPS:
        raise MicrobiomeError("分组表须与丰度表的样本列一一对应，支持 2 至 8 组。")
    return [mapped[name] for name in samples]


def prepare_plan(request, *, table=None, groups=None, permanova=None):
    if (table is None) != (groups is None):
        raise MicrobiomeError("请同时提供物种丰度表和样本分组表。")
    demo = table is None
    if permanova is None:
        permanova = demo
    if type(permanova) is not bool:
        raise MicrobiomeError("PERMANOVA 设置须为布尔值。")
    samples = _samples(_rows(DEMO if demo else table, MAX_TABLE_BYTES))
    labels = _groups(DEMO_GROUPS if demo else groups, samples)
    label = "内置合成丰度表" if demo else "上传的物种丰度与分组表"
    test = "选择了全局 PERMANOVA，每组至少 3 个独立样本时进行检验。" if permanova else "组间差异提供描述性汇总。"
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "SciPy", "request": request,
            "input_mode": "demo" if demo else "abundance-table", "outputs": list(OUTPUTS),
            "permanova": permanova, "input_summary": f"{label} · {len(samples)} 个样本 · {len(set(labels))} 组",
            "method": METHOD + test, "limitations": LIMITATIONS, "compute": "计算主机 CPU"}


def _value(raw, lineno):
    token = raw.strip()
    if len(token) <= 48 and NUMBER.fullmatch(token):
        value = float(token)
        if isfinite(value) and (1e-100 <= value <= 1e100
                               or value == 0 and not any(c in "123456789" for c in token.lower().split("e")[0])):
            return value
    raise MicrobiomeError(f"第 {lineno} 行含无效丰度。请填写非负数，用 0 表示未检出。")


def _abundance(raw):
    import numpy as np

    rows = _rows(raw, MAX_TABLE_BYTES)
    samples = _samples(rows)
    features, values = [], []
    seen = set()
    maximum = min(MAX_TAXA, MAX_VALUES // len(samples))
    for lineno, row in enumerate(rows, 2):
        if len(features) >= maximum:
            raise MicrobiomeError("丰度表超过 20,000 个物种或 500,000 个数值。")
        if len(row) != len(samples) + 1:
            raise MicrobiomeError(f"第 {lineno} 行与表头列数不一致。")
        name = " ".join(row[0].split())
        if not name or len(name) > 256 or not name.isprintable() or name in seen:
            raise MicrobiomeError(f"第 {lineno} 行的物种名称无效或重复。")
        seen.add(name)
        features.append(name)
        values.append([_value(cell, lineno) for cell in row[1:]])
    if not values:
        raise MicrobiomeError("丰度表没有物种记录。")
    matrix = np.asarray(values, dtype=float).T
    totals = matrix.sum(axis=1)
    empty = [sample for sample, total in zip(samples, totals) if total == 0]
    if empty:
        raise MicrobiomeError("以下样本总丰度为零，请核对后重新提交。" + "、".join(empty[:5]))
    observed = (matrix > 0).any(axis=0)
    taxa = [name for name, present in zip(features, observed) if present]
    return samples, taxa, matrix[:, observed] / totals[:, None], totals, len(features)


def _pcoa(distances):
    import numpy as np

    squared = distances ** 2
    means = squared.mean(axis=0)
    center = -.5 * (squared - means[:, None] - means[None, :] + squared.mean())
    eigenvalues, vectors = np.linalg.eigh(center)
    tolerance = np.abs(eigenvalues).max() * 1e-10
    indices = np.flatnonzero(eigenvalues > tolerance)[::-1]
    positive = float(eigenvalues[indices].sum())
    negative = float(-eigenvalues[eigenvalues < -tolerance].sum())
    shown = indices[:2]
    points = np.zeros((len(distances), 2))
    points[:, :len(shown)] = vectors[:, shown] * np.sqrt(eigenvalues[shown])
    for axis in range(len(shown)):
        if points[np.abs(points[:, axis]).argmax(), axis] < 0:
            points[:, axis] *= -1
    return points, {"positive_axes": len(indices), "axis_positive_inertia_fractions": [float(eigenvalues[i] / positive) for i in shown],
                    "negative_to_positive_inertia_ratio": negative / positive if positive else None}


def _permanova(distances, codes, sizes, requested):
    import numpy as np

    result = {"status": "descriptive", "pseudo_f": None, "r_squared": None, "p_value": None, "permutations": 0}
    if not requested:
        return result
    if min(sizes) < MIN_PERMUTATION_GROUP:
        return {**result, "status": "too_few_samples"}
    squared = distances ** 2
    n, k = len(distances), len(sizes)
    total = float(squared.sum() / (2 * n))
    if total == 0:
        return {**result, "status": "identical_compositions"}

    def within(labels):
        indexes = [np.flatnonzero(labels == group) for group in range(k)]
        return float(sum(squared[np.ix_(members, members)].sum() / (2 * len(members)) for members in indexes))

    residual = within(codes)
    between = total - residual
    rng = np.random.default_rng(SEED)
    limit = residual + total * 1e-12
    exceedances = sum(within(rng.permutation(codes)) <= limit for _ in range(PERMUTATIONS))
    pseudo_f = (between / (k - 1)) / (residual / (n - k)) if residual > total * 1e-14 else None
    return {"status": "tested" if pseudo_f is not None else "zero_within_group_distance",
            "pseudo_f": pseudo_f, "r_squared": between / total, "p_value": (1 + exceedances) / (PERMUTATIONS + 1),
            "permutations": PERMUTATIONS, "seed": SEED}


def _summaries(profiles, taxa, labels, diversity, counts, distances):
    import numpy as np

    groups = sorted(set(labels))
    indexes = [np.flatnonzero(labels == group) for group in groups]
    means = profiles.mean(axis=0)
    order = sorted(range(len(taxa)), key=lambda i: (-means[i], taxa[i]))[:TOP_TAXA]
    names = [taxa[i] for i in order]
    composition = profiles[:, order]
    if len(order) < len(taxa):
        names.append("Other taxa (remaining)")
        composition = np.column_stack((composition, np.maximum(0, 1 - composition.sum(axis=1))))
    averages = np.asarray([composition[members].mean(axis=0) for members in indexes])
    alpha = [(group, len(members), float(np.median(counts[members])), float(np.median(diversity[members])))
             for group, members in zip(groups, indexes)]
    pairs = []
    for a, members in enumerate(indexes):
        for b in range(a, len(groups)):
            block = distances[np.ix_(members, indexes[b])]
            values = block[np.triu_indices(len(members), 1)] if a == b else block.ravel()
            pairs.append((groups[a], groups[b], len(values), float(values.mean()) if len(values) else None))
    return groups, indexes, names, averages, alpha, pairs


def _plot(directory, taxa, composition, groups, indexes, counts, diversity, points, ordination):
    import numpy as np
    from matplotlib import colormaps, rc_context
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator, PercentFormatter

    color = ("#1c7082", "#c46b43", "#587754", "#7a6997", "#c09235", "#4267a1", "#a65575", "#687480")
    figure = Figure(figsize=(12.8, 8.2), layout="constrained")
    FigureCanvasAgg(figure)
    (bars, pcoa), (richness, shannon) = figure.subplots(2, 2)
    positions = range(len(groups))
    short_groups = [name if len(name) <= 20 else name[:18] + "…" for name in groups]
    accumulated = np.zeros(len(groups))
    for i, (taxon, column) in enumerate(zip(taxa, composition.T)):
        name = taxon if len(taxon) <= 29 else taxon[:27] + "…"
        shade = colormaps["tab20"].colors[(2 * i) % 20]
        bars.bar(positions, column, bottom=accumulated, color=shade, width=.72, label=name)
        accumulated += column
    bars.set(title="Mean relative composition by group", ylim=(0, 1))
    bars.yaxis.set_major_formatter(PercentFormatter(1))
    bars.legend(loc="center left", bbox_to_anchor=(1, .5), frameon=False, fontsize=7)
    for axis, values, title in ((richness, counts, "Observed taxa"), (shannon, diversity, "Shannon diversity")):
        for j, members in enumerate(indexes):
            spread = np.linspace(-.16, .16, len(members)) if len(members) > 1 else [0.]
            axis.scatter(j + np.asarray(spread), values[members], s=23, alpha=.72, color=color[j], linewidths=0)
            axis.hlines(np.median(values[members]), j - .23, j + .23, colors=color[j], linewidth=2)
        axis.set_title(title)
    richness.yaxis.set_major_locator(MaxNLocator(integer=True))
    fractions = ordination["axis_positive_inertia_fractions"]
    for axis in (bars, richness, shannon):
        axis.set_xticks(positions, short_groups, rotation=20, ha="right", fontsize=8)
    pcoa.set_title("Bray–Curtis PCoA")
    if fractions:
        for j, members in enumerate(indexes):
            pcoa.scatter(points[members, 0], points[members, 1], s=25, alpha=.8, color=color[j], label=short_groups[j])
        pcoa.set(xlabel=f"Axis 1 ({fractions[0]:.1%})",
                 ylabel=f"Axis 2 ({fractions[1]:.1%})" if len(fractions) > 1 else "One positive axis")
        pcoa.legend(loc="best", frameon=False, fontsize=7)
    else:
        pcoa.text(.5, .5, "No positive axes", ha="center", va="center", transform=pcoa.transAxes)
        pcoa.set(xticks=[], yticks=[])
    for axis in (bars, pcoa, richness, shannon):
        axis.grid(axis="y", alpha=.18)
        axis.set_axisbelow(True)
    figure.savefig(directory / "plot.png", dpi=165)
    with rc_context({"svg.fonttype": "none"}):
        figure.savefig(directory / "figure.svg")


def _csv(directory, name, header, rows):
    with (directory / name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def _taxon_cell(value):
    return "'" + value if value.startswith(("=", "+", "-", "@")) else value


def _report(directory, record, alpha):
    summary, stats, pcoa = record["summary"], record["permanova"], record["pcoa"]
    chart = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    rows = "".join(f"<tr><th>{escape(label)}</th><td>{n}</td><td>{rich:g}</td><td>{shannon:.3f}</td></tr>"
                   for label, n, rich, shannon in alpha)
    test = TEST_STATUS[stats["status"]]
    if stats["p_value"] is not None:
        statistic = f"pseudo-F {stats['pseudo_f']:.4g}，" if stats["pseudo_f"] is not None else ""
        test += f"{statistic}R² {stats['r_squared']:.3f}，置换 p 值 {stats['p_value']:.3g}（{stats['permutations']} 次）。"
    inertia = pcoa["negative_to_positive_inertia_ratio"]
    quality = f"负惯量与正惯量之比为 {inertia:.1%}。" if inertia is not None else "当前距离矩阵无可用正特征轴。"
    links = "".join(f'<li><a href="{url}">{label}</a></li>' for label, url in SOURCES.items())
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:1060px;padding:0 16px;color:#192e3a}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{text-align:left;padding:.32rem .7rem;border-bottom:1px solid #ccd4dd}}</style>
<h1>{TITLE}</h1><p>{summary["samples"]} 个样本、{summary["groups"]} 组。
输入的 {summary["taxa"]} 个物种中有 {summary["observed_taxa"]} 个至少在一个样本有观测。</p>
<img alt="相对丰度组成、Bray–Curtis PCoA、观测物种数和 Shannon 指数" src="data:image/png;base64,{chart}">
<h2>组间概览</h2><table><thead><tr><th>分组</th><th>样本数</th><th>观测物种数中位数</th>
<th>Shannon 中位数</th></tr></thead><tbody>{rows}</tbody></table>
<p>{test}组内与组间平均距离见归档。PCoA 坐标轴占比以正惯量为分母。{quality}</p>
<p>组成图展示平均相对丰度最高的至多 {TOP_TAXA} 个物种及其余物种合计。{LIMITATIONS}</p>
<h2>参考资料</h2><ul>{links}</ul></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, permanova):
    import numpy as np
    from scipy.spatial.distance import pdist, squareform
    from scipy.special import xlogy

    progress(10, "正在读取物种丰度与样本分组。")
    if mode == "demo":
        raw, metadata = DEMO, DEMO_GROUPS
    else:
        with (directory / INPUT_NAME).open("rb") as stream:
            raw = stream.read(MAX_TABLE_BYTES + 1)
        with (directory / GROUPS_NAME).open("rb") as stream:
            metadata = stream.read(MAX_GROUP_BYTES + 1)
    samples, taxa, profiles, totals, n_taxa = _abundance(raw)
    labels = np.asarray(_groups(metadata, samples))
    group_names, codes = np.unique(labels, return_inverse=True)
    sizes = np.bincount(codes)
    progress(35, "正在计算 α 多样性、Bray–Curtis 距离和 PCoA。")
    counts = (profiles > 0).sum(axis=1)
    diversity = np.maximum(0, -xlogy(profiles, profiles).sum(axis=1))
    distances = squareform(pdist(profiles, metric="braycurtis"))
    points, ordination = _pcoa(distances)
    progress(54, "正在汇总组内与组间距离。")
    test = _permanova(distances, codes, sizes, permanova)
    groups, indexes, shown_taxa, composition, alpha, pairs = _summaries(profiles, taxa, labels, diversity, counts, distances)
    n_axes = len(ordination["axis_positive_inertia_fractions"])
    _csv(directory, ALPHA_CSV, ("sample_id", "group", "input_total", "observed_taxa", "shannon"),
         zip(samples, labels, totals, counts, diversity))
    _csv(directory, BETA_CSV, ("sample_id", *samples), ((sample, *row) for sample, row in zip(samples, distances)))
    _csv(directory, "pcoa.csv", ("sample_id", "group", "axis_1", "axis_2"),
         ((sample, label, *(list(point[:n_axes]) + [None] * (2 - n_axes)))
          for sample, label, point in zip(samples, labels, points)))
    _csv(directory, "group-alpha.csv", ("group", "samples", "median_observed_taxa", "median_shannon"), alpha)
    _csv(directory, "group-distances.csv", ("group_a", "group_b", "sample_pairs", "mean_bray_curtis"), pairs)
    _csv(directory, "group-composition.csv", ("taxon", "type", *groups),
         ((_taxon_cell(taxon), "other" if i == TOP_TAXA else "observed", *column)
          for i, (taxon, column) in enumerate(zip(shown_taxa, composition.T))))
    progress(76, "正在生成组成图和多样性报告。")
    _plot(directory, shown_taxa, composition, groups, indexes, counts, diversity, points, ordination)
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
              "summary": {"samples": len(samples), "taxa": n_taxa, "observed_taxa": len(taxa), "groups": len(group_names)},
              "pcoa": ordination, "permanova": test,
              "methods": {"relative_abundance": "sample_total_scaling", "shannon_log_base": "natural", "beta": "bray_curtis"},
              "source_sha256": {"abundance": sha256(raw).hexdigest(), "groups": sha256(metadata).hexdigest()},
              "versions": {name: version(name) for name in ("numpy", "scipy", "matplotlib")}, "citations": SOURCES}
    write_record(directory, record)
    _report(directory, record, alpha)
    with ZipFile(directory / ARCHIVE, "w", compression=ZIP_DEFLATED) as archive:
        for name in (*OUTPUTS[:4], "run.json", "figure.svg", "pcoa.csv", "group-alpha.csv",
                     "group-distances.csv", "group-composition.csv"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
