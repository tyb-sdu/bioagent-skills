"""Spatial expression maps and section-wise global Moran tests."""

import base64
from collections import defaultdict
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import version
import math
import re
import shutil
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from . import singlecell, spatial
    from .public_source import write_record
    from .singlecell_input import SingleCellError, read_h5ad
else:
    from figure_export import REPORT_STYLE, save_figure
    import singlecell
    import spatial
    from public_source import write_record
    from singlecell_input import SingleCellError, read_h5ad


WORKFLOW_ID = "human-spatial-expression"
TITLE = "空间基因表达与空间变异基因"
DEFAULT_REQUEST = "绘制空间基因表达图并筛查空间变异基因"
INPUT_NAME = spatial.INPUT_NAME
MAX_UPLOAD_BYTES = spatial.MAX_SPATIAL_UPLOAD_BYTES
OUTPUTS = ("report.html", "plot.png", "spatial-genes.csv", "spot-expression.csv", "run.json", "spatial-expression.zip")
MAX_MAP_GENES, AUTO_MAP_GENES = 6, 3
MIN_CONNECTED, MIN_DETECTED, MIN_FRACTION = 20, 10, .05
NEIGHBORS, RADIUS_FACTOR = 6, 1.5
CHUNK_GENES, ALPHA = 64, .05
PERMUTATIONS, SEED = 999, 31709
GENE_QUERY = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:+\-]{0,95}")
METHOD = "按切片绘制表达图并用 Moran’s I 筛查正向空间自相关。预先指定的合格基因另做 999 次位置置换。"
LIMITS = "适用于有组织内点位坐标的原始计数。统计结果是单切片探索性候选，不推断处理组或供体间效应。"
SOURCES = {**spatial.SOURCES, "Squidpy 空间组学方法": "https://doi.org/10.1038/s41592-021-01358-2",
           "Phipson & Smyth · permutation p values": "https://doi.org/10.2202/1544-6115.1585",
           "PySAL Moran’s I 随机化矩": "https://pysal.org/esda/stable/user-guide/global_morans_i.html"}
STAT_FIELDS = ("section", "gene_index", "gene_id", "gene_symbol", "connected_spots", "detected_spots",
               "moran_i", "null_expected_i", "randomization_z", "p_positive", "fdr_bh")


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "SciPy / Matplotlib", "input_modes": ["demo", "h5ad"],
             "outputs": list(OUTPUTS), "description": METHOD}]


require_analysis_dependencies = spatial.require_analysis_dependencies


def prepare_plan(request, *, upload=None, options=None):
    options = {} if options is None else options
    if not isinstance(options, dict):
        raise SingleCellError("空间表达设置无效。")
    demo = upload is None
    genes = options.get("genes", [])
    if (not isinstance(genes, list) or len(genes) > MAX_MAP_GENES
            or any(not isinstance(gene, str) or not GENE_QUERY.fullmatch(gene) for gene in genes)
            or len({gene.upper() for gene in genes}) != len(genes)):
        raise SingleCellError("请提供至多 6 个不重复的有效基因 ID 或符号。")
    settings = {key: value for key, value in options.items() if key != "genes"}
    if demo and settings:
        raise SingleCellError("教学切片使用固定的坐标和质控参数。")
    qc = spatial.prepare_plan(request, upload=upload, options=None if demo else settings)["spatial"]
    label = "合成切片" if demo else f"H5AD · {qc['counts_source']} · {qc['sample_column']}"
    chosen = "、".join(genes) if genes else "自动绘制排名靠前的基因"
    return {"id": WORKFLOW_ID, "title": TITLE, "request": request, "engine": "SciPy / Matplotlib",
            "input_mode": "demo" if demo else "h5ad", "input_summary": f"{label} · {chosen}",
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU", "outputs": list(OUTPUTS),
            "settings": {"qc": qc, "genes": genes}}


def _demo():
    import numpy as np
    from scipy.sparse import csr_matrix

    rng = np.random.default_rng(381)
    row, col = np.indices((8, 10))
    xy = np.column_stack(((col + .5 * (row % 2)).ravel(), (row * .866).ravel()))
    samples = np.repeat(["S01", "S02"], len(xy))
    matrix = rng.poisson(5, (len(samples), 32))
    # Smooth gradients in two distinct geometries; null features are not spatially patterned.
    matrix[:, 1] += np.tile(col.ravel(), 2) * 12
    matrix[:, 2] += np.concatenate((row.ravel(), row[::-1].ravel())) * 15
    matrix[0] = 0
    symbols = np.array(["MT-CO1", "DEMO_X", "DEMO_Y", *(f"DEMO{i:02d}" for i in range(3, 32))])
    return csr_matrix(matrix, dtype=float), samples, symbols == "MT-CO1", np.tile(xy, (2, 1)), symbols, symbols


def _find_genes(queries, ids, symbols):
    keys, names = defaultdict(list), defaultdict(list)
    for index, (gene, symbol) in enumerate(zip(ids, symbols)):
        keys[gene].append(index)
        names[symbol.strip().upper()].append(index)
    selected = []
    for query in queries:
        matches = keys.get(query) or names.get(query.upper(), [])
        if len(matches) != 1:
            detail = "有多个匹配，请指定唯一的 var 索引" if matches else "在 H5AD 中找不到"
            raise SingleCellError(f"基因 {query} {detail}。")
        if matches[0] in selected:
            raise SingleCellError(f"多个查询指向同一个基因 {query}。")
        selected.append(matches[0])
    return selected


def neighbor_graph(xy):
    import numpy as np
    from scipy.sparse import csr_matrix
    from scipy.spatial import cKDTree

    count = len(xy)
    if count < 2:
        return csr_matrix((count, count), dtype=float), None
    k = min(NEIGHBORS, count - 1)
    distances, indices = cKDTree(xy).query(xy, k=k + 1)
    radius = float(np.median(distances[:, 1]) * RADIUS_FACTOR)
    sources = np.repeat(np.arange(count), k)
    candidates = indices[:, 1:].ravel()
    keep = distances[:, 1:].ravel() <= radius
    graph = csr_matrix((np.ones(int(keep.sum())), (sources[keep], candidates[keep])), shape=(count, count))
    return graph.maximum(graph.T).tocsr(), radius


def moran_statistics(matrix, graph):
    """Moran's I and the exact mean/variance of its random-label null."""
    import numpy as np

    n = float(graph.shape[0])
    s0 = float(graph.sum())
    degree = np.asarray(graph.sum(axis=1)).ravel()
    s1 = float(2 * graph.multiply(graph).sum())
    s2 = float(4 * np.dot(degree, degree))
    expected = -1 / (n - 1)
    centered = matrix - matrix.mean(axis=0)
    squares = centered ** 2
    energy = squares.sum(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        observed = n / s0 * np.einsum("ij,ij->j", centered, graph @ centered) / energy
        kurtosis = n * np.einsum("ij,ij->j", squares, squares) / energy ** 2
        a = n * ((n*n - 3*n + 3) * s1 - n * s2 + 3 * s0*s0)
        b = kurtosis * ((n*n - n) * s1 - 2*n*s2 + 6*s0*s0)
        variance = (a - b) / ((n-1)*(n-2)*(n-3)*s0*s0) - expected**2
    variance = np.where(variance > 0, variance, np.nan)
    return observed, expected, variance


def _permutation_tail(values, graph, seed):
    """Right tail on a fixed graph. Permutation preserves column means and energies."""
    import numpy as np

    centered = values - values.mean(axis=0)
    def numerator(x):
        return np.einsum("ij,ij->j", x, graph @ x)
    observed = numerator(centered)
    # Count ties conservatively even if floating-point reduction order changes.
    tolerance = 1e-12 * numerator(np.abs(centered))
    rng = np.random.default_rng(seed)
    hits = np.zeros(len(observed), dtype=int)
    for _ in range(PERMUTATIONS):
        hits += numerator(centered[rng.permutation(len(centered))]) >= observed - tolerance
    return hits, (hits + 1) / (PERMUTATIONS + 1)


def _test_section(normalized, xy, mt, requested=(), seed=SEED):
    import numpy as np
    from scipy.stats import false_discovery_control, norm

    graph, radius = neighbor_graph(xy)
    linked = graph.getnnz(axis=1) > 0
    n = int(linked.sum())
    record = {"retained": graph.shape[0], "connected": n, "edges": graph.nnz // 2, "radius": radius,
              "tested": 0, "significant": 0, "status": "too_few_connected_spots"}
    if n < MIN_CONNECTED:
        return record, [], {}
    cells = normalized[linked].tocsc()
    graph = graph[linked][:, linked]
    detections = cells.getnnz(axis=0)
    selected = np.flatnonzero((detections >= max(MIN_DETECTED, math.ceil(MIN_FRACTION * n))) & ~mt)
    rows = []
    for start in range(0, len(selected), CHUNK_GENES):
        columns = selected[start:start + CHUNK_GENES]
        values = cells[:, columns].toarray()
        observed, expected, null = moran_statistics(values, graph)
        z = (observed - expected) / np.sqrt(null)
        p = norm.sf(z)
        typed = np.isfinite(z) & (np.ptp(values, axis=0) > 0)
        rows.extend((int(gene), int(detections[gene]), float(i), expected, float(score), float(probability))
                    for gene, i, score, probability, valid in zip(columns, observed, z, p, typed) if valid)
    if not rows:
        return {**record, "status": "no_eligible_genes"}, [], {}
    q = false_discovery_control([row[-1] for row in rows], method="bh")
    results = sorted(((*row, float(fdr)) for row, fdr in zip(rows, q)), key=lambda row: (row[-1], -row[2], row[0]))
    checks = {}
    if requested:
        index = {row[0]: row for row in results}
        columns = [j for j in requested if j in index]
        if columns:
            hits, p = _permutation_tail(cells[:, columns].toarray(), graph, seed)
            adjusted = false_discovery_control(p, method="bh")
            for j, h, pv, qv in zip(columns, hits, p, adjusted):
                checks[j] = (index[j][2], index[j][-1], int(h), float(pv), float(qv))
    return {**record, "tested": len(results), "significant": sum(row[-1] <= ALPHA for row in results),
            "status": "tested"}, results, checks


def _csv_cell(value):
    return "'" + value if value.lstrip().startswith(("=", "-", "+", "@")) or value.startswith(("\t", "\n", "\r")) else value


def _draw(directory, index, label, coords, retained, maps, values, maxima, y_axis):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    columns = min(3, max(1, len(maps)))
    rows = max(1, math.ceil(len(maps) / columns))
    figure = Figure(figsize=(4.1 * columns, 3.6 * rows + .35), layout="constrained")
    FigureCanvasAgg(figure)
    axes = figure.subplots(rows, columns, squeeze=False).ravel()
    dot = max(3, min(46, 21000 / len(coords)))
    if not maps:
        axes[0].text(.5, .5, "No expression maps were selected", ha="center", transform=axes[0].transAxes)
    for j, axis in enumerate(axes):
        if j < len(maps):
            if (~retained).any():
                axis.scatter(*coords[~retained].T, color="#d3d8db", s=dot, linewidths=0)
            if retained.any():
                scatter = axis.scatter(*coords[retained].T, c=values[:, j], s=dot, linewidths=0, cmap="viridis",
                                       vmin=0, vmax=maxima[j])
                figure.colorbar(scatter, ax=axis, shrink=.78, label="log1p(counts per 10,000)")
            axis.set_title(maps[j], loc="left", parse_math=False)
            axis.set_aspect("equal", adjustable="box")
            axis.set(xticks=[], yticks=[])
            if y_axis == "down":
                axis.invert_yaxis()
        else:
            axis.set_axis_off()
    figure.suptitle(f"Spatial expression · {label}")
    stem = f"expression-{index:02d}"
    save_figure(figure, directory / f"{stem}.png", directory / f"{stem}.svg")
    return stem


def _report(directory, record, checks):
    rows, figures = [], []
    for section in record["sections"]:
        name = escape(section["section"])
        fields = [name, section["spots"], section["retained"], section["connected"], section["tested"], section["significant"]]
        rows.append("<tr>" + "".join(f"<td>{value}</td>" for value in fields) + "</tr>")
        path = directory / (section["figure"] + ".png")
        png = base64.b64encode(path.read_bytes()).decode("ascii")
        figures.append(f'<h3>{name}</h3><img alt="{name} 的空间表达图" src="data:image/png;base64,{png}">')
    links = "".join(f'<li><a href="{url}">{escape(name)}</a></li>' for name, url in SOURCES.items())
    genes = "、".join(escape(item["label"]) for item in record["maps"]) or "暂无可绘制基因"
    check_rows = []
    for section, _, gene_id, symbol, status, _, _, observed, screen, _, p, q in checks:
        values = ([f"{v:.4g}" for v in (observed, screen, p, q)] if status == "tested" else ["不符合检验条件", "—", "—", "—"])
        check_rows.append("<tr>" + "".join(f"<td>{escape(str(v))}</td>" for v in (section, symbol or gene_id, *values)) + "</tr>")
    panel = ("<h2>指定基因的位置置换复核</h2><p>固定邻接图，随机交换有近邻点位的表达向量 999 次，"
             "以大于或等于观测值的次数加 1 后除以 1,000，最小 p 为 0.001。"
             "置换 BH 仅覆盖该切片中指定且合格的基因。两列校正值的比较范围不同，复核使用同一切片。</p>"
             "<table><thead><tr><th>切片</th><th>基因</th><th>Moran’s I</th><th>全切片 BH</th>"
             "<th>置换 p</th><th>指定基因 BH</th></tr></thead><tbody>" + "".join(check_rows) + "</tbody></table>"
             if checks else "<p>未预先指定基因。自动选图使用本次筛查排名，未另做置换检验。</p>")
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:1100px;padding:0 16px;color:#18313e}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{padding:.35rem .45rem;border-bottom:1px solid #d4dbe1;text-align:left}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><p>表达图使用每点位归一化至 10,000 后的 log1p 表达。同一基因跨切片共用色标，
灰色为质控排除点。绘图基因包括 {genes}。</p>
<table><thead><tr><th>切片</th><th>输入点位</th><th>质控保留</th><th>有近邻</th><th>检验基因</th>
<th>FDR ≤ 0.05</th></tr></thead><tbody>{''.join(rows)}</tbody></table>
<p>每张切片独立建图。连接至多六个近邻并做对称化，距离不超过切片典型最近邻距离的 1.5 倍。
孤立点仍可绘图，统计只使用有邻居的点位。少于 20 个连通点位时仅绘图。</p>
<p>Moran’s I 检验的上尾 p 值由随机化均值和方差作正态近似。BH 校正在每张切片内覆盖所有实际检验。
疏松或不均匀的点位布局可能影响近似精度，统计结果适合筛查候选。导出表保留零假设期望值、I、p 与 FDR。</p>
{panel}<h2>切片表达图</h2>{''.join(figures)}<h2>方法参考</h2><ul>{links}</ul></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, settings, parent=None):
    import numpy as np

    qc = settings["qc"]
    progress(8, "正在读取空间坐标、原始计数与基因注释。")
    source_hash = None
    if mode == "demo":
        counts, samples, mt, xy, ids, symbols = _demo()
    else:
        path = directory / INPUT_NAME
        counts, samples, mt, xy, ids, symbols = read_h5ad(path, qc, spatial=True, with_genes=True)
        source_hash = sha256(path.read_bytes()).hexdigest()
    selected = _find_genes(settings["genes"], ids, symbols)
    totals, _, _, exclusions = singlecell.qc_metrics(counts, mt, qc)
    retained = ~np.logical_or.reduce(list(exclusions.values()))
    kept = singlecell.log_normalize(counts[retained], totals[retained])
    labels = sorted(set(samples))
    sections, best, checks = [], {}, []
    with (directory / "spatial-genes.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(STAT_FIELDS)
        for i, label in enumerate(labels):
            progress(19 + 52 * i // len(labels), f"正在分析第 {i + 1} 张切片的空间自相关。")
            mask = label == samples
            info, stats, verified = _test_section(kept[mask[retained]], xy[mask & retained], mt, selected, SEED + i)
            for col in selected:
                status = "tested" if col in verified else ("ineligible_gene" if stats else info["status"])
                checks.append((label, col + 1, _csv_cell(ids[col]), _csv_cell(symbols[col]), status,
                               SEED + i, PERMUTATIONS if col in verified else 0, *verified.get(col, (None,) * 5)))
            for col, *result in stats:
                writer.writerow((label, col + 1, _csv_cell(ids[col]), _csv_cell(symbols[col]), info["connected"], *result))
            sections.append({"section": label, "spots": int(mask.sum()), **info})
            for col, _, effect, _, _, _, fdr in stats[:AUTO_MAP_GENES]:
                score = (fdr, -effect, col)
                best[col] = min(best.get(col, score), score)
    if checks:
        singlecell.write_table(directory / "spatial-permutations.csv",
                               ("section", "gene_index", "gene_id", "gene_symbol", "status", "seed", "permutations",
                                "moran_i", "screen_fdr_bh", "exceedances", "p_permutation", "panel_fdr_bh"), checks)
    if not selected:
        selected = sorted(best, key=best.get)[:AUTO_MAP_GENES]
    names = [(symbols[col].strip() or ids[col])[:48] for col in selected]
    normalized = kept[:, selected].toarray()
    raw = counts[retained][:, selected].toarray()
    maxima = np.max(normalized, axis=0, initial=0)
    maxima[maxima == 0] = 1
    progress(74, "正在绘制逐切片表达图并记录实际色标。")
    with (directory / "spot-expression.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("spot_index", "section", "x", "y", "retained", "gene_index", "gene_id", "gene_symbol",
                         "raw_count", "log1p_per_10000"))
        compact = np.cumsum(retained) - 1
        for i, sample in enumerate(samples):
            for j, col in enumerate(selected):
                values = (int(raw[compact[i], j]), float(normalized[compact[i], j])) if retained[i] else ("", "")
                writer.writerow((i + 1, sample, *xy[i], int(retained[i]), col + 1, _csv_cell(ids[col]),
                                 _csv_cell(symbols[col]), *values))
    for i, section in enumerate(sections, 1):
        mask = samples == section["section"]
        section["figure"] = _draw(directory, i, section["section"], xy[mask], retained[mask], names,
                                  normalized[mask[retained]], maxima, qc["y_axis"])
    shutil.copyfile(directory / (sections[0]["figure"] + ".png"), directory / "plot.png")
    summary = {"spots": len(samples), "retained": int(retained.sum()), "sections": len(labels), "genes_mapped": len(selected),
               "tested": sum(section["tested"] for section in sections),
               "significant": sum(section["significant"] for section in sections)}
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(), "source_job_id": parent,
              "source_sha256": source_hash, "summary": summary, "settings": settings, "sections": sections,
              "permutation_check": {"requested": len(checks), "tested": sum(row[4] == "tested" for row in checks),
                                    "significant": sum(row[-1] is not None and row[-1] <= ALPHA for row in checks),
                                    "permutations": PERMUTATIONS, "seed_base": SEED,
                                    "family": "BH across eligible prespecified genes within each section"},
              "maps": [{"gene_index": col + 1, "gene_id": str(ids[col]), "label": name, "vmin": 0, "vmax": float(limit)}
                       for col, name, limit in zip(selected, names, maxima)],
              "method": {"normalization_target": 10000, "neighbors": NEIGHBORS, "radius_factor": RADIUS_FACTOR,
                         "min_connected": MIN_CONNECTED, "min_detected": MIN_DETECTED, "min_fraction": MIN_FRACTION,
                         "test": "Moran I, upper tail, normal approximation using random-label moments",
                         "multiple_testing": "Benjamini-Hochberg per section", "alpha": ALPHA},
              "versions": {name: version(name) for name in ("numpy", "scipy", "matplotlib", "h5py")}, "citations": SOURCES}
    write_record(directory, record)
    _report(directory, record, checks)
    with ZipFile(directory / "spatial-expression.zip", "w", compression=ZIP_DEFLATED) as archive:
        files = [f"{item['figure']}.{suffix}" for item in sections for suffix in ("png", "svg")]
        if checks:
            files.append("spatial-permutations.csv")
        for name in ("report.html", "spatial-genes.csv", "spot-expression.csv", "run.json", *files):
            archive.write(directory / name, name)
    return list(OUTPUTS)
