"""Descriptive spatial RNA count QC, with a map for each tissue section."""

import base64
from hashlib import sha256
from html import escape
from importlib.metadata import PackageNotFoundError, version
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from . import singlecell
    from .public_source import write_record
    from .singlecell_input import MAX_SPATIAL_UPLOAD_BYTES, SingleCellError, read_h5ad
else:
    from figure_export import REPORT_STYLE, save_figure
    import singlecell
    from public_source import write_record
    from singlecell_input import MAX_SPATIAL_UPLOAD_BYTES, SingleCellError, read_h5ad


WORKFLOW_ID = "human-spatial-qc"
TITLE = "人类空间转录组质控"
DEFAULT_REQUEST = "演示人类空间转录组切片质控"
INPUT_NAME = singlecell.INPUT_NAME
OUTPUTS = ("report.html", "plot.png", "spot-qc.csv", "sample-qc.csv", "run.json", "spatial.zip")
SOURCES = {
    "空间转录组质控方法": "https://bioconductor.org/books/release/OSTA/pages/seq-quality-control.html",
    "AnnData 文件规范": "https://anndata.scverse.org/en/stable/fileformat-prose.html",
    "SpotSweeper 论文": "https://doi.org/10.1038/s41592-025-02713-3",
}


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "BioAgent", "input_modes": ["demo", "h5ad"],
             "outputs": list(OUTPUTS), "description": "按切片绘制人类空间转录组计数、检出基因、线粒体比例和质控筛选结果。"}]


def require_analysis_dependencies():
    try:
        import h5py
        import scipy.sparse
        from matplotlib.backends.backend_agg import FigureCanvasAgg
    except (ImportError, OSError) as error:
        raise SingleCellError('计算主机缺少空间转录组质控依赖，请安装 ".[spatial]"。') from error


def prepare_plan(request, *, upload=None, options=None):
    if upload is None:
        if options is not None:
            raise SingleCellError("请同时提供 H5AD 文件及其空间质控设置。")
        config = {**singlecell.DEMO, "y_axis": "down"}
    else:
        if not isinstance(options, dict) or options.get("y_axis") not in ("down", "up"):
            raise SingleCellError("请选择空间坐标的 Y 轴方向。")
        shared = {key: value for key, value in options.items() if key != "y_axis"}
        config = singlecell.prepare_settings(upload, shared, limit=MAX_SPATIAL_UPLOAD_BYTES)
        config["y_axis"] = options["y_axis"]
    mode = "demo" if upload is None else "h5ad"
    data_source = "内置合成切片" if mode == "demo" else f"H5AD · {config['counts_source']} · {config['sample_column']}"
    rules = f"最低检出基因数 {config['min_genes']}。"
    if config["max_mt_percent"] is not None:
        rules += f"线粒体比例上限 {config['max_mt_percent']:g}%。"
    direction = "下" if config["y_axis"] == "down" else "上"
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "BioAgent", "request": request, "input_mode": mode,
            "input_summary": data_source, "outputs": list(OUTPUTS), "compute": "计算主机 CPU", "spatial": config,
            "method": f"用 obsm/spatial 的 X、Y 绘制各切片。Y 轴向{direction}递增。排除零计数点位。{rules}",
            "limitations": "使用已限定在组织内的人类点位原始计数。点位筛选用于质控，组织区域差异需结合切片信息解读。"}


def _demo():
    import numpy as np

    counts, samples, mt = singlecell.demo_counts()
    row, column = np.indices((6, 10))
    xy = np.column_stack(((column + .5 * (row % 2)).ravel(), (row * .87).ravel()))
    return counts, samples, mt, np.tile(xy, (2, 1))


def _draw(directory, number, label, xy, metrics, retained, y_axis, shared_limits):
    import numpy as np
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(9.8, 7.2), layout="constrained")
    FigureCanvasAgg(figure)
    ax_depth, ax_genes, ax_mt, ax_flag = figure.subplots(2, 2).ravel()
    x, y = xy.T
    size = max(4, min(38, 24_000 / len(x)))
    for ax, values, title, cmap, vmax in zip(
        (ax_depth, ax_genes, ax_mt), metrics, ("log10(total counts + 1)", "Detected genes", "Mitochondrial counts (%)"),
        ("viridis", "cividis", "magma"), shared_limits,
    ):
        ax.set_title(title, loc="left")
        valid = np.isfinite(values)
        if not valid.all():
            ax.scatter(x[~valid], y[~valid], c="#c3c8cc", s=size, linewidths=0)
        if valid.any():
            colors = ax.scatter(x[valid], y[valid], c=values[valid], s=size, cmap=cmap, vmin=0, vmax=vmax, linewidths=0)
            figure.colorbar(colors, ax=ax, shrink=.78)
        else:
            ax.text(.5, 1, "Unavailable", transform=ax.transAxes, ha="right", color="#586575")
    ax_flag.set_title("QC threshold status", loc="left")
    for mask, color, name in ((retained, "#1c777b", "Retained"), (~retained, "#ad5332", "Excluded")):
        if any(mask):
            ax_flag.scatter(x[mask], y[mask], s=size, c=color, label=f"{name} ({int(mask.sum())})", linewidths=0)
    ax_flag.legend(loc="upper left", bbox_to_anchor=(0, -.20), frameon=False, ncols=2, fontsize=8)
    for ax in (ax_depth, ax_genes, ax_mt, ax_flag):
        ax.set_aspect("equal", adjustable="box")
        ax.set(xlabel="X", ylabel="Y")
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_locator(MaxNLocator(nbins=4))
        if y_axis == "down":
            ax.invert_yaxis()
    figure.suptitle(f"Spatial RNA QC · {label} · {len(x):,} spots", fontsize=15)
    stem = f"section-{number:02d}"
    save_figure(figure, directory / f"{stem}.png", directory / f"{stem}.svg")
    return stem


def _embed(directory, sample):
    image = base64.b64encode((directory / (sample["figure"] + ".png")).read_bytes()).decode("ascii")
    name = escape(sample["sample_id"])
    return f'<section><h3>{name}</h3><img alt="{name} 的空间质控图" src="data:image/png;base64,{image}"></section>'


def _report(directory, record):
    options, totals = record["options"], record["summary"]
    samples = record["samples"]
    table = []
    for sample in samples:
        metrics = [sample[name] for name in ("median_total_counts", "median_detected_genes", "median_mt_percent")]
        values = [escape(sample["sample_id"]), sample["spots"], sample["retained"], sample["excluded"],
                  *(f"{x:.1f}" if x is not None else "无" for x in metrics)]
        table.append("<tr>" + "".join(f"<td>{value}</td>" for value in values) + "</tr>")
    links = "".join(f'<li><a href="{url}">{title}</a></li>' for title, url in SOURCES.items())
    sections = "".join(_embed(directory, sample) for sample in samples)
    mt = "线粒体比例使用 MT- 基因符号计算。" if totals["mt_genes"] else "缺少 MT- 基因符号，线粒体比例留空。"
    thresholds = f"排除零计数点位。最低检出基因数 {options['min_genes']}。"
    if options["max_mt_percent"] is not None:
        thresholds += f"线粒体比例上限 {options['max_mt_percent']:g}%。"
    direction = "下" if options["y_axis"] == "down" else "上"
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui,sans-serif;margin:30px auto;max-width:970px;padding:0 18px;color:#182c38}}
img{{max-width:100%;height:auto}}table{{border-collapse:collapse}}td,th{{padding:5px 10px;border-bottom:1px solid #ccd4dd;text-align:left}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><p>{totals['samples']} 张切片，共 {totals['spots']} 个点位，矩阵含 {totals['genes']} 个基因。
按当前阈值保留 {totals['retained']} 个点位。</p><p>{thresholds} {mt}</p>
<h2>逐切片汇总</h2><p>中位数按筛选前输入点位计算。线粒体比例只在有注释且总计数大于零时计算。</p>
<table><thead><tr><th>切片</th><th>点位</th><th>保留</th><th>排除</th><th>总计数中位数</th>
<th>基因数中位数</th><th>线粒体比例中位数 (%)</th></tr></thead><tbody>{''.join(table)}</tbody></table>
<h2>空间质控图</h2><p>Y 轴向{direction}递增，坐标采用输入单位。同一指标的色标在切片间一致。
低计数区域也可能是组织本身的特征，可结合切片注释核查。</p>{sections}
<p>点位表按原始矩阵行序编号，从 1 开始。归档包含各切片的 PNG、SVG、CSV 和运行记录。</p>
<h2>参考资料</h2><ul>{links}</ul></html>''', encoding="utf-8")


def _summary(label, mask, retained, metrics):
    import numpy as np

    medians = []
    for values in metrics:
        valid = values[mask & np.isfinite(values)]
        medians.append(float(np.median(valid)) if len(valid) else None)
    return dict(zip(("sample_id", "spots", "retained", "excluded", "median_total_counts",
                     "median_detected_genes", "median_mt_percent"),
                    (label, int(mask.sum()), int((mask & retained).sum()), int((mask & ~retained).sum()), *medians)))


def run_analysis(directory, mode, progress, *, settings):
    import numpy as np
    import shutil

    progress(8, "正在核对空间坐标与原始计数。")
    source_hash = None
    if mode == "demo":
        counts, samples, mt, xy = _demo()
    else:
        path = directory / INPUT_NAME
        counts, samples, mt, xy = read_h5ad(path, settings, spatial=True)
        source_hash = sha256(path.read_bytes()).hexdigest()
    totals, detected, percent, reasons = singlecell.qc_metrics(counts, mt, settings)
    retained = ~np.logical_or.reduce(list(reasons.values()))
    plot_data = (np.log10(totals + 1), detected, percent)
    limits = [max(1.0, float(np.max(values, where=np.isfinite(values), initial=0))) for values in plot_data]
    sections = []
    labels = sorted(set(samples))
    for i, label in enumerate(labels, 1):
        progress(25 + 55 * i // len(labels), f"正在绘制第 {i} 张切片。")
        mask = samples == label
        record = _summary(label, mask, retained, (totals, detected, percent))
        record["figure"] = _draw(directory, i, label, xy[mask], [values[mask] for values in plot_data],
                                 retained[mask], settings["y_axis"], limits)
        sections.append(record)
    shutil.copyfile(directory / (sections[0]["figure"] + ".png"), directory / "plot.png")
    fields = [name for name in sections[0] if name != "figure"]
    singlecell.write_table(directory / "sample-qc.csv", fields, ([section[name] for name in fields] for section in sections))
    singlecell.write_table(directory / "spot-qc.csv",
                           ("spot_index", "sample_id", "x", "y", "total_counts", "detected_genes", "mt_percent",
                            "retained", "exclusion_reasons"),
                           ((i + 1, sample, *xy[i], int(totals[i]), int(detected[i]),
                             float(percent[i]) if np.isfinite(percent[i]) else None, int(retained[i]),
                             ";".join(reason for reason, flags in reasons.items() if flags[i]))
                            for i, sample in enumerate(samples)))
    try:
        release = version("bioagent-skills")
    except PackageNotFoundError:
        release = "source-tree"
    run = {"workflow": WORKFLOW_ID, "input_mode": mode, "options": settings, "source_sha256": source_hash,
           "compute_host": socket.gethostname(), "coordinates": "obsm/spatial, columns X and Y",
           "shared_plot_limits": dict(zip(("log10_total_counts_plus_one", "detected_genes", "mt_percent"), limits)),
           "software": {"bioagent-skills": release, **{name: version(name) for name in ("numpy", "scipy", "h5py", "matplotlib")}},
           "summary": {"spots": len(samples), "samples": len(labels), "genes": counts.shape[1],
                       "retained": int(retained.sum()), "mt_genes": int(mt.sum())},
           "samples": sections, "exclusion_counts": {reason: int(flags.sum()) for reason, flags in reasons.items()},
           "citations": SOURCES}
    progress(87, "正在写入报告及切片质控归档。")
    write_record(directory, run)
    _report(directory, run)
    figures = [f"{section['figure']}.{suffix}" for section in sections for suffix in ("png", "svg")]
    with ZipFile(directory / "spatial.zip", "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "spot-qc.csv", "sample-qc.csv", "run.json", *figures):
            archive.write(directory / name, name)
    return list(OUTPUTS)
