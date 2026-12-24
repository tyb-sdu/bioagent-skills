"""Render reviewed table-to-figure jobs with a fixed Matplotlib workflow."""

from __future__ import annotations

import base64
from collections.abc import Callable
import csv
from dataclasses import dataclass
from hashlib import sha256
from html import escape
from io import StringIO
import json
import math
from pathlib import Path
import socket
from textwrap import fill
import warnings


if __package__:
    from .figure_export import REPORT_STYLE, save_figure
else:
    from figure_export import REPORT_STYLE, save_figure


WORKFLOW_ID = "scientific-table-plot"
TITLE = "科研表格绘图"
DEFAULT_REQUEST = "用教学表格绘制科研图"
OUTPUTS = ("plot.png", "figure.svg", "figure.pdf", "report.html", "run.json")
INPUT_NAME = "plot-input.txt"
MAX_TABLE_BYTES = 2 * 1024 * 1024
MAX_ROWS = 5_000
MAX_GROUPS = 6
CHARTS = {"scatter": "散点图", "line": "折线图", "box": "箱线图", "histogram": "直方图"}
THEMES = {"paper": (6.4, 4.4, 10), "slides": (8.0, 4.8, 14)}
COLORS = ("#146a8b", "#a7442e", "#237266", "#6653a0", "#816112", "#4e5866")
MARKERS = ("o", "s", "^", "D", "P", "X")
LINE_STYLES = ("-", "--", ":", "-.", (0, (5, 2, 1, 2, 1, 2)), (0, (7, 3)))
METHOD = "直接读取所选列。分组散点和折线同时使用颜色与点形；箱线图叠加原始观测。"
LIMITS = "图形用于描述性展示。坐标使用线性尺度，数值按表中的原始单位绘制。"
DEMO_TABLE = b"""Hour,Signal (a.u.),Series
0,22,Series A
1,24,Series A
2,30,Series A
3,31,Series A
4,38,Series A
5,40,Series A
6,46,Series A
7,51,Series A
0,21,Series B
1,23,Series B
2,25,Series B
3,25,Series B
4,28,Series B
5,29,Series B
6,31,Series B
7,33,Series B
"""


class PlotError(ValueError):
    pass


@dataclass
class PlotData:
    groups: dict[str, list[tuple[float, ...]]]
    plotted: int
    skipped: int


def describe_workflows() -> list[dict]:
    return [{
        "id": WORKFLOW_ID, "title": TITLE, "engine": "Matplotlib", "description": METHOD,
        "example_request": DEFAULT_REQUEST, "input_modes": ["demo", "table"],
        "chart_types": CHARTS.copy(), "themes": list(THEMES), "outputs": list(OUTPUTS),
    }]


def _choice(value: object, choices: tuple | dict, label: str) -> str:
    if not isinstance(value, str) or value not in choices:
        raise PlotError(f"{label}须为：{'、'.join(choices)}。")
    return value


def _label(value: object, limit: int, label: str, *, required: bool = False) -> str:
    if not isinstance(value, str):
        raise PlotError(f"{label}须为文本。")
    value = value.strip()
    if (required and not value) or len(value) > limit or (value and not value.isprintable()):
        raise PlotError(f"{label}须为不超过 {limit} 个字符的单行文本。")
    return value


def _options(options: dict | None, *, custom: bool) -> dict:
    if options is None:
        options = {}
    fields = {"chart", "theme"}
    if custom:
        fields |= {"format", "x", "y", "group", "title", "xlabel", "ylabel", "missing"}
    if not isinstance(options, dict) or options.keys() - fields:
        raise PlotError("绘图设置包含未知参数。")
    chart = _choice(options.get("chart", "scatter"), CHARTS, "图形类型")
    theme = _choice(options.get("theme", "paper"), THEMES, "版式")
    if not custom:
        return {"chart": chart, "theme": theme, "format": "csv", "missing": "error",
                "x": {"box": "Series", "histogram": "Signal (a.u.)"}.get(chart, "Hour"),
                "y": "" if chart == "histogram" else "Signal (a.u.)",
                "group": "Series" if chart in ("scatter", "line") else "",
                "title": {"scatter": "Signal by observation time", "line": "Signal over time",
                          "box": "Signal by series", "histogram": "Distribution of signal"}[chart],
                "xlabel": "Time (h)" if chart in ("scatter", "line") else "", "ylabel": ""}

    spec = {"chart": chart, "theme": theme,
            "format": _choice(options.get("format"), ("csv", "tsv"), "文件格式"),
            "missing": _choice(options.get("missing", "error"), ("error", "skip"), "缺失值处理")}
    for key, name, required in (("x", "X 列", True), ("y", "Y 列", chart != "histogram"),
                                ("group", "分组列", False)):
        spec[key] = _label(options.get(key, ""), 64, name, required=required)
    for key, name in (("title", "图标题"), ("xlabel", "X 轴标签"), ("ylabel", "Y 轴标签")):
        spec[key] = _label(options.get(key, ""), 80, name)
    if chart == "histogram" and (spec["y"] or spec["ylabel"]):
        raise PlotError("直方图的 Y 轴固定为观测频数，请只选择 X 列。")
    if chart in ("histogram", "box") and spec["group"]:
        raise PlotError("直方图只用一列；箱线图使用 X 列分组。")
    if chart == "line" and spec["missing"] == "skip":
        raise PlotError("折线图须使用完整观测，以免跨缺失值连线。")
    selected = [spec[key] for key in ("x", "y", "group") if spec[key]]
    if len(selected) != len(set(selected)):
        raise PlotError("坐标和分组须使用不同的列。")
    return spec


def _number(value: str, row: int) -> float | None:
    if not value or value.upper() == "NA":
        return None
    try:
        result = float(value)
    except ValueError as error:
        raise PlotError(f"第 {row} 行含无法读取的数值。") from error
    if not math.isfinite(result) or abs(result) > 1e12:
        raise PlotError(f"第 {row} 行的数值须为有限数且绝对值不超过 10 的 12 次方。")
    return result


def read_table(table: bytes, spec: dict) -> PlotData:
    if not isinstance(table, bytes) or not 0 < len(table) <= MAX_TABLE_BYTES:
        raise PlotError("CSV 或 TSV 须非空且不超过 2 MiB。")
    try:
        text = table.decode("utf-8-sig")
    except UnicodeError as error:
        raise PlotError("请将绘图表格另存为 UTF-8 CSV 或 TSV。") from error
    if "\x00" in text:
        raise PlotError("绘图表格含无效字符。")
    kind = spec["chart"]
    numeric = (spec["x"],) if kind == "histogram" else (spec["y"],) if kind == "box" else (spec["x"], spec["y"])
    grouping = spec["x"] if kind == "box" else spec["group"]
    reader = csv.reader(StringIO(text, newline=""), delimiter="," if spec["format"] == "csv" else "\t", strict=True)
    groups: dict[str, list[tuple[float, ...]]] = {}
    plotted = skipped = 0
    try:
        headers = [_label(cell, 64, "表头", required=True) for cell in next(reader, [])]
        if not 1 <= len(headers) <= 48 or len(headers) != len(set(headers)):
            raise PlotError("表头须有 1 至 48 个不同的列名。")
        if any(name not in headers for name in (*numeric, grouping) if name):
            raise PlotError("找不到选定的列，请核对文件格式和表头。")
        indices = tuple(headers.index(name) for name in numeric)
        group_index = headers.index(grouping) if grouping else None
        for row_index, row in enumerate(reader, start=1):
            row_number = reader.line_num
            if row_index > MAX_ROWS:
                raise PlotError(f"表格最多支持 {MAX_ROWS} 行数据。")
            if len(row) != len(headers):
                raise PlotError(f"第 {row_number} 行的列数与表头不同。")
            group = _label(row[group_index], 32, "分组名称") if group_index is not None else ""
            values = tuple(_number(row[index].strip(), row_number) for index in indices)
            if None in values or (group_index is not None and not group):
                if spec["missing"] == "error":
                    raise PlotError(f"第 {row_number} 行的绘图列存在缺失。")
                skipped += 1
                continue
            groups.setdefault(group, []).append(values)
            if len(groups) > MAX_GROUPS:
                raise PlotError(f"一张图最多支持 {MAX_GROUPS} 组。")
            plotted += 1
    except csv.Error as error:
        raise PlotError(f"无法解析表格第 {reader.line_num} 行，请核对引号和分隔符。") from error

    if plotted < 2:
        raise PlotError("绘图至少需要两条完整观测。")
    if kind == "line" and any(len(rows) < 2 or len({row[0] for row in rows}) != len(rows) for rows in groups.values()):
        raise PlotError("折线图每组至少两条观测，且同组内 X 值须唯一。")
    return PlotData(groups, plotted, skipped)


def prepare_plan(request: str, *, table: bytes | None = None, options: dict | None = None) -> dict:
    if not isinstance(request, str) or not 1 <= len(request.strip()) <= 500:
        raise PlotError("请输入 1 至 500 个字符的绘图需求。")
    custom = table is not None
    spec = _options(options, custom=custom)
    data = read_table(table if custom else DEMO_TABLE, spec)
    count = f"{data.plotted} 条观测，{len(data.groups)} 组"
    if data.skipped:
        count += f"，按设置跳过 {data.skipped} 行缺失"
    source = spec["format"].upper() if custom else "内置教学表格"
    axes = [f"X：{spec['x']}"]
    if spec["y"]:
        axes.append(f"Y：{spec['y']}")
    if spec["group"]:
        axes.append(f"分组：{spec['group']}")
    theme = "论文" if spec["theme"] == "paper" else "演示"
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "Matplotlib", "request": request.strip(),
            "input_mode": "table" if custom else "demo", "outputs": list(OUTPUTS), "plot": spec,
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU",
            "input_summary": f"{source} · {CHARTS[spec['chart']]} · {theme}版 · {count} · " + " · ".join(axes)}


def require_analysis_dependencies() -> None:
    try:
        from matplotlib.backends.backend_agg import FigureCanvasAgg  # noqa: F401
    except (ImportError, OSError) as error:
        raise PlotError('计算主机须安装绘图依赖：python -m pip install ".[plots]"。') from error


def _draw(axis, data: PlotData, kind: str, font_size: int) -> dict:
    if kind == "histogram":
        from matplotlib.ticker import MaxNLocator

        values = [row[0] for row in data.groups[""]]
        bins = min(32, max(5, math.isqrt(len(values))))
        lower, upper = min(values), max(values)
        padding = max(1e-9, abs(lower) * 1e-12)
        limits = (lower, upper) if upper - lower > padding else (lower - padding, upper + padding)
        counts, edges, _ = axis.hist(values, bins=bins, range=limits, color=COLORS[0], edgecolor="white", linewidth=0.8)
        axis.yaxis.set_major_locator(MaxNLocator(integer=True))
        return {"bin_edges": edges.tolist(), "bin_counts": [int(value) for value in counts]}

    for index, (name, rows) in enumerate(data.groups.items()):
        color, marker = COLORS[index], MARKERS[index]
        if kind == "box":
            points = sorted(row[0] for row in rows)
            axis.boxplot([points], positions=[index], widths=0.53, manage_ticks=False, showfliers=False,
                         patch_artist=True, boxprops={"edgecolor": color, "facecolor": color + "24"},
                         medianprops={"color": color, "linewidth": 1.6}, whiskerprops={"color": color},
                         capprops={"color": color})
            # Display all observations, including points beyond the whiskers.
            offsets = [index + ((i * 53 % 101) / 100 - 0.5) * 0.26 for i in range(len(points))]
            axis.scatter(offsets, points, s=font_size * 1.6, c=color, marker=marker, alpha=0.72, zorder=3)
        elif kind == "line":
            x, y = zip(*sorted(rows))
            axis.plot(x, y, color=color, marker=marker, linestyle=LINE_STYLES[index], label=name,
                      linewidth=font_size / 6, markersize=max(3, font_size / 2.5))
        else:
            x, y = zip(*rows)
            axis.scatter(x, y, color=color, marker=marker, label=name, s=font_size * 3.1, alpha=0.78,
                         edgecolors="white", linewidths=0.45)
    if kind == "box":
        axis.set_xticks(range(len(data.groups)), [f"{fill(name, 12)}\n(n={len(rows)})" for name, rows in data.groups.items()])
    elif "" not in data.groups:
        axis.legend(loc="lower left", bbox_to_anchor=(0, 1.015), ncols=min(3, len(data.groups)),
                    frameon=False, borderaxespad=0, columnspacing=1.4,
                    labels=[fill(name, 18) for name in data.groups])
    return {}


def _render(directory: Path, data: PlotData, spec: dict) -> dict:
    from matplotlib import font_manager, rc_context
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    width, height, font_size = THEMES[spec["theme"]]
    families = set(font_manager.get_font_names())
    font_order = ("DejaVu Sans", "Noto Sans CJK SC", "Source Han Sans SC", "Microsoft YaHei", "PingFang SC",
                  "Droid Sans Fallback", "Noto Sans CJK JP")
    fonts = [name for name in font_order if name in families]
    options = {"font.family": fonts or ["sans-serif"], "font.size": font_size, "text.usetex": False,
               "text.parse_math": False, "text.color": "#172737", "axes.labelcolor": "#172737",
               "axes.edgecolor": "#6e7b88", "axes.spines.right": False, "axes.spines.top": False,
               "axes.axisbelow": True, "axes.linewidth": 0.75, "xtick.color": "#425366",
               "ytick.color": "#425366", "pdf.fonttype": 42, "svg.fonttype": "none", "savefig.facecolor": "white"}
    with rc_context(options), warnings.catch_warnings():
        warnings.filterwarnings("error", message=r"Glyph .* missing from font\(s\).*", category=UserWarning)
        warnings.filterwarnings("error", message=r"constrained_layout not applied.*", category=UserWarning)
        figure = Figure(figsize=(width, height), layout="constrained")
        FigureCanvasAgg(figure)
        axis = figure.subplots()
        axis.grid(axis="y", color="#dbe3e9", linewidth=0.65)
        if spec["title"]:
            figure.suptitle(fill(spec["title"], 46), x=0.04, ha="left", fontweight="bold", fontsize=font_size * 1.15)
        axis.set_xlabel(fill(spec["xlabel"] or spec["x"], 44))
        axis.set_ylabel(fill(spec["ylabel"] or spec["y"] or "Count", 36))
        detail = _draw(axis, data, spec["chart"], font_size)
        try:
            rendered = save_figure(figure, directory / "plot.png", directory / "figure.svg",
                                   pdf=directory / "figure.pdf", slides=spec["theme"] == "slides")
        except UserWarning as error:
            if str(error).startswith("constrained_layout"):
                raise PlotError("图中文字太密，请缩短标题、坐标标签或分组名称。") from error
            raise PlotError("计算主机缺少图中文字所需的字体。请使用受支持的字体或修改图中文字。") from error
    return {**rendered, **detail}


def run_analysis(directory: Path, mode: str, progress: Callable[[int, str], None], *, spec: dict) -> list[str]:
    import matplotlib

    table = DEMO_TABLE if mode == "demo" else (directory / INPUT_NAME).read_bytes()
    data = read_table(table, spec)
    progress(35, "正在生成科研图和矢量文件。")
    settings = _render(directory, data, spec)
    progress(85, "正在记录绘图参数。")
    summary = {"observations": data.plotted, "skipped": data.skipped, "groups": len(data.groups)}
    run = {"schema_version": 1, "workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
           "summary": summary, "plot": spec, "render": settings, "input_sha256": sha256(table).hexdigest(),
           "versions": {"matplotlib": matplotlib.__version__},
           "group_sizes": [{"label": name, "observations": len(rows)} for name, rows in data.groups.items()]}
    (directory / "run.json").write_text(json.dumps(run, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    preview = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    chart = CHARTS[spec["chart"]]
    report = f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>{TITLE}</title>
<style>body{{font:16px/1.6 system-ui;color:#172737;max-width:720px;margin:36px auto;padding:0 18px}}
img{{display:block;width:100%;height:auto}}figcaption{{color:#425366}}figure{{margin:24px 0}}{REPORT_STYLE}</style>
<h1>{escape(spec['title'] or chart)}</h1><p>数据来源：{'内置合成示例' if mode == 'demo' else '上传表格'}。</p>
<figure><img src="data:image/png;base64,{preview}" alt="{chart}"><figcaption>{chart} · {data.plotted} 条观测 ·
{len(data.groups)} 组 · 跳过 {data.skipped} 行缺失</figcaption></figure>
<p>X 列为 {escape(spec['x'])}，Y 列为 {escape(spec['y'] or '观测频数')}。</p>
<p>坐标、分组、绘图设置和表格校验值记录在 run.json。矢量版本可从任务结果另行下载。</p></html>"""
    (directory / "report.html").write_text(report, encoding="utf-8")
    return list(OUTPUTS)
