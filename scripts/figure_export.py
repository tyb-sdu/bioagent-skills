"""Shared print layout and self-contained artwork for a single job directory."""

from functools import lru_cache
from io import BytesIO
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

BUNDLE = "figures.zip"
PAPER_WIDTH = 183 / 25.4
PAPER_DPI = 450
INK = "#142239"
BLUE = "#1453a1"
ORANGE = "#cc401f"
CATEGORIES = (BLUE, ORANGE, "#007761", "#734aa4", "#a96900", "#ae3876",
              "#0086a6", "#5d712e", "#854433", "#516182", "#ad4b9a", "#397d83")


FONT_DIR = Path(__file__).with_name("fonts")
FONT_FILES = ("SourceSans3-Regular.ttf", "SourceSans3-Semibold.ttf")
REPORT_STYLE = """
body{font-family:"Source Sans 3","Segoe UI","PingFang SC","Microsoft YaHei","Noto Sans CJK SC",sans-serif;
     font-size:16px;line-height:1.68;font-variant-numeric:tabular-nums;color:#253342}
h1,h2,h3,th{font-weight:600;color:#172f42;line-height:1.32}
h1{font-size:1.55rem;letter-spacing:-.015em;margin:0 0 .85rem}
h2{font-size:1.15rem;margin:1.8rem 0 .6rem;padding-top:.8rem;border-top:1px solid #d5dfe5}
h3{font-size:1.03rem;margin-bottom:.4rem}
table{border-collapse:collapse;font-size:.94rem}th,td{padding:.42rem .65rem;border-bottom:1px solid #e0e6ea}
th{background:#f1f5f7}img{max-width:100%;height:auto}a{color:#14618c;text-underline-offset:.16em}
@media print{body{font-size:10pt}tr,img,figure{break-inside:avoid}h1,h2,h3{break-after:avoid}}
"""


@lru_cache(maxsize=1)
def _typefaces():
    from matplotlib import font_manager

    families = []
    for filename in FONT_FILES:
        path = FONT_DIR / filename
        font_manager.fontManager.addfont(path)
        families.append(font_manager.FontProperties(fname=path).get_name())
    return families


def _typography(figure, slides):
    from matplotlib.text import Text

    regular, semibold = _typefaces()
    panels = [a for a in figure.axes if a.get_label() != "<colorbar>" and
              (a.get_title() or a.get_title(loc="left"))]
    for axis in figure.axes:
        title = axis.get_title()
        if title and not axis.get_title(loc="left"):
            axis.set_title("")
            axis.set_title(title, loc="left", pad=7, linespacing=1.25)
        for loc in ("left", "center", "right"):
            title = axis.get_title(loc=loc)
            if title:
                if not slides and loc == "left" and 2 <= len(panels) <= 26 and axis in panels:
                    title = chr(97 + panels.index(axis)) + "    " + title
                axis.set_title(title, loc=loc, fontsize=16 if slides else (7.5 if loc == "right" else 8.5),
                               fontweight="semibold", color=INK, pad=7, linespacing=1.2)
        if not slides:
            for label in (axis.xaxis.label, axis.yaxis.label):
                label.set_fontsize(7.5)
            legend = axis.get_legend()
            if legend is not None:
                for label in legend.get_texts():
                    label.set_fontsize(7)
    for label in figure.texts:
        if label.get_fontweight() in ("bold", "semibold") or label.get_fontsize() >= 8:
            label.set_fontweight("semibold")
    for text in figure.findobj(Text):
        weight = text.get_fontweight()
        strong = weight in ("bold", "semibold", "demibold", "heavy") or isinstance(weight, int) and weight >= 600
        text.set_fontfamily(list(dict.fromkeys([semibold if strong else regular, *text.get_fontfamily(), "DejaVu Sans"])))
        text.set_fontweight("semibold" if strong else "normal")
        if isinstance(text.get_color(), str) and text.get_color() in ("black", "k", "#000000"):
            text.set_color(INK)


def _paper(figure):
    from matplotlib.collections import PathCollection
    from matplotlib.text import Text

    width, height = figure.get_size_inches()
    scale = PAPER_WIDTH / width
    figure.set_size_inches(PAPER_WIDTH, max(2.45, height * scale), forward=False)
    for ax in figure.axes:
        if ax.name != "rectilinear" or ax.get_label() == "<colorbar>":
            continue
        if not ax.images and ax.axison:
            for side in ("right", "top"):
                if ax.spines[side].get_visible() and ax.spines["left"].get_visible():
                    ax.spines[side].set_visible(False)
        for spine in ax.spines.values():
            spine.set_linewidth(.6)
            spine.set_edgecolor(INK)
        # Keep intentional tick lengths (e.g. zero in matrices and risk tables).
        ax.tick_params(which="major", labelsize=7, width=.55, pad=2, color=INK)
        ax.set_axisbelow(True)
        for grid in ax.get_xgridlines() + ax.get_ygridlines():
            grid.set_linewidth(.4)
            grid.set_color("#b7c3cd")
            grid.set_alpha(.42)
        for line in ax.lines:
            line.set_linewidth(max(.5, min(1.8, line.get_linewidth() * scale ** .65)) if line.get_linewidth() else 0)
            line.set_markersize(line.get_markersize() * min(1, scale ** .5))
        for points in ax.collections:
            if isinstance(points, PathCollection):
                if points.get_sizes().size:
                    points.set_sizes(points.get_sizes() * min(1, scale ** .6))
                # Bound the size of large vector files without sampling away points.
                if len(points.get_offsets()) > 5000:
                    points.set_rasterized(True)
    for text in figure.findobj(Text):
        size = text.get_fontsize()
        if size != 7:
            text.set_fontsize(max(6, min(8, size * min(1, scale ** .5))))


def _append(directory, files):
    target = directory / BUNDLE
    if target.is_symlink():
        raise ValueError("Invalid figure archive")
    with ZipFile(target, "a", compression=ZIP_DEFLATED, compresslevel=4) as archive:
        for name, data in files.items():
            if name in archive.namelist():
                raise ValueError(f"Duplicate artwork: {name}")
            archive.writestr(name, data)


def merge_figure(directory, source, stem):
    """Move a nested single-figure result under its study-specific name."""
    archive = source / BUNDLE
    with ZipFile(archive) as bundle:
        _append(directory, {stem + ext: bundle.read("plot" + ext) for ext in (".png", ".pdf", ".svg")})
    archive.unlink()


def volcano(figure, points, title, alpha, empty="No estimable effects", *, review_ids=None):
    """Pair the complete set of tested contrasts with a ranked, named subset."""
    from math import log10
    from matplotlib.ticker import MaxNLocator

    groups = {0: [], -1: [], 1: []}
    ranked = []
    capped = False
    for effect, adjusted, feature, lo, hi in points:
        sign = (1 if effect > 0 else -1) if adjusted <= alpha and effect != 0 else 0
        capped |= adjusted < 1e-300
        groups[sign].append((effect, -log10(max(adjusted, 1e-300))))
        ranked.append((adjusted, -abs(effect), feature, effect, lo, hi, sign))
    if not ranked:
        axis = figure.subplots()
        axis.set(title=title, xticks=[], yticks=[])
        axis.text(.5, .5, empty, ha="center", va="center", transform=axis.transAxes)
        return

    axis, effects = figure.subplots(1, 2, width_ratios=(1.42, 1))
    axis.set(xlabel="Log₂ fold change (comparison / reference)",
             ylabel="−log₁₀(BH-adjusted P)" + (" · capped at 300" if capped else ""), title=title)
    styles = {0: ("Other", "#63758b", "o"), -1: ("Lower", BLUE, "v"), 1: ("Higher", ORANGE, "^")}
    small = len(ranked) <= 80
    for key, (name, color, shape) in styles.items():
        rows = groups[key]
        if rows:
            size = (46 if key else 24) if small else (13 if key else 6)
            axis.scatter(*zip(*rows), marker=shape, s=size, linewidths=.45 if small else 0,
                         edgecolors="white", color=color, alpha=.96 if key else (.78 if small else .42),
                         label=f"{name} ({len(rows):,})", zorder=3 if key else 2)
    axis.axvline(0, color="#7a899c", linewidth=.65, zorder=0)
    threshold = -log10(alpha)
    axis.axhline(threshold, color=INK, linestyle=(0, (4, 3)), linewidth=.85, zorder=0)
    largest = max(abs(row[3]) for row in ranked) or 1
    top = max(threshold, max(y for group in groups.values() for _, y in group))
    axis.set(xlim=(-1.12 * largest, 1.12 * largest), ylim=(-.04 * top, 1.09 * top))
    axis.legend(loc="upper center", bbox_to_anchor=(.5, -.18), frameon=False, ncols=3,
                handletextpad=.25, columnspacing=.9, handlelength=1.1)
    if review_ids is None:
        selected = sorted(ranked)[:8]
        panel_title = "Features ranked by adjusted P"
    else:
        mapping = {row[2]: row for row in ranked}
        selected = [mapping[name] for name in review_ids]
        panel_title = "Candidates by 95% CI distance from zero"
        if not selected:
            effects.set(title="Protein candidates", xticks=[], yticks=[])
            effects.text(.5, .5, "No proteins passed the BH threshold", ha="center", va="center",
                         transform=effects.transAxes)
            effects.spines[:].set_visible(False)
            return
    has_ci = all(row[4] is not None and row[5] is not None for row in selected)
    labels = []
    bound = 0
    for i, (_, _, name, effect, lo, hi, sign) in enumerate(selected):
        if not name.isascii() or not name.isprintable():
            name = f"Rank {i + 1}"
        elif len(name) > 20:
            name = f"{i + 1}  {name[:8]}…{name[-7:]}"
        labels.append(name)
        _, color, shape = styles[sign]
        if i % 2 == 0:
            effects.axhspan(i - .5, i + .5, facecolor="#edf2f7", zorder=0)
        if has_ci:
            effects.hlines(i, lo, hi, color=color, linewidth=1.55, zorder=2)
            effects.vlines([lo, hi], i - .09, i + .09, color=color, linewidth=.95, zorder=2)
        bound = max(bound, abs(effect), abs(lo or 0), abs(hi or 0))
        estimate = f"{effect:+.2f}" if abs(effect) >= .005 else ("0.00" if effect == 0 else f"{effect:+.2g}")
        effects.text(1.025, i, estimate, color=color, va="center",
                     transform=effects.get_yaxis_transform(), fontsize=7, fontweight="semibold")
        effects.scatter(effect, i, color=color, marker=shape, s=30 if has_ci else 45, edgecolors="white",
                        linewidths=.55, zorder=3)
    bound = (bound or 1) * 1.13
    effects.axvline(0, color=INK, linewidth=.8, zorder=1)
    effects.set(yticks=range(len(labels)), yticklabels=labels, ylim=(len(labels) - .5, -.5),
                xlim=(-bound, bound), title=panel_title,
                xlabel="Log₂ fold change" + (" (95% CI)" if has_ci else ""))
    effects.xaxis.set_major_locator(MaxNLocator(nbins=5))
    effects.spines[["left", "right", "top"]].set_visible(False)
    effects.tick_params(axis="y", length=0)
    for label in effects.get_yticklabels():
        label.set_parse_math(False)
    effects.text(.5, -.23, f"BH threshold   ·   adjusted P ≤ {alpha:g}",
                 transform=effects.transAxes, ha="center", va="top", fontsize=7, color=INK)


def save_figure(figure, png, svg=None, *, pdf=None, slides=False):
    from matplotlib import rc_context

    png = Path(png)
    if not slides:
        _paper(figure)
    _typography(figure, slides)
    dpi = 300 if slides or figure.get_figheight() > 10 else PAPER_DPI
    files = {}
    with rc_context({"pdf.fonttype": 42, "svg.fonttype": "none", "text.usetex": False,
                     "svg.hashsalt": "bioagent", "savefig.facecolor": "white"}):
        for ext, path, meta in (("png", png, {"Software": None}),
                                ("svg", svg, {"Date": None, "Creator": None}),
                                ("pdf", pdf, {"CreationDate": None, "Creator": None})):
            with BytesIO() as buffer:
                figure.savefig(buffer, format=ext, dpi=dpi, metadata=meta)
                data = buffer.getvalue()
            if path is not None:
                Path(path).write_bytes(data)
            files[f"{png.stem}.{ext}"] = data
    _append(png.parent, files)
    return {"width_inches": float(figure.get_figwidth()), "height_inches": float(figure.get_figheight()),
            "png_dpi": dpi}
