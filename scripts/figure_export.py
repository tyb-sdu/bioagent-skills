"""Shared print layout and self-contained artwork for a single job directory."""

from io import BytesIO
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

BUNDLE = "figures.zip"
PAPER_WIDTH = 183 / 25.4
PAPER_DPI = 450
INK = "#253342"
BLUE = "#14618c"
ORANGE = "#b34b0f"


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
        ax.tick_params(which="major", labelsize=6.5, width=.55, pad=2)
        ax.set_axisbelow(True)
        for grid in ax.get_xgridlines() + ax.get_ygridlines():
            grid.set_linewidth(.4)
            grid.set_color("#b7c3cd")
            grid.set_alpha(.42)
        for line in ax.lines:
            line.set_linewidth(max(.5, min(1.45, line.get_linewidth() * scale)) if line.get_linewidth() else 0)
            line.set_markersize(line.get_markersize() * min(1, scale ** .5))
        for points in ax.collections:
            if isinstance(points, PathCollection):
                if points.get_sizes().size:
                    points.set_sizes(points.get_sizes() * min(1, scale))
                # Bound the size of large vector files without sampling away points.
                if len(points.get_offsets()) > 5000:
                    points.set_rasterized(True)
    for text in figure.findobj(Text):
        size = text.get_fontsize()
        # Tick labels may be regenerated at draw time. Keep their nominal 6.5 pt size.
        if size != 6.5:
            text.set_fontsize(max(5.5, min(8, size * min(1, scale ** .5))))
        if isinstance(text.get_color(), str) and text.get_color() in ("black", "k", "#000000"):
            text.set_color(INK)
    for ax in figure.axes:
        ax.title.set_fontsize(8)
        ax.title.set_fontweight("medium")
        for label in (ax.xaxis.label, ax.yaxis.label):
            label.set_fontsize(7.25)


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


def volcano(axis, points, title, alpha, empty="No estimable effects"):
    """Draw only tested effects, emphasizing sign by shape as well as color."""
    from math import log10

    groups = {0: [], -1: [], 1: []}
    capped = False
    for effect, adjusted in points:
        sign = (1 if effect > 0 else -1) if adjusted <= alpha and effect != 0 else 0
        capped |= adjusted < 1e-300
        groups[sign].append((effect, -log10(max(adjusted, 1e-300))))
    axis.set(xlabel="Log₂ fold change (comparison / reference)",
             ylabel="−log₁₀(BH-adjusted P)" + (" · capped at 300" if capped else ""), title=title)
    if not any(groups.values()):
        axis.text(.5, .5, empty, ha="center", va="center", transform=axis.transAxes)
        axis.set(xticks=[], yticks=[])
        return
    for key, name, color, shape in ((0, "Other tested", "#7d8994", "o"), (-1, "Lower", BLUE, "v"),
                                    (1, "Higher", ORANGE, "^")):
        rows = groups[key]
        if rows:
            axis.scatter(*zip(*rows), marker=shape, s=14 if key else 8, linewidths=0, color=color,
                         alpha=.8 if key else .48, label=f"{name} ({len(rows):,})")
    axis.axvline(0, color="#667581", linewidth=.6, zorder=0)
    axis.axhline(-log10(alpha), color=INK, linestyle="--", linewidth=.8,
                 label=f"Adjusted P = {alpha:g}", zorder=0)
    largest = max(abs(x) for group in groups.values() for x, _ in group) or 1
    axis.set_xlim(-1.06 * largest, 1.06 * largest)
    axis.legend(loc="upper center", bbox_to_anchor=(.5, -.16), frameon=False, fontsize=8, ncols=4,
                handletextpad=.45, columnspacing=1.2)


def save_figure(figure, png, svg=None, *, pdf=None, slides=False):
    from matplotlib import rc_context

    png = Path(png)
    if not slides:
        _paper(figure)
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
