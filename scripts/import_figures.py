"""Counts of input rows or samples. Keep lightweight imports usable without Matplotlib."""

from base64 import b64encode
from html import escape

if __package__:
    from .figure_export import BLUE, INK, ORANGE, _append, save_figure
else:
    from figure_export import BLUE, INK, ORANGE, _append, save_figure


def _svg(title, unit, rows):
    height = 62 + 25 * len(rows)
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="150mm" height="{height / 3}mm" '
           f'viewBox="0 0 450 {height}" font-family="Source Sans 3, Segoe UI, sans-serif" font-size="10" fill="{INK}">',
           '<rect width="100%" height="100%" fill="white"/>',
           f'<text x="10" y="16" font-weight="bold">{escape(title)}</text>']
    total = sum(n for _, n, _ in rows)
    for i, (label, n, color) in enumerate(rows):
        y = 32 + i * 25
        svg.extend([f'<text x="112" y="{y+9}" text-anchor="end">{escape(label)}</text>',
                    f'<rect x="122" y="{y}" width="{220 * n / total:.2f}" height="11" fill="{color}"/>',
                    f'<text x="354" y="{y+9}">{n:,} ({100 * n / total:.1f}%)</text>'])
    svg.append(f'<text x="122" y="{height-8}">{unit} (n = {total:,})</text></svg>')
    return "".join(svg).encode()


def _counts(directory, title, unit, rows):
    try:
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure
    except ImportError:
        data = _svg(title, unit, rows)
        _append(directory, {"plot.svg": data})
        mime = "image/svg+xml"
    else:
        total = sum(n for _, n, _ in rows)
        fig = Figure(figsize=(7.2, 2.7), layout="constrained")
        FigureCanvasAgg(fig)
        axis = fig.subplots()
        for i, (_, n, color) in enumerate(rows):
            axis.barh(i, 100 * n / total, height=.52, color=color)
            axis.text(1.02, i, f"{n:,} ({100 * n / total:.1f}%)", va="center",
                      transform=axis.get_yaxis_transform())
        axis.set_yticks(range(len(rows)), [name for name, _, _ in rows])
        axis.invert_yaxis()
        axis.set(title=title, xlabel=f"{unit} (%, n = {total:,})", xlim=(0, 100))
        axis.set_xticks(range(0, 101, 20))
        axis.tick_params(axis="y", length=0)
        save_figure(fig, directory / "plot.png")
        data = (directory / "plot.png").read_bytes()
        mime = "image/png"
    return (f'<figure style="max-width:760px;margin:1.5rem 0"><img style="width:100%" '
            f'alt="{escape(title)}" src="data:{mime};base64,{b64encode(data).decode()}"></figure>')


def mapping_chart(directory, summary):
    return _counts(directory, "Ensembl to HGNC mapping", "Input rows", [
        ("Unique match", summary["matched"], BLUE),
        ("Multiple matches", summary["multiple"], ORANGE),
        ("No match", summary["unmatched"], "#657280")])


def missing_chart(directory, features, missing):
    if not features:
        return "<p>该记录只有样本元数据，无法评估表达矩阵缺失率。</p>"
    bins = [0] * 4
    for n in missing:
        index = 0 if n == 0 else 1 if 100*n <= features else 2 if 10*n <= features else 3
        bins[index] += 1
    return _counts(directory, "Missing expression values per sample", "Samples", [
        ("None", bins[0], BLUE), (">0 to 1%", bins[1], "#4884a3"),
        (">1 to 10%", bins[2], "#916729"), (">10%", bins[3], ORANGE)])
