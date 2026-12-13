"""Two-group tests and volcano plots for log2 quantitative omics features."""

from math import hypot, log10, sqrt
from statistics import mean, stdev


MIN_REPLICATES, ALPHA = 3, .05
FIELDS = ("status", "n_comparison_observed", "n_reference_observed", "n_complete_pairs",
          "mean_comparison_log2", "mean_reference_log2", "log2_fold_change", "ci95_lower", "ci95_upper",
          "p_value", "fdr_bh", "direction")


def compare_log2(comparison, reference, *, paired=False):
    import numpy as np
    from scipy.stats import t

    observed_a, observed_b = np.isfinite(comparison), np.isfinite(reference)
    complete = observed_a & observed_b if paired else None
    row = dict.fromkeys(FIELDS)
    row.update(n_comparison_observed=int(observed_a.sum()), n_reference_observed=int(observed_b.sum()),
               n_complete_pairs=int(complete.sum()) if paired else None)
    a = comparison[complete if paired else observed_a].tolist()
    b = reference[complete if paired else observed_b].tolist()
    row.update(mean_comparison_log2=mean(a) if a else None, mean_reference_log2=mean(b) if b else None)
    if min(len(a), len(b)) < MIN_REPLICATES:
        return {**row, "status": "insufficient_observations"}
    if paired:
        differences = [x - y for x, y in zip(a, b)]
        effect = mean(differences)
        se = stdev(differences) / sqrt(len(a))
        df = len(a) - 1
    else:
        effect = row["mean_comparison_log2"] - row["mean_reference_log2"]
        sa, sb = stdev(a) / sqrt(len(a)), stdev(b) / sqrt(len(b))
        se = hypot(sa, sb)
        df = 1 / ((sa / se)**4 / (len(a) - 1) + (sb / se)**4 / (len(b) - 1)) if se else None
    row["log2_fold_change"] = effect
    if not se:
        return {**row, "status": "zero_variance"}
    half_width = float(t.ppf(.975, df)) * se
    return {**row, "status": "tested", "ci95_lower": effect - half_width, "ci95_upper": effect + half_width,
            "p_value": float(2 * t.sf(abs(effect / se), df))}


def adjust_p_values(rows):
    from scipy.stats import false_discovery_control

    tested = [row for row in rows if row["status"] == "tested"]
    if tested:
        for row, q in zip(tested, false_discovery_control([row["p_value"] for row in tested], method="bh")):
            row["fdr_bh"] = float(q)
            effect = row["log2_fold_change"]
            row["direction"] = ("up" if effect > 0 else "down") if effect and q <= ALPHA else "none"
    return tested


def save_volcano(tested, png, svg, *, title, empty_message):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(7.8, 4.8), layout="constrained")
    FigureCanvasAgg(figure)
    ax = figure.subplots()
    for direction, label, color in (("up", "Higher in comparison", "#a42350"),
                                    ("down", "Lower in comparison", "#147d86"),
                                    ("none", "FDR > 0.05 or zero effect", "#7d8992")):
        points = [row for row in tested if row["direction"] == direction]
        if points:
            ax.scatter([row["log2_fold_change"] for row in points],
                       [-log10(max(row["fdr_bh"], 1e-300)) for row in points],
                       s=18, alpha=.65, color=color, label=label, linewidths=0)
    if tested:
        ax.axhline(-log10(ALPHA), color="#606a74", linestyle=":", linewidth=1)
        ax.axvline(0, color="#606a74", linestyle=":", linewidth=1)
        ax.legend(frameon=False, fontsize=8)
    else:
        ax.text(.5, .5, empty_message, ha="center", va="center", transform=ax.transAxes)
    ax.set(xlabel="Log2 fold change (comparison − reference)", ylabel="−log10(BH-adjusted p-value)", title=title)
    ax.grid(alpha=.17)
    figure.savefig(png, dpi=160)
    figure.savefig(svg)
