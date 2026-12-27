"""Two-group tests and volcano plots for log2 quantitative omics features."""

from math import hypot, sqrt
from statistics import mean, stdev


if __package__:
    from .figure_export import save_figure, volcano
else:
    from figure_export import save_figure, volcano


MIN_REPLICATES, ALPHA = 3, .05
FIELDS = ("status", "n_comparison_observed", "n_reference_observed", "n_complete_pairs",
          "mean_comparison_log2", "mean_reference_log2", "log2_fold_change", "ci95_lower", "ci95_upper",
          "p_value", "fdr_bh", "direction")


def compare_log2(comparison, reference, *, paired=False, min_abs_log2fc=0.0,
                 min_detection_fraction=0.0, estimate_only=False):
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
    # A minimum count alone is unsafe for larger experiments because a protein
    # observed in only a small fraction of one group can produce a spuriously
    # large fold change. Callers may require a prespecified detection fraction
    # in addition to the biological-replicate minimum.
    if (min(len(a), len(b)) < MIN_REPLICATES
            or (min_detection_fraction and
                (len(a) / len(comparison) < min_detection_fraction
                 or len(b) / len(reference) < min_detection_fraction))):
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
    if estimate_only:
        return {**row, "status": "tested"}
    half_width = float(t.ppf(.975, df)) * se
    # Invert the two-sided t interval. Reject only if it clears the entire
    # interval null [-margin, margin] on either side (Welch df are approximate).
    p = 1.0 if abs(effect) <= min_abs_log2fc else float(2 * t.sf((abs(effect) - min_abs_log2fc) / se, df))
    return {**row, "status": "tested", "ci95_lower": effect - half_width, "ci95_upper": effect + half_width,
            "p_value": p}


def adjust_p_values(rows):
    from scipy.stats import false_discovery_control

    tested = [row for row in rows if row["status"] == "tested"]
    if tested:
        for row, q in zip(tested, false_discovery_control([row["p_value"] for row in tested], method="bh")):
            row["fdr_bh"] = float(q)
            effect = row["log2_fold_change"]
            row["direction"] = ("up" if effect > 0 else "down") if effect and q <= ALPHA else "none"
    return tested


def save_volcano(tested, png, svg, *, title, empty_message, review_ids=None):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(7.2, 3.75), layout="constrained")
    FigureCanvasAgg(figure)
    points = ((row["log2_fold_change"], row["fdr_bh"], row.get("protein_id") or row["feature_id"],
               row["ci95_lower"], row["ci95_upper"]) for row in tested)
    volcano(figure, points, title, ALPHA, empty_message, review_ids=review_ids)
    save_figure(figure, png, svg)
