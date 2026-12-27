"""Supplementary marker evidence for rare PBMC lineages.

The original ``dc`` and ``platelet`` flags are deliberately conservative and
remain backwards compatible.  The ``*_rescue`` masks below are a second,
cell-level review pass.  They use a marker module instead of a single gene and
are exposed as review candidates rather than silently changing a Leiden label.
This keeps the false-positive control of the primary annotation while making
rare populations visible when they do not form a separate cluster.
"""

DC = ("CD1C", "CLEC10A", "FCER1A")
PLATELET = ("PPBP", "PF4", "GNG11", "TUBB1", "GP9")
MIN_DC_SUPPORT = .25
MIN_PLATELET_FRACTION = .02
# Rescue thresholds are intentionally different from the primary flags.  A
# rescue candidate must still express a module, but it does not need to have
# enough neighbours to form a cluster.  The result is a review suggestion,
# never an automatic cluster annotation.
MIN_RESCUE_DC_SUPPORT = .10
MIN_RESCUE_DC_SCORE = .45
MIN_RESCUE_PLATELET_FRACTION = .01
SHUFFLES, SEED = 199, 70319


def _dc_hits(network, binary, degree, positive):
    import numpy as np

    support = np.divide(network @ positive.astype(float), degree, out=np.zeros(len(degree)), where=degree > 0)
    neighbors = binary @ positive.astype(int)
    return positive & (support >= MIN_DC_SUPPORT) & (neighbors >= 2), support, neighbors


def examine(counts, graph, index, samples):
    """Use unique gene symbols and the original cell ordering of the fitted neighbor graph."""
    import numpy as np

    def panel(symbols):
        matched = [symbol for symbol in symbols if symbol in index]
        return matched, counts[:, [index[s] for s in matched]].toarray()

    dc, dendritic = panel(DC)
    mk, platelet = panel(PLATELET)
    network = graph.tocsr(copy=True)
    network.setdiag(0)
    network.eliminate_zeros()
    binary = network.astype(bool).astype(int)
    weights = np.asarray(network.sum(axis=1)).ravel()
    positive = (dendritic > 0).any(axis=1)
    dc_marked, fraction, neighbors = _dc_hits(network, binary, weights, positive)
    if len(dc) < 2:
        dc_marked[:] = False
    dc_count = (dendritic > 0).sum(axis=1)
    # A module score is based on log-transformed counts, so one very large
    # ambient count cannot dominate all markers.  The score is normalized to
    # the two-marker evidence level used by the rescue rule.
    dc_score = np.log1p(dendritic).sum(axis=1) / np.log1p(3.0)
    # A whole-dataset background check, not a per-cell significance test.
    # Preserve within-sample prevalence and use the same graph and hit rule.
    background = []
    if dc_marked.any():
        rng = np.random.default_rng(SEED)
        strata = [np.flatnonzero(samples == label) for label in np.unique(samples)]
        shuffled = np.empty_like(positive)
        for _ in range(SHUFFLES):
            for rows in strata:
                shuffled[rows] = rng.permutation(positive[rows])
            background.append(int(_dc_hits(network, binary, weights, shuffled)[0].sum()))
    upper = int(np.quantile(background, .95, method="higher")) if background else None
    raw = int(dc_marked.sum())
    above_background = upper is not None and raw > upper
    totals = np.asarray(counts.sum(axis=1)).ravel()
    share = np.divide(platelet.sum(axis=1), totals, out=np.zeros(len(weights)), where=totals > 0)
    mk_count = (platelet > 0).sum(axis=1)
    mk_marked = (mk_count >= 2) & (share >= MIN_PLATELET_FRACTION)
    conflict = dc_marked & mk_marked
    # The rescue pass uses explicit two-marker evidence.  For DCs, a single
    # high-quality marker can be rescued only when the local graph also has
    # support.  Platelet rescue uses two platelet markers and a lower count
    # fraction because platelet RNA is often sparse in droplet data.
    dc_candidate_raw = ((dc_count >= 2) | ((dc_count >= 1) & (dc_score >= MIN_RESCUE_DC_SCORE)
                                           & (fraction >= MIN_RESCUE_DC_SUPPORT)))
    platelet_candidate_raw = (mk_count >= 2) & (share >= MIN_RESCUE_PLATELET_FRACTION)
    rescue_conflict = dc_candidate_raw & platelet_candidate_raw
    dc_rescue = dc_candidate_raw & ~rescue_conflict
    platelet_rescue = platelet_candidate_raw & ~rescue_conflict
    return {"dc": dc_marked & ~conflict & above_background, "platelet": mk_marked & ~conflict, "conflict": conflict,
            "dc_screen": dc_marked, "background": {"screened": raw, "shuffles": len(background),
            "seed": SEED, "upper_95": upper, "above_background": above_background},
            "dc_rescue": dc_rescue & ~rescue_conflict, "platelet_rescue": platelet_rescue & ~rescue_conflict,
            "rescue_conflict": rescue_conflict,
            "dc_marker_count": dc_count, "dc_module_score": dc_score,
            "platelet_marker_count": mk_count,
            "dc_support": fraction, "dc_neighbors": neighbors, "platelet_fraction": share,
            "dc_genes": dc, "platelet_genes": mk, "dc_expression": dendritic, "platelet_expression": platelet}
