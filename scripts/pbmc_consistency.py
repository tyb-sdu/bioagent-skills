"""One-pass review of reference labels. Do not propagate or create labels."""
MIN_NEIGHBORS = 2
MIN_FRACTION = .25
MIN_RECOVERY_SCORE = .90
# Fixed human PBMC reference panels. Do not add together historical and current gene symbols.
PLATELET_CORE = ("PPBP", "PF4", "TUBB1", "GP9")
PLATELET_EXTRA = ("NRGN", "GNG11", "CAVIN2", "CLU", "RGS18")
DC_CORE = ("FCER1A", "CLEC10A", "CD1C")
DC_EXTRA = ("ENHO", "GSN", "SLC38A1", "NDRG2", "AFF3")


def assess(graph, candidates, signals):
    """Measure same-label support using the original graph, never a cell's own prediction."""
    import numpy as np

    labels = np.asarray(candidates, dtype=str)
    n = len(labels)
    network = graph.astype(float, copy=True).tocsr()
    if network.shape != (n, n) or labels.shape != (n,):
        raise ValueError("Inconsistent PBMC graph and label dimensions")
    network.sum_duplicates()
    network.setdiag(0)
    network.eliminate_zeros()
    if not np.isfinite(network.data).all() or np.any(network.data < 0):
        raise ValueError("Invalid PBMC graph weights")
    # Keep abstentions in the denominator. A single high-weight edge cannot supply two votes.
    totals = np.asarray(network.sum(axis=1)).ravel()
    connected = network.astype(bool).astype(int)
    count = np.zeros(n, dtype=int)
    share = np.zeros(n)
    for label in np.unique(labels):
        if not label:
            continue
        same = labels == label
        count[same] = (connected @ same.astype(int))[same]
        w = network @ same.astype(float)
        share[same] = np.divide(w, totals, out=np.zeros(n), where=totals > 0)[same]
    supported = (count >= MIN_NEIGHBORS) & (share >= MIN_FRACTION)
    marker = (((labels == "Dendritic cell") & signals["dc_rescue"]) |
              ((labels == "Platelet") & signals["platelet_rescue"]))
    reason = np.select([labels == "", signals["rescue_conflict"], supported, marker],
                       ["unassigned", "marker_conflict", "neighbors", "rare_markers"], default="weak_neighborhood")
    keep = (reason == "neighbors") | (reason == "rare_markers")
    return {"label": np.where(keep, labels, ""), "reason": reason, "count": count, "share": share}


def recover(matrix, index, mapped, review, signals):
    """Revisit only unsupported original calls. Use log1p(CP10k) and unique symbols, no label propagation."""
    import numpy as np

    def panel(genes):
        matched = [s for s in genes if s in index]
        x = matrix[:, [index[g] for g in matched]].toarray()
        return (x > 0).sum(axis=1), np.expm1(x).sum(axis=1) / 10000, matched

    selected = dict(index)
    if "CAVIN2" not in selected and "SDPR" in selected:
        selected["CAVIN2"] = selected["SDPR"]
    index = selected
    raw = np.asarray([r[0] for r in mapped], dtype=str)
    score = np.asarray([r[2] for r in mapped], dtype=float)
    eligible = (review["reason"] == "weak_neighborhood") & (score >= MIN_RECOVERY_SCORE)
    anchor, _, first = panel(PLATELET_CORE)
    platelet, mass, pgenes = panel(PLATELET_CORE + PLATELET_EXTRA)
    dc_anchor, _, second = panel(DC_CORE)
    dc, _, dgenes = panel(DC_CORE + DC_EXTRA)
    platelet_ok = ((raw == "Platelet") & (anchor >= 1) & (platelet >= 2) & (mass >= .005)
                   & ~signals["dc_rescue"] & (dc_anchor == 0))
    dc_ok = ((raw == "Dendritic cell") & (dc_anchor >= 1) & (dc >= 2) & (review["count"] >= 2)
             & ~signals["platelet_rescue"] & (anchor == 0))
    keep = eligible & (platelet_ok | dc_ok) & ~signals["rescue_conflict"]
    return {"label": np.where(keep, raw, review["label"]),
            "reason": np.where(keep, "marker_recovery", review["reason"]), "recovered": keep,
            "platelet_core": anchor, "platelet_hits": platelet, "platelet_share": mass,
            "dc_core": dc_anchor, "dc_hits": dc, "genes": {"platelet": pgenes, "dc": dgenes},
            "min_score": MIN_RECOVERY_SCORE}
