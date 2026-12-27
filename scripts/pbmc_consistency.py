"""One-pass review of reference labels. Do not propagate or create labels."""
MIN_NEIGHBORS = 2
MIN_FRACTION = .25
MIN_RECOVERY_SCORE = .90
MIN_PLATELET_SHARE = .005
# Fixed human PBMC reference panels. Do not add together historical and current gene symbols.
PLATELET_CORE = ("PPBP", "PF4", "TUBB1", "GP9")
PLATELET_EXTRA = ("NRGN", "GNG11", "CAVIN2", "CLU", "RGS18")
DC_CORE = ("FCER1A", "CLEC10A", "CD1C")
LEUKOCYTE = ("CD3D", "CD3E", "MS4A1", "CD79A", "CD14", "FCGR3A", "LYZ", "KLRD1", "NKG7", "GNLY",
             "CD74", "HLA-DRA")
ERYTHROID = ("GYPA", "HBA1", "HBA2", "HBB")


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

    # Select one symbol per gene and record the actual symbol used by the data.
    extra = tuple("SDPR" if g == "CAVIN2" and g not in index else g for g in PLATELET_EXTRA)
    raw = np.asarray([r[0] for r in mapped], dtype=str)
    score = np.asarray([r[2] for r in mapped], dtype=float)
    eligible = (review["reason"] == "weak_neighborhood") & (score >= MIN_RECOVERY_SCORE)
    anchor, _, _ = panel(PLATELET_CORE)
    platelet, mass, pgenes = panel(PLATELET_CORE + extra)
    dc_anchor, _, dgenes = panel(DC_CORE)
    cd45, _, cdgenes = panel(("PTPRC",))
    white, _, wgenes = panel(LEUKOCYTE)
    red, _, rgenes = panel(ERYTHROID)
    # Mixed profiles and panels lacking the countermarkers remain on the review list.
    covered = bool(cdgenes and len(wgenes) >= 2 and len(rgenes) >= 2 and dgenes)
    mixed = (cd45 > 0) | (white >= 2) | (red >= 2) | (dc_anchor > 0) | signals["dc_rescue"]
    platelet_ok = ((raw == "Platelet") & (anchor >= 1) & (platelet >= 2) & (mass >= MIN_PLATELET_SHARE)
                   & covered & ~mixed)
    keep = eligible & platelet_ok & ~signals["rescue_conflict"]
    return {"label": np.where(keep, raw, review["label"]),
            "reason": np.where(keep, "marker_recovery", review["reason"]), "recovered": keep,
            "platelet_core": anchor, "platelet_hits": platelet, "platelet_share": mass,
            "cd45": cd45, "leukocyte": white, "erythroid": red, "dc_core": dc_anchor, "mixed": mixed,
            "countermarkers_covered": covered,
            "genes": {"platelet": pgenes, "dc": dgenes, "cd45": cdgenes, "leukocyte": wgenes, "erythroid": rgenes},
            "min_score": MIN_RECOVERY_SCORE}
