"""One-pass review of reference labels. Do not propagate or create labels."""
MIN_NEIGHBORS = 2
MIN_FRACTION = .25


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
