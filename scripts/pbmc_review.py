"""Supplementary within-cluster marker evidence. Never changes cluster assignments."""

DC = ("CD1C", "CLEC10A", "FCER1A")
PLATELET = ("PPBP", "PF4", "GNG11", "TUBB1", "GP9")
MIN_DC_SUPPORT = .25
MIN_PLATELET_FRACTION = .02


def examine(counts, graph, index):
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
    weights = np.asarray(network.sum(axis=1)).ravel()
    positive = (dendritic > 0).any(axis=1)
    fraction = np.divide(network @ positive.astype(float), weights, out=np.zeros(len(weights)), where=weights > 0)
    neighbors = np.asarray((network[:, positive] > 0).sum(axis=1)).ravel()
    dc_marked = (len(dc) >= 2) & positive & (fraction >= MIN_DC_SUPPORT) & (neighbors >= 2)
    totals = np.asarray(counts.sum(axis=1)).ravel()
    share = np.divide(platelet.sum(axis=1), totals, out=np.zeros(len(weights)), where=totals > 0)
    mk_marked = ((platelet > 0).sum(axis=1) >= 2) & (share >= MIN_PLATELET_FRACTION)
    conflict = dc_marked & mk_marked
    return {"dc": dc_marked & ~conflict, "platelet": mk_marked & ~conflict, "conflict": conflict,
            "dc_support": fraction, "dc_neighbors": neighbors, "platelet_fraction": share,
            "dc_genes": dc, "platelet_genes": mk, "dc_expression": dendritic, "platelet_expression": platelet}
