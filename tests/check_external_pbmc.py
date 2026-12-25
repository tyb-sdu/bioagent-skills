"""Compare PBMC marker support against SeuratData IFNB control annotations."""

import hashlib
import json
import os
from pathlib import Path

import numpy as np
from scipy.io import mmread

from bioagent_skills import singlecell, singlecell_cluster as cluster


def main(root):
    matrix = mmread(root / "ifnb.mtx").T.tocsr().astype(float)
    symbols = np.asarray((root / "ifnb-genes.txt").read_text().splitlines())
    labels = np.asarray((root / "ifnb-labels.txt").read_text().splitlines())
    assert matrix.shape == (len(labels), len(symbols)) and {"Mk", "DC"} <= set(labels)
    totals = np.asarray(matrix.sum(axis=1)).ravel()
    assert np.all(totals > 0)
    norm = singlecell.log_normalize(matrix, totals)
    mt = np.char.startswith(symbols, "MT-")
    _, _, graph = singlecell.fit_embedding(norm, feature_mask=~mt, keep_graph=True)
    clusters = cluster._cluster(graph, cluster.DEFAULT_RESOLUTION)
    summaries = cluster._summaries(norm, clusters, np.repeat("CTRL", len(labels)), symbols, symbols, mt, cluster.PBMC)[0]
    predicted = {row[0]: row[4] for row in summaries}
    result = {"cells": len(labels), "source_sha256": hashlib.sha256((root / "ifnb.tar.gz").read_bytes()).hexdigest()}
    index, _ = cluster._symbol_index(symbols)
    for label, broad, markers in (("DC", "Dendritic cell", ("CD1C", "CLEC10A", "FCER1A")),
                                  ("Mk", "Platelet", ("PPBP", "PF4", "GNG11", "TUBB1", "GP9"))):
        expected = labels == label
        def metrics(mask):
            return {"matched": int(sum(expected & mask)), "other": int(sum(~expected & mask))}
        genes = [gene for gene in markers if gene in index]
        count = matrix[:, [index[gene] for gene in genes]].getnnz(axis=1)
        neighbor_support = (graph @ (count > 0).astype(float)) / np.asarray(graph.sum(axis=1)).ravel()
        result[label] = {"n": int(expected.sum()), "genes": genes,
                         "cluster": metrics(np.asarray([predicted[g] == broad for g in clusters])),
                         "codetected": metrics(count >= 2),
                         "neighborhood": metrics((count >= 1) & (neighbor_support >= .25))}
    print(json.dumps(result))
    (root / "ifnb-check.json").write_text(json.dumps(result, indent=2))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this benchmark on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]))
