"""Compare PBMC marker support separately against each arm of SeuratData IFNB."""

import hashlib
import json
import os
from pathlib import Path

import numpy as np
from scipy.io import mmread

from bioagent_skills import pbmc_review, singlecell, singlecell_cluster as cluster


def evaluate(root, prefix):
    from score_accuracy import binary, labels as score_labels, report
    matrix = mmread(root / (prefix + ".mtx")).T.tocsr().astype(float)
    symbols = np.asarray((root / "ifnb-genes.txt").read_text().splitlines())
    labels = np.asarray((root / (prefix + "-labels.txt")).read_text().splitlines())
    assert matrix.shape == (len(labels), len(symbols)) and {"Mk", "DC"} <= set(labels)
    totals = np.asarray(matrix.sum(axis=1)).ravel()
    assert np.all(totals > 0)
    norm = singlecell.log_normalize(matrix, totals)
    mt = np.char.startswith(symbols, "MT-")
    _, _, graph = singlecell.fit_embedding(norm, feature_mask=~mt, keep_graph=True)
    clusters = cluster._cluster(graph, cluster.DEFAULT_RESOLUTION)
    summaries = cluster._summaries(norm, clusters, np.repeat(prefix, len(labels)), symbols, symbols, mt, cluster.PBMC)[0]
    predicted = {row[0]: row[4] for row in summaries}
    # Match conventional broad labels only. Leave mixed/ambiguous populations out and count them.
    broad = {"CD4 Naive T": "T cell", "CD4 Memory T": "T cell", "CD8 T": "T cell",
             "B": "B cell", "B Activated": "B cell", "NK": "NK cell", "CD14 Mono": "Monocyte",
             "CD16 Mono": "Monocyte", "DC": "Dendritic cell", "Mk": "Platelet"}
    ix = [i for i, target in enumerate(labels) if target in broad]
    detail = score_labels([broad[labels[i]] for i in ix], [predicted[clusters[i]] or "" for i in ix],
                          [clusters[i] for i in ix])
    report(prefix, **detail, omitted=sorted(set(labels) - broad.keys()), excluded=len(labels)-len(ix))
    result = {"cells": len(labels), "source_sha256": hashlib.sha256((root / "ifnb.tar.gz").read_bytes()).hexdigest()}
    index, _ = cluster._symbol_index(symbols)
    signals = pbmc_review.examine(matrix, graph, index, np.repeat(prefix, len(labels)))
    result["dc_background"] = signals["background"]
    result["broad_agreement"] = detail
    rescue_labels = np.full(len(labels), "", dtype=object)
    rescue_labels[signals["conflict"]] = "Conflict"
    rescue_labels[signals["dc_rescue"]] = "Dendritic cell"
    rescue_labels[signals["platelet_rescue"]] = "Platelet"
    rescue_metrics = {}
    from score_accuracy import binary
    for target, flag in (("Dendritic cell", "dc"), ("Platelet", "platelet")):
        expected = labels == ("DC" if flag == "dc" else "Mk")
        predicted = rescue_labels == target
        tp = int((expected & predicted).sum())
        fp = int((~expected & predicted).sum())
        rescue_metrics[flag] = binary(tp, fp, int(expected.sum()), len(labels))
        report(prefix + "-rescue-" + flag, **rescue_metrics[flag])
    result["rescue"] = rescue_metrics
    assert all(metric["precision"] is not None and metric["recall"] > 0
               for metric in rescue_metrics.values())
    for label, broad, markers in (("DC", "Dendritic cell", ("CD1C", "CLEC10A", "FCER1A")),
                                  ("Mk", "Platelet", ("PPBP", "PF4", "GNG11", "TUBB1", "GP9"))):
        expected = labels == label
        def metrics(mask):
            return {"matched": int(sum(expected & mask)), "other": int(sum(~expected & mask))}
        genes = [gene for gene in markers if gene in index]
        count = matrix[:, [index[gene] for gene in genes]].getnnz(axis=1)
        neighbor_support = (graph @ (count > 0).astype(float)) / np.asarray(graph.sum(axis=1)).ravel()
        result[label] = {"n": int(expected.sum()), "genes": genes,
                         "review": metrics(signals["dc" if label == "DC" else "platelet"]),
                         "cluster": metrics(np.asarray([predicted[g] == broad for g in clusters])),
                         "codetected": metrics(count >= 2),
                         "neighborhood": metrics((count >= 1) & (neighbor_support >= .25))}
    print(prefix, json.dumps(result), flush=True)
    assert result["dc_background"]["above_background"]
    for flag in ("DC", "Mk"):
        review = result[flag]["review"]
        report(prefix + "-" + flag, **binary(review["matched"], review["other"], result[flag]["n"], len(labels)))
        assert review["matched"] > review["other"] and review["matched"] > 0
    return result


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this benchmark on GitHub Actions.")
    root = Path(os.environ["RUNNER_TEMP"])
    results = {"CTRL": evaluate(root, "ifnb"), "STIM": evaluate(root, "second")}
    (root / "ifnb-check.json").write_text(json.dumps(results, indent=2))
