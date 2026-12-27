"""Compare PBMC marker support separately against each arm of SeuratData IFNB."""

import hashlib
import json
import os
from pathlib import Path

import numpy as np
from scipy.io import mmread

from bioagent_skills import pbmc_consistency, pbmc_reference, pbmc_review, singlecell, singlecell_cluster as cluster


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
    insufficient, empty = pbmc_reference.project(norm[:1], {})
    assert insufficient["status"] == "insufficient_coverage" and not empty
    info, mapped = pbmc_reference.project(norm, index)
    assert info["status"] == "computed" and len(mapped) == len(labels)
    candidates = np.asarray([r[0] for r in mapped])
    atlas = score_labels([broad[labels[i]] for i in ix], [mapped[i][0] for i in ix],
                         [clusters[i] for i in ix])
    report(prefix + "-reference", **atlas, matched_genes=info["matched"], excluded=len(labels)-len(ix))
    result["reference"] = {"model": info, "agreement": atlas}
    for target, flag in (("DC", "dc"), ("Mk", "platelet")):
        expected, chosen = labels == target, candidates == broad[target]
        full = binary(int((expected & chosen).sum()), int((~expected & chosen).sum()),
                      int(expected.sum()), len(labels))
        report(prefix + "-reference-" + flag, **full)
        assert full["tp"] > full["fp"]
    assert atlas["overall_agreement"] > .85 and atlas["macro_recall"] > detail["macro_recall"]
    signals = pbmc_review.examine(matrix, graph, index, np.repeat(prefix, len(labels)))
    check = pbmc_consistency.assess(graph, candidates, signals)
    passed = check["label"]
    assert np.all((passed == "") | (passed == candidates))
    verified = score_labels([broad[labels[i]] for i in ix], [str(passed[i]) for i in ix],
                            [clusters[i] for i in ix])
    result["reviewed"] = {"agreement": verified}
    restored = pbmc_consistency.recover(norm, index, mapped, check, signals)
    updated = restored["label"]
    assert np.all((updated == passed) | ((check["reason"] == "weak_neighborhood") & (updated == candidates)))
    rescued = score_labels([broad[labels[i]] for i in ix], [str(updated[i]) for i in ix], [clusters[i] for i in ix])
    result["recovered"] = {"agreement": rescued, "matched": restored["genes"]}
    assert restored["countermarkers_covered"]
    assert np.all(updated[restored["recovered"]] == "Platelet")
    report(prefix + "-recovered", **rescued, excluded=len(labels)-len(ix))
    for target, flag in (("DC", "dc"), ("Mk", "platelet")):
        expected, chosen = labels == target, updated == broad[target]
        full = binary(int((expected & chosen).sum()), int((~expected & chosen).sum()),
                      int(expected.sum()), len(labels))
        report(prefix + "-recovered-" + flag, **full)
        result["recovered"][flag] = full
    report(prefix + "-reviewed", **verified, excluded=len(labels)-len(ix))
    assert verified["assigned"] - verified["correct"] < atlas["assigned"] - atlas["correct"]
    assert verified["correct"] >= .95 * atlas["correct"]
    for target, flag in (("DC", "dc"), ("Mk", "platelet")):
        expected, chosen = labels == target, passed == broad[target]
        full = binary(int((expected & chosen).sum()), int((~expected & chosen).sum()),
                      int(expected.sum()), len(labels))
        report(prefix + "-reviewed-" + flag, **full)
        result["reviewed"][flag] = full
        assert result["recovered"][flag]["tp"] >= full["tp"]
        assert result["recovered"][flag]["fp"] == full["fp"], result["recovered"][flag]
    assert result["recovered"]["platelet"]["tp"] > result["reviewed"]["platelet"]["tp"]
    result["dc_background"] = signals["background"]
    result["broad_agreement"] = detail
    assert not np.any(signals["dc_rescue"] & signals["platelet_rescue"])
    rescue_metrics = {}
    for target, flag in (("DC", "dc"), ("Mk", "platelet")):
        expected = labels == target
        candidates = signals[flag + "_rescue"]
        tp = int((expected & candidates).sum())
        fp = int((~expected & candidates).sum())
        rescue_metrics[flag] = binary(tp, fp, int(expected.sum()), len(labels))
        report(prefix + "-rescue-" + flag, **rescue_metrics[flag])
    result["rescue"] = rescue_metrics
    assert all(metric["tp"] > metric["fp"] and metric["recall"] > 0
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


def review_edges():
    from scipy.sparse import csr_matrix

    # Includes a self-loop, an isolated pair, an unresolved cell, a marker rescue and a conflict.
    graph = csr_matrix([[9, 1, 0, 0, 0, 0], [1, 0, 1, 6, 0, 0], [0, 1, 0, 0, 0, 0],
                        [0, 6, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0]])
    flags = {key: np.zeros(6, dtype=bool) for key in ("dc_rescue", "platelet_rescue", "rescue_conflict")}
    flags["platelet_rescue"][4] = True
    flags["rescue_conflict"][5] = True
    predictions = ["B cell"]*3 + ["", "Platelet", "Dendritic cell"]
    review = pbmc_consistency.assess(graph, predictions, flags)
    assert review["label"].tolist() == ["", "B cell", "", "", "Platelet", ""]
    assert review["count"][0] == 1 and review["share"][1] == .25 and graph[0, 0] == 9
    assert review["reason"].tolist() == ["weak_neighborhood", "neighbors", "weak_neighborhood",
                                         "unassigned", "rare_markers", "marker_conflict"]
    permutation = np.array([4, 0, 2, 5, 3, 1])
    reordered = pbmc_consistency.assess(graph[permutation][:, permutation], np.asarray(predictions)[permutation],
                                        {k: v[permutation] for k, v in flags.items()})
    assert np.array_equal(reordered["label"], review["label"][permutation])


def rare_edges():
    from scipy.sparse import csr_matrix
    names = ["PPBP", "SDPR", "FCER1A", "ENHO", "NRGN", "PTPRC", "CD3D", "CD3E", "HBA1", "HBB"]
    index = {name: i for i, name in enumerate(names)}
    # Absent core, weak mass, opposing lineage, low score, conflict, unassigned and already supported.
    x = [[40, 20, 0, 0, 0], [0, 30, 0, 0, 40], [3, 2, 0, 0, 0], [40, 20, 1, 0, 0]]
    x += [[40, 20, 0, 0, 0]]*5 + [[0, 0, 10, 30, 0]]*2
    x = [row + [0]*5 for row in x] + [[40, 20, 0, 0, 0] + tail for tail in
                                      ([1, 0, 0, 0, 0], [0, 1, 1, 0, 0], [0, 0, 0, 1, 1])]
    labels = ["Platelet"]*6 + ["", "Platelet", "B cell"] + ["Dendritic cell"]*2 + ["Platelet"]*3
    flags = {k: np.zeros(len(x), dtype=bool) for k in ("dc_rescue", "platelet_rescue", "rescue_conflict")}
    flags["rescue_conflict"][5] = True
    flags["platelet_rescue"][7] = True
    mapped = [(label, "candidate", .89 if i == 4 else .95) for i, label in enumerate(labels)]
    review = pbmc_consistency.assess(csr_matrix((len(x), len(x))), labels, flags)
    updated = pbmc_consistency.recover(csr_matrix(np.log1p(x)), index, mapped, review, flags)
    assert np.flatnonzero(updated["recovered"]).tolist() == [0]
    assert updated["mixed"][-3:].all()
    assert updated["reason"][7] == "rare_markers" and updated["reason"][5] == "marker_conflict"
    assert "SDPR" in updated["genes"]["platelet"]
    empty = pbmc_consistency.recover(csr_matrix(np.log1p(x)), {}, mapped, review, flags)
    assert not empty["recovered"].any() and np.array_equal(empty["label"], review["label"])
    # The modern symbol takes precedence. An alias cannot count as an additional hit.
    updated = pbmc_consistency.recover(csr_matrix(np.log1p(x)), {**index, "CAVIN2": 4}, mapped, review, flags)
    assert not updated["recovered"][0] and "SDPR" not in updated["genes"]["platelet"]


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this benchmark on GitHub Actions.")
    review_edges()
    rare_edges()
    root = Path(os.environ["RUNNER_TEMP"])
    results = {"CTRL": evaluate(root, "ifnb"), "STIM": evaluate(root, "second")}
    (root / "ifnb-check.json").write_text(json.dumps(results, indent=2))
