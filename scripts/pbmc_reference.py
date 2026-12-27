"""Frozen human PBMC reference. Inputs are log1p counts per 10,000 on retained cells."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

if __package__:
    from . import pbmc_consistency
    from .figure_export import CATEGORIES, save_figure
    from .singlecell_input import SingleCellError
else:
    import pbmc_consistency
    from figure_export import CATEGORIES, save_figure
    from singlecell_input import SingleCellError

DIGEST = "3d9c3c568fda4643295d04c7a6602bd0337614c38e6710bb1610973f88c3151f"
MIN_COVERAGE = .70
MIN_CLASS_GENES = 10
MIN_SUPPORT = 2
MIN_SCORE = .60
MIN_GAP = .20
CLASSES = ("B cell", "Dendritic cell", "Monocyte", "NK cell", "Platelet", "T cell")
FILES = ("pbmc-reference.csv", "pbmc-reference.png", "pbmc-reference.svg", "pbmc-needs-review.csv",
         "pbmc-recovered.csv")


def model():
    raw = Path(__file__).with_name("pbmc-reference.json").read_bytes()
    if sha256(raw).hexdigest() != DIGEST:
        raise SingleCellError("PBMC 参考模型未通过版本校验，请重新安装完整软件包。")
    doc = json.loads(raw)
    if doc["schema"] != 1 or tuple(doc["classes"]) != CLASSES:
        raise SingleCellError("PBMC 参考模型类别与当前版本不符。")
    return doc


def project(matrix, index):
    """Use a unique-symbol index. Missing reference genes contribute zero standardized signal."""
    import numpy as np
    from scipy.special import softmax

    doc = model()
    features = doc["genes"]
    ids = {g: i for i, g in enumerate(features)}
    selected = [g for g in features if g in index]
    represented = {c: sum(g in index for g in doc["panels"][c]) for c in CLASSES}
    info = {"reference": doc["source"], "sha256": DIGEST, "doi": doc["doi"],
            "genes": len(features), "matched": len(selected), "by_class": represented,
            "min_coverage": MIN_COVERAGE, "min_class_genes": MIN_CLASS_GENES,
            "min_score": MIN_SCORE, "min_gap": MIN_GAP, "min_support": MIN_SUPPORT,
            "changes_clusters": False, "status": "insufficient_coverage"}
    if len(selected) < MIN_COVERAGE * len(features) or min(represented.values()) < MIN_CLASS_GENES:
        return info, []
    pos = [ids[g] for g in selected]
    source = [index[g] for g in selected]
    center = np.asarray(doc["center"])[pos]
    scale = np.asarray(doc["scale"])[pos]
    weights = np.asarray(doc["coefficients"])[:, pos]
    local = {g: i for i, g in enumerate(selected)}
    panels = [[local[g] for g in doc["panels"][c] if g in local] for c in CLASSES]
    rows = []
    for start in range(0, matrix.shape[0], 512):
        block = matrix[start:start+512, source].toarray()
        z = np.clip((block-center)/scale, -10, 10)
        scores = softmax(z @ weights.T + doc["intercept"], axis=1)
        order = np.argsort(-scores, axis=1, kind="stable")
        for i, (a, b) in enumerate(order[:, :2]):
            best, gap = float(scores[i, a]), float(scores[i, a]-scores[i, b])
            support = int(np.count_nonzero(block[i, panels[a]] > 0))
            status = ("few_markers" if support < MIN_SUPPORT else "low_score" if best < MIN_SCORE
                      else "ambiguous" if gap < MIN_GAP else "candidate")
            rows.append((CLASSES[a] if status == "candidate" else "", status, best, gap, support))
    info["status"] = "computed"
    info["labels"] = dict(Counter(r[0] or "Unassigned" for r in rows))
    info["decisions"] = dict(Counter(r[1] for r in rows))
    return info, rows


def export(directory, matrix, index, retained, samples, coords, clusters, labels, writer, *, graph, signals):
    import numpy as np
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    info, rows = project(matrix, index)
    if info["status"] != "computed":
        return info, {}
    original = np.flatnonzero(retained)
    group = [labels[c][0] for c in clusters]
    raw = np.asarray([r[0] for r in rows])
    review = pbmc_consistency.assess(graph, raw, signals)
    verified = pbmc_consistency.recover(matrix, index, rows, review, signals)
    recovered = verified["recovered"]
    passed = verified["label"]
    withheld = (raw != "") & (passed == "")
    info["review"] = {"min_neighbors": pbmc_consistency.MIN_NEIGHBORS,
                      "min_weight_fraction": pbmc_consistency.MIN_FRACTION,
                      "self_included": False, "unassigned_in_denominator": True, "relabel": False,
                      "reasons": dict(Counter(verified["reason"].tolist())),
                      "recovery": {"min_score": verified["min_score"], "matched_genes": verified["genes"],
                                   "min_platelet_share": pbmc_consistency.MIN_PLATELET_SHARE,
                                   "min_core": 1, "min_detected": 2, "max_leukocyte": 1, "max_erythroid": 1,
                                   "countermarkers_covered": verified["countermarkers_covered"],
                                   "counts": dict(Counter(passed[recovered].tolist()))},
                      "supported": dict(Counter(passed[passed != ""].tolist())),
                      "withheld": dict(Counter(raw[withheld].tolist()))}
    comparison = ["no_reference_call" if not r[0] else "no_cluster_call" if not g else
                  "agree" if r[0] == g else "disagree" for r, g in zip(rows, group)]
    columns = ("cell_index", "sample_id", "cluster", "cluster_candidate", "reference_candidate", "decision",
               "class_score", "score_gap", "detected_support_genes", "comparison", "reviewed_candidate",
               "review_reason", "agreeing_neighbors", "agreeing_weight_fraction", "pre_recovery_candidate",
               "recovered", "platelet_core", "platelet_hits", "platelet_share", "dc_core", "ptprc_detected",
               "leukocyte_hits", "erythroid_hits", "platelet_counter_signal")

    def record(i):
        j = original[i]
        return (int(j)+1, samples[j], clusters[i], group[i], *rows[i], comparison[i], passed[i],
                verified["reason"][i], int(review["count"][i]), float(review["share"][i]), review["label"][i],
                int(recovered[i]), int(verified["platelet_core"][i]), int(verified["platelet_hits"][i]),
                float(verified["platelet_share"][i]), int(verified["dc_core"][i]), int(verified["cd45"][i]),
                int(verified["leukocyte"][i]), int(verified["erythroid"][i]), int(verified["mixed"][i]))

    writer(directory / FILES[0], columns, (record(i) for i in range(len(rows))))
    writer(directory / FILES[3], columns, (record(i) for i in np.flatnonzero(withheld)))
    writer(directory / FILES[4], columns, (record(i) for i in np.flatnonzero(recovered)))
    # The two grey groups have different meanings. Keep the original graph coordinates.
    figure = Figure(figsize=(7.2, 3.6), layout="constrained")
    FigureCanvasAgg(figure)
    scatter, bar = figure.subplots(1, 2, width_ratios=(1.08, 1))
    colors = (*CATEGORIES[:len(CLASSES)], "#42576c", "#c6d1d9")
    categories = (*CLASSES, "Review", "Unassigned")
    called = np.where(withheld, "Review", np.where(raw == "", "Unassigned", passed))
    sizes = [int((called == label).sum()) for label in categories]
    scatter.set(title="Reviewed candidates", xlabel="UMAP 1", ylabel="UMAP 2", xticks=[], yticks=[])
    if coords is not None:
        for i in (len(CLASSES)+1, *reversed(range(len(CLASSES))), len(CLASSES)):
            mask = called == categories[i]
            if sizes[i]:
                scatter.scatter(*coords[mask].T, s=5, alpha=.78, color=colors[i], linewidths=0,
                                rasterized=len(rows) > 3000)
        if recovered.any():
            scatter.scatter(*coords[recovered].T, s=26, facecolors="none", edgecolors="#132943",
                            linewidths=.75, zorder=5)
            scatter.set_title(f"Reviewed candidates · {int(recovered.sum())} recovered")
        scatter.set_aspect("equal", adjustable="datalim")
    else:
        scatter.text(.5, .5, "UMAP unavailable", transform=scatter.transAxes, ha="center")
    bar.barh(range(len(categories)), sizes, color=colors, height=.64)
    bar.set_yticks(range(len(categories)), categories)
    bar.invert_yaxis()
    bar.set(xlabel="Cells", title="Support by cell type", xlim=(0, max(1, max(sizes))*1.35))
    for i, count in enumerate(sizes):
        bar.annotate(f"{count:,}", (count, i), xytext=(4, 0), textcoords="offset points", va="center", fontsize=8)
    save_figure(figure, directory / FILES[1], directory / FILES[2])
    return info, {"reference_assigned": len(rows)-sizes[-1], "reference_unassigned": sizes[-1],
                  "reference_supported": sum(sizes[:-2]), "reference_withheld": sizes[-2],
                  "reference_recovered": int(recovered.sum()),
                  "reference_disagreements": comparison.count("disagree")}
