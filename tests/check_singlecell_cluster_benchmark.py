"""Check clustering and transparent label candidates on public human PBMC 3k counts."""

import csv
from collections import Counter
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import shutil
import socket
from tarfile import open as open_tar
import tempfile
from zipfile import ZipFile

import h5py
import anndata
import numpy as np
from bioagent_skills import pbmc_review, singlecell, singlecell_cluster
from scipy.sparse import csr_matrix
from scipy.io import mmread

from bioagent_skills.public_source import download
from bioagent_skills.mcp_server import read_job_summary
from bioagent_skills.singlecell_cluster import MAX_UPLOAD_BYTES, WORKFLOW_ID

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


SOURCE = ("https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/"
          "pbmc3k_filtered_gene_bc_matrices.tar.gz")
DATASET = "https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0"
ROOT = "filtered_gene_bc_matrices/hg19/"
REFERENCE = ("https://raw.githubusercontent.com/chanzuckerberg/cellxgene/"
             "68dfbcc2eb675e96c6a5e2a6b7a0d3465ccf46bc/example-dataset/pbmc3k.h5ad")
LINEAGE = {"CD4 T cells": "T cell", "CD8 T cells": "T cell", "NK cells": "NK cell",
           "CD14+ Monocytes": "Monocyte", "FCGR3A+ Monocytes": "Monocyte", "B cells": "B cell",
           "Dendritic cells": "Dendritic cell", "Megakaryocytes": "Platelet"}


def check_conflict_rules():
    # No self-votes. A single positive neighbor is insufficient. Overlap stays separate.
    panel = ["CD1C", "FCER1A", "PF4", "PPBP", "OTHER"]
    idx, _ = singlecell_cluster._symbol_index(panel)
    patterns = csr_matrix([[1, 0, 2, 1, 96], [1, 0, 0, 0, 99], [0, 1, 0, 0, 99],
                           [0, 0, 1, 1, 198], [0, 0, 1, 1, 98]])
    network = csr_matrix(np.ones((5, 5)))
    sample = np.repeat("demo", 5)
    signals = pbmc_review.examine(patterns, network, idx, sample)
    assert signals["conflict"].tolist() == [True, False, False, False, False]
    assert signals["dc_screen"].tolist() == [True, True, True, False, False]
    assert signals["background"]["upper_95"] == 3 and not signals["dc"].any()
    assert signals["platelet"].tolist() == [False, False, False, False, True]
    assert signals["platelet_rescue"].tolist() == [False, False, False, True, True]
    assert signals["rescue_conflict"].tolist() == [True, False, False, False, False]
    assert not signals["dc_rescue"].any()
    direct = csr_matrix([[1, 1, 0, 0, 198], [1, 1, 1, 1, 196], [3, 0, 0, 0, 197]])
    isolated = pbmc_review.examine(direct, csr_matrix((3, 3)), idx, sample[:3])
    assert isolated["dc_rescue"].tolist() == [True, False, False]
    assert isolated["rescue_conflict"].tolist() == [False, True, False]
    assert not isolated["platelet_rescue"].any()
    assert not pbmc_review.examine(patterns, network, {"CD1C": 0}, sample)["dc_rescue"].any()
    assert not pbmc_review.examine(patterns[:2], network[:2, :2], idx, sample[:2])["dc_screen"].any()
    assert not pbmc_review.examine(patterns, network, {}, sample)["platelet"].any()
    assert not pbmc_review.examine(patterns, network, {"CD1C": 0}, sample)["dc_screen"].any()
    genes = ["CD3D", "CD3E", "CD8B", "GNLY", "NKG7", "KLRD1"]
    inside = np.array([.6, .6, .4, .1, .8, .6])
    delta = np.array([.4, .4, .3, .0, .6, .5])
    matrix = np.arange(20)[:, None] < (20*inside)[None, :]
    def decide(matrix, names=genes, diff=delta, panel=singlecell_cluster.PBMC):
        index, count = singlecell_cluster._symbol_index(names)
        return singlecell_cluster._annotation("C01", csr_matrix(matrix), panel, index, count, inside, diff)[:2]
    assert decide(matrix) == ("T cell", "candidate")
    assert decide(matrix, panel=dict(singlecell_cluster.PBMC)) == ("", "ambiguous")
    assert decide(matrix, names=[*genes, "CD8B"]) == ("", "ambiguous")
    assert decide(matrix, names=["other" if g == "CD8B" else g for g in genes]) == ("", "ambiguous")
    separated = matrix.copy()
    separated[:, 2] = matrix[::-1, 2]
    assert decide(separated) == ("", "ambiguous")
    nk = delta.copy()
    nk[3] = .1
    assert decide(matrix, diff=nk) == ("", "ambiguous")


def compare_annotations(output, root, archive, barcodes, summary):
    from score_accuracy import binary, labels, report
    refs, predictions, clusters = [], [], []
    raw = download(REFERENCE, 32 * 1024 * 1024)
    path = root / "reference.h5ad"
    path.write_bytes(raw)
    obs = anndata.read_h5ad(path).obs
    assert obs.index.is_unique and len(obs) == 2638 and len(set(barcodes)) == len(barcodes)
    reference = dict(zip(obs.index, obs["louvain"].astype(str)))
    assert set(reference.values()) == set(LINEAGE), set(reference.values())
    assert set(reference) <= set(barcodes)
    decisions = {row["cluster"]: row for row in csv.DictReader(archive.read("annotation-decisions.csv").decode().splitlines())}
    cells = list(csv.DictReader(archive.read("cell-clusters.csv").decode().splitlines()))
    assert len(cells) == len(barcodes) and {int(c["cell_index"]) for c in cells} == set(range(1, len(cells) + 1))
    confusion, previous = Counter(), Counter()
    review = {int(r["cell_index"]): r for r in csv.DictReader(archive.read("pbmc-review.csv").decode().splitlines())}
    assert len(review) == summary["retained"]
    assert "pbmc-review.svg" in archive.namelist()
    atlas_rows = {int(r["cell_index"]): r for r in csv.DictReader(archive.read("pbmc-reference.csv").decode().splitlines())}
    assert set(atlas_rows) == set(review)
    assert archive.read("pbmc-reference.png").startswith(b"\x89PNG") and "pbmc-reference.svg" in archive.namelist()
    assert sum(bool(r["reference_candidate"]) for r in atlas_rows.values()) == summary["reference_assigned"]
    assert sum(r["comparison"] == "disagree" for r in atlas_rows.values()) == summary["reference_disagreements"]
    flagged = list(csv.DictReader(archive.read("pbmc-needs-review.csv").decode().splitlines()))
    assert len(flagged) == summary["reference_withheld"]
    recovered = list(csv.DictReader(archive.read("pbmc-recovered.csv").decode().splitlines()))
    assert len(recovered) == summary["reference_recovered"]
    assert recovered == [r for r in atlas_rows.values() if r["recovered"] == "1"]
    assert all(r["review_reason"] == "marker_recovery" and not r["pre_recovery_candidate"]
               and r["reviewed_candidate"] == "Platelet" and r["platelet_counter_signal"] == "0"
               and float(r["class_score"]) >= .9 for r in recovered)
    assert all(r["reviewed_candidate"] == r["pre_recovery_candidate"]
               for r in atlas_rows.values() if r["recovered"] == "0")
    assert flagged == [r for r in atlas_rows.values() if r["reference_candidate"] and not r["reviewed_candidate"]]
    assert sum(bool(r["reviewed_candidate"]) for r in atlas_rows.values()) == summary["reference_supported"]
    assert summary["reference_supported"] + len(flagged) == summary["reference_assigned"]
    assert all(r["reviewed_candidate"] in ("", r["reference_candidate"]) for r in atlas_rows.values())
    assert all(r["review_reason"] in ("marker_conflict", "weak_neighborhood") for r in flagged)
    for row in atlas_rows.values():
        if row["review_reason"] == "neighbors":
            assert int(row["agreeing_neighbors"]) >= 2 and float(row["agreeing_weight_fraction"]) >= .25
    assert b"pbmc-needs-review.csv" in archive.read("report.html")
    atlas_predictions, reviewed_predictions, final_predictions = [], [], []
    rescue = list(csv.DictReader(archive.read("rare-cell-rescue.csv").decode().splitlines()))
    assert len(rescue) == summary["retained"]
    rescue_counts = Counter(row["rare_type_suggestion"] for row in rescue)
    assert set(rescue_counts) <= {"Dendritic cell", "Platelet", "Conflict", ""}
    assert (rescue_counts["Dendritic cell"], rescue_counts["Platelet"], rescue_counts["Conflict"]) == (
        summary["dc_rescue_candidates"], summary["platelet_rescue_candidates"], summary["rescue_conflicts"])
    rescue_by_cell = {int(row["cell_index"]): row for row in rescue}
    assert set(rescue_by_cell) == set(review)
    counts = Counter(r["review_flag"] for r in review.values())
    assert (counts["dc"], counts["platelet"], counts["conflict"]) == (
        summary["dc_flags"], summary["platelet_flags"], summary["conflicting_flags"])
    signal_table = Counter()
    rescue_table = Counter()
    for cell in cells:
        barcode = barcodes[int(cell["cell_index"]) - 1]
        if cell["retained"] != "1" or barcode not in reference:
            continue
        ref = reference[barcode]
        signal = review[int(cell["cell_index"])]
        rescue_signal = rescue_by_cell[int(cell["cell_index"])]
        assert signal["cluster_candidate"] == cell["cell_type_candidate"]
        assert signal["cluster"] == cell["cluster"]
        signal_table[ref, signal["review_flag"]] += 1
        rescue_table[ref, rescue_signal["rare_type_suggestion"]] += 1
        prediction = cell["cell_type_candidate"] or "Unassigned"
        refs.append(LINEAGE[ref])
        predictions.append(cell["cell_type_candidate"])
        mapped = atlas_rows[int(cell["cell_index"])]
        assert mapped["cluster_candidate"] == cell["cell_type_candidate"] and mapped["cluster"] == cell["cluster"]
        atlas_predictions.append(mapped["reference_candidate"])
        reviewed_predictions.append(mapped["pre_recovery_candidate"])
        final_predictions.append(mapped["reviewed_candidate"])
        clusters.append(cell["cluster"])
        decision = decisions[cell["cluster"]]
        # Replay the original abstention rule on exactly the same clustering.
        old = ("Unassigned" if decision["score_gap"] and float(decision["score_gap"]) < .07 else prediction)
        previous[ref, old] += 1
        confusion[ref, prediction] += 1
    def metrics(table):
        total = sum(table.values())
        assigned = sum(n for (_, pred), n in table.items() if pred != "Unassigned")
        agree = sum(n for (label, pred), n in table.items() if pred == LINEAGE[label])
        return dict(matched=total, assigned=assigned, agree=agree, disagree=assigned-agree,
                    coverage=assigned/total, concordance_assigned=agree/assigned, concordance_all=agree/total)
    before, after = metrics(previous), metrics(confusion)
    assert after["matched"] >= 2500 and after["concordance_assigned"] >= .85, after
    assert after["agree"] >= before["agree"]
    assert after["assigned"] - before["assigned"] <= summary["tie_resolved_cells"]
    with (output / "reference-confusion.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(("scanpy_label", "broad_lineage", "prediction", "previous_cells", "current_cells"))
        for ref, pred in sorted(confusion.keys() | previous.keys()):
            writer.writerow((ref, LINEAGE[ref], pred, previous[ref, pred], confusion[ref, pred]))
    result = {"reference": REFERENCE, "sha256": sha256(raw).hexdigest(), "before": before, "after": after,
              "lineage_mapping": LINEAGE, "unmatched_retained": summary["retained"] - after["matched"],
              "scope": "Same-donor PBMC3k tutorial labels, broad lineage agreement only. Not independent validation."}
    for ref, flag in (("Dendritic cells", "dc"), ("Megakaryocytes", "platelet")):
        matched = signal_table[ref, flag]
        total = sum(n for (label, _), n in signal_table.items() if label == ref)
        other = sum(n for (label, f), n in signal_table.items() if label != ref and f == flag)
        result[flag] = {"reference_cells": total, "matched": matched, "other": other}
    print("PBMC3k review", result["dc"], result["platelet"])
    result["broad_agreement"] = labels(refs, predictions, clusters)
    report("PBMC3k", **result["broad_agreement"])
    result["reference_agreement"] = atlas = labels(refs, atlas_predictions, clusters)
    report("PBMC3k-reference", **atlas)
    result["reviewed_agreement"] = reviewed = labels(refs, reviewed_predictions, clusters)
    report("PBMC3k-reviewed", **reviewed)
    result["recovered_agreement"] = final = labels(refs, final_predictions, clusters)
    report("PBMC3k-recovered", **final)
    for key in ("Dendritic cell", "Platelet"):
        assert final["per_class"][key]["tp"] >= reviewed["per_class"][key]["tp"]
        assert final["per_class"][key]["fp"] == reviewed["per_class"][key]["fp"]
    assert reviewed["assigned"] - reviewed["correct"] < atlas["assigned"] - atlas["correct"]
    assert reviewed["correct"] >= .95 * atlas["correct"]
    assert atlas["overall_agreement"] > .90 and atlas["macro_recall"] > result["broad_agreement"]["macro_recall"]
    for key in ("Dendritic cell", "Platelet"):
        assert atlas["per_class"][key]["tp"] > atlas["per_class"][key]["fp"]
    for flag in ("dc", "platelet"):
        f = result[flag]
        report("PBMC3k-" + flag, **binary(f["matched"], f["other"], f["reference_cells"], len(refs)))
    assert result["dc"]["matched"] >= 25 and result["platelet"]["matched"] >= 10
    assert all(result[k]["matched"] > result[k]["other"] for k in ("dc", "platelet"))
    rescue_metrics = {}
    for target, flag in (("Dendritic cell", "dc"), ("Platelet", "platelet")):
        positives = sum(n for (label, _), n in rescue_table.items() if LINEAGE[label] == target)
        tp = sum(n for (label, pred), n in rescue_table.items()
                 if LINEAGE[label] == target and pred == target)
        fp = sum(n for (label, pred), n in rescue_table.items()
                 if LINEAGE[label] != target and pred == target)
        rescue_metrics[flag] = binary(tp, fp, positives, len(refs))
        report("PBMC3k-rescue-" + flag, **rescue_metrics[flag])
        assert tp > fp and tp > 0
    result["rescue"] = rescue_metrics
    (output / "annotation-check.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result))


def counts_to_h5ad(raw, output):
    with open_tar(fileobj=BytesIO(raw), mode="r:gz") as source:
        with source.extractfile(ROOT + "matrix.mtx") as stream:
            counts = mmread(stream).T.tocsr().astype("int32")
        with source.extractfile(ROOT + "genes.tsv") as stream:
            genes, symbols = zip(*(line.decode().strip().split("\t") for line in stream))
        with source.extractfile(ROOT + "barcodes.tsv") as stream:
            barcodes = [line.decode().strip() for line in stream]
    assert counts.shape == (2700, len(genes)) and len(barcodes) == counts.shape[0]
    with h5py.File(output, "w") as h5:
        h5.attrs["encoding-type"] = "anndata"
        h5.attrs["encoding-version"] = "0.1.0"
        matrix = h5.create_group("X")
        matrix.attrs["encoding-type"] = "csr_matrix"
        matrix.attrs["encoding-version"] = "0.1.0"
        matrix.attrs["shape"] = counts.shape
        for name in ("data", "indices", "indptr"):
            matrix.create_dataset(name, data=getattr(counts, name), compression="gzip")
        for name, index, field, data in (("obs", barcodes, "sample_id", ["PBMC3k"] * len(barcodes)),
                                          ("var", genes, "gene_symbol", symbols)):
            group = h5.create_group(name)
            group.attrs["_index"] = "_index"
            group.attrs["encoding-type"] = "dataframe"
            group.attrs["encoding-version"] = "0.2.0"
            group.attrs["column-order"] = [field]
            for key, values in (("_index", index), (field, data)):
                table = group.create_dataset(key, data=values, dtype=h5py.string_dtype())
                table.attrs["encoding-type"] = "string-array"
                table.attrs["encoding-version"] = "0.2.0"


    return counts, symbols, barcodes


def main(output):
    check_conflict_rules()
    raw = download(SOURCE, 10 * 1024 * 1024)
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        h5ad = root / "pbmc3k.h5ad"
        counts, symbols, barcodes = counts_to_h5ad(raw, h5ad)
        assert h5ad.stat().st_size <= MAX_UPLOAD_BYTES
        table = h5ad.read_bytes()
        settings = {"counts_source": "X", "sample_column": "sample_id", "gene_symbols": "gene_symbol",
                    "min_genes": 200, "max_mt_percent": 5, "panel": "pbmc", "resolution": .6}
        store = SmokeJobStore(root / "jobs")
        qc = store.create("PBMC3k QC", workflow_id=singlecell.WORKFLOW_ID, h5ad=table,
                          singlecell_options={key: settings[key] for key in singlecell.DEFAULTS})
        wait_for_completed(store, store.submit(qc["id"]), 200)
        with store.artifact(qc["id"], "cell-qc.csv").open(encoding="utf-8") as stream:
            cells = list(csv.DictReader(stream))
        totals = np.asarray(counts.sum(axis=1)).ravel()
        detected = np.asarray((counts > 0).sum(axis=1)).ravel()
        mt = np.asarray(counts[:, [s.startswith("MT-") for s in symbols]].sum(axis=1)).ravel()
        assert len(cells) == 2700 and np.all(totals > 0)
        for index, row in enumerate(cells):
            assert int(row["cell_index"]) == index + 1
            assert int(row["total_counts"]) == totals[index] and int(row["detected_genes"]) == detected[index]
            percent = 100 * mt[index] / totals[index]
            assert np.isclose(float(row["mt_percent"]), percent, atol=1e-10)
            assert int(row["retained"]) == int(detected[index] >= 200 and percent <= 5)
        print(f"Checked {len(cells)} PBMCs against original counts")
        job = store.create("Validate clustering on full public PBMC3k", workflow_id=WORKFLOW_ID,
                           h5ad=table, clustering_options=settings)
        job = wait_for_completed(store, store.submit(job["id"]), 200)
        path = store.artifact(job["id"], "cell-clustering.zip")
        output.mkdir(parents=True, exist_ok=True)
        with ZipFile(path) as archive:
            assert archive.testzip() is None
            record = json.loads(archive.read("run.json"))
            summary = record["summary"]
            assert read_job_summary(store, job["id"], WORKFLOW_ID, "h5ad") == {"compute_host": socket.gethostname(), **summary}
            assert record["source_sha256"]["h5ad"] == sha256(table).hexdigest()
            assert summary["cells"] == 2700 and 2300 <= summary["retained"] <= 2700 and summary["clusters"] >= 4, summary
            clusters = list(csv.DictReader(archive.read("cluster-summary.csv").decode().splitlines()))
            markers_by_group = list(csv.DictReader(archive.read("pbmc-markers.csv").decode().splitlines()))
            assert len(markers_by_group) == 21 * len(clusters)
            assert all(r["status"] == "missing" and not r["fraction_detected"]
                       for r in markers_by_group if r["gene_symbol"] == "TRAC")
            assert "pbmc-markers.svg" in archive.namelist()
            assert sum(int(row["cells"]) for row in clusters) == summary["retained"]
            typed = {row["cluster"]: row["cell_type_candidate"] for row in clusters if row["status"] == "candidate"}
            assert {"T cell", "B cell"} <= set(typed.values()), typed
            evidence = {(row["cluster"], row["cell_type"]): row for row in
                        csv.DictReader(archive.read("annotation-evidence.csv").decode().splitlines())}
            markers = list(csv.DictReader(archive.read("cluster-markers.csv").decode().splitlines()))
            for cluster, label in typed.items():
                assert len(evidence[cluster, label]["supporting_symbols"].split(";")) >= 2
            assert any(typed.get(row["cluster"]) == "B cell" and row["gene_symbol"] in ("CD79A", "MS4A1") for row in markers)
            (output / "report.html").write_bytes(archive.read("report.html"))
            print(json.dumps(summary, sort_keys=True), flush=True)
            compare_annotations(output, root, archive, barcodes, summary)
        shutil.copyfile(path, output / "cell-clustering.zip")
        if os.environ.get("BIOAGENT_CHECK_DELIVERY") == "1":
            from reference_delivery import verify_delivery
            delivered = verify_delivery(store, output / "delivery", qc["id"], "prepare_singlecell_clustering",
                                        {"panel": "pbmc", "resolution": .6}, "cell-clustering.zip",
                                        "单细胞聚类与注释结果包", "pbmc-reference")
            for key in ("retained", "reference_assigned", "reference_unassigned", "reference_disagreements",
                        "reference_supported", "reference_withheld", "reference_recovered"):
                assert delivered[key] == summary[key]
    (output / "source.json").write_text(json.dumps({"dataset": DATASET, "source_archive": SOURCE,
        "license": "https://creativecommons.org/licenses/by/4.0/", "credit": "10x Genomics",
        "source_sha256": sha256(raw).hexdigest(), "note": "Converted the published filtered 10x matrix to H5AD and ran BioAgent."},
        indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this public-data check on the disposable GitHub runner.")
    main(Path(os.environ["RUNNER_TEMP"]) / "singlecell-cluster-benchmark")
