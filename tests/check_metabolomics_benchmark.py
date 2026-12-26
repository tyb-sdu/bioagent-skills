"""Validate the upload and output of the public MTBLS79 teaching table in CI."""

import csv
import json
from math import isclose, log2
import os
from pathlib import Path
import shutil
from statistics import mean, stdev
import tempfile
from zipfile import ZipFile

from bioagent_skills import metabolomics_differential
from bioagent_skills.metabolomics import WORKFLOW_ID
from bioagent_skills.public_source import download

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


COMMIT = "c4bdfdf5c9322f40173bf3afb5f8618ca82bfc7d"
SOURCE = f"https://raw.githubusercontent.com/bioc/statTarget/{COMMIT}/inst/extdata"
FILES = ("MTBLS79.csv", "MTBLS79_sampleList.csv")


def tsv(rows):
    return ("\n".join("\t".join(row) for row in rows) + "\n").encode()


def check_differential(store, qc_job_id, header, peaks, samples, output):
    from scipy.stats import ttest_ind

    classes = {"1": "cow", "2": "sheep"}
    selected = {row["sample"]: classes[row["class"]] for row in samples
                if row["sample"].startswith("batch01_") and row["class"] in classes}
    assert len(selected) == 16 and list(selected.values()).count("cow") == 8
    groups = tsv([["sample_id", "group"], *selected.items()])
    job = store.create("Compare public MTBLS79 sheep and cow samples within batch 1",
                       workflow_id=metabolomics_differential.WORKFLOW_ID, metabolomics_qc_parent=qc_job_id,
                       groups=groups, comparison="sheep", reference="cow")
    wait_for_completed(store, store.submit(job["id"]))
    path = store.artifact(job["id"], metabolomics_differential.OUTPUT_ZIP)
    with ZipFile(path) as archive:
        assert archive.testzip() is None and {"volcano.png", "heatmap.png", "heatmap.csv"} <= set(archive.namelist())
        record = json.loads(archive.read("run.json"))
        contrast, summary = record["contrast"], record["summary"]
        assert record["source_job_id"] == qc_job_id and summary["samples"] == len(selected)
        assert contrast["excluded_columns"] == len(samples) - len(selected)
        table = {row["feature_id"]: row for row in csv.DictReader(
                 archive.read(metabolomics_differential.RESULTS_CSV).decode().splitlines())}
        pvalues = {}
        for feature, *signals in peaks:
            observed = {"sheep": [], "cow": []}
            for sample, area in zip(header[1:], signals):
                if sample in selected and area.strip().upper() not in ("", "NA", "NAN") and float(area) > 0:
                    observed[selected[sample]].append(log2(float(area)))
            a, b = observed["sheep"], observed["cow"]
            result = table[feature]
            assert (int(result["n_comparison_observed"]), int(result["n_reference_observed"])) == (len(a), len(b))
            if min(len(a), len(b)) < 3:
                assert result["status"] == "insufficient_observations"
            elif max(a) == min(a) and max(b) == min(b):
                assert result["status"] == "zero_variance"
            else:
                reference = ttest_ind(a, b, equal_var=False)
                assert result["status"] == "tested"
                assert isclose(float(result["log2_fold_change"]), mean(a) - mean(b), abs_tol=1e-12)
                assert isclose(float(result["p_value"]), reference.pvalue, rel_tol=1e-9)
                pvalues[feature] = float(reference.pvalue)
        assert len(table) == len(peaks) and summary["tested"] == len(pvalues) >= 30
        q_value = 1.
        errors = []
        for rank, feature in reversed(list(enumerate(sorted(pvalues, key=pvalues.get), 1))):
            q_value = min(q_value, pvalues[feature] * len(pvalues) / rank)
            assert isclose(float(table[feature]["fdr_bh"]), q_value, rel_tol=1e-9)
            errors.append(abs(float(table[feature]["fdr_bh"])-q_value))
        print("BIOAGENT_SCORE " + json.dumps(dict(case="metabolomics", n=len(errors), max_bh_error=max(errors))))
        heatmap = list(csv.reader(archive.read("heatmap.csv").decode().splitlines()))
        assert len(heatmap) == summary["heatmap_features"] + 1 == 31
        assert len(heatmap[0][1:]) == len(selected) and set(heatmap[0][1:]) == set(selected)

    output.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(path, output / path.name)
    (output / "groups.tsv").write_bytes(groups)
    (output / "source.json").write_text(json.dumps({"files": [f"{SOURCE}/{name}" for name in FILES],
        "source_publication": "https://pmc.ncbi.nlm.nih.gov/articles/PMC4381748/",
        "preparation": "Compared the 8 cow and 8 sheep extracts with batch01_ sample IDs, using one acquisition per specimen.",
        "contrast": contrast, "summary": summary}, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"differential": summary, "contrast": contrast}, sort_keys=True))


def main(output):
    counts, injections = (download(f"{SOURCE}/{name}", 256 * 1024).decode("utf-8-sig") for name in FILES)
    header, *peaks = csv.reader(counts.splitlines())
    samples = list(csv.DictReader(injections.splitlines()))
    assert len(peaks) == 48 and len(samples) == 172
    assert set(header[1:]) == {row["sample"] for row in samples}
    matrix = tsv([["feature_id", *header[1:]], *peaks])
    metadata = tsv([["sample_id", "sample_type", "batch", "injection_order"],
                    *[(row["sample"], "pooled_qc" if row["class"] == "NA" else "study",
                       row["batch"], row["order"]) for row in samples]])
    with tempfile.TemporaryDirectory() as temporary:
        store = SmokeJobStore(Path(temporary))
        job = store.create("Check public MTBLS79 peak areas", workflow_id=WORKFLOW_ID, table=matrix, groups=metadata)
        job = wait_for_completed(store, store.submit(job["id"]))
        archive_path = store.artifact(job["id"], "metabolomics.zip")
        with ZipFile(archive_path) as archive:
            assert archive.testzip() is None
            record = json.loads(archive.read("run.json"))
            n_qc = sum(row["class"] == "NA" for row in samples)
            assert record["summary"] == {"features": 48, "samples": 172, "batches": 4, "pooled_qc": n_qc}
            rows = {row["feature_id"]: row for row in csv.DictReader(archive.read("feature-qc.csv").decode().splitlines())
                    if row["batch"] == "1"}
            first = peaks[0]
            signals = dict(zip(header[1:], map(float, first[1:])))
            observed = [signals[row["sample"]] for row in samples
                        if row["batch"] == "1" and row["class"] == "NA" and signals[row["sample"]] > 0]
            actual = float(rows[first[0]]["qc_rsd_percent"])
            assert abs(actual - 100 * stdev(observed) / mean(observed)) < 1e-9
            deviations = []
            for feature, *areas in peaks:
                signals = dict(zip(header[1:], map(float, areas)))
                values = [signals[row["sample"]] for row in samples
                          if row["batch"] == "1" and row["class"] == "NA" and signals[row["sample"]] > 0]
                if len(values) >= 3:
                    deviations.append(abs(float(rows[feature]["qc_rsd_percent"]) - 100 * stdev(values)/mean(values)))
            print("BIOAGENT_SCORE " + json.dumps(dict(case="metabolomicsQC", n=len(deviations),
                  matched=sum(error < 1e-9 for error in deviations), max_error=max(deviations))))
            assert all(batch["complete_qc_features"] > 0 for batch in record["batches"])
            output.mkdir(parents=True, exist_ok=True)
            (output / "report.html").write_bytes(archive.read("report.html"))
        shutil.copyfile(archive_path, output / "metabolomics.zip")
        check_differential(store, job["id"], header, peaks, samples, output.parent / "metabolomics-differential-benchmark")
    (output / "peaks.tsv").write_bytes(matrix)
    (output / "injections.tsv").write_bytes(metadata)
    (output / "source.json").write_text(json.dumps({"files": [f"{SOURCE}/{name}" for name in FILES],
        "source_publication": "https://pmc.ncbi.nlm.nih.gov/articles/PMC4381748/",
        "preparation": "Converted published statTarget intensities and sample metadata to TSV; preserved annotated batch and order."},
        indent=2) + "\n", encoding="utf-8")
    print(json.dumps(record["summary"], sort_keys=True))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this public-data check on the disposable GitHub runner.")
    main(Path(os.environ["RUNNER_TEMP"]) / "metabolomics-benchmark")
