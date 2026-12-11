"""Validate the upload and output of the public MTBLS79 teaching table in CI."""

import csv
import json
import os
from pathlib import Path
import shutil
from statistics import mean, stdev
import tempfile
from zipfile import ZipFile

from bioagent_skills.metabolomics import WORKFLOW_ID
from bioagent_skills.public_source import download

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


COMMIT = "c4bdfdf5c9322f40173bf3afb5f8618ca82bfc7d"
SOURCE = f"https://raw.githubusercontent.com/bioc/statTarget/{COMMIT}/inst/extdata"
FILES = ("MTBLS79.csv", "MTBLS79_sampleList.csv")


def tsv(rows):
    return ("\n".join("\t".join(row) for row in rows) + "\n").encode()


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
            assert all(batch["complete_qc_features"] > 0 for batch in record["batches"])
            output.mkdir(parents=True, exist_ok=True)
            (output / "report.html").write_bytes(archive.read("report.html"))
        shutil.copyfile(archive_path, output / "metabolomics.zip")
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
