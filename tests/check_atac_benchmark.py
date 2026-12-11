"""Validate a full public 10x PBMC barcode table on a disposable runner."""

import csv
from hashlib import sha256
from io import BytesIO, TextIOWrapper
import json
import os
from pathlib import Path
from statistics import median
import tempfile
from zipfile import ZipFile

from bioagent_skills.atac import WORKFLOW_ID
from bioagent_skills.public_source import download

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


SOURCE = ("https://cf.10xgenomics.com/samples/cell-atac/1.2.0/"
          "atac_v1_pbmc_5k/atac_v1_pbmc_5k_singlecell.csv")
DATASET = ("https://www.10xgenomics.com/datasets/"
           "5-k-peripheral-blood-mononuclear-cells-pbm-cs-from-a-healthy-donor-1-standard-1-2-0")
THRESHOLDS = {"min_fragments": 1000, "min_frip": .50}


def main(output):
    raw = download(SOURCE, 32 * 1024 * 1024)
    expected, ignored = {}, 0
    with TextIOWrapper(BytesIO(raw), encoding="utf-8-sig", newline="") as source:
        for row in csv.DictReader(source):
            if row["is__cell_barcode"] == "0":
                ignored += 1
            else:
                assert row["is__cell_barcode"] == "1"
                fragments = int(row["passed_filters"])
                expected[row["barcode"]] = (fragments, int(row["peak_region_fragments"]) / fragments)
    assert len(expected) == 4654 and ignored > 100_000, (len(expected), ignored)
    passed = sum(n >= 1000 and frip >= .50 for n, frip in expected.values())
    assert 0 < passed < len(expected)
    with tempfile.TemporaryDirectory() as temporary:
        store = SmokeJobStore(Path(temporary))
        job = store.create("Check the full public 10x PBMC barcode metrics", workflow_id=WORKFLOW_ID,
                           table=raw, atac_options=THRESHOLDS)
        job = wait_for_completed(store, store.submit(job["id"]))
        with ZipFile(store.artifact(job["id"], "scatac.zip")) as archive:
            assert archive.testzip() is None and b"No per-cell TSS enrichment supplied" in archive.read("figure.svg")
            record = json.loads(archive.read("run.json"))
            assert record["source_sha256"]["table"] == sha256(raw).hexdigest()
            assert record["summary"] == {"cells": len(expected), "samples": 1, "ignored_noncells": ignored,
                                         "cells_with_frip": len(expected), "cells_with_tss": 0, "pass": passed,
                                         "fail": len(expected) - passed, "unavailable": 0, "unfiltered": 0}
            rows = list(csv.DictReader(archive.read("cell-qc.csv").decode().splitlines()))
            assert {row["barcode"]: (int(row["total_fragments"]), float(row["frip"])) for row in rows} == expected
            sample = next(csv.DictReader(archive.read("sample-qc.csv").decode().splitlines()))
            assert float(sample["median_frip"]) == median(frip for _, frip in expected.values())
            output.mkdir(parents=True, exist_ok=True)
            for name in ("report.html", "sample-qc.csv", "run.json"):
                (output / name).write_bytes(archive.read(name))
    (output / "source.json").write_text(json.dumps({"dataset": DATASET, "source_csv": SOURCE, "credit": "10x Genomics",
        "license": "https://creativecommons.org/licenses/by/4.0/",
        "processing": "Summarized called-cell barcode measurements and applied illustrative QC thresholds."}, indent=2)
                                        + "\n", encoding="utf-8")
    print(json.dumps(record["summary"], sort_keys=True))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this public-data check on the disposable GitHub runner.")
    main(Path(os.environ["RUNNER_TEMP"]) / "atac-benchmark")
