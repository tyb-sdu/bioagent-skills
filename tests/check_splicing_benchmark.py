"""Validate one complete public rMATS teaching output on a disposable runner."""

import csv
from hashlib import sha256
import json
import os
from pathlib import Path
from statistics import median
import tempfile
from zipfile import ZipFile

from bioagent_skills.public_source import download
from bioagent_skills.splicing import WORKFLOW_ID

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


COMMIT = "a9cbb110e4f78c86af1bcaa4d94fbbfee7c0e259"
SOURCE = (f"https://raw.githubusercontent.com/TaliaferroLab/teaching/{COMMIT}/"
          "MOLB7950/slides/data/rMATS/RBFOX2kd/rMATSouts/SE.MATS.JC.txt")
TEACHING = "https://taliaferrolab.github.io/teaching/MOLB7950/slides/AS_rMATS_slides.html"


def main(output):
    raw = download(SOURCE, 4 * 1024 * 1024)
    rows = list(csv.DictReader(raw.decode("utf-8-sig").splitlines(), delimiter="\t"))
    first_group = len(rows[0]["IncLevel1"].split(","))
    second_group = len(rows[0]["IncLevel2"].split(","))
    assert len(rows) > 1_000 and first_group >= 2 and second_group >= 2
    shared, observed = [], []
    for row in rows:
        psi = row["IncLevel1"].split(",")
        inc, skip = row["IJC_SAMPLE_1"].split(","), row["SJC_SAMPLE_1"].split(",")
        available = [psi[i].strip().lower() not in ("", "na", "nan") for i in (0, 1)]
        if available[0]:
            observed.append(int(inc[0]) + int(skip[0]))
        if all(available) and all(int(inc[i]) + int(skip[i]) >= 10 for i in (0, 1)):
            shared.append(abs(float(psi[0]) - float(psi[1])))
    assert len(shared) > 100 and any(count < 10 for count in observed)
    with tempfile.TemporaryDirectory() as temporary:
        store = SmokeJobStore(Path(temporary))
        created = store.create("Validate public RBFOX2 teaching data", workflow_id=WORKFLOW_ID, table=raw)
        job = wait_for_completed(store, store.submit(created["id"]))
        with ZipFile(store.artifact(job["id"], "splicing.zip")) as archive:
            assert archive.testzip() is None
            record = json.loads(archive.read("run.json"))
            assert record["source_sha256"]["events"] == sha256(raw).hexdigest()
            assert record["summary"]["events"] == len(rows)
            assert record["summary"]["samples"] == first_group + second_group
            assert record["summary"]["low_support_psi"] > 0
            first = next(csv.DictReader(archive.read("sample-qc.csv").decode().splitlines()))
            assert first["sample_id"] == "G1_R1" and int(first["observed_psi"]) == len(observed)
            assert int(first["low_support_psi"]) == sum(count < 10 for count in observed)
            pair = next(csv.DictReader(archive.read("sample-concordance.csv").decode().splitlines()))
            assert (pair["sample_1"], pair["sample_2"], pair["relationship"]) == ("G1_R1", "G1_R2", "within_group")
            assert int(pair["shared_usable_events"]) == len(shared)
            assert abs(float(pair["median_absolute_delta_psi"]) - median(shared)) < 1e-12
            output.mkdir(parents=True, exist_ok=True)
            for name in ("report.html", "sample-qc.csv", "run.json"):
                (output / name).write_bytes(archive.read(name))
    (output / "source.json").write_text(json.dumps({"teaching_material": TEACHING, "native_jc_file": SOURCE}, indent=2)
                                        + "\n", encoding="utf-8")
    print(json.dumps(record["summary"], sort_keys=True))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this public-data check on the disposable GitHub runner.")
    main(Path(os.environ["RUNNER_TEMP"]) / "splicing-benchmark")
