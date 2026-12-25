"""Exercise protein-level Welch analysis with CPTAC Study 6 UPS1 spike-ins."""

import csv
from hashlib import sha256
from io import StringIO
import json
from math import isclose, log2
import os
from pathlib import Path
import shutil
from statistics import median
import tempfile
from zipfile import ZipFile

from scipy.stats import ttest_ind

from bioagent_skills import proteomics
from bioagent_skills.proteomics_differential import WORKFLOW_ID
from bioagent_skills.public_source import download

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


REVISION = "ace6080cd1142abcec71799c77aa542218957d22"
SOURCE = f"https://raw.githubusercontent.com/statOmics/MSqRobData/{REVISION}/inst/extdata/CPTAC/proteinGroups.txt"
SAMPLES = ("6C_1", "6C_2", "6C_3", "6D_1", "6D_2", "6D_3")
PUBLICATION = "https://pmc.ncbi.nlm.nih.gov/articles/PMC4739679/"


def tsv(rows):
    return ("\n".join("\t".join(row) for row in rows) + "\n").encode()


def main(output):
    raw = download(SOURCE, 8 * 1024 * 1024)
    reader = csv.DictReader(StringIO(raw.decode("utf-8-sig"), newline=""), delimiter="\t", quoting=csv.QUOTE_NONE)
    intensities = [f"LFQ intensity {name}" for name in SAMPLES]
    assert set(intensities) <= set(reader.fieldnames)
    rows, spikes, log_values = [], set(), {}
    for entry in reader:
        spike = "_HUMAN_UPS" in entry["Protein IDs"]
        if (entry["Reverse"] == "+" or entry["Only identified by site"] == "+"
                or entry["Potential contaminant"] == "+" and not spike):
            continue
        protein = f"MQ_{len(rows) + 1}"
        values = [entry[column] for column in intensities]
        rows.append((protein, *values))
        log_values[protein] = [log2(float(value)) if value and float(value) > 0 else None for value in values]
        if spike:
            spikes.add(protein)
    assert len(rows) > 500 and len(spikes) >= 10
    matrix = tsv([("protein_id", *SAMPLES), *rows])
    groups = tsv([("sample_id", "group"), *((name, f"C{name[1]}") for name in SAMPLES)])
    with tempfile.TemporaryDirectory() as temporary:
        store = SmokeJobStore(Path(temporary))
        qc = store.create("CPTAC Study 6 quality checks", workflow_id=proteomics.WORKFLOW_ID,
                          table=matrix, groups=groups, abundance_scale="linear")
        wait_for_completed(store, store.submit(qc["id"]))
        with ZipFile(store.artifact(qc["id"], "proteomics.zip")) as archive:
            samples = list(csv.DictReader(archive.read("sample-qc.csv").decode().splitlines()))
            assert [row["sample_id"] for row in samples] == list(SAMPLES)
            for index, row in enumerate(samples):
                observed = [v[index] for v in log_values.values() if v[index] is not None]
                assert int(row["observed_proteins"]) == len(observed)
                assert int(row["missing_proteins"]) == len(rows) - len(observed)
                assert isclose(float(row["missing_fraction"]), 1 - len(observed) / len(rows), abs_tol=1e-12)
                assert isclose(float(row["median_log2_abundance"]), median(observed), abs_tol=1e-12)
            quality = list(csv.DictReader(archive.read("protein-qc.csv").decode().splitlines()))
            assert len(quality) == len(log_values)
            for row in quality:
                values = log_values[row["protein_id"]]
                assert int(row["observed_samples"]) == sum(x is not None for x in values)
        print(f"Verified {len(quality)} proteins and {len(samples)} samples against CPTAC LFQ")
        job = store.create("Compare CPTAC 6D vs 6C", workflow_id=WORKFLOW_ID, table=matrix, groups=groups,
                           abundance_scale="linear", comparison="CD", reference="CC")
        wait_for_completed(store, store.submit(job["id"]))
        path = store.artifact(job["id"], "proteomics-differential.zip")
        with ZipFile(path) as archive:
            assert archive.testzip() is None
            record = json.loads(archive.read("run.json"))
            assert record["zero_is_missing"] and record["summary"]["proteins"] == len(rows)
            result = {row["protein_id"]: row for row in csv.DictReader(
                archive.read("protein-differential.csv").decode().splitlines())}
            assert result.keys() == log_values.keys()
            for protein, values in log_values.items():
                a, b = ([value for value in chunk if value is not None] for chunk in (values[3:], values[:3]))
                row = result[protein]
                assert int(row["n_comparison_observed"]) == len(a) and int(row["n_reference_observed"]) == len(b)
                if min(len(a), len(b)) < 3:
                    assert row["status"] == "insufficient_observations"
            measured = [result[protein] for protein in sorted(spikes) if result[protein]["status"] == "tested"]
            effects = [float(row["log2_fold_change"]) for row in measured]
            assert len(effects) >= 5 and median(effects) > .5, effects
            sentinel = measured[0]
            values = log_values[sentinel["protein_id"]]
            reference = ttest_ind(values[3:], values[:3], equal_var=False)
            assert isclose(float(sentinel["p_value"]), reference.pvalue, rel_tol=1e-10)
            assert isclose(float(sentinel["ci95_upper"]), reference.confidence_interval().high, rel_tol=1e-10)
        output.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, output / path.name)
    summary = {"source": SOURCE, "source_sha256": sha256(raw).hexdigest(), "publication": PUBLICATION,
               "reference": "6C (2.22 fmol/μL UPS1)", "comparison": "6D (6.67 fmol/μL UPS1)", "samples": SAMPLES,
               "preparation": "Published MaxLFQ columns; remove reverse and site-only hits, retain UPS1 in mixed groups.",
               "proteins": len(rows), "tested": record["summary"]["tested"], "spike_ins_tested": len(effects),
               "spike_in_median_log2_fold_change": median(effects)}
    (output / "source.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this benchmark on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "proteomics-differential-benchmark")
