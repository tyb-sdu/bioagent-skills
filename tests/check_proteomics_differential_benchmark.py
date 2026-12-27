"""Exercise protein-level Welch analysis with CPTAC Study 6 UPS1 spike-ins."""

import csv
from collections import Counter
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

from scipy.stats import ttest_ind, t

from bioagent_skills import proteomics
from bioagent_skills import intensity_statistics
from bioagent_skills.proteomics_differential import WORKFLOW_ID
from bioagent_skills.mcp_server import read_job_summary
from bioagent_skills.public_source import download

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


REVISION = "ace6080cd1142abcec71799c77aa542218957d22"
SOURCE = f"https://raw.githubusercontent.com/statOmics/MSqRobData/{REVISION}/inst/extdata/CPTAC/proteinGroups.txt"
SAMPLES = ("6C_1", "6C_2", "6C_3", "6D_1", "6D_2", "6D_3")
PUBLICATION = "https://pmc.ncbi.nlm.nih.gov/articles/PMC4739679/"


def tsv(rows):
    return ("\n".join("\t".join(row) for row in rows) + "\n").encode()


def check_paired_primary(store, output):
    import numpy as np

    rng = np.random.default_rng(91248)
    a = rng.normal(20, 2, (160, 8))
    b = a + rng.normal(0, .2, a.shape)
    b[:10] += .4
    names = [f"{side}{i}" for side in "AB" for i in range(8)]
    ids = rng.permutation(len(names))
    table = tsv([("protein_id", *(names[i] for i in ids)),
                 *((f"PROT{j}", *map(str, row[ids])) for j, row in enumerate(np.column_stack((a, b)))),
                 ("PARTIAL", "NA", *(str(i) for i in range(15)))])
    groups = tsv([("sample_id", "group", "pair_id"), *((s, s[0], "D" + s[1]) for s in reversed(names))])
    job = store.create("Shuffled paired samples", workflow_id=WORKFLOW_ID, table=table, groups=groups,
                       abundance_scale="log2", comparison="B", reference="A", protein_moderated_primary=True)
    wait_for_completed(store, store.submit(job["id"]))
    summary = read_job_summary(store, job["id"], WORKFLOW_ID, "abundance-tsv")
    assert summary["model"] == "limma_paired" and summary["primary_test"] == "eBayes"
    assert summary["tested"] == summary["holm"]["tests"] == 160 and summary["min_detection_fraction"] == 1
    with ZipFile(store.artifact(job["id"], "proteomics-differential.zip")) as archive:
        data = archive.read("protein-differential.csv")
        results = list(csv.DictReader(data.decode().splitlines()))
        assert results[-1]["exclusion_reason"] == "low_detection_fraction" and not results[-1]["p_value"]
        assert np.allclose([float(r["log2_fold_change"]) for r in results[:-1]], (b-a).mean(axis=1))
        assert all(bool(r["holm_direction"] in ("up", "down")) == (float(r["p_holm"]) <= .025)
                   for r in results[:-1])
    (output / "paired-results.csv").write_bytes(data)
    np.savetxt(output / "paired-ordered.tsv", np.column_stack((a, b)), delimiter="\t", fmt="%.17g")


def check_results(result, log_values, spikes, margin):
    expected = {}
    for protein, row in result.items():
        values = log_values[protein]
        a, b = ([x for x in side if x is not None] for side in (values[3:], values[:3]))
        assert float(row["min_abs_log2fc"]) == margin
        assert isclose(float(row["comparison_fraction"]), len(a)/3)
        assert isclose(float(row["reference_fraction"]), len(b)/3)
        if min(len(a), len(b)) < 3:
            assert row["exclusion_reason"] and not any(row[k] for k in ("p_value", "fdr_bh", "direction"))
            continue
        if len(set(a)) == len(set(b)) == 1:
            assert row["status"] == "zero_variance" and not row["p_value"]
            continue
        ref = ttest_ind(a, b, equal_var=False)
        ci = ref.confidence_interval()
        assert row["status"] == "tested" and not row["exclusion_reason"]
        assert isclose(float(row["ci95_lower"]), ci.low, abs_tol=1e-10)
        assert isclose(float(row["ci95_upper"]), ci.high, abs_tol=1e-10)
        shifted = ttest_ind([x - (margin if ref.statistic >= 0 else -margin) for x in a], b, equal_var=False)
        p = min(1., 2*t.sf(shifted.statistic if ref.statistic >= 0 else -shifted.statistic, shifted.df))
        assert isclose(float(row["p_value"]), p, rel_tol=1e-8, abs_tol=1e-12)
        expected[protein] = p
    q = 1.
    for rank, protein in reversed(list(enumerate(sorted(expected, key=expected.get), 1))):
        q = min(q, expected[protein]*len(expected)/rank)
        assert isclose(float(result[protein]["fdr_bh"]), q, rel_tol=1e-8, abs_tol=1e-12)
    calls = {p for p in expected if result[p]["direction"] in ("up", "down")}
    true_up = sum(result[p]["direction"] == "up" for p in calls & spikes)
    return {"margin": margin, "tested": len(expected), "spike_groups_present": len(spikes),
            "tested_spikes": len(expected.keys() & spikes), "spikes_up": true_up,
            "spikes_down": len(calls & spikes) - true_up, "non_spike_calls": len(calls - spikes),
            "non_spike_fraction_of_calls": len(calls-spikes)/len(calls) if calls else None,
            "sensitivity_among_testable": true_up/len(expected.keys() & spikes)}


def main(output):
    # Keep the absolute count constant and vary only the denominator.
    import numpy as np
    from bioagent_skills import proteomics_differential as pd
    eligible = intensity_statistics.compare_log2(
        np.array([1., 2., 3., np.nan, np.nan, np.nan]),
        np.array([1., 2., 3., 4., 5., 6.]),
        min_detection_fraction=pd.MIN_DETECTION_FRACTION)
    assert eligible["status"] == "tested", eligible
    for paired in (False, True):
        a = np.array([1., 2., 3., np.nan, np.nan, np.nan, np.nan])
        b = np.array([2., 1., 4., 3., 5., 6., 7.])
        if paired:
            a[3], b[3] = 4., np.nan  # both sides >=50%, only 3/7 complete pairs
        assert intensity_statistics.compare_log2(a, b, paired=paired)["status"] == "tested"
        sparse = intensity_statistics.compare_log2(a, b, paired=paired, min_detection_fraction=pd.MIN_DETECTION_FRACTION)
        pd._diagnose(sparse, {"n_comparison": 7, "n_reference": 7, "min_abs_log2fc": 0.})
        assert sparse["exclusion_reason"] == "low_detection_fraction" and sparse["p_value"] is None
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
            assert {"coverage.png", "coverage.svg"} <= set(archive.namelist())
            baseline = check_results(result, log_values, spikes, 0.)
            shortlist = list(csv.DictReader(archive.read("protein-review.csv").decode().splitlines()))
            assert len(shortlist) == record["review"]["count"] == record["summary"]["up"] + record["summary"]["down"]
            assert all(row["review_rank"] == str(i) and row["direction"] in ("up", "down")
                       for i, row in enumerate(shortlist, 1))
            assert sum(r["protein_id"] in spikes for r in shortlist[:5]) >= 3
            assert all(not r["review_rank"] for r in result.values() if r["direction"] not in ("up", "down"))
            reasons = Counter(r["exclusion_reason"] for r in result.values())
            assert all(reasons[key] == count for key, count in record["exclusions"].items())
            assert sum(record["exclusions"].values()) + baseline["tested"] == len(rows)
        output.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, output / path.name)
        margin = log2(1.5)
        use_treat = os.environ.get("BIOAGENT_CHECK_TREAT") == "1"
        threshold = store.create("CPTAC 6D vs 6C, 1.5-fold margin", workflow_id=WORKFLOW_ID,
                                 table=matrix, groups=groups, abundance_scale="linear",
                                 comparison="CD", reference="CC", protein_min_abs_log2fc=margin,
                                 protein_limma_treat=use_treat)
        wait_for_completed(store, store.submit(threshold["id"]))
        with ZipFile(store.artifact(threshold["id"], path.name)) as archive:
            strict = json.loads(archive.read("run.json"))["holm"]
            assert strict["tests"] == baseline["tested"] * (2 if use_treat else 1)
            approved = list(csv.DictReader(archive.read("protein-holm.csv").decode().splitlines()))
            assert len(approved) == strict["primary_hits"] + strict["treat_hits"]
            assert all(float(r["p_holm"]) <= .05 for r in approved)
            assert b"protein-holm.csv" in archive.read("report.html")
            alt = {r["protein_id"]: r for r in csv.DictReader(archive.read("protein-differential.csv").decode().splitlines())}
            assert alt.keys() == result.keys()
            sensitivity = check_results(alt, log_values, spikes, margin)
            assert sensitivity["tested"] == baseline["tested"]
            if use_treat:
                check = json.loads(archive.read("run.json"))["limma_treat"]
                assert check["versions"]["limma"] and check["tested"] == baseline["tested"]
                assert not check["primary_changed"] and check["robust"] and check["trend"]
                assert b"limma TREAT" in archive.read("report.html")
                assert archive.read("protein-treat.png").startswith(b"\x89PNG") and "protein-treat.svg" in archive.namelist()
                values = list(csv.DictReader(archive.read("protein-treat.csv").decode().splitlines()))
                assert len(values) == check["tested"]
                for row in values:
                    normal = alt[row["protein_id"]]
                    assert isclose(float(normal["log2_fold_change"]), float(row["log2_fold_change"]), abs_tol=1e-12)
                    assert isclose(float(normal["fdr_bh"]), float(row["welch_bh_complete"]), abs_tol=1e-12)
                via_mcp = read_job_summary(store, threshold["id"], WORKFLOW_ID, "abundance-tsv")
                assert via_mcp["limma_treat"]["tested"] == len(values)
                assert all(via_mcp["holm"][k] == strict[k] for k in ("tests", "primary_hits", "treat_hits", "alpha"))
                assert all(r["welch_holm_joint"] == alt[r["protein_id"]]["p_holm"] for r in values)
                assert {(r["method"], r["protein_id"]) for r in approved} == {
                    (method, r["protein_id"]) for r in values
                    for method, field in (("welch", "welch_holm_joint"), ("limma_treat", "treat_holm_joint"))
                    if float(r[field]) <= .05}
                for method, field in (("welch", "welch_holm_joint"), ("treat", "treat_holm_joint")):
                    hits = {v["protein_id"] for v in values if float(v[field]) <= .05}
                    print("CPTAC strict delivery", method, "spikes", len(hits & spikes), "background", len(hits - spikes))
                for key in ("both", "welch_only", "treat_only"):
                    assert via_mcp["limma_treat"][key] == check[key] == sum(r["comparison"] == key for r in values)
                for name in ("protein-treat.csv", "protein-treat.svg", "protein-treat.png"):
                    (output / name).write_bytes(archive.read(name))
                (output / "report-treat.html").write_bytes(archive.read("report.html"))
            else:
                assert "protein-treat.csv" not in archive.namelist()
            (output / "margin-1.5x.csv").write_bytes(archive.read("protein-differential.csv"))
        if use_treat and os.environ.get("BIOAGENT_CHECK_DELIVERY") == "1":
            from reference_delivery import verify_delivery
            delivered = verify_delivery(store, output / "delivery", qc["id"], "prepare_proteomics_differential",
                                        {"groups_tsv": groups.decode(), "comparison": "CD", "reference": "CC",
                                         "min_abs_log2fc": margin, "limma_treat": True},
                                        path.name, "定量蛋白组差异丰度结果包", "protein-treat", upload=matrix)
            assert delivered["limma_treat"] == via_mcp["limma_treat"]
            assert delivered["holm"] == via_mcp["holm"]
            check_paired_primary(store, output)
            primary = verify_delivery(store, output / "moderated", qc["id"], "prepare_proteomics_differential",
                                      {"groups_tsv": groups.decode(), "comparison": "CD", "reference": "CC",
                                       "min_abs_log2fc": margin, "moderated_primary": True},
                                      path.name, "定量蛋白组差异丰度结果包", "plot", upload=matrix)
            assert primary["model"] == "limma_independent" and primary["tested"] == len(values)
            with ZipFile(output / "moderated" / path.name) as archive:
                calls = list(csv.DictReader(archive.read("protein-holm.csv").decode().splitlines()))
                assert len(calls) == primary["holm"]["primary_hits"]
                assert all(r["method"] == "limma_independent" and float(r["p_holm"]) <= .025 for r in calls)
    summary = {"source": SOURCE, "source_sha256": sha256(raw).hexdigest(), "publication": PUBLICATION,
               "reference": "6C (2.22 fmol/μL UPS1)", "comparison": "6D (6.67 fmol/μL UPS1)", "samples": SAMPLES,
               "preparation": "Published MaxLFQ columns; remove reverse and site-only hits, retain UPS1 in mixed groups.",
               "proteins": len(rows), "tested": record["summary"]["tested"], "spike_ins_tested": len(effects),
               "spike_in_median_log2_fold_change": median(effects), "baseline": baseline,
               "sensitivity_analysis": sensitivity, "exclusions": record["exclusions"],
               "scope": "Triplicate technical runs in a yeast background. Non-spike calls are a diagnostic, not an estimate of biological FDR."}
    (output / "source.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this benchmark on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "proteomics-differential-benchmark")
