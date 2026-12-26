"""Exercise real browser and MCP flows against public fecal abundance data in CI."""

import asyncio
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from io import StringIO
from itertools import combinations
import json
from math import fsum, isclose, log
import os
from pathlib import Path
import tempfile
from zipfile import ZipFile

import numpy as np
from playwright.sync_api import expect, sync_playwright

from bioagent_skills import microbiome
from bioagent_skills.public_source import download

from check_trajectory_workflow import SmokeJobStore
from workbench_browser import approve_in_browser, call_stdio, running_workbench


REVISION = "c435a1a0fec9db4e061705bef401397cdf20d39a"
SOURCE = f"https://raw.githubusercontent.com/emily-ebel/indian-gut-microbiome/{REVISION}"
PAPER = "https://pubmed.ncbi.nlm.nih.gov/42424147/"
TABLE_NAME, GROUPS_NAME = "Fig2_relab_SRG.csv", "sample_metadata.csv"


def tsv(rows):
    buffer = StringIO(newline="")
    csv.writer(buffer, delimiter="\t", lineterminator="\n").writerows(rows)
    return buffer.getvalue().encode()


def public_subset():
    abundance = download(f"{SOURCE}/{TABLE_NAME}", 2 * 1024 * 1024)
    metadata = download(f"{SOURCE}/{GROUPS_NAME}", 128 * 1024)
    profiles = defaultdict(lambda: defaultdict(float))
    for row in csv.DictReader(abundance.decode("utf-8-sig").splitlines()):
        species = " ".join("".join(char if char.isprintable() else " " for char in row["species"]).split())
        if row["sample_type"] == "fecal" and species not in ("", "NA"):
            profiles[row["sample"]][species] += float(row["rel_ab"])
    subjects, grouping, counts = set(), {}, Counter()
    rows = sorted(csv.DictReader(metadata.decode("utf-8-sig").splitlines()), key=lambda row: row["sample"])
    for row in rows:
        sample, group, subject = row["sample"], row["tribe"], row["individual_id"]
        if (row["sample_type"] == "fecal" and group in ("Gondia", "Madia") and counts[group] < 8
                and subject not in ("", "NA") and subject not in subjects
                and sample in profiles and fsum(profiles[sample].values()) > 0):
            subjects.add(subject)
            grouping[sample] = group
            counts[group] += 1
    assert set(counts) == {"Gondia", "Madia"} and min(counts.values()) >= 3, counts
    taxa = sorted({species for sample in grouping for species in profiles[sample] if profiles[sample][species] > 0})
    assert len(taxa) > 30
    columns = ("species_id", *grouping)
    taxon_rows = ((taxon, *(str(profiles[sample].get(taxon, 0)) for sample in grouping)) for taxon in taxa)
    table = tsv([columns, *taxon_rows])
    groups = tsv([("sample_id", "group"), *grouping.items()])
    return table, groups, taxa, grouping, profiles, {TABLE_NAME: sha256(abundance).hexdigest(),
                                                     GROUPS_NAME: sha256(metadata).hexdigest()}


def run_entry_points(store, table, groups, output):
    with running_workbench(store) as (server, credentials):
        planned = asyncio.run(call_stdio(store, server.server_port, "prepare_microbiome_overview",
            {"abundance_table": microbiome.DEMO.decode(), "groups_table": microbiome.DEMO_GROUPS.decode(), "permanova": True}))
        assert planned["status"] == "pending" and planned["plan"]["input_mode"] == "abundance-table"
        assert planned["review_url"].startswith(server.origin + "/#job=")
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(server.origin)
            page.locator("#workflow").select_option(microbiome.WORKFLOW_ID)
            page.locator('input[name="mode"][value="custom"]').check()
            page.locator("#microbiome-table").set_input_files({
                "name": "public-abundance.tsv", "mimeType": "text/tab-separated-values", "buffer": table})
            page.locator("#microbiome-groups").set_input_files({
                "name": "public-groups.tsv", "mimeType": "text/tab-separated-values", "buffer": groups})
            page.locator("#microbiome-permanova").check()
            page.locator("#preview").click()
            approve_in_browser(page)
            expect(page.get_by_role("link", name="Bray–Curtis 距离矩阵")).to_be_visible()
            with page.expect_download() as result:
                page.get_by_role("link", name="微生物组分析结果包").click()
            result.value.save_as(output / microbiome.ARCHIVE)
            page.goto(planned["review_url"])
            approve_in_browser(page)
            browser.close()
        finished = asyncio.run(call_stdio(store, server.server_port, "get_job", {"job_id": planned["id"]}))
        assert finished["status"] == "completed" and finished["summary"]["samples"] == 8
        assert finished["summary"]["permanova_status"] == "tested"
        assert {item["name"] for item in finished["artifacts"]} == set(microbiome.OUTPUTS)


def verify_archive(path, table, groups, taxa, grouping, profiles):
    normalized = {}
    with ZipFile(path) as archive:
        assert archive.testzip() is None
        report = json.loads(archive.read("run.json"))
        assert report["summary"] == {"samples": len(grouping), "taxa": len(taxa), "observed_taxa": len(taxa), "groups": 2}
        assert report["source_sha256"] == {"abundance": sha256(table).hexdigest(), "groups": sha256(groups).hexdigest()}
        for row in csv.DictReader(archive.read(microbiome.ALPHA_CSV).decode().splitlines()):
            sample = row["sample_id"]
            amounts = [profiles[sample].get(taxon, 0) for taxon in taxa]
            total = fsum(amounts)
            vector = normalized[sample] = [value / total for value in amounts]
            assert row["group"] == grouping[sample]
            assert int(row["observed_taxa"]) == sum(value > 0 for value in amounts)
            assert isclose(float(row["shannon"]), -fsum(p * log(p) for p in vector if p > 0), abs_tol=1e-12)
        assert normalized.keys() == grouping.keys()
        beta = {row.pop("sample_id"): row for row in csv.DictReader(archive.read(microbiome.BETA_CSV).decode().splitlines())}
        assert beta.keys() == grouping.keys()
        for a, b in combinations(grouping, 2):
            distance = .5 * fsum(abs(x - y) for x, y in zip(normalized[a], normalized[b]))
            assert isclose(float(beta[a][b]), distance, abs_tol=1e-12)
            assert float(beta[a][b]) == float(beta[b][a])
        assert all(float(beta[sample][sample]) == 0 for sample in grouping)

        distances = np.asarray([[float(beta[a][b]) for b in grouping] for a in grouping])
        n = len(grouping)
        centering = np.eye(n) - np.ones((n, n)) / n
        gram = -.5 * centering @ distances**2 @ centering
        group_names = sorted(set(grouping.values()))
        design = np.asarray([[label == group for group in group_names] for label in grouping.values()], dtype=float)
        projection = design @ np.linalg.pinv(design)
        explained = np.trace(projection @ gram)
        total = np.trace(gram)
        permanova = report["permanova"]
        assert permanova["status"] == "tested" and permanova["permutations"] == 999
        assert isclose(permanova["r_squared"], explained / total, abs_tol=1e-12)
        assert isclose(permanova["pseudo_f"], (n - 2) * explained / (total - explained), abs_tol=1e-10)
        rng = np.random.default_rng(permanova["seed"])
        above = 0
        for _ in range(permanova["permutations"]):
            order = rng.permutation(n)
            permuted = projection[np.ix_(order, order)]
            above += np.trace(permuted @ gram) >= explained - total * 1e-12
        assert permanova["p_value"] == (1 + above) / 1000
        print("BIOAGENT_SCORE " + json.dumps(dict(case="microbiome", n=n, pairs=n*(n-1)//2,
              p=permanova["p_value"], r2_error=abs(permanova["r_squared"]-explained/total))))
        eigenvalues = np.linalg.eigvalsh(gram)[::-1]
        assert np.allclose(report["pcoa"]["axis_positive_inertia_fractions"],
                           eigenvalues[:2] / eigenvalues[eigenvalues > np.abs(eigenvalues).max() * 1e-10].sum())
        assert {"group-composition.csv", "group-alpha.csv", "group-distances.csv", "pcoa.csv", "figure.svg"} <= set(archive.namelist())
    return report["summary"], permanova


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    table, groups, taxa, grouping, profiles, hashes = public_subset()
    with tempfile.TemporaryDirectory() as temporary:
        run_entry_points(SmokeJobStore(Path(temporary)), table, groups, output)
    summary, stats = verify_archive(output / microbiome.ARCHIVE, table, groups, taxa, grouping, profiles)
    (output / "source.json").write_text(json.dumps({
        "paper": PAPER, "tables": {f"{SOURCE}/{name}": digest for name, digest in hashes.items()},
        "preparation": "Selected up to eight unique fecal donors per cohort, normalized species label whitespace, and summed assigned genome-cluster abundances by species.",
        "checks": {"browser_upload_and_download": True, "mcp_stdio_to_browser_review": True},
        "summary": summary, "permanova": stats,
    }, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"browser": "passed", "mcp_stdio": "passed", "microbiome": summary}, sort_keys=True))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run the microbiome benchmark on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "microbiome-benchmark")
