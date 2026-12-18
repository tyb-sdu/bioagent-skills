"""Check browser and MCP execution against matched public CPTAC abundance tables."""

import asyncio
import csv
from hashlib import sha256
from io import BytesIO, StringIO, TextIOWrapper
import json
from math import isclose
import os
from pathlib import Path
import re
import tempfile
from zipfile import ZipFile

from playwright.sync_api import expect, sync_playwright
from scipy.stats import spearmanr

from bioagent_skills import coexpression, multiomics
from bioagent_skills.public_source import download

from check_trajectory_workflow import SmokeJobStore
from workbench_browser import approve_in_browser, call_stdio, running_workbench


REVISION = "86690e1ed9752b1dcd50b5657f5f05eafa4b6b78"
SOURCE = f"https://media.githubusercontent.com/media/cBioPortal/datahub/{REVISION}/public/paad_cptac_2021"
PAPER = "https://pubmed.ncbi.nlm.nih.gov/34534465/"
TABLES = {
    "data_mrna_seq_v2_rsem.txt": (64, "a178c9b12c13ebec1742874ddaccf8a8290e8918e7d4263b410921ae4cf604c5"),
    "data_protein_quantification.txt": (32, "ecba9974cc54e2390ffd7761562e5a471bb6608bac4fb4e050bf168c850c746d"),
}


def source_rows(raw, samples, *, proteins):
    result, repeated = {}, set()
    with TextIOWrapper(BytesIO(raw), encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        header = next(rows)
        assert header[0] == ("Composite.Element.REF" if proteins else "Hugo_Symbol")
        columns = [header.index(name) for name in samples]
        for row in rows:
            if len(row) != len(header):
                raise AssertionError("Unexpected source table shape")
            gene = row[0]
            if proteins:
                symbol, separator, alias = gene.partition("|")
                if not separator or symbol != alias:
                    continue
                gene = symbol
            if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,127}", gene) or gene == "NA":
                continue
            if gene in result:
                repeated.add(gene)
            result[gene] = tuple(row[i] if row[i].strip().upper() not in ("", "NA", "NAN", "NULL") else "" for i in columns)
    return {gene: values for gene, values in result.items() if gene not in repeated}


def table(samples, genes, abundances):
    stream = StringIO(newline="")
    output = csv.writer(stream, delimiter="\t", lineterminator="\n")
    output.writerow(["gene_id", *samples])
    output.writerows((gene, *abundances[gene]) for gene in genes)
    return stream.getvalue().encode()


def public_subset():
    files = []
    for filename, (maximum, checksum) in TABLES.items():
        raw = download(f"{SOURCE}/{filename}", maximum * 1024 * 1024)
        assert sha256(raw).hexdigest() == checksum
        files.append(raw)
    rna_header, proteins_header = [BytesIO(raw).readline().decode("utf-8-sig").rstrip("\r\n").split("\t") for raw in files]
    samples = sorted(set(rna_header[2:]) & set(proteins_header[1:]))[:24]
    assert len(samples) == 24
    rna = source_rows(files[0], samples, proteins=False)
    proteins = source_rows(files[1], samples, proteins=True)
    genes = sorted(rna.keys() & proteins.keys())[:256]
    assert len(genes) == 256
    raw_rna = table(samples, genes, rna)
    reversed_proteins = {gene: proteins[gene][::-1] for gene in genes}
    raw_proteins = table(samples[::-1], genes[::-1], reversed_proteins)
    return raw_rna, raw_proteins, samples, {gene: (rna[gene], proteins[gene]) for gene in genes}


def check_entry_points(store, rna, proteins, output):
    with running_workbench(store) as (server, credentials):
        planned = asyncio.run(call_stdio(store, server.server_port, "prepare_multiomics_overview",
            {"rna_table": multiomics.DEMO_RNA.decode(), "protein_table": multiomics.DEMO_PROTEIN.decode()}))
        assert planned["status"] == "pending" and planned["plan"]["input_mode"] == "abundance-tables"
        assert planned["review_url"].startswith(server.origin + "/#job=")
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(server.origin)
            page.locator("#workflow").select_option(multiomics.WORKFLOW_ID)
            page.locator('input[name="mode"][value="custom"]').check()
            for name, raw in (("rna", rna), ("protein", proteins)):
                page.locator(f"#multiomics-{name}").set_input_files({
                    "name": f"cptac-{name}.tsv", "mimeType": "text/tab-separated-values", "buffer": raw})
            page.locator("#preview").click()
            approve_in_browser(page)
            expect(page.get_by_role("link", name="共同变化候选基因")).to_be_visible()
            with page.expect_download() as result:
                page.get_by_role("link", name="转录组与蛋白组联合结果包").click()
            result.value.save_as(output / multiomics.ARCHIVE)
            page.goto(planned["review_url"])
            approve_in_browser(page)
            browser.close()
        finished = asyncio.run(call_stdio(store, server.server_port, "get_job", {"job_id": planned["id"]}))
        assert finished["status"] == "completed" and finished["summary"]["matched_samples"] == 7
        assert finished["summary"]["co_varying_genes"] == 3
        assert {item["name"] for item in finished["artifacts"]} == set(multiomics.OUTPUTS)


def verify_archive(path, rna, proteins, samples, source):
    correlations = 0
    with ZipFile(path) as archive:
        assert archive.testzip() is None
        report = json.loads(archive.read("run.json"))
        assert report["summary"]["matched_samples"] == len(samples) and report["summary"]["shared_genes"] == len(source)
        assert report["source_sha256"] == {"rna": sha256(rna).hexdigest(), "proteins": sha256(proteins).hexdigest()}
        rows = {row["gene_id"]: row for row in csv.DictReader(archive.read(multiomics.RESULTS_CSV).decode().splitlines())}
        assert rows.keys() == source.keys()
        for gene, (rna_values, protein_values) in source.items():
            pairs = [(float(a), float(b)) for a, b in zip(rna_values, protein_values) if a.strip() and b.strip()]
            row = rows[gene]
            assert int(row["paired_samples"]) == len(pairs)
            if len(pairs) < 5:
                assert row["status"] == "insufficient_pairs" and row["spearman_rho"] == ""
                continue
            a, b = zip(*pairs)
            if len(set(a)) == 1 or len(set(b)) == 1:
                assert row["status"] == "constant_input" and row["spearman_rho"] == ""
                continue
            expected = float(spearmanr(a, b).statistic)
            assert row["status"] == "correlated" and isclose(float(row["spearman_rho"]), expected, abs_tol=1e-12)
            correlations += 1
        candidates = list(csv.DictReader(archive.read(multiomics.JOINT_CSV).decode().splitlines()))
        assert candidates and all(float(row["spearman_rho"]) >= .60 and row["pattern"] == "co_varying" for row in candidates)
        assert len(candidates) == report["summary"]["co_varying_genes"]
        assert correlations == report["summary"]["correlated_genes"] and correlations >= 200
        assert {"report.html", "figure.svg", "sample-matching.csv", "example-pairs.csv"} <= set(archive.namelist())
    return report["summary"]


def check_coexpression(store, raw, samples, source, output):
    target = next(gene for gene, (values, _) in source.items() if all(values) and len(set(map(float, values))) > 1)
    with running_workbench(store) as (server, credentials):
        demo = asyncio.run(call_stdio(store, server.server_port, "prepare_coexpression",
                                      {"expression_table": coexpression.DEMO.decode().replace("\t", ","),
                                       "target_gene": coexpression.DEMO_GENE}))
        assert demo["status"] == "pending" and demo["plan"]["input_mode"] == "expression-table"
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(server.origin)
            page.locator("#workflow").select_option(coexpression.WORKFLOW_ID)
            page.locator('input[name="mode"][value="custom"]').check()
            page.locator("#coexpression-table").set_input_files(
                {"name": "cptac-rna.tsv", "mimeType": "text/tab-separated-values", "buffer": raw})
            page.locator("#coexpression-target").fill(target)
            page.locator("#preview").click()
            approve_in_browser(page)
            expect(page.get_by_role("link", name="正负相关候选基因")).to_be_visible()
            with page.expect_download() as downloaded:
                page.get_by_role("link", name="共表达结果包").click()
            downloaded.value.save_as(output / coexpression.ARCHIVE)
            page.goto(demo["review_url"])
            approve_in_browser(page)
            browser.close()

        finished = asyncio.run(call_stdio(store, server.server_port, "get_job", {"job_id": demo["id"]}))
        assert finished["status"] == "completed"
        assert {item["name"] for item in finished["artifacts"]} == set(coexpression.OUTPUTS)
        observed = finished["summary"]
        assert (observed["target_gene"], observed["samples"], observed["compared_genes"]) == ("TARGET", 8, 6)
        assert (observed["correlated"], observed["positive"], observed["negative"],
                observed["insufficient_pairs"], observed["constant_input"]) == (4, 2, 1, 1, 1)
        with store.artifact(demo["id"], coexpression.RANKING).open(encoding="utf-8", newline="") as stream:
            rows = {row["gene_id"]: row for row in csv.DictReader(stream)}
        assert rows["UP"]["paired_samples"] == "7" and float(rows["UP"]["spearman_rho"]) == 1
        assert rows["PATCHY"]["paired_samples"] == "5" and float(rows["PATCHY"]["spearman_rho"]) == 1
        assert float(rows["DOWN"]["spearman_rho"]) == -1
        assert rows["LOW_N"]["status"] == "insufficient_pairs" and rows["FLAT"]["status"] == "constant_input"

    invalid = store.create(coexpression.TITLE, workflow_id=coexpression.WORKFLOW_ID,
                           table=coexpression.DEMO, coexpression_target="ABSENT")
    store.submit(invalid["id"])
    assert store.worker_exited[invalid["id"]].wait(45)
    failed = store.get(invalid["id"])
    assert failed["status"] == "failed" and "找不到目标基因" in failed["message"] and not failed["artifacts"]

    with ZipFile(output / coexpression.ARCHIVE) as archive:
        assert archive.testzip() is None
        assert set(archive.namelist()) == (set(coexpression.OUTPUTS) - {coexpression.ARCHIVE}) | {"figure.svg"}
        record = json.loads(archive.read("run.json"))
        assert record["source_sha256"] == sha256(raw).hexdigest() and record["target_gene"] == target
        rows = {row["gene_id"]: row for row in csv.DictReader(archive.read(coexpression.RANKING).decode().splitlines())}
        assert rows.keys() == source.keys() - {target}
        calculated = 0
        for gene, row in rows.items():
            pair = [(float(a), float(b)) for a, b in zip(source[target][0], source[gene][0]) if a and b]
            assert int(row["paired_samples"]) == len(pair)
            if len(pair) < 5 or any(len(set(values)) == 1 for values in zip(*pair)):
                expected_status = "insufficient_pairs" if len(pair) < 5 else "constant_input"
                assert row["status"] == expected_status and row["spearman_rho"] == ""
                continue
            assert row["status"] == "correlated"
            assert isclose(float(row["spearman_rho"]), spearmanr(*zip(*pair)).statistic, abs_tol=1e-12)
            calculated += 1
        candidates = list(csv.DictReader(archive.read(coexpression.CANDIDATES).decode().splitlines()))
        assert {row["gene_id"] for row in candidates} == {
            row["gene_id"] for row in rows.values() if row["direction"] in {"positive", "negative"}
        }
        assert all(abs(float(row["spearman_rho"])) >= .60 for row in candidates)
        summary = record["summary"]
        assert summary["samples"] == len(samples) and summary["compared_genes"] == len(source) - 1
        assert summary["correlated"] == calculated and calculated > 200
        assert len(candidates) == summary["positive"] + summary["negative"]
        return {"target": target, "browser": "passed", "mcp_stdio": "passed", **summary}


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    rna, proteins, samples, source = public_subset()
    with tempfile.TemporaryDirectory() as temporary:
        store = SmokeJobStore(Path(temporary))
        check_entry_points(store, rna, proteins, output)
        coexpression_result = check_coexpression(store, rna, samples, source, output)
    summary = verify_archive(output / multiomics.ARCHIVE, rna, proteins, samples, source)
    (output / "source.json").write_text(json.dumps({"paper": PAPER, "tables": {
        f"{SOURCE}/{filename}": digest for filename, (_, digest) in TABLES.items()},
        "preparation": "Used 24 common sample IDs and 256 non-ambiguous shared gene symbols from public CPTAC tables. Reversed protein sample and gene order to exercise ID matching.",
        "checks": {"browser_upload_and_download": True, "mcp_stdio_to_browser_review": True},
        "summary": summary, "coexpression": coexpression_result}, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"browser": "passed", "mcp_stdio": "passed", "multiomics": summary,
                      "coexpression": coexpression_result}, sort_keys=True))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run the multiomics benchmark on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "multiomics-benchmark")
