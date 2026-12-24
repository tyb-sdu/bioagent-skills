"""Verify the GWAS overview against R on qqman's public simulated data."""

import asyncio
import csv
import gzip
from hashlib import sha256
import json
from math import isclose
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from playwright.sync_api import expect, sync_playwright

from bioagent_skills import gwas
from bioagent_skills.jobs import JobError
from bioagent_skills.public_source import download
from check_trajectory_workflow import SmokeJobStore, wait_for_completed
from workbench_browser import approve_in_browser, call_stdio, running_workbench


DATA = ("https://raw.githubusercontent.com/stephenturner/qqman/"
        "22f1222ed4da4d9ed6062d179a86f17860f37326/data/gwasResults.RData")
MCP_TABLE = """chromosome,base_pair_location,p_value,neg_log_10_p_value,variant_id
25,8,0,420,demo_mt
chr1,51,0.3162,0.5,demo_low
2,69,0,7,demo_equal
X,80,NA,NA,demo_missing
"""
REFERENCE = r"""
setwd(commandArgs(trailingOnly = TRUE)[1])
options(digits = 17)
load("gwasResults.RData")
x <- gwasResults
stopifnot(nrow(x) == 16470L, all(is.finite(x$P) & x$P > 0 & x$P <= 1))
write.table(data.frame(chromosome = x$CHR, base_pair_location = x$BP, p_value = x$P, variant_id = x$SNP),
            "input.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
qq <- data.frame(expected = -log10(ppoints(nrow(x))), observed = -log10(sort(x$P)))
write.csv(qq, "qq-reference.csv", row.names = FALSE)
hits <- which(x$P <= 1e-5)
hits <- hits[order(x$P[hits], x$CHR[hits], x$BP[hits], hits)]
write.csv(data.frame(variant_id = x$SNP[hits], chromosome = x$CHR[hits], position = x$BP[hits], p = x$P[hits]),
          "hits-reference.csv", row.names = FALSE)
counts <- table(x$CHR)
by_chr <- table(factor(x$CHR[hits], levels = names(counts)))
write.csv(data.frame(chromosome = names(counts), tested = as.integer(counts), hits = as.integer(by_chr)),
          "chromosomes-reference.csv", row.names = FALSE)
writeLines(R.version.string, "r-version.txt")
"""


def check_entry_points(store, upload, output):
    with running_workbench(store) as (server, credentials):
        prepared = asyncio.run(call_stdio(store, server.server_port, "prepare_gwas_overview",
                                           {"summary_table": MCP_TABLE, "p_threshold": 1e-7}))
        assert prepared["status"] == "pending"
        assert prepared["plan"]["p_threshold"] == 1e-7 and prepared["plan"]["input_mode"] == "summary-stats"
        assert prepared["review_url"].startswith(server.origin + "/#job=")
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(server.origin)
            page.locator("#workflow").select_option(gwas.WORKFLOW_ID)
            page.locator('input[name="mode"][value="custom"]').check()
            page.locator("#gwas-upload").set_input_files(
                {"name": "qqman-simulated.tsv.gz", "mimeType": "application/gzip", "buffer": upload})
            page.locator("#gwas-threshold").fill("1e-5")
            # A pending MCP job already exists. Delay the upload and check that
            # the old approval action cannot race the newly requested preview.
            def hold_upload(route):
                if route.request.method == "POST":
                    assert page.locator("#approve").is_disabled()
                route.continue_()

            page.route("**/api/jobs", hold_upload)
            page.locator("#preview").click()
            expect(page.locator("#preview")).to_be_enabled()
            page.unroute("**/api/jobs", hold_upload)
            for name in ("qqman.zip", "mcp-example.zip"):
                if name == "mcp-example.zip":
                    page.goto(prepared["review_url"])
                approve_in_browser(page)
                expect(page.get_by_role("link", name="阈值内位点")).to_be_visible()
                with page.expect_download() as result:
                    page.get_by_role("link", name="GWAS 结果包").click()
                result.value.save_as(output / name)
            browser.close()
        result = asyncio.run(call_stdio(store, server.server_port, "get_job", {"job_id": prepared["id"]}))
        assert result["status"] == "completed"
        assert {item["name"] for item in result["artifacts"]} == set(gwas.OUTPUTS)
        s = result["summary"]
        assert (s["rows"], s["tested"], s["hits"], s["missing_p"], s["zero_p"], s["p_threshold"]) == (4, 3, 2, 1, 0, 1e-7)


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def archive_rows(archive, name, delimiter="\t"):
    return list(csv.DictReader(archive.read(name).decode().splitlines(), delimiter=delimiter))


def verify_public(path, reference, upload):
    with ZipFile(path) as archive:
        assert archive.testzip() is None
        assert set(archive.namelist()) == (set(gwas.OUTPUTS) - {gwas.ARCHIVE}) | {"figure.svg", gwas.QQ}
        record = json.loads(archive.read("run.json"))
        assert record["source_sha256"] == sha256(upload).hexdigest()
        assert record["p_threshold"] == 1e-5 and record["input_statistic"] == "p_value"
        summary = record["summary"]
        assert summary["rows"] == summary["tested"] == 16470 and summary["chromosomes"] == 22
        assert summary["missing_p"] == summary["zero_p"] == 0
        ranks = archive_rows(archive, gwas.QQ)
        for rank, (row, expected) in enumerate(zip(ranks, read_csv(reference / "qq-reference.csv"), strict=True), 1):
            assert int(row["rank"]) == rank
            assert isclose(float(row["expected_neg_log_10_p"]), float(expected["expected"]), abs_tol=1e-12)
            assert isclose(float(row["observed_neg_log_10_p"]), float(expected["observed"]), abs_tol=1e-12)
        hits = archive_rows(archive, gwas.HITS)
        for row, expected in zip(hits, read_csv(reference / "hits-reference.csv"), strict=True):
            assert (row["variant_id"], row["chromosome"], row["position_1based"]) == (
                expected["variant_id"], expected["chromosome"], expected["position"])
            assert isclose(float(row["p_value"]), float(expected["p"]), rel_tol=1e-13)
        assert summary["hits"] == len(hits) > 0
        assert archive_rows(archive, gwas.COUNTS, ",") == read_csv(reference / "chromosomes-reference.csv")
        assert "Q–Q" in archive.read("report.html").decode()
        assert archive.read("plot.png").startswith(b"\x89PNG\r\n\x1a\n")
        return summary


def verify_extremes(store, mcp_archive):
    with ZipFile(mcp_archive) as archive:
        assert json.loads(archive.read("run.json"))["input_statistic"] == "neg_log_10_p_value"
        hits = archive_rows(archive, gwas.HITS)
        assert [(row["variant_id"], row["chromosome"], float(row["neg_log_10_p_value"])) for row in hits] == [
            ("demo_mt", "MT", 420.0), ("demo_equal", "2", 7.0)]
        assert all(row["p_value"] == "" for row in hits)
    custom = b"#CHROM,POS,ID,P\nchr2,10,tiny,1e-420\n23,11,zero,0\n26,12,other,0.8\nX,13,one,1\n"
    job = store.create(gwas.TITLE, workflow_id=gwas.WORKFLOW_ID, table=custom)
    job_id = wait_for_completed(store, store.submit(job["id"]))["id"]
    with ZipFile(store.artifact(job_id, gwas.ARCHIVE)) as archive:
        stats = json.loads(archive.read("run.json"))["summary"]
        assert (stats["tested"], stats["hits"], stats["zero_p"], stats["chromosomes"]) == (3, 1, 1, 3)
        hits = archive_rows(archive, gwas.HITS)
        assert len(hits) == 1 and hits[0]["p_value"] == "1e-420" and float(hits[0]["neg_log_10_p_value"]) == 420
        assert float(archive_rows(archive, gwas.QQ)[-1]["observed_neg_log_10_p"]) == 0

    for raw, threshold, message in ((b"CHR,BP,ID\n1,11,s1\n", None, "P 值"),
                                    (gwas.DEMO, 0, "P 值阈值"),
                                    (b"\x1f\x8b not a gzip file", None, "gzip")):
        try:
            store.create(gwas.TITLE, workflow_id=gwas.WORKFLOW_ID, table=raw, gwas_threshold=threshold)
        except JobError as error:
            assert message in str(error), error
        else:
            raise AssertionError(f"Invalid input was accepted: {message}")


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    source = download(DATA, 256 * 1024)
    with TemporaryDirectory() as temp:
        root = Path(temp)
        (root / "gwasResults.RData").write_bytes(source)
        script = root / "reference.R"
        script.write_text(REFERENCE, encoding="utf-8")
        subprocess.run(["Rscript", "--vanilla", str(script), str(root)], timeout=60, check=True)
        upload = gzip.compress((root / "input.tsv").read_bytes(), mtime=0)
        store = SmokeJobStore(root / "jobs")
        check_entry_points(store, upload, output)
        summary = verify_public(output / "qqman.zip", root, upload)
        verify_extremes(store, output / "mcp-example.zip")
        validation = {"browser": "passed", "mcp_stdio": "passed", "extreme_p_values": "passed",
                      "reference": (root / "r-version.txt").read_text().strip(),
                      "source": DATA, "source_sha256": sha256(source).hexdigest(),
                      "source_type": "public simulated GWAS data", "qq_points_checked": summary["tested"],
                      "summary": summary}
    (output / "validation.json").write_text(json.dumps(validation, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(validation, sort_keys=True))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run the GWAS benchmark on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "gwas-benchmark")
