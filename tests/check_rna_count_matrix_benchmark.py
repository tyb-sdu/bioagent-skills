"""Validate matrix assembly and handoff to bulk differential expression on CI."""

import asyncio
import csv
import io
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from playwright.sync_api import expect, sync_playwright

from bioagent_skills import differential, rna_count_matrix, rna_counts
from bioagent_skills.jobs import JobError
from check_trajectory_workflow import SmokeJobStore
from workbench_browser import approve_in_browser, call_stdio, running_workbench


def completed_count(store, sample, counts, *, strand="unstranded"):
    """Supply the same completed count-job records emitted by the separate HISAT2 CI check."""
    parent = uuid4().hex
    plan = rna_counts.prepare_plan("Synthetic RNA counts", parent=parent, layout="single-end",
                                  options={"sample_id": sample, "strand": strand}, reference=b"a", annotation=b"b")
    job_id = uuid4().hex
    folder = store.root / job_id
    folder.mkdir()
    (folder / rna_counts.COUNTS).write_text(
        "feature_id\t" + sample + "\n" + "".join(f"{gene}\t{count}\n" for gene, count in counts),
        encoding="ascii")
    (folder / "run.json").write_text(json.dumps({"workflow": rna_counts.WORKFLOW_ID,
         "sample_id": sample, "source_job_id": parent, "reference": {"alias": "synthetic"},
         "layout": "single-end", "strand": strand}), encoding="utf-8")
    with store._connect() as db:
        db.execute("""
            INSERT INTO jobs (id, status, request, plan, progress, message, artifacts, created_at, updated_at, heartbeat_at)
            VALUES (?, 'completed', 'CI fixture', ?, 100, '', ?, 1, 1, 1)
            """, (job_id, json.dumps(plan), json.dumps([rna_counts.COUNTS, "run.json"])))
    return job_id


def check_clients(store, identifiers, groups, output):
    with running_workbench(store) as (server, credentials):
        def mcp(tool, args):
            return asyncio.run(call_stdio(store, server.server_port, tool, args))

        matrix_job = mcp("prepare_rna_count_matrix", {"source_job_ids": identifiers})
        assert matrix_job["status"] == "pending" and matrix_job["plan"]["source_job_ids"] == identifiers
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(f"{server.origin}/#job={identifiers[0]}")
            page.locator("#rna-matrix-add").click()
            expect(page.locator("#rna-matrix-ids")).to_have_value(identifiers[0])
            for job_id in identifiers[1:]:
                page.locator("#rna-matrix-recent").select_option(job_id)
            page.locator("#preview").click()
            approve_in_browser(page)
            for name in (rna_count_matrix.MATRIX, rna_count_matrix.SAMPLE_STATS, "report.html"):
                with page.expect_download() as download:
                    page.locator(f'#result-links a[href$="/{name}"]').click()
                download.value.save_as(output / name)
            page.locator("#rna-matrix-de").click()
            expect(page.locator("#de-rna-matrix-parent")).not_to_have_value("")
            page.locator("#groups").set_input_files({"name": "groups.tsv", "mimeType": "text/plain", "buffer": groups})
            page.locator("#comparison").fill("treatment")
            page.locator("#reference").fill("control")
            page.locator("#preview").click()
            approve_in_browser(page)
            with page.expect_download() as download:
                page.locator('#result-links a[href$="/differential.csv"]').click()
            download.value.save_as(output / "differential.csv")
            page.goto(matrix_job["review_url"])
            approve_in_browser(page)
            browser.close()

        result = mcp("get_job", {"job_id": matrix_job["id"]})
        assert result["status"] == "completed"
        assert {key: result["summary"][key] for key in ("samples", "genes", "zero_count_samples")} == {
            "samples": 8, "genes": 96, "zero_count_samples": 0}
        followup = mcp("prepare_bulk_differential_expression", {
            "source_job_id": matrix_job["id"], "groups_tsv": groups.decode("ascii"),
            "comparison": "treatment", "reference": "control"})
        assert followup["plan"]["source_job_id"] == matrix_job["id"] and followup["status"] == "pending"


def check_bad_sources(store, identifiers, sample, counts):
    mismatch = completed_count(store, "Mismatch", counts, strand="reverse")
    duplicate = completed_count(store, sample, counts)
    for candidate, expected in ((mismatch, "须一致"), (duplicate, "均须唯一")):
        try:
            store.create(rna_count_matrix.TITLE, workflow_id=rna_count_matrix.WORKFLOW_ID,
                         rna_count_job_ids=[identifiers[0], candidate])
        except JobError as error:
            assert expected in str(error)
        else:
            raise AssertionError("Incompatible count jobs were accepted")

    missing = completed_count(store, "Missing", counts[:-1])
    pending = store.create(rna_count_matrix.TITLE, workflow_id=rna_count_matrix.WORKFLOW_ID,
                           rna_count_job_ids=[identifiers[0], missing])
    store.submit(pending["id"])
    assert store.worker_exited[pending["id"]].wait(45)
    state = store.get(pending["id"])
    assert state["status"] == "failed" and "基因集合不同" in state["message"] and not state["artifacts"], state


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    original, groups = differential.demo_inputs(human_ids=True)
    reader = csv.reader(io.StringIO(original.decode("ascii")), delimiter="\t")
    samples = next(reader)[1:]
    rows = list(reader)
    with TemporaryDirectory() as temporary:
        store = SmokeJobStore(Path(temporary))
        identifiers = []
        for index, sample in enumerate(samples, 1):
            ordered = rows if index % 2 else list(reversed(rows))
            identifiers.append(completed_count(store, sample, [(row[0], row[index]) for row in ordered]))
        check_clients(store, identifiers, groups, output)
        check_bad_sources(store, identifiers, samples[0], [(row[0], row[1]) for row in rows])
    assert (output / rna_count_matrix.MATRIX).read_bytes() == original
    with (output / "differential.csv").open(encoding="utf-8") as stream:
        results = {row["feature_id"]: row for row in csv.DictReader(stream)}
    assert float(results["ENSG00000000001"]["log2FoldChange"]) > 1.0
    assert float(results["ENSG00000000011"]["log2FoldChange"]) < -1.0
    (output / "validation.json").write_text(json.dumps({
         "matrix": "96 genes by 8 samples, matched by ID", "web_differential_expression": "passed",
         "mcp_plans_and_summary": "passed", "incompatible_sources": "rejected"}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run RNA count matrix validation on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "rna-count-matrix-benchmark")
