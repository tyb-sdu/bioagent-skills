"""Validate an ATAC consensus-to-differential workflow on GitHub Actions."""

import asyncio
import csv
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from playwright.sync_api import expect, sync_playwright

from bioagent_skills import atac_consensus, atac_differential
from bioagent_skills.jobs import JobError
from check_trajectory_workflow import SmokeJobStore
from workbench_browser import approve_in_browser, call_stdio, running_workbench


def consensus_fixture(store):
    """A completed consensus task with planted abundance changes and one all-zero peak."""
    features, counts, coordinates, samples, groups = atac_differential._demo()
    peak = "Peak_000097"
    coordinates[peak] = "chr2", 9_000, 9_250
    features.append(peak)
    counts.append([0] * len(samples))
    matrix_job_id = uuid4().hex
    folder = store.root / matrix_job_id
    folder.mkdir()
    plan = {"id": atac_consensus.WORKFLOW_ID, "title": atac_consensus.TITLE, "engine": "pysam / Matplotlib",
            "input_mode": "peak-jobs", "outputs": list(atac_consensus.OUTPUTS), "samples": samples}
    with (folder / atac_consensus.MATRIX).open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(("peak_id", *samples))
        writer.writerows((item, *values) for item, values in zip(features, counts, strict=True))
    with (folder / atac_consensus.BED).open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerows((*coords, item) for item, coords in reversed(list(coordinates.items())))
    with store._connect() as db:
        db.execute("""
            INSERT INTO jobs (id, status, request, plan, progress, message, artifacts, created_at, updated_at, heartbeat_at)
            VALUES (?, 'completed', 'Synthetic consensus matrix', ?, 100, '', ?, 1, 1, 1)
            """, (matrix_job_id, json.dumps(plan), json.dumps([atac_consensus.BED, atac_consensus.MATRIX])))
    names, *rows = groups.decode("ascii").splitlines()
    shuffled = ("\n".join((names, *reversed(rows))) + "\n").encode("ascii")
    return matrix_job_id, coordinates, shuffled


def download_result(page, folder):
    approve_in_browser(page)
    folder.mkdir()
    for name in (atac_differential.TABLE, "plot.png", "report.html", "run.json"):
        with page.expect_download() as download:
            page.locator(f'#result-links a[href$="/{name}"]').click()
        download.value.save_as(folder / name)


def check_clients(store, source_id, groups, output):
    with running_workbench(store) as (server, credentials):
        def mcp(tool, args):
            return asyncio.run(call_stdio(store, server.server_port, tool, args))

        plan = mcp("prepare_atac_differential", {"source_job_id": source_id, "groups_tsv": groups.decode("ascii"),
                                                 "comparison": "control", "reference": "treatment"})
        assert plan["status"] == "pending" and plan["plan"]["source_job_id"] == source_id
        demo = mcp("prepare_atac_differential", {})
        assert demo["plan"]["input_mode"] == "demo"
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(f"{server.origin}/#job={source_id}")
            page.locator("#atac-differential-followup").click()
            expect(page.locator("#atac-differential-parent")).to_have_value(source_id)
            page.locator("#atac-differential-groups").set_input_files({
                "name": "groups.tsv", "mimeType": "text/tab-separated-values", "buffer": groups})
            page.locator("#atac-differential-comparison").fill("treatment")
            page.locator("#atac-differential-reference").fill("control")
            page.locator("#preview").click()
            download_result(page, output / "web")
            page.goto(plan["review_url"])
            download_result(page, output / "mcp")
            page.goto(demo["review_url"])
            approve_in_browser(page)
            browser.close()
        result = mcp("get_job", {"job_id": plan["id"]})
        assert result["status"] == "completed" and result["summary"]["peaks"] == 97
        assert result["summary"]["low_count"] == 1
        assert result["summary"]["more_accessible"] > 0 and result["summary"]["less_accessible"] > 0


def check_results(output, coords):
    from score_accuracy import report, signed_calls
    rows = {}
    for folder in ("web", "mcp"):
        with (output / folder / atac_differential.TABLE).open(encoding="utf-8", newline="") as stream:
            records = {row["peak_id"]: row for row in csv.DictReader(stream, delimiter="\t")}
        assert {name: (row["chromosome"], int(row["start_0based"]), int(row["end_exclusive"]))
                for name, row in records.items()} == coords
        assert records["Peak_000097"]["status"] == "low_count" and records["Peak_000097"]["padj"] == "NA"
        for i, expected in ((1, "up"), (11, "down")):
            row = records[f"Peak_{i:06d}"]
            expected = expected if folder == "web" else {"up": "down", "down": "up"}[expected]
            assert row["status"] == expected and float(row["padj"]) < .05
        report = (output / folder / "report.html").read_text(encoding="utf-8")
        assert "差异可及性" in report and "0 基半开区间" in report and "可及性升高" in report
        assert (output / folder / "plot.png").read_bytes().startswith(b"\x89PNG")
        rows[folder] = records
    assert abs(float(rows["web"]["Peak_000001"]["log2FoldChange"]) +
               float(rows["mcp"]["Peak_000001"]["log2FoldChange"])) < .01
    def call(source, i):
        return {"up": 1, "down": -1}.get(rows[source][f"Peak_{i:06d}"]["status"], 0)
    for source, sign in (("web", 1), ("mcp", -1)):
        scores = signed_calls((sign * (1 if i <= 10 else -1 if i <= 20 else 0), call(source, i))
                              for i in range(1, 97))
        report("ATAC-" + source, **scores)


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as temporary:
        store = SmokeJobStore(Path(temporary))
        source_id, coords, groups = consensus_fixture(store)
        check_clients(store, source_id, groups, output)
        try:
            store.create(atac_differential.TITLE, workflow_id=atac_differential.WORKFLOW_ID,
                         atac_differential_parent=source_id, groups=groups.replace(b"S1\t", b"Other\t"),
                         comparison="treatment", reference="control")
        except JobError as error:
            assert "完全一致" in str(error)
        else:
            raise AssertionError("Mismatched groups were accepted")
    check_results(output, coords)
    (output / "validation.json").write_text(json.dumps({
        "web_and_mcp": "passed", "planted_increase_and_decrease": "passed", "reversed_contrast": "passed",
        "mismatched_sample_ids": "rejected", "zero_count_peak": "retained and untested",
        "coordinate_join": "97 peaks verified by ID"}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run ATAC differential validation on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "atac-differential-benchmark")
