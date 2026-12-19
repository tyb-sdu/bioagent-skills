"""Check controlled ChIP-seq peak calling and annotation handoff on Actions."""

import asyncio
import csv
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from playwright.sync_api import expect, sync_playwright

from bioagent_skills import chip_peaks, peak_annotation, read_alignment
from bioagent_skills.jobs import JobError
from check_trajectory_workflow import SmokeJobStore
from workbench_browser import approve_in_browser, call_stdio, running_workbench


def completed_alignment(store, *, treatment, paired, reference="GRCh38-fixture", signal_offset=0):
    """Register coordinate-sorted synthetic BAM with the same metadata as an alignment job."""
    job_id = uuid4().hex
    folder = store.root / job_id
    folder.mkdir()
    layout = "paired-end" if paired else "single-end"
    plan = {"id": read_alignment.WORKFLOW_ID, "title": read_alignment.TITLE, "input_mode": layout,
            "layout": layout, "outputs": list(read_alignment.OUTPUTS)}
    chip_peaks.write_demo_bam(folder / read_alignment.BAM, treatment=treatment, paired=paired,
                             human_header=True, signal_offset=signal_offset)
    labels = [f"fixture-{treatment}-{signal_offset}-{mate}" for mate in range(2 if paired else 1)]
    (folder / "run.json").write_text(json.dumps({
        "workflow": read_alignment.WORKFLOW_ID, "layout": layout,
        "reference": {"source": "host-index", "alias": reference},
        "read_sha256": labels}), encoding="utf-8")
    with store._connect() as db:
        db.execute("""
            INSERT INTO jobs (id, status, request, plan, progress, message, artifacts, created_at, updated_at, heartbeat_at)
            VALUES (?, 'completed', 'Synthetic GRCh38-shaped BAM', ?, 100, '', ?, 1, 1, 1)
            """, (job_id, json.dumps(plan), json.dumps([read_alignment.BAM, "run.json"])))
    return job_id


def downloads(page, output):
    approve_in_browser(page)
    output.mkdir()
    for name in (chip_peaks.PEAKS, "report.html", "run.json"):
        with page.expect_download() as download:
            page.locator(f'#result-links a[href$="/{name}"]').click()
        download.value.save_as(output / name)


def verify_peaks(output, single, demo):
    with (output / chip_peaks.PEAKS).open(encoding="ascii", newline="") as stream:
        rows = list(csv.reader(stream, delimiter="\t"))
    assert rows and all(len(row) == 10 for row in rows)
    peaks = [(item[0], int(item[1]), int(item[2])) for item in rows]
    assert any(chrom == "chr1" and start <= 20_100 <= end for chrom, start, end in peaks), peaks
    assert all(float(row[8]) >= 1.30 for row in rows)
    record = json.loads((output / "run.json").read_text(encoding="utf-8"))
    assert record["summary"]["peaks"] == len(rows)
    assert record["thresholds"]["single_end_fragment_length"] == (150 if single else None)
    assert record["genome"] == ("synthetic" if demo else "GRCh38")
    if not demo:
        plan = peak_annotation.prepare_plan("Check same-workbench annotation", upload=(output / chip_peaks.PEAKS).read_bytes())
        assert plan["input_mode"] == "peak-bed"


def verify_clients(store, paired, single, output):
    with running_workbench(store) as (server, credentials):
        def mcp(tool, args):
            return asyncio.run(call_stdio(store, server.server_port, tool, args))

        pending = mcp("prepare_chipseq_peaks", {"treatment_job_id": single[0], "control_job_id": single[1]})
        assert pending["status"] == "pending" and pending["plan"]["layout"] == "single-end"
        demo = mcp("prepare_chipseq_peaks", {})
        assert demo["plan"]["input_mode"] == "demo"

        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(f"{server.origin}/#job={paired[0]}")
            page.locator("#chip-peak-followup").click()
            expect(page.locator("#chip-treatment")).to_have_value(paired[0])
            page.locator("#chip-control").fill(paired[1])
            page.locator("#preview").click()
            downloads(page, output / "web-paired")
            page.locator("#called-peaks-annotate").click()
            expect(page.locator("#peak-annotation-parent")).not_to_have_value("")
            page.locator("#preview").click()
            expect(page.locator("#status")).to_have_text("待确认")
            expect(page.locator("#analysis-title")).to_have_text(peak_annotation.TITLE)
            page.goto(pending["review_url"])
            downloads(page, output / "mcp-single")
            page.goto(demo["review_url"])
            downloads(page, output / "demo")
            browser.close()

        complete = mcp("get_job", {"job_id": pending["id"]})
        assert complete["status"] == "completed"
        assert complete["summary"]["peaks"] > 0
        annotation = mcp("prepare_peak_annotation", {"source_job_id": pending["id"]})
        assert annotation["plan"]["source_job_id"] == pending["id"] and annotation["status"] == "pending"


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as temporary:
        store = SmokeJobStore(Path(temporary))
        paired = tuple(completed_alignment(store, treatment=sample, paired=True) for sample in (True, False))
        single = tuple(completed_alignment(store, treatment=sample, paired=False) for sample in (True, False))
        verify_clients(store, paired, single, output)
        for control in (paired[0], single[1]):
            try:
                store.create(chip_peaks.TITLE, workflow_id=chip_peaks.WORKFLOW_ID,
                             chip_treatment=paired[0], chip_control=control)
            except JobError:
                pass
            else:
                raise AssertionError("Invalid treatment/control pair was accepted")
    verify_peaks(output / "web-paired", single=False, demo=False)
    verify_peaks(output / "mcp-single", single=True, demo=False)
    verify_peaks(output / "demo", single=False, demo=True)
    (output / "validation.json").write_text(json.dumps({
        "browser_paired_end": "passed", "mcp_single_end": "passed",
        "known_enrichment": "chr1 around 20,100", "peak_annotation_handoff": "pending plan verified",
        "input": "synthetic single- and paired-end BAM with a planted enrichment"}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run ChIP-seq peak validation on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "chip-peak-benchmark")
