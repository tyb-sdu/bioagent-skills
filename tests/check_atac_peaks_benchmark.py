"""Verify bulk ATAC peaks and independently count fragments overlapping peaks."""

import asyncio
from collections import Counter
import csv
import json
from math import isclose
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from playwright.sync_api import expect, sync_playwright
import pysam

from bioagent_skills import atac_peaks, read_alignment
from bioagent_skills.jobs import JobError
from check_chip_peaks_benchmark import completed_alignment
from check_trajectory_workflow import SmokeJobStore
from workbench_browser import approve_in_browser, call_stdio, running_workbench


def check_boundaries(root):
    raw, unique, narrow = (root / name for name in ("raw.bed", "unique.bed", "peaks.bed"))
    raw.write_text("chr1\t0\t5\nchr1\t0\t5\nchr1\t4\t8\nchr1\t5\t9\nchr1\t12\t15\nchr2\t5\t9\n",
                   encoding="ascii")
    narrow.write_text("chr1\t5\t10\nchr1\t7\t10\nchr1\t10\t12\n", encoding="ascii")
    assert atac_peaks.write_unique_fragments(raw, unique) == {5: 1, 4: 3, 3: 1}
    assert atac_peaks._fragments_in_peaks(unique, narrow) == 2


def verify_output(output, source):
    with (output / atac_peaks.PEAKS).open(encoding="ascii", newline="") as stream:
        rows = list(csv.reader(stream, delimiter="\t"))
    assert rows and all(len(row) == 10 for row in rows)
    peaks = [(row[0], int(row[1]), int(row[2])) for row in rows]
    assert any(chrom == "chr1" and start <= 20_100 < end for chrom, start, end in peaks), peaks
    with pysam.AlignmentFile(source, "rb") as bam:
        eligible = [(read.reference_name, read.reference_start, read.reference_start + read.template_length)
                    for read in bam.fetch(until_eof=True) if read.template_length > 0]
    unique = set(eligible)
    true_frip_numerator = sum(any(chrom == peak_chrom and start < peak_end and peak_start < end
                                  for peak_chrom, peak_start, peak_end in peaks)
                              for chrom, start, end in unique)
    record = json.loads((output / "run.json").read_text(encoding="utf-8"))
    summary = record["summary"]
    assert summary["peaks"] == len(peaks)
    assert summary["fragments"] == len(unique)
    assert summary["coordinate_duplicates"] == len(eligible) - len(unique)
    assert summary["fragments_in_peaks"] == true_frip_numerator
    assert 0 < summary["frip"] < 1 and isclose(summary["frip"], true_frip_numerator / len(unique))
    with (output / atac_peaks.LENGTHS).open(encoding="ascii", newline="") as stream:
        counts = {int(row["fragment_length_bp"]): int(row["fragments"]) for row in csv.DictReader(stream, delimiter="\t")}
    assert counts == Counter(end - start for _, start, end in unique)


def downloads(page, folder):
    approve_in_browser(page)
    folder.mkdir()
    for name in (atac_peaks.PEAKS, atac_peaks.LENGTHS, "run.json", "report.html"):
        with page.expect_download() as download:
            page.locator(f'#result-links a[href$="/{name}"]').click()
        download.value.save_as(folder / name)


def verify_clients(store, source_id, output):
    with running_workbench(store) as (server, credentials):
        def mcp(tool, args):
            return asyncio.run(call_stdio(store, server.server_port, tool, args))

        plan = mcp("prepare_bulk_atac_peaks", {"source_job_id": source_id})
        assert plan["plan"]["input_mode"] == "paired-end" and plan["status"] == "pending"
        demo = mcp("prepare_bulk_atac_peaks", {})
        assert demo["plan"]["input_mode"] == "demo"
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(f"{server.origin}/#job={source_id}")
            page.locator("#atac-peak-followup").click()
            expect(page.locator("#atac-peaks-parent")).to_have_value(source_id)
            page.locator("#preview").click()
            downloads(page, output / "web")
            page.locator("#called-peaks-annotate").click()
            expect(page.locator("#peak-annotation-parent")).not_to_have_value("")
            page.locator("#preview").click()
            expect(page.locator("#status")).to_have_text("待确认")
            page.goto(plan["review_url"])
            downloads(page, output / "mcp")
            page.goto(demo["review_url"])
            approve_in_browser(page)
            browser.close()
        completed = mcp("get_job", {"job_id": plan["id"]})
        assert completed["status"] == "completed"
        assert 0 < completed["summary"]["frip"] < 1
        annotation = mcp("prepare_peak_annotation", {"source_job_id": plan["id"]})
        assert annotation["plan"]["source_job_id"] == plan["id"] and annotation["status"] == "pending"


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as temporary:
        root = Path(temporary)
        store = SmokeJobStore(root / "jobs")
        source_id = completed_alignment(store, treatment=True, paired=True)
        verify_clients(store, source_id, output)
        for folder in ("web", "mcp"):
            verify_output(output / folder, store.artifact(source_id, read_alignment.BAM))
        check_boundaries(root)
        single = completed_alignment(store, treatment=True, paired=False)
        try:
            store.create(atac_peaks.TITLE, workflow_id=atac_peaks.WORKFLOW_ID, atac_peaks_parent=single)
        except JobError as error:
            assert "双端" in str(error)
        else:
            raise AssertionError("ATAC peak calling accepted a single-end alignment")
    (output / "validation.json").write_text(json.dumps({
        "web_and_mcp": "passed", "enrichment": "chr1 around 20,100",
        "frip": "independent brute-force overlap", "annotation_handoff": "pending plan verified",
        "fragment_coordinates": "duplicates and half-open boundaries checked"}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run bulk ATAC peak validation on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "bulk-atac-peaks-benchmark")
