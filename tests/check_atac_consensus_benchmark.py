"""Check ATAC consensus with BEDTools and count fragments independently on CI."""

import asyncio
import csv
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from playwright.sync_api import expect, sync_playwright
import pysam

from bioagent_skills import atac_consensus, atac_peaks, read_alignment
from bioagent_skills.jobs import JobError
from check_chip_peaks_benchmark import completed_alignment
from check_trajectory_workflow import SmokeJobStore, wait_for_completed
from workbench_browser import approve_in_browser, call_stdio, running_workbench


def run_peak_call(store, source):
    plan = store.create(atac_peaks.TITLE, workflow_id=atac_peaks.WORKFLOW_ID, atac_peaks_parent=source)
    return wait_for_completed(store, store.submit(plan["id"]))["id"]


def oracle_regions(root, peak_paths):
    segments = subprocess.check_output(["bedtools", "multiinter", "-i", *map(str, peak_paths)], text=True)
    common = root / "overlapping.bed"
    common.write_text("".join("\t".join(row[:3]) + "\n" for line in segments.splitlines()
                              if int((row := line.split("\t"))[3]) >= 2), encoding="ascii")
    merged = subprocess.check_output(["bedtools", "merge", "-i", str(common)], text=True)
    return [tuple(line.split("\t")) for line in merged.splitlines()]


def verify_counts(store, folder, alignments, intervals):
    with (folder / atac_consensus.BED).open(encoding="ascii", newline="") as stream:
        observed = list(csv.reader(stream, delimiter="\t"))
    assert intervals and [tuple(row[:3]) for row in observed] == intervals
    with (folder / atac_consensus.MATRIX).open(encoding="ascii", newline="") as stream:
        matrix = list(csv.reader(stream, delimiter="\t"))
    assert len(matrix) == len(intervals) + 1
    assert [row[0] for row in matrix[1:]] == [row[3] for row in observed]
    for i, source in enumerate(alignments, 1):
        with pysam.AlignmentFile(store.artifact(source, read_alignment.BAM), "rb") as bam:
            fragments = {(read.reference_name, read.reference_start, read.reference_start + read.template_length)
                         for read in bam.fetch(until_eof=True) if read.template_length > 0}
        expected = [sum(c == chrom and a < int(end) and int(start) < b for c, a, b in fragments)
                    for chrom, start, end in intervals]
        assert [int(row[i]) for row in matrix[1:]] == expected
    return matrix[0]


def check_endpoints(store, ids, output):
    with running_workbench(store) as (server, credentials):
        def mcp(tool, args):
            return asyncio.run(call_stdio(store, server.server_port, tool, args))

        plan = mcp("prepare_atac_consensus", {"source_job_ids": ids, "min_samples": 2, "sample_ids": ["A", "B"]})
        assert plan["status"] == "pending" and plan["plan"]["source_job_ids"] == ids
        demo = mcp("prepare_atac_consensus", {})
        assert demo["plan"]["input_mode"] == "demo"
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(f"{server.origin}/#job={ids[0]}")
            page.locator("#atac-consensus-add").click()
            expect(page.locator("#atac-consensus-ids")).to_have_value(ids[0])
            page.locator("#atac-consensus-recent").select_option(ids[1])
            page.locator("#preview").click()
            for folder in ("web", "mcp"):
                if folder == "mcp":
                    page.goto(plan["review_url"])
                approve_in_browser(page)
                (output / folder).mkdir()
                for name in (atac_consensus.BED, atac_consensus.MATRIX, atac_consensus.SAMPLES, "report.html"):
                    with page.expect_download() as download:
                        page.locator(f'#result-links a[href$="/{name}"]').click()
                    download.value.save_as(output / folder / name)
            page.locator("#called-peaks-annotate").click()
            page.locator("#preview").click()
            expect(page.locator("#status")).to_have_text("待确认")
            page.goto(demo["review_url"])
            approve_in_browser(page)
            browser.close()

        result = mcp("get_job", {"job_id": plan["id"]})
        assert result["summary"]["samples"] == 2 and result["summary"]["peaks"] > 0
        annotation = mcp("prepare_peak_annotation", {"source_job_id": plan["id"]})
        assert annotation["plan"]["source_job_id"] == plan["id"]


def check_support_edges(root):
    first, second, third = (root / name for name in ("first.bed", "second.bed", "third.bed"))
    first.write_text("chr1\t0\t8\nchr1\t3\t9\n", encoding="ascii")
    second.write_text("chr1\t5\t15\n", encoding="ascii")
    third.write_text("chr1\t9\t17\nchr1\t20\t23\n", encoding="ascii")
    sources = first, second, third
    assert atac_consensus._consensus(sources, {"chr1": 30}, minimum=2) == {"chr1": [(5, 15)]}
    assert atac_consensus._consensus(sources, {"chr1": 30}, minimum=3) == {}


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as temporary:
        root = Path(temporary)
        store = SmokeJobStore(root / "jobs")
        alignments = [completed_alignment(store, treatment=True, paired=True, signal_offset=delta) for delta in (0, 30)]
        ids = [run_peak_call(store, source) for source in alignments]
        check_endpoints(store, ids, output)
        expected = oracle_regions(root, [store.artifact(item, atac_peaks.PEAKS) for item in ids])
        assert verify_counts(store, output / "web", alignments, expected) == ["peak_id", "S01", "S02"]
        assert verify_counts(store, output / "mcp", alignments, expected) == ["peak_id", "A", "B"]
        check_support_edges(root)
        duplicate = run_peak_call(store, alignments[0])
        try:
            store.create(atac_consensus.TITLE, workflow_id=atac_consensus.WORKFLOW_ID, atac_consensus_parents=[ids[0], duplicate])
        except JobError as error:
            assert "同一比对任务" in str(error)
        else:
            raise AssertionError("The same BAM was used as two samples")
    (output / "validation.json").write_text(json.dumps({
        "consensus_intervals": "BEDTools multiinter and merge", "fragment_counts": "independent brute-force",
        "web_and_mcp": "passed", "annotation_handoff": "pending plan verified"}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run the ATAC consensus validation on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "atac-consensus-benchmark")
