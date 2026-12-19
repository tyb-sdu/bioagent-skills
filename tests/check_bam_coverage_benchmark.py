"""Check coverage QC through the web workbench and MCP on GitHub Actions."""

import asyncio
import csv
import json
from math import isclose
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from playwright.sync_api import expect, sync_playwright
import pysam

from bioagent_skills import bam_coverage, read_alignment
from check_trajectory_workflow import SmokeJobStore, wait_for_completed
from workbench_browser import approve_in_browser, call_stdio, running_workbench


def reference_metrics(bam):
    # Depth emits zeros for all contigs. Use a separate SAMtools executable as the reference.
    lengths = {}
    with pysam.AlignmentFile(bam, "rb") as handle:
        lengths.update(zip(handle.references, handle.lengths))
    reference = {name: [0, 0, 0, 0] for name in lengths}
    depth = subprocess.check_output(["samtools", "depth", "-aa", "-G", "0xF04", str(bam)], text=True)
    for row in depth.splitlines():
        name, _, value = row.split("\t")
        value = int(value)
        counts = reference[name]
        counts[0] += value
        for index, cutoff in enumerate((1, 10, 30), 1):
            counts[index] += value >= cutoff
    return {name: (length, *reference[name]) for name, length in lengths.items()}


def metrics(row):
    return tuple(int(row[key]) for key in ("reference_bases", "aligned_bases", "bases_ge_1x", "bases_ge_10x", "bases_ge_30x"))


def check_csv(path, bam):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    expected = reference_metrics(bam)
    assert {row["reference"]: metrics(row) for row in rows} == expected
    assert all(isclose(float(row["mean_depth"]), int(row["aligned_bases"]) / int(row["reference_bases"]))
               for row in rows)
    return tuple(sum(values) for values in zip(*expected.values()))


def check_cigar_and_flags(directory):
    path = directory / "gapped.bam"
    header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "ref", "LN": 100}, {"SN": "empty", "LN": 50}]}
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for index, (flag, start, cigar, length) in enumerate((
                (0, 2, "2S4M2D2=2X3N4M1I2M", 17),
                (0x100, 3, "12M", 12),
                (0x200, 3, "12M", 12),
                (0x400, 3, "12M", 12),
                (0x800, 3, "12M", 12),
                (0, 5, "12M", 12),
                (0, 88, "12M", 12))):
            read = pysam.AlignedSegment(bam.header)
            read.query_name = f"case-{index}"
            read.query_sequence = "A" * length
            read.query_qualities = [35] * length
            read.reference_id = 0
            read.reference_start = start
            read.mapping_quality = 60
            read.flag = flag
            read.cigarstring = cigar
            bam.write(read)
    assert {row["reference"]: metrics(row) for row in bam_coverage._measure(path)} == reference_metrics(path)


def check_clients(store, parent, output):
    with running_workbench(store) as (server, credentials):
        def mcp(tool, arguments):
            return asyncio.run(call_stdio(store, server.server_port, tool, arguments))

        child = mcp("prepare_bam_coverage", {"source_job_id": parent["id"]})
        assert child["status"] == "pending" and child["plan"]["source_job_id"] == parent["id"]
        demo = mcp("prepare_bam_coverage", {})
        assert demo["status"] == "pending" and demo["plan"]["input_mode"] == "demo"
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(f"{server.origin}/#job={parent['id']}")
            page.locator("#bam-coverage-followup").click()
            expect(page.locator("#bam-coverage-parent")).to_have_value(parent["id"])
            page.locator("#preview").click()
            approve_in_browser(page)
            for name in ("bam-coverage.csv", "report.html", "plot.png"):
                with page.expect_download() as download:
                    page.locator(f'#result-links a[href$="/{name}"]').click()
                download.value.save_as(output / name)
            page.goto(child["review_url"])
            approve_in_browser(page)
            page.goto(demo["review_url"])
            approve_in_browser(page)
            browser.close()

        completed = mcp("get_job", {"job_id": child["id"]})
        assert completed["status"] == "completed"
        assert {artifact["name"] for artifact in completed["artifacts"]} == set(bam_coverage.OUTPUTS)
        assert metrics(completed["summary"]) == (720, 330, 290, 0, 0)
        demo_result = mcp("get_job", {"job_id": demo["id"]})["summary"]
        assert metrics(demo_result) == (260, 880, 75, 35, 20)


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as temporary:
        workspace = Path(temporary)
        store = SmokeJobStore(workspace / "jobs")
        parent = store.create(read_alignment.DEFAULT_REQUEST, workflow_id=read_alignment.WORKFLOW_ID)
        parent = wait_for_completed(store, store.submit(parent["id"]))
        check_clients(store, parent, output)
        expected = check_csv(output / bam_coverage.TABLE, store.artifact(parent["id"], read_alignment.BAM))
        assert expected == (720, 330, 290, 0, 0)
        demo = workspace / "demo.bam"
        bam_coverage._demo(demo)
        assert {row["reference"]: metrics(row) for row in bam_coverage._measure(demo)} == reference_metrics(demo)
        check_cigar_and_flags(workspace)
    report = (output / "report.html").read_text(encoding="utf-8")
    assert all(label in report for label in ("平均读段深度", "≥ 1×", "≥ 10×", "≥ 30×"))
    (output / "validation.json").write_text(json.dumps({
        "web_alignment_handoff": "passed", "mcp_stdio": "passed", "thresholds_and_flags": "passed",
        "reference": "samtools depth -aa -G 0xF04", "data": "synthetic BAM"}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run BAM coverage validation on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "bam-coverage-benchmark")
