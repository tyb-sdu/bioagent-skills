"""Exercise short-read alignment and inspect coordinate-sorted BAM on GitHub Actions."""

import asyncio
import base64
import gzip
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from unittest.mock import patch

from playwright.sync_api import expect, sync_playwright
import pysam

from bioagent_skills import fastq_clean, read_alignment
from check_trajectory_workflow import SmokeJobStore, wait_for_completed
from workbench_browser import approve_in_browser, call_stdio, running_workbench


def append_adapter(raw, adapter):
    output = []
    lines = raw.splitlines()
    for index in range(0, len(lines), 4):
        label, seq, separator, quality = lines[index:index + 4]
        output.extend((label, seq + adapter, separator, quality + b"I" * len(adapter)))
    return b"\n".join(output) + b"\n"


def cleaning_parent(store, mates):
    a1, a2 = fastq_clean.DEMO_ADAPTERS
    job = store.create("Clean synthetic DNA reads", workflow_id=fastq_clean.WORKFLOW_ID,
                       fastq=append_adapter(mates[0], a1.encode("ascii")),
                       fastq_r2=gzip.compress(append_adapter(mates[1], a2.encode("ascii"))),
                       fastq_clean_options={"adapter_r1": a1, "adapter_r2": a2})
    return wait_for_completed(store, store.submit(job["id"]))


def download_alignment(page, out):
    approve_in_browser(page)
    out.mkdir()
    for name in (read_alignment.BAM, read_alignment.BAI, "report.html"):
        with page.expect_download() as download:
            page.locator(f'#result-links a[href$="/{name}"]').click()
        download.value.save_as(out / name)


def verify_bam(directory, *, paired):
    bam = directory / read_alignment.BAM
    subprocess.run(["samtools", "quickcheck", "-v", str(bam)], check=True)
    with pysam.AlignmentFile(bam, "rb") as handle:
        assert handle.header.to_dict()["HD"]["SO"] == "coordinate"
        assert handle.has_index() and handle.references == ("synthetic-chr",) and handle.lengths == (720,)
        expected = [40, 145, 180, 285, 320, 425] if paired else [40, 180, 320]
        mapped = list(handle.fetch("synthetic-chr", 0, 720))
        assert [read.reference_start for read in mapped] == expected
        assert all(read.is_proper_pair == paired for read in mapped)
    with pysam.AlignmentFile(bam, "rb") as handle:
        reads = list(handle.fetch(until_eof=True))
        assert len(reads) == (6 if paired else 4)
        assert sum(read.is_unmapped for read in reads) == (0 if paired else 1)
    report = (directory / "report.html").read_text(encoding="utf-8")
    assert ("已比对" in report and "未比对" in report and "Bowtie 2" in report)
    assert ("正确配对的读段" in report) == paired


def check_entry_points(store, output, reference, mates, parent):
    with running_workbench(store) as (server, credentials):
        def mcp(tool, arguments):
            return asyncio.run(call_stdio(store, server.server_port, tool, arguments))

        single = mates[0] + b"@unmapped\n" + b"N" * 55 + b"\n+\n" + b"I" * 55 + b"\n"
        single_plan = mcp("prepare_read_alignment", {
            "r1_gzip_base64": base64.b64encode(gzip.compress(single)).decode("ascii"),
            "reference_fasta": reference.decode("ascii")})
        assert single_plan["plan"]["input_mode"] == "single-end" and single_plan["status"] == "pending"
        demo = mcp("prepare_read_alignment", {})
        assert demo["plan"]["input_mode"] == "demo"

        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(f"{server.origin}/#job={parent['id']}")
            page.locator("#alignment-followup").click()
            expect(page.locator("#alignment-parent")).to_have_value(parent["id"])
            page.locator("#alignment-alias").fill("synthetic")
            page.locator("#preview").click()
            download_alignment(page, output / "web-cleaning-to-paired-alignment")

            page.goto(server.origin)
            page.locator("#workflow").select_option(read_alignment.WORKFLOW_ID)
            page.locator('input[name="mode"][value="custom"]').check()
            page.locator("#alignment-r1").set_input_files({"name": "cleaned.fq", "mimeType": "text/plain", "buffer": single})
            page.locator("#alignment-reference").set_input_files({
                "name": "synthetic.fa.gz", "mimeType": "application/gzip", "buffer": gzip.compress(reference)})
            page.locator("#preview").click()
            download_alignment(page, output / "web-upload-single-alignment")

            page.goto(single_plan["review_url"])
            download_alignment(page, output / "mcp-upload-single-alignment")
            browser.close()

        completed = mcp("get_job", {"job_id": single_plan["id"]})
        assert completed["status"] == "completed"
        assert {artifact["name"] for artifact in completed["artifacts"]} == set(read_alignment.OUTPUTS)
        summary = completed["summary"]
        assert summary["layout"] == "single-end"
        assert (summary["reads"], summary["mapped"], summary["unmapped"], summary["mapped_fraction"]) == (4, 3, 1, .75)
        record = json.loads(store.artifact(single_plan["id"], "run.json").read_text(encoding="utf-8"))
        assert record["reference"]["bases"] == 720

    paired_plan = store.create("Align completed cleaning results", workflow_id=read_alignment.WORKFLOW_ID,
                               alignment_parent=parent["id"], alignment_reference=reference)
    completed = wait_for_completed(store, store.submit(paired_plan["id"]))
    record = json.loads(store.artifact(completed["id"], "run.json").read_text(encoding="utf-8"))
    assert record["source_job_id"] == parent["id"] and record["summary"]["properly_paired"] == 6

    mismatched = store.create("Check invalid mate identifiers", workflow_id=read_alignment.WORKFLOW_ID,
                              fastq=mates[0], fastq_r2=mates[1].replace(b"@read-2/2", b"@other/2"),
                              alignment_reference=reference)
    store.submit(mismatched["id"])
    assert store.worker_exited[mismatched["id"]].wait(45)
    state = store.get(mismatched["id"])
    assert state["status"] == "failed" and "不匹配" in state["message"] and not state["artifacts"], state


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    reference, mates = read_alignment._synthetic()
    with TemporaryDirectory() as temporary:
        root = Path(temporary)
        path = root / "synthetic.fa"
        path.write_bytes(reference)
        subprocess.run(["bowtie2-build", "--quiet", str(path), str(root / "synthetic")], check=True)
        with patch.dict(os.environ, {"BIOAGENT_BOWTIE2_REFERENCE_DIR": str(root)}):
            store = SmokeJobStore(root / "jobs")
            parent = cleaning_parent(store, mates)
            check_entry_points(store, output, reference, mates, parent)
    verify_bam(output / "web-cleaning-to-paired-alignment", paired=True)
    verify_bam(output / "web-upload-single-alignment", paired=False)
    verify_bam(output / "mcp-upload-single-alignment", paired=False)
    (output / "validation.json").write_text(json.dumps({
        "web_upload_and_cleaning_handoff": "passed", "mcp_stdio": "passed", "mismatched_mates": "passed",
        "prebuilt_reference": "passed", "coordinate_and_index_check": "samtools and pysam",
        "data": "synthetic DNA reads and reference"}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run short-read alignment validation on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "read-alignment-benchmark")
