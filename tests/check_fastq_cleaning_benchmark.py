"""Exercise Cutadapt cleaning with synthetic FASTQ on GitHub Actions."""

import asyncio
import base64
import csv
import gzip
from io import StringIO
import json
from math import isclose
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from Bio import SeqIO
from playwright.sync_api import expect, sync_playwright

from bioagent_skills import fastq_clean
from check_trajectory_workflow import SmokeJobStore
from workbench_browser import approve_in_browser, call_stdio, running_workbench


def fastq(raw):
    return list(SeqIO.parse(StringIO(raw.decode("ascii")), "fastq"))


def scores(reads):
    return [q for read in reads for q in read.letter_annotations["phred_quality"]]


def verify_archive(path, sources, outputs):
    with ZipFile(path) as archive:
        assert archive.testzip() is None
        expected_files = {name for name, _, _ in outputs}
        assert set(archive.namelist()) == expected_files | {
            "report.html", "plot.png", "figure.svg", "run.json",
            fastq_clean.COMPARE, "fastq-cleaning-cycles.csv"}
        rows = list(csv.DictReader(archive.read(fastq_clean.COMPARE).decode().splitlines()))
        cycles = list(csv.DictReader(archive.read("fastq-cleaning-cycles.csv").decode().splitlines()))
        record = json.loads(archive.read("run.json"))
        expected_layout = "single-end" if len(outputs) == 1 else "paired-end"
        assert record["summary"]["layout"] == expected_layout
        assert record["summary"]["r1_with_adapter"] == 1
        assert record["summary"]["r2_with_adapter"] == (1 if len(outputs) == 2 else None)
        assert record["versions"]["cutadapt"] == "5.2"
        assert len(rows) == 2 * len(outputs)
        for index, ((filename, expected_ids, expected_insert), source) in enumerate(zip(outputs, sources, strict=True), 1):
            original = fastq(source)
            cleaned = fastq(gzip.decompress(archive.read(filename)))
            assert [read.id for read in cleaned] == expected_ids
            assert all(str(read.seq) == expected_insert for read in cleaned)
            assert scores(cleaned) == [40] * (len(expected_ids) * len(expected_insert))
            for row, (stage, reads) in zip(rows[2 * (index - 1):2 * index], (("before", original), ("after", cleaned))):
                quality = scores(reads)
                assert (row["mate"], row["stage"]) == (f"R{index}", stage)
                assert (int(row["reads"]), int(row["bases"])) == (len(reads), len(quality))
                assert isclose(float(row["q30_fraction"]), sum(q >= 30 for q in quality) / len(quality))
                profile = [item for item in cycles if (item["mate"], item["stage"]) == (f"R{index}", stage)]
                assert len(profile) == max(map(len, reads))
                for position, item in enumerate(profile):
                    values = [read.letter_annotations["phred_quality"][position] for read in reads if position < len(read)]
                    assert (int(item["position"]), int(item["reads_with_base"])) == (position + 1, len(values))
                    assert isclose(float(item["q30_fraction"]), sum(q >= 30 for q in values) / len(values))
        report = archive.read("report.html").decode()
        assert "清洗前" in report and "清洗后" in report
        assert "demo-1" not in report
        assert archive.read("plot.png").startswith(b"\x89PNG\r\n\x1a\n")


def save_result(page, path):
    approve_in_browser(page)
    expect(page.get_by_role("link", name="清洗前后质控表")).to_be_visible()
    with page.expect_download() as download:
        page.get_by_role("link", name="FASTQ 清洗结果包").click()
    download.value.save_as(path)


def check_entry_points(store, output, forward, reverse):
    adapter_r1, adapter_r2 = fastq_clean.DEMO_ADAPTERS
    compressed = gzip.compress(reverse, mtime=0)
    with running_workbench(store) as (server, credentials):
        def mcp(tool, arguments):
            return asyncio.run(call_stdio(store, server.server_port, tool, arguments))

        single = mcp("prepare_fastq_cleaning", {
            "r1_gzip_base64": base64.b64encode(compressed).decode("ascii"), "adapter_r1": adapter_r2})
        assert single["status"] == "pending" and single["plan"]["input_mode"] == "single-end"
        paired = mcp("prepare_fastq_cleaning", {"r1_text": forward.decode("ascii"),
                     "r2_gzip_base64": base64.b64encode(compressed).decode("ascii"),
                     "adapter_r1": adapter_r1, "adapter_r2": adapter_r2})
        assert paired["status"] == "pending" and paired["plan"]["input_mode"] == "paired-end"
        demo = mcp("prepare_fastq_cleaning", {})
        assert demo["status"] == "pending" and demo["plan"]["input_mode"] == "demo"
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(server.origin)
            page.locator("#workflow").select_option(fastq_clean.WORKFLOW_ID)
            page.locator('input[name="mode"][value="custom"]').check()
            page.locator("#fastq-clean-r1").set_input_files(
                {"name": "synthetic-r1.fastq", "mimeType": "text/plain", "buffer": forward})
            page.locator("#fastq-clean-r2").set_input_files(
                {"name": "synthetic-r2.fastq.gz", "mimeType": "application/gzip", "buffer": compressed})
            page.locator("#fastq-clean-adapter-r1").fill(adapter_r1)
            page.locator("#fastq-clean-adapter-r2").fill(adapter_r2)
            page.locator("#preview").click()
            save_result(page, output / "web-paired-end.zip")
            for job, filename in ((single, "mcp-single-end.zip"), (paired, "mcp-paired-end.zip")):
                page.goto(job["review_url"])
                save_result(page, output / filename)
            browser.close()

        for job, layout in ((single, "single-end"), (paired, "paired-end")):
            completed = mcp("get_job", {"job_id": job["id"]})
            assert completed["status"] == "completed"
            assert {entry["name"] for entry in completed["artifacts"]} == set(fastq_clean.OUTPUTS)
            summary = completed["summary"]
            assert summary["layout"] == layout
            assert (summary["input_units"], summary["output_units"]) == (4, 2)
            assert (summary["too_short"], summary["high_error"], summary["retained_fraction"]) == (1, 1, .5)


def check_filtering_edge_cases(store, forward, reverse):
    adapter_r1, adapter_r2 = fastq_clean.DEMO_ADAPTERS
    mismatched = store.create("Mismatched mates", workflow_id=fastq_clean.WORKFLOW_ID,
                              fastq=forward, fastq_r2=reverse.replace(b"@demo-2/2", b"@other/2"),
                              fastq_clean_options={"adapter_r1": adapter_r1, "adapter_r2": adapter_r2})
    store.submit(mismatched["id"])
    assert store.worker_exited[mismatched["id"]].wait(45)
    state = store.get(mismatched["id"])
    assert state["status"] == "failed" and "不匹配" in state["message"] and not state["artifacts"], state
    empty = store.create("Filter every read", workflow_id=fastq_clean.WORKFLOW_ID,
                         fastq_clean_options={"min_length": 100})
    store.submit(empty["id"])
    assert store.worker_exited[empty["id"]].wait(45)
    state = store.get(empty["id"])
    assert state["status"] == "completed", state
    with ZipFile(store.artifact(empty["id"], fastq_clean.ARCHIVE)) as archive:
        for mate in (1, 2):
            assert gzip.decompress(archive.read(f"cleaned-r{mate}.fastq.gz")) == b""
        summary = json.loads(archive.read("run.json"))["summary"]
        assert (summary["input_units"], summary["output_units"], summary["too_short"]) == (4, 0, 4)


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    forward = fastq_clean._example(0)
    header, seq, separator, quality, remaining = forward.split(b"\n", 4)
    forward = b"\n".join((header, seq[:19], seq[19:], separator, quality[:19], quality[19:], remaining))
    reverse = fastq_clean._example(1)
    with TemporaryDirectory() as temporary:
        store = SmokeJobStore(Path(temporary))
        check_entry_points(store, output, forward, reverse)
        check_filtering_edge_cases(store, forward, reverse)
    insert1, insert2 = fastq_clean.INSERTS
    expected_r2 = ["demo-1/2", "demo-2/2"]
    for filename in ("web-paired-end.zip", "mcp-paired-end.zip"):
        verify_archive(output / filename, (forward, reverse),
                       [("cleaned-r1.fastq.gz", ["demo-1/1", "demo-2/1"], insert1),
                        ("cleaned-r2.fastq.gz", expected_r2, insert2)])
    verify_archive(output / "mcp-single-end.zip", (reverse,), [("cleaned.fastq.gz", expected_r2, insert2)])
    (output / "validation.json").write_text(json.dumps({
        "browser": "passed", "mcp_stdio": "passed", "mismatched_mates": "passed", "all_reads_filtered": "passed",
        "reference": "Biopython SeqIO", "data": "synthetic FASTQ"}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run FASTQ cleaning validation on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "fastq-cleaning-benchmark")
