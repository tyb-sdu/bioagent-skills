"""Verify FASTQ QC with Biopython and both workbench entry points on Actions."""

import asyncio
import base64
from collections import Counter
import csv
import gzip
from hashlib import sha256
from io import StringIO
import json
from math import isclose
import os
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

from Bio import SeqIO
from playwright.sync_api import expect, sync_playwright

from bioagent_skills import fastq_qc
from check_trajectory_workflow import SmokeJobStore
from workbench_browser import approve_in_browser, call_stdio, running_workbench


def generated_reads():
    """Seeded IUPAC strings, mixed lengths, wrapped data and Phred boundaries."""
    random = Random(42)
    records = []
    for index in range(2_000):
        length = 625 if index == 0 else random.randrange(72, 152)
        seq = "".join(random.choices("ACGTNacgtR", k=length))
        quality = "".join(chr(33 + q) for q in random.choices((0, 19, 20, 29, 30, 31, 40, 60, 93), k=length))
        label = f"ci-read-{index} synthetic"
        lines = [f"@{label}", seq, "+", quality]
        if index == 0:
            lines[1:] = [seq[:91], seq[91:], f"+{label}", quality[:80], quality[80:]]
        records.extend(lines)
    return ("\r\n".join(records)).encode("ascii")


def check_entry_points(store, raw, compressed, output):
    tool = "prepare_fastq_qc"
    with running_workbench(store) as (server, credentials):
        plan = asyncio.run(call_stdio(store, server.server_port, tool,
            {"fastq_gzip_base64": base64.b64encode(gzip.compress(fastq_qc.DEMO)).decode("ascii")}))
        assert plan["status"] == "pending" and plan["plan"]["input_mode"] == "fastq"
        plain = asyncio.run(call_stdio(store, server.server_port, tool, {"fastq_text": fastq_qc.DEMO.decode("ascii")}))
        assert plain["plan"]["input_mode"] == "fastq" and plain["status"] == "pending"
        assert plan["review_url"].startswith(server.origin + "/#job=")
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            for name, data in (("gzip", compressed), ("plain", raw)):
                page.goto(server.origin)
                page.locator("#workflow").select_option(fastq_qc.WORKFLOW_ID)
                page.locator('input[name="mode"][value="custom"]').check()
                page.locator("#fastq-upload").set_input_files({
                    "name": "synthetic.fastq.gz" if name == "gzip" else "synthetic.fastq",
                    "mimeType": "application/gzip" if name == "gzip" else "text/plain", "buffer": data})
                page.locator("#preview").click()
                approve_in_browser(page)
                expect(page.get_by_role("link", name="逐位置质量表")).to_be_visible()
                with page.expect_download() as downloaded:
                    page.get_by_role("link", name="FASTQ 质控结果包").click()
                downloaded.value.save_as(output / f"{name}-fastq-qc.zip")
            page.goto(plan["review_url"])
            approve_in_browser(page)
            browser.close()
        completed = asyncio.run(call_stdio(store, server.server_port, "get_job", {"job_id": plan["id"]}))
        assert completed["status"] == "completed"
        assert {item["name"] for item in completed["artifacts"]} == set(fastq_qc.OUTPUTS)
        summary = completed["summary"]
        assert (summary["reads"], summary["bases"], summary["min_length"], summary["max_length"]) == (3, 22, 6, 8)
        assert (summary["q20_bases"], summary["q30_bases"]) == (19, 12)
        assert isclose(summary["gc_fraction"], 10 / 19)


def reference(raw):
    reads = list(SeqIO.parse(StringIO(raw.decode("ascii")), "fastq"))
    sequence = "".join(str(read.seq).upper() for read in reads)
    parsed_qualities = [read.letter_annotations["phred_quality"] for read in reads]
    scores = [q for quality in parsed_qualities for q in quality]
    counts, lengths = Counter(sequence), Counter(map(len, reads))
    bases = len(sequence)
    called, gc = sum(counts[base] for base in "ACGT"), counts["G"] + counts["C"]
    q20 = sum(q >= 20 for q in scores)
    q30 = sum(q >= 30 for q in scores)
    summary = {"reads": len(reads), "bases": bases, "min_length": min(lengths), "max_length": max(lengths),
               "mean_length": bases / len(reads), "called_acgt_bases": called, "gc_bases": gc,
               "gc_fraction": gc / called, "n_bases": counts["N"], "n_fraction": counts["N"] / bases,
               "mean_phred": sum(scores) / bases, "q20_bases": q20, "q30_bases": q30,
               "q20_fraction": q20 / bases, "q30_fraction": q30 / bases, "profile_positions": 300}
    cycles = [[quality[index] for quality in parsed_qualities if len(quality) > index] for index in range(300)]
    return summary, lengths, cycles


def verify_archive(path, uploaded, compression, expected):
    summary, lengths, cycles = expected
    with ZipFile(path) as archive:
        assert archive.testzip() is None
        assert set(archive.namelist()) == (set(fastq_qc.OUTPUTS) - {fastq_qc.ARCHIVE}) | {"figure.svg"}
        record = json.loads(archive.read("run.json"))
        assert record["source_sha256"] == sha256(uploaded).hexdigest()
        assert record["input_compression"] == compression and record["quality_encoding"] == "Phred+33"
        assert record["summary"] == summary
        rows = list(csv.DictReader(archive.read(fastq_qc.LENGTHS).decode().splitlines()))
        assert [(int(row["length_bp"]), int(row["reads"])) for row in rows] == sorted(lengths.items())
        exported = list(csv.DictReader(archive.read(fastq_qc.CYCLES).decode().splitlines()))
        for position, (row, quality) in enumerate(zip(exported, cycles, strict=True), 1):
            assert (int(row["position"]), int(row["reads_with_base"])) == (position, len(quality))
            assert isclose(float(row["mean_phred"]), sum(quality) / len(quality))
            assert isclose(float(row["q30_fraction"]), sum(q >= 30 for q in quality) / len(quality))
        assert archive.read("plot.png").startswith(b"\x89PNG\r\n\x1a\n")
        assert all(text in archive.read("report.html").decode() for text in ("GC 比例", "Q20", "Q30"))
        assert b"ci-read-" not in archive.read("report.html")


def check_invalid_inputs(store):
    original = b"@bad\nACGT\n+\nIII"
    for bad, message in (
        (original, "长度不一致"),
        (b"@bad\nACGT\n+\nII I", "质量字符"),
        (b"@bad\nACGT\n+other\nIIII", "标识"),
        (b"@bad\nAZ\n+\nII", "核苷酸"),
        (gzip.compress(fastq_qc.DEMO)[:-2], "gzip"),
    ):
        # Force all records to be consumed, including the gzip trailer.
        try:
            list(fastq_qc.read_records(bad))
        except fastq_qc.FastqError as error:
            assert message in str(error), error
        else:
            raise AssertionError(f"FASTQ validation missed {message}")

    with patch.object(fastq_qc, "MAX_EXPANDED_BYTES", 16):
        try:
            list(fastq_qc.read_records(gzip.compress(fastq_qc.DEMO)))
        except fastq_qc.FastqError as error:
            assert "超过大小限制" in str(error)
        else:
            raise AssertionError("Expanded gzip size cap was not applied")

    bad_job = store.create("Inspect invalid trailing record", workflow_id=fastq_qc.WORKFLOW_ID,
                           fastq=fastq_qc.DEMO + original)
    store.submit(bad_job["id"])
    assert store.worker_exited[bad_job["id"]].wait(45)
    failed = store.get(bad_job["id"])
    assert failed["status"] == "failed" and "长度不一致" in failed["message"] and not failed["artifacts"]


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    raw = generated_reads()
    compressed = gzip.compress(raw, mtime=0)
    expected = reference(raw)
    with TemporaryDirectory() as temporary:
        store = SmokeJobStore(Path(temporary))
        check_entry_points(store, raw, compressed, output)
        check_invalid_inputs(store)
    for name, data in (("gzip", compressed), ("plain", raw)):
        verify_archive(output / f"{name}-fastq-qc.zip", data, name, expected)
    result = {"browser": "passed", "mcp_stdio": "passed", "malformed_inputs": "passed",
              "reference": "Biopython SeqIO", "data": "seeded synthetic FASTQ", "summary": expected[0]}
    (output / "validation.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run FASTQ QC validation on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "fastq-benchmark")
