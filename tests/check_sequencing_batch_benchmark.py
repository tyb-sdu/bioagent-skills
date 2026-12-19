"""Exercise host manifests, sample isolation and failure-only retries on Actions."""

import asyncio
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import json
import os
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory
from unittest.mock import patch

from playwright.sync_api import expect, sync_playwright

from bioagent_skills import atac_peaks, chip_peaks, rna_count_matrix, rna_counts, sequencing_batch
from bioagent_skills.jobs import JobError
from check_trajectory_workflow import SmokeJobStore, wait_for_completed
from workbench_browser import approve_in_browser, call_stdio, running_workbench


def tasks(store, job_id):
    return {item["sample_id"]: item for item in store.get(job_id)["batch_samples"]}


def assert_results(path, name):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        assert {row["feature_id"]: int(row[name]) for row in rows} == {"GeneA": 4, "GeneB": 3, "GeneZero": 0}


def verify_browser(store, raw, host, reads, output):
    env = {key: os.environ[key] for key in ("BIOAGENT_BATCH_INPUT_DIR", "BIOAGENT_HISAT2_REFERENCE_DIR")}
    with running_workbench(store) as (server, credentials), ThreadPoolExecutor(max_workers=1) as executor:
        def mcp(tool, args):
            def connect():
                return asyncio.run(call_stdio(store, server.server_port, tool, args, extra_env=env))
            return executor.submit(connect).result(timeout=30)

        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(server.origin)
            page.locator("#workflow").select_option(sequencing_batch.WORKFLOW_ID)
            page.locator("#batch-manifest").set_input_files({"name": "samples.tsv", "mimeType": "text/plain", "buffer": raw})
            page.locator("#batch-reference").fill("rna-batch")
            page.locator("#preview").click()
            expect(page.locator("#status")).to_have_text("待确认")
            batch_id = page.url.split("#job=")[1]
            expect(page.locator("#batch-sample-list li")).to_have_count(2)
            page.locator("#approve").click()
            expect(page.locator("#batch-retry")).to_be_visible(timeout=90_000)
            assert store.get(batch_id)["status"] == "completed"
            original = mcp("get_job", {"job_id": batch_id})
            assert [sample["status"] for sample in original["samples"]] == ["completed", "failed"]
            finished = original["samples"][0]["result_ids"][0]
            assert_results(store.artifact(finished, rna_counts.COUNTS), "S1")
            with page.expect_download() as download:
                page.locator(f'#result-links a[href$="/{sequencing_batch.RESULTS}"]').click()
            download.value.save_as(output / "first-pass.tsv")

            # Repair the failed sample and make the successful sample unreadable.
            # A retry that reprocesses S1 will therefore fail.
            (host / "S1.fq.gz").unlink()
            (host / "S2.fq.gz").write_bytes(gzip.compress(reads.replace(b"@rna-", b"@other-"), mtime=0))
            retry = mcp("prepare_failed_batch_retry", {"job_id": batch_id})
            assert retry["plan"]["samples"] == ["S2"] and retry["plan"]["retry_of"] == batch_id
            page.locator("#batch-retry").click()
            expect(page.locator("#batch-original")).to_be_visible()
            assert page.url.endswith(retry["id"])
            expect(page.locator("#batch-sample-list li")).to_have_count(1)
            page.locator("#approve").click()
            expect(page.locator("#status")).to_have_text("已完成", timeout=90_000)
            expect(page.locator("#batch-sample-list a")).to_have_count(1)
            item = tasks(store, retry["id"])["S2"]
            assert item["status"] == "completed"
            assert_results(store.artifact(item["result_ids"][0], rna_counts.COUNTS), "S2")
            assert tasks(store, batch_id)["S1"]["result_ids"] == [finished]
            plan = store.create(rna_count_matrix.TITLE, workflow_id=rna_count_matrix.WORKFLOW_ID,
                                rna_count_job_ids=[finished, item["result_ids"][0]])
            assert plan["plan"]["samples"] == ["S1", "S2"]
            with page.expect_download() as download:
                page.locator(f'#result-links a[href$="/{sequencing_batch.RESULTS}"]').click()
            download.value.save_as(output / "failed-only-retry.tsv")
            browser.close()

        planned = mcp("prepare_sequencing_batch", {"manifest_tsv": "sample_id\tr1\nS2\tS2.fq.gz\n",
                                                   "pipeline": "rna-seq", "reference_alias": "rna-batch"})
        assert planned["status"] == "pending" and planned["plan"]["samples"] == ["S2"]
        assert "S2.fq.gz" not in json.dumps(planned)


def verify_host_path_rules(root, host):
    (root / "outside.fq").write_bytes(b"protected")
    (host / "linked.fq").symlink_to(root / "outside.fq")
    try:
        with sequencing_batch.open_host_fastq(host, "linked.fq"):
            raise AssertionError("Symlink was followed")
    except sequencing_batch.BatchError:
        pass
    try:
        sequencing_batch.parse_manifest(b"sample_id\tr1\nS1\t../outside.fq\n")
    except sequencing_batch.BatchError:
        pass
    else:
        raise AssertionError("Path traversal was accepted")


def verify_trimmed_atac(store, host):
    size = 80_000
    sequence = "".join(Random(42).choices("ACGT", k=size))
    reference = host.parent / "atac-fixture.fa"
    reference.write_text(f">chr1\n{sequence}\n", encoding="ascii")
    subprocess.run(["bowtie2-build", "--quiet", str(reference), str(host.parent / "atac-fixture")], check=True)
    adapter = "AGATCGGAAGAG"
    complement = str.maketrans("ACGT", "TGCA")
    starts = list(range(400, 78_000, 160)) + list(range(19_920, 20_121))
    with (host / "atac-r1.fq").open("w", encoding="ascii") as r1, (host / "atac-r2.fq").open("w", encoding="ascii") as r2:
        for index, start in enumerate(sorted(starts), 1):
            end = start + 140 + index % 21
            reads = sequence[start:start + 60], sequence[end - 60:end].translate(complement)[::-1]
            for mate, (stream, bases) in enumerate(zip((r1, r2), reads, strict=True), 1):
                stream.write(f"@atac-{index}/{mate}\n{bases}{adapter}\n+\n{'I' * (len(bases) + len(adapter))}\n")
    plan = store.create(sequencing_batch.TITLE, workflow_id=sequencing_batch.WORKFLOW_ID,
                        batch_manifest=b"sample_id\tr1\tr2\nATAC1\tatac-r1.fq\tatac-r2.fq\n",
                        batch_options={"pipeline": "atac-seq", "reference_alias": "atac-fixture",
                                       "adapter_r1": adapter, "adapter_r2": adapter})
    # Substitute only the contig dictionary so CI runs real Cutadapt, Bowtie 2 and MACS3
    # without downloading, indexing or distributing a complete human assembly.
    with patch.dict(os.environ, {"BIOAGENT_BOWTIE2_REFERENCE_DIR": str(host.parent)}), \
            patch.object(chip_peaks, "AUTOSOMES", {"chr1": size}), \
            patch.object(store, "_launch", side_effect=store._run_worker):
        store.submit(plan["id"])
    sample = tasks(store, plan["id"])["ATAC1"]
    assert sample["status"] == "completed", sample
    alignment, peaks = sample["result_ids"]
    assert store.get(peaks)["plan"]["source_job_id"] == alignment
    with store.artifact(peaks, atac_peaks.PEAKS).open(encoding="ascii") as stream:
        rows = (line.split("\t") for line in stream)
        assert any(row[0] == "chr1" and int(row[1]) <= 20_100 < int(row[2]) for row in rows)


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as temporary:
        root = Path(temporary)
        host = root / "reads"
        host.mkdir()
        reference, gtf, reads = rna_counts._demo()
        (root / "reference.fa").write_bytes(reference)
        (root / "rna-batch.gtf").write_bytes(gtf)
        subprocess.run(["hisat2-build", "-q", str(root / "reference.fa"), str(root / "rna-batch")], check=True)
        (host / "S1.fq.gz").write_bytes(gzip.compress(reads[0], mtime=0))
        raw = b"sample_id\tr1\nS1\tS1.fq.gz\nS2\tS2.fq.gz\n"
        with patch.dict(os.environ, {"BIOAGENT_BATCH_INPUT_DIR": str(host), "BIOAGENT_HISAT2_REFERENCE_DIR": str(root)}):
            store = SmokeJobStore(root / "jobs")
            verify_browser(store, raw, host, reads[0], output)
            verify_trimmed_atac(store, host)
            verify_host_path_rules(root, host)
    (output / "validation.json").write_text(json.dumps({
        "browser_and_mcp": "passed", "real_rna_counts": "passed", "failed_only_retry": "passed",
        "atac": "real Cutadapt, Bowtie 2 and MACS3 on a synthetic reference",
        "host_paths": "traversal and symlink rejected"}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run sequencing batch validation on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "sequencing-batch-benchmark")
