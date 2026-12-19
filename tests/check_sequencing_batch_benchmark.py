"""Exercise host manifests, sample isolation and failure-only retries on Actions."""

import asyncio
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from unittest.mock import patch

from playwright.sync_api import expect, sync_playwright

from bioagent_skills import atac_peaks, chip_peaks, read_alignment, rna_count_matrix, rna_counts, sequencing_batch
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


def verify_trimmed_atac(store, host, reads):
    r1, r2 = reads
    adapter = "AGATCGGAAGAG"
    for i, read in enumerate((r1, r2), 1):
        lines = read.decode("ascii").splitlines()
        for j in range(0, len(lines), 4):
            lines[j + 1] += adapter
            lines[j + 3] += "I" * len(adapter)
        (host / f"atac-r{i}.fq").write_text("\n".join(lines) + "\n", encoding="ascii")

    plan = store.create(sequencing_batch.TITLE, workflow_id=sequencing_batch.WORKFLOW_ID,
                        batch_manifest=b"sample_id\tr1\tr2\nATAC1\tatac-r1.fq\tatac-r2.fq\n",
                        batch_options={"pipeline": "atac-seq", "reference_alias": "grch38-fixture",
                                       "adapter_r1": adapter, "adapter_r2": adapter})

    def fixture_alignment(directory, mode, progress, *, plan, source, staged, timeout):
        # A synthetic BAM with GRCh38 chromosome lengths keeps CI independent of genome downloads.
        assert mode == "paired-end" and staged[1] == 14 and timeout == sequencing_batch.STAGE_TIMEOUT
        assert all(adapter.encode("ascii") not in path.read_bytes() for path in staged[0])
        chip_peaks.write_demo_bam(directory / read_alignment.BAM, treatment=True, human_header=True)
        for name in (read_alignment.BAI, "report.html", "plot.png"):
            (directory / name).write_bytes(b"fixture")
        (directory / "run.json").write_text(json.dumps({"workflow": read_alignment.WORKFLOW_ID,
            "input_mode": mode, "layout": mode, "reference": {"source": "host-index", "alias": "grch38-fixture"},
            "read_sha256": staged[2]}), encoding="utf-8")
        return list(read_alignment.OUTPUTS)

    # Queue manually so the in-process test can inject only the alignment stage.
    # Validation of real Bowtie 2 and real MACS3 also runs in the separate workflow checks.
    with store._connect() as db:
        db.execute("UPDATE jobs SET status = 'queued' WHERE id = ?", (plan["id"],))
    with patch.object(read_alignment, "_index_prefix", return_value=host / "fixture"), \
            patch.object(read_alignment, "run_analysis", side_effect=fixture_alignment):
        store._run_worker(plan["id"])
    results = tasks(store, plan["id"])["ATAC1"]["result_ids"]
    assert len(results) == 2
    assert store.get(results[1])["plan"]["source_job_id"] == results[0]
    assert store.artifact(results[1], atac_peaks.PEAKS).stat().st_size > 0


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
            verify_trimmed_atac(store, host, reads)
            verify_host_path_rules(root, host)
    (output / "validation.json").write_text(json.dumps({
        "browser_and_mcp": "passed", "real_rna_counts": "passed", "failed_only_retry": "passed",
        "atac": "real Cutadapt and MACS3 with synthetic GRCh38-shaped alignment fixture",
        "host_paths": "traversal and symlink rejected"}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run sequencing batch validation on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "sequencing-batch-benchmark")
