"""Verify splice-aware RNA-seq gene counting on GitHub Actions."""

import asyncio
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from unittest.mock import patch

from playwright.sync_api import expect, sync_playwright

from bioagent_skills import fastq_clean, rna_counts
from check_trajectory_workflow import SmokeJobStore, wait_for_completed
from workbench_browser import approve_in_browser, call_stdio, running_workbench


def with_adapter(fastq, adapter):
    records = fastq.decode("ascii").splitlines()
    for index in range(0, len(records), 4):
        records[index + 1] += adapter
        records[index + 3] += "I" * len(adapter)
    return ("\n".join(records) + "\n").encode("ascii")


def clean_reads(store, mates, paired):
    a1, a2 = fastq_clean.DEMO_ADAPTERS
    options = {"adapter_r1": a1}
    if paired:
        options["adapter_r2"] = a2
    plan = store.create("Clean synthetic RNA reads", workflow_id=fastq_clean.WORKFLOW_ID,
                        fastq=with_adapter(mates[0], a1), fastq_r2=with_adapter(mates[1], a2) if paired else None,
                        fastq_clean_options=options)
    return wait_for_completed(store, store.submit(plan["id"]))


def save_output(page, root):
    approve_in_browser(page)
    root.mkdir()
    for name in (rna_counts.COUNTS, rna_counts.ASSIGNMENT, "report.html"):
        with page.expect_download() as download:
            page.locator(f'#result-links a[href$="/{name}"]').click()
        download.value.save_as(root / name)


def verify_counts(path, sample):
    with (path / rna_counts.COUNTS).open(encoding="utf-8", newline="") as stream:
        table = csv.DictReader(stream, delimiter="\t")
        assert table.fieldnames == ["feature_id", sample]
        assert {row["feature_id"]: int(row[sample]) for row in table} == {"GeneA": 4, "GeneB": 3, "GeneZero": 0}
    report = (path / "report.html").read_text(encoding="utf-8")
    assert "含剪接缺口的主比对读段 4" in report and "分配至基因 7" in report


def check_clients(store, single, paired, reference, annotation, output):
    with running_workbench(store) as (server, credentials):
        def mcp(tool, args):
            env = {"BIOAGENT_HISAT2_REFERENCE_DIR": os.environ["BIOAGENT_HISAT2_REFERENCE_DIR"]}
            return asyncio.run(call_stdio(store, server.server_port, tool, args, extra_env=env))

        job = mcp("prepare_rna_gene_counts", {
            "source_job_id": single["id"], "reference_alias": "rna-demo", "sample_id": "Single_A", "strand": "forward"})
        assert job["status"] == "pending" and job["plan"]["input_mode"] == "single-end"
        demo = mcp("prepare_rna_gene_counts", {})
        assert demo["status"] == "pending" and demo["plan"]["input_mode"] == "demo"
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(f"{server.origin}/#job={paired['id']}")
            page.locator("#rna-counts-followup").click()
            expect(page.locator("#rna-counts-parent")).to_have_value(paired["id"])
            page.locator("#rna-counts-sample").fill("Paired_B")
            page.locator("#rna-counts-fasta").set_input_files({
                "name": "reference.fa", "mimeType": "text/plain", "buffer": reference})
            page.locator("#rna-counts-gtf").set_input_files({
                "name": "annotation.gtf.gz", "mimeType": "application/gzip", "buffer": gzip.compress(annotation)})
            page.locator("#preview").click()
            save_output(page, output / "web-paired")
            page.goto(job["review_url"])
            save_output(page, output / "mcp-single")
            page.goto(demo["review_url"])
            save_output(page, output / "demo-paired")
            browser.close()

        completed = mcp("get_job", {"job_id": job["id"]})
        assert completed["status"] == "completed"
        assert {entry["name"] for entry in completed["artifacts"]} == set(rna_counts.OUTPUTS)
        summary = completed["summary"]
        assert summary["layout"] == "single-end"
        assert (summary["input_units"], summary["assigned"], summary["genes"], summary["spliced_reads"]) == (7, 7, 3, 4)


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    reference, annotation, mates = rna_counts._demo()
    with TemporaryDirectory() as temporary:
        root = Path(temporary)
        store = SmokeJobStore(root / "jobs")
        rna_ref = root / "reference.fa"
        rna_ref.write_bytes(reference)
        (root / "rna-demo.gtf").write_bytes(annotation)
        subprocess.run(["hisat2-build", "-q", str(rna_ref), str(root / "rna-demo")], check=True)
        with patch.dict(os.environ, {"BIOAGENT_HISAT2_REFERENCE_DIR": str(root)}):
            paired = clean_reads(store, mates, paired=True)
            single = clean_reads(store, mates, paired=False)
            check_clients(store, single, paired, reference, annotation, output)
            invalid = store.create("Check mismatched GTF", workflow_id=rna_counts.WORKFLOW_ID, rna_parent=single["id"],
                                   rna_reference=reference, rna_annotation=annotation.replace(b"demo-rna", b"other"))
            store.submit(invalid["id"])
            assert store.worker_exited[invalid["id"]].wait(45)
            state = store.get(invalid["id"])
            assert state["status"] == "failed" and "不一致" in state["message"] and not state["artifacts"], state

    for folder, sample in (("web-paired", "Paired_B"), ("mcp-single", "Single_A"), ("demo-paired", "sample")):
        verify_counts(output / folder, sample)
    (output / "validation.json").write_text(json.dumps({
        "browser_paired_end": "passed", "mcp_single_end": "passed", "splice_junction_read_count": 4,
        "expected_gene_counts": {"GeneA": 4, "GeneB": 3, "GeneZero": 0}, "mismatched_gtf": "rejected"},
        indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run RNA-seq gene count validation on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "rna-counts-benchmark")
