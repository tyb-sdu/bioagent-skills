"""Validate small variants through browser and MCP on GitHub Actions."""

import asyncio
import gzip
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from playwright.sync_api import expect, sync_playwright
import pysam

from bioagent_skills import read_alignment, small_variants, vcf_overview
from check_trajectory_workflow import SmokeJobStore, wait_for_completed
from workbench_browser import approve_in_browser, call_stdio, running_workbench


def prepare_alignment(store, reference, fastq):
    plan = store.create("Align synthetic autosomal reads", workflow_id=read_alignment.WORKFLOW_ID,
                        fastq=fastq, alignment_reference=gzip.compress(reference, mtime=0))
    return wait_for_completed(store, store.submit(plan["id"]))


def download_result(page, folder):
    approve_in_browser(page)
    folder.mkdir()
    for name in (small_variants.VCF, small_variants.INDEX, "report.html"):
        with page.expect_download() as download:
            page.locator(f'#result-links a[href$="/{name}"]').click()
        download.value.save_as(folder / name)


def verify_vcf(vcf, reference):
    with pysam.VariantFile(str(vcf)) as handle:
        assert list(handle.header.samples) == ["sample"]
        calls = list(handle.fetch("chr1", 0, 720))
        assert all(record.samples["sample"]["GT"] == (1, 1) for record in calls)
        assert len(calls) == 2
        snp, deletion = calls
        alt = next(base for base in "ACGT" if base != reference[90])
        assert (snp.pos, snp.ref, snp.alts) == (91, reference[90], (alt,))
        assert len(deletion.ref) - len(deletion.alts[0]) == 2
        mutated = reference[:deletion.start] + deletion.alts[0] + reference[deletion.stop:]
        assert mutated == reference[:338] + reference[340:]
    query = subprocess.check_output(["bcftools", "index", "-n", str(vcf)], text=True).strip()
    assert query == "2"
    assert "vcf" == vcf_overview.prepare_plan("Read small variants", upload=vcf.read_bytes())["input_mode"]


def check_entry_points(store, parent, output):
    with running_workbench(store) as (server, credentials):
        def mcp(tool, args):
            return asyncio.run(call_stdio(store, server.server_port, tool, args))

        mcp_job = mcp("prepare_germline_variants", {"source_job_id": parent["id"]})
        assert mcp_job["status"] == "pending" and mcp_job["plan"]["source_job_id"] == parent["id"]
        demo = mcp("prepare_germline_variants", {})
        assert demo["plan"]["input_mode"] == "demo"
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(f"{server.origin}/#job={parent['id']}")
            page.locator("#germline-followup").click()
            expect(page.locator("#germline-parent")).to_have_value(parent["id"])
            page.locator("#preview").click()
            download_result(page, output / "web")
            page.goto(mcp_job["review_url"])
            download_result(page, output / "mcp")
            page.goto(demo["review_url"])
            download_result(page, output / "demo")
            browser.close()

        completed = mcp("get_job", {"job_id": mcp_job["id"]})
        assert completed["status"] == "completed"
        assert {item["name"] for item in completed["artifacts"]} == set(small_variants.OUTPUTS)
        assert {key: completed["summary"][key] for key in ("autosomes", "records", "snps", "indels")} == {
            "autosomes": 1, "records": 2, "snps": 1, "indels": 1}
        source = json.loads(store.artifact(mcp_job["id"], "run.json").read_text(encoding="utf-8"))
        assert source["reference"]["source"] == "uploaded" and source["source_job_id"] == parent["id"]


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as temporary:
        root = Path(temporary)
        fixture_bam, fixture_reference = small_variants._demo(root)
        reference = fixture_reference.read_bytes()
        with pysam.AlignmentFile(fixture_bam, "rb") as handle:
            fastq = "".join(f"@{read.query_name}\n{read.get_forward_sequence()}\n+\n{'I' * read.query_length}\n"
                            for read in handle.fetch(until_eof=True)).encode("ascii")
        store = SmokeJobStore(root / "jobs")
        parent = prepare_alignment(store, reference, fastq)
        check_entry_points(store, parent, output)
        for folder in ("web", "mcp", "demo"):
            verify_vcf(output / folder / small_variants.VCF, reference.decode("ascii").splitlines()[1])
        good_reference = store.root / parent["id"] / read_alignment.REFERENCE
        good_reference.write_bytes(reference.replace(b"A", b"C", 1))
        bad = store.create("Check altered reference", workflow_id=small_variants.WORKFLOW_ID,
                           variant_parent=parent["id"])
        store.submit(bad["id"])
        assert store.worker_exited[bad["id"]].wait(45)
        state = store.get(bad["id"])
        assert state["status"] == "failed" and "运行记录不一致" in state["message"] and not state["artifacts"], state
    (output / "validation.json").write_text(json.dumps({
        "web_alignment_handoff": "passed", "mcp_stdio": "passed", "truth_set": "one SNP and one 2 bp deletion",
        "reference_identity": "passed", "vcf_index": "passed", "data": "synthetic autosomal reads"}, indent=2) + "\n",
        encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run germline variant validation on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "small-variants-benchmark")
