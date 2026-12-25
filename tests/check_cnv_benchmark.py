"""Check CNV segment summaries and end-to-end workbench and MCP on Actions."""

import asyncio
import csv
import gzip
from hashlib import sha256
import json
from math import isclose
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from playwright.sync_api import expect, sync_playwright

from bioagent_skills import cnv
from bioagent_skills.jobs import JobError
from cbio_reference import read_tables
from check_trajectory_workflow import SmokeJobStore
from workbench_browser import approve_in_browser, call_stdio, running_workbench


SOURCE = ("https://media.githubusercontent.com/media/cBioPortal/datahub/"
          "d5f07cdbc33a25089222f91c6ec07a972da783a4/public/acc_tcga_pan_can_atlas_2018/data_cna_hg19.seg")
DIGEST = "543b0fa30f423a770df8f861fdce086f35c6fc0697e854c4fb2ea1aa75e58ec2"
STUDY = "https://www.cbioportal.org/study/summary?id=acc_tcga_pan_can_atlas_2018"
MCP_CSV = """chromosome,start,end,gdc aliquot,log2_ratio
chr1,8,10,Example-A,0.25
chr1,1,1,Example-A,0.24
chr1,2,8,Example-A,-0.25
1,9,12,Example-B,-0.1
chrX,2,2,Example-B,0.9
"""
REFERENCE = r"""
setwd(commandArgs(trailingOnly = TRUE)[1])
options(scipen = 999)
x <- read.delim("source.seg", colClasses = c(ID = "character", chrom = "character"), check.names = FALSE)
stopifnot(nrow(x) > 1000L, length(unique(x$ID)) > 50L, all(is.finite(x$seg.mean)))
chromosome <- sub("^chr", "", x$chrom, ignore.case = TRUE)
chromosome[chromosome == "23"] <- "X"
chromosome[chromosome == "24"] <- "Y"
chromosome[chromosome %in% c("M", "26")] <- "MT"
ord <- order(x$ID, chromosome, x$loc.start, x$loc.end, seq_len(nrow(x)))
left <- ord[-length(ord)]
right <- ord[-1L]
same <- x$ID[left] == x$ID[right] & chromosome[left] == chromosome[right]
overlaps <- same & x$loc.end[left] >= x$loc.start[right]
boundaries <- overlaps & x$loc.end[left] == x$loc.start[right] & x$loc.end[right] > x$loc.start[right]
cat("Single-base boundaries:", sum(boundaries), "other overlaps:", sum(overlaps & !boundaries), "\n")
stopifnot(all(overlaps == boundaries))
start <- x$loc.start
start[right[boundaries]] <- start[right[boundaries]] + 1L
lengths <- x$loc.end - start + 1L
gain <- x$seg.mean >= 0.30
loss <- x$seg.mean <= -0.30
write.csv(data.frame(source_line = seq_len(nrow(x)) + 1L, sample_id = x$ID, chromosome = chromosome,
                     start_1based = x$loc.start, end_inclusive = x$loc.end, segment_mean = x$seg.mean,
                     counted_start_1based = start, length_bp = lengths,
                     state = ifelse(gain, "gain", ifelse(loss, "loss", "neutral"))),
          "segments.csv", row.names = FALSE)
columns <- data.frame(segments = 1L, covered_bp = lengths, gain_bp = ifelse(gain, lengths, 0),
                      loss_bp = ifelse(loss, lengths, 0), neutral_bp = ifelse(!(loss | gain), lengths, 0))
by_sample <- aggregate(columns, list(sample_id = x$ID), sum)
by_chr <- aggregate(columns, list(chromosome = chromosome), sum)
n <- tapply(x$ID, chromosome, function(ids) length(unique(ids)))
by_chr$samples_with_coverage <- n[by_chr$chromosome]
write.csv(by_sample, "samples.csv", row.names = FALSE)
write.csv(by_chr, "chromosomes.csv", row.names = FALSE)
writeLines(R.version.string, "r-version.txt")
"""


def check_entry_points(store, upload, output):
    with running_workbench(store) as (server, credentials):
        planned = asyncio.run(call_stdio(store, server.server_port, "prepare_cnv_overview",
                                         {"segment_table": MCP_CSV, "threshold": .25}))
        assert planned["status"] == "pending" and planned["plan"]["threshold"] == .25
        assert planned["plan"]["input_mode"] == "cnv-segments"
        assert planned["review_url"].startswith(server.origin + "/#job=")
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(server.origin)
            page.locator("#workflow").select_option(cnv.WORKFLOW_ID)
            page.locator('input[name="mode"][value="custom"]').check()
            page.locator("#cnv-upload").set_input_files(
                {"name": "public-copy-number.seg.gz", "mimeType": "application/gzip", "buffer": upload})
            page.locator("#cnv-threshold").fill("0.30")
            page.locator("#preview").click()
            for name in ("public-validation.zip", "demo.zip"):
                if name == "demo.zip":
                    page.goto(planned["review_url"])
                approve_in_browser(page)
                expect(page.get_by_role("link", name="逐分段分类表")).to_be_visible()
                with page.expect_download() as downloaded:
                    page.get_by_role("link", name="拷贝数分段结果包").click()
                location = output if name == "demo.zip" else output.parent
                downloaded.value.save_as(location / name)
            browser.close()
        done = asyncio.run(call_stdio(store, server.server_port, "get_job", {"job_id": planned["id"]}))
        assert done["status"] == "completed" and {artifact["name"] for artifact in done["artifacts"]} == set(cnv.OUTPUTS)
        values = done["summary"]
        assert values["threshold"] == .25 and (values["samples"], values["segments"], values["covered_bp"]) == (2, 5, 15)
        assert (values["gain_bp"], values["loss_bp"], values["neutral_bp"]) == (3, 7, 5)
        assert values["shared_boundaries"] == 1 and isclose(values["altered_fraction"], 10 / 15)


def archive_rows(archive, name, delimiter=","):
    return list(csv.DictReader(archive.read(name).decode("utf-8").splitlines(), delimiter=delimiter))


def from_r(path, key):
    with path.open(encoding="utf-8", newline="") as stream:
        return {row[key]: row for row in csv.DictReader(stream)}


def verify_public(path, reference, upload):
    with ZipFile(path) as archive:
        assert archive.testzip() is None
        assert set(archive.namelist()) == (set(cnv.OUTPUTS) - {cnv.ARCHIVE}) | {"figure.svg"}
        record = json.loads(archive.read("run.json"))
        assert record["source_sha256"] == sha256(upload).hexdigest()
        assert record["coordinate_system"] == "1-based inclusive" and record["threshold"] == .3
        rows = archive_rows(archive, cnv.SEGMENTS, "\t")
        assert record["summary"]["shared_boundaries"] == sum(row["counted_start_1based"] != row["start_1based"] for row in rows)
        expected = from_r(reference / "segments.csv", "source_line")
        assert len(rows) == len(expected)
        for row in rows:
            other = expected.pop(row["source_line"])
            assert all(row[field] == other[field] for field in row if field != "segment_mean"), row["source_line"]
            assert isclose(float(row["segment_mean"]), float(other["segment_mean"]), abs_tol=1e-14)
        assert not expected
        for name, reference_name, key in (
            (cnv.SAMPLES, "samples.csv", "sample_id"), (cnv.CHROMOSOME_TABLE, "chromosomes.csv", "chromosome"),
        ):
            expected = from_r(reference / reference_name, key)
            rows = archive_rows(archive, name)
            assert len(rows) == len(expected)
            for row in rows:
                other = expected.pop(row[key])
                fields = ("segments", *cnv.BP_FIELDS)
                if key == "chromosome":
                    fields += ("samples_with_coverage",)
                assert all(int(row[field]) == int(other[field]) for field in fields)
                for label in ("gain", "loss", "altered"):
                    bases = (int(other["gain_bp"]) + int(other["loss_bp"]) if label == "altered" else int(other[f"{label}_bp"]))
                    assert isclose(float(row[f"{label}_fraction"]), bases / int(other["covered_bp"]), abs_tol=1e-13)
            assert not expected
        assert "样本碱基" in archive.read("report.html").decode("utf-8")
        return record["summary"]


def verify_edge_cases(store, demo):
    with ZipFile(demo) as archive:
        rows = {row["source_line"]: row for row in archive_rows(archive, cnv.SEGMENTS, "\t")}
        assert rows["3"]["length_bp"] == "1" and rows["3"]["state"] == "neutral"
        assert rows["4"]["length_bp"] == "7" and rows["4"]["state"] == "loss"
        assert rows["2"]["counted_start_1based"] == "9" and rows["2"]["length_bp"] == "2" and rows["2"]["state"] == "gain"
    for raw, threshold, message in (
        (b"ID,chrom,loc.start,loc.end\n", None, "segment_mean"),
        (cnv.DEMO, 0, "阈值"),
        (b"\x1f\x8b invalid gzip", None, "gzip"),
    ):
        try:
            store.create(cnv.TITLE, workflow_id=cnv.WORKFLOW_ID, table=raw, cnv_threshold=threshold)
        except JobError as error:
            assert message in str(error), error
        else:
            raise AssertionError(f"Invalid input accepted: {message}")

    template = b"ID,chrom,loc.start,loc.end,seg.mean\nA,1,1,10,0.4\n"
    for raw, error in ((template + b"A,chr1,9,20,-0.4\n", "重叠"), (template + b"B,chr2,0,9,0\n", "1 基闭区间")):
        planned = store.create(cnv.TITLE, workflow_id=cnv.WORKFLOW_ID, table=raw)
        store.submit(planned["id"])
        assert store.worker_exited[planned["id"]].wait(45)
        failed = store.get(planned["id"])
        assert failed["status"] == "failed" and error in failed["message"] and not failed["artifacts"], failed


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    base, name = SOURCE.rsplit("/", 1)
    source = read_tables(base, {name: (2 * 1024 * 1024, DIGEST)})[name]
    assert sha256(source).hexdigest() == DIGEST
    with TemporaryDirectory(dir=output.parent) as folder:
        root = Path(folder)
        (root / "source.seg").write_bytes(source)
        script = root / "reference.R"
        script.write_text(REFERENCE, encoding="utf-8")
        subprocess.run(["Rscript", "--vanilla", str(script), str(root)], timeout=60, check=True)
        upload = gzip.compress(source, mtime=0)
        store = SmokeJobStore(root / "jobs")
        examples = root / "examples"
        examples.mkdir()
        check_entry_points(store, upload, examples)
        public = verify_public(root / "public-validation.zip", root, upload)
        verify_edge_cases(store, examples / "demo.zip")
        (output / "demo.zip").write_bytes((examples / "demo.zip").read_bytes())
        validation = {"study": STUDY, "source": SOURCE, "source_sha256": DIGEST,
                      "reference": (root / "r-version.txt").read_text().strip(), "threshold": .3,
                      "browser": "passed", "mcp_stdio": "passed", "edge_cases": "passed", "public_summary": public}
    (output / "validation.json").write_text(json.dumps(validation, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(validation, sort_keys=True))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run the CNV benchmark on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "cnv-benchmark")
