"""Verify the interval workflow against BEDTools and exercise its browser and MCP."""

import asyncio
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
from math import isclose
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import sleep
from urllib.error import HTTPError
from zipfile import ZipFile

from playwright.sync_api import expect, sync_playwright

from bioagent_skills import interval_overlap as overlap
from bioagent_skills.jobs import JobError
from bioagent_skills.public_source import SourceError, download
from check_trajectory_workflow import SmokeJobStore, wait_for_completed
from workbench_browser import approve_in_browser, call_stdio, running_workbench


ENCODE = ("https://raw.githubusercontent.com/Boyle-Lab/Blacklist/61a04d2c5e49341d76735d485c61f0d1177d08a8"
          "/lists/hg38-blacklist.v2.bed.gz")
NMASK = ("https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/sv-resources/resources/v1"
         "/GRCh38_Nmask.bed?generation=1591381988219953")


def fetch_reference(url):
    for attempt in range(3):
        try:
            return download(url, 100 * 1024)
        except SourceError as error:
            cause = error.__cause__
            if attempt == 2 or not isinstance(cause, HTTPError) or cause.code not in (429, 502, 503, 504):
                raise
            sleep(3 * (attempt + 1))


def check_entry_points(store, data_a, data_b, output):
    with running_workbench(store) as (server, credentials):
        planned = asyncio.run(call_stdio(store, server.server_port, "prepare_interval_overlap",
                                         {"bed_a": overlap.DEMO_A.decode(), "bed_b": overlap.DEMO_B.decode()}))
        assert planned["status"] == "pending" and planned["plan"]["input_mode"] == "bed-files"
        assert planned["review_url"].startswith(server.origin + "/#job=")
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(server.origin)
            page.locator("#workflow").select_option(overlap.WORKFLOW_ID)
            page.locator('input[name="mode"][value="custom"]').check()
            page.locator("#interval-a").set_input_files({
                "name": "encode-hg38.bed.gz", "mimeType": "application/gzip", "buffer": data_a,
            })
            page.locator("#interval-b").set_input_files({
                "name": "grch38-nmask.bed", "mimeType": "text/plain", "buffer": data_b,
            })
            page.locator("#preview").click()
            for example in ("grch38", "demo"):
                if example == "demo":
                    page.goto(planned["review_url"])
                approve_in_browser(page)
                expect(page.get_by_role("link", name="交集 BED")).to_be_visible()
                with page.expect_download() as result:
                    page.get_by_role("link", name="区间比较结果包").click()
                result.value.save_as(output / f"{example}-{overlap.ARCHIVE}")
            browser.close()
        complete = asyncio.run(call_stdio(store, server.server_port, "get_job", {"job_id": planned["id"]}))
        assert complete["status"] == "completed"
        assert {artifact["name"] for artifact in complete["artifacts"]} == set(overlap.OUTPUTS)
        assert complete["summary"]["shared_bp"] == 16 and complete["summary"]["union_bp"] == 49
        assert isclose(complete["summary"]["jaccard"], 16 / 49)


def bedtools(*args):
    return subprocess.check_output(["bedtools", *map(str, args)], text=True, timeout=60)


def reference_bed(raw):
    if raw.startswith(b"\x1f\x8b"):
        raw = gzip.decompress(raw)
    records = []
    for lineno, line in enumerate(raw.decode("utf-8-sig").splitlines(), 1):
        tokens = line.split()
        if tokens and not tokens[0].startswith("#") and tokens[0] not in {"track", "browser"}:
            chrom, start, end = tokens[:3]
            records.append((chrom, int(start), int(end), lineno))
    return records


def write_bed(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


def verify_archive(path, temporary, raw_a, raw_b):
    inputs, records, merged = {}, {}, {}
    expected_contigs = defaultdict(Counter)
    for side, raw in (("A", raw_a), ("B", raw_b)):
        inputs[side], merged[side] = temporary / f"{side}.bed", temporary / f"{side}-merged.bed"
        records[side] = reference_bed(raw)
        write_bed(inputs[side], sorted(records[side]))
        merged[side].write_text(bedtools("merge", "-i", inputs[side]), encoding="utf-8")
        for chrom, *_ in records[side]:
            expected_contigs[chrom][f"{side.lower()}_intervals"] += 1
        for chrom, start, end, _ in reference_bed(merged[side].read_bytes()):
            expected_contigs[chrom][f"{side.lower()}_covered_bp"] += end - start
    covered = {}
    for side, other in (("A", "B"), ("B", "A")):
        covered[side] = Counter()
        # Intersect each original interval with the other file's merged ranges.
        for line in bedtools("intersect", "-a", inputs[side], "-b", merged[other], "-wo").splitlines():
            tokens = line.split("\t")
            covered[side][int(tokens[3])] += int(tokens[-1])
        for chrom, _, _, lineno in records[side]:
            expected_contigs[chrom][f"{side.lower()}_with_overlap"] += covered[side][lineno] > 0

    expected_shared = bedtools("intersect", "-a", merged["A"], "-b", merged["B"])
    expected_regions = sorted(row[:3] for row in reference_bed(expected_shared.encode()))
    for chrom, start, end in expected_regions:
        expected_contigs[chrom]["shared_bp"] += end - start
    check = bedtools("jaccard", "-a", merged["A"], "-b", merged["B"]).splitlines()
    jaccard = next(csv.DictReader(check, delimiter="\t"))

    with ZipFile(path) as archive:
        assert archive.testzip() is None
        assert set(archive.namelist()) == set(overlap.OUTPUTS) - {overlap.ARCHIVE} | {"figure.svg"}
        record = json.loads(archive.read("run.json"))
        assert record["source_sha256"] == {"a": sha256(raw_a).hexdigest(), "b": sha256(raw_b).hexdigest()}
        regions = [row[:3] for row in reference_bed(archive.read(overlap.SHARED_BED))]
        assert regions == expected_regions, {"observed": len(regions), "expected": len(expected_regions),
                                             "unexpected_examples": sorted(set(regions) - set(expected_regions))[:5],
                                             "missing_examples": sorted(set(expected_regions) - set(regions))[:5]}
        rows = csv.DictReader(archive.read(overlap.COVERAGE_TSV).decode().splitlines(), delimiter="\t")
        all_records = [(side, *entry) for side, items in records.items() for entry in items]
        for row, (side, chrom, start, end, lineno) in zip(rows, all_records, strict=True):
            assert (row["set"], row["source_line"], row["chromosome"]) == (side, str(lineno), chrom)
            assert (int(row["start_0based"]), int(row["end_exclusive"])) == (start, end)
            expected = covered[side][lineno]
            assert int(row["overlap_bp"]) == expected
            assert isclose(float(row["overlap_fraction"]), expected / (end - start), abs_tol=1e-13)
        rows = {row["chromosome"]: row for row in csv.DictReader(archive.read(overlap.CONTIG_CSV).decode().splitlines())}
        assert rows.keys() == expected_contigs.keys()
        for chrom, counts in expected_contigs.items():
            counts["union_bp"] = counts["a_covered_bp"] + counts["b_covered_bp"] - counts["shared_bp"]
            assert all(int(rows[chrom][field]) == counts[field] for field in overlap.COUNT_FIELDS)
            assert isclose(float(rows[chrom]["jaccard"]), counts["shared_bp"] / counts["union_bp"])
        summary = record["summary"]
        assert all(summary[field] == sum(row[field] for row in expected_contigs.values()) for field in overlap.COUNT_FIELDS)
        assert summary["contigs"] == len(rows) and len(all_records) == summary["a_intervals"] + summary["b_intervals"]
        assert (summary["shared_bp"], summary["union_bp"]) == (int(jaccard["intersection"]), int(jaccard["union"]))
        assert isclose(summary["jaccard"], float(jaccard["jaccard"]), rel_tol=5e-6)
        assert "逐区间覆盖表" in archive.read("report.html").decode()
        assert archive.read("plot.png").startswith(b"\x89PNG\r\n\x1a\n")
        return summary


def check_edge_cases(store):
    for raw_a, raw_b, message in (
        (overlap.DEMO_A, None, "同时提供"),
        (b"chr1\t20\t20\n", overlap.DEMO_B, "终点须大于"),
        (b"chr1\t-1\t20\n", overlap.DEMO_B, "非负起点"),
        (b"\x1f\x8b invalid gzip", overlap.DEMO_B, "gzip"),
    ):
        try:
            store.create(overlap.TITLE, workflow_id=overlap.WORKFLOW_ID, bed_a=raw_a, bed_b=raw_b)
        except JobError as error:
            assert message in str(error), error
        else:
            raise AssertionError(f"Expected input rejection for {message}")
    job = store.create(overlap.TITLE, workflow_id=overlap.WORKFLOW_ID,
                       bed_a=b"chr1\t0\t10\nchr2\t10\t20\n", bed_b=b"1\t0\t10\nchr2\t20\t30\n")
    job = wait_for_completed(store, store.submit(job["id"]))
    assert store.artifact(job["id"], overlap.SHARED_BED).read_bytes() == b""
    record = json.loads(store.artifact(job["id"], "run.json").read_text(encoding="utf-8"))
    summary = record["summary"]
    assert summary["jaccard"] == summary["shared_bp"] == summary["a_with_overlap"] == summary["b_with_overlap"] == 0
    assert summary["union_bp"] == 40 and summary["contigs"] == 3


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    public_a, public_b = fetch_reference(ENCODE), fetch_reference(NMASK)
    with TemporaryDirectory() as folder:
        temporary = Path(folder)
        store = SmokeJobStore(temporary / "jobs")
        check_edge_cases(store)
        check_entry_points(store, public_a, public_b, output)
        public = verify_archive(output / f"grch38-{overlap.ARCHIVE}", temporary, public_a, public_b)
        demo = verify_archive(output / f"demo-{overlap.ARCHIVE}", temporary, overlap.DEMO_A, overlap.DEMO_B)
        assert public["a_intervals"] > 100 and public["b_intervals"] > 100 and public["shared_bp"] > 0
        assert demo["shared_bp"] == 16 and demo["union_bp"] == 49
        provenance = {"sources": {ENCODE: sha256(public_a).hexdigest(), NMASK: sha256(public_b).hexdigest()},
                      "reference": bedtools("--version").strip(), "browser": "passed", "mcp_stdio": "passed",
                      "public": public, "demo": demo}
    (output / "validation.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(provenance, sort_keys=True))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run the interval benchmark on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "interval-benchmark")
