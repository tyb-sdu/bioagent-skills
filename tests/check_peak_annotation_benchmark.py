"""Check the 10x PBMC ATAC peak report against direct reference interval comparisons."""

from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from io import BytesIO, TextIOWrapper
import json
import os
from pathlib import Path
import shutil
import tempfile
from zipfile import ZipFile

import numpy as np

from bioagent_skills.peak_annotation import ANNOTATIONS, ARCHIVE, REFERENCE_URL, WORKFLOW_ID
from bioagent_skills.public_source import download

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


DATASET = "https://stuartlab.org/signac/articles/pbmc_vignette.html"
SOURCE = ("https://cf.10xgenomics.com/samples/cell-atac/2.1.0/"
          "10k_pbmc_ATACv2_nextgem_Chromium_Controller/10k_pbmc_ATACv2_nextgem_Chromium_Controller_peaks.bed")


def reference_arrays(raw, chromosomes):
    rows = defaultdict(list)
    with gzip.open(BytesIO(raw), "rt", encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            chrom = fields[2]
            if chrom in chromosomes:
                rows[chrom].append((int(fields[4]), int(fields[5]), fields[3], fields[1], fields[12]))
    references = {}
    for chrom, records in rows.items():
        start, end, strand, _, _ = zip(*records)
        start, end = np.asarray(start), np.asarray(end)
        references[chrom] = (records, start, end, np.where(np.asarray(strand) == "+", start, end - 1))
    return references


def check_peak(row, start, end, reference):
    if reference is None:
        assert row["annotation"] == "unannotated" and row["nearest_transcript"] == ""
        return
    transcripts, starts, ends, tss = reference
    gaps = np.maximum(0, np.maximum(start - tss, tss - end + 1))
    closest = gaps.min()
    matches = np.flatnonzero(gaps == closest)
    i = min(matches, key=lambda j: (tss[j], transcripts[j][3], transcripts[j][4]))
    _, _, strand, accession, symbol = transcripts[i]
    overlap = np.any((starts < end) & (ends > start))
    expected = "promoter" if closest <= 2000 else "gene_body" if overlap else "intergenic"
    direction = -1 if tss[i] >= end else 1
    offset = int(closest * direction) if strand == "+" else -int(closest * direction)
    assert (row["annotation"], row["nearest_transcript"], row["nearest_gene"]) == (expected, accession, symbol), row
    assert (int(row["tss_0based"]), row["transcript_strand"], int(row["signed_distance_to_tss_bp"])) == (tss[i], strand, offset), row


def main(output):
    raw = download(SOURCE, 8 * 1024 * 1024)
    input_peaks = [line.split("\t")[:3] for line in raw.decode("utf-8").splitlines() if line and not line.startswith("#")]
    assert len(input_peaks) > 100_000
    annotation = download(REFERENCE_URL, 12 * 1024 * 1024)
    primary = {f"chr{label}" for label in (*range(1, 23), "X", "Y", "M")}
    references = reference_arrays(annotation, primary & {chrom for chrom, _, _ in input_peaks})
    with tempfile.TemporaryDirectory() as temporary:
        store = SmokeJobStore(Path(temporary))
        job = store.create("Annotate the public 10x PBMC ATAC peaks", workflow_id=WORKFLOW_ID, peaks=raw)
        wait_for_completed(store, store.submit(job["id"]), timeout=150)
        path = store.artifact(job["id"], ARCHIVE)
        with ZipFile(path) as archive:
            assert archive.testzip() is None
            metadata = json.loads(archive.read("run.json"))
            assert metadata["source_sha256"] == sha256(raw).hexdigest()
            assert metadata["reference"]["sha256"] == sha256(annotation).hexdigest()
            assert metadata["summary"]["peaks"] == len(input_peaks)
            counts, checked_peaks = Counter(), 0
            with TextIOWrapper(archive.open(ANNOTATIONS), encoding="utf-8", newline="") as stream:
                for i, (row, (chrom, start, end)) in enumerate(zip(csv.DictReader(stream, delimiter="\t"), input_peaks, strict=True)):
                    assert (row["chromosome"], row["start_0based"], row["end_exclusive"]) == (chrom, start, end)
                    counts[row["annotation"]] += 1
                    if i % 997 == 0:
                        check_peak(row, int(start), int(end), references.get(chrom))
                        checked_peaks += 1
            assert checked_peaks > 100
            assert all(counts[key] > 0 and counts[key] == metadata["summary"][key] for key in ("promoter", "gene_body", "intergenic"))
        output.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, output / path.name)

    provenance = {"source": SOURCE, "dataset": DATASET, "peak_sha256": sha256(raw).hexdigest(),
                  "reference": REFERENCE_URL, "reference_sha256": sha256(annotation).hexdigest(),
                  "peaks": len(input_peaks), "independently_checked_peaks": checked_peaks, "categories": dict(counts)}
    (output / "source.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(provenance, sort_keys=True))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this peak benchmark on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "peak-annotation-benchmark")
