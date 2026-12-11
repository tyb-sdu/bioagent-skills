"""Check the beta-only pathway against a bounded public GEO matrix subset in CI."""

import csv
import gzip
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import shutil
import tempfile
from urllib.request import Request, urlopen
from zipfile import ZipFile

from bioagent_skills.methylation import PROBE, WORKFLOW_ID

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE40279"
MATRIX_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40279/matrix/GSE40279_series_matrix.txt.gz"
MAX_PREFIX = 4 * 1024 * 1024
N_SAMPLES, N_PROBES = 8, 256


def select_subset():
    # Close the connection after a bounded prefix even if the server ignores Range.
    request = Request(MATRIX_URL, headers={"Range": f"bytes=0-{MAX_PREFIX - 1}", "Accept-Encoding": "identity"})
    with urlopen(request, timeout=30) as response:
        prefix = response.read(MAX_PREFIX)
    with gzip.GzipFile(fileobj=BytesIO(prefix)) as source:
        for _ in range(512):
            if source.readline(512 * 1024).strip() == b"!series_matrix_table_begin":
                break
        else:
            raise AssertionError("The GEO matrix table marker was not found in the bounded prefix.")
        header = next(csv.reader([source.readline(512 * 1024).decode("utf-8")], delimiter="\t"))
        assert header[0] == "ID_REF" and len(header) == 657, header[:10]
        samples = header[1:N_SAMPLES + 1]
        rows = []
        for _ in range(2 * N_PROBES):
            row = next(csv.reader([source.readline(512 * 1024).decode("utf-8")], delimiter="\t"))
            if row and PROBE.fullmatch(row[0]):
                assert len(row) == len(header), row[:8]
                rows.append(row[:N_SAMPLES + 1])
                if len(rows) == N_PROBES:
                    break
        assert len(rows) == N_PROBES, len(rows)
    return samples, rows


def main(output):
    samples, rows = select_subset()
    table = ("\n".join("\t".join(row) for row in [["probe_id", *samples], *rows]) + "\n").encode()
    expected_count = [sum(row[i].strip().lower() not in ("", "na", "nan") for row in rows)
                      for i in range(1, N_SAMPLES + 1)]
    assert all(count > 0 for count in expected_count)
    with tempfile.TemporaryDirectory() as temp:
        store = SmokeJobStore(Path(temp))
        job = store.create("Validate a public human 450K beta-value table subset", workflow_id=WORKFLOW_ID, table=table)
        job = wait_for_completed(store, store.submit(job["id"]))
        path = store.artifact(job["id"], "methylation.zip")
        with ZipFile(path) as archive:
            assert archive.testzip() is None and b"<text " in archive.read("figure.svg")
            record = json.loads(archive.read("run.json"))
            assert record["source_sha256"]["beta"] == sha256(table).hexdigest()
            assert record["summary"] == {"samples": N_SAMPLES, "probes": N_PROBES, "beta_observed": sum(expected_count),
                                         "beta_usable": sum(expected_count), "has_detection": False}
            sample_qc = list(csv.DictReader(archive.read("sample-qc.csv").decode().splitlines()))
            assert [row["sample_id"] for row in sample_qc] == samples
            assert [int(row["beta_observed"]) for row in sample_qc] == expected_count
            assert all(row["detection_failure_fraction"] == "" for row in sample_qc)
            output.mkdir(parents=True, exist_ok=True)
            (output / "report.html").write_bytes(archive.read("report.html"))
        shutil.copyfile(path, output / "methylation.zip")
    (output / "beta.tsv").write_bytes(table)
    (output / "source.json").write_text(json.dumps({"geo": GEO, "matrix": MATRIX_URL, "samples": samples,
        "preparation": "First eight sample columns and first 256 Infinium CpG rows of the published GEO matrix."},
        indent=2) + "\n", encoding="utf-8")
    print(json.dumps(record["summary"], sort_keys=True))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this public-data check on the disposable GitHub runner.")
    main(Path(os.environ["RUNNER_TEMP"]) / "methylation-benchmark")
