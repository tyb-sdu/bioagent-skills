"""Check clustering and transparent label candidates on public human PBMC 3k counts."""

import csv
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import shutil
import socket
from tarfile import open as open_tar
import tempfile
from zipfile import ZipFile

import h5py
import numpy as np
from bioagent_skills import singlecell
from scipy.io import mmread

from bioagent_skills.public_source import download
from bioagent_skills.mcp_server import read_job_summary
from bioagent_skills.singlecell_cluster import MAX_UPLOAD_BYTES, WORKFLOW_ID

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


SOURCE = ("https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/"
          "pbmc3k_filtered_gene_bc_matrices.tar.gz")
DATASET = "https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0"
ROOT = "filtered_gene_bc_matrices/hg19/"


def counts_to_h5ad(raw, output):
    with open_tar(fileobj=BytesIO(raw), mode="r:gz") as source:
        with source.extractfile(ROOT + "matrix.mtx") as stream:
            counts = mmread(stream).T.tocsr().astype("int32")
        with source.extractfile(ROOT + "genes.tsv") as stream:
            genes, symbols = zip(*(line.decode().strip().split("\t") for line in stream))
        with source.extractfile(ROOT + "barcodes.tsv") as stream:
            barcodes = [line.decode().strip() for line in stream]
    assert counts.shape == (2700, len(genes)) and len(barcodes) == counts.shape[0]
    with h5py.File(output, "w") as h5:
        h5.attrs["encoding-type"] = "anndata"
        h5.attrs["encoding-version"] = "0.1.0"
        matrix = h5.create_group("X")
        matrix.attrs["encoding-type"] = "csr_matrix"
        matrix.attrs["encoding-version"] = "0.1.0"
        matrix.attrs["shape"] = counts.shape
        for name in ("data", "indices", "indptr"):
            matrix.create_dataset(name, data=getattr(counts, name), compression="gzip")
        for name, index, field, data in (("obs", barcodes, "sample_id", ["PBMC3k"] * len(barcodes)),
                                          ("var", genes, "gene_symbol", symbols)):
            group = h5.create_group(name)
            group.attrs["_index"] = "_index"
            group.attrs["encoding-type"] = "dataframe"
            group.attrs["encoding-version"] = "0.2.0"
            group.attrs["column-order"] = [field]
            for key, values in (("_index", index), (field, data)):
                table = group.create_dataset(key, data=values, dtype=h5py.string_dtype())
                table.attrs["encoding-type"] = "string-array"
                table.attrs["encoding-version"] = "0.2.0"


    return counts, symbols


def main(output):
    raw = download(SOURCE, 10 * 1024 * 1024)
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        h5ad = root / "pbmc3k.h5ad"
        counts, symbols = counts_to_h5ad(raw, h5ad)
        assert h5ad.stat().st_size <= MAX_UPLOAD_BYTES
        table = h5ad.read_bytes()
        settings = {"counts_source": "X", "sample_column": "sample_id", "gene_symbols": "gene_symbol",
                    "min_genes": 200, "max_mt_percent": 5, "panel": "pbmc", "resolution": .6}
        store = SmokeJobStore(root / "jobs")
        qc = store.create("PBMC3k QC", workflow_id=singlecell.WORKFLOW_ID, h5ad=table,
                          singlecell_options={key: settings[key] for key in singlecell.DEFAULTS})
        wait_for_completed(store, store.submit(qc["id"]), 200)
        with store.artifact(qc["id"], "cell-qc.csv").open(encoding="utf-8") as stream:
            cells = list(csv.DictReader(stream))
        totals = np.asarray(counts.sum(axis=1)).ravel()
        detected = np.asarray((counts > 0).sum(axis=1)).ravel()
        mt = np.asarray(counts[:, [s.startswith("MT-") for s in symbols]].sum(axis=1)).ravel()
        assert len(cells) == 2700 and np.all(totals > 0)
        for index, row in enumerate(cells):
            assert int(row["cell_index"]) == index + 1
            assert int(row["total_counts"]) == totals[index] and int(row["detected_genes"]) == detected[index]
            percent = 100 * mt[index] / totals[index]
            assert np.isclose(float(row["mt_percent"]), percent, atol=1e-10)
            assert int(row["retained"]) == int(detected[index] >= 200 and percent <= 5)
        print(f"Checked {len(cells)} PBMCs against original counts")
        job = store.create("Validate clustering on full public PBMC3k", workflow_id=WORKFLOW_ID,
                           h5ad=table, clustering_options=settings)
        job = wait_for_completed(store, store.submit(job["id"]), 200)
        path = store.artifact(job["id"], "cell-clustering.zip")
        output.mkdir(parents=True, exist_ok=True)
        with ZipFile(path) as archive:
            assert archive.testzip() is None
            record = json.loads(archive.read("run.json"))
            summary = record["summary"]
            assert read_job_summary(store, job["id"], WORKFLOW_ID, "h5ad") == {"compute_host": socket.gethostname(), **summary}
            assert record["source_sha256"]["h5ad"] == sha256(table).hexdigest()
            assert summary["cells"] == 2700 and 2300 <= summary["retained"] <= 2700 and summary["clusters"] >= 4, summary
            clusters = list(csv.DictReader(archive.read("cluster-summary.csv").decode().splitlines()))
            assert sum(int(row["cells"]) for row in clusters) == summary["retained"]
            typed = {row["cluster"]: row["cell_type_candidate"] for row in clusters if row["status"] == "candidate"}
            assert {"T cell", "B cell"} <= set(typed.values()), typed
            evidence = {(row["cluster"], row["cell_type"]): row for row in
                        csv.DictReader(archive.read("annotation-evidence.csv").decode().splitlines())}
            markers = list(csv.DictReader(archive.read("cluster-markers.csv").decode().splitlines()))
            for cluster, label in typed.items():
                assert len(evidence[cluster, label]["supporting_symbols"].split(";")) >= 2
            assert any(typed.get(row["cluster"]) == "B cell" and row["gene_symbol"] in ("CD79A", "MS4A1") for row in markers)
            (output / "report.html").write_bytes(archive.read("report.html"))
            print(json.dumps(summary, sort_keys=True), flush=True)
        shutil.copyfile(path, output / "cell-clustering.zip")
    (output / "source.json").write_text(json.dumps({"dataset": DATASET, "source_archive": SOURCE,
        "license": "https://creativecommons.org/licenses/by/4.0/", "credit": "10x Genomics",
        "source_sha256": sha256(raw).hexdigest(), "note": "Converted the published filtered 10x matrix to H5AD and ran BioAgent."},
        indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this public-data check on the disposable GitHub runner.")
    main(Path(os.environ["RUNNER_TEMP"]) / "singlecell-cluster-benchmark")
