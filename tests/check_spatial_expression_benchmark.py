"""Check spatial expression and spatial autocorrelation on a public human Visium section."""

import csv
from hashlib import sha256
from io import BytesIO, TextIOWrapper
import json
import os
from pathlib import Path
import shutil
from tarfile import open as open_tar
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import h5py
import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import norm
from esda import Moran
from libpysal.weights import WSP

from bioagent_skills import singlecell, spatial, spatial_expression
from bioagent_skills.public_source import download

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


DATASET = "https://www.10xgenomics.com/datasets/human-lymph-node-1-standard-1-1-0"
BASE = "https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Human_Lymph_Node/V1_Human_Lymph_Node_"
GENES = ["MS4A1", "CD3D", "LTB"]


def verify_panel(archive, counts, coords, names, rows, output):
    checks = list(csv.DictReader(archive.read("spatial-permutations.csv").decode().splitlines()))
    assert [r["gene_symbol"] for r in checks] == GENES
    graph, _ = spatial_expression.neighbor_graph(coords)
    linked = graph.getnnz(axis=1) > 0
    graph = graph[linked][:, linked]
    weights = WSP(graph).to_W(silence_warnings=True)
    digest = {}
    for row in checks:
        symbol = row["gene_symbol"]
        assert row["status"] == "tested" and int(row["permutations"]) == 999
        col = np.flatnonzero(names == symbol).item()
        values = np.log1p(10000. * counts[linked, col].toarray().ravel() / np.asarray(counts[linked].sum(axis=1)).ravel())
        reference = Moran(values, weights, transformation="B", permutations=0)
        screen = next(r for r in rows if r["gene_symbol"] == symbol)
        assert np.isclose(reference.I, float(row["moran_i"]), atol=1e-10)
        assert np.isclose(reference.z_rand, float(screen["randomization_z"]), atol=1e-9)
        assert np.isclose(norm.sf(reference.z_rand), float(screen["p_positive"]), atol=1e-12)
        rng = np.random.default_rng(int(row["seed"]))
        z = values - values.mean()
        observed = z @ (graph @ z)
        hits = 0
        for _ in range(999):
            p = rng.permutation(z)
            hits += int(p @ (graph @ p) >= observed - 1e-10)
        assert int(row["exceedances"]) == hits and float(row["p_permutation"]) == (hits+1)/1000
        digest[symbol] = {"I": float(reference.I), "p_permutation": (hits+1)/1000, "panel_bh": float(row["panel_fdr_bh"])}
    assert digest["MS4A1"]["panel_bh"] < .05
    # Random-label controls on the real geometry, preserving sparse expression.
    rng = np.random.default_rng(751)
    controls = np.column_stack([rng.permutation(values) for _ in range(256)])
    i, mean, var = spatial_expression.moran_statistics(controls, graph)
    rates = float((norm.sf((i - mean)/np.sqrt(var)) <= .05).mean())
    assert rates < .12 and abs(float(i.mean()) - mean) < .005, rates
    digest["random_label_controls"] = {"gene": GENES[-1], "draws": 256, "nominal_0.05_rate": rates}
    print("BIOAGENT_SCORE " + json.dumps(dict(case="spatial", genes=len(digest)-1,
          null_positives=int(rates*256), rate=rates)))
    (output / "moran-check.json").write_text(json.dumps(digest, indent=2), encoding="utf-8")
    print(json.dumps(digest))


def _h5ad(path, counts, ids, names, coords):
    with h5py.File(path, "w") as h5:
        h5.attrs["encoding-type"] = "anndata"
        h5.attrs["encoding-version"] = "0.1.0"
        matrix = h5.create_group("X")
        matrix.attrs.update({"encoding-type": "csr_matrix", "encoding-version": "0.1.0", "shape": counts.shape})
        for name in ("data", "indices", "indptr"):
            matrix.create_dataset(name, data=getattr(counts, name), compression="gzip", shuffle=True)
        for group_name, index, key, labels in (("obs", [f"Spot{i}" for i in range(len(coords))], "section", ["LN01"] * len(coords)),
                                               ("var", ids, "gene_symbol", names)):
            group = h5.create_group(group_name)
            group.attrs.update({"encoding-type": "dataframe", "encoding-version": "0.2.0", "_index": "_index", "column-order": [key]})
            for key, values in (("_index", index), (key, labels)):
                table = group.create_dataset(key, data=values, dtype=h5py.string_dtype())
                table.attrs.update({"encoding-type": "string-array", "encoding-version": "0.2.0"})
        obsm = h5.create_group("obsm")
        obsm.attrs.update({"encoding-type": "dict", "encoding-version": "0.1.0"})
        ds = obsm.create_dataset("spatial", data=coords)
        ds.attrs.update({"encoding-type": "array", "encoding-version": "0.2.0"})


def _input():
    files = ("filtered_feature_bc_matrix.h5", "spatial.tar.gz")
    raw = [download(BASE + name, 40 * 1024 * 1024) for name in files]
    with h5py.File(BytesIO(raw[0]), "r") as h5, open_tar(fileobj=BytesIO(raw[1]), mode="r:gz") as tar:
        group = h5["matrix"]
        matrix = csr_matrix((group["data"][...], group["indices"][...], group["indptr"][...]),
                            shape=tuple(reversed(group["shape"][...])))
        ids = group["features"]["id"].asstr()[...]
        names = group["features"]["name"].asstr()[...]
        members = [entry for entry in tar.getmembers() if entry.isfile() and entry.name.endswith("tissue_positions_list.csv")]
        assert len(members) == 1 and members[0].size < 2 * 1024 * 1024
        with TextIOWrapper(tar.extractfile(members[0]), encoding="ascii", newline="") as positions:
            lookup = {row[0]: (int(row[5]), int(row[4])) for row in csv.reader(positions) if row[1] == "1"}
        barcodes = group["barcodes"].asstr()[...]
        included = [i for i, code in enumerate(barcodes) if code in lookup]
        coords = np.asarray([lookup[barcodes[i]] for i in included])
    assert len(coords) == 4035 and set(GENES) <= set(names), len(coords)
    return matrix[included], ids, names, coords, {name: sha256(content).hexdigest() for name, content in zip(files, raw)}


def main(output):
    counts, ids, names, coords, sources = _input()
    settings = {**singlecell.DEFAULTS, "counts_source": "X", "sample_column": "section", "gene_symbols": "gene_symbol",
                "y_axis": "down", "genes": GENES}
    with TemporaryDirectory() as temp:
        directory = Path(temp)
        path = directory / "visium.h5ad"
        _h5ad(path, counts, ids, names, coords)
        scope = "all in-tissue filtered spots"
        if path.stat().st_size > spatial_expression.MAX_UPLOAD_BYTES:
            include = coords[:, 0] <= np.median(coords[:, 0])
            counts, coords = counts[include], coords[include]
            _h5ad(path, counts, ids, names, coords)
            scope = "contiguous half-section at or below the median pixel X"
        store = SmokeJobStore(directory / "jobs")
        qc = store.create("Visium lymph node QC", workflow_id=spatial.WORKFLOW_ID, h5ad=path.read_bytes(),
                          spatial_options={key: value for key, value in settings.items() if key != "genes"})
        wait_for_completed(store, store.submit(qc["id"]), 180)
        with ZipFile(store.artifact(qc["id"], "spatial.zip")) as archive:
            spots = list(csv.DictReader(archive.read("spot-qc.csv").decode().splitlines()))
        totals = np.asarray(counts.sum(axis=1)).ravel()
        detected = np.asarray((counts > 0).sum(axis=1)).ravel()
        assert len(spots) == len(coords)
        for index, row in enumerate(spots):
            assert (float(row["x"]), float(row["y"])) == tuple(coords[index])
            assert int(row["total_counts"]) == totals[index] and int(row["detected_genes"]) == detected[index]
            assert int(row["retained"]) == int(totals[index] > 0)
        print(f"Verified {len(spots)} Visium spot coordinates and count totals")
        created = store.create("Analyze public Visium lymph node", workflow_id=spatial_expression.WORKFLOW_ID,
                               h5ad=path.read_bytes(), spatial_expression_options=settings)
        job = wait_for_completed(store, store.submit(created["id"]), 180)
        path = store.artifact(job["id"], "spatial-expression.zip")
        output.mkdir(parents=True, exist_ok=True)
        with ZipFile(path) as archive:
            assert archive.testzip() is None
            record = json.loads(archive.read("run.json"))
            assert record["summary"]["spots"] == len(coords) and record["summary"]["tested"] > 1000
            assert record["sections"][0]["connected"] > .95 * len(coords)
            rows = list(csv.DictReader(archive.read("spatial-genes.csv").decode().splitlines()))
            marker = next(row for row in rows if row["gene_symbol"] == "MS4A1")
            assert float(marker["moran_i"]) > 0 and float(marker["fdr_bh"]) < .05, marker
            verify_panel(archive, counts, coords, names, rows, output)
            for row in csv.DictReader(archive.read("spot-expression.csv").decode().splitlines()):
                if row["retained"] == "1" and int(row["raw_count"]) > 0:
                    i, j = int(row["spot_index"]) - 1, int(row["gene_index"]) - 1
                    assert (float(row["x"]), float(row["y"])) == tuple(coords[i])
                    assert int(row["raw_count"]) == counts[i, j]
                    assert np.isclose(float(row["log1p_per_10000"]), np.log1p(10000 * counts[i, j] / counts[i].sum()))
                    break
            else:
                raise AssertionError("Expected an observed map count.")
            (output / "report.html").write_bytes(archive.read("report.html"))
            print(json.dumps({"scope": scope, **record["summary"]}, sort_keys=True), flush=True)
        shutil.copyfile(path, output / "spatial-expression.zip")
    (output / "source.json").write_text(json.dumps({"dataset": DATASET, "files": sources, "scope": scope,
        "license": "https://creativecommons.org/licenses/by/4.0/", "credit": "10x Genomics"}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this public-data check on the disposable GitHub runner.")
    main(Path(os.environ["RUNNER_TEMP"]) / "spatial-expression-benchmark")
