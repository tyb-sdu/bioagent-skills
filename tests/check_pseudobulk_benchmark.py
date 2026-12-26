"""Validate paired B-cell differential expression using GEO GSE96583 in CI."""

import csv
from gzip import GzipFile
from io import BytesIO
import json
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

from bioagent_skills import pseudobulk, singlecell
from bioagent_skills.public_source import download

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


FTP = "https://ftp.ncbi.nlm.nih.gov/geo"
SERIES = f"{FTP}/series/GSE96nnn/GSE96583/suppl/GSE96583_batch2."
SOURCE = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583"
MATRICES = [f"{FTP}/samples/GSM2560nnn/{gsm}/suppl/{gsm}_{name}.mtx.gz"
            for gsm, name in (("GSM2560248", "2.1"), ("GSM2560249", "2.2"))]


def gzip_source(url, limit):
    return GzipFile(fileobj=BytesIO(download(url, limit)))


def main(output):
    with gzip_source(SERIES + "total.tsne.df.tsv.gz", 2 << 20) as source:
        meta = pd.read_csv(source, sep="\t", dtype=str)
    with gzip_source(SERIES + "genes.tsv.gz", 2 << 20) as source:
        genes = pd.read_csv(source, sep="\t", header=None, names=["gene", "symbol"], dtype=str)
    # Reproduce the column order of the published muscData Kang18 construction.
    cols, start = [], 0
    for url in MATRICES:
        with gzip_source(url, 32 << 20) as source:
            matrix = mmread(source).tocsc()
        end = start + matrix.shape[1]
        selection = meta.iloc[start:end]["cell"].eq("B cells").to_numpy()
        cols.append(matrix[:, selection].T.tocsr())
        start = end
    assert start == len(meta)
    meta = meta.loc[meta["cell"] == "B cells"].copy()
    matrix = sparse.vstack(cols, format="csr")
    valid = (matrix.getnnz(axis=0) > 0) & genes["gene"].str.fullmatch(r"ENSG[0-9]{11}", na=False).to_numpy()
    assert matrix.shape == (len(meta), len(genes)) and 2000 < len(meta) < 4000, (matrix.shape, len(meta), len(genes))
    keep = matrix[:, valid].astype(np.int32)
    genes = genes.loc[valid]
    assert genes["gene"].is_unique
    samples = meta["stim"] + "D" + meta["ind"]
    grouped = sorted(set(zip(samples, meta["stim"], "D" + meta["ind"])))
    assert len(grouped) == 16 and set(meta["stim"]) == {"ctrl", "stim"}
    groups = ("sample_id\tgroup\tpair_id\n" + "".join("\t".join(row) + "\n" for row in grouped)).encode()
    obs = pd.DataFrame({"sample_id": pd.Categorical(samples), "cell_type": pd.Categorical(meta["cell"])},
                       index=pd.Index([f"Cell{i}" for i in range(len(meta))], dtype=object))
    var = pd.DataFrame(index=pd.Index(genes["gene"].tolist(), dtype=object))
    options = {**singlecell.DEFAULTS, "counts_source": "X", "population_column": "cell_type", "cell_type": "B cells",
               "comparison": "stim", "reference": "ctrl", "min_cells": 20}
    with TemporaryDirectory() as temp:
        directory = Path(temp)
        h5ad = directory / "kang-bcells.h5ad"
        with ad.settings.override(allow_write_nullable_strings=True):
            ad.AnnData(X=keep, obs=obs, var=var).write_h5ad(h5ad, compression="gzip")
        store = SmokeJobStore(directory / "jobs")
        plan = store.create("Kang B-cell paired pseudobulk benchmark", workflow_id=pseudobulk.WORKFLOW_ID,
                            h5ad=h5ad.read_bytes(), groups=groups, pseudobulk_options=options)
        job = wait_for_completed(store, store.submit(plan["id"]), 180)
        path = store.artifact(job["id"], "pseudobulk.zip")
        output.mkdir(parents=True, exist_ok=True)
        with ZipFile(path) as archive:
            assert archive.testzip() is None
            result = json.loads(archive.read("run.json"))
            assert result["model"]["n_pairs"] == 8 and result["summary"]["samples"] == 16
            markers = set(genes.loc[genes["symbol"].isin(["ISG15", "IFIT1", "IFIT3"]), "gene"])
            stats = list(csv.DictReader(archive.read("differential.csv").decode().splitlines()))
            induced = {row["feature_id"] for row in stats if row["status"] == "up"}
            assert len(induced & markers) >= 2, (induced & markers, markers)
            print("BIOAGENT_SCORE " + json.dumps(dict(case="pseudobulk", hits=len(induced & markers),
                                                       markers=len(markers), pairs=result["model"]["n_pairs"])))
            (output / "report.html").write_bytes(archive.read("report.html"))
            print(json.dumps(result["summary"], sort_keys=True), flush=True)
        shutil.copyfile(path, output / "pseudobulk.zip")
    (output / "source.json").write_text(json.dumps({"geo": SOURCE, "matrices": MATRICES,
        "preparation": "Kept published B-cell annotations and expressed Ensembl genes, using donor-matched control and stimulated samples."},
        indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this check on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "pseudobulk-benchmark")
