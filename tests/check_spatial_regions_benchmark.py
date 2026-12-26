"""Validate a paired white-matter/L3 contrast on public DLPFC Visium sections."""

import csv
from io import BytesIO
import json
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, vstack

from bioagent_skills import singlecell, spatial_regions
from bioagent_skills.public_source import download

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


MATRICES = "https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/"
ANNOTATIONS = "https://raw.githubusercontent.com/LieberInstitute/HumanPilot/044446d6bd8fc154aa74f7be62ec67effb1ec376/10X/"
PAPER = "https://doi.org/10.1038/s41593-020-00787-0"
SECTIONS = ("151507", "151669", "151673")
MAX_SPOTS = 250


def _inputs():
    annotations = download(ANNOTATIONS + "barcode_level_layer_map.tsv", 2 << 20)
    by_section = {section: {} for section in SECTIONS}
    for barcode, section, region in csv.reader(annotations.decode().splitlines(), delimiter="\t"):
        if section in by_section and region in ("WM", "L3"):
            by_section[section][barcode] = region
    parts, metadata, coords = [], [], []
    shared_genes = None
    for section in SECTIONS:
        positions = download(ANNOTATIONS + f"{section}/tissue_positions_list.txt", 1 << 20)
        xy = {row[0]: (int(row[5]), int(row[4])) for row in csv.reader(positions.decode().splitlines()) if row[1] == "1"}
        raw = download(MATRICES + f"{section}_filtered_feature_bc_matrix.h5", 30 << 20)
        with h5py.File(BytesIO(raw), "r") as h5:
            group = h5["matrix"]
            ids = group["features"]["id"].asstr()[...]
            names = group["features"]["name"].asstr()[...]
            if shared_genes is None:
                shared_genes = ids, names
            else:
                assert np.array_equal(shared_genes[0], ids)
            barcodes = group["barcodes"].asstr()[...]
            matrix = csr_matrix((group["data"][...], group["indices"][...], group["indptr"][...]),
                                shape=tuple(reversed(group["shape"][...])))
            for region in ("L3", "WM"):
                matched = [i for i, barcode in enumerate(barcodes) if by_section[section].get(barcode) == region and barcode in xy]
                assert len(matched) >= 100, (section, region, len(matched))
                rng = np.random.default_rng(int(section))
                selected = rng.choice(matched, min(len(matched), MAX_SPOTS), replace=False)
                parts.append(matrix[selected])
                metadata.extend((section, region) for _ in selected)
                coords.extend(xy[barcodes[i]] for i in selected)
    matrix = vstack(parts, format="csr")
    ids, symbols = shared_genes
    keep = matrix.getnnz(axis=0) > 0
    return matrix[:, keep], metadata, ids[keep], symbols[keep], np.asarray(coords)


def main(output):
    matrix, meta, genes, symbols, coords = _inputs()
    sections, regions = zip(*meta)
    donors = ("section_id\tdonor_id\n" + "".join(f"{section}\tD{i}\n" for i, section in enumerate(SECTIONS, 1))).encode()
    options = {**singlecell.DEFAULTS, "counts_source": "X", "sample_column": "section",
               "y_axis": "down", "region_column": "region", "comparison": "WM", "reference": "L3"}
    with TemporaryDirectory() as temporary:
        root = Path(temporary)
        path = root / "dlpfc.h5ad"
        obs = pd.DataFrame({"section": pd.Categorical(sections), "region": pd.Categorical(regions)},
                           index=pd.Index([f"P{i}" for i in range(len(meta))], dtype=object))
        var = pd.DataFrame(index=pd.Index(genes, dtype=object))
        with ad.settings.override(allow_write_nullable_strings=True):
            data = ad.AnnData(X=matrix, obs=obs, var=var)
            data.obsm["spatial"] = coords
            data.write_h5ad(path, compression="gzip")
        store = SmokeJobStore(root / "jobs")
        job = store.create("DLPFC region contrast", workflow_id=spatial_regions.WORKFLOW_ID,
                           h5ad=path.read_bytes(), section_donors=donors, spatial_region_options=options)
        job = wait_for_completed(store, store.submit(job["id"]), 180)
        result = store.artifact(job["id"], "spatial-regions.zip")
        with ZipFile(result) as archive:
            assert archive.testzip() is None
            record = json.loads(archive.read("run.json"))
            assert record["analysis_status"] == "paired_de" and record["summary"]["paired_donors"] == 3, record
            assert record["summary"]["paired_sections"] == 3 and record["fit"]["model"]["n_pairs"] == 3
            cohort = list(csv.DictReader(archive.read("section-regions.csv").decode().splitlines()))
            assert len(cohort) == 6 and sum(int(row["retained_spots"]) for row in cohort) == len(meta)
            expected = set(genes[np.isin(symbols, ["MBP", "PLP1", "MOG"])])
            rows = list(csv.DictReader(archive.read("differential.csv").decode().splitlines()))
            up = {row["feature_id"] for row in rows if row["status"] == "up"}
            assert len(up & expected) >= 2, (up & expected, expected)
            print("BIOAGENT_SCORE " + json.dumps(dict(case="regions", hits=len(up & expected),
                                                       markers=len(expected), spots=len(meta))))
            output.mkdir(parents=True, exist_ok=True)
            (output / "report.html").write_bytes(archive.read("report.html"))
            print(json.dumps(record["summary"], sort_keys=True), flush=True)
        shutil.copyfile(result, output / "spatial-regions.zip")
    (output / "source.json").write_text(json.dumps({"paper": PAPER, "sections": list(SECTIONS),
        "annotations": ANNOTATIONS + "barcode_level_layer_map.tsv", "maximum_spots_per_region_section": MAX_SPOTS},
        indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this check on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "spatial-regions-benchmark")
