"""Independent checks of imported values, descriptive statistics and plotting."""

import csv
import gzip
from hashlib import sha256
from io import BytesIO
import json
import math
import os
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
from scipy.stats import pearsonr

from bioagent_skills import expression, gene_annotation, geo_import, geo_study, plots
from bioagent_skills.public_source import download
from check_trajectory_workflow import SmokeJobStore, wait_for_completed


def run(store, module, **inputs):
    request = "质控这份表达计数矩阵" if module is expression else module.TITLE
    job = store.create(request, workflow_id=module.WORKFLOW_ID, **inputs)
    wait_for_completed(store, store.submit(job["id"]), 180)
    return lambda name: store.artifact(done["id"], name).read_bytes()


def check_geo(store, results):
    accession = "GSE1009"
    job = store.create("GSE1009", workflow_id=geo_import.WORKFLOW_ID, geo_options={"accession": accession})
    wait_for_completed(store, store.submit(job["id"]), 180)
    def get(name):
        return store.artifact(job["id"], name).read_bytes()
    record = json.loads(get("run.json"))
    source = download(record["source"]["url"], geo_import.MAX_DOWNLOAD)
    assert sha256(source).hexdigest() == record["source_sha256"]
    lines = gzip.decompress(source).decode("utf-8-sig").splitlines()
    first = lines.index("!series_matrix_table_begin") + 1
    last = lines.index("!series_matrix_table_end")
    header, *data = csv.reader(lines[first:last], delimiter="\t")
    samples = header[1:]
    assert len(samples) == 6 and len(data) > 1000
    imported = list(csv.reader(get("expression.tsv").decode().splitlines(), delimiter="\t"))
    assert imported[0] == ["feature_id", *samples] and len(imported) == len(data) + 1
    for row, original in zip(imported[1:], data, strict=True):
        assert row[0] == original[0]
        assert row[1:] == ["NA" if v.strip().upper() in ("", "NA", "NAN", "NULL") else v.strip()
                           for v in original[1:]]
    groups = list(csv.reader(get("groups.tsv").decode().splitlines(), delimiter="\t"))
    assert groups[1:] == [[name, ""] for name in samples]
    results[geo_import.WORKFLOW_ID] = {"source": accession, "sha256": record["source_sha256"],
                                      "samples": len(samples), "features": len(data)}
    # Split by column position to check arithmetic only, without inferring clinical labels.
    selection = {"mode": "descriptive", "reference": samples[::2], "comparison": samples[1::2],
                 "independent": False}
    study = run(store, geo_study, geo_parent=job["id"], study_selection=selection)
    with ZipFile(BytesIO(study("study.zip"))) as archive:
        stats = list(csv.DictReader(archive.read("statistics.csv").decode().splitlines()))
    for row, original in zip(stats, imported[1:], strict=True):
        assert row["feature_id"] == original[0] and "pvalue" not in row
        ref = [float(v) for v in original[1::2] if v != "NA"]
        cmp = [float(v) for v in original[2::2] if v != "NA"]
        assert (int(row["n_reference"]), int(row["n_comparison"])) == (len(ref), len(cmp))
        if ref and cmp:
            assert math.isclose(float(row["mean_difference"]), mean(cmp) - mean(ref), abs_tol=1e-10)
        else:
            assert not row["mean_difference"]
    results[geo_study.WORKFLOW_ID] = {"source": accession, "verified_rows": len(stats)}


def check_annotation(store, results):
    genes = {"ENSG00000141510": ("TP53", "HGNC:11998", "7157"),
             "ENSG00000012048": ("BRCA1", "HGNC:1100", "672"),
             "ENSG00000139618": ("BRCA2", "HGNC:1101", "675")}
    ids = [*genes, "ENSG00000141510.2", "ENSG99999999999"]
    get = run(store, gene_annotation, table=("feature_id\n" + "\n".join(ids) + "\n").encode(),
              annotation_format="tsv")
    rows = list(csv.DictReader(get("annotations.tsv").decode().splitlines(), delimiter="\t"))
    assert [row["feature_id"] for row in rows] == ids
    for row in rows[:-1]:
        assert row["status"] == "matched"
        assert (row["gene_symbol"], row["hgnc_id"], row["entrez_id"]) == genes[row["feature_id"].split(".")[0]]
    assert rows[-1]["status"] == "unmatched" and not rows[-1]["gene_symbol"]
    results[gene_annotation.WORKFLOW_ID] = {"rows": len(rows), "snapshot": json.loads(get("run.json"))["snapshot"]}


def check_matrix(store, results):
    data = np.array([[0, 11, 8, 0], [8, 11, 0, 0], [2, 19, 1, 0], [19, 2, 10, 0], [4, 0, 6, 0]])
    names = ["A", "B", "C", "D"]
    table = ["feature_id\t" + "\t".join(names)]
    table.extend(f"g{i}\t" + "\t".join(map(str, row)) for i, row in enumerate(data))
    get = run(store, expression, matrix=("\n".join(table) + "\n").encode())
    metrics = list(csv.DictReader(get("metrics.csv").decode().splitlines()))
    correlations = list(csv.DictReader(get("similarity.csv").decode().splitlines()))
    for i, row in enumerate(metrics):
        assert row["sample"] == names[i] and int(row["library_total"]) == data[:, i].sum()
        assert int(row["detected_features"]) == np.count_nonzero(data[:, i])
        for j, name in enumerate(names):
            value = correlations[i][name]
            if i == 3 or j == 3:
                assert value == "NA"
            else:
                a, b = (np.log1p(col * 1e6 / col.sum()) for col in (data[:, i], data[:, j]))
                assert abs(float(value) - pearsonr(a, b).statistic) < 1e-8
    results[expression.WORKFLOW_ID] = {"sample_pairs": 16, "undefined_pairs": 7}


def check_plot(store, results):
    values = [0, 1, 1, 2, 4, 5, 5, 6, 7, 8, 9, 10]
    table = ("Value\n" + "\n".join(map(str, values)) + "\nNA\n").encode()
    get = run(store, plots, table=table, plot_options={"chart": "histogram", "x": "Value",
                "format": "csv", "missing": "skip", "theme": "paper"})
    record = json.loads(get("run.json"))
    assert record["summary"]["skipped"] == 1 and record["summary"]["observations"] == len(values)
    assert record["render"]["bin_counts"] == [3, 1, 3, 2, 3]
    assert record["render"]["bin_edges"] == [0, 2, 4, 6, 8, 10]
    assert get("figure.pdf").startswith(b"%PDF")
    results[plots.WORKFLOW_ID] = {"observations": len(values), "bin_counts": record["render"]["bin_counts"]}


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run on GitHub Actions.")
    results = {}
    with TemporaryDirectory() as root:
        store = SmokeJobStore(Path(root))
        for check in (check_matrix, check_plot, check_annotation, check_geo):
            check(store, results)
            print(json.dumps(results), flush=True)
    (Path(os.environ["RUNNER_TEMP"]) / "matrix-reference.json").write_text(json.dumps(results, indent=2))
