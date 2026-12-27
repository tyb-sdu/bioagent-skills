"""Exercise real calculations on disposable CI or an explicitly designated compute host."""

import argparse
import asyncio
import base64
import csv
import gzip
import hashlib
from http.client import HTTPConnection
from io import BytesIO
import json
import os
from pathlib import Path
import socket
from tempfile import TemporaryDirectory
from threading import Event, Thread
import time
import traceback
from unittest.mock import patch
from zipfile import ZipFile

from bioagent_skills.jobs import JobStore


class SmokeJobStore(JobStore):
    """Wait for child handles to close before deleting the disposable job directory."""

    def __init__(self, root):
        super().__init__(root)
        self.worker_exited = {}

    def _launch(self, job_id):
        self.worker_exited[job_id] = Event()
        try:
            super()._launch(job_id)
        except OSError:
            self.worker_exited[job_id].set()
            raise

    def _watch_process(self, job_id, process):
        try:
            super()._watch_process(job_id, process)
        finally:
            self.worker_exited[job_id].set()


def wait_for_completed(store, record, timeout=90):
    job_id = record["id"]
    deadline = time.monotonic() + timeout
    while record["status"] in {"queued", "running"} and time.monotonic() < deadline:
        time.sleep(0.2)
        record = store.get(job_id)
    if record["status"] != "completed":
        log = store.root / job_id / "worker.log"
        if log.exists():
            with log.open(encoding="utf-8", errors="replace") as stream:
                details = stream.read(1800)
            raise AssertionError(f"Worker did not complete ({record['status']}): {record['message']}\n{details}")
    assert store.worker_exited[job_id].wait(15), "Background worker did not exit"
    assert record["status"] == "completed", record
    assert record["progress"] == 100, record
    assert set(record["artifacts"]) == set(record["plan"]["outputs"]), record
    if any(name.endswith(".png") for name in record["artifacts"]):
        assert record["figure_package"] == "figures.zip"
        with ZipFile(store.artifact(job_id, "figures.zip")) as figures:
            names = set(figures.namelist())
            assert "figure-notes.txt" in names
            assert record["plan"]["id"] in figures.read("figure-notes.txt").decode()
            for ext in ("png", "svg", "pdf"):
                assert any(name.endswith("." + ext) for name in names), names
    return record


def run_and_inspect(store, record, *, expected_frames, expected_atoms):
    job_id = wait_for_completed(store, record)["id"]
    with store.artifact(job_id, "metrics.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == expected_frames, rows
    assert abs(float(rows[0]["rmsd_angstrom"])) < 1e-6, rows[0]
    assert store.artifact(job_id, "plot.png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    assert "轨迹几何分析报告" in store.artifact(job_id, "report.html").read_text(encoding="utf-8")
    metadata = json.loads(store.artifact(job_id, "run.json").read_text(encoding="utf-8"))
    assert metadata["frames"] == expected_frames and metadata["atoms"] == expected_atoms, metadata
    return rows, metadata


async def check_demo(store):
    from mcp import Client
    from bioagent_skills.mcp_server import build_server

    async with Client(build_server(store, allow_teaching_submit=True)) as client:
        plan = (await client.call_tool("prepare_trajectory_analysis", {"request": "分析这条教学轨迹"})).structured_content
        assert plan["status"] == "pending", plan
        args = {"job_id": plan["id"]}
        started = await client.call_tool("submit_teaching_analysis", args)
        assert not started.is_error, started
        rows, metadata = await asyncio.to_thread(run_and_inspect, store, started.structured_content,
                                                  expected_frames=60, expected_atoms=6)
        result = (await client.call_tool("get_job", args)).structured_content
        assert result["status"] == "completed", result
        assert result["summary"]["compute_host"] == metadata["compute_host"], result
        assert 0.05 < result["summary"]["max_rmsd_angstrom"] < 1.0, result
        assert float(rows[-1]["rmsd_angstrom"]) < 1e-6

        plan = (await client.call_tool("prepare_expression_qc", {"request": "给我一份教学表达计数质控报告"})).structured_content
        assert plan["status"] == "pending", plan
        args = {"job_id": plan["id"]}
        started = await client.call_tool("submit_teaching_analysis", args)
        assert not started.is_error, started
        await asyncio.to_thread(wait_for_completed, store, started.structured_content)
        result = (await client.call_tool("get_job", args)).structured_content
        assert result["status"] == "completed", result
        summary = result["summary"]
        assert (summary["samples"], summary["features"], summary["lowest_library_total"], summary["highest_library_total"]) == (4, 12, 657, 768), result

        demo = (await client.call_tool("prepare_bulk_differential_expression")).structured_content
        assert demo["plan"]["contrast"]["comparison"] == "treatment", demo
        args = {"job_id": demo["id"]}
        started = await client.call_tool("submit_teaching_analysis", args)
        assert not started.is_error, started
        await asyncio.to_thread(wait_for_completed, store, started.structured_content)
        result = (await client.call_tool("get_job", args)).structured_content
        assert result["status"] == "completed", result
        summary = result["summary"]
        assert summary["total_features"] == 96 and summary["up"] >= 8 and summary["down"] >= 8, result
        with store.artifact(demo["id"], "differential.csv").open(encoding="utf-8", newline="") as stream:
            forward = {row["feature_id"]: row for row in csv.DictReader(stream)}
        assert float(forward["DEMO_001"]["log2FoldChange"]) > 1.0, forward["DEMO_001"]

        for chart in ("scatter", "line"):
            demo = (await client.call_tool("prepare_table_plot", {"chart": chart, "theme": "slides"})).structured_content
            args = {"job_id": demo["id"]}
            started = await client.call_tool("submit_teaching_analysis", args)
            assert not started.is_error, started
            await asyncio.to_thread(wait_for_completed, store, started.structured_content)
            result = (await client.call_tool("get_job", args)).structured_content
            assert result["summary"] == {"compute_host": socket.gethostname(), "chart": chart, "theme": "slides",
                                         "observations": 16, "groups": 2, "skipped": 0}, result

        jobs = (("prepare_geo_import_demo", "expression.tsv", {"samples": 3, "features": 3, "missing": 1}),
                ("prepare_gene_annotation_demo", "annotations.tsv", {"matched": 1, "multiple": 1, "unmatched": 1}),
                ("prepare_geo_reproduction_demo", "study.zip", {"features": 3, "n_reference": 1, "n_comparison": 2}),
                ("prepare_spatial_qc_demo", "spatial.zip", {"spots": 120, "samples": 2, "retained": 117}),
                ("prepare_proteomics_qc_demo", "proteomics.zip", {"proteins": 8, "complete_proteins": 6, "missing_fraction": .125}),
                ("prepare_proteomics_differential", "proteomics-differential.zip",
                 {"model": "paired", "tested": 4, "insufficient_observations": 1, "zero_variance": 1}),
                ("prepare_metabolomics_qc_demo", "metabolomics.zip", {"features": 4, "samples": 7, "pooled_qc": 4}),
                ("prepare_metabolomics_differential", "metabolomics-differential.zip",
                 {"features": 6, "samples": 8, "tested": 4, "up": 2, "down": 1, "heatmap_features": 4}),
                ("prepare_microbiome_overview", "microbiome.zip",
                 {"samples": 8, "taxa": 5, "observed_taxa": 4, "groups": 2, "permanova_status": "tested"}),
                ("prepare_multiomics_overview", "multiomics.zip",
                 {"matched_samples": 7, "shared_genes": 6, "co_varying_genes": 3, "opposite_genes": 1}),
                ("prepare_survival_analysis", "survival.zip",
                 {"matched_samples": 12, "groups": 3, "events": 7, "censored": 5, "followup_only": 1, "groups_only": 1}),
                ("prepare_interval_overlap", "interval-overlap.zip",
                 {"a_intervals": 6, "b_intervals": 7, "a_with_overlap": 4, "b_with_overlap": 5, "shared_bp": 16, "union_bp": 49}),
                ("prepare_methylation_qc_demo", "methylation.zip", {"probes": 4, "beta_observed": 11, "beta_usable": 8}),
                ("prepare_splicing_qc_demo", "splicing.zip", {"events": 5, "usable_psi": 17, "low_support_psi": 2}),
                ("prepare_scatac_qc_demo", "scatac.zip", {"cells": 8, "pass": 3, "fail": 3, "unavailable": 2}),
                ("prepare_vcf_overview", "vcf-overview.zip", {"records": 9, "variants": 6, "selected": 6, "gt_records": 5}),
                ("prepare_gwas_overview", "gwas-overview.zip",
                 {"rows": 9, "tested": 7, "missing_p": 1, "zero_p": 1, "hits": 3, "chromosomes": 4}),
                ("prepare_fastq_qc", "fastq-qc.zip", {"reads": 3, "bases": 22, "q20_bases": 19, "q30_bases": 12}),
                ("prepare_coexpression", "coexpression.zip",
                 {"target_gene": "TARGET", "samples": 8, "compared_genes": 6, "correlated": 4,
                  "positive": 2, "negative": 1, "insufficient_pairs": 1, "constant_input": 1}),
                ("prepare_cnv_overview", "cnv-overview.zip",
                 {"samples": 4, "chromosomes": 3, "segments": 12, "gain_segments": 3, "loss_segments": 3,
                  "neutral_segments": 6}),
                ("prepare_peak_annotation", "peak-annotation.zip",
                 {"peaks": 9, "annotated": 8, "promoter": 4, "gene_body": 1, "intergenic": 3, "unannotated": 1}),
                ("prepare_singlecell_clustering", "cell-clustering.zip", {"cells": 240, "retained": 239}),
                ("prepare_singlecell_pseudobulk", "pseudobulk.zip", {"samples": 8, "cells_used": 192}),
                ("prepare_spatial_expression", "spatial-expression.zip", {"spots": 160, "sections": 2, "retained": 159}),
                ("prepare_spatial_region_comparison", "spatial-regions.zip",
                 {"sections": 9, "paired_sections": 5, "paired_donors": 4, "de_spots": 240, "analysis_status": "paired_de"}))
        for tool, artifact, expected in jobs:
            demo = (await client.call_tool(tool)).structured_content
            args = {"job_id": demo["id"]}
            started = await client.call_tool("submit_teaching_analysis", args)
            assert not started.is_error, started
            await asyncio.to_thread(wait_for_completed, store, started.structured_content)
            result = (await client.call_tool("get_job", args)).structured_content
            assert all(result["summary"][key] == value for key, value in expected.items()), result
            assert artifact in {item["name"] for item in result["artifacts"]}, result
            if tool == "prepare_singlecell_clustering":
                with ZipFile(store.artifact(demo["id"], artifact)) as archive:
                    clusters = list(csv.DictReader(archive.read("cluster-summary.csv").decode().splitlines()))
                    assert {"T cell", "B cell", "Monocyte"} <= {row["cell_type_candidate"] for row in clusters}, clusters
                    assert result["summary"]["marker_rows"] > 0
                    review = list(csv.DictReader(archive.read("pbmc-review.csv").decode().splitlines()))
                    assert len(review) == result["summary"]["retained"]
                    assert sum(row["review_flag"] == "dc" for row in review) == result["summary"]["dc_flags"]
                    hints = list(csv.DictReader(archive.read("rare-cell-rescue.csv").decode().splitlines()))
                    assert len(hints) == len(review)
                    for kind, field in (("Dendritic cell", "dc_rescue_candidates"),
                                        ("Platelet", "platelet_rescue_candidates"), ("Conflict", "rescue_conflicts")):
                        assert sum(r["rare_type_suggestion"] == kind for r in hints) == result["summary"][field]
                    background = json.loads(archive.read("run.json"))["pbmc_review"]["dc_background"]
                    assert not background["above_background"] and result["summary"]["dc_flags"] == 0
                    assert sum(row["review_flag"] == "platelet" for row in review) == result["summary"]["platelet_flags"]
                restricted = await client.call_tool("prepare_singlecell_clustering", {"source_job_id": demo["id"]})
                assert restricted.is_error
            if tool == "prepare_singlecell_pseudobulk":
                assert result["summary"]["up"] >= 8 and result["summary"]["down"] >= 8
            if tool == "prepare_spatial_expression":
                with ZipFile(store.artifact(demo["id"], artifact)) as archive:
                    rows = list(csv.DictReader(archive.read("spatial-genes.csv").decode().splitlines()))
                    assert {row["section"] for row in rows} == {"S01", "S02"}
                    assert "spatial-permutations.csv" not in archive.namelist()
                    patterns = [row for row in rows if row["gene_symbol"] in ("DEMO_X", "DEMO_Y")]
                    assert len(patterns) == 4 and all(float(row["moran_i"]) > .5 and float(row["fdr_bh"]) < .05 for row in patterns)
            if tool == "prepare_spatial_region_comparison":
                with ZipFile(store.artifact(demo["id"], artifact)) as archive:
                    donor = next(csv.DictReader(archive.read("donor-regions.tsv").decode().splitlines(), delimiter="\t"))
                    assert donor["sample_id"] == "D01_reference" and donor["sections"] == "2"
                    stats = {row["feature_id"]: row for row in csv.DictReader(archive.read("differential.csv").decode().splitlines())}
                    assert stats["ENSG00000000001"]["status"] == "up" and stats["ENSG00000000011"]["status"] == "down"
        for mode, tests in (("ora", 24), ("prerank", 12)):
            demo = (await client.call_tool("prepare_pathway_enrichment", {"analysis": mode})).structured_content
            args = {"job_id": demo["id"]}
            started = await client.call_tool("submit_teaching_analysis", args)
            assert not started.is_error, started
            await asyncio.to_thread(wait_for_completed, store, started.structured_content)
            result = (await client.call_tool("get_job", args)).structured_content
            assert result["summary"]["analysis"] == mode and result["summary"]["terms_tested"] == tests, result
            assert "pathways.zip" in {item["name"] for item in result["artifacts"]}, result
        restricted = await client.call_tool("prepare_pathway_enrichment", {
            "analysis": "prerank", "table": "gene_id\tscore\nTP53\t1\n"})
        assert restricted.is_error
        demo = (await client.call_tool("prepare_singlecell_qc_demo")).structured_content
        args = {"job_id": demo["id"]}
        started = await client.call_tool("submit_teaching_analysis", args)
        assert not started.is_error, started
        await asyncio.to_thread(wait_for_completed, store, started.structured_content, 180)
        result = (await client.call_tool("get_job", args)).structured_content
        assert result["summary"] == {"compute_host": socket.gethostname(), "retained": 117, "cells": 120,
                                     "genes": 48, "samples": 2, "mt_genes": 1}, result
        with ZipFile(store.artifact(demo["id"], "singlecell.zip")) as archive:
            record = json.loads(archive.read("run.json"))
            assert record["embedding"]["status"] == "computed", record["embedding"]
            coords = list(csv.DictReader(archive.read("cell-umap.csv").decode().splitlines()))
            assert len(coords) == 117 and set(coords[0]) == {"cell_index", "sample_id", "umap_1", "umap_2"}
        return float(forward["DEMO_001"]["log2FoldChange"])


def check_pdb_dcd(store, root):
    import MDAnalysis as mda
    import numpy as np

    topology = root / "test.pdb"
    trajectory = root / "test.dcd"
    topology.write_text(
        "ATOM      1  C1  UNK A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      2  C2  UNK A   1       1.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      3  C3  UNK A   1       0.000   1.000   0.000  1.00  0.00           C\n"
        "END\n", encoding="ascii",
    )
    universe = mda.Universe(str(topology))
    with universe.trajectory:
        coordinates = universe.atoms.positions.copy()
        universe.dimensions = np.array([15., 15., 15., 90., 90., 90.])
        with mda.Writer(str(trajectory), n_atoms=3) as writer:
            writer.write(universe.atoms)
            universe.atoms.positions = coordinates + [3, 2, 1]
            writer.write(universe.atoms)
            universe.atoms.positions = coordinates * 2
            writer.write(universe.atoms)
    pdb, dcd = topology.read_bytes(), trajectory.read_bytes()
    plan = store.create("分析这条已有轨迹", topology=pdb, trajectory=dcd)
    assert plan["status"] == "pending", plan
    rows, metadata = run_and_inspect(store, store.submit(plan["id"]), expected_frames=3, expected_atoms=3)
    assert abs(float(rows[1]["rmsd_angstrom"])) < 1e-6, rows[1]
    assert abs(float(rows[2]["rmsd_angstrom"]) - 2 / 3) < 1e-6, rows[2]
    assert abs(float(rows[2]["geometric_radius_angstrom"]) - 4 / 3) < 1e-6, rows[2]
    assert metadata["input_sha256"] == {"pdb": hashlib.sha256(pdb).hexdigest(), "dcd": hashlib.sha256(dcd).hexdigest()}


def check_uploaded_counts(store, positive_effect):
    from bioagent_skills.differential import demo_inputs
    from bioagent_skills import geo_import
    from bioagent_skills.webapp import make_server

    disposable_token = "test-token-for-ephemeral-ci-workbench"
    with make_server(0, store, compute_host=True, access_token=disposable_token) as server:
        thread = Thread(target=server.serve_forever, kwargs={"poll_interval": .02}, daemon=True)
        thread.start()
        credentials = base64.b64encode(f"bioagent:{disposable_token}".encode()).decode("ascii")
        headers = {"Authorization": f"Basic {credentials}", "Origin": server.origin,
                   "X-BioAgent-CSRF": server.csrf_token, "Content-Type": "application/json"}

        def request(method, path, payload=None, *, expected=(200, 201)):
            connection = HTTPConnection("127.0.0.1", server.server_port, timeout=5)
            try:
                connection.request(method, path, body=None if payload is None else json.dumps(payload), headers=headers)
                response = connection.getresponse()
                data = response.read()
                assert response.status in expected, (response.status, data[:1000])
                return data
            finally:
                connection.close()

        try:
            matrix = b"feature_id\tA\tB\tC\tD\ng1\t1\t0\t2\t5\ng2\t5\t0\t2\t1\n"
            plan = json.loads(request("POST", "/api/jobs", {
                "workflow": "expression-matrix-qc", "request": "质控这份表达计数矩阵",
                "matrix": base64.b64encode(matrix).decode("ascii"),
            }))
            assert plan["plan"]["input_mode"] == "counts-tsv", plan
            path = f"/api/jobs/{plan['id']}"
            wait_for_completed(store, json.loads(request("POST", path + "/submit", {})))
            files = path + "/artifacts/"
            metadata = json.loads(request("GET", files + "run.json"))
            assert metadata["input_sha256"] == hashlib.sha256(matrix).hexdigest(), metadata
            assert metadata["summary"] == {"samples": 4, "features": 2, "lowest_library_total": 0,
                                           "highest_library_total": 6, "zero_depth_samples": 1}, metadata
            rows = list(csv.DictReader(request("GET", files + "metrics.csv").decode().splitlines()))
            assert [int(row["library_total"]) for row in rows] == [6, 0, 4, 6], rows
            assert [float(row["zero_fraction"]) for row in rows] == [0., 1., 0., 0.], rows
            corr = {row["sample"]: row for row in csv.DictReader(request("GET", files + "similarity.csv").decode().splitlines())}
            assert abs(float(corr["A"]["D"]) + 1.0) < 1e-7 and corr["A"]["B"] == corr["A"]["C"] == "NA", corr
            assert request("GET", files + "plot.png").startswith(b"\x89PNG\r\n\x1a\n")
            assert "表达计数矩阵质控报告" in request("GET", files + "report.html").decode()

            counts, groups = demo_inputs(human_ids=True)
            plan = json.loads(request("POST", "/api/jobs", {
                "workflow": "bulk-rnaseq-de", "request": "进行差异表达分析",
                "matrix": base64.b64encode(counts).decode("ascii"), "groups": base64.b64encode(groups).decode("ascii"),
                "comparison": "control", "reference": "treatment",
            }))
            contrast = plan["plan"]["contrast"]
            assert (contrast["comparison"], contrast["reference"]) == ("control", "treatment"), plan
            path = f"/api/jobs/{plan['id']}"
            wait_for_completed(store, json.loads(request("POST", path + "/submit", {})))
            files = path + "/artifacts/"
            metadata = json.loads(request("GET", files + "run.json"))
            assert metadata["contrast"] == contrast, metadata
            from bioagent_skills.mcp_server import read_job_summary
            brief = read_job_summary(store, plan["id"], "bulk-rnaseq-de", "bulk-tsv")
            assert (brief["comparison"], brief["reference"]) == ("control", "treatment")
            assert brief["independent_filtered"] == metadata["summary"]["independent_filtered"]
            assert "independent_filtered" in request("GET", files + "report.html").decode()
            assert metadata["input_sha256"]["groups"] == hashlib.sha256(groups).hexdigest(), metadata
            reverse = {row["feature_id"]: row for row in csv.DictReader(request("GET", files + "differential.csv").decode().splitlines())}
            assert reverse["ENSG00000000001"]["status"] == "down", reverse["ENSG00000000001"]
            assert float(reverse["ENSG00000000001"]["log2FoldChange_shrunk"]) < 0
            assert abs(float(reverse["ENSG00000000001"]["log2FoldChange"]) + positive_effect) < 1e-6, reverse["ENSG00000000001"]
            assert request("GET", files + "plot.png").startswith(b"\x89PNG\r\n\x1a\n")
            check_adjusted_de(store, request, counts, groups)

            measurements = b"Group\tSignal\nBaseline\t1\nBaseline\t4\nControl\t2\nControl\tNA\n"
            for chart in ("box", "histogram"):
                plan = json.loads(request("POST", "/api/jobs", {
                    "workflow": "scientific-table-plot", "request": "Draw these observations",
                    "table": base64.b64encode(measurements).decode("ascii"),
                    "plot": {"format": "tsv", "chart": chart, "missing": "skip", "title": "Signal <baseline>",
                             **({"x": "Group", "y": "Signal"} if chart == "box" else {"x": "Signal"})},
                }))
                assert plan["plan"]["input_mode"] == "table", plan
                path = f"/api/jobs/{plan['id']}"
                wait_for_completed(store, json.loads(request("POST", path + "/submit", {})))
                files = path + "/artifacts/"
                metadata = json.loads(request("GET", files + "run.json"))
                assert metadata["input_sha256"] == hashlib.sha256(measurements).hexdigest(), metadata
                assert metadata["summary"] == {"observations": 3, "skipped": 1, "groups": 2 if chart == "box" else 1}, metadata
                if chart == "histogram":
                    assert sum(metadata["render"]["bin_counts"]) == 3, metadata
                else:
                    assert [group["observations"] for group in metadata["group_sizes"]] == [2, 1], metadata
                assert request("GET", files + "figure.pdf").startswith(b"%PDF-")
                svg = request("GET", files + "figure.svg")
                assert b"<text " in svg and b"Signal &lt;baseline&gt;" in svg, svg[:300]
                assert b"Signal &lt;baseline&gt;" in request("GET", files + "report.html")

            source_id = check_singlecell_upload(store, request)
            check_clustering_upload(store, request, source_id)
            check_pseudobulk_upload(store, request)
            check_proteomics_upload(store, request)
            check_proteomics_differential_upload(store, request)
            check_metabolomics_upload(store, request)
            check_metabolomics_differential_upload(store, request)
            check_microbiome_upload(store, request)
            check_multiomics_upload(store, request)
            check_methylation_upload(store, request)
            check_splicing_upload(store, request)
            check_atac_upload(store, request)
            check_vcf_overview_upload(store, request)
            check_peak_annotation_upload(store, request)
            check_pathway_upload(store, request)
            source = json.loads(request("POST", "/api/jobs", {"workflow": "geo-expression-import",
                                "request": "Import fixture", "geo": {"accession": "GSE999999999", "study_preview": True}}))
            # Keep the GEO response deterministic while exercising the normal browser routes and the report worker.
            with patch.object(store, "_launch"), patch.object(geo_import, "download", return_value=gzip.compress(geo_import.DEMO)):
                queued = json.loads(request("POST", f"/api/jobs/{source['id']}/submit", {}))
                store._run_worker(queued["id"])
            path = f"/api/jobs/{source['id']}/study"
            preview = json.loads(request("GET", path))
            assert preview["features"] == 3, preview
            ids = [sample["id"] for sample in preview["samples"]]
            study = json.loads(request("POST", path, {"mode": "descriptive", "reference": ids[:1],
                                                      "comparison": ids[1:], "independent": False}))
            wait_for_completed(store, study)
            raw = request("GET", f"/api/jobs/{study['id']}/artifacts/study.zip")
            with ZipFile(BytesIO(raw)) as archive:
                record = json.loads(archive.read("run.json"))
                assert record["study"]["parent_id"] == source["id"], record
                table = list(csv.DictReader(archive.read("statistics.csv").decode().splitlines()))
                assert "pvalue" not in table[0] and float(table[0]["mean_difference"]) == 1.75, table[0]
                diagnostics = record["diagnostics"]
                assert diagnostics["transform"] == "series-matrix-values" and diagnostics["missing_features"] == 1, diagnostics
                assert diagnostics["heatmap_features"] == 2 and diagnostics["pca_features"] == 2, diagnostics
                variance = diagnostics["pca_explained_variance_ratio"]
                assert len(variance) == 2 and variance[0] > variance[1] > 0 and abs(sum(variance) - 1) < 1e-12, variance
                scores = list(csv.DictReader(archive.read("pca.csv").decode().splitlines()))
                assert {row["sample_id"]: row["group"] for row in scores} == {ids[0]: "reference", ids[1]: "comparison", ids[2]: "comparison"}
                heatmap = list(csv.reader(archive.read("heatmap.tsv").decode().splitlines(), delimiter="\t"))
                assert sorted(heatmap[0][1:]) == sorted(ids), heatmap
                assert {row[0] for row in heatmap[1:]} == {"probe_01", "probe_03"}, heatmap
                assert all(abs(sum(map(float, row[1:]))) < 1e-12 for row in heatmap[1:]), heatmap
                for name in ("pca", "heatmap"):
                    assert archive.read(f"{name}.png").startswith(b"\x89PNG\r\n\x1a\n")
                    assert b"<svg" in archive.read(f"{name}.svg")
        finally:
            server.shutdown()
            thread.join(timeout=3)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compute-host", required=True, action="store_true")
    parser.parse_args()
    with TemporaryDirectory(prefix="bioagent-trajectory-check-") as directory:
        root = Path(directory)
        store = SmokeJobStore(root / "jobs")
        positive_effect = asyncio.run(check_demo(store))
        check_pdb_dcd(store, root)
        check_uploaded_counts(store, positive_effect)
        check_raw_geo_report(root)
    print("All workflow smoke tests passed, including GEO reports and annotated raw-count replay.")


def check_adjusted_de(store, request, counts, groups):
    header, *rows = groups.decode().splitlines()
    batches = ["B1", "B2", "B1", "B2", "B2", "B1", "B1", "B2"]
    for paired in (False, True):
        terms = ["pair_id", "batch"] if paired else ["batch"]
        matrix = ["\t".join([header, *terms])]
        for index, (row, batch) in enumerate(zip(rows, batches)):
            info = [f"P{index % 4 + 1}", batch] if paired else [batch]
            matrix.append("\t".join([row, *info]))
        plan = json.loads(request("POST", "/api/jobs", {
            "workflow": "bulk-rnaseq-de", "request": "Fit bulk RNA-seq differential expression",
            "matrix": base64.b64encode(counts).decode(), "groups": base64.b64encode("\n".join(matrix).encode()).decode(),
            "comparison": "control" if paired else "treatment", "reference": "treatment" if paired else "control",
        }))
        assert plan["plan"]["design"]["rank"] == (6 if paired else 3), plan
        base = f"/api/jobs/{plan['id']}"
        wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
        output = base + "/artifacts/"
        record = json.loads(request("GET", output + "run.json"))
        model = record["model"]
        assert model["formula"] == "~" + " + ".join([*terms, "condition"]), model
        assert model["rank"] == len(model["design_columns"]) and model["n_pairs"] == (4 if paired else 0), model
        assert model["contrast_vector"] == [0.0] * (model["rank"] - 1) + [1.0], model
        assert [row["design_row"][-1] for row in model["samples"]] == ([1, 1, 1, 1, 0, 0, 0, 0] if paired else
                                                                      [0, 0, 0, 0, 1, 1, 1, 1]), model
        records = {row["feature_id"]: row for row in csv.DictReader(request("GET", output + "differential.csv").decode().splitlines())}
        assert records["ENSG00000000001"]["status"] == ("down" if paired else "up"), records["ENSG00000000001"]
        assert model["formula"] in request("GET", output + "report.html").decode()


def check_metabolomics_upload(store, request):
    from bioagent_skills import metabolomics

    table = metabolomics.DEMO
    sample_metadata = metabolomics.DEMO_METADATA
    # Isolate one QC and one study injection in a second batch and reset the order.
    sample_metadata = sample_metadata.replace(b"S2\tstudy\tB01\t5", b"S2\tstudy\tB02\t1")
    sample_metadata = sample_metadata.replace(b"QC4\tpooled_qc\tB01\t7", b"QC4\tpooled_qc\tB02\t2")
    plan = json.loads(request("POST", "/api/jobs", {
        "workflow": "metabolomics-peak-qc", "request": "Inspect pooled QC",
        "table": base64.b64encode(table).decode(), "injections": base64.b64encode(sample_metadata).decode(),
    }))
    base = f"/api/jobs/{plan['id']}"
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    with ZipFile(BytesIO(request("GET", base + "/artifacts/metabolomics.zip"))) as archive:
        assert archive.testzip() is None and "figure.svg" in archive.namelist()
        record = json.loads(archive.read("run.json"))
        assert record["summary"] == {"features": 4, "samples": 7, "batches": 2, "pooled_qc": 4}
        assert record["source_sha256"]["injections"] == hashlib.sha256(sample_metadata).hexdigest()
        rows = {(row["batch"], row["feature_id"]): row for row in csv.DictReader(archive.read("feature-qc.csv").decode().splitlines())}
        assert rows["B01", "F01"]["status"] == "within_thresholds" and float(rows["B01", "F01"]["qc_rsd_percent"]) == 0
        assert rows["B01", "F02"]["status"] == "high_qc_rsd"
        assert rows["B01", "F03"]["status"] == "low_qc_detection" and rows["B01", "F03"]["qc_rsd_percent"] == ""
        assert rows["B02", "F01"]["status"] == "insufficient_qc"
        samples = list(csv.DictReader(archive.read("sample-qc.csv").decode().splitlines()))
        assert samples[-1]["sample_id"] == "QC4" and samples[-1]["median_log2_qc_deviation"] == ""
        assert request("GET", base + "/artifacts/sample-qc.csv") == archive.read("sample-qc.csv")


def check_pathway_upload(store, request):
    from mcp import Client
    from bioagent_skills import pathways
    from bioagent_skills.mcp_server import build_server

    async def pathway_summary(job_id):
        async with Client(build_server(store)) as client:
            result = await client.call_tool("get_job", {"job_id": job_id})
            assert not result.is_error, result
            return result.structured_content["summary"]

    payload = {"workflow": pathways.WORKFLOW_ID, "request": "Check pathway enrichment"}
    assert pathways.TITLE in request("GET", "/").decode()
    for mode in ("ora", "prerank"):
        data = pathways._demo_table(mode)
        if mode == "prerank":
            data = data.split(b"\n", 1)[1]  # A conventional headerless RNK file.
        prepared = json.loads(request("POST", "/api/jobs", {
            **payload, "table": base64.b64encode(data).decode("ascii"), "pathways": {"analysis": mode}}))
        assert prepared["status"] == "pending" and prepared["plan"]["input_mode"] != "demo"
        base = f"/api/jobs/{prepared['id']}"
        with patch.object(store, "_launch"), patch.object(pathways, "load_pathway_reference",
                                                          return_value=(pathways.DEMO_TERMS, "test-reference")):
            queued = json.loads(request("POST", base + "/submit", {}))
            store._run_worker(queued["id"])
        job = store.get(queued["id"])
        assert job["status"] == "completed", job
        with ZipFile(BytesIO(request("GET", base + "/artifacts/pathways.zip"))) as archive:
            assert archive.testzip() is None and b"<text " in archive.read("figure.svg")
            record = json.loads(archive.read("run.json"))
            assert record["input_sha256"] == hashlib.sha256(data).hexdigest()
            assert record["summary"]["eligible_genes"] == 80
            assert asyncio.run(pathway_summary(job["id"])) == {"compute_host": socket.gethostname(), **record["summary"]}
            rows = list(csv.DictReader(archive.read("enrichment.csv").decode().splitlines()))
            if mode == "ora":
                up = next(row for row in rows if row["term_id"] == "GO:9000001" and row["direction"] == "up")
                assert up["hits"] == "12" and up["background_size"] == "80" and float(up["fdr_bh"]) < 0.05
                assert "enrichment-background.tsv" in archive.namelist()
            else:
                scores = {row["term_id"]: float(row["nes"]) for row in rows}
                assert scores["GO:9000001"] > 0 > scores["GO:9000003"]
                assert "ranking.tsv" in archive.namelist()
            assert archive.read("enrichment.csv") == request("GET", base + "/artifacts/enrichment.csv")

    request("POST", "/api/jobs", {**payload, "pathways": {"analysis": "prerank", "gene_fdr": .05}}, expected=(400,))
    duplicated = b"gene_id\tscore\n10\t-1\n10\t0\n"
    job = store.create("Duplicate ranking", workflow_id=pathways.WORKFLOW_ID, table=duplicated,
                       pathway_options={"analysis": "prerank"})
    store.submit(job["id"])
    assert store.worker_exited[job["id"]].wait(30)
    failed = store.get(job["id"])
    assert failed["status"] == "failed" and "重复" in failed["message"]


def check_atac_upload(store, request):
    from bioagent_skills import atac

    payload = {"workflow": atac.WORKFLOW_ID, "request": "Inspect scATAC-seq QC"}
    demo = atac.DEMO.replace(b"B01\tLibB", b"A01\tLibB")
    generic = {**payload, "table": base64.b64encode(demo).decode(), "atac": atac.DEMO_THRESHOLDS}
    native = (b"barcode,passed_filters,peak_region_fragments,is_cell_barcode,TSS_fragments\n"
              b"C1,1000,200,1,100\nC2,2000,1000,1,200\nNO_BARCODE,10000,0,0,0\n")
    upload_native = {**payload, "table": base64.b64encode(native).decode()}
    request("POST", "/api/jobs", {**upload_native, "atac": {"min_tss": 1}}, expected=(400,))
    request("POST", "/api/jobs", {**generic, "atac": {"min_frip": 20}}, expected=(400,))
    assert atac.TITLE in request("GET", "/").decode()
    for data, mode in ((generic, "metrics-table"), (upload_native, "cellranger-csv")):
        plan = json.loads(request("POST", "/api/jobs", data))
        assert plan["plan"]["input_mode"] == mode
        base = f"/api/jobs/{plan['id']}"
        wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
        with ZipFile(BytesIO(request("GET", base + "/artifacts/scatac.zip"))) as archive:
            assert archive.testzip() is None and b"<text " in archive.read("figure.svg")
            summary = json.loads(archive.read("run.json"))["summary"]
            rows = {(row["sample_id"], row["barcode"]): row for row in
                    csv.DictReader(archive.read("cell-qc.csv").decode().splitlines())}
            if mode == "metrics-table":
                assert summary["samples"] == 2 and summary["pass"] == 3 and summary["unavailable"] == 2
                assert rows["LibA", "A03"]["status"] == "pass"
                assert rows["LibA", "A04"]["missing_requested"] == "tss_enrichment"
                assert rows["LibB", "B02"]["status"] == "fail" and rows["LibB", "B02"]["missing_requested"] == "tss_enrichment"
            else:
                assert summary["cells"] == 2 and summary["ignored_noncells"] == 1 and summary["unfiltered"] == 2
                assert summary["cells_with_tss"] == 0 and rows["Library1", "C1"]["tss_enrichment"] == ""
                assert float(rows["Library1", "C1"]["frip"]) == .2
            assert request("GET", base + "/artifacts/cell-qc.csv") == archive.read("cell-qc.csv")


def check_splicing_upload(store, request):
    from bioagent_skills import splicing

    def encode(value):
        return base64.b64encode(value).decode("ascii")

    psi = (b"event_id\tA1\tA2\tB1\tB2\ne1\t0\t.1\t.8\t.9\ne2\t.2\t.3\tNA\t0\n"
           b"e3\t1\t.9\t.7\tNA\ne4\t.4\t.5\tNA\tNA\ne5\tNA\t.6\t.3\tNA\n")
    groups = b"sample_id\tgroup\nB2\tB\nA1\tA\nA2\tA\nB1\tB\n"
    payload = {"workflow": splicing.WORKFLOW_ID, "request": "Inspect splicing QC"}
    generic = {**payload, "table": encode(psi), "groups": encode(groups)}
    request("POST", "/api/jobs", {**generic, "min_support": 10}, expected=(400,))
    request("POST", "/api/jobs", {**generic, "groups": encode(groups.replace(b"B2\tB", b"B5\tB"))}, expected=(400,))
    assert splicing.TITLE in request("GET", "/").decode()
    plan = json.loads(request("POST", "/api/jobs", generic))
    assert plan["plan"]["input_mode"] == "psi-tsv"
    base = f"/api/jobs/{plan['id']}"
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    with ZipFile(BytesIO(request("GET", base + "/artifacts/splicing.zip"))) as archive:
        assert archive.testzip() is None and b"<text " in archive.read("figure.svg")
        record = json.loads(archive.read("run.json"))
        assert record["summary"]["usable_psi"] == 14 and record["summary"]["low_support_psi"] is None
        assert record["source_sha256"]["groups"] == hashlib.sha256(groups).hexdigest()
        pairs = {(row["sample_1"], row["sample_2"]): row for row in
                 csv.DictReader(archive.read("sample-concordance.csv").decode().splitlines())}
        within = pairs["A1", "A2"]
        assert within["relationship"] == "within_group" and within["shared_usable_events"] == "4"
        assert abs(float(within["median_absolute_delta_psi"]) - .1) < 1e-10
        assert pairs["B1", "B2"]["shared_usable_events"] == "1" and pairs["B1", "B2"]["median_absolute_delta_psi"] == ""

    native = {**payload, "table": encode(splicing.DEMO), "min_support": 0}
    plan = json.loads(request("POST", "/api/jobs", native))
    assert plan["plan"]["input_mode"] == "rmats" and plan["plan"]["min_support"] == 0
    base = f"/api/jobs/{plan['id']}"
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    record = json.loads(request("GET", base + "/artifacts/run.json"))
    assert record["summary"]["usable_psi"] == 19 and record["summary"]["low_support_psi"] == 0

    malformed = splicing.DEMO.replace(b"\tNA,.3\t.4,.4", b"\tNA\t.4,.4")
    job = store.create("Truncated rMATS replicate list", workflow_id=splicing.WORKFLOW_ID, table=malformed)
    store.submit(job["id"])
    assert store.worker_exited[job["id"]].wait(30)
    failed = store.get(job["id"])
    assert failed["status"] == "failed" and "样本数一致" in failed["message"] and not failed["artifacts"]


def check_methylation_upload(store, request):
    from bioagent_skills import methylation

    def encode(value):
        return base64.b64encode(value).decode("ascii")

    payload = {"workflow": methylation.WORKFLOW_ID, "request": "Inspect beta and detection QC",
               "table": encode(methylation.DEMO)}
    detection_upload = {**payload, "detection": encode(methylation.DEMO_DETECTION)}
    assert methylation.TITLE in request("GET", "/").decode()
    request("POST", "/api/jobs", {**detection_upload, "detection": encode(
        methylation.DEMO_DETECTION.replace(b"S3\tS1", b"S4\tS1"))}, expected=(400,))
    request("POST", "/api/jobs", {key: value for key, value in detection_upload.items() if key != "table"},
            expected=(400,))
    for data in (detection_upload, payload):
        plan = json.loads(request("POST", "/api/jobs", data))
        base = f"/api/jobs/{plan['id']}"
        wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
        with ZipFile(BytesIO(request("GET", base + "/artifacts/methylation.zip"))) as archive:
            assert archive.testzip() is None and b"<text " in archive.read("figure.svg")
            metadata = json.loads(archive.read("run.json"))
            assert metadata["source_sha256"]["beta"] == hashlib.sha256(methylation.DEMO).hexdigest()
            sample_rows = {row["sample_id"]: row for row in csv.DictReader(archive.read("sample-qc.csv").decode().splitlines())}
            probe_rows = {row["probe_id"]: row for row in csv.DictReader(archive.read("probe-qc.csv").decode().splitlines())}
            assert sample_rows["S1"]["beta_observed"] == "4" and sample_rows["S2"]["beta_missing_fraction"] == "0.25"
            assert probe_rows["cg00000001"]["beta_usable"] == "3"
            if "detection" in data:
                assert metadata["summary"]["beta_usable"] == 8
                assert sample_rows["S1"]["detection_failure_fraction"] == "0.25"
                assert sample_rows["S3"]["detection_missing"] == "1"
                assert sample_rows["S3"]["detection_failure_fraction"] == str(1 / 3)
                assert probe_rows["cg00000004"]["detection_failed"] == "0"
                assert probe_rows["cg00000002"]["detection_failed"] == "2"
            else:
                assert metadata["summary"]["beta_usable"] == 11 and metadata["summary"]["has_detection"] is False
                assert all(row["detection_failure_fraction"] == "" for row in sample_rows.values())

    bad = methylation.DEMO_DETECTION.replace(b"cg00000004", b"cg00000040")
    plan = store.create("Different probe identifiers", workflow_id=methylation.WORKFLOW_ID,
                        table=methylation.DEMO, detection=bad)
    job_id = plan["id"]
    store.submit(job_id)
    assert store.worker_exited[job_id].wait(30)
    job = store.get(job_id)
    assert job["status"] == "failed" and "探针编号" in job["message"] and not job["artifacts"]


def check_proteomics_upload(store, request):
    data = b"protein_id\tA1\tA2\tB1\nP01\t0\t1\t-2\nP02\t1\t2\t1\nP03\t3\t4\t3\nP04\tNA\t5\tNA\n"
    plan = json.loads(request("POST", "/api/jobs", {
        "workflow": "human-proteomics-qc", "request": "Inspect abundance data",
        "table": base64.b64encode(data).decode(), "scale": "log2",
    }))
    base = f"/api/jobs/{plan['id']}"
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    with ZipFile(BytesIO(request("GET", base + "/artifacts/proteomics.zip"))) as archive:
        assert archive.testzip() is None and "figure.svg" in archive.namelist()
        record = json.loads(archive.read("run.json"))
        assert record["zero_is_missing"] is False and record["summary"]["complete_proteins"] == 3
        assert record["pca"]["used_proteins"] == 3 and "pca.csv" in archive.namelist()
        assert record["source_sha256"]["protein"] == hashlib.sha256(data).hexdigest()
        rows = list(csv.DictReader(archive.read("sample-qc.csv").decode().splitlines()))
        assert [row["observed_proteins"] for row in rows] == ["3", "4", "3"], rows
        overlap = list(csv.DictReader(archive.read("shared-proteins.csv").decode().splitlines()))
        assert overlap[0]["B1"] == "3" and overlap[1]["A2"] == "4", overlap


def check_proteomics_differential_upload(store, request):
    from math import isclose

    from mcp import Client
    from scipy.stats import false_discovery_control, ttest_ind, ttest_rel

    from bioagent_skills import proteomics_differential as workflow
    from bioagent_skills.mcp_server import build_server

    assert workflow.TITLE in request("GET", "/").decode()
    def encode(data):
        return base64.b64encode(data).decode()

    table = encode(workflow.DEMO)
    design = {"comparison": "treatment", "reference": "control"}
    groups = "\n".join("\t".join(line.split("\t")[:2]) for line in workflow.DEMO_GROUPS.decode().splitlines())
    payload = {"workflow": workflow.WORKFLOW_ID, "request": "Compare protein abundance", "scale": "log2",
               "table": table, "groups": encode(groups.encode()), **design}
    for bad in (-1, 11, True, None, "0.5"):
        request("POST", "/api/jobs", {**payload, "min_abs_log2fc": bad}, expected=(400,))
    prespecified = json.loads(request("POST", "/api/jobs", {**payload, "min_abs_log2fc": 1.0}))
    assert prespecified["plan"]["contrast"]["min_abs_log2fc"] == 1
    for options in ({"limma_treat": True}, {"limma_treat": "true", "min_abs_log2fc": 1},
                    {"limma_treat": True, "min_abs_log2fc": .5, "groups": encode(workflow.DEMO_GROUPS)}):
        request("POST", "/api/jobs", {**payload, **options}, expected=(400,))
    opt_in = json.loads(request("POST", "/api/jobs", {**payload, "limma_treat": True, "min_abs_log2fc": .5}))
    assert opt_in["plan"]["contrast"]["limma_treat"] is True
    for options in ({"moderated_primary": "yes"},
                    {"moderated_primary": True, "limma_treat": True, "min_abs_log2fc": .5}):
        request("POST", "/api/jobs", {**payload, **options}, expected=(400,))
    primary = json.loads(request("POST", "/api/jobs", {**payload, "moderated_primary": True}))
    assert primary["plan"]["contrast"]["model"] == "limma_independent"
    request("POST", "/api/jobs", {**payload, "groups": encode(b"sample_id\tgroup\nA1\tcontrol\n")}, expected=(400,))
    bad_pairs = workflow.DEMO_GROUPS.replace(b"B2\ttreatment\tD2", b"B2\ttreatment\tD1")
    request("POST", "/api/jobs", {**payload, "groups": encode(bad_pairs)}, expected=(400,))
    request("POST", "/api/jobs", {**payload, "groups": encode(workflow.DEMO_GROUPS.replace(b"pair_id", b"batch"))}, expected=(400,))
    submitted = json.loads(request("POST", "/api/jobs", payload))
    assert submitted["plan"]["contrast"]["model"] == "welch"
    base = f"/api/jobs/{submitted['id']}"
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    rows = {row["protein_id"]: row for row in csv.DictReader(
        request("GET", base + "/artifacts/protein-differential.csv").decode().splitlines())}
    expected = ttest_ind([7, 9.1, 9.2, 10], [0, 1, 2, 3], equal_var=False)
    assert isclose(float(rows["P_UP"]["p_value"]), expected.pvalue)
    assert isclose(float(rows["P_UP"]["ci95_lower"]), expected.confidence_interval().low)
    assert rows["P_UP"]["n_reference_observed"] == "4"
    assert rows["P_FEW_PAIRS"]["status"] == "tested" and rows["P_FEW_PAIRS"]["n_complete_pairs"] == ""
    assert rows["P_CONSTANT"]["status"] == "zero_variance" and rows["P_CONSTANT"]["p_value"] == ""
    tested = [row for row in rows.values() if row["status"] == "tested"]
    assert all(isclose(float(row["fdr_bh"]), q) for row, q in zip(
        tested, false_discovery_control([float(row["p_value"]) for row in tested])))

    qc = json.loads(request("POST", "/api/jobs", {"workflow": "human-proteomics-qc", "request": "QC",
                                                 "scale": "log2", "table": table}))
    wait_for_completed(store, json.loads(request("POST", f"/api/jobs/{qc['id']}/submit", {})))

    async def call(tool, args, *, teaching=False, error=False):
        async with Client(build_server(store, allow_teaching_submit=teaching)) as client:
            result = await client.call_tool(tool, args)
            assert result.is_error == error, result
            return result.structured_content

    args = {"source_job_id": qc["id"], "groups_tsv": workflow.DEMO_GROUPS.decode(), **design}
    asyncio.run(call("prepare_proteomics_differential", args, teaching=True, error=True))
    asyncio.run(call("prepare_proteomics_differential", {**args, "limma_treat": True, "min_abs_log2fc": .5}, error=True))
    optional = asyncio.run(call("prepare_proteomics_differential", {**args, "groups_tsv": groups,
                               "limma_treat": True, "min_abs_log2fc": .5}))
    assert optional["plan"]["contrast"]["limma_treat"] and optional["status"] == "pending"
    asyncio.run(call("prepare_proteomics_differential", {"moderated_primary": True}, error=True))
    asyncio.run(call("prepare_proteomics_differential", {**args, "moderated_primary": True,
                                                          "limma_treat": True, "min_abs_log2fc": .5}, error=True))
    primary = asyncio.run(call("prepare_proteomics_differential", {**args, "moderated_primary": True}))
    assert primary["plan"]["contrast"]["model"] == "limma_paired" and primary["status"] == "pending"
    child = asyncio.run(call("prepare_proteomics_differential", {**args, "min_abs_log2fc": .5}))
    assert child["status"] == "pending" and child["plan"]["source_job_id"] == qc["id"]
    assert child["plan"]["scale"] == "log2" and child["plan"]["contrast"]["pairs"] == 4
    base = f"/api/jobs/{child['id']}"
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    result = asyncio.run(call("get_job", {"job_id": child["id"]}))
    assert result["summary"]["model"] == "paired" and result["summary"]["tested"] == 4
    assert result["summary"]["min_abs_log2fc"] == .5 and result["summary"]["exclusions"]["too_few_pairs"] == 1
    assert result["summary"]["min_detection_fraction"] == .5
    assert result["summary"]["review"]["ranking"] == "ci95_distance_from_zero"
    with ZipFile(BytesIO(request("GET", base + "/artifacts/proteomics-differential.zip"))) as archive:
        assert archive.testzip() is None and {"sample-design.csv", "figure.svg"} <= set(archive.namelist())
        record = json.loads(archive.read("run.json"))
        assert record["source_job_id"] == qc["id"] and not record["imputation"]
        assert record["source_sha256"]["protein"] == hashlib.sha256(workflow.DEMO).hexdigest()
        rows = {row["protein_id"]: row for row in csv.DictReader(archive.read("protein-differential.csv").decode().splitlines())}
        few = rows["P_FEW_PAIRS"]
        assert (few["n_comparison_observed"], few["n_reference_observed"], few["n_complete_pairs"]) == ("3", "3", "2")
        assert few["status"] == "insufficient_observations" and few["fdr_bh"] == ""
        partial = rows["P_PARTIAL"]
        expected = ttest_rel([3.1, 4.3, 4.7], [1, 2, 2.5])
        shifted = ttest_rel([2.6, 3.8, 4.2], [1, 2, 2.5])
        assert partial["n_complete_pairs"] == "3" and isclose(float(partial["p_value"]), shifted.pvalue)
        assert isclose(float(partial["ci95_upper"]), expected.confidence_interval().high)
        assert rows["P_UP"]["direction"] == "up" and rows["P_DOWN"]["direction"] == "down"
        review = list(csv.DictReader(archive.read("protein-review.csv").decode().splitlines()))
        assert len(review) == result["summary"]["review"]["count"]
        assert all(float(row["ci95_abs_lower_bound"]) > .5 for row in review)
        assert [int(row["review_rank"]) for row in review] == list(range(1, len(review)+1))
        assert few["review_rank"] == few["ci95_abs_lower_bound"] == ""
        assert few["p_holm"] == few["holm_direction"] == ""
        strict = list(csv.DictReader(archive.read("protein-holm.csv").decode().splitlines()))
        assert result["summary"]["holm"]["tests"] == 4 and result["summary"]["holm"]["treat_hits"] == 0
        assert result["summary"]["holm"]["primary_hits"] == len(strict)
        assert all(r["method"] == "paired" and float(r["p_holm"]) <= .05 for r in strict)
        assert few["exploratory_rank"] == ""
        assert sorted(int(r["exploratory_rank"]) for r in rows.values() if r["status"] == "tested") == [1, 2, 3, 4]
    null = json.loads(request("POST", "/api/jobs", {**payload, "min_abs_log2fc": 10}))
    wait_for_completed(store, json.loads(request("POST", f"/api/jobs/{null['id']}/submit", {})))
    with ZipFile(store.artifact(null["id"], "proteomics-differential.zip")) as archive:
        assert not list(csv.DictReader(archive.read("protein-review.csv").decode().splitlines()))
        assert not list(csv.DictReader(archive.read("protein-holm.csv").decode().splitlines()))
        assert b"No proteins passed the BH threshold" in archive.read("figure.svg")


def check_metabolomics_differential_upload(store, request):
    from math import isclose, log2

    from mcp import Client
    from scipy.stats import ttest_ind

    from bioagent_skills import metabolomics, metabolomics_differential as workflow
    from bioagent_skills.mcp_server import build_server

    def encode(raw):
        return base64.b64encode(raw).decode("ascii")

    page = request("GET", "/").decode()
    assert workflow.TITLE in page and 'id="result-heatmap"' in page
    comparison = {"comparison": "treatment", "reference": "control"}
    payload = {"workflow": workflow.WORKFLOW_ID, "request": "Compare two groups of peak areas",
               "table": encode(workflow.DEMO), "groups": encode(workflow.DEMO_GROUPS), **comparison}
    unknown = workflow.DEMO_GROUPS.replace(b"C4\tcontrol", b"Unknown\tcontrol")
    request("POST", "/api/jobs", {**payload, "groups": encode(unknown)}, expected=(400,))
    created = json.loads(request("POST", "/api/jobs", payload))
    assert created["plan"]["contrast"]["excluded_columns"] == 2
    path = f"/api/jobs/{created['id']}"
    wait_for_completed(store, json.loads(request("POST", path + "/submit", {})))
    rows = {row["feature_id"]: row for row in csv.DictReader(
        request("GET", path + "/artifacts/" + workflow.RESULTS_CSV).decode().splitlines())}
    expected = ttest_ind(list(map(log2, (845, 810, 820, 790))), list(map(log2, (100, 94, 105, 98))), equal_var=False)
    assert isclose(float(rows["F_UP"]["p_value"]), expected.pvalue) and rows["F_UP"]["direction"] == "up"
    assert rows["F_DOWN"]["direction"] == "down" and rows["F_PARTIAL"]["n_comparison_observed"] == "3"
    assert rows["F_FEW"]["status"] == "insufficient_observations" and rows["F_FEW"]["fdr_bh"] == ""
    assert rows["F_CONSTANT"]["status"] == "zero_variance"
    for image in ("volcano.png", "heatmap.png"):
        assert request("GET", path + "/artifacts/" + image).startswith(b"\x89PNG\r\n")
    with ZipFile(BytesIO(request("GET", path + "/artifacts/" + workflow.OUTPUT_ZIP))) as archive:
        assert archive.testzip() is None and {"volcano.svg", "heatmap.svg", "sample-design.csv"} <= set(archive.namelist())
        record = json.loads(archive.read("run.json"))
        assert record["summary"]["tested"] == record["summary"]["heatmap_features"] == 4
        assert record["source_sha256"]["peaks"] == hashlib.sha256(workflow.DEMO).hexdigest()
        reader = csv.DictReader(archive.read("heatmap.csv").decode().splitlines())
        assert reader.fieldnames == ["feature_id", "C1", "C3", "C2", "C4", "T3", "T1", "T2", "T4"]
        heatmap = {row.pop("feature_id"): row for row in reader}
        assert len(heatmap) == 4 and heatmap["F_PARTIAL"]["T3"] == ""
        assert isclose(sum(float(number) for number in heatmap["F_PARTIAL"].values() if number), 0, abs_tol=1e-12)

    const = b"\n".join((workflow.DEMO.splitlines()[0], workflow.DEMO.splitlines()[-1])) + b"\n"
    empty = json.loads(request("POST", "/api/jobs", {**payload, "table": encode(const)}))
    empty_path = f"/api/jobs/{empty['id']}"
    wait_for_completed(store, json.loads(request("POST", empty_path + "/submit", {})))
    with ZipFile(BytesIO(request("GET", empty_path + "/artifacts/" + workflow.OUTPUT_ZIP))) as archive:
        assert len(archive.read("heatmap.csv").splitlines()) == 1 and archive.read("heatmap.png").startswith(b"\x89PNG")

    sample_names = workflow.DEMO.decode().splitlines()[0].split("\t")[1:]
    sample_types = {"QC1": "pooled_qc", "Blank1": "blank"}
    injections = "sample_id\tsample_type\tbatch\tinjection_order\n" + "".join(
        f"{sample}\t{sample_types.get(sample, 'study')}\tB01\t{i}\n" for i, sample in enumerate(sample_names, 1))
    qc = json.loads(request("POST", "/api/jobs", {"workflow": metabolomics.WORKFLOW_ID, "request": "Check QC",
                                                 "table": encode(workflow.DEMO), "injections": encode(injections.encode())}))
    wait_for_completed(store, json.loads(request("POST", f"/api/jobs/{qc['id']}/submit", {})))
    args = {"source_job_id": qc["id"], "groups_tsv": workflow.DEMO_GROUPS.decode(), **comparison}

    async def check_mcp():
        async with Client(build_server(store, allow_teaching_submit=True)) as client:
            assert (await client.call_tool("prepare_metabolomics_differential", args)).is_error
        async with Client(build_server(store)) as client:
            invalid = {**args, "groups_tsv": args["groups_tsv"] + "QC1\ttreatment\n"}
            assert (await client.call_tool("prepare_metabolomics_differential", invalid)).is_error
            child = (await client.call_tool("prepare_metabolomics_differential", args)).structured_content
            assert child["status"] == "pending" and child["plan"]["source_job_id"] == qc["id"]
            queued = json.loads(request("POST", f"/api/jobs/{child['id']}/submit", {}))
            await asyncio.to_thread(wait_for_completed, store, queued)
            result = (await client.call_tool("get_job", {"job_id": child["id"]})).structured_content
            assert result["summary"]["samples"] == 8 and result["summary"]["tested"] == 4
            assert {item["name"] for item in result["artifacts"]} == set(workflow.OUTPUTS)

    asyncio.run(check_mcp())


def check_microbiome_upload(store, request):
    from math import isclose, log

    from mcp import Client

    from bioagent_skills import microbiome
    from bioagent_skills.mcp_server import build_server

    table = (b'species_id,A1,B1,A2,B2,A3,B3\n'
             b'"Taxon\xc2\xa0A, annotated",10,0,2,0,300,0\n'
             b'Taxon-B,10,0,2,0,300,0\nTaxon-C,0,9,0,1,0,4\nTaxon-unused,0,0,0,0,0,0\n')
    groups = b"sample_id\tgroup\nB3\tB\nA3\tA\nB2\tB\nA2\tA\nB1\tB\nA1\tA\n"

    def encode(raw):
        return base64.b64encode(raw).decode("ascii")

    assert microbiome.TITLE in request("GET", "/").decode()
    payload = {"workflow": microbiome.WORKFLOW_ID, "request": "Analyze abundance table",
               "table": encode(table), "groups": encode(groups)}
    request("POST", "/api/jobs", {**payload, "groups": encode(groups.replace(b"A3\tA", b"A4\tA"))}, expected=(400,))
    request("POST", "/api/jobs", {**payload, "permanova": "true"}, expected=(400,))

    created = json.loads(request("POST", "/api/jobs", payload))
    assert created["plan"]["input_mode"] == "abundance-table" and not created["plan"]["permanova"]
    path = f"/api/jobs/{created['id']}"
    wait_for_completed(store, json.loads(request("POST", path + "/submit", {})))
    alpha = {row["sample_id"]: row for row in csv.DictReader(
        request("GET", path + "/artifacts/alpha-diversity.csv").decode().splitlines())}
    assert alpha["A1"]["observed_taxa"] == "2" and isclose(float(alpha["A1"]["shannon"]), log(2))
    assert alpha["B1"]["observed_taxa"] == "1" and float(alpha["B1"]["shannon"]) == 0
    beta = next(csv.DictReader(request("GET", path + "/artifacts/bray-curtis.csv").decode().splitlines()))
    assert beta["sample_id"] == "A1" and float(beta["A2"]) == 0 and float(beta["B1"]) == 1
    with ZipFile(BytesIO(request("GET", path + "/artifacts/microbiome.zip"))) as archive:
        assert archive.testzip() is None
        record = json.loads(archive.read("run.json"))
        assert record["summary"] == {"samples": 6, "taxa": 4, "observed_taxa": 3, "groups": 2}
        assert record["permanova"]["status"] == "descriptive" and record["permanova"]["p_value"] is None
        assert record["source_sha256"]["abundance"] == hashlib.sha256(table).hexdigest()
        assert record["pcoa"]["positive_axes"] == 1
        pcoa = list(csv.DictReader(archive.read("pcoa.csv").decode().splitlines()))
        assert all(row["axis_1"] and not row["axis_2"] for row in pcoa)
        pairs = {(row["group_a"], row["group_b"]): (int(row["sample_pairs"]), float(row["mean_bray_curtis"]))
                 for row in csv.DictReader(archive.read("group-distances.csv").decode().splitlines())}
        assert pairs == {("A", "A"): (3, 0), ("B", "B"): (3, 0), ("A", "B"): (9, 1)}
        composition = {row["taxon"]: row for row in csv.DictReader(archive.read("group-composition.csv").decode().splitlines())}
        assert float(composition["Taxon A, annotated"]["A"]) == .5
        assert archive.read("plot.png").startswith(b"\x89PNG\r\n")

    bad_table = table.replace(b"Taxon-C,0,9,0,1,0,4", b"Taxon-C,0,9,0,1,0,0")
    bad = json.loads(request("POST", "/api/jobs", {**payload, "table": encode(bad_table)}))
    request("POST", f"/api/jobs/{bad['id']}/submit", {})
    assert store.worker_exited[bad["id"]].wait(30)
    failed = store.get(bad["id"])
    assert failed["status"] == "failed" and "总丰度为零" in failed["message"] and not failed["artifacts"]

    async def check_mcp():
        args = {"abundance_table": table.decode(), "groups_table": groups.decode(), "permanova": True}
        async with Client(build_server(store, allow_teaching_submit=True)) as client:
            assert (await client.call_tool("prepare_microbiome_overview", args)).is_error
        async with Client(build_server(store)) as client:
            reply = await client.call_tool("prepare_microbiome_overview", args)
            assert not reply.is_error, reply
            planned = reply.structured_content
            assert planned["status"] == "pending" and planned["plan"]["permanova"]
            route = f"/api/jobs/{planned['id']}"
            queued = json.loads(request("POST", route + "/submit", {}))
            await asyncio.to_thread(wait_for_completed, store, queued)
            done = (await client.call_tool("get_job", {"job_id": planned["id"]})).structured_content
            summary = done["summary"]
            assert summary["permanova_status"] == "zero_within_group_distance"
            assert .04 < summary["permanova_p_value"] < .16
            assert {item["name"] for item in done["artifacts"]} == set(microbiome.OUTPUTS)

    asyncio.run(check_mcp())


def check_multiomics_upload(store, request):
    from mcp import Client

    from bioagent_skills import multiomics
    from bioagent_skills.mcp_server import build_server

    assert multiomics.TITLE in request("GET", "/").decode()
    rna = multiomics.DEMO_RNA.replace(b"\t", b",")
    proteins = multiomics.DEMO_PROTEIN

    def encode(raw):
        return base64.b64encode(raw).decode("ascii")

    payload = {"workflow": multiomics.WORKFLOW_ID, "request": "Match RNA and protein samples",
               "rna_table": encode(rna), "protein_table": encode(proteins)}
    request("POST", "/api/jobs", {**payload, "rna_table": encode(rna.replace(b"A1,A2,", b"A1,A1,"))}, expected=(400,))
    request("POST", "/api/jobs", {key: value for key, value in payload.items() if key != "protein_table"}, expected=(400,))
    created = json.loads(request("POST", "/api/jobs", payload))
    assert created["plan"]["input_mode"] == "abundance-tables" and not created["plan"]["protein_zero_is_missing"]
    path = f"/api/jobs/{created['id']}"
    wait_for_completed(store, json.loads(request("POST", path + "/submit", {})))
    files = path + "/artifacts/"
    rows = {row["gene_id"]: row for row in csv.DictReader(request("GET", files + multiomics.RESULTS_CSV).decode().splitlines())}
    assert set(rows) == {"G_UP", "G_REVERSE", "G_TIES", "G_PATCHY", "G_FEW", "G_CONSTANT"}
    assert float(rows["G_UP"]["spearman_rho"]) == 1 and float(rows["G_REVERSE"]["spearman_rho"]) == -1
    assert float(rows["G_TIES"]["spearman_rho"]) == 1 and int(rows["G_PATCHY"]["paired_samples"]) == 5
    assert rows["G_FEW"]["status"] == "insufficient_pairs" and rows["G_FEW"]["spearman_rho"] == ""
    assert rows["G_CONSTANT"]["status"] == "constant_input" and rows["G_CONSTANT"]["spearman_rho"] == ""
    joint = list(csv.DictReader(request("GET", files + multiomics.JOINT_CSV).decode().splitlines()))
    assert {row["gene_id"] for row in joint} == {"G_UP", "G_TIES", "G_PATCHY"}
    with ZipFile(BytesIO(request("GET", files + multiomics.ARCHIVE))) as archive:
        assert archive.testzip() is None and archive.read("plot.png").startswith(b"\x89PNG\r\n")
        record = json.loads(archive.read("run.json"))
        assert record["source_sha256"] == {"rna": hashlib.sha256(rna).hexdigest(), "proteins": hashlib.sha256(proteins).hexdigest()}
        assert record["matching"]["rna_only_samples"] == record["matching"]["protein_only_samples"] == 1
        matching = {row["sample_id"]: row["matched"] for row in csv.DictReader(archive.read("sample-matching.csv").decode().splitlines())}
        assert matching["RNA-only"] == matching["P-only"] == "False" and matching["A1"] == "True"
        assert len(list(csv.DictReader(archive.read("example-pairs.csv").decode().splitlines()))) == 7

    async def check_mcp():
        args = {"rna_table": rna.decode(), "protein_table": proteins.decode(), "protein_zero_is_missing": True}
        async with Client(build_server(store, allow_teaching_submit=True)) as client:
            assert (await client.call_tool("prepare_multiomics_overview", args)).is_error
        async with Client(build_server(store)) as client:
            reply = await client.call_tool("prepare_multiomics_overview", args)
            assert not reply.is_error, reply
            job = reply.structured_content
            assert job["status"] == "pending" and job["plan"]["protein_zero_is_missing"]
            route = f"/api/jobs/{job['id']}"
            queued = json.loads(request("POST", route + "/submit", {}))
            await asyncio.to_thread(wait_for_completed, store, queued)
            done = (await client.call_tool("get_job", {"job_id": job["id"]})).structured_content
            assert done["summary"]["matched_samples"] == 7 and done["summary"]["co_varying_genes"] == 2
            assert {item["name"] for item in done["artifacts"]} == set(multiomics.OUTPUTS)
            comparison = {row["gene_id"]: row for row in csv.DictReader(
                request("GET", route + "/artifacts/" + multiomics.RESULTS_CSV).decode().splitlines())}
            assert comparison["G_PATCHY"]["status"] == "insufficient_pairs"
            assert int(comparison["G_PATCHY"]["paired_samples"]) == 4

    asyncio.run(check_mcp())


def check_vcf_overview_upload(store, request):
    from mcp import Client

    from bioagent_skills import vcf_overview
    from bioagent_skills.mcp_server import build_server

    assert vcf_overview.TITLE in request("GET", "/").decode()
    raw = gzip.compress(vcf_overview.DEMO)
    payload = {"workflow": vcf_overview.WORKFLOW_ID, "request": "Summarize VCF", "vcf": base64.b64encode(raw).decode(),
               "vcf_options": {"pass_only": True, "min_qual": 35}}
    request("POST", "/api/jobs", {**payload, "vcf_options": {"pass_only": 1}}, expected=(400,))
    oversized_line = gzip.compress(b"##fileformat=VCFv4.3\n##note=" + b"a" * vcf_overview.MAX_LINE_BYTES)
    request("POST", "/api/jobs", {**payload, "vcf": base64.b64encode(oversized_line).decode()}, expected=(400,))
    created = json.loads(request("POST", "/api/jobs", payload))
    assert created["status"] == "pending" and created["plan"]["input_mode"] == "vcf"
    path = f"/api/jobs/{created['id']}"
    wait_for_completed(store, json.loads(request("POST", path + "/submit", {})))
    with ZipFile(BytesIO(request("GET", path + "/artifacts/vcf-overview.zip"))) as archive:
        assert archive.testzip() is None and "figure.svg" in archive.namelist()
        record = json.loads(archive.read("run.json"))
        assert record["input_encoding"] == "gzip" and record["source_sha256"] == hashlib.sha256(raw).hexdigest()
        assert record["summary"] == {"records": 9, "variants": 6, "selected": 3, "samples": 3, "gt_records": 5,
                                     "pass_records": 4, "other_contig_records": 1, "reference_records": 1,
                                     "non_sequence_records": 1}
        assert record["chromosomes"] == {"1": {"variants": 3, "selected": 1}, "2": {"variants": 2, "selected": 2},
                                        "MT": {"variants": 1, "selected": 0}}
        assert record["variant_types"]["MIXED"] == {"variants": 1, "selected": 1}
        samples = list(csv.DictReader(archive.read("variant-samples.csv").decode().splitlines()))
        assert [float(row["missing_fraction"]) for row in samples] == [0, .6, .2]
        selected = list(csv.DictReader(request("GET", path + "/artifacts/filtered-variants.tsv").decode().splitlines(), delimiter="\t"))
        assert [(r["position_1based"], r["called_genotypes"], r["missing_genotypes"]) for r in selected] == [
            ("101", "2", "1"), ("207", "3", "0"), ("211", "", "")]

    bad = vcf_overview.DEMO.replace(b"0|1:24", b"0|3:24")
    invalid = store.create("Invalid GT allele", workflow_id=vcf_overview.WORKFLOW_ID, vcf=bad)
    store.submit(invalid["id"])
    assert store.worker_exited[invalid["id"]].wait(30)
    invalid = store.get(invalid["id"])
    assert invalid["status"] == "failed" and "ALT" in invalid["message"] and not invalid["artifacts"]

    sites = ("##fileformat=VCFv4.2\n"
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
             "1\t200\t.\tC\tT\t80\t.\t.\n"
             "1\t201\t.\tG\tC\t.\tPASS\t.\n")
    args = {"vcf_text": sites, "pass_only": True, "min_qual": 60}

    async def check_mcp():
        async with Client(build_server(store, allow_teaching_submit=True)) as client:
            assert (await client.call_tool("prepare_vcf_overview", args)).is_error
        async with Client(build_server(store)) as client:
            planned = await client.call_tool("prepare_vcf_overview", args)
            assert not planned.is_error, planned
            job = planned.structured_content
            assert job["status"] == "pending" and job["plan"]["input_mode"] == "vcf"
            path = f"/api/jobs/{job['id']}"
            await asyncio.to_thread(wait_for_completed, store, json.loads(request("POST", path + "/submit", {})))
            result = (await client.call_tool("get_job", {"job_id": job["id"]})).structured_content
            assert result["summary"]["samples"] == result["summary"]["selected"] == 0
            assert result["summary"]["variants"] == 2 and result["summary"]["pass_records"] == 1
            assert len(request("GET", path + "/artifacts/filtered-variants.tsv").splitlines()) == 1

    asyncio.run(check_mcp())


def check_peak_annotation_upload(store, request):
    from mcp import Client

    from bioagent_skills import peak_annotation
    from bioagent_skills.mcp_server import build_server

    assert peak_annotation.TITLE in request("GET", "/").decode()
    peaks = (peak_annotation.DEMO + b"chr1\t14999\t15000\tlast_base\t100\t.\t4.0\t-1\t-1\n"
             b"chr1\t15000\t15010\tpast_end\n")
    raw = gzip.compress(peaks)
    payload = {"workflow": peak_annotation.WORKFLOW_ID, "request": "Annotate GRCh38 peaks",
               "peaks": base64.b64encode(raw).decode()}
    outside = base64.b64encode(b"chr1\t248956421\t248956423\n").decode()
    request("POST", "/api/jobs", {**payload, "peaks": outside}, expected=(400,))
    created = json.loads(request("POST", "/api/jobs", payload))
    assert created["status"] == "pending" and created["plan"]["input_mode"] == "peak-bed"
    path = f"/api/jobs/{created['id']}"
    reference = gzip.compress(peak_annotation.DEMO_REFERENCE)
    with patch.object(store, "_launch"), patch.object(peak_annotation, "download", return_value=reference) as download:
        queued = json.loads(request("POST", path + "/submit", {}))
        store._run_worker(queued["id"])
        download.assert_called_once_with(peak_annotation.REFERENCE_URL, peak_annotation.MAX_REFERENCE_BYTES)
    assert store.get(created["id"])["status"] == "completed"
    with ZipFile(BytesIO(request("GET", path + "/artifacts/peak-annotation.zip"))) as archive:
        assert archive.testzip() is None and "figure.svg" in archive.namelist()
        record = json.loads(archive.read("run.json"))
        assert record["source_sha256"] == hashlib.sha256(raw).hexdigest()
        assert record["reference"]["sha256"] == hashlib.sha256(reference).hexdigest()
        assert record["summary"] == {"peaks": 11, "annotated": 10, "promoter": 4, "gene_body": 2,
                                     "intergenic": 4, "unannotated": 1}
        assert record["distance_bins"]["0–2 kb"] == 4
    by_name = {row["peak_id"]: row for row in csv.DictReader(
        request("GET", path + "/artifacts/peak-annotations.tsv").decode().splitlines(), delimiter="\t")}
    assert by_name["promoter_boundary"]["signed_distance_to_tss_bp"] == "-2000"
    assert by_name["outside_promoter"]["annotation"] == "intergenic"
    assert by_name["outside_promoter"]["signed_distance_to_tss_bp"] == "-2001"
    assert by_name["overlap_tss"]["signed_distance_to_tss_bp"] == "0"
    assert by_name["minus_downstream"]["signed_distance_to_tss_bp"] == "2000"
    assert by_name["minus_upstream"]["signed_distance_to_tss_bp"] == "-2000"
    assert by_name["last_base"]["annotation"] == "gene_body" and by_name["past_end"]["annotation"] == "intergenic"
    assert by_name["tied_tss"]["nearest_transcript"] == "DEMO_TX_A"
    assert by_name["unannotated"]["nearest_gene"] == ""

    async def check_mcp():
        args = {"bed_text": "chr1\t10000\t10001\n"}
        async with Client(build_server(store, allow_teaching_submit=True)) as client:
            assert (await client.call_tool("prepare_peak_annotation", args)).is_error
        async with Client(build_server(store)) as client:
            prepared = (await client.call_tool("prepare_peak_annotation", args)).structured_content
            assert prepared["status"] == "pending" and prepared["plan"]["input_mode"] == "peak-bed"
            result = (await client.call_tool("get_job", {"job_id": created["id"]})).structured_content
            assert result["summary"]["peaks"] == 11 and result["summary"]["annotated"] == 10
            assert "peak-annotations.tsv" in {item["name"] for item in result["artifacts"]}

    asyncio.run(check_mcp())


def check_singlecell_upload(store, request):
    import anndata as ad
    import numpy as np
    import pandas as pd
    from scipy.sparse import csc_matrix

    counts = np.array([[0, 0, 0, 0], [6, 1, 1, 0], [1, 3, 3, 3],
                       [0, 4, 0, 0], [0, 1, 2, 2], [1, 1, 1, 1]], dtype=np.int32)
    obs = pd.DataFrame({"run_id": pd.Categorical(["A"] * 3 + ["B"] * 3),
                        "region": pd.Categorical(["Outer", "Inner", "Outer", "Inner", "Outer", "Inner"])},
                       index=pd.Index([f"input_barcode_{i}" for i in range(6)], dtype=object))
    var = pd.DataFrame({"gene": pd.Categorical(["MT-CO1", "DEMO2", "DEMO3", "DEMO4"])},
                       index=pd.Index([f"Feature{i}" for i in range(4)], dtype=object))
    data = ad.AnnData(X=np.log1p(counts), obs=obs, var=var)
    data.layers["counts"] = csc_matrix(counts)
    data.obsm["spatial"] = np.tile([[2., 3.], [4., 5.], [6., 7.]], (2, 1))
    path = store.root.parent / "singlecell-fixture.h5ad"
    data.write_h5ad(path, compression="gzip")
    config = {"counts_source": "layers/counts", "sample_column": "run_id", "gene_symbols": "gene",
              "min_genes": 3, "max_mt_percent": 25}
    created = json.loads(request("POST", "/api/jobs", {
        "workflow": "human-singlecell-qc", "request": "Inspect the H5AD",
        "h5ad": base64.b64encode(path.read_bytes()).decode("ascii"),
        "singlecell": config,
    }))
    base = f"/api/jobs/{created['id']}"
    source_id = created["id"]
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    samples = list(csv.DictReader(request("GET", base + "/artifacts/sample-qc.csv").decode().splitlines()))
    assert [sample["retained"] for sample in samples] == ["1", "2"], samples
    raw = request("GET", base + "/artifacts/cell-qc.csv")
    assert b"input_barcode" not in raw
    assert [row["exclusion_reasons"] for row in csv.DictReader(raw.decode().splitlines())] == [
        "zero_counts", "high_mt_percent", "", "low_detected_genes", "", "",
    ]
    short = json.loads(request("GET", base + "/artifacts/run.json"))
    assert short["embedding"]["status"] == "too_few_cells" and short["source_sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()

    created = json.loads(request("POST", "/api/jobs", {
        "workflow": "human-spatial-qc", "request": "Check the two tissue sections",
        "h5ad": base64.b64encode(path.read_bytes()).decode("ascii"),
        "spatial": {**config, "y_axis": "up"},
    }))
    base = f"/api/jobs/{created['id']}"
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    raw = request("GET", base + "/artifacts/spot-qc.csv")
    rows = list(csv.DictReader(raw.decode().splitlines()))
    assert [(row["x"], row["y"]) for row in rows[:3]] == [(row["x"], row["y"]) for row in rows[3:]]
    assert [row["retained"] for row in rows] == ["0", "0", "1", "0", "1", "1"]
    with ZipFile(BytesIO(request("GET", base + "/artifacts/spatial.zip"))) as archive:
        assert archive.testzip() is None
        assert {"section-01.png", "section-01.svg", "section-02.png", "section-02.svg"} <= set(archive.namelist())
        spatial = json.loads(archive.read("run.json"))
        assert spatial["summary"]["retained"] == 3 and spatial["options"]["y_axis"] == "up"
        assert spatial["source_sha256"] == short["source_sha256"] and archive.read("spot-qc.csv") == raw
    check_spatial_expression_upload(store, request, path.read_bytes(), {**config, "y_axis": "up"}, created["id"])
    check_spatial_regions_upload(store, request, path.read_bytes(), {**config, "y_axis": "up"}, created["id"])
    from bioagent_skills.singlecell_input import SingleCellError, read_h5ad
    import h5py

    with h5py.File(path, "r+") as file:
        file["obsm"]["spatial"][1] = file["obsm"]["spatial"][0]
    with np.testing.assert_raises(SingleCellError):
        read_h5ad(path, config, spatial=True)
    return source_id


def check_spatial_regions_upload(store, request, raw, settings, qc_job):
    from mcp import Client
    from bioagent_skills import spatial_regions
    from bioagent_skills.mcp_server import build_server

    assert spatial_regions.TITLE in request("GET", "/").decode()
    options = {"region_column": "region", "comparison": "Outer", "reference": "Inner", "min_spots": 1}
    payload = {"workflow": spatial_regions.WORKFLOW_ID, "request": "Compare two regions", "h5ad": base64.b64encode(raw).decode(),
               "spatial_regions": {**settings, **options}}
    duplicate = base64.b64encode(b"section_id\tdonor_id\nA\tD01\nA\tD02\n").decode()
    request("POST", "/api/jobs", {**payload, "donors": duplicate}, expected=(400,))
    created = json.loads(request("POST", "/api/jobs", payload))
    base = f"/api/jobs/{created['id']}"
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    with ZipFile(BytesIO(request("GET", base + "/artifacts/spatial-regions.zip"))) as archive:
        record = json.loads(archive.read("run.json"))
        assert record["analysis_status"] == "summary_only" and "differential.csv" not in archive.namelist()
        assert record["summary"]["paired_sections"] == 1 and record["summary"]["retained_spots"] == 3
        counts = {row["feature_id"]: row for row in csv.DictReader(
            archive.read("section-region-counts.tsv").decode().splitlines(), delimiter="\t")}
        assert counts["Feature1"]["S01_ref"] == "0" and counts["Feature1"]["S02_cmp"] == "1"
        cpm = {row["feature_id"]: row for row in csv.DictReader(
            archive.read("section-region-cpm.tsv").decode().splitlines(), delimiter="\t")}
        assert cpm["Feature1"]["S01_ref"] == "" and cpm["Feature1"]["S02_cmp"] == "200000"

    async def call(tool, args):
        async with Client(build_server(store)) as client:
            result = await client.call_tool(tool, args)
            assert not result.is_error, result
            return result.structured_content

    child = asyncio.run(call("prepare_spatial_region_comparison", {"source_job_id": qc_job, **options,
                             "donors_tsv": "section_id\tdonor_id\nA\tD01\nB\tD02\n"}))
    assert child["status"] == "pending" and child["plan"]["source_job_id"] == qc_job
    base = f"/api/jobs/{child['id']}"
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    result = asyncio.run(call("get_job", {"job_id": child["id"]}))
    assert result["summary"]["analysis_status"] == "insufficient_donors" and result["summary"]["paired_donors"] == 1


def check_spatial_expression_upload(store, request, raw, settings, qc_job):
    from itertools import permutations
    import numpy as np
    from mcp import Client
    from scipy.sparse import csr_matrix
    from bioagent_skills import spatial_expression
    from bioagent_skills.mcp_server import build_server

    # Cross-check the randomization moments against all label permutations.
    coords = np.array([[0., 0.], [1., 0.], [2., 0.], [3., 0.], [4., 0.], [100., 0.]])
    neighbors, _ = spatial_expression.neighbor_graph(coords)
    assert neighbors[5].nnz == 0 and (neighbors != neighbors.T).nnz == 0
    graph = csr_matrix(neighbors[:5, :5])
    vector = np.array([1., 3., 8., 10., 11.])
    observed, expected, variance = spatial_expression.moran_statistics(vector[:, None], graph)
    samples = []
    dense = graph.toarray()
    for permuted in permutations(vector):
        values = np.asarray(permuted) - vector.mean()
        samples.append(5 / dense.sum() * (values @ dense @ values) / (values @ values))
    assert np.isclose(expected, np.mean(samples)) and np.isclose(variance[0], np.var(samples))
    assert np.isclose(observed[0], samples[0])
    # Every possible shuffle is tied for a complete graph.
    hits, tail = spatial_expression._permutation_tail(vector[:, None], csr_matrix(np.ones((5, 5))-np.eye(5)), 42)
    assert hits[0] == 999 and tail[0] == 1

    base_payload = {"workflow": spatial_expression.WORKFLOW_ID, "request": "Map markers",
                    "h5ad": base64.b64encode(raw).decode()}
    assert spatial_expression.TITLE in request("GET", "/").decode()
    request("POST", "/api/jobs", {**base_payload, "spatial_expression":
            {**settings, "genes": ["DEMO3", "demo3"]}}, expected=(400,))
    created = json.loads(request("POST", "/api/jobs", {**base_payload, "spatial_expression":
                         {**settings, "genes": ["DEMO3"]}}))
    path = f"/api/jobs/{created['id']}"
    wait_for_completed(store, json.loads(request("POST", path + "/submit", {})))
    with ZipFile(BytesIO(request("GET", path + "/artifacts/spatial-expression.zip"))) as archive:
        assert archive.testzip() is None and b"<text " in archive.read("expression-01.svg")
        run = json.loads(archive.read("run.json"))
        assert run["summary"] == {"spots": 6, "retained": 3, "sections": 2, "genes_mapped": 1, "tested": 0, "significant": 0}
        assert run["maps"][0]["gene_id"] == "Feature2"
        checks = list(csv.DictReader(archive.read("spatial-permutations.csv").decode().splitlines()))
        assert len(checks) == 2 and all(c["status"] == "too_few_connected_spots" and not c["p_permutation"] for c in checks)
        assert request("GET", path + "/artifacts/spot-expression.csv") == archive.read("spot-expression.csv")
        items = list(csv.DictReader(archive.read("spot-expression.csv").decode().splitlines()))
        assert items[0]["raw_count"] == "" and items[2]["raw_count"] == "3"
        assert np.isclose(float(items[2]["log1p_per_10000"]), np.log1p(3000))

    async def call(tool, args):
        async with Client(build_server(store)) as client:
            result = await client.call_tool(tool, args)
            assert not result.is_error, result
            return result.structured_content

    prepared = asyncio.run(call("prepare_spatial_expression", {"source_job_id": qc_job, "genes": ["Feature2"]}))
    assert prepared["status"] == "pending" and prepared["plan"]["source_job_id"] == qc_job
    assert prepared["plan"]["settings"]["qc"] == settings
    base = f"/api/jobs/{prepared['id']}"
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    result = asyncio.run(call("get_job", {"job_id": prepared["id"]}))
    assert result["summary"]["retained"] == 3 and result["summary"]["genes_mapped"] == 1
    assert result["summary"]["permutation_check"] == {"requested": 2, "tested": 0, "significant": 0}


def check_clustering_upload(store, request, source_id):
    import anndata as ad
    import pandas as pd
    from mcp import Client
    from bioagent_skills import singlecell_cluster
    from bioagent_skills.mcp_server import build_server

    async def call(tool, args):
        async with Client(build_server(store)) as client:
            result = await client.call_tool(tool, args)
            assert not result.is_error, result
            return result.structured_content

    assert singlecell_cluster.TITLE in request("GET", "/").decode()
    reuse = asyncio.run(call("prepare_singlecell_clustering", {"source_job_id": source_id, "panel": "pbmc"}))
    assert reuse["status"] == "pending" and reuse["plan"]["source_job_id"] == source_id
    assert reuse["plan"]["settings"]["qc"]["sample_column"] == "run_id"
    base = f"/api/jobs/{reuse['id']}"
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    result = asyncio.run(call("get_job", {"job_id": reuse["id"]}))
    assert result["summary"]["clusters"] == 0 and result["summary"]["retained"] == 3
    assert result["summary"]["annotated_cells"] == 0 and result["summary"]["tie_resolved_cells"] == 0

    count, samples, _, _, symbols = singlecell_cluster.demo_counts()
    obs = pd.DataFrame({"sample_id": samples}, index=[f"BC{i}" for i in range(len(samples))])
    feature_symbols = pd.array(symbols, dtype="string")
    feature_symbols[-1] = pd.NA
    var = pd.DataFrame({"symbol": feature_symbols}, index=[f"Gene{i}" for i in range(len(symbols))])
    path = store.root.parent / "clustering-fixture.h5ad"
    with ad.settings.override(allow_write_nullable_strings=True):
        ad.AnnData(X=count.astype("int32"), obs=obs, var=var).write_h5ad(path, compression="gzip")
    markers = (b"cell_type\tgene_symbol\nT-like A\tCD3D\nT-like A\tCD3E\nT-like B\tCD3D\nT-like B\tCD3E\n"
               b"B cell\tMS4A1\nB cell\tCD79A\nB cell\tCD79B\n")
    settings = {"counts_source": "X", "sample_column": "sample_id", "gene_symbols": "symbol", "min_genes": 8,
                "max_mt_percent": None, "resolution": .6, "panel": "custom"}
    upload = {"workflow": singlecell_cluster.WORKFLOW_ID, "request": "Cluster uploaded counts",
              "h5ad": base64.b64encode(path.read_bytes()).decode(), "clustering": settings}
    request("POST", "/api/jobs", upload, expected=(400,))
    plan = json.loads(request("POST", "/api/jobs", {**upload, "markers": base64.b64encode(markers).decode()}))
    base = f"/api/jobs/{plan['id']}"
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    with ZipFile(BytesIO(request("GET", base + "/artifacts/cell-clustering.zip"))) as archive:
        assert archive.testzip() is None and b"<text " in archive.read("figure.svg")
        summary = json.loads(archive.read("run.json"))
        assert summary["source_sha256"]["panel"] == hashlib.sha256(markers).hexdigest()
        clusters = list(csv.DictReader(archive.read("cluster-summary.csv").decode().splitlines()))
        assert any(row["status"] == "ambiguous" and row["cell_type_candidate"] == "" for row in clusters), clusters
        assert summary["summary"]["ambiguous_cells"] > 0 and not summary["summary"]["tie_resolved_cells"]
        assert "pbmc-review.csv" not in archive.namelist() and "dc_flags" not in summary["summary"]
        assert any(row["cell_type_candidate"] == "B cell" for row in clusters), clusters
        cells = list(csv.DictReader(archive.read("cell-clusters.csv").decode().splitlines()))
        assert cells[0]["annotation_status"] == "excluded_qc" and cells[0]["cell_type_candidate"] == ""
        markers = list(csv.DictReader(archive.read("cluster-markers.csv").decode().splitlines()))
        assert len(cells) == 240 and any(row["gene_symbol"] == "CD3D" and row["gene_id"] != "CD3D" for row in markers)
        assert request("GET", base + "/artifacts/cluster-markers.csv") == archive.read("cluster-markers.csv")


def check_pseudobulk_upload(store, request):
    import anndata as ad
    import numpy as np
    import pandas as pd
    from mcp import Client
    from bioagent_skills import pseudobulk, singlecell
    from bioagent_skills.mcp_server import build_server

    counts, samples, _, genes, _, types = pseudobulk.demo_data()
    types = types.tolist()
    types[84:108] = ["T cell"] * 24  # Remove the target cells from C4 only.
    obs = pd.DataFrame({"sample_id": pd.Categorical(samples), "cell_type": pd.Categorical(types)},
                       index=pd.Index([f"PB{i}" for i in range(len(samples))], dtype=object))
    var = pd.DataFrame(index=pd.Index(genes, dtype=object))
    h5ad = store.root.parent / "pseudobulk.h5ad"
    with ad.settings.override(allow_write_nullable_strings=True):
        ad.AnnData(X=counts.astype("int32"), obs=obs, var=var).write_h5ad(h5ad, compression="gzip")
    raw = h5ad.read_bytes()
    settings = {**singlecell.DEFAULTS, "counts_source": "X", "population_column": "cell_type",
                "cell_type": "B cell", "comparison": "treated", "reference": "control"}
    encoded = base64.b64encode
    create = {"workflow": pseudobulk.WORKFLOW_ID, "request": "Pseudobulk by sample", "h5ad": encoded(raw).decode(),
              "groups": encoded(pseudobulk.demo_groups()).decode(), "pseudobulk": settings}
    assert pseudobulk.TITLE in request("GET", "/").decode()
    request("POST", "/api/jobs", {**create, "pseudobulk": {**settings, "reference": "treated"}}, expected=(400,))
    plan = json.loads(request("POST", "/api/jobs", create))
    base = f"/api/jobs/{plan['id']}"
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    with ZipFile(BytesIO(request("GET", base + "/artifacts/pseudobulk.zip"))) as archive:
        assert archive.testzip() is None
        record = json.loads(archive.read("run.json"))
        assert record["aggregation"]["samples_excluded"] == 2 and record["aggregation"]["cells_used"] == 144
        assert record["model"]["n_pairs"] == 3 and record["model"]["formula"] == "~pair_id + condition"
        coverage = {row["sample_id"]: row["status"] for row in csv.DictReader(archive.read("pseudobulk-samples.csv").decode().splitlines())}
        assert coverage["C4"] == "low_cells" and coverage["T4"] == "paired_sample_excluded"
        rows = csv.DictReader(archive.read("pseudobulk-counts.tsv").decode().splitlines(), delimiter="\t")
        first = next(rows)
        assert "T4" not in first and int(first["C1"]) == int(counts[(samples == "C1") & (np.asarray(types) == "B cell"), 0].sum())
        assert archive.read("differential.csv") == request("GET", base + "/artifacts/differential.csv")

    # A saved clustering result is copied with its original H5AD before approval.
    source = store.create("Pseudobulk source", workflow_id="human-singlecell-clustering",
                          h5ad=raw, clustering_options={**singlecell.DEFAULTS, "counts_source": "X", "panel": "none"})
    with patch.object(store, "_launch"):
        store.submit(source["id"])

    def memberships(directory, mode, progress, *, settings):
        from bioagent_skills import singlecell_cluster

        for name in singlecell_cluster.OUTPUTS:
            (directory / name).write_bytes(b"placeholder")
        singlecell.write_table(directory / "cell-clusters.csv", ("cell_index", "sample_id", "retained", "cluster"),
                               ((i, sample, 1, "C01" if target == "B cell" else "C02")
                                for i, (sample, target) in enumerate(zip(samples, types), 1)))
        (directory / "run.json").write_text(json.dumps({"source_sha256": {"h5ad": hashlib.sha256(raw).hexdigest()}}), encoding="utf-8")
        return list(singlecell_cluster.OUTPUTS)

    with patch("bioagent_skills.singlecell_cluster.run_analysis", side_effect=memberships):
        store._run_worker(source["id"])

    async def mcp_call(tool, args):
        async with Client(build_server(store)) as client:
            result = await client.call_tool(tool, args)
            assert not result.is_error, result
            return result.structured_content

    child = asyncio.run(mcp_call("prepare_singlecell_pseudobulk", {"source_job_id": source["id"], "cluster": "C01",
                            "groups_tsv": pseudobulk.demo_groups().decode(), "comparison": "treated", "reference": "control"}))
    assert child["status"] == "pending" and child["plan"]["source_job_id"] == source["id"]
    base = f"/api/jobs/{child['id']}"
    wait_for_completed(store, json.loads(request("POST", base + "/submit", {})))
    summary = asyncio.run(mcp_call("get_job", {"job_id": child["id"]}))["summary"]
    assert summary["samples"] == 6 and summary["cells_used"] == 144 and summary["target"] == "C01"


def check_raw_geo_report(root):
    from bioagent_skills import differential, geo_study, study_enrichment

    metadata = root / "geo-raw-preview"
    metadata.mkdir()
    (metadata / "run.json").write_text(json.dumps({"source": None, "source_sha256": "synthetic", "summary": {}}), encoding="utf-8")
    (metadata / "samples.tsv").write_text("sample_id\ttitle\n", encoding="utf-8")
    counts, _ = differential.demo_inputs(human_ids=True)
    samples = [f"GSM{i}" for i in range(1, 9)]
    raw = ["GeneID\t" + "\t".join(samples)]
    hgnc = ["hgnc_id\tsymbol\tstatus\tensembl_gene_id\tentrez_id"]
    for idx, line in enumerate(counts.decode().splitlines()[1:], start=1):
        identifier, values = line.split("\t", 1)
        raw.append(f"{idx}\t{values}")
        hgnc.append(f"HGNC:{idx}\tDEMO{idx}\tApproved\t{identifier}\t{idx}")
    destination = root / "geo-raw-report"
    destination.mkdir()
    def gmt(key, name, ids):
        return "\t".join([key, name, *map(str, ids), ""]) + "\n"
    terms = (gmt("First set%GOBP%GO:0000001", "First set", range(1, 13))
             + gmt("Background%GOBP%GO:0000002", "Other GO genes", range(13, 97))
             + gmt("Empty set%GOBP%GO:0000003", "No Entrez members", [])
             + gmt("Down set%REACTOME%R-HSA-123.1", "Down set", range(13, 25))
             + gmt("Background%REACTOME%R-HSA-456.5", "Other pathways", [*range(1, 13), *range(25, 97)]))
    count_downloads = [gzip.compress(("\n".join(raw) + "\n").encode()), "\n".join(hgnc).encode()]
    with patch.object(geo_study, "download", side_effect=count_downloads), \
            patch.object(study_enrichment, "download", return_value=terms.encode()), \
            patch.object(study_enrichment, "SOURCE_SHA256", hashlib.sha256(terms.encode()).hexdigest()):
        geo_study.run_analysis(destination, "reviewed-geo", lambda *_: None, source_dir=metadata,
                               spec={"accession": "GSE999999999", "mode": "raw-counts", "reference": samples[:4], "comparison": samples[4:]})
    record = json.loads((destination / "run.json").read_text(encoding="utf-8"))
    assert record["summary"]["up"] >= 8 and record["summary"]["down"] >= 8, record
    diag = record["diagnostics"]
    assert diag["transform"] == "log1p(CPM)" and diag["pca_features"] == 96 and diag["heatmap_features"] == 40, diag
    enrichment = record["enrichment"]
    assert enrichment["status"] == "tested" and enrichment["tests"] == 8 and enrichment["significant"] >= 1, enrichment
    assert enrichment["reference"]["n_terms"] == {"GO BP": 3, "Reactome": 2}, enrichment
    with ZipFile(destination / "study.zip") as archive:
        assert archive.testzip() is None and {"sample-qc.png", "matrix.tsv", "groups.tsv", "de-run.json",
                                             "pca.csv", "heatmap.tsv", "diagnostic-features.tsv"} <= set(archive.namelist())
        rows = {row["gene_symbol"]: row for row in csv.DictReader(archive.read("statistics.csv").decode().splitlines())}
        assert rows["DEMO1"]["status"] == "up" and rows["DEMO1"]["entrez_id"] == "1"
        assert {"enrichment.csv", "enrichment-background.tsv", "enrichment.png", "enrichment.svg"} <= set(archive.namelist())
        enriched = list(csv.DictReader(archive.read("enrichment.csv").decode().splitlines()))
        assert len(enriched) == 8 and any(row["hits"] == "0" and float(row["pvalue"]) == 1 for row in enriched)
        target = next(row for row in enriched if row["term_id"] == "GO:0000001" and row["direction"] == "up")
        assert "1" in target["hit_entrez_ids"].split(";") and float(target["fdr_bh"]) < .05, target
        assert "GO 生物过程与 Reactome 富集" in archive.read("report.html").decode()


if __name__ == "__main__":
    try:
        main()
    except Exception:
        if os.environ.get("GITHUB_ACTIONS") == "true":
            diagnostic = traceback.format_exc().strip()[-2600:]
            diagnostic = diagnostic.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")
            print(f"::error title=Analysis workflow smoke test::{diagnostic}", flush=True)
        raise
