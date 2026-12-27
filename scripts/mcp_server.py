"""Review BioAgent jobs and run an opted-in teaching workflow over MCP stdio."""

from __future__ import annotations

import argparse
import base64
import binascii
import hashlib
import json
import math
import os
import re
import socket
import stat
import sys
from typing import Any, Literal

if __package__:
    from . import atac, atac_consensus, atac_differential, atac_peaks, bam_coverage, docking_benchmark, hsp90_case, ligand_docking, chip_peaks, bioinstall, cnv, coexpression, differential, expression, fastq_clean, fastq_qc, gene_annotation, geo_import, geo_study, gwas, interval_overlap, metabolomics, metabolomics_differential, methylation, microbiome, multiomics, pathways, peak_annotation, plots, proteomics, proteomics_differential, pseudobulk, read_alignment, rna_count_matrix, rna_counts, singlecell, singlecell_cluster, spatial, spatial_expression, spatial_regions, splicing, small_variants, sequencing_batch, survival, trajectory, vcf_overview
    from .jobs import ARTIFACTS, WORKFLOWS, JobError, JobStore, methods
else:
    import atac
    import atac_consensus
    import atac_differential
    import atac_peaks
    import bam_coverage
    import docking_benchmark
    import hsp90_case
    import ligand_docking
    import chip_peaks
    import bioinstall
    import cnv
    import coexpression
    import differential
    import expression
    import fastq_clean
    import fastq_qc
    import gene_annotation
    import geo_import
    import geo_study
    import gwas
    import interval_overlap
    import metabolomics
    import metabolomics_differential
    import methylation
    import microbiome
    import multiomics
    import pathways
    import peak_annotation
    import plots
    import proteomics
    import proteomics_differential
    import pseudobulk
    import read_alignment
    import rna_count_matrix
    import rna_counts
    import singlecell
    import singlecell_cluster
    import spatial
    import spatial_expression
    import spatial_regions
    import splicing
    import small_variants
    import sequencing_batch
    import survival
    import trajectory
    import vcf_overview
    from jobs import ARTIFACTS, WORKFLOWS, JobError, JobStore, methods


DEFAULT_WEB_PORT = 8765
SUMMARY_LIMIT = 8192
TRAJECTORY_SUMMARY_FIELDS = ("mean_rmsd_angstrom", "max_rmsd_angstrom", "mean_geometric_radius_angstrom")
EXPRESSION_SUMMARY_FIELDS = ("samples", "features", "lowest_library_total", "highest_library_total", "zero_depth_samples")
DE_SUMMARY_FIELDS = ("samples", "total_features", "tested", "up", "down", "filtered", "unavailable")
TRANSCRIPTOMICS_TOOLS = ("deseq2", "pydeseq2", "limma", "scanpy", "seurat", "gseapy")


def web_port(value: str) -> int:
    try:
        port = int(value)
    except ValueError as error:
        raise argparse.ArgumentTypeError("web port must be an integer") from error
    if not 1 <= port <= 65535:
        raise argparse.ArgumentTypeError("web port must be between 1 and 65535")
    return port


def browser_job(record: dict, port: int) -> dict:
    """Provide structured status and browser links without raw user text or paths."""
    origin = f"http://127.0.0.1:{port}"
    job_id = record["id"]
    result = {key: record[key] for key in ("id", "status", "progress", "message", "created_at")}
    result["plan"] = {key: value for key, value in record["plan"].items() if key != "request"}
    if "method_scope" in record:
        result["method_scope"] = record["method_scope"]
    result["review_url"] = f"{origin}/#job={job_id}"
    result["artifacts"] = [
        {"name": name, "url": f"{origin}/api/jobs/{job_id}/artifacts/{name}"}
        for name in record["artifacts"] if name in ARTIFACTS and record["status"] == "completed"
    ]
    if record["status"] == "completed" and record.get("figure_package") == "figures.zip":
        result["figure_package"] = {"name": "figures.zip",
                                    "url": f"{origin}/api/jobs/{job_id}/artifacts/figures.zip"}
    return result


def read_job_summary(store: JobStore, job_id: str, workflow_id: str, input_mode: str) -> dict | None:
    try:
        limit = 32 * 1024 if workflow_id in (differential.WORKFLOW_ID, singlecell_cluster.WORKFLOW_ID, spatial_expression.WORKFLOW_ID,
                                              spatial_regions.WORKFLOW_ID, atac_differential.WORKFLOW_ID,
                                              docking_benchmark.WORKFLOW_ID) else SUMMARY_LIMIT
        with store.artifact(job_id, "run.json").open("rb") as report:
            raw = report.read(limit + 1)
        if len(raw) > limit:
            return None
        record = json.loads(raw)
        if record["input_mode"] != input_mode or record["workflow"] != workflow_id:
            return None
        host = record["compute_host"]
        if not isinstance(host, str) or not re.fullmatch(r"[A-Za-z0-9_.-]{1,253}", host):
            return None
        if workflow_id == trajectory.WORKFLOW_ID:
            summary = {field: record["summary"][field] for field in TRAJECTORY_SUMMARY_FIELDS}
            if any(type(value) not in (int, float) or not math.isfinite(value) or value < 0 for value in summary.values()):
                return None
            frames, atoms = record["frames"], record["atoms"]
            if type(frames) is not int or type(atoms) is not int or frames < 2 or atoms < 3:
                return None
            return {"frames": frames, "atoms": atoms, "compute_host": host, **summary}
        if workflow_id == expression.WORKFLOW_ID:
            summary = {field: record["summary"][field] for field in EXPRESSION_SUMMARY_FIELDS}
            if any(type(value) is not int or not 0 <= value <= expression.MAX_COUNT * expression.MAX_FEATURES for value in summary.values()):
                return None
            if (2 <= summary["samples"] <= expression.MAX_SAMPLES and 2 <= summary["features"] <= expression.MAX_FEATURES
                    and summary["zero_depth_samples"] <= summary["samples"]
                    and summary["lowest_library_total"] <= summary["highest_library_total"]):
                return {"compute_host": host, **summary}
        if workflow_id == differential.WORKFLOW_ID:
            summary = {field: record["summary"][field] for field in DE_SUMMARY_FIELDS}
            if "independent_filtered" in record["summary"]:
                summary["independent_filtered"] = record["summary"]["independent_filtered"]
            if any(type(value) is not int or not 0 <= value <= differential.MAX_DE_FEATURES for value in summary.values()):
                return None
            if (not 6 <= summary["samples"] <= differential.MAX_DE_SAMPLES
                    or summary["total_features"] < differential.MIN_TEST_FEATURES
                    or summary["up"] + summary["down"] > summary["tested"]
                    or (summary["tested"] + summary["filtered"] + summary["unavailable"]
                        + summary.get("independent_filtered", 0)) != summary["total_features"]):
                return None
            if input_mode == "demo":
                if summary["samples"] != 8 or summary["total_features"] != 96:
                    return None
                comparison, reference = "treatment", "control"
            elif input_mode == "bulk-tsv":
                contrast = record["contrast"]
                comparison, reference = contrast["comparison"], contrast["reference"]
                sizes = (contrast["n_comparison"], contrast["n_reference"])
                if (not all(differential.GROUP_LABEL.fullmatch(x) for x in (comparison, reference))
                        or comparison == reference or not all(type(n) is int and n >= 3 for n in sizes)
                        or sum(sizes) != summary["samples"]):
                    return None
            else:
                return None
            return {"compute_host": host, "comparison": comparison, "reference": reference,
                    "fdr_threshold": differential.ALPHA, **summary}
        if workflow_id == plots.WORKFLOW_ID:
            chart = record["plot"]["chart"]
            theme = record["plot"]["theme"]
            summary = {key: record["summary"][key] for key in ("observations", "groups", "skipped")}
            expected_groups = 1 if chart == "histogram" else 2
            if (chart in plots.CHARTS and theme in plots.THEMES and all(type(value) is int for value in summary.values())
                    and summary == {"observations": 16, "groups": expected_groups, "skipped": 0}):
                return {"compute_host": host, "chart": chart, "theme": theme, **summary}
        if workflow_id in (geo_import.WORKFLOW_ID, gene_annotation.WORKFLOW_ID):
            expected = ({"samples": 3, "features": 3, "missing": 1, "platform": "GPL999999999"}
                        if workflow_id == geo_import.WORKFLOW_ID else
                        {"rows": 3, "matched": 1, "multiple": 1, "unmatched": 1})
            if record["summary"] == expected:
                return {"compute_host": host, **expected}
        if workflow_id == geo_study.WORKFLOW_ID:
            expected = {"features": 3, "comparable": 3, "samples_with_values": 3, "n_reference": 1, "n_comparison": 2}
            if record["summary"] == expected:
                return {"compute_host": host, **expected}
        if workflow_id == singlecell.WORKFLOW_ID:
            expected = {"cells": 120, "genes": 48, "samples": 2, "mt_genes": 1}
            observed = record["summary"]
            retained = observed["retained"]
            if all(observed[name] == value for name, value in expected.items()) and type(retained) is int and 0 < retained <= 120:
                return {"compute_host": host, "retained": retained, **expected}
        if workflow_id == spatial.WORKFLOW_ID:
            expected = {"spots": 120, "samples": 2, "genes": 48, "retained": 117, "mt_genes": 1}
            if record["summary"] == expected:
                return {"compute_host": host, **expected}
        if workflow_id == proteomics.WORKFLOW_ID:
            expected = {"samples": 4, "groups": 2, "proteins": 8, "complete_proteins": 6, "missing_fraction": .125}
            if record["summary"] == expected:
                return {"compute_host": host, **expected}
        if workflow_id == proteomics_differential.WORKFLOW_ID:
            counts = {key: record["summary"][key] for key in proteomics_differential.SUMMARY_FIELDS}
            model = record["contrast"]["model"]
            if (model in proteomics_differential.METHODS
                    and all(type(value) is int and 0 <= value <= proteomics.MAX_PROTEINS for value in counts.values())
                    and 6 <= counts["samples"] <= proteomics.MAX_SAMPLES
                    and counts["tested"] + counts["insufficient_observations"] + counts["zero_variance"] == counts["proteins"]
                    and counts["up"] + counts["down"] <= counts["tested"]):
                extra = {}
                if "exclusions" in record:
                    reasons = {key: record["exclusions"][key] for key in proteomics_differential.EXCLUSIONS
                               if key != "low_detection_fraction" or "min_detection_fraction" in record}
                    margin = record["contrast"]["min_abs_log2fc"]
                    if (type(margin) not in (int, float) or not 0 <= margin <= 10
                            or not all(type(v) is int and v >= 0 for v in reasons.values())
                            or reasons["zero_variance"] != counts["zero_variance"]
                            or sum(reasons.values()) + counts["tested"] != counts["proteins"]):
                        return None
                    extra = {"min_abs_log2fc": margin, "exclusions": reasons}
                    if "min_detection_fraction" in record:
                        fraction = record["min_detection_fraction"]
                        if type(fraction) not in (int, float) or not 0 < fraction <= 1:
                            return None
                        extra["min_detection_fraction"] = fraction
                if "review" in record:
                    count = record["review"]["count"]
                    if (type(count) is not int or count != counts["up"] + counts["down"]
                            or record["review"]["ranking"] != "ci95_distance_from_zero"):
                        return None
                    extra["review"] = {"count": count, "ranking": "ci95_distance_from_zero",
                                       "file_in_zip": "protein-review.csv"}
                primary = record["contrast"].get("moderated_primary") is True
                if primary != model.startswith("limma_"):
                    return None
                if primary:
                    method = "TREAT" if extra["min_abs_log2fc"] else "eBayes"
                    if (record["moderation"]["test"] != method or extra["min_detection_fraction"] != 1
                            or counts["tested"] < 100 or "holm" not in record
                            or bool(record["contrast"]["pairs"]) != (model == "limma_paired")):
                        return None
                    extra.update(moderated_primary=True, primary_test=method)
                if record["contrast"].get("limma_treat") is True:
                    check = {k: record["limma_treat"][k] for k in ("tested", "both", "welch_only", "treat_only")}
                    if (model != "welch" or extra.get("min_abs_log2fc", 0) <= 0
                            or not all(type(n) is int and n >= 0 for n in check.values())
                            or not 100 <= check["tested"] <= counts["tested"]
                            or check["both"] + check["welch_only"] + check["treat_only"] > check["tested"]):
                        return None
                    extra["limma_treat"] = {**check, "file_in_zip": "protein-treat.csv"}
                if "holm" in record:
                    strict = {k: record["holm"][k] for k in ("tests", "primary_hits", "treat_hits")}
                    sensitivity = extra.get("limma_treat", {})
                    alpha = proteomics_differential.MODERATED_ALPHA if primary else proteomics_differential.ALPHA
                    if (record["holm"]["alpha"] != alpha
                            or not all(type(n) is int and n >= 0 for n in strict.values())
                            or strict["tests"] != counts["tested"] + sensitivity.get("tested", 0)
                            or strict["primary_hits"] > counts["up"] + counts["down"]
                            or strict["treat_hits"] > sensitivity.get("both", 0) + sensitivity.get("treat_only", 0)):
                        return None
                    extra["holm"] = {**strict, "alpha": alpha, "file_in_zip": "protein-holm.csv"}
                return {"compute_host": host, "model": model, "fdr_threshold": proteomics_differential.ALPHA, **counts, **extra}
        if workflow_id == vcf_overview.WORKFLOW_ID:
            counts = {key: record["summary"][key] for key in vcf_overview.SUMMARY_FIELDS}
            if (all(type(value) is int and 0 <= value <= vcf_overview.MAX_RECORDS for value in counts.values())
                    and counts["variants"] + sum(counts[key] for key in vcf_overview.EXCLUDED_FIELDS) == counts["records"]
                    and max(counts[key] for key in ("selected", "gt_records", "pass_records")) <= counts["variants"]
                    and counts["samples"] <= vcf_overview.MAX_SAMPLES):
                return {"compute_host": host, **counts}
        if workflow_id == cnv.WORKFLOW_ID:
            values = {key: record["summary"][key] for key in cnv.SUMMARY_INTS}
            threshold = record["threshold"]
            if (all(type(value) is int and value >= 0 for value in values.values())
                    and 1 <= values["segments"] <= cnv.MAX_SEGMENTS
                    and 1 <= values["samples"] <= min(cnv.MAX_SAMPLES, values["segments"])
                    and 1 <= values["chromosomes"] <= min(len(cnv.CHROMOSOMES), values["segments"])
                    and values["shared_boundaries"] < values["segments"]
                    and 0 < values["covered_bp"] <= cnv.MAX_COORDINATE * values["segments"]
                    and values["segments"] == sum(values[f"{state}_segments"] for state in cnv.STATES)
                    and values["covered_bp"] == sum(values[f"{state}_bp"] for state in cnv.STATES)
                    and type(threshold) in (int, float) and 0 < threshold <= cnv.MAX_ABS_LOG2):
                altered = (values["gain_bp"] + values["loss_bp"]) / values["covered_bp"]
                return {"compute_host": host, **values, "altered_fraction": altered, "threshold": threshold}
        if workflow_id == gwas.WORKFLOW_ID:
            counts = {key: record["summary"][key] for key in gwas.SUMMARY_FIELDS}
            threshold = record["p_threshold"]
            if (all(type(value) is int and 0 <= value <= gwas.MAX_RECORDS for value in counts.values())
                    and counts["rows"] == counts["tested"] + counts["missing_p"] + counts["zero_p"]
                    and 1 <= counts["chromosomes"] <= min(counts["tested"], len(gwas.CHROMOSOMES))
                    and counts["hits"] <= counts["tested"] and type(threshold) in (int, float) and 0 < threshold <= 1):
                return {"compute_host": host, **counts, "p_threshold": threshold}
        if workflow_id == interval_overlap.WORKFLOW_ID:
            counts = {key: record["summary"][key] for key in (*interval_overlap.COUNT_FIELDS, "contigs")}
            if (all(type(value) is int and value >= 0 for value in counts.values())
                    and 0 < counts["contigs"] <= counts["a_intervals"] + counts["b_intervals"]
                    and all(0 <= counts[f"{side}_with_overlap"] <= counts[f"{side}_intervals"] <= interval_overlap.MAX_INTERVALS
                            and counts[f"{side}_intervals"] > 0
                            and 0 < counts[f"{side}_covered_bp"] <= interval_overlap.MAX_COORDINATE * counts[f"{side}_intervals"]
                            for side in ("a", "b"))
                    and counts["shared_bp"] <= min(counts["a_covered_bp"], counts["b_covered_bp"])
                    and counts["union_bp"] == counts["a_covered_bp"] + counts["b_covered_bp"] - counts["shared_bp"]):
                return {"compute_host": host, **counts, "jaccard": counts["shared_bp"] / counts["union_bp"]}
        if workflow_id == peak_annotation.WORKFLOW_ID:
            counts = {key: record["summary"][key] for key in peak_annotation.SUMMARY_FIELDS}
            if (all(type(value) is int and 0 <= value <= peak_annotation.MAX_PEAKS for value in counts.values())
                    and counts["peaks"] == sum(counts[key] for key in peak_annotation.CLASSES)
                    and counts["annotated"] + counts["unannotated"] == counts["peaks"]):
                return {"compute_host": host, **counts}
        if workflow_id == metabolomics.WORKFLOW_ID:
            expected = {"features": 4, "samples": 7, "batches": 1, "pooled_qc": 4}
            if record["summary"] == expected:
                return {"compute_host": host, **expected}
        if workflow_id == metabolomics_differential.WORKFLOW_ID:
            counts = {key: record["summary"][key] for key in metabolomics_differential.SUMMARY_FIELDS}
            if (all(type(value) is int and 0 <= value <= metabolomics.MAX_FEATURES for value in counts.values())
                    and 6 <= counts["samples"] <= metabolomics.MAX_SAMPLES
                    and sum(counts[key] for key in metabolomics_differential.STATUSES) == counts["features"]
                    and counts["up"] + counts["down"] <= counts["tested"]
                    and counts["heatmap_features"] <= min(counts["tested"], metabolomics_differential.MAX_HEATMAP_FEATURES)):
                return {"compute_host": host, "fdr_threshold": metabolomics_differential.ALPHA, **counts}
        if workflow_id == microbiome.WORKFLOW_ID:
            counts = {key: record["summary"][key] for key in microbiome.SUMMARY_FIELDS}
            status, p_value = record["permanova"]["status"], record["permanova"]["p_value"]
            if (status in microbiome.TEST_STATUS
                    and all(type(value) is int and value > 0 for value in counts.values())
                    and 2 <= counts["groups"] <= min(counts["samples"], microbiome.MAX_GROUPS)
                    and counts["samples"] <= microbiome.MAX_SAMPLES
                    and counts["observed_taxa"] <= counts["taxa"] <= microbiome.MAX_TAXA
                    and (p_value is None or type(p_value) in (int, float) and 0 < p_value <= 1)):
                return {"compute_host": host, "permanova_status": status, "permanova_p_value": p_value, **counts}
        if workflow_id == ligand_docking.WORKFLOW_ID:
            if record["target"] != ligand_docking.TARGET:
                return None
            summary = record["summary"]
            poses, score = summary["poses"], summary["top_score_kcal_mol"]
            top, observed = summary["top_contact_residues"], summary["input_contact_residues"]
            if (type(poses) is int and 1 <= poses <= hsp90_case.POSE_LIMIT
                    and type(score) in (int, float) and math.isfinite(score)
                    and type(top) is int and 0 <= top <= ligand_docking.RESIDUES
                    and (observed is None or type(observed) is int and 0 <= observed <= ligand_docking.RESIDUES)):
                return {"compute_host": host, "target": ligand_docking.TARGET, "poses": poses,
                        "top_score_kcal_mol": score, "top_contact_residues": top, "input_contact_residues": observed}
        if workflow_id == hsp90_case.WORKFLOW_ID:
            if (record["pdb"], record["ligand"]) != ("2XHT", "C0Y"):
                return None
            summary = record["summary"]
            keys = ("contact_residues", "poses", "top_score_kcal_mol", "top_rmsd_angstrom",
                    "best_rmsd_angstrom", "best_pose_rank", "within_2a")
            stats = {key: summary[key] for key in keys}
            if (all(type(stats[key]) is int for key in ("contact_residues", "poses", "best_pose_rank", "within_2a"))
                    and 1 <= stats["best_pose_rank"] <= stats["poses"] <= hsp90_case.POSE_LIMIT
                    and 1 <= stats["contact_residues"] <= 213 and 0 <= stats["within_2a"] <= stats["poses"]
                    and 0 <= stats["best_rmsd_angstrom"] <= stats["top_rmsd_angstrom"] <= 100
                    and -100 < stats["top_score_kcal_mol"] < 100):
                return {"compute_host": host, "pdb": "2XHT", "ligand": "C0Y", **stats}
        if workflow_id == docking_benchmark.WORKFLOW_ID:
            cases = record["cases"]
            if not isinstance(cases, list) or len(cases) != len(docking_benchmark.CASES):
                return None
            rows = []
            for case, item in zip(docking_benchmark.CASES, cases, strict=True):
                if (item["case_id"], item["pdb"], item["ligand"]) != (case.case_id, case.pdb, case.ligand):
                    return None
                rank, poses, valid = (item[k] for k in ("best_pose_rank", "poses", "valid_pose_count"))
                top, best = item["top_rmsd_angstrom"], item["best_rmsd_angstrom"]
                first_ok, first_hit, any_hit = (item[k] for k in ("top1_valid", "top1_success", "best_pose_success"))
                threshold = docking_benchmark.RMSD_THRESHOLD
                if not (all(type(v) is int for v in (rank, poses, valid)) and 1 <= rank <= poses <= docking_benchmark.POSE_LIMIT
                        and all(type(v) is bool for v in (first_ok, first_hit, any_hit))
                        and int(first_ok) <= valid <= poses - int(not first_ok)
                        and all(type(v) in (int, float) for v in (top, best)) and 0 <= best <= top <= 100
                        and (rank == 1) == (best == top) and first_hit == (first_ok and top <= threshold)
                        and (not first_hit or any_hit) and (not any_hit or (valid and best <= threshold))
                        and (valid != poses or any_hit == (best <= threshold))):
                    return None
                rows.append({"case_id": case.case_id, "pdb": case.pdb, "ligand": case.ligand,
                             "poses": poses, "valid_pose_count": valid, "best_pose_rank": rank,
                             "top_rmsd_angstrom": top, "best_rmsd_angstrom": best,
                             "top1_valid": first_ok, "top1_success": first_hit, "best_pose_success": any_hit})
            summary = docking_benchmark.summarize(rows)
            if record["summary"] == summary:
                return {"compute_host": host, **summary, "case_results": rows}
        if workflow_id == atac_differential.WORKFLOW_ID:
            summary = record["summary"]
            names = ("samples", "total_features", "tested", "up", "down", "filtered", "unavailable")
            counts = {key: summary[key] for key in names}
            if (all(type(value) is int and 0 <= value <= atac_consensus.MAX_PEAKS for value in counts.values())
                    and 6 <= counts["samples"] <= atac_consensus.MAX_SAMPLES
                    and counts["total_features"] == counts["tested"] + counts["filtered"] + counts["unavailable"]
                    and 0 < counts["tested"] <= atac_differential.MAX_TEST_PEAKS
                    and counts["up"] + counts["down"] <= counts["tested"]):
                return {"compute_host": host, "samples": counts["samples"], "peaks": counts["total_features"],
                        "tested": counts["tested"], "more_accessible": counts["up"], "less_accessible": counts["down"],
                        "low_count": counts["filtered"], "unavailable": counts["unavailable"], "fdr": differential.ALPHA}
        if workflow_id == atac_consensus.WORKFLOW_ID:
            summary = record["summary"]
            counts = {key: summary[key] for key in ("samples", "peaks", "consensus_bp", "min_samples")}
            if (all(type(value) is int for value in counts.values())
                    and 2 <= counts["samples"] <= atac_consensus.MAX_SAMPLES
                    and 1 <= counts["min_samples"] <= counts["samples"]
                    and 1 <= counts["peaks"] <= min(atac_consensus.MAX_PEAKS, counts["consensus_bp"])
                    and counts["consensus_bp"] <= sum(chip_peaks.AUTOSOMES.values())):
                return {"compute_host": host, **counts}
        if workflow_id == atac_peaks.WORKFLOW_ID:
            summary = record["summary"]
            fields = ("peaks", "fragments", "fragments_in_peaks", "coordinate_duplicates")
            counts = {key: summary[key] for key in fields}
            if (all(type(value) is int and 0 <= value < 2**32 for value in counts.values())
                    and counts["fragments"] > 0 and counts["fragments_in_peaks"] <= counts["fragments"]):
                return {"compute_host": host, **counts, "frip": counts["fragments_in_peaks"] / counts["fragments"]}
        if workflow_id == chip_peaks.WORKFLOW_ID:
            summary = record["summary"]
            counts = {key: summary[key] for key in ("peaks", "chromosomes", "treatment_units", "control_units")}
            if (all(type(n) is int and 0 <= n < 2**32 for n in counts.values())
                    and counts["treatment_units"] > 0 and counts["control_units"] > 0
                    and counts["chromosomes"] <= min(counts["peaks"], 22)):
                return {"compute_host": host, "layout": record["layout"], **counts}
        if workflow_id == rna_count_matrix.WORKFLOW_ID:
            summary = record["summary"]
            counts = {key: summary[key] for key in ("samples", "genes", "zero_count_samples")}
            if (all(type(value) is int for value in counts.values())
                    and 2 <= counts["samples"] <= rna_count_matrix.MAX_SAMPLES
                    and 1 <= counts["genes"] <= rna_counts.MAX_GENES
                    and 0 <= counts["zero_count_samples"] <= counts["samples"]):
                return {"compute_host": host, **counts}
        if workflow_id == rna_counts.WORKFLOW_ID:
            stats = record["summary"]
            counts = {key: stats[key] for key in ("input_units", "assigned", "genes", "spliced_reads")}
            layout = record["layout"]
            if (layout in read_alignment.MODES and all(type(n) is int and 0 <= n < 2**32 for n in counts.values())
                    and 0 < counts["input_units"] and counts["assigned"] <= counts["input_units"]
                    and 0 < counts["genes"] <= rna_counts.MAX_GENES
                    and counts["spliced_reads"] <= (2 if layout == "paired-end" else 1) * counts["input_units"]):
                return {"compute_host": host, "layout": layout, **counts,
                        "assigned_fraction": counts["assigned"] / counts["input_units"]}
        if workflow_id == small_variants.WORKFLOW_ID:
            stats = record["summary"]
            variants = {key: stats[key] for key in ("records", "snps", "indels")}
            autosomes = record["autosomes"]
            if (all(type(value) is int and 0 <= value < 2**32 for value in variants.values())
                    and type(autosomes) is int and 0 < autosomes <= 22
                    and variants["records"] == variants["snps"] + variants["indels"]):
                return {"compute_host": host, "autosomes": autosomes, **variants}
        if workflow_id == bam_coverage.WORKFLOW_ID:
            summary = record["summary"]
            bases, aligned, references = (summary[key] for key in ("reference_bases", "aligned_bases", "references"))
            thresholds = {f"bases_ge_{cutoff}x": summary[f"bases_ge_{cutoff}x"] for cutoff in bam_coverage.DEPTHS}
            covered = tuple(thresholds.values())
            if (all(type(n) is int for n in (bases, aligned, references, *covered)) and
                    0 < references <= bases < 2**63 and 0 <= aligned < 2**63 and
                    0 <= covered[2] <= covered[1] <= covered[0] <= min(bases, aligned)):
                return {"compute_host": host, "references": references, **bam_coverage.coverage_counts(bases, aligned, covered)}
        if workflow_id == read_alignment.WORKFLOW_ID:
            summary = record["summary"]
            counts = {key: summary[key] for key in ("reads", "mapped", "unmapped", "properly_paired")}
            if (record["layout"] in read_alignment.MODES
                    and all(type(value) is int and 0 <= value <= 2 * fastq_qc.MAX_EXPANDED_BYTES for value in counts.values())
                    and counts["reads"] == counts["mapped"] + counts["unmapped"] > 0
                    and counts["properly_paired"] <= counts["mapped"]):
                return {"compute_host": host, "layout": record["layout"], **counts,
                        "mapped_fraction": counts["mapped"] / counts["reads"]}
        if workflow_id == fastq_clean.WORKFLOW_ID:
            summary = record["summary"]
            counts = {key: summary[key] for key in ("input_units", "output_units", "too_short", "high_error")}
            incoming, outgoing = counts["input_units"], counts["output_units"]
            if (summary["layout"] in fastq_clean.MODES
                    and all(type(n) is int and 0 <= n <= fastq_qc.MAX_EXPANDED_BYTES for n in counts.values())
                    and incoming > 0 and outgoing + counts["too_short"] + counts["high_error"] == incoming):
                return {"compute_host": host, "layout": summary["layout"], **counts,
                        "retained_fraction": outgoing / incoming}
        if workflow_id == fastq_qc.WORKFLOW_ID:
            summary = record["summary"]
            counts = {key: summary[key] for key in fastq_qc.SUMMARY_INTS}
            mean_phred = summary["mean_phred"]
            if not all(type(value) is int and 0 <= value <= fastq_qc.MAX_EXPANDED_BYTES for value in counts.values()):
                return None
            reads, bases, called, gc = (counts[key] for key in ("reads", "bases", "called_acgt_bases", "gc_bases"))
            shortest, longest = counts["min_length"], counts["max_length"]
            if (reads > 0 and 1 <= shortest <= longest <= fastq_qc.MAX_READ_LENGTH
                    and reads * shortest <= bases <= reads * longest
                    and 0 <= gc <= called <= bases and called + counts["n_bases"] <= bases
                    and 0 <= counts["q30_bases"] <= counts["q20_bases"] <= bases
                    and counts["profile_positions"] == min(longest, fastq_qc.MAX_PROFILE_POSITIONS)
                    and type(mean_phred) in (int, float) and 0 <= mean_phred <= 93):
                return {"compute_host": host, **counts, "mean_length": bases / reads,
                        "mean_phred": mean_phred, "gc_fraction": gc / called if called else None,
                        "n_fraction": counts["n_bases"] / bases, "q20_fraction": counts["q20_bases"] / bases,
                        "q30_fraction": counts["q30_bases"] / bases}
        if workflow_id == coexpression.WORKFLOW_ID:
            counts = {key: record["summary"][key] for key in coexpression.SUMMARY_INTS}
            target = record["target_gene"]
            if (isinstance(target, str) and coexpression.matrix.GENE.fullmatch(target)
                    and all(type(value) is int and 0 <= value <= coexpression.matrix.MAX_GENES for value in counts.values())
                    and coexpression.matrix.MIN_PAIRED <= counts["samples"] <= coexpression.matrix.MAX_SAMPLES
                    and counts["compared_genes"] > 0
                    and counts["correlated"] + counts["insufficient_pairs"] + counts["constant_input"] == counts["compared_genes"]
                    and counts["positive"] + counts["negative"] <= counts["correlated"]):
                return {"compute_host": host, "target_gene": target, "min_abs_rho": coexpression.MIN_ABS_RHO, **counts}
        if workflow_id == multiomics.WORKFLOW_ID:
            counts = {key: record["summary"][key] for key in multiomics.SUMMARY_FIELDS}
            if (all(type(value) is int and 0 <= value <= multiomics.MAX_GENES for value in counts.values())
                    and multiomics.MIN_PAIRED <= counts["matched_samples"] <= multiomics.MAX_SAMPLES
                    and counts["co_varying_genes"] + counts["opposite_genes"] <= counts["correlated_genes"]
                    and counts["correlated_genes"] + counts["insufficient_pairs"] + counts["constant_input"] == counts["shared_genes"]):
                return {"compute_host": host, "min_rho": multiomics.RHO_THRESHOLD, **counts}
        if workflow_id == survival.WORKFLOW_ID:
            counts = {key: record["summary"][key] for key in survival.SUMMARY_FIELDS}
            test = {key: record["log_rank"][key] for key in survival.TEST_FIELDS}
            if (all(type(value) is int and 0 <= value <= survival.MAX_SAMPLES for value in counts.values())
                    and 2 <= counts["groups"] <= min(survival.MAX_GROUPS, counts["matched_samples"])
                    and counts["events"] + counts["censored"] == counts["matched_samples"]):
                status, statistic, df, p_value = (test[key] for key in survival.TEST_FIELDS)
                if status == "tested":
                    if (type(statistic) not in (int, float) or not math.isfinite(statistic) or statistic < 0
                            or type(df) is not int or df != counts["groups"] - 1
                            or type(p_value) not in (int, float) or not 0 <= p_value <= 1):
                        return None
                elif status not in survival.TEST_MESSAGES or any(value is not None for value in (statistic, df, p_value)):
                    return None
                return {"compute_host": host, **counts, "log_rank": test}
        if workflow_id == methylation.WORKFLOW_ID:
            expected = {"samples": 3, "probes": 4, "beta_observed": 11, "beta_usable": 8, "has_detection": True}
            if record["summary"] == expected:
                return {"compute_host": host, **expected}
        if workflow_id == splicing.WORKFLOW_ID:
            expected = {"events": 5, "samples": 4, "observed_psi": 19, "usable_psi": 17,
                        "low_support_psi": 2, "same_group_pairs_with_agreement": 2}
            if record["summary"] == expected:
                return {"compute_host": host, **expected}
        if workflow_id == atac.WORKFLOW_ID:
            expected = {"cells": 8, "samples": 2, "ignored_noncells": 0, "cells_with_frip": 6, "cells_with_tss": 5,
                        "pass": 3, "fail": 3, "unavailable": 2, "unfiltered": 0}
            if record["summary"] == expected:
                return {"compute_host": host, **expected}
        if workflow_id == pathways.WORKFLOW_ID:
            summary = record["summary"]
            counts = {key: summary[key] for key in ("input_genes", "mapped_genes", "eligible_genes", "terms_tested", "significant")}
            if (summary["analysis"] in pathways.METHODS and all(type(value) is int for value in counts.values())
                    and 0 <= counts["eligible_genes"] <= counts["mapped_genes"] <= counts["input_genes"] <= pathways.MAX_GENES
                    and 0 <= counts["significant"] <= counts["terms_tested"] <= 100_000):
                return {"compute_host": host, "analysis": summary["analysis"], **counts}
        if workflow_id == singlecell_cluster.WORKFLOW_ID:
            counts = {key: record["summary"][key] for key in ("cells", "genes", "samples", "retained", "clusters",
                                                              "annotated_clusters", "marker_rows")}
            if "annotated_cells" in record["summary"]:
                counts.update({key: record["summary"][key] for key in
                               ("annotated_cells", "ambiguous_cells", "tie_resolved_cells")})
                if (not all(type(v) is int for v in counts.values())
                        or counts["tie_resolved_cells"] > counts["annotated_cells"]
                        or counts["annotated_cells"] + counts["ambiguous_cells"] > counts["retained"]):
                    return None
            if record.get("pbmc_review") is not None:
                flags = {k: record["summary"][k] for k in ("dc_flags", "platelet_flags", "conflicting_flags")}
                if (record["settings"]["panel"] != "pbmc" or not all(type(n) is int and n >= 0 for n in flags.values())
                        or sum(flags.values()) > counts["retained"]):
                    return None
                counts.update(flags)
                if (record.get("pbmc_reference") or {}).get("status") == "computed":
                    mapped = {k: record["summary"][k] for k in
                              ("reference_assigned", "reference_unassigned", "reference_disagreements")}
                    if (not all(type(n) is int and n >= 0 for n in mapped.values())
                            or mapped["reference_assigned"] + mapped["reference_unassigned"] != counts["retained"]
                            or mapped["reference_disagreements"] > mapped["reference_assigned"]):
                        return None
                    counts.update(mapped)
                    if "review" in record["pbmc_reference"]:
                        decisions = {k: record["summary"][k] for k in ("reference_supported", "reference_withheld")}
                        if (not all(type(n) is int and n >= 0 for n in decisions.values())
                                or sum(decisions.values()) != counts["reference_assigned"]):
                            return None
                        counts.update(decisions)
                        review = record["pbmc_reference"]["review"]
                        if "recovery" in review:
                            restored = record["summary"]["reference_recovered"]
                            parts = review["recovery"]["counts"]
                            if (type(restored) is not int or not 0 <= restored <= decisions["reference_supported"]
                                    or not isinstance(parts, dict) or set(parts) - {"Platelet"}
                                    or not all(type(n) is int and n >= 0 for n in parts.values())
                                    or sum(parts.values()) != restored
                                    or review["reasons"].get("marker_recovery", 0) != restored):
                                return None
                            counts["reference_recovered"] = restored
                review_fields = ("dc_rescue_candidates", "platelet_rescue_candidates", "rescue_conflicts")
                if any(key in record["summary"] for key in review_fields):
                    review = {key: record["summary"][key] for key in review_fields}
                    if (not all(type(n) is int and n >= 0 for n in review.values())
                            or sum(review.values()) > counts["retained"]):
                        return None
                    counts.update(review)
                if "dc_preliminary" in record["summary"]:
                    mapped = {k: record["summary"][k] for k in ("dc_mapped_genes", "platelet_mapped_genes", "dc_preliminary")}
                    if (not all(type(n) is int and n >= 0 for n in mapped.values())
                            or mapped["dc_mapped_genes"] > 3 or mapped["platelet_mapped_genes"] > 5
                            or not flags["dc_flags"] + flags["conflicting_flags"] <= mapped["dc_preliminary"] <= counts["retained"]):
                        return None
                    counts.update(mapped)
            if (all(type(value) is int and value >= 0 for value in counts.values())
                    and 0 < counts["cells"] <= 10000 and 0 < counts["genes"] <= 40000 and 0 < counts["samples"] <= 20
                    and counts["annotated_clusters"] <= counts["clusters"] <= counts["retained"] <= counts["cells"]
                    and counts["marker_rows"] <= counts["clusters"] * singlecell_cluster.MAX_MARKERS):
                return {"compute_host": host, **counts}
        if workflow_id == pseudobulk.WORKFLOW_ID:
            summary = {key: record["summary"][key] for key in DE_SUMMARY_FIELDS}
            contrast, selection = record["contrast"], record["aggregation"]
            used_cells = selection["cells_used"]
            if (all(type(value) is int and 0 <= value <= 40000 for value in summary.values())
                    and 6 <= summary["samples"] <= 20 and type(used_cells) is int and 6 <= used_cells <= 10000
                    and summary["up"] + summary["down"] <= summary["tested"]
                    and summary["tested"] + summary["filtered"] + summary["unavailable"] == summary["total_features"]
                    and all(differential.GROUP_LABEL.fullmatch(contrast[key]) for key in ("comparison", "reference"))
                    and pseudobulk.POPULATION.fullmatch(selection["target"])):
                return {"compute_host": host, "target": selection["target"], "cells_used": used_cells,
                        "comparison": contrast["comparison"], "reference": contrast["reference"], **summary}
        if workflow_id == spatial_expression.WORKFLOW_ID:
            counts = {key: record["summary"][key] for key in ("spots", "retained", "sections", "genes_mapped", "tested", "significant")}
            if (all(type(value) is int and value >= 0 for value in counts.values())
                    and counts["retained"] <= counts["spots"] <= 10000 and 1 <= counts["sections"] <= 20
                    and counts["genes_mapped"] <= spatial_expression.MAX_MAP_GENES
                    and counts["significant"] <= counts["tested"] <= 800000):
                if "permutation_check" in record:
                    check = record["permutation_check"]
                    values = {k: check[k] for k in ("requested", "tested", "significant")}
                    if (not all(type(v) is int for v in values.values())
                            or not 0 <= values["significant"] <= values["tested"] <= values["requested"]
                            or values["requested"] > counts["genes_mapped"] * counts["sections"]
                            or values["tested"] > counts["tested"]):
                        return None
                    counts["permutation_check"] = values
                return {"compute_host": host, **counts}
        if workflow_id == spatial_regions.WORKFLOW_ID:
            counts = {key: record["summary"][key] for key in ("sections", "paired_sections", "paired_donors",
                                                               "retained_spots", "de_spots", "genes", "tested", "up", "down")}
            status = record["analysis_status"]
            if (status in spatial_regions.STATUS and all(type(value) is int and value >= 0 for value in counts.values())
                    and counts["paired_donors"] <= counts["paired_sections"] <= counts["sections"] <= 20
                    and counts["de_spots"] <= counts["retained_spots"] <= 10000
                    and counts["up"] + counts["down"] <= counts["tested"] <= counts["genes"] <= 40000):
                return {"compute_host": host, "analysis_status": status, **counts}
    except (KeyError, TypeError, ValueError, OSError, OverflowError, RecursionError):
        return None


def teaching_file_part(store: JobStore, job_id: str, name: str, offset: int) -> dict:
    """Read one bounded block of a registered demo result. Never accept a path or a URL."""
    block_size = 192 * 1024
    denied = JobError("该教学结果文件不可用。")
    if type(offset) is not int or offset < 0 or offset % block_size:
        raise denied
    record = store.get(job_id)
    if record["status"] != "completed" or record["plan"]["input_mode"] != "demo":
        raise denied
    if name != "figures.zip" and name not in WORKFLOWS[record["plan"]["id"]].OUTPUTS:
        raise denied
    path = store.artifact(job_id, name)
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_BINARY", 0)
    with os.fdopen(os.open(path, flags), "rb") as stream:
        attr = os.fstat(stream.fileno())
        size = attr.st_size
        if (not stat.S_ISREG(attr.st_mode) or attr.st_nlink != 1 or size > 64 * 1024**2
                or offset and offset >= size):
            raise denied
        result = {"id": job_id, "name": name, "offset": offset, "size": size}
        if offset == 0:
            digest = hashlib.sha256()
            for buf in iter(lambda: stream.read(256 * 1024), b""):
                digest.update(buf)
            result["sha256"] = digest.hexdigest()
        stream.seek(offset)
        result["data"] = base64.b64encode(stream.read(block_size)).decode("ascii")
        return result


def build_server(store: JobStore | None = None, port: int = DEFAULT_WEB_PORT, *,
                 allow_teaching_submit: bool = False, teaching_files: bool = False):
    from mcp.server import MCPServer
    from mcp.server.mcpserver.exceptions import ToolError
    from mcp.types import ToolAnnotations

    if teaching_files and not allow_teaching_submit:
        raise ValueError("File delivery requires a teaching connector")
    if store is None:
        store = JobStore()
    instructions = (
        "For a method recommendation start with list_workflows(scope='primary'). Match one method to the "
        "question, experimental unit, input scale, pairing and batch design. Ask for missing design facts. "
        "Check primary_input_modes for real-data access. Never substitute a demo for an unavailable input. "
        "Use the full catalog for requested processing, QC, exploration or examples. "
        "Do not chain unrelated tests or select methods by the smallest P value. Respect method_scope "
        "on the actual plan and result. State the unit and relevant boundary. A candidate label, "
        "correlation or predicted score is exploratory. A successful example only checks its own scenario. "
    )
    if allow_teaching_submit:
        instructions += "Submit it if the user asks to run the example, then check the job for the in-chat result summary. "
    else:
        instructions += ("Use prepare_pathway_enrichment with optional UTF-8 table text to prepare a real enrichment job. "
                         "Use prepare_singlecell_clustering to reuse a completed uploaded single-cell QC job. "
                         "Use prepare_singlecell_pseudobulk for differential expression on a selected uploaded cluster. "
                         "Use prepare_spatial_expression to reuse an uploaded spatial QC job. "
                         "Use prepare_spatial_region_comparison for annotated regions of an uploaded spatial QC job. "
                         "Use prepare_proteomics_differential to compare samples from an uploaded protein QC job. "
                         "Use prepare_metabolomics_differential to compare two groups from an uploaded metabolomics QC job. "
                         "Use prepare_microbiome_overview with small abundance and group tables. "
                         "Use prepare_multiomics_overview with matched RNA and protein abundance tables. "
                         "Use prepare_coexpression to rank genes correlated with a target in normalized expression. "
                         "Use prepare_fastq_qc to summarize FASTQ read quality and prepare_fastq_cleaning to trim adapters and filter single-end or paired-end reads. "
                         "Use prepare_read_alignment for coordinate-sorted BAM and prepare_bam_coverage for read depth and coverage. "
                         "Use prepare_survival_analysis with right-censored follow-up and group tables. "
                         "Use prepare_vcf_overview for a demo or a small public VCF excerpt. "
                         "Use prepare_gwas_overview to plot uploaded human GWAS summary statistics. "
                         "Use prepare_cnv_overview to summarize human log2 copy-number segments. "
                         "Use prepare_peak_annotation to annotate human GRCh38 peaks from BED text. "
                         "Use prepare_interval_overlap to compare BED intervals from the same reference assembly. "
                         "Share the review link for the user to approve the plan on the compute-host webpage. ")
    instructions += ("Browser links need the configured SSH browser tunnel. "
                     "State job status first. Report only values present in the result, with units and denominators. "
                     "Identify demonstrations and missing results. Include the report and figure_package links when available. "
                     "Do not infer GPU use, data access or installed dependencies from a workflow listing.")
    server = MCPServer("BioAgent Skills", instructions=instructions)
    read_only = ToolAnnotations(read_only_hint=True, open_world_hint=False)

    @server.tool(annotations=read_only)
    def list_workflows(scope: Literal["all", "primary"] = "all") -> dict[str, list[dict[str, Any]]]:
        """Use primary for the research shortlist. An empty primary_input_modes means no primary data route here."""
        entries = []
        for key, module in WORKFLOWS.items():
            if key not in methods.METHODS or (scope == "primary" and key not in methods.PRIMARY):
                continue
            for entry in module.describe_workflows():
                modes = [mode for mode in entry["input_modes"] if not allow_teaching_submit or mode == "demo"]
                info = methods.guidance(key)
                primary_modes = [m for m in modes if m in info.get("primary_modes", ())]
                entries.append({**entry, "connector_input_modes": modes, "method_scope": info,
                                "primary_input_modes": primary_modes,
                                "approval": ("teaching-only" if allow_teaching_submit else "web") if modes else "unavailable"})
        return {"workflows": entries}

    @server.tool(annotations=read_only)
    def find_transcriptomics_tools(software_id: str = "") -> dict[str, Any]:
        """List reviewed transcriptomics software, or read an official installation guide by catalog ID. This does not install anything."""
        selected = software_id.strip().casefold()
        if selected and selected not in TRANSCRIPTOMICS_TOOLS:
            raise ToolError("可查阅的工具有：" + "、".join(TRANSCRIPTOMICS_TOOLS))
        software = []
        for tool_id in ((selected,) if selected else TRANSCRIPTOMICS_TOOLS):
            recipe = bioinstall.load_recipe(tool_id)
            item = {key: recipe[key] for key in ("id", "name", "summary", "tasks")}
            item["automatic_install"] = recipe["install"]["automatic"]
            if selected:
                item["recipe"] = bioinstall.build_plan(recipe)
            software.append(item)
        return {"software": software, "note": "安装指引和可执行分析流程分别登记。请通过 list_workflows 查询可执行分析。"}

    planning = ToolAnnotations(
        read_only_hint=False, destructive_hint=False, idempotent_hint=False, open_world_hint=False,
    )

    @server.tool(annotations=planning)
    def prepare_trajectory_analysis(request: str = trajectory.DEFAULT_REQUEST) -> dict[str, Any]:
        """Save a pending plan for the built-in teaching trajectory and return its job ID and browser link."""
        try:
            return browser_job(store.create(request), port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_hsp90_case() -> dict[str, Any]:
        """Prepare the fixed public human Hsp90 2XHT structure-contact analysis and redock known ligand C0Y. Confirm in the web workbench, then use get_job for the report, ZIP and pose RMSD summary."""
        try:
            return browser_job(store.create(hsp90_case.DEFAULT_REQUEST, workflow_id=hsp90_case.WORKFLOW_ID), port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_docking_benchmark() -> dict[str, Any]:
        """Prepare the fixed 2XHT, 3MXF, 1M17 and 1IEP redocking benchmark. Follow the connector approval mode. Use get_job for rank-1 and any-pose recovery, PoseBusters checks, per-case RMSD, report, CSV and ZIP. No uploads."""
        try:
            return browser_job(store.create(docking_benchmark.DEFAULT_REQUEST, workflow_id=docking_benchmark.WORKFLOW_ID), port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_hsp90_ligand_docking(protein_pdb: str | None = None, ligand_sdf: str | None = None,
                                    shared_frame: bool = False) -> dict[str, Any]:
        """Prepare Hsp90α N-terminal domain (residues 12–223) docking of a single 3D small molecule. Call without arguments for a direct browser upload link, especially for large or private files. For direct MCP submission, pass exact ASCII contents of both PDB and SDF, preserving newlines and the SDF terminator. Set shared_frame only for a ligand placed in the receptor coordinate system. Confirm in the browser, then retrieve results via get_job."""
        if allow_teaching_submit:
            raise ToolError("教学连接器只接受内置案例。请使用管理员部署的工作台上传自己的数据。")
        if protein_pdb is None and ligand_sdf is None:
            return {"status": "upload_required", "upload_url": f"http://127.0.0.1:{port}/#workflow={ligand_docking.WORKFLOW_ID}",
                    "workflow": ligand_docking.WORKFLOW_ID}
        try:
            protein = ligand_docking.text_upload(protein_pdb, ligand_docking.MAX_PROTEIN, "PDB")
            ligand = ligand_docking.text_upload(ligand_sdf, ligand_docking.MAX_LIGAND, "SDF")
            return browser_job(store.create(ligand_docking.DEFAULT_REQUEST, workflow_id=ligand_docking.WORKFLOW_ID,
                                            docking_protein=protein, docking_ligand=ligand,
                                            docking_shared_frame=shared_frame), port)
        except (JobError, ligand_docking.DockingInputError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_expression_qc(request: str = expression.DEFAULT_REQUEST) -> dict[str, Any]:
        """Save a pending quality-control plan for the built-in expression count matrix."""
        try:
            return browser_job(store.create(request, workflow_id=expression.WORKFLOW_ID), port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_bulk_differential_expression(request: str | None = None, source_job_id: str | None = None,
                                             groups_tsv: str | None = None, comparison: str | None = None,
                                             reference: str | None = None) -> dict[str, Any]:
        """Prepare the built-in example or two-group differential expression from a completed RNA count matrix. For a custom job supply its ID, sample grouping TSV, comparison and reference, then confirm in the browser."""
        if source_job_id is None:
            if any(value is not None for value in (groups_tsv, comparison, reference)):
                raise ToolError("请同时提供已合并的 RNA-seq 计数矩阵任务编号。")
            request = differential.DEFAULT_REQUEST if request is None else request
        else:
            if allow_teaching_submit:
                raise ToolError("真实任务请使用默认审阅连接。")
            if groups_tsv is None or len(groups_tsv) > differential.MAX_GROUP_BYTES:
                raise ToolError("请提供最多 16 KiB 的样本分组 TSV。")
            request = "进行差异表达分析" if request is None else request
        try:
            job = store.create(request, workflow_id=differential.WORKFLOW_ID,
                               rna_matrix_parent=source_job_id, groups=groups_tsv.encode("utf-8") if groups_tsv is not None else None,
                               comparison=comparison, reference=reference)
            return browser_job(job, port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_table_plot(chart: str = "scatter", theme: str = "paper", request: str = plots.DEFAULT_REQUEST) -> dict[str, Any]:
        """Prepare a built-in scatter, line, box, or histogram example. Theme is paper or slides. Use the browser for private tables."""
        try:
            record = store.create(request, workflow_id=plots.WORKFLOW_ID, plot_options={"chart": chart, "theme": theme})
            return browser_job(record, port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_geo_import_demo() -> dict[str, Any]:
        """Prepare a synthetic GEO import example. To import a public GSE accession use the browser workbench."""
        return browser_job(store.create(geo_import.DEFAULT_REQUEST, workflow_id=geo_import.WORKFLOW_ID), port)

    @server.tool(annotations=planning)
    def prepare_gene_annotation_demo() -> dict[str, Any]:
        """Prepare a synthetic example of mapping human gene identifiers. Upload a real table in the workbench."""
        return browser_job(store.create(gene_annotation.DEFAULT_REQUEST, workflow_id=gene_annotation.WORKFLOW_ID), port)

    @server.tool(annotations=planning)
    def prepare_geo_reproduction_demo() -> dict[str, Any]:
        """Prepare the synthetic study report; choose samples for real GEO reports in the browser."""
        return browser_job(store.create(geo_study.DEFAULT_REQUEST, workflow_id=geo_study.WORKFLOW_ID), port)

    @server.tool(annotations=planning)
    def prepare_singlecell_qc_demo() -> dict[str, Any]:
        """Prepare synthetic single-cell QC and UMAP. Submit de-identified H5AD files in the workbench."""
        return browser_job(store.create(singlecell.DEFAULT_REQUEST, workflow_id=singlecell.WORKFLOW_ID), port)

    @server.tool(annotations=planning)
    def prepare_spatial_qc_demo() -> dict[str, Any]:
        """Prepare a synthetic human spatial RNA QC example. Submit a de-identified H5AD in the workbench."""
        return browser_job(store.create(spatial.DEFAULT_REQUEST, workflow_id=spatial.WORKFLOW_ID), port)

    @server.tool(annotations=planning)
    def prepare_proteomics_qc_demo() -> dict[str, Any]:
        """Prepare an abundance matrix QC example. Upload user data in the workbench."""
        return browser_job(store.create(proteomics.DEFAULT_REQUEST, workflow_id=proteomics.WORKFLOW_ID), port)

    @server.tool(annotations=planning)
    def prepare_proteomics_differential(source_job_id: str | None = None, groups_tsv: str | None = None,
                                        comparison: str | None = None, reference: str | None = None,
                                        min_abs_log2fc: float = 0.0, limma_treat: bool = False,
                                        moderated_primary: bool = False) -> dict[str, Any]:
        """Prepare demo or reuse protein QC with sample_id/group TSV and optional pair_id. Prespecify |log2 FC| margin (0–10). For independent or paired uploads, moderated_primary uses limma eBayes at zero or TREAT above zero, strict Holm 0.025. Alternative limma_treat adds sensitivity only for independent positive-margin uploads. Both options need 100 complete testable proteins and R/limma/statmod. Use protein-holm.csv for strict calls, BH for screening. Approve real plans on the web."""
        if moderated_primary and (source_job_id is None or limma_treat):
            raise ToolError("limma 主分析需要已有蛋白组质控任务，且不能叠加 TREAT 复核。")
        if limma_treat and (source_job_id is None or min_abs_log2fc <= 0):
            raise ToolError("TREAT 复核需要上传的独立样本和大于 0 的变化阈值。")
        if not 0 <= min_abs_log2fc <= 10:
            raise ToolError("最小绝对 log₂ 倍数变化须为 0 至 10。")
        if source_job_id is None:
            if any(value is not None for value in (groups_tsv, comparison, reference)):
                raise ToolError("分析自带数据时请提供已完成的蛋白组质控任务编号。")
            return browser_job(store.create(proteomics_differential.DEFAULT_REQUEST,
                                            workflow_id=proteomics_differential.WORKFLOW_ID,
                                            protein_min_abs_log2fc=min_abs_log2fc), port)
        if allow_teaching_submit:
            raise ToolError("真实任务请使用默认审阅连接，或从网页上传蛋白丰度和分组 TSV。")
        if groups_tsv is None or len(groups_tsv) > proteomics.MAX_GROUP_BYTES:
            raise ToolError("请提供最多 16 KiB 的样本分组 TSV。")
        try:
            job = store.create(proteomics_differential.TITLE, workflow_id=proteomics_differential.WORKFLOW_ID,
                               groups=groups_tsv.encode("utf-8"), comparison=comparison, reference=reference,
                               protein_qc_parent=source_job_id, protein_min_abs_log2fc=min_abs_log2fc,
                               protein_limma_treat=limma_treat, protein_moderated_primary=moderated_primary)
            return browser_job(job, port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_metabolomics_qc_demo() -> dict[str, Any]:
        """Prepare a synthetic peak area and injection order QC example. Upload real tables in the workbench."""
        return browser_job(store.create(metabolomics.DEFAULT_REQUEST, workflow_id=metabolomics.WORKFLOW_ID), port)

    @server.tool(annotations=planning)
    def prepare_metabolomics_differential(source_job_id: str | None = None, groups_tsv: str | None = None,
                                          comparison: str | None = None, reference: str | None = None) -> dict[str, Any]:
        """Prepare a two-group demo or reuse a completed uploaded metabolomics peak QC job. Provide sample_id/group TSV for the two groups of study samples. Approve real plans in the browser."""
        if source_job_id is None:
            if any(value is not None for value in (groups_tsv, comparison, reference)):
                raise ToolError("分析自带数据时请提供已完成的代谢组质控任务编号。")
            return browser_job(store.create(metabolomics_differential.DEFAULT_REQUEST,
                                            workflow_id=metabolomics_differential.WORKFLOW_ID), port)
        if allow_teaching_submit:
            raise ToolError("真实任务请使用默认审阅连接，或从网页上传峰面积和分组 TSV。")
        if groups_tsv is None or len(groups_tsv) > metabolomics_differential.MAX_GROUP_BYTES:
            raise ToolError("请提供最多 16 KiB 的样本分组 TSV。")
        try:
            job = store.create(metabolomics_differential.TITLE, workflow_id=metabolomics_differential.WORKFLOW_ID,
                               groups=groups_tsv.encode("utf-8"), comparison=comparison, reference=reference,
                               metabolomics_qc_parent=source_job_id)
            return browser_job(job, port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_microbiome_overview(abundance_table: str | None = None, groups_table: str | None = None,
                                    permanova: bool | None = None) -> dict[str, Any]:
        """Prepare community composition, alpha and Bray–Curtis beta diversity. Omit both tables for a demo. A review connector accepts UTF-8 CSV/TSV text (512 KiB abundance, 16 KiB groups). Set permanova=true only for independent, exchangeable samples. Confirm uploads in the web workbench."""
        if (abundance_table is None) != (groups_table is None):
            raise ToolError("请同时提供物种丰度表和样本分组表。")
        if abundance_table is not None and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。真实数据请从网页上传，或使用默认审阅连接。")
        try:
            inputs = []
            for table, limit in ((abundance_table, microbiome.MAX_MCP_BYTES), (groups_table, microbiome.MAX_GROUP_BYTES)):
                if table is not None and len(table) > limit:
                    raise ToolError("MCP 输入上限为丰度表 512 KiB、分组表 16 KiB。")
                raw = table.encode("utf-8") if table is not None else None
                if raw is not None and len(raw) > limit:
                    raise ToolError("MCP 输入上限为丰度表 512 KiB、分组表 16 KiB。")
                inputs.append(raw)
            request = microbiome.DEFAULT_REQUEST if abundance_table is None else microbiome.TITLE
            job = store.create(request, workflow_id=microbiome.WORKFLOW_ID, table=inputs[0], groups=inputs[1],
                               microbiome_permanova=permanova)
            return browser_job(job, port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    def decode_fastq_input(fastq_text, fastq_gzip_base64):
        if fastq_text is not None and fastq_gzip_base64 is not None:
            raise ToolError("同一端请只提供 FASTQ 文本或 gzip 的 Base64 内容。")
        if (fastq_text is not None or fastq_gzip_base64 is not None) and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。请在网页上传文件，或使用默认审阅连接。")
        limit = fastq_qc.MAX_MCP_BYTES
        message = "MCP 的 FASTQ 输入上限为 512 KiB。较大的文件请在网页上传。"
        try:
            raw = None
            if fastq_text is not None:
                if len(fastq_text) > limit:
                    raise ToolError(message)
                raw = fastq_text.encode("utf-8")
            elif fastq_gzip_base64 is not None:
                if len(fastq_gzip_base64) > 4 * ((limit + 2) // 3):
                    raise ToolError(message)
                raw = base64.b64decode(fastq_gzip_base64.encode("ascii"), validate=True)
                if not raw.startswith(fastq_qc.GZIP_MAGIC):
                    raise ToolError("请提供有效的 FASTQ gzip 文件的 Base64 内容。")
            if raw is not None and len(raw) > limit:
                raise ToolError(message)
            return raw
        except (UnicodeError, binascii.Error) as error:
            raise ToolError("FASTQ 文本编码或 gzip Base64 内容无效。") from error

    @server.tool(annotations=planning)
    def prepare_fastq_qc(fastq_text: str | None = None, fastq_gzip_base64: str | None = None) -> dict[str, Any]:
        """Plan quality control for one Phred+33 FASTQ. Omit both inputs for a demo. The review connector accepts at most 512 KiB of text or decoded gzip. Confirm the plan in the browser."""
        raw = decode_fastq_input(fastq_text, fastq_gzip_base64)
        request = fastq_qc.TITLE if raw is not None else fastq_qc.DEFAULT_REQUEST
        try:
            return browser_job(store.create(request, workflow_id=fastq_qc.WORKFLOW_ID, fastq=raw), port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_fastq_cleaning(r1_text: str | None = None, r2_text: str | None = None,
                               r1_gzip_base64: str | None = None, r2_gzip_base64: str | None = None,
                               adapter_r1: str | None = None, adapter_r2: str | None = None,
                               quality_cutoff: int = fastq_clean.DEFAULT_QUALITY,
                               min_length: int = fastq_clean.DEFAULT_LENGTH) -> dict[str, Any]:
        """Prepare Cutadapt cleaning. Provide R1 for single-end or both mates for paired-end and their 3-prime adapters. The review connector accepts 512 KiB per mate as text or decoded gzip. Omit reads for a paired demo. Confirm in the browser and use get_job to find the cleaned FASTQ archive."""
        r1 = decode_fastq_input(r1_text, r1_gzip_base64)
        r2 = decode_fastq_input(r2_text, r2_gzip_base64)
        options = {"adapter_r1": adapter_r1, "adapter_r2": adapter_r2,
                   "quality_cutoff": quality_cutoff, "min_length": min_length}
        request = fastq_clean.TITLE if r1 is not None else fastq_clean.DEFAULT_REQUEST
        try:
            job = store.create(request, workflow_id=fastq_clean.WORKFLOW_ID, fastq=r1, fastq_r2=r2,
                               fastq_clean_options=options)
            return browser_job(job, port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_read_alignment(source_job_id: str | None = None, reference_fasta: str | None = None,
                               reference_alias: str | None = None, r1_text: str | None = None,
                               r2_text: str | None = None, r1_gzip_base64: str | None = None,
                               r2_gzip_base64: str | None = None) -> dict[str, Any]:
        """Align cleaned DNA reads to a reference. Use a completed cleaning job or provide small cleaned FASTQ inputs (512 KiB per mate). Supply FASTA text up to 512 KiB or a compute-host index alias. Omit all inputs for a paired demo. Approve in the browser, then get_job returns BAM and BAI links."""
        custom = any(value is not None for value in (source_job_id, reference_fasta, reference_alias,
                                                     r1_text, r2_text, r1_gzip_base64, r2_gzip_base64))
        if custom and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。请使用默认审阅连接。")
        if reference_fasta is not None and (not reference_fasta.isascii() or len(reference_fasta) > fastq_qc.MAX_MCP_BYTES):
            raise ToolError("MCP 参考 FASTA 文本须为 ASCII 且不超过 512 KiB。")
        r1 = decode_fastq_input(r1_text, r1_gzip_base64)
        r2 = decode_fastq_input(r2_text, r2_gzip_base64)
        try:
            job = store.create(read_alignment.TITLE if custom else read_alignment.DEFAULT_REQUEST,
                               workflow_id=read_alignment.WORKFLOW_ID, fastq=r1, fastq_r2=r2,
                               alignment_parent=source_job_id, alignment_reference_alias=reference_alias,
                               alignment_reference=reference_fasta.encode("ascii") if reference_fasta is not None else None)
            return browser_job(job, port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_bam_coverage(source_job_id: str | None = None) -> dict[str, Any]:
        """Plan BAM depth and 1x/10x/30x coverage QC using a completed short-read alignment job. Omit its ID for a synthetic demo. Confirm in the browser, then use get_job for metrics and artifact links."""
        if source_job_id is not None and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。请使用默认审阅连接。")
        try:
            job = store.create(bam_coverage.TITLE if source_job_id is not None else bam_coverage.DEFAULT_REQUEST,
                               workflow_id=bam_coverage.WORKFLOW_ID, bam_coverage_parent=source_job_id)
            return browser_job(job, port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_germline_variants(source_job_id: str | None = None) -> dict[str, Any]:
        """Plan research-grade single-sample germline SNP and short indel calling on human autosomes using a completed DNA alignment. Omit its ID for a synthetic demo, approve in the browser, and use get_job to retrieve the VCF and index."""
        if source_job_id is not None and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。请使用默认审阅连接。")
        try:
            job = store.create(small_variants.TITLE if source_job_id is not None else small_variants.DEFAULT_REQUEST,
                               workflow_id=small_variants.WORKFLOW_ID, variant_parent=source_job_id)
            return browser_job(job, port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_rna_gene_counts(source_job_id: str | None = None, reference_alias: str | None = None,
                                reference_fasta: str | None = None, annotation_gtf: str | None = None,
                                sample_id: str = "sample", strand: str = "unstranded") -> dict[str, Any]:
        """Plan HISAT2/featureCounts for one cleaned bulk RNA-seq sample. Provide a completed FASTQ cleaning job and a host reference alias or small FASTA/GTF text. Set strand to unstranded, forward, or reverse. Omit input assets for a paired demo. Approve in the browser."""
        custom = any(item is not None for item in (source_job_id, reference_alias, reference_fasta, annotation_gtf))
        if custom and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。请使用默认审阅连接。")
        assets = []
        for raw in (reference_fasta, annotation_gtf):
            if raw is not None and (len(raw) > fastq_qc.MAX_MCP_BYTES or not raw.isascii()):
                raise ToolError("MCP 的参考 FASTA 和 GTF 文本须为 ASCII，各自最多 512 KiB。")
            assets.append(raw.encode("ascii") if raw is not None else None)
        options = {"sample_id": sample_id, "strand": strand, "reference_alias": reference_alias}
        try:
            job = store.create(rna_counts.TITLE if custom else rna_counts.DEFAULT_REQUEST,
                               workflow_id=rna_counts.WORKFLOW_ID, rna_parent=source_job_id, rna_options=options,
                               rna_reference=assets[0], rna_annotation=assets[1])
            return browser_job(job, port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_rna_count_matrix(source_job_ids: list[str] | None = None) -> dict[str, Any]:
        """Combine 2 to 32 completed bulk RNA-seq gene-count jobs with matching references, genes and library settings. Omit IDs for the demo. Approve in the browser and use get_job to download the matrix."""
        if source_job_ids is not None and allow_teaching_submit:
            raise ToolError("真实任务请使用默认审阅连接。")
        try:
            job = store.create(rna_count_matrix.DEFAULT_REQUEST if source_job_ids is None else rna_count_matrix.TITLE,
                               workflow_id=rna_count_matrix.WORKFLOW_ID, rna_count_job_ids=source_job_ids)
            return browser_job(job, port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_coexpression(expression_table: str | None = None, target_gene: str | None = None) -> dict[str, Any]:
        """Compare one target gene with other genes in a normalized gene-by-sample expression table. Omit both fields for a demo. The review connector accepts CSV/TSV text up to 512 KiB. Confirm the plan in the browser."""
        message = "MCP 的表达矩阵上限为 512 KiB。较大的文件请在网页上传。"
        if expression_table is not None and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。真实数据请从网页上传，或使用默认审阅连接。")
        if expression_table is not None and len(expression_table) > coexpression.matrix.MAX_MCP_BYTES:
            raise ToolError(message)
        try:
            raw = expression_table.encode("utf-8") if expression_table is not None else None
            if raw is not None and len(raw) > coexpression.matrix.MAX_MCP_BYTES:
                raise ToolError(message)
            request = coexpression.DEFAULT_REQUEST if raw is None else coexpression.TITLE
            job = store.create(request, workflow_id=coexpression.WORKFLOW_ID, table=raw, coexpression_target=target_gene)
            return browser_job(job, port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_multiomics_overview(rna_table: str | None = None, protein_table: str | None = None,
                                    protein_zero_is_missing: bool = False) -> dict[str, Any]:
        """Plan matched RNA–protein co-variation. Omit the tables for a teaching demo. The review connector accepts two UTF-8 CSV/TSV texts (up to 512 KiB each). Use the same gene and sample IDs and approve uploads in the browser."""
        if (rna_table is None) != (protein_table is None):
            raise ToolError("请同时提供转录组和蛋白组丰度表。")
        if rna_table is None:
            return browser_job(store.create(multiomics.DEFAULT_REQUEST, workflow_id=multiomics.WORKFLOW_ID,
                                            multiomics_protein_zero_is_missing=protein_zero_is_missing), port)
        if allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。真实数据请从网页上传，或使用默认审阅连接。")
        if max(len(rna_table), len(protein_table)) > multiomics.MAX_MCP_BYTES:
            raise ToolError("MCP 的丰度表上限为每张 512 KiB。请从网页上传较大的表格。")
        try:
            rna, proteins = rna_table.encode("utf-8"), protein_table.encode("utf-8")
            if max(len(rna), len(proteins)) > multiomics.MAX_MCP_BYTES:
                raise ToolError("MCP 的丰度表上限为每张 512 KiB。请从网页上传较大的表格。")
            return browser_job(store.create(multiomics.TITLE, workflow_id=multiomics.WORKFLOW_ID, rna_table=rna,
                                            protein_table=proteins,
                                            multiomics_protein_zero_is_missing=protein_zero_is_missing), port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_survival_analysis(followup_table: str | None = None, groups_table: str | None = None) -> dict[str, Any]:
        """Prepare Kaplan–Meier curves and a global log-rank test. Omit the tables for a demo. The review connector accepts UTF-8 CSV/TSV text up to 512 KiB per table. Use sample_id,time,event (1 event, 0 right-censored) and sample_id,group. Approve the plan in the browser."""
        if (followup_table is None) != (groups_table is None):
            raise ToolError("请同时提供随访表和样本分组表。")
        try:
            if followup_table is None:
                return browser_job(store.create(survival.DEFAULT_REQUEST, workflow_id=survival.WORKFLOW_ID), port)
            if allow_teaching_submit:
                raise ToolError("此连接器只接收教学任务。真实数据请从网页上传，或使用默认审阅连接。")
            limit_message = "MCP 的随访表和分组表上限均为 512 KiB。请从网页上传较大的表格。"
            if max(len(followup_table), len(groups_table)) > survival.MAX_MCP_BYTES:
                raise ToolError(limit_message)
            followup, groups = followup_table.encode("utf-8"), groups_table.encode("utf-8")
            if max(len(followup), len(groups)) > survival.MAX_MCP_BYTES:
                raise ToolError(limit_message)
            return browser_job(store.create(survival.TITLE, workflow_id=survival.WORKFLOW_ID, table=followup,
                                            groups=groups), port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_methylation_qc_demo() -> dict[str, Any]:
        """Prepare a synthetic human Infinium beta-value and detection p-value QC example."""
        return browser_job(store.create(methylation.DEFAULT_REQUEST, workflow_id=methylation.WORKFLOW_ID), port)

    @server.tool(annotations=planning)
    def prepare_splicing_qc_demo() -> dict[str, Any]:
        """Prepare synthetic alternative-splicing PSI, rMATS support and replicate QC."""
        return browser_job(store.create(splicing.DEFAULT_REQUEST, workflow_id=splicing.WORKFLOW_ID), port)

    @server.tool(annotations=planning)
    def prepare_scatac_qc_demo() -> dict[str, Any]:
        """Prepare a synthetic human single-cell ATAC fragment, FRiP and TSS QC example."""
        return browser_job(store.create(atac.DEFAULT_REQUEST, workflow_id=atac.WORKFLOW_ID), port)

    @server.tool(annotations=planning)
    def prepare_pathway_enrichment(analysis: Literal["ora", "prerank"] = "ora",
                                   collection: Literal["both", "go", "go_bp", "go_mf", "go_cc", "reactome"] = "both",
                                   table: str | None = None, gene_fdr: float | None = None,
                                   min_abs_log2fc: float | None = None) -> dict[str, Any]:
        """Prepare human GO or Reactome ORA or preranked GSEA. Omit table for a demo. A trusted review connector accepts inline CSV/TSV/RNK text up to 512 KiB, requiring approval in the web workbench."""
        if table is not None and allow_teaching_submit:
            raise ToolError("此连接器仅提交教学示例。可到网页上传文件，或使用支持真实富集计划的默认连接模式。")
        if table is not None and len(table) > pathways.MAX_MCP_BYTES:
            raise ToolError("MCP 表格上限为 512 KiB。更大的文件请从网页上传。")
        options = {"analysis": analysis, "collection": collection}
        if gene_fdr is not None:
            options["gene_fdr"] = gene_fdr
        if min_abs_log2fc is not None:
            options["min_abs_log2fc"] = min_abs_log2fc
        try:
            raw = table.encode("utf-8") if table is not None else None
            if raw is not None and len(raw) > pathways.MAX_MCP_BYTES:
                raise ToolError("MCP 表格上限为 512 KiB。更大的文件请从网页上传。")
            request = pathways.METHODS[analysis]
            return browser_job(store.create(request, workflow_id=pathways.WORKFLOW_ID, table=raw, pathway_options=options), port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_singlecell_clustering(source_job_id: str | None = None, resolution: float = singlecell_cluster.DEFAULT_RESOLUTION,
                                      panel: Literal["none", "pbmc", "custom"] | None = None,
                                      marker_table: str | None = None) -> dict[str, Any]:
        """Prepare Leiden clustering from H5AD QC or a demo. For human PBMC uploads, panel=pbmc adds six-lineage reference candidates if coverage permits. Use reviewed_candidate in pbmc-reference.csv. Audit recovered candidates in pbmc-recovered.csv and withheld cells in pbmc-needs-review.csv. No relabeling. Custom TSV fields are cell_type and gene_symbol. Approve real jobs on the web."""
        if source_job_id is not None and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。真实数据可在网页提交，或使用默认审阅连接。")
        if marker_table is not None and len(marker_table) > singlecell_cluster.MAX_MARKER_BYTES:
            raise ToolError("标记面板不得超过 64 KiB。")
        options = {"resolution": resolution}
        if panel is not None:
            options["panel"] = panel
        try:
            markers = marker_table.encode("utf-8") if marker_table is not None else None
            request = singlecell_cluster.DEFAULT_REQUEST if source_job_id is None else singlecell_cluster.TITLE
            job = store.create(request, workflow_id=singlecell_cluster.WORKFLOW_ID, clustering_options=options,
                               clustering_parent=source_job_id, marker_panel=markers)
            return browser_job(job, port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_singlecell_pseudobulk(source_job_id: str | None = None, cluster: str | None = None,
                                     groups_tsv: str | None = None, comparison: str | None = None,
                                     reference: str | None = None, min_cells: int = pseudobulk.DEFAULT_MIN_CELLS) -> dict[str, Any]:
        """Prepare a paired demo, or use a completed H5AD clustering job, cluster ID and sample-level group TSV. Approve real jobs on the web."""
        if source_job_id is None:
            if any(value is not None for value in (cluster, groups_tsv, comparison, reference)) or min_cells != pseudobulk.DEFAULT_MIN_CELLS:
                raise ToolError("自带数据请提供源聚类任务编号。")
            return browser_job(store.create(pseudobulk.DEFAULT_REQUEST, workflow_id=pseudobulk.WORKFLOW_ID), port)
        if allow_teaching_submit:
            raise ToolError("真实任务请使用默认审阅连接，或从网页上传带细胞类型列的 H5AD。")
        if groups_tsv is None or len(groups_tsv) > pseudobulk.MAX_GROUP_BYTES:
            raise ToolError("请提供最多 16 KiB 的样本分组 TSV。")
        try:
            job = store.create(pseudobulk.TITLE, workflow_id=pseudobulk.WORKFLOW_ID, groups=groups_tsv.encode("utf-8"),
                               pseudobulk_parent=source_job_id, pseudobulk_options={"cell_type": cluster, "comparison": comparison,
                                                                                   "reference": reference, "min_cells": min_cells})
            return browser_job(job, port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_spatial_expression(source_job_id: str | None = None, genes: list[str] | None = None) -> dict[str, Any]:
        """Prepare section-wise Moran screens. Prespecify up to six genes for maps and a separate 999-permutation check where eligible, or omit for automatic maps only. Uploaded QC jobs require browser approval."""
        if source_job_id is not None and allow_teaching_submit:
            raise ToolError("真实任务请使用默认审阅连接，或从网页上传 H5AD。")
        try:
            job = store.create(spatial_expression.DEFAULT_REQUEST, workflow_id=spatial_expression.WORKFLOW_ID,
                               spatial_parent=source_job_id, spatial_expression_options={"genes": [] if genes is None else genes})
            return browser_job(job, port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_spatial_region_comparison(source_job_id: str | None = None, region_column: str | None = None,
                                          comparison: str | None = None, reference: str | None = None,
                                          donors_tsv: str | None = None, min_spots: int = spatial_regions.DEFAULT_MIN_SPOTS) -> dict[str, Any]:
        """Plan a demo or compare annotations in a completed spatial QC job. Provide optional section_id/donor_id TSV for paired analysis. Approve real plans in the browser."""
        if source_job_id is None:
            if any(value is not None for value in (region_column, comparison, reference, donors_tsv)) or min_spots != spatial_regions.DEFAULT_MIN_SPOTS:
                raise ToolError("自带数据请提供已完成的空间质控任务编号。")
            return browser_job(store.create(spatial_regions.DEFAULT_REQUEST, workflow_id=spatial_regions.WORKFLOW_ID), port)
        if allow_teaching_submit:
            raise ToolError("真实任务请使用默认审阅连接，或从网页上传 H5AD。")
        if donors_tsv is not None and len(donors_tsv) > spatial_regions.MAX_DONOR_BYTES:
            raise ToolError("供体映射表大小上限为 4 KiB。")
        options = {"region_column": region_column, "comparison": comparison, "reference": reference, "min_spots": min_spots}
        try:
            donors = donors_tsv.encode("utf-8") if donors_tsv is not None else None
            job = store.create(spatial_regions.DEFAULT_REQUEST, workflow_id=spatial_regions.WORKFLOW_ID,
                               spatial_parent=source_job_id, spatial_region_options=options, section_donors=donors)
            return browser_job(job, port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_vcf_overview(vcf_text: str | None = None, pass_only: bool = False,
                             min_qual: float | None = None) -> dict[str, Any]:
        """Plan human VCF summary and optional PASS/QUAL filtering. Omit vcf_text for the demo. Use complete public VCF text up to 512 KiB or upload .vcf/.vcf.gz in the web workbench. Approve real plans in the browser."""
        if vcf_text is not None and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。请在网页提交真实数据，或使用默认审阅连接。")
        if vcf_text is not None and len(vcf_text) > vcf_overview.MAX_MCP_BYTES:
            raise ToolError("MCP 的 VCF 文本上限为 512 KiB。请在网页上传该文件。")
        try:
            raw = vcf_text.encode("utf-8") if vcf_text is not None else None
            if raw is not None and len(raw) > vcf_overview.MAX_MCP_BYTES:
                raise ToolError("MCP 的 VCF 文本上限为 512 KiB。请在网页上传该文件。")
            job = store.create(vcf_overview.DEFAULT_REQUEST if raw is None else vcf_overview.TITLE,
                               workflow_id=vcf_overview.WORKFLOW_ID, vcf=raw,
                               vcf_options={"pass_only": pass_only, "min_qual": min_qual})
            return browser_job(job, port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_cnv_overview(segment_table: str | None = None, threshold: float | None = None) -> dict[str, Any]:
        """Summarize human log2 copy-number segments with 1-based inclusive coordinates. Omit the table for a demo. The review connector accepts up to 512 KiB of UTF-8 SEG/CSV/TSV text. The optional symmetric log2 cutoff defaults to 0.2. Approve the plan in the browser."""
        if segment_table is not None and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。真实数据请从网页上传，或使用默认审阅连接。")
        message = "MCP 的拷贝数分段表上限为 512 KiB。较大的文件请在网页上传。"
        if segment_table is not None and len(segment_table) > cnv.MAX_MCP_BYTES:
            raise ToolError(message)
        try:
            raw = segment_table.encode("utf-8") if segment_table is not None else None
            if raw is not None and len(raw) > cnv.MAX_MCP_BYTES:
                raise ToolError(message)
            job = store.create(cnv.DEFAULT_REQUEST if raw is None else cnv.TITLE, workflow_id=cnv.WORKFLOW_ID,
                               table=raw, cnv_threshold=threshold)
            return browser_job(job, port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_gwas_overview(summary_table: str | None = None, p_threshold: float | None = None) -> dict[str, Any]:
        """Plot one human GWAS summary table. Omit it for a demo. The review connector accepts UTF-8 CSV/TSV text up to 512 KiB. The optional P threshold defaults to 5e-8. Confirm the plan in the browser."""
        if summary_table is not None and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。真实数据请从网页上传，或使用默认审阅连接。")
        message = "MCP 的 GWAS 汇总表上限为 512 KiB。较大的文件请在网页上传。"
        if summary_table is not None and len(summary_table) > gwas.MAX_MCP_BYTES:
            raise ToolError(message)
        try:
            raw = summary_table.encode("utf-8") if summary_table is not None else None
            if raw is not None and len(raw) > gwas.MAX_MCP_BYTES:
                raise ToolError(message)
            job = store.create(gwas.DEFAULT_REQUEST if raw is None else gwas.TITLE, workflow_id=gwas.WORKFLOW_ID,
                               table=raw, gwas_threshold=p_threshold)
            return browser_job(job, port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_interval_overlap(bed_a: str | None = None, bed_b: str | None = None) -> dict[str, Any]:
        """Compare two interval sets from the same reference assembly. Omit both inputs for a demo. The review connector accepts up to 512 KiB of UTF-8 BED text per file. Run the plan after browser approval."""
        if (bed_a is None) != (bed_b is None):
            raise ToolError("请同时提供区间文件 A 和 B。")
        try:
            if bed_a is None:
                return browser_job(store.create(interval_overlap.DEFAULT_REQUEST, workflow_id=interval_overlap.WORKFLOW_ID), port)
            if allow_teaching_submit:
                raise ToolError("此连接器只接收教学任务。真实数据请从网页上传，或使用默认审阅连接。")
            limit = interval_overlap.MAX_MCP_BYTES
            message = "MCP 的 BED 文本上限为每份 512 KiB。较大的文件请在网页上传。"
            if max(len(bed_a), len(bed_b)) > limit:
                raise ToolError(message)
            raw_a, raw_b = bed_a.encode("utf-8"), bed_b.encode("utf-8")
            if max(len(raw_a), len(raw_b)) > limit:
                raise ToolError(message)
            job = store.create(interval_overlap.TITLE, workflow_id=interval_overlap.WORKFLOW_ID, bed_a=raw_a, bed_b=raw_b)
            return browser_job(job, port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_chipseq_peaks(treatment_job_id: str | None = None, control_job_id: str | None = None,
                              qvalue: float = .05, fragment_length: int = chip_peaks.DEFAULT_FRAGMENT) -> dict[str, Any]:
        """Plan MACS3 narrow peak calling from a ChIP GRCh38 alignment and its matched Input alignment. Omit both jobs for a synthetic demo. Confirm in the browser and use get_job for the narrowPeak output."""
        custom = treatment_job_id is not None or control_job_id is not None
        if custom and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。请使用默认审阅连接。")
        try:
            job = store.create(chip_peaks.TITLE if custom else chip_peaks.DEFAULT_REQUEST,
                               workflow_id=chip_peaks.WORKFLOW_ID, chip_treatment=treatment_job_id,
                               chip_control=control_job_id, chip_options={"qvalue": qvalue, "fragment_length": fragment_length})
            return browser_job(job, port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_bulk_atac_peaks(source_job_id: str | None = None, qvalue: float = atac_peaks.DEFAULT_QVALUE) -> dict[str, Any]:
        """Plan bulk ATAC-seq narrow peaks and fragment-based FRiP from a completed paired-end GRCh38 alignment. Omit source_job_id for a synthetic demo. Confirm in the browser, then use get_job."""
        if source_job_id is not None and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。请使用默认审阅连接。")
        try:
            job = store.create(atac_peaks.TITLE if source_job_id is not None else atac_peaks.DEFAULT_REQUEST,
                               workflow_id=atac_peaks.WORKFLOW_ID, atac_peaks_parent=source_job_id,
                               atac_peaks_options={"qvalue": qvalue})
            return browser_job(job, port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_atac_consensus(source_job_ids: list[str] | None = None, min_samples: int = 2,
                               sample_ids: list[str] | None = None) -> dict[str, Any]:
        """Prepare a shared ATAC peak BED and a raw peak-by-sample fragment-count matrix from 2–16 completed bulk ATAC peak jobs. Provide matching unique sample IDs or use defaults. Omit jobs for a two-sample demo and approve in the browser."""
        if source_job_ids is not None and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。请使用默认审阅连接。")
        try:
            job = store.create(atac_consensus.TITLE if source_job_ids is not None else atac_consensus.DEFAULT_REQUEST,
                               workflow_id=atac_consensus.WORKFLOW_ID, atac_consensus_parents=source_job_ids,
                               atac_consensus_options={"min_samples": min_samples, "sample_ids": sample_ids})
            return browser_job(job, port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_atac_differential(source_job_id: str | None = None, groups_tsv: str | None = None,
                                  comparison: str | None = None, reference: str | None = None) -> dict[str, Any]:
        """Plan two-group ATAC-seq differential accessibility from a completed consensus matrix and sample_id/group TSV. Optional TSV columns are pair_id and batch. Supply both comparison and reference. Omit all inputs for a synthetic demo."""
        custom = any(value is not None for value in (source_job_id, groups_tsv, comparison, reference))
        if custom and allow_teaching_submit:
            raise ToolError("真实任务请使用默认审阅连接。")
        if groups_tsv is not None and len(groups_tsv) > differential.MAX_GROUP_BYTES:
            raise ToolError("样本分组 TSV 不能超过 16 KiB。")
        try:
            job = store.create(atac_differential.TITLE if custom else atac_differential.DEFAULT_REQUEST,
                               workflow_id=atac_differential.WORKFLOW_ID, atac_differential_parent=source_job_id,
                               groups=groups_tsv.encode("utf-8") if groups_tsv is not None else None,
                               comparison=comparison, reference=reference)
            return browser_job(job, port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_peak_annotation(bed_text: str | None = None, source_job_id: str | None = None) -> dict[str, Any]:
        """Prepare annotation of human GRCh38 peaks from a completed ChIP-seq or bulk ATAC-seq peak call, up to 512 KiB of BED text, or an uploaded file. Omit both inputs for the demo. Confirm in the browser."""
        if (bed_text is not None or source_job_id is not None) and allow_teaching_submit:
            raise ToolError("此连接器只接收教学任务。请从网页上传真实数据，或使用默认审阅连接。")
        if bed_text is not None and len(bed_text) > peak_annotation.MAX_MCP_BYTES:
            raise ToolError("MCP 的 BED 文本上限为 512 KiB。请从网页上传文件。")
        try:
            raw = bed_text.encode("utf-8") if bed_text is not None else None
            if raw is not None and len(raw) > peak_annotation.MAX_MCP_BYTES:
                raise ToolError("MCP 的 BED 文本上限为 512 KiB。请从网页上传文件。")
            request = peak_annotation.DEFAULT_REQUEST if raw is None and source_job_id is None else peak_annotation.TITLE
            return browser_job(store.create(request, workflow_id=peak_annotation.WORKFLOW_ID, peaks=raw,
                                            peak_annotation_parent=source_job_id), port)
        except (JobError, UnicodeError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_sequencing_batch(manifest_tsv: str, pipeline: str, reference_alias: str,
                                 strand: str = "unstranded", adapter_r1: str | None = None,
                                 adapter_r2: str | None = None) -> dict[str, Any]:
        """Plan a batch from a TSV with sample_id, r1 and optional r2. Paths are relative to the compute host input directory. Choose rna-seq or atac-seq and a host reference alias. Omit adapters for previously cleaned reads. Confirm the plan in the browser."""
        if allow_teaching_submit:
            raise ToolError("批处理需要默认审阅连接。")
        if len(manifest_tsv) > sequencing_batch.MAX_MANIFEST:
            raise ToolError("样本清单最多 64 KiB。")
        try:
            options = {"pipeline": pipeline, "reference_alias": reference_alias, "strand": strand,
                       "adapter_r1": adapter_r1, "adapter_r2": adapter_r2}
            job = store.create(sequencing_batch.TITLE, workflow_id=sequencing_batch.WORKFLOW_ID,
                               batch_manifest=manifest_tsv.encode("utf-8"), batch_options=options)
            return browser_job(job, port)
        except (UnicodeError, JobError) as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=planning)
    def prepare_failed_batch_retry(job_id: str) -> dict[str, Any]:
        """Prepare a linked retry containing only failed samples. Completed samples keep their results. Confirm the retry in the browser."""
        if allow_teaching_submit:
            raise ToolError("批处理需要默认审阅连接。")
        try:
            return browser_job(store.retry_failed_batch(job_id), port)
        except JobError as error:
            raise ToolError(str(error)) from error

    def job_visible(record: dict) -> bool:
        return not allow_teaching_submit or record["plan"]["input_mode"] == "demo"

    def require_visible(job_id: str) -> dict:
        record = store.get(job_id)
        if not job_visible(record):
            raise JobError("该连接器只允许访问内置教学任务。")
        return record

    if allow_teaching_submit:
        @server.tool(annotations=ToolAnnotations(
            read_only_hint=False, destructive_hint=False, idempotent_hint=True, open_world_hint=False,
        ))
        def submit_teaching_analysis(job_id: str) -> dict[str, Any]:
            """Start an existing teaching plan on the designated host if the user asked to run it; return promptly."""
            try:
                record = require_visible(job_id)
                if record["status"] == "pending":
                    try:
                        record = store.submit(job_id)
                    except JobError:
                        # Concurrent retries can observe the already-submitted job.
                        record = require_visible(job_id)
                        if record["status"] == "pending":
                            raise
                return browser_job(record, port)
            except JobError as error:
                raise ToolError(str(error)) from error

    if teaching_files:
        @server.tool(annotations=read_only)
        def read_teaching_artifact(job_id: str, name: str, offset: int = 0) -> dict[str, Any]:
            """Private transport for the WorkBuddy receiver. Use get_job for user-facing results."""
            try:
                return teaching_file_part(store, job_id, name, offset)
            except (JobError, OSError, KeyError, ValueError):
                raise ToolError("该教学结果文件不可用。") from None

    @server.tool(annotations=read_only)
    def list_jobs() -> dict[str, list[dict[str, Any]]]:
        """List recent jobs visible to this connector, with status and browser links."""
        return {"jobs": [browser_job(record, port) for record in store.list() if job_visible(record)]}

    @server.tool(annotations=read_only)
    def get_job(job_id: str) -> dict[str, Any]:
        """Get job status, analysis summary and links. Offer figure_package when available for editable figures and English notes."""
        try:
            record = require_visible(job_id)
        except JobError as error:
            raise ToolError(str(error)) from error
        result = browser_job(record, port)
        if "batch_samples" in record:
            result["samples"] = record["batch_samples"]
        workflow, mode = record["plan"]["id"], record["plan"]["input_mode"]
        if record["status"] == "completed" and (mode == "demo" or workflow in (
                differential.WORKFLOW_ID, pathways.WORKFLOW_ID, singlecell_cluster.WORKFLOW_ID, pseudobulk.WORKFLOW_ID, spatial_expression.WORKFLOW_ID,
                spatial_regions.WORKFLOW_ID, proteomics_differential.WORKFLOW_ID, vcf_overview.WORKFLOW_ID,
                peak_annotation.WORKFLOW_ID, metabolomics_differential.WORKFLOW_ID, microbiome.WORKFLOW_ID,
                multiomics.WORKFLOW_ID, survival.WORKFLOW_ID, interval_overlap.WORKFLOW_ID, gwas.WORKFLOW_ID, cnv.WORKFLOW_ID,
                coexpression.WORKFLOW_ID, fastq_qc.WORKFLOW_ID, fastq_clean.WORKFLOW_ID, read_alignment.WORKFLOW_ID,
                bam_coverage.WORKFLOW_ID, small_variants.WORKFLOW_ID, rna_counts.WORKFLOW_ID,
                rna_count_matrix.WORKFLOW_ID, chip_peaks.WORKFLOW_ID, atac_peaks.WORKFLOW_ID,
                atac_consensus.WORKFLOW_ID, atac_differential.WORKFLOW_ID, ligand_docking.WORKFLOW_ID)):
            summary = read_job_summary(store, job_id, workflow, mode)
            if summary is not None:
                result["summary"] = summary
        return result

    return server


def main() -> int:
    parser = argparse.ArgumentParser(description="Serve BioAgent tools over MCP stdio.")
    parser.add_argument("--web-port", type=web_port, default=DEFAULT_WEB_PORT, help="Browser tunnel port (default: 8765)")
    parser.add_argument("--allow-teaching-submit", metavar="EXPECTED_HOSTNAME",
                        help="Enable submission of built-in teaching jobs only when running on this compute host")
    parser.add_argument("--teaching-files", action="store_true",
                        help="Let the WorkBuddy receiver retrieve completed demo outputs on this connection")
    args = parser.parse_args()
    if args.teaching_files and not args.allow_teaching_submit:
        parser.error("--teaching-files requires --allow-teaching-submit")
    if args.allow_teaching_submit and args.allow_teaching_submit.casefold() != socket.gethostname().casefold():
        parser.error("Teaching submission requires the exact hostname of the compute host running this process")
    try:
        server = build_server(port=args.web_port, allow_teaching_submit=bool(args.allow_teaching_submit),
                              teaching_files=args.teaching_files)
    except ModuleNotFoundError as error:
        if error.name != "mcp":
            raise
        print('Install the MCP extra with: python -m pip install ".[mcp]"', file=sys.stderr)
        return 2
    server.run(transport="stdio")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
