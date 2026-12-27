"""Persistent jobs for the reviewed scientific workflows."""

from __future__ import annotations

from contextlib import closing, contextmanager, suppress
from datetime import datetime, timezone
from hashlib import sha256
import json
import logging
import os
from pathlib import Path
import re
import sqlite3
import subprocess
import sys
import threading
import time
from uuid import uuid4

if __package__:
    from . import methods
    from . import trajectory as analysis
    from . import atac, atac_consensus, atac_differential, atac_peaks, bam_coverage, docking_benchmark, hsp90_case, ligand_docking, chip_peaks, cnv, coexpression, differential, expression, fastq_clean, fastq_qc, gene_annotation, geo_import, geo_study, gwas, interval_overlap, metabolomics, metabolomics_differential, methylation, microbiome, multiomics, pathways, peak_annotation, plots, proteomics, proteomics_differential, pseudobulk, read_alignment, rna_count_matrix, rna_counts, singlecell, singlecell_cluster, spatial, spatial_expression, spatial_regions, splicing, small_variants, sequencing_batch, survival, vcf_overview
    from .public_source import SourceError
    from .figure_notes import BUNDLE, seal
else:
    import methods
    import trajectory as analysis
    import atac
    import atac_consensus
    import atac_differential
    import atac_peaks
    import bam_coverage
    import docking_benchmark
    import hsp90_case
    import ligand_docking
    import chip_peaks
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
    import vcf_overview
    from public_source import SourceError
    from figure_notes import BUNDLE, seal


JOB_ID = re.compile(r"[a-f0-9]{32}")
WORKFLOWS = {module.WORKFLOW_ID: module for module in
             (analysis, expression, differential, plots, geo_import, gene_annotation, geo_study,
              singlecell, spatial, proteomics, metabolomics, methylation, splicing, atac, pathways, singlecell_cluster,
              pseudobulk, spatial_expression, spatial_regions, proteomics_differential, vcf_overview, peak_annotation,
              metabolomics_differential, microbiome, multiomics, survival, interval_overlap, gwas, cnv, coexpression, fastq_qc, fastq_clean, read_alignment, bam_coverage, small_variants, rna_counts, rna_count_matrix, chip_peaks, atac_peaks, atac_consensus, atac_differential, sequencing_batch, docking_benchmark, hsp90_case, ligand_docking)}
ARTIFACTS = frozenset(name for module in WORKFLOWS.values() for name in module.OUTPUTS)
MAX_TOPOLOGY_BYTES = analysis.MAX_TOPOLOGY_BYTES
MAX_TRAJECTORY_BYTES = analysis.MAX_TRAJECTORY_BYTES
HEARTBEAT_SECONDS = 5
# A compiled docking or alignment call can hold the Python GIL for several
# minutes, so the in-process heartbeat thread cannot refresh SQLite during
# that call. Keep stale recovery conservative while retaining the watchdog.
STALE_AFTER_SECONDS = 600
logger = logging.getLogger(__name__)


class JobError(ValueError):
    """Invalid request, job ID, state transition, or unavailable artifact."""


class _JobCancelled(Exception):
    pass


def workflow_for(workflow_id: str):
    if not isinstance(workflow_id, str) or workflow_id not in WORKFLOWS:
        raise JobError("没有这个分析工作流。")
    if workflow_id not in methods.METHODS:
        raise JobError("该流程尚未登记适用范围，不能提交。")
    return WORKFLOWS[workflow_id]


def _public_record(row: sqlite3.Row) -> dict:
    result = {
        field: row[field]
        for field in ("id", "status", "request", "progress", "message")
    }
    for field in ("plan", "artifacts"):
        result[field] = json.loads(row[field])
    plan = result["plan"]
    if plan["id"] in methods.METHODS:
        result["method_scope"] = methods.guidance(plan["id"], plan["input_mode"])
    for field in ("created_at", "updated_at"):
        result[field] = datetime.fromtimestamp(row[field], timezone.utc).isoformat()
    return result


class JobStore:
    def __init__(self, root: Path | None = None):
        if root is None:
            configured = os.environ.get("BIOAGENT_JOBS_DIR")
            root = Path(configured) if configured else Path.home() / ".bioagent-skills" / "jobs"
        self.root = Path(root).expanduser().resolve()
        self.root.mkdir(mode=0o700, parents=True, exist_ok=True)
        with self._connect() as db:
            db.execute("""
                CREATE TABLE IF NOT EXISTS jobs (
                    id TEXT PRIMARY KEY, status TEXT NOT NULL, request TEXT NOT NULL,
                    plan TEXT NOT NULL, progress INTEGER NOT NULL, message TEXT NOT NULL,
                    artifacts TEXT NOT NULL, created_at REAL NOT NULL,
                    updated_at REAL NOT NULL, heartbeat_at REAL NOT NULL
                )
            """)
            db.execute("""
                CREATE TABLE IF NOT EXISTS batch_samples (
                    job_id TEXT NOT NULL, sample_id TEXT NOT NULL, position INTEGER NOT NULL,
                    status TEXT NOT NULL, progress INTEGER NOT NULL, message TEXT NOT NULL, result_ids TEXT NOT NULL,
                    PRIMARY KEY (job_id, sample_id)
                )
            """)
            db.execute("""
                CREATE TABLE IF NOT EXISTS batch_retries (source_id TEXT PRIMARY KEY, retry_id TEXT NOT NULL)
            """)

    @contextmanager
    def _connect(self):
        with closing(sqlite3.connect(self.root / "jobs.sqlite3", timeout=10)) as db, db:
            db.row_factory = sqlite3.Row
            yield db

    @staticmethod
    def _row(db: sqlite3.Connection, job_id: str) -> sqlite3.Row:
        if not isinstance(job_id, str) or not JOB_ID.fullmatch(job_id):
            raise JobError("任务编号无效。")
        row = db.execute("SELECT * FROM jobs WHERE id = ?", (job_id,)).fetchone()
        if row is None:
            raise JobError("找不到该任务。")
        return row

    def _directory(self, job_id: str) -> Path:
        path = self.root / job_id
        if path.is_symlink() or path.resolve() != path:
            raise JobError("任务目录位置无效。")
        return path

    @staticmethod
    def _artifact_path(directory: Path, name: str) -> Path:
        if name not in ARTIFACTS and name != BUNDLE:
            raise JobError("找不到该结果文件。")
        path = directory / name
        if path.is_symlink() or path.resolve() != path or not path.is_file():
            raise JobError("找不到该结果文件。")
        return path

    def create(self, request: str, *, topology: bytes | None = None, trajectory: bytes | None = None,
               workflow_id: str = analysis.WORKFLOW_ID, matrix: bytes | None = None,
               groups: bytes | None = None, comparison: str | None = None, reference: str | None = None,
               table: bytes | None = None, plot_options: dict | None = None,
               geo_options: dict | None = None, annotation_format: str | None = None,
               geo_parent: str | None = None, study_selection: dict | None = None,
               h5ad: bytes | None = None, singlecell_options: dict | None = None,
               spatial_options: dict | None = None, abundance_scale: str | None = None,
               detection: bytes | None = None, min_splicing_support: int | None = None,
               atac_options: dict | None = None, pathway_options: dict | None = None,
               clustering_options: dict | None = None, marker_panel: bytes | None = None,
               clustering_parent: str | None = None, pseudobulk_options: dict | None = None,
               pseudobulk_parent: str | None = None, spatial_expression_options: dict | None = None,
               spatial_parent: str | None = None, spatial_region_options: dict | None = None,
               section_donors: bytes | None = None, protein_qc_parent: str | None = None,
               protein_min_abs_log2fc: float | None = None,
               protein_limma_treat: bool | None = None,
               protein_moderated_primary: bool | None = None,
               vcf: bytes | None = None, vcf_options: dict | None = None, peaks: bytes | None = None,
               metabolomics_qc_parent: str | None = None, microbiome_permanova: bool | None = None,
               rna_table: bytes | None = None, protein_table: bytes | None = None,
               multiomics_protein_zero_is_missing: bool | None = None,
               bed_a: bytes | None = None, bed_b: bytes | None = None,
               gwas_threshold: float | None = None, cnv_threshold: float | None = None,
               coexpression_target: str | None = None, fastq: bytes | None = None,
               fastq_r2: bytes | None = None, fastq_clean_options: dict | None = None,
               alignment_parent: str | None = None, alignment_reference: bytes | None = None,
               alignment_reference_alias: str | None = None, bam_coverage_parent: str | None = None,
               variant_parent: str | None = None, rna_parent: str | None = None, rna_options: dict | None = None,
               rna_reference: bytes | None = None, rna_annotation: bytes | None = None,
               rna_count_job_ids: list[str] | None = None, rna_matrix_parent: str | None = None,
               chip_treatment: str | None = None, chip_control: str | None = None, chip_options: dict | None = None,
               peak_annotation_parent: str | None = None, atac_peaks_parent: str | None = None,
               atac_peaks_options: dict | None = None, atac_consensus_parents: list[str] | None = None,
               atac_consensus_options: dict | None = None, atac_differential_parent: str | None = None,
               batch_manifest: bytes | None = None, batch_options: dict | None = None,
               docking_protein: bytes | None = None, docking_ligand: bytes | None = None,
               docking_shared_frame: bool | None = None) -> dict:
        if not isinstance(request, str) or not 1 <= len(request.strip()) <= 500:
            raise JobError("请输入 1 至 500 个字符的分析需求。")
        request = request.strip()
        workflow = workflow_for(workflow_id)
        if workflow is not ligand_docking and any(value is not None for value in
                                                  (docking_protein, docking_ligand, docking_shared_frame)):
            raise JobError("上传受体和配体只能用于 Hsp90 小分子对接。")
        if workflow is sequencing_batch:
            return self.create_batch(request, batch_manifest, batch_options)
        if batch_manifest is not None or batch_options is not None:
            raise JobError("样本清单只能用于批处理。")
        uploads = {}
        if workflow not in (expression, differential) and matrix is not None:
            raise JobError("表达计数矩阵应用于质控或差异表达流程。")
        if workflow is not analysis and (topology is not None or trajectory is not None):
            raise JobError("轨迹文件应用于轨迹几何分析流程。")
        if (workflow not in (differential, proteomics_differential, metabolomics_differential, atac_differential)
                and (comparison is not None or reference is not None)
                or workflow not in (differential, proteomics, proteomics_differential, metabolomics,
                                    metabolomics_differential, microbiome, splicing, pseudobulk, survival, atac_differential) and groups is not None):
            raise JobError("任务参数与所选工作流不相符。")
        if (workflow not in (plots, gene_annotation, proteomics, proteomics_differential, metabolomics,
                             metabolomics_differential, methylation, microbiome, splicing, atac, pathways, survival, gwas, cnv, coexpression)
                and table is not None):
            raise JobError("此流程不接收通用表格。")
        if (workflow is not plots and plot_options is not None
                or workflow is not geo_import and geo_options is not None
                or workflow is not gene_annotation and annotation_format is not None
                or workflow is not geo_study and (geo_parent is not None or study_selection is not None)
                or workflow not in (singlecell, spatial, singlecell_cluster, pseudobulk, spatial_expression, spatial_regions)
                and h5ad is not None
                or workflow is not singlecell and singlecell_options is not None
                or workflow is not spatial and spatial_options is not None
                or workflow not in (proteomics, proteomics_differential) and abundance_scale is not None
                or workflow is not proteomics_differential and any(value is not None for value in
                    (protein_qc_parent, protein_min_abs_log2fc, protein_limma_treat, protein_moderated_primary))
                or workflow is not metabolomics_differential and metabolomics_qc_parent is not None
                or workflow is not microbiome and microbiome_permanova is not None
                or workflow is not multiomics and any(value is not None for value in
                                                      (rna_table, protein_table, multiomics_protein_zero_is_missing))
                or workflow is not methylation and detection is not None
                or workflow is not splicing and min_splicing_support is not None
                or workflow is not atac and atac_options is not None
                or workflow is not peak_annotation and peaks is not None
                or workflow is not interval_overlap and (bed_a is not None or bed_b is not None)
                or workflow is not gwas and gwas_threshold is not None
                or workflow is not cnv and cnv_threshold is not None
                or workflow is not coexpression and coexpression_target is not None
                or workflow not in (fastq_qc, fastq_clean, read_alignment) and fastq is not None
                or workflow not in (fastq_clean, read_alignment) and fastq_r2 is not None
                or workflow is not fastq_clean and fastq_clean_options is not None
                or workflow is not bam_coverage and bam_coverage_parent is not None
                or workflow is not small_variants and variant_parent is not None
                or workflow is not chip_peaks and any(value is not None for value in (chip_treatment, chip_control, chip_options))
                or workflow is not peak_annotation and peak_annotation_parent is not None
                or workflow is not atac_peaks and (atac_peaks_parent is not None or atac_peaks_options is not None)
                or workflow is not atac_consensus and (atac_consensus_parents is not None or atac_consensus_options is not None)
                or workflow is not atac_differential and atac_differential_parent is not None
                or workflow is not rna_count_matrix and rna_count_job_ids is not None
                or workflow is not differential and rna_matrix_parent is not None
                or workflow is not rna_counts and any(value is not None for value in
                                                       (rna_parent, rna_options, rna_reference, rna_annotation))
                or workflow is not read_alignment and any(value is not None for value in
                                                            (alignment_parent, alignment_reference, alignment_reference_alias))
                or workflow is not vcf_overview and (vcf is not None or vcf_options is not None)
                or workflow is not pathways and pathway_options is not None
                or workflow is not singlecell_cluster and (clustering_options is not None or marker_panel is not None
                                                            or clustering_parent is not None)
                or workflow is not pseudobulk and (pseudobulk_options is not None or pseudobulk_parent is not None)
                or workflow is not spatial_expression and spatial_expression_options is not None
                or workflow not in (spatial_expression, spatial_regions) and spatial_parent is not None
                or workflow is not spatial_regions and (spatial_region_options is not None or section_donors is not None)):
            raise JobError("任务参数与所选工作流不相符。")
        if topology is not None or trajectory is not None:
            if not isinstance(topology, bytes) or not isinstance(trajectory, bytes):
                raise JobError("请同时提供 PDB 拓扑和 DCD 轨迹文件。")
            if not 0 < len(topology) <= MAX_TOPOLOGY_BYTES or not 0 < len(trajectory) <= MAX_TRAJECTORY_BYTES:
                raise JobError("PDB 和 DCD 文件必须非空，上限分别为 4 MiB 和 12 MiB。")
            uploads = {"input.pdb": topology, "input.dcd": trajectory}
        if matrix is not None:
            if not isinstance(matrix, bytes) or not 0 < len(matrix) <= expression.MAX_MATRIX_BYTES:
                raise JobError("表达矩阵 TSV 文件必须非空，大小上限为 4 MiB。")
            uploads = {"input.tsv": matrix}
        try:
            if workflow is differential:
                if rna_matrix_parent is not None:
                    if matrix is not None:
                        raise JobError("请引用已合并的计数矩阵，或上传计数 TSV。")
                    parent = self.get(rna_matrix_parent)
                    if parent["status"] != "completed" or parent["plan"]["id"] != rna_count_matrix.WORKFLOW_ID:
                        raise JobError("请选择已完成的 RNA-seq 计数矩阵任务。")
                    with self.artifact(rna_matrix_parent, rna_count_matrix.MATRIX).open("rb") as stream:
                        matrix = stream.read(expression.MAX_MATRIX_BYTES + 1)
                    uploads["input.tsv"] = matrix
                if matrix is not None or groups is not None:
                    if matrix is None or not isinstance(groups, bytes) or not 0 < len(groups) <= differential.MAX_GROUP_BYTES:
                        raise JobError("请同时提供计数 TSV 和分组 TSV（分组表不超过 16 KiB）。")
                    uploads["groups.tsv"] = groups
                files = (matrix, groups) if uploads else None
                plan = workflow.prepare_plan(request, files=files, comparison=comparison, reference=reference)
                if rna_matrix_parent is not None:
                    plan["source_job_id"] = rna_matrix_parent
                    plan["input_summary"] = plan["input_summary"].replace("上传的计数", "引用的计数矩阵")
            elif workflow is plots:
                plan = workflow.prepare_plan(request, table=table, options=plot_options)
                if table is not None:
                    uploads[plots.INPUT_NAME] = table
            elif workflow is geo_import:
                plan = workflow.prepare_plan(request, options=geo_options)
            elif workflow is gene_annotation:
                plan = workflow.prepare_plan(request, table=table, file_format=annotation_format)
                if table is not None:
                    uploads[gene_annotation.INPUT_NAME] = table
            elif workflow is geo_study:
                source = self.geo_preview(geo_parent) if study_selection is not None else None
                plan = workflow.prepare_plan(request, parent_id=geo_parent, source=source, selection=study_selection)
            elif workflow in (singlecell, spatial):
                options = singlecell_options if workflow is singlecell else spatial_options
                plan = workflow.prepare_plan(request, upload=h5ad, options=options)
                if h5ad is not None:
                    uploads[workflow.INPUT_NAME] = h5ad
            elif workflow is proteomics:
                plan = workflow.prepare_plan(request, matrix=table, groups=groups, scale=abundance_scale)
                if table is not None:
                    uploads["protein.tsv"] = table
                if groups is not None:
                    uploads["protein-groups.tsv"] = groups
            elif workflow is proteomics_differential:
                if protein_qc_parent is not None:
                    if table is not None or abundance_scale is not None:
                        raise JobError("请使用上传的丰度表及尺度，或引用已有蛋白组质控任务。")
                    table, abundance_scale = self._protein_qc_input(protein_qc_parent)
                plan = workflow.prepare_plan(request, matrix=table, groups=groups, scale=abundance_scale,
                                             comparison=comparison, reference=reference,
                                             min_abs_log2fc=0.0 if protein_min_abs_log2fc is None else protein_min_abs_log2fc,
                                             limma_treat=False if protein_limma_treat is None else protein_limma_treat,
                                             moderated_primary=False if protein_moderated_primary is None else protein_moderated_primary)
                if table is not None:
                    uploads = {workflow.INPUT_NAME: table, workflow.GROUP_NAME: groups}
                if protein_qc_parent is not None:
                    plan["source_job_id"] = protein_qc_parent
            elif workflow is metabolomics:
                plan = workflow.prepare_plan(request, table=table, metadata=groups)
                if table is not None:
                    uploads = {"peaks.tsv": table, "injections.tsv": groups}
            elif workflow is metabolomics_differential:
                injections = None
                if metabolomics_qc_parent is not None:
                    if table is not None:
                        raise JobError("请选择上传峰面积表或引用已有代谢组质控任务。")
                    table, injections = self._metabolomics_qc_input(metabolomics_qc_parent)
                plan = workflow.prepare_plan(request, table=table, groups=groups, comparison=comparison,
                                             reference=reference, injections=injections)
                if table is not None:
                    uploads = {workflow.INPUT_NAME: table, workflow.GROUPS_NAME: groups}
                if metabolomics_qc_parent is not None:
                    plan["source_job_id"] = metabolomics_qc_parent
            elif workflow is microbiome:
                plan = workflow.prepare_plan(request, table=table, groups=groups, permanova=microbiome_permanova)
                if table is not None:
                    uploads = {workflow.INPUT_NAME: table, workflow.GROUPS_NAME: groups}
            elif workflow is survival:
                plan = workflow.prepare_plan(request, table=table, groups=groups)
                if table is not None:
                    uploads = {workflow.INPUT_NAME: table, workflow.GROUPS_NAME: groups}
            elif workflow is rna_count_matrix:
                plans, records = [], []
                if rna_count_job_ids is not None:
                    rna_count_matrix.validate_ids(rna_count_job_ids)
                    for source_id in rna_count_job_ids:
                        parent = self.get(source_id)
                        if (parent["status"] != "completed" or parent["plan"]["id"] != rna_counts.WORKFLOW_ID
                                or parent["plan"]["input_mode"] == "demo"):
                            raise JobError("请选择已完成的实样本 RNA-seq 基因计数任务。")
                        self.artifact(source_id, rna_counts.COUNTS)
                        with self.artifact(source_id, "run.json").open("rb") as metadata:
                            records.append(json.loads(metadata.read(16385)))
                        plans.append(parent["plan"])
                plan = workflow.prepare_plan(request, ids=rna_count_job_ids, plans=plans, records=records)
            elif workflow is rna_counts:
                layout = None
                if rna_parent is not None:
                    parent = self.get(rna_parent)
                    if parent["status"] != "completed" or parent["plan"]["id"] != fastq_clean.WORKFLOW_ID:
                        raise JobError("请选择已完成的 FASTQ 清洗任务。")
                    self.artifact(rna_parent, fastq_clean.ARCHIVE)
                    layout = parent["plan"]["cleaning"]["layout"]
                plan = workflow.prepare_plan(request, parent=rna_parent, layout=layout, options=rna_options,
                                             reference=rna_reference, annotation=rna_annotation)
                if rna_reference is not None:
                    uploads = {workflow.FASTA: rna_reference, workflow.GTF: rna_annotation}
            elif workflow is small_variants:
                reference = None
                if variant_parent is not None:
                    parent = self.get(variant_parent)
                    if parent["status"] != "completed" or parent["plan"]["id"] != read_alignment.WORKFLOW_ID:
                        raise JobError("请选择已完成的短读段参考基因组比对任务。")
                    for name in (read_alignment.BAM, read_alignment.BAI):
                        self.artifact(variant_parent, name)
                    with self.artifact(variant_parent, "run.json").open("rb") as metadata:
                        reference = json.loads(metadata.read(16385)).get("reference")
                    if not isinstance(reference, dict) or reference.get("source") not in ("synthetic", "uploaded", "host-index"):
                        raise JobError("比对任务缺少参考来源。")
                plan = workflow.prepare_plan(request, variant_parent, reference)
            elif workflow is bam_coverage:
                if bam_coverage_parent is not None:
                    parent = self.get(bam_coverage_parent)
                    if parent["status"] != "completed" or parent["plan"]["id"] != read_alignment.WORKFLOW_ID:
                        raise JobError("请选择已完成的短读段参考基因组比对任务。")
                    self.artifact(bam_coverage_parent, read_alignment.BAM)
                plan = workflow.prepare_plan(request, parent=bam_coverage_parent)
            elif workflow is read_alignment:
                layout = None
                if alignment_parent is not None:
                    parent = self.get(alignment_parent)
                    if parent["status"] != "completed" or parent["plan"]["id"] != fastq_clean.WORKFLOW_ID:
                        raise JobError("请选择已完成的 FASTQ 清洗任务。")
                    self.artifact(alignment_parent, fastq_clean.ARCHIVE)
                    layout = parent["plan"]["cleaning"]["layout"]
                plan = workflow.prepare_plan(request, r1=fastq, r2=fastq_r2, reference=alignment_reference,
                                             reference_alias=alignment_reference_alias, parent=alignment_parent, layout=layout)
                uploads = {name: data for name, data in ((workflow.INPUT_R1, fastq), (workflow.INPUT_R2, fastq_r2),
                                                         (workflow.REFERENCE, alignment_reference)) if data is not None}
            elif workflow is fastq_clean:
                plan = workflow.prepare_plan(request, r1=fastq, r2=fastq_r2, options=fastq_clean_options)
                if fastq is not None:
                    uploads = {workflow.INPUT_R1: fastq}
                if fastq_r2 is not None:
                    uploads[workflow.INPUT_R2] = fastq_r2
            elif workflow is fastq_qc:
                plan = workflow.prepare_plan(request, table=fastq)
                if fastq is not None:
                    uploads = {workflow.INPUT_NAME: fastq}
            elif workflow is coexpression:
                plan = workflow.prepare_plan(request, table=table, target_gene=coexpression_target)
                if table is not None:
                    uploads = {workflow.INPUT_NAME: table}
            elif workflow is multiomics:
                zero_is_missing = False if multiomics_protein_zero_is_missing is None else multiomics_protein_zero_is_missing
                plan = workflow.prepare_plan(request, rna=rna_table, proteins=protein_table, protein_zero_is_missing=zero_is_missing)
                if rna_table is not None:
                    uploads = {workflow.RNA_INPUT: rna_table, workflow.PROTEIN_INPUT: protein_table}
            elif workflow is methylation:
                plan = workflow.prepare_plan(request, table=table, detection=detection)
                if table is not None:
                    uploads[methylation.BETA_NAME] = table
                if detection is not None:
                    uploads[methylation.DETECTION_NAME] = detection
            elif workflow is splicing:
                plan = workflow.prepare_plan(request, table=table, groups=groups, min_support=min_splicing_support)
                if table is not None:
                    uploads[splicing.INPUT_NAME] = table
                if groups is not None:
                    uploads[splicing.GROUP_NAME] = groups
            elif workflow is atac:
                plan = workflow.prepare_plan(request, table=table, options=atac_options)
                if table is not None:
                    uploads[atac.INPUT_NAME] = table
            elif workflow is vcf_overview:
                plan = workflow.prepare_plan(request, upload=vcf, options=vcf_options)
                if vcf is not None:
                    uploads[workflow.INPUT_NAME] = vcf
            elif workflow is cnv:
                plan = workflow.prepare_plan(request, table=table, threshold=cnv_threshold)
                if table is not None:
                    uploads = {workflow.INPUT_NAME: table}
            elif workflow is gwas:
                plan = workflow.prepare_plan(request, table=table, p_threshold=gwas_threshold)
                if table is not None:
                    uploads = {workflow.INPUT_NAME: table}
            elif workflow is interval_overlap:
                plan = workflow.prepare_plan(request, bed_a=bed_a, bed_b=bed_b)
                if bed_a is not None:
                    uploads = {workflow.INPUT_A: bed_a, workflow.INPUT_B: bed_b}
            elif workflow is atac_differential:
                samples = None
                if atac_differential_parent is not None:
                    parent = self.get(atac_differential_parent)
                    if (parent["status"] != "completed" or parent["plan"]["id"] != atac_consensus.WORKFLOW_ID
                            or parent["plan"]["input_mode"] != "peak-jobs"):
                        raise JobError("请选择已完成的实际 ATAC-seq 共识峰任务。")
                    for name in (atac_consensus.MATRIX, atac_consensus.BED):
                        self.artifact(atac_differential_parent, name)
                    samples = parent["plan"]["samples"]
                plan = workflow.prepare_plan(request, parent=atac_differential_parent, samples=samples,
                                             groups=groups, comparison=comparison, reference=reference)
                if groups is not None:
                    uploads[workflow.GROUPS] = groups
            elif workflow is atac_consensus:
                source_ids, references = [], []
                if atac_consensus_parents is not None:
                    atac_consensus.validate_ids(atac_consensus_parents)
                    for peak_id in atac_consensus_parents:
                        parent = self.get(peak_id)
                        if (parent["status"] != "completed" or parent["plan"]["id"] != atac_peaks.WORKFLOW_ID
                                or parent["plan"]["input_mode"] != "paired-end"):
                            raise JobError("请选择已完成的实际 bulk ATAC-seq 峰检测任务。")
                        self.artifact(peak_id, atac_peaks.PEAKS)
                        source = parent["plan"]["source_job_id"]
                        self.artifact(source, read_alignment.BAM)
                        with self.artifact(source, "run.json").open("rb") as stream:
                            record = json.loads(stream.read(16_385))
                        if not isinstance(record, dict):
                            raise JobError("ATAC 比对任务的运行记录无效。")
                        source_ids.append(source)
                        references.append(record)
                plan = workflow.prepare_plan(request, ids=atac_consensus_parents, alignments=source_ids,
                                             records=references, options=atac_consensus_options)
            elif workflow is atac_peaks:
                layout = None
                if atac_peaks_parent is not None:
                    parent = self.get(atac_peaks_parent)
                    if (parent["status"] != "completed" or parent["plan"]["id"] != read_alignment.WORKFLOW_ID
                            or parent["plan"]["input_mode"] == "demo"):
                        raise JobError("请选择已完成的双端 ATAC-seq 比对任务。")
                    self.artifact(atac_peaks_parent, read_alignment.BAM)
                    layout = parent["plan"]["layout"]
                plan = workflow.prepare_plan(request, parent=atac_peaks_parent, layout=layout, options=atac_peaks_options)
            elif workflow is chip_peaks:
                references = []
                for source_id in (chip_treatment, chip_control):
                    if source_id is None:
                        continue
                    parent = self.get(source_id)
                    if parent["status"] != "completed" or parent["plan"]["id"] != read_alignment.WORKFLOW_ID:
                        raise JobError("ChIP 和 Input 都须引用已完成的短读段比对任务。")
                    self.artifact(source_id, read_alignment.BAM)
                    with self.artifact(source_id, "run.json").open("rb") as metadata:
                        record = json.loads(metadata.read(16_385))
                    if not isinstance(record, dict) or record.get("workflow") != read_alignment.WORKFLOW_ID:
                        raise JobError("短读段比对任务缺少有效运行记录。")
                    references.append(record)
                plan = workflow.prepare_plan(request, treatment=chip_treatment, control=chip_control,
                                             records=references, options=chip_options)
            elif workflow is peak_annotation:
                if peak_annotation_parent is not None:
                    if peaks is not None:
                        raise JobError("请引用峰检测任务，或上传峰文件。")
                    parent = self.get(peak_annotation_parent)
                    peak_files = {chip_peaks.WORKFLOW_ID: chip_peaks.PEAKS, atac_peaks.WORKFLOW_ID: atac_peaks.PEAKS,
                                  atac_consensus.WORKFLOW_ID: atac_consensus.BED}
                    peak_file = peak_files.get(parent["plan"]["id"])
                    if parent["status"] != "completed" or peak_file is None or parent["plan"]["input_mode"] == "demo":
                        raise JobError("请选择已完成的 GRCh38 窄峰检测任务。")
                    with self.artifact(peak_annotation_parent, peak_file).open("rb") as source:
                        peaks = source.read(peak_annotation.MAX_UPLOAD_BYTES + 1)
                    if not peaks:
                        raise JobError("该任务未检测到可注释的峰。")
                plan = workflow.prepare_plan(request, upload=peaks)
                if peak_annotation_parent is not None:
                    plan["source_job_id"] = peak_annotation_parent
                    plan["input_summary"] = f"已完成的 GRCh38 窄峰检测 · {peak_annotation.REFERENCE}"
                if peaks is not None:
                    uploads[workflow.INPUT_NAME] = peaks
            elif workflow is pathways:
                plan = workflow.prepare_plan(request, table=table, options=pathway_options)
                if table is not None:
                    uploads[pathways.INPUT_NAME] = table
            elif workflow is singlecell_cluster:
                if clustering_parent is not None:
                    if h5ad is not None:
                        raise JobError("请使用上传的 H5AD 或已有质控任务。")
                    h5ad, qc_settings = self._singlecell_input(clustering_parent)
                    if clustering_options is not None and not isinstance(clustering_options, dict):
                        raise JobError("单细胞聚类设置无效。")
                    clustering_options = {**(clustering_options or {}), **qc_settings}
                plan = workflow.prepare_plan(request, upload=h5ad, options=clustering_options, markers=marker_panel)
                if clustering_parent is not None:
                    plan["source_job_id"] = clustering_parent
                if h5ad is not None:
                    uploads[singlecell_cluster.INPUT_NAME] = h5ad
                if marker_panel is not None:
                    uploads[singlecell_cluster.MARKER_INPUT] = marker_panel
            elif workflow is pseudobulk:
                if pseudobulk_parent is not None:
                    if h5ad is not None or not isinstance(pseudobulk_options, dict):
                        raise JobError("引用已有聚类任务时请提供群号和比较设置。")
                    h5ad, qc_settings, memberships = self._cluster_source(pseudobulk_parent)
                    pseudobulk_options = {**pseudobulk_options, **qc_settings}
                    uploads[pseudobulk.CLUSTERS_NAME] = memberships
                plan = workflow.prepare_plan(request, upload=h5ad, groups=groups, options=pseudobulk_options,
                                             cluster_source=pseudobulk_parent)
                if h5ad is not None:
                    uploads.update({pseudobulk.INPUT_NAME: h5ad, pseudobulk.GROUPS_NAME: groups})
                if pseudobulk_parent is not None:
                    plan["source_job_id"] = pseudobulk_parent
            elif workflow is spatial_expression:
                if spatial_parent is not None:
                    if h5ad is not None or not isinstance(spatial_expression_options, dict) or spatial_expression_options.keys() - {"genes"}:
                        raise JobError("引用空间质控任务时只需指定绘图基因。")
                    h5ad, qc = self._spatial_upload(spatial_parent)
                    spatial_expression_options = {**qc, **spatial_expression_options}
                plan = workflow.prepare_plan(request, upload=h5ad, options=spatial_expression_options)
                if spatial_parent is not None:
                    plan["source_job_id"] = spatial_parent
                if h5ad is not None:
                    uploads[spatial_expression.INPUT_NAME] = h5ad
            elif workflow is spatial_regions:
                if spatial_parent is not None:
                    if h5ad is not None or not isinstance(spatial_region_options, dict) or spatial_region_options.keys() - workflow.SETTING_KEYS:
                        raise JobError("引用空间质控任务时请提供区域列与比较设置。")
                    h5ad, qc = self._spatial_upload(spatial_parent)
                    spatial_region_options = {**qc, **spatial_region_options}
                plan = workflow.prepare_plan(request, upload=h5ad, options=spatial_region_options, donors=section_donors)
                if spatial_parent is not None:
                    plan["source_job_id"] = spatial_parent
                if h5ad is not None:
                    uploads[spatial_regions.INPUT_NAME] = h5ad
                if section_donors is not None:
                    uploads[spatial_regions.DONORS_NAME] = section_donors
            elif workflow is docking_benchmark:
                plan = workflow.prepare_plan(request, custom=bool(uploads))
            elif workflow is ligand_docking:
                plan = workflow.prepare_plan(request, protein=docking_protein, ligand=docking_ligand,
                                             shared_frame=False if docking_shared_frame is None else docking_shared_frame)
                uploads.update({ligand_docking.PROTEIN_UPLOAD: docking_protein,
                                ligand_docking.LIGAND_UPLOAD: docking_ligand})
            else:
                plan = workflow.prepare_plan(request, custom=bool(uploads))
        except ValueError as error:
            raise JobError(str(error)) from error

        job_id = uuid4().hex
        directory = self._directory(job_id)
        directory.mkdir(mode=0o700)
        try:
            for name, data in uploads.items():
                (directory / name).write_bytes(data)
            now = time.time()
            with self._connect() as db:
                db.execute("""
                    INSERT INTO jobs (id, status, request, plan, progress, message, artifacts,
                                      created_at, updated_at, heartbeat_at)
                    VALUES (?, 'pending', ?, ?, 0, ?, '[]', ?, ?, ?)
                """, (job_id, request, json.dumps(plan, ensure_ascii=False),
                      "请确认分析方案。", now, now, now))
                record = _public_record(self._row(db, job_id))
        except BaseException:
            # This directory belongs to this failed creation attempt.
            with suppress(OSError):
                for name in uploads:
                    (directory / name).unlink(missing_ok=True)
                directory.rmdir()
            raise
        return record

    def create_batch(self, request, manifest, options, *, retry_of=None):
        try:
            plan = sequencing_batch.prepare_plan(request, manifest=manifest, options=options)
        except ValueError as error:
            raise JobError(str(error)) from error
        if retry_of is not None:
            plan["retry_of"] = retry_of
        job_id = uuid4().hex
        directory = self._directory(job_id)
        with self._connect() as db:
            db.execute("BEGIN IMMEDIATE")
            if retry_of is not None:
                existing = db.execute("SELECT retry_id FROM batch_retries WHERE source_id = ?", (retry_of,)).fetchone()
                if existing is not None:
                    return self._record(db, self._row(db, existing["retry_id"]))
            directory.mkdir(mode=0o700)
            manifest_path = directory / sequencing_batch.MANIFEST
            try:
                manifest_path.write_bytes(manifest)
                self._insert_job(db, job_id, plan, "pending", "请确认批处理方案。", [])
                db.executemany("INSERT INTO batch_samples VALUES (?, ?, ?, 'pending', 0, '', '[]')",
                               ((job_id, sample, i) for i, sample in enumerate(plan["samples"])))
                if retry_of is not None:
                    db.execute("INSERT INTO batch_retries VALUES (?, ?)", (retry_of, job_id))
                return self._record(db, self._row(db, job_id))
            except BaseException:
                manifest_path.unlink(missing_ok=True)
                directory.rmdir()
                raise

    @staticmethod
    def _insert_job(db, job_id, plan, status, message, artifacts):
        now = time.time()
        db.execute("""
            INSERT INTO jobs (id, status, request, plan, progress, message, artifacts, created_at, updated_at, heartbeat_at)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, (job_id, status, plan["request"], json.dumps(plan, ensure_ascii=False),
              100 if status == "completed" else 0, message, json.dumps(artifacts), now, now, now))

    def _record(self, db, row):
        record = _public_record(row)
        if record["status"] == "completed":
            with suppress(JobError, OSError):
                self._artifact_path(self._directory(record["id"]), BUNDLE)
                record["figure_package"] = BUNDLE
        if record["plan"]["id"] == sequencing_batch.WORKFLOW_ID:
            samples = db.execute("""
                SELECT sample_id, status, progress, message, result_ids
                FROM batch_samples WHERE job_id = ? ORDER BY position
            """, (row["id"],))
            result = []
            for item in samples:
                sample = dict(item)
                sample["result_ids"] = json.loads(sample["result_ids"])
                if sample["status"] in ("pending", "running") and row["status"] in ("failed", "cancelled"):
                    sample.update(status=row["status"], message="批处理已中断，样本未完成。")
                result.append(sample)
            record["batch_samples"] = result
        return record

    def retry_failed_batch(self, job_id):
        job = self.get(job_id)
        if job["plan"]["id"] != sequencing_batch.WORKFLOW_ID or job["status"] not in ("completed", "failed", "cancelled"):
            raise JobError("只能重试已经结束的测序批次。")
        failed = [sample["sample_id"] for sample in job["batch_samples"] if sample["status"] == "failed"]
        if not failed:
            raise JobError("这个批次没有失败样本。")
        original = self._directory(job_id) / sequencing_batch.MANIFEST
        with original.open("rb") as stream:
            manifest, options = sequencing_batch.retry_inputs(stream.read(sequencing_batch.MAX_MANIFEST + 1),
                                                              job["plan"], failed)
        return self.create_batch(f"重试 {len(failed)} 个失败的测序样本", manifest, options, retry_of=job_id)

    def _batch_sample_progress(self, job_id, sample, percent, message):
        with self._connect() as db:
            updated = db.execute("""
                UPDATE batch_samples SET status = 'running', progress = ?, message = ?
                WHERE job_id = ? AND sample_id = ? AND
                    EXISTS (SELECT 1 FROM jobs WHERE id = ? AND status = 'running')
            """, (percent, message, job_id, sample, job_id))
            if updated.rowcount != 1:
                raise _JobCancelled

    def _publish_batch_sample(self, db, job_id, sample, children):
        moved = []
        try:
            for child_id, source, plan, artifacts in children:
                if set(artifacts) != set(workflow_for(plan["id"]).OUTPUTS):
                    raise RuntimeError("Unexpected batch sample outputs")
                for name in artifacts:
                    self._artifact_path(source, name)
                seal(source, plan)
                target = self._directory(child_id)
                source.rename(target)
                moved.append((target, source))
                self._insert_job(db, child_id, plan, "completed", "分析完成。", artifacts)
            db.execute("""
                UPDATE batch_samples SET status = 'completed', progress = 100, message = '分析完成。', result_ids = ?
                WHERE job_id = ? AND sample_id = ?
            """, (json.dumps([child[0] for child in children]), job_id, sample))
            db.commit()
        except BaseException:
            for target, source in reversed(moved):
                with suppress(OSError):
                    target.rename(source)
            raise

    def _run_batch(self, directory, job_id, plan, progress):
        with (directory / sequencing_batch.MANIFEST).open("rb") as stream:
            mates, _ = sequencing_batch.parse_manifest(stream.read(sequencing_batch.MAX_MANIFEST + 1))

        def allocate(work):
            key = uuid4().hex
            child = (work / key).resolve()
            child.mkdir()
            return key, child

        samples = plan["samples"]
        for i, sample in enumerate(samples):
            def sample_progress(percent, message):
                progress(max(1, (i * 100 + percent) // len(samples)), f"{sample} · {message}")
                self._batch_sample_progress(job_id, sample, percent, message)
            try:
                with sequencing_batch.run_sample(directory, job_id, sample, mates[sample], plan,
                                                  sample_progress, allocate) as children:
                    with self._connect() as db:
                        db.execute("BEGIN IMMEDIATE")
                        if self._row(db, job_id)["status"] != "running":
                            raise _JobCancelled
                        self._publish_batch_sample(db, job_id, sample, children)
            except _JobCancelled:
                raise
            except (sequencing_batch.BatchError, fastq_qc.FastqError, fastq_clean.CleaningError,
                    read_alignment.AlignmentError, rna_counts.RnaCountsError,
                    atac_peaks.AtacPeakError, chip_peaks.ChipPeakError) as error:
                self._fail_batch_sample(job_id, sample, str(error))
            except (OSError, ValueError) as error:
                logger.warning("Batch sample %s failed with %s", sample, type(error).__name__)
                self._fail_batch_sample(job_id, sample, "样本处理失败。请检查文件格式和计算主机环境。")
        job = self.get(job_id)
        failed = sum(item["status"] == "failed" for item in job["batch_samples"])
        return sequencing_batch.write_summary(directory, job), f"{len(samples) - failed} 个样本完成，{failed} 个失败。"

    def _fail_batch_sample(self, job_id, sample, message):
        with self._connect() as db:
            db.execute("""
                UPDATE batch_samples SET status = 'failed', message = ?
                WHERE job_id = ? AND sample_id = ?
            """, (message[:500], job_id, sample))

    def _singlecell_input(self, job_id: str) -> tuple[bytes, dict]:
        job = self.get(job_id)
        plan = job["plan"]
        if job["status"] != "completed" or plan["id"] != singlecell.WORKFLOW_ID or plan["input_mode"] != "h5ad":
            raise JobError("请引用已完成且使用自带 H5AD 的单细胞质控任务。")
        return self._read_singlecell_upload(job_id), plan["singlecell"]

    def _spatial_upload(self, job_id: str) -> tuple[bytes, dict]:
        job = self.get(job_id)
        plan = job["plan"]
        if job["status"] != "completed" or plan["id"] != spatial.WORKFLOW_ID or plan["input_mode"] != "h5ad":
            raise JobError("请引用已完成且使用自带 H5AD 的空间质控任务。")
        return self._read_singlecell_upload(job_id, limit=spatial.MAX_SPATIAL_UPLOAD_BYTES), plan["spatial"]

    def _read_singlecell_upload(self, job_id: str, *, limit=singlecell.MAX_UPLOAD_BYTES) -> bytes:
        path = self._directory(job_id) / singlecell.INPUT_NAME
        if path.is_symlink() or path.resolve() != path or not path.is_file():
            raise JobError("找不到源任务的 H5AD 文件。")
        try:
            with path.open("rb") as stream:
                return stream.read(limit + 1)
        except OSError as error:
            raise JobError("无法读取源任务的 H5AD 文件。") from error

    def _protein_qc_input(self, job_id: str) -> tuple[bytes, str]:
        job = self.get(job_id)
        plan = job["plan"]
        if job["status"] != "completed" or plan["id"] != proteomics.WORKFLOW_ID or plan["input_mode"] != "abundance-tsv":
            raise JobError("请引用已完成且使用自带丰度表的蛋白组质控任务。")
        path = self._directory(job_id) / proteomics_differential.INPUT_NAME
        if path.is_symlink() or path.resolve() != path or not path.is_file():
            raise JobError("找不到源任务的蛋白丰度表。")
        try:
            with path.open("rb") as stream:
                matrix = stream.read(proteomics.MAX_TABLE_BYTES + 1)
            with self.artifact(job_id, "run.json").open("rb") as stream:
                record = json.loads(stream.read(16 * 1024 + 1))
            if (not 0 < len(matrix) <= proteomics.MAX_TABLE_BYTES
                    or record["source_sha256"]["protein"] != sha256(matrix).hexdigest()
                    or record["scale"] != plan["scale"]):
                raise JobError("源任务的蛋白丰度表或强度尺度校验失败。")
            return matrix, plan["scale"]
        except (KeyError, TypeError, OSError, json.JSONDecodeError, UnicodeError) as error:
            raise JobError("无法读取源蛋白组质控任务。") from error

    def _metabolomics_qc_input(self, job_id: str) -> tuple[bytes, bytes]:
        job = self.get(job_id)
        plan = job["plan"]
        if job["status"] != "completed" or plan["id"] != metabolomics.WORKFLOW_ID or plan["input_mode"] != "peak-tsv":
            raise JobError("请引用已完成且使用自带峰面积表的代谢组质控任务。")
        directory = self._directory(job_id)
        try:
            with self.artifact(job_id, "run.json").open("rb") as stream:
                checksums = json.loads(stream.read(16 * 1024 + 1))["source_sha256"]
            inputs = {}
            for name, limit in (("peaks", metabolomics.MAX_TABLE_BYTES), ("injections", metabolomics.MAX_METADATA_BYTES)):
                path = directory / f"{name}.tsv"
                if path.is_symlink() or path.resolve() != path or not path.is_file():
                    raise JobError("找不到源质控任务的峰面积表或进样表。")
                with path.open("rb") as stream:
                    raw = stream.read(limit + 1)
                if not 0 < len(raw) <= limit or checksums[name] != sha256(raw).hexdigest():
                    raise JobError("源质控任务的峰面积表或进样表校验失败。")
                inputs[name] = raw
            return inputs["peaks"], inputs["injections"]
        except (KeyError, TypeError, OSError, json.JSONDecodeError, UnicodeError) as error:
            raise JobError("无法读取源代谢组质控任务。") from error

    def _cluster_source(self, job_id: str) -> tuple[bytes, dict, bytes]:

        job = self.get(job_id)
        plan = job["plan"]
        if job["status"] != "completed" or plan["id"] != singlecell_cluster.WORKFLOW_ID or plan["input_mode"] != "h5ad":
            raise JobError("请引用已完成且使用自带 H5AD 的单细胞聚类任务。")
        try:
            h5ad = self._read_singlecell_upload(job_id)
            with self.artifact(job_id, "run.json").open("rb") as stream:
                source = json.loads(stream.read(32 * 1024 + 1))
            with self.artifact(job_id, "cell-clusters.csv").open("rb") as stream:
                cells = stream.read(pseudobulk.MAX_CLUSTER_BYTES + 1)
            if (source["source_sha256"]["h5ad"] != sha256(h5ad).hexdigest()
                    or not 0 < len(cells) <= pseudobulk.MAX_CLUSTER_BYTES):
                raise JobError("源聚类输入或结果校验失败。")
            return h5ad, plan["settings"]["qc"], cells
        except (KeyError, TypeError, OSError, json.JSONDecodeError, UnicodeError) as error:
            raise JobError("无法读取源聚类任务。") from error

    def _geo_source(self, job_id: str) -> Path:
        record = self.get(job_id)
        if record["plan"]["id"] != geo_import.WORKFLOW_ID or record["plan"]["input_mode"] != "public-geo":
            raise JobError("请选择已完成的 GEO 公开数据导入。")
        self.artifact(job_id, "expression.tsv")
        self.artifact(job_id, "samples.tsv")
        return self.artifact(job_id, "run.json").parent

    def geo_preview(self, job_id: str) -> dict:
        source = self._geo_source(job_id)
        try:
            return geo_study.preview(source)
        except (OSError, ValueError, KeyError, TypeError) as error:
            raise JobError("GEO 导入记录无法读取，请重新导入。") from error

    @staticmethod
    def _expire_workers(db: sqlite3.Connection) -> None:
        now = time.time()
        db.execute("""
            UPDATE jobs SET
                message = CASE WHEN status = 'cancelling' THEN ? ELSE ? END,
                status = CASE WHEN status = 'cancelling' THEN 'cancelled' ELSE 'failed' END,
                updated_at = ?
            WHERE status IN ('queued', 'running', 'cancelling') AND heartbeat_at < ?
        """, ("任务已取消。", "本机执行进程失去响应，请另开一项任务重试。", now,
              now - STALE_AFTER_SECONDS))

    def get(self, job_id: str) -> dict:
        with self._connect() as db:
            self._expire_workers(db)
            return self._record(db, self._row(db, job_id))

    def list(self) -> list[dict]:
        with self._connect() as db:
            self._expire_workers(db)
            rows = db.execute("SELECT * FROM jobs ORDER BY created_at DESC, id LIMIT 50")
            return [self._record(db, row) for row in rows]

    def submit(self, job_id: str) -> dict:
        plan = self.get(job_id)
        if plan["status"] != "pending":
            raise JobError("只有待确认的任务可以运行。")
        try:
            registered = workflow_for(plan["plan"]["id"])
            if registered is sequencing_batch:
                registered.require_pipeline(plan["plan"])
            else:
                registered.require_analysis_dependencies()
            if registered is geo_study and (plan["plan"]["study"] or {}).get("mode") == "raw-counts":
                differential.require_analysis_dependencies()
        except ValueError as error:
            raise JobError(str(error)) from error

        now = time.time()
        with self._connect() as db:
            db.execute("BEGIN IMMEDIATE")
            self._expire_workers(db)
            if db.execute("SELECT 1 FROM jobs WHERE status IN ('queued', 'running', 'cancelling') LIMIT 1").fetchone():
                raise JobError("计算主机已有任务运行。请等该任务结束后再提交。")
            result = db.execute("""
                UPDATE jobs SET status = 'queued', message = ?, updated_at = ?, heartbeat_at = ?
                WHERE id = ? AND status = 'pending'
            """, ("任务已提交。", now, now, job_id))
            if result.rowcount != 1:
                raise JobError("只有待确认的任务可以运行。")

        try:
            self._launch(job_id)
        except OSError:
            logger.exception("Could not start the local analysis worker for %s", job_id)
            self._close_unfinished(job_id, "无法启动本机执行进程，请另开一项任务重试。")
        return self.get(job_id)

    def _launch(self, job_id: str) -> None:
        command = [sys.executable, "-E", str(Path(__file__).resolve()), "--worker", str(self.root), job_id]
        worker_env = os.environ.copy()
        for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMBA_NUM_THREADS"):
            worker_env[variable] = "1"
        options = (
            {"creationflags": subprocess.CREATE_NO_WINDOW | subprocess.CREATE_NEW_PROCESS_GROUP}
            if os.name == "nt" else {"start_new_session": True}
        )
        with (self._directory(job_id) / "worker.log").open("xb") as log:
            process = subprocess.Popen(
                command, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                cwd=self._directory(job_id), env=worker_env, **options,
            )
        threading.Thread(target=self._watch_process, args=(job_id, process), daemon=True).start()

    def _watch_process(self, job_id: str, process: subprocess.Popen) -> None:
        process.wait()
        try:
            self._close_unfinished(job_id, "本机执行进程提前退出，请另开一项任务重试。")
        except sqlite3.Error:
            logger.exception("Could not record worker exit for %s", job_id)

    def _close_unfinished(self, job_id: str, message: str) -> None:
        with self._connect() as db:
            db.execute("""
                UPDATE jobs SET
                    message = CASE WHEN status = 'cancelling' THEN ? ELSE ? END,
                    status = CASE WHEN status = 'cancelling' THEN 'cancelled' ELSE 'failed' END,
                    updated_at = ?
                WHERE id = ? AND status IN ('queued', 'running', 'cancelling')
            """, ("任务已取消。", message, time.time(), job_id))

    def cancel(self, job_id: str) -> dict:
        with self._connect() as db:
            db.execute("BEGIN IMMEDIATE")
            self._expire_workers(db)
            row = self._row(db, job_id)
            status = row["status"]
            if status in ("cancelled", "cancelling"):
                return self._record(db, row)
            if status in ("pending", "queued"):
                next_status, message = "cancelled", "任务已取消。"
            elif status == "running":
                next_status, message = "cancelling", "正在停止任务。"
            else:
                raise JobError("该任务已经结束。")
            db.execute("UPDATE jobs SET status = ?, message = ?, updated_at = ? WHERE id = ?",
                       (next_status, message, time.time(), job_id))
            return self._record(db, self._row(db, job_id))

    def artifact(self, job_id: str, name: str) -> Path:
        record = self.get(job_id)
        if record["status"] != "completed" or not (
                name in record["artifacts"] or (name == BUNDLE and record.get("figure_package") == BUNDLE)):
            raise JobError("找不到该结果文件。")
        return self._artifact_path(self._directory(job_id), name)

    def _heartbeat(self, job_id: str, stopped: threading.Event) -> None:
        while not stopped.wait(HEARTBEAT_SECONDS):
            try:
                with self._connect() as db:
                    db.execute("""
                        UPDATE jobs SET heartbeat_at = ?
                        WHERE id = ? AND status IN ('running', 'cancelling')
                    """, (time.time(), job_id))
            except sqlite3.Error:
                logger.exception("Could not record worker heartbeat for %s", job_id)

    def _progress(self, job_id: str, percent: int, message: str) -> None:
        now = time.time()
        with self._connect() as db:
            updated = db.execute("""
                UPDATE jobs SET progress = MAX(progress, ?), message = ?, updated_at = ?, heartbeat_at = ?
                WHERE id = ? AND status = 'running'
            """, (max(0, min(99, percent)), str(message)[:500], now, now, job_id))
            if updated.rowcount != 1:
                raise _JobCancelled

    def _finish(self, job_id: str, status: str, message: str,
                artifacts: list[str] | None = None) -> None:
        with self._connect() as db:
            db.execute("BEGIN IMMEDIATE")
            row = self._row(db, job_id)
            if row["status"] not in ("running", "cancelling"):
                return
            if row["status"] == "cancelling":
                status, message, artifacts = "cancelled", "任务已取消。", None
            db.execute("""
                UPDATE jobs SET status = ?, message = ?, progress = ?, artifacts = ?, updated_at = ?
                WHERE id = ?
            """, (status, message[:500], 100 if status == "completed" else row["progress"],
                  json.dumps(artifacts or []), time.time(), job_id))

    def _run_worker(self, job_id: str) -> None:
        with self._connect() as db:
            db.execute("BEGIN IMMEDIATE")
            row = self._row(db, job_id)
            if row["status"] != "queued":
                return
            plan = json.loads(row["plan"])
            workflow, mode = workflow_for(plan["id"]), plan["input_mode"]
            now = time.time()
            db.execute("""
                UPDATE jobs SET status = 'running', message = ?, updated_at = ?, heartbeat_at = ?
                WHERE id = ?
            """, ("正在读取分析输入。", now, now, job_id))

        stopped = threading.Event()
        thread = threading.Thread(target=self._heartbeat, args=(job_id, stopped), daemon=True)
        thread.start()
        try:
            directory = self._directory(job_id)

            def progress(percent: int, message: str) -> None:
                self._progress(job_id, percent, message)

            progress(1, "正在读取分析输入。")
            completion = "分析完成。"
            if workflow is sequencing_batch:
                artifacts, completion = self._run_batch(directory, job_id, plan, progress)
            elif workflow is differential:
                artifacts = workflow.run_analysis(directory, mode, progress, contrast=plan["contrast"])
            elif workflow is cnv:
                artifacts = workflow.run_analysis(directory, mode, progress, threshold=plan["threshold"])
            elif workflow is gwas:
                artifacts = workflow.run_analysis(directory, mode, progress, p_threshold=plan["p_threshold"])
            elif workflow is plots:
                artifacts = workflow.run_analysis(directory, mode, progress, spec=plan["plot"])
            elif workflow is geo_import:
                artifacts = workflow.run_analysis(directory, mode, progress, source=plan["geo"])
            elif workflow is gene_annotation:
                artifacts = workflow.run_analysis(directory, mode, progress, file_format=plan["format"])
            elif workflow is geo_study:
                spec = plan["study"]
                source = self._geo_source(spec["parent_id"]) if spec else None
                artifacts = workflow.run_analysis(directory, mode, progress, spec=spec, source_dir=source)
            elif workflow is singlecell:
                artifacts = workflow.run_analysis(directory, mode, progress, settings=plan["singlecell"])
            elif workflow is spatial:
                artifacts = workflow.run_analysis(directory, mode, progress, settings=plan["spatial"])
            elif workflow is proteomics:
                artifacts = workflow.run_analysis(directory, mode, progress, scale=plan["scale"])
            elif workflow is proteomics_differential:
                artifacts = workflow.run_analysis(directory, mode, progress, scale=plan["scale"],
                                                  contrast=plan["contrast"], parent=plan.get("source_job_id"))
            elif workflow is metabolomics_differential:
                artifacts = workflow.run_analysis(directory, mode, progress, contrast=plan["contrast"],
                                                  parent=plan.get("source_job_id"))
            elif workflow is microbiome:
                artifacts = workflow.run_analysis(directory, mode, progress, permanova=plan["permanova"])
            elif workflow is atac_differential:
                parent = plan.get("source_job_id")
                source = None
                if parent is not None:
                    source = (self.artifact(parent, atac_consensus.MATRIX), self.artifact(parent, atac_consensus.BED))
                artifacts = workflow.run_analysis(directory, mode, progress, plan=plan, source=source)
            elif workflow is atac_consensus:
                peaks = [self.artifact(source, atac_peaks.PEAKS) for source in plan.get("source_job_ids", [])]
                bams = [self.artifact(source, read_alignment.BAM) for source in plan.get("alignment_job_ids", [])]
                artifacts = workflow.run_analysis(directory, mode, progress, plan=plan, peaks=peaks, bams=bams)
            elif workflow is atac_peaks:
                parent = plan.get("source_job_id")
                source = self.artifact(parent, read_alignment.BAM) if parent is not None else None
                artifacts = workflow.run_analysis(directory, mode, progress, plan=plan, source=source)
            elif workflow is chip_peaks:
                sources = [] if mode == "demo" else [self.artifact(plan[key], read_alignment.BAM)
                                                     for key in ("treatment_job_id", "control_job_id")]
                artifacts = workflow.run_analysis(directory, mode, progress, plan=plan, sources=sources)
            elif workflow is rna_count_matrix:
                paths = [self.artifact(source_id, rna_counts.COUNTS) for source_id in plan.get("source_job_ids", [])]
                artifacts = workflow.run_analysis(directory, mode, progress, plan=plan, paths=paths)
            elif workflow is rna_counts:
                parent = plan.get("source_job_id")
                source = self.artifact(parent, fastq_clean.ARCHIVE) if parent is not None else None
                artifacts = workflow.run_analysis(directory, mode, progress, plan=plan, source=source)
            elif workflow is small_variants:
                parent = plan.get("source_job_id")
                bam = source_reference = None
                if parent is not None:
                    bam = self.artifact(parent, read_alignment.BAM)
                    self.artifact(parent, read_alignment.BAI)
                    source_reference = self._directory(parent) / read_alignment.REFERENCE
                artifacts = workflow.run_analysis(directory, mode, progress, plan=plan, bam=bam,
                                                  source_reference=source_reference)
            elif workflow is bam_coverage:
                parent = plan.get("source_job_id")
                source = self.artifact(parent, read_alignment.BAM) if parent is not None else None
                artifacts = workflow.run_analysis(directory, mode, progress, source=source, parent=parent)
            elif workflow is read_alignment:
                parent = plan.get("source_job_id")
                source = self.artifact(parent, fastq_clean.ARCHIVE) if parent is not None else None
                artifacts = workflow.run_analysis(directory, mode, progress, plan=plan, source=source)
            elif workflow is fastq_clean:
                artifacts = workflow.run_analysis(directory, mode, progress, settings=plan["cleaning"])
            elif workflow is coexpression:
                artifacts = workflow.run_analysis(directory, mode, progress, target_gene=plan["target_gene"])
            elif workflow is multiomics:
                artifacts = workflow.run_analysis(directory, mode, progress,
                                                  protein_zero_is_missing=plan["protein_zero_is_missing"])
            elif workflow is splicing:
                artifacts = workflow.run_analysis(directory, mode, progress, min_support=plan["min_support"])
            elif workflow is atac:
                artifacts = workflow.run_analysis(directory, mode, progress, thresholds=plan["thresholds"])
            elif workflow is vcf_overview:
                artifacts = workflow.run_analysis(directory, mode, progress, settings=plan["settings"])
            elif workflow is pathways:
                artifacts = workflow.run_analysis(directory, mode, progress, settings=plan["settings"])
            elif workflow is singlecell_cluster:
                artifacts = workflow.run_analysis(directory, mode, progress, settings=plan["settings"])
            elif workflow is pseudobulk:
                artifacts = workflow.run_analysis(directory, mode, progress, settings=plan["settings"],
                                                  parent=plan.get("source_job_id"))
            elif workflow is spatial_expression:
                artifacts = workflow.run_analysis(directory, mode, progress, settings=plan["settings"],
                                                  parent=plan.get("source_job_id"))
            elif workflow is spatial_regions:
                artifacts = workflow.run_analysis(directory, mode, progress, settings=plan["settings"],
                                                  parent=plan.get("source_job_id"))
            elif workflow is docking_benchmark:
                artifacts = workflow.run_analysis(directory, mode, progress)
            elif workflow is ligand_docking:
                artifacts = workflow.run_analysis(directory, mode, progress, shared_frame=plan["shared_frame"])
            else:
                artifacts = workflow.run_analysis(directory, mode, progress)
            if len(artifacts) != len(workflow.OUTPUTS) or set(artifacts) != set(workflow.OUTPUTS):
                raise RuntimeError("Analysis returned an unexpected result set")
            for name in artifacts:
                self._artifact_path(directory, name)
            seal(directory, plan)
            self._finish(job_id, "completed", completion, artifacts)
        except _JobCancelled:
            self._finish(job_id, "cancelled", "任务已取消。")
        except (analysis.TrajectoryError, expression.ExpressionError, differential.DifferentialError, plots.PlotError,
                singlecell.SingleCellError, metabolomics.MetabolomicsError, methylation.MethylationError,
                splicing.SplicingError, atac.AtacError, vcf_overview.VcfError, peak_annotation.PeakError, microbiome.MicrobiomeError,
                multiomics.MultiomicsError, survival.SurvivalError, interval_overlap.IntervalError, gwas.GwasError,
                cnv.CnvError, coexpression.CoexpressionError, fastq_qc.FastqError, fastq_clean.CleaningError,
                read_alignment.AlignmentError, bam_coverage.CoverageError, small_variants.VariantError,
                rna_counts.RnaCountsError, rna_count_matrix.MatrixError, chip_peaks.ChipPeakError,
                atac_peaks.AtacPeakError, atac_consensus.ConsensusError,
                atac_differential.AccessibilityError, sequencing_batch.BatchError, docking_benchmark.DockingBenchmarkError,
                hsp90_case.StructureCaseError,
                ligand_docking.DockingInputError, SourceError, JobError) as error:
            self._finish(job_id, "failed", str(error))
        except Exception:
            logger.exception("Unexpected analysis worker error for %s", job_id)
            self._finish(job_id, "failed", "计算主机执行失败。请将任务编号交给管理员查看日志。")
        finally:
            stopped.set()
            thread.join()


if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[1] != "--worker":
        raise SystemExit("This is the internal local job worker.")
    JobStore(Path(sys.argv[2]))._run_worker(sys.argv[3])
