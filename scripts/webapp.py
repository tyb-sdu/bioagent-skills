"""Loopback-only browser interface for local analysis jobs."""

import argparse
import base64
import binascii
import hmac
import json
import re
import secrets
import shutil
import stat
import sys
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Optional

if __package__:
    from .differential import MAX_GROUP_BYTES, WORKFLOW_ID as DE_ID
    from .expression import MAX_MATRIX_BYTES, WORKFLOW_ID as EXPRESSION_ID
    from .figure_export import FONT_DIR, FONT_FILES
    from .jobs import JobError, JobStore, MAX_TOPOLOGY_BYTES, MAX_TRAJECTORY_BYTES, methods
    from .plots import MAX_TABLE_BYTES, WORKFLOW_ID as PLOT_ID
    from .gene_annotation import MAX_INPUT as MAX_ANNOTATION_BYTES, WORKFLOW_ID as ANNOTATION_ID
    from .geo_import import WORKFLOW_ID as GEO_ID
    from .geo_discovery import QueryError, search_studies
    from .geo_study import TITLE as STUDY_TITLE, WORKFLOW_ID as STUDY_ID
    from .singlecell import MAX_UPLOAD_BYTES as MAX_H5AD_BYTES, WORKFLOW_ID as SINGLECELL_ID
    from .spatial import MAX_SPATIAL_UPLOAD_BYTES, WORKFLOW_ID as SPATIAL_ID
    from . import atac, atac_consensus, atac_differential, atac_peaks, bam_coverage, docking_benchmark, hsp90_case, ligand_docking, chip_peaks, cnv, coexpression, fastq_clean, fastq_qc, gwas, interval_overlap, metabolomics, metabolomics_differential, methylation, microbiome, multiomics, pathways, peak_annotation, proteomics, proteomics_differential, pseudobulk, read_alignment, rna_count_matrix, rna_counts, singlecell_cluster, spatial_expression, spatial_regions, splicing, small_variants, sequencing_batch, survival, vcf_overview
    from .public_source import SourceError
    from .trajectory import WORKFLOW_ID as TRAJECTORY_ID
else:
    from differential import MAX_GROUP_BYTES, WORKFLOW_ID as DE_ID
    from expression import MAX_MATRIX_BYTES, WORKFLOW_ID as EXPRESSION_ID
    from figure_export import FONT_DIR, FONT_FILES
    from jobs import JobError, JobStore, MAX_TOPOLOGY_BYTES, MAX_TRAJECTORY_BYTES, methods
    from plots import MAX_TABLE_BYTES, WORKFLOW_ID as PLOT_ID
    from gene_annotation import MAX_INPUT as MAX_ANNOTATION_BYTES, WORKFLOW_ID as ANNOTATION_ID
    from geo_import import WORKFLOW_ID as GEO_ID
    from geo_discovery import QueryError, search_studies
    from geo_study import TITLE as STUDY_TITLE, WORKFLOW_ID as STUDY_ID
    from singlecell import MAX_UPLOAD_BYTES as MAX_H5AD_BYTES, WORKFLOW_ID as SINGLECELL_ID
    from spatial import MAX_SPATIAL_UPLOAD_BYTES, WORKFLOW_ID as SPATIAL_ID
    import proteomics
    import proteomics_differential
    import metabolomics
    import metabolomics_differential
    import methylation
    import microbiome
    import multiomics
    import splicing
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
    import fastq_clean
    import fastq_qc
    import gwas
    import interval_overlap
    import pathways
    import peak_annotation
    import pseudobulk
    import read_alignment
    import rna_count_matrix
    import rna_counts
    import singlecell_cluster
    import spatial_expression
    import spatial_regions
    import small_variants
    import sequencing_batch
    import survival
    import vcf_overview
    from public_source import SourceError
    from trajectory import WORKFLOW_ID as TRAJECTORY_ID


HOST = "127.0.0.1"
DEFAULT_PORT = 8765
MAX_REQUEST_BYTES = 4 * ((MAX_TOPOLOGY_BYTES + 2) // 3 + (MAX_TRAJECTORY_BYTES + 2) // 3) + 4096
MAX_CREATE_BYTES = 4 * max((MAX_SPATIAL_UPLOAD_BYTES + 2) // 3 + (spatial_regions.MAX_DONOR_BYTES + 2) // 3,
                           2 * ((fastq_qc.MAX_UPLOAD_BYTES + 2) // 3) + (read_alignment.MAX_REFERENCE_BYTES + 2) // 3) + 4096
JOB_ROUTE = re.compile(r"/api/jobs/([0-9a-f]{32})(?:/(submit|cancel|retry|study|artifacts/([a-z0-9.-]+)))?")
ARTIFACT_TYPES = {
    "figures.zip": "application/zip",
    "report.html": "text/html; charset=utf-8",
    hsp90_case.ARCHIVE: "application/zip",
    docking_benchmark.ARCHIVE: "application/zip",
    docking_benchmark.TABLE: "text/csv; charset=utf-8",
    ligand_docking.ARCHIVE: "application/zip",
    ligand_docking.POSES: "chemical/x-mdl-sdfile",
    "metrics.csv": "text/csv; charset=utf-8",
    "differential.csv": "text/csv; charset=utf-8",
    "similarity.csv": "text/csv; charset=utf-8",
    "plot.png": "image/png",
    "figure.svg": "image/svg+xml",
    "figure.pdf": "application/pdf",
    "expression.tsv": "text/tab-separated-values; charset=utf-8",
    "samples.tsv": "text/tab-separated-values; charset=utf-8",
    "groups.tsv": "text/tab-separated-values; charset=utf-8",
    "annotations.tsv": "text/tab-separated-values; charset=utf-8",
    "statistics.csv": "text/csv; charset=utf-8",
    "study.zip": "application/zip",
    "cell-qc.csv": "text/csv; charset=utf-8",
    "sample-qc.csv": "text/csv; charset=utf-8",
    "singlecell.zip": "application/zip",
    "spot-qc.csv": "text/csv; charset=utf-8",
    "spatial.zip": "application/zip",
    "proteomics.zip": "application/zip",
    "protein-differential.csv": "text/csv; charset=utf-8",
    "proteomics-differential.zip": "application/zip",
    "metabolomics.zip": "application/zip",
    "metabolomics-differential.csv": "text/csv; charset=utf-8",
    "metabolomics-differential.zip": "application/zip",
    "volcano.png": "image/png",
    "heatmap.png": "image/png",
    "alpha-diversity.csv": "text/csv; charset=utf-8",
    "bray-curtis.csv": "text/csv; charset=utf-8",
    "microbiome.zip": "application/zip",
    "gene-correlations.csv": "text/csv; charset=utf-8",
    "co-varying-genes.csv": "text/csv; charset=utf-8",
    "multiomics.zip": "application/zip",
    "coexpression-ranking.csv": "text/csv; charset=utf-8",
    "coexpression-candidates.csv": "text/csv; charset=utf-8",
    "coexpression.zip": "application/zip",
    "fastq-lengths.csv": "text/csv; charset=utf-8",
    "fastq-cycles.csv": "text/csv; charset=utf-8",
    "fastq-qc.zip": "application/zip",
    "fastq-before-after.csv": "text/csv; charset=utf-8",
    "fastq-cleaning.zip": "application/zip",
    read_alignment.BAM: "application/octet-stream",
    read_alignment.BAI: "application/octet-stream",
    bam_coverage.TABLE: "text/csv; charset=utf-8",
    small_variants.VCF: "application/gzip",
    small_variants.INDEX: "application/octet-stream",
    chip_peaks.PEAKS: "text/tab-separated-values; charset=utf-8",
    atac_peaks.PEAKS: "text/tab-separated-values; charset=utf-8",
    atac_peaks.LENGTHS: "text/tab-separated-values; charset=utf-8",
    atac_consensus.BED: "text/tab-separated-values; charset=utf-8",
    atac_consensus.MATRIX: "text/tab-separated-values; charset=utf-8",
    atac_consensus.SAMPLES: "text/tab-separated-values; charset=utf-8",
    atac_differential.TABLE: "text/tab-separated-values; charset=utf-8",
    sequencing_batch.RESULTS: "text/tab-separated-values; charset=utf-8",
    rna_counts.COUNTS: "text/tab-separated-values; charset=utf-8",
    rna_counts.ASSIGNMENT: "text/tab-separated-values; charset=utf-8",
    rna_count_matrix.MATRIX: "text/tab-separated-values; charset=utf-8",
    rna_count_matrix.SAMPLE_STATS: "text/tab-separated-values; charset=utf-8",
    "km-estimates.csv": "text/csv; charset=utf-8",
    "log-rank.csv": "text/csv; charset=utf-8",
    "survival.zip": "application/zip",
    "shared-regions.bed": "text/plain; charset=utf-8",
    "interval-coverage.tsv": "text/tab-separated-values; charset=utf-8",
    "chromosome-overlap.csv": "text/csv; charset=utf-8",
    "interval-overlap.zip": "application/zip",
    "gwas-hits.tsv": "text/tab-separated-values; charset=utf-8",
    "gwas-chromosomes.csv": "text/csv; charset=utf-8",
    "gwas-overview.zip": "application/zip",
    "cnv-samples.csv": "text/csv; charset=utf-8",
    "cnv-chromosomes.csv": "text/csv; charset=utf-8",
    "cnv-segments.tsv": "text/tab-separated-values; charset=utf-8",
    "cnv-overview.zip": "application/zip",
    "methylation.zip": "application/zip",
    "splicing.zip": "application/zip",
    "scatac.zip": "application/zip",
    "pathways.zip": "application/zip",
    "enrichment.csv": "text/csv; charset=utf-8",
    "cell-clusters.csv": "text/csv; charset=utf-8",
    "cluster-markers.csv": "text/csv; charset=utf-8",
    "cell-clustering.zip": "application/zip",
    "pseudobulk.zip": "application/zip",
    "spatial-expression.zip": "application/zip",
    "spatial-genes.csv": "text/csv; charset=utf-8",
    "spot-expression.csv": "text/csv; charset=utf-8",
    "spatial-regions.zip": "application/zip",
    "section-regions.csv": "text/csv; charset=utf-8",
    "variant-samples.csv": "text/csv; charset=utf-8",
    "filtered-variants.tsv": "text/tab-separated-values; charset=utf-8",
    "vcf-overview.zip": "application/zip",
    "peak-annotations.tsv": "text/tab-separated-values; charset=utf-8",
    "peak-annotation.zip": "application/zip",
    "run.json": "application/json; charset=utf-8",
}


class RequestError(ValueError):
    def __init__(self, status: int, message: str):
        super().__init__(message)
        self.status = status


def decode_upload(value: object, limit: int) -> bytes:
    if not isinstance(value, str) or len(value) > 4 * ((limit + 2) // 3):
        raise RequestError(413, "上传文件超过大小限制，或文件格式无效。")
    try:
        data = base64.b64decode(value, validate=True)
    except (binascii.Error, ValueError) as error:
        raise RequestError(400, "上传文件编码无效。") from error
    if not data:
        raise RequestError(400, "上传文件为空。")
    if len(data) > limit:
        raise RequestError(413, "上传文件超过大小限制。")
    return data


class LocalServer(ThreadingHTTPServer):
    def __init__(self, port: int, store: JobStore, *, compute_host: bool, access_token: str | None):
        if compute_host and not access_token:
            raise ValueError("计算主机模式需要访问口令。")
        self.store = store
        self.compute_host = compute_host
        self.authorization = (b"Basic " + base64.b64encode(f"bioagent:{access_token}".encode("ascii"))) if access_token else None
        self.csrf_token = secrets.token_urlsafe(32)
        self.template = Path(__file__).with_name("web_ui.html").read_text(encoding="utf-8")
        super().__init__((HOST, port), Handler)
        self.allowed_host = HOST if self.server_port == 80 else f"{HOST}:{self.server_port}"
        self.origin = f"http://{self.allowed_host}"


class Handler(BaseHTTPRequestHandler):
    server: LocalServer
    server_version = "BioAgent"
    sys_version = ""

    def setup(self):
        self.request.settimeout(20)
        super().setup()

    def log_message(self, format, *args):
        # The server is polled by the dashboard. Avoid recording requests and URLs.
        pass

    def _check_request(self, write: bool = False):
        if self.headers.get_all("Host") != [self.server.allowed_host]:
            raise RequestError(403, "请使用 BioAgent 启动时显示的本地地址。")
        origin = self.headers.get_all("Origin")
        if (origin is not None or write) and origin != [self.server.origin]:
            raise RequestError(403, "此请求必须来自本地工作台。")
        if self.server.authorization is not None:
            credentials = self.headers.get_all("Authorization", [])
            if len(credentials) != 1 or not hmac.compare_digest(credentials[0].encode("utf-8"), self.server.authorization):
                raise RequestError(401, "请登录计算主机工作台。")
        if write:
            tokens = self.headers.get_all("X-BioAgent-CSRF", [])
            if len(tokens) != 1 or not hmac.compare_digest(tokens[0].encode("utf-8"), self.server.csrf_token.encode("ascii")):
                raise RequestError(403, "工作台已重新启动，请刷新页面后再试。")

    def _headers(self, status: int, content_type: str, length: int, *, nonce: str = "", download: str = ""):
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(length))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("X-Frame-Options", "DENY")
        self.send_header("Referrer-Policy", "same-origin")
        if status == 401:
            self.send_header("WWW-Authenticate", 'Basic realm="BioAgent Workbench", charset="UTF-8"')
        policy = "default-src 'none'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'"
        if nonce:
            policy += f"; script-src 'nonce-{nonce}'; style-src 'nonce-{nonce}'; img-src 'self' data:; font-src 'self'; connect-src 'self'"
        self.send_header("Content-Security-Policy", policy)
        if download:
            self.send_header("Content-Disposition", f'attachment; filename="{download}"')
        self.end_headers()

    def _send(self, status: int, payload: bytes, mime: str, *, nonce: str = ""):
        self._headers(status, mime, len(payload), nonce=nonce)
        self.wfile.write(payload)

    def _json(self, status: int, payload: dict):
        self._send(status, json.dumps(payload, ensure_ascii=False).encode("utf-8"), "application/json; charset=utf-8")

    def _page(self):
        nonce = secrets.token_urlsafe(24)
        html = self.server.template.replace("__BIOAGENT_CSRF__", self.server.csrf_token)
        html = html.replace("__BIOAGENT_CSP_NONCE__", nonce)
        html = html.replace("__BIOAGENT_COMPUTE_HOST__", "true" if self.server.compute_host else "false")
        catalog = {"roles": methods.ROLES, "entries": {k: methods.guidance(k) for k in methods.METHODS}}
        # Only versioned server metadata is substituted, never user input.
        html = html.replace("__BIOAGENT_METHODS__", json.dumps(catalog, ensure_ascii=False).replace("<", "\\u003c"))
        self._send(200, html.encode("utf-8"), "text/html; charset=utf-8", nonce=nonce)

    def _read_json(self, limit: int = MAX_REQUEST_BYTES) -> dict:
        if self.headers.get("Transfer-Encoding") or self.headers.get("Content-Encoding"):
            raise RequestError(400, "请发送标准 JSON 请求。")
        if self.headers.get_content_type() != "application/json":
            raise RequestError(415, "请发送 application/json 请求。")
        lengths = self.headers.get_all("Content-Length", [])
        if len(lengths) != 1 or not re.fullmatch(r"[0-9]{1,8}", lengths[0]):
            raise RequestError(411, "请求需要有效的长度。")
        length = int(lengths[0])
        if length > limit:
            raise RequestError(413, "上传文件超过大小限制。")
        try:
            payload = json.loads(self.rfile.read(length).decode("utf-8"))
        except (UnicodeError, ValueError, RecursionError) as error:
            raise RequestError(400, "请求中的 JSON 无效。") from error
        if not isinstance(payload, dict):
            raise RequestError(400, "请求需要一个 JSON 对象。")
        return payload

    def _download(self, job_id: str, name: str):
        if name not in ARTIFACT_TYPES:
            raise RequestError(404, "结果文件不存在。")
        path = self.server.store.artifact(job_id, name)
        with path.open("rb") as download:
            self._headers(200, ARTIFACT_TYPES[name], path.stat().st_size, download="" if name == "plot.png" else name)
            shutil.copyfileobj(download, self.wfile)

    def _get(self):
        self._check_request()
        if self.path == "/":
            self._page()
            return
        if self.path in {"/fonts/" + name for name in (*FONT_FILES, "LICENSE.md")}:
            path = FONT_DIR / self.path.rsplit("/", 1)[1]
            data = path.read_bytes()
            self._headers(200, "font/ttf" if path.suffix == ".ttf" else "text/plain; charset=utf-8", len(data))
            self.wfile.write(data)
            return
        if self.path == "/api/jobs":
            self._json(200, {"jobs": self.server.store.list()})
            return
        match = JOB_ROUTE.fullmatch(self.path)
        if match is None:
            raise RequestError(404, "页面或任务不存在。")
        job_id, action, artifact = match.groups()
        try:
            if artifact is not None:
                self._download(job_id, artifact)
            elif action == "study":
                self._json(200, self.server.store.geo_preview(job_id))
            elif action is None:
                self._json(200, self.server.store.get(job_id))
            else:
                raise RequestError(405, "此操作需要由工作台提交。")
        except (JobError, FileNotFoundError) as error:
            raise RequestError(404, "任务或结果文件不存在。") from error

    def _post(self):
        self._check_request(write=True)
        if self.path == "/api/geo/search":
            if not self.server.compute_host:
                raise RequestError(403, "请从计算主机的工作台检索 GEO。")
            try:
                result = search_studies(self._read_json())
            except QueryError as error:
                raise RequestError(400, str(error)) from error
            except SourceError as error:
                raise RequestError(502, str(error)) from error
            self._json(200, result)
            return
        if self.path == "/api/jobs":
            payload = self._read_json(MAX_CREATE_BYTES)
            workflow = payload.pop("workflow", TRAJECTORY_ID)
            if not isinstance(payload.get("request"), str):
                raise RequestError(400, "请输入分析需求。")
            job_args = {}
            if workflow == hsp90_case.WORKFLOW_ID:
                if set(payload) != {"request"}:
                    raise RequestError(400, "只支持公开 2XHT/C0Y 固定案例。")
                job_args["workflow_id"] = workflow
            elif workflow == docking_benchmark.WORKFLOW_ID:
                if set(payload) != {"request"}:
                    raise RequestError(400, "公开对接基准固定使用四个 RCSB 共晶结构。")
                job_args["workflow_id"] = workflow
            elif workflow == ligand_docking.WORKFLOW_ID:
                required = {"request", "protein_pdb", "ligand_sdf"}
                if not required <= payload.keys() or payload.keys() - required - {"shared_frame"}:
                    raise RequestError(400, "请同时上传人源 Hsp90α PDB 和 3D 小分子 SDF。")
                shared_frame = payload.get("shared_frame", False)
                if type(shared_frame) is not bool:
                    raise RequestError(400, "同坐标系选项须为布尔值。")
                job_args.update(workflow_id=workflow, docking_shared_frame=shared_frame,
                                docking_protein=decode_upload(payload["protein_pdb"], ligand_docking.MAX_PROTEIN),
                                docking_ligand=decode_upload(payload["ligand_sdf"], ligand_docking.MAX_LIGAND))
            elif workflow == TRAJECTORY_ID:
                if set(payload) not in ({"request"}, {"request", "topology", "trajectory"}):
                    raise RequestError(400, "使用自己的轨迹时，请同时提供 PDB 和 DCD。")
                if "topology" in payload:
                    job_args["topology"] = decode_upload(payload["topology"], MAX_TOPOLOGY_BYTES)
                    job_args["trajectory"] = decode_upload(payload["trajectory"], MAX_TRAJECTORY_BYTES)
            elif workflow == EXPRESSION_ID:
                if set(payload) not in ({"request"}, {"request", "matrix"}):
                    raise RequestError(400, "表达矩阵质控使用一份 TSV 文件。")
                job_args["workflow_id"] = EXPRESSION_ID
                if "matrix" in payload:
                    job_args["matrix"] = decode_upload(payload["matrix"], MAX_MATRIX_BYTES)
            elif workflow == DE_ID:
                job_args["workflow_id"] = DE_ID
                if set(payload) != {"request"}:
                    required = {"request", "groups", "comparison", "reference"}
                    if (set(payload) not in (required | {"matrix"}, required | {"source_job_id"})
                            or not all(isinstance(payload[key], str) and len(payload[key]) <= 32
                                       for key in ("comparison", "reference"))):
                        raise RequestError(400, "请上传或引用计数矩阵，并提供分组表、比较组和参考组。")
                    if "matrix" in payload:
                        job_args["matrix"] = decode_upload(payload["matrix"], MAX_MATRIX_BYTES)
                    elif isinstance(payload["source_job_id"], str):
                        job_args["rna_matrix_parent"] = payload["source_job_id"]
                    else:
                        raise RequestError(400, "计数矩阵任务编号无效。")
                    job_args.update(groups=decode_upload(payload["groups"], MAX_GROUP_BYTES),
                                    comparison=payload["comparison"], reference=payload["reference"])
            elif workflow == PLOT_ID:
                if set(payload) not in ({"request"}, {"request", "plot"}, {"request", "table", "plot"}):
                    raise RequestError(400, "使用自带表格时须提供 CSV 或 TSV 和绘图设置。")
                job_args["workflow_id"] = PLOT_ID
                if "plot" in payload:
                    if not isinstance(payload["plot"], dict):
                        raise RequestError(400, "绘图设置须为 JSON 对象。")
                    job_args["plot_options"] = payload["plot"]
                if "table" in payload:
                    job_args["table"] = decode_upload(payload["table"], MAX_TABLE_BYTES)
            elif workflow == GEO_ID:
                if set(payload) not in ({"request"}, {"request", "geo"}) or ("geo" in payload and not isinstance(payload["geo"], dict)):
                    raise RequestError(400, "请填写 GSE 编号和可选的 GPL 编号。")
                job_args.update(workflow_id=GEO_ID, geo_options=payload.get("geo"))
            elif workflow in (SINGLECELL_ID, SPATIAL_ID):
                job_args["workflow_id"] = workflow
                option = "singlecell" if workflow == SINGLECELL_ID else "spatial"
                if set(payload) != {"request"}:
                    if set(payload) != {"request", "h5ad", option} or not isinstance(payload[option], dict):
                        raise RequestError(400, "请上传 H5AD 和质控设置。")
                    limit = MAX_H5AD_BYTES if workflow == SINGLECELL_ID else MAX_SPATIAL_UPLOAD_BYTES
                    job_args["h5ad"] = decode_upload(payload["h5ad"], limit)
                    job_args[f"{option}_options"] = payload[option]
            elif workflow == metabolomics.WORKFLOW_ID:
                job_args["workflow_id"] = workflow
                if set(payload) != {"request"}:
                    if set(payload) != {"request", "table", "injections"}:
                        raise RequestError(400, "请同时上传峰面积表和进样表。")
                    job_args.update(table=decode_upload(payload["table"], metabolomics.MAX_TABLE_BYTES),
                                    groups=decode_upload(payload["injections"], metabolomics.MAX_METADATA_BYTES))
            elif workflow == metabolomics_differential.WORKFLOW_ID:
                job_args["workflow_id"] = workflow
                if set(payload) != {"request"}:
                    if set(payload) != {"request", "table", "groups", "comparison", "reference"}:
                        raise RequestError(400, "请上传峰面积表和样本分组 TSV，并填写比较组和参考组。")
                    job_args.update(table=decode_upload(payload["table"], metabolomics.MAX_TABLE_BYTES),
                                    groups=decode_upload(payload["groups"], metabolomics_differential.MAX_GROUP_BYTES),
                                    comparison=payload["comparison"], reference=payload["reference"])
            elif workflow == microbiome.WORKFLOW_ID:
                job_args["workflow_id"] = workflow
                if (set(payload) - {"request", "table", "groups", "permanova"}
                        or ("table" in payload) != ("groups" in payload)
                        or ("permanova" in payload and type(payload["permanova"]) is not bool)):
                    raise RequestError(400, "请使用教学示例或同时上传物种丰度表与样本分组表。")
                job_args["microbiome_permanova"] = payload.get("permanova")
                if "table" in payload:
                    job_args.update(table=decode_upload(payload["table"], microbiome.MAX_TABLE_BYTES),
                                    groups=decode_upload(payload["groups"], microbiome.MAX_GROUP_BYTES))
            elif workflow == rna_count_matrix.WORKFLOW_ID:
                if (set(payload) - {"request", "source_job_ids"}
                        or ("source_job_ids" in payload and not isinstance(payload["source_job_ids"], list))):
                    raise RequestError(400, "请选择 RNA 计数任务，或使用教学示例。")
                job_args.update(workflow_id=workflow, rna_count_job_ids=payload.get("source_job_ids"))
            elif workflow == rna_counts.WORKFLOW_ID:
                if (set(payload) - {"request", "source_job_id", "rna_options", "reference_fasta", "annotation_gtf"}
                        or ("source_job_id" in payload and not isinstance(payload["source_job_id"], str))):
                    raise RequestError(400, "RNA-seq 计数任务参数无效。")
                job_args.update(workflow_id=workflow, rna_parent=payload.get("source_job_id"),
                                rna_options=payload.get("rna_options"))
                for key, limit, arg in (("reference_fasta", read_alignment.MAX_REFERENCE_BYTES, "rna_reference"),
                                        ("annotation_gtf", rna_counts.MAX_GTF_BYTES, "rna_annotation")):
                    if key in payload:
                        job_args[arg] = decode_upload(payload[key], limit)
            elif workflow == small_variants.WORKFLOW_ID:
                if (set(payload) - {"request", "source_job_id"} or
                        ("source_job_id" in payload and not isinstance(payload["source_job_id"], str))):
                    raise RequestError(400, "请填写比对任务编号，或选择教学示例。")
                job_args.update(workflow_id=workflow, variant_parent=payload.get("source_job_id"))
            elif workflow == bam_coverage.WORKFLOW_ID:
                if (set(payload) - {"request", "source_job_id"} or
                        ("source_job_id" in payload and not isinstance(payload["source_job_id"], str))):
                    raise RequestError(400, "请填写比对任务编号，或选择教学示例。")
                job_args.update(workflow_id=workflow, bam_coverage_parent=payload.get("source_job_id"))
            elif workflow == read_alignment.WORKFLOW_ID:
                if set(payload) - {"request", "source_job_id", "fastq", "fastq_r2", "reference_fasta", "reference_alias"}:
                    raise RequestError(400, "比对任务参数无效。")
                job_args.update(workflow_id=workflow, alignment_parent=payload.get("source_job_id"),
                                alignment_reference_alias=payload.get("reference_alias"))
                for key, limit, arg in (("fastq", fastq_qc.MAX_UPLOAD_BYTES, "fastq"),
                                        ("fastq_r2", fastq_qc.MAX_UPLOAD_BYTES, "fastq_r2"),
                                        ("reference_fasta", read_alignment.MAX_REFERENCE_BYTES, "alignment_reference")):
                    if key in payload:
                        job_args[arg] = decode_upload(payload[key], limit)
            elif workflow == fastq_clean.WORKFLOW_ID:
                if set(payload) - {"request", "fastq", "fastq_r2", "cleaning"}:
                    raise RequestError(400, "FASTQ 清洗任务参数无效。")
                job_args["workflow_id"] = workflow
                for key in ("fastq", "fastq_r2"):
                    if key in payload:
                        job_args[key] = decode_upload(payload[key], fastq_qc.MAX_UPLOAD_BYTES)
                if "cleaning" in payload:
                    job_args["fastq_clean_options"] = payload["cleaning"]
            elif workflow == fastq_qc.WORKFLOW_ID:
                if set(payload) not in ({"request"}, {"request", "fastq"}):
                    raise RequestError(400, "请上传一份 FASTQ 或 FASTQ.gz 文件。")
                job_args["workflow_id"] = workflow
                if "fastq" in payload:
                    job_args["fastq"] = decode_upload(payload["fastq"], fastq_qc.MAX_UPLOAD_BYTES)
            elif workflow == coexpression.WORKFLOW_ID:
                if set(payload) not in ({"request"}, {"request", "table", "target_gene"}):
                    raise RequestError(400, "请同时提供表达矩阵和目标基因编号。")
                job_args["workflow_id"] = workflow
                if "table" in payload:
                    if not isinstance(payload["target_gene"], str):
                        raise RequestError(400, "请填写目标基因编号。")
                    job_args.update(table=decode_upload(payload["table"], coexpression.matrix.MAX_TABLE_BYTES),
                                    coexpression_target=payload["target_gene"])
            elif workflow == multiomics.WORKFLOW_ID:
                fields = {"request", "rna_table", "protein_table", "protein_zero_is_missing"}
                if (set(payload) - fields or ("rna_table" in payload) != ("protein_table" in payload)
                        or ("protein_zero_is_missing" in payload and type(payload["protein_zero_is_missing"]) is not bool)):
                    raise RequestError(400, "请使用教学示例或同时上传转录组和蛋白组丰度表。")
                job_args.update(workflow_id=workflow, multiomics_protein_zero_is_missing=payload.get("protein_zero_is_missing"))
                if "rna_table" in payload:
                    job_args.update(rna_table=decode_upload(payload["rna_table"], multiomics.MAX_TABLE_BYTES),
                                    protein_table=decode_upload(payload["protein_table"], multiomics.MAX_TABLE_BYTES))
            elif workflow == survival.WORKFLOW_ID:
                job_args["workflow_id"] = workflow
                if set(payload) != {"request"}:
                    if set(payload) != {"request", "table", "groups"}:
                        raise RequestError(400, "请同时上传随访表和样本分组表。")
                    job_args.update(table=decode_upload(payload["table"], survival.MAX_TABLE_BYTES),
                                    groups=decode_upload(payload["groups"], survival.MAX_TABLE_BYTES))
            elif workflow == methylation.WORKFLOW_ID:
                job_args["workflow_id"] = workflow
                if set(payload) != {"request"}:
                    required = {"request", "table"}
                    if not required <= set(payload) <= required | {"detection"}:
                        raise RequestError(400, "请上传 β 值表，可另附检测 p 值表。")
                    job_args["table"] = decode_upload(payload["table"], methylation.MAX_TABLE_BYTES)
                    if "detection" in payload:
                        job_args["detection"] = decode_upload(payload["detection"], methylation.MAX_TABLE_BYTES)
            elif workflow in (proteomics.WORKFLOW_ID, proteomics_differential.WORKFLOW_ID):
                job_args["workflow_id"] = workflow
                if set(payload) != {"request"}:
                    required = {"request", "table", "scale"}
                    if workflow == proteomics_differential.WORKFLOW_ID:
                        required |= {"groups", "comparison", "reference"}
                        if "min_abs_log2fc" in payload:
                            required.add("min_abs_log2fc")
                            if type(payload["min_abs_log2fc"]) not in (float, int):
                                raise RequestError(400, "最小绝对 log₂ 倍数变化须为数值。")
                            job_args["protein_min_abs_log2fc"] = payload["min_abs_log2fc"]
                        if "limma_treat" in payload:
                            required.add("limma_treat")
                            if type(payload["limma_treat"]) is not bool:
                                raise RequestError(400, "请选择是否增加 limma TREAT 复核。")
                            job_args["protein_limma_treat"] = payload["limma_treat"]
                        if "moderated_primary" in payload:
                            required.add("moderated_primary")
                            if type(payload["moderated_primary"]) is not bool:
                                raise RequestError(400, "请选择是否使用 limma 主分析。")
                            job_args["protein_moderated_primary"] = payload["moderated_primary"]
                        if set(payload) != required:
                            raise RequestError(400, "请上传蛋白丰度和分组 TSV，选择强度尺度并填写比较组和参考组。")
                        job_args.update(comparison=payload["comparison"], reference=payload["reference"])
                    if not required <= set(payload) <= required | {"groups"}:
                        raise RequestError(400, "请上传蛋白丰度表并选择强度尺度。")
                    job_args.update(table=decode_upload(payload["table"], proteomics.MAX_TABLE_BYTES),
                                    abundance_scale=payload["scale"])
                    if "groups" in payload:
                        job_args["groups"] = decode_upload(payload["groups"], proteomics.MAX_GROUP_BYTES)
            elif workflow == splicing.WORKFLOW_ID:
                job_args["workflow_id"] = workflow
                if set(payload) != {"request"}:
                    required = {"request", "table"}
                    if not required <= set(payload) <= required | {"groups", "min_support"}:
                        raise RequestError(400, "请上传剪接事件表。")
                    job_args["table"] = decode_upload(payload["table"], splicing.MAX_TABLE_BYTES)
                    if "groups" in payload:
                        job_args["groups"] = decode_upload(payload["groups"], splicing.MAX_GROUP_BYTES)
                    if "min_support" in payload:
                        if type(payload["min_support"]) is not int:
                            raise RequestError(400, "支持计数下限须为整数。")
                        job_args["min_splicing_support"] = payload["min_support"]
            elif workflow == atac.WORKFLOW_ID:
                job_args["workflow_id"] = workflow
                if set(payload) != {"request"}:
                    required = {"request", "table"}
                    if (not required <= set(payload) <= required | {"atac"}
                            or ("atac" in payload and not isinstance(payload["atac"], dict))):
                        raise RequestError(400, "请上传单细胞 ATAC 质控表，可选填写阈值。")
                    job_args["table"] = decode_upload(payload["table"], atac.MAX_TABLE_BYTES)
                    job_args["atac_options"] = payload.get("atac")
            elif workflow == vcf_overview.WORKFLOW_ID:
                job_args["workflow_id"] = workflow
                if (set(payload) - {"request", "vcf", "vcf_options"}
                        or ("vcf_options" in payload and not isinstance(payload["vcf_options"], dict))):
                    raise RequestError(400, "请使用教学数据或上传 VCF，可选填写筛选设置。")
                if "vcf" in payload:
                    job_args["vcf"] = decode_upload(payload["vcf"], vcf_overview.MAX_UPLOAD_BYTES)
                job_args["vcf_options"] = payload.get("vcf_options")
            elif workflow == cnv.WORKFLOW_ID:
                if set(payload) - {"request", "table", "threshold"}:
                    raise RequestError(400, "请上传拷贝数分段表，可同时设置 log₂ 阈值。")
                job_args.update(workflow_id=workflow, cnv_threshold=payload.get("threshold"))
                if "table" in payload:
                    job_args["table"] = decode_upload(payload["table"], cnv.MAX_UPLOAD_BYTES)
            elif workflow == gwas.WORKFLOW_ID:
                if set(payload) - {"request", "table", "p_threshold"}:
                    raise RequestError(400, "请上传 GWAS 汇总表，可同时设置 P 值阈值。")
                job_args.update(workflow_id=workflow, gwas_threshold=payload.get("p_threshold"))
                if "table" in payload:
                    job_args["table"] = decode_upload(payload["table"], gwas.MAX_UPLOAD_BYTES)
            elif workflow == interval_overlap.WORKFLOW_ID:
                if set(payload) not in ({"request"}, {"request", "bed_a", "bed_b"}):
                    raise RequestError(400, "请同时上传区间文件 A 和 B。")
                job_args["workflow_id"] = workflow
                if "bed_a" in payload:
                    job_args.update(bed_a=decode_upload(payload["bed_a"], interval_overlap.MAX_UPLOAD_BYTES),
                                    bed_b=decode_upload(payload["bed_b"], interval_overlap.MAX_UPLOAD_BYTES))
            elif workflow == sequencing_batch.WORKFLOW_ID:
                if set(payload) != {"request", "manifest", "batch_options"}:
                    raise RequestError(400, "请上传测序样本清单，并填写批处理参数。")
                job_args.update(workflow_id=workflow, batch_manifest=decode_upload(payload["manifest"], sequencing_batch.MAX_MANIFEST),
                                batch_options=payload["batch_options"])
            elif workflow == atac_differential.WORKFLOW_ID:
                job_args["workflow_id"] = workflow
                if set(payload) != {"request"}:
                    if (set(payload) != {"request", "source_job_id", "groups", "comparison", "reference"}
                            or not isinstance(payload["source_job_id"], str)):
                        raise RequestError(400, "请引用 ATAC-seq 共识峰任务并提供分组、比较组及参考组。")
                    job_args.update(atac_differential_parent=payload["source_job_id"],
                                    groups=decode_upload(payload["groups"], MAX_GROUP_BYTES),
                                    comparison=payload["comparison"], reference=payload["reference"])
            elif workflow == atac_consensus.WORKFLOW_ID:
                if (set(payload) - {"request", "source_job_ids", "consensus_options"}
                        or ("source_job_ids" in payload and not isinstance(payload["source_job_ids"], list))):
                    raise RequestError(400, "请选择 bulk ATAC-seq 峰检测任务，或使用教学示例。")
                job_args.update(workflow_id=workflow, atac_consensus_parents=payload.get("source_job_ids"),
                                atac_consensus_options=payload.get("consensus_options"))
            elif workflow == atac_peaks.WORKFLOW_ID:
                if (set(payload) - {"request", "source_job_id", "atac_peak_options"}
                        or ("source_job_id" in payload and not isinstance(payload["source_job_id"], str))):
                    raise RequestError(400, "bulk ATAC-seq 峰检测任务参数无效。")
                job_args.update(workflow_id=workflow, atac_peaks_parent=payload.get("source_job_id"),
                                atac_peaks_options=payload.get("atac_peak_options"))
            elif workflow == chip_peaks.WORKFLOW_ID:
                if (set(payload) - {"request", "treatment_job_id", "control_job_id", "chip_options"}
                        or any(not isinstance(payload[key], str) for key in ("treatment_job_id", "control_job_id") if key in payload)):
                    raise RequestError(400, "ChIP-seq 窄峰检测任务参数无效。")
                job_args.update(workflow_id=workflow, chip_treatment=payload.get("treatment_job_id"),
                                chip_control=payload.get("control_job_id"), chip_options=payload.get("chip_options"))
            elif workflow == peak_annotation.WORKFLOW_ID:
                if set(payload) not in ({"request"}, {"request", "peaks"}, {"request", "source_job_id"}):
                    raise RequestError(400, "请使用教学示例，或上传 GRCh38 峰文件。")
                job_args["workflow_id"] = workflow
                if "peaks" in payload:
                    job_args["peaks"] = decode_upload(payload["peaks"], peak_annotation.MAX_UPLOAD_BYTES)
                if "source_job_id" in payload:
                    if not isinstance(payload["source_job_id"], str):
                        raise RequestError(400, "峰检测任务编号无效。")
                    job_args["peak_annotation_parent"] = payload["source_job_id"]
            elif workflow == pathways.WORKFLOW_ID:
                job_args["workflow_id"] = workflow
                if (not {"request"} <= set(payload) <= {"request", "table", "pathways"}
                        or ("pathways" in payload and not isinstance(payload["pathways"], dict))):
                    raise RequestError(400, "请使用教学表，或上传差异结果或基因排序文件。")
                if "table" in payload:
                    job_args["table"] = decode_upload(payload["table"], pathways.MAX_TABLE_BYTES)
                job_args["pathway_options"] = payload.get("pathways")
            elif workflow == singlecell_cluster.WORKFLOW_ID:
                job_args["workflow_id"] = workflow
                if (not {"request"} <= set(payload) <= {"request", "h5ad", "clustering", "markers"}
                        or ("clustering" in payload and not isinstance(payload["clustering"], dict))):
                    raise RequestError(400, "请使用教学数据或上传 H5AD 和聚类设置。")
                job_args["clustering_options"] = payload.get("clustering")
                if "h5ad" in payload:
                    job_args["h5ad"] = decode_upload(payload["h5ad"], singlecell_cluster.MAX_UPLOAD_BYTES)
                if "markers" in payload:
                    job_args["marker_panel"] = decode_upload(payload["markers"], singlecell_cluster.MAX_MARKER_BYTES)
            elif workflow == pseudobulk.WORKFLOW_ID:
                job_args["workflow_id"] = workflow
                if set(payload) != {"request"}:
                    if (set(payload) != {"request", "h5ad", "groups", "pseudobulk"}
                            or not isinstance(payload["pseudobulk"], dict)):
                        raise RequestError(400, "请上传 H5AD、样本分组表及伪批量设置。")
                    job_args.update(h5ad=decode_upload(payload["h5ad"], pseudobulk.MAX_UPLOAD_BYTES),
                                    groups=decode_upload(payload["groups"], pseudobulk.MAX_GROUP_BYTES),
                                    pseudobulk_options=payload["pseudobulk"])
            elif workflow == spatial_expression.WORKFLOW_ID:
                job_args["workflow_id"] = workflow
                if (not {"request"} <= set(payload) <= {"request", "h5ad", "spatial_expression"}
                        or ("spatial_expression" in payload and not isinstance(payload["spatial_expression"], dict))):
                    raise RequestError(400, "请使用教学切片，或上传带坐标的 H5AD 并确认设置。")
                if "h5ad" in payload:
                    job_args["h5ad"] = decode_upload(payload["h5ad"], spatial_expression.MAX_UPLOAD_BYTES)
                job_args["spatial_expression_options"] = payload.get("spatial_expression")
            elif workflow == spatial_regions.WORKFLOW_ID:
                job_args["workflow_id"] = workflow
                if set(payload) != {"request"}:
                    required = {"request", "h5ad", "spatial_regions"}
                    if (not required <= set(payload) <= required | {"donors"}
                            or not isinstance(payload["spatial_regions"], dict)):
                        raise RequestError(400, "请上传带区域标注的 H5AD 并指定比较区域。")
                    job_args.update(h5ad=decode_upload(payload["h5ad"], spatial_regions.MAX_UPLOAD_BYTES),
                                    spatial_region_options=payload["spatial_regions"])
                    if "donors" in payload:
                        job_args["section_donors"] = decode_upload(payload["donors"], spatial_regions.MAX_DONOR_BYTES)
            elif workflow == ANNOTATION_ID:
                if set(payload) not in ({"request"}, {"request", "table", "format"}):
                    raise RequestError(400, "请上传基因编号 CSV 或 TSV。")
                job_args["workflow_id"] = ANNOTATION_ID
                if "table" in payload:
                    job_args.update(table=decode_upload(payload["table"], MAX_ANNOTATION_BYTES), annotation_format=payload["format"])
            else:
                raise RequestError(400, "没有这个分析工作流。")
            try:
                created = self.server.store.create(payload["request"], **job_args)
            except JobError as error:
                raise RequestError(400, str(error)) from error
            self._json(201, created)
            return
        match = JOB_ROUTE.fullmatch(self.path)
        if match is None or match[2] not in ("submit", "cancel", "retry", "study"):
            raise RequestError(404, "操作不存在。")
        payload = self._read_json()
        if match[2] == "study":
            if not self.server.compute_host:
                raise RequestError(403, "请在指定计算主机工作台提交复现报告。")
            try:
                preview = self.server.store.geo_preview(match[1])
                plan = self.server.store.create(f"{STUDY_TITLE} {preview['accession']}", workflow_id=STUDY_ID,
                                                geo_parent=match[1], study_selection=payload)
            except JobError as error:
                raise RequestError(400, str(error)) from error
            try:
                plan = self.server.store.submit(plan["id"])
            except JobError as error:
                # Preserve the confirmed selection when the worker is busy or dependencies are unavailable.
                plan = {**self.server.store.get(plan["id"]), "message": str(error)}
            self._json(201, plan)
            return
        if payload:
            raise RequestError(400, "此操作只需要任务编号。")
        job_id, action, _ = match.groups()
        if action in ("submit", "retry") and not self.server.compute_host:
            raise RequestError(403, "此工作台处于预览模式。请前往已配置的计算主机工作台确认执行。")
        try:
            if action == "submit":
                job = self.server.store.submit(job_id)
            elif action == "retry":
                job = self.server.store.retry_failed_batch(job_id)
            else:
                job = self.server.store.cancel(job_id)
        except JobError as error:
            raise RequestError(409, str(error)) from error
        self._json(200, job)

    def _serve(self, action):
        try:
            action()
        except RequestError as error:
            self._json(error.status, {"error": str(error)})
        except (BrokenPipeError, ConnectionResetError, TimeoutError):
            pass

    def do_GET(self):
        self._serve(self._get)

    def do_POST(self):
        self._serve(self._post)


def make_server(port: int = DEFAULT_PORT, store: Optional[JobStore] = None, *,
                compute_host: bool = False, access_token: str | None = None) -> LocalServer:
    return LocalServer(port, store if store is not None else JobStore(), compute_host=compute_host, access_token=access_token)


def read_access_token(path: Path) -> str:
    path = path.expanduser()
    if path.is_symlink() or not path.is_file():
        raise ValueError("访问口令须放在一个普通文件里。")
    if sys.platform != "win32" and stat.S_IMODE(path.stat().st_mode) & 0o077:
        raise ValueError("访问口令文件只能由当前账户读取，请检查文件权限。")
    with path.open("rb") as stream:
        token = stream.read(131).strip()
    if not re.fullmatch(rb"[A-Za-z0-9_-]{32,128}", token):
        raise ValueError("访问口令须为 32 至 128 位的 URL 安全随机字符。")
    return token.decode("ascii")


def main() -> int:
    parser = argparse.ArgumentParser(description="打开 BioAgent 本地分析工作台")
    parser.add_argument("--port", type=int, default=DEFAULT_PORT, help=f"本地端口，默认 {DEFAULT_PORT}；使用 0 自动分配")
    parser.add_argument("--no-browser", action="store_true", help="只显示地址，不自动打开浏览器")
    parser.add_argument("--compute-host", action="store_true", help="仅在指定计算主机上使用，启用任务执行")
    parser.add_argument("--access-token-file", type=Path, help="保存工作台访问口令的文件，计算主机模式必需")
    args = parser.parse_args()
    if not 0 <= args.port <= 65535:
        parser.error("端口须介于 0 到 65535")
    if args.compute_host and args.access_token_file is None:
        parser.error("计算主机模式请指定 --access-token-file")
    try:
        token = read_access_token(args.access_token_file) if args.access_token_file else None
        server = make_server(args.port, compute_host=args.compute_host, access_token=token)
    except (ValueError, OSError) as error:
        print(f"无法启动 BioAgent 工作台：{error}", file=sys.stderr)
        return 1
    with server:
        mode = "计算主机" if server.compute_host else "预览模式"
        print(f"BioAgent {mode} {server.origin}/  ·  按 Ctrl+C 退出", flush=True)
        if not args.no_browser:
            threading.Thread(target=webbrowser.open, args=(server.origin + "/",), daemon=True).start()
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
