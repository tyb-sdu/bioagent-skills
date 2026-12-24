"""Resolve human Ensembl gene identifiers against a fixed HGNC snapshot."""

import csv
from hashlib import sha256
from io import StringIO
import re
import socket

if __package__:
    from .figure_export import REPORT_STYLE
    from .import_figures import mapping_chart
    from .public_source import SourceError, download, write_record
else:
    from figure_export import REPORT_STYLE
    from import_figures import mapping_chart
    from public_source import SourceError, download, write_record


WORKFLOW_ID = "human-gene-annotation"
TITLE = "人类基因 ID 注释"
DEFAULT_REQUEST = "注释教学 Ensembl 基因列表"
INPUT_NAME = "identifiers.txt"
OUTPUTS = ("annotations.tsv", "report.html", "run.json")
MAX_INPUT = 4 * 1024 * 1024
MAX_REFERENCE = 24 * 1024 * 1024
MAX_IDS = 30_000
IDENTIFIER = re.compile(r"(ENSG[0-9]{11})(?:\.[1-9][0-9]{0,5})?")
SYMBOL = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}")
SNAPSHOT = "2026-12-01"
HGNC_URL = ("https://storage.googleapis.com/public-download-files/hgnc/archive/archive/monthly/tsv/"
            f"hgnc_complete_set_{SNAPSHOT}.tsv")
DEMO_IDS = b"feature_id\nENSG00000000001.2\nENSG00000000002\nENSG00000000003\n"
DEMO_REFERENCE = (b"hgnc_id\tsymbol\tstatus\tensembl_gene_id\tentrez_id\n"
                  b"HGNC:900001\tDEMOA\tApproved\tENSG00000000001\t900001\n"
                  b"HGNC:900002\tDEMOB\tApproved\tENSG00000000002\t900002\n"
                  b"HGNC:900003\tDEMOC\tApproved\tENSG00000000002\t900003\n")
METHOD = "以不带版本后缀的 Ensembl 基因编号匹配固定 HGNC 快照，保留原编号并列出全部匹配。"
LIMITS = "版本后缀仅用于保留原编号。HGNC 快照匹配不用于推断历史 Ensembl 版本、转录本或探针映射。"


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "HGNC", "description": METHOD,
             "example_request": DEFAULT_REQUEST, "input_modes": ["demo", "table"], "outputs": list(OUTPUTS)}]


def require_analysis_dependencies():
    """This workflow uses the standard library."""


def read_ids(table, file_format):
    if not isinstance(table, bytes) or not 0 < len(table) <= MAX_INPUT or file_format not in ("csv", "tsv"):
        raise SourceError("请上传不超过 4 MiB 的 CSV 或 TSV 文件。")
    try:
        reader = csv.reader(StringIO(table.decode("utf-8-sig"), newline=""),
                            delimiter="," if file_format == "csv" else "\t", strict=True)
        headers = [header.strip() for header in next(reader, [])]
        if not headers or len(set(headers)) != len(headers) or "feature_id" not in headers:
            raise SourceError("表格须含唯一的 feature_id 列，可直接使用差异表达 CSV。")
        index = headers.index("feature_id")
        genes = []
        for row in reader:
            if len(row) != len(headers):
                raise SourceError(f"第 {reader.line_num} 行列数与表头不一致。")
            feature = row[index].strip()
            match = IDENTIFIER.fullmatch(feature)
            if match is None:
                raise SourceError(f"第 {reader.line_num} 行须使用人类 ENSG 基因编号。")
            genes.append((feature, match[1]))
            if len(genes) > MAX_IDS:
                raise SourceError("每项注释任务最多支持 30,000 行。")
    except (UnicodeError, csv.Error) as error:
        raise SourceError("请检查文件分隔符和 UTF-8 编码。") from error
    if not genes:
        raise SourceError("表格须含至少一个基因编号。")
    return genes


def prepare_plan(request, *, table=None, file_format=None):
    if table is None and file_format is not None:
        raise SourceError("请选择需要注释的表格。")
    genes = read_ids(table, file_format) if table is not None else None
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "HGNC", "request": request,
            "input_mode": "table" if genes else "demo", "format": file_format if genes else "tsv",
            "input_summary": f"{len(genes)} 行 · HGNC {SNAPSHOT}" if genes else "内置合成基因和注释",
            "compute": "计算主机 CPU", "method": METHOD, "limitations": LIMITS, "outputs": list(OUTPUTS)}


def read_reference(content, targets, *, match_field="ensembl_gene_id"):
    try:
        lines = StringIO(content.decode("utf-8-sig"), newline="")
        reader = csv.DictReader(lines, delimiter="\t")
        required = {"hgnc_id", "symbol", "status", "ensembl_gene_id", "entrez_id"}
        if not required.issubset(reader.fieldnames or []):
            raise SourceError("HGNC 文件缺少所需的 ID 字段。")
        matches = {}
        for row in reader:
            gene = row[match_field] or ""
            if match_field == "symbol":
                gene = gene.upper()
            if gene not in targets or row["status"] != "Approved":
                continue
            hgnc, symbol, entrez = row["hgnc_id"], row["symbol"], row["entrez_id"]
            if not re.fullmatch(r"HGNC:[0-9]+", hgnc or "") or not SYMBOL.fullmatch(symbol or ""):
                raise SourceError("HGNC 文件中有不符合预期格式的注释。")
            if entrez and not re.fullmatch(r"[0-9]+", entrez):
                raise SourceError("HGNC 文件中有不符合预期格式的 Entrez ID。")
            matches.setdefault(gene, set()).add((hgnc, symbol, entrez or ""))
    except (UnicodeError, csv.Error) as error:
        raise SourceError("无法读取 HGNC 快照表。") from error
    return matches


def run_analysis(directory, mode, progress, *, file_format):
    demo = mode == "demo"
    inputs = DEMO_IDS if demo else (directory / INPUT_NAME).read_bytes()
    genes = read_ids(inputs, file_format)
    progress(20, "正在读取人类基因注释。")
    source = DEMO_REFERENCE if demo else download(HGNC_URL, MAX_REFERENCE)
    matches = read_reference(source, {gene for _, gene in genes})
    progress(70, "正在写入基因映射。")
    summary = {"rows": len(genes), "matched": 0, "multiple": 0, "unmatched": 0}
    with (directory / "annotations.tsv").open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(["input_row", "feature_id", "ensembl_gene_id", "status", "hgnc_id", "gene_symbol", "entrez_id"])
        for index, (original, gene) in enumerate(genes, start=1):
            hits = matches.get(gene, set())
            status = {0: "unmatched", 1: "matched"}.get(len(hits), "multiple")
            summary[status] += 1
            for hit in sorted(hits) or [("", "", "")]:
                writer.writerow([index, original, gene, status, *hit])
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             "source_url": None if demo else HGNC_URL, "snapshot": "synthetic" if demo else SNAPSHOT,
                             "source_sha256": sha256(source).hexdigest(), "input_sha256": sha256(inputs).hexdigest(),
                             "summary": summary})
    heading = "合成教学注释" if demo else f"HGNC 人类基因注释快照 {SNAPSHOT}"
    report = (f'<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>{TITLE}</title><style>body{{max-width:820px;margin:2rem auto;padding:0 1rem}}{REPORT_STYLE}</style><h1>{TITLE}</h1>'
              f"<p>{heading}</p><p>共 {summary['rows']} 行，唯一匹配 {summary['matched']} 行，"
              f"一对多 {summary['multiple']} 行，未匹配 {summary['unmatched']} 行。</p>"
              f"{mapping_chart(directory, summary)}<p>{LIMITS}</p><p>使用 feature_id 或 input_row 将结果关联回原表。一对多匹配逐条保留。</p></html>")
    (directory / "report.html").write_text(report, encoding="utf-8")
    return list(OUTPUTS)
