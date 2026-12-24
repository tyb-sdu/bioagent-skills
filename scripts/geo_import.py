"""Import public human expression values and sample identifiers from GEO."""

import csv
import gzip
from hashlib import sha256
from html import escape
from io import BytesIO
import math
import re
import socket
import zlib

if __package__:
    from .figure_export import REPORT_STYLE
    from .import_figures import missing_chart
    from .public_source import SourceError, download, write_record
else:
    from figure_export import REPORT_STYLE
    from import_figures import missing_chart
    from public_source import SourceError, download, write_record


WORKFLOW_ID = "geo-expression-import"
TITLE = "GEO 人类表达矩阵导入"
DEFAULT_REQUEST = "导入教学 GEO 表达矩阵"
OUTPUTS = ("expression.tsv", "samples.tsv", "groups.tsv", "report.html", "run.json")
MAX_DOWNLOAD = 28 * 1024 * 1024
MAX_EXPANDED = 144 * 1024 * 1024
MAX_FEATURES = 60_000
MAX_SAMPLES = 512
MAX_CELLS = 18_000_000
GSE = re.compile(r"GSE[1-9][0-9]{0,8}")
GPL = re.compile(r"GPL[1-9][0-9]{0,8}")
GSM = re.compile(r"GSM[1-9][0-9]{0,9}")
FEATURE = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.:/|-]{0,95}")
METHOD = "保留 GEO Series Matrix 的数值和特征编号，核对样本物种、编号与平台，并生成空白分组表。"
LIMITS = "Series Matrix 的单位由提交者定义。请核对预处理说明，暂勿用于要求原始整数计数的差异分析。"
DEMO = b'''!Series_geo_accession\t"GSE999999999"
!Sample_title\t"Teaching A"\t"Teaching B"\t"Teaching C"
!Sample_geo_accession\t"GSM999999991"\t"GSM999999992"\t"GSM999999993"
!Sample_organism_ch1\t"Homo sapiens"\t"Homo sapiens"\t"Homo sapiens"
!Sample_platform_id\t"GPL999999999"\t"GPL999999999"\t"GPL999999999"
!series_matrix_table_begin
"ID_REF"\t"GSM999999991"\t"GSM999999992"\t"GSM999999993"
"probe_01"\t4.25\t5.5\t6.5
"probe_02"\t-1.25\tNA\t0.3
"probe_03"\t0.25\t2.75\t8.5
!series_matrix_table_end
'''


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "NCBI GEO", "description": METHOD,
             "example_request": DEFAULT_REQUEST, "input_modes": ["demo", "public-geo"], "outputs": list(OUTPUTS)}]


def require_analysis_dependencies():
    """This workflow uses the standard library."""


def series_folder(accession):
    return accession[:-3] + "nnn" if len(accession) > 6 else "GSEnnn"


def source_url(accession, platform):
    prefix = series_folder(accession)
    suffix = f"-{platform}" if platform else ""
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{accession}/matrix/{accession}{suffix}_series_matrix.txt.gz"


def prepare_plan(request, *, options=None):
    source = None
    if options is not None:
        if not isinstance(options, dict) or not {"accession"} <= options.keys() <= {"accession", "platform", "study_preview"}:
            raise SourceError("请填写 GEO Series 编号及可选的平台编号。")
        accession = options["accession"]
        platform = options.get("platform", "")
        if not isinstance(accession, str) or not isinstance(platform, str):
            raise SourceError("请填写 GSE 与可选的 GPL 编号。")
        accession, platform = accession.strip().upper(), platform.strip().upper()
        if not GSE.fullmatch(accession) or (platform and not GPL.fullmatch(platform)):
            raise SourceError("请填写有效的 GSE 编号；多平台数据可再填 GPL 编号。")
        source = {"accession": accession, "platform": platform, "url": source_url(accession, platform)}
        if "study_preview" in options:
            if type(options["study_preview"]) is not bool:
                raise SourceError("复现预览设置须为布尔值。")
            source["study_preview"] = options["study_preview"]
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "NCBI GEO", "request": request,
            "input_mode": "public-geo" if source else "demo", "geo": source,
            "input_summary": f"{accession} {platform}".strip() if source else "内置合成 GEO 表格",
            "compute": "计算主机 CPU", "method": METHOD, "limitations": LIMITS, "outputs": list(OUTPUTS)}


def _records(stream):
    size = 0
    while True:
        line = stream.readline(256 * 1024 + 1)
        if not line:
            return
        size += len(line)
        if size > MAX_EXPANDED or len(line) > 256 * 1024:
            raise SourceError("GEO 解压后的表格超过读取限制。")
        yield next(csv.reader([line.decode("utf-8-sig").rstrip("\r\n")], delimiter="\t", strict=True))


def _sheet_text(value):
    value = " ".join(value.split())[:300]
    return "'" + value if value.startswith(("=", "+", "-", "@")) else value


def import_matrix(stream, directory, accession, platform, progress, *, allow_metadata_only=False, missing_by_sample=None):
    records = _records(stream)
    fields = {"!Series_geo_accession", "!Sample_geo_accession", "!Sample_organism_ch1", "!Sample_title", "!Sample_platform_id"}
    if allow_metadata_only:
        fields.add("!Sample_source_name_ch1")
    metadata = {}
    series_types = []
    characteristics = []
    pubmed = set()
    for row in records:
        if row == ["!series_matrix_table_begin"]:
            break
        if row and row[0] == "!Sample_organism_ch2" and any(name not in ("", "Homo sapiens") for name in row[1:]):
            raise SourceError("当前仅导入所有表达通道均为 Homo sapiens 的矩阵。")
        if row and row[0] in fields:
            if row[0] in metadata:
                raise SourceError("GEO 样本元数据含重复字段。")
            metadata[row[0]] = row[1:]
        if row and row[0] == "!Series_type":
            series_types.extend(row[1:])
        if allow_metadata_only and row:
            if row[0] == "!Sample_characteristics_ch1" and len(characteristics) < 8:
                characteristics.append(row[1:])
            if row[0] == "!Series_pubmed_id" and len(pubmed) < 8:
                pubmed.update(value for value in row[1:9] if re.fullmatch(r"[1-9][0-9]{0,9}", value))
    else:
        raise SourceError("该 GEO 文件没有可导入的 Series Matrix 数据表。")

    header = next(records, [])
    if allow_metadata_only and header == ["!series_matrix_table_end"]:
        header = ["ID_REF", *metadata.get("!Sample_geo_accession", [])]
        records = iter([["!series_matrix_table_end"]])
    sample_ids = header[1:]
    count = len(sample_ids)
    if (header[:1] != ["ID_REF"] or not 2 <= count <= MAX_SAMPLES or len(set(sample_ids)) != count
            or not all(GSM.fullmatch(sample) for sample in sample_ids)
            or metadata.get("!Series_geo_accession") != [accession]
            or metadata.get("!Sample_geo_accession") != sample_ids):
        raise SourceError("GEO 系列编号或样本表头异常。仅接收 2 至 512 个标注完整的样本。")
    if metadata.get("!Sample_organism_ch1") != ["Homo sapiens"] * count:
        raise SourceError("当前仅支持样本元数据明确为 Homo sapiens 的表达矩阵。")
    platforms = metadata.get("!Sample_platform_id", [])
    if len(platforms) != count or len(set(platforms)) != 1 or not GPL.fullmatch(platforms[0]) or (platform and platforms[0] != platform):
        raise SourceError("矩阵须来自单一 GEO 平台。多平台系列请指定对应 GPL 编号。")
    titles = metadata.get("!Sample_title", [""] * count)
    if len(titles) != count:
        raise SourceError("GEO 样本标题与样本编号数量不一致。")

    features = set()
    missing = 0
    if missing_by_sample is not None:
        missing_by_sample.extend([0] * count)
    with (directory / "expression.tsv").open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(["feature_id", *sample_ids])
        for row in records:
            if row == ["!series_matrix_table_end"]:
                break
            if len(row) != count + 1 or not FEATURE.fullmatch(row[0]) or row[0] in features:
                raise SourceError("表达矩阵含重复或无效的特征编号，或有行的列数不一致。")
            features.add(row[0])
            if len(features) > min(MAX_FEATURES, MAX_CELLS // count):
                raise SourceError("表达矩阵的特征数或数据点数超过工作流上限。")
            values = [value.strip() for value in row[1:]]
            for column, value in enumerate(values):
                if value.upper() in ("", "NA", "NULL", "NAN"):
                    missing += 1
                    if missing_by_sample is not None:
                        missing_by_sample[column] += 1
                else:
                    try:
                        if not math.isfinite(float(value)):
                            raise ValueError
                    except ValueError as error:
                        raise SourceError("矩阵包含不受支持的数值，请核对 GEO 来源文件。") from error
            writer.writerow([row[0], *("NA" if value.upper() in ("", "NA", "NULL", "NAN") else value for value in values)])
            if len(features) % 5_000 == 0:
                progress(65, f"已导入 {len(features)} 个特征。")
        else:
            raise SourceError("GEO 文件提前结束，缺少矩阵结束标记。")
    if not features and not allow_metadata_only:
        raise SourceError("该 Series Matrix 只有样本注释，未包含表达值。")
    with (directory / "samples.tsv").open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        labels = ["sample_id", "title", "organism", "platform_id"]
        extras = ["source_name", "characteristics"] if allow_metadata_only else []
        writer.writerow([*labels, *extras])
        sample_source = metadata.get("!Sample_source_name_ch1", [])
        for index, (sample, title) in enumerate(zip(sample_ids, titles)):
            record = [sample, _sheet_text(title), "Homo sapiens", platforms[0]]
            if extras:
                notes = " · ".join(row[index] for row in characteristics if len(row) == count and row[index])
                record.extend((_sheet_text(sample_source[index] if len(sample_source) == count else ""), _sheet_text(notes)))
            writer.writerow(record)
    (directory / "groups.tsv").write_bytes(("sample_id\tgroup\n" + "".join(f"{sample}\t\n" for sample in sample_ids)).encode())
    result = {"samples": count, "features": len(features), "missing": missing, "platform": platforms[0]}
    if allow_metadata_only:
        result["rna_seq"] = "Expression profiling by high throughput sequencing" in series_types
        result["pubmed_ids"] = sorted(pubmed)[:8]
    return result


def run_analysis(directory, mode, progress, *, source):
    accession = source["accession"] if source else "GSE999999999"
    progress(10, "正在读取 GEO 表格。")
    content = download(source["url"], MAX_DOWNLOAD) if source else DEMO
    progress(40, "正在校验样本物种和矩阵结构。")
    missing_by_sample = []
    try:
        with (gzip.GzipFile(fileobj=BytesIO(content)) if source else BytesIO(content)) as stream:
            summary = import_matrix(stream, directory, accession, source["platform"] if source else "", progress,
                                    missing_by_sample=missing_by_sample,
                                    allow_metadata_only=bool(source and source.get("study_preview")))
    except (OSError, EOFError, UnicodeError, csv.Error, zlib.error) as error:
        raise SourceError("无法读取该 GEO 压缩表格，请核对下载文件。") from error
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             "source": source, "source_sha256": sha256(content).hexdigest(), "summary": summary,
                             "organism": "Homo sapiens", "measurement_type": "submitter_series_matrix" if summary["features"] else "metadata_only"})
    label = escape(accession) if source else "合成教学数据"
    report = (f'<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>{TITLE}</title><style>body{{max-width:820px;margin:2rem auto;padding:0 1rem}}{REPORT_STYLE}</style><h1>{TITLE}</h1>'
              f"<p>来源 {label} · 平台 {summary['platform']}</p><p>样本 {summary['samples']}，特征 {summary['features']}，"
              f"缺失值 {summary['missing']}。</p>"
              f"{missing_chart(directory, summary['features'], missing_by_sample)}<p>{LIMITS}</p><p>按样本编号核对 samples.tsv，然后填写 groups.tsv。</p></html>")
    (directory / "report.html").write_text(report, encoding="utf-8")
    return list(OUTPUTS)
