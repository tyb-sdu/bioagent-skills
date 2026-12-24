"""Assemble completed single-sample RNA-seq counts into one feature matrix."""

from array import array
import csv
import io
import re
import socket

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from . import differential, expression, fastq_qc, rna_counts
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    import differential
    import expression
    import fastq_qc
    import rna_counts
    from public_source import write_record


WORKFLOW_ID = "bulk-rnaseq-count-matrix"
TITLE = "多样本 RNA-seq 计数矩阵"
DEFAULT_REQUEST = "演示合并多份 RNA-seq 原始计数"
MATRIX, SAMPLE_STATS = "rna-count-matrix.tsv", "rna-matrix-samples.tsv"
OUTPUTS = ("report.html", "plot.png", MATRIX, SAMPLE_STATS, "run.json")
MAX_SAMPLES = differential.MAX_DE_SAMPLES
MAX_OUTPUT_BYTES = 32 * 1024**2
MAX_SOURCE_BYTES = 16 * 1024**2
JOB_ID = re.compile(r"[0-9a-f]{32}")
COUNT = re.compile(r"[0-9]{1,10}")
METHOD = "按 feature_id 对齐各样本的原始整数计数，生成基因 × 样本矩阵及样本分配汇总。"
LIMITS = "支持 2 至 32 个不同样本。来源须使用相同参考、注释、读段布局及链特异性。"


class MatrixError(ValueError):
    """Incomplete or incompatible RNA-seq count inputs."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "Python / Matplotlib",
             "input_modes": ["demo", "count-jobs"], "outputs": list(OUTPUTS), "description": METHOD}]


def require_analysis_dependencies():
    fastq_qc.require_analysis_dependencies()


def validate_ids(ids):
    if (not isinstance(ids, list) or not 2 <= len(ids) <= MAX_SAMPLES
            or any(not isinstance(item, str) or not JOB_ID.fullmatch(item) for item in ids)
            or len(set(ids)) != len(ids)):
        raise MatrixError("请选择 2 至 32 个不同的 RNA-seq 基因计数任务。")


def check_sources(plans, records):
    labels, cleaning = set(), set()
    batch_reads = set()
    reference, layout, strand = None, None, None
    for plan, record in zip(plans, records, strict=True):
        if not isinstance(record, dict) or record.get("workflow") != rna_counts.WORKFLOW_ID:
            raise MatrixError("RNA 计数任务缺少有效的运行记录。")
        label, parent = plan.get("sample_id"), plan.get("source_job_id")
        if (not isinstance(label, str) or not rna_counts.SAMPLE_ID.fullmatch(label)
                or record.get("sample_id") != label or record.get("source_job_id") != parent
                or not isinstance(parent, str) or not JOB_ID.fullmatch(parent)):
            raise MatrixError("RNA 计数任务缺少有效的样本或清洗来源。")
        if label in labels:
            raise MatrixError("样本编号和源 FASTQ 清洗任务均须唯一。")
        labels.add(label)
        if plan.get("batch_job_id") is not None:
            reads = record.get("read_sha256")
            if (plan["batch_job_id"] != parent or not isinstance(reads, list) or not reads
                    or any(not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest) for digest in reads)):
                raise MatrixError("批处理计数任务缺少 FASTQ 摘要。")
            if tuple(reads) in batch_reads:
                raise MatrixError("同一组 FASTQ 读段不能作为多个样本。")
            batch_reads.add(tuple(reads))
        else:
            if parent in cleaning:
                raise MatrixError("样本编号和源 FASTQ 清洗任务均须唯一。")
            cleaning.add(parent)
        provenance = record.get("reference")
        settings = plan.get("layout"), plan.get("strand")
        if not isinstance(provenance, dict) or not provenance or settings != (record.get("layout"), record.get("strand")):
            raise MatrixError("RNA 计数任务缺少有效的参考或计数参数。")
        if reference is None:
            reference, (layout, strand) = provenance, settings
        elif reference != provenance or (layout, strand) != settings:
            raise MatrixError("各样本的参考、注释、单端或双端布局及链特异性须一致。")
    return reference


def prepare_plan(request, *, ids, plans=(), records=()):
    plan = {"id": WORKFLOW_ID, "title": TITLE, "engine": "Python / Matplotlib", "request": request,
            "outputs": list(OUTPUTS), "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU"}
    if ids is None:
        return {**plan, "input_mode": "demo", "input_summary": "内置 8 个合成样本"}
    reference = check_sources(plans, records)
    return {**plan, "input_mode": "count-jobs", "input_summary": f"{len(ids)} 个 RNA-seq 计数任务",
            "source_job_ids": ids, "samples": [item["sample_id"] for item in plans], "reference": reference}


def _read_column(path, sample):
    with path.open(encoding="utf-8", newline="") as stream:
        if path.stat().st_size > MAX_SOURCE_BYTES:
            raise MatrixError("单样本 RNA 计数文件超过 16 MiB。")
        records = csv.reader(stream, delimiter="\t", strict=True)
        if next(records, None) != ["feature_id", sample]:
            raise MatrixError("单样本计数文件的样本编号与任务记录不一致。")
        counts = {}
        for row in records:
            if (len(row) != 2 or not rna_counts.GENE_ID.fullmatch(row[0]) or not COUNT.fullmatch(row[1])
                    or row[0] in counts or len(counts) >= rna_counts.MAX_GENES):
                raise MatrixError("单样本计数文件含重复基因、过多基因或无效计数。")
            counts[row[0]] = int(row[1])
            if counts[row[0]] > expression.MAX_COUNT:
                raise MatrixError("原始计数超过单元格上限。")
    if not counts:
        raise MatrixError("单样本计数文件没有基因。")
    return counts


def _combine(paths, samples):
    features, columns = [], []
    for path, sample in zip(paths, samples, strict=True):
        counts = _read_column(path, sample)
        if not features:
            features = sorted(counts)
        if len(counts) != len(features) or any(gene not in counts for gene in features):
            raise MatrixError("样本间基因集合不同，请检查注释和原始计数文件。")
        columns.append(array("I", (counts[gene] for gene in features)))
    return features, columns


def _demo():
    raw, _ = differential.demo_inputs(human_ids=True)
    rows = csv.reader(io.StringIO(raw.decode("ascii")), delimiter="\t")
    samples = next(rows)[1:]
    features = []
    columns = [array("I") for _ in samples]
    for gene, *counts in rows:
        features.append(gene)
        for column, value in zip(columns, counts, strict=True):
            column.append(int(value))
    return samples, features, columns


def _write_matrix(path, samples, features, columns):
    with path.open("wb") as out:
        out.write(("\t".join(("feature_id", *samples)) + "\n").encode("ascii"))
        for feature, row in zip(features, zip(*columns, strict=True), strict=True):
            line = ("\t".join((feature, *map(str, row))) + "\n").encode("ascii")
            if out.tell() + len(line) > MAX_OUTPUT_BYTES:
                raise MatrixError("合并矩阵超过 32 MiB，请减少样本数量或先整理输入。")
            out.write(line)


def _render(directory, samples, totals, detected, genes):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    shown = min(len(samples), 16)
    figure = Figure(figsize=(8.2, max(3, 0.29 * shown + 1.2)), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    axis.barh(list(reversed(samples[:shown])), list(reversed(totals[:shown])), color="#227d73")
    axis.set(xlabel="Assigned reads or fragments")
    axis.spines[["top", "right"]].set_visible(False)
    save_figure(figure, directory / "plot.png")

    with (directory / SAMPLE_STATS).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("sample_id", "assigned_units", "nonzero_features"))
        writer.writerows(zip(samples, totals, detected, strict=True))
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{TITLE}</title>
<style>body{{font:16px/1.6 system-ui;margin:32px auto;max-width:780px;padding:0 16px;color:#193442}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1>
<p>矩阵包含 {len(samples)} 个样本和 {genes:,} 个基因，其中 {sum(total == 0 for total in totals)} 个样本的总计数为零。</p>
<p>计数沿用原始整数，保留零计数基因。图显示前 {shown} 个样本的总计数，样本表包含全部样本。</p>
<p>进入两组差异表达前，需提供样本分组 TSV 和比较方向。该入口沿用现有的人类 Ensembl 基因编号和矩阵大小要求。</p></html>''',
                                           encoding="utf-8")


def run_analysis(directory, mode, progress, *, plan, paths):
    progress(15, "正在按基因编号核对各样本的计数。")
    if mode == "demo":
        samples, features, columns = _demo()
    else:
        samples = plan["samples"]
        features, columns = _combine(paths, samples)
    progress(65, "正在生成计数矩阵和样本汇总。")
    _write_matrix(directory / MATRIX, samples, features, columns)
    totals = [sum(column) for column in columns]
    detected = [sum(value > 0 for value in column) for column in columns]
    _render(directory, samples, totals, detected, len(features))
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             "source_job_ids": plan.get("source_job_ids", []), "reference": plan.get("reference"),
                             "summary": {"samples": len(samples), "genes": len(features),
                                         "zero_count_samples": totals.count(0)}})
    return list(OUTPUTS)
