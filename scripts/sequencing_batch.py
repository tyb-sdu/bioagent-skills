"""Run a manifest of RNA-seq or bulk ATAC-seq samples on a controlled host."""

import csv
from contextlib import ExitStack, closing, contextmanager
import io
import os
from pathlib import Path
import re
import stat
from tempfile import TemporaryDirectory

if __package__:
    from . import atac_peaks, fastq_clean, fastq_qc, read_alignment, rna_counts, table_input
    from .public_source import write_record
else:
    import atac_peaks
    import fastq_clean
    import fastq_qc
    import read_alignment
    import rna_counts
    import table_input
    from public_source import write_record


WORKFLOW_ID = "sequencing-manifest-batch"
TITLE = "测序样本清单批处理"
METHOD = "按样本处理计算主机上的 FASTQ。RNA-seq 输出基因计数，bulk ATAC-seq 输出比对及开放染色质峰。"
LIMITS = "Linux 计算主机串行处理 1 至 32 个同布局样本。每个批次使用同一参考。"
MANIFEST, RESULTS = "manifest.input.tsv", "batch-samples.tsv"
OUTPUTS = (RESULTS, "run.json")
MAX_MANIFEST, MAX_SAMPLES = 64 * 1024, 32
MAX_COMPRESSED, MAX_EXPANDED = 2 * 1024**3, 8 * 1024**3
PIPELINES = {"rna-seq": "RNA-seq", "atac-seq": "bulk ATAC-seq"}
PART = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,127}")
SUFFIX = re.compile(r"\.(fastq|fq)(\.gz)?$", re.IGNORECASE)
STAGE_TIMEOUT = 3600


class BatchError(ValueError):
    """Invalid sample metadata or failed batch input staging."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "BioAgent", "outputs": list(OUTPUTS),
             "input_modes": ["host-manifest"], "description": METHOD}]


def _root():
    configured = os.environ.get("BIOAGENT_BATCH_INPUT_DIR")
    if os.name != "posix" or not hasattr(os, "O_NOFOLLOW"):
        raise BatchError("批量读取计算主机文件需要 Linux。")
    if not configured or not Path(configured).is_absolute() or not Path(configured).is_dir():
        raise BatchError("计算主机须配置 BIOAGENT_BATCH_INPUT_DIR。")
    return Path(configured).resolve()


def require_pipeline(plan):
    _root()
    if plan["pipeline"] == "rna-seq":
        rna_counts.require_analysis_dependencies()
    else:
        read_alignment.require_analysis_dependencies()
        atac_peaks.require_analysis_dependencies()
    if plan["adapters"]:
        fastq_clean.require_analysis_dependencies()


def _relative_fastq(path):
    return SUFFIX.search(path) and all(PART.fullmatch(part) for part in path.split("/"))


def parse_manifest(raw):
    if not isinstance(raw, bytes) or not 0 < len(raw) <= MAX_MANIFEST:
        raise BatchError("样本清单须为非空 TSV，最多 64 KiB。")
    try:
        reader = csv.reader(io.StringIO(raw.decode("utf-8-sig"), newline=""), delimiter="\t", strict=True)
        header = next(reader, None)
        if header not in (["sample_id", "r1"], ["sample_id", "r1", "r2"]):
            raise BatchError("样本清单的表头须为 sample_id、r1，可增加 r2。")
        samples, paths = {}, set()
        for row in reader:
            if (len(row) != len(header) or not rna_counts.SAMPLE_ID.fullmatch(row[0])
                    or row[0] in samples or len(samples) == MAX_SAMPLES):
                raise BatchError("样本编号须有效且唯一。每批最多 32 个样本。")
            mates = row[1:]
            for path in mates:
                if not _relative_fastq(path) or path in paths:
                    raise BatchError("FASTQ 路径须唯一且相对于计算主机输入目录，后缀为 .fastq、.fq 或对应 gzip。")
                paths.add(path)
            samples[row[0]] = mates
    except (csv.Error, UnicodeError) as error:
        raise BatchError("无法读取 UTF-8 样本清单 TSV。") from error
    if not samples:
        raise BatchError("样本清单没有样本。")
    return samples, "paired-end" if len(header) == 3 else "single-end"


def prepare_plan(request, *, manifest, options):
    samples, layout = parse_manifest(manifest)
    if not isinstance(options, dict) or options.keys() - {"pipeline", "reference_alias", "strand", "adapter_r1", "adapter_r2"}:
        raise BatchError("批处理参数无效。")
    pipeline, alias = options.get("pipeline"), options.get("reference_alias")
    strand = options.get("strand", "unstranded")
    layout_paired = layout == "paired-end"
    if pipeline not in tuple(PIPELINES):
        raise BatchError("请选择 RNA-seq 或 bulk ATAC-seq。")
    if not isinstance(alias, str) or not read_alignment.ALIAS.fullmatch(alias):
        raise BatchError("请提供计算主机上预建参考的编号。")
    if not isinstance(strand, str) or strand not in rna_counts.STRANDS:
        raise BatchError("RNA-seq 文库链特异性无效。")
    adapters = [options.get("adapter_r1"), options.get("adapter_r2")]
    if any(item is not None for item in adapters):
        if (not isinstance(adapters[0], str) or not fastq_clean.ADAPTER.fullmatch(adapters[0])
                or layout_paired != (adapters[1] is not None)
                or (layout_paired and (not isinstance(adapters[1], str) or not fastq_clean.ADAPTER.fullmatch(adapters[1])))):
            raise BatchError("剪接头时请为每一端填写 8 至 100 个大写 A/C/G/T。")
        adapters = adapters[:2 if layout_paired else 1]
    else:
        adapters = []
    _root()
    if pipeline == "atac-seq":
        if not layout_paired or strand != "unstranded":
            raise BatchError("bulk ATAC-seq 须提供成对的 R1 和 R2。")
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "BioAgent", "request": request, "input_mode": "host-manifest",
            "outputs": list(OUTPUTS), "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU",
            "pipeline": pipeline, "reference_alias": alias, "layout": layout, "strand": strand, "adapters": adapters,
            "samples": list(samples), "input_summary": f"{PIPELINES[pipeline]} · {layout} · {len(samples)} 个样本"}


@contextmanager
def open_host_fastq(root, relative):
    """Open a regular file beneath the configured directory without following symlinks."""
    if not _relative_fastq(relative):
        raise BatchError("FASTQ 路径须相对于计算主机输入目录。")
    directories = os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW
    try:
        with ExitStack() as stack:
            fd = os.open(root, directories)
            stack.callback(os.close, fd)
            *parents, name = relative.split("/")
            for part in parents:
                fd = os.open(part, directories, dir_fd=fd)
                stack.callback(os.close, fd)
            leaf = os.open(name, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=fd)
            with os.fdopen(leaf, "rb") as stream:
                before = os.fstat(stream.fileno())
                if not stat.S_ISREG(before.st_mode) or not 0 < before.st_size <= MAX_COMPRESSED:
                    raise BatchError("FASTQ 须为非空普通文件，每份最多 2 GiB。")
                yield stream
                after = os.fstat(stream.fileno())
                if (before.st_size, before.st_mtime_ns, before.st_ctime_ns) != (
                        after.st_size, after.st_mtime_ns, after.st_ctime_ns):
                    raise BatchError("FASTQ 文件在读取期间发生变化。")
    except OSError as error:
        raise BatchError("无法打开或读取计算主机的 FASTQ。请检查文件名、权限及目录。") from error


def _stage(work, mates, plan, progress):
    root = _root()
    paths = [work / f"mate-{i}.fastq" for i in range(len(mates))]
    progress(5, "正在读取计算主机 FASTQ 并核对配对。")
    with ExitStack() as stack:
        records = []
        for name in mates:
            source = stack.enter_context(open_host_fastq(root, name))
            lines = stack.enter_context(closing(table_input.decoded_stream_lines(source, "FASTQ", MAX_EXPANDED, error=BatchError)))
            records.append(stack.enter_context(closing(fastq_qc.records_from_lines(lines))))
        total, hashes = read_alignment.stage_records(records, paths, checkpoint=lambda: progress(5, "正在校验 FASTQ。"))
    if not plan["adapters"]:
        return paths, total, hashes
    progress(23, "正在去接头及过滤低质量读段。")
    cleaned = [work / f"trimmed-{i}.fastq" for i in range(len(mates))]
    options = {"adapters": plan["adapters"], "quality_cutoff": fastq_clean.DEFAULT_QUALITY,
               "min_length": fastq_clean.DEFAULT_LENGTH}
    stats = fastq_clean.trim_adapters(work, paths, cleaned, options, timeout=STAGE_TIMEOUT)
    total = stats["output"] * len(mates)
    if total == 0:
        raise BatchError("清洗后没有保留读段。")
    return cleaned, total, hashes


@contextmanager
def run_sample(directory, batch_id, name, mates, plan, progress, allocate):
    with TemporaryDirectory(prefix="batch-sample-", dir=directory) as scratch:
        work = Path(scratch)
        staged = _stage(work, mates, plan, progress)
        layout, alias = plan["layout"], plan["reference_alias"]

        width = 68 if plan["pipeline"] == "rna-seq" else 43

        def first_stage(percent, message):
            progress(28 + percent * width // 100, message)

        def last_stage(percent, message):
            progress(73 + percent * 24 // 100, message)

        if plan["pipeline"] == "rna-seq":
            child_id, output = allocate(work)
            child = rna_counts.prepare_plan(f"RNA-seq 基因计数 · {name}", parent=batch_id, layout=layout,
                                           options={"reference_alias": alias, "sample_id": name, "strand": plan["strand"]},
                                           reference=None, annotation=None)
            child["batch_job_id"] = batch_id
            artifacts = rna_counts.run_analysis(output, layout, first_stage, plan=child, source=None,
                                                 staged=staged, timeout=STAGE_TIMEOUT)
            yield [(child_id, output, child, artifacts)]
        else:
            alignment_id, alignment = allocate(work)
            peak_id, peak = allocate(work)
            align_plan = read_alignment.prepare_plan(f"bulk ATAC-seq 比对 · {name}", parent=batch_id,
                                                      layout=layout, reference_alias=alias)
            align_plan.update(batch_job_id=batch_id, input_summary=f"计算主机上的双端样本 · {name}")
            aligned = read_alignment.run_analysis(alignment, layout, first_stage, plan=align_plan, source=None,
                                                   staged=staged, timeout=STAGE_TIMEOUT)
            peak_plan = atac_peaks.prepare_plan(f"bulk ATAC-seq 开放染色质峰 · {name}", parent=alignment_id,
                                                layout=layout, options=None)
            peak_plan["batch_job_id"] = batch_id
            peaks = atac_peaks.run_analysis(peak, layout, last_stage, plan=peak_plan, source=alignment / read_alignment.BAM,
                                            timeout=STAGE_TIMEOUT)
            yield [(alignment_id, alignment, align_plan, aligned), (peak_id, peak, peak_plan, peaks)]


def retry_inputs(raw, plan, failures):
    manifest, _ = parse_manifest(raw)
    retry = io.StringIO(newline="")
    writer = csv.writer(retry, delimiter="\t", lineterminator="\n")
    writer.writerow(("sample_id", "r1", "r2") if plan["layout"] == "paired-end" else ("sample_id", "r1"))
    writer.writerows((name, *manifest[name]) for name in failures)
    options = {key: plan[key] for key in ("pipeline", "reference_alias", "strand")}
    options.update(zip(("adapter_r1", "adapter_r2"), plan["adapters"]))
    return retry.getvalue().encode("utf-8"), options


def write_summary(directory, job):
    rows = job["batch_samples"]
    with (directory / RESULTS).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("sample_id", "status", "message", "result_job_ids"))
        writer.writerows((row["sample_id"], row["status"], row["message"], ",".join(row["result_ids"])) for row in rows)
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": "host-manifest", "pipeline": job["plan"]["pipeline"],
                             "retry_of": job["plan"].get("retry_of"), "samples": rows})
    return list(OUTPUTS)
