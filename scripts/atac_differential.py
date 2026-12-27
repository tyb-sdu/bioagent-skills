"""Test differential accessibility in a bulk ATAC-seq consensus peak matrix."""

import csv
import hashlib
import io
import re
import socket

if __package__:
    from . import atac_consensus, chip_peaks, differential, expression
    from .public_source import write_record
else:
    import atac_consensus
    import chip_peaks
    import differential
    import expression
    from public_source import write_record


WORKFLOW_ID = "bulk-atac-differential"
TITLE = "两组 ATAC-seq 差异可及性"
DEFAULT_REQUEST = "演示两组 ATAC-seq 差异可及性"
TABLE = "atac-differential-peaks.tsv"
GROUPS = "atac-differential-groups.tsv"
OUTPUTS = ("report.html", "plot.png", TABLE, "run.json")
MAX_MATRIX_BYTES, MAX_BED_BYTES = 40 * 1024**2, 16 * 1024**2
MAX_TEST_PEAKS = 50_000
PEAK_ID = re.compile(r"Peak_[0-9]{6}")
COUNT = re.compile(r"[0-9]{1,10}")
METHOD = "用 PyDESeq2 的负二项模型比较两组峰片段计数，进行 Wald 检验和 BH 校正。"
LIMITS = "使用生物学重复。每组至少 3 个样本，配对设计至少 3 个完整配对。"


class AccessibilityError(ValueError):
    """Invalid groups, peak coordinates or counts."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "PyDESeq2",
             "input_modes": ["demo", "consensus"], "outputs": list(OUTPUTS), "description": METHOD}]


def require_analysis_dependencies():
    differential.require_analysis_dependencies()


def _design(samples, groups, comparison, reference):
    if not 6 <= len(samples) <= atac_consensus.MAX_SAMPLES:
        raise AccessibilityError("差异可及性需要 6 至 16 个样本。")
    return differential.sample_design(samples, *differential.read_sample_groups(groups, comparison, reference),
                                      comparison, reference)


def prepare_plan(request, *, parent, samples, groups, comparison, reference):
    if parent is None:
        if any(value is not None for value in (groups, comparison, reference)):
            raise AccessibilityError("提交分组表时也须引用已完成的 ATAC-seq 共识峰矩阵任务。")
        samples = [f"S{i}" for i in range(1, 9)]
        _, groups = differential.demo_inputs()
        comparison, reference = "treatment", "control"
    _, contrast, design = _design(samples, groups, comparison, reference)
    plan = {"id": WORKFLOW_ID, "title": TITLE, "engine": "PyDESeq2", "request": request,
            "input_mode": "demo" if parent is None else "consensus", "outputs": list(OUTPUTS),
            "input_summary": f"{len(samples)} 个样本 · {comparison} 相对 {reference}",
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU",
            "samples": samples, "contrast": contrast, "design": design.summary}
    if parent is not None:
        plan["source_job_id"] = parent
    return plan


def _coordinates(path):
    coords = {}
    if path.stat().st_size > MAX_BED_BYTES:
        raise AccessibilityError("共识峰 BED 超过大小限制。")
    with path.open(encoding="ascii", newline="") as stream:
        for row in csv.reader(stream, delimiter="\t", strict=True):
            if len(row) != 4:
                raise AccessibilityError("共识峰 BED 应包含坐标和峰编号。")
            chrom, left, right, peak = row
            start, end = int(left), int(right)
            if (not PEAK_ID.fullmatch(peak) or peak in coords or len(coords) >= atac_consensus.MAX_PEAKS
                    or not 0 <= start < end <= chip_peaks.AUTOSOMES.get(chrom, 0)):
                raise AccessibilityError("共识峰 BED 含重复峰编号或无效的 GRCh38 坐标。")
            coords[peak] = chrom, start, end
    return coords


def _matrix_rows(reader, samples, coords):
    if next(reader, None) != ["peak_id", *samples]:
        raise AccessibilityError("计数表样本编号或顺序与共识峰任务不一致。")
    features, counts, seen = [], [], set()
    for row in reader:
        if len(row) != len(samples) + 1 or row[0] not in coords or row[0] in seen:
            raise AccessibilityError("计数表存在重复峰、未定义峰或列数不符。")
        if any(not COUNT.fullmatch(value) for value in row[1:]):
            raise AccessibilityError("峰计数必须为非负整数。")
        values = list(map(int, row[1:]))
        if max(values) > expression.MAX_COUNT:
            raise AccessibilityError("峰计数超出单元格上限。")
        seen.add(row[0])
        features.append(row[0])
        counts.append(values)
    if len(features) != len(coords):
        raise AccessibilityError("计数矩阵与 BED 的峰编号不完全一致。")
    return features, counts


def _demo():
    raw, groups = differential.demo_inputs()
    rows = csv.reader(io.StringIO(raw.decode("ascii")), delimiter="\t")
    samples = next(rows)[1:]
    features, counts, coords = [], [], {}
    for i, (_, *values) in enumerate(rows, 1):
        name = f"Peak_{i:06d}"
        features.append(name)
        counts.append(list(map(int, values)))
        coords[name] = "chr1", 1_000 * i, 1_000 * i + 250
    return features, counts, coords, samples, groups


def run_analysis(directory, mode, progress, *, plan, source):
    progress(12, "正在核对共识峰、片段计数及样本分组。")
    if mode == "demo":
        features, counts, coords, samples, groups = _demo()
    else:
        matrix, bed = source
        try:
            coords = _coordinates(bed)
            if matrix.stat().st_size > MAX_MATRIX_BYTES:
                raise AccessibilityError("共识峰计数矩阵超过大小限制。")
            samples = plan["samples"]
            with matrix.open(encoding="ascii", newline="") as stream:
                features, counts = _matrix_rows(csv.reader(stream, delimiter="\t", strict=True), samples, coords)
            with (directory / GROUPS).open("rb") as stream:
                groups = stream.read(differential.MAX_GROUP_BYTES + 1)
        except AccessibilityError:
            raise
        except (OSError, csv.Error, UnicodeError, ValueError) as error:
            raise AccessibilityError("无法读取共识峰 BED、计数矩阵或分组表。") from error
    labels, contrast, design = _design(samples, groups, plan["contrast"]["comparison"], plan["contrast"]["reference"])
    rows, result = differential.fit_model(differential.Inputs(samples, features, counts, labels, contrast, design),
                                          progress, feature_label="峰", max_test_features=MAX_TEST_PEAKS,
                                          independent_filter=False, shrink=False)
    progress(88, "正在生成差异峰表、火山图和报告。")
    with (directory / TABLE).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("peak_id", "chromosome", "start_0based", "end_exclusive", *differential.RESULT_COLUMNS, "status"))
        for row in rows:
            peak = row["feature_id"]
            values = (row[column] for column in (*differential.RESULT_COLUMNS, "status"))
            writer.writerow((peak, *coords[peak], *("NA" if item is None else item for item in values)))
    differential.plot_volcano(directory / "plot.png", rows, title="ATAC-seq differential accessibility")
    differential.render_report(directory, contrast, result["summary"], result["model"], title=TITLE,
                               context="<p>共识峰计数采用原始片段数，坐标为 0 基半开区间。</p>",
                               feature_label="峰", directions=("可及性升高", "可及性降低"), plot_alt="差异可及性火山图")
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             "source_job_id": plan.get("source_job_id"), "groups_sha256": hashlib.sha256(groups).hexdigest(),
                             "genome": "synthetic" if mode == "demo" else "GRCh38", **result})
    return list(OUTPUTS)
