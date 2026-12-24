"""Batch-wise QC of aligned mass-spectrometry feature intensities."""

import base64
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import version
from io import StringIO
import math
import re
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from . import expression
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    import expression
    from public_source import write_record


WORKFLOW_ID = "metabolomics-peak-qc"
TITLE = "非靶向代谢组峰面积质控"
DEFAULT_REQUEST = "演示代谢组混合 QC 重复性与进样漂移"
OUTPUTS = ("report.html", "plot.png", "sample-qc.csv", "metabolomics.zip", "run.json")
MAX_TABLE_BYTES = 4 * 1024 * 1024
MAX_METADATA_BYTES = 32 * 1024
MAX_SAMPLES, MAX_FEATURES, MAX_VALUES, MAX_BATCHES = 192, 20_000, 500_000, 8
MIN_QC = 3
DETECTION_LIMIT = .8
RSD_LIMIT = 30.
HEADER = ["sample_id", "sample_type", "batch", "injection_order"]
TYPES = {"study": "#667897", "pooled_qc": "#19777a", "blank": "#ad5631"}
CODE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,63}")
PEAK = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,127}")
NUMBER = re.compile(r"[+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
METHOD = "按批次计算混合 QC 检出率与 RSD，按真实进样顺序查看样本覆盖与 QC 信号变化。"
LIMITS = "使用线性峰面积或峰强度。结果用于标记需复核的特征，保留输入值和缺失。"
SOURCES = {"Broadhurst 等 pooled QC 方法": "https://doi.org/10.1007/s11306-018-1367-3",
           "NIST pooled QC 综述": "https://www.nist.gov/publications/current-practices-lc-ms-untargeted-metabolomics-scoping-review-use-pooled-quality"}
DEMO = (
    b"feature_id\tQC1\tS1\tQC2\tBlank1\tS2\tQC3\tQC4\n"
    b"F01\t100\t135\t100\t0\t150\t100\t100\nF02\t10\t20\t20\t0\t30\t50\t100\n"
    b"F03\t40\t45\tNA\t0\t65\t45\t44\nF04\t600\t750\t610\t5\t710\t620\t640\n"
)
DEMO_METADATA = (
    b"sample_id\tsample_type\tbatch\tinjection_order\nQC1\tpooled_qc\tB01\t1\n"
    b"S1\tstudy\tB01\t2\nQC2\tpooled_qc\tB01\t3\nBlank1\tblank\tB01\t4\n"
    b"S2\tstudy\tB01\t5\nQC3\tpooled_qc\tB01\t6\nQC4\tpooled_qc\tB01\t7\n"
)


class MetabolomicsError(ValueError):
    pass


require_analysis_dependencies = expression.require_analysis_dependencies


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "NumPy", "input_modes": ["demo", "peak-tsv"],
             "outputs": list(OUTPUTS), "description": METHOD}]


def _tsv(blob, limit):
    if not isinstance(blob, bytes) or not 0 < len(blob) <= limit:
        raise MetabolomicsError(f"TSV 文件须非空，字节数上限 {limit:,}。")
    try:
        return csv.reader(StringIO(blob.decode("utf-8-sig"), newline=""), delimiter="\t", quoting=csv.QUOTE_NONE)
    except UnicodeError as error:
        raise MetabolomicsError("请选择 UTF-8 编码的 TSV。") from error


def _metadata(data, samples):
    rows = _tsv(data, MAX_METADATA_BYTES)
    if next(rows, []) != HEADER:
        raise MetabolomicsError("进样表表头须为 sample_id、sample_type、batch、injection_order。")
    by_id, indices = {}, set()
    for row in rows:
        if len(row) != 4 or row[0] not in samples or not CODE.fullmatch(row[2]) or row[1] not in TYPES:
            raise MetabolomicsError("进样样本须来自峰面积表，类型为 study、pooled_qc 或 blank，批次须使用有效编号。")
        name, kind, batch, order = row
        if not re.fullmatch(r"[1-9][0-9]{0,6}", order):
            raise MetabolomicsError("进样序号须为正整数。")
        position = (batch, int(order))
        if name in by_id or position in indices:
            raise MetabolomicsError("样本编号须唯一，批次内进样序号须唯一。")
        by_id[name] = (name, kind, batch, position[1])
        indices.add(position)
    if set(by_id) != set(samples) or len({row[2] for row in by_id.values()}) > MAX_BATCHES:
        raise MetabolomicsError("进样表须与峰面积表样本一一对应，最多 8 个批次。")
    return [by_id[name] for name in samples]


def _header(rows):
    first = next(rows, [])
    samples = first[1:]
    if (first[:1] != ["feature_id"] or not 3 <= len(samples) <= MAX_SAMPLES
            or len(set(samples)) != len(samples) or any(not CODE.fullmatch(name) for name in samples)):
        raise MetabolomicsError(f"首列必须为 feature_id，随后是 3 至 {MAX_SAMPLES} 个唯一的进样样本编号。")
    return samples


def prepare_plan(request, *, table=None, metadata=None):
    if (table is None) != (metadata is None):
        raise MetabolomicsError("请同时提供峰面积表和进样表。")
    demo = table is None
    columns = _header(_tsv(DEMO if demo else table, MAX_TABLE_BYTES))
    samples = _metadata(DEMO_METADATA if demo else metadata, columns)
    batches = len({row[2] for row in samples})
    pooled = sum(row[1] == "pooled_qc" for row in samples)
    return {"id": WORKFLOW_ID, "title": TITLE, "request": request, "engine": "NumPy", "outputs": list(OUTPUTS),
            "input_mode": "demo" if demo else "peak-tsv",
            "input_summary": f"{'合成示例' if demo else '峰面积表'} · {len(samples)} 针 · {batches} 个批次 · {pooled} 针混合 QC",
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU"}


def _area(token, lineno):
    token = token.strip()
    if token.upper() in ("", "NA", "NAN"):
        return math.nan
    if len(token) > 48 or not NUMBER.fullmatch(token):
        raise MetabolomicsError(f"第 {lineno} 行含无效峰面积。请使用线性非负值、空白或 NA。")
    val = float(token)
    if not math.isfinite(val) or val > 1e100 or 0 < val < 1e-100:
        raise MetabolomicsError(f"第 {lineno} 行峰面积超出有效范围。")
    if val == 0 and any(x in "123456789" for x in re.split("[eE]", token)[0]):
        raise MetabolomicsError(f"第 {lineno} 行峰面积低于可表示范围。")
    return val if val > 0 else math.nan


def _read(raw):
    import numpy as np

    reader = _tsv(raw, MAX_TABLE_BYTES)
    samples = _header(reader)
    features, values, seen = [], [], set()
    limit = min(MAX_FEATURES, MAX_VALUES // len(samples))
    for number, row in enumerate(reader, 2):
        if len(values) >= limit:
            raise MetabolomicsError("峰面积表超过 20,000 个特征或 500,000 个强度值的限制。")
        if len(row) != len(samples) + 1 or not PEAK.fullmatch(row[0]) or row[0] in seen:
            raise MetabolomicsError(f"第 {number} 行列数或特征编号无效。特征编号须唯一。")
        seen.add(row[0])
        features.append(row[0])
        values.append([_area(token, number) for token in row[1:]])
    if not values:
        raise MetabolomicsError("峰面积表没有特征。")
    return samples, features, np.asarray(values)


def _write(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def _batch(values, samples, indices):
    import numpy as np

    order = sorted(indices, key=lambda i: samples[i][3])
    qc = [i for i in order if samples[i][1] == "pooled_qc"]
    pool = values[:, qc]
    observed = np.isfinite(pool)
    n_qc = len(qc)
    detected = observed.sum(axis=1)
    rsd = np.full(len(values), np.nan)
    status = np.full(len(values), "insufficient_qc", dtype=object)
    if n_qc >= MIN_QC:
        rates = detected / n_qc
        can_score = detected >= MIN_QC
        row_data = pool[can_score]
        mean = np.nanmean(row_data, axis=1)
        rsd[can_score] = 100 * np.nanstd(row_data, axis=1, ddof=1) / mean
        status[rates < DETECTION_LIMIT] = "low_qc_detection"
        reportable = can_score & (rates >= DETECTION_LIMIT)
        status[reportable] = np.where(rsd[reportable] <= RSD_LIMIT, "within_thresholds", "high_qc_rsd")
    # Every QC injection in a batch uses the same set of complete QC features.
    complete = observed.all(axis=1) if n_qc >= MIN_QC else np.zeros(len(values), dtype=bool)
    drift = {}
    if complete.any():
        logs = np.log2(pool[complete])
        center = logs - np.median(logs, axis=1, keepdims=True)
        drift = dict(zip(qc, np.median(center, axis=0).tolist()))
    return order, n_qc, detected, rsd, status, int(complete.sum()), drift


def _plot(directory, batches, profiles):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(10, 2.8 * len(batches) + 0.8), layout="constrained")
    FigureCanvasAgg(figure)
    for (coverage, signal), batch in zip(figure.subplots(len(batches), 2, squeeze=False), batches):
        label = batch["batch"]
        rows = profiles[label]
        for kind, color in TYPES.items():
            relevant = [row for row in rows if row[1] == kind]
            if relevant:
                coverage.scatter([row[3] for row in relevant], [100 * row[5] for row in relevant],
                                 label=kind.replace("_", " "), color=color, s=18)
        coverage.set(title=f"{label} · detected features", ylabel="Detected (%)", ylim=(-3, 104))
        coverage.legend(frameon=False, fontsize=8)
        valid = [(row[3], row[6]) for row in rows if row[6] is not None]
        if valid:
            signal.plot(*zip(*valid), color=TYPES["pooled_qc"], marker="o", markersize=3, linewidth=1)
            signal.axhline(0, linewidth=.8, color="#74828e")
        else:
            signal.text(.5, .5, "Insufficient complete QC features", ha="center", transform=signal.transAxes)
        signal.set(title=f"{label} · pooled QC signal", ylabel="Median log2 deviation")
        for ax in (coverage, signal):
            ax.set_xlabel("Injection order")
            ax.grid(alpha=.17)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")


def _report(directory, result):
    chart = base64.b64encode((directory / "plot.png").read_bytes()).decode()
    rows = "".join("<tr>" + "".join(f"<td>{escape(str(value))}</td>" for value in
                   (batch[key] for key in ("batch", "injections", "pooled_qc", "within_thresholds",
                                            "review_features", "insufficient_qc", "complete_qc_features"))) + "</tr>"
                   for batch in result["batches"])
    links = "".join(f'<li><a href="{url}">{label}</a></li>' for label, url in SOURCES.items())
    summary = result["summary"]
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:970px;padding:0 16px;color:#18313e}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{padding:.35rem .5rem;border-bottom:1px solid #d4dbe1;text-align:left}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><p>{summary["features"]} 个特征、{summary["samples"]} 针进样、{summary["batches"]} 个批次。
零值、空白和 NA 按缺失处理。每个批次独立计算。混合 QC 仅指由同一混合样本获得的重复进样。</p>
<table><thead><tr><th>批次</th><th>进样</th><th>混合 QC</th><th>阈值内</th><th>建议复核</th><th>QC 不足</th>
<th>漂移图所用完整特征</th></tr></thead><tbody>{rows}</tbody></table>
<p>RSD 使用线性尺度的样本标准差除以均值。每个特征至少需要 3 针有效混合 QC，
以批次内检出率 ≥ 80% 和 RSD ≤ 30% 标记阈值内特征。建议复核的特征包括低检出率与高 RSD。</p>
<img alt="按进样顺序绘制的检出率及混合 QC 信号变化" src="data:image/png;base64,{chart}">
<p>右图对同一批次的完整 QC 特征逐一减去其 log₂ 中位数，再取各次进样的中位偏移，用于观察整体信号变化。
筛选状态及批次内研究样本的缺失率可在逐特征表核查。阈值用于初步质控，研究级标准可结合平台和实验方案制定。</p>
<h2>参考资料</h2><ul>{links}</ul></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress):
    import numpy as np

    progress(8, "正在读取峰面积表和进样表。")
    if mode == "demo":
        raw, metadata = DEMO, DEMO_METADATA
    else:
        with (directory / "peaks.tsv").open("rb") as stream:
            raw = stream.read(MAX_TABLE_BYTES + 1)
        with (directory / "injections.tsv").open("rb") as stream:
            metadata = stream.read(MAX_METADATA_BYTES + 1)
    columns, features, values = _read(raw)
    samples = _metadata(metadata, columns)
    available = np.isfinite(values)
    if not available.any():
        raise MetabolomicsError("峰面积表没有正的观测值。")
    progress(35, "正在按批次计算混合 QC 检出率、RSD 和信号变化。")
    batches, profiles, feature_rows = [], {}, []
    for label in sorted({row[2] for row in samples}):
        indices = [i for i, row in enumerate(samples) if row[2] == label]
        order, n_qc, detected, rsd, status, complete, drift = _batch(values, samples, indices)
        study = [i for i in order if samples[i][1] == "study"]
        n_study = len(study)
        missing = 1 - available[:, study].mean(axis=1) if study else [None] * len(features)
        feature_rows.extend((label, feature, n_study, loss, n_qc, int(n), int(n) / n_qc if n_qc else None,
                             float(r) if math.isfinite(r) else None, str(flag))
                            for feature, loss, n, r, flag in zip(features, missing, detected, rsd, status))
        profiles[label] = [(*samples[i], int(available[:, i].sum()), float(available[:, i].mean()), drift.get(i)) for i in order]
        batches.append({"batch": label, "injections": len(order), "pooled_qc": n_qc, "complete_qc_features": complete,
                        "within_thresholds": int((status == "within_thresholds").sum()),
                        "review_features": int(np.isin(status, ("low_qc_detection", "high_qc_rsd")).sum()),
                        "insufficient_qc": int((status == "insufficient_qc").sum())})
    _write(directory / "sample-qc.csv", [*HEADER, "detected_features", "detected_fraction", "median_log2_qc_deviation"],
           (row for rows in profiles.values() for row in rows))
    _write(directory / "feature-qc.csv", ["batch", "feature_id", "study_injections", "study_missing_fraction", "qc_injections",
                                         "qc_detected", "qc_detected_fraction", "qc_rsd_percent", "status"], feature_rows)
    progress(72, "正在绘制进样顺序图并打包质控结果。")
    _plot(directory, batches, profiles)
    summary = {"features": len(features), "samples": len(samples), "batches": len(batches),
               "pooled_qc": sum(item["pooled_qc"] for item in batches)}
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(), "summary": summary,
              "batches": batches, "settings": {"qc_detection_min": DETECTION_LIMIT, "qc_rsd_max_percent": RSD_LIMIT,
              "min_qc_observations": MIN_QC, "intensity_scale": "linear", "zero_is_missing": True},
              "source_sha256": {"peaks": sha256(raw).hexdigest(), "injections": sha256(metadata).hexdigest()},
              "versions": {name: version(name) for name in ("numpy", "matplotlib")}, "citations": SOURCES}
    write_record(directory, record)
    _report(directory, record)
    with ZipFile(directory / "metabolomics.zip", "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "plot.png", "figure.svg", "run.json", "sample-qc.csv", "feature-qc.csv"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
