"""Descriptive alternative-splicing QC for rMATS output or event-level PSI matrices."""

import base64
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import version
from io import StringIO
from itertools import chain, combinations
import math
import re
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from .expression import require_analysis_dependencies
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    from expression import require_analysis_dependencies
    from public_source import write_record


WORKFLOW_ID = "bulk-splicing-qc"
TITLE = "bulk RNA-seq 剪接事件质控"
DEFAULT_REQUEST = "演示剪接事件的 PSI 分布、支持量与样本一致性"
OUTPUTS = ("report.html", "plot.png", "sample-qc.csv", "splicing.zip", "run.json")
INPUT_NAME, GROUP_NAME = "splicing.tsv", "splicing-groups.tsv"
MAX_TABLE_BYTES, MAX_GROUP_BYTES = 12 * 1024 * 1024, 16 * 1024
MAX_SAMPLES, MAX_EVENTS, MAX_VALUES = 24, 50_000, 600_000
DEFAULT_SUPPORT, MAX_SUPPORT, MIN_OVERLAP = 10, 100_000, 3
LABEL = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,63}")
EVENT = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:;|+\-]{0,255}")
NUMBER = re.compile(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]{1,4})?")
COUNT = re.compile(r"[0-9]{1,12}")
RMATS_FIELDS = (("IncLevel1", "IJC_SAMPLE_1", "SJC_SAMPLE_1"), ("IncLevel2", "IJC_SAMPLE_2", "SJC_SAMPLE_2"))
METHOD = "按样本和事件汇总 PSI 可用性、检测缺失与覆盖，用共同可用事件的 |ΔPSI| 中位数查看样本一致性。"
LIMITS = "输入是同一批已量化事件。结果用于描述性质控，组间差异需另用剪接统计模型。"
SOURCES = {"rMATS 方法论文": "https://doi.org/10.1073/pnas.1419161111",
           "rMATS-turbo 输出文档": "https://github.com/Xinglab/rmats-turbo#output",
           "SUPPA2 方法论文": "https://doi.org/10.1186/s13059-018-1417-1"}
DEMO = b"""ID\tIJC_SAMPLE_1\tSJC_SAMPLE_1\tIJC_SAMPLE_2\tSJC_SAMPLE_2\tIncLevel1\tIncLevel2
1\t0,1\t10,10\t3,4\t10,10\t0,.1\t.2,.3
2\t12,12\t1,6\t5,6\t12,10\t.9,.8\t.6,.7
3\t3,8\t3,8\t9,8\t7,8\t.5,.5\t.5,.5
4\t0,5\t0,8\t8,7\t12,8\tNA,.3\t.4,.4
5\t13,16\t0,0\t8,8\t0,9\t1,1\t1,.9
"""


class SplicingError(ValueError):
    """The input is malformed or outside the supported splicing formats."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "NumPy", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "rmats", "psi-tsv"], "description": METHOD}]


def _rows(raw, limit):
    if not isinstance(raw, bytes) or not 0 < len(raw) <= limit:
        raise SplicingError("TSV 须为非空文件，并且不超过上传面板标注的大小。")
    try:
        source = csv.reader(StringIO(raw.decode("utf-8-sig"), newline=""), delimiter="\t", quoting=csv.QUOTE_NONE)
        yield from source
    except (UnicodeError, csv.Error) as error:
        raise SplicingError("检测到无效的 UTF-8 TSV。") from error


def _layout(raw):
    rows = _rows(raw, MAX_TABLE_BYTES)
    header = next(rows, [])
    if header[:1] == ["event_id"]:
        samples = header[1:]
        if (not 2 <= len(samples) <= MAX_SAMPLES or len(set(samples)) != len(samples)
                or any(not LABEL.fullmatch(sample) for sample in samples)):
            raise SplicingError(f"PSI TSV 须包含 2 至 {MAX_SAMPLES} 个有效且唯一的样本编号。")
        return "psi-tsv", samples, [], len(header), rows, ()
    if header[:1] != ["ID"] or any(header.count(field) != 1 for fields in RMATS_FIELDS for field in fields):
        raise SplicingError("请选择 rMATS 的 MATS.JC/JCEC.txt，或首列为 event_id 的 PSI TSV。")
    first = next(rows, [])
    if len(first) != len(header):
        raise SplicingError("rMATS 表没有有效事件行。")
    columns = tuple(tuple(header.index(field) for field in fields) for fields in RMATS_FIELDS)
    sizes = [first[psi].count(",") + 1 for psi, _, _ in columns]
    if sum(sizes) > MAX_SAMPLES:
        raise SplicingError(f"rMATS 表最多接收 {MAX_SAMPLES} 个样本。")
    samples = [f"G{group}_R{replicate}" for group, size in enumerate(sizes, 1) for replicate in range(1, size + 1)]
    groups = [f"G{group}" for group, size in enumerate(sizes, 1) for _ in range(size)]
    return "rmats", samples, groups, len(header), chain((first,), rows), tuple(zip(sizes, columns))


def _psi_groups(raw, samples):
    if raw is None:
        return [None] * len(samples)
    rows = _rows(raw, MAX_GROUP_BYTES)
    if next(rows, []) != ["sample_id", "group"]:
        raise SplicingError("分组表头须为 sample_id 和 group。")
    by_sample = {}
    for row in rows:
        if len(row) != 2 or row[0] in by_sample or not LABEL.fullmatch(row[1]):
            raise SplicingError("分组表须为每个样本提供一个有效的分组编号。")
        by_sample[row[0]] = row[1]
    if set(by_sample) != set(samples):
        raise SplicingError("分组表的样本编号须与 PSI 表样本一一对应。")
    return [by_sample[sample] for sample in samples]


def prepare_plan(request, *, table=None, groups=None, min_support=None):
    demo = table is None
    if demo and (groups is not None or min_support is not None):
        raise SplicingError("请先上传剪接表。")
    mode, samples, native_groups, *_ = _layout(DEMO if demo else table)
    if mode == "rmats":
        if groups is not None:
            raise SplicingError("rMATS 直接使用文件里的 G1、G2 分组，分组 TSV 仅用于普通 PSI 表。")
        min_support = DEFAULT_SUPPORT if min_support is None else min_support
        if type(min_support) is not int or not 0 <= min_support <= MAX_SUPPORT:
            raise SplicingError(f"支持计数下限须为 0 至 {MAX_SUPPORT:,} 的整数。")
        group_names = native_groups
    else:
        if min_support is not None:
            raise SplicingError("普通 PSI 表没有支持计数，请留空支持量下限。")
        group_names = _psi_groups(groups, samples)
    source = "合成示例" if demo else ("rMATS" if mode == "rmats" else "PSI TSV")
    n_groups = len(set(group_names) - {None})
    details = [source, f"{len(samples)} 个样本"]
    if n_groups:
        details.append(f"{n_groups} 组")
    if min_support is not None:
        details.append(f"支持计数下限 {min_support}")
    return {"id": WORKFLOW_ID, "title": TITLE, "request": request, "engine": "NumPy", "outputs": list(OUTPUTS),
            "input_mode": "demo" if demo else mode, "min_support": min_support,
            "input_summary": " · ".join(details),
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU"}


def _psi(token, line):
    token = token.strip()
    if token.upper() in ("", "NA", "NAN"):
        return math.nan
    if len(token) <= 48 and NUMBER.fullmatch(token):
        value = float(token)
        if 0 <= value <= 1:
            return value
    raise SplicingError(f"第 {line} 行的 PSI 须为 0 至 1 的数值、空白或 NA。")


def _read(raw, groups_raw, expected_mode):
    import numpy as np

    mode, samples, groups, width, rows, vectors = _layout(raw)
    if mode != expected_mode:
        raise SplicingError("输入格式与已确认方案不符。")
    native = mode == "rmats"
    if not native:
        groups = _psi_groups(groups_raw, samples)
    events, seen, values, support = [], set(), [], []
    limit = min(MAX_EVENTS, MAX_VALUES // len(samples))
    for line, row in enumerate(rows, 2):
        if len(events) >= limit:
            raise SplicingError(f"剪接表超过 {MAX_EVENTS:,} 个事件或 {MAX_VALUES:,} 个数值单元。")
        if len(row) != width or not EVENT.fullmatch(row[0]) or row[0] in seen:
            raise SplicingError(f"第 {line} 行的列数或事件编号无效。事件编号须唯一。")
        events.append(row[0])
        seen.add(row[0])
        if not native:
            values.extend(_psi(token, line) for token in row[1:])
            continue
        for size, (psi, include, skip) in vectors:
            val, inc, exc = (row[column].split(",") for column in (psi, include, skip))
            if not len(val) == len(inc) == len(exc) == size:
                raise SplicingError(f"第 {line} 行的 rMATS PSI 和支持计数列表须与各组样本数一致。")
            if any(not COUNT.fullmatch(token) for tokens in (inc, exc) for token in tokens):
                raise SplicingError(f"第 {line} 行的 rMATS 支持计数须为非负整数。")
            values.extend(_psi(token, line) for token in val)
            support.extend(int(a) + int(b) for a, b in zip(inc, exc))
    if not events:
        raise SplicingError("剪接表没有事件。")
    shape = (len(events), len(samples))
    return samples, groups, events, np.asarray(values).reshape(shape), np.asarray(support).reshape(shape) if native else None


def _csv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def _pairs(samples, groups, psi, usable):
    import numpy as np

    n = len(samples)
    values = np.full((n, n), np.nan)
    rows = []
    for i, j in combinations(range(n), 2):
        shared = usable[:, i] & usable[:, j]
        n_shared = int(shared.sum())
        median = None
        if n_shared >= MIN_OVERLAP:
            median = float(np.median(np.abs(psi[shared, i] - psi[shared, j])))
            values[i, j] = values[j, i] = median
        relation = ("unassigned" if groups[i] is None else
                    "within_group" if groups[i] == groups[j] else "between_groups")
        rows.append((samples[i], samples[j], relation, n_shared, median))
    return values, rows


def _plot(directory, sample_rows, psi, usable, pairs, events, with_support):
    import numpy as np
    from matplotlib import colormaps
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    figure = Figure(figsize=(11, 7.5), layout="constrained")
    FigureCanvasAgg(figure)
    layout = figure.add_gridspec(2, 2)
    coverage = figure.add_subplot(layout[0, 0])
    distribution = figure.add_subplot(layout[1, 0], sharex=coverage)
    agreement = figure.add_subplot(layout[:, 1])
    labels = [row[1] for row in sample_rows]
    indices = np.arange(len(labels))
    retained = np.asarray([row[5] for row in sample_rows]) / events
    missing = np.asarray([row[4] for row in sample_rows]) / events
    coverage.bar(indices, retained, label="Usable PSI", color="#237989")
    if with_support:
        coverage.bar(indices, 1 - retained - missing, bottom=retained, label="Low support", color="#d19642")
    coverage.bar(indices, missing, bottom=1 - missing, label="Missing PSI", color="#a6b1ba")
    coverage.set(title="Event coverage", ylabel="Fraction of events", ylim=(0, 1.04))
    coverage.yaxis.set_major_formatter(PercentFormatter(1))
    coverage.legend(loc="upper center", bbox_to_anchor=(.5, -0.06), frameon=False, ncols=3, fontsize=8)
    coverage.tick_params(axis="x", labelbottom=False)
    boxes, positions = [], []
    for i in indices:
        selected = psi[usable[:, i], i]
        if selected.size:
            boxes.append(selected)
            positions.append(i)
    if boxes:
        distribution.boxplot(boxes, positions=positions, whis=(10, 90), showfliers=False, manage_ticks=False,
                             medianprops={"color": "#237989"})
    else:
        distribution.text(.5, .5, "No usable PSI", transform=distribution.transAxes, ha="center")
    distribution.set(title="Usable PSI · 10th to 90th percentile whiskers", ylabel="PSI", ylim=(-.04, 1.04),
                     xticks=indices, xticklabels=labels, xlim=(-.65, len(labels) - .35))
    for axis in (coverage, distribution):
        axis.set_axisbelow(True)
        axis.grid(axis="y", alpha=.18)
    heat = agreement.imshow(np.ma.masked_invalid(pairs), vmin=0, vmax=1,
                            cmap=colormaps["YlOrBr"].with_extremes(bad="#e7ecef"))
    agreement.set(title="Median absolute PSI difference", xticks=indices, xticklabels=labels,
                  yticks=indices, yticklabels=labels)
    for axis in (distribution, agreement):
        axis.tick_params(axis="x", labelrotation=55 if len(labels) > 8 else 0, labelsize=8)
    agreement.tick_params(axis="y", labelsize=8)
    figure.colorbar(heat, ax=agreement, label="Median |ΔPSI|", shrink=.72)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")


def _report(directory, record, sample_rows):
    chart = base64.b64encode((directory / "plot.png").read_bytes()).decode()
    rows = "".join("<tr>" + "".join(f"<td>{escape(str(value if value is not None else '—'))}</td>" for value in
                   (row[1], row[0], row[2], row[4], row[6], row[5], f"{row[7]:.3f}" if row[7] is not None else None))
                   + "</tr>" for row in sample_rows)
    links = "".join(f'<li><a href="{url}">{label}</a></li>' for label, url in SOURCES.items())
    summary, cutoff = record["summary"], record["settings"]["min_support"]
    coverage = ("普通 PSI 表只检查 PSI 可用性。" if cutoff is None else
                f"rMATS 中有 PSI 且包含与跳过支持计数之和低于 {cutoff} 的单元计为低支持。"
                "G1 和 G2 分别对应 rMATS 的第一组和第二组，R 编号为该组输入顺序。")
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:980px;padding:0 16px;color:#18313e}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{padding:.35rem .45rem;border-bottom:1px solid #d4dbe1;text-align:left}}
.scroll{{overflow-x:auto}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><p>{summary["events"]} 个事件，{summary["samples"]} 个样本，{summary["usable_psi"]} 个可用 PSI 值。
PSI 表示剪接事件的相对包含量，范围为 0 至 1。{coverage}</p>
<img alt="按样本展示事件覆盖率、PSI 分布和两两 PSI 差异" src="data:image/png;base64,{chart}">
<div class="scroll"><table><thead><tr><th>图编号</th><th>样本</th><th>组</th><th>缺失 PSI</th>
<th>低支持</th><th>可用 PSI</th><th>可用 PSI 中位数</th></tr></thead><tbody>{rows}</tbody></table></div>
<p>样本对至少共享 {MIN_OVERLAP} 个可用事件才计算 |ΔPSI| 中位数。热图灰格表示对角线或事件数不足。
请优先用同组样本评估重复一致性，组间 PSI 差异可能来自生物学条件差异。</p>
<p>结果包包含逐样本、逐事件和样本对汇总，以及运行记录。</p>
<h2>方法参考</h2><ul>{links}</ul></html>''', encoding="utf-8")


def _read_upload(path, limit):
    with path.open("rb") as stream:
        return stream.read(limit + 1)


def run_analysis(directory, mode, progress, *, min_support):
    import numpy as np

    progress(8, "正在读取剪接事件和样本 PSI。")
    raw = DEMO if mode == "demo" else _read_upload(directory / INPUT_NAME, MAX_TABLE_BYTES)
    group_path = directory / GROUP_NAME
    group_raw = _read_upload(group_path, MAX_GROUP_BYTES) if group_path.is_file() else None
    input_format = "rmats" if mode == "demo" else mode
    samples, groups, events, psi, support = _read(raw, group_raw, input_format)
    observed = np.isfinite(psi)
    low = observed & (support < min_support) if support is not None else None
    usable = observed & ~low if low is not None else observed
    kept, found = usable.sum(axis=0), observed.sum(axis=0)
    sample_rows = [(sample, f"S{i+1:02d}", groups[i], int(found[i]), len(events) - int(found[i]), int(kept[i]),
                    int(found[i] - kept[i]) if low is not None else None,
                    float(np.median(psi[usable[:, i], i])) if kept[i] else None) for i, sample in enumerate(samples)]
    _csv(directory / "sample-qc.csv", ("sample_id", "plot_id", "group", "observed_psi", "missing_psi",
         "usable_psi", "low_support_psi", "median_usable_psi"), sample_rows)
    progress(44, "正在统计事件覆盖和样本对一致性。")
    kept_events, found_events = usable.sum(axis=1), observed.sum(axis=1)
    _csv(directory / "event-qc.csv", ("event_id", "observed_samples", "missing_samples", "usable_samples", "low_support_samples"),
         ((event, int(found), len(samples) - int(found), int(kept), int(found - kept) if low is not None else None)
          for event, found, kept in zip(events, found_events, kept_events)))
    pair_values, pair_rows = _pairs(samples, groups, psi, usable)
    _csv(directory / "sample-concordance.csv", ("sample_1", "sample_2", "relationship", "shared_usable_events",
         "median_absolute_delta_psi"), pair_rows)
    progress(75, "正在绘图并生成剪接质控报告。")
    _plot(directory, sample_rows, psi, usable, pair_values, len(events), support is not None)
    summary = {"events": len(events), "samples": len(samples), "observed_psi": int(observed.sum()),
               "usable_psi": int(usable.sum()), "low_support_psi": int(low.sum()) if low is not None else None,
               "same_group_pairs_with_agreement": sum(row[2] == "within_group" and row[4] is not None for row in pair_rows)}
    hashes = {"events": sha256(raw).hexdigest()}
    if group_raw is not None:
        hashes["groups"] = sha256(group_raw).hexdigest()
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "input_format": input_format, "compute_host": socket.gethostname(),
              "summary": summary, "settings": {"min_support": min_support, "min_shared_events": MIN_OVERLAP},
              "source_sha256": hashes, "versions": {name: version(name) for name in ("numpy", "matplotlib")}, "citations": SOURCES}
    write_record(directory, record)
    _report(directory, record, sample_rows)
    with ZipFile(directory / "splicing.zip", "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "plot.png", "figure.svg", "run.json", "sample-qc.csv", "event-qc.csv", "sample-concordance.csv"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
