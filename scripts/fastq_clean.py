"""Clean single-end or paired-end FASTQ with Cutadapt and compare read quality."""

import base64
from contextlib import closing
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import re
import socket
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from . import fastq_qc
    from .public_source import write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    import fastq_qc
    from public_source import write_record


WORKFLOW_ID = "fastq-read-cleaning"
TITLE = "FASTQ 清洗"
DEFAULT_REQUEST = "演示双端 FASTQ 去接头和质量过滤"
INPUT_R1, INPUT_R2 = "cleaning-r1.upload", "cleaning-r2.upload"
COMPARE, ARCHIVE = "fastq-before-after.csv", "fastq-cleaning.zip"
OUTPUTS = ("report.html", "plot.png", COMPARE, ARCHIVE, "run.json")
ADAPTER = re.compile(r"[ACGT]{8,100}")
DEFAULT_QUALITY, DEFAULT_LENGTH, MAX_AVERAGE_ERROR_RATE = 20, 30, .01
MIN_OVERLAP, ADAPTER_ERROR_RATE = 8, .1
MATE_NAMES = ("R1", "R2")
MODES = ("single-end", "paired-end")
METRICS = (("reads", "读段数"), ("bases", "总碱基数"), ("mean_length", "平均读长"),
           ("gc_fraction", "GC"), ("n_fraction", "N"), ("mean_phred", "平均 Phred"),
           ("q20_fraction", "Q20"), ("q30_fraction", "Q30"))
CITATIONS = {
    "Cutadapt · Martin (2011)": "https://doi.org/10.14806/ej.17.1.200",
    "Cutadapt · read filtering and quality trimming": "https://cutadapt.readthedocs.io/en/stable/guide.html",
}
METHOD = "用 Cutadapt 修剪 3′ 端低质量碱基和接头，按清洗后读长和每碱基平均预期错误率过滤。"
LIMITS = ("使用 Phred+33 及文库实际的 3′ 接头。双端文件须按同一顺序配对，"
          "任意一端触发过滤时整对剔除。逐位置对比展示前 300 个位置。")
DEMO_ADAPTERS = ("GGAATTCCTAGC", "GTCTAACGATCG")
INSERTS = ("ACCTTGAC" * 5, "TCAACCGT" * 5)


class CleaningError(ValueError):
    """Invalid FASTQ cleaning options or an unsuccessful cleaning run."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "Cutadapt", "outputs": list(OUTPUTS),
             "input_modes": ["demo", *MODES], "description": METHOD}]


def require_analysis_dependencies():
    fastq_qc.require_analysis_dependencies()
    try:
        from cutadapt import _align
    except (ImportError, OSError) as error:
        raise CleaningError('计算主机须安装 FASTQ 清洗依赖。请安装 ".[fastq-clean]"。') from error


def _example(mate):
    insert, adapter = INSERTS[mate], DEMO_ADAPTERS[mate]
    good = "I" * len(insert)
    data = ((insert + adapter, good + "I" * len(adapter)), (insert + "TTT", good + "!!!"),
            (insert[:18], "I" * 18) if mate else (insert, good),
            (insert, "I" * 10 + "+" * 8 + "I" * 22) if mate else (insert, good))
    return "".join(f"@demo-{index}/{mate + 1}\n{seq}\n+\n{quality}\n"
                   for index, (seq, quality) in enumerate(data, 1)).encode("ascii")


def prepare_plan(request, *, r1=None, r2=None, options=None):
    if r1 is None and r2 is not None:
        raise CleaningError("请先提供 R1，双端任务再附 R2。")
    if options is None:
        options = {}
    if not isinstance(options, dict) or options.keys() - {"adapter_r1", "adapter_r2", "quality_cutoff", "min_length"}:
        raise CleaningError("FASTQ 清洗参数无效。")
    demo = r1 is None
    paired = demo or r2 is not None
    adapters = []
    for index, name in enumerate(("adapter_r1", "adapter_r2")):
        token = options.get(name)
        if not paired and index == 1:
            if token is not None:
                raise CleaningError("仅在提供 R2 时填写 R2 接头。")
            break
        if token is None and demo:
            token = DEMO_ADAPTERS[index]
        if not isinstance(token, str) or not ADAPTER.fullmatch(token.strip().upper()):
            raise CleaningError(f"请填写 {MATE_NAMES[index]} 的 3′ 接头，使用 8 至 100 个 A/C/G/T 字符。")
        adapters.append(token.strip().upper())

    quality = options.get("quality_cutoff", DEFAULT_QUALITY)
    min_length = options.get("min_length", DEFAULT_LENGTH)
    if type(quality) is not int or not 0 <= quality <= 40:
        raise CleaningError("末端质量阈值须为 0 至 40 的整数。")
    if type(min_length) is not int or not 1 <= min_length <= fastq_qc.MAX_READ_LENGTH:
        raise CleaningError(f"最短读长须为 1 至 {fastq_qc.MAX_READ_LENGTH:,} bp 的整数。")
    if not demo:
        fastq_qc.check_input(r1)
        if paired:
            fastq_qc.check_input(r2)

    layout = "paired-end" if paired else "single-end"
    label = "内置双端示例" if demo else "上传的 R1 与 R2" if paired else "上传的单端 FASTQ"
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "Cutadapt", "request": request,
            "input_mode": "demo" if demo else layout, "outputs": list(OUTPUTS),
            "input_summary": f"{label} · 末端 Q{quality} · 保留长度 ≥ {min_length} bp",
            "cleaning": {"layout": layout, "adapters": adapters, "quality_cutoff": quality,
                         "min_length": min_length, "max_average_error_rate": MAX_AVERAGE_ERROR_RATE},
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU"}


def _read_input(directory, name):
    with (directory / name).open("rb") as stream:
        return stream.read(fastq_qc.MAX_UPLOAD_BYTES + 1)


def _staged_reads(raw, path):
    # Normalize wrapped FASTQ to four lines for Cutadapt while measuring the original reads.
    with path.open("wb") as stream:
        for header, sequence, quality in fastq_qc.read_records(raw):
            stream.write(f"@{header}\n{sequence}\n+\n".encode("utf-8") + quality + b"\n")
            yield header, sequence, quality


def trim_adapters(directory, inputs, outputs, settings, *, timeout=180):
    report = directory / "counts.cutadapt.json"
    command = [sys.executable, "-m", "cutadapt", "--cores=1", "--quiet", f"--json={report}",
               "--quality-base=33", "-q", str(settings["quality_cutoff"]), "-m", str(settings["min_length"]),
               "--max-average-error-rate", str(MAX_AVERAGE_ERROR_RATE), "-O", str(MIN_OVERLAP),
               "-e", str(ADAPTER_ERROR_RATE), "-a", settings["adapters"][0], "-o", str(outputs[0])]
    paired = len(inputs) == 2
    if paired:
        command.extend(("-A", settings["adapters"][1], "-p", str(outputs[1]), "--pair-filter=any"))
    command.extend(map(str, inputs))
    try:
        result = subprocess.run(command, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, timeout=timeout, check=False)
    except subprocess.TimeoutExpired as error:
        raise CleaningError("Cutadapt 处理超时。可缩小输入后重新创建任务。") from error
    if result.returncode != 0:
        message = result.stderr.decode("utf-8", errors="replace").lower()
        if paired and ("improperly paired" in message or "more reads" in message or "different number of reads" in message):
            raise CleaningError("R1 和 R2 的读段标识、顺序或数量不匹配。")
        raise CleaningError("Cutadapt 未完成。请检查 FASTQ 格式、接头及计算主机依赖。")
    return json.loads(report.read_text(encoding="utf-8"))["read_counts"]


def _plot(directory, comparisons):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator, PercentFormatter

    figure = Figure(figsize=(11.7, 4.6 if len(comparisons) == 1 else 5.7), layout="constrained")
    FigureCanvasAgg(figure)
    axes = figure.subplots(len(comparisons), 2, squeeze=False, width_ratios=(.85, 1.6))
    colors = {"before": "#758b9d", "after": "#187b73"}
    for (mate, before, after), (totals, profile) in zip(comparisons, axes):
        totals.bar(("Before", "After"), (before[0]["reads"], after[0]["reads"]), width=.52,
                   color=(colors["before"], colors["after"]))
        totals.set(title=f"{mate} · Retained reads", ylabel="Reads")
        totals.yaxis.set_major_locator(MaxNLocator(integer=True))
        for stage, (_, _, cycles) in (("before", before), ("after", after)):
            if cycles:
                positions, _, _, q30 = zip(*cycles)
                profile.plot(positions, q30, color=colors[stage], label=stage.title(), linewidth=1.8)
        if not after[2]:
            profile.text(.97, .08, "No reads retained", ha="right", transform=profile.transAxes)
        profile.set(title=f"{mate} · Q30 by position", xlabel="Position in read", ylabel="Bases at Q30 or above", ylim=(0, 1.04))
        profile.yaxis.set_major_formatter(PercentFormatter(1))
        profile.legend(frameon=False, fontsize=8, loc="lower left")
        for axis in (totals, profile):
            axis.spines[["top", "right"]].set_visible(False)
            axis.set_axisbelow(True)
            axis.grid(axis="y", alpha=.2)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")


def _report(directory, comparisons, summary, settings):
    png = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    rows = []
    for mate, before, after in comparisons:
        for field, label in METRICS:
            values = []
            for entry in (before, after):
                value = entry[0][field]
                values.append("—" if value is None else f"{value:.2%}" if field.endswith("_fraction") else f"{value:,.2f}"
                              if isinstance(value, float) else f"{value:,}")
            rows.append(f'<tr><td>{mate}</td><th>{label}</th><td>{values[0]}</td><td>{values[1]}</td></tr>')
    units = "读段对" if settings["layout"] == "paired-end" else "读段"
    citations = " · ".join(f'<a href="{url}">{label}</a>' for label, url in CITATIONS.items())
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.6 system-ui;margin:30px auto;max-width:960px;padding:0 16px;color:#193442}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{padding:.3rem .85rem;text-align:left;border-bottom:1px solid #ccd4dd}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1>
<p>输入 {summary["input_units"]:,} 个{units}，保留 {summary["output_units"]:,} 个。
过短过滤 {summary["too_short"]:,} 个，平均预期错误率过高过滤 {summary["high_error"]:,} 个。</p>
<img alt="各端清洗前后读段数和逐位置 Q30 对比" src="data:image/png;base64,{png}">
<table><thead><tr><th>读段</th><th>指标</th><th>清洗前</th><th>清洗后</th></tr></thead>
<tbody>{''.join(rows)}</tbody></table>
<p>用 Q{settings["quality_cutoff"]} 作为 3′ 端修剪阈值，再去除接头。清洗后长度至少 {settings["min_length"]} bp，
每碱基平均预期错误率至多 {MAX_AVERAGE_ERROR_RATE:.0%}。{LIMITS}各端 GC 比例使用 A/C/G/T 为分母。</p>
<p>{citations}</p></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress, *, settings):
    paired = settings["layout"] == "paired-end"
    names = (INPUT_R1, INPUT_R2) if paired else (INPUT_R1,)
    progress(12, "正在校验 FASTQ 并统计清洗前质量。")
    with TemporaryDirectory(prefix="fastq-clean-", dir=directory) as temporary:
        work = Path(temporary)
        inputs = [work / f"input-{index}.fastq" for index in range(len(names))]
        outputs = [work / (f"cleaned-r{index + 1}.fastq.gz" if paired else "cleaned.fastq.gz")
                   for index in range(len(names))]
        before, digests = [], {}
        for index, (name, path) in enumerate(zip(names, inputs)):
            raw = _example(index) if mode == "demo" else _read_input(directory, name)
            digests[MATE_NAMES[index]] = sha256(raw).hexdigest()
            with closing(_staged_reads(raw, path)) as records:
                before.append(fastq_qc.summarize(records))
        del raw
        if paired and before[0][0]["reads"] != before[1][0]["reads"]:
            raise CleaningError("R1 和 R2 的读段数量不匹配。")

        progress(42, "正在运行 Cutadapt 去接头和质量过滤。")
        counts = trim_adapters(work, inputs, outputs, settings)
        progress(72, "正在比较清洗前后的读长和碱基质量。")
        after = []
        for path in outputs:
            with path.open("rb") as stream:
                raw = stream.read(2 * fastq_qc.MAX_EXPANDED_BYTES + 1)
            after.append(fastq_qc.summarize(fastq_qc.read_records(raw, cleaned=True)))
        if (any(stage[0]["reads"] != counts["input"] for stage in before)
                or any(stage[0]["reads"] != counts["output"] for stage in after)):
            raise CleaningError("清洗前后的读段数与 Cutadapt 记录不符。")
        comparisons = list(zip(MATE_NAMES, before, after))
        too_short = counts["filtered"]["too_short"] or 0
        # Cutadapt 5.2 omits the average-error category from its JSON report.
        high_error = counts["input"] - counts["output"] - too_short
        summary = {"layout": settings["layout"], "input_units": counts["input"], "output_units": counts["output"],
                   "too_short": too_short, "high_error": high_error,
                   "r1_with_adapter": counts["read1_with_adapter"], "r2_with_adapter": counts["read2_with_adapter"]}
        fields = [name for name, _ in METRICS]
        quality_rows, cycle_rows = [], []
        for mate, original, cleaned in comparisons:
            for stage, (metrics, _, cycles) in (("before", original), ("after", cleaned)):
                quality_rows.append((mate, stage, *(metrics[field] for field in fields)))
                cycle_rows.extend((mate, stage, *row) for row in cycles)
        cycle_file = "fastq-cleaning-cycles.csv"
        fastq_qc.write_csv(directory, COMPARE, ("mate", "stage", *fields), quality_rows)
        fastq_qc.write_csv(directory, cycle_file, ("mate", "stage", "position", "reads_with_base", "mean_phred", "q30_fraction"), cycle_rows)
        _plot(directory, comparisons)
        _report(directory, comparisons, summary, settings)
        write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                                 "summary": summary, "settings": settings, "source_sha256": digests,
                                 "quality": {mate: {"before": start[0], "after": finish[0]} for mate, start, finish in comparisons},
                                 "versions": {tool: version(tool) for tool in ("cutadapt", "matplotlib")},
                                 "citations": CITATIONS})
        with ZipFile(directory / ARCHIVE, "w", compression=ZIP_DEFLATED) as archive:
            for path in outputs:
                archive.write(path, path.name, compress_type=ZIP_STORED)
            for name in ("report.html", "plot.png", "figure.svg", COMPARE, cycle_file, "run.json"):
                archive.write(directory / name, name)
    return list(OUTPUTS)
