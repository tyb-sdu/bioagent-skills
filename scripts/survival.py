"""Compare Kaplan–Meier curves from matched right-censored follow-up tables."""

import base64
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import version
import re
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import CATEGORIES, INK, REPORT_STYLE, save_figure
    from .public_source import write_record
    from .table_input import delimited_rows
else:
    from figure_export import CATEGORIES, INK, REPORT_STYLE, save_figure
    from public_source import write_record
    from table_input import delimited_rows


WORKFLOW_ID = "survival-overview"
TITLE = "生存分析"
DEFAULT_REQUEST = "演示 Kaplan–Meier 生存曲线与组间 log-rank 检验"
INPUT_NAME, GROUPS_NAME = "follow-up.txt", "survival-groups.txt"
CURVE_CSV, TEST_CSV, ARCHIVE = "km-estimates.csv", "log-rank.csv", "survival.zip"
OUTPUTS = ("report.html", "plot.png", CURVE_CSV, TEST_CSV, ARCHIVE, "run.json")
MAX_TABLE_BYTES, MAX_MCP_BYTES = 2 * 1024 * 1024, 512 * 1024
MAX_SAMPLES, MAX_GROUPS, MAX_TIME = 20_000, 6, 10**12
SAMPLE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,63}")
SUMMARY_FIELDS = ("matched_samples", "groups", "events", "censored", "followup_only", "groups_only")
TEST_FIELDS = ("status", "chi_square", "df", "p_value")
TEST_MESSAGES = {
    "no_events": "匹配样本全部为右删失，无法进行 log-rank 检验。",
    "insufficient_overlap": "事件时点缺少可比较的组间风险集，无法进行总体 log-rank 检验。",
}
SOURCES = {
    "Kaplan and Meier (1958)": "https://doi.org/10.1080/01621459.1958.10501452",
    "KMunicate (2019)": "https://doi.org/10.1136/bmjopen-2019-030215",
    "Mantel (1966)": "https://pubmed.ncbi.nlm.nih.gov/5910392/",
    "R survival::survdiff": "https://stat.ethz.ch/R-manual/R-devel/library/survival/html/survdiff.html",
}
METHOD = ("按样本编号匹配两张表。以 Kaplan–Meier 法估计各组生存曲线，"
          "使用一次总体 log-rank 检验比较各组，报告 χ²、自由度和渐近 P 值。")
DESIGN = ("每个独立个体占一行。随访时长使用同一起点和单位，1 表示事件，0 表示右删失。"
          "组间比较为未调整的探索性分析，假定各组内删失与事件风险独立。")
DEMO_FOLLOWUP = b"""sample_id,time,event
A1,0,1
A2,3,1
A3,3,0
A4,5,1
B1,2,0
B2,3,1
B3,7,1
B4,8,0
C1,3,0
C2,4,1
C3,7,1
C4,10,0
F_ONLY,3,1
"""
DEMO_GROUPS = b"""group\tsample_id
Late\tC4
Late\tC3
Late\tC2
Late\tC1
Middle\tB4
Middle\tB3
Middle\tB2
Middle\tB1
Early\tA4
Early\tA3
Early\tA2
Early\tA1
Late\tG_ONLY
"""


class SurvivalError(ValueError):
    """Invalid survival analysis input or missing runtime dependencies."""


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "SciPy", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "follow-up-tables"], "description": METHOD}]


def require_analysis_dependencies():
    try:
        import matplotlib
        import numpy
        from scipy.stats import chi2
    except (ImportError, OSError) as error:
        raise SurvivalError('计算主机缺少生存分析依赖。请安装 ".[study]"。') from error


def _sample_rows(raw, label, columns):
    rows = delimited_rows(raw, MAX_TABLE_BYTES, error=SurvivalError)
    header = [cell.strip().lower() for cell in next(rows, [])]
    if len(header) != len(set(header)) or not set(columns).issubset(header):
        raise SurvivalError(f"{label}须包含 {'、'.join(columns)} 列，且列名不能重复。")
    indices = [header.index(name) for name in columns]
    seen = set()
    for lineno, row in enumerate(rows, 2):
        if not row:
            continue
        if len(seen) >= MAX_SAMPLES:
            raise SurvivalError(f"{label}最多支持 {MAX_SAMPLES:,} 个样本。")
        if len(row) != len(header):
            raise SurvivalError(f"{label}第 {lineno} 行的列数与表头不符。")
        sample, *values = (row[index].strip() for index in indices)
        if not SAMPLE.fullmatch(sample) or sample in seen:
            raise SurvivalError(f"{label}第 {lineno} 行的样本编号无效或重复。")
        seen.add(sample)
        yield lineno, sample, values
    if not seen:
        raise SurvivalError(f"{label}没有样本行。")


def _match(followup_raw, groups_raw):
    followup = {}
    for lineno, sample, (time, event) in _sample_rows(followup_raw, "随访表", ("sample_id", "time", "event")):
        try:
            duration = float(time)
        except ValueError:
            duration = float("nan")
        if not 0 <= duration <= MAX_TIME:
            raise SurvivalError(f"随访表第 {lineno} 行的 time 须为 0 至 {MAX_TIME:g} 之间的数值。")
        if event not in ("0", "1"):
            raise SurvivalError(f"随访表第 {lineno} 行的 event 须为 0（右删失）或 1（事件）。")
        followup[sample] = (duration, int(event))

    groups = {}
    for lineno, sample, (label,) in _sample_rows(groups_raw, "分组表", ("sample_id", "group")):
        if (not 1 <= len(label) <= 48 or not label[0].isalnum()
                or any(not (char.isalnum() or char in " ._-") for char in label)):
            raise SurvivalError(f"分组表第 {lineno} 行的组名须以字母或数字开头，最多 48 个字符。"
                                "可使用字母、汉字、数字、空格、点、下划线和短横线。")
        groups[sample] = label

    matched = [(*values, groups[sample]) for sample, values in followup.items() if sample in groups]
    labels = sorted({label for _, _, label in matched})
    if not 2 <= len(labels) <= MAX_GROUPS:
        raise SurvivalError(f"匹配到 {len(matched)} 个样本和 {len(labels)} 个组，生存分析需要 2 至 {MAX_GROUPS} 个组。")
    return matched, labels, len(followup) - len(matched), len(groups) - len(matched)


def prepare_plan(request, *, table=None, groups=None):
    if (table is None) != (groups is None):
        raise SurvivalError("请同时提供随访表和样本分组表。")
    demo = table is None
    followup, group_table = (DEMO_FOLLOWUP, DEMO_GROUPS) if demo else (table, groups)
    matched, labels, followup_only, groups_only = _match(followup, group_table)
    source = "内置教学随访表" if demo else "上传的随访表和分组表"
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "SciPy", "request": request,
            "input_mode": "demo" if demo else "follow-up-tables", "outputs": list(OUTPUTS),
            "input_summary": (f"{source} · {len(matched)} 个匹配样本 · {len(labels)} 组。"
                              f"随访表独有 {followup_only} 个，分组表独有 {groups_only} 个。"),
            "method": METHOD, "limitations": DESIGN, "compute": "计算主机 CPU"}


def _counts(matched, labels):
    import numpy as np

    duration, event, group = zip(*matched)
    time, time_index = np.unique(duration, return_inverse=True)
    label_index = {label: index for index, label in enumerate(labels)}
    index = time_index, [label_index[label] for label in group]
    exits = np.zeros((len(time), len(labels)), dtype=int)
    events = np.zeros_like(exits)
    np.add.at(exits, index, 1)
    np.add.at(events, index, event)
    # Everyone observed at t, including anyone censored at t, is at risk just before t.
    at_risk = exits[::-1].cumsum(axis=0)[::-1]
    return time, at_risk, events, exits - events


def _log_rank(at_risk, events):
    import numpy as np
    from scipy.stats import chi2

    total_risk, total_events = at_risk.sum(axis=1), events.sum(axis=1)
    unavailable = {"chi_square": None, "df": None, "p_value": None}
    if not total_events.any():
        return {"status": "no_events", **unavailable}
    informative = (total_events > 0) & (total_events < total_risk) & ((at_risk > 0).sum(axis=1) > 1)
    risk = at_risk[informative]
    if not (risk > 0).any(axis=0).all():
        return {"status": "insufficient_overlap", **unavailable}

    population, failures = total_risk[informative], total_events[informative]
    proportions = risk / population[:, None]
    score = (events[informative] - failures[:, None] * proportions).sum(axis=0)
    # Hypergeometric covariance with the finite-population correction for tied events.
    weight = failures * (population - failures) / (population - 1)
    covariance = np.diag(weight @ proportions) - proportions.T @ (weight[:, None] * proportions)
    # The group scores sum to zero, so use one fewer component for the chi-square test.
    contrast = score[:-1]
    statistic = max(0.0, float(contrast @ np.linalg.solve(covariance[:-1, :-1], contrast)))
    df = len(contrast)
    return {"status": "tested", "chi_square": statistic, "df": df, "p_value": float(chi2.sf(statistic, df))}


def _curves(time, labels, at_risk, events, censored):
    import numpy as np

    profiles = []
    for index, label in enumerate(labels):
        event, censor = events[:, index], censored[:, index]
        observed = (event + censor) > 0
        observed_time, risk = time[observed], at_risk[observed, index]
        survival = np.cumprod(1 - event[observed] / risk)
        median = next((float(t) for t, probability in zip(observed_time, survival) if probability <= .5 + 1e-12), None)
        profiles.append({
            "group_id": f"G{index + 1}", "group": label, "samples": int(risk[0]), "events": int(event.sum()),
            "censored": int(censor.sum()), "median": median, "time": observed_time, "risk": risk,
            "event_counts": event[observed], "censor_counts": censor[observed], "survival": survival,
        })
    return profiles


def _p_value(value):
    return "< 1e-300" if value == 0 else f"= {value:.4g}"


def _verify_risk_sets(profiles, summary, test):
    """Check risk accounting, including ties, before publishing any estimates."""
    import numpy as np

    total = events = censored = 0
    for profile in profiles:
        n = profile["samples"]
        d, c = profile["event_counts"], profile["censor_counts"]
        before = n - np.r_[0, np.cumsum(d + c)[:-1]]
        s = profile["survival"]
        if (not np.array_equal(before, profile["risk"]) or (before <= 0).any()
                or (d < 0).any() or (c < 0).any() or int(d.sum() + c.sum()) != n
                or int(d.sum()) != profile["events"] or int(c.sum()) != profile["censored"]
                or not np.allclose(s, np.cumprod((before - d) / before), atol=1e-12, rtol=1e-10)):
            raise SurvivalError("组内风险人数、事件、删失或生存概率不一致，已停止生成结果。")
        total += n
        events += profile["events"]
        censored += profile["censored"]
    if (len(profiles), total, events, censored) != tuple(
            summary[k] for k in ("groups", "matched_samples", "events", "censored")):
        raise SurvivalError("随访汇总与分组计数不一致，已停止生成结果。")
    if test["status"] == "tested":
        if (test["df"] != len(profiles) - 1 or not np.isfinite(test["chi_square"])
                or test["chi_square"] < 0 or not 0 <= test["p_value"] <= 1):
            raise SurvivalError("总体 log-rank 检验未通过复核，已停止生成结果。")
    elif test["status"] not in TEST_MESSAGES or any(test[k] is not None for k in ("df", "p_value", "chi_square")):
        raise SurvivalError("无法检验时不得报告检验统计量。")


def _confidence(profile):
    """Greenwood pointwise log-log bounds, undefined at S=0 or S=1."""
    import numpy as np
    from statistics import NormalDist

    n, d, s = profile["risk"], profile["event_counts"], profile["survival"]
    greenwood = np.cumsum(np.divide(d, n * (n - d), where=n > d, out=np.zeros_like(s, dtype=float)))
    mask = (s > 0) & (s < 1)
    lo, hi = np.full_like(s, np.nan), np.full_like(s, np.nan)
    h = -np.log(s[mask])
    margin = NormalDist().inv_cdf(.975) * np.sqrt(greenwood[mask]) / h
    lo[mask], hi[mask] = np.exp(-h * np.exp(margin)), np.exp(-h * np.exp(-margin))
    return lo, hi


def _followup_counts(profile, ticks):
    """Disjoint counts immediately before t, including ties in the risk set."""
    import numpy as np

    positions = np.searchsorted(profile["time"], ticks, side="left")
    return (np.r_[profile["risk"], 0][positions],
            np.r_[0, np.cumsum(profile["event_counts"])][positions],
            np.r_[0, np.cumsum(profile["censor_counts"])][positions])


def _plot(directory, profiles, time, test):
    import numpy as np
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator, PercentFormatter

    groups = len(profiles)
    figure = Figure(figsize=(7.2, 3.7 + .57 * groups), layout="constrained")
    FigureCanvasAgg(figure)
    curve, risk = figure.subplots(2, 1, sharex=True, height_ratios=(2.62, .56 * groups))
    end = max(float(time[-1]), 1e-9) if time[-1] else 1.0
    ticks = MaxNLocator(nbins=6).tick_values(0.0, end)
    ticks = np.r_[ticks[(ticks >= 0) & (ticks < .9 * end)], end]
    labels = []
    for index, profile in enumerate(profiles):
        color, code, label = CATEGORIES[index], profile["group_id"], profile["group"]
        legend = f"{code} · {label}" if label.isascii() and len(label) <= 16 else code
        duration, survival = profile["time"], profile["survival"]
        style = ("-", "--", "-.", ":", (0, (5, 2, 1, 2, 1, 2)), (0, (8, 2)))[index]
        if groups == 2:
            lo, hi = _confidence(profile)
            # Extend a valid interval up to (but not beyond) the final event.
            valid = np.flatnonzero(np.isfinite(lo))
            if len(valid):
                x = np.r_[duration[valid], duration[-1]]
                curve.fill_between(x, np.r_[lo[valid], lo[valid[-1]]], np.r_[hi[valid], hi[valid[-1]]],
                                   step="post", color=color, alpha=.15, linewidth=0)
        curve.step(np.r_[0., duration], np.r_[1., survival], where="post",
                   linewidth=1.75, linestyle=style, color=color, label=f"{legend} (n = {profile['samples']})")
        censored = profile["censor_counts"] > 0
        curve.scatter(duration[censored], survival[censored], marker="+", color=color, s=55,
                      linewidths=1.4, zorder=3)
        row = 3 * index
        risk.axhspan(row - .5, row + .5, color=color, alpha=.115, lw=0)
        labels.extend([f"{code}    At risk", "Events", "Censored"])
        for j, values in enumerate(_followup_counts(profile, ticks)):
            for tick, count in zip(ticks, values):
                risk.text(tick, row + j, str(count), color=color if j == 0 else INK,
                          fontweight="semibold" if j == 0 else "normal",
                          ha="center", va="center", fontsize=8 if j == 0 else 7)
    statistic = (f"Global log-rank P {_p_value(test['p_value'])}" if test["status"] == "tested"
                 else "Global log-rank unavailable")
    curve.set(title="Kaplan–Meier survival", ylabel="Survival probability", ylim=(-.035, 1.04),
              yticks=np.linspace(0, 1, 5))
    curve.set_title(statistic, loc="right")
    curve.yaxis.set_major_formatter(PercentFormatter(1.0))
    curve.grid(axis="y")
    curve.legend(loc="upper left", bbox_to_anchor=(1, 1), frameon=False, handlelength=2.8,
                 title="+  Right-censored" + ("\nShading: pointwise 95% CI" if groups == 2 else ""),
                 alignment="left", title_fontsize=7, labelspacing=.9)
    risk.set(title="Follow-up counts", xlabel="Follow-up time (input units)",
             xlim=(-.045 * end, 1.045 * end), xticks=ticks, yticks=range(3 * groups),
             yticklabels=labels, ylim=(3 * groups - .5, -.5))
    risk.set_title("Cumulative exits before each time", loc="right")
    risk.tick_params(axis="y", length=0)
    for index, label in enumerate(risk.get_yticklabels()[::3]):
        label.set_color(CATEGORIES[index])
        label.set_fontweight("semibold")
    for border in ("left", "right", "top"):
        risk.spines[border].set_visible(False)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")


def _write_csv(directory, name, fields, rows):
    with (directory / name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(fields)
        writer.writerows(rows)


def _report(directory, summary, group_summary, test):
    png = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    rows = []
    for group in group_summary:
        median = "未达到" if group["median"] is None else f"{group['median']:.6g}"
        rows.append(f"<tr><th>{group['group_id']} · {escape(group['group'])}</th><td>{group['samples']}</td>"
                    f"<td>{group['events']}</td><td>{group['censored']}</td><td>{median}</td></tr>")
    if test["status"] == "tested":
        result = f"总体 log-rank χ² = {test['chi_square']:.5g}，自由度 {test['df']}，P {escape(_p_value(test['p_value']))}。"
    else:
        result = TEST_MESSAGES[test["status"]]
    references = " · ".join(f'<a href="{url}">{label}</a>' for label, url in SOURCES.items())
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:940px;padding:0 16px;color:#193442}}
img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{text-align:left;padding:.35rem .65rem;border-bottom:1px solid #ccd4dd}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1>
<p>匹配 {summary["matched_samples"]} 个样本，覆盖 {summary["groups"]} 组。随访表独有 {summary["followup_only"]} 个，
分组表独有 {summary["groups_only"]} 个，仅使用匹配样本。</p>
<p>{result}</p>
<img alt="Kaplan–Meier 生存曲线、右删失标记和在险人数" src="data:image/png;base64,{png}">
<p>表中各列按该时点之前统计，三行相加等于该组总人数。两组比较时，阴影表示生存概率在 0 与 1 之间时的逐点 95% 置信区间（Greenwood 方差，双对数变换），不代表整条曲线的同时置信带。</p>
<table><caption>各组随访概况</caption><thead><tr><th>分组</th><th>样本</th><th>事件</th><th>右删失</th>
<th>中位生存时长</th></tr></thead><tbody>{''.join(rows)}</tbody></table>
<p>中位时长取估计生存概率首次降至 50% 或以下的时点。时长沿用随访表单位。</p>
<p>{METHOD}{DESIGN}同一时点的删失个体仍计入该时点事件发生前的风险集。</p>
<p>{references}</p></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress):
    progress(10, "正在匹配随访与分组样本。")
    raw, groups = DEMO_FOLLOWUP, DEMO_GROUPS
    if mode != "demo":
        with (directory / INPUT_NAME).open("rb") as stream:
            raw = stream.read(MAX_TABLE_BYTES + 1)
        with (directory / GROUPS_NAME).open("rb") as stream:
            groups = stream.read(MAX_TABLE_BYTES + 1)
    matched, labels, followup_only, groups_only = _match(raw, groups)
    progress(38, "正在估计各组生存曲线并进行 log-rank 检验。")
    time, at_risk, events, censored = _counts(matched, labels)
    test = _log_rank(at_risk, events)
    profiles = _curves(time, labels, at_risk, events, censored)
    summary = {"matched_samples": len(matched), "groups": len(labels), "events": int(events.sum()),
               "censored": int(censored.sum()), "followup_only": followup_only, "groups_only": groups_only}
    _verify_risk_sets(profiles, summary, test)
    group_fields = ("group_id", "group", "samples", "events", "censored", "median")
    group_summary = [{name: profile[name] for name in group_fields} for profile in profiles]
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
              "summary": summary, "groups": group_summary, "log_rank": test, "citations": SOURCES,
              "source_sha256": {"followup": sha256(raw).hexdigest(), "groups": sha256(groups).hexdigest()},
              "versions": {name: version(name) for name in ("numpy", "scipy", "matplotlib")}}
    progress(76, "正在绘制 Kaplan–Meier 曲线和整理随访报告。")
    fields = ("group_id", "group", "time", "at_risk", "events", "censored", "survival")
    curve_rows = ((profile["group_id"], profile["group"], *point) for profile in profiles for point in
                  zip(profile["time"], profile["risk"], profile["event_counts"], profile["censor_counts"], profile["survival"]))
    _write_csv(directory, CURVE_CSV, fields, curve_rows)
    _write_csv(directory, TEST_CSV, TEST_FIELDS, [[test[field] for field in TEST_FIELDS]])
    _plot(directory, profiles, time, test)
    _report(directory, summary, group_summary, test)
    write_record(directory, record)
    with ZipFile(directory / ARCHIVE, "w", compression=ZIP_DEFLATED) as archive:
        for name in ("report.html", "plot.png", "figure.svg", CURVE_CSV, TEST_CSV, "run.json"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
