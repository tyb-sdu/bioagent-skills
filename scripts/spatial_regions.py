"""Compare annotated anatomical regions with paired donor-level pseudobulk."""

import base64
from collections import defaultdict
import csv
from hashlib import sha256
from html import escape
from pathlib import Path
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import REPORT_STYLE, merge_figure, save_figure
    from . import differential, pseudobulk, singlecell, spatial
    from .public_source import write_record
    from .singlecell_input import COLUMN, SAMPLE, SingleCellError, read_h5ad
else:
    from figure_export import REPORT_STYLE, merge_figure, save_figure
    import differential
    import pseudobulk
    import singlecell
    import spatial
    from public_source import write_record
    from singlecell_input import COLUMN, SAMPLE, SingleCellError, read_h5ad


WORKFLOW_ID = "human-spatial-region-comparison"
TITLE = "空间转录组组织区域比较"
DEFAULT_REQUEST = "按切片汇总两个组织区域并比较表达"
INPUT_NAME = spatial.INPUT_NAME
DONORS_NAME = "section-donors.tsv"
MAX_UPLOAD_BYTES = spatial.MAX_SPATIAL_UPLOAD_BYTES
MAX_DONOR_BYTES = 4096
DEFAULT_MIN_SPOTS = 20
MIN_DONORS = 3
SETTING_KEYS = {"region_column", "comparison", "reference", "min_spots"}
OUTPUTS = ("report.html", "plot.png", "section-regions.csv", "run.json", "spatial-regions.zip")
METHOD = "按切片和区域汇总原始计数与 CPM。有供体映射时，汇总同一供体的合格切片并做配对差异表达。"
LIMITS = "差异推断需要至少 3 位独立供体。区域表达差异可反映细胞组成与细胞内表达，两者在本流程中合并。"
SOURCES = {"Bioconductor 空间域伪批量": "https://bioconductor.org/books/3.22/OSTA/pages/mult-diff-spatial-patterns.html",
           "Maynard 等人类 DLPFC 数据": "https://doi.org/10.1038/s41593-020-00787-0",
           "DESeq2 配对设计": differential.DESIGN_DOC}
STATUS = {"paired_de": "已完成配对差异表达", "summary_only": "仅汇总区域表达",
          "insufficient_donors": "合格供体少于 3 位，仅输出汇总",
          "model_unavailable": "模型无法产生可用结果，仅输出汇总"}
REGION_FIELDS = ("section_id", "donor_id", "region", "profile", "spots_before_qc", "retained_spots",
                 "total_counts", "detected_genes", "section_status")


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "PyDESeq2 / BioAgent", "input_modes": ["demo", "h5ad"],
             "outputs": list(OUTPUTS), "description": METHOD}]


require_analysis_dependencies = spatial.require_analysis_dependencies


def read_donors(raw):
    if not isinstance(raw, bytes) or not 0 < len(raw) <= MAX_DONOR_BYTES:
        raise SingleCellError("切片与供体映射须为不超过 4 KiB 的 UTF-8 TSV。")
    try:
        header, *rows = raw.decode("utf-8-sig").splitlines()
    except (UnicodeError, ValueError) as error:
        raise SingleCellError("切片与供体映射须为非空的 UTF-8 TSV。") from error
    if header != "section_id\tdonor_id" or not 1 <= len(rows) <= 20:
        raise SingleCellError("映射表须含 section_id、donor_id 两列以及 1 至 20 个切片。")
    mapping = {}
    for row in rows:
        items = row.split("\t")
        if len(items) != 2 or not all(SAMPLE.fullmatch(item) for item in items) or items[0] in mapping:
            raise SingleCellError("每张切片须恰好映射至一位供体，编号请使用去标识编码。")
        mapping[items[0]] = items[1]
    return mapping


def prepare_plan(request, *, upload=None, donors=None, options=None):
    demo = upload is None
    if demo:
        if donors is not None or options is not None:
            raise SingleCellError("自定义区域或供体映射需要带区域标注的 H5AD。")
        qc = {**spatial.prepare_plan(request)["spatial"], "max_mt_percent": None}
        comparison, reference, field, minimum = "RegionA", "RegionB", "region", DEFAULT_MIN_SPOTS
    else:
        if not isinstance(options, dict):
            raise SingleCellError("请确认区域列、比较区域与参考区域。")
        comparison, reference, field = (options.get(key) for key in ("comparison", "reference", "region_column"))
        if not isinstance(field, str) or not COLUMN.fullmatch(field):
            raise SingleCellError("请填写 obs 中的区域列。")
        if (not all(isinstance(label, str) and label == label.strip() and pseudobulk.POPULATION.fullmatch(label)
                    for label in (comparison, reference)) or comparison == reference):
            raise SingleCellError("请指定两个不同的区域标签，名称须与 obs 中的标注一致。")
        minimum = options.get("min_spots", DEFAULT_MIN_SPOTS)
        if type(minimum) is not int or not 1 <= minimum <= 10000:
            raise SingleCellError("每个区域的最低点位数须为 1 至 10,000。")
        qc = spatial.prepare_plan(request, upload=upload,
                                  options={key: value for key, value in options.items() if key not in SETTING_KEYS})["spatial"]
        if donors is not None:
            read_donors(donors)
    settings = {"qc": qc, "comparison": comparison, "reference": reference, "region_column": field, "min_spots": minimum}
    mode = "配对差异表达及区域汇总" if demo or donors is not None else "仅区域汇总"
    return {"id": WORKFLOW_ID, "title": TITLE, "request": request, "engine": "PyDESeq2 / BioAgent",
            "input_mode": "demo" if demo else "h5ad", "outputs": list(OUTPUTS), "settings": settings,
            "input_summary": f"{comparison} 相对 {reference} · 每区域至少 {minimum} 个合格点位 · {mode}",
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU"}


def demo_data():
    import numpy as np
    from scipy.sparse import vstack

    counts, samples, mt, genes, _, cell_types = pseudobulk.demo_data()
    # The second section of each donor has fewer than the required spots.
    sections = np.array([f"S{sample[1:]}" if region == "B cell" else f"S{sample[1:]}B"
                         for sample, region in zip(samples, cell_types)])
    regions = np.where(np.char.startswith(samples, "T"), "RegionA", "RegionB")
    repeated = np.isin(samples, ("C1", "T1")) & (cell_types == "B cell")
    counts = vstack((counts, counts[repeated]), format="csr")
    sections = np.concatenate((sections, np.repeat("S1R", int(repeated.sum()))))
    regions = np.concatenate((regions, regions[repeated]))
    donors = {section: f"D{section[1]}" for section in set(sections)}
    return counts, sections, mt, genes, regions, donors


def _profiles(counts, sections, regions, retained, donors, settings):
    import numpy as np

    labels = sorted(set(sections))
    if donors and set(donors) != set(labels):
        raise SingleCellError("供体映射须与 H5AD 中的切片编号完全一致。")
    matrices, rows, eligible = [], [], []
    targets = (settings["reference"], settings["comparison"])
    for i, section in enumerate(labels, 1):
        items = []
        for j, region in enumerate(targets):
            before = (sections == section) & (regions == region)
            keep = before & retained
            counts_by_gene = np.asarray(counts[keep].sum(axis=0)).ravel().astype(np.int64)
            items.append((section, donors.get(section, ""), region, f"S{i:02d}_{'ref' if j == 0 else 'cmp'}",
                          int(before.sum()), int(keep.sum()), int(counts_by_gene.sum()), int(np.count_nonzero(counts_by_gene))))
            matrices.append(counts_by_gene)
        status = "eligible_pair" if all(item[5] >= settings["min_spots"] for item in items) else "low_spots"
        if status == "eligible_pair":
            eligible.append((section, 2 * (i - 1)))
        rows.extend((*item, status) for item in items)
    return rows, np.column_stack(matrices), eligible


def _table(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        output = csv.writer(stream, delimiter="\t", lineterminator="\n")
        output.writerow(fields)
        output.writerows(rows)


def _fit(directory, genes, counts, eligible, donors, progress):
    import numpy as np

    by_donor = defaultdict(list)
    for section, first in eligible:
        if section in donors:
            by_donor[donors[section]].append(first)
    if not donors or len(by_donor) < MIN_DONORS:
        return ("insufficient_donors" if donors else "summary_only"), {}, len(by_donor), []
    labels, pooled, mapping, metadata = [], [], {}, []
    for i, (donor, columns) in enumerate(sorted(by_donor.items()), 1):
        for offset, group in enumerate(("reference", "comparison")):
            profile = f"D{i:02d}_{group}"
            raw = counts[:, [column + offset for column in columns]].sum(axis=1)
            pooled.append(raw)
            labels.append(profile)
            mapping[profile] = {"group": group, "pair_id": donor}
            metadata.append((profile, group, donor, len(columns), int(raw.sum())))
    groups, contrast, design = differential.sample_design(labels, mapping, ("pair_id",), "comparison", "reference")
    matrix = np.column_stack(pooled)
    _table(directory / "donor-region-counts.tsv", ("feature_id", *labels),
           ((gene, *row) for gene, row in zip(genes, matrix)))
    _table(directory / "donor-regions.tsv", ("sample_id", "group", "pair_id", "sections", "total_counts"), metadata)
    names = ["donor-region-counts.tsv", "donor-regions.tsv"]
    fit_dir = directory / "fit"
    fit_dir.mkdir()
    try:
        differential.require_analysis_dependencies()
        fit = differential.fit_inputs(fit_dir, differential.Inputs(labels, genes, matrix, groups, contrast, design),
                                      progress, bulk=False)
    except differential.DifferentialError as error:
        return "model_unavailable", {"reason": str(error)}, len(by_donor), names
    merge_figure(directory, fit_dir, "volcano")
    for source, target in (("differential.csv", "differential.csv"), ("plot.png", "volcano.png")):
        (fit_dir / source).replace(directory / target)
        names.append(target)
    return "paired_de", fit, len(by_donor), names


def _render(directory, records, result):
    import numpy as np
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    pair_rows = list(zip(records[::2], records[1::2]))
    x = np.arange(len(pair_rows))
    figure = Figure(figsize=(9, max(3.1, 1.3 + .32 * len(x))), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    for idx, color in enumerate(("#278080", "#b25d49")):
        axis.barh(x + (idx - .5) * .34, [pair[idx][5] for pair in pair_rows], height=.34,
                  color=color, label=("Reference", "Comparison")[idx])
    axis.axvline(result["settings"]["min_spots"], color="#566372", linestyle="--", linewidth=.8)
    axis.set(yticks=x, yticklabels=[pair[0][0] for pair in pair_rows], xlabel="QC-passing spots", title="Region coverage by section")
    axis.invert_yaxis()
    axis.legend(loc="lower right", frameon=False)
    save_figure(figure, directory / "plot.png", directory / "figure.svg")
    coverage = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    rows = "".join("<tr>" + "".join(f"<td>{escape(str(item))}</td>" for item in row) + "</tr>" for row in records)
    settings, summary = result["settings"], result["summary"]
    notice = STATUS[result["analysis_status"]]
    de = ""
    if result["analysis_status"] == "paired_de":
        png = base64.b64encode((directory / "volcano.png").read_bytes()).decode("ascii")
        de = (f"<h2>供体配对差异表达</h2><p>检验 {summary['tested']} 个基因，上调 {summary['up']} 个，下调 {summary['down']} 个"
              f"（FDR ≤ 0.05）。正 log₂ 倍数变化代表比较区域表达较高。</p>"
              f'<img alt="组织区域差异表达火山图" src="data:image/png;base64,{png}">')
    explanation = escape(result["fit"].get("reason", ""))
    links = " · ".join(f'<a href="{url}">{name}</a>' for name, url in SOURCES.items())
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:1020px;padding:0 16px;color:#18313e}}img{{width:100%}}
table{{border-collapse:collapse}}td,th{{padding:.35rem .55rem;border-bottom:1px solid #d4dbe1;text-align:left}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><p>比较区域 <strong>{escape(settings["comparison"])}</strong> 相对参考区域
<strong>{escape(settings["reference"])}</strong>。{notice}。{explanation}</p>
<p>共 {summary["sections"]} 张切片，{summary["paired_sections"]} 张切片的两个区域均达质控门槛。
合格供体 {summary["paired_donors"]} 位。分析以供体配对，同一供体同一区域跨合格切片汇总。</p>
<img alt="各切片的两个区域合格点位数" src="data:image/png;base64,{coverage}">
<table><thead><tr><th>切片</th><th>供体</th><th>区域</th><th>矩阵列</th><th>筛查前点位</th><th>保留点位</th>
<th>计数和</th><th>检出基因</th><th>状态</th></tr></thead><tbody>{rows}</tbody></table>
{de}<p>结果包包含原始计数与 CPM。CPM 按每张切片每个区域的总计数计算，仅供描述。</p><p>{links}</p></html>''',
                                               encoding="utf-8")


def run_analysis(directory: Path, mode, progress, *, settings, parent=None):
    import numpy as np

    progress(8, "正在读取空间计数与区域标注。")
    hashes = {}
    if mode == "demo":
        counts, sections, mt, genes, regions, donors = demo_data()
    else:
        path = directory / INPUT_NAME
        counts, sections, mt, _, genes, _, regions = read_h5ad(path, settings["qc"], spatial=True,
                                                               population_column=settings["region_column"])
        hashes["h5ad"] = sha256(path.read_bytes()).hexdigest()
        donor_file = directory / DONORS_NAME
        donors = {}
        if donor_file.is_file():
            raw = donor_file.read_bytes()
            donors = read_donors(raw)
            hashes["section_donors"] = sha256(raw).hexdigest()
    if any(label not in set(regions) for label in (settings["comparison"], settings["reference"])):
        raise SingleCellError("H5AD 未找到两个指定区域，请核对 obs 中的标签。")
    genes = pseudobulk.validate_gene_ids(genes)
    *_, reasons = singlecell.qc_metrics(counts, mt, settings["qc"])
    retained = ~np.logical_or.reduce(list(reasons.values()))
    records, matrix, eligible = _profiles(counts, sections, regions, retained, donors, settings)
    singlecell.write_table(directory / "section-regions.csv", REGION_FIELDS, records)
    names = ("feature_id", *(row[3] for row in records))
    _table(directory / "section-region-counts.tsv", names, ((gene, *row) for gene, row in zip(genes, matrix)))
    library_size = matrix.sum(axis=0)
    cpm = np.divide(matrix * 1e6, library_size, out=np.full(matrix.shape, np.nan), where=library_size > 0)
    _table(directory / "section-region-cpm.tsv", names,
           ((gene, *(f"{value:.7g}" if np.isfinite(value) else "" for value in row)) for gene, row in zip(genes, cpm)))
    progress(22, "正在检查供体配对并拟合区域差异。")
    status, fit, pairs, filenames = _fit(directory, genes, matrix, eligible, donors, progress)
    summary = {"sections": len(records) // 2, "paired_sections": len(eligible), "paired_donors": pairs,
               "retained_spots": sum(row[5] for row in records),
               "de_spots": sum(row[5] for row in records if row[-1] == "eligible_pair") if status == "paired_de" else 0,
               "genes": len(genes),
               **{key: fit.get("summary", {}).get(key, 0) for key in ("tested", "up", "down")}}
    result = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
              "source_job_id": parent, "source_sha256": hashes, "settings": settings, "summary": summary,
              "analysis_status": status, "fit": fit, "citations": SOURCES}
    progress(95, "正在生成组织区域比较报告。")
    _render(directory, records, result)
    write_record(directory, result)
    with ZipFile(directory / "spatial-regions.zip", "w", compression=ZIP_DEFLATED) as archive:
        for name in (*OUTPUTS[:-1], "figure.svg", "section-region-counts.tsv", "section-region-cpm.tsv", *filenames):
            archive.write(directory / name, name)
    return list(OUTPUTS)
