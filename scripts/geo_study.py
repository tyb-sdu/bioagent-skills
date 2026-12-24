"""Chain a reviewed GEO import and grouped analysis into a replayable report."""

from collections import Counter
import base64
import csv
import gzip
from hashlib import sha256
from html import escape
from importlib.metadata import PackageNotFoundError, version
from io import BytesIO, StringIO
import json
import math
from pathlib import Path
import re
import shutil
import socket
from statistics import median
from zipfile import ZIP_DEFLATED, ZipFile
import zlib

if __package__:
    from .figure_export import REPORT_STYLE, merge_figure, save_figure
    from . import differential, expression, gene_annotation, geo_import, plots, study_diagnostics, study_enrichment
    from .public_source import SourceError, download, write_record
else:
    from figure_export import REPORT_STYLE, merge_figure, save_figure
    import differential
    import expression
    import gene_annotation
    import geo_import
    import plots
    import study_diagnostics
    import study_enrichment
    from public_source import SourceError, download, write_record


WORKFLOW_ID = "geo-study-report"
TITLE = "GEO 公开人类转录组复现报告"
DEFAULT_REQUEST = "演示 GEO 样本分组与转录组复现报告"
OUTPUTS = ("report.html", "plot.png", "statistics.csv", "groups.tsv", "run.json", "study.zip")
MODES = {"descriptive": "Series Matrix 描述性比较", "raw-counts": "NCBI 原始基因计数差异表达"}
SOURCE_DOC = "https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html"
GEO_DOC = "https://www.ncbi.nlm.nih.gov/geo/info/download.html"
DE_DOC = "https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html"
HGNC_DOC = "https://www.genenames.org/download/archive/"
CLUSTER_DOC = "https://docs.scipy.org/doc/scipy/reference/generated/scipy.cluster.hierarchy.linkage.html"
ENTREZ = re.compile(r"[1-9][0-9]{0,11}")
COUNT = re.compile(r"[0-9]{1,10}")


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "BioAgent", "input_modes": ["demo", "reviewed-geo"],
             "outputs": list(OUTPUTS), "description": "从已完成的 GEO 导入选择样本，获得比较报告、样本 PCA 和聚类热图。原始计数模式还提供 GO BP 和 Reactome 富集分析。"}]


def require_analysis_dependencies():
    study_diagnostics.require_dependencies()


def preview(directory: Path):
    record = json.loads((directory / "run.json").read_text(encoding="utf-8"))
    source = record.get("source") or {}
    accession = source.get("accession", "")
    if (record.get("workflow") != geo_import.WORKFLOW_ID or record.get("organism") != "Homo sapiens"
            or not geo_import.GSE.fullmatch(accession) or source.get("url") != geo_import.source_url(accession, source.get("platform", ""))):
        raise SourceError("请从已完成的 GEO 人类公开数据导入创建复现报告。")
    with (directory / "samples.tsv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    ids = [row["sample_id"] for row in rows]
    if (len(ids) < 2 or len(ids) > geo_import.MAX_SAMPLES or len(ids) != len(set(ids))
            or any(not geo_import.GSM.fullmatch(name) for name in ids)
            or any(row["organism"] != "Homo sapiens" for row in rows)):
        raise SourceError("GEO 导入中的样本表无效。")
    return {"accession": accession, "platform": record["summary"]["platform"],
            "features": record["summary"]["features"], "rna_seq": record["summary"].get("rna_seq") is True,
            "samples": [{"id": row["sample_id"], "title": row["title"], "source": row.get("source_name", ""),
                         "characteristics": row.get("characteristics", "")} for row in rows]}


def prepare_plan(request, *, parent_id=None, source=None, selection=None):
    spec = None
    if selection is not None:
        if not isinstance(selection, dict) or selection.keys() != {"mode", "reference", "comparison", "independent"}:
            raise SourceError("请选择统计模式、参考组和比较组样本。")
        mode = selection["mode"]
        if not isinstance(mode, str) or mode not in MODES:
            raise SourceError("请选择支持的报告模式。")
        selected = {}
        available = {row["id"] for row in source["samples"]}
        minimum = 3 if mode == "raw-counts" else 1
        for group in ("reference", "comparison"):
            ids = selection[group]
            if (not isinstance(ids, list) or not minimum <= len(ids) <= 64
                    or any(not isinstance(item, str) or item not in available for item in ids)
                    or len(set(ids)) != len(ids)):
                raise SourceError(f"每组须选至少 {minimum} 个有效样本，不能重复。")
            selected[group] = sorted(ids)
        if set(selected["reference"]) & set(selected["comparison"]):
            raise SourceError("同一个样本只能分到一组。")
        size = sum(map(len, selected.values()))
        if mode == "raw-counts" and (not source["rna_seq"] or size > differential.MAX_DE_SAMPLES or selection["independent"] is not True):
            raise SourceError("原始计数模式仅接收标记为 RNA-seq 的导入，最多 32 个样本，每组至少 3 个独立生物学重复。")
        if mode == "descriptive" and (not source["features"] or size > 64):
            raise SourceError("描述性比较需要含表达值的矩阵，最多 64 个样本。")
        spec = {"parent_id": parent_id, "accession": source["accession"], "mode": mode,
                "independent": selection["independent"] is True, **selected}
        summary = f"{source['accession']} · 比较组 {len(selected['comparison'])} · 参考组 {len(selected['reference'])}"
    else:
        mode, summary = "descriptive", "内置教学矩阵 · 比较组 2 · 参考组 1"
    method = f"{MODES[mode]}，方向为比较组相对参考组。"
    if mode == "raw-counts":
        method += "将上调和下调基因分别用于 GO Biological Process 和 Reactome 过度代表分析。"
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "BioAgent", "request": request, "study": spec,
            "input_mode": "reviewed-geo" if spec else "demo", "input_summary": summary,
            "method": method, "compute": "计算主机 CPU",
            "outputs": list(OUTPUTS), "limitations": (
                differential.LIMITS if mode == "raw-counts" else "使用提交者发布的数值做描述统计。报告仅汇总观测，不计算显著性。")}


def _selection(spec):
    return {name: group for group in ("reference", "comparison") for name in spec[group]}


def _matrix_columns(header, id_header, selection):
    samples = header[1:]
    if header[:1] != [id_header] or len(set(samples)) != len(samples):
        raise SourceError("来源矩阵表头无效。")
    if set(selection) - set(samples):
        raise SourceError("来源矩阵缺少已确认的样本。请核对平台和样本编号。")
    return [index for index, sample in enumerate(header) if sample in selection]


def _mean(values):
    return math.fsum(value / len(values) for value in values) if values else None


def _descriptive(source_dir, directory, selection, progress):
    data = directory / "matrix.tsv"
    by_sample = {name: [] for name in selection}
    features = comparable = 0
    with (source_dir / "expression.tsv").open(encoding="utf-8", newline="") as source, \
            data.open("w", encoding="utf-8", newline="") as matrix, \
            (directory / "statistics.csv").open("w", encoding="utf-8", newline="") as output:
        reader = csv.reader(source, delimiter="\t")
        header = next(reader, [])
        indices = _matrix_columns(header, "feature_id", selection)
        samples = [header[index] for index in indices]
        table = csv.writer(matrix, delimiter="\t", lineterminator="\n")
        stats = csv.writer(output)
        table.writerow(["feature_id", *samples])
        stats.writerow(["feature_id", "n_reference", "n_comparison", "mean_reference", "mean_comparison", "mean_difference"])
        for row in reader:
            if len(row) != len(header) or not geo_import.FEATURE.fullmatch(row[0]):
                raise SourceError("已导入的表达矩阵结构异常。")
            values = [row[index] for index in indices]
            table.writerow([row[0], *values])
            groups = {"reference": [], "comparison": []}
            for sample, value in zip(samples, values):
                if value == "NA":
                    continue
                number = float(value)
                if not math.isfinite(number) or abs(number) > 1e12:
                    raise SourceError("矩阵含超出报告范围的表达值。")
                by_sample[sample].append(number)
                groups[selection[sample]].append(number)
            ref, comp = groups["reference"], groups["comparison"]
            left, right = _mean(ref), _mean(comp)
            paired = left is not None and right is not None
            features += 1
            comparable += paired
            stats.writerow([row[0], len(ref), len(comp), left, right, right - left if paired else None])
            if features % 5000 == 0:
                progress(40, f"已比较 {features} 个表达特征。")
    if not features or not any(by_sample.values()):
        raise SourceError("矩阵中没有可用于描述性比较的表达值。")
    with (directory / "sample-qc.csv").open("w", encoding="utf-8", newline="") as stream:
        out = csv.writer(stream)
        out.writerow(["sample_id", "role", "observed_features", "missing_features", "median_expression"])
        for sample, observed in by_sample.items():
            out.writerow([sample, selection[sample], len(observed), features - len(observed), median(observed) if observed else None])
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    figure = Figure(figsize=(7.4, 3.7), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    for index, group in enumerate(("reference", "comparison")):
        points = [median(vals) for name, vals in by_sample.items() if selection[name] == group and vals]
        offsets = [index + (i - (len(points) - 1) / 2) * .3 / len(points) for i in range(len(points))] if points else []
        axis.scatter(offsets, points, c=plots.COLORS[index], marker=plots.MARKERS[index], alpha=.8)
        if points:
            axis.hlines(median(points), index - .19, index + .19, colors=plots.COLORS[index])
    axis.set(xlim=(-.5, 1.5), xticks=[0, 1], xticklabels=["Reference", "Comparison"],
             ylabel="Median of observed expression values", title="Expression overview by sample")
    axis.grid(axis="y", alpha=.22)
    save_figure(figure, directory / "plot.png")
    return {"features": features, "comparable": comparable, "samples_with_values": sum(bool(x) for x in by_sample.values())}, {}


def raw_counts_url(accession):
    return (f"https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/{geo_import.series_folder(accession)}/"
            f"{accession}_raw_counts_GRCh38.p13_NCBI.tsv.gz")


def _unique_hgnc(content):
    reader = csv.DictReader(StringIO(content.decode("utf-8-sig"), newline=""), delimiter="\t")
    fields = {"entrez_id", "ensembl_gene_id", "symbol", "hgnc_id", "status"}
    if not fields.issubset(reader.fieldnames or []):
        raise SourceError("HGNC 快照缺少必要的注释列。")
    by_entrez, ensembl_counts = {}, Counter()
    for row in reader:
        entrez, gene = row["entrez_id"], row["ensembl_gene_id"]
        if (row["status"] == "Approved" and ENTREZ.fullmatch(entrez or "") and gene_annotation.IDENTIFIER.fullmatch(gene or "")
                and gene_annotation.SYMBOL.fullmatch(row["symbol"] or "") and re.fullmatch(r"HGNC:[0-9]+", row["hgnc_id"] or "")):
            by_entrez.setdefault(entrez, []).append((gene, row["symbol"], row["hgnc_id"]))
            ensembl_counts[gene] += 1
    return {entrez: hits[0] for entrez, hits in by_entrez.items() if len(hits) == 1 and ensembl_counts[hits[0][0]] == 1}


def _prepare_counts(content, mapping, selection, dest):
    raw_features, unmapped, low_count = 0, 0, 0
    retained = {}
    with gzip.GzipFile(fileobj=BytesIO(content)) as stream, dest.open("w", encoding="ascii", newline="") as output:
        reader = geo_import._records(stream)
        header = next(reader, [])
        indices = _matrix_columns(header, "GeneID", selection)
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(["feature_id", *(header[index] for index in indices)])
        seen = set()
        for row in reader:
            if raw_features >= 100_000 or len(row) != len(header) or not ENTREZ.fullmatch(row[0]) or row[0] in seen:
                raise SourceError("NCBI 计数表含异常行、重复编号或超过读取限制。")
            raw_features += 1
            seen.add(row[0])
            values = [row[index] for index in indices]
            if any(not COUNT.fullmatch(v) or int(v) > expression.MAX_COUNT for v in values):
                raise SourceError("NCBI 矩阵中存在非原始非负整数计数。")
            hit = mapping.get(row[0])
            if hit is None:
                unmapped += 1
            elif sum(int(value) >= 10 for value in values) < 3:
                low_count += 1
            else:
                gene, symbol, hgnc = hit
                retained[gene] = (row[0], symbol, hgnc)
                writer.writerow([gene, *values])
    if not differential.MIN_TEST_FEATURES <= len(retained) <= differential.MAX_DE_FEATURES:
        raise SourceError("按唯一 HGNC 映射及低计数过滤后，支持 20 至 20,000 个合格基因。")
    return retained, {"raw_features": raw_features, "excluded_without_unique_mapping": unmapped, "excluded_low_count": low_count}


def _raw_counts(directory, spec, selection, progress):
    url = raw_counts_url(spec["accession"])
    progress(12, "正在下载 NCBI 原始基因计数。")
    content = download(url, geo_import.MAX_DOWNLOAD)
    progress(25, "正在核对人类基因编号与原始计数。")
    hg = download(gene_annotation.HGNC_URL, gene_annotation.MAX_REFERENCE)
    working = directory / "engine"
    working.mkdir()
    try:
        mapping, footprint = _prepare_counts(content, _unique_hgnc(hg), selection, working / "input.tsv")
    except (OSError, EOFError, UnicodeError, csv.Error, zlib.error) as error:
        raise SourceError("无法读取 NCBI 原始计数或 HGNC 参考文件。") from error
    shutil.copyfile(working / "input.tsv", directory / "matrix.tsv")
    shutil.copyfile(directory / "groups.tsv", working / "groups.tsv")
    expression.run_analysis(working, "counts-tsv", lambda n, message: progress(30 + n // 5, message))
    shutil.copyfile(working / "metrics.csv", directory / "sample-qc.csv")
    merge_figure(directory, working, "sample-qc")
    shutil.copyfile(working / "plot.png", directory / "sample-qc.png")
    shutil.copyfile(working / "run.json", directory / "qc-run.json")
    differential.run_analysis(working, "bulk-tsv", lambda n, message: progress(50 + n // 3, message),
                              contrast={"comparison": "comparison", "reference": "reference"})
    merge_figure(directory, working, "volcano")
    shutil.copyfile(working / "plot.png", directory / "plot.png")
    shutil.copyfile(working / "run.json", directory / "de-run.json")
    with (working / "differential.csv").open(encoding="utf-8", newline="") as source, \
            (directory / "statistics.csv").open("w", encoding="utf-8", newline="") as output:
        rows = csv.DictReader(source)
        writer = csv.writer(output)
        writer.writerow([*rows.fieldnames, "entrez_id", "gene_symbol", "hgnc_id"])
        for row in rows:
            writer.writerow([*row.values(), *mapping[row["feature_id"]]])
    record = json.loads((directory / "de-run.json").read_text(encoding="utf-8"))
    return {**footprint, **record["summary"]}, {"raw_counts_url": url, "raw_counts_sha256": sha256(content).hexdigest(),
                                             "hgnc_url": gene_annotation.HGNC_URL, "hgnc_sha256": sha256(hg).hexdigest(),
                                             "hgnc_snapshot": gene_annotation.SNAPSHOT, "genome": "GRCh38.p13",
                                             "differential_settings": record["settings"], "versions": record["versions"]}


def _embedded_plot(directory, name, alt):
    data = base64.b64encode((directory / name).read_bytes()).decode("ascii")
    return f'<img alt="{alt}" src="data:image/png;base64,{data}">'


def _diagnostics_html(directory, diagnostics, files):
    scale = ("在分析用基因范围内按样本总量计算 log1p(CPM)" if diagnostics["transform"] == "log1p(CPM)"
             else "沿用发布者的表达尺度，不再归一化")
    variance = "、".join(f"PC{index} {value:.1%}" for index, value in
                       enumerate(diagnostics["pca_explained_variance_ratio"], 1))
    pca = (_embedded_plot(directory, "pca.png", "样本主成分图") + f"<p>解释方差比例 {variance}。</p>"
           if "pca.png" in files else "<p>缺少足够的有效变化，未绘制样本 PCA。</p>")
    heatmap = (_embedded_plot(directory, "heatmap.png", "样本与表达特征聚类热图") if "heatmap.png" in files else "")
    return (f"<h2>样本 PCA 与表达聚类</h2><p>{scale}。排除 {diagnostics['missing_features']} 个存在缺失的特征和"
            f" {diagnostics['constant_features']} 个零方差特征。</p><p>PCA 使用至多 500 个最高方差特征。"
            f"热图使用其中至多 40 个，按特征做 z-score 后用欧氏距离和平均连接聚类。"
            f"图示用于探索样本结构，解释方差基于选入 PCA 的特征。</p>{pca}{heatmap}")


def _enrichment_html(directory, record, files):
    heading = "<h2>GO 生物过程与 Reactome 富集</h2>"
    if record["status"] == "no_differential_genes":
        return heading + "<p>没有达到基因 FDR 阈值的上调或下调基因，未进行富集检验。</p>"
    if record["status"] == "reference_unavailable":
        return heading + f"<p>未进行富集检验。{escape(record['message'])} 差异表达结果已保留。</p>"
    methods = (f"<p>使用 Bader Lab {escape(record['reference']['release'])} 人类快照。"
               f"上调和下调基因分别做单侧超几何检验，基因 FDR ≤ {record['gene_fdr_threshold']:g}。"
               "每个库的背景为本次有有效差异结果且在该库有注释的基因。"
               f"只检验背景中含 {record['term_size_in_background'][0]} 至 {record['term_size_in_background'][1]} 个基因的条目。"
               "两个数据库和两个方向的全部有效检验合并进行 BH 校正。</p>")
    details = []
    for collection, values in record["collections"].items():
        by_direction = []
        for direction, label in (("up", "上调"), ("down", "下调")):
            props = values["directions"][direction]
            by_direction.append(f"{label}选入 {props['foreground']} 个基因，检验 {props['tests']} 项，显著 {props['significant']} 项")
        details.append(f"<li>{escape(collection)}，背景 {values['background']} 个基因。{'。'.join(by_direction)}。</li>")
    if "enrichment.png" in files:
        result = (f"<p>图中展示 FDR 最低的 {record['plotted']} 项显著结果。"
                  "方向表示入选基因的表达变化。通路活性需结合独立证据判定。</p>"
                  + _embedded_plot(directory, "enrichment.png", "富集结果点图"))
    elif not record["tests"]:
        result = "<p>注释后没有符合条件的基因与条目组合，未进行检验。</p>"
    else:
        result = f"<p>没有条目达到富集 FDR ≤ {record['term_fdr_threshold']:g}。</p>"
    return (heading + methods + "<ul>" + "".join(details) + "</ul>" + result
            + "<p>复跑包中的 <code>enrichment.csv</code> 记录全部检验和命中基因。"
            "<code>enrichment-background.tsv</code> 记录每个数据库的背景及基因方向。</p>")


def run_analysis(directory, mode, progress, *, spec=None, source_dir=None):
    if mode == "demo":
        source_dir = directory / "teaching"
        source_dir.mkdir()
        geo_import.run_analysis(source_dir, "demo", lambda *_: None, source=None)
        spec = {"accession": "synthetic", "mode": "descriptive",
                "reference": ["GSM999999991"], "comparison": ["GSM999999992", "GSM999999993"]}
    source_record = json.loads((source_dir / "run.json").read_text(encoding="utf-8"))
    selection = _selection(spec)
    with (directory / "groups.tsv").open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("sample_id", "group"))
        writer.writerows(selection.items())
    progress(8, "正在核对复现任务及比较方向。")
    is_raw = spec["mode"] == "raw-counts"
    summary, extra = (_raw_counts(directory, spec, selection, progress) if is_raw else
                      _descriptive(source_dir, directory, selection, progress))
    progress(86, "正在生成样本 PCA 和表达聚类热图。")
    diagnostics, diagnostic_files = study_diagnostics.create_diagnostics(directory, selection, raw_counts=is_raw)
    shutil.copyfile(source_dir / "samples.tsv", directory / "source-samples.tsv")
    shutil.copyfile(source_dir / "run.json", directory / "geo-run.json")
    citations = {"GEO data format": GEO_DOC, "SciPy hierarchical clustering": CLUSTER_DOC}
    for pmid in source_record["summary"].get("pubmed_ids", []):
        if isinstance(pmid, str) and re.fullmatch(r"[1-9][0-9]{0,9}", pmid):
            citations[f"PubMed {pmid}"] = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
    if is_raw:
        citations.update({"NCBI gene counts": SOURCE_DOC, "DESeq2": DE_DOC, "HGNC": HGNC_DOC})
        citations.update(study_enrichment.SOURCES)
        citations["Bader Lab human GMT snapshot"] = study_enrichment.SOURCE_URL
        progress(89, "正在检验 GO 生物过程与 Reactome 富集。")
        enrichment, enrichment_files = study_enrichment.create_enrichment(directory)
        extra["enrichment"] = enrichment
    try:
        release = version("bioagent-skills")
    except PackageNotFoundError:
        release = "source-tree"
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(), "study": spec,
              "source": source_record.get("source"), "geo_sha256": source_record["source_sha256"],
              "matrix_sha256": sha256((directory / "matrix.tsv").read_bytes()).hexdigest(), "citations": citations,
              "software": {"bioagent-skills": release, "matplotlib": version("matplotlib")},
              "diagnostics": diagnostics,
              "summary": {**summary, "n_reference": len(spec["reference"]), "n_comparison": len(spec["comparison"])}, **extra}
    write_record(directory, record)
    dataset = escape(spec["accession"]) if mode != "demo" else "合成教学数据"
    if mode != "demo":
        dataset = f'<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={dataset}">{dataset}</a>'
    numbers = (f"检验 {summary['tested']} 个基因。FDR ≤ 0.05：上调 {summary['up']}，下调 {summary['down']}。"
               if is_raw else f"{summary['features']} 个特征中，{summary['comparable']} 个在两个组都有观测。")
    details = (differential.METHOD + " 仅对唯一 HGNC 映射且通过低计数过滤的基因计算质控并建模。见运行记录中的排除计数。"
               if is_raw else "组均值及均值差按发布者原始尺度计算，缺失不填补。图上每点为一个样本的观测中位数，横线为组内中位数。")
    links = "".join(f'<li><a href="{url}">{label}</a></li>' for label, url in citations.items())
    figure = _embedded_plot(directory, "plot.png", "本项任务的表达比较图")
    diagnostic_section = _diagnostics_html(directory, diagnostics, diagnostic_files)
    enrichment_section = _enrichment_html(directory, enrichment, enrichment_files) if is_raw else ""
    report = f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>{TITLE}</title>
<style>body{{font:16px/1.65 system-ui;margin:32px auto;max-width:820px;padding:0 18px;color:#182535}}img{{width:100%;height:auto}}{REPORT_STYLE}</style>
<h1>{TITLE}</h1><p>{dataset} · {MODES[spec['mode']]}</p>
<p>比较组 {len(spec['comparison'])} 个样本相对参考组 {len(spec['reference'])} 个样本。{numbers}</p><p>{details}</p>
{figure}
{diagnostic_section}
{enrichment_section}
<p>复跑包保留选定的矩阵、分组、统计表、源样本表、图和运行记录。</p><h2>方法与数据来源</h2><ul>{links}</ul></html>'''
    (directory / "report.html").write_text(report, encoding="utf-8")
    progress(93, "正在打包复跑材料。")
    files = [name for name in OUTPUTS if name != "study.zip"] + ["matrix.tsv", "sample-qc.csv", "source-samples.tsv", "geo-run.json"]
    if is_raw:
        files += ["sample-qc.png", "qc-run.json", "de-run.json", *enrichment_files]
    files.extend(diagnostic_files)
    with ZipFile(directory / "study.zip", "w", compression=ZIP_DEFLATED) as archive:
        for name in files:
            archive.write(directory / name, name)
    return list(OUTPUTS)
