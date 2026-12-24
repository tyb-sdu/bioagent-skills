"""Standalone human GO and Reactome over-representation and preranked GSEA."""

import base64
from collections import Counter
import csv
from hashlib import sha256
from html import escape
from importlib.metadata import version
from io import StringIO
from itertools import chain
import math
import socket
from textwrap import shorten
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from .figure_export import REPORT_STYLE, save_figure
    from . import gene_annotation, study_enrichment as reference
    from .public_source import SourceError, download, write_record
else:
    from figure_export import REPORT_STYLE, save_figure
    import gene_annotation
    import study_enrichment as reference
    from public_source import SourceError, download, write_record


WORKFLOW_ID = "human-pathway-enrichment"
TITLE = "人类通路富集分析"
DEFAULT_REQUEST = "演示 GO 生物过程与 Reactome 通路富集"
OUTPUTS = ("report.html", "plot.png", "enrichment.csv", "pathways.zip", "run.json")
INPUT_NAME = "pathways-input.tsv"
MAX_TABLE_BYTES = 12 * 1024 * 1024
MAX_MCP_BYTES = 512 * 1024
MAX_GENES = 30_000
PERMUTATIONS, SEED = 1000, 54
METHODS = {"ora": "通路过度富集（ORA）", "prerank": "预排序 GSEA"}
GO_BRANCHES = ("GO BP", "GO MF", "GO CC")
COLLECTION_CHOICES = {"both": (*GO_BRANCHES, "Reactome"), "go": GO_BRANCHES, "reactome": ("Reactome",),
                      "go_bp": ("GO BP",), "go_mf": ("GO MF",), "go_cc": ("GO CC",)}
COLLECTION_NAMES = {"both": "GO 与 Reactome", "go": "GO（BP、MF、CC）", "reactome": "Reactome",
                    "go_bp": "GO 生物过程", "go_mf": "GO 分子功能", "go_cc": "GO 细胞组分"}
GMT_COLLECTIONS = {**reference.SOURCE_COLLECTIONS, "GOMF": ("GO MF", reference.GO),
                   "GOCC": ("GO CC", reference.GO)}
GMT_URL = reference.SOURCE_URL.replace("_GOBP_", "_GO_")
GMT_SHA256 = "30049d706f9a74ccebca534810761f1dbbcf22508dff27678d96fd1adca6dd9e"
GENE_COLUMNS = ("gene_id", "feature_id", "entrez_id", "gene_symbol", "gene")
MISSING = {"", "NA", "NAN", "NULL", "NONE"}
LIMITS = "人类 Entrez、Ensembl 基因编号或 HGNC 现行符号。使用固定基因集快照，上传的表格在计算主机处理。"
SOURCES = {**reference.SOURCES, "GSEA 方法论文": "https://doi.org/10.1073/pnas.0506580102",
           "GSEApy": "https://doi.org/10.1093/bioinformatics/btac757"}
RANK_FIELDS = ("collection", "term_id", "term_name", "matched_genes", "es", "nes", "nominal_pvalue", "fdr_qvalue",
               "leading_edge_entrez_ids")
DEMO_IDS = tuple(str(990001 + index) for index in range(80))
DEMO_TERMS = {
    "GO BP": (("GO:9000001", "Synthetic upper set", frozenset(DEMO_IDS[:12])),
              ("GO:9000002", "Synthetic middle set", frozenset(DEMO_IDS[12:-12])),
              ("GO:9000003", "Synthetic lower set", frozenset(DEMO_IDS[-12:]))),
    "GO MF": (("GO:9000004", "Synthetic upper function", frozenset(DEMO_IDS[:12])),
              ("GO:9000005", "Synthetic middle function", frozenset(DEMO_IDS[12:-12])),
              ("GO:9000006", "Synthetic lower function", frozenset(DEMO_IDS[-12:]))),
    "GO CC": (("GO:9000007", "Synthetic upper component", frozenset(DEMO_IDS[:12])),
              ("GO:9000008", "Synthetic middle component", frozenset(DEMO_IDS[12:-12])),
              ("GO:9000009", "Synthetic lower component", frozenset(DEMO_IDS[-12:]))),
    "Reactome": (("R-HSA-990001", "Synthetic upper pathway", frozenset(DEMO_IDS[:15])),
                 ("R-HSA-990002", "Synthetic middle pathway", frozenset(DEMO_IDS[15:-15])),
                 ("R-HSA-990003", "Synthetic lower pathway", frozenset(DEMO_IDS[-15:]))),
}


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "SciPy / GSEApy", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "differential-table", "ranked-table"],
             "description": "对人类全量差异表做方向分开的 ORA，或对人类排序表做预排序 GSEA。"}]


def require_analysis_dependencies():
    try:
        import gseapy
        import matplotlib
        from scipy.stats import false_discovery_control, hypergeom
    except (ImportError, OSError) as error:
        raise SourceError('计算主机缺少富集依赖。请在分析环境中安装 ".[pathways]"。') from error


def _options(options):
    if not isinstance(options, dict) or not options.keys() <= {"analysis", "collection", "gene_fdr", "min_abs_log2fc"}:
        raise SourceError("通路富集设置无效。")
    mode, collection = options.get("analysis", "ora"), options.get("collection", "both")
    if not isinstance(mode, str) or mode not in METHODS or not isinstance(collection, str) or collection not in COLLECTION_CHOICES:
        raise SourceError("请选择 ORA 或预排序 GSEA，以及要检验的 GO 或 Reactome 基因集。")
    result = {"analysis": mode, "collection": collection}
    if mode == "ora":
        fdr, effect = options.get("gene_fdr", .05), options.get("min_abs_log2fc", 0)
        if type(fdr) not in (float, int) or not 0 < fdr <= 1 or type(effect) not in (float, int) or not 0 <= effect <= 100:
            raise SourceError("基因 FDR 阈值须大于 0 且不超过 1，最小绝对 log₂ 倍数变化须为 0 至 100。")
        result.update(gene_fdr=fdr, min_abs_log2fc=effect)
    elif "gene_fdr" in options or "min_abs_log2fc" in options:
        raise SourceError("预排序 GSEA 使用完整排序表，请省略差异基因阈值。")
    return result


def _source(raw, mode):
    if not isinstance(raw, bytes) or not 0 < len(raw) <= MAX_TABLE_BYTES:
        raise SourceError("请选择不超过 12 MiB 的非空 CSV、TSV 或 RNK。")
    try:
        stream = StringIO(raw.decode("utf-8-sig"), newline="")
        header_text = stream.readline()
        stream.seek(0)
        rows = csv.reader(stream, delimiter="\t" if "\t" in header_text else ",", strict=True)
        first = [name.strip() for name in next(rows, [])]
    except (UnicodeError, csv.Error) as error:
        raise SourceError("请检查文件分隔符和 UTF-8 编码。") from error
    gene = next((name for name in GENE_COLUMNS if name in first), None)
    if gene is None:
        if mode == "prerank" and len(first) == 2 and "\t" in header_text:
            return 2, (0, 1), chain((first,), rows), 1
        raise SourceError("表头需要 gene_id、feature_id、entrez_id、gene_symbol 或 gene。")
    if len(set(first)) != len(first):
        raise SourceError("表头的列名须唯一。")
    required = (("padj", "adj.P.Val"), ("log2FoldChange", "logFC")) if mode == "ora" else (
        ("score", "stat", "log2FoldChange", "logFC"),)
    columns = [next((name for name in choices if name in first), None) for choices in required]
    if None in columns:
        raise SourceError("ORA 需要 padj 和 log2FoldChange。GSEA 需要 score、stat 或有方向的 log₂ 倍数变化。")
    return len(first), tuple(first.index(name) for name in (gene, *columns)), rows, 2


def prepare_plan(request, *, table=None, options=None):
    demo = table is None
    settings = _options({} if options is None else options)
    mode, collection = settings["analysis"], settings["collection"]
    if not demo:
        _source(table, mode)
    label = COLLECTION_NAMES[collection]
    detail = f" · 基因 FDR ≤ {settings['gene_fdr']:g} · |log₂FC| ≥ {settings['min_abs_log2fc']:g}" if mode == "ora" else ""
    return {"id": WORKFLOW_ID, "title": TITLE, "request": request, "engine": "SciPy" if mode == "ora" else "GSEApy",
            "input_mode": "demo" if demo else ("differential-table" if mode == "ora" else "ranked-table"),
            "input_summary": f"{'合成教学表' if demo else '用户表格'} · {label}{detail}",
            "method": METHODS[mode], "limitations": LIMITS, "compute": "计算主机 CPU", "settings": settings, "outputs": list(OUTPUTS)}


def _identifier(value, line):
    if reference.ENTREZ.fullmatch(value):
        return "entrez", value
    ensembl = gene_annotation.IDENTIFIER.fullmatch(value)
    if ensembl:
        return "ensembl_gene_id", ensembl[1]
    if not value.startswith("ENSG") and gene_annotation.SYMBOL.fullmatch(value):
        return "symbol", value.upper()
    raise SourceError(f"第 {line} 行的基因编号无效，请使用人类 Entrez、ENSG 或 HGNC 现行符号。")


def _number(token, line):
    token = token.strip()
    if token.upper() in MISSING:
        return None
    try:
        value = float(token) if len(token) <= 48 else math.nan
    except ValueError:
        value = math.nan
    if not math.isfinite(value) or abs(value) > 1e100:
        raise SourceError(f"第 {line} 行含无效数值。缺失值请使用空白或 NA。")
    return value


def _parse(raw, mode):
    width, indices, rows, first_line = _source(raw, mode)
    genes, seen = [], set()
    try:
        for line, row in enumerate(rows, first_line):
            if len(row) != width or len(genes) >= MAX_GENES:
                raise SourceError(f"第 {line} 行列数不符，或基因行数超过 {MAX_GENES:,}。")
            original = row[indices[0]].strip()
            key = _identifier(original, line)
            if key in seen:
                raise SourceError(f"第 {line} 行的基因编号重复。每个基因只保留一行。")
            seen.add(key)
            values = tuple(_number(row[index], line) for index in indices[1:])
            if mode == "ora" and values[0] is not None and not 0 <= values[0] <= 1:
                raise SourceError(f"第 {line} 行的校正 p 值须介于 0 和 1。")
            genes.append((original, key, values))
    except csv.Error as error:
        raise SourceError("表格格式无效，请检查引号和分隔符。") from error
    if not genes:
        raise SourceError("表中没有基因。")
    return genes


def _mapping(genes):
    namespaces = ("ensembl_gene_id", "symbol")
    targets = {field: {key for _, (namespace, key), _ in genes if namespace == field} for field in namespaces}
    source = download(gene_annotation.HGNC_URL, gene_annotation.MAX_REFERENCE) if any(targets.values()) else None
    lookup = {field: gene_annotation.read_reference(source, targets[field], match_field=field)
              for field in namespaces if targets[field]}
    mapped, audit = {}, []
    for original, (namespace, key), values in genes:
        status, entrez = "mapped", key
        if namespace != "entrez":
            hits = lookup[namespace].get(key, ())
            if len(hits) > 1:
                status, entrez = "ambiguous_id", ""
            else:
                entrez = next(iter(hits))[2] if hits else ""
                if not reference.ENTREZ.fullmatch(entrez):
                    status, entrez = "unmapped_id", ""
        if entrez:
            if entrez in mapped:
                raise SourceError(f"多行映射为同一个 Entrez ID（{entrez}）。请保留一个基因对应的一行。")
            mapped[entrez] = values
            if any(value is None for value in values):
                status = "missing_statistic"
        audit.append((original, entrez, status))
    if source is None:
        return mapped, audit, None
    return mapped, audit, {"release": gene_annotation.SNAPSHOT, "url": gene_annotation.HGNC_URL,
                           "sha256": sha256(source).hexdigest()}


def _demo_table(mode):
    if mode == "ora":
        header = "gene_id\tpadj\tlog2FoldChange\n"
        records = ((gene, .01 if i < 12 or i >= 68 else .9, 2 if i < 40 else -2) for i, gene in enumerate(DEMO_IDS))
    else:
        header = "gene_id\tscore\n"
        records = ((gene, 40 - i) for i, gene in enumerate(DEMO_IDS))
    return (header + "".join("\t".join(map(str, row)) + "\n" for row in records)).encode()


def load_pathway_reference():
    content = download(GMT_URL, 16 * 1024 * 1024)
    digest = sha256(content).hexdigest()
    if digest != GMT_SHA256:
        raise SourceError("固定版本的人类 GO 和 Reactome 基因集校验值不匹配。")
    return reference.parse_gmt(content, GMT_COLLECTIONS), digest


def _ora(directory, terms, genes, settings):
    selected = {}
    for gene, (fdr, effect) in genes.items():
        if fdr is None or effect is None:
            continue
        status = "not_significant"
        if fdr <= settings["gene_fdr"] and abs(effect) >= settings["min_abs_log2fc"] and effect != 0:
            status = "up" if effect > 0 else "down"
        selected[gene] = status
    rows, counts, backgrounds = reference.score_ora(terms, selected)
    reference.write_ora_tables(directory, rows, backgrounds, selected)
    return rows, {"eligible_genes": len(selected), "collections": counts, "foreground": dict(Counter(selected.values())),
                  "adjustment": "BH across selected collections and non-empty directions, including zero-hit terms"}


def _ranked(directory, terms, genes):
    import gseapy
    import pandas as pd

    ranking = sorted(((gene, value[0]) for gene, value in genes.items() if value[0] is not None),
                     key=lambda item: (-item[1], int(item[0])))
    frequencies = Counter(score for _, score in ranking)
    if len(frequencies) < 2:
        raise SourceError("预排序 GSEA 需要至少两个不同的有效排序分数。")
    with (directory / "ranking.tsv").open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("entrez_id", "score"))
        writer.writerows(ranking)
    weights = dict(ranking)
    metadata, gene_sets = {}, {}
    for collection, entries in terms.items():
        for term, name, members in entries:
            overlap = members & weights.keys()
            if reference.MIN_SIZE <= len(overlap) <= reference.MAX_SIZE and len(overlap) < len(weights) and any(weights[g] for g in overlap):
                metadata[term] = (collection, name)
                gene_sets[term] = sorted(overlap, key=int)
    rows = []
    if gene_sets:
        ranks = pd.Series([score for _, score in ranking], index=[gene for gene, _ in ranking], dtype=float)
        output = gseapy.prerank(ranks, gene_sets=gene_sets, min_size=reference.MIN_SIZE, max_size=reference.MAX_SIZE,
                               permutation_num=PERMUTATIONS, weight=1, ascending=None, threads=1, seed=SEED,
                               method="permutation", outdir=None, no_plot=True)
        for result in output.res2d.to_dict("records"):
            term = result["Term"]
            collection, name = metadata[term]
            values = [float(result[field]) for field in ("ES", "NES", "NOM p-val", "FDR q-val")]
            lead = str(result["Lead_genes"]).split(";")
            rows.append(dict(zip(RANK_FIELDS, (collection, term, name, len(gene_sets[term]),
                             *(value if math.isfinite(value) else None for value in values),
                             ";".join(gene for gene in lead if reference.ENTREZ.fullmatch(gene))))))
    rows.sort(key=lambda row: (row["fdr_qvalue"] if row["fdr_qvalue"] is not None else math.inf,
                               -abs(row["nes"] or 0), row["term_id"]))
    with (directory / "enrichment.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=RANK_FIELDS)
        writer.writeheader()
        for row in rows:
            name = row["term_name"]
            writer.writerow({**row, "term_name": "'" + name if name.startswith(("=", "+", "-", "@")) else name})
    return rows, {"eligible_genes": len(ranking), "tied_genes": sum(n for n in frequencies.values() if n > 1),
                  "ties": "numeric Entrez ID ascending among identical scores", "permutations": PERMUTATIONS,
                  "permutation_type": "gene set", "weight": 1, "seed": SEED,
                  "adjustment": "GSEA empirical FDR over the combined selected gene sets"}


def _plot(directory, rows, mode):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    is_ora = mode == "ora"
    selected = rows[:14] if is_ora else [row for row in rows if row["nes"] is not None][:14]
    figure = Figure(figsize=(10, max(3, 1.8 + .4 * len(selected))), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    if selected:
        labels = [f"{shorten(row['term_name'], width=50, placeholder='…')}\n{row['term_id']}" for row in selected]
        scores = ([-math.log10(max(row["fdr_bh"], 1e-300)) for row in selected] if is_ora else
                  [row["nes"] for row in selected])
        colors = ["#ae4b38" if (row["direction"] == "up" if is_ora else score >= 0) else "#276382"
                  for row, score in zip(selected, scores)]
        axis.barh(range(len(selected)), scores, color=colors)
        axis.set(yticks=range(len(selected)), yticklabels=labels, xlabel="−log₁₀(BH FDR)" if is_ora else "Normalized enrichment score")
        axis.invert_yaxis()
        axis.tick_params(axis="y", labelsize=8)
        axis.axvline(-math.log10(reference.TERM_FDR) if is_ora else 0, color="#666e75", linewidth=.8, linestyle="--")
        axis.grid(axis="x", alpha=.16)
        axis.set_axisbelow(True)
    else:
        axis.text(.5, .5, "No eligible pathway results", ha="center", va="center", transform=axis.transAxes)
        axis.set_axis_off()
    axis.set_title("Over-representation analysis" if is_ora else "Preranked GSEA")
    save_figure(figure, directory / "plot.png", directory / "figure.svg")


def _report(directory, record):
    png = base64.b64encode((directory / "plot.png").read_bytes()).decode()
    summary = record["summary"]
    mode = summary["analysis"]
    links = "".join(f'<li><a href="{url}">{escape(label)}</a></li>' for label, url in SOURCES.items())
    method = ("背景为有有效差异统计且在对应数据库中有注释的基因。上下调分开检验，全部有效检验合并做 BH 校正。"
              "图中橙色代表上调，蓝色代表下调。"
              if mode == "ora" else "按分数从高到低排序。正 NES 表示偏向列表顶部，负 NES 表示偏向底部。"
              "相同分数按数字 Entrez ID 排序。经验 p 值有置换精度限制，输出 0 可能表示置换次数内未观察到更极端的值。")
    if mode == "prerank":
        method += f" 有 {record['calculation']['tied_genes']} 个基因与其他基因分数相同。"
    heading = "合成教学基因集" if record["input_mode"] == "demo" else f"Bader Lab {reference.SNAPSHOT} 人类基因集"
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;max-width:980px;margin:30px auto;padding:0 16px;color:#18313e}}
img{{width:100%;height:auto}}{REPORT_STYLE}</style><h1>{TITLE}</h1><p>{METHODS[mode]} · {heading}</p>
<p>输入 {summary["input_genes"]} 个基因，映射 {summary["mapped_genes"]} 个，可分析 {summary["eligible_genes"]} 个。
共输出 {summary["terms_tested"]} 项检验，{summary["significant"]} 项 FDR ≤ 0.05。</p>
<p>{method} 图中最多展示 14 项结果，全部检验见 CSV。</p>
<img alt="根据显著性排序的富集结果" src="data:image/png;base64,{png}">
<p>结果包提供基因 ID 映射、分析背景或实际排序，以及基因集版本和输入校验值。</p>
<h2>方法参考</h2><ul>{links}</ul></html>''', encoding="utf-8")


def run_analysis(directory, input_mode, progress, *, settings):
    mode = settings["analysis"]
    demo = input_mode == "demo"
    progress(8, "正在读取基因表并检查标识符。")
    if demo:
        raw = _demo_table(mode)
    else:
        with (directory / INPUT_NAME).open("rb") as stream:
            raw = stream.read(MAX_TABLE_BYTES + 1)
    genes = _parse(raw, mode)
    mapped, audit, hgnc = _mapping(genes)
    with (directory / "gene-mapping.tsv").open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("input_id", "entrez_id", "status"))
        writer.writerows(audit)
    progress(27, "正在载入人类基因集。")
    available, digest = (DEMO_TERMS, None) if demo else load_pathway_reference()
    terms = {name: available[name] for name in COLLECTION_CHOICES[settings["collection"]]}
    progress(43, "正在执行富集检验。")
    rows, calculation = (_ora(directory, terms, mapped, settings) if mode == "ora" else _ranked(directory, terms, mapped))
    key = "fdr_bh" if mode == "ora" else "fdr_qvalue"
    summary = {"analysis": mode, "input_genes": len(genes), "mapped_genes": len(mapped),
               "eligible_genes": calculation["eligible_genes"], "terms_tested": len(rows),
               "significant": sum(row[key] is not None and row[key] <= reference.TERM_FDR for row in rows)}
    source = {"release": "synthetic"} if demo else {"release": reference.SNAPSHOT, "url": GMT_URL, "sha256": digest}
    record = {"workflow": WORKFLOW_ID, "input_mode": input_mode, "compute_host": socket.gethostname(), "summary": summary,
              "settings": settings, "calculation": calculation, "mapping": dict(Counter(row[-1] for row in audit)),
              "gene_sets": source, "gene_set_size": [reference.MIN_SIZE, reference.MAX_SIZE], "hgnc": hgnc,
              "input_sha256": sha256(raw).hexdigest(), "versions": {"scipy": version("scipy"), "gseapy": version("gseapy")},
              "citations": SOURCES}
    progress(80, "正在生成富集图和结果包。")
    _plot(directory, rows, mode)
    _report(directory, record)
    write_record(directory, record)
    extra = "enrichment-background.tsv" if mode == "ora" else "ranking.tsv"
    with ZipFile(directory / "pathways.zip", "w", compression=ZIP_DEFLATED) as archive:
        for filename in ("report.html", "plot.png", "figure.svg", "run.json", "enrichment.csv", "gene-mapping.tsv", extra):
            archive.write(directory / filename, filename)
    return list(OUTPUTS)
