"""Two-condition differential expression on sample-level sums of single-cell counts."""

import csv
from hashlib import sha256
from html import escape
from io import StringIO
import re
import socket
from zipfile import ZIP_DEFLATED, ZipFile

if __package__:
    from . import differential, singlecell
    from .gene_annotation import SYMBOL
    from .public_source import write_record
    from .singlecell_input import COLUMN, MAX_UPLOAD_BYTES, SingleCellError, read_h5ad
else:
    import differential
    import singlecell
    from gene_annotation import SYMBOL
    from public_source import write_record
    from singlecell_input import COLUMN, MAX_UPLOAD_BYTES, SingleCellError, read_h5ad


WORKFLOW_ID = "human-singlecell-pseudobulk"
TITLE = "单细胞 RNA 伪批量差异表达"
DEFAULT_REQUEST = "演示按供体配对的单细胞伪批量差异表达"
INPUT_NAME = singlecell.INPUT_NAME
GROUPS_NAME = "input-groups.tsv"
CLUSTERS_NAME = "input-clusters.csv"
MAX_GROUP_BYTES = differential.MAX_GROUP_BYTES
MAX_CLUSTER_BYTES = 4 * 1024 * 1024
DEFAULT_MIN_CELLS = 20
OUTPUTS = (*differential.OUTPUTS, "pseudobulk.zip")
METHOD = "在指定细胞类型或聚类内，按样本求和原始计数，再用 PyDESeq2 做两组 Wald 检验。"
LIMITS = "以独立生物学样本或完整配对为重复单位。低细胞数样本在拟合前排除，模型需要足够的重复。"
POPULATION = re.compile(r"[^\W_][\w .()+/\-]{0,95}")
SOURCES = {"Squair 等单细胞差异表达评估": "https://doi.org/10.1038/s41467-021-25960-2",
           "muscat 多样本设计": "https://doi.org/10.1038/s41467-020-19894-4"}
DEMO_SAMPLES = tuple(f"{group}{idx}" for group in ("C", "T") for idx in range(1, 5))
DEMO = {"cell_type": "B cell", "min_cells": DEFAULT_MIN_CELLS, "comparison": "treated", "reference": "control"}
SAMPLE_FIELDS = ("sample_id", "group", "pair_id", "batch", "target_cells_before_qc", "target_cells",
                 "total_counts", "status")


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "PyDESeq2", "input_modes": ["demo", "h5ad", "cluster-job"],
             "outputs": list(OUTPUTS), "description": METHOD}]


def require_analysis_dependencies():
    differential.require_analysis_dependencies()
    try:
        import h5py
    except (ImportError, OSError) as error:
        raise SingleCellError('计算主机缺少 H5AD 读取依赖。请安装 ".[singlecell,bulk]"。') from error


def _settings(qc, options, *, cluster_job=False):
    allowed = {"cell_type", "population_column", "comparison", "reference", "min_cells"}
    if not isinstance(options, dict) or not options.keys() <= allowed:
        raise SingleCellError("伪批量设置无效。")
    target, field = options.get("cell_type"), options.get("population_column")
    if not isinstance(target, str) or not POPULATION.fullmatch(target):
        raise SingleCellError("请提供有效的细胞类型名称或已完成任务中的群编号。")
    if cluster_job:
        if field is not None or not re.fullmatch(r"C[0-9]{2,5}", target):
            raise SingleCellError("引用聚类任务时请填写群编号，如 C01。")
    elif not isinstance(field, str) or not COLUMN.fullmatch(field):
        raise SingleCellError("请填写 obs 中的细胞类型列。")
    minimum = options.get("min_cells", DEFAULT_MIN_CELLS)
    if type(minimum) is not int or not 1 <= minimum <= 10000:
        raise SingleCellError("每个样本的最低目标细胞数须为 1 至 10,000。")
    return {"qc": qc, "cell_type": target, "population_column": field, "min_cells": minimum,
            "comparison": options.get("comparison"), "reference": options.get("reference")}


def prepare_plan(request, *, upload=None, groups=None, options=None, cluster_source=None):
    if upload is None:
        if groups is not None or options is not None or cluster_source is not None:
            raise SingleCellError("请提供 H5AD 或已完成的聚类任务，以及样本分组。")
        settings = {**DEMO, "qc": {**singlecell.DEMO, "max_mt_percent": None}, "population_column": None}
        mode = "demo"
        groups = demo_groups()
    else:
        if not isinstance(options, dict):
            raise SingleCellError("请确认计数位置、样本列、细胞类型与比较方向。")
        qc = singlecell.prepare_settings(upload, {key: value for key, value in options.items() if key in singlecell.DEFAULTS})
        settings = _settings(qc, {key: value for key, value in options.items() if key not in singlecell.DEFAULTS},
                             cluster_job=cluster_source is not None)
        mode = "cluster-job" if cluster_source is not None else "h5ad"
    mapping, factors = differential.read_sample_groups(groups, settings["comparison"], settings["reference"])
    if not 6 <= len(mapping) <= 20:
        raise SingleCellError("分组表须包含 6 至 20 个生物学样本。")
    _, contrast, design = differential.sample_design(sorted(mapping), mapping, factors, settings["comparison"], settings["reference"])
    label = "合成教学数据" if mode == "demo" else settings["cell_type"]
    return {"id": WORKFLOW_ID, "title": TITLE, "request": request, "engine": "PyDESeq2", "input_mode": mode,
            "input_summary": f"{label} · {contrast['comparison']} / {contrast['reference']} · {design.summary['formula']}"
                             f" · 每样本至少 {settings['min_cells']} 个目标细胞",
            "settings": settings, "contrast": contrast, "design": design.summary,
            "method": METHOD, "limitations": LIMITS, "compute": "计算主机 CPU", "outputs": list(OUTPUTS)}


def demo_groups():
    rows = ["sample_id\tgroup\tpair_id"]
    rows.extend(f"{sample}\t{'control' if sample.startswith('C') else 'treated'}\tD{sample[1:]}" for sample in DEMO_SAMPLES)
    return ("\n".join(rows) + "\n").encode()


def demo_data():
    import numpy as np
    from scipy.sparse import csr_matrix

    rng = np.random.default_rng(73)
    genes = np.array([f"ENSG{idx:011d}" for idx in range(1, 101)])
    design = rng.uniform(1, 5, (4, len(genes)))
    cells, samples, types = [], [], []
    for idx, sample in enumerate(DEMO_SAMPLES):
        mean = design[idx % 4].copy()
        if idx >= 4:
            mean[:10] *= 5
            mean[10:20] *= .2
        cells.append(rng.poisson(mean, size=(28, len(genes))))
        samples.extend([sample] * 28)
        types.extend(["B cell"] * 24 + ["T cell"] * 4)
    return (csr_matrix(np.vstack(cells), dtype=float), np.asarray(samples), np.zeros(len(genes), dtype=bool),
            genes, genes, np.asarray(types))


def _read(path, limit):
    with path.open("rb") as stream:
        return stream.read(limit + 1)


def _cluster_mask(raw, samples, label):
    import numpy as np

    try:
        rows = list(csv.DictReader(StringIO(raw.decode("utf-8"), newline=""), strict=True))
        if len(rows) != len(samples):
            raise ValueError("Rows do not match")
        keep = []
        for idx, (row, sample) in enumerate(zip(rows, samples), 1):
            if row["cell_index"] != str(idx) or row["sample_id"] != sample:
                raise ValueError("Source rows do not match")
            keep.append(row["retained"] == "1" and row["cluster"] == label)
    except (KeyError, ValueError, csv.Error) as error:
        raise SingleCellError("源聚类表与 H5AD 的行序不一致。") from error
    if not any(keep):
        raise SingleCellError("源聚类任务中找不到所选群。")
    return np.asarray(keep)


def _aggregate(counts, samples, target, retained, mapping, factors, minimum):
    import numpy as np

    if not set(mapping) <= set(samples):
        raise SingleCellError("分组表中有样本编号在 H5AD 的样本列中找不到。")
    sums, coverage = {}, []
    for sample, metadata in sorted(mapping.items()):
        before = target & (samples == sample)
        keep = before & retained
        profiles = np.asarray(counts[keep].sum(axis=0)).ravel().astype(np.int64)
        n = int(keep.sum())
        coverage.append([sample, metadata["group"], metadata.get("pair_id"), metadata.get("batch"),
                         int(before.sum()), n, int(profiles.sum()), "included" if n >= minimum else "low_cells"])
        sums[sample] = profiles
    if "pair_id" in factors:
        dropped = {row[2] for row in coverage if row[-1] == "low_cells"}
        for row in coverage:
            if row[2] in dropped and row[-1] == "included":
                row[-1] = "paired_sample_excluded"
    return sums, coverage


def validate_gene_ids(genes):
    genes = [str(gene) for gene in genes]
    keys = [gene.split(".")[0] if differential.HUMAN_GENE.fullmatch(gene) else gene.upper() for gene in genes]
    if any(not SYMBOL.fullmatch(gene) for gene in genes) or len(set(keys)) != len(genes):
        raise SingleCellError("var 索引须使用唯一的人类基因编号或基因符号。同一 Ensembl 基因的多版本须先合并。")
    return genes


def run_analysis(directory, mode, progress, *, settings, parent=None):
    import numpy as np

    progress(7, "正在读取原始计数、目标细胞和样本分组。")
    hashes = {}
    if mode == "demo":
        counts, samples, mt, genes, _, cell_types = demo_data()
        raw_groups = demo_groups()
        target = cell_types == settings["cell_type"]
    else:
        path = directory / INPUT_NAME
        raw_groups = _read(directory / GROUPS_NAME, MAX_GROUP_BYTES)
        hashes["h5ad"] = sha256(_read(path, MAX_UPLOAD_BYTES)).hexdigest()
        if mode == "cluster-job":
            counts, samples, mt, genes, _ = read_h5ad(path, settings["qc"], with_genes=True)
            memberships = _read(directory / CLUSTERS_NAME, MAX_CLUSTER_BYTES)
            hashes["cell_clusters"] = sha256(memberships).hexdigest()
            target = _cluster_mask(memberships, samples, settings["cell_type"])
        else:
            counts, samples, mt, genes, _, cell_types = read_h5ad(
                path, settings["qc"], population_column=settings["population_column"])
            target = cell_types == settings["cell_type"]
    genes = validate_gene_ids(genes)
    if not target.any():
        raise SingleCellError("未找到指定细胞类型。请检查 obs 列和类型名称。")
    comparison, reference = settings["comparison"], settings["reference"]
    mapping, factors = differential.read_sample_groups(raw_groups, comparison, reference)
    qc = singlecell.qc_metrics(counts, mt, settings["qc"])
    retained = ~np.logical_or.reduce(list(qc[3].values()))
    profiles, coverage = _aggregate(counts, samples, target, retained, mapping, factors, settings["min_cells"])
    included = [row[0] for row in coverage if row[-1] == "included"]
    singlecell.write_table(directory / "pseudobulk-samples.csv", SAMPLE_FIELDS, coverage)
    try:
        groups, contrast, design = differential.sample_design(included, {sample: mapping[sample] for sample in included},
                                                             factors, comparison, reference)
    except differential.DifferentialError as error:
        raise differential.DifferentialError(f"过滤后保留 {len(included)}/{len(mapping)} 个样本，无法拟合。{error}") from error
    matrix = np.column_stack([profiles[sample] for sample in included])
    with (directory / "pseudobulk-counts.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["feature_id", *included])
        writer.writerows((gene, *row) for gene, row in zip(genes, matrix))
    with (directory / "groups.tsv").open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample_id", "group", *factors])
        writer.writerows([sample, mapping[sample]["group"], *(mapping[sample][field] for field in factors)]
                         for sample in included)
    progress(22, "正在按生物学样本拟合伪批量差异表达。")
    result = differential.fit_inputs(directory, differential.Inputs(included, genes, matrix, groups, contrast, design),
                                     progress, bulk=False)
    used_cells = sum(row[5] for row in coverage if row[-1] == "included")
    id_label = "聚类群" if mode == "cluster-job" else "细胞类型"
    links = " · ".join(f'<a href="{url}">{title}</a>' for title, url in SOURCES.items())
    context = (f"<p>目标{id_label} <strong>{escape(settings['cell_type'])}</strong>。"
               f"纳入 {len(included)}/{len(mapping)} 个样本，共 {used_cells} 个细胞。最低细胞数为 {settings['min_cells']}。</p>"
               f"<p>在每个生物学样本内对原始计数求和。逐样本表记录纳入和排除原因。{links}</p>")
    if mode == "cluster-job":
        context += "<p>本次使用同一批细胞的聚类结果选择分析群体。组间差异仅作探索，需在独立样本中验证。</p>"
    differential.render_report(directory, contrast, result["summary"], result["model"], title=TITLE, context=context)
    hashes["groups"] = sha256(raw_groups).hexdigest()
    write_record(directory, {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(),
                             **result, "aggregation": {"target": settings["cell_type"], "population_column": settings["population_column"],
                             "min_cells": settings["min_cells"], "source_job_id": parent, "samples_provided": len(mapping),
                             "samples_excluded": len(mapping) - len(included), "cells_used": used_cells, "qc": settings["qc"]},
                             "source_sha256": hashes, "citations": SOURCES})
    with ZipFile(directory / "pseudobulk.zip", "w", compression=ZIP_DEFLATED) as archive:
        for name in (*differential.OUTPUTS, "pseudobulk-samples.csv", "pseudobulk-counts.tsv", "groups.tsv"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
