"""Scientific scope shared by the workbench and MCP. No numerical confidence scores."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Method:
    role: str
    unit: str
    boundary: str


ROLES = {
    "primary": "优先方法",
    "descriptive": "描述与质控",
    "processing": "数据处理",
    "exploratory": "探索性分析",
    "benchmark": "固定案例验证",
    "coordination": "任务管理",
}

# Deliberately small. A new workflow cannot enter the shortlist through a naming convention.
PRIMARY = {
    "bulk-rnaseq-de": {
        "source": "https://doi.org/10.1093/bioinformatics/btad547",
        "validation": "合成计数的独立、配对、批次及配对加批次设计与 R DESeq2 对照。",
        "checks": ("check_deseq2_reference.py",),
        "modes": ("bulk-tsv",),
    },
    "human-singlecell-pseudobulk": {
        "source": "https://doi.org/10.1038/s41467-021-25960-2",
        "validation": "GSE96583 配对样本回归检查，底层计数模型另与 R DESeq2 对照。",
        "checks": ("check_pseudobulk_benchmark.py", "check_deseq2_reference.py"),
        "modes": ("h5ad",),
    },
    "survival-overview": {
        "source": "https://doi.org/10.1080/01621459.1958.10501452",
        "validation": "公开随访数据与 R survival 对照曲线、逐点区间和总体 log-rank 检验。",
        "checks": ("check_survival_benchmark.py",),
        "modes": ("follow-up-tables",),
    },
}

METHODS = {
    "bulk-rnaseq-de": Method("primary", "独立生物学样本或完整配对", "仅比较两组原始整数计数。核对重复、配对和批次，技术重复不能充当独立样本。"),
    "human-singlecell-pseudobulk": Method("primary", "独立样本或供体配对", "对事先指定的细胞群按样本汇总。细胞数不能代替供体数，重复取样需明确配对。"),
    "survival-overview": Method("primary", "独立随访个体", "共同起点、右删失、组内独立删失。限未调整的总体比较，不能估计校正后的治疗效应。"),

    "human-singlecell-clustering": Method("exploratory", "细胞与聚类", "PBMC 注释需对照原候选、近邻和稀有标记。待查不等于误判，孤立细胞可能缺乏支持。不能排除双细胞。"),
    "human-spatial-expression": Method("exploratory", "单切片内的点位", "Moran’s I 按切片筛查。全切片与指定基因的置换复核分别做 BH 校正。两者使用同一批点位。"),
    "human-spatial-region-comparison": Method("exploratory", "同一供体内的区域配对", "供体映射缺失或有效配对不足时仅汇总。组织组成差异可能解释表达变化。"),
    "human-pathway-enrichment": Method("exploratory", "受检基因和预定义基因集", "ORA 需完整受检背景，预排序 GSEA 需有方向的完整排序。富集本身不能证明通路激活。"),
    "human-proteomics-differential": Method("exploratory", "独立样本或完整配对", "先检查缺失机制与批次，预先选定主检验。BH 供筛查，严格结果见 protein-holm.csv。limma 主分析仅用完整蛋白，Holm 门槛 2.5%。不得按较小 P 值拼接。"),
    "metabolomics-peak-differential": Method("exploratory", "独立生物学样本", "仅支持两组非配对比较，需先核实漂移、缺失与批次。差异峰不能直接命名为已鉴定代谢物。"),
    "microbiome-community-overview": Method("exploratory", "独立样本", "仅可交换的样本适用全局置换。组内离散度差异也会影响结果，不能据此指认差异物种。"),
    "transcriptome-proteome-overview": Method("exploratory", "两组学中匹配的同一样本", "秩相关按共有观测计算。固定阈值筛选不能证明显著性、调控方向或机制。"),
    "target-gene-coexpression": Method("exploratory", "具有共同观测的样本", "按秩相关筛选候选基因。没有独立验证或多重检验支持时，不作显著性或因果判断。"),
    "bulk-atac-differential": Method("exploratory", "独立样本或配对样本", "核对共识峰的构建、批次及重复。差异可及性不等同于靶基因表达变化。"),
    "human-hsp90-ligand-docking": Method("exploratory", "同一受体口袋内的预测构象", "仅限支持的人源 Hsp90α 结构。预测得分不能作为实测亲和力或药效证据。"),
    "hsp90-structure-case": Method("benchmark", "单一公开共晶结构", "2XHT 只验证已知案例的构象复现。单例表现不能外推到新配体或其他靶点。"),
    "protein-ligand-docking-benchmark": Method("benchmark", "四个公开蛋白-小分子共晶结构", "只评估 2XHT、1IEP、1HSG、1M17 的刚性受体重对接姿势复现。2 Å RMSD 是预先登记的姿势判据，不能外推到亲和力、未见配体或跨对接。"),

    "trajectory-geometry": Method("descriptive", "同一轨迹的连续帧", "相邻帧可能相关。几何变化本身不能证明动力学收敛或结合稳定性。"),
    "expression-matrix-qc": Method("descriptive", "样本列", "检查文库规模、零值和相似性，不能根据相关图直接删除样本。"),
    "scientific-table-plot": Method("descriptive", "表中原始观测", "仅显示用户提供的数值，作图不产生统计检验。"),
    "geo-study-report": Method("descriptive", "所选 GEO 样本", "处理后矩阵仅作概览。原始计数比较需另核对分组、独立重复和批次。"),
    "human-singlecell-qc": Method("descriptive", "样本内的细胞", "UMAP 供展示局部邻域，不能用二维距离推断发育顺序或组间效应。"),
    "human-spatial-qc": Method("descriptive", "切片内点位", "核对组织边界与空间覆盖。相邻点位不能当作独立供体。"),
    "human-proteomics-qc": Method("descriptive", "样本中的蛋白测量", "相关矩阵使用共有观测，PCA 依赖完整特征。两者可能覆盖不同蛋白。"),
    "metabolomics-peak-qc": Method("descriptive", "批次内进样", "混合 QC 用于检查测量稳定性，重复进样不能充当生物学重复。"),
    "human-methylation-qc": Method("descriptive", "样本与探针", "仅汇总 β 值、缺失和检测质量，不能推断差异甲基化。"),
    "bulk-splicing-qc": Method("descriptive", "样本中的剪接事件", "仅比较共同可用事件的覆盖与 PSI，不能当作差异剪接检验。"),
    "human-scatac-qc": Method("descriptive", "文库中的细胞", "筛查阈值依赖文库与实验设计。缺失的 TSS 富集值不能当成零。"),
    "human-vcf-overview": Method("descriptive", "VCF 记录", "按文件记录汇总，不能给出致病性、遗传风险或临床诊断。"),
    "human-gwas-overview": Method("descriptive", "已报告的关联检验", "只展示输入的 P 值。关联信号不能指认致因变异。"),
    "human-cnv-overview": Method("descriptive", "样本内拷贝数分段", "分段阈值用于汇总。未经纯度和倍性建模不能解释为绝对拷贝数。"),
    "fastq-read-qc": Method("descriptive", "读段与碱基", "质量和长度统计不能排除污染、偏倚或样本错配。"),
    "bam-coverage-qc": Method("descriptive", "参考序列的碱基位置", "平均覆盖不能保证每个目标位点都可检出。"),
    "genomic-interval-overlap": Method("descriptive", "基因组区间与碱基", "明确同一参考版本和坐标体系。重叠比例本身不提供富集检验。"),

    "geo-expression-import": Method("processing", "GEO 样本与平台", "保留来源尺度，导入的表达矩阵未必是原始计数。"),
    "human-gene-annotation": Method("processing", "输入标识符", "保留一对多匹配及未匹配项，不能把匹配行数当作唯一基因数。"),
    "human-peak-annotation": Method("processing", "参考坐标中的峰", "最近转录起始位点仅作位置注释，不能确定调控靶基因。"),
    "fastq-read-cleaning": Method("processing", "读段或读对", "按文库核对接头和筛选条件，清洗后保留率不能证明样本质量。"),
    "short-read-alignment": Method("processing", "DNA 短读段或读对", "仅用于匹配的参考版本，不适用于跨剪接位点的 RNA 比对。"),
    "germline-small-variants": Method("processing", "单个样本的常染色体位点", "限二倍体胚系小变异候选。结果不能用于临床诊断。"),
    "bulk-rnaseq-gene-counts": Method("processing", "单样本文库", "核对参考与注释版本、链方向和计数单位。单个文库不能支持组间推断。"),
    "bulk-rnaseq-count-matrix": Method("processing", "样本列和基因行", "同一供体的重复建库不能直接计作独立生物学重复。"),
    "chipseq-narrow-peaks": Method("processing", "ChIP 文库与 Input 对照", "限窄峰。单组结果不能代替跨生物学重复的一致性评估。"),
    "bulk-atac-narrow-peaks": Method("processing", "单个双端文库", "仅汇总该文库峰和 FRiP，不能据此推断条件间差异。"),
    "bulk-atac-consensus": Method("processing", "样本与共识区间", "共识支持数受峰定义和深度影响，不能当作统计显著性。"),
    "sequencing-manifest-batch": Method("coordination", "样本清单中的任务", "只管理执行和重试。提交成功不等于分析通过质控。"),
}


def guidance(workflow, mode=None):
    method = METHODS[workflow]
    role, boundary = method.role, method.boundary
    if mode == "demo":
        role = "demo"
        boundary = "仅供教学或流程验证。" + boundary
    elif workflow in PRIMARY and mode is not None and mode not in PRIMARY[workflow]["modes"]:
        role = "exploratory"
        if workflow == "human-singlecell-pseudobulk" and mode == "cluster-job":
            boundary = "同一数据中先选群再检验，结果限探索性解释，需独立样本验证。"
    info = {"role": role, "label": "教学演示" if role == "demo" else ROLES[role],
            "unit": method.unit, "boundary": boundary}
    if workflow in PRIMARY:
        evidence = PRIMARY[workflow]
        info.update(source=evidence["source"], validation=evidence["validation"],
                    primary_modes=list(evidence["modes"]))
    return info
