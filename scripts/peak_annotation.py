"""Annotate human GRCh38 peak intervals with GENCODE transcript coordinates."""

import base64
from bisect import bisect_left
from collections import Counter, defaultdict
from contextlib import closing, nullcontext
import csv
from dataclasses import dataclass
import gzip
from hashlib import sha256
from importlib.metadata import version
from io import BytesIO
import re
import socket
from zipfile import ZIP_DEFLATED, ZipFile
from zlib import error as ZlibError

if __package__:
    from .plots import require_analysis_dependencies
    from .public_source import SourceError, download, write_record
else:
    from plots import require_analysis_dependencies
    from public_source import SourceError, download, write_record


WORKFLOW_ID = "human-peak-annotation"
TITLE = "人类表观组峰注释"
DEFAULT_REQUEST = "演示 ATAC-seq 与 ChIP-seq 峰注释"
INPUT_NAME = "input.bed"
ANNOTATIONS = "peak-annotations.tsv"
ARCHIVE = "peak-annotation.zip"
OUTPUTS = ("report.html", "plot.png", ANNOTATIONS, ARCHIVE, "run.json")
MAX_UPLOAD_BYTES, MAX_MCP_BYTES = 8 * 1024 * 1024, 512 * 1024
MAX_EXPANDED_BYTES = 32 * 1024 * 1024
MAX_REFERENCE_BYTES, MAX_REFERENCE_EXPANDED = 12 * 1024 * 1024, 128 * 1024 * 1024
MAX_LINE_BYTES, MAX_PEAKS = 128 * 1024, 200_000
PROMOTER_BP = 2000
REFERENCE = "UCSC GENCODE v47 Basic"
REFERENCE_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeBasicV47.txt.gz"
SOURCES = {
    "BED coordinate specification": "https://samtools.github.io/hts-specs/BEDv1.pdf",
    "UCSC GRCh38 chromosome sizes": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes",
    "GENCODE human release 47": "https://www.gencodegenes.org/human/release_47.html",
    "ChIPseeker peak annotation": "https://doi.org/10.1093/bioinformatics/btv145",
}
CHROM_SIZES = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555, "chr5": 181538259,
    "chr6": 170805979, "chr7": 159345973, "chr8": 145138636, "chr9": 138394717, "chr10": 133797422,
    "chr11": 135086622, "chr12": 133275309, "chr13": 114364328, "chr14": 107043718, "chr15": 101991189,
    "chr16": 90338345, "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167,
    "chr21": 46709983, "chr22": 50818468, "chrX": 156040895, "chrY": 57227415, "chrM": 16569,
}
CLASSES = ("promoter", "gene_body", "intergenic", "unannotated")
LABELS = ("Promoter", "Gene body", "Intergenic", "No reference")
DISTANCE_LABELS = ("0–2 kb", ">2–10 kb", ">10–50 kb", ">50 kb")
SUMMARY_FIELDS = ("peaks", "annotated", *CLASSES)
COLUMNS = ("peak_id", "chromosome", "start_0based", "end_exclusive", "annotation", "nearest_gene",
           "nearest_transcript", "tss_0based", "transcript_strand", "signed_distance_to_tss_bp")
CONTIG = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,127}")
COORDINATE = re.compile(r"[0-9]{1,9}")
GZIP_MAGIC = b"\x1f\x8b"
DEMO = b"""track name=demo
chr1\t7900\t8001\tpromoter_boundary
chr1\t7900\t8000\toutside_promoter
chr1\t10000\t10001\toverlap_tss
1\t13000\t13200\tgene_body
chr1\t22999\t23001\tminus_downstream
chr1\t27000\t27050\tminus_upstream\t100\t.\t4.0\t-1\t-1\t12
chr1\t16000\t16001\tintergenic
chr1\t17500\t17501\ttied_tss
chrUn_example\t10\t20\tunannotated
"""
DEMO_REFERENCE = b"""0\tDEMO_TX_A\tchr1\t+\t10000\t15000\t10000\t15000\t1\t10000,\t15000,\t0\tDEMO_A\tcmpl\tcmpl\t0,
0\tDEMO_TX_B\tchr1\t-\t21000\t25001\t21000\t25001\t1\t21000,\t25001,\t0\tDEMO_B\tcmpl\tcmpl\t0,
"""
METHOD = "按峰区间到最近 TSS 的距离标记启动子（上下游各 2 kb），其余按转录本跨度重叠分为基因体或基因间。"
LIMITS = "使用 GRCh38 主染色体坐标。最近基因用于位置注释。其他 contig 和参考缺失区间单列。"


class PeakError(ValueError):
    """Invalid or out-of-scope peak file."""


@dataclass(frozen=True, slots=True)
class Transcript:
    accession: str
    gene: str
    start: int
    end: int
    strand: str

    @property
    def tss(self):
        return self.start if self.strand == "+" else self.end - 1


@dataclass(frozen=True, slots=True)
class ChromosomeIndex:
    tss_positions: list[int]
    by_tss: dict[int, Transcript]
    starts: list[int]
    furthest_ends: list[int]


def describe_workflows():
    return [{"id": WORKFLOW_ID, "title": TITLE, "engine": "Python / Matplotlib", "outputs": list(OUTPUTS),
             "input_modes": ["demo", "peak-bed"], "description": "注释 GRCh38 的 ATAC-seq 和 ChIP-seq 峰并汇总峰类型。"}]


def _lines(raw, label, limit):
    source = BytesIO(raw)
    stream = gzip.GzipFile(fileobj=source, mode="rb") if raw.startswith(GZIP_MAGIC) else nullcontext(source)
    try:
        consumed = 0
        with source, stream as reader:
            lineno = 0
            while line := reader.readline(MAX_LINE_BYTES + 1):
                lineno += 1
                consumed += len(line)
                if consumed > limit or len(line) > MAX_LINE_BYTES:
                    raise PeakError(f"{label}展开后超过大小限制，或单行超过 128 KiB。")
                yield lineno, line.decode("utf-8-sig" if lineno == 1 else "utf-8").rstrip("\r\n")
    except (gzip.BadGzipFile, EOFError, ZlibError, UnicodeError) as error:
        raise PeakError(f"{label}须为 UTF-8 文本或有效的 gzip 压缩文件。") from error


def _chromosome(token):
    stem = token.upper().removeprefix("CHR")
    canonical = "chrM" if stem in ("MT", "M") else f"chr{stem}"
    return canonical if canonical in CHROM_SIZES else token


def _peaks(raw):
    count = 0
    with closing(_lines(raw, "峰文件", MAX_EXPANDED_BYTES)) as lines:
        for lineno, line in lines:
            clean = line.strip()
            if not clean or clean.startswith("#") or clean.split(maxsplit=1)[0] in ("track", "browser"):
                continue
            fields = line.split("\t", 4) if "\t" in line else clean.split(maxsplit=4)
            if (len(fields) < 3 or not CONTIG.fullmatch(fields[0])
                    or any(not COORDINATE.fullmatch(field) for field in fields[1:3])):
                raise PeakError(f"第 {lineno} 行须提供染色体、非负起点和终点。")
            start, end = map(int, fields[1:3])
            chrom = _chromosome(fields[0])
            if not start < end <= CHROM_SIZES.get(chrom, 999_999_999):
                raise PeakError(f"第 {lineno} 行的区间为空、倒置或超出 GRCh38 染色体边界。")
            count += 1
            if count > MAX_PEAKS:
                raise PeakError("峰文件超过 200,000 条记录。请上传所需的区间子集。")
            name = fields[3].strip() if len(fields) > 3 else ""
            if name and (len(name) > 160 or not name.isprintable()):
                raise PeakError(f"第 {lineno} 行的峰名称须为最多 160 个可显示字符。")
            yield chrom, start, end, name if name and name != "." else f"peak_{count}"
    if not count:
        raise PeakError("峰文件中没有可读取的 BED 区间。")


def prepare_plan(request, *, upload=None):
    raw = DEMO if upload is None else upload
    if not isinstance(raw, bytes) or not 0 < len(raw) <= MAX_UPLOAD_BYTES:
        raise PeakError("峰文件须非空且不超过 8 MiB。")
    with closing(_peaks(raw)) as peaks:
        next(peaks)
    demo = upload is None
    return {"id": WORKFLOW_ID, "title": TITLE, "engine": "Python / Matplotlib", "request": request,
            "input_mode": "demo" if demo else "peak-bed", "outputs": list(OUTPUTS),
            "input_summary": "内置合成峰与转录本" if demo else f"上传的 GRCh38 峰区间 · {REFERENCE}",
            "genome": "GRCh38", "promoter_bp": PROMOTER_BP, "method": METHOD, "limitations": LIMITS,
            "compute": "计算主机 CPU"}


def _index_reference(raw):
    groups = defaultdict(list)
    try:
        for _, line in _lines(raw, "转录本参考", MAX_REFERENCE_EXPANDED):
            fields = line.split("\t", 13)
            _, accession, chrom, strand, start, end = fields[:6]
            if chrom not in CHROM_SIZES:
                continue
            start, end = int(start), int(end)
            if not 0 <= start < end <= CHROM_SIZES[chrom] or strand not in ("+", "-") or not accession:
                raise ValueError("Invalid genePred transcript")
            groups[chrom].append(Transcript(accession, fields[12], start, end, strand))
    except (IndexError, ValueError) as error:
        raise SourceError("UCSC GENCODE 转录本参考读取失败。") from error
    if not groups:
        raise SourceError("UCSC GENCODE 参考中没有可用的人类主染色体转录本。")

    indices = {}
    for chrom, transcripts in groups.items():
        by_tss = {}
        for transcript in sorted(transcripts, key=lambda t: (t.accession, t.gene)):
            by_tss.setdefault(transcript.tss, transcript)
        starts, furthest_ends = [], []
        furthest = 0
        for transcript in sorted(transcripts, key=lambda t: t.start):
            furthest = max(furthest, transcript.end)
            starts.append(transcript.start)
            furthest_ends.append(furthest)
        indices[chrom] = ChromosomeIndex(sorted(by_tss), by_tss, starts, furthest_ends)
    return indices


def _interval_offset(tss, start, end):
    return min(max(tss, start), end - 1) - tss


def _annotate(index, start, end):
    if index is None:
        return "unannotated", None, None
    positions = index.tss_positions
    bound = bisect_left(positions, start)
    candidates = positions[max(0, bound - 1):bound + 1]
    tss = min(candidates, key=lambda pos: (abs(_interval_offset(pos, start, end)), pos))
    transcript = index.by_tss[tss]
    offset = _interval_offset(tss, start, end)
    if abs(offset) <= PROMOTER_BP:
        label = "promoter"
    else:
        last = bisect_left(index.starts, end) - 1
        label = "gene_body" if last >= 0 and index.furthest_ends[last] > start else "intergenic"
    return label, transcript, offset if transcript.strand == "+" else -offset


def _spreadsheet_text(value):
    return "'" + value if value.lstrip().startswith(("=", "+", "-", "@")) else value


def _write_annotations(directory, raw, indices, progress):
    categories, chromosome_counts, distances = Counter(), defaultdict(Counter), [0] * len(DISTANCE_LABELS)
    with closing(_peaks(raw)) as peaks, (directory / ANNOTATIONS).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(COLUMNS)
        for i, (chrom, start, end, name) in enumerate(peaks, 1):
            if i % 10_000 == 0:
                progress(60, f"已注释 {i:,} 个峰区间。")
            label, transcript, offset = _annotate(indices.get(chrom), start, end)
            categories[label] += 1
            chromosome_counts[chrom][label] += 1
            nearest = (None,) * 5
            if transcript is not None:
                nearest = (_spreadsheet_text(transcript.gene), _spreadsheet_text(transcript.accession),
                           transcript.tss, transcript.strand, offset)
                distances[bisect_left((PROMOTER_BP, 10_000, 50_000), abs(offset))] += 1
            writer.writerow((_spreadsheet_text(name), chrom, start, end, label, *nearest))
    with (directory / "chromosome-counts.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(("chromosome", "peaks", *CLASSES))
        for chrom, counts in chromosome_counts.items():
            writer.writerow((chrom, sum(counts.values()), *(counts[label] for label in CLASSES)))
    summary = {"peaks": sum(categories.values()), "annotated": sum(categories[label] for label in CLASSES[:-1]),
               **{label: categories[label] for label in CLASSES}}
    return summary, dict(zip(DISTANCE_LABELS, distances))


def _plot(directory, summary, distances):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(9.4, 4.2), layout="constrained")
    FigureCanvasAgg(figure)
    classes, tss = figure.subplots(1, 2)
    classes.bar(LABELS, [summary[key] for key in CLASSES], color=("#146873", "#54a1aa", "#98bac1", "#9a9ea6"))
    classes.set(title="Peak annotation", ylabel="Peaks")
    tss.bar(list(distances), list(distances.values()), color="#465c86")
    tss.set(title="Distance to nearest TSS", ylabel="Peaks")
    for ax in (classes, tss):
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        ax.tick_params(axis="x", labelsize=9)
        ax.grid(axis="y", alpha=.19)
        ax.set_axisbelow(True)
    figure.savefig(directory / "plot.png", dpi=160)
    figure.savefig(directory / "figure.svg")


def _report(directory, record):
    summary = record["summary"]
    chart = base64.b64encode((directory / "plot.png").read_bytes()).decode("ascii")
    sources = "".join(f'<li><a href="{url}">{label}</a></li>' for label, url in SOURCES.items())
    (directory / "report.html").write_text(f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>{TITLE}</title><meta name="viewport" content="width=device-width,initial-scale=1">
<style>body{{font:16px/1.65 system-ui;margin:30px auto;max-width:910px;padding:0 16px;color:#203849}}
img{{width:100%;height:auto}}</style>
<h1>{TITLE}</h1>
<p>{summary["peaks"]:,} 个峰中有 {summary["annotated"]:,} 个获得注释。
启动子 {summary["promoter"]:,} 个，基因体 {summary["gene_body"]:,} 个，基因间 {summary["intergenic"]:,} 个，
参考缺失 {summary["unannotated"]:,} 个。</p>
<img alt="峰类别及距最近转录起始位点的分布" src="data:image/png;base64,{chart}">
<p>注释来源为 {record["reference"]["name"]}。{METHOD}最近 TSS 到峰内最近碱基的距离以 bp 计，
峰覆盖 TSS 时距离为零，负值表示位于该转录本上游。{LIMITS}</p>
<p>结果表保留 BED 的 0 基半开区间。同距时优先取较小的 TSS 坐标，同坐标按转录本编号选取。</p>
<h2>方法参考</h2><ul>{sources}</ul></html>''', encoding="utf-8")


def run_analysis(directory, mode, progress):
    demo = mode == "demo"
    progress(10, "正在读取峰区间。")
    if demo:
        raw = DEMO
    else:
        with (directory / INPUT_NAME).open("rb") as source:
            raw = source.read(MAX_UPLOAD_BYTES + 1)
        if not 0 < len(raw) <= MAX_UPLOAD_BYTES:
            raise PeakError("峰文件须非空且不超过 8 MiB。")
    progress(25, "正在载入转录本参考。")
    reference = DEMO_REFERENCE if demo else download(REFERENCE_URL, MAX_REFERENCE_BYTES)
    indices = _index_reference(reference)
    progress(48, "正在按峰区间分类并寻找最近 TSS。")
    summary, distances = _write_annotations(directory, raw, indices, progress)
    record = {"workflow": WORKFLOW_ID, "input_mode": mode, "compute_host": socket.gethostname(), "genome": "GRCh38",
              "coordinates": "0-based half-open BED", "promoter_bp": PROMOTER_BP, "summary": summary,
              "distance_bins": distances, "source_sha256": sha256(raw).hexdigest(),
              "reference": {"name": "内置合成教学参考" if demo else REFERENCE, "url": None if demo else REFERENCE_URL,
                            "sha256": sha256(reference).hexdigest()},
              "versions": {"matplotlib": version("matplotlib")}, "citations": SOURCES}
    progress(83, "正在输出注释表、分布图和报告。")
    write_record(directory, record)
    _plot(directory, summary, distances)
    _report(directory, record)
    with ZipFile(directory / ARCHIVE, "w", compression=ZIP_DEFLATED) as archive:
        for name in (*OUTPUTS[:3], "run.json", "figure.svg", "chromosome-counts.tsv"):
            archive.write(directory / name, name)
    return list(OUTPUTS)
