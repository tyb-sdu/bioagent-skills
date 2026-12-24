"""Over-representation analysis of publicly available human GEO count results."""

import csv
from hashlib import sha256
from importlib.metadata import version
from io import StringIO
import math
import re
from textwrap import shorten

if __package__:
    from .figure_export import save_figure
    from . import differential
    from .public_source import SourceError, download
else:
    from figure_export import save_figure
    import differential
    from public_source import SourceError, download


SNAPSHOT = "November_01_2026"
SOURCE_URL = (f"https://download.baderlab.org/EM_Genesets/{SNAPSHOT}/Human/entrezgene/"
              f"Human_GOBP_AllPathways_noPFOCR_no_GO_iea_{SNAPSHOT}_entrezgene.gmt")
SOURCE_SHA256 = "5447fbe4265699d29f33ce7d852446fb8d24ceb3b5e1196e0142434cdcdd52e3"
SOURCES = {
    "Gene Ontology enrichment": "https://geneontology.org/docs/go-enrichment-analysis/",
    "Reactome": "https://reactome.org/download-data/",
    "Bader Lab gene sets": "https://www.baderlab.org/GeneSets",
    "Gene-set analysis and visualization protocol": "https://doi.org/10.1038/s41596-018-0103-9",
    "Benjamini–Hochberg": "https://doi.org/10.1111/j.2517-6161.1995.tb02031.x",
}
ENTREZ = re.compile(r"[1-9][0-9]{0,11}")
GO = re.compile(r"GO:[0-9]{7}")
REACTOME = re.compile(r"R-HSA-[0-9]+(?:\.[0-9]+)?")
COLLECTIONS = ("GO BP", "Reactome")
SOURCE_COLLECTIONS = {"GOBP": ("GO BP", GO), "REACTOME": ("Reactome", REACTOME)}
DIRECTIONS = ("up", "down")
TESTED = (*DIRECTIONS, "not_significant")
MIN_SIZE, MAX_SIZE = 10, 500
TERM_FDR = .05
FIELDS = ("collection", "direction", "term_id", "term_name", "background_size",
          "foreground_size", "term_size_in_background", "hits", "expected_hits",
          "fold_enrichment", "pvalue", "fdr_bh", "hit_entrez_ids")


def parse_gmt(content, collections=SOURCE_COLLECTIONS):
    terms = {label: {} for label, _ in collections.values()}
    try:
        stream = StringIO(content.decode("utf-8-sig"))
    except UnicodeError as error:
        raise SourceError("人类基因集快照的字符编码无效。") from error
    for row in csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE):
        parts = row[0].rsplit("%", 2) if row else []
        if len(parts) != 3 or parts[1] not in collections:
            continue
        fields = row[1:]
        _, source, code = parts
        label, pattern = collections[source]
        if fields[-1:] == [""]:
            fields.pop()
        # Some terms have a valid identifier but no translated Entrez members.
        if not fields or not fields[0].strip() or not pattern.fullmatch(code):
            raise SourceError("人类基因集快照中的条目格式无效。")
        name, *members = fields
        if not all(ENTREZ.fullmatch(gene) for gene in members) or code.partition(".")[0] in terms[label]:
            raise SourceError("人类基因集快照包含重复条目或无效 Entrez 基因编号。")
        terms[label][code.partition(".")[0]] = (code, name.strip(), frozenset(members))
    if not all(terms.values()):
        raise SourceError("人类基因集快照缺少所需的数据库或 GO 分支。")
    return {label: tuple(entries.values()) for label, entries in terms.items()}


def load_reference():
    content = download(SOURCE_URL, 12 * 1024 * 1024)
    if sha256(content).hexdigest() != SOURCE_SHA256:
        raise SourceError("固定版本的人类基因集快照校验值不匹配。")
    return parse_gmt(content)


def _gene_status(directory):
    with (directory / "statistics.csv").open(encoding="utf-8", newline="") as stream:
        return {row["entrez_id"]: row["status"] for row in csv.DictReader(stream) if row["status"] in TESTED}


def score_ora(terms, genes):
    from scipy.stats import false_discovery_control, hypergeom

    counts, rows, backgrounds = {}, [], {}
    for collection in terms:
        eligible = [(code, name, members & genes.keys()) for code, name, members in terms[collection]]
        background = set().union(*(members for _, _, members in eligible))
        backgrounds[collection] = background
        candidates = [(code, name, members) for code, name, members in eligible if MIN_SIZE <= len(members) <= MAX_SIZE]
        counts[collection] = {"background": len(background), "eligible_terms": len(candidates), "directions": {}}
        for direction in DIRECTIONS:
            foreground = {gene for gene in background if genes[gene] == direction}
            tests = len(candidates) if foreground else 0
            if tests:
                sizes = [len(members) for _, _, members in candidates]
                overlaps = [sorted(members & foreground, key=int) for _, _, members in candidates]
                hits = [len(overlap) for overlap in overlaps]
                values = hypergeom.sf([hit - 1 for hit in hits], len(background), sizes, len(foreground))
                for (code, name, _), size, overlap, pvalue in zip(candidates, sizes, overlaps, values):
                    expected = len(foreground) * size / len(background)
                    rows.append({
                        "collection": collection, "direction": direction, "term_id": code, "term_name": name,
                        "background_size": len(background), "foreground_size": len(foreground),
                        "term_size_in_background": size, "hits": len(overlap), "expected_hits": expected,
                        "fold_enrichment": len(overlap) / expected, "pvalue": float(pvalue),
                        "hit_entrez_ids": ";".join(overlap),
                    })
            counts[collection]["directions"][direction] = {"foreground": len(foreground), "tests": tests, "significant": 0}
    if rows:
        adjusted = false_discovery_control([row["pvalue"] for row in rows], method="bh")
        for row, fdr in zip(rows, adjusted):
            row["fdr_bh"] = float(fdr)
            if fdr <= TERM_FDR:
                counts[row["collection"]]["directions"][row["direction"]]["significant"] += 1
    rows.sort(key=lambda row: (row["fdr_bh"], row["pvalue"], row["collection"], row["term_id"], row["direction"]))
    return rows, counts, backgrounds


def write_ora_tables(directory, rows, backgrounds, genes):
    with (directory / "enrichment.csv").open("w", encoding="utf-8", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=FIELDS)
        out.writeheader()
        for row in rows:
            name = row["term_name"]
            out.writerow({**row, "term_name": "'" + name if name.startswith(("=", "+", "-", "@")) else name})
    with (directory / "enrichment-background.tsv").open("w", encoding="ascii", newline="") as stream:
        out = csv.writer(stream, delimiter="\t", lineterminator="\n")
        out.writerow(["collection", "entrez_id", "differential_status"])
        for collection, background in backgrounds.items():
            out.writerows((collection, gene, genes[gene]) for gene in sorted(background, key=int))


def _figure(directory, rows):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    figure = Figure(figsize=(9, max(3.4, 1.95 + len(rows) * .4)), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    positions = list(range(len(rows)))
    labels = [f"{shorten(row['term_name'], width=48, placeholder='…')}\n{row['term_id']}" for row in rows]
    colors = {"up": "#ae3e36", "down": "#22588a"}
    axis.scatter([-math.log10(max(row["fdr_bh"], 1e-300)) for row in rows], positions,
                 c=[colors[row["direction"]] for row in rows], s=[24 + 12 * math.sqrt(row["hits"]) for row in rows])
    axis.axvline(-math.log10(TERM_FDR), linestyle="--", color="#6c737d", linewidth=1)
    axis.set(yticks=positions, yticklabels=labels, xlabel="−log₁₀(BH FDR)")
    axis.invert_yaxis()
    axis.grid(axis="x", alpha=.2)
    axis.set_axisbelow(True)
    handles = [Line2D([0], [0], linestyle="none", marker="o", color=colors[direction], label=label)
               for direction, label in zip(DIRECTIONS, ("Upregulated", "Downregulated"))]
    axis.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.01), frameon=False, ncols=2,
                title="Point size represents hit count")
    figure.suptitle("GO biological process and Reactome")
    save_figure(figure, directory / "enrichment.png", directory / "enrichment.svg")


def create_enrichment(directory):
    genes = _gene_status(directory)
    record = {
        "method": "one-sided hypergeometric over-representation",
        "fdr_method": "BH across all tested collections and non-empty directions, including zero-hit terms",
        "gene_fdr_threshold": differential.ALPHA,
        "term_fdr_threshold": TERM_FDR,
        "term_size_in_background": [MIN_SIZE, MAX_SIZE],
        "gene_id": "human NCBI Entrez Gene",
        "background": "genes with valid differential results and an annotation in the corresponding collection",
        "n_with_valid_differential_results": len(genes),
        "n_differential_by_direction": {direction: sum(status == direction for status in genes.values())
                                        for direction in DIRECTIONS},
        "reference": {"release": SNAPSHOT, "url": SOURCE_URL, "expected_sha256": SOURCE_SHA256},
    }
    if not any(record["n_differential_by_direction"].values()):
        return {**record, "status": "no_differential_genes"}, []
    try:
        terms = load_reference()
    except SourceError as error:
        return {**record, "status": "reference_unavailable", "message": str(error)}, []

    rows, counts, backgrounds = score_ora(terms, genes)
    write_ora_tables(directory, rows, backgrounds, genes)
    files = ["enrichment.csv", "enrichment-background.tsv"]
    significant = [row for row in rows if row["fdr_bh"] <= TERM_FDR]
    if significant:
        _figure(directory, significant[:12])
        files += ["enrichment.png", "enrichment.svg"]
    return {**record, "status": "tested" if rows else "no_eligible_tests", "collections": counts, "tests": len(rows),
            "significant": len(significant), "plotted": min(12, len(significant)), "scipy_version": version("scipy"),
            "reference": {**record["reference"], "verified_sha256": SOURCE_SHA256,
                          "n_terms": {collection: len(entries) for collection, entries in terms.items()}}}, files
