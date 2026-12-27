"""Interpretation notes for exported figures. The workflow owns the numeric results."""

from hashlib import sha256
import json
from zipfile import ZipFile

if __package__:
    from .figure_export import BUNDLE, _append
else:
    from figure_export import BUNDLE, _append

NOTES = {
    "trajectory-geometry": "RMSD compares each fitted frame with the reference. The radius of gyration uses equal weights. Frame number is not elapsed time.",
    "expression-matrix-qc": "Library totals describe sequencing depth. Sample correlations use log1p counts per million. Similarity alone does not establish sample identity.",
    "bulk-rnaseq-de": "Each point represents a tested gene. Positive log2 fold change denotes higher expression in the comparison group. Genes without adjusted P values are omitted. The ranked panel shows up to eight by adjusted P, breaking ties by absolute effect and identifier.",
    "scientific-table-plot": "Values retain the units of the selected columns. The run record identifies the axes, group sizes and any excluded rows.",
    "geo-expression-import": "Each sample is classified by the fraction of missing feature values in the submitted matrix. Cut points are inclusive at the upper end.",
    "human-gene-annotation": "The denominator is input rows, including repeated identifiers. An identifier with several HGNC matches contributes once to the multiple-match category.",
    "geo-study-report": "The study record distinguishes descriptive comparisons of submitted values from inference on raw counts. A sample median is calculated over observed features.",
    "human-singlecell-qc": "QC metrics describe individual cells. Distances in the two-dimensional embedding should not be interpreted as absolute expression differences.",
    "human-spatial-qc": "Spot locations use the supplied coordinates. Scales for each QC metric are shared across sections of this run.",
    "human-proteomics-qc": "Detection coverage and observed protein intensity describe different properties. Missing intensities are not measurements of zero abundance. Correlations use shared observations. An entirely positive matrix above 0.5 uses a restricted sequential scale. Inspect the color bar before comparing figures.",
    "metabolomics-peak-qc": "Detection rates refer to measured features. Compare injection-order patterns within the same analytical batch.",
    "human-methylation-qc": "Coverage and the distribution of observed beta values describe different aspects of sample quality. Detection statistics depend on availability of detection data.",
    "bulk-splicing-qc": "Event coverage describes the fraction with observations. Compare inclusion values only where sufficient events were observed.",
    "human-scatac-qc": "Read QC metrics alongside the supplied per-cell measurements. Missing TSS enrichment values do not indicate zero enrichment.",
    "human-pathway-enrichment": "Interpret enrichment relative to the tested collection and analysis mode. Overlapping gene sets may share the same signal.",
    "human-singlecell-clustering": "UMAP points represent cells. Labels are provisional. In the PBMC marker panel, dot area encodes detection rate and colour encodes mean log1p expression for up to 16 clusters. Grey columns indicate unavailable markers. Conflicting flags are omitted from highlights. Dendritic cell highlights require the total preliminary count to exceed the 95th percentile of 199 within-sample shuffles.",
    "human-singlecell-pseudobulk": "The comparison uses counts aggregated by sample. Cells from the same sample are not independent biological replicates.",
    "human-spatial-expression": "Each point is a measured spot. Each gene uses a common colour scale across sections. Only eligible prespecified genes receive the separate permutation check.",
    "human-spatial-region-comparison": "Coverage counts QC-passing spots per section. When available, differential results use paired donor profiles. Spot counts do not measure replication.",
    "human-proteomics-differential": "Each point represents a tested protein. The ranked panel shows up to eight BH hits by distance of the 95% CI from zero, breaking ties by raw P and identifier. Intervals are nominal and unadjusted for selection. The coverage map counts proteins by observed samples per group. Exclusions are mutually exclusive.",
    "human-vcf-overview": "Variant summaries describe the submitted records. Counts depend on filtering and the regions assessed.",
    "human-peak-annotation": "Annotation classes and distance to the nearest transcription start site describe genomic position. Proximity does not establish regulatory function.",
    "metabolomics-peak-differential": "Volcano points are tested features. The ranked panel shows up to eight by adjusted P, breaking ties by absolute effect and identifier. Intervals are nominal 95% CIs without selection adjustment. The heatmap displays a selected subset and is not an independent validation. A feature is not necessarily an identified metabolite.",
    "microbiome-community-overview": "Composition bars show group means. Diversity points represent samples and horizontal lines mark medians. Ordination describes between-sample dissimilarity.",
    "transcriptome-proteome-overview": "Each correlation compares RNA and protein ranks across matched samples for one gene. The illustrated pair is an example from the same data. The diagonal indicates equal ranks. Marker areas increase with identical paired ranks, up to five observations.",
    "survival-overview": "Kaplan–Meier estimates use the supplied follow-up units. At risk, cumulative events and cumulative censoring refer to the instant before each time. With two groups, shading shows pointwise 95% log-log intervals (Greenwood variance) where survival is between zero and one.",
    "genomic-interval-overlap": "Interval fractions use each input set as its own denominator. Covered bases count the union within each set.",
    "human-gwas-overview": "The Manhattan plot locates association signals. The quantile plot compares observed and expected P values. Correlated markers may represent one locus.",
    "human-cnv-overview": "Fractions use observed segment lengths. Pooled sample-bases do not represent the fraction of individuals with an alteration.",
    "target-gene-coexpression": "Spearman correlations describe rank association across samples. The strongest correlations are selected from the same distribution.",
    "fastq-read-qc": "Lengths are measured in bases. Position-specific quality uses the reads that reach each position.",
    "fastq-read-cleaning": "Read counts show retention. At each position, Q30 is the fraction of observed bases with Phred quality of at least 30.",
    "short-read-alignment": "Alignment counts describe reads. Paired mates can have different alignment outcomes.",
    "bam-coverage-qc": "Mean depth counts overlapping reads per reference base. Breadth is the fraction covered at least once.",
    "germline-small-variants": "Counts refer to variant records in the analyzed region. They do not assess clinical significance.",
    "bulk-rnaseq-gene-counts": "Assignment categories count reads for single-end input and fragments for paired-end input.",
    "bulk-rnaseq-count-matrix": "Sample totals are sums of assigned counts before normalization. They measure library size rather than gene-specific change.",
    "chipseq-narrow-peaks": "Peak counts depend on the supplied alignments, controls and calling settings. Counts alone do not measure enrichment strength.",
    "bulk-atac-narrow-peaks": "Fragment length is measured in base pairs. FRiP is the fraction of eligible fragments overlapping peaks.",
    "bulk-atac-consensus": "Each fraction refers to the fragments of one sample that overlap the shared consensus set.",
    "bulk-atac-differential": "Each point represents a tested consensus interval. Positive effects indicate higher accessibility in the comparison group. The ranked panel shows up to eight by adjusted P, breaking ties by absolute effect and identifier.",
    "hsp90-structure-case": "Each row represents one predicted pose. RMSD is measured against the 2XHT ligand in the crystal frame. The highest-ranked pose and the closest pose can differ.",
    "protein-ligand-docking-benchmark": "Each row is one holo complex. Compare Vina rank 1 with the minimum heavy-atom RMSD among up to nine returned poses in the crystal frame. No ligand alignment was applied. The closest pose requires the crystal reference. See benchmark.csv for separate RMSD and PoseBusters results.",
    "human-hsp90-ligand-docking": "Rank and score refer to predicted poses of the same input ligand. The second panel shows up to ten residues by increasing minimum distance to the first pose. Proximity does not establish a bond. A docking score does not measure experimental affinity.",
}


COUNT_LABELS = {
    "samples": "Samples", "matched_samples": "Matched samples", "groups": "Groups",
    "n_comparison": "Comparison samples", "n_reference": "Reference samples", "events": "Events",
    "censored": "Censored", "observations": "Observations", "skipped": "Rows excluded",
    "input_genes": "Input genes", "mapped_genes": "Mapped genes", "shared_genes": "Shared genes",
    "tested": "Tested", "missing": "Missing values", "rows": "Rows", "matched": "Unique matches",
    "multiple": "Multiple matches", "unmatched": "Unmatched", "genes": "Genes", "proteins": "Proteins",
    "features": "Features", "cells": "Cells", "spots": "Spots", "sections": "Sections",
    "paired_donors": "Paired donors", "taxa": "Taxa", "reads": "Reads", "bases": "Bases",
    "peaks": "Peaks", "fragments": "Fragments", "segments": "Segments", "probes": "Probes",
    "poses": "Poses", "frames": "Frames", "atoms": "Atoms",
}


def _counts(record):
    summary = record.get("summary", {})
    return [f"{label} = {n:,}" for key, label in COUNT_LABELS.items()
            if type(n := summary.get(key, record.get(key))) is int]


def seal(directory, plan):
    path = directory / BUNDLE
    if not path.is_file() or path.is_symlink():
        return
    with ZipFile(path) as archive:
        names = sorted(archive.namelist())
    workflow = plan["id"]
    raw = (directory / "run.json").read_bytes()
    record = json.loads(raw)
    counts = _counts(record)
    if workflow == "human-proteomics-differential":
        counts.append(f"Absolute log2 fold change null margin = {record['contrast']['min_abs_log2fc']:g}")
    if workflow == "human-gene-annotation" and record["summary"]["rows"] != sum(
            record["summary"][key] for key in ("matched", "multiple", "unmatched")):
        raise ValueError("Annotation categories do not sum to the number of input rows")
    lines = [workflow, "Input: " + plan["input_mode"], "", NOTES[workflow]]
    if counts:
        lines.extend(["", "  |  ".join(counts)])
    if workflow == "scientific-table-plot" and plan["plot"]["chart"] == "box":
        lines.append("Boxes span the interquartile range. The line marks the median. Whiskers extend to the most extreme values within 1.5 interquartile ranges of the quartiles. All observations are shown.")
    if plan["input_mode"] == "demo":
        lines.insert(2, "Demonstration run.")
    lines += ["", *names, "", "run.json SHA-256: " + sha256(raw).hexdigest()]
    _append(directory, {"figure-notes.txt": ("\n".join(lines) + "\n").encode()})
