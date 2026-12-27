"""Cross-check the shared count model on fixed synthetic data in GitHub Actions."""

import csv
import json
import os
from pathlib import Path
import subprocess

from bioagent_skills import differential
from score_accuracy import signed_calls, report as emit


R_SCRIPT = r"""
suppressPackageStartupMessages(library(DESeq2))
options(digits=17)
for (design in commandArgs(trailingOnly=TRUE)) {
    meta <- read.delim(file.path(design, "groups.tsv"), row.names=1)
    counts <- as.matrix(read.delim(file.path(design, "counts.tsv"), row.names=1))
    counts <- counts[rowSums(counts >= 10) >= 3,,drop=FALSE]
    meta <- meta[colnames(counts),,drop=FALSE]
    meta$group <- factor(meta$group, levels=c("baseline","case"))
    if ("pair_id" %in% names(meta)) meta$pair_id <- factor(meta$pair_id)
    if ("batch" %in% names(meta)) meta$batch <- factor(meta$batch)
    formula <- switch(design, independent=~group, paired=~pair_id+group,
                      batch=~batch+group, paired_batch=~pair_id+batch+group)
    dds <- DESeqDataSetFromMatrix(counts, meta, formula)
    dds <- DESeq(dds, sfType="poscounts", minReplicatesForReplace=Inf, quiet=TRUE)
    res <- results(dds, contrast=c("group","case","baseline"), alpha=.05, independentFiltering=FALSE)
    py <- read.delim(file.path(design, "python.tsv"), row.names=1, na.strings="NA")
    py <- py[rownames(res),,drop=FALSE]
    keep <- is.finite(py$pvalue)
    check <- rep(NA_real_, nrow(py))
    check[keep] <- p.adjust(py$pvalue[keep], method="BH")
    output <- data.frame(id=rownames(res), lfc=res$log2FoldChange, p=res$pvalue, q=res$padj, check=check)
    write.table(output, file.path(design, "reference.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
}
writeLines(as.character(packageVersion("DESeq2")), "r-version.txt")
"""


def example(folder, name, *, seed=314159, magnitude=2.):
    import numpy as np

    # Anonymous, non-biological features. No network access or user data.
    rng = np.random.default_rng(seed)
    n, m = 16, 480
    case = np.arange(n) % 2
    donor = np.arange(n) // 2
    batch = (donor + case) % 2
    mean = np.exp(rng.uniform(np.log(50), np.log(1500), (m, 1)))
    log_effect = np.repeat([magnitude, -magnitude, 0.], [40, 40, 400])
    mu = mean * np.exp2(log_effect[:, None] * case)
    design = {}
    if name in ("paired", "paired_batch"):
        design["pair_id"] = [f"D{i}" for i in donor]
        mu *= np.exp(rng.normal(0, .22, (m, n // 2))[:, donor])
    if name in ("batch", "paired_batch"):
        design["batch"] = [f"B{i}" for i in batch]
        mu *= np.exp(rng.normal(0, .32, (m, 1)) * batch)
    dispersion = .035 + 3 / mean
    reads = rng.negative_binomial(1 / dispersion, 1 / (1 + dispersion * mu))
    reads[-5:, :] = 0
    samples = [f"S{i}" for i in range(n)]
    matrix = ["feature_id\t" + "\t".join(samples)]
    matrix.extend(f"ENSG{i + 1:011d}\t" + "\t".join(map(str, row)) for i, row in enumerate(reads))
    groups = ["\t".join(["sample_id", "group", *design])]
    for i in reversed(range(n)):
        groups.append("\t".join([samples[i], "case" if case[i] else "baseline", *(v[i] for v in design.values())]))
    folder.mkdir(exist_ok=True)
    count_bytes, group_bytes = (("\n".join(lines) + "\n").encode() for lines in (matrix, groups))
    (folder / "groups.tsv").write_bytes(group_bytes)
    (folder / "counts.tsv").write_bytes(count_bytes)
    inputs = differential.read_inputs(count_bytes, group_bytes, "case", "baseline")
    # Keep this numerical cross-check on the exact unfiltered DESeq2 family.
    # The production workflow enables independent filtering by default.
    rows, result = differential.fit_model(inputs, lambda *_: None, independent_filter=False)
    assert result["summary"]["filtered"] == 5
    assert result["settings"]["lfc_shrinkage"] == "apeglm_adaptive_cauchy"
    assert all("log2FoldChange_shrunk" in row for row in rows)
    with (folder / "python.tsv").open("w", newline="") as f:
        out = csv.writer(f, delimiter="\t")
        fields = ["feature_id", "log2FoldChange", "pvalue", "padj"]
        out.writerow(fields)
        out.writerows(["NA" if row[k] is None else row[k] for k in fields] for row in rows)
    direction = {"up": 1, "down": -1}
    expected = {f"ENSG{i + 1:011d}": int(np.sign(v)) for i, v in enumerate(log_effect[:-5])}
    observed = {row["feature_id"]: direction.get(row["status"], 0) for row in rows if row["status"] != "low_count"}
    assert expected.keys() == observed.keys()
    truth = signed_calls((expected[g], observed[g]) for g in expected)
    return rows, result["versions"], truth


def compare(folder, rows):
    import numpy as np
    from scipy.stats import spearmanr

    with (folder / "reference.tsv").open() as f:
        ref = {row["id"]: row for row in csv.DictReader(f, delimiter="\t")}
    assert len(ref) == 475
    assert set(ref) == {r["feature_id"] for r in rows if r["status"] != "low_count"}
    pairs = []
    for row in rows:
        if row["status"] == "low_count":
            continue
        other = ref[row["feature_id"]]
        if other["check"] == "NA":
            assert row["padj"] is None
            continue
        assert abs(row["padj"] - float(other["check"])) < 1e-10
        if other["q"] != "NA":
            pairs.append((row["log2FoldChange"], float(other["lfc"]), row["pvalue"], float(other["p"]),
                          row["padj"], float(other["q"])))
    a, b, p, r, q, t = np.asarray(pairs).T
    strong = np.abs(b) >= 1
    return {"eligible": len(ref), "comparable": len(pairs), "reference_large_effects": int(strong.sum()),
            "opposite_large_effects": int((a[strong] * b[strong] <= 0).sum()),
            "absolute_log2_error_p95": float(np.quantile(np.abs(a - b), .95)),
            "wald_p_rank_correlation": float(spearmanr(p, r).statistic),
            "bh_decision_agreement": float(np.mean((q <= .05) == (t <= .05)))}


def main(root):
    root.mkdir(exist_ok=True)
    designs = ("independent", "paired", "batch", "paired_batch")
    fits = {name: example(root / name, name) for name in designs}
    (root / "reference.R").write_text(R_SCRIPT)
    subprocess.run(["Rscript", "reference.R", *designs], cwd=root, check=True)
    stats = {name: compare(root / name, fits[name][0]) for name in designs}
    report = {"DESeq2": (root / "r-version.txt").read_text().strip(),
              "python": fits["paired"][1], "designs": stats}
    report["planted"] = {name: fits[name][2] for name in designs}
    for name in designs:
        emit("DE-" + name, **stats[name], **fits[name][2])
    # Independent replicates at lower effect size. Do not use the R comparison as ground truth.
    for magnitude in (0.5, 0.):
        results = [example(root / f"effect-{magnitude}-{seed}", "independent",
                           seed=seed, magnitude=magnitude)[2] for seed in range(8250, 8255)]
        report[f"independent_{magnitude}"] = results
        emit(f"DE-effect-{magnitude}", replicates=results)
    (root / "comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False))
    print(json.dumps(report))
    for name, check in stats.items():
        assert check["comparable"] >= 465 and check["reference_large_effects"] >= 70, name
        assert check["opposite_large_effects"] == 0, name
        assert check["absolute_log2_error_p95"] < .15, name
        assert check["wald_p_rank_correlation"] >= .95, name
        assert check["bh_decision_agreement"] >= .97, name


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "deseq2-reference")
