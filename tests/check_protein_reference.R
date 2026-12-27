# Compare the same measured protein groups, with no imputation or re-normalization.
stopifnot(Sys.getenv("GITHUB_ACTIONS") == "true")
suppressPackageStartupMessages(library(limma))
out <- file.path(Sys.getenv("RUNNER_TEMP"), "proteomics-differential-benchmark")
zip <- file.path(out, "proteomics-differential.zip")
observed <- read.csv(unz(zip, "protein-differential.csv"), stringsAsFactors = FALSE)
observed <- observed[observed$status == "tested", ]
source <- paste0("https://raw.githubusercontent.com/statOmics/MSqRobData/",
                 "ace6080cd1142abcec71799c77aa542218957d22/inst/extdata/CPTAC/proteinGroups.txt")
data <- tempfile()
download.file(source, data, quiet = TRUE, mode = "wb")
raw <- read.delim(data, quote = "", comment.char = "", check.names = FALSE,
                  stringsAsFactors = FALSE, na.strings = NULL)
ups <- grepl("_HUMAN_UPS", raw[["Protein IDs"]], fixed = TRUE)
keep <- raw[["Reverse"]] != "+" & raw[["Only identified by site"]] != "+" &
        (raw[["Potential contaminant"]] != "+" | ups)
samples <- paste0("LFQ intensity 6", rep(c("C", "D"), each = 3), "_", 1:3)
y <- log2(as.matrix(raw[keep, samples]))
rownames(y) <- paste0("MQ_", seq_len(nrow(y)))
usable <- apply(y, 1, function(x) all(is.finite(x)) && (var(x[1:3]) + var(x[4:6])) > 0)
spike <- ups[keep][usable]
y <- y[usable, ]
stopifnot(identical(rownames(y), observed$protein_id), sum(spike) >= 5)
p <- apply(y, 1, function(x) t.test(x[4:6], x[1:3], var.equal = FALSE)$p.value)
fc <- rowMeans(y[, 4:6]) - rowMeans(y[, 1:3])
stopifnot(max(abs(p - observed$p_value)) < 1e-8,
          max(abs(p.adjust(p, "holm") - observed$p_holm)) < 1e-8,
          max(abs(p.adjust(p, "BH") - observed$fdr_bh)) < 1e-8,
          max(abs(fc - observed$log2_fold_change)) < 1e-8)
interval <- apply(y, 1, function(x) t.test(x[4:6], x[1:3], var.equal = FALSE)$conf.int)
bound <- pmax(0, interval[1, ], -interval[2, ])
stopifnot(max(abs(bound - observed$ci95_abs_lower_bound)) < 1e-8)
selected <- which(p.adjust(p, "BH") <= .05)
priority <- selected[order(-bound[selected], p[selected], rownames(y)[selected])]
review <- read.csv(unz(zip, "protein-review.csv"), stringsAsFactors = FALSE)
stopifnot(identical(rownames(y)[priority], review$protein_id))
design <- model.matrix(~group, data.frame(group = rep(0:1, each = 3)))
fit <- eBayes(lmFit(y, design), trend = TRUE, robust = TRUE)
stopifnot(max(abs(fc - fit$coefficients[, 2])) < 1e-8)
# Read the browser download. Cross-check moderated statistics and per-protein intervals.
check_fit <- function(tab, fit, column) {
    tab <- tab[tab$status == "tested", ]
    est <- fit$coefficients[, column]
    pv <- fit$p.value[, column]
    half <- qt(.975, fit$df.total) * sqrt(fit$s2.post) * fit$stdev.unscaled[, column]
    stopifnot(nrow(tab) == length(est),
              max(abs(tab$p_value - pv)) < 1e-8,
              max(abs(tab$p_holm - p.adjust(pv, "holm"))) < 1e-8,
              max(abs(tab$fdr_bh - p.adjust(pv, "BH"))) < 1e-8,
              max(abs(tab$ci95_lower - (est-half))) < 1e-8,
              max(abs(tab$ci95_upper - (est+half))) < 1e-8)
}
primary <- file.path(out, "moderated", "proteomics-differential.zip")
check_fit(read.csv(unz(primary, "protein-differential.csv")),
          treat(lmFit(y, design), lfc=log2(1.5), trend=TRUE, robust=TRUE), 2)
paired <- as.matrix(read.delim(file.path(out, "paired-ordered.tsv"), header=FALSE))
donor <- factor(rep(1:8, 2))
condition <- rep(c(-.5, .5), each=8)
check_fit(read.csv(file.path(out, "paired-results.csv")),
          eBayes(lmFit(paired, model.matrix(~0 + donor + condition)), trend=TRUE, robust=TRUE), "condition")
cat("Verified independent TREAT and shuffled paired eBayes against R including both CI endpoints\n")
score <- function(method, pval) {
    selected <- p.adjust(pval, "BH") <= .05
    ranked <- order(pval, rownames(y))
    precision <- cumsum(spike[ranked]) / seq_along(ranked)
    data.frame(method, tested = length(spike), ups_tested = sum(spike),
               ups_higher = sum(selected & spike & fc > 0),
               ups_lower = sum(selected & spike & fc < 0),
               other_hits = sum(selected & !spike),
               average_precision = mean(precision[spike[ranked]]))
}
result <- rbind(score("Welch", p), score("limma_trend_robust", fit$p.value[, 2]))
print(result, row.names = FALSE)
write.csv(result, file.path(out, "method-reference.csv"), row.names = FALSE)
writeLines(c("Technical spike-in comparison only. The two methods are evaluated separately.",
             capture.output(sessionInfo())), file.path(out, "reference-session.txt"))
