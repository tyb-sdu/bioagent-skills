# Fixed two-group model. The caller supplies reference columns first, numbers only.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5L, args[5] %in% c("independent", "paired"))
suppressPackageStartupMessages(library(limma))
stopifnot(requireNamespace("statmod", quietly = TRUE))
y <- as.matrix(read.delim(args[1], header = FALSE, colClasses = "numeric"))
nref <- as.integer(args[3])
delta <- as.numeric(args[4])
stopifnot(nref >= 3L, ncol(y) - nref >= 3L, nrow(y) >= 100L,
          is.finite(delta), delta >= 0, delta <= 10, all(is.finite(y)))
group <- as.integer(seq_len(ncol(y)) > nref)
if (args[5] == "paired") {
    stopifnot(ncol(y) == 2L*nref)
    pair <- factor(rep(seq_len(nref), 2L))
    design <- model.matrix(~pair + group)
} else {
    design <- model.matrix(~group)
}
linear <- lmFit(y, design)
fit <- if (delta > 0) treat(linear, lfc = delta, trend = TRUE, robust = TRUE) else
                       eBayes(linear, trend = TRUE, robust = TRUE)
p <- fit$p.value[, "group"]
effect <- fit$coefficients[, "group"]
half <- qt(.975, df = fit$df.total) * fit$stdev.unscaled[, "group"] * sqrt(fit$s2.post)
stopifnot(length(p) == nrow(y), all(is.finite(p)), all(p >= 0 & p <= 1))
write.csv(data.frame(row_id = seq_len(nrow(y)), effect = effect, low = effect-half, high = effect+half,
                     p = p, q = p.adjust(p, method = "BH")), args[2], row.names = FALSE)
cat(as.character(getRversion()), as.character(packageVersion("limma")),
    as.character(packageVersion("statmod")), sep = "\t")
