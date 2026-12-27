# Fixed two-group model. The caller supplies reference columns first, numbers only.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
suppressPackageStartupMessages(library(limma))
stopifnot(requireNamespace("statmod", quietly = TRUE))
y <- as.matrix(read.delim(args[1], header = FALSE, colClasses = "numeric"))
nref <- as.integer(args[3])
delta <- as.numeric(args[4])
stopifnot(nref >= 3L, ncol(y) - nref >= 3L, nrow(y) >= 100L,
          is.finite(delta), delta > 0, delta <= 10, all(is.finite(y)))
group <- as.integer(seq_len(ncol(y)) > nref)
fit <- treat(lmFit(y, model.matrix(~group)), lfc = delta, trend = TRUE, robust = TRUE)
p <- fit$p.value[, 2]
stopifnot(length(p) == nrow(y), all(is.finite(p)), all(p >= 0 & p <= 1))
write.csv(data.frame(row_id = seq_len(nrow(y)), effect = fit$coefficients[, 2],
                     p = p, q = p.adjust(p, method = "BH")), args[2], row.names = FALSE)
cat(as.character(getRversion()), as.character(packageVersion("limma")),
    as.character(packageVersion("statmod")), sep = "\t")
