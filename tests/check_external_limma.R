# Runner-only reference. The matrix contains no identifiers or spike-in labels.
stopifnot(Sys.getenv("GITHUB_ACTIONS") == "true")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
suppressPackageStartupMessages(library(limma))
y <- as.matrix(read.delim(args[1], header = FALSE, colClasses = "numeric"))
stopifnot(ncol(y) == 6L, nrow(y) > 250L, all(is.finite(y)))
group <- rep(0:1, each = 3L)
linear <- lmFit(y, model.matrix(~group))
fit <- eBayes(linear, trend = TRUE, robust = TRUE)
bounded <- treat(linear, lfc=log2(1.5), trend=TRUE, robust=TRUE)
p <- fit$p.value[, 2]
raw <- apply(y, 1, function(z) {
    welch <- t.test(z[4:6], z[1:3], var.equal = FALSE)
    delta <- abs(unname(diff(welch$estimate))) - log2(1.5)
    min(1, 2 * pt(-delta / welch$stderr, df = unname(welch$parameter)))
})
h <- p.adjust(c(raw, bounded$p.value[, 2]), method = "holm")
stopifnot(length(p) == nrow(y), all(is.finite(p)), all(p >= 0 & p <= 1))
write.csv(data.frame(row_id = seq_len(nrow(y)), effect = fit$coefficients[, 2],
                     p_value = p, q_value = p.adjust(p, method = "BH"),
                     treat_p = bounded$p.value[, 2],
                     welch_holm = head(h, nrow(y)), treat_holm = tail(h, nrow(y)),
                     primary_holm = p.adjust(bounded$p.value[, 2], method = "holm"),
                     treat_q = p.adjust(bounded$p.value[, 2], method="BH")),
          args[2], row.names = FALSE)
cat(as.character(getRversion()), as.character(packageVersion("limma")),
    as.character(packageVersion("statmod")), sep = "\t")
