# Public CI only. A data-independent comparison of two prespecified primary tests.
stopifnot(Sys.getenv("GITHUB_ACTIONS") == "true")
suppressPackageStartupMessages(library(limma))
seed <- 74839L # Fresh stream after the 74201 pilot. Fixed before validation.
set.seed(seed)
n <- 8L
m <- 200L
reps <- 1000L
group <- rep(0:1, each = n)
pair <- factor(rep(seq_len(n), 2L))
designs <- list(paired = model.matrix(~pair + group), independent = model.matrix(~group))

one <- function(design, active, lfc = 0) {
    # Each replicate is a new family. Shared sample noise induces correlation (~0.2).
    baseline <- runif(m, 18, 28)
    sigma <- .23 * sqrt(12/rchisq(m, 12))
    noise <- sqrt(.8)*matrix(rnorm(2L*m*n), m) + sqrt(.2)*rep(rnorm(2L*n), each=m)
    y <- baseline + sigma * noise
    if (design == "paired") y <- y + matrix(rnorm(n*m, sd=.45), m)[, rep(seq_len(n), 2)]
    positive <- seq_len(m) <= active
    effect <- rep(c(-1, 1), length.out=m) * ifelse(positive, .40, lfc)
    y[, group == 1] <- y[, group == 1] + effect
    ref <- y[, group == 0]
    cmp <- y[, group == 1]
    fc <- rowMeans(cmp - ref)
    variance <- function(v) rowSums((v - rowMeans(v))^2)/(n-1)
    if (design == "paired") {
        se <- sqrt(variance(cmp-ref)/n)
        df <- n - 1
    } else {
        a <- variance(ref)/n
        b <- variance(cmp)/n
        se <- sqrt(a+b)
        df <- (a+b)^2/(a^2+b^2)*(n-1)
    }
    raw <- pmin(1, 2*pt((lfc-abs(fc))/se, df=df))
    fit <- lmFit(y, designs[[design]])
    model <- if (lfc > 0) treat(fit, lfc=lfc, robust=TRUE, trend=TRUE) else eBayes(fit, robust=TRUE, trend=TRUE)
    stopifnot(max(abs(model$coefficients[, "group"]-fc)) < 1e-9)
    score <- function(p, alpha) {
        passed <- p.adjust(p, method="holm") <= alpha
        c(any_false=any(passed & !positive), false=sum(passed & !positive),
          true=sum(passed & positive & sign(fc)==sign(effect)),
          wrong_sign=sum(passed & positive & sign(fc)!=sign(effect)))
    }
    rbind(standard=score(raw, .05), moderated=score(model$p.value[, "group"], .025))
}

check <- function(design, active, lfc=0) {
    x <- replicate(reps, one(design, active, lfc))
    out <- do.call(rbind, lapply(c("standard", "moderated"), function(method) {
        hits <- rowSums(x[method,,])
        ci <- binom.test(hits["any_false"], reps)$conf.int
        data.frame(design=design, method=method, samples_per_group=n, families=reps, proteins=m, active=active,
                   margin=lfc, effect=.40, seed=seed, any_false=unname(hits["any_false"]),
                   rate=unname(hits["any_false"])/reps, lower=ci[1], upper=ci[2],
                   correct=unname(hits["true"]), wrong_sign=unname(hits["wrong_sign"]),
                   recall=if(active > 0) unname(hits["true"])/(active*reps) else NA,
                   alpha=if(method == "standard") .05 else .025, false_calls=unname(hits["false"]))
    }))
    print(out, row.names=FALSE)
    out
}
result <- rbind(check("paired", 20L), check("independent", 20L),
                check("paired", 0L), check("independent", 0L),
                check("paired", 20L, .15), check("independent", 20L, .15))
path <- file.path(Sys.getenv("RUNNER_TEMP"), "weak-proteins.csv")
write.csv(result, path, row.names=FALSE)
cat("WEAK_PROTEIN_ROWS\n")
write.csv(result, stdout(), row.names=FALSE)
# A regression check for this fixed benchmark, not a general bound on future data.
new <- subset(result, method == "moderated")
old <- subset(result, method == "standard")
stopifnot(all(new$rate <= .05), all(new$wrong_sign == 0L),
          all(new$recall[new$active > 0] > old$recall[old$active > 0]))
