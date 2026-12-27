# Only the Ding et al. PBMC reference is used for training.
stopifnot(Sys.getenv("GITHUB_ACTIONS") == "true")
suppressPackageStartupMessages(library(Matrix))
setwd(Sys.getenv("RUNNER_TEMP"))
files <- untar("pbmcsca.tar.gz", list=TRUE)
path <- grep("^pbmcsca.SeuratData/(data/pbmcsca[.](rda|rdata)|inst/raw[.]rds)$",
             files, ignore.case=TRUE, value=TRUE)
stopifnot(length(path) >= 1)
path <- path[1]
untar("pbmcsca.tar.gz", files=path)
if (grepl("rds$", path, ignore.case=TRUE)) {
    obj <- readRDS(path)
} else {
    db <- new.env()
    ids <- load(path, envir=db)
    print(ids)
    obj <- db[[ids[1]]]
}
meta <- attr(obj, "meta.data")
print(names(meta))
print(names(attr(obj, "assays")))
counts <- attr(attr(obj, "assays")[["RNA"]], "counts")
print(dim(counts))
print(table(meta$CellType, useNA="ifany"))
stopifnot(identical(rownames(meta), colnames(counts)), length(meta$CellType) == ncol(counts),
          ncol(counts) > 25000, nrow(counts) > 5000, !anyDuplicated(rownames(counts)))
writeMM(counts, "ref.mtx")
writeLines(rownames(counts), "ref-genes.txt")
writeLines(as.character(meta$CellType), "ref-labels.txt")
