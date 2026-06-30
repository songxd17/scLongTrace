#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
obj <- qs::qread(args[[1]])
mat <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "counts")
vals <- mat@x
cat("nnz_total:", length(vals), "\n")
for (thr in c(1, 2, 3, 5, 10)) {
  cat("nnz_ge_", thr, ":", sum(vals >= thr), "\n", sep = "")
}
cat("value_summary:\n")
print(summary(vals))
