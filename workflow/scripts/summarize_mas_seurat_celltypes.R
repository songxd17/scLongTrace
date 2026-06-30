#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
obj <- qs::qread(args[[1]])
md <- obj@meta.data
cols <- c("lib_ID", "sample_ID", "cell_type", "cell_type_from_singlecell2", "sample_type")
cols <- cols[cols %in% colnames(md)]
cat("columns:", paste(cols, collapse = ","), "\n")
cat("cell_type_counts:\n")
print(sort(table(md$cell_type, useNA = "ifany"), decreasing = TRUE))
if ("cell_type_from_singlecell2" %in% colnames(md)) {
  cat("cell_type_from_singlecell2_counts:\n")
  print(sort(table(md$cell_type_from_singlecell2, useNA = "ifany"), decreasing = TRUE))
}
cat("lib_ID_counts:\n")
print(sort(table(md$lib_ID, useNA = "ifany"), decreasing = TRUE))
