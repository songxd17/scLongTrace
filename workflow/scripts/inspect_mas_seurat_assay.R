#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
obj <- qs::qread(args[[1]])
assay <- obj[["RNA"]]
cat("assay_class:", paste(class(assay), collapse = ","), "\n")
cat("assay_slots:", paste(slotNames(assay), collapse = ","), "\n")
if ("layers" %in% slotNames(assay)) {
  cat("layers:", paste(names(assay@layers), collapse = ","), "\n")
}
mat <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "counts")
cat("matrix_class:", paste(class(mat), collapse = ","), "\n")
cat("dim:", paste(dim(mat), collapse = "x"), "\n")
cat("nonzero:", Matrix::nnzero(mat), "\n")
cat("feature_count:", length(rownames(mat)), "\n")
cat("cell_count:", length(colnames(mat)), "\n")
feature_nonzero <- Matrix::rowSums(mat > 0)
cat("features_nonzero_ge_5_cells:", sum(feature_nonzero >= 5), "\n")
cat("features_nonzero_ge_10_cells:", sum(feature_nonzero >= 10), "\n")
cat("features_nonzero_ge_20_cells:", sum(feature_nonzero >= 20), "\n")
cat("features_nonzero_ge_50_cells:", sum(feature_nonzero >= 50), "\n")
