#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("usage: inspect_mas_seurat_qs.R <MAS_seurat.qs>")
}

qs_file <- args[[1]]

cat("R:", R.version.string, "\n")
cat("qs_available:", requireNamespace("qs", quietly = TRUE), "\n")
cat("Seurat_available:", requireNamespace("Seurat", quietly = TRUE), "\n")
cat("SeuratObject_available:", requireNamespace("SeuratObject", quietly = TRUE), "\n")

obj <- qs::qread(qs_file)
cat("object_class:", paste(class(obj), collapse = ","), "\n")
cat("object_dim:", paste(dim(obj), collapse = "x"), "\n")

if ("Seurat" %in% class(obj)) {
  cat("assays:", paste(names(obj@assays), collapse = ","), "\n")
  cat("default_assay:", SeuratObject::DefaultAssay(obj), "\n")
  cat("reductions:", paste(names(obj@reductions), collapse = ","), "\n")
  cat("metadata_nrow:", nrow(obj@meta.data), "\n")
  cat("metadata_ncol:", ncol(obj@meta.data), "\n")
  cat("metadata_columns:\n")
  cat(paste(colnames(obj@meta.data), collapse = "\n"), "\n")
  cat("metadata_head:\n")
  print(utils::head(obj@meta.data[, seq_len(min(12, ncol(obj@meta.data))), drop = FALSE], 3))
  if ("orig.ident" %in% colnames(obj@meta.data)) {
    cat("orig.ident_counts:\n")
    print(table(obj@meta.data$orig.ident, useNA = "ifany"))
  }
  if ("sample_id" %in% colnames(obj@meta.data)) {
    cat("sample_id_counts:\n")
    print(table(obj@meta.data$sample_id, useNA = "ifany"))
  }
  for (assay in names(obj@assays)) {
    cat("assay:", assay, "\n")
    cat("features:", nrow(obj[[assay]]), "cells:", ncol(obj[[assay]]), "\n")
    cat("feature_head:", paste(utils::head(rownames(obj[[assay]]), 10), collapse = ","), "\n")
  }
}
