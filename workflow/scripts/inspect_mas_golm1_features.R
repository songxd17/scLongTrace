#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(qs)
  library(SeuratObject)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: inspect_mas_golm1_features.R <seurat.qs> <output.tsv>")
}

input_qs <- args[[1]]
output_tsv <- args[[2]]
obj <- qread(input_qs)

cat("class:", paste(class(obj), collapse = ","), "\n")
cat("dimensions:", paste(dim(obj), collapse = " x "), "\n")
cat("assays:", paste(Assays(obj), collapse = ","), "\n")
cat("metadata columns:", paste(colnames(obj@meta.data), collapse = ","), "\n")

for (field in c("lib_ID", "sample_id", "sampleID", "sample_ID")) {
  if (field %in% colnames(obj@meta.data)) {
    values <- sort(unique(as.character(obj@meta.data[[field]])))
    cat(field, "values:", paste(values, collapse = ","), "\n")
  }
}

records <- list()
for (assay_name in Assays(obj)) {
  features <- rownames(obj[[assay_name]])
  hits <- features[grepl("GOLM1|BambuTx30588", features, ignore.case = TRUE)]
  cat(
    "assay:", assay_name,
    "features:", length(features),
    "GOLM1 hits:", length(hits), "\n"
  )
  if (length(hits) > 0) {
    records[[assay_name]] <- data.frame(
      assay = assay_name,
      feature_id = hits,
      stringsAsFactors = FALSE
    )
  }
}

if (length(records) == 0) {
  output <- data.frame(assay = character(), feature_id = character())
} else {
  output <- do.call(rbind, records)
}
write.table(
  output,
  output_tsv,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
