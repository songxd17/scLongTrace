#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(qs)
  library(SeuratObject)
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop(
    "Usage: summarize_seurat_features_by_lib.R ",
    "<seurat.qs> <assay> <feature_regex> <output_prefix>"
  )
}

input_qs <- args[[1]]
assay_name <- args[[2]]
feature_regex <- args[[3]]
output_prefix <- args[[4]]

obj <- qread(input_qs)
features <- rownames(obj[[assay_name]])
selected <- features[grepl(feature_regex, features)]
if (length(selected) == 0) {
  stop("No features matched: ", feature_regex)
}

cat("selected features:", paste(selected, collapse = ","), "\n")
cat(
  "meta.features columns:",
  paste(colnames(obj[[assay_name]]@meta.data), collapse = ","),
  "\n"
)

counts <- GetAssayData(obj, assay = assay_name, layer = "counts")
metadata <- obj@meta.data
if (!"lib_ID" %in% colnames(metadata)) {
  stop("Seurat metadata does not contain lib_ID")
}

records <- list()
record_index <- 0L
for (lib_id in sort(unique(as.character(metadata$lib_ID)))) {
  cells <- rownames(metadata)[as.character(metadata$lib_ID) == lib_id]
  values <- counts[selected, cells, drop = FALSE]
  for (feature_id in selected) {
    current <- values[feature_id, , drop = TRUE]
    record_index <- record_index + 1L
    records[[record_index]] <- data.frame(
      lib_ID = lib_id,
      feature_id = feature_id,
      n_cells = length(cells),
      n_positive_cells = sum(current > 0),
      total_signal = sum(current),
      max_signal = if (length(current)) max(current) else 0,
      stringsAsFactors = FALSE
    )
  }
}

summary_table <- do.call(rbind, records)
write.table(
  summary_table,
  paste0(output_prefix, ".by_lib.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

feature_metadata <- obj[[assay_name]]@meta.data
if (nrow(feature_metadata) > 0) {
  feature_metadata <- feature_metadata[selected, , drop = FALSE]
  feature_metadata$feature_id <- rownames(feature_metadata)
} else {
  feature_metadata <- data.frame(feature_id = selected)
}
write.table(
  feature_metadata,
  paste0(output_prefix, ".feature_metadata.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
