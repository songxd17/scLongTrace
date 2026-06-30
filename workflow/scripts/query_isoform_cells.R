#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("usage: query_isoform_cells.R <MAS_seurat.qs> <transcript_id> <output_prefix>")
}

qs_file <- args[[1]]
transcript_id <- args[[2]]
output_prefix <- args[[3]]

obj <- qs::qread(qs_file)
md <- obj@meta.data
mat <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "counts")
features <- rownames(mat)

feature_idx <- match(transcript_id, features)
if (is.na(feature_idx)) {
  stop("transcript not found: ", transcript_id)
}

vec <- mat[feature_idx, , drop = TRUE]
nonzero_idx <- which(vec > 0)

cell_ids <- as.character(md[colnames(mat), "ad_cellname"])
sample_ids <- as.character(md[colnames(mat), "lib_ID"])
cell_types <- if ("cell_type" %in% colnames(md)) as.character(md[colnames(mat), "cell_type"]) else rep("unknown", ncol(mat))
is_cancer <- ifelse(is.na(cell_types), "unknown", ifelse(cell_types == "PAAD", "yes", "no"))

dir.create(dirname(output_prefix), recursive = TRUE, showWarnings = FALSE)

summary_file <- paste0(output_prefix, ".summary.tsv")
cells_file <- paste0(output_prefix, ".cells.tsv")
sample_file <- paste0(output_prefix, ".by_sample.tsv")

all_thresholds <- c(1, 2, 3, 5)
threshold_counts <- sapply(all_thresholds, function(th) sum(vec >= th))

summary_df <- data.frame(
  transcript_id = transcript_id,
  total_cells_nonzero = sum(vec > 0),
  total_cells_signal_ge_1 = threshold_counts[[1]],
  total_cells_signal_ge_2 = threshold_counts[[2]],
  total_cells_signal_ge_3 = threshold_counts[[3]],
  total_cells_signal_ge_5 = threshold_counts[[4]],
  stringsAsFactors = FALSE
)
write.table(summary_df, file = summary_file, sep = "\t", quote = FALSE, row.names = FALSE)

if (length(nonzero_idx) > 0) {
  cells_df <- data.frame(
    sample_id = sample_ids[nonzero_idx],
    cell_id = cell_ids[nonzero_idx],
    cell_type = cell_types[nonzero_idx],
    is_cancer_cell = is_cancer[nonzero_idx],
    expr_value = as.numeric(vec[nonzero_idx]),
    stringsAsFactors = FALSE
  )
  cells_df <- cells_df[order(-cells_df$expr_value, cells_df$sample_id, cells_df$cell_id), ]
} else {
  cells_df <- data.frame(
    sample_id = character(),
    cell_id = character(),
    cell_type = character(),
    is_cancer_cell = character(),
    expr_value = numeric(),
    stringsAsFactors = FALSE
  )
}
write.table(cells_df, file = cells_file, sep = "\t", quote = FALSE, row.names = FALSE)

sample_df <- aggregate(
  list(
    n_cells_nonzero = rep(1L, nrow(cells_df)),
    n_cells_signal_ge_2 = cells_df$expr_value >= 2,
    n_cells_signal_ge_3 = cells_df$expr_value >= 3,
    n_cells_signal_ge_5 = cells_df$expr_value >= 5,
    n_cancer_cells = cells_df$is_cancer_cell == "yes"
  ),
  by = list(sample_id = cells_df$sample_id),
  FUN = sum
)

if (nrow(sample_df) > 0) {
  sample_df <- sample_df[order(-sample_df$n_cells_nonzero, sample_df$sample_id), ]
}
write.table(sample_df, file = sample_file, sep = "\t", quote = FALSE, row.names = FALSE)

cat("summary_file:", summary_file, "\n")
cat("cells_file:", cells_file, "\n")
cat("sample_file:", sample_file, "\n")
