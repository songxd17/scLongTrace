suppressPackageStartupMessages({
  library(qs)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: compare_10x_mas_cellnames.R <tenx_qs> <mas_qs> <output_tsv>")
}

tenx_qs <- args[[1]]
mas_qs <- args[[2]]
output_tsv <- args[[3]]

get_meta <- function(obj) {
  if (!is.null(obj@meta.data)) {
    return(obj@meta.data)
  }
  if (!is.null(obj$meta.data)) {
    return(obj$meta.data)
  }
  stop("Cannot find metadata in object")
}

cat("[compare] reading 10X object:", tenx_qs, "\n")
tenx <- qread(tenx_qs)
tenx_meta <- get_meta(tenx)
rm(tenx)
gc()

cat("[compare] reading MAS object:", mas_qs, "\n")
mas <- qread(mas_qs)
mas_meta <- get_meta(mas)
rm(mas)
gc()

cat("[compare] 10X cells:", nrow(tenx_meta), "metadata columns:", ncol(tenx_meta), "\n")
cat("[compare] MAS cells:", nrow(mas_meta), "metadata columns:", ncol(mas_meta), "\n")

get_cell_ids <- function(meta) {
  if ("cellname" %in% colnames(meta)) {
    return(list(ids = as.character(meta$cellname), source = "cellname"))
  }
  return(list(ids = rownames(meta), source = "metadata_rownames"))
}

sample_like <- unique(c(
  "PM_ID_10X", "PM_ID_MAS", "lib_ID", "sample", "sample_id", "Sample",
  "orig.ident", "patient", "patient_id", "ID", "ID_MAS"
))

candidate_columns <- function(meta) {
  cols <- colnames(meta)
  cols[vapply(cols, function(col) {
    x <- meta[[col]]
    if (!(is.character(x) || is.factor(x))) {
      return(FALSE)
    }
    n <- length(unique(as.character(x)))
    n > 0 && n <= 1000
  }, logical(1))]
}

tenx_candidate_cols <- unique(c(intersect(sample_like, colnames(tenx_meta)), candidate_columns(tenx_meta)))
mas_candidate_cols <- unique(c(intersect(sample_like, colnames(mas_meta)), candidate_columns(mas_meta)))

candidate_pairs <- list()
for (tenx_col in tenx_candidate_cols) {
  tenx_values <- unique(as.character(tenx_meta[[tenx_col]]))
  tenx_values <- tenx_values[!is.na(tenx_values) & tenx_values != ""]
  for (mas_col in mas_candidate_cols) {
    mas_values <- unique(as.character(mas_meta[[mas_col]]))
    mas_values <- mas_values[!is.na(mas_values) & mas_values != ""]
    common <- intersect(tenx_values, mas_values)
    if (length(common) > 0) {
      candidate_pairs[[length(candidate_pairs) + 1]] <- data.frame(
        tenx_col = tenx_col,
        mas_col = mas_col,
        common_n = length(common),
        common_values = paste(common, collapse = ";"),
        stringsAsFactors = FALSE
      )
    }
  }
}

if (length(candidate_pairs) == 0) {
  write.table(
    data.frame(
      status = "no_common_sample_value",
      tenx_cells = nrow(tenx_meta),
      mas_cells = nrow(mas_meta),
      tenx_columns = paste(colnames(tenx_meta), collapse = ";"),
      mas_columns = paste(colnames(mas_meta), collapse = ";"),
      tenx_cell_id_source = get_cell_ids(tenx_meta)$source,
      mas_cell_id_source = get_cell_ids(mas_meta)$source
    ),
    output_tsv, sep = "\t", quote = FALSE, row.names = FALSE
  )
  stop("No common sample value found in sample-like metadata columns")
}

pairs <- do.call(rbind, candidate_pairs)
pairs <- pairs[order(-pairs$common_n, pairs$tenx_col, pairs$mas_col), ]

chosen <- pairs[1, ]
sample_value <- strsplit(chosen$common_values, ";", fixed = TRUE)[[1]][1]

tenx_sub <- tenx_meta[as.character(tenx_meta[[chosen$tenx_col]]) == sample_value, , drop = FALSE]
mas_sub <- mas_meta[as.character(mas_meta[[chosen$mas_col]]) == sample_value, , drop = FALSE]

tenx_cell_ids <- get_cell_ids(tenx_sub)
mas_cell_ids <- get_cell_ids(mas_sub)

tenx_cellname <- unique(as.character(tenx_cell_ids$ids))
mas_cellname <- unique(as.character(mas_cell_ids$ids))
tenx_cellname <- tenx_cellname[!is.na(tenx_cellname) & tenx_cellname != ""]
mas_cellname <- mas_cellname[!is.na(mas_cellname) & mas_cellname != ""]
overlap <- intersect(tenx_cellname, mas_cellname)

result <- data.frame(
  chosen_sample_value = sample_value,
  tenx_sample_column = chosen$tenx_col,
  mas_sample_column = chosen$mas_col,
  tenx_cells_in_sample = nrow(tenx_sub),
  mas_cells_in_sample = nrow(mas_sub),
  tenx_unique_cellname = length(tenx_cellname),
  mas_unique_cellname = length(mas_cellname),
  overlapping_cellname = length(overlap),
  tenx_cell_id_source = tenx_cell_ids$source,
  mas_cell_id_source = mas_cell_ids$source,
  tenx_metadata_columns = paste(colnames(tenx_meta), collapse = ";"),
  mas_metadata_columns = paste(colnames(mas_meta), collapse = ";"),
  tenx_overlap_fraction = ifelse(length(tenx_cellname) > 0, length(overlap) / length(tenx_cellname), NA),
  mas_overlap_fraction = ifelse(length(mas_cellname) > 0, length(overlap) / length(mas_cellname), NA),
  example_overlapping_cellnames = paste(head(overlap, 20), collapse = ";"),
  all_candidate_pair_summary = paste(
    paste(pairs$tenx_col, pairs$mas_col, pairs$common_n, sep = ":"),
    collapse = ";"
  ),
  stringsAsFactors = FALSE
)

write.table(result, output_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
print(result)
