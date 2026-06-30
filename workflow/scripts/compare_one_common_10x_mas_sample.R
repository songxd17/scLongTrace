suppressPackageStartupMessages(library(qs))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: compare_one_common_10x_mas_sample.R <tenx_qs> <mas_qs> <output_tsv>")
}

tenx_qs <- args[[1]]
mas_qs <- args[[2]]
output_tsv <- args[[3]]

canonical_mas_prefix <- function(x) {
  sub("^([0-9]{8})([A-Za-z]+)$", "\\2\\1", x)
}

clean_barcode <- function(x) {
  x <- sub("^[^_]+_", "", x)
  x <- sub("-[0-9]+$", "", x)
  x
}

tenx <- qread(tenx_qs)
tenx_meta <- tenx@meta.data
rm(tenx)
gc()

mas <- qread(mas_qs)
mas_meta <- mas@meta.data
rm(mas)
gc()

mas_prefix <- sub("_.*$", "", rownames(mas_meta))
mas_canonical <- canonical_mas_prefix(mas_prefix)

tenx_sample_values <- unique(c(
  if ("PM_ID_10X" %in% colnames(tenx_meta)) as.character(tenx_meta$PM_ID_10X) else character(),
  if ("lib_ID" %in% colnames(tenx_meta)) as.character(tenx_meta$lib_ID) else character()
))
tenx_sample_values <- tenx_sample_values[!is.na(tenx_sample_values) & tenx_sample_values != ""]

common_samples <- intersect(unique(mas_canonical), tenx_sample_values)
if (length(common_samples) == 0) {
  stop("No common sample found between MAS rowname prefixes and 10X PM_ID_10X/lib_ID")
}

chosen <- common_samples[1]
mas_original_prefix <- unique(mas_prefix[mas_canonical == chosen])[1]

if ("PM_ID_10X" %in% colnames(tenx_meta) && chosen %in% unique(as.character(tenx_meta$PM_ID_10X))) {
  tenx_col <- "PM_ID_10X"
} else {
  tenx_col <- "lib_ID"
}

tenx_sub <- tenx_meta[as.character(tenx_meta[[tenx_col]]) == chosen, , drop = FALSE]
mas_sub <- mas_meta[mas_prefix == mas_original_prefix, , drop = FALSE]

tenx_cellname <- unique(as.character(tenx_sub$cellname))
mas_raw_ids <- unique(rownames(mas_sub))

direct_overlap <- intersect(tenx_cellname, mas_raw_ids)

tenx_clean <- unique(clean_barcode(tenx_cellname))
mas_clean <- unique(clean_barcode(mas_raw_ids))
clean_overlap <- intersect(tenx_clean, mas_clean)

result <- data.frame(
  chosen_common_sample = chosen,
  tenx_sample_column = tenx_col,
  mas_rowname_prefix = mas_original_prefix,
  tenx_cells = nrow(tenx_sub),
  mas_cells = nrow(mas_sub),
  tenx_unique_cellname = length(tenx_cellname),
  mas_unique_rownames = length(mas_raw_ids),
  direct_overlap_cellname_vs_mas_rownames = length(direct_overlap),
  normalized_barcode_overlap = length(clean_overlap),
  tenx_normalized_overlap_fraction = ifelse(length(tenx_clean) > 0, length(clean_overlap) / length(tenx_clean), NA),
  mas_normalized_overlap_fraction = ifelse(length(mas_clean) > 0, length(clean_overlap) / length(mas_clean), NA),
  example_direct_overlap = paste(head(direct_overlap, 20), collapse = ";"),
  example_normalized_overlap = paste(head(clean_overlap, 20), collapse = ";"),
  all_common_samples = paste(common_samples, collapse = ";"),
  stringsAsFactors = FALSE
)

write.table(result, output_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
print(result)
