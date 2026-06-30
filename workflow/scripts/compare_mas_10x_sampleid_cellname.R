suppressPackageStartupMessages(library(qs))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: compare_mas_10x_sampleid_cellname.R <mas_qs> <tenx_qs> <sample_id> <output_tsv>")
}

mas_qs <- args[[1]]
tenx_qs <- args[[2]]
sample_id <- args[[3]]
output_tsv <- args[[4]]

pick_sample_col <- function(meta, sample_id) {
  preferred <- c("sampleID", "sample_id", "sample_ID", "lib_ID", "PM_ID_10X", "PM_ID_MAS", "orig.ident")
  for (col in intersect(preferred, colnames(meta))) {
    values <- as.character(meta[[col]])
    if (sample_id %in% values) {
      return(col)
    }
  }
  for (col in colnames(meta)) {
    values <- as.character(meta[[col]])
    if (sample_id %in% values) {
      return(col)
    }
  }
  return(NA_character_)
}

get_cellname <- function(meta) {
  if ("cellname" %in% colnames(meta)) {
    return(as.character(meta$cellname))
  }
  return(rownames(meta))
}

normalize_barcode <- function(x) {
  x <- sub("^[^_]+_", "", x)
  x <- sub("-[0-9]+$", "", x)
  x
}

cat("[compare] reading MAS:", mas_qs, "\n")
obj01 <- qread(mas_qs)
mas_meta <- obj01@meta.data
rm(obj01)
gc()

cat("[compare] reading 10X:", tenx_qs, "\n")
obj02 <- qread(tenx_qs)
tenx_meta <- obj02@meta.data
rm(obj02)
gc()

mas_col <- pick_sample_col(mas_meta, sample_id)
tenx_col <- pick_sample_col(tenx_meta, sample_id)

if (is.na(mas_col)) {
  stop(paste0("Cannot find sample_id=", sample_id, " in MAS metadata columns: ", paste(colnames(mas_meta), collapse = ",")))
}
if (is.na(tenx_col)) {
  stop(paste0("Cannot find sample_id=", sample_id, " in 10X metadata columns: ", paste(colnames(tenx_meta), collapse = ",")))
}

mas_sub <- mas_meta[as.character(mas_meta[[mas_col]]) == sample_id, , drop = FALSE]
tenx_sub <- tenx_meta[as.character(tenx_meta[[tenx_col]]) == sample_id, , drop = FALSE]

mas_cellname <- unique(get_cellname(mas_sub))
tenx_cellname <- unique(get_cellname(tenx_sub))
mas_cellname <- mas_cellname[!is.na(mas_cellname) & mas_cellname != ""]
tenx_cellname <- tenx_cellname[!is.na(tenx_cellname) & tenx_cellname != ""]

direct_overlap <- intersect(mas_cellname, tenx_cellname)
mas_norm <- unique(normalize_barcode(mas_cellname))
tenx_norm <- unique(normalize_barcode(tenx_cellname))
normalized_overlap <- intersect(mas_norm, tenx_norm)

result <- data.frame(
  sample_id = sample_id,
  mas_sample_column = mas_col,
  tenx_sample_column = tenx_col,
  mas_cells = nrow(mas_sub),
  tenx_cells = nrow(tenx_sub),
  mas_unique_cellname = length(mas_cellname),
  tenx_unique_cellname = length(tenx_cellname),
  direct_cellname_overlap = length(direct_overlap),
  normalized_barcode_overlap = length(normalized_overlap),
  mas_direct_overlap_fraction = ifelse(length(mas_cellname) > 0, length(direct_overlap) / length(mas_cellname), NA),
  tenx_direct_overlap_fraction = ifelse(length(tenx_cellname) > 0, length(direct_overlap) / length(tenx_cellname), NA),
  mas_normalized_overlap_fraction = ifelse(length(mas_norm) > 0, length(normalized_overlap) / length(mas_norm), NA),
  tenx_normalized_overlap_fraction = ifelse(length(tenx_norm) > 0, length(normalized_overlap) / length(tenx_norm), NA),
  example_direct_overlap = paste(head(direct_overlap, 20), collapse = ";"),
  example_normalized_overlap = paste(head(normalized_overlap, 20), collapse = ";"),
  mas_metadata_columns = paste(colnames(mas_meta), collapse = ";"),
  tenx_metadata_columns = paste(colnames(tenx_meta), collapse = ";"),
  stringsAsFactors = FALSE
)

write.table(result, output_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
print(result)
