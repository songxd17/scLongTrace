suppressPackageStartupMessages(library(qs))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: compare_mas_10x_cell_counts_by_sample.R <mas_qs> <tenx_qs> <output_tsv>")
}

mas_qs <- args[[1]]
tenx_qs <- args[[2]]
output_tsv <- args[[3]]

get_meta <- function(path, label) {
  cat("[compare] reading", label, path, "\n")
  obj <- qread(path)
  meta <- obj@meta.data
  rm(obj)
  gc()
  if (!("sample_ID" %in% colnames(meta))) {
    stop(label, " metadata has no sample_ID column")
  }
  if (!("cellname" %in% colnames(meta))) {
    stop(label, " metadata has no cellname column")
  }
  meta$sample_ID <- as.character(meta$sample_ID)
  meta$cellname <- as.character(meta$cellname)
  meta
}

mas_meta <- get_meta(mas_qs, "MAS")
tenx_meta <- get_meta(tenx_qs, "10X")

samples <- sort(unique(c(mas_meta$sample_ID, tenx_meta$sample_ID)))
samples <- samples[!is.na(samples) & samples != ""]

rows <- lapply(samples, function(sid) {
  mas_cells <- mas_meta$cellname[mas_meta$sample_ID == sid]
  tenx_cells <- tenx_meta$cellname[tenx_meta$sample_ID == sid]
  mas_unique <- unique(mas_cells[!is.na(mas_cells) & mas_cells != ""])
  tenx_unique <- unique(tenx_cells[!is.na(tenx_cells) & tenx_cells != ""])
  overlap <- length(intersect(mas_unique, tenx_unique))
  data.frame(
    sample_ID = sid,
    MAS_cells = length(mas_cells),
    X10_cells = length(tenx_cells),
    MAS_unique_cellname = length(mas_unique),
    X10_unique_cellname = length(tenx_unique),
    overlap = overlap,
    MAS_overlap = ifelse(length(mas_unique) > 0, overlap / length(mas_unique), NA),
    X10_overlap = ifelse(length(tenx_unique) > 0, overlap / length(tenx_unique), NA),
    stringsAsFactors = FALSE
  )
})

result <- do.call(rbind, rows)
names(result) <- sub("^X10", "10X", names(result))

write.table(result, output_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
print(result)
