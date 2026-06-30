suppressPackageStartupMessages(library(qs))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: inspect_10x_mas_ids.R <tenx_qs> <mas_qs> <output_txt>")
}

tenx_qs <- args[[1]]
mas_qs <- args[[2]]
output_txt <- args[[3]]

get_meta <- function(obj) obj@meta.data

sink(output_txt)

cat("reading 10X\n")
tenx <- qread(tenx_qs)
tenx_meta <- get_meta(tenx)
rm(tenx)
gc()

cat("reading MAS\n")
mas <- qread(mas_qs)
mas_meta <- get_meta(mas)
rm(mas)
gc()

cat("\n10X dimensions/meta:\n")
print(dim(tenx_meta))
cat("\n10X metadata columns:\n")
print(colnames(tenx_meta))
cat("\n10X PM_ID_10X table head:\n")
if ("PM_ID_10X" %in% colnames(tenx_meta)) print(head(sort(table(tenx_meta$PM_ID_10X), decreasing = TRUE), 30))
cat("\n10X lib_ID table head:\n")
if ("lib_ID" %in% colnames(tenx_meta)) print(head(sort(table(tenx_meta$lib_ID), decreasing = TRUE), 50))
cat("\n10X cellname examples:\n")
if ("cellname" %in% colnames(tenx_meta)) print(head(unique(as.character(tenx_meta$cellname)), 50))
cat("\n10X rowname examples:\n")
print(head(rownames(tenx_meta), 50))

cat("\nMAS dimensions/meta:\n")
print(dim(mas_meta))
cat("\nMAS metadata columns:\n")
print(colnames(mas_meta))
cat("\nMAS orig.ident table:\n")
if ("orig.ident" %in% colnames(mas_meta)) print(table(mas_meta$orig.ident))
cat("\nMAS rowname examples:\n")
print(head(rownames(mas_meta), 100))

cat("\nDirect overlap: 10X cellname vs MAS rownames\n")
if ("cellname" %in% colnames(tenx_meta)) {
  ov <- intersect(unique(as.character(tenx_meta$cellname)), rownames(mas_meta))
  cat("overlap_n=", length(ov), "\n", sep = "")
  print(head(ov, 50))
}

sink()
