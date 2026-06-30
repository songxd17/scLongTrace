suppressPackageStartupMessages(library(qs))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: inspect_mas_cellname_relationships.R <mas_qs> <output_prefix>")
}

mas_qs <- args[[1]]
output_prefix <- args[[2]]

obj <- qread(mas_qs)
meta <- obj@meta.data
rm(obj)
gc()

required <- c("sample_ID", "ad_cellname", "cellname", "cellname_ori", "barcode")
missing <- setdiff(required, colnames(meta))
if (length(missing) > 0) {
  stop(paste("Missing columns:", paste(missing, collapse = ",")))
}

clean_ad <- function(x) {
  # MAS AD/cellSNP names often carry a sample prefix before the first underscore.
  sub("^[^_]+_", "", x)
}

remove_dash_suffix <- function(x) {
  sub("-[0-9]+$", "", x)
}

add_dash1 <- function(x) {
  ifelse(grepl("-[0-9]+$", x), x, paste0(x, "-1"))
}

reverse_complement <- function(x) {
  rc <- chartr("ACGTNacgtn", "TGCANtgcan", x)
  vapply(strsplit(rc, ""), function(z) paste(rev(z), collapse = ""), character(1))
}

df <- data.frame(
  rowname = rownames(meta),
  sample_ID = as.character(meta$sample_ID),
  ad_cellname = as.character(meta$ad_cellname),
  cellname = as.character(meta$cellname),
  cellname_ori = as.character(meta$cellname_ori),
  barcode = as.character(meta$barcode),
  stringsAsFactors = FALSE
)

df$ad_no_prefix <- clean_ad(df$ad_cellname)
df$ad_no_prefix_dash1 <- add_dash1(df$ad_no_prefix)
df$cellname_no_dash <- remove_dash_suffix(df$cellname)
df$cellname_ori_dash1 <- add_dash1(df$cellname_ori)
df$barcode_dash1 <- add_dash1(df$barcode)
df$barcode_rc <- reverse_complement(df$barcode)
df$barcode_rc_dash1 <- add_dash1(df$barcode_rc)
df$ad_endswith_barcode <- endsWith(df$ad_cellname, df$barcode)

summary <- data.frame(
  n_cells = nrow(df),
  unique_sample_ID = length(unique(df$sample_ID)),
  unique_ad_cellname = length(unique(df$ad_cellname)),
  unique_cellname = length(unique(df$cellname)),
  unique_cellname_ori = length(unique(df$cellname_ori)),
  unique_barcode = length(unique(df$barcode)),
  ad_cellname_equals_cellname = sum(df$ad_cellname == df$cellname, na.rm = TRUE),
  ad_no_prefix_equals_cellname = sum(df$ad_no_prefix == df$cellname, na.rm = TRUE),
  ad_no_prefix_dash1_equals_cellname = sum(df$ad_no_prefix_dash1 == df$cellname, na.rm = TRUE),
  cellname_ori_equals_cellname = sum(df$cellname_ori == df$cellname, na.rm = TRUE),
  cellname_ori_dash1_equals_cellname = sum(df$cellname_ori_dash1 == df$cellname, na.rm = TRUE),
  cellname_no_dash_equals_cellname_ori = sum(df$cellname_no_dash == df$cellname_ori, na.rm = TRUE),
  barcode_equals_cellname = sum(df$barcode == df$cellname, na.rm = TRUE),
  barcode_dash1_equals_cellname = sum(df$barcode_dash1 == df$cellname, na.rm = TRUE),
  barcode_equals_cellname_ori = sum(df$barcode == df$cellname_ori, na.rm = TRUE),
  barcode_equals_ad_no_prefix = sum(df$barcode == df$ad_no_prefix, na.rm = TRUE),
  barcode_rc_dash1_equals_cellname = sum(df$barcode_rc_dash1 == df$cellname, na.rm = TRUE),
  ad_cellname_endswith_barcode = sum(df$ad_endswith_barcode, na.rm = TRUE),
  rowname_equals_ad_cellname = sum(df$rowname == df$ad_cellname, na.rm = TRUE),
  rowname_equals_cellname = sum(df$rowname == df$cellname, na.rm = TRUE),
  stringsAsFactors = FALSE
)

sample_summary <- do.call(rbind, lapply(split(df, df$sample_ID), function(x) {
  data.frame(
    sample_ID = x$sample_ID[1],
    n_cells = nrow(x),
    unique_ad_cellname = length(unique(x$ad_cellname)),
    unique_cellname = length(unique(x$cellname)),
    unique_cellname_ori = length(unique(x$cellname_ori)),
    unique_barcode = length(unique(x$barcode)),
    ad_no_prefix_dash1_equals_cellname = sum(x$ad_no_prefix_dash1 == x$cellname, na.rm = TRUE),
    cellname_ori_dash1_equals_cellname = sum(x$cellname_ori_dash1 == x$cellname, na.rm = TRUE),
    cellname_no_dash_equals_cellname_ori = sum(x$cellname_no_dash == x$cellname_ori, na.rm = TRUE),
    barcode_dash1_equals_cellname = sum(x$barcode_dash1 == x$cellname, na.rm = TRUE),
    barcode_equals_cellname_ori = sum(x$barcode == x$cellname_ori, na.rm = TRUE),
    barcode_equals_ad_no_prefix = sum(x$barcode == x$ad_no_prefix, na.rm = TRUE),
    barcode_rc_dash1_equals_cellname = sum(x$barcode_rc_dash1 == x$cellname, na.rm = TRUE),
    ad_cellname_endswith_barcode = sum(x$ad_endswith_barcode, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))

examples <- head(df[, c(
  "rowname", "sample_ID", "ad_cellname", "ad_no_prefix", "ad_no_prefix_dash1",
  "cellname", "cellname_ori", "cellname_ori_dash1", "cellname_no_dash",
  "barcode", "barcode_dash1", "barcode_rc_dash1", "ad_endswith_barcode"
)], 100)

write.table(summary, paste0(output_prefix, ".summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sample_summary, paste0(output_prefix, ".by_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(examples, paste0(output_prefix, ".examples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

print(summary)
cat("\nExamples:\n")
print(head(examples, 20))
