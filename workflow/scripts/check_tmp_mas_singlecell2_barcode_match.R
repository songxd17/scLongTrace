suppressPackageStartupMessages(library(qs))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop("Usage: check_tmp_mas_singlecell2_barcode_match.R <obj1_qs> <obj2_qs> <obj1_lib> <obj2_lib> <output_tsv>")
}

obj1_qs <- args[[1]]
obj2_qs <- args[[2]]
obj1_lib <- args[[3]]
obj2_lib <- args[[4]]
output_tsv <- args[[5]]

reverse_complement <- function(x) {
  rc <- chartr("ACGTNacgtn", "TGCANtgcan", x)
  vapply(strsplit(rc, ""), function(z) paste(rev(z), collapse = ""), character(1))
}

after_underscore <- function(x) {
  sub("^[^_]*_", "", x)
}

get_meta <- function(obj) {
  if (!is.null(obj@meta.data)) {
    return(obj@meta.data)
  }
  if (!is.null(obj$meta.data)) {
    return(obj$meta.data)
  }
  stop("Cannot find meta.data")
}

get_cellname <- function(meta) {
  if ("cellname" %in% colnames(meta)) {
    return(as.character(meta$cellname))
  }
  rownames(meta)
}

cat("[check] reading obj1:", obj1_qs, "\n")
obj1 <- qread(obj1_qs)
meta1 <- get_meta(obj1)
rm(obj1)
gc()

cat("[check] reading obj2:", obj2_qs, "\n")
obj2 <- qread(obj2_qs)
meta2 <- get_meta(obj2)
rm(obj2)
gc()

if (!("lib_ID" %in% colnames(meta1))) {
  stop("obj1 meta.data has no lib_ID column")
}
if (!("lib_ID" %in% colnames(meta2))) {
  stop("obj2 meta.data has no lib_ID column")
}

sub1 <- meta1[as.character(meta1$lib_ID) == obj1_lib, , drop = FALSE]
sub2 <- meta2[as.character(meta2$lib_ID) == obj2_lib, , drop = FALSE]

rn1 <- rownames(sub1)
bc1 <- after_underscore(rn1)
bc1_plus1 <- paste0(bc1, "-1")
bc1_rc_plus1 <- paste0(reverse_complement(bc1), "-1")

cell2 <- unique(get_cellname(sub2))
cell2 <- cell2[!is.na(cell2) & cell2 != ""]

direct_overlap <- intersect(unique(bc1_plus1), cell2)
rc_overlap <- intersect(unique(bc1_rc_plus1), cell2)

result <- data.frame(
  obj1_lib_ID = obj1_lib,
  obj2_lib_ID = obj2_lib,
  obj1_cells = nrow(sub1),
  obj2_cells = nrow(sub2),
  obj1_unique_rownames = length(unique(rn1)),
  obj1_unique_after_underscore = length(unique(bc1)),
  obj2_unique_cellname = length(cell2),
  direct_after_underscore_plus1_overlap = length(direct_overlap),
  reverse_complement_plus1_overlap = length(rc_overlap),
  direct_overlap_fraction_obj1 = ifelse(length(unique(bc1_plus1)) > 0, length(direct_overlap) / length(unique(bc1_plus1)), NA),
  direct_overlap_fraction_obj2 = ifelse(length(cell2) > 0, length(direct_overlap) / length(cell2), NA),
  rc_overlap_fraction_obj1 = ifelse(length(unique(bc1_rc_plus1)) > 0, length(rc_overlap) / length(unique(bc1_rc_plus1)), NA),
  rc_overlap_fraction_obj2 = ifelse(length(cell2) > 0, length(rc_overlap) / length(cell2), NA),
  example_obj1_rowname = paste(head(rn1, 10), collapse = ";"),
  example_after_underscore_plus1 = paste(head(bc1_plus1, 10), collapse = ";"),
  example_rc_plus1 = paste(head(bc1_rc_plus1, 10), collapse = ";"),
  example_obj2_cellname = paste(head(cell2, 10), collapse = ";"),
  example_direct_overlap = paste(head(direct_overlap, 20), collapse = ";"),
  example_rc_overlap = paste(head(rc_overlap, 20), collapse = ";"),
  stringsAsFactors = FALSE
)

write.table(result, output_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
print(result)
