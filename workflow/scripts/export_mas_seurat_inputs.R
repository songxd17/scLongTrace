#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("usage: export_mas_seurat_inputs.R <MAS_seurat.qs> <cell_type_out.tsv> <isoform_out.tsv.gz> <min_signal>")
}

qs_file <- args[[1]]
cell_type_out <- args[[2]]
isoform_out <- args[[3]]
min_signal <- as.numeric(args[[4]])
isoform_tmp <- paste0(isoform_out, ".tmp.", Sys.getpid())

obj <- qs::qread(qs_file)
md <- obj@meta.data

required_cols <- c("lib_ID", "ad_cellname", "cell_type")
missing_cols <- setdiff(required_cols, colnames(md))
if (length(missing_cols) > 0) {
  stop("missing metadata columns: ", paste(missing_cols, collapse = ","))
}

cell_type <- as.character(md$cell_type)
is_cancer <- ifelse(is.na(cell_type), "unknown", ifelse(cell_type == "PAAD", "yes", "no"))

cell_df <- data.frame(
  sample_id = as.character(md$lib_ID),
  cell_id = as.character(md$ad_cellname),
  cell_type = cell_type,
  is_cancer_cell = is_cancer,
  sample_ID_short = if ("sample_ID" %in% colnames(md)) as.character(md$sample_ID) else "",
  seurat_cell_id = rownames(md),
  barcode = if ("barcode" %in% colnames(md)) as.character(md$barcode) else "",
  stringsAsFactors = FALSE
)

dir.create(dirname(cell_type_out), recursive = TRUE, showWarnings = FALSE)
write.table(cell_df, file = cell_type_out, sep = "\t", quote = FALSE, row.names = FALSE)

mat <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "counts")
features <- rownames(mat)
cells <- colnames(mat)
cell_to_sample <- as.character(md[cells, "lib_ID"])
cell_to_id <- as.character(md[cells, "ad_cellname"])
gene_ids <- ifelse(
  grepl("-ENST", features),
  sub("-ENST.*$", "", features),
  sub("-BambuTx.*$", "", features)
)
is_novel_feature <- ifelse(grepl("ENST", features), "false", "true")

dir.create(dirname(isoform_out), recursive = TRUE, showWarnings = FALSE)
if (file.exists(isoform_tmp)) {
  unlink(isoform_tmp)
}
con <- if (grepl("\\.gz$", isoform_out)) gzfile(isoform_tmp, open = "wt") else file(isoform_tmp, open = "wt")
con_open <- TRUE
on.exit({
  if (exists("con_open") && con_open) {
    close(con)
  }
  if (file.exists(isoform_tmp)) {
    unlink(isoform_tmp)
  }
}, add = TRUE)
writeLines("sample_id\tcell_id\ttranscript_id\tgene_id\texpr_value\tis_novel", con)

p <- mat@p
i <- mat@i
x <- mat@x

for (j in seq_len(ncol(mat))) {
  start <- p[j] + 1L
  end <- p[j + 1L]
  if (start > end) {
    next
  }
  idx <- start:end
  keep <- idx[x[idx] > min_signal]
  if (length(keep) == 0) {
    next
  }
  feature_idx <- i[keep] + 1L
  out <- paste(
    cell_to_sample[j],
    cell_to_id[j],
    features[feature_idx],
    gene_ids[feature_idx],
    signif(x[keep], 6),
    is_novel_feature[feature_idx],
    sep = "\t"
  )
  writeLines(out, con)
}

close(con)
con_open <- FALSE

if (grepl("\\.gz$", isoform_out)) {
  status <- system2("gzip", c("-t", isoform_tmp))
  if (!identical(status, 0L)) {
    stop("gzip integrity check failed for temporary isoform output: ", isoform_tmp)
  }
}

if (file.exists(isoform_out)) {
  backup <- paste0(isoform_out, ".bak.", format(Sys.time(), "%Y%m%d%H%M%S"))
  file.rename(isoform_out, backup)
}
if (!file.rename(isoform_tmp, isoform_out)) {
  stop("failed to move temporary isoform output into place: ", isoform_out)
}
