#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 8) {
  stop(paste(
    "usage: run_caisc.R ALT DP BINARY CNV_PROFILE N_CLUSTERS",
    "ASSIGNMENT INTEGRATED MERGE"
  ))
}

alt_path <- args[[1]]
dp_path <- args[[2]]
binary_path <- args[[3]]
cnv_path <- args[[4]]
n_clusters <- as.integer(args[[5]])
assignment_path <- args[[6]]
integrated_path <- args[[7]]
merge_path <- args[[8]]

suppressPackageStartupMessages(library(CAISC))

read_variant_matrix <- function(path) {
  value <- read.delim(
    path, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE
  )
  as.matrix(value)
}

X <- read_variant_matrix(alt_path)
N <- read_variant_matrix(dp_path)
Z <- read_variant_matrix(binary_path)
storage.mode(X) <- "numeric"
storage.mode(N) <- "numeric"
storage.mode(Z) <- "numeric"

cells <- colnames(X)
cnv <- read.delim(
  cnv_path, check.names = FALSE, stringsAsFactors = FALSE
)
if (ncol(cnv) < 2) {
  stop("CNV profile requires cell_id plus numeric features")
}
rownames(cnv) <- cnv[[1]]
cnv <- as.matrix(cnv[, -1, drop = FALSE])
storage.mode(cnv) <- "numeric"
overlap <- cells[cells %in% rownames(cnv)]
if (length(overlap) < 3) {
  stop("fewer than three cells overlap SNV and CNV inputs")
}

X <- X[, overlap, drop = FALSE]
N <- N[, overlap, drop = FALSE]
Z <- Z[, overlap, drop = FALSE]
X[is.na(X)] <- 0
N[is.na(N)] <- 0

snv_dist <- as.matrix(CAISC:::DENDRO.dist(
  X, N, Z, show.progress = FALSE
))
rownames(snv_dist) <- overlap
colnames(snv_dist) <- overlap

cnv_scaled <- scale(cnv[overlap, , drop = FALSE])
cnv_scaled[is.na(cnv_scaled)] <- 0
cnv_dist <- as.matrix(dist(cnv_scaled))
rownames(cnv_dist) <- overlap
colnames(cnv_dist) <- overlap

integrated <- CAISC::createIntegratedMatrix(cnv_dist, snv_dist)
tree <- hclust(as.dist(integrated), method = "ward.D2")
n_clusters <- min(max(2L, n_clusters), length(overlap))
labels <- cutree(tree, k = n_clusters)

dir.create(dirname(assignment_path), recursive = TRUE, showWarnings = FALSE)
writeLines(as.character(labels[overlap]), assignment_path)
write.table(
  cbind(cell_id = rownames(integrated), integrated),
  integrated_path,
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
merge_table <- data.frame(
  merge_step = seq_len(nrow(tree$merge)),
  left = tree$merge[, 1],
  right = tree$merge[, 2],
  height = tree$height
)
write.table(
  merge_table, merge_path, sep = "\t", row.names = FALSE, quote = FALSE
)
