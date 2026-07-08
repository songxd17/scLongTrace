#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) {
  stop("usage: assign_phylex_cells.R SC HP DATUM2NODE CELLS ASSIGNMENT")
}

suppressPackageStartupMessages(library(PhylExR))

sc <- read.delim(args[[1]], check.names = FALSE, stringsAsFactors = FALSE)
hp <- read.delim(args[[2]], check.names = FALSE, stringsAsFactors = FALSE)
datum2node <- read.delim(
  args[[3]], header = FALSE, col.names = c("ID", "Node"),
  check.names = FALSE, stringsAsFactors = FALSE
)
bursty_hp <- list(alpha = 0.01, beta = 0.01)
assigned <- AssignCellsBursty(
  sc, datum2node, bursty_hp, hp, include_normal_clone = FALSE
)
cell_order <- unique(sc$Cell)
nodes <- assigned$Node[match(cell_order, assigned$Cell)]
if (any(is.na(nodes))) {
  stop("PhylExR did not assign every cell")
}
dir.create(dirname(args[[4]]), recursive = TRUE, showWarnings = FALSE)
write.table(
  data.frame(cell_index = seq_along(cell_order) - 1L, cell_id = cell_order),
  args[[4]], sep = "\t", row.names = FALSE, quote = FALSE
)
writeLines(as.character(nodes), args[[5]])
