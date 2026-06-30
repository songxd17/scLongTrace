#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
obj <- qs::qread(args[[1]])
mf <- obj[["RNA"]]@meta.features
rn <- rownames(obj[["RNA"]])

cat("meta.features dims:", nrow(mf), ncol(mf), "\n")
cat("meta.features cols:\n")
cat(paste(colnames(mf), collapse = "\n"), "\n")
cat("feature name patterns:\n")
cat("ENST\t", sum(grepl("^ENST", rn)), "\n", sep = "")
cat("BambuTx\t", sum(grepl("BambuTx", rn)), "\n", sep = "")
cat("NM_\t", sum(grepl("^NM_", rn)), "\n", sep = "")
cat("first_ENST:\n")
enst <- rn[grepl("^ENST", rn)]
if (length(enst) > 0) {
  cat(paste(utils::head(enst, 20), collapse = "\n"), "\n")
}
cat("meta.features head:\n")
print(utils::head(mf, 5))
