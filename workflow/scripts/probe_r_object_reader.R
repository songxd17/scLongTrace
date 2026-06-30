suppressPackageStartupMessages({
  if (requireNamespace("qs", quietly = TRUE)) library(qs)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: probe_r_object_reader.R <path>")
}

path <- args[[1]]
cat("path:", path, "\n")
cat("file.exists:", file.exists(path), "\n")
cat("size:", file.info(path)$size, "\n")

try_reader <- function(label, expr) {
  cat("\n==", label, "==\n")
  out <- tryCatch({
    obj <- force(expr)
    cat("class:", paste(class(obj), collapse = ","), "\n")
    if (!is.null(obj@meta.data)) {
      cat("meta dim:", paste(dim(obj@meta.data), collapse = " x "), "\n")
      cat("meta cols:", paste(colnames(obj@meta.data), collapse = ";"), "\n")
    }
    TRUE
  }, error = function(e) {
    cat("ERROR:", conditionMessage(e), "\n")
    FALSE
  })
  invisible(out)
}

if (requireNamespace("qs", quietly = TRUE)) {
  try_reader("qs::qread", qs::qread(path))
}
try_reader("readRDS", readRDS(path))
try_reader("load", {
  e <- new.env()
  nm <- load(path, envir = e)
  cat("loaded names:", paste(nm, collapse = ","), "\n")
  e[[nm[[1]]]]
})

if (requireNamespace("qs2", quietly = TRUE)) {
  try_reader("qs2::qs_read", qs2::qs_read(path))
}
