#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
  echo "Usage: $0 <project_dir> <seurat_qs> <output_tsv>" >&2
  exit 1
fi

PROJECT_DIR="$1"
SEURAT_QS="$2"
OUTPUT_TSV="$3"
RSCRIPT="${SC_LONGTRACE_RSCRIPT:-Rscript}"

mkdir -p "$(dirname "${OUTPUT_TSV}")"
"${RSCRIPT}" "${PROJECT_DIR}/workflow/scripts/inspect_mas_golm1_features.R" \
  "${SEURAT_QS}" \
  "${OUTPUT_TSV}"
