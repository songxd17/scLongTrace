#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 5 ]]; then
  echo "Usage: $0 <project_dir> <seurat_qs> <assay> <feature_regex> <output_prefix>" >&2
  exit 1
fi

PROJECT_DIR="$1"
SEURAT_QS="$2"
ASSAY="$3"
FEATURE_REGEX="$4"
OUTPUT_PREFIX="$5"
RSCRIPT="${SC_LONGTRACE_RSCRIPT:-Rscript}"

mkdir -p "$(dirname "${OUTPUT_PREFIX}")"
"${RSCRIPT}" "${PROJECT_DIR}/workflow/scripts/summarize_seurat_features_by_lib.R" \
  "${SEURAT_QS}" \
  "${ASSAY}" \
  "${FEATURE_REGEX}" \
  "${OUTPUT_PREFIX}"
