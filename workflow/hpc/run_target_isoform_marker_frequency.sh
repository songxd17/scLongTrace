#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 5 ]]; then
  echo "Usage: $0 <project_dir> <enrichment_dir> <transcript_id> <gene_gtf> <output_dir>" >&2
  exit 1
fi

PROJECT_DIR="$1"
ENRICHMENT_DIR="$2"
TRANSCRIPT_ID="$3"
GENE_GTF="$4"
OUTPUT_DIR="$5"
PYTHON_BIN="${SC_LONGTRACE_PYTHON:-python}"

"${PYTHON_BIN}" "${PROJECT_DIR}/workflow/scripts/summarize_target_isoform_marker_frequency.py" \
  --enrichment-dir "${ENRICHMENT_DIR}" \
  --transcript-id "${TRANSCRIPT_ID}" \
  --gene-gtf "${GENE_GTF}" \
  --output-dir "${OUTPUT_DIR}" \
  --fdr-max 0.05 \
  --min-positive-cells-in-clone 1 \
  --top-variants 30 \
  --top-genes 25
