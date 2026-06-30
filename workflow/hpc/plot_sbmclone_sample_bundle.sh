#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 5 ]]; then
  echo "Usage: $0 <project_dir> <output_dir> <sample_id> <gene_gtf> <transcript_id>" >&2
  exit 1
fi

PROJECT_DIR="$1"
OUTPUT_DIR="$2"
SAMPLE_ID="$3"
GENE_GTF="$4"
TRANSCRIPT_ID="$5"
PYTHON_BIN="${SC_LONGTRACE_PYTHON:-python}"
FIGURE_DIR="${OUTPUT_DIR}/07_figures"
PREFIX="${FIGURE_DIR}/${SAMPLE_ID}.sbmclone"

mkdir -p "${FIGURE_DIR}"

"${PROJECT_DIR}/workflow/hpc/plot_clone_compare_sample.sh" \
  "${PROJECT_DIR}" \
  "${OUTPUT_DIR}" \
  "${SAMPLE_ID}" \
  sbmclone \
  "${GENE_GTF}"

"${PYTHON_BIN}" "${PROJECT_DIR}/workflow/scripts/plot_isoform_clone_marker_overview.py" \
  --traceable "${OUTPUT_DIR}/05_isoform_clone_enrichment/${SAMPLE_ID}.TraceableNovelIsoforms.tsv" \
  --clone-celltype-summary "${OUTPUT_DIR}/03_cell_annotation/${SAMPLE_ID}.VariantDefinedClones.annotated.tsv" \
  --cell-assignment "${OUTPUT_DIR}/02c_sbmclone_clones/assignments/${SAMPLE_ID}.SBMCellCloneAssignment.tsv" \
  --transcript-id "${TRANSCRIPT_ID}" \
  --gene-gtf "${GENE_GTF}" \
  --output "${PREFIX}.${TRANSCRIPT_ID}.CloneOverview.png" \
  --sample-label "${SAMPLE_ID} (SBMClone)" \
  --min-positive-cells 1 \
  --max-clones 10 \
  --top-markers 20
