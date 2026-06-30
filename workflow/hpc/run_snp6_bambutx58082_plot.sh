#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 4 ]]; then
  echo "Usage: $0 <project_dir> <output_dir> <manifest> <gene_gtf>" >&2
  exit 1
fi

PROJECT_DIR="$1"
OUTPUT_DIR="$2"
MANIFEST="$3"
GENE_GTF="$4"
PYTHON_BIN="${SC_LONGTRACE_PYTHON:-python}"

if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  echo "SLURM_ARRAY_TASK_ID is not set" >&2
  exit 1
fi

ROW="$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${MANIFEST}")"
SAMPLE_ID="$(printf '%s\n' "${ROW}" | cut -f1)"
READMAP="$(printf '%s\n' "${ROW}" | cut -f3)"
if [[ -z "${SAMPLE_ID}" || -z "${READMAP}" ]]; then
  echo "No manifest row for array index ${SLURM_ARRAY_TASK_ID}" >&2
  exit 1
fi

CROSSBATCH_DIR="${OUTPUT_DIR}/04b_crossbatch_isoform"
FIGURE_DIR="${OUTPUT_DIR}/07_figures"
CELL_ASSIGNMENT="${OUTPUT_DIR}/02c_sbmclone_clones/assignments/${SAMPLE_ID}.SBMCellCloneAssignment.tsv"
CLONE_SUMMARY="${OUTPUT_DIR}/02c_sbmclone_clones/assignments/${SAMPLE_ID}.SBMVariantDefinedClones.tsv"
TRANSCRIPT_ID="GOLM1-BambuTx58082"
PREFIX="${CROSSBATCH_DIR}/${SAMPLE_ID}.${TRANSCRIPT_ID}"

mkdir -p "${CROSSBATCH_DIR}" "${FIGURE_DIR}"

"${PYTHON_BIN}" "${PROJECT_DIR}/workflow/scripts/build_crossbatch_isoform_enrichment.py" \
  --sample-id "${SAMPLE_ID}" \
  --readmap "${READMAP}" \
  --source-transcript BambuTx30588 \
  --output-transcript "${TRANSCRIPT_ID}" \
  --gene-id GOLM1 \
  --cell-assignment "${CELL_ASSIGNMENT}" \
  --clone-summary "${CLONE_SUMMARY}" \
  --output-dir "${CROSSBATCH_DIR}"

"${PYTHON_BIN}" "${PROJECT_DIR}/workflow/scripts/plot_isoform_clone_marker_overview.py" \
  --traceable "${PREFIX}.TraceableNovelIsoforms.tsv" \
  --clone-celltype-summary "${PREFIX}.VariantDefinedClones.annotated.tsv" \
  --cell-assignment "${CELL_ASSIGNMENT}" \
  --transcript-id "${TRANSCRIPT_ID}" \
  --gene-gtf "${GENE_GTF}" \
  --output "${FIGURE_DIR}/${SAMPLE_ID}.sbmclone.${TRANSCRIPT_ID}.CloneOverview.png" \
  --sample-label "${SAMPLE_ID} (SBMClone; SNP6 cross-batch isoform match)" \
  --min-positive-cells 1 \
  --max-clones 10 \
  --top-markers 20
