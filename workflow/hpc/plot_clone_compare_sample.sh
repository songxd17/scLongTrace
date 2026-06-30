#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 4 || $# -gt 5 ]]; then
  echo "Usage: $0 <project_dir> <output_dir> <sample_id> <method> [gene_gtf]" >&2
  exit 1
fi

PROJECT_DIR="$1"
OUTPUT_DIR="$2"
SAMPLE_ID="$3"
METHOD="$4"
GENE_GTF="${5:-}"
PYTHON_BIN="${SC_LONGTRACE_PYTHON:-python}"
FIGURE_DIR="${OUTPUT_DIR}/07_figures"
mkdir -p "${FIGURE_DIR}"

SCRIPT_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
if [[ -f "${PROJECT_DIR}/workflow/scripts/plot_clone_size_overview.py" ]]; then
  PROJECT_HOME="${PROJECT_DIR}"
else
  PROJECT_HOME="${SCRIPT_HOME}"
fi

case "${METHOD}" in
  bnpc)
    CLONE_DIR="${OUTPUT_DIR}/02b_bnpc_clones/assignments"
    CELL_ASSIGNMENT="${CLONE_DIR}/${SAMPLE_ID}.BnpCCellCloneAssignment.tsv"
    CLONE_SUMMARY="${CLONE_DIR}/${SAMPLE_ID}.BnpCVariantDefinedClones.tsv"
    ;;
  sbmclone)
    CLONE_DIR="${OUTPUT_DIR}/02c_sbmclone_clones/assignments"
    CELL_ASSIGNMENT="${CLONE_DIR}/${SAMPLE_ID}.SBMCellCloneAssignment.tsv"
    CLONE_SUMMARY="${CLONE_DIR}/${SAMPLE_ID}.SBMVariantDefinedClones.tsv"
    ;;
  *)
    echo "Unsupported method: ${METHOD}" >&2
    exit 1
    ;;
esac

ANNOTATED_CELLS="${OUTPUT_DIR}/03_cell_annotation/${SAMPLE_ID}.CellCloneAnnotation.tsv"
ANNOTATED_CLONES="${OUTPUT_DIR}/03_cell_annotation/${SAMPLE_ID}.VariantDefinedClones.annotated.tsv"
PREFIX="${FIGURE_DIR}/${SAMPLE_ID}.${METHOD}"
MARKER_ARGS=()
if [[ -n "${GENE_GTF}" ]]; then
  MARKER_ARGS+=(--gene-gtf "${GENE_GTF}")
fi

cd "${PROJECT_HOME}"
"${PYTHON_BIN}" "${PROJECT_HOME}/workflow/scripts/plot_clone_size_overview.py" \
  --clone-summary "${CLONE_SUMMARY}" \
  --output "${PREFIX}.CloneSizeOverview.png" \
  --sample-label "${SAMPLE_ID} (${METHOD})"

"${PYTHON_BIN}" "${PROJECT_HOME}/workflow/scripts/plot_clone_marker_heatmap.py" \
  --clone-summary "${CLONE_SUMMARY}" \
  --cell-assignment "${CELL_ASSIGNMENT}" \
  --output-prefix "${PREFIX}" \
  --top-clones 25 \
  --top-markers 40 \
  --include-clone-small true \
  "${MARKER_ARGS[@]}"

"${PYTHON_BIN}" "${PROJECT_HOME}/workflow/scripts/plot_clone_celltype_composition.py" \
  --cell-annotation "${ANNOTATED_CELLS}" \
  --clone-summary "${ANNOTATED_CLONES}" \
  --output-prefix "${PREFIX}" \
  --include-unresolved true \
  --max-celltypes 10 \
  --cancer-cell-types PAAD
