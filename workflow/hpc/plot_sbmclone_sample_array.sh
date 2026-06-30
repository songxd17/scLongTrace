#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 5 ]]; then
  echo "Usage: $0 <project_dir> <output_dir> <sample_list> <gene_gtf> <transcript_id>" >&2
  exit 1
fi

PROJECT_DIR="$1"
OUTPUT_DIR="$2"
SAMPLE_LIST="$3"
GENE_GTF="$4"
TRANSCRIPT_ID="$5"

if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  echo "SLURM_ARRAY_TASK_ID is not set" >&2
  exit 1
fi

SAMPLE_ID="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${SAMPLE_LIST}")"
if [[ -z "${SAMPLE_ID}" ]]; then
  echo "No sample found for array index ${SLURM_ARRAY_TASK_ID}" >&2
  exit 1
fi

"${PROJECT_DIR}/workflow/hpc/plot_sbmclone_sample_bundle.sh" \
  "${PROJECT_DIR}" \
  "${OUTPUT_DIR}" \
  "${SAMPLE_ID}" \
  "${GENE_GTF}" \
  "${TRANSCRIPT_ID}"
