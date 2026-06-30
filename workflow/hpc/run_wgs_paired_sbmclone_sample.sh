#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 6 ]]; then
  echo "Usage: $0 <project_dir> <config_yaml> <sample_list> <gene_gtf> <transcript_id> <output_dir>" >&2
  exit 1
fi

PROJECT_DIR="$1"
CONFIG_YAML="$2"
SAMPLE_LIST="$3"
GENE_GTF="$4"
TRANSCRIPT_ID="$5"
OUTPUT_DIR="$6"

"${PROJECT_DIR}/workflow/hpc/run_snakemake_sample.sh" \
  "${PROJECT_DIR}" \
  "${CONFIG_YAML}" \
  "${SAMPLE_LIST}"

SAMPLE_ID="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${SAMPLE_LIST}")"

"${PROJECT_DIR}/workflow/hpc/plot_sbmclone_sample_bundle.sh" \
  "${PROJECT_DIR}" \
  "${OUTPUT_DIR}" \
  "${SAMPLE_ID}" \
  "${GENE_GTF}" \
  "${TRANSCRIPT_ID}"
