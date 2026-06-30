#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 3 ]]; then
  echo "Usage: $0 <project_dir> <config_yaml> <sample_list>" >&2
  exit 1
fi

PROJECT_DIR="$1"
CONFIG_YAML="$2"
SAMPLE_LIST="$3"

if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  echo "SLURM_ARRAY_TASK_ID is not set" >&2
  exit 1
fi

PYTHON_BIN="${SC_LONGTRACE_PYTHON:-python}"
SNAKEMAKE_BIN="${SC_LONGTRACE_SNAKEMAKE:-snakemake}"
export PATH="$(dirname "${PYTHON_BIN}"):${PATH}"

SAMPLE_ID="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${SAMPLE_LIST}")"
if [[ -z "${SAMPLE_ID}" ]]; then
  echo "No sample found for SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}" >&2
  exit 1
fi

OUTPUT_DIR="$("${PYTHON_BIN}" - "${CONFIG_YAML}" <<'PY'
import sys
import yaml

with open(sys.argv[1], encoding="utf-8") as handle:
    config = yaml.safe_load(handle)
print(config["User"]["output_dir"])
PY
)"

TARGET="${OUTPUT_DIR}/05_isoform_clone_enrichment/${SAMPLE_ID}.TraceableNovelIsoforms.tsv"
CORES="${SLURM_CPUS_PER_TASK:-1}"

echo "[scLongTrace] sample=${SAMPLE_ID}"
echo "[scLongTrace] target=${TARGET}"
echo "[scLongTrace] cores=${CORES}"

cd "${PROJECT_DIR}"
"${SNAKEMAKE_BIN}" \
  --snakefile workflow/Snakefile \
  --configfile "${CONFIG_YAML}" \
  --cores "${CORES}" \
  --nolock \
  --rerun-incomplete \
  --latency-wait 60 \
  "${TARGET}"
