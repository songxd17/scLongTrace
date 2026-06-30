#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
  echo "Usage: $0 <project_dir> <config_yaml> <sample_id>" >&2
  exit 1
fi

PROJECT_DIR="$1"
CONFIG_YAML="$2"
SAMPLE_ID="$3"
PYTHON_BIN="${SC_LONGTRACE_PYTHON:-python}"
SNAKEMAKE_BIN="${SC_LONGTRACE_SNAKEMAKE:-snakemake}"
export PATH="$(dirname "${PYTHON_BIN}"):${PATH}"

OUTPUT_DIR="$("${PYTHON_BIN}" - "${CONFIG_YAML}" <<'PY'
import sys
import yaml

with open(sys.argv[1], encoding="utf-8") as handle:
    print(yaml.safe_load(handle)["User"]["output_dir"])
PY
)"

TARGET_CELLS="${OUTPUT_DIR}/03_cell_annotation/${SAMPLE_ID}.CellCloneAnnotation.tsv"
TARGET_CLONES="${OUTPUT_DIR}/03_cell_annotation/${SAMPLE_ID}.VariantDefinedClones.annotated.tsv"

cd "${PROJECT_DIR}"
"${SNAKEMAKE_BIN}" \
  --snakefile workflow/Snakefile \
  --configfile "${CONFIG_YAML}" \
  --cores "${SLURM_CPUS_PER_TASK:-1}" \
  --nolock \
  --rerun-incomplete \
  --latency-wait 60 \
  "${TARGET_CELLS}" \
  "${TARGET_CLONES}"
