#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 2 ]]; then
  echo "Usage: $0 <project_dir> <config_yaml>" >&2
  exit 1
fi

PROJECT_DIR="$1"
CONFIG_YAML="$2"

PYTHON_BIN="${SC_LONGTRACE_PYTHON:-python}"
SNAKEMAKE_BIN="${SC_LONGTRACE_SNAKEMAKE:-snakemake}"
export PATH="$(dirname "${PYTHON_BIN}"):${PATH}"

OUTPUT_DIR="$("${PYTHON_BIN}" - "${CONFIG_YAML}" <<'PY'
import sys
import yaml

with open(sys.argv[1], encoding="utf-8") as handle:
    config = yaml.safe_load(handle)
print(config["User"]["output_dir"])
PY
)"

TARGET="${OUTPUT_DIR}/06_reports/scLongTrace_cohort_report.md"

echo "[scLongTrace] merging cohort outputs"
echo "[scLongTrace] target=${TARGET}"

cd "${PROJECT_DIR}"
"${SNAKEMAKE_BIN}" \
  --snakefile workflow/Snakefile \
  --configfile "${CONFIG_YAML}" \
  --cores 1 \
  --nolock \
  --rerun-incomplete \
  --latency-wait 60 \
  "${TARGET}"
