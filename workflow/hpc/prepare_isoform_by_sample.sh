#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 4 ]]; then
  echo "Usage: $0 <project_dir> <isoform_expression> <output_dir> <manifest>" >&2
  exit 1
fi

PROJECT_DIR="$1"
ISOFORM_EXPRESSION="$2"
OUTPUT_DIR="$3"
MANIFEST="$4"
PYTHON_BIN="${SC_LONGTRACE_PYTHON:-python}"

mkdir -p "${OUTPUT_DIR}" "$(dirname "${MANIFEST}")"

"${PYTHON_BIN}" "${PROJECT_DIR}/workflow/scripts/split_isoform_expression_by_sample.py" \
  --input "${ISOFORM_EXPRESSION}" \
  --output-dir "${OUTPUT_DIR}" \
  --manifest "${MANIFEST}"
