#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 ]]; then
  echo "Usage: $0 <project_dir> [config_yaml]" >&2
  exit 1
fi

PROJECT_DIR="$1"
CONFIG_YAML="${2:-${PROJECT_DIR}/config/config.snp5.hpc.yaml}"

PYTHON_BIN="${SC_LONGTRACE_PYTHON:-python}"

readarray -t CONFIG_VALUES < <("${PYTHON_BIN}" - "${CONFIG_YAML}" <<'PY'
import sys
import yaml

with open(sys.argv[1], encoding="utf-8") as handle:
    config = yaml.safe_load(handle)

print(config["Project"]["sample_summary"])
print(config["User"]["output_dir"])
PY
)

SAMPLE_SUMMARY="${CONFIG_VALUES[0]}"
OUTPUT_DIR="${CONFIG_VALUES[1]}"

JOB_DIR="${OUTPUT_DIR}/_slurm"
LOG_DIR="${JOB_DIR}/logs"
SAMPLE_LIST="${JOB_DIR}/snp5.samples.txt"

mkdir -p "${JOB_DIR}" "${LOG_DIR}"
"${PYTHON_BIN}" - "${SAMPLE_SUMMARY}" "${SAMPLE_LIST}" <<'PY'
import csv
import sys

sample_summary, sample_list = sys.argv[1], sys.argv[2]
with open(sample_summary, newline="", encoding="utf-8") as inp, open(sample_list, "w", encoding="utf-8") as out:
    reader = csv.DictReader(inp, delimiter="\t")
    for row in reader:
        sample_id = (row.get("ID_MAS") or "").strip()
        if sample_id:
            out.write(sample_id + "\n")
PY

N_SAMPLES="$(wc -l < "${SAMPLE_LIST}")"
if [[ "${N_SAMPLES}" -eq 0 ]]; then
  echo "No samples found in ${SAMPLE_SUMMARY}" >&2
  exit 1
fi

ARRAY_CONCURRENCY="${SC_LONGTRACE_ARRAY_CONCURRENCY:-4}"
CPUS_PER_TASK="${SC_LONGTRACE_CPUS:-1}"
MEMORY_PER_TASK="${SC_LONGTRACE_MEM:-24G}"
TIME_LIMIT="${SC_LONGTRACE_TIME:-08:00:00}"
MERGE_MEMORY="${SC_LONGTRACE_MERGE_MEM:-8G}"
MERGE_TIME="${SC_LONGTRACE_MERGE_TIME:-02:00:00}"
PARTITION="${SC_LONGTRACE_PARTITION:-}"

ARRAY_CMD=(
  sbatch
  --parsable
  --array=1-"${N_SAMPLES}"%"${ARRAY_CONCURRENCY}"
  --job-name=scLT_SNP5
  --cpus-per-task="${CPUS_PER_TASK}"
  --mem="${MEMORY_PER_TASK}"
  --time="${TIME_LIMIT}"
  --output="${LOG_DIR}/%A_%a.out"
  --error="${LOG_DIR}/%A_%a.err"
)

if [[ -n "${PARTITION}" ]]; then
  ARRAY_CMD+=(--partition="${PARTITION}")
fi

ARRAY_CMD+=(
  "${PROJECT_DIR}/workflow/hpc/run_snakemake_sample.sh"
  "${PROJECT_DIR}"
  "${CONFIG_YAML}"
  "${SAMPLE_LIST}"
)

ARRAY_JOB_ID="$("${ARRAY_CMD[@]}")"

MERGE_CMD=(
  sbatch
  --parsable
  --dependency=afterok:"${ARRAY_JOB_ID}"
  --job-name=scLT_merge
  --cpus-per-task=1
  --mem="${MERGE_MEMORY}"
  --time="${MERGE_TIME}"
  --output="${LOG_DIR}/%A_merge.out"
  --error="${LOG_DIR}/%A_merge.err"
)

if [[ -n "${PARTITION}" ]]; then
  MERGE_CMD+=(--partition="${PARTITION}")
fi

MERGE_CMD+=(
  "${PROJECT_DIR}/workflow/hpc/merge_snakemake_results.sh"
  "${PROJECT_DIR}"
  "${CONFIG_YAML}"
)

MERGE_JOB_ID="$("${MERGE_CMD[@]}")"

echo "Submitted sample array job: ${ARRAY_JOB_ID}"
echo "Submitted merge job: ${MERGE_JOB_ID}"
echo "Sample list: ${SAMPLE_LIST}"
echo "Logs: ${LOG_DIR}"
