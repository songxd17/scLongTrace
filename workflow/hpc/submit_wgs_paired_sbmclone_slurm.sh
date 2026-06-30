#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
  echo "Usage: $0 <project_dir> <config_yaml>" >&2
  exit 1
fi

PROJECT_DIR="$1"
CONFIG_YAML="$2"
PYTHON_BIN="${SC_LONGTRACE_PYTHON:-python}"

readarray -t VALUES < <("${PYTHON_BIN}" - "${CONFIG_YAML}" <<'PY'
import sys
import yaml

with open(sys.argv[1], encoding="utf-8") as handle:
    cfg = yaml.safe_load(handle)

print(cfg["Project"]["sample_summary"])
print(cfg["Project"]["isoform_expression"])
print(cfg["Project"]["isoform_expression_by_sample_dir"])
print(cfg["User"]["output_dir"])
print(cfg["Reference"]["gene_gtf"])
print(cfg["Isoform"].get("focus_transcript_id", "GOLM1-BambuTx30588"))
PY
)

SAMPLE_SUMMARY="${VALUES[0]}"
ISOFORM_EXPRESSION="${VALUES[1]}"
ISOFORM_BY_SAMPLE_DIR="${VALUES[2]}"
OUTPUT_DIR="${VALUES[3]}"
GENE_GTF="${VALUES[4]}"
TRANSCRIPT_ID="${VALUES[5]}"
JOB_DIR="${OUTPUT_DIR}/_slurm"
LOG_DIR="${JOB_DIR}/logs"
SAMPLE_LIST="${JOB_DIR}/wgs_paired.samples.txt"
ISOFORM_MANIFEST="${ISOFORM_BY_SAMPLE_DIR}/manifest.tsv"

mkdir -p "${JOB_DIR}" "${LOG_DIR}"
"${PYTHON_BIN}" - "${SAMPLE_SUMMARY}" "${SAMPLE_LIST}" <<'PY'
import csv
import sys

with open(sys.argv[1], newline="", encoding="utf-8") as inp, open(sys.argv[2], "w", encoding="utf-8") as out:
    for row in csv.DictReader(inp, delimiter="\t"):
        sample_id = (row.get("ID_MAS") or "").strip()
        if sample_id:
            out.write(sample_id + "\n")
PY

N_SAMPLES="$(wc -l < "${SAMPLE_LIST}")"
if [[ "${N_SAMPLES}" -eq 0 ]]; then
  echo "No samples found in ${SAMPLE_SUMMARY}" >&2
  exit 1
fi

PREP_JOB_ID="$(sbatch \
  --parsable \
  --job-name=scLT_isoSplit \
  --cpus-per-task=1 \
  --mem="${SC_LONGTRACE_SPLIT_MEM:-12G}" \
  --time="${SC_LONGTRACE_SPLIT_TIME:-04:00:00}" \
  --output="${LOG_DIR}/%j_isoform_split.out" \
  --error="${LOG_DIR}/%j_isoform_split.err" \
  "${PROJECT_DIR}/workflow/hpc/prepare_isoform_by_sample.sh" \
  "${PROJECT_DIR}" \
  "${ISOFORM_EXPRESSION}" \
  "${ISOFORM_BY_SAMPLE_DIR}" \
  "${ISOFORM_MANIFEST}")"

ARRAY_JOB_ID="$(sbatch \
  --parsable \
  --dependency=afterok:"${PREP_JOB_ID}" \
  --array=1-"${N_SAMPLES}"%"${SC_LONGTRACE_ARRAY_CONCURRENCY:-4}" \
  --job-name=scLT_WGS_SBM \
  --cpus-per-task="${SC_LONGTRACE_CPUS:-8}" \
  --mem="${SC_LONGTRACE_MEM:-64G}" \
  --time="${SC_LONGTRACE_TIME:-24:00:00}" \
  --output="${LOG_DIR}/%A_%a.out" \
  --error="${LOG_DIR}/%A_%a.err" \
  "${PROJECT_DIR}/workflow/hpc/run_wgs_paired_sbmclone_sample.sh" \
  "${PROJECT_DIR}" \
  "${CONFIG_YAML}" \
  "${SAMPLE_LIST}" \
  "${GENE_GTF}" \
  "${TRANSCRIPT_ID}" \
  "${OUTPUT_DIR}")"

MERGE_JOB_ID="$(sbatch \
  --parsable \
  --dependency=afterok:"${ARRAY_JOB_ID}" \
  --job-name=scLT_WGS_merge \
  --cpus-per-task=1 \
  --mem="${SC_LONGTRACE_MERGE_MEM:-8G}" \
  --time="${SC_LONGTRACE_MERGE_TIME:-02:00:00}" \
  --output="${LOG_DIR}/%j_merge.out" \
  --error="${LOG_DIR}/%j_merge.err" \
  "${PROJECT_DIR}/workflow/hpc/merge_snakemake_results.sh" \
  "${PROJECT_DIR}" \
  "${CONFIG_YAML}")"

echo "Isoform split job: ${PREP_JOB_ID}"
echo "Sample array job: ${ARRAY_JOB_ID}"
echo "Cohort merge job: ${MERGE_JOB_ID}"
echo "Samples: ${N_SAMPLES}"
echo "Output: ${OUTPUT_DIR}"
