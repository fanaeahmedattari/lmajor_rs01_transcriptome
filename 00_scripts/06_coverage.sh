#!/usr/bin/env bash
set -euo pipefail

# Load config
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh"

# Log setup
DATE=$(date +%Y-%m-%d_%H%M%S)
LOG_FILE="${LOG_DIR}/06_coverage/coverage_${DATE}.log"
mkdir -p "${LOG_DIR}/06_coverage"
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "======================================================================"
echo "STRAND-SPECIFIC COVERAGE (wiggle)"
echo "Samples  : ${SAMPLES}"
echo "Processes: ${TG_CORES}"
echo "Started  : $(date)"
echo "======================================================================"

eval "$(conda shell.bash hook)"
conda activate "${ENV_UP}"

reademption coverage \
    --project_path "${READEMPTION_DIR}" \
    --paired_end \
    --processes "${TG_CORES}"

echo "======================================================================"
echo "COVERAGE COMPLETE"
echo "Coverage .wig files : ${READEMPTION_DIR}/output/lmajor_coverage-*/"
echo "Log                 : ${LOG_FILE}"
echo "Ended               : $(date)"
echo "======================================================================"

conda deactivate
