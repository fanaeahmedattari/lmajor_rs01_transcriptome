#!/usr/bin/env bash
set -euo pipefail

# Load config
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh"

# Log setup
DATE=$(date +%Y-%m-%d_%H%M%S)
LOG_FILE="${LOG_DIR}/05_align/align_${DATE}.log"
mkdir -p "${LOG_DIR}/05_align"
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "======================================================================"
echo " READ ALIGNMENT (segemehl via READemption)"
echo " Samples  : ${SAMPLES}"
echo " Accuracy : ${SEGEMEHL_ACCURACY}%  |  Max frag: ${MAX_FRAG} bp"
echo " Cores    : ${TG_CORES}"
echo " Started  : $(date)"
echo "======================================================================"

eval "$(conda shell.bash hook)"
conda activate "${ENV_UP}"

# Run READemption alignment
reademption align \
    --project_path "${READEMPTION_DIR}" \
    --species      "${SPECIES_NAME}" \
    --paired_end \
    --processes    "${TG_CORES}" \
    --segemehl_accuracy "${SEGEMEHL_ACCURACY}" \
    --max_fragment_size "${MAX_FRAG}" \
    --progress

echo "======================================================================"
echo "READemption alignment complete"
echo "Alignments : ${READEMPTION_DIR}/output/align/"
echo " Log        : ${LOG_FILE}"
echo " Ended      : $(date)"
echo "======================================================================"

conda deactivate
