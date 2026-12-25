#!/usr/bin/env bash
set -euo pipefail

# Load config
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh"

# Log setup
DATE=$(date +%Y-%m-%d_%H%M%S)
LOG_FILE="${LOG_DIR}/07_quantification/gene_quanti_${DATE}.log"
mkdir -p "${LOG_DIR}/07_quantification"
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "======================================================================"
echo " GENE QUANTIFICATION (READemption gene_quanti)"
echo " Samples    : ${SAMPLES}"
echo " Feature    : ${QUANTI_FEATURES}  (exon = full transcript coverage)"
echo " Antisense  : ${QUANTI_ANTISENSE}"
echo " Processes  : ${QUANTI_PROCESSES}"
echo " Started    : $(date)"
echo "======================================================================"

eval "$(conda shell.bash hook)"
conda activate "${ENV_UP}"

reademption gene_quanti \
    --project_path  "${READEMPTION_DIR}" \
    --paired_end \
    --features      "${QUANTI_FEATURES}" \
    ${QUANTI_ANTISENSE} \
    --processes     "${QUANTI_PROCESSES}"

echo "======================================================================"
echo " GENE QUANTIFICATION COMPLETE"
echo " Per-sample counts  : ${READEMPTION_DIR}/output/lmajor_gene_quanti_per_lib/"
echo " Combined tables : ${READEMPTION_DIR}/output/lmajor_gene_quanti_combined/"
echo " Log             : ${LOG_FILE}"
echo " Ended           : $(date)"
echo "======================================================================"

conda deactivate
