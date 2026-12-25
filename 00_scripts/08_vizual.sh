#!/usr/bin/env bash
set -euo pipefail

# Load config
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh"

# Log setup
DATE=$(date +%Y-%m-%d_%H%M%S)
LOG_FILE="${LOG_DIR}/08_vizual/viz_${DATE}.log"
mkdir -p "${LOG_DIR}/08_vizual"
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "======================================================================"
echo " STEP 08 — VISUALIZATION (READemption viz_align & viz_gene_quanti)"
echo " Project  : Leishmania major RS-01 promastigote transcriptome"
echo " Samples  : ${SAMPLES}"
echo " Started  : $(date)"
echo "======================================================================"

eval "$(conda shell.bash hook)"
conda activate "${ENV_UP}"

# 1. Alignment summary plots
echo "Running viz_align (read length distributions & alignment stats)..."
reademption viz_align \
    --project_path "${READEMPTION_DIR}" \
    --paired_end

# 2. Gene quantification plots
echo "Running viz_gene_quanti (scatter plots & RNA class sizes)..."
reademption viz_gene_quanti \
    --project_path "${READEMPTION_DIR}" \
    --paired_end

echo "======================================================================"
echo " VISUALIZATION COMPLETE"
echo " Alignment plots  : ${READEMPTION_DIR}/output/lmajor_viz_align/"
echo " Quanti plots     : ${READEMPTION_DIR}/output/lmajor_viz_gene_quanti/"
echo " Read lengths     : ${READEMPTION_DIR}/output/read_lengths_viz_align/"
echo " Log              : ${LOG_FILE}"
echo " Ended            : $(date)"
echo "======================================================================"

conda deactivate
