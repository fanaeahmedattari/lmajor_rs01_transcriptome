#!/usr/bin/env bash
set -euo pipefail

# Load config
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh"

# Log setup
DATE=$(date +%Y-%m-%d_%H%M%S)
LOG_FILE="${LOG_DIR}/03_qc_trimmed/qc_trimmed_${DATE}.log"
mkdir -p "${LOG_DIR}/03_qc_trimmed"
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "======================================================================"
echo "POST-TRIMMING QUALITY CONTROL (fastqc & multqc)"
echo "Started  : $(date)"
echo "======================================================================"

eval "$(conda shell.bash hook)"
conda activate "${ENV_UP}"

mkdir -p "${QC_DIR}/trimmed_fastqc"
mkdir -p "${QC_DIR}/trimmed_multiqc"

echo "Running FastQC on trimmed reads..."
fastqc \
    --outdir "${QC_DIR}/trimmed_fastqc" \
    --threads "${THREADS}" \
    "${TRIMMED_DIR}"/*.fastq.gz

echo "Aggregating with MultiQC..."
multiqc "${QC_DIR}/trimmed_fastqc" \
    --outdir "${QC_DIR}/trimmed_multiqc" \
    --title "Trimmed-Reads-QC-Leishmania-major" \
    --force

echo "======================================================================"
echo "FASTQ & MULTIQC COMPLETE"
echo " FastQC  : ${QC_DIR}/trimmed_fastqc"
echo " MultiQC : ${QC_DIR}/trimmed_multiqc/multiqc_report.html"
echo " Log     : ${LOG_FILE}"
echo " Ended   : $(date)"
echo "======================================================================"

conda deactivate
