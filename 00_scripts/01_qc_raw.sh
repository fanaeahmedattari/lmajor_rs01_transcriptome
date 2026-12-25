#!/usr/bin/env bash
set -euo pipefail

# Load config
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh"

# Log setup
DATE=$(date +%Y-%m-%d_%H%M%S)
LOG_FILE="${LOG_DIR}/01_qc_raw/raw_qc_${DATE}.log"
mkdir -p "${LOG_DIR}/01_qc_raw"
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "======================================================================"
echo "RAW READS QUALITY CONTROL"
echo "Started : $(date)"
echo "======================================================================"

# Activate conda environment
eval "$(conda shell.bash hook)"
conda activate "${ENV_UP}"

# Create output directories
mkdir -p "${QC_DIR}/raw_fastqc"
mkdir -p "${QC_DIR}/raw_multiqc"

# FastQC on all raw FASTQ files
echo "Running FastQC..."
fastqc \
    --outdir "${QC_DIR}/raw_fastqc" \
    --threads "${THREADS}" \
    "${DATA_DIR}"/*.fastq.gz

echo "FastQC complete. Reports in: ${QC_DIR}/raw_fastqc"

# MultiQC aggregation
echo "Running MultiQC..."
multiqc "${QC_DIR}/raw_fastqc" \
    --outdir "${QC_DIR}/raw_multiqc" \
    --title "Raw-Reads-QC-Leishmania-major" \
    --force

echo "======================================================================"
echo "RAW QC COMPLETE"
echo " FastQC  : ${QC_DIR}/raw_fastqc"
echo " MultiQC : ${QC_DIR}/raw_multiqc/multiqc_report.html"
echo " Log     : ${LOG_FILE}"
echo " Ended   : $(date)"
echo "======================================================================"

conda deactivate
