#!/usr/bin/env bash
set -euo pipefail

# Load config
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh"

# Log setup
DATE=$(date +%Y-%m-%d_%H%M%S)
LOG_FILE="${LOG_DIR}/02_trim/trim_${DATE}.log"
mkdir -p "${LOG_DIR}/02_trim"
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "======================================================================"
echo " ADAPTER TRIMMING & QUALITY FILTERING (fastp)"
echo " Quality  : Phred ≥ ${TRIM_QUALITY}, Length ≥ ${MIN_READ_LENGTH} bp"
echo " Started  : $(date)"
echo "======================================================================"

# Activate conda environment
eval "$(conda shell.bash hook)"
conda activate "${ENV_UP}"

# Create output directories
mkdir -p "${TRIMMED_DIR}"
mkdir -p "${QC_DIR}/fastp"

# Process each sample
for SAMPLE in ${SAMPLES}; do
    R1="${DATA_DIR}/${SAMPLE}_1.fastq.gz"
    R2="${DATA_DIR}/${SAMPLE}_2.fastq.gz"

    echo "Processing sample: ${SAMPLE}  $(date)"
    echo "R1: ${R1}"
    echo "R2: ${R2}"

    if [[ ! -f "${R1}" ]] || [[ ! -f "${R2}" ]]; then
        echo "Missing input file(s) for ${SAMPLE} — skipping."
        continue
    fi

    fastp \
        -i  "${R1}" \
        -I  "${R2}" \
        -o  "${TRIMMED_DIR}/${SAMPLE}_1_trimmed.fastq.gz" \
        -O  "${TRIMMED_DIR}/${SAMPLE}_2_trimmed.fastq.gz" \
        --qualified_quality_phred "${TRIM_QUALITY}" \
        --unqualified_percent_limit 40 \
        --length_required "${MIN_READ_LENGTH}" \
        --detect_adapter_for_pe \
        --trim_poly_g \
        --thread "${THREADS}" \
        -h "${QC_DIR}/fastp/${SAMPLE}_fastp.html" \
        -j "${QC_DIR}/fastp/${SAMPLE}_fastp.json"

    echo "Done: ${SAMPLE}"
done

echo "======================================================================"
echo "TRIMMING COMPLETE"
echo " Trimmed reads : ${TRIMMED_DIR}"
echo " fastp reports : ${QC_DIR}/fastp"
echo " Log           : ${LOG_FILE}"
echo " Ended         : $(date)"
echo "======================================================================"

conda deactivate
