#!/usr/bin/env bash
set -euo pipefail

# Load config
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh"

# Log setup
DATE=$(date +%Y-%m-%d_%H%M%S)
LOG_FILE="${LOG_DIR}/04_reademption/setup_${DATE}.log"
mkdir -p "${LOG_DIR}/04_reademption"
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "======================================================================"
echo " READemption PROJECT SETUP"
echo " Ref FASTA: ${GENOME_FASTA}"
echo " Ref GFF  : ${GENOME_GFF}"
echo " READemption dir: ${READEMPTION_DIR}"
echo " Started  : $(date)"
echo "======================================================================"

eval "$(conda shell.bash hook)"
conda activate "${ENV_UP}"

# Initialize READemption project
if [[ ! -d "${READEMPTION_DIR}/input" ]]; then
    echo "[INFO] Initializing new READemption project..."
    reademption create --project_path "${READEMPTION_DIR}" \
                       --species "${SPECIES_NAME}"
else
    echo "READemption project directory already exists."
fi

# Define input sub-directories
READS_INPUT="${READEMPTION_DIR}/input/reads"
REF_INPUT="${READEMPTION_DIR}/input/${SPECIES_NAME}_reference_sequences"
ANNO_INPUT="${READEMPTION_DIR}/input/${SPECIES_NAME}_annotations"

# Copy reference genome
echo "Copying reference genome to READemption input..."
cp -n "${GENOME_FASTA}" "${REF_INPUT}/" 2>/dev/null \
    && echo "Genome FASTA copied." \
    || echo "FASTA already present — skipped."

# Copy GFF annotation
echo "Copying GFF annotation to READemption input..."
cp -n "${GENOME_GFF}" "${ANNO_INPUT}/" 2>/dev/null \
    && echo "GFF copied." \
    || echo "GFF already present — skipped."

# Link trimmed reads into READemption reads directory
echo "Linking trimmed reads to READemption input/reads..."
for SAMPLE in ${SAMPLES}; do
    SRC1="${TRIMMED_DIR}/${SAMPLE}_1_trimmed.fastq.gz"
    SRC2="${TRIMMED_DIR}/${SAMPLE}_2_trimmed.fastq.gz"
    DST1="${READS_INPUT}/${SAMPLE}_p1.fastq.gz"
    DST2="${READS_INPUT}/${SAMPLE}_p2.fastq.gz"

    # Use hard copy (not symlink) so READemption can read across filesystems
    if [[ ! -f "${DST1}" ]]; then
        cp "${SRC1}" "${DST1}" && echo "Copied ${SAMPLE} R1"
    else
        echo "${SAMPLE} R1 already in reads dir — skipped."
    fi
    if [[ ! -f "${DST2}" ]]; then
        cp "${SRC2}" "${DST2}" && echo "Copied ${SAMPLE} R2"
    else
        echo "${SAMPLE} R2 already in reads dir — skipped."
    fi
done

echo "READemption input directory contents:"
echo "  Reads      : $(ls ${READS_INPUT} | tr '\n' ' ')"
echo "  Reference  : $(ls ${REF_INPUT})"
echo "  Annotation : $(ls ${ANNO_INPUT})"

echo "======================================================================"
echo "READemption project is ready."
echo "Log  : ${LOG_FILE}"
echo "Ended: $(date)"
echo "======================================================================"

conda deactivate
