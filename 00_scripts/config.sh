#!/usr/bin/env bash
# Project Root
export PROJECT_DIR="/home/fanaeahmed/Desktop/00_lmajor_profiling"

# Input/Output Directories
export DATA_DIR="${PROJECT_DIR}/01_raw_data"
export REF_DIR="${PROJECT_DIR}/02_reference"
export TRIMMED_DIR="${PROJECT_DIR}/03_trimmed_reads"
export QC_DIR="${PROJECT_DIR}/04_qc"
export READEMPTION_DIR="${PROJECT_DIR}/05_reademption"
export RES_DIR="${PROJECT_DIR}/06_results"
export LOG_DIR="${PROJECT_DIR}/logs"
export DOCS_DIR="${PROJECT_DIR}/docs"
export META_DIR="${PROJECT_DIR}/metadata"

# Results Sub-directories
export TABLE_DIR="${RES_DIR}/tables"
export FIG_DIR="${RES_DIR}/figures"

# Reference Files
export GENOME_FASTA="${REF_DIR}/TriTrypDB-68_LmajorFriedlin2021_Genome.fasta"
export GENOME_GFF="${REF_DIR}/TriTrypDB-68_LmajorFriedlin2021.gff"

# Samples
export SAMPLES="C1 C2 C3"
export SPECIES_NAME="lmajor"

# Conda Environments
export ENV_UP="reademption_rnaseq"      # READemption + FastQC + MultiQC + fastp
export ENV_R="rnaseq_r"                 # R environment for downstream analysis

# Thread/RAM Control
export THREADS=8                        # CPU threads for FastQC / fastp
export TG_CORES=4                       # segemehl alignment cores
export QUANTI_PROCESSES=4              # READemption gene_quanti parallel processes

# Trimming Parameters
export TRIM_QUALITY=20
export MIN_READ_LENGTH=30

# Segemehl / Alignment Parameters
export SEGEMEHL_ACCURACY=95
export MAX_FRAG=1000
export USE_SPLIT=0                      # 0=disabled, 1=enabled (for split reads)

# Quantification Parameters
export QUANTI_FEATURES="exon"
export QUANTI_ANTISENSE="--add_antisense"   # Strand-specific: antisense counts included
