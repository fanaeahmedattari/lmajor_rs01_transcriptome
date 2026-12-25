#!/usr/bin/env bash
set -uo pipefail

SOLVER=$(command -v mamba || command -v conda)
echo "Using package manager: ${SOLVER}"
conda config --set channel_priority strict

eval "$(conda shell.bash hook)"

# ---------------------------------------------------------------------------------------
# ENV 1: Upstream analysis environment (READemption & dependencies)
# ---------------------------------------------------------------------------------------
echo "=== Creating environment: reademption_rnaseq ==="
$SOLVER create -n reademption_rnaseq -y \
    -c till_sauerwein -c conda-forge -c bioconda -c defaults \
    python=3.9 \
    pysam=0.22.1 \
    segemehl=0.3.4 \
    reademption=2.0.4 \
    samtools \
    rseqc \
    bedtools \
    fastqc \
    multiqc \
    trim-galore \
    cutadapt \
    seqkit \
    pigz \
    unzip \
    r-base=4.3.3 \
    r-gplots=3.2.0 \
    bioconductor-deseq2=1.42.0

mamba install -c bioconda fastp

# ---------------------------------------------------------------------------------------
# ENV 2: Downstream analysis environment (R & Bioconductor packages)
# ---------------------------------------------------------------------------------------
echo "=== Creating environment: rnaseq_r ==="
$SOLVER create -n rnaseq_r -y \
    -c conda-forge -c bioconda \
    "r-base>=4.5,<4.6" \
    pandoc \
    r-tidyverse \
    r-rmarkdown \
    r-knitr \
    r-kableextra \
    r-dt \
    r-plotly \
    r-ggrepel \
    r-patchwork \
    r-pheatmap \
    r-corrplot \
    r-viridis \
    r-jsonlite \
    r-data.table \
    r-scales \
    r-cowplot \
    r-yaml \
    r-here \
    bioconductor-deseq2 \
    bioconductor-clusterprofiler \
    bioconductor-enrichplot \
    bioconductor-complexheatmap \
    bioconductor-go.db

Rscript -e 'install.packages("kableExtra", repos="https://cloud.r-project.org")'

# ---------------------------------------------------------------------------------------
# VERIFICATION
# ---------------------------------------------------------------------------------------
echo "=== Verifying ENV 1: reademption_rnaseq ==="
conda activate reademption_rnaseq
for t in reademption segemehl.x samtools infer_experiment.py read_distribution.py geneBody_coverage.py fastqc multiqc trim_galore cutadapt seqkit bedtools unzip python3; do
    command -v "$t" >/dev/null && echo "  [OK] $t" || echo "  [MISSING] $t"
done
reademption --version 2>&1 | head -1
samtools --version | head -1
segemehl.x 2>&1 | head -2
conda deactivate

echo "=== Verifying ENV 2: rnaseq_r ==="
conda activate rnaseq_r
for t in Rscript pandoc; do
    command -v "$t" >/dev/null && echo "  [OK] $t" || echo "  [MISSING] $t"
done
Rscript -e '
pk <- c("tidyverse","rmarkdown","knitr","kableextra","DT","plotly","ggrepel","patchwork","pheatmap","corrplot","viridis","jsonlite","data.table","scales","cowplot","DESeq2","clusterProfiler","enrichplot","ComplexHeatmap","GO.db")
miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly=TRUE)]
cat("Missing R packages:", if(length(miss)) paste(miss, collapse=", ") else "none", "\n")
print(R.version.string)
'
conda deactivate

echo "=== Installation & Verification Complete! ==="