# Sample Metadata — *Leishmania major* RS-01 Baseline Transcriptome Profiling

> Machine-readable MINSEQE/SRA-compliant metadata is provided in [`metadata.csv`](metadata.csv).

## Project Information

| Field | Value |
|-------|-------|
| Title | Transcriptome profiling and functional annotation of *Leishmania major* isolate RS-01 from skin lesion |
| NCBI BioProject | [PRJNA1579128](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1579128) (ID: `1579128`) |
| Organism / Isolate | *Leishmania major* isolate RS-01 (clinical skin lesion isolate) |
| Strain source | Dr. Rehana Shaheen, Dept. of Biosciences, University of Wah, Wah Cantt, Pakistan |
| Life stage / Design | Axenic promastigote control (3 biological replicates: `LM_RS01_C1`, `LM_RS01_C2`, `LM_RS01_C3`); washed 3x with sterile PBS |
| Culture medium | RPMI-1640 + 10% heat-inactivated FBS |
| RNA extraction | RNeasy Plus Mini Kit (QIAGEN, Germany) |
| Library preparation | Illumina Stranded mRNA Prep, Ligation kit (`fr-firststrand` / dUTP) |
| Strategy / Source / Selection | `RNA-Seq` / `TRANSCRIPTOMIC` / `PolyA` |
| Layout & Read Length | `PAIRED` (2x75 bp) |
| Instrument | Illumina NovaSeq 6000 |
| Reference genome | TriTrypDB-68 *L. major* Friedlin 2021 (`LMJFC`) |

## Sample Table

| Sample ID | Library Name | Replicate | Condition | Raw R1 | Raw R2 | Aligned Fragments (TNOAR) |
|-----------|--------------|-----------|-----------|--------|--------|---------------------------|
| C1 | `LM_RS01_C1` | 1 | Axenic promastigote control | `C1_1.fastq.gz` | `C1_2.fastq.gz` | 8,514,442 |
| C2 | `LM_RS01_C2` | 2 | Axenic promastigote control | `C2_1.fastq.gz` | `C2_2.fastq.gz` | 9,701,867 |
| C3 | `LM_RS01_C3` | 3 | Axenic promastigote control | `C3_1.fastq.gz` | `C3_2.fastq.gz` | 9,456,888 |
