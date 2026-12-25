# Paths and analysis parameters
script_dir  <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
PROJECT_DIR <- normalizePath(file.path(script_dir, "../.."))
OUT_DIR     <- file.path(PROJECT_DIR, "09_downstream_R/output")
RDS_DIR <- file.path(OUT_DIR, "rdata"); TAB_DIR <- file.path(OUT_DIR, "tables"); FIG_DIR <- file.path(OUT_DIR, "figures")
for (d in c(RDS_DIR, TAB_DIR, FIG_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
QUANTI_FILE <- file.path(PROJECT_DIR, "05_reademption/output/lmajor_gene_quanti_combined/gene_wise_quantifications_combined.csv")
ALIGN_STATS <- file.path(PROJECT_DIR, "05_reademption/output/align/reports_and_stats/fragment_alignment_stats_transposed.csv")
FASTP_DIR   <- file.path(PROJECT_DIR, "04_qc/fastp")
REF_GFF     <- file.path(PROJECT_DIR, "02_reference/TriTrypDB-68_LmajorFriedlin2021.gff")
# --- Library strandedness
MRNA_ORIENTATION       <- "anti-sense"
BACKGROUND_ORIENTATION <- "sense"
# --- Annotation
GENE_FEATURE_PATTERN    <- "gene$"
NCRNA_BIOTYPES          <- c("ncRNA", "misc_RNA")
STRUCTURAL_RNA_BIOTYPES <- c("rRNA", "tRNA")
UNCHARACTERIZED_PATTERN <- "hypothetical|unspecified|unknown function|uncharacteri[sz]ed|^N/D$"
LABEL_CHARACTERIZED <- "Characterized product"
GROUP_UNCHAR        <- "Hypothetical / uncharacterized"
GROUP_NONCODING     <- "Non-coding RNA"
GROUP_OTHER         <- "Other annotated"
# --- Detection and abundance tiers (percentiles of mean TPM among detected loci)
MIN_COUNT_DETECT      <- 1
DETECT_MIN_REPLICATES <- 1
TPM_CUTOFFS <- c(1, 10)
TIER_PROBS  <- c(0.10, 0.25, 0.75, 0.90)
tp <- TIER_PROBS * 100
TIER_LABELS <- c(sprintf("\u2265 P%g", tp[4]), sprintf("P%g-P%g", tp[3], tp[4]),
                 sprintf("P%g-P%g (core)", tp[2], tp[3]), sprintf("P%g-P%g", tp[1], tp[2]),
                 sprintf("< P%g", tp[1]))
TIER_TOP <- TIER_LABELS[1]; TIER_CORE <- TIER_LABELS[3]
# --- Tables, enrichment, figures
TOP_N_TABLE <- 25; TOP_N_SUPP <- 100; TOP_N_CATALOG <- 50
ENRICH_FDR <- 0.05; ENRICH_MIN_GENES <- 3
LABEL_MAX_CHARS <- 45
# Stage-associated gene families, matched on TriTrypDB product descriptions
MARKER_PATTERNS <- c("GP63" = "GP63|leishmanolysin", "SHERP" = "sherp|small hydrophilic endoplasmic",
                     "Amastin" = "amastin")
FIG_WIDTH_MM <- 183; FIG_WIDTH_SINGLE_MM <- 89
# --- GO annotation (TriTrypDB gene-table export, release 71: one row per gene, IDs separated by ";", missing = "N/A")
GO_FILE    <- file.path(PROJECT_DIR, "02_reference/go/GeneByLocusTag_Summary.txt")
GO_SOURCES <- "Computed"
GO_ASPECTS <- c(BP = "Process", MF = "Function", CC = "Component")
GO_LABELS  <- c(BP = "Biological process", MF = "Molecular function", CC = "Cellular component")
GO_MIN_TERM_SIZE <- 10; GO_MAX_TERM_SIZE <- 500
GO_PLOT_TOP_TERMS <- 10; GO_LABEL_MAX_CHARS <- 48
# --- Keyword groups
KEYWORD_GROUPS <- c(
  "Translation & ribosome"      = "ribosom|translation|initiation factor|elongation factor",
  "Chromatin & histones"        = "histone|chromatin|nucleosome",
  "Cytoskeleton & flagellum"    = "tubulin|kinesin|dynein|flagell|axonem|paraflagellar",
  "Surface & stage-regulated"   = "amastin|surface antigen|promastigote surface|GP63|leishmanolysin|sherp|hydrophilic acylated",
  "Chaperones & folding"        = "chaperon|heat shock|hsp[0-9]|dnaj|t-complex",
  "Ubiquitin & proteasome"      = "ubiquitin|proteasome|cullin|f-box",
  "RNA binding & processing"    = "RNA.binding|alba|ZFP3|helicase|splic|RNA recognition",
  "Glycolysis & glycosome"      = "hexokinase|phosphofructokinase|glyceraldehyde|aldolase|enolase|pyruvate|phosphoglycerate|triose|glycosom",
  "Mitochondrion & respiration" = "mitochondria|citrate synthase|aconitase|isocitrate|succinate|malate dehydrogenase|cytochrome|ATP synthase|respiratory|kinetoplast",
  "Redox & antioxidant"         = "trypanothione|tryparedoxin|peroxiredoxin|peroxidase|superoxide|glutathione|thioredoxin|glutaredoxin",
  "Lipid metabolism"            = "fatty acid|elongase|lipid|sterol|desaturase|acyl",
  "Kinases & phosphatases"      = "kinase|phosphatase",
  "Transporters"                = "transporter|permease|channel|pump|carrier",
  "Peptidases"                  = "peptidase|protease|calpain|cathepsin")
GO_JACCARD_MAX <- 0.7
LANDSCAPE_LABEL_N <- 6

FIG_FONT <- "Liberation Sans"

NO_DESCRIPTION <- "N/D"
GO_LOGFDR_CAP <- 20            

TABLE_SIGNIF <- 3
TABLE_FOLD_DIGITS <- 2
LOCUS_TAG_CHR_REGEX <- "^LMJFC_(\\d{2}).*"

CODING_BIOTYPE <- "protein_coding"
TABLE_DIGITS <- 3

MISSING_DESCRIPTION <- "unspecified product"
stopifnot(grepl(UNCHARACTERIZED_PATTERN, MISSING_DESCRIPTION))

LOG_DIR <- file.path(PROJECT_DIR, "09_downstream_R/logs")
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)