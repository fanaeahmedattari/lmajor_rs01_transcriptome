#!/usr/bin/env Rscript
# gene-level counts, TPM, annotation and QC statistics.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "00_config.R"))
suppressPackageStartupMessages({library(data.table); library(jsonlite)})

stopifnot(file.exists(QUANTI_FILE, ALIGN_STATS, REF_GFF))

# ---- 1. Exon-level -> gene-level counts for both orientations
quanti <- fread(QUANTI_FILE, sep = "\t")
setnames(quanti, 1, "orientation")
SAMPLES <- names(quanti)[-seq_len(match("Attributes", names(quanti)))]
stopifnot(all(c(MRNA_ORIENTATION, BACKGROUND_ORIENTATION) %in% quanti$orientation),
          all(grepl("gene_id=", quanti$Attributes)),
          file.exists(file.path(FASTP_DIR, paste0(SAMPLES, "_fastp.json"))))
quanti[, gene_id := sub(".*gene_id=([^;]+).*", "\\1", Attributes)]

by_gene <- quanti[, c(lapply(.SD, sum), list(exon_length = sum(End - Start + 1L))),
                  by = .(orientation, gene_id), .SDcols = SAMPLES]
mrna       <- by_gene[orientation == MRNA_ORIENTATION]
background <- by_gene[orientation == BACKGROUND_ORIENTATION][match(mrna$gene_id, gene_id)]
stopifnot(!anyNA(background$gene_id), !anyDuplicated(mrna$gene_id))

to_matrix <- function(dt) { m <- as.matrix(dt[, ..SAMPLES]); rownames(m) <- dt$gene_id; m }
M_counts <- to_matrix(mrna); M_background <- to_matrix(background)
stopifnot(colSums(M_counts) > colSums(M_background))

# ---- 2. TPM from mRNA-strand counts
rpk   <- M_counts / (mrna$exon_length / 1000)
M_tpm <- sweep(rpk, 2, colSums(rpk) / 1e6, "/")
stopifnot(isTRUE(all.equal(unname(colSums(M_tpm)), rep(1e6, ncol(M_tpm)))))

# ---- 3. Annotation (GFF3 gene rows)
gff <- fread(cmd = paste("grep -v '^#'", shQuote(REF_GFF)), sep = "\t", header = FALSE, quote = "",
             col.names = c("chromosome", "source", "feature", "start", "end", "score", "strand", "phase", "attributes"))
gff <- gff[grepl(GENE_FEATURE_PATTERN, feature)]
attr_value <- function(key) {
  has_key <- grepl(paste0("(^|;)", key, "="), gff$attributes)
  ifelse(has_key, URLdecode(sub(paste0(".*(^|;)", key, "=([^;]*).*"), "\\2", gff$attributes)), NA_character_)
}
annotation <- gff[, .(gene_id = attr_value("ID"), gene_name = attr_value("Name"), description = attr_value("description"),
                      biotype = attr_value("ebi_biotype"), chromosome, start, end, strand)]
gene_meta <- annotation[match(rownames(M_counts), gene_id)]
stopifnot(!anyNA(gene_meta$gene_id), !anyNA(gene_meta$biotype))
gene_meta[, `:=`(exon_length = mrna$exon_length,
                 gene_name   = fifelse(is.na(gene_name), gene_id, gene_name),
                 description = fifelse(is.na(description), MISSING_DESCRIPTION, description))]
gene_meta[, `:=`(is_uncharacterized = grepl(UNCHARACTERIZED_PATTERN, description, ignore.case = TRUE),
                 biotype_group = fcase(biotype %in% NCRNA_BIOTYPES, "ncRNA",
                                       biotype %in% STRUCTURAL_RNA_BIOTYPES, "rRNA_tRNA", default = biotype))]

# ---- 4. fastp and READemption alignment statistics
fastp <- rbindlist(lapply(SAMPLES, function(s) {
  j <- fromJSON(file.path(FASTP_DIR, paste0(s, "_fastp.json")))
  stopifnot(grepl("^paired", j$summary$sequencing))
  data.table(sample_id = s, raw_pairs = j$summary$before_filtering$total_reads / 2,
             clean_pairs = j$summary$after_filtering$total_reads / 2)
}))
align_raw <- fread(ALIGN_STATS, sep = "\t", skip = 1, check.names = FALSE)
align_raw <- align_raw[match(SAMPLES, align_raw[[1]])]
stopifnot(!anyNA(align_raw[[1]]))
align_col <- function(name) as.numeric(align_raw[[name]])
qc_summary <- cbind(fastp, data.table(
  input_reads       = align_col("No. of input reads"),
  aligned_fragments = align_col("Total no. of aligned fragments"),
  unique_pct = align_col("Percentage of uniquely aligned fragments (in relation to all aligned fragments)"),
  multi_pct  = align_col("Percentage of multiple aligned fragments (in relation to all aligned fragments)")))
stopifnot(qc_summary$input_reads == 2 * qc_summary$clean_pairs)

saveRDS(list(M_counts = M_counts, M_background = M_background, M_tpm = M_tpm,
             gene_meta = as.data.frame(gene_meta), qc_summary = as.data.frame(qc_summary)),
        file.path(RDS_DIR, "01_data_objects.RDS"))
cat(sprintf("Step 01 done: %d loci, samples: %s\n", nrow(M_counts), paste(SAMPLES, collapse = ", ")))