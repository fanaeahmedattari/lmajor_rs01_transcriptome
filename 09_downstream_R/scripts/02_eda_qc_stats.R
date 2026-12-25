#!/usr/bin/env Rscript
#sequencing/alignment/strand QC (Table 1) and replicate concordance (Table S3).
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "00_config.R"))

obj <- readRDS(file.path(RDS_DIR, "01_data_objects.RDS"))
M_counts <- obj$M_counts; M_background <- obj$M_background; M_tpm <- obj$M_tpm
SAMPLES <- colnames(M_counts)
stopifnot(identical(obj$qc_summary$sample_id, SAMPLES))

# ---- Per-sample QC.
sq <- obj$qc_summary
sq$retention_pct    <- 100 * sq$clean_pairs / sq$raw_pairs
sq$align_rate_pct   <- 100 * sq$aligned_fragments / sq$clean_pairs
sq$mrna_counts      <- colSums(M_counts)
sq$background_counts <- colSums(M_background)
sq$genic_counts     <- sq$mrna_counts + sq$background_counts
sq$genic_pct        <- 100 * sq$genic_counts / sq$aligned_fragments
sq$strand_purity_pct <- 100 * sq$mrna_counts / sq$genic_counts
stopifnot(sq$genic_counts <= sq$aligned_fragments)

rows <- c(list(
  list("Raw read pairs", sq$raw_pairs, "int", "Total"),
  list("Clean read pairs (fastp)", sq$clean_pairs, "int", "Total"),
  list("Retention after fastp (%)", sq$retention_pct, "pct", "Mean"),
  list("Aligned fragments", sq$aligned_fragments, "int", "Total"),
  list("Alignment rate (% of clean pairs)", sq$align_rate_pct, "pct", "Mean"),
  list("Uniquely aligned (% of aligned)", sq$unique_pct, "pct", "Mean"),
  list("Multiply aligned (% of aligned)", sq$multi_pct, "pct", "Mean"),
  list("Fragments on annotated genes (% of aligned)", sq$genic_pct, "pct", "Mean"),
  list("Counts on mRNA strand", sq$mrna_counts, "int", "Total"),
  list("Counts on opposite strand", sq$background_counts, "int", "Total"),
  list("Strand specificity (% on mRNA strand)", sq$strand_purity_pct, "pct", "Mean"),
  list(sprintf("Genes with count >= %g", MIN_COUNT_DETECT), colSums(M_counts >= MIN_COUNT_DETECT), "int", "Mean")),
  lapply(TPM_CUTOFFS, function(cut) list(sprintf("Genes with TPM >= %g", cut), colSums(M_tpm >= cut), "int", "Mean")))

df_table1 <- do.call(rbind, lapply(rows, function(r) {
  fmt <- if (r[[3]] == "pct") function(x) sprintf("%.2f%%", x) else function(x) format(round(x), big.mark = ",", trim = TRUE)
  summary_value <- if (r[[4]] == "Total") sum(r[[2]]) else mean(r[[2]])
  data.frame(Metric = r[[1]], setNames(as.list(fmt(r[[2]])), SAMPLES),
             Summary = sprintf("%s (%s)", fmt(summary_value), r[[4]]), check.names = FALSE)
}))
write.csv(df_table1, file.path(TAB_DIR, "Table1_Sequencing_Alignment_QC.csv"), row.names = FALSE)

# ---- Replicate concordance on log2(TPM + 1); the detection rule comes from 00_config.R
n_rep        <- ncol(M_counts)
n_det_reps   <- rowSums(M_counts >= MIN_COUNT_DETECT)
detected     <- n_det_reps >= DETECT_MIN_REPLICATES
detected_all <- n_det_reps == n_rep
log_tpm      <- log2(M_tpm + 1)
cor_pearson  <- cor(log_tpm[detected_all, ], method = "pearson")
cor_spearman <- cor(log_tpm[detected_all, ], method = "spearman")
cor_all_p    <- cor(log_tpm, method = "pearson")
cor_all_s    <- cor(log_tpm, method = "spearman")
mean_offdiag <- function(m) mean(m[upper.tri(m)])
cv <- apply(M_tpm[detected_all, ], 1, sd) / rowMeans(M_tpm[detected_all, ])
pct_of_total <- function(n) sprintf("%d (%.2f%%)", n, 100 * n / nrow(M_counts))
df_s3 <- data.frame(
  Metric = c("Annotated loci",
             sprintf("Loci with count >= %g in all %d replicates", MIN_COUNT_DETECT, n_rep),
             sprintf("Detected loci (count >= %g in >= %d replicate(s))", MIN_COUNT_DETECT, DETECT_MIN_REPLICATES),
             "Undetected loci",
             "Mean Pearson r, loci detected in all replicates (log2 TPM+1)", "Mean Spearman rho, loci detected in all replicates",
             "Mean Pearson r, all loci", "Mean Spearman rho, all loci",
             "Median CV of TPM, loci detected in all replicates", "IQR of CV, loci detected in all replicates",
             "Mean strand specificity (%)"),
  Value = c(nrow(M_counts), pct_of_total(sum(detected_all)), pct_of_total(sum(detected)), pct_of_total(sum(!detected)),
            sprintf("%.4f", c(mean_offdiag(cor_pearson), mean_offdiag(cor_spearman), mean_offdiag(cor_all_p),
                              mean_offdiag(cor_all_s), median(cv), IQR(cv))),
            sprintf("%.2f", mean(sq$strand_purity_pct))))
write.csv(df_s3, file.path(TAB_DIR, "Supplementary_Table_S3_Replicate_QC_Metrics.csv"), row.names = FALSE)
saveRDS(list(sample_qc = sq, df_table1 = df_table1, df_s3 = df_s3, cor_pearson = cor_pearson, cor_spearman = cor_spearman,
             cor_all_p = cor_all_p, cor_all_s = cor_all_s, n_corr_loci = sum(detected_all), n_detected = sum(detected), median_cv = median(cv), iqr_cv = IQR(cv)),
        file.path(RDS_DIR, "02_qc_and_eda_metrics.RDS"))
cat("Step 02 done.\n")
