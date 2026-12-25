#!/usr/bin/env Rscript
#gene-level abundance, percentile tiers, length and biotype analysis.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "00_config.R"))
suppressPackageStartupMessages(library(data.table))
obj <- readRDS(file.path(RDS_DIR, "01_data_objects.RDS"))
M_counts <- obj$M_counts; M_tpm <- obj$M_tpm; SAMPLES <- colnames(M_counts)
stopifnot(identical(rownames(M_counts), rownames(M_tpm)))
df_master <- data.frame(gene_id = rownames(M_tpm),
                        setNames(as.data.frame(M_counts), paste0("count_", SAMPLES)),
                        setNames(as.data.frame(M_tpm), paste0("tpm_", SAMPLES)),
                        mean_count = rowMeans(M_counts), mean_tpm = rowMeans(M_tpm),
                        sd_tpm = apply(M_tpm, 1, sd),
                        is_detected = unname(rowSums(M_counts >= MIN_COUNT_DETECT) >= DETECT_MIN_REPLICATES),
                        row.names = NULL)
df_master$cv_tpm <- ifelse(df_master$mean_tpm > 0, df_master$sd_tpm / df_master$mean_tpm, NA_real_)
df_master <- merge(df_master, obj$gene_meta, by = "gene_id", sort = FALSE)
stopifnot(nrow(df_master) == nrow(M_tpm), !anyDuplicated(df_master$gene_id))
df_master <- df_master[order(-df_master$mean_tpm), ]
df_master$global_rank <- seq_len(nrow(df_master))
rownames(df_master) <- NULL
# ---- Abundance tiers: percentiles of mean TPM among detected loci
detected   <- df_master$is_detected
tier_cuts  <- quantile(df_master$mean_tpm[detected], TIER_PROBS)
df_master$abundance_tier <- cut(df_master$mean_tpm, c(0, tier_cuts, Inf), labels = rev(TIER_LABELS), right = FALSE)
df_master$abundance_tier[!detected] <- NA
df_master$abundance_tier <- factor(df_master$abundance_tier, levels = TIER_LABELS)
top_tier_share <- 100 * sum(df_master$mean_tpm[which(df_master$abundance_tier == TIER_TOP)]) / sum(df_master$mean_tpm)
# ---- TPM vs length, biotype differences, annotation status
det <- df_master[detected, ]
cor_len <- cor.test(det$exon_length, det$mean_tpm, method = "spearman", exact = FALSE)
pc_det <- det[det$biotype == CODING_BIOTYPE, ]
cor_len_pc <- cor.test(pc_det$exon_length, pc_det$mean_tpm, method = "spearman", exact = FALSE)
kw_biotype <- kruskal.test(log2(mean_tpm + 1) ~ factor(biotype_group), data = det)
pw_biotype <- pairwise.wilcox.test(log2(det$mean_tpm + 1), det$biotype_group, p.adjust.method = "BH")
biotype_summary <- as.data.table(df_master)[, .(n_loci = .N, n_detected = sum(is_detected),
                   median_tpm_detected = median(mean_tpm[is_detected])), by = biotype][order(-n_loci)]
uncharacterized_by_tier <- table(Tier = det$abundance_tier, Uncharacterized = det$is_uncharacterized)
cat(sprintf("Detected (count >= %g in >= %d replicate): %d/%d | tier cutoffs (TPM): %s | top tier = %.1f%% of TPM | length rho = %.3f\n",
            MIN_COUNT_DETECT, DETECT_MIN_REPLICATES, sum(detected), nrow(df_master),
            paste(round(tier_cuts, 2), collapse = ", "), top_tier_share, cor_len$estimate))
print(table(df_master$abundance_tier, useNA = "ifany")); print(biotype_summary)
# ---- Exports
catalog_cols <- c(Rank = "global_rank", Gene_ID = "gene_id", Product_Description = "description",
                  Chromosome = "chromosome", Length_bp = "exon_length", Mean_TPM = "mean_tpm", SD_TPM = "sd_tpm",
                  CV = "cv_tpm", Mean_Raw_Counts = "mean_count", Biotype = "biotype")
export_top <- function(n, file) {
  out <- df_master[seq_len(n), catalog_cols]; names(out) <- names(catalog_cols)
  is_num <- vapply(out, is.numeric, logical(1)); out[is_num] <- lapply(out[is_num], round, TABLE_DIGITS)
  write.csv(out, file.path(TAB_DIR, file), row.names = FALSE)
}
# export_top(TOP_N_TABLE, sprintf("Table2_Top%d_Expressed_Genes.csv", TOP_N_TABLE))
export_top(TOP_N_SUPP, sprintf("Supplementary_Table_S2_Top%d_Expressed_Genes.csv", TOP_N_SUPP))
is_num <- vapply(df_master, is.numeric, logical(1))
write.csv(replace(df_master, is_num, lapply(df_master[is_num], round, TABLE_DIGITS)),
          file.path(TAB_DIR, "Supplementary_Table_S1_Master_Transcriptome_Catalog.csv"), row.names = FALSE)
saveRDS(df_master, file.path(RDS_DIR, "03_annotated_master_df.RDS"))
saveRDS(list(tier_cuts = tier_cuts, top_tier_share = top_tier_share, cor_len = cor_len, cor_len_pc = cor_len_pc, n_pc_detected = nrow(pc_det), kw_biotype = kw_biotype,
             pw_biotype = pw_biotype, biotype_summary = biotype_summary, uncharacterized_by_tier = uncharacterized_by_tier),
        file.path(RDS_DIR, "03_architecture_stats.RDS"))
cat("Step 03 done.\n")