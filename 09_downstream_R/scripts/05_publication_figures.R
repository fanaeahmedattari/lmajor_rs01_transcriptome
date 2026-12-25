#!/usr/bin/env Rscript
# Figures in PDF/SVG/PNG format for publication
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "00_config.R"))
source(file.path(script_dir, "00_palette_theme.R"))
suppressPackageStartupMessages({library(data.table); library(patchwork); library(ggrepel); library(svglite)})
rds <- function(f) readRDS(file.path(RDS_DIR, paste0(f, ".RDS")))
data_objs <- rds("01_data_objects"); qc <- rds("02_qc_and_eda_metrics"); df_master <- rds("03_annotated_master_df")
arch <- rds("03_architecture_stats"); enrich <- rds("04_enrichment_results")
SAMPLES <- colnames(data_objs$M_counts); M_tpm <- data_objs$M_tpm
stopifnot(length(SAMPLES) <= length(pal$replicate))
rep_fill  <- setNames(pal$replicate[seq_along(SAMPLES)], SAMPLES)
rep_shape <- setNames(pal$replicate_shape[seq_along(SAMPLES)], SAMPLES)
df_det <- df_master[df_master$is_detected, ]
df_det$det_rank <- seq_len(nrow(df_det)); stopifnot(!is.unsorted(-df_det$mean_tpm))   # df_master is sorted by mean TPM
grid_y  <- theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.2))
log_lab <- label_comma(drop0trailing = TRUE)
wrap_text <- function(x, width) vapply(strwrap(x, width, simplify = FALSE), paste, character(1), collapse = "\n")

display_label <- function(description, gene_id, max_chars = LABEL_MAX_CHARS) {
  cut <- sub("\\s+\\S*$", "", strtrim(description, max_chars))
  cut <- sub("[ -]+$", "", sub("\\s*\\([^)]*$", "", cut))
  short <- ifelse(nchar(description) > max_chars, paste0(cut, "\u2026"), description)
  needs_tag <- description %in% NO_DESCRIPTION | duplicated(short) | duplicated(short, fromLast = TRUE)
  ifelse(needs_tag, sprintf("%s [%s]", short, sub("^[A-Za-z]+_", "", gene_id)), short)
}
# ---- Figure 1: sequencing, strandedness, reproducibility
sq <- qc$sample_qc
fate <- data.table(Sample = rep(sq$sample_id, each = 3),
  Category = factor(rep(names(pal$compartment), nrow(sq)), levels = rev(names(pal$compartment))),
  Pairs_M = as.numeric(rbind(sq$genic_counts, sq$aligned_fragments - sq$genic_counts,
                             sq$clean_pairs - sq$aligned_fragments)) / 1e6,
  Genic_Pct = rep(sq$genic_pct, each = 3))   # % of aligned fragments on annotated genes
totals <- data.frame(Sample = sq$sample_id, y = sq$clean_pairs / 1e6)
p1a <- ggplot(fate, aes(Sample, Pairs_M, fill = Category)) +
  geom_col(width = 0.7, colour = bar_edge, linewidth = 0.2) +
  geom_text(data = totals, aes(Sample, y, label = sprintf("%.2f M", y)), inherit.aes = FALSE, vjust = -0.5, size = txt) +
  geom_text(data = fate[Category == names(pal$compartment)[1]], aes(label = sprintf("%.2f M\n(%.1f%%)", Pairs_M, Genic_Pct)),
            position = position_stack(vjust = 0.5), size = txt, colour = "white", lineheight = 0.9) +
  scale_fill_manual(values = pal$compartment, breaks = names(pal$compartment), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Biological replicate", y = "Clean read pairs (millions)", tag = "a")
strand <- data.table(Sample = rep(sq$sample_id, each = 2),
  Strand = factor(rep(names(pal$strand), nrow(sq)), levels = rev(names(pal$strand))),
  Percentage = as.numeric(rbind(sq$strand_purity_pct, 100 - sq$strand_purity_pct)))
p1b <- ggplot(strand, aes(Sample, Percentage, fill = Strand)) +
  geom_col(width = 0.7, colour = bar_edge, linewidth = 0.2) +
  geom_text(data = strand[Strand == names(pal$strand)[1]], aes(y = Percentage / 2, label = sprintf("%.2f%%", Percentage)),
            size = txt, colour = "white") +
  geom_text(data = strand[Strand == names(pal$strand)[2]], aes(y = 100, label = sprintf("%.2f%%", Percentage)),
            vjust = -0.5, size = txt) +
  scale_fill_manual(values = pal$strand, breaks = names(pal$strand), name = NULL) +
  scale_y_continuous(labels = label_number(suffix = "%"), expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Biological replicate", y = "Counts on annotated genes (%)", tag = "b")
dens <- data.table(Sample = rep(SAMPLES, each = nrow(M_tpm)), log2tpm = log2(as.vector(M_tpm) + 1))[as.vector(M_tpm) > 0]
p1c <- ggplot(dens, aes(log2tpm, colour = Sample, fill = Sample)) + geom_density(linewidth = 0.5, alpha = 0.05) +
  scale_colour_manual(values = rep_fill, name = NULL) + scale_fill_manual(values = rep_fill, name = NULL) +
  labs(x = "Abundance (log2[TPM + 1])", y = "Density", tag = "c")
stopifnot(identical(rownames(qc$cor_pearson), SAMPLES), identical(rownames(qc$cor_spearman), SAMPLES))
cor_df <- expand.grid(Col = SAMPLES, Row = SAMPLES, stringsAsFactors = FALSE)
i <- match(cor_df$Row, SAMPLES); j <- match(cor_df$Col, SAMPLES)
idx <- cbind(cor_df$Row, cor_df$Col)
cor_df$Coef  <- ifelse(i > j, qc$cor_pearson[idx], qc$cor_spearman[idx])   # lower = Pearson r, upper = Spearman rho
cor_df$Label <- sprintf("%s = %.3f", ifelse(i > j, "r", "\u03c1"), cor_df$Coef)
cor_df$Col <- factor(cor_df$Col, levels = SAMPLES); cor_df$Row <- factor(cor_df$Row, levels = rev(SAMPLES))
diag_df <- cor_df[i == j, ]; off_df <- cor_df[i != j, ]
off_df$Text <- contrast_text(off_df$Coef)
p1d <- ggplot(off_df, aes(Col, Row)) +
  geom_tile(data = diag_df, fill = grey_light, colour = "white", linewidth = 0.6) +
  geom_text(data = diag_df, aes(label = Row), size = txt, fontface = "bold") +
  geom_tile(aes(fill = Coef), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = Label, colour = Text), size = txt) +
  scale_colour_identity() + seq_fill(name = "Correlation\ncoefficient") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, tag = "d") +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank())
save_figure("Figure1_Sequencing_Strandedness_Reproducibility", (p1a + p1b) / (p1c + p1d), height_mm = 130)
# ---- Figure 2: genome-wide abundance landscape, TPM concentration, tier composition
dm <- as.data.table(df_master)
dm[, chr_no := as.integer(sub(LOCUS_TAG_CHR_REGEX, "\\1", gene_id))]
stopifnot(!anyNA(dm$chr_no), dm[, uniqueN(chr_no), by = chromosome]$V1 == 1)
chr <- dm[, .(span = max(end)), by = .(chr_no, chromosome)][order(chr_no)]
chr[, offset := cumsum(shift(span, fill = 0))]
dm <- merge(dm, chr[, .(chromosome, offset)], by = "chromosome")
dm[, pos := offset + (start + end) / 2]
land <- dm[is_detected == TRUE][order(mean_tpm)]
lab_genes <- land[order(-mean_tpm)][seq_len(LANDSCAPE_LABEL_N)]
lab_genes[, label := as.character(global_rank)]
median_tpm <- median(land$mean_tpm)
bands <- chr[chr_no %% 2 == 0, .(xmin = offset, xmax = offset + span, ymin = min(land$mean_tpm), ymax = max(land$mean_tpm))]
tier_colour <- scale_colour_manual(values = pal$tier, name = "Abundance tier",
                                   guide = guide_legend(override.aes = list(size = 1.5)))
tier_colour_nolegend <- scale_colour_manual(values = pal$tier, guide = "none")
log_y <- scale_y_log10(breaks = breaks_log(n = 6), labels = trans_format("log10", math_format(10^.x)),
                       expand = expansion(mult = c(0.02, 0.1)))
p2a <- ggplot(land, aes(pos, mean_tpm, colour = abundance_tier)) +
  geom_rect(data = bands, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "grey94") +
  geom_hline(yintercept = median_tpm, linetype = "dashed", linewidth = 0.3, colour = pal$accent) +
  geom_point(size = 0.5, stroke = 0) +
  geom_text_repel(data = lab_genes, aes(label = label), colour = "black", size = txt, nudge_y = 0.25,
                  min.segment.length = 0, segment.size = 0.2, max.overlaps = Inf, seed = 1) +
  tier_colour_nolegend + log_y +
  scale_x_continuous(breaks = chr$offset + chr$span / 2, labels = chr$chr_no, expand = expansion(mult = 0.005),
                     guide = guide_axis(n.dodge = 2)) +
  labs(x = "Chromosome (alternate chromosomes shaded)", y = "Mean abundance (TPM)", tag = "a")
p2b <- ggplot(df_det, aes(det_rank, mean_tpm, colour = abundance_tier)) + geom_point(size = 0.5, stroke = 0) +
  tier_colour + log_y + scale_x_continuous(labels = comma) +
  labs(x = "Locus rank among detected loci (descending abundance)", y = "Mean abundance (TPM)", tag = "b")
cum <- df_det[order(df_det$global_rank), ]
cum$cum_share <- 100 * cumsum(cum$mean_tpm) / sum(df_master$mean_tpm)   # share of total TPM of all loci
cum$rank_pct <- 100 * seq_len(nrow(cum)) / nrow(cum)
n_top <- sum(cum$abundance_tier == TIER_TOP); top_x <- cum$rank_pct[n_top]; top_y <- cum$cum_share[n_top]
p2c <- ggplot(cum, aes(rank_pct, cum_share)) +
  geom_path(aes(colour = abundance_tier, group = 1), linewidth = 0.9, lineend = "round") +
  annotate("segment", x = c(top_x, 0), xend = c(top_x, top_x), y = c(0, top_y), yend = c(top_y, top_y),
           linetype = "dashed", linewidth = 0.3, colour = pal$accent) +
  annotate("text", x = top_x + 3, y = top_y - 12, hjust = 0, size = txt, lineheight = 0.95,
           label = sprintf("Top %.0f%% of detected loci\n= %.1f%% of total TPM", top_x, top_y)) +
  tier_colour_nolegend + scale_x_continuous(labels = label_number(suffix = "%")) +
  scale_y_continuous(labels = label_number(suffix = "%")) +
  labs(x = "Loci ranked by abundance (% of detected loci)", y = "Cumulative share of total TPM", tag = "c")
bio <- df_det
bio$tier_rev <- factor(bio$abundance_tier, levels = rev(TIER_LABELS))
bio$biotype_group <- factor(bio$biotype_group, levels = names(pal$biotype))
bio$annotation <- ifelse(bio$is_uncharacterized, GROUP_UNCHAR, LABEL_CHARACTERIZED)
stopifnot(!anyNA(bio$biotype_group))
p2d <- ggplot(bio, aes(y = tier_rev, fill = biotype_group)) +
  geom_bar(position = "fill", width = 0.65, colour = bar_edge, linewidth = 0.2) +
  scale_fill_manual(values = pal$biotype, name = "Gene biotype",
                    labels = c(protein_coding = "Protein coding", ncRNA = "ncRNA / misc_RNA", pseudogene = "Pseudogene", rRNA_tRNA = "rRNA / tRNA")) +
  scale_x_continuous(labels = percent, expand = c(0, 0)) + labs(y = NULL, x = "Proportion of loci", tag = "d")
p2e <- ggplot(bio[bio$biotype_group == names(pal$biotype)[1], ], aes(y = tier_rev, fill = annotation)) +
  geom_bar(position = "fill", width = 0.65, colour = bar_edge, linewidth = 0.2) +
  scale_fill_manual(values = pal$annotation, name = "Annotation") +
  scale_x_continuous(labels = percent, expand = c(0, 0)) + labs(y = NULL, x = "Proportion of protein-coding loci", tag = "e") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
save_figure("Figure2_Global_Architecture_and_Tiers",
            wrap_plots(p2a, p2b, p2c, p2d, p2e, design = "AA\nBC\nDE", guides = "collect", heights = c(1.1, 1, 1)),
            height_mm = 190)
# ---- Figure 3: most abundant transcripts and multi-copy gene families
top <- df_master[seq_len(TOP_N_TABLE), ]
lab <- paste0(top$global_rank, ". ", display_label(top$description, top$gene_id))
top$label <- factor(lab, levels = rev(lab))
rep_long <- melt(as.data.table(top)[, c("label", paste0("tpm_", SAMPLES)), with = FALSE],
                 id.vars = "label", variable.name = "Sample", value.name = "TPM")
rep_long[, Sample := sub("^tpm_", "", Sample)]
p3a <- ggplot(top, aes(y = label)) +
  geom_segment(aes(x = 0, xend = mean_tpm, yend = label), colour = grey_light, linewidth = 0.4) +
  geom_point(aes(x = mean_tpm), colour = "black", size = 1.6) +
  geom_point(data = rep_long, aes(TPM, label, fill = Sample, shape = Sample), colour = "black", size = 1.5, stroke = 0.25) +
  scale_fill_manual(values = rep_fill, name = "Replicate") + scale_shape_manual(values = rep_shape, name = "Replicate") +
  scale_x_continuous(labels = comma) + labs(x = "Abundance (TPM; black = mean)", y = NULL, tag = "a") + grid_y
rep_long[, `:=`(Log2TPM = log2(TPM + 1))][, Text := contrast_text(Log2TPM)]
p3b <- ggplot(rep_long, aes(Sample, label, fill = Log2TPM)) + geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.1f", Log2TPM), colour = Text), size = txt * 0.85) +
  scale_colour_identity() + seq_fill(name = "log2(TPM + 1)") + labs(x = "Replicate", y = NULL, tag = "b") +
  theme(axis.line.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())
df_det$marker <- NA_character_
for (m in names(MARKER_PATTERNS))
  df_det$marker[is.na(df_det$marker) & grepl(MARKER_PATTERNS[[m]], df_det$description, ignore.case = TRUE)] <- m
markers <- df_det[!is.na(df_det$marker), ]
markers$marker <- factor(markers$marker, levels = names(MARKER_PATTERNS))
n_marker <- table(markers$marker)
p3c <- ggplot(markers, aes(mean_tpm, marker, colour = abundance_tier)) +
  geom_vline(xintercept = median(df_det$mean_tpm), linetype = "dashed", linewidth = 0.3, colour = pal$accent) +
  geom_point(size = 1.5, alpha = 0.85, position = position_jitter(height = 0.15, width = 0, seed = 1)) +
  scale_colour_manual(values = pal$tier, name = "Abundance tier") +
  scale_y_discrete(labels = setNames(sprintf("%s (n = %d)", names(n_marker), n_marker), names(n_marker))) +
  scale_x_log10(labels = log_lab) +
  labs(x = "Mean abundance (TPM, log10; dashed = median detected locus)", y = NULL, tag = "c")
save_figure("Figure3_Top_Transcripts_and_Multicopy_Families",
            (p3a + p3b + plot_layout(widths = c(2, 1))) / p3c + plot_layout(heights = c(2.2, 0.6)), height_mm = 180)
# ---- Figure 4: GO enrichment of the top tier (propagated computed GO, ORA) and annotation coverage per tier
# Propagated GO terms are nested, so parent and child terms can both appear; top terms per ontology are ranked by FDR.
go <- as.data.table(enrich$ora)[Tier == TIER_TOP & p.adjust < ENRICH_FDR & Count >= ENRICH_MIN_GENES & !Redundant]
stopifnot(nrow(go) > 0)
go <- go[order(p.adjust), head(.SD, GO_PLOT_TOP_TERMS), by = Ontology]
go[, key := paste(Ontology, ID)][, key := factor(key, levels = key[order(Fold_Enrichment)])]
go[, Ontology := factor(Ontology, levels = names(GO_LABELS), labels = GO_LABELS)]
go_name <- setNames(go$Description, go$key)
p4a <- ggplot(go, aes(y = key)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = pal$accent) +
  geom_segment(aes(x = 1, xend = Fold_Enrichment, yend = key), colour = grey_light, linewidth = 0.5) +
  geom_point(aes(Fold_Enrichment, size = Count, fill = -log10(p.adjust)), shape = 21, colour = "black", stroke = 0.3) +
  facet_grid(Ontology ~ ., scales = "free_y", space = "free_y") +
  seq_fill(name = "-log10(FDR)", limits = c(0, GO_LOGFDR_CAP), oob = squish,
           labels = function(b) ifelse(b >= GO_LOGFDR_CAP, paste0("\u2265", b), b)) +
  scale_size_continuous(range = c(1.5, 4.5), name = "Gene count") +
  scale_y_discrete(labels = function(k) wrap_text(unname(go_name[k]), GO_LABEL_MAX_CHARS)) +
  scale_x_continuous(breaks = function(l) sort(unique(c(1, breaks_extended()(l))))) +
  labs(x = sprintf("Fold enrichment in %s tier", TIER_TOP), y = NULL, tag = "a") + grid_y
cov <- as.data.table(enrich$coverage_tier)[, Tier := factor(Tier, levels = rev(TIER_LABELS))]
p4b <- ggplot(cov, aes(GO_Pct, Tier, fill = Tier)) +
  geom_col(width = 0.65, colour = bar_edge, linewidth = 0.2) +
  geom_text(aes(label = sprintf("%d/%d", GO_Annotated, Loci)), hjust = -0.1, size = txt) +
  scale_fill_tier(guide = "none") + scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(x = "Protein-coding loci with \u2265 1 computed GO term (%)", y = "Abundance tier", tag = "b")
save_figure("Figure4_GO_Enrichment_TopTier", p4a / p4b + plot_layout(heights = c(3, 1)), height_mm = 200)
# ---- Figure 5: keyword-group composition of the top-N transcripts (descriptive)
top_cat <- as.data.table(enrich$top_catalog)
df5 <- top_cat[, .(Count = .N, Total_TPM = sum(Mean_TPM)), by = Functional_Category]
df5[, `:=`(Count_Pct = 100 * Count / sum(Count), TPM_Pct = 100 * Total_TPM / sum(Total_TPM),
           Fill = ifelse(Functional_Category %in% names(pal$group), Functional_Category, "Other"))]
group_labels <- setNames(c(GROUP_UNCHAR, GROUP_NONCODING, "Annotated product (keyword group)"), names(pal$group))
bar5 <- function(x, label, xlab, tag)
  ggplot(df5, aes(.data[[x]], reorder(Functional_Category, .data[[x]]), fill = Fill)) +
    geom_col(width = 0.65, colour = bar_edge, linewidth = 0.2) +
    geom_text(aes(label = label), hjust = 0, nudge_x = 0.015 * max(df5[[x]]), size = txt) +
    scale_fill_manual(values = pal$group, labels = group_labels, name = NULL) +
    scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.3))) + labs(x = xlab, y = NULL, tag = tag)
p5a <- bar5("Count", sprintf("%d (%.1f%%)", df5$Count, df5$Count_Pct), sprintf("Loci in top %d", TOP_N_CATALOG), "a")
p5b <- bar5("Total_TPM", sprintf("%s (%.1f%%)", format(round(df5$Total_TPM), big.mark = ","), df5$TPM_Pct),
            sprintf("Cumulative TPM of top %d", TOP_N_CATALOG), "b")
save_figure("SuppFigure_S3_Top50_Functional_Composition",
            p5a / p5b + plot_layout(guides = "collect") & theme(legend.position = "bottom"), height_mm = 100)
# ---- Supplementary figures
pc <- df_det[df_det$biotype_group == names(pal$biotype)[1], ]   # protein-coding only: ncRNA is short and low-abundance (Fig 2d)
rho_pc <- arch$cor_len_pc; stopifnot(nrow(pc) == arch$n_pc_detected)
rho_lbl <- sprintf("All detected: Spearman \u03c1 = %.3f (n = %s)\nProtein-coding only: \u03c1 = %.3f (n = %s)",
                   unname(arch$cor_len$estimate), format(nrow(df_det), big.mark = ","),
                   unname(rho_pc$estimate), format(nrow(pc), big.mark = ","))
ps1a <- ggplot(df_det, aes(exon_length, mean_tpm)) + geom_point(alpha = 0.25, colour = oi[["blue"]], size = 0.4, stroke = 0) +
  geom_smooth(method = "loess", formula = y ~ x, colour = pal$accent, linewidth = 0.6, se = FALSE) +
  annotate("text", x = min(df_det$exon_length), y = max(df_det$mean_tpm), label = rho_lbl, hjust = 0, vjust = 1,
           size = txt, lineheight = 0.95) +
  scale_x_log10(labels = log_lab) + scale_y_log10(breaks = 10^(-3:6), labels = log_lab) +
  labs(x = "Transcript length (bp, log10)", y = "Mean abundance (TPM, log10)", tag = "a")
ps1b <- ggplot(df_det, aes(exon_length, factor(abundance_tier, levels = rev(TIER_LABELS)), fill = abundance_tier)) +
  geom_boxplot(width = 0.6, outlier.size = 0.3, outlier.alpha = 0.3, linewidth = 0.25, show.legend = FALSE) +
  scale_fill_tier() + scale_x_log10(labels = log_lab) +
  labs(x = "Transcript length (bp, log10)", y = "Abundance tier", tag = "b")
save_figure("SuppFigure_S1_Gene_Length_vs_Expression", ps1a | ps1b, height_mm = 80)
strand_df <- data.frame(mrna = rowMeans(data_objs$M_counts) + 1, opposite = rowMeans(data_objs$M_background) + 1)
decades <- 10^(0:ceiling(log10(max(strand_df))))
ps2 <- ggplot(strand_df, aes(opposite, mrna)) + geom_point(alpha = 0.25, colour = oi[["blue"]], size = 0.4, stroke = 0) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, colour = pal$accent) +
  annotate("text", x = min(strand_df$opposite), y = max(strand_df$mrna), hjust = 0, vjust = 1, size = txt,
           label = sprintf("Mean strand specificity: %.2f%%", mean(sq$strand_purity_pct))) +
  scale_x_log10(breaks = decades, labels = log_lab) + scale_y_log10(breaks = decades, labels = log_lab) +
  labs(x = "Opposite-strand mean counts + 1", y = "mRNA-strand mean counts + 1")
save_figure("SuppFigure_S2_Strand_Specificity", ps2, height_mm = 80, width_mm = FIG_WIDTH_SINGLE_MM)
cat("Step 05 done: 7 figures exported.\n")

writeLines(capture.output(sessionInfo()), file.path(LOG_DIR, "sessionInfo.txt"))
