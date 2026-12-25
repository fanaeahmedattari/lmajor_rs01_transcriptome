#!/usr/bin/env Rscript
#GO over-representation (BP/MF/CC) of abundance tiers; keyword groups (descriptive only).
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "00_config.R"))
suppressPackageStartupMessages({library(data.table); library(clusterProfiler); library(GO.db)})

df_master <- readRDS(file.path(RDS_DIR, "03_annotated_master_df.RDS"))
detected  <- df_master[df_master$is_detected, ]
stopifnot(!anyNA(detected$abundance_tier))

# ---- GO annotation: direct terms -> ancestors
go_raw <- fread(GO_FILE, sep = "\t", quote = "", na.strings = "N/A", colClasses = "character")
setnames(go_raw, "Gene ID", "gene_id")
stopifnot(!anyDuplicated(go_raw$gene_id), all(go_raw$gene_id %in% df_master$gene_id))
id_cols <- paste(rep(GO_SOURCES, each = length(GO_ASPECTS)), "GO", GO_ASPECTS, "IDs")
stopifnot(all(id_cols %in% names(go_raw)))
direct <- melt(go_raw[, c("gene_id", id_cols), with = FALSE], id.vars = "gene_id", na.rm = TRUE)
direct <- unique(direct[, .(go_id = trimws(unlist(strsplit(value, ";")))), by = gene_id])

ancestors <- c(as.list(GOBPANCESTOR), as.list(GOMFANCESTOR), as.list(GOCCANCESTOR))
n_unmapped <- uniqueN(direct$go_id[!direct$go_id %in% names(ancestors)])   # obsolete or unknown to GO.db
direct <- direct[go_id %in% names(ancestors)]
propagated <- rbindlist(lapply(unique(direct$go_id), function(t)
  data.table(go_id = t, term_id = c(t, setdiff(ancestors[[t]], "all")))))
term2gene <- unique(merge(direct, propagated, by = "go_id", allow.cartesian = TRUE)[, .(go_id = term_id, gene_id)])
go_info <- as.data.table(AnnotationDbi::select(GO.db, unique(term2gene$go_id), c("TERM", "ONTOLOGY"), "GOID"))
setnames(go_info, c("GOID", "TERM", "ONTOLOGY"), c("go_id", "term", "ontology"))
stopifnot(all(go_info$ontology %in% names(GO_ASPECTS)))
term2gene <- merge(term2gene, go_info[, .(go_id, ontology)], by = "go_id")

# ---- ORA per tier and ontology
parse_ratio <- function(r) vapply(strsplit(r, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]), numeric(1))
run_ora <- function(tier_label, ont) {
  t2g <- term2gene[ontology == ont, .(go_id, gene_id)]
  universe <- intersect(detected$gene_id, t2g$gene_id)
  tier_genes <- intersect(detected$gene_id[detected$abundance_tier == tier_label], universe)
  res <- as.data.frame(enricher(tier_genes, universe = universe, TERM2GENE = t2g,
                                TERM2NAME = as.data.frame(go_info[, .(go_id, term)]),
                                pvalueCutoff = 1, qvalueCutoff = 1,
                                minGSSize = GO_MIN_TERM_SIZE, maxGSSize = GO_MAX_TERM_SIZE))
  res$Fold_Enrichment <- parse_ratio(res$GeneRatio) / parse_ratio(res$BgRatio)
  cbind(Ontology = ont, Tier = tier_label, res)
}
grid <- CJ(tier = c(TIER_TOP, TIER_CORE), ont = names(GO_ASPECTS), sorted = FALSE)
ora <- rbindlist(Map(run_ora, grid$tier, grid$ont))
stopifnot(nrow(ora) > 0)

# ---- Redundancy: within each tier and ontology, drop terms whose tier genes overlap (Jaccard) a more significant kept term
flag_redundant <- function(gene_sets) {
  kept <- list(); redundant <- logical(length(gene_sets))
  for (i in seq_along(gene_sets)) {
    jaccard <- vapply(kept, function(k) length(intersect(k, gene_sets[[i]])) / length(union(k, gene_sets[[i]])), numeric(1))
    redundant[i] <- length(jaccard) > 0 && max(jaccard) >= GO_JACCARD_MAX
    if (!redundant[i]) kept[[length(kept) + 1]] <- gene_sets[[i]]
  }
  redundant
}
ora <- ora[order(Tier, Ontology, p.adjust)]
ora[, Redundant := flag_redundant(strsplit(geneID, "/")), by = .(Tier, Ontology)]

# ---- Annotation coverage (ncRNA/rRNA/tRNA carry no GO, so protein-coding loci are reported separately)
detected$has_go <- detected$gene_id %in% term2gene$gene_id
coverage <- rbindlist(lapply(names(GO_ASPECTS), function(o) {
  annotated <- detected$gene_id %in% term2gene[ontology == o, gene_id]
  data.table(Ontology = o, Detected_Loci = nrow(detected), Detected_Annotated = sum(annotated),
             Protein_Coding_Detected = sum(detected$biotype == CODING_BIOTYPE),
             Protein_Coding_Annotated = sum(annotated & detected$biotype == CODING_BIOTYPE))
}))
coverage_tier <- as.data.table(detected)[biotype == CODING_BIOTYPE,
  .(Loci = .N, GO_Annotated = sum(has_go), GO_Pct = 100 * mean(has_go)), by = .(Tier = abundance_tier)][order(Tier)]

# ---- Tables
tbl_cols <- c(Ontology = "Ontology", GO_ID = "ID", Term = "Description", Gene_Ratio = "GeneRatio",
              Background_Ratio = "BgRatio", Fold_Enrichment = "Fold_Enrichment", P_Value = "pvalue",
              FDR_BH = "p.adjust", Count = "Count", Redundant = "Redundant")
ora_tbl <- ora[, c("Tier", unname(tbl_cols)), with = FALSE]
setnames(ora_tbl, unname(tbl_cols), names(tbl_cols))
table3 <- ora_tbl[Tier == TIER_TOP & FDR_BH < ENRICH_FDR & Count >= ENRICH_MIN_GENES & !Redundant][order(Ontology, FDR_BH)][, !"Tier"]
table3_out <- copy(table3)[, `:=`(Fold_Enrichment = round(Fold_Enrichment, TABLE_FOLD_DIGITS), P_Value = signif(P_Value, TABLE_SIGNIF), FDR_BH = signif(FDR_BH, TABLE_SIGNIF))][, !"Redundant"]
# write.csv(table3_out, file.path(TAB_DIR, "Table3_GO_Enrichment_TopTier.csv"), row.names = FALSE)
write.csv(ora_tbl[order(Tier, Ontology, FDR_BH)], file.path(TAB_DIR, "Supplementary_Table_S4_GO_Enrichment_All.csv"), row.names = FALSE)
write.csv(coverage, file.path(TAB_DIR, "Supplementary_Table_S6_GO_Annotation_Coverage.csv"), row.names = FALSE)
write.csv(coverage_tier, file.path(TAB_DIR, "Supplementary_Table_S7_GO_Coverage_by_Tier.csv"), row.names = FALSE)

# ---- Keyword groups: descriptive composition of the top-N transcripts
group <- rep(NA_character_, nrow(df_master))
group[df_master$biotype_group %in% c("ncRNA", "rRNA_tRNA")] <- GROUP_NONCODING
for (g in names(KEYWORD_GROUPS))
  group[is.na(group) & grepl(KEYWORD_GROUPS[[g]], df_master$description, ignore.case = TRUE)] <- g
rest <- is.na(group)
group[rest] <- ifelse(df_master$is_uncharacterized[rest], GROUP_UNCHAR, GROUP_OTHER)
df_master$functional_group <- group

catalog_cols <- c(Rank = "global_rank", Gene_ID = "gene_id", Product_Description = "description",
                  Functional_Category = "functional_group", Chromosome = "chromosome", Length_bp = "exon_length",
                  Mean_TPM = "mean_tpm", SD_TPM = "sd_tpm", CV = "cv_tpm", Mean_Raw_Counts = "mean_count", Biotype = "biotype")
top_catalog <- df_master[seq_len(TOP_N_CATALOG), catalog_cols]; names(top_catalog) <- names(catalog_cols)
is_num <- vapply(top_catalog, is.numeric, logical(1)); top_catalog[is_num] <- lapply(top_catalog[is_num], round, 3)
write.csv(top_catalog, file.path(TAB_DIR, sprintf("Supplementary_Table_S5_Top%d_Functional_Catalog.csv", TOP_N_CATALOG)), row.names = FALSE)

saveRDS(list(ora = as.data.frame(ora), coverage = as.data.frame(coverage), coverage_tier = as.data.frame(coverage_tier),
             top_catalog = top_catalog, n_unmapped_go_ids = n_unmapped, go_db_version = as.character(packageVersion("GO.db"))),
        file.path(RDS_DIR, "04_enrichment_results.RDS"))
cat(sprintf("Step 04 done: %d GO terms significant in %s (FDR < %g); %d GO IDs not in GO.db\n",
            nrow(table3), TIER_TOP, ENRICH_FDR, n_unmapped))
print(coverage); print(coverage_tier); print(table3[, .N, by = Ontology]); print(table(df_master$functional_group))