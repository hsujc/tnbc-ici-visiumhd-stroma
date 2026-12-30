#!/usr/bin/env Rscript
# Supplementary Figures S2 and S3 (institutional pre-treatment biopsies; analysis/02_bulk_pretx/01)
#   S2: Hallmark GSEA, pCR vs non-pCR (top 17 by p enriched in pCR + top 3 enriched in non-pCR; * padj < 0.05)
#   S3: ssGSEA scores (IFNG_6gene, DC_Danaher, Elyada_myCAF, Bagaev_CAF) of the four biopsies on one scale
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel) })
source("R/config.R")
B <- res_dir("bulk")

# ---- S2
g <- fread(file.path(B, "GSEA", "GSEA_Hallmark_pCR_vs_nonpCR.csv")); n_up <- 17; n_down <- 3
g <- rbind(g[NES > 0][order(pval)][seq_len(min(n_up, .N))], g[NES < 0][order(pval)][seq_len(min(n_down, .N))])
g[, Direction := factor(ifelse(NES > 0, "Enriched in pCR", "Enriched in non-pCR"), levels = c("Enriched in non-pCR", "Enriched in pCR"))]
g[, lab := sprintf("%s%s", substr(pathway, 1, 60), ifelse(padj < 0.05, " *", ""))]
p2 <- ggplot(g, aes(reorder(lab, NES), NES, fill = Direction)) + geom_col(width = 0.7) + coord_flip() +
  scale_fill_manual(values = c("Enriched in non-pCR" = "#377eb8", "Enriched in pCR" = "#e41a1c"), drop = FALSE) +
  labs(title = "GSEA Hallmark: pCR vs non-pCR",
       subtitle = sprintf("top %d by p enriched in pCR + top %d enriched in non-pCR; * padj < 0.05", n_up, n_down), x = NULL, y = "NES") +
  theme_minimal(base_size = 8)
ggsave(file.path(fig_dir("figS2"), "figS2_hallmark_gsea.png"), p2, width = 9, height = 6, dpi = 300, bg = "white")

# ---- S3
ssg <- fread(file.path(B, "ssGSEA", "ssGSEA_scores_matrix.csv"))
keep_sets <- c("IFNG_6gene_Ayers", "DC_Danaher", "Elyada_myCAF", "Bagaev_CAF")
mlt <- melt(ssg[gene_set %in% keep_sets], id.vars = "gene_set", variable.name = "sample", value.name = "ssGSEA")
mlt[, response := RESPONSE[as.character(sample)]]
mlt[, paired := ifelse(sample %in% c("P1-pre", "P4-pre"), "Matched to Visium HD", "Bulk only")]
mlt[, gene_set := factor(gene_set, levels = keep_sets, labels = c("IFNG_6gene (Ayers)", "DC_Danaher", "Elyada_myCAF", "Bagaev_CAF"))]
p3 <- ggplot(mlt, aes(x = response, y = ssGSEA, colour = response, shape = paired)) +
  geom_point(size = 3.5, position = position_dodge(width = 0.25)) +
  geom_text_repel(aes(label = sample), size = 2.9, box.padding = 0.35, point.padding = 0.25, min.segment.length = 0.2, show.legend = FALSE, seed = 2026) +
  facet_wrap(~ gene_set, nrow = 1) +
  scale_colour_manual(values = c("pCR" = "#2b7bba", "non-pCR" = "#d95f02"), name = "Response") +
  scale_shape_manual(values = c("Matched to Visium HD" = 16, "Bulk only" = 1), name = "Specimen") +
  coord_cartesian(ylim = c(-0.55, 0.65)) +
  labs(title = "Descriptive baseline ssGSEA scores in institutional pre-treatment biopsies (n = 4)",
       subtitle = "Unified ssGSEA scale across all four biopsies (descriptive only)", x = NULL, y = "ssGSEA score (common scale)") +
  theme_bw(base_size = 10.5) +
  theme(strip.background = element_rect(fill = "#f3f4f6"), strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold", size = 11), legend.position = "bottom")
ggsave(file.path(fig_dir("figS3"), "figS3_pretx_bulk.png"), p3, width = 10.5, height = 4.6, dpi = 300, bg = "white")
