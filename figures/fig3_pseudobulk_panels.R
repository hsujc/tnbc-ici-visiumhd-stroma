#!/usr/bin/env Rscript
# Figure 3 panels: patient-level pseudobulk, pCR (P1, P2) vs non-pCR (P3, P4), DESeq2 (21_pseudobulk_deseq2.R)
#   A-C volcano plots for the whole section, macrophage niches and immune-aggregate tiles:
#       x = log2 fold change (pCR / non-pCR), y = -log10 p; coloured when padj < 0.05 and |apeglm log2FC| >= 1;
#       score genes (COL1A1, COL3A1, CD74, FTL) circled
#   D   whole-section VST expression of selected genes by specimen, with whole-section adjusted p
# The published figure was assembled and restyled by hand from these values (colours, fonts and label placement
# differ; the plotted values are the same). Output: figures/fig3/fig3_{A,B,C,D}.png
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel) })
source("R/spatial_common.R")
RES <- PB_DIR; FIG <- fig_dir("fig3")
COL <- c(pCR = "#2f6db5", `non-pCR` = "#e07b1f", ns = "grey78")
FOCUS <- c("COL1A1", "COL3A1", "CD74", "FTL"); N_LAB <- 10
th <- theme_classic(base_size = 12) + theme(plot.title = element_text(face = "bold"), legend.position = "top", legend.title = element_blank())
volcano <- function(rg, title, tag) {
  tt <- fread(file.path(RES, sprintf("%s_DESeq2.csv", rg)))[!is.na(pvalue)]
  tt[, sig := factor(sig, c("pCR", "non-pCR", "ns"))]
  lab <- rbind(tt[sig == "pCR"][order(pvalue)][seq_len(min(.N, N_LAB))], tt[sig == "non-pCR"][order(pvalue)][seq_len(min(.N, N_LAB))])[!gene %in% FOCUS]
  n_up <- sum(tt$sig == "pCR"); n_dn <- sum(tt$sig == "non-pCR")
  p <- ggplot(tt[order(sig == "ns", decreasing = TRUE)], aes(log2FC, -log10(pvalue), colour = sig)) +
    geom_point(size = 1, alpha = 0.85, stroke = 0) + geom_vline(xintercept = c(-1, 1), linetype = 2, linewidth = 0.3, colour = "grey50") +
    geom_text_repel(data = lab, aes(label = gene), size = 3, fontface = "italic", max.overlaps = Inf, min.segment.length = 0, segment.size = 0.2, show.legend = FALSE) +
    geom_point(data = tt[gene %in% FOCUS], shape = 21, size = 3, stroke = 0.8, colour = "black", fill = NA) +
    geom_text_repel(data = tt[gene %in% FOCUS], aes(label = gene), colour = "black", size = 3, fontface = "bold.italic", min.segment.length = 0, box.padding = 0.5, show.legend = FALSE) +
    scale_colour_manual(values = COL, labels = c(pCR = "Higher in pCR", `non-pCR` = "Higher in non-pCR", ns = "Other"), drop = FALSE) +
    labs(title = sprintf("%s  %s", tag, title), subtitle = sprintf("%d higher in pCR, %d in non-pCR", n_up, n_dn),
         x = "log2 fold change (pCR / non-pCR)", y = expression(-log[10]~italic(P))) + th
  ggsave(file.path(FIG, sprintf("fig3_%s.png", tag)), p, width = 6, height = 5.4, dpi = 300, bg = "white")
}
volcano("whole", "Whole section", "A"); volcano("macrophage", "Macrophage niche", "B"); volcano("immune", "Immune aggregates", "C")

# D: selected genes by specimen (whole-section VST)
GENES <- list(`Lipid-associated macrophage` = c("CCL18", "ATP6V0D2", "GPNMB", "TREM2"), Lymphoid = c("CXCL13", "LAMP3"), `Score genes` = c("FTL", "CD74", "COL1A1", "COL3A1"))
tt <- fread(file.path(RES, "whole_DESeq2.csv"))
d <- melt(tt[gene %in% unlist(GENES), c("gene", "padj", paste0("vst_", c("P1", "P2", "P3", "P4"))), with = FALSE], id.vars = c("gene", "padj"), variable.name = "specimen", value.name = "vst")
d[, specimen := sub("vst_", "", specimen)][, response := ifelse(specimen %in% c("P1", "P2"), "pCR", "non-pCR")]
d[, group := factor(rep(names(GENES), lengths(GENES))[match(gene, unlist(GENES))], names(GENES))]
d[, glab := factor(sprintf("%s\n%s", gene, ifelse(padj < 0.001, "<0.001", sprintf("%.2f", padj))), unique(sprintf("%s\n%s", unlist(GENES), sapply(unlist(GENES), function(g) { p <- tt[gene == g, padj]; ifelse(p < 0.001, "<0.001", sprintf("%.2f", p)) }))))]
pD <- ggplot(d, aes(glab, vst, colour = response, shape = specimen)) + geom_point(size = 3, position = position_dodge(width = 0.6)) +
  facet_grid(~group, scales = "free_x", space = "free_x") +
  scale_colour_manual(values = COL[c("pCR", "non-pCR")]) + scale_shape_manual(values = c(P1 = 16, P2 = 15, P3 = 15, P4 = 16)) +
  labs(title = "D  Selected genes by specimen", x = "Gene / adjusted P (whole section)", y = "Whole-section expression (VST)") +
  th + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), axis.text.x = element_text(face = "italic", size = 9))
ggsave(file.path(FIG, "fig3_D.png"), pD, width = 8, height = 5.4, dpi = 300, bg = "white")
