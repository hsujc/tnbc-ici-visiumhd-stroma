#!/usr/bin/env Rscript
# Figure 2 panels: within-specimen immune topography of each focal unit (one PNG per unit, arranged A-E by hand)
#   left : region map (16 um bins; P2 drawn with x and y negated to match the H&E orientation)
#   right: log2 adjusted ratio by distance band for CD8, pan-T cell and IFN-gamma response, block-bootstrap 95% CI
#   subtitle: permutation statistics (2,000 mask rotations / translations)
# Input: results/spatial/immune_spatial/02_<unit>_regions.rds (08) and 04_within_slide_stats.csv (22)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("R/spatial_common.R")
RES <- IMMUNE_DIR; FIG <- fig_dir("fig2")
LAB <- c(P1_bed = "P1 (pCR) — tumour bed", P2_bed = "P2 (pCR) — tumour bed (BANKSY D4 + D6)",
         P3_6p = "P3 (non-pCR) — 6p−6q+1q+ nest", P3_9q = "P3 (non-pCR) — 9q− nest", P4_tumor = "P4 (non-pCR) — residual tumour")
RINGS <- c("core", "inner_edge", "out_0_50", "out_50_100", "out_100_200", "out_200_500", "distal")
RLAB <- c(core = "core\n(>50 µm in)", inner_edge = "edge\n(0–50 in)", out_0_50 = "0–50", out_50_100 = "50–100", out_100_200 = "100–200",
          out_200_500 = "200–500", distal = "distal\n(>500)", normal_epi = "normal\nlobules")
SIGCOL <- c(IFNG_resp = "#e34948", CD8 = "#2a78d6", T_cell = "#1baf7a")
REGCOL <- c(core = "#7a1b1b", inner_edge = "#e34948", out_0_50 = "#eb6834", out_50_100 = "#eda100", out_100_200 = "#c9c96a",
            out_200_500 = "#7fb2a6", distal = "#2a78d6", normal_epi = "#d55fa3")
th <- theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))
pfmt <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
ST <- fread(file.path(RES, "04_within_slide_stats.csv")); CL <- fread(file.path(RES, "04_immune_phenotype.csv"))
for (u in names(LAB)) {
  R <- readRDS(file.path(RES, paste0("02_", u, "_regions.rds"))); b <- R$bins; st <- ST[unit == u]; s <- UNITS[[u]]$s
  rg <- R$regions[signature %in% names(SIGCOL)]; rg <- merge(rg, R$ring_ci, by = c("region", "signature"), all.x = TRUE)
  rg[, region := factor(region, c(RINGS, "normal_epi"))]; rg[, la := log2(adj)]
  g <- function(stn, sg) st[stat == stn & signature == sg, obs]; pp <- function(stn, sg) pfmt(st[stat == stn & signature == sg, p_perm])
  sub <- if (R$U$type == "pCR") sprintf("tumour bed vs distal stroma: IFN-γ ×%.2f (p = %s), CD8 ×%.2f (p = %s); bed vs normal lobules: IFN-γ ×%.2f, CD8 ×%.2f",
      2^g("S_bed", "IFNG_resp"), pp("S_bed", "IFNG_resp"), 2^g("S_bed", "CD8"), pp("S_bed", "CD8"), 2^g("S_bed_normal", "IFNG_resp"), 2^g("S_bed_normal", "CD8"))
    else sprintf("CD8: core/band ×%.2f (p = %s), band/distal ×%.2f (p = %s) → %s.  IFN-γ: core/band ×%.2f (p = %s), band/distal ×%.2f (p = %s)",
      2^g("S_core", "CD8"), pp("S_core", "CD8"), 2^g("S_margin", "CD8"), pp("S_margin", "CD8"), toupper(CL[unit == u, phenotype]),
      2^g("S_core", "IFNG_resp"), pp("S_core", "IFNG_resp"), 2^g("S_margin", "IFNG_resp"), pp("S_margin", "IFNG_resp"))
  pg <- ggplot(rg, aes(region, la, colour = signature, group = signature)) + geom_hline(yintercept = 0, colour = "grey60", linetype = 2) +
    geom_line(data = rg[region != "normal_epi"], linewidth = 0.9) + geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, linewidth = 0.6, position = position_dodge(0.3)) +
    geom_point(size = 2.6, position = position_dodge(0.3)) + scale_colour_manual(values = SIGCOL, labels = c(IFNG_resp = "IFN-γ response", CD8 = "CD8", T_cell = "T cell"), name = NULL) +
    scale_x_discrete(labels = RLAB, drop = TRUE) + labs(x = "distance to boundary (µm)", y = "log2 adjusted ratio vs whole slide") + th + theme(legend.position = "top")
  b[, reg := factor(fifelse(is.na(region), "not included", region), c(RINGS, "normal_epi", "not included"))]
  pm <- ggplot(b[order(reg != "not included", decreasing = FALSE)], aes(FLIP[[s]] * x, FLIP[[s]] * y, fill = reg)) + geom_raster() + coord_equal() +
    scale_fill_manual(values = c(REGCOL, `not included` = "#ecebe7"), labels = c(RLAB, `not included` = "not included"), name = NULL, drop = TRUE) + theme_void(base_size = 11) +
    theme(legend.text = element_text(size = 9), legend.key.height = unit(0.9, "cm")) + ggtitle("Regions (16 µm bins)")
  p <- (pm | pg) + plot_layout(widths = c(1, 1.15)) + plot_annotation(title = LAB[u], subtitle = sub,
    caption = "band = stromal side 0–100 µm outside the boundary. Pseudobulk per region; adjusted ratio = signature ratio ÷ median of 100 expression-matched control sets. p: tumour-mask rotation + translation permutation (2,000). Within-slide result; not generalisable.",
    theme = theme(plot.title = element_text(face = "bold", size = 15), plot.subtitle = element_text(size = 10.5)))
  ggsave(file.path(FIG, sprintf("fig2_%s.png", u)), p, width = 17, height = 7.2, dpi = 220, bg = "white", device = ragg::agg_png)
}
