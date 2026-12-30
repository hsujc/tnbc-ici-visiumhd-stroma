#!/usr/bin/env Rscript
# Figure 1 panels: one row per specimen (stacked A-D by hand)
#   H&E (Space Ranger hires image) | named BANKSY domains (lambda = 0.8, 16 um) | CNV-adjusted L1 composition per domain
# Input: results/spatial/banksy/<specimen>_banksy_bins16.csv.gz (05), 03_domain_names.csv (06)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(png); library(jsonlite) })
source("R/spatial_common.R")
RES <- BANKSY_DIR; FIG <- fig_dir("fig1")
CAT_COL <- c(Tumor = "#e34948", Tumor_interface = "#f2a07b", Treatment_response = "#a1561c", Epithelium_normal = "#eda100", Immune = "#2a78d6",
             Stroma = "#1baf7a", Vascular = "#d55fa3", Adipose = "#e8dc9a", Nerve = "#8a63d2")
L1_COL <- c(Malignant = "#e34948", Epithelial_uncertain = "#f4a6a0", Epithelial_normal = "#eda100", Fibroblast = "#008300", Mural = "#1baf7a", Endothelial = "#e87ba4",
            Myeloid = "#6250d6", T_NK = "#2a78d6", B = "#7fb2f0", Plasma = "#0d3d82", Mast = "#a0522d", Adipocyte = "#f2d06b")
shade <- function(col, n) if (n == 1) col else sapply(seq(0, 0.55, length.out = n), function(a) rgb(t((1 - a) * col2rgb(col) + a * 255) / 255))   # same hue, dark -> light
NM0 <- fread(file.path(RES, "03_domain_names.csv"))
for (s in c("P1", "P2", "P3", "P4")) {
  d <- fread(file.path(RES, paste0(s, "_banksy_bins16.csv.gz")))
  nm <- NM0[sample == s][order(factor(category, names(CAT_COL)), domain)]
  nm[, label := sprintf("D%d %s", domain, region)]
  nm[, col := shade(CAT_COL[category[1]], .N), by = category]
  d[, label := factor(nm$label[match(domain, nm$domain)], nm$label)]
  l1 <- d[!is.na(L1_CNVadj) & !L1_CNVadj %in% c("Low_UMI", "Unassigned"), .N, by = .(domain, L1_CNVadj)][, f := N / sum(N), by = domain]
  sf <- fromJSON(sr_outs(s, "binned_outputs/square_016um/spatial/scalefactors_json.json"))
  img <- readPNG(sr_outs(s, "spatial/tissue_hires_image.png")); H <- dim(img)[1]; W <- dim(img)[2]
  d[, `:=`(x = pxl_col * sf$tissue_hires_scalef, y = pxl_row * sf$tissue_hires_scalef)]
  xr <- range(d$x) + c(-30, 30); yr <- range(d$y) + c(-30, 30); bw <- 16 / sf$microns_per_pixel * sf$tissue_hires_scalef * 1.02
  cx <- coord_equal(xlim = xr, ylim = -rev(yr), expand = FALSE)
  pA <- ggplot() + annotation_raster(img, 0, W, -H, 0) + cx + theme_void() + ggtitle(paste(s, "— H&E"))
  pB <- ggplot(d, aes(x, -y, fill = label)) + geom_tile(width = bw, height = bw) + cx + scale_fill_manual(values = setNames(nm$col, nm$label), name = NULL) +
    guides(fill = guide_legend(ncol = 1)) + theme_void() + ggtitle("BANKSY domains, named (λ = 0.8, 16 µm)") + theme(legend.text = element_text(size = 9))
  l1$label <- factor(nm$label[match(l1$domain, nm$domain)], rev(nm$label)); l1$L1_CNVadj <- factor(l1$L1_CNVadj, names(L1_COL))
  pC <- ggplot(l1, aes(f, label, fill = L1_CNVadj)) + geom_col(width = 0.75, colour = "white", linewidth = 0.2) + scale_fill_manual(values = L1_COL, name = NULL, drop = TRUE) +
    scale_x_continuous(labels = scales::percent, expand = c(0, 0)) + labs(x = "16 µm bins (assigned, CNV-adjusted L1)", y = NULL, title = "Composition (RCTD Breast_ref_v1.2)") +
    theme_minimal(base_size = 10) + theme(panel.grid = element_blank(), plot.title = element_text(face = "bold"), legend.position = "bottom") + guides(fill = guide_legend(nrow = 2))
  p <- (pA | pB | pC) + plot_layout(widths = c(1, 1, 0.9))
  ggsave(file.path(FIG, sprintf("fig1_%s.png", s)), p, width = 24, height = 8, dpi = 250, bg = "white", device = ragg::agg_png)
  cat(s, "done\n")
}
