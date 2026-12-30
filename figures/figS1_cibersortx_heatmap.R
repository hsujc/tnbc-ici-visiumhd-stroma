#!/usr/bin/env Rscript
# Supplementary Figure S1: CIBERSORTx LM22 relative fractions (% of immune cells) of the four pre-treatment biopsies
# Input: results/bulk/cibersortx/cibersortx_fractions_pct.csv (analysis/02_bulk_pretx/04)
# The published figure was restyled by hand; the plotted values are the same.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("R/config.R")
FIG <- fig_dir("figS1")
tab <- fread(file.path(res_dir("bulk", "cibersortx"), "cibersortx_fractions_pct.csv"))
smp <- setdiff(names(tab), "cell_type")
d <- melt(tab, id.vars = "cell_type", variable.name = "sample", value.name = "pct")
d[, cell_type := factor(cell_type, rev(tab$cell_type))]
d[, sample := factor(sample, smp, sprintf("%s\n%s", smp, RESPONSE[smp]))]
p <- ggplot(d, aes(sample, cell_type, fill = pct)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.1f", pct)), size = 3.3) +
  scale_fill_gradient(low = "#f4f8fc", high = "#08306b", guide = "none") + scale_x_discrete(position = "bottom") +
  labs(x = NULL, y = NULL, title = "CIBERSORTx LM22 fractions (% of immune cells)") +
  theme_minimal(base_size = 11) + theme(panel.grid = element_blank(), plot.title = element_text(hjust = 0.5))
ggsave(file.path(FIG, "figS1_cibersortx.png"), p, width = 6.5, height = 9, dpi = 300, bg = "white")
