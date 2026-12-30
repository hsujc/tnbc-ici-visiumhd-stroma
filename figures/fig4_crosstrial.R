#!/usr/bin/env Rscript
# Figure 4: unified pre-treatment cross-trial evaluation (complete figure, no manual assembly)
#   (A) cohort-stratified interaction forest plot, (B) GSE173839 incremental optimism-corrected AUC,
#   (C) non-pCR AUC across ICI arms vs non-immunotherapy cohorts.
# Input: results/external/ (analysis/03_external 02, 03, 05)
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

source("R/config.R")
OUT_FIG <- fig_dir()
EXT_RES <- res_dir("external")

u_single <- fread(file.path(EXT_RES, "Unified_ISPY2_Cohorts_zscore.csv"))
u_pool   <- fread(file.path(EXT_RES, "Unified_Pooled_Sensitivity_Heterogeneity.csv"))
u_prof   <- fread(file.path(EXT_RES, "v412_profile_PLR_interactions.csv"))
u_br     <- fread(file.path(EXT_RES, "BrighTNess_GSE164458_zscore.csv"))

# Panel A: Cohort-stratified Forest Plot (cited first in Results!) with exact profile PLR P-values
f_keep <- c("COL_2gene", "Elyada_myCAF", "Bagaev_CAF", "Elyada_iCAF", "IFNG_6gene")
p_map <- u_prof[, .(cohort_key = cohort, feature, p_prof)]

b1 <- merge(u_single[cohort == "GSE194040_TNBC" & feature %in% f_keep,
                     .(cohort_key = "GSE194040", feature, group = "GSE194040 Pembro (n = 29 vs 85)", OR = OR_int, lo = CI_int_lo, hi = CI_int_hi)],
            p_map, by = c("cohort_key", "feature"))
b2 <- merge(u_single[cohort == "GSE173839_TNBC" & feature %in% f_keep,
                     .(cohort_key = "GSE173839", feature, group = "GSE173839 Durva/Olap (n = 21 vs 17)", OR = OR_int, lo = CI_int_lo, hi = CI_int_hi)],
            p_map, by = c("cohort_key", "feature"))
b3 <- merge(u_pool[feature %in% f_keep,
                   .(cohort_key = "Pooled", feature, group = "Pooled Sensitivity (n = 50 vs 102)", OR = OR_int, lo = CI_int_lo, hi = CI_int_hi)],
            p_map, by = c("cohort_key", "feature"))

f_dt <- rbindlist(list(b1, b2, b3))
het_map <- u_pool[feature %in% f_keep, .(feature, het_lab = sprintf("%s\n(I\u00b2 = %.0f%%)", feature, I2_pct))]
f_dt <- merge(f_dt, het_map, by = "feature", sort = FALSE)
f_dt[, ylab := factor(het_lab, levels = het_map[match(rev(f_keep), feature), het_lab])]
f_dt[, group := factor(group, levels = c("GSE194040 Pembro (n = 29 vs 85)",
                                         "GSE173839 Durva/Olap (n = 21 vs 17)",
                                         "Pooled Sensitivity (n = 50 vs 102)"))]
f_dt[, hi_clip := pmin(hi, 12)]
f_dt[, plab := ifelse(p_prof < 0.001, sprintf("P = %.1e", p_prof), sprintf("P = %.3f", p_prof))]

p4a <- ggplot(f_dt, aes(x = OR, y = ylab, colour = group)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = pmax(lo, 0.05), xmax = hi_clip), orientation = "y",
                width = 0.22, position = position_dodge(width = 0.62), linewidth = 0.65) +
  geom_point(size = 2.6, position = position_dodge(width = 0.62)) +
  geom_text(aes(label = plab, x = 13.5), position = position_dodge(width = 0.62),
            hjust = 0, size = 2.55, show.legend = FALSE) +
  scale_x_log10(limits = c(0.045, 45), breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 8)) +
  scale_colour_manual(values = c("GSE194040 Pembro (n = 29 vs 85)" = "#1f78b4",
                                 "GSE173839 Durva/Olap (n = 21 vs 17)" = "#33a02c",
                                 "Pooled Sensitivity (n = 50 vs 102)" = "#d95f02"), name = NULL) +
  labs(title = "A. Cohort-Stratified Cross-Arm Treatment Interaction",
       subtitle = "Unified z-score Firth OR_int (<1 = lower pCR odds in ICI vs. control)",
       x = "Interaction OR per SD (log scale)", y = NULL) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5),
        legend.position = "bottom",
        legend.text = element_text(size = 8.2)) +
  guides(colour = guide_legend(nrow = 2))

# Panel B: GSE173839 TNBC Incremental Optimism-corrected AUC
inc_dt <- u_single[cohort == "GSE173839_TNBC" & feature %in% c("IFNG_6gene", "Bagaev_CAF", "COL_2gene", "Elyada_myCAF")]
inc_dt[, label := factor(feature,
  levels = c("IFNG_6gene", "Bagaev_CAF", "COL_2gene", "Elyada_myCAF"),
  labels = c("IFN-\u03b3 alone\n(Baseline)", "+ Bagaev CAF\n(P = 0.058)", "+ COL1A1/3A1\n(P = 0.054)", "+ myCAF\n(P = 0.043)"))]
inc_dt[, is_base := feature == "IFNG_6gene"]

p4b <- ggplot(inc_dt, aes(x = label, y = AUC_inc_corr, fill = is_base)) +
  geom_col(width = 0.58) +
  geom_text(aes(label = sprintf("%.3f", AUC_inc_corr)), vjust = -0.45, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c("TRUE" = "#9ca3af", "FALSE" = "#2b7bba"), guide = "none") +
  coord_cartesian(ylim = c(0.5, 0.90)) +
  labs(title = "B. GSE173839 TNBC (Durva/Olap, n = 21)",
       subtitle = "Harrell optimism-corrected AUC alongside IFN-\u03b3",
       x = NULL, y = "Optimism-corrected AUC (pCR)") +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5),
        axis.text.x = element_text(size = 8.8))

# Panel C: Cross-cohort non-pCR AUC for COL1A1/3A1 and myCAF
c_dt <- data.table(
  cohort = rep(c("I-SPY2 Pembro\n(GSE194040, n=29)", "I-SPY2 Durva/Olap\n(GSE173839, n=21)",
                 "I-SPY2 Control\n(GSE194040, n=85)", "I-SPY2 FFPE Control\n(GSE173839, n=17)",
                 "BrighTNess (No ICI)\n(GSE164458, n=482)"), times = 2),
  arm_type = rep(c("ICI arm", "ICI arm", "Non-ICI arm", "Non-ICI arm", "Non-ICI arm"), times = 2),
  sig = rep(c("Fibrillar Collagen (COL1A1/3A1)", "Myofibroblastic CAF (Elyada myCAF)"), each = 5),
  auc_nonpcr = c(
    1 - u_single[cohort == "GSE194040_TNBC" & feature == "COL_2gene", AUC_pCR_ICI],
    1 - u_single[cohort == "GSE173839_TNBC" & feature == "COL_2gene", AUC_pCR_ICI],
    1 - u_single[cohort == "GSE194040_TNBC" & feature == "COL_2gene", AUC_pCR_Ctr],
    1 - u_single[cohort == "GSE173839_TNBC" & feature == "COL_2gene", AUC_pCR_Ctr],
    u_br[feature == "COL_2gene", AUC_nonpCR],
    1 - u_single[cohort == "GSE194040_TNBC" & feature == "Elyada_myCAF", AUC_pCR_ICI],
    1 - u_single[cohort == "GSE173839_TNBC" & feature == "Elyada_myCAF", AUC_pCR_ICI],
    1 - u_single[cohort == "GSE194040_TNBC" & feature == "Elyada_myCAF", AUC_pCR_Ctr],
    1 - u_single[cohort == "GSE173839_TNBC" & feature == "Elyada_myCAF", AUC_pCR_Ctr],
    u_br[feature == "Elyada_myCAF", AUC_nonpCR]
  )
)
c_dt[, cohort := factor(cohort, levels = rev(unique(cohort)))]

p4c <- ggplot(c_dt, aes(x = auc_nonpcr, y = cohort, fill = arm_type)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey50") +
  geom_col(width = 0.58) +
  geom_text(aes(label = sprintf("%.2f", auc_nonpcr)), hjust = -0.15, size = 3.0, fontface = "bold") +
  facet_wrap(~ sig, nrow = 1) +
  scale_fill_manual(values = c("ICI arm" = "#6a51a3", "Non-ICI arm" = "#9ca3af"), name = NULL) +
  coord_cartesian(xlim = c(0, 0.96)) +
  labs(title = "C. Stromal Discrimination for Non-pCR Across ICI vs Non-Immunotherapy Cohorts",
       subtitle = "Reproducible unified z-score evaluation (BrighTNess GSE164458: Collagen P = 0.47, myCAF P = 0.20)",
       x = "AUC for non-pCR", y = NULL) +
  theme_bw(base_size = 10) +
  theme(strip.background = element_rect(fill = "#f3f4f6"),
        strip.text = element_text(face = "bold", size = 9.5),
        plot.title = element_text(face = "bold", size = 10.5),
        legend.position = "bottom")

fig4_v412 <- (p4a | p4b) / p4c + plot_layout(heights = c(1.18, 0.95), widths = c(1.38, 0.85))
ggsave(file.path(OUT_FIG, "Fig4_CrossTrial_DualAxis.png"), fig4_v412, width = 12.2, height = 8.2, dpi = 300, bg = "white")
ggsave(file.path(OUT_FIG, "Fig4_CrossTrial_DualAxis.pdf"), fig4_v412, width = 12.2, height = 8.2, bg = "white", device = cairo_pdf)
cat("Fig 4 v4.1.2 generated.\n")
