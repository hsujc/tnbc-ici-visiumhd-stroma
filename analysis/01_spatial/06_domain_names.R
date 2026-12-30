#!/usr/bin/env Rscript
# Names of the BANKSY domains (lambda = 0.8, resolution 0.5), assigned by integrating domain markers
# (05 *_domain_markers_top50.csv), 16 um RCTD composition, the CNV-adjusted L1 and inferCNV tumour tiles.
#   Output: 03_domain_names.csv (name, category, basis and composition of each domain; read by later steps and Fig 1)
suppressPackageStartupMessages(library(data.table))
source("R/spatial_common.R")
RES <- BANKSY_DIR
NM <- fread(text = "
sample|domain|region|category|basis
P4|1|Stroma_normal|Stroma|DCN, CFD, PI16, FABP4; iCAF; no CNV
P4|2|Tumor_margin_desmoplastic|Tumor_interface|30% CNV 8q+ tiles; collagen + MUCL1/SCGB2A2; surrounds D3
P4|3|Tumor_core_8q+|Tumor|74% CNV 8q+ tiles; MUCL1, SCGB2A2, AZGP1, highest Malignant weight
P4|4|Desmoplastic_stroma|Stroma|COL1A1, SFRP2, CTHRC1; myCAF; no CNV
P4|5|Lymphoid_aggregate|Immune|MS4A1, CXCR4, CD37, CD3/TRBC2, CCL19; B + T_NK weight
P4|6|Normal_lobule|Epithelium_normal|PIP, ANKRD30A, SCUBE2, GATA3, ESR1; Luminal_HR; no CNV
P4|7|Plasma_cell_rich_stroma|Immune|IGKC, IGHA1, IGHG1, JCHAIN; inside tumour bed
P4|8|Vessel_smooth_muscle|Vascular|MYH11, RERGL, ACTA2; VSMC
P4|9|Immune_infiltrated_stroma|Immune|CCL19, CCL17, CCL22, CCR7, LYZ, S100A8/9 (DC/T-cell chemoattractants); RCTD mostly Fibroblast; adipose border
P4|10|Tumor_edge_adipose_front|Tumor_interface|12% CNV 8q+ tiles; collagen + MUCL1; tumour front facing adipose
P3|1|Adipose|Adipose|FABP4, PLIN1/4, ADIPOQ, CIDEC
P3|2|Stroma_perivascular|Stroma|C3, DCN, APOD, C7, AQP1; iCAF + vessels
P3|3|Tumor_nest_9q-|Tumor|100% CNV 9q- tiles; MUC6, PIP, AZGP1, FASN (apocrine-like)
P3|4|Peritumoral_macrophage_plasma|Immune|IGKC, IGHG1, APOE, LYZ, CD74; Macrophage + Plasma; rim around D5
P3|5|Tumor_nest_6p-6q+1q+|Tumor|86% CNV 6p-6q+1q+ tiles; KRT7/8, CLDN4, MUC1, S100A8/9
P3|6|Adipose_immune_rim|Immune|CD74, CCL19, APOE, ISG15 in adipose; outer rim of D4
P3|7|Nerve|Nerve|MBP, MPZ, S100B, PLP1
P3|8|Desmoplastic_stroma|Stroma|COL1A1, SFRP2, CTHRC1, CTSK; myCAF
P3|9|Tumor_edge_9q-|Tumor_interface|85% CNV 9q- tiles; same programme as D3 with more stroma
P1|1|Vessel_perivascular|Vascular|MYH11, RERGL, ACTA2, HBB, CCL21
P1|2|Foamy_macrophage_tumor_bed|Treatment_response|CHIT1, GPNMB, APOE, CD68, CTSB/D; Macrophage 0.70
P1|3|Plasma_cell_rich_stroma|Immune|IGKC, IGHG1, IGHA1; around D7
P1|4|Adipose|Adipose|FABP4, PLIN1/4, ADIPOQ
P1|5|Normal_lobule|Epithelium_normal|AZGP1, XBP1, SCUBE2, ESR1; luminal + myoepithelial weight
P1|6|Nerve|Nerve|MPZ, MBP, S100B
P1|7|Residual_epithelium_tumor_bed|Treatment_response|MUCL1, PIP, AZGP1, TNC, WIF1; Malignant weight 0.16 but no CNV clone; centre of D2
P1|8|Stroma|Stroma|COL1A1/2, CCDC80, DCN, C3, CILP
P1|9|Mast_cell_rich_stroma|Immune|CPA3, CMA1, MS4A2, HDC
P1|10|Fibrotic_stroma|Stroma|COL1A1, CTHRC1, POSTN, GREM1; myCAF
P2|1|Stroma|Stroma|COL1A1/3A1, DCN, ELN, MGP, SFRP2/4, OGN; Fibroblast 0.70; no CNV; tissue periphery
P2|2|Fibrotic_stroma_tumor_bed|Treatment_response|CTHRC1, THBS2, LRRC15, SERPINE1, FN1, TNC, CTSK; myCAF; surrounds D4
P2|3|Vessel_inflamed_venule|Vascular|VWF, SELE, MMRN1, AQP1, EMCN, CLDN5, CCL14 + S100A8/9/12 (neutrophil); Endothelial 0.17
P2|4|Foamy_macrophage_tumor_bed|Treatment_response|APOE, GPNMB, LIPA, APOC1, CD68, CTSB/D/Z, C1QA/C; Macrophage 0.63
P2|5|Adipose_perivascular|Adipose|FABP4, PLIN1/4, ADIPOQ, CD36 + MYH11, MCAM, RERGL; low UMI (40)
P2|6|SPP1_MMP9_giant_cell_macrophage|Treatment_response|SPP1, MMP9, CTSK, ACP5, CHI3L1, CD9; osteoclast-like; small foci inside D4/D2
P2|7|Normal_duct|Epithelium_normal|KRT5/15/7, SCGB2A2, LTF, PIGR, SLPI; Malignant weight 0.28 but no CNV clone; 121 bins at top edge
P2|8|Plasma_cell_rich_stroma|Immune|IGKC, IGHG1, IGHA1, JCHAIN, MZB1, PRDM1; Plasma 0.10
")
CAT_ORDER <- c("Tumor", "Tumor_interface", "Treatment_response", "Epithelium_normal", "Immune", "Stroma", "Vascular", "Adipose", "Nerve")
summ <- list()
for (s in unique(NM$sample)) {
  f <- file.path(RES, paste0(s, "_banksy_bins16.csv.gz")); if (!file.exists(f)) next
  d <- fread(f)
  nm <- NM[sample == s][order(factor(category, CAT_ORDER), domain)]
  # composition per domain: bins, UMI, fraction of CNV tumour tiles, CNV-adjusted L1 (Low_UMI / Unassigned excluded)
  sm <- d[, .(n_bins = .N, median_UMI = as.numeric(median(nUMI)), CNV_tumor_frac = round(mean(grepl("^Tumor", CNV_clone)), 2),
              CNV_clone_top = names(sort(-table(CNV_clone)))[1]), by = domain]
  l1 <- d[!is.na(L1_CNVadj) & !L1_CNVadj %in% c("Low_UMI", "Unassigned"), .N, by = .(domain, L1_CNVadj)][, f := N / sum(N), by = domain]
  sm <- merge(sm, l1[order(-f)][, .(L1_top3 = paste(sprintf("%s %.0f%%", head(L1_CNVadj, 3), 100 * head(f, 3)), collapse = ", ")), by = domain], by = "domain", all.x = TRUE)
  summ[[s]] <- merge(nm[, .(sample, domain, region, category, basis)], sm, by = "domain")[order(domain)]
}
fwrite(rbindlist(summ), file.path(RES, "03_domain_names.csv")); print(rbindlist(summ)[, .(sample, domain, region, n_bins, L1_top3)])
