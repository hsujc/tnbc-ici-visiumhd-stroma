#!/usr/bin/env Rscript
# CNV-adjusted labels of 16 um bins: RCTD L2 (-> L1) + epithelial weight + 48 um inferCNV tumour tiles.
#   A 48 um tile is 3 x 3 bins of 16 um (same grid as 6 x 6 bins of 8 um): tile = (row %/% 3, col %/% 3).
#   Breast_L1_CNVadj rule as in 03_tumor_regions.R.
#   Output: loupe/<specimen>_bin16um_BreastRef_v1.2_RCTD_loupe.csv, bins16um_composition.csv (Table 2)
suppressPackageStartupMessages(library(data.table))
source("R/spatial_common.R"); source("R/rctd_reference.R")
RES <- ANN_DIR
SAMPLES <- samples_from_args(); EPI_BIN_THR <- 0.3
comp <- list()
for (s in SAMPLES) {
  f <- file.path(RES, sprintf("%s_bins16um_rctd_L2.csv", s)); if (!file.exists(f)) { cat("missing", f, "\n"); next }
  b <- fread(f); l2 <- lab_of(b)
  l1 <- ref_l1_from_l2(l2, REF_DIR); l1[l2 %in% c("Low_UMI", "Unassigned")] <- l2[l2 %in% c("Low_UMI", "Unassigned")]
  w <- as.matrix(readRDS(file.path(RES, sprintf("%s_bins16um_rctd_L2.rds", s)))$weights); w <- w / rowSums(w)
  epiw <- rowSums(w[, intersect(EPI, colnames(w)), drop = FALSE])[b$Barcode]; malw <- w[, "Malignant"][b$Barcode]
  rc <- do.call(rbind, strsplit(sub("-1$", "", sub("s_016um_", "", b$Barcode)), "_")); r <- as.integer(rc[, 1]); cc <- as.integer(rc[, 2])
  td <- fread(file.path(RES, paste0(s, "_tumor_tiles48.csv"))); i <- match(sprintf("t%03d_%03d", r %/% 3, cc %/% 3), td$tile)
  tum <- !is.na(i) & td$tumor[i]
  adj <- l1; adj[tum & !is.na(epiw) & epiw >= EPI_BIN_THR] <- "Malignant"; adj[!tum & l1 == "Malignant"] <- "Epithelial_uncertain"
  lo <- data.table(Barcode = b$Barcode, Breast_L1_CNVadj = adj, Breast_L1 = l1, Breast_L2 = l2, Breast_RCTD_class = b$spot_class,
                   Breast_epi_weight = round(epiw, 3), Breast_malignant_weight = round(malw, 3),
                   CNV_tumor = ifelse(is.na(i), "Not_tested", ifelse(td$tumor[i], "Tumor", "Background")), CNV_clone = ifelse(is.na(i), "Not_tested", td$clone[i]),
                   CNV_region = ifelse(is.na(i), "Not_tested", td$region[i]),
                   UMI_bin = as.character(cut(b$nUMI, c(-Inf, 49, 99, 199, Inf), labels = c("<50", "50-99", "100-199", ">=200"))))
  fwrite(lo, file.path(LOUPE_DIR, sprintf("%s_bin16um_BreastRef_v1.2_RCTD_loupe.csv", s)), na = "")
  for (lv in c("Breast_L1_CNVadj", "Breast_L1", "Breast_L2"))
    comp[[length(comp) + 1]] <- lo[, .N, by = .(label = get(lv))][, `:=`(sample = s, level = lv, pct_all = round(100 * N / sum(N), 2),
      pct_assigned = ifelse(label %in% c("Low_UMI", "Unassigned"), NA, round(100 * N / sum(N[!label %in% c("Low_UMI", "Unassigned")]), 2)))]
  cat(s, "\n"); print(table(lo$Breast_L1_CNVadj))
}
C <- rbindlist(comp); setcolorder(C, c("sample", "level", "label", "N", "pct_all", "pct_assigned")); setorder(C, sample, level, -N)
f_comp <- file.path(RES, "bins16um_composition.csv")
if (file.exists(f_comp)) C <- rbind(fread(f_comp)[!sample %in% SAMPLES], C)[order(sample, level, -N)]   # keep other specimens' rows
fwrite(C, f_comp)
