#!/usr/bin/env Rscript
# GSE173839 (I-SPY2 durvalumab/olaparib + paclitaxel vs FFPE paclitaxel control): in-arm associations, cross-arm
# interactions and incremental fit over IFNG_6gene, in TNBC (21 vs 17), HR+/HER2- and all HER2-negative patients.
#   Signatures: mean gene z-score within each analysis set (gene-median imputation); Firth logistic models (logistf),
#   predictors standardised (OR per SD); incremental fit by penalised likelihood-ratio test with Harrell bootstrap
#   optimism-corrected AUC (1,000 resamples).
#   Output: GSE173839_arm_and_interaction.csv, GSE173839_incremental_over_IFNG.csv
suppressPackageStartupMessages({
  library(data.table)
  library(logistf)
  library(pROC)
  library(ggplot2)
})

set.seed(20261215)
source("R/config.R"); source("R/bagaev_sets.R")
DATA <- file.path(PUBLIC_DIR, "GEO")
RES  <- res_dir("external")

# 1. Parse GSE173839 series matrix metadata
lines <- readLines(gzfile(file.path(DATA, "GSE173839_series_matrix.txt.gz")))
get_field <- function(prefix) {
  hit <- grep(paste0("^", prefix, "\t"), lines, value = TRUE)
  lapply(hit, function(x) gsub('^"|"$', '', strsplit(x, "\t")[[1]][-1]))
}
titles <- get_field("!Sample_title")[[1]]
gsms   <- get_field("!Sample_geo_accession")[[1]]
chars  <- get_field("!Sample_characteristics_ch1")

meta <- data.table(gsm = gsms, pid = titles)
for (ch in chars) {
  kv <- strsplit(ch, ": ", fixed = TRUE)
  key <- tolower(kv[[1]][1])
  vals <- sapply(kv, function(z) if (length(z) >= 2) z[2] else NA_character_)
  meta[[key]] <- vals
}
meta[, hr   := as.integer(hr)]
meta[, her2 := as.integer(her2)]
meta[, pcr  := ifelse(as.integer(pcr) %in% c(0L, 1L), as.integer(pcr), NA_integer_)]
meta[, trt  := ifelse(grepl("durvalumab", arm, ignore.case = TRUE), 1L, 0L)]
meta[, subtype := ifelse(hr == 0 & her2 == 0, "TNBC", ifelse(hr == 1 & her2 == 0, "HR+HER2-", "Other"))]
meta <- meta[!is.na(pcr)]

cat("=== GSE173839 Sample Breakdown (valid pCR 0/1) ===\n")
print(meta[, .(n = .N, pcr_n = sum(pcr), nonpcr_n = sum(pcr == 0), pcr_rate = round(mean(pcr), 3)), by = .(subtype, arm)])

# 2. Load expression matrix
expr_dt <- fread(file.path(DATA, "GSE173839_expr.txt.gz"), header = TRUE)
genes <- expr_dt[[1]]
expr_mat <- as.matrix(expr_dt[, -1, with = FALSE])
rownames(expr_mat) <- genes
colnames(expr_mat) <- as.character(colnames(expr_mat))

common_ids <- intersect(meta$pid, colnames(expr_mat))
cat("Matched samples:", length(common_ids), "of", nrow(meta), "\n")
meta <- meta[match(common_ids, pid)]
expr_mat <- expr_mat[, common_ids, drop = FALSE]

# 3. Define signatures
SIGS <- list(
  IFNG_6gene   = c("IDO1", "CXCL10", "CXCL9", "HLA-DRA", "STAT1", "IFNG"),
  COL_2gene    = c("COL1A1", "COL3A1"),
  CD74_FTL     = c("CD74", "FTL"),
  Elyada_myCAF = c("TAGLN", "ACTA2", "MMP11", "PDGFRB", "HOPX", "POSTN"),
  Elyada_iCAF  = c("IL6", "PDGFRA", "CFD", "PLA2G2A", "HAS1", "CXCL2", "CCL2", "CLU", "EMP1", "LMNA"),
  Bagaev_CAF   = read_bagaev()$Bagaev_CAF,
  FBLN1        = c("FBLN1"),
  CXCL12       = c("CXCL12")
)

cat("\n=== Signature Gene Coverage in GSE173839 ===\n")
for (nm in names(SIGS)) {
  found <- intersect(SIGS[[nm]], rownames(expr_mat))
  miss  <- setdiff(SIGS[[nm]], rownames(expr_mat))
  cat(sprintf("  %-15s: %d/%d%s\n", nm, length(found), length(SIGS[[nm]]),
              if (length(miss) > 0) paste0(" (missing: ", paste(miss, collapse=","), ")") else ""))
}

# Helper: compute mean z-score within a subset
compute_scores <- function(mat_sub) {
  # Impute NAs with gene median if any
  for (i in seq_len(nrow(mat_sub))) {
    na_idx <- is.na(mat_sub[i, ])
    if (any(na_idx)) mat_sub[i, na_idx] <- median(mat_sub[i, ], na.rm = TRUE)
  }
  zmat <- t(scale(t(mat_sub)))
  sc <- data.table(pid = colnames(mat_sub))
  for (nm in names(SIGS)) {
    g <- intersect(SIGS[[nm]], rownames(zmat))
    sc[[nm]] <- if (length(g) == 1) as.numeric(zmat[g, ]) else colMeans(zmat[g, , drop = FALSE], na.rm = TRUE)
  }
  sc[, Ratio_4gene          := COL_2gene - CD74_FTL]
  sc[, IFNG_minus_myCAF     := as.numeric(scale(IFNG_6gene)) - as.numeric(scale(Elyada_myCAF))]
  sc[, IFNG_minus_BagaevCAF := as.numeric(scale(IFNG_6gene)) - as.numeric(scale(Bagaev_CAF))]
  sc
}

# Helper: Harrell optimism-corrected AUC for Firth logistic
firth_optimism_auc <- function(df, form, B = 1000) {
  fit0 <- logistf(form, data = df, pl = FALSE)
  lp0  <- as.numeric(model.matrix(form, data = df) %*% coef(fit0))
  auc0 <- as.numeric(pROC::auc(pROC::roc(df$pcr, lp0, direction = "<", quiet = TRUE)))
  idx1 <- which(df$pcr == 1); idx0 <- which(df$pcr == 0)
  opts <- numeric(B)
  for (b in seq_len(B)) {
    ii <- c(sample(idx1, length(idx1), replace = TRUE), sample(idx0, length(idx0), replace = TRUE))
    db <- df[ii, ]
    fb <- tryCatch(logistf(form, data = db, pl = FALSE), error = function(e) NULL)
    if (is.null(fb)) { opts[b] <- NA; next }
    lpb  <- as.numeric(model.matrix(form, data = db) %*% coef(fb))
    lpo  <- as.numeric(model.matrix(form, data = df) %*% coef(fb))
    aucb <- as.numeric(pROC::auc(pROC::roc(db$pcr, lpb, direction = "<", quiet = TRUE)))
    auco <- as.numeric(pROC::auc(pROC::roc(df$pcr, lpo, direction = "<", quiet = TRUE)))
    opts[b] <- aucb - auco
  }
  c(auc_raw = auc0, auc_corr = auc0 - mean(opts, na.rm = TRUE))
}

run_cohort_eval <- function(sub_label, idx) {
  m_sub <- copy(meta[idx])
  sc    <- compute_scores(expr_mat[, m_sub$pid, drop = FALSE])
  df    <- merge(m_sub, sc, by = "pid", sort = FALSE)
  
  feats <- c("IFNG_6gene", "COL_2gene", "CD74_FTL", "Ratio_4gene",
             "Elyada_myCAF", "Elyada_iCAF", "Bagaev_CAF",
             "IFNG_minus_myCAF", "IFNG_minus_BagaevCAF", "FBLN1", "CXCL12")
  
  # 1) Arm-specific & Spearman vs IFNG
  arm_res <- list()
  for (ft in feats) {
    d_ici <- copy(df[trt == 1]); d_ici[, x := as.numeric(scale(get(ft)))]
    d_ctr <- copy(df[trt == 0]); d_ctr[, x := as.numeric(scale(get(ft)))]
    
    f_ici <- logistf(pcr ~ x, data = d_ici)
    f_ctr <- logistf(pcr ~ x, data = d_ctr)
    
    auc_ici <- as.numeric(pROC::auc(pROC::roc(d_ici$pcr, d_ici[[ft]], direction = "<", quiet = TRUE)))
    auc_ctr <- as.numeric(pROC::auc(pROC::roc(d_ctr$pcr, d_ctr[[ft]], direction = "<", quiet = TRUE)))
    
    # Interaction unadjusted
    d_all <- copy(df); d_all[, x := as.numeric(scale(get(ft)))]; d_all[, ifng := as.numeric(scale(IFNG_6gene))]
    f_int0 <- logistf(pcr ~ trt + x + x:trt, data = d_all)
    f_int0_null <- logistf(pcr ~ trt + x, data = d_all)
    p_int0 <- anova(f_int0_null, f_int0, method = "PLR")$pval
    
    # Interaction adjusted for IFNG + IFNG:trt
    if (ft != "IFNG_6gene") {
      f_int1 <- logistf(pcr ~ trt + ifng + x + ifng:trt + x:trt, data = d_all)
      f_int1_null <- logistf(pcr ~ trt + ifng + x + ifng:trt, data = d_all)
      p_int1 <- anova(f_int1_null, f_int1, method = "PLR")$pval
      or_int1 <- exp(coef(f_int1)["trt:x"])
      ci_int1 <- exp(confint(f_int1)["trt:x", ])
    } else {
      p_int1 <- NA; or_int1 <- NA; ci_int1 <- c(NA, NA)
    }
    
    rho_all <- cor(df[[ft]], df$IFNG_6gene, method = "spearman")
    rho_ici <- cor(d_ici[[ft]], d_ici$IFNG_6gene, method = "spearman")
    
    arm_res[[ft]] <- data.table(
      cohort = sub_label, feature = ft,
      n_ici = nrow(d_ici), pcr_ici = sum(d_ici$pcr),
      n_ctr = nrow(d_ctr), pcr_ctr = sum(d_ctr$pcr),
      rho_IFNG_all = round(rho_all, 3), rho_IFNG_ici = round(rho_ici, 3),
      AUC_pCR_ICI = round(auc_ici, 3), OR_ICI = round(exp(coef(f_ici)["x"]), 3), p_ICI = signif(f_ici$prob["x"], 3),
      AUC_pCR_Ctr = round(auc_ctr, 3), OR_Ctr = round(exp(coef(f_ctr)["x"]), 3), p_Ctr = signif(f_ctr$prob["x"], 3),
      OR_int = round(exp(coef(f_int0)["trt:x"]), 3), p_int = signif(p_int0, 3),
      OR_int_adjIFNG = round(or_int1, 3), CI_lo = round(ci_int1[1], 3), CI_hi = round(ci_int1[2], 3), p_int_adjIFNG = signif(p_int1, 3)
    )
  }
  arm_dt <- rbindlist(arm_res)
  
  # 2) Incremental over IFNG within ICI arm
  d_ici <- copy(df[trt == 1])
  d_ici[, ifng := as.numeric(scale(IFNG_6gene))]
  m0_auc <- firth_optimism_auc(d_ici, pcr ~ ifng, B = 1000)
  f0 <- logistf(pcr ~ ifng, data = d_ici)
  inc_res <- list(data.table(
    cohort = sub_label, added = "Baseline (IFNG_6gene)",
    OR_adj = round(exp(coef(f0)["ifng"]), 3), CI_lo = round(exp(confint(f0)["ifng", 1]), 3), CI_hi = round(exp(confint(f0)["ifng", 2]), 3),
    LRT_p = signif(f0$prob["ifng"], 3), AUC_raw = round(m0_auc["auc_raw"], 3), AUC_corr = round(m0_auc["auc_corr"], 3)
  ))
  for (ft in c("COL_2gene", "CD74_FTL", "Ratio_4gene", "Elyada_myCAF", "Bagaev_CAF")) {
    d_ici[, x := as.numeric(scale(get(ft)))]
    f1 <- logistf(pcr ~ ifng + x, data = d_ici)
    plrt <- anova(f0, f1, method = "PLR")$pval
    m1_auc <- firth_optimism_auc(d_ici, pcr ~ ifng + x, B = 1000)
    inc_res[[ft]] <- data.table(
      cohort = sub_label, added = ft,
      OR_adj = round(exp(coef(f1)["x"]), 3), CI_lo = round(exp(confint(f1)["x", 1]), 3), CI_hi = round(exp(confint(f1)["x", 2]), 3),
      LRT_p = signif(plrt, 3), AUC_raw = round(m1_auc["auc_raw"], 3), AUC_corr = round(m1_auc["auc_corr"], 3)
    )
  }
  inc_dt <- rbindlist(inc_res)
  list(arm = arm_dt, inc = inc_dt, df = df)
}

res_tn   <- run_cohort_eval("GSE173839_TNBC", which(meta$subtype == "TNBC"))
res_hr   <- run_cohort_eval("GSE173839_HRposHER2neg", which(meta$subtype == "HR+HER2-"))
res_all  <- run_cohort_eval("GSE173839_All_HER2neg", seq_len(nrow(meta)))

all_arm <- rbindlist(list(res_tn$arm, res_hr$arm, res_all$arm))
all_inc <- rbindlist(list(res_tn$inc, res_hr$inc, res_all$inc))

fwrite(all_arm, file.path(RES, "GSE173839_arm_and_interaction.csv"))
fwrite(all_inc, file.path(RES, "GSE173839_incremental_over_IFNG.csv"))

cat("\n=== GSE173839 TNBC: Arm AUC & Cross-Arm Interaction ===\n")
print(res_tn$arm[, .(feature, rho_IFNG_ici, AUC_pCR_ICI, p_ICI, AUC_pCR_Ctr, p_Ctr, OR_int, p_int, OR_int_adjIFNG, p_int_adjIFNG)])

cat("\n=== GSE173839 TNBC: Incremental Value Beyond IFNG_6gene (Durva/Olaparib Arm) ===\n")
print(res_tn$inc)

cat("\n=== GSE173839 All HER2-neg (TNBC + HR+): Arm AUC & Cross-Arm Interaction ===\n")
print(res_all$arm[, .(feature, AUC_pCR_ICI, p_ICI, AUC_pCR_Ctr, p_Ctr, OR_int, p_int, OR_int_adjIFNG, p_int_adjIFNG)])

cat("\n=== GSE173839 All HER2-neg: Incremental Value Beyond IFNG_6gene ===\n")
print(res_all$inc)
