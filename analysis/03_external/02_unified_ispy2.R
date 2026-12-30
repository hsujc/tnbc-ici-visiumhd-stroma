#!/usr/bin/env Rscript
# Unified pre-treatment modelling in both I-SPY2 cohorts (Table 3, Figure 4, Table S6).
#   GSE194040 TNBC pembrolizumab vs paclitaxel (29 vs 85; z within these 114), GSE173839 TNBC (21 vs 17) and all
#   HER2-negative; nine features (IFNG_6gene, COL_2gene, Elyada_myCAF, Elyada_iCAF, Bagaev_CAF, IFNG - myCAF,
#   Ratio_4gene, FBLN1, CXCL12). Per cohort: in-arm Firth models and AUC, incremental fit over IFNG_6gene with
#   optimism-corrected AUC, cross-arm interaction (adjusted for platform; and for IFNG_6gene x arm), BH over features.
#   Pooled sensitivity analysis (50 vs 102; study x platform strata), study x treatment x feature test and
#   inverse-variance I2 / Cochran's Q from the two cohort estimates.
#   Output: Unified_ISPY2_Cohorts_zscore.csv, Unified_Pooled_Sensitivity_Heterogeneity.csv
suppressPackageStartupMessages({
  library(data.table)
  library(logistf)
  library(pROC)
})

set.seed(20261215)
source("R/config.R"); source("R/bagaev_sets.R")
DATA <- file.path(PUBLIC_DIR, "GEO")
RES  <- res_dir("external")

# Identical signature definitions across all cohorts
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

# Unified mean z-score computation strictly within the exact analysis set
calc_z <- function(mat_sub) {
  m <- mat_sub
  for (i in seq_len(nrow(m))) {
    na_idx <- is.na(m[i, ])
    if (any(na_idx)) m[i, na_idx] <- median(m[i, ], na.rm = TRUE)
  }
  zmat <- t(scale(t(m)))
  sc <- data.table(id = colnames(m))
  for (nm in names(SIGS)) {
    g <- intersect(SIGS[[nm]], rownames(zmat))
    sc[[nm]] <- if (length(g) == 1) as.numeric(zmat[g, ]) else colMeans(zmat[g, , drop = FALSE], na.rm = TRUE)
  }
  sc[, Ratio_4gene      := COL_2gene - CD74_FTL]
  sc[, IFNG_minus_myCAF := as.numeric(scale(IFNG_6gene)) - as.numeric(scale(Elyada_myCAF))]
  sc
}

# Harrell bootstrap optimism-corrected AUC
firth_opt_auc <- function(df, form, B = 1000) {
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
    lpb <- as.numeric(model.matrix(form, data = db) %*% coef(fb))
    lpo <- as.numeric(model.matrix(form, data = df) %*% coef(fb))
    opts[b] <- as.numeric(pROC::auc(pROC::roc(db$pcr, lpb, direction = "<", quiet = TRUE))) -
               as.numeric(pROC::auc(pROC::roc(df$pcr, lpo, direction = "<", quiet = TRUE)))
  }
  c(auc_raw = auc0, auc_corr = auc0 - mean(opts, na.rm = TRUE))
}

# --- 1. Load GSE194040 TNBC (Pembro 29 + Control 85 = 114) ---
annot1 <- fread(file.path(PUBLIC_DIR, "GEO", "GSE194040_samples_annot.csv"))
expr1_file <- file.path(PUBLIC_DIR, "GEO", "GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz")
m1 <- as.matrix(read.delim(gzfile(expr1_file), check.names = FALSE, row.names = 1))
colnames(m1) <- gsub("^X", "", colnames(m1))

tn1 <- annot1[hr == 0 & her2 == 0 & arm %in% c("Paclitaxel + Pembrolizumab", "Paclitaxel")]
tn1 <- tn1[as.character(pid) %in% colnames(m1)]
sc1 <- calc_z(m1[, as.character(tn1$pid), drop = FALSE])
df1 <- merge(data.table(id = as.character(tn1$pid), study = "GSE194040_Pembro",
                        trt = as.integer(tn1$arm == "Paclitaxel + Pembrolizumab"),
                        pcr = as.integer(tn1$pcr), plat = as.character(tn1$gpl)),
             sc1, by = "id", sort = FALSE)

# --- 2. Load GSE173839 (TNBC n=38; All HER2- n=100) ---
lines2 <- readLines(gzfile(file.path(DATA, "GSE173839_series_matrix.txt.gz")))
get_f <- function(p) lapply(grep(paste0("^", p, "\t"), lines2, value = TRUE), function(x) gsub('^"|"$', '', strsplit(x, "\t")[[1]][-1]))
meta2 <- data.table(id = get_f("!Sample_title")[[1]])
for (ch in get_f("!Sample_characteristics_ch1")) {
  kv <- strsplit(ch, ": ", fixed = TRUE)
  meta2[[tolower(kv[[1]][1])]] <- sapply(kv, function(z) if (length(z) >= 2) z[2] else NA_character_)
}
meta2[, hr := as.integer(hr)]; meta2[, her2 := as.integer(her2)]
meta2[, pcr := ifelse(as.integer(pcr) %in% c(0L, 1L), as.integer(pcr), NA_integer_)]
meta2[, trt := as.integer(grepl("durvalumab", arm, ignore.case = TRUE))]
meta2 <- meta2[!is.na(pcr)]

dt2 <- fread(file.path(DATA, "GSE173839_expr.txt.gz"), header = TRUE)
m2 <- as.matrix(dt2[, -1, with = FALSE]); rownames(m2) <- dt2[[1]]

tn2_meta <- meta2[hr == 0 & her2 == 0]
sc2_tn   <- calc_z(m2[, tn2_meta$id, drop = FALSE])
df2_tn   <- merge(data.table(id = tn2_meta$id, study = "GSE173839_DurvaOlap",
                             trt = tn2_meta$trt, pcr = tn2_meta$pcr, plat = "GPL20078_FFPE"),
                  sc2_tn, by = "id", sort = FALSE)

sc2_all  <- calc_z(m2[, meta2$id, drop = FALSE])
df2_all  <- merge(data.table(id = meta2$id, study = "GSE173839_AllHER2neg",
                             trt = meta2$trt, pcr = meta2$pcr, plat = "GPL20078_FFPE"),
                  sc2_all, by = "id", sort = FALSE)

# Evaluate single cohort function (unified z-score)
FEATS <- c("IFNG_6gene", "COL_2gene", "Elyada_myCAF", "Elyada_iCAF", "Bagaev_CAF",
           "IFNG_minus_myCAF", "Ratio_4gene", "FBLN1", "CXCL12")

eval_single <- function(df_in, label, has_plat = FALSE) {
  d <- copy(df_in)
  d[, ifng := as.numeric(scale(IFNG_6gene))]
  d_ici <- copy(d[trt == 1]); d_ici[, ifng := as.numeric(scale(IFNG_6gene))]
  d_ctr <- copy(d[trt == 0])
  
  # Baseline IFNG model in ICI arm
  f0_ici <- logistf(pcr ~ ifng, data = d_ici)
  auc0   <- firth_opt_auc(d_ici, pcr ~ ifng, B = 1000)
  
  rows <- list()
  for (ft in FEATS) {
    d[, x := as.numeric(scale(get(ft)))]
    d_ici[, x := as.numeric(scale(get(ft)))]
    d_ctr[, x := as.numeric(scale(get(ft)))]
    
    f_ici <- logistf(pcr ~ x, data = d_ici)
    f_ctr <- logistf(pcr ~ x, data = d_ctr)
    auc_ici <- as.numeric(pROC::auc(pROC::roc(d_ici$pcr, d_ici$x, direction = "<", quiet = TRUE)))
    auc_ctr <- as.numeric(pROC::auc(pROC::roc(d_ctr$pcr, d_ctr$x, direction = "<", quiet = TRUE)))
    
    # Incremental over IFNG within ICI arm
    if (ft != "IFNG_6gene") {
      f1_ici <- logistf(pcr ~ ifng + x, data = d_ici)
      p_inc  <- anova(f0_ici, f1_ici, method = "PLR")$pval
      or_inc <- exp(coef(f1_ici)["x"]); ci_inc <- exp(confint(f1_ici)["x", ])
      auc1   <- firth_opt_auc(d_ici, pcr ~ ifng + x, B = 1000)
    } else {
      p_inc <- NA; or_inc <- NA; ci_inc <- c(NA, NA); auc1 <- auc0
    }
    
    # Cross-arm interaction
    if (has_plat) {
      f_int0      <- logistf(pcr ~ plat + trt + x + trt:x, data = d)
      f_int0_null <- logistf(pcr ~ plat + trt + x, data = d)
    } else {
      f_int0      <- logistf(pcr ~ trt + x + trt:x, data = d)
      f_int0_null <- logistf(pcr ~ trt + x, data = d)
    }
    p_int0  <- anova(f_int0_null, f_int0, method = "PLR")$pval
    b_int0  <- coef(f_int0)["trt:x"]; se_int0 <- sqrt(diag(vcov(f_int0)))["trt:x"]
    ci_int0 <- exp(confint(f_int0)["trt:x", ])
    
    # IFN-g adjusted interaction
    if (ft != "IFNG_6gene") {
      if (has_plat) {
        f_int1      <- logistf(pcr ~ plat + trt + ifng + x + trt:ifng + trt:x, data = d)
        f_int1_null <- logistf(pcr ~ plat + trt + ifng + x + trt:ifng, data = d)
      } else {
        f_int1      <- logistf(pcr ~ trt + ifng + x + trt:ifng + trt:x, data = d)
        f_int1_null <- logistf(pcr ~ trt + ifng + x + trt:ifng, data = d)
      }
      p_int1  <- anova(f_int1_null, f_int1, method = "PLR")$pval
      b_int1  <- coef(f_int1)["trt:x"]; se_int1 <- sqrt(diag(vcov(f_int1)))["trt:x"]
      ci_int1 <- exp(confint(f_int1)["trt:x", ])
    } else {
      p_int1 <- NA; b_int1 <- NA; se_int1 <- NA; ci_int1 <- c(NA, NA)
    }
    
    rows[[ft]] <- data.table(
      cohort = label, feature = ft,
      n_ici = nrow(d_ici), pcr_ici = sum(d_ici$pcr),
      n_ctr = nrow(d_ctr), pcr_ctr = sum(d_ctr$pcr),
      AUC_pCR_ICI = round(auc_ici, 3), OR_ICI = round(exp(coef(f_ici)["x"]), 3), p_ICI = signif(f_ici$prob["x"], 3),
      AUC_pCR_Ctr = round(auc_ctr, 3), OR_Ctr = round(exp(coef(f_ctr)["x"]), 3), p_Ctr = signif(f_ctr$prob["x"], 3),
      OR_inc = round(or_inc, 3), CI_inc_lo = round(ci_inc[1], 3), CI_inc_hi = round(ci_inc[2], 3),
      p_inc = signif(p_inc, 3), AUC_inc_raw = round(auc1["auc_raw"], 3), AUC_inc_corr = round(auc1["auc_corr"], 3),
      beta_int = b_int0, se_int = se_int0,
      OR_int = round(exp(b_int0), 3), CI_int_lo = round(ci_int0[1], 3), CI_int_hi = round(ci_int0[2], 3), p_int = signif(p_int0, 3),
      beta_int_adj = b_int1, se_int_adj = se_int1,
      OR_int_adj = round(exp(b_int1), 3), CI_int_adj_lo = round(ci_int1[1], 3), CI_int_adj_hi = round(ci_int1[2], 3), p_int_adj = signif(p_int1, 3)
    )
  }
  out <- rbindlist(rows)
  # BH-FDR across all 9 tested features within cohort
  out[, fdr_ICI := signif(p.adjust(p_ICI, "BH"), 3)]
  out[, fdr_inc := signif(p.adjust(p_inc, "BH"), 3)]
  out[, fdr_int := signif(p.adjust(p_int, "BH"), 3)]
  out[, fdr_int_adj := signif(p.adjust(p_int_adj, "BH"), 3)]
  out
}

r1   <- eval_single(df1, "GSE194040_TNBC", has_plat = TRUE)
r2   <- eval_single(df2_tn, "GSE173839_TNBC", has_plat = FALSE)
r2a  <- eval_single(df2_all, "GSE173839_AllHER2neg", has_plat = FALSE)

# --- 3. Stratified Pooled Sensitivity Analysis + 3-way Heterogeneity + I^2 ---
for (ft in FEATS) {
  df1[[ft]]    <- as.numeric(scale(df1[[ft]]))
  df2_tn[[ft]] <- as.numeric(scale(df2_tn[[ft]]))
}
pooled <- rbindlist(list(df1, df2_tn))
pooled[, stratum := factor(paste(study, plat, sep = "_"))]
pooled[, study_f := factor(study)]

pool_rows <- list()
for (ft in FEATS) {
  d <- copy(pooled); d[, x := get(ft)]; d[, ifng := IFNG_6gene]
  d_ici <- d[trt == 1]
  f_ici <- logistf(pcr ~ study_f + x, data = d_ici)
  p_ici <- anova(logistf(pcr ~ study_f, data = d_ici), f_ici, method = "PLR")$pval
  
  if (ft != "IFNG_6gene") {
    f_inc <- logistf(pcr ~ study_f + ifng + x, data = d_ici)
    p_inc <- anova(logistf(pcr ~ study_f + ifng, data = d_ici), f_inc, method = "PLR")$pval
    or_inc <- exp(coef(f_inc)["x"]); ci_inc <- exp(confint(f_inc)["x", ])
  } else {
    p_inc <- NA; or_inc <- NA; ci_inc <- c(NA, NA)
  }
  
  # Main pooled interaction
  f_int0      <- logistf(pcr ~ stratum + trt + x + trt:x, data = d)
  f_int0_null <- logistf(pcr ~ stratum + trt + x, data = d)
  p_int0      <- anova(f_int0_null, f_int0, method = "PLR")$pval
  or_int0     <- exp(coef(f_int0)["trt:x"]); ci_int0 <- exp(confint(f_int0)["trt:x", ])
  
  # 3-way heterogeneity test: study_f:trt:x
  f_het_full <- logistf(pcr ~ stratum + trt + x + study_f:trt + study_f:x + trt:x + study_f:trt:x, data = d)
  f_het_null <- logistf(pcr ~ stratum + trt + x + study_f:trt + study_f:x + trt:x, data = d)
  p_het_3way <- anova(f_het_null, f_het_full, method = "PLR")$pval
  
  # Inverse-variance meta-analysis & I^2 from the two cohorts
  b1 <- r1[feature == ft, beta_int]; s1 <- r1[feature == ft, se_int]
  b2 <- r2[feature == ft, beta_int]; s2 <- r2[feature == ft, se_int]
  w1 <- 1 / s1^2; w2 <- 1 / s2^2
  b_fe <- (w1 * b1 + w2 * b2) / (w1 + w2)
  Q <- w1 * (b1 - b_fe)^2 + w2 * (b2 - b_fe)^2
  I2 <- max(0, (Q - 1) / Q) * 100
  p_Q <- pchisq(Q, df = 1, lower.tail = FALSE)
  
  # IFN-g adjusted interaction
  if (ft != "IFNG_6gene") {
    f_int1      <- logistf(pcr ~ stratum + trt + ifng + x + trt:ifng + trt:x, data = d)
    f_int1_null <- logistf(pcr ~ stratum + trt + ifng + x + trt:ifng, data = d)
    p_int1      <- anova(f_int1_null, f_int1, method = "PLR")$pval
    or_int1     <- exp(coef(f_int1)["trt:x"]); ci_int1 <- exp(confint(f_int1)["trt:x", ])
  } else {
    p_int1 <- NA; or_int1 <- NA; ci_int1 <- c(NA, NA)
  }
  
  pool_rows[[ft]] <- data.table(
    feature = ft,
    OR_ICI_n50 = round(exp(coef(f_ici)["x"]), 3), p_ICI_n50 = signif(p_ici, 3),
    OR_inc = round(or_inc, 3), CI_inc_lo = round(ci_inc[1], 3), CI_inc_hi = round(ci_inc[2], 3), p_inc = signif(p_inc, 3),
    OR_int = round(or_int0, 3), CI_int_lo = round(ci_int0[1], 3), CI_int_hi = round(ci_int0[2], 3), p_int = signif(p_int0, 3),
    OR_int_adj = round(or_int1, 3), CI_int_adj_lo = round(ci_int1[1], 3), CI_int_adj_hi = round(ci_int1[2], 3), p_int_adj = signif(p_int1, 3),
    p_het_3way = signif(p_het_3way, 3), I2_pct = round(I2, 1), p_Q = signif(p_Q, 3)
  )
}
r_pool <- rbindlist(pool_rows)
r_pool[, fdr_inc := signif(p.adjust(p_inc, "BH"), 3)]
r_pool[, fdr_int := signif(p.adjust(p_int, "BH"), 3)]
r_pool[, fdr_int_adj := signif(p.adjust(p_int_adj, "BH"), 3)]

single_all <- rbindlist(list(r1, r2, r2a))
fwrite(single_all, file.path(RES, "Unified_ISPY2_Cohorts_zscore.csv"))
fwrite(r_pool, file.path(RES, "Unified_Pooled_Sensitivity_Heterogeneity.csv"))

cat("\n=== 1. GSE194040 TNBC (Unified mean z-score, n=29 vs 85) ===\n")
print(r1[, .(feature, AUC_pCR_ICI, OR_ICI, p_ICI, AUC_pCR_Ctr, OR_Ctr, OR_inc, p_inc, AUC_inc_corr, OR_int, p_int, fdr_int, OR_int_adj, p_int_adj)])

cat("\n=== 2. GSE173839 TNBC (Unified mean z-score, n=21 vs 17) ===\n")
print(r2[, .(feature, AUC_pCR_ICI, OR_ICI, p_ICI, fdr_ICI, AUC_pCR_Ctr, OR_Ctr, OR_inc, p_inc, fdr_inc, AUC_inc_corr, OR_int, p_int, OR_int_adj, p_int_adj)])

cat("\n=== 3. Pooled Sensitivity Analysis (n=50 vs 102) + Heterogeneity ===\n")
print(r_pool[, .(feature, OR_inc, p_inc, fdr_inc, OR_int, p_int, fdr_int, OR_int_adj, p_int_adj, p_het_3way, I2_pct, p_Q)])
