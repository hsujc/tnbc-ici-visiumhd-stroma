#!/usr/bin/env Rscript
# BrighTNess (GSE164458; paclitaxel +/- carboplatin +/- veliparib, no immunotherapy; n = 482): arm-adjusted Firth
# models and AUC for the nine features, BH over features.
#   Output: BrighTNess_GSE164458_zscore.csv
suppressPackageStartupMessages({
  library(data.table)
  library(logistf)
  library(pROC)
})

source("R/config.R"); source("R/bagaev_sets.R")
DATA <- file.path(PUBLIC_DIR, "GEO")
RES  <- res_dir("external")

# 1. Parse GSE164458 series matrix metadata
lines <- readLines(gzfile(file.path(DATA, "GSE164458_series_matrix.txt.gz")))
get_f <- function(p) lapply(grep(paste0("^", p, "\t"), lines, value = TRUE), function(x) gsub('^"|"$', '', strsplit(x, "\t")[[1]][-1]))
titles <- get_f("!Sample_title")[[1]]
meta <- data.table(id = sub("_RNAseq$", "", titles))
for (ch in get_f("!Sample_characteristics_ch1")) {
  kv <- strsplit(ch, ": ", fixed = TRUE)
  k <- tolower(kv[[1]][1])
  meta[[k]] <- sapply(kv, function(z) if (length(z) >= 2) z[2] else NA_character_)
}
meta[, pcr := ifelse(pathologic_complete_response == "pCR", 1L, ifelse(pathologic_complete_response == "RD", 0L, NA_integer_))]
meta <- meta[!is.na(pcr)]
cat("BrighTNess valid pCR samples:", nrow(meta), "pCR:", sum(meta$pcr), "RD:", sum(meta$pcr == 0), "\n")
print(meta[, .(n = .N, pcr = sum(pcr)), by = planned_arm_code])

# 2. Load expression matrix
dt <- fread(file.path(DATA, "GSE164458_expr.txt.gz"), header = TRUE)
gnames <- dt[[1]]
mat <- as.matrix(dt[, -1, with = FALSE]); rownames(mat) <- gnames
common <- intersect(meta$id, colnames(mat))
cat("Matched samples:", length(common), "\n")
meta <- meta[match(common, id)]
mat  <- mat[, common, drop = FALSE]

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

zmat <- t(scale(t(mat)))
sc <- data.table(id = colnames(zmat))
for (nm in names(SIGS)) {
  g <- intersect(SIGS[[nm]], rownames(zmat))
  sc[[nm]] <- if (length(g) == 1) as.numeric(zmat[g, ]) else colMeans(zmat[g, , drop = FALSE], na.rm = TRUE)
}
sc[, Ratio_4gene      := COL_2gene - CD74_FTL]
sc[, IFNG_minus_myCAF := as.numeric(scale(IFNG_6gene)) - as.numeric(scale(Elyada_myCAF))]

df <- merge(meta[, .(id, arm = factor(planned_arm_code), pcr)], sc, by = "id", sort = FALSE)
FEATS <- c("IFNG_6gene", "COL_2gene", "Elyada_myCAF", "Elyada_iCAF", "Bagaev_CAF",
           "IFNG_minus_myCAF", "Ratio_4gene", "FBLN1", "CXCL12")

rows <- list()
for (ft in FEATS) {
  d <- copy(df); d[, x := as.numeric(scale(get(ft)))]
  auc_pcr <- as.numeric(pROC::auc(pROC::roc(d$pcr, d$x, direction = "<", quiet = TRUE)))
  fit <- logistf(pcr ~ arm + x, data = d)
  ci  <- exp(confint(fit)["x", ])
  rows[[ft]] <- data.table(
    cohort = "BrighTNess_TNBC", feature = ft,
    n = nrow(d), pcr_n = sum(d$pcr),
    AUC_pCR = round(auc_pcr, 3), AUC_nonpCR = round(1 - auc_pcr, 3),
    OR_arm_adj = round(exp(coef(fit)["x"]), 3),
    CI_lo = round(ci[1], 3), CI_hi = round(ci[2], 3),
    p_val = signif(fit$prob["x"], 3)
  )
}
res_b <- rbindlist(rows)
res_b[, fdr := signif(p.adjust(p_val, "BH"), 3)]
fwrite(res_b, file.path(RES, "BrighTNess_GSE164458_zscore.csv"))
print(res_b)
