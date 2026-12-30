#!/usr/bin/env Rscript
# Cross-arm treatment-interaction ORs with profile penalised-likelihood P values (logistf default, f$prob of trt:x)
# for GSE194040 TNBC, GSE173839 TNBC and the pooled analysis (Figure 4A, interaction P values in the text).
#   Output: v412_profile_PLR_interactions.csv
suppressPackageStartupMessages({
  library(data.table)
  library(logistf)
})

source("R/config.R"); source("R/bagaev_sets.R")
DATA <- file.path(PUBLIC_DIR, "GEO")
RES  <- res_dir("external")

SIGS <- list(
  IFNG_6gene   = c("IDO1", "CXCL10", "CXCL9", "HLA-DRA", "STAT1", "IFNG"),
  COL_2gene    = c("COL1A1", "COL3A1"),
  CD74_FTL     = c("CD74", "FTL"),
  Elyada_myCAF = c("TAGLN", "ACTA2", "MMP11", "PDGFRB", "HOPX", "POSTN"),
  Elyada_iCAF  = c("IL6", "PDGFRA", "CFD", "PLA2G2A", "HAS1", "CXCL2", "CCL2", "CLU", "EMP1", "LMNA"),
  Bagaev_CAF   = read_bagaev()$Bagaev_CAF
)

calc_z <- function(mat_sub) {
  m <- mat_sub
  for (i in seq_len(nrow(m))) {
    na <- is.na(m[i, ])
    if (any(na)) m[i, na] <- median(m[i, ], na.rm = TRUE)
  }
  z <- t(scale(t(m)))
  sc <- data.table(id = colnames(m))
  for (nm in names(SIGS)) {
    sc[[nm]] <- colMeans(z[intersect(SIGS[[nm]], rownames(z)), , drop = FALSE], na.rm = TRUE)
  }
  sc
}

# --- Cohort 1: GSE194040 (I-SPY2 Pembrolizumab vs Control, TNBC) ---
annot1 <- fread(file.path(PUBLIC_DIR, "GEO", "GSE194040_samples_annot.csv"))
m1 <- as.matrix(read.delim(
  gzfile(file.path(PUBLIC_DIR, "GEO", "GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz")),
  check.names = FALSE, row.names = 1
))
colnames(m1) <- gsub("^X", "", colnames(m1))
tn1 <- annot1[hr == 0 & her2 == 0 & arm %in% c("Paclitaxel + Pembrolizumab", "Paclitaxel") & as.character(pid) %in% colnames(m1)]
df1 <- merge(
  data.table(
    id    = as.character(tn1$pid),
    study = "GSE194040",
    trt   = as.integer(tn1$arm == "Paclitaxel + Pembrolizumab"),
    pcr   = as.integer(tn1$pcr),
    plat  = as.character(tn1$gpl)
  ),
  calc_z(m1[, as.character(tn1$pid), drop = FALSE]),
  by = "id", sort = FALSE
)

# --- Cohort 2: GSE173839 (I-SPY2 Durvalumab/Olaparib vs Control, TNBC) ---
lines2 <- readLines(gzfile(file.path(DATA, "GSE173839_series_matrix.txt.gz")))
get_f <- function(p) lapply(grep(paste0("^", p, "\t"), lines2, value = TRUE), function(x) gsub('^"|"$', '', strsplit(x, "\t")[[1]][-1]))
meta2 <- data.table(id = get_f("!Sample_title")[[1]])
for (ch in get_f("!Sample_characteristics_ch1")) {
  kv <- strsplit(ch, ": ", fixed = TRUE)
  meta2[[tolower(kv[[1]][1])]] <- sapply(kv, function(z) if (length(z) >= 2) z[2] else NA_character_)
}
meta2[, `:=`(
  hr   = as.integer(hr),
  her2 = as.integer(her2),
  pcr  = ifelse(as.integer(pcr) %in% 0:1, as.integer(pcr), NA_integer_),
  trt  = as.integer(grepl("durvalumab", arm, ignore.case = TRUE))
)]
tn2 <- meta2[hr == 0 & her2 == 0 & !is.na(pcr)]
dt2 <- fread(file.path(DATA, "GSE173839_expr.txt.gz"), header = TRUE)
m2 <- as.matrix(dt2[, -1, with = FALSE])
rownames(m2) <- dt2[[1]]
df2 <- merge(
  data.table(
    id    = tn2$id,
    study = "GSE173839",
    trt   = tn2$trt,
    pcr   = tn2$pcr,
    plat  = "GPL20078_FFPE"
  ),
  calc_z(m2[, tn2$id, drop = FALSE]),
  by = "id", sort = FALSE
)

# --- Standardize composite scores within each cohort & build pooled dataset ---
FEATS <- c("IFNG_6gene", "COL_2gene", "Elyada_myCAF", "Bagaev_CAF", "Elyada_iCAF")
for (ft in FEATS) {
  df1[[ft]] <- as.numeric(scale(df1[[ft]]))
  df2[[ft]] <- as.numeric(scale(df2[[ft]]))
}
pool <- rbindlist(list(df1, df2))
pool[, stratum := factor(paste(study, plat, sep = "_"))]

# --- Firth penalized logistic regression: profile PLR P-values for trt:x ---
get_p <- function(df, label, form_int, form_adj) {
  rbindlist(lapply(FEATS, function(ft) {
    d <- copy(df)
    d[, x := get(ft)]
    d[, ifng := IFNG_6gene]
    f0 <- logistf(form_int, data = d)
    p0 <- f0$prob["trt:x"]
    or0 <- exp(coef(f0)["trt:x"])
    ci0 <- exp(confint(f0)["trt:x", ])
    if (ft != "IFNG_6gene") {
      f1 <- logistf(form_adj, data = d)
      p1 <- f1$prob["trt:x"]
      or1 <- exp(coef(f1)["trt:x"])
    } else {
      p1 <- NA_real_
      or1 <- NA_real_
    }
    data.table(
      cohort     = label,
      feature    = ft,
      OR_int     = round(or0, 3),
      CI         = sprintf("%.2f-%.2f", ci0[1], ci0[2]),
      p_prof     = signif(p0, 3),
      OR_adj     = round(or1, 3),
      p_adj_prof = signif(p1, 3)
    )
  }))
}

res <- rbindlist(list(
  get_p(df1,  "GSE194040", pcr ~ plat + trt + x + trt:x,    pcr ~ plat + trt + ifng + x + trt:ifng + trt:x),
  get_p(df2,  "GSE173839", pcr ~ trt + x + trt:x,           pcr ~ trt + ifng + x + trt:ifng + trt:x),
  get_p(pool, "Pooled",    pcr ~ stratum + trt + x + trt:x, pcr ~ stratum + trt + ifng + x + trt:ifng + trt:x)
))

fwrite(res, file.path(RES, "v412_profile_PLR_interactions.csv"))
print(res)
