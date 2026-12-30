#!/usr/bin/env Rscript
# TCGA PanCancer Atlas PAM50 Basal-like breast cancer (n = 171): correlations between stromal and immune signatures
# and Cox models for progression-free and overall survival (HR per SD).
#   Output: TCGA_BRCA_Basal_correlations.csv, TCGA_BRCA_Basal_Cox_PFS_OS.csv
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

source("R/config.R"); source("R/bagaev_sets.R")
TDIR <- file.path(PUBLIC_DIR, "TCGA_BRCA")
RES  <- res_dir("external")

pat <- fread(file.path(TDIR, "data_clinical_patient.txt"), skip = 4, na.strings = c("", "NA", "[Not Available]"))
smp <- fread(file.path(TDIR, "data_clinical_sample.txt"), skip = 4, na.strings = c("", "NA", "[Not Available]"))
clin <- merge(smp[, .(PATIENT_ID, SAMPLE_ID, SAMPLE_TYPE)], pat, by = "PATIENT_ID", all.x = TRUE)

cat("SUBTYPE breakdown:\n")
print(clin[, .N, by = SUBTYPE])

# Load RSEM expression matrix (log2(RSEM + 1))
expr_dt <- fread(file.path(TDIR, "data_mrna_seq_v2_rsem.txt"))
genes <- expr_dt$Hugo_Symbol
mat_raw <- as.matrix(expr_dt[, -(1:2), with = FALSE])
rownames(mat_raw) <- genes
# Keep non-empty unique gene symbols (first occurrence if duplicate)
keep_g <- !is.na(genes) & genes != "" & !duplicated(genes)
mat_raw <- mat_raw[keep_g, , drop = FALSE]
mat_log <- log2(pmax(mat_raw, 0) + 1)

# Filter to primary BRCA_Basal tumors with expression (and untreated if available)
basal <- clin[SUBTYPE == "BRCA_Basal" & SAMPLE_ID %in% colnames(mat_log) & SAMPLE_TYPE == "Primary"]
cat("Primary BRCA_Basal with RNA-seq:", nrow(basal),
    "| Untreated (HISTORY_NEOADJUVANT_TRTYN == 'No'):", sum(basal$HISTORY_NEOADJUVANT_TRTYN == "No", na.rm = TRUE), "\n")

basal[, pfs_event := ifelse(grepl("^1", PFS_STATUS), 1L, ifelse(grepl("^0", PFS_STATUS), 0L, NA_integer_))]
basal[, pfs_months := as.numeric(PFS_MONTHS)]
basal[, os_event  := ifelse(grepl("^1", OS_STATUS), 1L, ifelse(grepl("^0", OS_STATUS), 0L, NA_integer_))]
basal[, os_months := as.numeric(OS_MONTHS)]

SIGS <- list(
  IFNG_6gene      = c("IDO1", "CXCL10", "CXCL9", "HLA-DRA", "STAT1", "IFNG"),
  COL_2gene       = c("COL1A1", "COL3A1"),
  CD74_FTL        = c("CD74", "FTL"),
  Elyada_myCAF    = c("TAGLN", "ACTA2", "MMP11", "PDGFRB", "HOPX", "POSTN"),
  Elyada_iCAF     = c("IL6", "PDGFRA", "CFD", "PLA2G2A", "HAS1", "CXCL2", "CCL2", "CLU", "EMP1", "LMNA"),
  Bagaev_CAF      = read_bagaev()$Bagaev_CAF,
  panCAF_excl_COL = c("FAP", "PDGFRB", "COL1A2", "POSTN", "DCN", "LUM", "SPARC", "COL5A1"),
  Cytolytic       = c("GZMA", "PRF1"),
  CD8A            = c("CD8A"),
  MHC_II_exclCD74 = c("HLA-DRA", "HLA-DPA1", "HLA-DPB1", "HLA-DRB1", "HLA-DMA", "HLA-DMB", "CIITA")
)

m_sub <- mat_log[, basal$SAMPLE_ID, drop = FALSE]
zmat  <- t(scale(t(m_sub)))
sc <- data.table(SAMPLE_ID = colnames(zmat))
for (nm in names(SIGS)) {
  g <- intersect(SIGS[[nm]], rownames(zmat))
  sc[[nm]] <- if (length(g) == 1) as.numeric(zmat[g, ]) else colMeans(zmat[g, , drop = FALSE], na.rm = TRUE)
}
sc[, Ratio_4gene      := COL_2gene - CD74_FTL]
sc[, IFNG_minus_myCAF := as.numeric(scale(IFNG_6gene)) - as.numeric(scale(Elyada_myCAF))]

df <- merge(basal, sc, by = "SAMPLE_ID", sort = FALSE)

# 1. Spearman correlations
core_s <- c("COL_2gene", "Elyada_myCAF", "Bagaev_CAF", "Elyada_iCAF", "IFNG_6gene", "Ratio_4gene")
ref_s  <- c("panCAF_excl_COL", "IFNG_6gene", "Cytolytic", "CD8A", "MHC_II_exclCD74", "Elyada_myCAF", "Bagaev_CAF")
cor_rows <- list()
for (a in core_s) {
  for (b in ref_s) {
    if (a == b) next
    ct <- cor.test(df[[a]], df[[b]], method = "spearman", exact = FALSE)
    cor_rows[[length(cor_rows) + 1]] <- data.table(
      cohort = sprintf("TCGA_Basal_Primary (n=%d)", nrow(df)),
      signature_1 = a, signature_2 = b,
      spearman_rho = round(unname(ct$estimate), 3),
      p_value = signif(ct$p.value, 3)
    )
  }
}
cor_dt <- rbindlist(cor_rows)

# 2. Cox PH for PFI/PFS and OS (per 1 SD)
eval_feats <- c("IFNG_6gene", "COL_2gene", "Elyada_myCAF", "Elyada_iCAF", "Bagaev_CAF", "IFNG_minus_myCAF", "Ratio_4gene")
cox_rows <- list()
for (ft in eval_feats) {
  d_pfs <- df[!is.na(pfs_event) & !is.na(pfs_months) & pfs_months >= 0]
  d_pfs[, x := as.numeric(scale(get(ft)))]
  fit_p <- coxph(Surv(pfs_months, pfs_event) ~ x, data = d_pfs)
  sp <- summary(fit_p)
  
  d_os <- df[!is.na(os_event) & !is.na(os_months) & os_months >= 0]
  d_os[, x := as.numeric(scale(get(ft)))]
  fit_o <- coxph(Surv(os_months, os_event) ~ x, data = d_os)
  so <- summary(fit_o)
  
  cox_rows[[ft]] <- data.table(
    cohort = sprintf("TCGA_Basal_Primary (n=%d)", nrow(df)),
    feature = ft,
    n_PFS = nrow(d_pfs), events_PFS = sum(d_pfs$pfs_event),
    PFS_HR = round(sp$conf.int[1, "exp(coef)"], 3),
    PFS_CI_lo = round(sp$conf.int[1, "lower .95"], 3),
    PFS_CI_hi = round(sp$conf.int[1, "upper .95"], 3),
    PFS_p = signif(sp$coefficients[1, "Pr(>|z|)"], 3),
    n_OS = nrow(d_os), events_OS = sum(d_os$os_event),
    OS_HR = round(so$conf.int[1, "exp(coef)"], 3),
    OS_CI_lo = round(so$conf.int[1, "lower .95"], 3),
    OS_CI_hi = round(so$conf.int[1, "upper .95"], 3),
    OS_p = signif(so$coefficients[1, "Pr(>|z|)"], 3)
  )
}
cox_dt <- rbindlist(cox_rows)
cox_dt[, PFS_fdr := signif(p.adjust(PFS_p, "BH"), 3)]
cox_dt[, OS_fdr  := signif(p.adjust(OS_p, "BH"), 3)]

fwrite(cor_dt, file.path(RES, "TCGA_BRCA_Basal_correlations.csv"))
fwrite(cox_dt, file.path(RES, "TCGA_BRCA_Basal_Cox_PFS_OS.csv"))

cat("\n=== Key TCGA BRCA_Basal Correlations ===\n")
print(cor_dt[signature_1 %in% c("COL_2gene", "Elyada_myCAF", "Bagaev_CAF") & signature_2 %in% c("panCAF_excl_COL", "IFNG_6gene", "CD8A")])
cat("\n=== TCGA BRCA_Basal Cox Models (PFS & OS per 1 SD) ===\n")
print(cox_dt[, .(feature, n_PFS, events_PFS, PFS_HR, PFS_CI_lo, PFS_CI_hi, PFS_p, OS_HR, OS_p)])
