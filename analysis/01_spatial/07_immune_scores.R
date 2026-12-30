#!/usr/bin/env Rscript
# Immune programme counts per 16 um bin, expression-matched control gene sets and region annotation.
#   Programmes (the probe set lacks HLA-* and CD8B; IFNG itself is barely detected, so the IFN-gamma score uses
#   response genes only, without T-cell genes):
#     IFNG_resp  CXCL9 CXCL10 CXCL11 STAT1 IDO1 GBP1 GBP5 IRF1 CD274
#     Ayers_mod  Ayers 2017 expanded 18-gene set minus HLA-DRA and HLA-E (sensitivity; includes T-cell genes)
#     T_cell     CD3D CD3E CD2 CD8A GZMK GZMB PRF1 NKG7
#     CD8        CD8A GZMK GZMB PRF1
#     B_cell     MS4A1 CD79A CD19
#     TLS_chemo  CXCL13 CCL19 CCL21 LAMP3 CCR7 LTB
#   Controls: 100 sets per programme; each gene replaced by a random gene from the same expression stratum
#   (whole-section CPM, 25 strata) that is in no programme (as in Seurat AddModuleScore).
#   Usage: Rscript 07_immune_scores.R <specimen ...>   (seed set once; specimens processed in the order given)
#   Output: <specimen>_bins16.rds (bins with coordinates in um, UMI, BANKSY domain/category, CNV, RCTD;
#           programme counts; control counts; full 16 um grid including bins outside tissue)
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(data.table); library(arrow) })
source("R/spatial_common.R")
set.seed(20261027)
RES <- IMMUNE_DIR
SAMPLES <- samples_from_args(); N_CTRL <- 100; N_BIN <- 25
SIGS <- list(
  IFNG_resp = c("CXCL9", "CXCL10", "CXCL11", "STAT1", "IDO1", "GBP1", "GBP5", "IRF1", "CD274"),
  Ayers_mod = c("CD3D", "IDO1", "CIITA", "CD3E", "CCL5", "GZMK", "CD2", "CXCL13", "IL2RG", "NKG7", "CXCR6", "LAG3", "TAGAP", "CXCL10", "STAT1", "GZMB"),
  T_cell = c("CD3D", "CD3E", "CD2", "CD8A", "GZMK", "GZMB", "PRF1", "NKG7"),
  CD8 = c("CD8A", "GZMK", "GZMB", "PRF1"),
  B_cell = c("MS4A1", "CD79A", "CD19"),
  TLS_chemo = c("CXCL13", "CCL19", "CCL21", "LAMP3", "CCR7", "LTB"))
rc_of <- function(bc) { m <- do.call(rbind, strsplit(sub("-1$", "", sub("s_016um_", "", bc)), "_")); list(r = as.integer(m[, 1]), c = as.integer(m[, 2])) }
for (s in SAMPLES) {
  m <- Read10X_h5(sr_outs(s, "binned_outputs/square_016um/filtered_feature_bc_matrix.h5"))
  nU <- Matrix::colSums(m); cpm <- Matrix::rowSums(m) / sum(m) * 1e6
  miss <- setdiff(unlist(SIGS), rownames(m)); if (length(miss)) cat(s, "missing:", miss, "\n")
  sig_g <- lapply(SIGS, intersect, rownames(m))
  # expression strata (detected genes only)
  pool <- names(cpm)[cpm > 0 & !names(cpm) %in% unlist(sig_g) & !grepl("^(MT-|RPL|RPS)", names(cpm))]
  lv <- cut(rank(cpm[names(cpm)[cpm > 0]]), N_BIN, labels = FALSE); names(lv) <- names(cpm)[cpm > 0]
  ctrl_sets <- lapply(sig_g, function(g) replicate(N_CTRL, sapply(g, function(x) { cand <- pool[lv[pool] == lv[x]]; sample(cand, 1) }), simplify = FALSE))
  sig <- sapply(sig_g, function(g) as.vector(Matrix::colSums(m[g, , drop = FALSE])))
  ctrl <- lapply(ctrl_sets, function(L) { G <- sparseMatrix(i = match(unlist(L), rownames(m)), j = rep(seq_along(L), lengths(L)), x = 1, dims = c(nrow(m), length(L)))
    as.matrix(t(m) %*% G) })   # a gene drawn twice is counted twice (x = 1 accumulates)
  rc <- rc_of(colnames(m))
  b <- data.table(barcode = colnames(m), r = rc$r, c = rc$c, x = rc$c * 16, y = rc$r * 16, nUMI = as.vector(nU))
  # BANKSY (bins with UMI >= 20 and genes >= 15 only)
  bk <- fread(file.path(BANKSY_DIR, paste0(s, "_banksy_bins16.csv.gz")), select = c("barcode", "domain"))
  nm <- fread(file.path(BANKSY_DIR, "03_domain_names.csv"))[sample == s]
  b[, domain := bk$domain[match(barcode, bk$barcode)]]
  b[, `:=`(region_name = nm$region[match(domain, nm$domain)], category = nm$category[match(domain, nm$domain)])]
  # RCTD (16 um, CNV-adjusted) and 48 um CNV tiles
  lo <- fread(file.path(LOUPE_DIR, sprintf("%s_bin16um_BreastRef_v1.2_RCTD_loupe.csv", s)))[match(b$barcode, Barcode)]
  b[, `:=`(L1 = lo$Breast_L1_CNVadj, L2 = lo$Breast_L2)]
  t48 <- fread(file.path(ANN_DIR, paste0(s, "_tumor_tiles48.csv")))
  b[, tile := sprintf("t%03d_%03d", r %/% 3, c %/% 3)]; i <- match(b$tile, t48$tile)
  b[, `:=`(CNV_tumor = !is.na(i) & t48$tumor[i], CNV_clone = ifelse(is.na(i), "Not_tested", t48$clone[i]))]
  w <- readRDS(file.path(ANN_DIR, sprintf("%s_bins16um_rctd_L2.rds", s)))$weights; w <- as.matrix(w); w <- w / rowSums(w)
  tw <- rowSums(w[, intersect(c("CD4_Naive", "CD4_Tem", "Treg", "Tfh", "CD8_Tem", "CD8_Tex", "NK"), colnames(w)), drop = FALSE])
  b[, RCTD_T_NK := tw[match(barcode, rownames(w))]]
  pos <- as.data.table(read_parquet(sr_outs(s, "binned_outputs/square_016um/spatial/tissue_positions.parquet")))[, .(r = array_row, c = array_col, in_tissue)]
  saveRDS(list(bins = b, sig = sig, ctrl = ctrl, ctrl_sets = ctrl_sets, sig_genes = sig_g, grid = pos, slide_cpm = cpm[unique(unlist(sig_g))]), file.path(RES, paste0(s, "_bins16.rds")))
  cat(s, "bins:", nrow(b), "| programme UMI:", paste(names(SIGS), colSums(sig), collapse = "; "), "\n")
  rm(m, ctrl); invisible(gc())
}
