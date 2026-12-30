#!/usr/bin/env Rscript
# Per-specimen inputs for the niche analyses: 16 um bins (coordinates, BANKSY domain, RCTD L1/L2), programme counts
# with 100 expression-matched control sets each, and raw counts of selected genes.
#   Control sets as in 07_immune_scores.R (same expression stratum of whole-section CPM, 25 strata).
#   Macrophage bins = 16 um RCTD L2 Macrophage_Monocyte; fibroblast bins = CNV-adjusted L1 Fibroblast; plasma bins = L2 Plasma.
#   Usage: Rscript 10_niche_prep.R [specimen ...]   (default P4 P3 P1 P2; seed set once)
#   Output: 00_<specimen>_niche.rds
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(data.table) })
source("R/spatial_common.R"); source("R/niche_common.R")
set.seed(20261030); N_CTRL <- 100; N_BIN <- 25
sen <- { suppressMessages(library(msigdbr)); x <- msigdbr(species = "Homo sapiens", collection = "C2"); sort(unique(x$gene_symbol[x$gs_name == "SAUL_SEN_MAYO"])) }
SIGS <- c(PROG_MAC, PROG_FIB, PROG_PLASMA, PROG_EPI, list(SenMayo = sen))
RAW <- unique(c(ISOTYPES, "IGKC", "IGLC1", LR$ligand, LR$receptor, "AICDA", "CR2", "RGS13", "BCL6", "LMO2", "MEF2B", "CDKN2A", "IL6"))
for (s in SAMPLES) {
  m <- Read10X_h5(sr_outs(s, "binned_outputs/square_016um/filtered_feature_bc_matrix.h5"))
  cpm <- Matrix::rowSums(m) / sum(m) * 1e6
  sig_g <- lapply(SIGS, intersect, rownames(m)); miss <- setdiff(unlist(SIGS), rownames(m)); if (length(miss)) cat(s, "missing:", miss, "\n")
  pool <- names(cpm)[cpm > 0 & !names(cpm) %in% unlist(sig_g) & !grepl("^(MT-|RPL|RPS)", names(cpm))]
  lv <- cut(rank(cpm[cpm > 0]), N_BIN, labels = FALSE); names(lv) <- names(cpm)[cpm > 0]
  ctrl_sets <- lapply(sig_g, function(g) replicate(N_CTRL, sapply(g, function(x) { if (is.na(lv[x])) return(sample(pool, 1)); cand <- pool[lv[pool] == lv[x]]; sample(cand, 1) }), simplify = FALSE))
  sig <- sapply(sig_g, function(g) as.vector(Matrix::colSums(m[g, , drop = FALSE])))
  ctrl <- lapply(ctrl_sets, function(L) { G <- sparseMatrix(i = match(unlist(L), rownames(m)), j = rep(seq_along(L), lengths(L)), x = 1, dims = c(nrow(m), length(L))); as.matrix(t(m) %*% G) })
  raw <- t(as.matrix(m[intersect(RAW, rownames(m)), , drop = FALSE]))
  I <- readRDS(file.path(IMMUNE_DIR, paste0(s, "_bins16.rds")))
  b <- copy(I$bins); stopifnot(identical(b$barcode, colnames(m)))
  b[, `:=`(is_mac = L2 %in% "Macrophage_Monocyte", is_fib = L1 %in% "Fibroblast", is_plasma = L2 %in% "Plasma")]
  w <- as.matrix(readRDS(file.path(ANN_DIR, sprintf("%s_bins16um_rctd_L2.rds", s)))$weights); w <- w / rowSums(w)
  saveRDS(list(sample = s, bins = b, grid = I$grid, sig = sig, ctrl = ctrl, ctrl_sets = ctrl_sets, sig_genes = sig_g, raw = raw,
               w = w, slide_cpm = cpm[unique(unlist(sig_g))]), file.path(RES, paste0("00_", s, "_niche.rds")))
  ts(s, "bins:", nrow(b), "| mac:", sum(b$is_mac), "| fib:", sum(b$is_fib), "| plasma:", sum(b$is_plasma))
  rm(m, ctrl, I); invisible(gc())
}
