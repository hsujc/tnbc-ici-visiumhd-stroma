#!/usr/bin/env Rscript
# Cell-type co-localisation on 48 um tiles (3 x 3 bins of 16 um) and germinal-centre markers in TLS-like aggregates.
#   Tiles and tissue tiles as in 09_tiles48.R (>= 5 bins, tile UMI >= 100, dominant BANKSY category not adipose).
#   Cell-type abundance, two readouts side by side:
#     (a) RCTD: 16 um L2 weights x bin UMI summed (bins with an RCTD result, UMI >= 50). RCTD rarely calls T bins
#         (especially in P2), so T / CD8 rely on (b)
#     (b) marker counts: B = MS4A1 CD79A CD19; T = CD3D CD3E CD2; CD8 = CD8A GZMK GZMB PRF1; Plasma = JCHAIN MZB1;
#         Macrophage = CD68 CD163 C1QA C1QB C1QC; Epithelial = KRT8 KRT19 EPCAM
#   Relative abundance = log2[(counts + 0.5) / (tile UMI x whole-section fraction + 0.5)]; pairwise Pearson r over tissue tiles
#   Null: one layer randomly shifted (-60..60 tiles per axis, at least 5), pairs still on tissue tiles only, 1,000 shifts;
#     two-sided empirical p; BH within specimen and readout
#   Germinal centre: AICDA, CR2, RGS13, BCL6, LMO2, MEF2B counts in TLS-like tiles (09) and enrichment vs the section
#   Output: 04_coloc.csv, 04_tls_germinal_centre.csv
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(Seurat); library(ggplot2) })
source("R/spatial_common.R"); source("R/niche_common.R")
set.seed(20261030); N_SHIFT <- 1000
RCTD_T <- list(B = c("B", "B_GC"), T = c("CD4_Naive", "CD4_Tem", "Treg", "Tfh", "NK"), CD8 = c("CD8_Tem", "CD8_Tex"), Plasma = "Plasma",
               Macrophage = "Macrophage_Monocyte", Epithelial = c("Malignant", "Luminal_HR", "Luminal_secretory", "Basal_myoepithelial"))
MARK <- list(B = c("MS4A1", "CD79A", "CD19"), T = c("CD3D", "CD3E", "CD2"), CD8 = c("CD8A", "GZMK", "GZMB", "PRF1"), Plasma = c("JCHAIN", "MZB1"),
             Macrophage = c("CD68", "CD163", "C1QA", "C1QB", "C1QC"), Epithelial = c("KRT8", "KRT19", "EPCAM"))
GC <- c("AICDA", "CR2", "RGS13", "BCL6", "LMO2", "MEF2B")
res <- list(); gc_rows <- list()
for (s in SAMPLES) {
  Dd <- readRDS(file.path(RES, paste0("00_", s, "_niche.rds"))); b <- Dd$bins
  m <- Read10X_h5(sr_outs(s, "binned_outputs/square_016um/filtered_feature_bc_matrix.h5"))[, b$barcode]
  TT <- readRDS(file.path(IMMUNE_DIR, "03_tiles48.rds")); TT <- TT[sample == s]
  b[, tid := paste(r %/% 3, c %/% 3)]; tt <- TT[, .(tid = paste(tr, tc), tr, tc, tissue, nUMI, tls_id)]
  # (b) marker
  Mk <- sapply(MARK, function(g) as.vector(Matrix::colSums(m[intersect(g, rownames(m)), , drop = FALSE]))); Mk <- rowsum(Mk, b$tid)[tt$tid, ]
  # (a) RCTD
  w <- Dd$w; i <- match(b$barcode, rownames(w)); Wb <- matrix(0, nrow(b), length(RCTD_T), dimnames = list(NULL, names(RCTD_T)))
  ok <- !is.na(i); for (k in names(RCTD_T)) Wb[ok, k] <- rowSums(w[i[ok], intersect(RCTD_T[[k]], colnames(w)), drop = FALSE]) * b$nUMI[ok]
  Wt <- rowsum(Wb, b$tid)[tt$tid, ]; uR <- rowsum(as.numeric(ok) * b$nUMI, b$tid)[tt$tid, 1]   # UMI of bins with an RCTD result
  G <- as.matrix(t(m[intersect(GC, rownames(m)), , drop = FALSE])); Gt <- rowsum(G, b$tid)[tt$tid, , drop = FALSE]
  tis <- tt$tissue; kk <- key(tt$tr, tt$tc)
  rel <- function(Cn, U) { tot <- colSums(Cn[tis, , drop = FALSE]) / sum(U[tis]); log2((Cn + 0.5) / (outer(U, tot) + 0.5)) }
  for (meth in c("RCTD", "marker")) {
    A <- if (meth == "RCTD") rel(Wt, uR) else rel(Mk, tt$nUMI)
    use <- tis & (if (meth == "RCTD") uR > 0 else TRUE)
    pr <- combn(colnames(A), 2)
    for (j in seq_len(ncol(pr))) { a1 <- pr[1, j]; a2 <- pr[2, j]
      r_obs <- cor(A[use, a1], A[use, a2])
      null <- replicate(N_SHIFT, { repeat { d <- sample(-60:60, 2, TRUE); if (max(abs(d)) >= 5) break }
        jj <- match(key(tt$tr - d[1], tt$tc - d[2]), kk); v <- A[jj, a2]; ok2 <- use & !is.na(jj) & use[pmax(jj, 1)]; ok2[is.na(ok2)] <- FALSE
        if (sum(ok2) < 50) NA else cor(A[ok2, a1], v[ok2]) })
      null <- null[is.finite(null)]
      res[[length(res) + 1]] <- data.table(sample = s, response = RESP[[s]], method = meth, type1 = a1, type2 = a2, n_tiles = sum(use), r = r_obs,
        null_mean = mean(null), null_sd = sd(null), z = (r_obs - mean(null)) / sd(null), p_shift = (1 + sum(abs(null - mean(null)) >= abs(r_obs - mean(null)))) / (length(null) + 1)) }
  }
  # germinal centre
  tl <- !is.na(tt$tls_id); rate <- colSums(Gt[tis, , drop = FALSE]) / sum(tt$nUMI[tis])
  gc_rows[[s]] <- data.table(sample = s, response = RESP[[s]], n_TLS_like = length(unique(na.omit(tt$tls_id))), n_TLS_tiles = sum(tl), gene = colnames(Gt),
    reads_in_TLS = colSums(Gt[tl, , drop = FALSE]), reads_slide = colSums(Gt[tis, , drop = FALSE]),
    enrichment_in_TLS = if (sum(tl) > 0) colSums(Gt[tl, , drop = FALSE]) / (sum(tt$nUMI[tl]) * rate) else NA_real_)
  ts(s, "done"); rm(m); invisible(gc())
}
R <- rbindlist(res); R[, p_BH := p.adjust(p_shift, "BH"), by = .(sample, method)]
fwrite(R, file.path(RES, "04_coloc.csv")); GCt <- rbindlist(gc_rows); fwrite(GCt, file.path(RES, "04_tls_germinal_centre.csv"))
print(dcast(R[method == "marker"], type1 + type2 ~ sample, value.var = "r", fun.aggregate = function(x) round(x, 2)))
print(dcast(R[method == "RCTD"], type1 + type2 ~ sample, value.var = "r", fun.aggregate = function(x) round(x, 2)))
print(GCt[, .(sample, n_TLS_like, gene, reads_in_TLS, reads_slide, enr = round(enrichment_in_TLS, 1))])
