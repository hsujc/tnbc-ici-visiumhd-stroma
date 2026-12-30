#!/usr/bin/env Rscript
# Exploratory extracellular-matrix ligand-receptor pairs (collagen-LAIR1 / DDR1 / integrin / CD44, FN1, PTN-SDC4,
# TGFB1-TGFBR) plus CXCL13-CXCR5 (the expanded 12-pair panel), same co-occurrence statistic, shift null and niche
# values as 14_ligand_receptor.R; BH over the 12 pairs within specimen.
#   Output: VisiumHD_ECM_LR_slide.csv, VisiumHD_ECM_LR_niche.csv
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
})

source("R/spatial_common.R"); source("R/niche_common.R")
set.seed(20261215)
N_SHIFT <- 1000
OUT_RES <- NICHE_DIR

LR_ECM <- data.table(
  ligand   = c("COL1A1", "COL3A1", "COL1A1", "COL1A1", "COL1A1", "FN1",   "FN1",  "FN1",   "PTN",  "TGFB1",  "TGFB1",  "CXCL13"),
  receptor = c("LAIR1",  "LAIR1",  "DDR1",   "ITGB1",  "CD44",   "ITGB1", "CD44", "ITGAV", "SDC4", "TGFBR1", "TGFBR2", "CXCR5")
)
target_genes <- unique(c(LR_ECM$ligand, LR_ECM$receptor))

res <- list()
nres <- list()

for (s in SAMPLES) {
  Dd <- readRDS(file.path(RES, paste0("00_", s, "_niche.rds")))
  b <- copy(Dd$bins)
  TT <- readRDS(file.path(IMMUNE_DIR, "03_tiles48.rds"))[sample == s]
  
  # Read 16um h5 and subset to target genes & bins in b
  h5_path <- sr_outs(s, "binned_outputs/square_016um/filtered_feature_bc_matrix.h5")
  mat <- Read10X_h5(h5_path)
  if (is.list(mat)) mat <- mat[[1]]
  g_avail <- intersect(target_genes, rownames(mat))
  bc_col <- if ("barcode" %in% names(b)) "barcode" else names(b)[1]
  mat_sub <- t(mat[g_avail, b[[bc_col]], drop = FALSE]) # bins x genes
  
  b[, tid := paste(r %/% 3, c %/% 3)]
  tt <- TT[, .(tid = paste(tr, tc), tr, tc, tissue, nUMI)]
  
  # Sum to 48um tiles
  X <- rowsum(as.matrix(mat_sub), b$tid)
  X <- X[tt$tid, , drop = FALSE]
  
  dom <- b[!is.na(domain), .(dom = as.integer(names(which.max(table(domain))))), by = tid]
  tt[, dom := dom$dom[match(tid, dom$tid)]]
  kk <- key(tt$tr, tt$tc)
  tis <- tt$tissue
  NB <- matrix(unlist(lapply(-1:1, function(dr) lapply(-1:1, function(dc) match(key(tt$tr + dr, tt$tc + dc), kk)))), ncol = 9)
  nbsum <- function(v, idx = NB) { z <- matrix(v[idx], ncol = 9); z[is.na(z)] <- 0; rowSums(z) }
  U <- tt$nUMI; U[!tis] <- 0; Unb <- nbsum(U)
  
  for (j in seq_len(nrow(LR_ECM))) {
    L <- LR_ECM$ligand[j]; Rg <- LR_ECM$receptor[j]; pair <- paste0(L, "–", Rg)
    if (!all(c(L, Rg) %in% colnames(X))) next
    Lv <- X[, L]; Rv <- X[, Rg]; Lv[!tis] <- 0; Rv[!tis] <- 0
    rateL <- sum(Lv) / sum(U); rateR <- sum(Rv) / sum(U)
    ok_reads <- sum(Lv) >= MIN_READS && sum(Rv) >= MIN_READS
    l <- Lv / (U * rateL); r <- nbsum(Rv) / (Unb * rateR); l[!tis] <- NA; r[Unb == 0] <- NA
    S <- function(rr) mean(l * rr, na.rm = TRUE)
    Sobs <- if (ok_reads) S(r) else NA
    null <- if (ok_reads) replicate(N_SHIFT, {
      repeat { d <- sample(-60:60, 2, TRUE); if (max(abs(d)) >= 5) break }
      jj <- match(key(tt$tr - d[1], tt$tc - d[2]), kk)
      Rs <- Rv[jj]; Rs[is.na(Rs)] <- 0; Us <- U[jj]; Us[is.na(Us)] <- 0
      rs <- nbsum(Rs) / (nbsum(Us) * rateR); rs[!is.finite(rs)] <- NA; rs[is.na(jj) | !tis] <- NA
      S(rs)
    }) else NA
    
    res[[length(res) + 1]] <- data.table(
      sample = s, response = RESP[[s]], pair = pair,
      ligand_reads = sum(Lv), receptor_reads = sum(Rv), evaluable = ok_reads,
      S_obs = Sobs, null_mean = mean(null, na.rm = TRUE),
      ratio = Sobs / mean(null, na.rm = TRUE),
      p_shift = if (ok_reads) (1 + sum(abs(null - mean(null, na.rm = TRUE)) >= abs(Sobs - mean(null, na.rm = TRUE)), na.rm = TRUE)) / (sum(is.finite(null)) + 1) else NA
    )
    for (i in which(NICHE$sample == s)) {
      nn <- NICHE[i]; inT <- tis & tt$dom %in% nn$dom[[1]]
      Lin <- sum(Lv[inT]); Rin <- sum(nbsum(Rv)[inT])
      nres[[length(nres) + 1]] <- data.table(
        sample = s, response = RESP[[s]], role = nn$role, niche = nn$niche, pair = pair,
        n_tiles = sum(inT), ligand_reads = Lin, receptor_reads_nbhd = Rin,
        evaluable = ok_reads && Lin >= MIN_READS && Rin >= MIN_READS,
        niche_vs_slide = if (ok_reads && Lin >= MIN_READS && Rin >= MIN_READS) mean((l * r)[inT], na.rm = TRUE) / mean(l * r, na.rm = TRUE) else NA
      )
    }
  }
  cat(s, "done\n")
}

R <- rbindlist(res)
R[, p_BH := p.adjust(p_shift, "BH"), by = sample]
fwrite(R, file.path(OUT_RES, "VisiumHD_ECM_LR_slide.csv"))

NR <- rbindlist(nres)
fwrite(NR, file.path(OUT_RES, "VisiumHD_ECM_LR_niche.csv"))

cat("\n=== Slide-level ECM / Integrin / LAIR1 / PTN-SDC4 Co-occurrence ===\n")
print(dcast(R, pair ~ sample + response, value.var = "ratio", fun.aggregate = function(x) round(x, 2)))
cat("\n=== Slide-level BH q-values ===\n")
print(dcast(R, pair ~ sample + response, value.var = "p_BH", fun.aggregate = function(x) signif(x, 2)))
cat("\n=== Stroma & Epithelial Niche Enrichment (niche_vs_slide) ===\n")
print(dcast(NR[role %in% c("stroma", "epithelium")], pair ~ sample + niche, value.var = "niche_vs_slide", fun.aggregate = function(x) round(x, 2)))
