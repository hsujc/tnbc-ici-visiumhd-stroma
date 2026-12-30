#!/usr/bin/env Rscript
# Distance profiles of macrophage and fibroblast programmes outward from the tumour / regression-bed boundary.
#   Rings from 08_regions_permutation.R (core, inner_edge, 0-50, 50-100, 100-200, 200-500, distal um).
#   Units: P4 residual tumour, P3 9q- nest, P3 6p-6q+1q+ nest, P1 regression bed (D2 + D7), P2 regression bed (D4 + D6).
#   Value: ring macrophage bins (A programmes) or fibroblast bins (E programmes) / all bins of that kind in the section,
#     divided by the same ratio of the control sets (log2). 95% CI: 256 um block bootstrap (1,000). Descriptive only.
#   Output: 03_distance_profiles.csv
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("R/spatial_common.R"); source("R/niche_common.R")
set.seed(20261030); N_BOOT <- 1000; BLOCK <- 16
UNITS <- c(P4_tumor = "P4", P3_9q = "P3", P3_6p = "P3", P1_bed = "P1", P2_bed = "P2")
ULAB <- c(P4_tumor = "P4 (non-pCR) residual tumour", P3_9q = "P3 (non-pCR) 9q− nest", P3_6p = "P3 (non-pCR) 6p−6q+1q+ nest",
          P1_bed = "P1 (pCR) tumour bed", P2_bed = "P2 (pCR) tumour bed")
RINGS <- c("core", "inner_edge", "out_0_50", "out_50_100", "out_100_200", "out_200_500", "distal")
ANAL <- list(A_macrophage = list(cell = "is_mac", progs = setdiff(names(PROG_MAC), grep("^g_", names(PROG_MAC), value = TRUE))),
             E_fibroblast = list(cell = "is_fib", progs = names(PROG_FIB)))
rows <- list()
for (u in names(UNITS)) {
  s <- UNITS[[u]]; Dd <- readRDS(file.path(RES, paste0("00_", s, "_niche.rds"))); b <- Dd$bins
  rg <- readRDS(file.path(IMMUNE_DIR, paste0("02_", u, "_regions.rds")))$bins
  b[, region := rg$region[match(barcode, rg$barcode)]]; blk <- paste(b$r %/% BLOCK, b$c %/% BLOCK)
  for (a in names(ANAL)) { A <- ANAL[[a]]; cl <- b[[A$cell]]; g <- A$progs
    X <- cbind(Dd$sig[cl, g, drop = FALSE], do.call(cbind, lapply(g, function(n) { z <- Dd$ctrl[[n]][cl, , drop = FALSE]; colnames(z) <- paste0(n, "__c", seq_len(ncol(z))); z })))
    reg <- b$region[cl]; bb <- blk[cl]; Bref <- rowsum(X, bb)
    f <- function(SK, SR) sapply(g, function(x) { cc <- grep(paste0("^", x, "__c"), names(SK)); if (SK[x] < MIN_READS) return(NA_real_); log2((SK[x] / SR[x]) / median(SK[cc] / SR[cc])) })
    for (r in intersect(RINGS, unique(na.omit(reg)))) { k <- reg %in% r; BK <- rowsum(X[k, , drop = FALSE], bb[k])
      obs <- f(colSums(BK), colSums(Bref)); ub <- rownames(Bref)
      bt <- t(replicate(N_BOOT, { w <- table(factor(sample(ub, length(ub), TRUE), ub)); f(colSums(BK * as.vector(w[rownames(BK)])), colSums(Bref * as.vector(w))) }))
      rows[[length(rows) + 1]] <- data.table(unit = u, sample = s, response = RESP[[s]], analysis = a, region = r, n_cell_bins = sum(k), program = g,
        reads = colSums(BK)[g], log2_adj = obs, lo = apply(bt, 2, quantile, 0.025, na.rm = TRUE), hi = apply(bt, 2, quantile, 0.975, na.rm = TRUE)) }
  }
  ts(u, "done")
}
R <- rbindlist(rows); fwrite(R, file.path(RES, "03_distance_profiles.csv"))
print(dcast(R[program %in% c("LAM_clearance", "Antigen_presentation", "myCAF", "iCAF", "Collagen")], unit + program ~ region, value.var = "log2_adj", fun.aggregate = function(x) round(2^x, 2)))
