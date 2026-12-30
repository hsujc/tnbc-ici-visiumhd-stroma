#!/usr/bin/env Rscript
# Pre-specified ligand-receptor pairs (11 pairs, R/niche_common.R): neighbourhood co-occurrence on 48 um tiles.
#   l_i = ligand counts of tile i / (tile UMI x whole-section ligand fraction);
#   r_i = receptor counts of tile i and its 8 neighbours / (UMI of the same tiles x whole-section receptor fraction)
#   Co-occurrence S = mean of l_i x r_i over tissue tiles (~1 when ligand and receptor are independent and uniform)
#   Null: receptor layer randomly shifted (-60..60 tiles per axis, at least 5), 1,000 shifts; ratio = S / null mean;
#     two-sided empirical p; BH within specimen
#   Ligand or receptor counts on tissue tiles < MIN_READS -> not evaluable
#   Niche value: tiles whose majority BANKSY domain belongs to the niche; mean l x r of niche tiles / section mean
#     (descriptive). All four specimens are post chemotherapy + ICI; CD274-PDCD1 describes residual expression only.
#   Output: 05_lr_slide.csv, 05_lr_niche.csv
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("R/spatial_common.R"); source("R/niche_common.R")
set.seed(20261030); N_SHIFT <- 1000
res <- list(); nres <- list()
for (s in SAMPLES) {
  Dd <- readRDS(file.path(RES, paste0("00_", s, "_niche.rds"))); b <- Dd$bins
  TT <- readRDS(file.path(IMMUNE_DIR, "03_tiles48.rds"))[sample == s]
  b[, tid := paste(r %/% 3, c %/% 3)]; tt <- TT[, .(tid = paste(tr, tc), tr, tc, tissue, nUMI)]
  X <- rowsum(Dd$raw, b$tid)[tt$tid, ]
  dom <- b[!is.na(domain), .(dom = as.integer(names(which.max(table(domain))))), by = tid]; tt[, dom := dom$dom[match(tid, dom$tid)]]
  kk <- key(tt$tr, tt$tc); tis <- tt$tissue
  NB <- matrix(unlist(lapply(-1:1, function(dr) lapply(-1:1, function(dc) match(key(tt$tr + dr, tt$tc + dc), kk)))), ncol = 9)
  nbsum <- function(v, idx = NB) { z <- matrix(v[idx], ncol = 9); z[is.na(z)] <- 0; rowSums(z) }
  U <- tt$nUMI; U[!tis] <- 0; Unb <- nbsum(U)
  for (j in seq_len(nrow(LR))) { L <- LR$ligand[j]; Rg <- LR$receptor[j]; pair <- paste0(L, "–", Rg)
    if (!all(c(L, Rg) %in% colnames(X))) next
    Lv <- X[, L]; Rv <- X[, Rg]; Lv[!tis] <- 0; Rv[!tis] <- 0
    rateL <- sum(Lv) / sum(U); rateR <- sum(Rv) / sum(U)
    ok_reads <- sum(Lv) >= MIN_READS && sum(Rv) >= MIN_READS
    l <- Lv / (U * rateL); r <- nbsum(Rv) / (Unb * rateR); l[!tis] <- NA; r[Unb == 0] <- NA
    S <- function(rr) mean(l * rr, na.rm = TRUE)
    Sobs <- if (ok_reads) S(r) else NA
    null <- if (ok_reads) replicate(N_SHIFT, { repeat { d <- sample(-60:60, 2, TRUE); if (max(abs(d)) >= 5) break }
      jj <- match(key(tt$tr - d[1], tt$tc - d[2]), kk); Rs <- Rv[jj]; Rs[is.na(Rs)] <- 0; Us <- U[jj]; Us[is.na(Us)] <- 0
      rs <- nbsum(Rs) / (nbsum(Us) * rateR); rs[!is.finite(rs)] <- NA; rs[is.na(jj) | !tis] <- NA; S(rs) }) else NA
    res[[length(res) + 1]] <- data.table(sample = s, response = RESP[[s]], pair = pair, ligand_reads = sum(Lv), receptor_reads = sum(Rv), evaluable = ok_reads,
      S_obs = Sobs, null_mean = mean(null, na.rm = TRUE), ratio = Sobs / mean(null, na.rm = TRUE),
      p_shift = if (ok_reads) (1 + sum(abs(null - mean(null, na.rm = TRUE)) >= abs(Sobs - mean(null, na.rm = TRUE)), na.rm = TRUE)) / (sum(is.finite(null)) + 1) else NA)
    for (i in which(NICHE$sample == s)) { nn <- NICHE[i]; inT <- tis & tt$dom %in% nn$dom[[1]]
      Lin <- sum(Lv[inT]); Rin <- sum(nbsum(Rv)[inT])
      nres[[length(nres) + 1]] <- data.table(sample = s, response = RESP[[s]], role = nn$role, niche = nn$niche, pair = pair, n_tiles = sum(inT),
        ligand_reads = Lin, receptor_reads_nbhd = Rin, evaluable = ok_reads && Lin >= MIN_READS && Rin >= MIN_READS,
        niche_vs_slide = if (ok_reads && Lin >= MIN_READS && Rin >= MIN_READS) mean((l * r)[inT], na.rm = TRUE) / mean(l * r, na.rm = TRUE) else NA) }
  }
  ts(s, "done")
}
R <- rbindlist(res); R[, p_BH := p.adjust(p_shift, "BH"), by = sample]; fwrite(R, file.path(RES, "05_lr_slide.csv"))
NR <- rbindlist(nres); fwrite(NR, file.path(RES, "05_lr_niche.csv"))
print(R[, .(sample, pair, L = ligand_reads, R = receptor_reads, ratio = round(ratio, 2), p = signif(p_shift, 2), q = signif(p_BH, 2))])
print(dcast(NR[role == "macrophage"], pair ~ sample + niche, value.var = "niche_vs_slide", fun.aggregate = function(x) round(x, 2)))
