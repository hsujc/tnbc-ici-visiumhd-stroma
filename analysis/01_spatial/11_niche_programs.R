#!/usr/bin/env Rscript
# Niche programmes: each niche vs the other bins of the same kind in the section.
#   A (macrophage programmes): macrophage bins only (16 um RCTD L2 Macrophage_Monocyte), inside vs outside the niche
#   E (fibroblast programmes): fibroblast bins only (CNV-adjusted L1 Fibroblast), inside vs outside
#   B (plasma programme JCHAIN / MZB1 / XBP1): all bins, inside vs outside
#   Value: log2[(programme counts in / out) / median_k(control set k in / out)], 100 expression-matched control sets (10)
#   Test: random rotation + translation of the niche mask, N_PERM times; accepted when >= 80% falls on tissue and the
#     rotated mask holds >= 20 bins of the kind; two-sided empirical p; BH within specimen and analysis (A / E / B)
#   95% CI: 256 um block bootstrap (N_BOOT), niche fixed
#   Niche programme counts < MIN_READS -> not evaluable (NA). The same values are also computed for every BANKSY domain
#   (descriptive only).
#   Output: 01_niche_programs.csv, 01_domain_programs.csv
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(parallel) })
source("R/spatial_common.R"); source("R/niche_common.R")
N_PERM <- as.integer(Sys.getenv("N_PERM", 2000)); N_BOOT <- as.integer(Sys.getenv("N_BOOT", 1000)); NCORES <- 8; BLOCK <- 16; MIN_IN <- 20
ANAL <- list(A_macrophage = list(cell = "is_mac", progs = names(PROG_MAC)), E_fibroblast = list(cell = "is_fib", progs = names(PROG_FIB)),
             B_plasma = list(cell = "all", progs = names(PROG_PLASMA)))
out_all <- list(); dom_all <- list()
for (s in SAMPLES) {
  Dd <- readRDS(file.path(RES, paste0("00_", s, "_niche.rds"))); b <- Dd$bins; grid <- Dd$grid
  b[, all := TRUE]
  Xa <- lapply(ANAL, function(A) { g <- A$progs
    X <- cbind(Dd$sig[, g, drop = FALSE], do.call(cbind, lapply(g, function(n) { z <- Dd$ctrl[[n]]; colnames(z) <- paste0(n, "__c", seq_len(ncol(z))); z })))
    cl <- b[[A$cell]]; list(X = X[cl, , drop = FALSE], cell = cl, idx = which(cl), tot = colSums(X[cl, , drop = FALSE]), progs = g) })   # bins of the kind only; outside = all - inside
  stat_of <- function(XA, inK, rs = NULL) {   # inK: inside the niche (logical over bins); log2 adj per programme
    SK <- colSums(XA$X[inK[XA$idx], , drop = FALSE]); SR <- XA$tot - SK
    sapply(XA$progs, function(g) { cc <- grep(paste0("^", g, "__c"), names(SK)); if (SK[g] < MIN_READS) return(NA_real_)
      log2((SK[g] / SR[g]) / median(SK[cc] / SR[cc])) }) }
  reads_of <- function(XA, inK) sapply(XA$progs, function(g) sum(XA$X[inK[XA$idx], g]))
  gxy <- cbind(grid$c * 16, grid$r * 16); gkey <- key(grid$r, grid$c); bkey <- key(b$r, b$c); tis <- bkey
  cand <- which(!is.na(b$domain))
  # -- every domain (descriptive)
  for (dm in sort(unique(na.omit(b$domain)))) { inK <- b$domain %in% dm
    for (a in names(ANAL)) dom_all[[length(dom_all) + 1]] <- data.table(sample = s, domain = dm, analysis = a, program = Xa[[a]]$progs,
      n_cell_bins = sum(inK & Xa[[a]]$cell), reads = reads_of(Xa[[a]], inK), log2_adj = stat_of(Xa[[a]], inK)) }
  # -- every niche (tested)
  for (i in which(NICHE$sample == s)) {
    nn <- NICHE[i]; inm <- b$domain %in% nn$dom[[1]]
    mk0 <- bkey[inm]; mxy <- cbind(b$x[inm], b$y[inm]); c0 <- colMeans(mxy); R0 <- max(sqrt(rowSums(sweep(mxy, 2, c0)^2))) + 32
    T_obs <- unlist(lapply(names(ANAL), function(a) stat_of(Xa[[a]], inm)))
    one_perm <- function(i) {
      for (try in 1:200) {
        th <- runif(1, 0, 2 * pi); j <- sample(cand, 1); nc <- c(b$x[j], b$y[j])
        near <- which(abs(gxy[, 1] - nc[1]) <= R0 & abs(gxy[, 2] - nc[2]) <= R0)
        dx <- gxy[near, 1] - nc[1]; dy <- gxy[near, 2] - nc[2]
        ox <- cos(-th) * dx - sin(-th) * dy + c0[1]; oy <- sin(-th) * dx + cos(-th) * dy + c0[2]
        hit <- gkey[near][key(round(oy / 16), round(ox / 16)) %in% mk0]
        if (!length(hit) || mean(hit %in% tis) < 0.8) next
        inK <- bkey %in% hit
        if (any(sapply(Xa[1:2], function(XA) sum(inK & XA$cell)) < MIN_IN)) next
        return(unlist(lapply(names(ANAL), function(a) stat_of(Xa[[a]], inK))))
      }
      rep(NA_real_, length(T_obs))
    }
    t0 <- Sys.time()
    PM <- do.call(rbind, mclapply(seq_len(N_PERM), function(k) { set.seed(1e5 + k); one_perm(k) }, mc.cores = NCORES))
    # block bootstrap
    blk <- paste(b$r %/% BLOCK, b$c %/% BLOCK); ub <- unique(blk)
    BS <- lapply(names(ANAL), function(a) { XA <- Xa[[a]]; cl <- XA$cell
      k <- inm[XA$idx]; bb <- blk[XA$idx]
      list(K = rowsum(XA$X[k, , drop = FALSE], bb[k]), R = rowsum(XA$X[!k, , drop = FALSE], bb[!k]), progs = XA$progs) })
    BT <- do.call(rbind, mclapply(seq_len(N_BOOT), function(k) { set.seed(2e5 + k); w <- table(factor(sample(ub, length(ub), TRUE), ub))
      unlist(lapply(BS, function(z) { SK <- colSums(z$K * as.vector(w[rownames(z$K)])); SR <- colSums(z$R * as.vector(w[rownames(z$R)]))
        sapply(z$progs, function(g) { cc <- grep(paste0("^", g, "__c"), names(SK)); log2((SK[g] / SR[g]) / median(SK[cc] / SR[cc])) }) })) }, mc.cores = NCORES))
    an <- rep(names(ANAL), sapply(ANAL, function(A) length(A$progs)))
    res <- data.table(sample = s, response = RESP[[s]], role = nn$role, niche = nn$niche, analysis = an, program = unlist(lapply(ANAL, `[[`, "progs")),
      n_cell_bins_in = unlist(lapply(names(ANAL), function(a) rep(sum(inm & Xa[[a]]$cell), length(ANAL[[a]]$progs)))),
      reads_in = unlist(lapply(names(ANAL), function(a) reads_of(Xa[[a]], inm))), log2_adj = T_obs,
      boot_lo = apply(BT, 2, quantile, 0.025, na.rm = TRUE), boot_hi = apply(BT, 2, quantile, 0.975, na.rm = TRUE), n_perm = colSums(is.finite(PM)),
      p_perm = sapply(seq_along(T_obs), function(j) { v <- PM[, j]; v <- v[is.finite(v)]; if (!is.finite(T_obs[j]) || length(v) < 100) NA else (1 + sum(abs(v - mean(v)) >= abs(T_obs[j] - mean(v)))) / (length(v) + 1) }))
    res[!is.finite(log2_adj), `:=`(boot_lo = NA, boot_hi = NA)]
    out_all[[length(out_all) + 1]] <- res
    ts(s, nn$niche, nn$role, "| bins:", sum(inm), "| perm", round(difftime(Sys.time(), t0, units = "mins"), 1), "min | accepted:", sum(complete.cases(PM[, 1:2]) | rowSums(is.finite(PM)) > 0))
  }
  rm(Dd, Xa); invisible(gc())
}
R <- rbindlist(out_all); R[, p_BH := p.adjust(p_perm, "BH"), by = .(sample, analysis)]
fwrite(R, file.path(RES, "01_niche_programs.csv")); fwrite(rbindlist(dom_all), file.path(RES, "01_domain_programs.csv"))
print(R[analysis != "B_plasma" & !grepl("^g_", program), .(sample, niche, role, analysis, program, reads_in, adj = round(2^log2_adj, 2), p = signif(p_perm, 2), q = signif(p_BH, 2))])
