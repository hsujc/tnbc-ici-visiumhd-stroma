#!/usr/bin/env Rscript
# Within-specimen region comparison around each focal unit (conclusions apply to that specimen only).
#   Tumour mask (non-pCR): 16 um bins inside 48 um CNV tumour tiles, minus bins whose BANKSY category is non-tumour
#     (normal epithelium, immune, stroma, vessel, adipose, nerve); 8-connected components >= MIN_COMP bins kept,
#     enclosed holes < MAX_HOLE bins filled. Regression-bed mask (pCR): BANKSY domains of the unit.
#   Distance: bin centre to the nearest bin centre on the other side - 8 um (16 um grid); negative inside the mask.
#     Off-tissue grid points count as outside.
#   Regions: core (> 50 um inside), inner_edge (0-50 inside), out_0_50, out_50_100, out_100_200, out_200_500, distal (> 500).
#     P3: distal must also be > 500 um from the other nest. Outside the mask only stromal bins (BANKSY category Stroma,
#     Immune, Tumor_interface, Treatment_response) are used; normal lobules form normal_epi; adipose, vessel, nerve excluded.
#     Inside the mask all bins are used (low-UMI bins included; pseudobulk is UMI-weighted).
#   Score: region pseudobulk. adj = [region counts / whole-section counts] / median_k[same ratio for control set k];
#     whole section = all BANKSY-evaluated, non-adipose bins.
#   Statistics (differences of log2 adj): S_margin = band (0-100 um outside, stromal side) - distal; S_core = core - band;
#     S_slope = slope over the 5 outside rings; S_bed = whole mask - distal; S_bed_normal = whole mask - normal_epi.
#   Test: random rotation + translation of the mask (shape and spatial autocorrelation kept), accepted when >= 80% falls
#     on tissue, N_PERM times; two-sided empirical p; BH within unit (in the figure script).
#   CI: 256 um block bootstrap (N_BOOT), regions fixed.
#   Usage: Rscript 08_regions_permutation.R [unit ...]   (default: all units in R/spatial_common.R)
#   Output: 02_<unit>_regions.rds
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(FNN); library(igraph); library(parallel) })
source("R/spatial_common.R")
set.seed(20261027)
RES <- IMMUNE_DIR
RUN_UNITS <- { a <- commandArgs(TRUE); if (length(a)) a else names(UNITS) }
N_PERM <- as.integer(Sys.getenv("N_PERM", 2000)); N_BOOT <- as.integer(Sys.getenv("N_BOOT", 1000)); NCORES <- 4; MIN_COMP <- 20; MAX_HOLE <- 50; BLOCK <- 16   # 16 bins of 16 um = 256 um
STROMAL <- c("Stroma", "Immune", "Tumor_interface", "Treatment_response"); NONTUM <- c("Epithelium_normal", "Immune", "Stroma", "Vascular", "Adipose", "Nerve")
RINGS <- c("core", "inner_edge", "out_0_50", "out_50_100", "out_100_200", "out_200_500", "distal")
key <- function(r, c) r * 100000L + c

clean_mask <- function(m_rc, grid_rc) {   # m_rc: (r, c) of mask bins; returns the cleaned (r, c)
  k <- key(m_rc$r, m_rc$c)
  comp_of <- function(rr, cc) {   # 8-connected components
    kk <- key(rr, cc); e <- rbindlist(lapply(list(c(0, 1), c(1, -1), c(1, 0), c(1, 1)), function(d) { j <- match(key(rr + d[1], cc + d[2]), kk); data.table(a = which(!is.na(j)), b = j[!is.na(j)]) }))
    components(graph_from_data_frame(e, directed = FALSE, vertices = data.frame(v = seq_along(kk))))$membership }
  mb <- comp_of(m_rc$r, m_rc$c); keep <- mb %in% which(tabulate(mb) >= MIN_COMP); m_rc <- m_rc[keep]
  # holes: components of non-mask grid points that do not touch the grid border and are < MAX_HOLE
  g <- grid_rc[!key(r, c) %in% key(m_rc$r, m_rc$c)]
  gb <- comp_of(g$r, g$c); edge <- unique(gb[g$r %in% range(grid_rc$r) | g$c %in% range(grid_rc$c)])
  hole <- !(gb %in% edge) & tabulate(gb)[gb] < MAX_HOLE
  rbind(m_rc, g[hole, .(r, c)])
}

for (u in RUN_UNITS) {
  U <- UNITS[[u]]; s <- U$s; fo <- file.path(RES, paste0("02_", u, "_regions.rds"))
  D <- readRDS(file.path(RES, paste0(s, "_bins16.rds"))); b <- copy(D$bins); grid <- D$grid
  # -- mask
  if (U$type == "pCR") m0 <- b[domain %in% U$domains, .(r, c)] else {
    tum <- b$CNV_tumor
    if (!is.null(U$clone)) {   # named clone; Tumor_filled tiles go to the nearest clone
      cl <- b$CNV_clone; f <- which(cl == "Tumor_filled"); k2 <- which(cl %in% c(U$clone, U$other))
      if (length(f)) cl[f] <- cl[k2][get.knnx(cbind(b$x[k2], b$y[k2]), cbind(b$x[f], b$y[f]), k = 1)$nn.index[, 1]]
      tum <- cl == U$clone; b[, other := cl == U$other]
    }
    m0 <- b[tum & !(category %in% NONTUM), .(r, c)]
  }
  if (is.null(b$other)) b[, other := FALSE]
  mask <- clean_mask(m0, grid[, .(r, c)])
  tissue <- b$barcode   # filtered matrix = bins on tissue
  b[, in_mask := key(r, c) %in% key(mask$r, mask$c)]
  # -- eligible bins and fixed categories
  b[, eval_cat := fifelse(is.na(category), "lowUMI", category)]
  b[, incl_out := eval_cat %in% STROMAL & !other]; b[, normal := eval_cat == "Epithelium_normal" & !other]
  b[, incl_in := eval_cat != "Adipose" & !other]; b[, ref := !is.na(category) & category != "Adipose"]
  X <- cbind(nUMI = b$nUMI, D$sig, do.call(cbind, lapply(names(D$ctrl), function(n) { z <- D$ctrl[[n]]; colnames(z) <- paste0(n, "__c", seq_len(ncol(z))); z })))
  ref_sum <- colSums(X[b$ref, , drop = FALSE])
  d_other <- if (any(b$other)) get.knnx(cbind(b$x[b$other], b$y[b$other]), cbind(b$x, b$y), k = 1)$nn.dist[, 1] - 8 else rep(Inf, nrow(b))
  gxy <- cbind(grid$c * 16, grid$r * 16); gkey <- key(grid$r, grid$c); bkey <- key(b$r, b$c)
  # -- label regions for a mask (logical over bins; outside-mask grid points taken from the full grid)
  label_regions <- function(inm) {
    mk <- bkey[inm]; mxy <- cbind(b$x[inm], b$y[inm])
    d <- rep(NA_real_, nrow(b))
    oo <- which(!inm); d[oo] <- get.knnx(mxy, cbind(b$x[oo], b$y[oo]), k = 1)$nn.dist[, 1] - 8
    nonm <- !(gkey %in% mk) | gkey %in% bkey[b$other]   # grid points outside the mask (including off-tissue and the other nest)
    d[inm] <- -(get.knnx(gxy[nonm, , drop = FALSE], mxy, k = 1)$nn.dist[, 1] - 8)
    reg <- rep(NA_character_, nrow(b))
    reg[inm & b$incl_in] <- ifelse(d[inm & b$incl_in] <= -50, "core", "inner_edge")
    o <- !inm & b$incl_out
    reg[o] <- as.character(cut(d[o], c(-Inf, 50, 100, 200, 500, Inf), labels = RINGS[3:7]))
    reg[reg %in% "distal" & d_other <= 500] <- NA
    reg[!inm & b$normal] <- "normal_epi"
    list(reg = reg, d = d)
  }
  stats_of <- function(S, rs = ref_sum) {   # S: region x column count sums (row names = regions)
    sigs <- colnames(D$sig); out <- list()
    adj <- sapply(sigs, function(g) { cc <- grep(paste0("^", g, "__c"), colnames(S)); r1 <- S[, g] / rs[g]
      rc <- sweep(S[, cc, drop = FALSE], 2, rs[cc], "/"); r1 / apply(rc, 1, median) })
    if (is.null(dim(adj))) adj <- matrix(adj, nrow = 1, dimnames = list(rownames(S), sigs))
    la <- log2(adj); g <- function(r) if (r %in% rownames(la)) la[r, ] else rep(NA, length(sigs))
    band <- { rr <- intersect(c("out_0_50", "out_50_100"), rownames(S)); Sb <- colSums(S[rr, , drop = FALSE])
      sapply(sigs, function(x) { cc <- grep(paste0("^", x, "__c"), names(Sb)); log2((Sb[x] / rs[x]) / median(Sb[cc] / rs[cc])) }) }
    bed <- { rr <- intersect(c("core", "inner_edge"), rownames(S)); Sb <- colSums(S[rr, , drop = FALSE])
      sapply(sigs, function(x) { cc <- grep(paste0("^", x, "__c"), names(Sb)); log2((Sb[x] / rs[x]) / median(Sb[cc] / rs[cc])) }) }
    ring_out <- RINGS[3:7]; L <- sapply(ring_out, g); L <- matrix(L, nrow = length(sigs), dimnames = list(sigs, ring_out))
    slope <- apply(L, 1, function(v) { ok <- is.finite(v); if (sum(ok) < 3) NA else coef(lm(v[ok] ~ seq_along(v)[ok]))[2] })
    band <- setNames(as.vector(band), sigs); bed <- setNames(as.vector(bed), sigs)   # sapply would stack names as "x.x"
    rbind(S_margin = band - g("distal"), S_core = g("core") - band, S_slope = slope, S_bed = bed - g("distal"), S_bed_normal = bed - g("normal_epi"))
  }
  sum_by <- function(reg) { k <- !is.na(reg); rowsum(X[k, , drop = FALSE], reg[k]) }
  obs <- label_regions(b$in_mask); b[, `:=`(region = obs$reg, dist = obs$d)]
  S_obs <- sum_by(obs$reg); T_obs <- stats_of(S_obs)
  # region summary
  sigs <- colnames(D$sig)
  reg_tab <- rbindlist(lapply(intersect(c(RINGS, "normal_epi"), rownames(S_obs)), function(r) { v <- S_obs[r, ]
    rbindlist(lapply(sigs, function(x) { cc <- grep(paste0("^", x, "__c"), names(v))
      data.table(unit = u, region = r, n_bins = sum(obs$reg == r, na.rm = TRUE), UMI = v[["nUMI"]], signature = x, counts = v[[x]],
                 cpm = 1e6 * v[[x]] / v[["nUMI"]], rel = (v[[x]] / ref_sum[x]) / (v[["nUMI"]] / ref_sum["nUMI"]),
                 adj = (v[[x]] / ref_sum[x]) / median(v[cc] / ref_sum[cc])) })) }))
  reg_tab[, T_NK_weight := sapply(region, function(r) mean(b$RCTD_T_NK[b$region %in% r], na.rm = TRUE))]
  # -- permutation: random rotation + translation of the mask (inverse mapping: rotate each grid point back and test membership in the original mask)
  mxy0 <- cbind(b$x[b$in_mask], b$y[b$in_mask]); c0 <- colMeans(mxy0); mk0 <- key(mask$r, mask$c)
  cand <- which(b$ref); tis_key <- bkey
  one_perm <- function(i) {
    for (try in 1:200) {
      th <- runif(1, 0, 2 * pi); nc <- c(b$x[j <- sample(cand, 1)], b$y[j])   # random angle; new centre = a random tissue bin
      dx <- gxy[, 1] - nc[1]; dy <- gxy[, 2] - nc[2]
      ox <- cos(-th) * dx - sin(-th) * dy + c0[1]; oy <- sin(-th) * dx + cos(-th) * dy + c0[2]
      hit <- key(round(oy / 16), round(ox / 16)) %in% mk0
      if (!any(hit)) next
      on_t <- gkey[hit] %in% tis_key
      if (mean(on_t) < 0.8) next
      inm <- bkey %in% gkey[hit] & !b$other
      if (sum(inm) < MIN_COMP) next
      lr <- label_regions(inm); return(as.vector(stats_of(sum_by(lr$reg))))
    }
    rep(NA_real_, length(T_obs))
  }
  t0 <- Sys.time()
  if (Sys.getenv("DEBUG") == "1") print(try(one_perm(1)))
  PM <- do.call(rbind, mclapply(seq_len(N_PERM), function(i) { set.seed(1e5 + i); one_perm(i) }, mc.cores = NCORES))
  cat(u, "permutation:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min | failed:", sum(!complete.cases(PM[, 1:2])), "\n")
  # -- block bootstrap (regions fixed)
  blk <- paste(b$r %/% BLOCK, b$c %/% BLOCK); k <- !is.na(b$region)
  BR <- lapply(c(RINGS, "normal_epi"), function(r) { i <- which(b$region == r); if (!length(i)) return(NULL); rowsum(X[i, , drop = FALSE], blk[i]) }); names(BR) <- c(RINGS, "normal_epi")
  BR <- BR[!sapply(BR, is.null)]; Bref <- rowsum(X[b$ref, , drop = FALSE], blk[b$ref])
  ub <- unique(c(unlist(lapply(BR, rownames)), rownames(Bref)))
  BT <- do.call(rbind, mclapply(seq_len(N_BOOT), function(i) { set.seed(2e5 + i); w <- table(factor(sample(ub, length(ub), TRUE), ub))
    S <- do.call(rbind, lapply(BR, function(M) colSums(M * as.vector(w[rownames(M)]))))
    rs <- colSums(Bref * as.vector(w[rownames(Bref)])); as.vector(stats_of(S, rs)) }, mc.cores = NCORES))
  nm <- as.vector(outer(rownames(T_obs), colnames(T_obs), paste, sep = "|"))
  res <- data.table(unit = u, sample = s, type = U$type, stat = sub("\\|.*", "", nm), signature = sub(".*\\|", "", nm), obs = as.vector(T_obs),
    boot_lo = apply(BT, 2, quantile, 0.025, na.rm = TRUE), boot_hi = apply(BT, 2, quantile, 0.975, na.rm = TRUE),
    perm_mean = colMeans(PM, na.rm = TRUE), n_perm = colSums(is.finite(PM)),
    p_perm = sapply(seq_along(T_obs), function(j) { v <- PM[, j]; v <- v[is.finite(v)]; if (!is.finite(T_obs[j]) || !length(v)) NA else (1 + sum(abs(v - mean(v)) >= abs(T_obs[j] - mean(v)))) / (length(v) + 1) }))
  # bootstrap CI of each ring (for the gradient plots)
  ring_boot <- do.call(rbind, mclapply(seq_len(N_BOOT), function(i) { set.seed(3e5 + i); w <- table(factor(sample(ub, length(ub), TRUE), ub))
    rs <- colSums(Bref * as.vector(w[rownames(Bref)]))
    as.vector(sapply(names(BR), function(r) { v <- colSums(BR[[r]] * as.vector(w[rownames(BR[[r]])]))
      sapply(sigs, function(x) { cc <- grep(paste0("^", x, "__c"), names(v)); log2((v[[x]] / rs[x]) / median(v[cc] / rs[cc])) }) })) }, mc.cores = NCORES))
  rb <- data.table(region = rep(names(BR), each = length(sigs)), signature = rep(sigs, length(BR)),
    lo = apply(ring_boot, 2, quantile, 0.025, na.rm = TRUE), hi = apply(ring_boot, 2, quantile, 0.975, na.rm = TRUE))
  saveRDS(list(unit = u, U = U, bins = b[, .(barcode, r, c, x, y, nUMI, region, dist, in_mask, category, domain)], mask = mask, regions = reg_tab,
               stats = res, perm = PM, boot = BT, ring_ci = rb), fo)
  cat(u, "done | mask bins:", sum(b$in_mask), "\n"); rm(D, X, PM, BT); invisible(gc())
}
