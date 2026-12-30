#!/usr/bin/env Rscript
# 48 um tiles (3 x 3 bins of 16 um): TLS-like aggregates, immune-aggregate tiles and tile-level relative scores.
#   rel = programme fraction of the tile / whole-section fraction (within specimen; whole section = tissue tiles)
#   Tissue tile: >= 5 bins of 16 um on tissue, tile UMI >= 100, dominant BANKSY category not adipose
#   TLS candidate tile: B_cell and T_cell counts >= 3 each, rel >= 3 each, and CXCL13 + CCL19 + CCL21 >= 1;
#     >= 2 8-connected candidate tiles = one TLS-like aggregate
#   Immune-aggregate tile: T_cell + B_cell counts >= 5 and rel >= 2 (fixed relative threshold, not a percentile)
#   Co-expression test: random shifts of the B layer against the T / chemokine layers (>= 5 tiles, 1,000 shifts)
#   The tile table (03_tiles48.rds) defines the lymphoid immune-aggregate compartment of the pseudobulk analysis
#   and the 48 um tiles of the co-localisation / ligand-receptor analyses.
#   Usage: Rscript 09_tiles48.R <specimen ...>   (seed set once; specimens processed in the order given)
#   Output: 03_tiles48.rds, 03_tls_aggregates.csv, 03_tls_summary.csv (rows of other specimens kept)
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(Seurat); library(igraph) })
source("R/spatial_common.R")
set.seed(20261027)
RES <- IMMUNE_DIR
SAMPLES <- samples_from_args(); MIN_TILE_UMI <- 100; N_SHIFT <- 1000
GENES <- c("CXCL13", "CCL19", "CCL21", "LAMP3")
key <- function(r, c) r * 100000L + c
comp8 <- function(r, c) { k <- key(r, c); e <- rbindlist(lapply(list(c(0, 1), c(1, -1), c(1, 0), c(1, 1)), function(d) { j <- match(key(r + d[1], c + d[2]), k); data.table(a = which(!is.na(j)), b = j[!is.na(j)]) }))
  components(graph_from_data_frame(e, directed = FALSE, vertices = data.frame(v = seq_along(k))))$membership }
all_tiles <- list(); tls_all <- list(); test_all <- list()
for (s in SAMPLES) {
  D <- readRDS(file.path(RES, paste0(s, "_bins16.rds"))); b <- D$bins
  m <- Read10X_h5(sr_outs(s, "binned_outputs/square_016um/filtered_feature_bc_matrix.h5"))[GENES, b$barcode]
  X <- cbind(nUMI = b$nUMI, D$sig, t(as.matrix(m)))
  # distance to the tumour / regression bed (P3: nearer of the two nests)
  units <- MAIN_UNITS[sapply(UNITS[MAIN_UNITS], `[[`, "s") == s]
  dd <- do.call(pmin, lapply(units, function(u) { z <- readRDS(file.path(RES, paste0("02_", u, "_regions.rds")))$bins; z$dist[match(b$barcode, z$barcode)] }))
  b[, `:=`(tr = r %/% 3, tc = c %/% 3, dist = dd)]
  tt <- b[, .(n_bins = .N, cat = { z <- category[!is.na(category)]; if (length(z)) names(which.max(table(z))) else "lowUMI" }, dist = min(dist), x = mean(x), y = mean(y)), by = .(tr, tc)]
  S <- rowsum(X, paste(b$tr, b$tc)); tt <- cbind(tt, as.data.table(S[paste(tt$tr, tt$tc), ]))
  tt[, tissue := n_bins >= 5 & nUMI >= MIN_TILE_UMI & cat != "Adipose"]
  tot <- tt[tissue == TRUE, lapply(.SD, sum), .SDcols = c("nUMI", colnames(D$sig))]
  for (g in colnames(D$sig)) tt[, paste0("rel_", g) := (get(g) / nUMI) / (tot[[g]] / tot$nUMI)]
  tt[, lymph := T_cell + B_cell]; tt[, rel_lymph := (lymph / nUMI) / ((tot$T_cell + tot$B_cell) / tot$nUMI)]
  tt[, chemo := CXCL13 + CCL19 + CCL21]
  tt[, B_hi := tissue & B_cell >= 3 & rel_B_cell >= 3]; tt[, T_hi := tissue & T_cell >= 3 & rel_T_cell >= 3]
  tt[, tls_tile := B_hi & T_hi & chemo >= 1]
  tt[, immune_agg := tissue & lymph >= 5 & rel_lymph >= 2]
  # TLS-like aggregates
  tt[, tls_id := NA_integer_]; k <- which(tt$tls_tile)
  if (length(k) >= 2) { cm <- comp8(tt$tr[k], tt$tc[k]); ok <- cm %in% which(tabulate(cm) >= 2); tt$tls_id[k[ok]] <- match(cm[ok], unique(cm[ok])) }
  tls <- if (!any(!is.na(tt$tls_id))) data.table(tls_id = integer(), n_tiles = integer(), area_mm2 = numeric(), min_dist_um = numeric(), cat = character(), x = numeric(), y = numeric()) else
    tt[!is.na(tls_id), .(n_tiles = .N, area_mm2 = .N * 0.048^2, B = sum(B_cell), T = sum(T_cell), CXCL13 = sum(CXCL13), CCL19 = sum(CCL19), CCL21 = sum(CCL21), LAMP3 = sum(LAMP3),
                          frac_CXCL13 = mean(CXCL13 > 0), frac_CCL19_21 = mean(CCL19 + CCL21 > 0), min_dist_um = min(dist), cat = names(which.max(table(cat))), x = mean(x), y = mean(y)), by = tls_id]
  tls[, sample := s]
  # co-expression shift test
  stat_of <- function(Bhi) { den <- sum(Bhi, na.rm = TRUE); if (!den) NA else sum(Bhi & tt$T_hi & tt$chemo >= 1, na.rm = TRUE) / den }
  obs <- stat_of(tt$B_hi); kk <- key(tt$tr, tt$tc)
  null <- replicate(N_SHIFT, { repeat { d <- sample(-60:60, 2, TRUE); if (max(abs(d)) >= 5) break }
    j <- match(key(tt$tr - d[1], tt$tc - d[2]), kk); Bs <- tt$B_hi[j]; Bs[!tt$tissue] <- NA; stat_of(Bs) })
  test_all[[s]] <- data.table(sample = s, n_tissue_tiles = sum(tt$tissue), n_B_hi = sum(tt$B_hi), n_T_hi = sum(tt$T_hi), n_tls_tiles = sum(tt$tls_tile), n_tls = nrow(tls),
    tls_area_mm2 = sum(tls$area_mm2), tissue_area_mm2 = sum(tt$tissue) * 0.048^2, immune_agg_frac = mean(tt$immune_agg[tt$tissue]),
    coexpr_obs = obs, coexpr_null_mean = mean(null, na.rm = TRUE), p_shift = (1 + sum(null >= obs, na.rm = TRUE)) / (sum(is.finite(null)) + 1))
  tt[, sample := s]; all_tiles[[s]] <- tt; tls_all[[s]] <- tls
  cat(s, "tissue tiles:", sum(tt$tissue), "| TLS-like:", nrow(tls), "| immune agg frac:", round(mean(tt$immune_agg[tt$tissue]), 3), "\n")
}
f1 <- file.path(RES, "03_tiles48.rds");        saveRDS(keep_others(rbindlist(all_tiles, fill = TRUE), f1), f1)
f2 <- file.path(RES, "03_tls_aggregates.csv"); fwrite(keep_others(rbindlist(tls_all, fill = TRUE), f2), f2)
f3 <- file.path(RES, "03_tls_summary.csv");    fwrite(keep_others(rbindlist(test_all), f3), f3)
print(rbindlist(test_all))
