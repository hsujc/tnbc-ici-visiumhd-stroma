#!/usr/bin/env Rscript
# Tumour regions from inferCNV (48 um tiles) and the CNV-adjusted 8 um bin labels.
#   1) arm-level mean CNV (x - 1) per tile, smoothed over the 3 x 3 tile neighbourhood
#   2) k-means (k = 4) on the first 10 PCs; the cluster whose arm profile is closest to the external normal
#      breast epithelium (HBCA) is the section baseline
#   3) clusters with any arm differing from baseline by |delta| >= 0.02 are tumour clones (Tumor_<arm events>)
#   4) tumour components < 10 tiles are reset to background; background holes < 10 tiles fully surrounded by
#      tumour tiles (all 8 neighbours present) are filled
#   CNV-adjusted L1 (Breast_L1_CNVadj) of each 8 um bin:
#     - inside a CNV tumour tile and RCTD epithelial weight >= 0.3 -> Malignant (whatever the RCTD top label)
#     - outside CNV tumour tiles and RCTD L1 Malignant           -> Epithelial_uncertain
#     - otherwise the RCTD L1 (L2 call mapped to its L1 parent)
#   Usage: Rscript 03_tumor_regions.R [specimen ...]
#   Output: <specimen>_tumor_tiles48.csv, loupe/<specimen>_bin8um_BreastRef_v1.2_RCTD_loupe.csv,
#           05_cnv_cluster_summary.csv, bins8um_composition.csv
suppressPackageStartupMessages({ library(data.table); library(RANN); library(igraph) })
source("R/spatial_common.R"); source("R/rctd_reference.R")
RES <- ANN_DIR
SAMPLES <- samples_from_args()
K <- 4; DELTA_THR <- 0.02; MIN_NEST <- 10; TILE <- 6; EPI_BIN_THR <- 0.3
events <- function(m, thr = DELTA_THR) { o <- order(-abs(m)); o <- o[abs(m[o]) >= thr]
  if (!length(o)) return(""); paste0(names(m)[o[1:min(3, length(o))]], ifelse(m[o[1:min(3, length(o))]] > 0, "+", "-"), collapse = "") }
comp_fix <- function(td, flag, size) {   # flip small connected components
  idx <- which(flag); if (!length(idx)) return(flag)
  e <- nn2(td[idx, c("tr", "tc")], k = min(9, length(idx)), searchtype = "radius", radius = 1.5)$nn.idx
  el <- do.call(rbind, lapply(seq_len(nrow(e)), function(i) { j <- e[i, e[i, ] > 0]; cbind(i, j) }))
  g <- igraph::simplify(igraph::graph_from_edgelist(el, directed = FALSE)); g <- igraph::add_vertices(g, max(0, length(idx) - igraph::vcount(g)))
  cm <- igraph::components(g); small <- cm$membership %in% which(cm$csize < size); flag[idx[small]] <- FALSE; flag
}
# Fill a background component < size only if every 8-neighbour tile exists and is tumour
# (breast sections have large adipose areas and sparse tiles; isolated background tiles must not be filled)
fill_holes <- function(td, tum, size) {
  key <- paste(td$tr, td$tc); idx <- which(!tum); if (!length(idx)) return(tum)
  e <- nn2(td[idx, c("tr", "tc")], k = min(9, length(idx)), searchtype = "radius", radius = 1.5)$nn.idx
  el <- do.call(rbind, lapply(seq_len(nrow(e)), function(i) { j <- e[i, e[i, ] > 0]; cbind(i, j) }))
  g <- igraph::simplify(igraph::graph_from_edgelist(el, directed = FALSE)); g <- igraph::add_vertices(g, max(0, length(idx) - igraph::vcount(g)))
  cm <- igraph::components(g)
  for (k in which(cm$csize < size)) {
    mem <- idx[cm$membership == k]
    nbk <- unique(unlist(lapply(mem, function(i) paste(td$tr[i] + rep(-1:1, 3), td$tc[i] + rep(-1:1, each = 3)))))
    nbk <- setdiff(nbk, key[mem]); j <- match(nbk, key)
    if (all(!is.na(j)) && all(tum[j])) tum[mem] <- TRUE
  }
  tum
}
summ <- list(); comp <- list()
for (s in SAMPLES) {
  td <- fread(file.path(RES, paste0(s, "_cnv_tiles48.csv"))); ar <- readRDS(file.path(RES, paste0(s, "_cnv_arm.rds")))
  a <- ar$arm; td <- td[tile %in% colnames(a)]
  A <- t(a[, td$tile]); keep_arm <- apply(A, 2, sd) > 0; A <- A[, keep_arm]
  ext <- ar$groups$V1[grepl("^ref_HBCA", ar$groups$V2)]; ext_prof <- rowMeans(a[keep_arm, ext, drop = FALSE])
  nb <- nn2(td[, .(tr, tc)], k = 9)$nn.idx
  As <- t(apply(nb, 1, function(i) colMeans(A[i, , drop = FALSE])))
  set.seed(20261019); km <- kmeans(prcomp(As, rank. = 10)$x, K, nstart = 50); td$cnv_cluster <- km$cluster
  cm <- t(sapply(1:K, function(k) colMeans(A[td$cnv_cluster == k, , drop = FALSE])))
  rms_ext <- sqrt(rowMeans(sweep(cm, 2, ext_prof)^2)); base <- which.min(rms_ext)
  delta <- sweep(cm, 2, cm[base, ]); ev <- apply(delta, 1, events); tum_cl <- which(nchar(ev) > 0 & seq_len(K) != base)
  lab <- ifelse(seq_len(K) %in% tum_cl, paste0("Tumor_", ev), "Background")
  td$tumor <- td$cnv_cluster %in% tum_cl
  td$tumor <- comp_fix(td, td$tumor, MIN_NEST); td$tumor <- fill_holes(td, td$tumor, MIN_NEST)
  td$clone <- ifelse(td$tumor, lab[td$cnv_cluster], "Background"); td$clone[td$tumor & td$clone == "Background"] <- "Tumor_filled"
  td$rel_cnv <- sqrt(rowMeans(sweep(As, 2, cm[base, ])^2))
  ti <- which(td$tumor); ni <- which(!td$tumor)
  d_t <- if (length(ti)) nn2(td[ti, .(tr, tc)], td[, .(tr, tc)], k = 1)$nn.dists[, 1] else rep(Inf, nrow(td))
  d_n <- if (length(ni)) nn2(td[ni, .(tr, tc)], td[, .(tr, tc)], k = 1)$nn.dists[, 1] else rep(Inf, nrow(td))
  td$region <- fcase(td$tumor & d_n > 2, "Tumor_core", td$tumor, "Tumor_edge", !td$tumor & d_t <= 2, "Peritumor", default = "Background")
  fwrite(td, file.path(RES, paste0(s, "_tumor_tiles48.csv")))
  pr <- data.table(sample = s, cluster = 1:K, n_tiles = as.vector(table(factor(td$cnv_cluster, 1:K))), is_baseline = 1:K == base, label = lab, events_vs_baseline = ev,
                   rms_vs_HBCA = round(rms_ext, 4), mean_epi_weight = round(as.vector(tapply(td$epi_weight, factor(td$cnv_cluster, 1:K), mean)), 3),
                   mean_malignant_weight = round(as.vector(tapply(td$malignant_weight, factor(td$cnv_cluster, 1:K), mean)), 3), round(delta, 3))
  summ[[s]] <- pr; ts(s); print(pr[, 1:9]); print(table(td$clone)); print(table(td$region))

  # 8 um bins: RCTD labels + epithelial weight + CNV -> per-bin label table
  b <- fread(file.path(RES, sprintf("%s_bins8um_rctd_L2.csv", s))); l2 <- lab_of(b)
  l1 <- ref_l1_from_l2(l2, REF_DIR); l1[l2 %in% c("Low_UMI", "Unassigned")] <- l2[l2 %in% c("Low_UMI", "Unassigned")]
  a1 <- fread(file.path(RES, sprintf("%s_bins8um_rctd_L1.csv", s)))[match(b$Barcode, Barcode)]
  w <- as.matrix(readRDS(file.path(RES, sprintf("%s_bins8um_rctd_L2.rds", s)))$weights); w <- w / rowSums(w)
  epiw <- rowSums(w[, intersect(EPI, colnames(w)), drop = FALSE])[b$Barcode]; malw <- w[, "Malignant"][b$Barcode]
  b2t <- readRDS(file.path(RES, paste0(s, "_bin2tile48.rds")))[b$Barcode]; i <- match(b2t, td$tile)
  tum <- !is.na(i) & td$tumor[i]
  adj <- l1; adj[tum & !is.na(epiw) & epiw >= EPI_BIN_THR] <- "Malignant"; adj[!tum & l1 == "Malignant"] <- "Epithelial_uncertain"
  lo <- data.table(Barcode = b$Barcode, Breast_L1_CNVadj = adj, Breast_L1 = l1, Breast_L2 = l2, Breast_L1_direct = lab_of(a1), Breast_RCTD_class = b$spot_class,
                   Breast_epi_weight = round(epiw, 3), Breast_malignant_weight = round(malw, 3),
                   CNV_tumor = ifelse(is.na(i), "Not_tested", ifelse(td$tumor[i], "Tumor", "Background")), CNV_clone = ifelse(is.na(i), "Not_tested", td$clone[i]),
                   CNV_region = ifelse(is.na(i), "Not_tested", td$region[i]),
                   UMI_bin = as.character(cut(b$nUMI, c(-Inf, 19, 49, 199, Inf), labels = c("<20", "20-49", "50-199", ">=200"))))
  fwrite(lo, file.path(LOUPE_DIR, sprintf("%s_bin8um_BreastRef_v1.2_RCTD_loupe.csv", s)), na = "")
  for (lv in c("Breast_L1_CNVadj", "Breast_L1", "Breast_L2", "Breast_L1_direct"))
    comp[[length(comp) + 1]] <- lo[, .N, by = .(label = get(lv))][, `:=`(sample = s, level = lv, pct_all = round(100 * N / sum(N), 2),
      pct_assigned = ifelse(label %in% c("Low_UMI", "Unassigned"), NA, round(100 * N / sum(N[!label %in% c("Low_UMI", "Unassigned")]), 2)))]
  cat("Breast_L1_CNVadj:\n"); print(table(lo$Breast_L1_CNVadj))
  rm(b, w, lo); invisible(gc())
}
keep_others <- function(new, f) if (file.exists(f)) rbind(fread(f)[!sample %in% SAMPLES], new, fill = TRUE) else new   # specimens run in another batch
f1 <- file.path(RES, "05_cnv_cluster_summary.csv"); fwrite(keep_others(rbindlist(summ, fill = TRUE), f1), f1)
C <- rbindlist(comp); setcolorder(C, c("sample", "level", "label", "N", "pct_all", "pct_assigned"))
f2 <- file.path(RES, "bins8um_composition.csv"); C <- keep_others(C, f2); setorder(C, sample, level, -N); fwrite(C, f2)
