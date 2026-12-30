#!/usr/bin/env Rscript
# CNV detection-limit simulation: how much does "no CNV clone" in the pCR specimens (P1 D7, P2) exclude?
#   CNV tumour tiles of P3 (48 um; clone 6p-6q+1q+ or 9q-; epithelial weight >= 0.5, UMI >= 2,000) are admixed into
#   tiles of the target section, and inferCNV plus the tumour call are rerun with settings identical to 02 / 03.
#   Admixture: target tile counts binomially thinned to (1 - f), plus a random donor tile thinned to f x target tile UMI
#     (capped at all donor counts; the achieved fraction is recorded). f = donor tumour-tile read fraction; donor tiles
#     have median epithelial weight ~0.6, so the tumour-cell read fraction is ~f x 0.6.
#   Scenarios:
#     D7   : all tiles containing >= 3 P1 D7 bins (16 um) admixed
#     patch: 3 random square patches in the target section (4x4, 7x7, 10x10 tiles = 0.037, 0.11, 0.23 mm2),
#            non-overlapping, away from D7, all tiles present
#   f = 0 (control), 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1; 3 replicates per f and clone (2 for f = 0)
#   Detected = >= 50% of the patch (or D7) tiles called tumour; the k-means stage call (before small-nest removal),
#   false-positive tiles and called arm events are also recorded.
#   Each run is appended to 06_cnv_sim_runs.csv (resumable); inferCNV scratch in sim_tmp, removed after each run.
#   Usage: Rscript 16_cnv_simulation.R <P1|P2> <D7|patch>
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(infercnv); library(SingleCellExperiment); library(data.table); library(RANN); library(igraph) })
source("R/spatial_common.R"); source("R/niche_common.R")
args <- commandArgs(TRUE); S <- args[1]; SCEN <- args[2]; stopifnot(S %in% c("P1", "P2"), SCEN %in% c("D7", "patch"))
REF <- REF_DIR; GOF <- GENE_ORDER
TILE <- 6; MIN_BIN_FRAC <- 0.5; MIN_TILE_UMI <- 500; NCORES <- N_CORES; K <- 4; DELTA_THR <- 0.02; MIN_NEST <- 10
FRACS <- c(0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1); REPS <- 3; SIZES <- c(4, 7, 10); CLONES <- c("Tumor_6p-6q+1q+", "Tumor_9q-")
TMP <- file.path(OUT, "sim_tmp", paste0(S, "_", SCEN)); dir.create(TMP, recursive = TRUE, showWarnings = FALSE)
OUTF <- file.path(RES, "06_cnv_sim_runs.csv")
# -- tiles and external reference as in 02_infercnv.R (same seed, same HBCA cells drawn)
set.seed(20261019)
bin_rc <- function(bc) { rc <- do.call(rbind, strsplit(sub("-1$", "", sub("s_008um_", "", bc)), "_")); list(r = as.integer(rc[, 1]), c = as.integer(rc[, 2])) }
tiles_of <- function(m) { rc <- bin_rc(colnames(m)); id <- sprintf("t%03d_%03d", rc$r %/% TILE, rc$c %/% TILE); f <- factor(id)
  G <- sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dims = c(length(f), nlevels(f))); cnt <- m %*% G; colnames(cnt) <- levels(f); cnt }
gof <- read.delim(GOF, header = FALSE, col.names = c("gene", "chr", "start", "end"))
cen <- c(123.4, 93.9, 90.9, 50.0, 48.8, 59.8, 60.1, 45.2, 43.0, 39.8, 53.4, 35.5, 17.7, 17.2, 19.0, 36.8, 25.1, 18.5, 26.2, 28.1, 12.0, 15.0, 60.6) * 1e6
names(cen) <- paste0("chr", c(1:22, "X")); gof <- gof[gof$chr %in% names(cen), ]; gof$arm <- paste0(sub("chr", "", gof$chr), ifelse(gof$start < cen[gof$chr], "p", "q"))
sce <- readRDS(file.path(REF, paste0(basename(normalizePath(REF)), "_counts_for_deconvolution.rds")))
pick <- unlist(lapply(c("Luminal_HR", "Luminal_secretory", "Basal_myoepithelial"), function(l) { i <- which(sce$source == "HBCA_Reed2024" & sce$label_L2 %in% l); sample(i, min(500, length(i))) }))
ext <- counts(sce)[, pick]; ext_grp <- paste0("ref_HBCA_", sce$label_L2[pick]); rm(sce); invisible(gc())
# -- target section: tiles (original tile list and obs / ref groups)
td <- fread(file.path(ANN_DIR, paste0(S, "_cnv_tiles48.csv")))
cnt0 <- tiles_of(Read10X_h5(sr_outs(S, "binned_outputs/square_008um/filtered_feature_bc_matrix.h5")))[, td$tile]
g <- Reduce(intersect, list(rownames(cnt0), rownames(ext), gof$gene)); cnt0 <- cnt0[g, ]
# -- donor: P3 tumour tiles
dn <- fread(file.path(ANN_DIR, "P3_tumor_tiles48.csv"))[clone %in% CLONES & epi_weight >= 0.5 & nUMI >= 2000]
dc <- tiles_of(Read10X_h5(sr_outs("P3", "binned_outputs/square_008um/filtered_feature_bc_matrix.h5")))[, dn$tile]
dcm <- Matrix(0, length(g), ncol(dc), sparse = TRUE, dimnames = list(g, colnames(dc))); gg <- intersect(g, rownames(dc)); dcm[gg, ] <- dc[gg, ]; dc <- dcm
ts(S, SCEN, "| tiles:", nrow(td), "| genes:", length(g), "| donor tiles:", paste(names(table(dn$clone)), table(dn$clone), collapse = ", "))
# -- patch placement
key2 <- function(r, c) r * 100000L + c; tk <- key2(td$tr, td$tc)
d7_tiles <- if (S == "P1") { b16 <- fread(file.path(BANKSY_DIR, "P1_banksy_bins16.csv.gz"), select = c("array_row", "array_col", "domain"))
  z <- b16[domain == 7, .N, by = .(tr = array_row %/% 3, tc = array_col %/% 3)][N >= 3]; which(tk %in% key2(z$tr, z$tc)) } else integer()
place_patches <- function() { used <- d7_tiles; out <- list()
  for (sz in SIZES) { for (try in 1:5000) { i <- sample(nrow(td), 1); rr <- td$tr[i] + 0:(sz - 1); cc <- td$tc[i] + 0:(sz - 1)
      j <- match(key2(rep(rr, each = sz), rep(cc, sz)), tk)
      if (anyNA(j)) next
      ring <- match(key2(rep((min(rr) - 2):(max(rr) + 2), each = sz + 4), rep((min(cc) - 2):(max(cc) + 2), sz + 4)), tk)
      if (any(na.omit(ring) %in% used)) next
      used <- c(used, j); out[[paste0("patch", sz, "x", sz)]] <- j; break } }
  out }
# -- tumour call identical to 03_tumor_regions.R
events <- function(m, thr = DELTA_THR) { o <- order(-abs(m)); o <- o[abs(m[o]) >= thr]; if (!length(o)) return("")
  paste0(names(m)[o[1:min(3, length(o))]], ifelse(m[o[1:min(3, length(o))]] > 0, "+", "-"), collapse = "") }
comp_fix <- function(td, flag, size) { idx <- which(flag); if (!length(idx)) return(flag)
  e <- nn2(td[idx, c("tr", "tc")], k = min(9, length(idx)), searchtype = "radius", radius = 1.5)$nn.idx
  el <- do.call(rbind, lapply(seq_len(nrow(e)), function(i) { j <- e[i, e[i, ] > 0]; cbind(i, j) }))
  g <- igraph::simplify(igraph::graph_from_edgelist(el, directed = FALSE)); g <- igraph::add_vertices(g, max(0, length(idx) - igraph::vcount(g)))
  cm <- igraph::components(g); small <- cm$membership %in% which(cm$csize < size); flag[idx[small]] <- FALSE; flag }
fill_holes <- function(td, tum, size) { key <- paste(td$tr, td$tc); idx <- which(!tum); if (!length(idx)) return(tum)
  e <- nn2(td[idx, c("tr", "tc")], k = min(9, length(idx)), searchtype = "radius", radius = 1.5)$nn.idx
  el <- do.call(rbind, lapply(seq_len(nrow(e)), function(i) { j <- e[i, e[i, ] > 0]; cbind(i, j) }))
  g <- igraph::simplify(igraph::graph_from_edgelist(el, directed = FALSE)); g <- igraph::add_vertices(g, max(0, length(idx) - igraph::vcount(g)))
  cm <- igraph::components(g)
  for (k in which(cm$csize < size)) { mem <- idx[cm$membership == k]
    nbk <- unique(unlist(lapply(mem, function(i) paste(td$tr[i] + rep(-1:1, 3), td$tc[i] + rep(-1:1, each = 3))))); nbk <- setdiff(nbk, key[mem]); j <- match(nbk, key)
    if (all(!is.na(j)) && all(tum[j])) tum[mem] <- TRUE }
  tum }
call_tumour <- function(x, ann, tdd) {
  arm <- gof$arm[match(rownames(x), gof$gene)]; a <- rowsum(x - 1, arm) / as.vector(table(arm)[sort(unique(arm))])
  A <- t(a[, tdd$tile]); keep <- apply(A, 2, sd) > 0; A <- A[, keep]
  ext_prof <- rowMeans(a[keep, ann$V1[grepl("^ref_HBCA", ann$V2)], drop = FALSE])
  nb <- nn2(tdd[, .(tr, tc)], k = 9)$nn.idx; As <- t(apply(nb, 1, function(i) colMeans(A[i, , drop = FALSE])))
  set.seed(20261019); km <- kmeans(prcomp(As, rank. = 10)$x, K, nstart = 50); cl <- km$cluster
  cm <- t(sapply(1:K, function(k) colMeans(A[cl == k, , drop = FALSE]))); base <- which.min(sqrt(rowMeans(sweep(cm, 2, ext_prof)^2)))
  delta <- sweep(cm, 2, cm[base, ]); ev <- apply(delta, 1, events); tum_cl <- which(nchar(ev) > 0 & seq_len(K) != base)
  t1 <- cl %in% tum_cl; t2 <- fill_holes(tdd, comp_fix(tdd, t1, MIN_NEST), MIN_NEST)
  list(kmeans_tumour = t1, tumour = t2, ev = ifelse(cl %in% tum_cl, ev[cl], ""), arm_smooth = As) }
# -- run
done <- if (file.exists(OUTF)) fread(OUTF)[sample == S & scenario == SCEN, unique(run_id)] else character()
grid_runs <- rbindlist(lapply(FRACS, function(f) if (f == 0) data.table(f = 0, clone = "none", rep = 1:2) else CJ(f = f, clone = CLONES, rep = 1:REPS)))
for (k in seq_len(nrow(grid_runs))) {
  gr <- grid_runs[k]; run_id <- sprintf("%s_%s_f%.2f_%s_r%d", S, SCEN, gr$f, gr$clone, gr$rep); if (run_id %in% done) next
  set.seed(1e6 + k + ifelse(SCEN == "D7", 0, 5e5) + ifelse(S == "P2", 1e5, 0))
  regs <- if (SCEN == "D7") list(D7 = d7_tiles) else place_patches()
  cnt <- cnt0; ach <- list()
  for (nm in names(regs)) { j <- regs[[nm]]; tot <- 0; got <- 0
    for (jj in j) { x <- cnt[, jj]; U <- sum(x)
      if (gr$f > 0) { di <- sample(which(dn$clone == gr$clone), 1); dv <- dc[, di]; p <- min(1, gr$f * U / sum(dv))
        bg <- rbinom(length(x), as.integer(x), 1 - gr$f); tu <- rbinom(length(dv), as.integer(dv), p); cnt[, jj] <- bg + tu; tot <- tot + sum(bg) + sum(tu); got <- got + sum(tu) } }
    ach[[nm]] <- if (tot > 0) got / tot else 0 }
  grp <- td$group; grp[unlist(regs)] <- "obs"
  cc <- cbind(cnt, ext[g, ]); ann <- data.frame(V1 = colnames(cc), V2 = c(grp, ext_grp))
  af <- file.path(TMP, "annot.txt"); write.table(ann, af, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  gf <- file.path(TMP, "gene_order.txt"); write.table(gof[gof$gene %in% g, 1:4], gf, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  od <- file.path(TMP, run_id); t0 <- Sys.time()
  ic <- CreateInfercnvObject(raw_counts_matrix = cc, annotations_file = af, delim = "\t", gene_order_file = gf, ref_group_names = c(unique(ext_grp), "ref_tissue_stroma"))
  ic <- suppressMessages(infercnv::run(ic, cutoff = 0.1, out_dir = od, cluster_by_groups = TRUE, denoise = TRUE, HMM = FALSE, analysis_mode = "samples",
                                       num_threads = NCORES, no_prelim_plot = TRUE, no_plot = TRUE, resume_mode = FALSE, save_rds = FALSE, save_final_rds = FALSE))
  ct <- call_tumour(ic@expr.data, ann, td); unlink(od, recursive = TRUE); rm(ic); invisible(gc())
  inreg <- rep(FALSE, nrow(td)); inreg[unlist(regs)] <- TRUE
  out <- rbindlist(lapply(names(regs), function(nm) { j <- regs[[nm]]
    data.table(run_id = run_id, sample = S, scenario = SCEN, f = gr$f, clone = gr$clone, rep = gr$rep, region = nm, n_tiles = length(j), achieved_frac = round(ach[[nm]], 3),
      frac_tumour_final = mean(ct$tumour[j]), frac_tumour_kmeans = mean(ct$kmeans_tumour[j]), detected = mean(ct$tumour[j]) >= 0.5,
      events = paste(names(sort(-table(ct$ev[j][ct$ev[j] != ""])))[1], collapse = ""), fp_tiles_final = sum(ct$tumour & !inreg), n_tiles_slide = nrow(td),
      minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)) }))
  fwrite(out, OUTF, append = file.exists(OUTF))
  ts(run_id, "|", paste(sprintf("%s %.0f%%", out$region, 100 * out$frac_tumour_final), collapse = "; "), "| FP tiles:", out$fp_tiles_final[1], "|", out$minutes[1], "min")
}
unlink(TMP, recursive = TRUE); ts("all done", S, SCEN)
