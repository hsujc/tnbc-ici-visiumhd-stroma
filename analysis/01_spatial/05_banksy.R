#!/usr/bin/env Rscript
# BANKSY clustering of 16 um bins, one R process per specimen (a second section in the same process exceeds 100 GB).
#   lambda = 0.8: spatial domains (main resolution 0.5; 0.3 and 0.8 kept as sensitivity columns)
#   lambda = 0.2: cell-type clusters (main resolution 0.8)
#   Bins with UMI >= 20 and genes >= 15 (low depth: median 16 um UMI 22-229); 2,000 HVGs (scran), k_geom 15/30, 20 PCs, Leiden.
#   Each bin is annotated with 16 um RCTD (L2 weights summed to L1), the CNV-adjusted L1 and the 48 um inferCNV tile.
#   Usage: Rscript 05_banksy.R <specimen>
#   Output: <specimen>_banksy_bins16.csv.gz, <specimen>_<domain|celltype>_markers_top50.csv
suppressPackageStartupMessages({
  library(Banksy); library(SpatialExperiment); library(SummarizedExperiment); library(scuttle); library(scran)
  library(Seurat); library(Matrix); library(arrow); library(dplyr); library(data.table)
})
source("R/spatial_common.R"); source("R/rctd_reference.R")
set.seed(20261019)
Sys.setenv(OPENBLAS_NUM_THREADS = 8, OMP_NUM_THREADS = 8, MKL_NUM_THREADS = 8)
ANN <- ANN_DIR; LOUPE <- LOUPE_DIR; RES <- BANKSY_DIR
SAMPLES <- samples_from_args()
MIN_UMI <- 20; MIN_GENE <- 15; N_HVG <- 2000; K_GEOM <- c(15, 30); NPCS <- 20
RUNS <- list(domain = list(lambda = 0.8, res = c(0.3, 0.5, 0.8)), celltype = list(lambda = 0.2, res = c(0.5, 0.8, 1.2)))
MAIN <- c(domain = 0.5, celltype = 0.8)
bc_rc <- function(bc, tag) { rc <- do.call(rbind, strsplit(sub("-1$", "", sub(paste0("s_", tag, "_"), "", bc)), "_")); list(r = as.integer(rc[, 1]), c = as.integer(rc[, 2])) }

for (s in SAMPLES) {
  fo <- file.path(RES, paste0(s, "_banksy_bins16.csv.gz"))
  if (file.exists(fo)) { ts("skip", s); next }
  m <- Read10X_h5(sr_outs(s, "binned_outputs/square_016um/filtered_feature_bc_matrix.h5"))
  pos <- as.data.frame(read_parquet(sr_outs(s, "binned_outputs/square_016um/spatial/tissue_positions.parquet")))
  pos <- pos[match(colnames(m), pos$barcode), ]
  nU <- Matrix::colSums(m); nG <- Matrix::colSums(m > 0)
  mt <- Matrix::colSums(m[grepl("^MT-", rownames(m)), ]) / pmax(nU, 1)
  keep <- nU >= MIN_UMI & nG >= MIN_GENE
  ts(s, "bins:", ncol(m), "| kept:", sum(keep), sprintf("(%.1f%%)", 100 * mean(keep)), "| median UMI kept:", median(nU[keep]))
  m <- m[Matrix::rowSums(m[, keep] > 0) >= 50, keep]
  cd <- data.frame(barcode = colnames(m), nUMI = nU[keep], nGene = nG[keep], pct_mt = 100 * mt[keep],
                   array_row = pos$array_row[keep], array_col = pos$array_col[keep],
                   pxl_row = pos$pxl_row_in_fullres[keep], pxl_col = pos$pxl_col_in_fullres[keep])
  # coordinates in um (16 um grid), so neighbourhood sizes do not depend on image resolution
  se <- SpatialExperiment(assays = list(counts = m), colData = cd,
                          spatialCoords = cbind(x = cd$array_col * 16, y = cd$array_row * 16))
  colnames(se) <- cd$barcode
  # library-size normalisation (to the median) -> log1p; HVGs with scran
  sf <- cd$nUMI / median(cd$nUMI)
  assay(se, "normcounts") <- as(t(t(m) / sf), "CsparseMatrix")
  assay(se, "logcounts") <- log1p(assay(se, "normcounts"))
  dec <- modelGeneVar(se, assay.type = "logcounts")
  hvg <- getTopHVGs(dec[!grepl("^(MT-|RPL|RPS)", rownames(dec)), ], n = N_HVG)
  sh <- se[hvg, ]
  ts(s, "computeBanksy")
  sh <- computeBanksy(sh, assay_name = "normcounts", compute_agf = TRUE, k_geom = K_GEOM, chunk_size = 100, verbose = FALSE)
  for (nm in names(RUNS)) {
    lam <- RUNS[[nm]]$lambda
    ts(s, nm, "lambda =", lam)
    sh <- runBanksyPCA(sh, use_agf = TRUE, lambda = lam, npcs = NPCS, seed = 1)
    sh <- runBanksyUMAP(sh, use_agf = TRUE, lambda = lam, npcs = NPCS, seed = 1)
    sh <- clusterBanksy(sh, use_agf = TRUE, lambda = lam, npcs = NPCS, resolution = RUNS[[nm]]$res, algo = "leiden", seed = 1)
  }
  sh <- connectClusters(sh, verbose = FALSE)   # align cluster numbers across lambda / resolution
  cl <- as.data.frame(colData(sh))[, grep("^clust_", colnames(colData(sh))), drop = FALSE]
  out <- cbind(cd, cl)
  for (nm in names(RUNS)) {
    lam <- RUNS[[nm]]$lambda
    for (r in RUNS[[nm]]$res) {
      v <- grep(sprintf("lam%s_k50_res%s$", lam, r), names(cl), value = TRUE)
      out[[sprintf("%s_res%s", nm, r)]] <- as.integer(as.character(cl[[v]]))
    }
    u <- reducedDim(sh, grep(sprintf("UMAP.*lam%s", lam), reducedDimNames(sh), value = TRUE))
    out[[paste0(nm, "_UMAP1")]] <- u[, 1]; out[[paste0(nm, "_UMAP2")]] <- u[, 2]
  }
  out$domain <- out[[sprintf("domain_res%s", MAIN["domain"])]]; out$celltype <- out[[sprintf("celltype_res%s", MAIN["celltype"])]]
  # annotation: 16 um RCTD L2 weights summed to L1 (bins with UMI >= 50 only), L2 top type, CNV-adjusted L1,
  # inferCNV tile (16 um bin -> tile = row %/% 3, col %/% 3)
  w <- as.matrix(readRDS(file.path(ANN, sprintf("%s_bins16um_rctd_L2.rds", s)))$weights); w <- w / rowSums(w)
  l1m <- ref_l1_from_l2(colnames(w), REF_DIR); w1 <- t(rowsum(t(w), l1m)); w1 <- w1[match(out$barcode, rownames(w1)), , drop = FALSE]
  colnames(w1) <- paste0("RCTD_", colnames(w1)); out <- cbind(out, round(w1, 4))
  out$RCTD_top <- sub("RCTD_", "", colnames(w1))[max.col(replace(w1, is.na(w1), -1), ties.method = "first")]
  out$RCTD_top[rowSums(is.na(w1)) == ncol(w1)] <- NA
  lo16 <- fread(file.path(LOUPE, sprintf("%s_bin16um_BreastRef_v1.2_RCTD_loupe.csv", s)))[match(out$barcode, Barcode)]
  out$RCTD_L2_top <- lo16$Breast_L2; out$L1_CNVadj <- lo16$Breast_L1_CNVadj
  t48 <- read.csv(file.path(ANN, sprintf("%s_tumor_tiles48.csv", s)))
  rc <- bc_rc(out$barcode, "016um"); tid <- sprintf("t%03d_%03d", rc$r %/% 3, rc$c %/% 3); i <- match(tid, t48$tile)
  out$CNV_clone <- ifelse(is.na(i), "Not_tested", t48$clone[i]); out$CNV_region <- ifelse(is.na(i), "Not_tested", t48$region[i])
  fwrite(out, fo)
  # markers: each cluster vs the rest (Wilcoxon, up to 3,000 bins per cluster); used to name the domains (06)
  for (nm in names(RUNS)) {
    g <- factor(out[[nm]]); idx <- unlist(lapply(split(seq_along(g), g), function(i) if (length(i) > 3000) sample(i, 3000) else i))
    mk <- findMarkers(se[, idx], groups = g[idx], test.type = "wilcox", direction = "up", pval.type = "some", assay.type = "logcounts")
    top <- bind_rows(lapply(names(mk), function(k) { x <- as.data.frame(mk[[k]]); x$gene <- rownames(x); x <- head(x[order(x$p.value), ], 50)
      data.frame(cluster = k, rank = seq_len(nrow(x)), gene = x$gene, FDR = signif(x$FDR, 3), AUC = round(x$summary.AUC, 3)) }))
    fwrite(top, file.path(RES, sprintf("%s_%s_markers_top50.csv", s, nm)))
  }
  ts(s, "done | domains:", length(unique(out$domain)), "| celltype clusters:", length(unique(out$celltype)))
  rm(sh, se, m); invisible(gc())
}
writeLines(capture.output(sessionInfo()), file.path(RES, "sessionInfo_banksy.txt"))
