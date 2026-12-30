#!/usr/bin/env Rscript
# inferCNV on 48 um tiles (6 x 6 bins of 8 um), one run per specimen. Used to call tumour regions, because RCTD
# assigns tumour bins in collagen-rich areas to CAF.
#   Diploid references:
#     (a) external: normal breast epithelium of HBCA Reed 2024 in the reference (Luminal_HR, Luminal_secretory,
#         Basal_myoepithelial; 500 cells each; median 7.6k UMI per cell, comparable to a 48 um tile)
#     (b) within section: tiles whose mean RCTD L2 epithelial weight (Malignant + normal epithelial) < 0.05
#   Tiles: at least half of the 36 bins in tissue and tile UMI >= 500
#   Usage: Rscript 02_infercnv.R [specimen ...]
#   Output: <specimen>_cnv_tiles48.csv (tile table with CNV score), <specimen>_cnv_arm.rds (arm-level means),
#           <specimen>_bin2tile48.rds
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(infercnv); library(SingleCellExperiment) })
source("R/spatial_common.R")
set.seed(20261019)
RES <- ANN_DIR; CNV <- file.path(ANN_DIR, "infercnv"); dir.create(CNV, showWarnings = FALSE)
SAMPLES <- samples_from_args()
TILE <- 6; MIN_BIN_FRAC <- 0.5; MIN_TILE_UMI <- 500; EPI_REF_THR <- 0.05; NCORES <- N_CORES
bin_rc <- function(bc) { rc <- do.call(rbind, strsplit(sub("-1$", "", sub("s_008um_", "", bc)), "_")); list(r = as.integer(rc[, 1]), c = as.integer(rc[, 2])) }
make_tiles <- function(m, k) {
  rc <- bin_rc(colnames(m)); id <- sprintf("t%03d_%03d", rc$r %/% k, rc$c %/% k)
  f <- factor(id); G <- sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dims = c(length(f), nlevels(f)))
  cnt <- m %*% G; colnames(cnt) <- levels(f); nb <- as.vector(Matrix::colSums(G))
  td <- data.frame(tile = levels(f), tr = as.integer(sub("t(\\d+)_.*", "\\1", levels(f))), tc = as.integer(sub(".*_", "", levels(f))), n_bins = nb, nUMI = Matrix::colSums(cnt))
  keep <- td$n_bins >= MIN_BIN_FRAC * k^2 & td$nUMI >= MIN_TILE_UMI
  list(counts = cnt[, keep], tiles = td[keep, ], bin2tile = setNames(id, colnames(m)))
}
gof <- read.delim(GENE_ORDER, header = FALSE, col.names = c("gene", "chr", "start", "end"))
cen <- c(123.4, 93.9, 90.9, 50.0, 48.8, 59.8, 60.1, 45.2, 43.0, 39.8, 53.4, 35.5, 17.7, 17.2, 19.0, 36.8, 25.1, 18.5, 26.2, 28.1, 12.0, 15.0, 60.6) * 1e6   # GRCh38 centromeres (Mb)
names(cen) <- paste0("chr", c(1:22, "X")); gof <- gof[gof$chr %in% names(cen), ]
gof$arm <- paste0(sub("chr", "", gof$chr), ifelse(gof$start < cen[gof$chr], "p", "q"))

sce <- readRDS(file.path(REF_DIR, paste0(basename(normalizePath(REF_DIR)), "_counts_for_deconvolution.rds")))
pick <- unlist(lapply(c("Luminal_HR", "Luminal_secretory", "Basal_myoepithelial"), function(l) { i <- which(sce$source == "HBCA_Reed2024" & sce$label_L2 %in% l); sample(i, min(500, length(i))) }))
ext <- counts(sce)[, pick]; ext_grp <- paste0("ref_HBCA_", sce$label_L2[pick]); rm(sce); invisible(gc())

for (s in SAMPLES) {
  out <- file.path(CNV, s)
  if (file.exists(file.path(RES, paste0(s, "_cnv_tiles48.csv")))) { ts("skip", s); next }
  m <- Read10X_h5(sr_outs(s, "binned_outputs/square_008um/filtered_feature_bc_matrix.h5"))
  tl <- make_tiles(m, TILE); td <- tl$tiles
  # RCTD L2 weights averaged per tile (bins without an RCTD result, UMI < 20, not counted)
  w <- as.matrix(readRDS(file.path(RES, sprintf("%s_bins8um_rctd_L2.rds", s)))$weights); w <- w / rowSums(w)
  t_of <- tl$bin2tile[rownames(w)]; wt <- rowsum(w, t_of) / as.vector(rowsum(rep(1, nrow(w)), t_of))
  wt <- wt[match(td$tile, rownames(wt)), , drop = FALSE]; wt[is.na(wt)] <- 0
  td$epi_weight <- rowSums(wt[, intersect(EPI, colnames(wt)), drop = FALSE]); td$malignant_weight <- wt[, "Malignant"]; td$caf_weight <- rowSums(wt[, grep("^CAF", colnames(wt)), drop = FALSE])
  td$group <- ifelse(td$epi_weight < EPI_REF_THR, "ref_tissue_stroma", "obs")
  ts(s, "tiles:", nrow(td), "| internal stroma ref:", sum(td$group == "ref_tissue_stroma"), "| median tile UMI:", median(td$nUMI))
  g <- Reduce(intersect, list(rownames(tl$counts), rownames(ext), gof$gene))
  cnt <- cbind(tl$counts[g, ], ext[g, ])
  ann <- data.frame(V1 = colnames(cnt), V2 = c(td$group, ext_grp))
  af <- file.path(RES, paste0(s, "_infercnv_annot.txt")); write.table(ann, af, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  gf <- file.path(RES, "gene_order_for_infercnv.txt"); write.table(gof[gof$gene %in% g, 1:4], gf, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  ic <- CreateInfercnvObject(raw_counts_matrix = cnt, annotations_file = af, delim = "\t", gene_order_file = gf,
                             ref_group_names = c(unique(ext_grp), "ref_tissue_stroma"))
  ic <- infercnv::run(ic, cutoff = 0.1, out_dir = out, cluster_by_groups = TRUE, denoise = TRUE, HMM = FALSE,
                      analysis_mode = "samples", num_threads = NCORES, no_prelim_plot = TRUE, output_format = "png",
                      resume_mode = TRUE, save_rds = FALSE)
  x <- ic@expr.data
  arm <- gof$arm[match(rownames(x), gof$gene)]
  am <- rowsum(x - 1, arm) / as.vector(table(arm)[sort(unique(arm))])
  saveRDS(list(arm = am, groups = ann), file.path(RES, paste0(s, "_cnv_arm.rds")))
  score <- colMeans((x - 1)^2); ot <- td$tile[td$group == "obs"]
  prof <- rowMeans(x[, ot[score[ot] >= quantile(score[ot], 0.9)], drop = FALSE])
  cc <- as.numeric(cor(x, prof)); names(cc) <- colnames(x)
  refsc <- data.frame(id = colnames(x), group = ann$V2[match(colnames(x), ann$V1)], cnv_score = score, cnv_cor = cc)
  write.csv(refsc[!refsc$id %in% td$tile, ], file.path(RES, paste0(s, "_cnv_ref_scores.csv")), row.names = FALSE)
  td$cnv_score <- score[td$tile]; td$cnv_cor <- cc[td$tile]
  write.csv(td, file.path(RES, paste0(s, "_cnv_tiles48.csv")), row.names = FALSE)
  saveRDS(tl$bin2tile, file.path(RES, paste0(s, "_bin2tile48.rds")))
  ts(s, "done"); rm(ic, x, cnt, m, tl, w); invisible(gc())
}
