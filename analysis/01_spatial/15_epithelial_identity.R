#!/usr/bin/env Rscript
# Epithelial identity (exploratory).
#   Domains: epithelial niches (P1 D7, P3 D3 / D5, P4 D3 / D6) and normal lobules / ducts (P1 D5, P4 D6, P2 D7)
#   (1) programme ratios: all bins of the domain vs the rest of the section, / control sets (10); block-bootstrap 95% CI
#       Apocrine (MUCL1 PIP AZGP1 SCGB2A2), Normal_lobule (ANKRD30A SCUBE2 ESR1 PGR),
#       Basal_myoepithelial (KRT5 KRT14 KRT17 TP63 OXTR), CDKN1A, SenMayo (MSigDB SAUL_SEN_MAYO)
#   (2) expression similarity: log2(CPM + 1) of domain pseudobulks over epithelial markers only (union of the BANKSY
#       top-50 markers of these domains, common immune / stromal genes removed), pairwise Pearson r
#       (P1 D7 vs normal lobule r = 0.81 in the text)
#   CDKN2A and IL6 counts are too low; counts only.
#   Output: 07_epithelial_programmes.csv, 07_epithelial_similarity.csv
suppressPackageStartupMessages({ library(data.table); library(Seurat); library(Matrix); library(ggplot2) })
source("R/spatial_common.R"); source("R/niche_common.R")
set.seed(20261030); N_BOOT <- 1000; BLOCK <- 16
TARGET <- data.table::fread(text = "
sample|domain|label
P1|7|P1 D7 residual epithelium (pCR)
P1|5|P1 D5 normal lobule
P3|3|P3 D3 tumour 9q−
P3|5|P3 D5 tumour 6p−6q+1q+
P4|3|P4 D3 tumour core 8q+
P4|6|P4 D6 normal lobule
P2|7|P2 D7 normal duct (pCR)
")
PR <- c(names(PROG_EPI), "SenMayo"); rows <- list(); pb <- list()
for (s in unique(TARGET$sample)) {
  Dd <- readRDS(file.path(RES, paste0("00_", s, "_niche.rds"))); b <- Dd$bins; blk <- paste(b$r %/% BLOCK, b$c %/% BLOCK)
  X <- cbind(Dd$sig[, PR], do.call(cbind, lapply(PR, function(n) { z <- Dd$ctrl[[n]]; colnames(z) <- paste0(n, "__c", seq_len(ncol(z))); z })))
  f <- function(SK, SR) sapply(PR, function(g) { cc <- grep(paste0("^", g, "__c"), names(SK)); if (SK[g] < MIN_READS) return(NA_real_); log2((SK[g] / SR[g]) / median(SK[cc] / SR[cc])) })
  m <- Read10X_h5(sr_outs(s, "binned_outputs/square_016um/filtered_feature_bc_matrix.h5"))[, b$barcode]
  for (dm in TARGET[sample == s]$domain) { k <- b$domain %in% dm
    BK <- rowsum(X[k, , drop = FALSE], blk[k]); BR <- rowsum(X[!k, , drop = FALSE], blk[!k])
    bt <- t(replicate(N_BOOT, { wK <- tabulate(sample(nrow(BK), nrow(BK), TRUE), nrow(BK)); wR <- tabulate(sample(nrow(BR), nrow(BR), TRUE), nrow(BR)); f(colSums(BK * wK), colSums(BR * wR)) }))
    rows[[length(rows) + 1]] <- data.table(sample = s, domain = dm, label = TARGET[sample == s & domain == dm]$label, n_bins = sum(k), program = PR, reads = colSums(BK)[PR],
      log2_adj = f(colSums(BK), colSums(BR)), lo = apply(bt, 2, quantile, 0.025, na.rm = TRUE), hi = apply(bt, 2, quantile, 0.975, na.rm = TRUE),
      CDKN2A_reads = sum(Dd$raw[k, "CDKN2A"]), IL6_reads = sum(Dd$raw[k, "IL6"]))
    pb[[TARGET[sample == s & domain == dm]$label]] <- Matrix::rowSums(m[, k, drop = FALSE]) }
  rm(m); invisible(gc())
}
R <- rbindlist(rows); fwrite(R, file.path(RES, "07_epithelial_programmes.csv"))
print(dcast(R, label ~ program, value.var = "log2_adj", fun.aggregate = function(x) round(2^x, 2)))
print(unique(R[, .(label, n_bins, CDKN2A_reads, IL6_reads)]))
# similarity
mk <- rbindlist(lapply(unique(TARGET$sample), function(s) { z <- fread(file.path(BANKSY_DIR, paste0(s, "_domain_markers_top50.csv"))); z[cluster %in% TARGET[sample == s]$domain] }))
IMM <- "^(IG[HKL]|JCHAIN|MZB1|CD74|HLA|COL|MMP|C1Q|APOE|APOC|LYZ|CTS|FTL|FTH1|TMSB|S100A8|S100A9|SPARC|DCN|LUM|MGP|TAGLN|ACTA2|MYH11|FABP4|PLIN|ADIPOQ|SCD|MT-)"
genes <- Reduce(intersect, lapply(pb, names)); genes <- intersect(unique(mk$gene[!grepl(IMM, mk$gene)]), genes)
L <- sapply(pb, function(v) log2(v[genes] / sum(v) * 1e6 + 1)); C <- cor(L)
fwrite(as.data.table(C, keep.rownames = "domain"), file.path(RES, "07_epithelial_similarity.csv")); cat("genes used:", length(genes), "\n"); print(round(C, 2))
