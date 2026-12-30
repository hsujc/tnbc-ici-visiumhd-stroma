#!/usr/bin/env Rscript
# Pseudobulk pCR vs non-pCR, edgeR quasi-likelihood (conservative sensitivity analysis; Tables S7-S8)
#   Per compartment: filterByExpr -> TMM -> glmQLFit(~ response) -> glmQLFTest (pCR / non-pCR)
#   Highlight rule: FDR < 0.1 and |log2FC| >= 1; if no gene has FDR < 0.1, p < 0.01 and |log2FC| >= 1
#   Consistency: log2CPM (TMM, prior.count 2); both pCR above (or below) both non-pCR by >= 1 = complete separation
#   Output: <compartment>_edgeR.csv, <compartment>_consistent_genes.csv, 00_pseudobulk_summary.csv, 02_de_counts.csv
suppressPackageStartupMessages({ library(data.table); library(edgeR) })
source("R/spatial_common.R")
RES <- PB_DIR
SAMPLES <- c("P1", "P2", "P4", "P3"); PCR <- c("P1", "P2")   # column order: pCR first (used by the separation rule)
REGS <- c("macrophage", "fibroblast", "plasma", "immune", "whole")
FDR_THR <- 0.1; P_THR <- 0.01; LFC_THR <- 1
g <- fread(file.path(RES, "00_shared_genes.csv"))
pb <- lapply(setNames(SAMPLES, SAMPLES), function(s) readRDS(file.path(RES, sprintf("01_%s_pseudobulk.rds", s))))
info <- rbindlist(lapply(pb, `[[`, "info")); fwrite(info, file.path(RES, "00_pseudobulk_summary.csv"))
summ <- list()
for (rg in REGS) {
  Y <- sapply(SAMPLES, function(s) pb[[s]]$counts[, rg]); rownames(Y) <- g$gene[match(rownames(pb[[1]]$counts), g$id)]
  grp <- factor(ifelse(SAMPLES %in% PCR, "pCR", "non-pCR"), levels = c("non-pCR", "pCR"))
  y <- DGEList(Y, group = grp); keep <- filterByExpr(y, group = grp); y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  des <- model.matrix(~ grp); fit <- glmQLFit(y, des); qt <- glmQLFTest(fit, coef = 2)
  tt <- as.data.table(topTags(qt, n = Inf, sort.by = "none")$table, keep.rownames = "gene")
  lc <- cpm(y, log = TRUE, prior.count = 2); colnames(lc) <- paste0("log2CPM_", SAMPLES)
  tt <- cbind(tt, as.data.table(lc))
  pmin_ <- pmin(lc[, 1], lc[, 2]); pmax_ <- pmax(lc[, 1], lc[, 2]); nmin <- pmin(lc[, 3], lc[, 4]); nmax <- pmax(lc[, 3], lc[, 4])
  tt[, `:=`(sep_up = pmin_ - nmax, sep_down = nmin - pmax_)]
  tt[, consistent := fifelse(sep_up >= LFC_THR, "pCR", fifelse(sep_down >= LFC_THR, "non-pCR", "ns"))]
  nonmean <- (lc[, 3] + lc[, 4]) / 2; tt[, `:=`(lfc_P1 = lc[, 1] - nonmean, lfc_P2 = lc[, 2] - nonmean)]
  use_fdr <- any(tt$FDR < FDR_THR)
  tt[, sig := fifelse((if (use_fdr) FDR < FDR_THR else PValue < P_THR) & abs(logFC) >= LFC_THR, fifelse(logFC > 0, "pCR", "non-pCR"), "ns")]
  setorder(tt, PValue); fwrite(tt, file.path(RES, sprintf("%s_edgeR.csv", rg)))
  cg <- tt[consistent != "ns"][order(-pmax(sep_up, sep_down))]; fwrite(cg, file.path(RES, sprintf("%s_consistent_genes.csv", rg)))
  summ[[rg]] <- data.table(region = rg, genes_tested = nrow(tt), FDR_lt_0.1 = sum(tt$FDR < FDR_THR), p_lt_0.01 = sum(tt$PValue < P_THR),
                           sig_up_pCR = sum(tt$sig == "pCR"), sig_up_nonpCR = sum(tt$sig == "non-pCR"), rule = if (use_fdr) "FDR<0.1" else "p<0.01",
                           consistent_up_pCR = sum(tt$consistent == "pCR"), consistent_up_nonpCR = sum(tt$consistent == "non-pCR"))
}
S <- rbindlist(summ); fwrite(S, file.path(RES, "02_de_counts.csv")); print(S)
