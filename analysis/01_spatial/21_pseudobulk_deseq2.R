#!/usr/bin/env Rscript
# Pseudobulk pCR vs non-pCR with DESeq2 (2 vs 2; Fig 3, Tables S7-S8)
#   Compartments as in 19_pseudobulk.R (macrophage, fibroblast, plasma, immune, whole); 18,028 shared genes.
#   DESeq2 as for the bulk biopsies: ~ response, counts >= 10 in >= 2 specimens, Wald test, apeglm shrinkage;
#   log2FC = pCR / non-pCR. Highlight: padj < 0.05 and |apeglm log2FC| >= 1 (p < 0.01 when no gene has padj < 0.05).
#   FOCUS genes (COL1A1, COL3A1, CD74, FTL) are reported in every compartment.
#   Output: <compartment>_DESeq2.csv (with normalised and VST values per specimen; Fig 3 reads these),
#           03_deseq2_counts.csv, focus_genes_DESeq2_by_region.csv, whole_focus_genes.csv, whole_summary.csv
suppressPackageStartupMessages({ library(data.table); library(DESeq2); library(apeglm) })
source("R/spatial_common.R")
RES <- PB_DIR
SAMPLES <- c("P1", "P2", "P4", "P3"); PCR <- c("P1", "P2")   # column order: pCR first (used by the separation rule)
REGS <- c("macrophage", "fibroblast", "plasma", "immune", "whole")
FOCUS <- c("COL1A1", "COL3A1", "CD74", "FTL")
MIN_COUNT <- 10; N_SMALL <- 2; PADJ_THR <- 0.05; LFC_THR <- 1; P_THR <- 0.01
g <- fread(file.path(RES, "00_shared_genes.csv"))
pb <- lapply(setNames(SAMPLES, SAMPLES), function(s) readRDS(file.path(RES, sprintf("01_%s_pseudobulk.rds", s))))
stopifnot(all(sapply(pb, function(x) all(REGS %in% colnames(x$counts)))))
foc <- list(); summ <- list()
for (rg in REGS) {
  cts <- sapply(SAMPLES, function(s) pb[[s]]$counts[, rg]); rownames(cts) <- g$gene[match(rownames(pb[[1]]$counts), g$id)]
  cts <- round(cts); storage.mode(cts) <- "integer"
  info <- rbindlist(lapply(pb, function(x) x$info[region == rg])); if (rg == "whole") fwrite(info, file.path(RES, "whole_summary.csv")); print(info)

  meta <- data.frame(row.names = SAMPLES, response = factor(ifelse(SAMPLES %in% PCR, "pCR", "nonpCR"), levels = c("nonpCR", "pCR")))
  dds <- DESeqDataSetFromMatrix(cts, meta, design = ~ response)
  keep <- rowSums(counts(dds) >= MIN_COUNT) >= N_SMALL; dds <- dds[keep, ]
  cat(sprintf("genes after filter (counts >= %d in >= %d samples): %d of %d\n", MIN_COUNT, N_SMALL, sum(keep), length(keep)))
  dds <- DESeq(dds, quiet = TRUE)
  print(sizeFactors(dds))
  res_raw <- results(dds, contrast = c("response", "pCR", "nonpCR"))
  res_shr <- lfcShrink(dds, coef = "response_pCR_vs_nonpCR", type = "apeglm", quiet = TRUE)
  nc <- counts(dds, normalized = TRUE); colnames(nc) <- paste0("norm_", SAMPLES)
  vs <- assay(if (nrow(dds) >= 1000) vst(dds, blind = FALSE) else varianceStabilizingTransformation(dds, blind = FALSE)); colnames(vs) <- paste0("vst_", SAMPLES)
  tt <- data.table(gene = rownames(res_raw), baseMean = res_raw$baseMean, log2FC = res_raw$log2FoldChange, lfcSE = res_raw$lfcSE,
                   log2FC_apeglm = res_shr$log2FoldChange, stat = res_raw$stat, pvalue = res_raw$pvalue, padj = res_raw$padj,
                   as.data.table(nc), as.data.table(vs))
  # complete separation: log2(norm + 1) of both pCR above (or below) both non-pCR by >= 1
  l2 <- log2(nc + 1); tt[, sep_up := pmin(l2[, 1], l2[, 2]) - pmax(l2[, 3], l2[, 4])][, sep_down := pmin(l2[, 3], l2[, 4]) - pmax(l2[, 1], l2[, 2])]
  tt[, consistent := fifelse(sep_up >= LFC_THR, "pCR", fifelse(sep_down >= LFC_THR, "non-pCR", "ns"))]
  use_padj <- any(tt$padj < PADJ_THR, na.rm = TRUE)
  tt[, sig := fifelse(!is.na(pvalue) & (if (use_padj) !is.na(padj) & padj < PADJ_THR else pvalue < P_THR) & abs(log2FC_apeglm) >= LFC_THR, fifelse(log2FC_apeglm > 0, "pCR", "non-pCR"), "ns")]
  tt[, rank_p := frank(pvalue, na.last = "keep", ties.method = "min")]
  setorder(tt, pvalue); fwrite(tt, file.path(RES, sprintf("%s_DESeq2.csv", rg)))
  fo <- tt[match(FOCUS, gene)]; fo[, gene := FOCUS][, n_tested := nrow(tt)]; if (rg == "whole") fwrite(fo, file.path(RES, "whole_focus_genes.csv"))
  foc[[rg]] <- cbind(region = rg, fo[, .(gene, baseMean, log2FC, log2FC_apeglm, pvalue, padj, rank_p, n_tested, consistent)])
  summ[[rg]] <- data.table(region = rg, genes_tested = nrow(tt), padj_lt_0.05 = sum(tt$padj < PADJ_THR, na.rm = TRUE), p_lt_0.01 = sum(tt$pvalue < P_THR, na.rm = TRUE),
                           sig_up_pCR = sum(tt$sig == "pCR"), sig_up_nonpCR = sum(tt$sig == "non-pCR"), rule = if (use_padj) "padj<0.05" else "p<0.01",
                           consistent_up_pCR = sum(tt$consistent == "pCR"), consistent_up_nonpCR = sum(tt$consistent == "non-pCR"))
  cat(rg, sprintf("padj < %.2f: %d (|apeglm LFC| >= 1: pCR %d / non-pCR %d); complete separation pCR %d / non-pCR %d\n", PADJ_THR, sum(tt$padj < PADJ_THR, na.rm = TRUE),
              sum(tt$sig == "pCR"), sum(tt$sig == "non-pCR"), sum(tt$consistent == "pCR"), sum(tt$consistent == "non-pCR")))
  print(fo[, .(gene, baseMean, log2FC, log2FC_apeglm, pvalue, padj, rank_p, consistent)])

  cat(rg, "done\n")
}
fwrite(rbindlist(summ), file.path(RES, "03_deseq2_counts.csv")); print(rbindlist(summ))
fwrite(rbindlist(foc), file.path(RES, "focus_genes_DESeq2_by_region.csv")); print(rbindlist(foc))
writeLines(capture.output(sessionInfo()), file.path(RES, "sessionInfo_21.txt"))
