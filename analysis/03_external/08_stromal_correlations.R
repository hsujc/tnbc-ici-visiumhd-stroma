#!/usr/bin/env Rscript
# Spearman correlations among COL_2gene, Elyada_myCAF, Bagaev_CAF, Elyada_iCAF and IFNG_6gene
# in the two I-SPY2 TNBC cohorts (GSE194040: all 362 TNBC; GSE173839: 38 TNBC).
# Output: results/external/v411_stromal_correlations.csv
suppressPackageStartupMessages(library(data.table))
source("R/config.R"); source("R/bagaev_sets.R")
DATA <- file.path(PUBLIC_DIR, "GEO")
RES  <- res_dir("external")

SIGS <- list(
  IFNG_6gene   = c("IDO1", "CXCL10", "CXCL9", "HLA-DRA", "STAT1", "IFNG"),
  COL_2gene    = c("COL1A1", "COL3A1"),
  CD74_FTL     = c("CD74", "FTL"),
  Elyada_myCAF = c("TAGLN", "ACTA2", "MMP11", "PDGFRB", "HOPX", "POSTN"),
  Elyada_iCAF  = c("IL6", "PDGFRA", "CFD", "PLA2G2A", "HAS1", "CXCL2", "CCL2", "CLU", "EMP1", "LMNA"),
  Bagaev_CAF   = read_bagaev()$Bagaev_CAF
)
calc_scores <- function(m) {
  for (i in seq_len(nrow(m))) { na <- is.na(m[i, ]); if (any(na)) m[i, na] <- median(m[i, ], na.rm = TRUE) }
  z <- t(scale(t(m)))
  sc <- data.table(id = colnames(m))
  for (nm in names(SIGS)) { g <- intersect(SIGS[[nm]], rownames(z)); sc[[nm]] <- colMeans(z[g, , drop = FALSE]) }
  sc
}

# GSE194040 TNBC (z within all 362 TNBC)
a1 <- fread(file.path(DATA, "GSE194040_samples_annot.csv"))
m1 <- as.matrix(read.delim(gzfile(file.path(DATA, "GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz")),
                           check.names = FALSE, row.names = 1))
colnames(m1) <- gsub("^X", "", colnames(m1))
sc1 <- calc_scores(m1[, intersect(as.character(a1[hr == 0 & her2 == 0]$pid), colnames(m1))])

# GSE173839 TNBC (z within 38 TNBC with pCR)
lines <- readLines(gzfile(file.path(DATA, "GSE173839_series_matrix.txt.gz")))
gf <- function(p) { h <- grep(paste0("^", p, "\t"), lines, value = TRUE); lapply(h, function(x) gsub('^"|"$', '', strsplit(x, "\t")[[1]][-1])) }
meta2 <- data.table(id = gf("!Sample_title")[[1]])
for (ch in gf("!Sample_characteristics_ch1")) { kv <- strsplit(ch, ": ", fixed = TRUE); meta2[[tolower(kv[[1]][1])]] <- sapply(kv, function(z) z[2]) }
meta2[, pcr := ifelse(pcr %in% c("0", "1"), as.integer(pcr), NA_integer_)]
tn2 <- meta2[hr == "0" & her2 == "0" & !is.na(pcr)]
dt2 <- fread(file.path(DATA, "GSE173839_expr.txt.gz"), header = TRUE)
m2 <- as.matrix(dt2[, -1, with = FALSE]); rownames(m2) <- dt2[[1]]
sc2 <- calc_scores(m2[, tn2$id])

f <- c("COL_2gene", "Elyada_myCAF", "Bagaev_CAF", "Elyada_iCAF", "IFNG_6gene")
out <- rbind(
  data.table(cohort = "GSE194040_TNBC_all362", as.data.table(as.table(round(cor(sc1[, ..f], method = "spearman"), 2)))),
  data.table(cohort = "GSE173839_TNBC_38", as.data.table(as.table(round(cor(sc2[, ..f], method = "spearman"), 2)))))
setnames(out, c("cohort", "x", "y", "rho")); out <- out[as.integer(factor(x, f)) < as.integer(factor(y, f))]
fwrite(out, file.path(RES, "v411_stromal_correlations.csv")); print(out)
