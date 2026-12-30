#!/usr/bin/env Rscript
# LM22 relative fractions (%) of the four QC-pass biopsies (Table S3, Fig S1) from the CIBERSORTx portal output
# Input : results/bulk/cibersortx/CIBERSORTx_Results.csv (relative mode; see 03_cibersortx_mixture.R)
# Output: results/bulk/cibersortx/cibersortx_fractions_pct.csv
suppressPackageStartupMessages(library(data.table))
source("R/config.R"); source("R/bulk_io.R")
OUT <- res_dir("bulk", "cibersortx")

qc   <- read_bulk_qc()
keep <- SAMPLES[assay == "bulk_rnaseq" & code %in% qc[qc_pass == TRUE, SampleID], code]
cx <- fread(file.path(OUT, "CIBERSORTx_Results.csv"))
ct <- names(cx)[2:23]                                   # the 22 LM22 cell types
cx <- cx[match(keep, Mixture)]
tab <- data.table(cell_type = ct, round(100 * t(as.matrix(cx[, ..ct])), 1))
setnames(tab, 2:ncol(tab), keep)
fwrite(tab, file.path(OUT, "cibersortx_fractions_pct.csv")); print(tab)
