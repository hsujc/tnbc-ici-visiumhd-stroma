#!/usr/bin/env Rscript
# ESTIMATE stromal / immune scores of the four QC-pass pre-treatment biopsies (Table S2)
#   Input: featureCounts protein-coding non-mitochondrial TPM (same as 01 ssGSEA), log2(TPM + 1),
#          tidyestimate on the ESTIMATE common genes (alias lookup on). RNA-seq input, so tumour purity
#          (Affymetrix-calibrated) is not reported.
# Output: results/bulk/S2_ESTIMATE_scores.csv
suppressPackageStartupMessages({ library(data.table); library(tidyestimate); library(org.Hs.eg.db); library(AnnotationDbi) })
source("R/config.R"); source("R/bulk_io.R")
OUT <- res_dir("bulk")

qc   <- read_bulk_qc()
keep <- SAMPLES[assay == "bulk_rnaseq" & code %in% qc[qc_pass == TRUE, SampleID], code]

fc  <- read_featurecounts()
ann <- as.data.table(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, fc$Geneid, c("SYMBOL", "GENETYPE"), "ENSEMBL")))
ann <- ann[!is.na(SYMBOL)][, if (uniqueN(SYMBOL) == 1) .SD[1], by = ENSEMBL]
fc[, `:=`(Symbol = ann$SYMBOL[match(Geneid, ann$ENSEMBL)], gtype = ann$GENETYPE[match(Geneid, ann$ENSEMBL)], chr = sub(";.*", "", Chr))]
pc  <- fc[gtype == "protein-coding" & !is.na(Symbol) & chr != "MT"]
rpk <- as.matrix(pc[, keep, with = FALSE]) / (pc$Length / 1e3)
tpm <- rowsum(sweep(rpk, 2, colSums(rpk), "/") * 1e6, pc$Symbol)

common <- filter_common_genes(as.data.frame(log2(tpm + 1)), id = "hgnc_symbol", tidy = FALSE, tell_missing = FALSE, find_alias = TRUE)
est <- as.data.table(estimate_score(common, is_affymetrix = FALSE))[match(keep, sample)]
S2  <- data.table(`Study code` = est$sample, Response = RESPONSE[est$sample],
                  `Stromal score` = round(est$stromal, 1), `Immune score` = round(est$immune, 1),
                  `ESTIMATE score` = round(est$estimate, 1), `Common genes used` = nrow(common))
fwrite(S2, file.path(OUT, "S2_ESTIMATE_scores.csv")); print(S2)
