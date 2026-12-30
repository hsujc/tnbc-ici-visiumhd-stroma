#!/usr/bin/env Rscript
# CIBERSORTx mixture file for the institutional biopsies (all six sequenced libraries, as run)
#   featureCounts protein-coding non-mitochondrial TPM, restricted to the fixed gene universe
#   (resources/cibersortx_gene_universe.csv: GSE194040 Agilent ∩ institutional gene names ∩ protein-coding,
#   NCBI Entrez IDs), duplicate Entrez IDs resolved by the higher mean, rescaled to 1e6, HUGO symbols,
#   linear scale as CIBERSORTx requires.
# The mixture was then run on the CIBERSORTx web portal (https://cibersortx.stanford.edu):
#   Impute Cell Fractions, signature matrix LM22, B-mode batch correction, quantile normalisation disabled,
#   100 permutations, relative mode. Save the portal output as results/bulk/cibersortx/CIBERSORTx_Results.csv
#   and run 04_cibersortx_fractions.R.
# Output: results/bulk/cibersortx/bulk_featureCounts_TPM_mixture.txt
suppressPackageStartupMessages({ library(data.table); library(org.Hs.eg.db); library(AnnotationDbi) })
source("R/config.R"); source("R/bulk_io.R")
OUT <- res_dir("bulk", "cibersortx")

uni <- fread("resources/cibersortx_gene_universe.csv", colClasses = list(character = "entrez"))
to_universe <- function(M, entrez) {
  keep <- !is.na(entrez) & entrez %in% uni$entrez
  M <- M[keep, , drop = FALSE]; entrez <- entrez[keep]
  o <- order(-rowMeans(M)); M <- M[o, , drop = FALSE]; entrez <- entrez[o]
  M <- M[!duplicated(entrez), , drop = FALSE]; rownames(M) <- entrez[!duplicated(entrez)]; M
}

fc  <- read_featurecounts()
dsm <- names(fc)[7:ncol(fc)]
an  <- as.data.table(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, fc$Geneid, c("ENTREZID", "GENETYPE"), "ENSEMBL")))
an  <- an[!is.na(ENTREZID)][, if (uniqueN(ENTREZID) == 1) .SD[1], by = ENSEMBL]
fc[, `:=`(entrez = an$ENTREZID[match(Geneid, an$ENSEMBL)], gtype = an$GENETYPE[match(Geneid, an$ENSEMBL)],
          chr = sub(";.*", "", Chr))]
pc  <- fc[gtype == "protein-coding" & chr != "MT"]
rpk <- as.matrix(pc[, ..dsm]) / (pc$Length / 1e3)
tpm <- to_universe(sweep(rpk, 2, colSums(rpk), "/") * 1e6, pc$entrez)
tpm <- sweep(tpm, 2, colSums(tpm), "/") * 1e6

d <- data.table(Gene = uni$symbol[match(rownames(tpm), uni$entrez)], signif(tpm, 5))
stopifnot(!anyNA(d), !anyDuplicated(d$Gene))
fwrite(d, file.path(OUT, "bulk_featureCounts_TPM_mixture.txt"), sep = "\t")
cat(sprintf("mixture: %d genes x %d samples\n", nrow(d), ncol(d) - 1))
