#!/usr/bin/env Rscript
# One row per I-SPY2 patient from the two GSE194040 series matrices (GPL20078, GPL30493):
#   gsm, pid, gpl, hr, her2, mp, pcr, arm
# Output: $PUBLIC_DIR/GEO/GSE194040_samples_annot.csv (read by the I-SPY2 scripts)
suppressPackageStartupMessages(library(data.table))
source("R/config.R")
GEO <- file.path(PUBLIC_DIR, "GEO")

read_sm <- function(f) {
  l <- readLines(gzfile(f))
  fld <- function(p) lapply(grep(paste0("^", p, "\t"), l, value = TRUE), function(x) gsub('^"|"$', "", strsplit(x, "\t")[[1]][-1]))
  d <- data.table(gsm = fld("!Sample_geo_accession")[[1]], gpl = fld("!Sample_platform_id")[[1]])
  for (ch in fld("!Sample_characteristics_ch1")) {
    kv <- strsplit(ch, ": ", fixed = TRUE)
    d[[tolower(kv[[1]][1])]] <- vapply(kv, function(z) if (length(z) >= 2) z[2] else NA_character_, "")
  }
  d
}
a <- rbindlist(lapply(file.path(GEO, c("GSE194040-GPL20078_series_matrix.txt.gz", "GSE194040-GPL30493_series_matrix.txt.gz")), read_sm), fill = TRUE)
a <- a[, .(gsm, pid = as.integer(`patient id`), gpl, hr = as.integer(hr), her2 = as.integer(her2),
           mp = as.integer(mp), pcr = as.integer(pcr), arm)]
a <- a[order(gsm)][!duplicated(pid)]   # one row per patient (629606 was profiled on both platforms; keep the first GSM)
fwrite(a, file.path(GEO, "GSE194040_samples_annot.csv"))
print(a[hr == 0 & her2 == 0 & arm %in% c("Paclitaxel + Pembrolizumab", "Paclitaxel"), .N, by = .(arm, gpl, pcr)])
