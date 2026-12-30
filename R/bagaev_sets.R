# Bagaev et al. Cancer Cell 2021 (PMID 34019806) functional gene expression signatures, read from the file
# published by BostonGene (downloaded by workflow/00_download_public.sh). The signatures are not redistributed here:
# their licence allows academic and non-profit use only (https://github.com/BostonGene/MFP/blob/master/LICENSE).
# Returns a named list, names prefixed with "Bagaev_". Requires R/config.R.
read_bagaev <- function(file = file.path(PUBLIC_DIR, "BostonGene_MFP", "gene_signatures.gmt")) {
  if (!file.exists(file)) stop(file, " not found; run workflow/00_download_public.sh first", call. = FALSE)
  f <- strsplit(readLines(file), "\t")
  s <- setNames(lapply(f, function(x) unique(x[-(1:2)])), paste0("Bagaev_", vapply(f, `[`, "", 1)))
  stopifnot(length(s) == 29, length(s$Bagaev_CAF) == 19)
  s
}
