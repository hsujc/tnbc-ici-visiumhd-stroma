# Shared paths and sample sheet. Every script sources this file from the repository root:
#   source("R/config.R")
# Paths come from environment variables set in config/config.sh (see config/config.example.sh).

cfg_path <- function(var, required = TRUE) {
  v <- Sys.getenv(var)
  if (!nzchar(v) && required) stop(sprintf("environment variable %s is not set; source config/config.sh first", var), call. = FALSE)
  v
}

PROJECT_DIR <- cfg_path("PROJECT_DIR")
PUBLIC_DIR  <- cfg_path("PUBLIC_DIR")
N_CORES     <- as.integer(Sys.getenv("N_CORES", "16"))

RESULTS_DIR <- file.path(PROJECT_DIR, "results")
FIGURES_DIR <- file.path(PROJECT_DIR, "figures")

res_dir <- function(...) { d <- file.path(RESULTS_DIR, ...); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }
fig_dir <- function(...) { d <- file.path(FIGURES_DIR, ...); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }

SAMPLES  <- data.table::fread("config/samples.tsv")
VISIUM   <- SAMPLES[assay == "visium_hd", code]
BULK     <- SAMPLES[assay == "bulk_rnaseq", code]
RESPONSE <- setNames(SAMPLES$response, SAMPLES$code)
