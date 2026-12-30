# Shared settings for the Visium HD analyses (analysis/01_spatial). Source from the repository root.
source("R/config.R")
VISIUM_DIR <- cfg_path("VISIUM_DIR")
REF_DIR    <- cfg_path("REF_DIR")
GENE_ORDER <- "resources/gene_order_GRCh38-2024-A.txt"   # inferCNV gene order (10x refdata-gex-GRCh38-2024-A)

# Space Ranger output of one specimen
sr_outs <- function(s, ...) file.path(VISIUM_DIR, s, "outs", ...)

# Result folders (one per analysis step, shared by all specimens)
ANN_DIR    <- res_dir("spatial", "annotation")          # RCTD, inferCNV, tumour tiles
LOUPE_DIR  <- res_dir("spatial", "annotation", "loupe") # per-bin label tables (Loupe Browser CSV format)
BANKSY_DIR <- res_dir("spatial", "banksy")
IMMUNE_DIR <- res_dir("spatial", "immune_spatial")
NICHE_DIR  <- res_dir("spatial", "niche_compare")
PB_DIR     <- res_dir("spatial", "de_pseudobulk")

# P2 was captured in the opposite array orientation; x and y are negated for display only
FLIP <- c(P1 = 1, P2 = -1, P3 = 1, P4 = 1)

# Specimens to process: command-line arguments, else the default given by the script.
# Scripts that draw random numbers set the seed once and then loop over the specimens in the order given,
# so the order (and grouping) used in run_analysis.sh is part of the method.
samples_from_args <- function(default = VISIUM) { a <- commandArgs(TRUE); if (length(a)) a else default }

ts <- function(...) cat(format(Sys.time(), "[%F %T]"), ..., "\n")

# RCTD label of a bin: singlet / doublet -> first type; reject -> Unassigned; below the UMI floor -> Low_UMI
lab_of <- function(x) ifelse(x$spot_class %in% c("singlet", "doublet_certain", "doublet_uncertain"), x$first_type,
                             ifelse(x$spot_class == "Low_UMI", "Low_UMI", "Unassigned"))
EPI <- c("Malignant", "Luminal_HR", "Luminal_secretory", "Basal_myoepithelial")   # epithelial L2 labels

# Focal units for the within-specimen topography (07-09).
#   non-pCR: CNV-defined tumour; P3 has two nests analysed separately (the other nest's bins are excluded)
#   pCR    : regression bed = BANKSY foamy-macrophage domains (P1 D2 + D7; P2 D4 + D6);
#            P2_bedwide adds the fibrotic rim D2 (sensitivity analysis only)
UNITS <- list(
  P4_tumor   = list(s = "P4", type = "non-pCR", clone = NULL),
  P3_9q      = list(s = "P3", type = "non-pCR", clone = "Tumor_9q-", other = "Tumor_6p-6q+1q+"),
  P3_6p      = list(s = "P3", type = "non-pCR", clone = "Tumor_6p-6q+1q+", other = "Tumor_9q-"),
  P1_bed     = list(s = "P1", type = "pCR", domains = c(2, 7)),
  P2_bed     = list(s = "P2", type = "pCR", domains = c(4, 6)),
  P2_bedwide = list(s = "P2", type = "pCR", domains = c(2, 4, 6)))
MAIN_UNITS <- c("P4_tumor", "P3_9q", "P3_6p", "P1_bed", "P2_bed")

# Combine a result table written by one batch with the rows of specimens run in another batch
keep_others <- function(new, f, col = "sample") {
  if (!file.exists(f)) return(new)
  old <- if (grepl("[.]rds$", f)) readRDS(f) else data.table::fread(f)
  data.table::rbindlist(list(old[!old[[col]] %in% unique(new[[col]])], new), fill = TRUE)
}
