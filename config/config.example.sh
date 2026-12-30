# Copy to config/config.sh, edit the paths, then `source config/config.sh` before running anything.
# Every script reads its inputs and writes its outputs through these variables only.

# Output root: results/ and figures/ are created below it
export PROJECT_DIR=/path/to/project

# Public data downloaded by workflow/00_download_public.sh (GEO, TCGA, CELLxGENE)
export PUBLIC_DIR=$PROJECT_DIR/public

# Visium HD: one Space Ranger output folder per specimen, named by study code
#   $VISIUM_DIR/P1/outs/binned_outputs/square_008um/filtered_feature_bc_matrix.h5, ...
export VISIUM_DIR=/path/to/spaceranger

# Annotated breast single-cell reference built by analysis/00_reference
export REF_DIR=$PROJECT_DIR/reference/Breast_ref_v1.2

# Institutional pre-treatment bulk RNA-seq (see workflow/02_bulk_processing.md)
#   featureCounts output with sample columns renamed to study codes (P5-pre, P1-pre, ...)
export BULK_COUNTS=/path/to/featureCounts.txt
#   MultiQC general stats (HISAT2 alignment rate used for the pre-specified QC rule)
export BULK_MULTIQC=/path/to/multiqc_general_stats.txt

# Threads for RCTD / BANKSY
export N_CORES=16
