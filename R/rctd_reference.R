# Helpers for the annotated breast single-cell reference (analysis/00_reference)
#   <REF_DIR>/<name>_counts_for_deconvolution.rds : SingleCellExperiment of training cells (raw counts, label_L1, label_L2)
#   <REF_DIR>/label_mapping_final.csv              : author label -> L1 / L2

# spacexr Reference at L1 or L2, labels with < min_cells training cells dropped, genes optionally restricted
ref_rctd_reference <- function(ref_dir, level = c("L1", "L2"), min_cells = 25, genes = NULL) {
  level <- match.arg(level)
  f <- file.path(ref_dir, paste0(basename(normalizePath(ref_dir)), "_counts_for_deconvolution.rds"))
  sce <- readRDS(f)
  lab <- SummarizedExperiment::colData(sce)[[paste0("label_", level)]]
  ok  <- !is.na(lab)
  tab <- table(lab[ok]); ok <- ok & lab %in% names(tab)[tab >= min_cells]
  cnt <- SummarizedExperiment::assay(sce, "counts")[, ok]
  if (!is.null(genes)) cnt <- cnt[intersect(rownames(cnt), genes), ]
  ct  <- factor(lab[ok]); names(ct) <- colnames(cnt)
  spacexr::Reference(cnt, ct, nUMI = setNames(Matrix::colSums(cnt), colnames(cnt)))
}

# L2 label -> L1 label (label_mapping_final.csv); NA when the L2 label is missing or not mapped.
# For this reference the final L1 call of a bin is the L1 parent of its L2 call (l1_from_l2 = true):
# in held-out cells this gave higher L1 accuracy than a direct L1 fit (rare L2 states are diluted at L1).
ref_l1_from_l2 <- function(labels_L2, ref_dir) {
  mp <- utils::read.csv(file.path(ref_dir, "label_mapping_final.csv"), check.names = FALSE)
  mp <- unique(mp[mp$keep %in% TRUE & !is.na(mp$label_L2) & mp$label_L2 != "", c("label_L2", "label_L1")])
  if (anyDuplicated(mp$label_L2)) stop("an L2 label maps to more than one L1 label in label_mapping_final.csv")
  unname(stats::setNames(mp$label_L1, mp$label_L2)[labels_L2])
}
