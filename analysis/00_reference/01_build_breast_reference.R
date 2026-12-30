#!/usr/bin/env Rscript
# Annotated human breast single-cell reference (Breast_ref_v1.2) for RCTD: tumour microenvironment, malignant and
# normal epithelium, adipocytes. Author annotations from CZ CELLxGENE Discover are used without re-annotation.
#   A  global breast cancer atlas: non-epithelial cells only (its epi_* clusters mix normal and malignant epithelium,
#      checked against Wu 2021); the wu_natgen_2021 batch is dropped (duplicate of B); the other 7 studies are sources
#   B  Wu 2021: malignant epithelium (author inferCNV), normal epithelium and microenvironment
#   C  HBCA epithelial (Reed 2024): normal breast epithelium (basal-myoepithelial / LHS / LASP)
#   D  HTAPP (Klughammer 2024, fresh scRNA): malignant cells only (MBC, MBC_stem-like, MBC_chondroid); mostly liver
#      metastases, so cells with > 5% UMI from 20 hepatocyte genes are removed (ambient RNA)
#   E  HBCA snRNA (Kumar 2023): normal breast nuclei including adipocytes
#   F  Bhat-Nakshatri 2024 snRNA: normal breast nuclei including Adi-1 / Adi-2
#   L2 merges follow a cross-tabulation of Wu 2021 author labels x atlas labels on the same cells (notes in the map).
#   Sampling: up to 4,000 cells per source x author label (malignant: 250 per patient), then per source x label
#   200 held-out and up to 3,000 training cells (labels with < 20 cells dropped). Training cells: 317,033; 11 L1, 29 L2.
#   Output ($REF_DIR): Breast_ref_v1.2_counts_for_deconvolution.rds (training cells, raw counts, labels),
#     label_mapping_final.csv, annotation_defaults.json (final L1 = L1 parent of the L2 call)
# Note: in the reference used for the paper the source names of C and E were first swapped and corrected on
# 2026-12-15 (strings only); the names below are the corrected ones, and cells, counts and labels are identical.
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(SingleCellExperiment) })
source("R/config.R"); source("R/h5ad_io.R")
out_dir <- cfg_path("REF_DIR"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
raw <- file.path(PUBLIC_DIR, "cellxgene")
name <- "Breast_ref_v1.2"
pre_cap <- 4000; mal_cap_per_donor <- 250
PARAMS <- list(train_cap_per_label = 3000, holdout_per_label = 200, min_cells_per_label = 20)
set.seed(20261007)
fA <- file.path(raw, "A_global_atlas_de5416ef.h5ad")
fB <- file.path(raw, "B_Wu2021_9fddb063.h5ad")
fC <- file.path(raw, "C_HBCA_Reed2024_epithelial_975e13b6.h5ad")
fD <- file.path(raw, "D_HTAPP_Klughammer2024_6c87755e.h5ad")
fE <- file.path(raw, "E_Kumar2023_HBCA_snRNA_7f08cbcc.h5ad")
fF <- file.path(raw, "F_BhatNakshatri2024_snRNA_61af564d.h5ad")

M <- function(db, orig, L1, L2, keep = TRUE, note = "") data.table(database = db, label_orig = orig, label_L1 = L1, label_L2 = L2, keep = keep, note = note)
xA <- "cross-check: low or mixed match to Wu"
map <- rbind(
  ## ---- A. global atlas (non-epithelial) ----
  M("Atlas", "CD4_Naive", "T_NK", "CD4_Naive"), M("Atlas", "CD4_Tem", "T_NK", "CD4_Tem"),
  M("Atlas", "CD4_Treg", "T_NK", "Treg"), M("Atlas", "CD4_Tfh", "T_NK", "Tfh"),
  M("Atlas", "CD4_Th", "T_NK", NA, note = "few cells, ill-defined -> L1 only"),
  M("Atlas", "CD8_Tem", "T_NK", "CD8_Tem"), M("Atlas", "CD8_Tex", "T_NK", "CD8_Tex"),
  M("Atlas", "CD8_Isg", "T_NK", NA, note = "interferon-high state -> L1 only"),
  M("Atlas", "T_Prolif.", NA, NA, FALSE, "proliferating T cells, excluded"),
  M("Atlas", "NK", "T_NK", "NK"), M("Atlas", "NK_rNK", "T_NK", "NK"), M("Atlas", "NK_Cyto.", "T_NK", "NK"),
  M("Atlas", "B_Naive", "B", "B", note = "B subtypes do not match Wu (naive / memory mixed) -> L2 merged as B"),
  M("Atlas", "B_ACB", "B", "B"), M("Atlas", "B_Cell", "B", "B"), M("Atlas", "B_IFIT", "B", "B"),
  M("Atlas", "B_GCB", "B", "B_GC"),
  M("Atlas", "Plasma_IgG", "Plasma", "Plasma"),
  M("Atlas", "Mac/Mono", "Myeloid", "Macrophage_Monocyte", note = "macrophage / monocyte states mixed against Wu -> merged"),
  M("Atlas", "Mac_RTM_LA", "Myeloid", "Macrophage_Monocyte"), M("Atlas", "Mac_RTM_IFN", "Myeloid", "Macrophage_Monocyte"),
  M("Atlas", "Mac_RTM_MT", "Myeloid", "Macrophage_Monocyte"), M("Atlas", "Mac_LA", "Myeloid", "Macrophage_Monocyte"),
  M("Atlas", "Mac_IFN", "Myeloid", "Macrophage_Monocyte"), M("Atlas", "Mac_Anti.", "Myeloid", "Macrophage_Monocyte"),
  M("Atlas", "Mac_ES", "Myeloid", "Macrophage_Monocyte"),
  M("Atlas", "cDC2", "Myeloid", NA, note = "64% of Wu monocytes fall here -> L1 only"),
  M("Atlas", "cDC1", "Myeloid", "cDC1"), M("Atlas", "mDC", "Myeloid", "mregDC"), M("Atlas", "pDC", "Myeloid", "pDC"),
  M("Atlas", "Mast", "Mast", "Mast"),
  M("Atlas", "CAFs (DPT+)", "Fibroblast", "CAF_iCAF", note = "Wu iCAF-like maps to DPT+ / PI16+ (~80%)"),
  M("Atlas", "CAFs (PI16+)", "Fibroblast", "CAF_iCAF"),
  M("Atlas", "CAFs (COL11A1+)", "Fibroblast", "CAF_myCAF", note = "Wu myCAF-like maps to LAMP5 / COL11A1+ (~78%)"),
  M("Atlas", "CAFs (LAMP5)", "Fibroblast", "CAF_myCAF"),
  M("Atlas", "CAFs (CA12+)", "Fibroblast", NA, note = "no counterpart -> L1 only"),
  M("Atlas", "Myofibroblast", "Fibroblast", NA, note = "25% of Wu PVL fall here -> L1 only"),
  M("Atlas", "Prolif Stromal", NA, NA, FALSE, "proliferating stromal cells, excluded"),
  M("Atlas", "VSMC", "Mural", "VSMC"), M("Atlas", "PCs (ECM)", "Mural", "Pericyte"),
  M("Atlas", "Endo Arter.", "Endothelial", "Endo_arterial"), M("Atlas", "Endo Capil.", "Endothelial", "Endo_capillary"),
  M("Atlas", "Endo Ven.", "Endothelial", "Endo_venous"), M("Atlas", "Endo Lymph.", "Endothelial", "Endo_lymphatic"),
  M("Atlas", "Endo Imm.", "Endothelial", NA, note = "ill-defined -> L1 only"),
  ## ---- B. Wu 2021 (celltype_subset) ----
  M("Wu2021", "Cancer LumA SC", "Malignant", "Malignant", note = "malignant by author inferCNV; molecular subtypes not separated"),
  M("Wu2021", "Cancer LumB SC", "Malignant", "Malignant"), M("Wu2021", "Cancer Her2 SC", "Malignant", "Malignant"),
  M("Wu2021", "Cancer Basal SC", "Malignant", "Malignant"), M("Wu2021", "Cancer Cycling", "Malignant", "Malignant"),
  M("Wu2021", "Luminal Progenitors", "Epithelial_normal", "Luminal_secretory", note = "luminal progenitor = LASP / LumSec"),
  M("Wu2021", "Mature Luminal", "Epithelial_normal", "Luminal_HR", note = "mature luminal = LHS / LumHR"),
  M("Wu2021", "Myoepithelial", "Epithelial_normal", "Basal_myoepithelial"),
  M("Wu2021", "T_cells_c0_CD4+_CCR7", "T_NK", "CD4_Naive"),
  M("Wu2021", "T_cells_c1_CD4+_IL7R", "T_NK", NA, note = xA),
  M("Wu2021", "T_cells_c2_CD4+_T-regs_FOXP3", "T_NK", "Treg"),
  M("Wu2021", "T_cells_c3_CD4+_Tfh_CXCL13", "T_NK", "Tfh"),
  M("Wu2021", "T_cells_c4_CD8+_ZFP36", "T_NK", NA, note = xA),
  M("Wu2021", "T_cells_c5_CD8+_GZMK", "T_NK", "CD8_Tem"), M("Wu2021", "T_cells_c7_CD8+_IFNG", "T_NK", "CD8_Tem"),
  M("Wu2021", "T_cells_c8_CD8+_LAG3", "T_NK", "CD8_Tex"),
  M("Wu2021", "T_cells_c6_IFIT1", "T_NK", NA, note = "interferon-high state -> L1 only"),
  M("Wu2021", "T_cells_c9_NK_cells_AREG", "T_NK", "NK"),
  M("Wu2021", "T_cells_c10_NKT_cells_FCGR3A", "T_NK", NA, note = "NKT -> L1 only"),
  M("Wu2021", "T_cells_c11_MKI67", NA, NA, FALSE, "proliferating T cells, excluded"),
  M("Wu2021", "B cells Memory", "B", "B"), M("Wu2021", "B cells Naive", "B", "B"),
  M("Wu2021", "Plasma cells", "Plasma", "Plasma"),
  M("Wu2021", "Myeloid_c10_Macrophage_1_EGR1", "Myeloid", "Macrophage_Monocyte"),
  M("Wu2021", "Myeloid_c9_Macrophage_2_CXCL10", "Myeloid", "Macrophage_Monocyte"),
  M("Wu2021", "Myeloid_c5_Macrophage_3_SIGLEC1", "Myeloid", "Macrophage_Monocyte"),
  M("Wu2021", "Myeloid_c1_LAM1_FABP5", "Myeloid", "Macrophage_Monocyte"),
  M("Wu2021", "Myeloid_c2_LAM2_APOE", "Myeloid", "Macrophage_Monocyte"),
  M("Wu2021", "Myeloid_c12_Monocyte_1_IL1B", "Myeloid", "Macrophage_Monocyte"),
  M("Wu2021", "Myeloid_c8_Monocyte_2_S100A9", "Myeloid", "Macrophage_Monocyte"),
  M("Wu2021", "Myeloid_c7_Monocyte_3_FCGR3A", "Myeloid", "Macrophage_Monocyte"),
  M("Wu2021", "Myeloid_c11_cDC2_CD1C", "Myeloid", "cDC2"),
  M("Wu2021", "Myeloid_c3_cDC1_CLEC9A", "Myeloid", "cDC1"),
  M("Wu2021", "Myeloid_c4_DCs_pDC_IRF7", "Myeloid", "pDC"),
  M("Wu2021", "Myeloid_c0_DC_LAMP3", "Myeloid", "mregDC"),
  M("Wu2021", "Cycling_Myeloid", NA, NA, FALSE, "proliferating myeloid cells, excluded"),
  M("Wu2021", "CAFs MSC iCAF-like s1", "Fibroblast", "CAF_iCAF"), M("Wu2021", "CAFs MSC iCAF-like s2", "Fibroblast", "CAF_iCAF"),
  M("Wu2021", "CAFs myCAF-like s4", "Fibroblast", "CAF_myCAF"), M("Wu2021", "CAFs myCAF-like s5", "Fibroblast", "CAF_myCAF"),
  M("Wu2021", "CAFs Transitioning s3", "Fibroblast", NA, note = "transitional -> L1 only"),
  M("Wu2021", "PVL Differentiated s3", "Mural", "VSMC", note = "atlas match VSMC 71%"),
  M("Wu2021", "PVL Immature s1", "Mural", "Pericyte", note = "atlas match PCs 68%"),
  M("Wu2021", "PVL Immature s2", "Mural", "Pericyte"),
  M("Wu2021", "Cycling PVL", NA, NA, FALSE, "few cells, excluded"),
  M("Wu2021", "Endothelial ACKR1", "Endothelial", "Endo_venous", note = "atlas match Endo Ven. 63%"),
  M("Wu2021", "Endothelial CXCL12", "Endothelial", "Endo_arterial", note = "atlas match Endo Arter. 56%"),
  M("Wu2021", "Endothelial RGS5", "Endothelial", NA, note = xA),
  M("Wu2021", "Endothelial Lymphatic LYVE1", "Endothelial", "Endo_lymphatic"),
  ## ---- C. HBCA epithelial (level1) ----
  M("HBCA", "Luminal adaptive secretory precurser", "Epithelial_normal", "Luminal_secretory"),
  M("HBCA", "Luminal hormone sensing", "Epithelial_normal", "Luminal_HR"),
  M("HBCA", "Basal-myoepithelial", "Epithelial_normal", "Basal_myoepithelial"),
  M("HBCA", "DDC1", NA, NA, FALSE, "author-labelled doublet-like, excluded"), M("HBCA", "DDC2", NA, NA, FALSE, "author-labelled doublet-like, excluded"),
  M("HBCA", "stripped_nuclei", NA, NA, FALSE, "excluded"), M("HBCA", "Doublet", NA, NA, FALSE, "excluded"),
  ## ---- D. HTAPP (author_cell_type; malignant only) ----
  M("HTAPP", "MBC", "Malignant", "Malignant", note = "metastatic breast cancer cells called by author CNV"),
  M("HTAPP", "MBC_stem-like", "Malignant", "Malignant"), M("HTAPP", "MBC_chondroid", "Malignant", "Malignant"),
  M("HTAPP", "T", NA, NA, FALSE, "metastatic-site microenvironment, excluded"), M("HTAPP", "Macrophage", NA, NA, FALSE, "metastatic-site microenvironment, excluded"),
  M("HTAPP", "Fibroblast", NA, NA, FALSE, "metastatic-site microenvironment, excluded"), M("HTAPP", "Endothelial", NA, NA, FALSE, "metastatic-site microenvironment, excluded"),
  M("HTAPP", "NK", NA, NA, FALSE, "metastatic-site microenvironment, excluded"), M("HTAPP", "Monocyte", NA, NA, FALSE, "metastatic-site microenvironment, excluded"),
  M("HTAPP", "B_plasma", NA, NA, FALSE, "metastatic-site microenvironment, excluded"), M("HTAPP", "B", NA, NA, FALSE, "metastatic-site microenvironment, excluded"),
  M("HTAPP", "Hepatocyte", NA, NA, FALSE, "metastatic-site tissue, excluded"), M("HTAPP", "Erythrocyte", NA, NA, FALSE, "excluded"),
  M("HTAPP", "Keratinocyte", NA, NA, FALSE, "metastatic-site tissue, excluded"), M("HTAPP", "Chondrocyte", NA, NA, FALSE, "metastatic-site tissue, excluded"),
  M("HTAPP", "Mast", NA, NA, FALSE, "metastatic-site microenvironment, excluded"), M("HTAPP", "Neutrophil", NA, NA, FALSE, "excluded"),
  ## ---- E. Kumar 2023 snRNA (author_cell_type) ----
  M("Kumar2023sn", "Adipocytes", "Adipocyte", "Adipocyte", note = "snRNA; adipocytes absent from scRNA sources"),
  M("Kumar2023sn", "LumHR", "Epithelial_normal", "Luminal_HR"), M("Kumar2023sn", "LumSec", "Epithelial_normal", "Luminal_secretory"),
  M("Kumar2023sn", "Basal", "Epithelial_normal", "Basal_myoepithelial"),
  M("Kumar2023sn", "Fibroblasts", "Fibroblast", NA, note = "normal breast fibroblasts (not CAF) -> L1 only"),
  M("Kumar2023sn", "Vascular", "Endothelial", NA, note = "not split into arterial / capillary / venous -> L1 only"),
  M("Kumar2023sn", "Lymphatic", "Endothelial", "Endo_lymphatic"),
  M("Kumar2023sn", "Pericytes", "Mural", "Pericyte"),
  M("Kumar2023sn", "Myeloid", "Myeloid", NA, note = "not subdivided -> L1 only"),
  M("Kumar2023sn", "T-cells", "T_NK", NA, note = "not subdivided -> L1 only"),
  M("Kumar2023sn", "Mast", "Mast", "Mast"),
  ## ---- F. Bhat-Nakshatri 2024 snRNA (author_cell_type) ----
  M("BhatNakshatri2024sn", "Adi-1", "Adipocyte", "Adipocyte", note = "snRNA; Adi-1 / Adi-2 merged"),
  M("BhatNakshatri2024sn", "Adi-2", "Adipocyte", "Adipocyte"),
  M("BhatNakshatri2024sn", "LHS", "Epithelial_normal", "Luminal_HR"), M("BhatNakshatri2024sn", "LASP", "Epithelial_normal", "Luminal_secretory"),
  M("BhatNakshatri2024sn", "BM", "Epithelial_normal", "Basal_myoepithelial"),
  M("BhatNakshatri2024sn", "Fibroblasts", "Fibroblast", NA, note = "normal breast fibroblasts (not CAF) -> L1 only"),
  M("BhatNakshatri2024sn", "Endo-1", "Endothelial", NA, note = "L1 only"), M("BhatNakshatri2024sn", "Endo-2", "Endothelial", NA, note = "L1 only"),
  M("BhatNakshatri2024sn", "T-cells", "T_NK", NA, note = "not subdivided -> L1 only"),
  M("BhatNakshatri2024sn", "Macrophages", "Myeloid", "Macrophage_Monocyte"))

## ---- read obs, merge labels, pre-sample ----
oA <- h5ad_obs(fA, c("author_cell_type", "batch", "donor_id"))
oB <- h5ad_obs(fB, c("celltype_subset", "donor_id"))
oC <- h5ad_obs(fC, c("level1", "donor_id"))
oD <- h5ad_obs(fD, c("author_cell_type", "donor_id", "tissue"))
oE <- h5ad_obs(fE, c("author_cell_type", "donor_id"))
oF <- h5ad_obs(fF, c("author_cell_type", "donor_id"))
mA <- data.table(row = seq_len(nrow(oA)), orig_id = rownames(oA), database = "Atlas", source = paste0("Atlas_", oA$batch),
                 donor = oA$donor_id, label_orig = oA$author_cell_type)
mA <- mA[source != "Atlas_wu_natgen_2021" & !grepl("^epi_", label_orig)]
mB <- data.table(row = seq_len(nrow(oB)), orig_id = rownames(oB), database = "Wu2021", source = "Wu2021", donor = oB$donor_id, label_orig = oB$celltype_subset)
mC <- data.table(row = seq_len(nrow(oC)), orig_id = rownames(oC), database = "HBCA", source = "HBCA_Reed2024", donor = oC$donor_id, label_orig = oC$level1)
mD <- data.table(row = seq_len(nrow(oD)), orig_id = rownames(oD), database = "HTAPP", source = "HTAPP_Klughammer2024", donor = oD$donor_id, label_orig = oD$author_cell_type)
mE <- data.table(row = seq_len(nrow(oE)), orig_id = rownames(oE), database = "Kumar2023sn", source = "Kumar2023_HBCA_sn", donor = oE$donor_id, label_orig = oE$author_cell_type)
mF <- data.table(row = seq_len(nrow(oF)), orig_id = rownames(oF), database = "BhatNakshatri2024sn", source = "BhatNakshatri2024_sn", donor = oF$donor_id, label_orig = oF$author_cell_type)
meta_all <- rbind(mA, mB, mC, mD, mE, mF)
meta_all <- merge(meta_all, map[, .(database, label_orig, label_L1, label_L2, keep)], by = c("database", "label_orig"), all.x = TRUE, sort = FALSE)
if (anyNA(meta_all$keep)) { print(unique(meta_all[is.na(keep), .(database, label_orig)])); stop("unmapped author labels") }
st <- meta_all[, .(n_total = .N, n_donors = uniqueN(donor)), by = .(database, source, label_orig)]
mapping <- merge(st, map, by = c("database", "label_orig"), sort = FALSE)
setcolorder(mapping, c("database", "source", "label_orig", "n_total", "n_donors", "label_L1", "label_L2", "keep", "note"))
setorder(mapping, database, source, -n_total)
meta <- meta_all[keep == TRUE & label_L1 != "Malignant"][, .SD[sample(.N, min(.N, pre_cap))], by = .(source, label_orig)]
# malignant cells: at most mal_cap_per_donor per patient (HTAPP oversampled 2x, capped after the ambient QC)
malw <- meta_all[keep == TRUE & label_L1 == "Malignant"][, .SD[sample(.N, min(.N, mal_cap_per_donor * ifelse(database[1] == "HTAPP", 2, 1)))], by = .(source, donor)]
meta <- rbind(meta, malw, use.names = TRUE)
message("cells after sampling: ", nrow(meta))

## ---- read counts of the sampled cells ----
rd <- function(f, db) { mm <- meta[database == db]; m <- h5ad_counts_subset(f, mm$row)
  m <- m[, match(mm$orig_id, colnames(m))]; colnames(m) <- paste0(db, "__", mm$orig_id); m }
cA <- rd(fA, "Atlas"); check_raw_counts(cA, "Atlas")
cB <- rd(fB, "Wu2021"); check_raw_counts(cB, "Wu2021")
cC <- rd(fC, "HBCA"); check_raw_counts(cC, "HBCA")
cD <- rd(fD, "HTAPP"); check_raw_counts(cD, "HTAPP")
cE <- rd(fE, "Kumar2023sn"); check_raw_counts(cE, "Kumar2023sn")
cF <- rd(fF, "BhatNakshatri2024sn"); check_raw_counts(cF, "BhatNakshatri2024sn")
meta[, cell_id := paste0(database, "__", orig_id)]
# hepatocyte ambient-RNA QC of HTAPP malignant cells
hep_genes <- intersect(c("ALB", "APOA1", "APOA2", "APOC3", "APOH", "HP", "SERPINA1", "TF", "FGB", "FGA", "FGG", "AHSG",
                         "TTR", "RBP4", "APOB", "CYP2E1", "HPX", "ORM1", "SAA1", "CRP"), rownames(cD))
hf <- Matrix::colSums(cD[hep_genes, ]) / pmax(1, Matrix::colSums(cD))
drop_ids <- colnames(cD)[hf > 0.05]
meta <- meta[!cell_id %in% drop_ids]
meta <- rbind(meta[database != "HTAPP"], meta[database == "HTAPP"][, .SD[seq_len(min(.N, mal_cap_per_donor))], by = donor], use.names = TRUE)
cD <- cD[, colnames(cD) %in% meta$cell_id]
genes <- Reduce(intersect, list(rownames(cA), rownames(cB), rownames(cC), rownames(cD), rownames(cE), rownames(cF)))
counts <- do.call(cbind, list(cA[genes, ], cB[genes, ], cC[genes, ], cD[genes, ], cE[genes, ], cF[genes, ]))[, meta$cell_id]
rm(cA, cB, cC, cD, cE, cF); gc()
counts <- counts[Matrix::rowSums(counts) > 0, ]

## ---- held-out / training split per source x label (L2, else L1) ----
set.seed(20261007)
meta[, grp := ifelse(is.na(label_L2), paste0(label_L1, "|"), paste0(label_L1, "|", label_L2))]
meta[, split := "unused"]
for (k in unique(meta[, paste(source, grp, sep = "##")])) {
  ix <- which(meta[, paste(source, grp, sep = "##")] == k); n <- length(ix)
  if (n < PARAMS$min_cells_per_label) { meta[ix, split := "dropped_small"]; next }
  ix <- sample(ix)
  nh <- min(PARAMS$holdout_per_label, floor(n * 0.2))
  if (nh > 0) meta[ix[seq_len(nh)], split := "holdout"]
  tr <- ix[-seq_len(nh)]; if (nh == 0) tr <- ix
  tr <- head(tr, PARAMS$train_cap_per_label)
  meta[tr, split := "train"]
}
tr_ix <- which(meta$split == "train")
cd <- as.data.frame(meta[tr_ix, .(cell_id, source, donor, label_orig, label_L1, label_L2)]); rownames(cd) <- cd$cell_id
sce <- SingleCellExperiment(list(counts = counts[, tr_ix]), colData = S4Vectors::DataFrame(cd))
saveRDS(sce, file.path(out_dir, paste0(name, "_counts_for_deconvolution.rds")))
fwrite(mapping, file.path(out_dir, "label_mapping_final.csv"), bom = TRUE)
writeLines('{\n "l1_from_l2": true\n}', file.path(out_dir, "annotation_defaults.json"))
cat("training cells:", ncol(sce), "| L1:", uniqueN(na.omit(cd$label_L1)), "| L2:", uniqueN(na.omit(cd$label_L2)), "\n")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_build.txt"))
