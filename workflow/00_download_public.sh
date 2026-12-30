#!/usr/bin/env bash
# Download the public cohorts used in the pre-treatment analyses into $PUBLIC_DIR.
#   GEO   GSE194040  I-SPY2, pembrolizumab and controls (fresh-frozen Agilent, ComBat-adjusted)
#   GEO   GSE173839  I-SPY2, durvalumab/olaparib and FFPE controls
#   GEO   GSE164458  BrighTNess (RNA-seq)
#   TCGA  brca_tcga_pan_can_atlas_2018 (cBioPortal datahub)
#   MFP   Bagaev et al. 2021 gene signatures (BostonGene/MFP)
# The CELLxGENE single-cell datasets for the reference are fetched by analysis/00_reference.
set -euo pipefail
: "${PUBLIC_DIR:?source config/config.sh first}"
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series
mkdir -p "$PUBLIC_DIR/GEO" "$PUBLIC_DIR/TCGA_BRCA" "$PUBLIC_DIR/BostonGene_MFP"
cd "$PUBLIC_DIR/GEO"

get() {
  if [ ! -s "$2" ]; then curl -fsSL -o "$2.part" "$1"; mv "$2.part" "$2"; fi
  echo "ok  $2"
}

# GSE194040
get $GEO/GSE194nnn/GSE194040/suppl/GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz \
    GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz
get $GEO/GSE194nnn/GSE194040/matrix/GSE194040-GPL20078_series_matrix.txt.gz GSE194040-GPL20078_series_matrix.txt.gz
get $GEO/GSE194nnn/GSE194040/matrix/GSE194040-GPL30493_series_matrix.txt.gz GSE194040-GPL30493_series_matrix.txt.gz

# GSE173839
get $GEO/GSE173nnn/GSE173839/suppl/GSE173839_ISPY2_AgilentGeneExp_durvaPlusCtr_FFPE_meanCol_geneLevel_n105.txt.gz GSE173839_expr.txt.gz
get $GEO/GSE173nnn/GSE173839/matrix/GSE173839_series_matrix.txt.gz GSE173839_series_matrix.txt.gz

# GSE164458
get $GEO/GSE164nnn/GSE164458/suppl/GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt.gz GSE164458_expr.txt.gz
get $GEO/GSE164nnn/GSE164458/matrix/GSE164458_series_matrix.txt.gz GSE164458_series_matrix.txt.gz

# TCGA PanCancer Atlas BRCA (only the files the analysis reads), from the cBioPortal datahub at a fixed commit
cd "$PUBLIC_DIR/TCGA_BRCA"
DATAHUB=https://media.githubusercontent.com/media/cBioPortal/datahub/86690e1ed9752b1dcd50b5657f5f05eafa4b6b78/public/brca_tcga_pan_can_atlas_2018
for f in data_clinical_patient.txt data_clinical_sample.txt data_mrna_seq_v2_rsem.txt; do get $DATAHUB/$f $f; done
sha256sum -c - <<'SUMS'
13c939025794ce21905ccb3409865fa08506b2283b432f8e3a3022f60a4c7682  data_clinical_patient.txt
e96e6e4895a6ddcdb31d508a9e8f5676ca78ce396d2f82cd111a286a17e75ca6  data_clinical_sample.txt
aba030e1f04a196ee6c2118ed37e777b533f7fd24ffd1bcbde908dcee33b2eb5  data_mrna_seq_v2_rsem.txt
SUMS

# Bagaev et al. 2021 signatures (BostonGene; academic and non-profit use only, so not redistributed in this repository)
cd "$PUBLIC_DIR/BostonGene_MFP"
MFP=https://raw.githubusercontent.com/BostonGene/MFP/62aaf3e107a0c06992654c1ebeb3882c528be576
get $MFP/signatures/gene_signatures.gmt gene_signatures.gmt
get https://raw.githubusercontent.com/BostonGene/MFP/master/LICENSE LICENSE

ls -l "$PUBLIC_DIR/GEO" "$PUBLIC_DIR/TCGA_BRCA" "$PUBLIC_DIR/BostonGene_MFP"
