#!/usr/bin/env bash
# Run the analyses in order. Requires config/config.sh (see config/config.example.sh) and the inputs described in
# README.md. Steps can also be run one at a time; each writes to $PROJECT_DIR/results.
# The specimen order and grouping below are part of the method: scripts that draw random numbers set the seed once
# and process the specimens in the order given (P2 was processed as a separate batch).
set -euo pipefail
source config/config.sh
R() { echo "[$(date '+%F %T')] $*"; Rscript "$@"; }

# ---- public data and reference
bash workflow/00_download_public.sh
bash analysis/00_reference/00_download_cellxgene.sh
R analysis/00_reference/01_build_breast_reference.R

# ---- Visium HD (heavy steps: RCTD, inferCNV, BANKSY, permutation tests, CNV simulation)
S=analysis/01_spatial
for s in P4 P3 P1 P2; do
  R $S/01_rctd.R $s L2 8; R $S/01_rctd.R $s L1 8
done
R $S/02_infercnv.R P4 P3 P1; R $S/02_infercnv.R P2
R $S/03_tumor_regions.R P4 P3 P1; R $S/03_tumor_regions.R P2
for s in P4 P3 P1 P2; do R $S/01_rctd.R $s L2 16; done
R $S/04_labels_16um.R P4 P3 P1; R $S/04_labels_16um.R P2
for s in P4 P3 P1 P2; do R $S/05_banksy.R $s; done
R $S/06_domain_names.R
R $S/07_immune_scores.R P4 P3 P1; R $S/07_immune_scores.R P2
R $S/08_regions_permutation.R
R $S/09_tiles48.R P4 P3 P1; R $S/09_tiles48.R P2
R $S/10_niche_prep.R
R $S/11_niche_programs.R
R $S/12_distance_profile.R
R $S/13_coloc.R
R $S/14_ligand_receptor.R
R $S/15_epithelial_identity.R
R $S/16_cnv_simulation.R P1 D7; R $S/16_cnv_simulation.R P1 patch; R $S/16_cnv_simulation.R P2 patch
R $S/17_cnv_simulation_summary.R
R $S/18_ecm_lr.R
R $S/19_pseudobulk.R genes; for s in P1 P2 P3 P4; do R $S/19_pseudobulk.R $s; done
R $S/20_pseudobulk_edger.R
R $S/21_pseudobulk_deseq2.R
R $S/22_topography_summary.R

# ---- institutional pre-treatment bulk RNA-seq
B=analysis/02_bulk_pretx
R $B/01_de_gsea_ssgsea.R
R $B/02_estimate.R
R $B/03_cibersortx_mixture.R
# -> run the mixture on the CIBERSORTx portal, save as results/bulk/cibersortx/CIBERSORTx_Results.csv
[ -f "$PROJECT_DIR/results/bulk/cibersortx/CIBERSORTx_Results.csv" ] && R $B/04_cibersortx_fractions.R

# ---- external cohorts
E=analysis/03_external
for f in 00_prepare_gse194040_annotation 01_gse173839_inarm 02_unified_ispy2 03_profile_plr_interactions \
         04_bh_gse173839 05_brightness 06_tcga_basal 07_cohort_overlap_check 08_stromal_correlations; do R $E/$f.R; done

# ---- figures
for f in figures/*.R; do
  if [ "$f" = figures/figS1_cibersortx_heatmap.R ] && [ ! -f "$PROJECT_DIR/results/bulk/cibersortx/cibersortx_fractions_pct.csv" ]; then
    echo "[skip] $f (needs the CIBERSORTx portal output, see above)"; continue
  fi
  R "$f"
done
