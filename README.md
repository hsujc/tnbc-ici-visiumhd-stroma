# Myofibroblastic collagen stroma and CD8+ T-cell depletion in chemo-immunotherapy-treated TNBC

Analysis code for the manuscript *Spatial profiling and cross-trial analysis associate myofibroblastic collagen
stroma and intratumoral CD8+ T-cell depletion with reduced chemo-immunotherapy response in triple-negative breast
cancer* (under review).

The study has three parts:

1. **Visium HD** (2 µm grid) of four post-treatment surgical specimens after neoadjuvant chemotherapy plus PD-1/PD-L1
   blockade (P1, P2: pCR; P3, P4: non-pCR): reference-based deconvolution (RCTD), copy-number inference (inferCNV),
   spatial domains (BANKSY), within-specimen permutation tests, niche, co-localisation and ligand-receptor analyses,
   and patient-level pseudobulk differential expression.
2. **Institutional pre-treatment bulk RNA-seq** of four core biopsies (descriptive): DESeq2, fgsea, ssGSEA,
   ESTIMATE and CIBERSORTx.
3. **Public pre-treatment cohorts**: unified z-score Firth models in I-SPY2 pembrolizumab (GSE194040) and
   durvalumab/olaparib (GSE173839), a pooled sensitivity analysis, BrighTNess (GSE164458) and TCGA PanCancer Atlas
   Basal-like breast cancer.

This repository contains code only. No patient-level data are included (see [Data](#data)).

## Repository layout

```
config/      config.example.sh (all paths), samples.tsv (study code, assay, response)
envs/        R package versions
workflow/    public data download, Space Ranger commands, bulk RNA-seq upstream processing
R/           shared helpers (paths, h5ad readers, RCTD reference, spatial and niche settings)
resources/   fixed gene lists: project gene sets, CAF signatures, CIBERSORTx gene universe, inferCNV gene order
analysis/
  00_reference/   annotated breast single-cell reference from CZ CELLxGENE (RCTD reference)
  01_spatial/     Visium HD analyses (01-22)
  02_bulk_pretx/  institutional pre-treatment biopsies
  03_external/    I-SPY2, BrighTNess and TCGA analyses
figures/     one script per figure; see figures/README.md
run_analysis.sh   runs everything in order
```

## Where each result comes from

| Manuscript item | Script(s) |
|---|---|
| Table 2 (lineage composition) | `01_spatial/01_rctd.R`, `03_tumor_regions.R`, `04_labels_16um.R` (`bins16um_composition.csv`) |
| Figure 1, CNV clones, spatial domains | `01_spatial/02_infercnv.R`, `03_tumor_regions.R`, `05_banksy.R`, `06_domain_names.R`; `figures/fig1_spatial_domains.R` |
| CNV detection-limit simulation | `01_spatial/16_cnv_simulation.R`, `17_cnv_simulation_summary.R` |
| Figure 2, immune topography, phenotypes | `01_spatial/07_immune_scores.R`, `08_regions_permutation.R`, `22_topography_summary.R`; `figures/fig2_immune_topography.R` |
| Niche programmes (LAM, antigen presentation, myCAF, iCAF) | `01_spatial/10_niche_prep.R`, `11_niche_programs.R`, `12_distance_profile.R` |
| Co-localisation, ligand-receptor (CXCL13-CXCR5, ECM-LAIR1) | `01_spatial/09_tiles48.R`, `13_coloc.R`, `14_ligand_receptor.R`, `18_ecm_lr.R` |
| Benign epithelium in the P1 bed (r = 0.81) | `01_spatial/15_epithelial_identity.R` |
| Figure 3, Tables S7-S8 (pseudobulk) | `01_spatial/19_pseudobulk.R`, `20_pseudobulk_edger.R`, `21_pseudobulk_deseq2.R`; `figures/fig3_pseudobulk_panels.R` |
| Tables S2-S4, Figures S1-S3 (pre-treatment biopsies) | `02_bulk_pretx/01`-`04`; `figures/figS1_cibersortx_heatmap.R`, `figures/figS2_S3_bulk.R` |
| Table 3, Figure 4, Table S6 (external cohorts) | `03_external/00`-`08`; `figures/fig4_crosstrial.R` |

## Software

| Step | Tool | Version |
|---|---|---|
| Visium HD alignment and counting | Space Ranger | 3.1.3 (P1, P3, P4), 4.1.0 (P2) |
| Spatial analysis | R, Seurat, spacexr (RCTD), infercnv, Banksy | 4.6.1, 5.5.1, 2.2.1, 1.28.0, 1.8.1 |
| Differential expression | DESeq2 + apeglm, edgeR | 1.52.0 + 1.34.0, 4.10.5 |
| Bulk RNA-seq upstream | HISAT2, featureCounts | provider pipeline; featureCounts 2.1.1, Ensembl 102 (`workflow/02_bulk_processing.md`) |
| Gene sets | fgsea, GSVA (ssGSEA), msigdbr (MSigDB 2026.1.Hs), tidyestimate | see `envs/R_packages.txt` |
| Deconvolution of biopsies | CIBERSORTx web portal | LM22, B-mode, 100 permutations |
| Outcome models | logistf (Firth), pROC, survival | 1.26.1, 1.19.1, 3.8.12 |

Full package versions are in `envs/R_packages.txt`.

## Data

Public data, downloaded by the scripts:

| Data | Source |
|---|---|
| I-SPY2 pembrolizumab and controls | GEO `GSE194040` |
| I-SPY2 durvalumab/olaparib and FFPE controls | GEO `GSE173839` |
| BrighTNess | GEO `GSE164458` |
| TCGA PanCancer Atlas BRCA | cBioPortal datahub `brca_tcga_pan_can_atlas_2018` |
| Bagaev et al. 2021 gene signatures | GitHub `BostonGene/MFP` (academic and non-profit use only) |
| Single-cell reference sources (six datasets) | CZ CELLxGENE Discover; dataset IDs in `analysis/00_reference/00_download_cellxgene.sh` |

Institutional data are not included in this repository. Processed data are deposited in GEO and will be
released on publication:

| Data | GEO | Contents |
|---|---|---|
| Visium HD, post-treatment specimens P1-P4 | `GSE362469` | 8 µm and 16 µm binned count matrices (MEX), tissue positions, scale factors and images per specimen |
| Bulk RNA-seq, pre-treatment biopsies P1-pre, P4-pre, P5-pre, P6-pre | `GSE362468` | featureCounts raw counts and TPM (protein-coding, non-mitochondrial) |

Raw sequencing reads are not deposited, to protect patient privacy; they are available from the corresponding
author on reasonable request, subject to institutional review board approval. Specimens are identified only by
study codes (P1-P6, Pn-pre). The scripts read Space Ranger output folders and the featureCounts table; set their
locations in `config/config.sh`.

## Running

```
cp config/config.example.sh config/config.sh   # edit paths
source config/config.sh
bash run_analysis.sh
```

All scripts are run from the repository root. Steps can be run one at a time (`Rscript analysis/...`); each step reads
the outputs of earlier steps from `$PROJECT_DIR/results`.

- The external-cohort analyses (`03_external`) need only the public data.
- RCTD, inferCNV, BANKSY, the permutation tests and the CNV simulation each take hours and up to ~100 GB of memory
  per specimen.
- Several steps draw random numbers. Each sets its seed once and processes specimens in the order given on the
  command line; `run_analysis.sh` uses the order and grouping of the original analysis (P2 was processed as a
  separate batch), which is needed to reproduce the reported values exactly.
- CIBERSORTx was run on the web portal; `02_bulk_pretx/03_cibersortx_mixture.R` writes the mixture file and
  `04_cibersortx_fractions.R` summarises the portal output.

## Reproducibility checks

The scripts were rerun from the original inputs and compared with the results reported in the manuscript:

- External cohorts (`03_external`, Figure 4): all result tables byte-identical; Figure 4 pixel-identical.
- Visium HD steps 03, 04, 06, 07, 09, 10, 12-15 and 18-22, rerun from the original RCTD / inferCNV / BANKSY /
  permutation outputs: identical, including the random control gene sets, shift tests, bootstrap intervals and
  the pseudobulk DESeq2 / edgeR tables (Figure 3, Tables S7-S8).
- Bulk RNA-seq: DESeq2 and ssGSEA agree to < 1e-4 and CIBERSORTx inputs are identical; Hallmark GSEA NES differ by
  <= 0.03 because of the fgsea version (the paper used R 4.5.3 / fgsea 1.36.2).
- RCTD, inferCNV, BANKSY, the region permutation tests, the niche permutation tests, the CNV simulation and the
  reference build were not rerun; for these the code differs from the original only in file paths and study codes.

## License

MIT (see `LICENSE`) for the code in this repository. Third-party gene sets keep their own terms:

- `resources/project_genesets.gmt` contains Reactome and PID sets taken from MSigDB and signatures from the
  publications cited in its second column; `resources/caf_signatures.tsv` lists its sources in the same way.
- The Bagaev et al. signatures are downloaded from BostonGene/MFP and are not included here; their licence allows
  academic and non-profit use only.
