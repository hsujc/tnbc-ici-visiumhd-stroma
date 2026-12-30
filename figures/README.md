# Figures

Each script draws the panels of one figure from the result tables written by `analysis/`. The published multi-panel
figures were assembled by hand (panel layout, panel letters and final styling); no layout script is provided.
Figure 4 is the exception: its script writes the complete figure.

| Figure | Script | Output | Manual step |
|---|---|---|---|
| Fig 1 A-D | `fig1_spatial_domains.R` | one row per specimen (H&E, named BANKSY domains, CNV-adjusted L1 composition) | rows stacked A-D |
| Fig 2 A-E | `fig2_immune_topography.R` | one panel per focal unit (region map, distance profile) | panels arranged A-E |
| Fig 3 A-D | `fig3_pseudobulk_panels.R` | volcano plots (A-C), selected genes by specimen (D) | panels arranged; restyled by hand (values identical) |
| Fig 4 | `fig4_crosstrial.R` | complete figure | none |
| Fig S1 | `figS1_cibersortx_heatmap.R` | heatmap | restyled by hand (values identical) |
| Fig S2, S3 | `figS2_S3_bulk.R` | bar plot (S2), dot plot (S3) | none |

H&E images and expression data are not distributed (see the main README). Specimens are labelled by study codes.
