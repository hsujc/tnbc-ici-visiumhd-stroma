#!/usr/bin/env Rscript
# Benjamini-Hochberg adjustment within the GSE173839 TNBC families
#   in-arm association (durvalumab/olaparib arm) and incremental fit over IFNG_6gene.
# Input : results/external/GSE173839_arm_and_interaction.csv, GSE173839_incremental_over_IFNG.csv (01)
# Output: results/external/v411_BH_GSE173839_inarm.csv, v411_BH_GSE173839_incremental.csv
suppressPackageStartupMessages(library(data.table))
source("R/config.R")
RES <- res_dir("external")

g17 <- fread(file.path(RES, "GSE173839_arm_and_interaction.csv"))[cohort == "GSE173839_TNBC" & feature != "IFNG_6gene"]
g17[, q_ICI := p.adjust(p_ICI, "BH")]
inc17 <- fread(file.path(RES, "GSE173839_incremental_over_IFNG.csv"))[cohort == "GSE173839_TNBC" & added != "Baseline (IFNG_6gene)"]
inc17[, q_LRT := p.adjust(LRT_p, "BH")]

fwrite(g17[, .(family = "GSE173839 TNBC in-arm", feature, p = p_ICI, q = round(q_ICI, 4))], file.path(RES, "v411_BH_GSE173839_inarm.csv"))
fwrite(inc17[, .(family = "GSE173839 TNBC incremental", feature = added, p = LRT_p, q = round(q_LRT, 4))], file.path(RES, "v411_BH_GSE173839_incremental.csv"))
print(g17[, .(feature, p_ICI, q_ICI)]); print(inc17[, .(added, LRT_p, q_LRT)])
