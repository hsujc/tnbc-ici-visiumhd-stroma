#!/usr/bin/env Rscript
# Within-specimen topography summary of every focal unit (08): permutation statistics with BH within unit,
# region values, and the pre-specified immune phenotype (CD8):
#   inflamed     : CD8 core/band >= 0.5 and core adjusted ratio >= 1
#   excluded     : CD8 band/distal >= 1.5 and core/band < 0.5 (intratumoral depletion with peritumoral enrichment)
#   desert       : CD8 band/distal < 1.5 and core adjusted ratio < 1 (low CD8 in core and peritumoral stroma)
#   intermediate : otherwise; pCR regression beds: not applicable
#   Output: 04_within_slide_stats.csv, 04_region_values.csv, 04_immune_phenotype.csv
suppressPackageStartupMessages(library(data.table))
source("R/spatial_common.R")
RES <- IMMUNE_DIR
st_all <- list(); cls_all <- list(); reg_all <- list()
for (u in names(UNITS)) {
  f <- file.path(RES, paste0("02_", u, "_regions.rds")); if (!file.exists(f)) next
  R <- readRDS(f); st <- R$stats
  st[, signature := sub("\\..*", "", signature)]
  st[, p_BH := p.adjust(p_perm, "BH"), by = unit]; st_all[[u]] <- st; reg_all[[u]] <- R$regions
  g <- function(stn, sg) st[stat == stn & signature == sg, obs]
  core <- R$regions[signature == "CD8" & region == "core", adj]; r_core <- 2^g("S_core", "CD8"); r_mar <- 2^g("S_margin", "CD8")
  cls <- if (R$U$type == "pCR") "not applicable (pCR)" else if (r_core >= 0.5 && core >= 1) "inflamed" else if (r_mar >= 1.5 && r_core < 0.5) "excluded" else if (r_mar < 1.5 && core < 1) "desert" else "intermediate"
  cls_all[[u]] <- data.table(unit = u, CD8_core_adj = round(core, 2), CD8_core_vs_band = round(r_core, 2), CD8_band_vs_distal = round(r_mar, 2), phenotype = cls,
                             p_core = st[stat == "S_core" & signature == "CD8", p_perm], p_margin = st[stat == "S_margin" & signature == "CD8", p_perm])
}
fwrite(rbindlist(st_all), file.path(RES, "04_within_slide_stats.csv"))
fwrite(rbindlist(reg_all), file.path(RES, "04_region_values.csv"))
CL <- rbindlist(cls_all); fwrite(CL, file.path(RES, "04_immune_phenotype.csv")); print(CL)
