#!/usr/bin/env Rscript
# Summary of the CNV detection-limit simulation (16): detections, fraction of tiles called tumour (mean, range),
# k-means stage fraction and false-positive tiles per specimen x region x f x clone; lowest f detected.
#   Output: 09_cnv_sim_summary.csv, 09_cnv_sim_limits.csv
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("R/spatial_common.R"); source("R/niche_common.R")
d <- fread(file.path(RES, "06_cnv_sim_runs.csv"))
d <- unique(d, by = c("run_id", "region"))
AREA <- c(D7 = NA, patch4x4 = 16, patch7x7 = 49, patch10x10 = 100) * 0.048^2
d[, region_lab := ifelse(region == "D7", sprintf("D7 (%d tiles, %.2f mm2)", n_tiles, n_tiles * 0.048^2), sprintf("%s (%.3f mm2)", region, AREA[region]))]
s <- d[, .(n_runs = .N, n_detected = sum(detected), frac_final_mean = round(mean(frac_tumour_final), 3), frac_final_min = round(min(frac_tumour_final), 3),
           frac_final_max = round(max(frac_tumour_final), 3), frac_kmeans_mean = round(mean(frac_tumour_kmeans), 3), achieved_frac = round(mean(achieved_frac), 3),
           fp_tiles_max = max(fp_tiles_final), events = paste(unique(na.omit(events[events != ""])), collapse = ";")),
       by = .(sample, scenario, region, n_tiles, f, clone)][order(sample, scenario, n_tiles, clone, f)]
fwrite(s, file.path(RES, "09_cnv_sim_summary.csv"))
# lowest f detected in all replicates (NA if none)
lim <- s[clone != "none", .(min_f_all_detected = suppressWarnings(min(f[n_detected == n_runs])), min_f_any_detected = suppressWarnings(min(f[n_detected > 0]))),
         by = .(sample, region, n_tiles, clone)]
lim[is.infinite(min_f_all_detected), min_f_all_detected := NA][is.infinite(min_f_any_detected), min_f_any_detected := NA]
fwrite(lim, file.path(RES, "09_cnv_sim_limits.csv")); print(lim)
cat("false-positive tiles (max over runs):\n"); print(d[, .(fp_max = max(fp_tiles_final), n_tiles_slide = n_tiles_slide[1]), by = sample])
