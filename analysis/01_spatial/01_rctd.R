#!/usr/bin/env Rscript
# RCTD (spacexr, doublet mode) on Visium HD bins against the breast reference.
#   Usage: Rscript 01_rctd.R <specimen> <L1|L2> <8|16>
#     8 um bins : UMI >= 20, run at L2 and L1
#     16 um bins: UMI >= 50 (about 4x the counts of an 8 um bin), run at L2 only
#   1) create.RCTD + fitBulk + choose_sigma_c once on all bins of the specimen (platform effect and sigma shared)
#   2) fitPixels in chunks of 40,000 bins (each chunk saved, so an interrupted run resumes)
#   3) merge -> <specimen>_bins<8|16>um_rctd_<level>.csv / .rds
suppressPackageStartupMessages({ library(Seurat); library(spacexr) })
source("R/spatial_common.R"); source("R/rctd_reference.R")
args <- commandArgs(TRUE); s <- args[1]; lv <- args[2]; um <- as.integer(args[3])
stopifnot(lv %in% c("L1", "L2"), um %in% c(8, 16))
OUT <- ANN_DIR
UMI_MIN <- if (um == 8) 20 else 50; CHUNK <- 40000; CORES <- N_CORES
bins  <- sprintf("square_%03dum", um)
tag   <- sprintf("%s_bins%dum_rctd_%s", s, um, lv)
f_out <- file.path(OUT, paste0(tag, ".csv"))
CDIR  <- file.path(OUT, "rctd_chunks", tag); dir.create(CDIR, recursive = TRUE, showWarnings = FALSE)
if (file.exists(f_out)) { cat("exists, skip:", f_out, "\n"); quit(save = "no") }

m <- Read10X_h5(sr_outs(s, "binned_outputs", bins, "filtered_feature_bc_matrix.h5"))
u <- Matrix::colSums(m)
rc <- do.call(rbind, strsplit(sub("-1$", "", sub(sprintf("s_%03dum_", um), "", colnames(m))), "_"))
xy <- data.frame(x = as.numeric(rc[, 2]), y = -as.numeric(rc[, 1]), row.names = colnames(m))
keep <- u >= UMI_MIN
ts(s, lv, um, "um bins:", ncol(m), "| UMI >=", UMI_MIN, ":", sum(keep))

# 1) whole specimen: platform effect + sigma (done once, saved for resuming)
f_fit <- file.path(CDIR, "fitted_bulk_sigma.rds")
if (file.exists(f_fit)) {
  r <- readRDS(f_fit); ts("loaded fitted bulk/sigma")
} else {
  ref <- ref_rctd_reference(REF_DIR, level = lv, genes = rownames(m))
  set.seed(20261016)
  r <- create.RCTD(SpatialRNA(xy[keep, ], m[, keep], nUMI = u[keep]), ref, max_cores = CORES,
                   UMI_min = UMI_MIN, UMI_min_sigma = 100)
  r@config$RCTDmode <- "doublet"
  r <- fitBulk(r); r <- choose_sigma_c(r)
  saveRDS(r, f_fit); ts("fitBulk + choose_sigma_c done; sigma =", r@internal_vars$sigma)
}
rm(m); invisible(gc())

# 2) fitPixels in chunks
bc <- colnames(r@spatialRNA@counts)
idx <- split(seq_along(bc), ceiling(seq_along(bc) / CHUNK))
ts("pixels to fit:", length(bc), "| chunks:", length(idx))
for (k in seq_along(idx)) {
  f_k <- file.path(CDIR, sprintf("chunk_%03d.rds", k))
  if (file.exists(f_k)) next
  rk <- r
  rk@spatialRNA <- restrict_puck(r@spatialRNA, bc[idx[[k]]])
  rk <- fitPixels(rk, doublet_mode = "doublet")
  saveRDS(list(results_df = rk@results$results_df, weights = rk@results$weights,
               weights_doublet = rk@results$weights_doublet), f_k)
  ts(sprintf("chunk %d/%d done (%d pixels)", k, length(idx), length(idx[[k]])))
  rm(rk); invisible(gc())
}

# 3) merge
ch <- lapply(seq_along(idx), function(k) readRDS(file.path(CDIR, sprintf("chunk_%03d.rds", k))))
rd <- do.call(rbind, lapply(ch, `[[`, "results_df"))
wd <- do.call(rbind, lapply(ch, function(x) as.matrix(x$weights_doublet)))
wt <- do.call(rbind, lapply(ch, function(x) as.matrix(x$weights)))
wd <- wd / rowSums(wd)
res <- data.frame(Barcode = names(u), nUMI = unname(u), spot_class = "Low_UMI", first_type = NA, second_type = NA, first_weight = NA)
i <- match(rownames(rd), res$Barcode)
res$spot_class[i]   <- as.character(rd$spot_class)
res$first_type[i]   <- as.character(rd$first_type)
res$second_type[i]  <- as.character(rd$second_type)
res$first_weight[i] <- round(wd[rownames(rd), 1], 3)
res$spot_class[keep & is.na(match(res$Barcode, rownames(rd)))] <- "Filtered_by_RCTD"
write.csv(res, f_out, row.names = FALSE)
saveRDS(list(results_df = rd, weights = wt, weights_doublet = wd, sigma = r@internal_vars$sigma), file.path(OUT, paste0(tag, ".rds")))
ts("wrote", f_out)
print(table(res$spot_class))
