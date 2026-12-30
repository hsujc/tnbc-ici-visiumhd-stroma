#!/usr/bin/env Rscript
# Patient-level pseudobulk: 16 um bin counts summed per specimen and compartment.
#   macrophage : macrophage bins (is_mac) inside the macrophage niche(s)
#   fibroblast : fibroblast bins (is_fib) inside the stromal niche(s)
#   plasma     : plasma bins (is_plasma) inside the plasma niche(s)
#   immune     : all bins in lymphoid immune-aggregate tiles (09_tiles48.R, immune_agg)
#   whole      : every 16 um bin of the filtered matrix
#   (non-pCR specimens with two niches of a role: niches combined)
#   Genes: shared between probe set v2.0 (P1, P3, P4) and v2.1.0 (P2): same Ensembl ID, or updated ID with the same
#     symbol (keyed by the v2.0 ID); mitochondrial genes removed -> 18,028 genes
#   Usage: Rscript 19_pseudobulk.R <specimen>   (one R process per specimen); `Rscript 19_pseudobulk.R genes` builds the gene table only
#   Output: 00_shared_genes.csv, 01_<specimen>_pseudobulk.rds (gene x compartment counts + bins per compartment)
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(Seurat) })
source("R/spatial_common.R"); source("R/niche_common.R")
RES2 <- PB_DIR
REGIONS <- c(macrophage = "macrophage", fibroblast = "stroma", plasma = "plasma")   # compartment -> NICHE role
FLAG <- c(macrophage = "is_mac", fibroblast = "is_fib", plasma = "is_plasma")
mdir <- function(s) sr_outs(s, "binned_outputs/square_016um/filtered_feature_bc_matrix")
feat <- function(s) setNames(fread(file.path(mdir(s), "features.tsv.gz"), header = FALSE)[, 1:2], c("id", "symbol"))

# -- shared gene table: v2.0 (P4) x v2.1 (P2)
f_g <- file.path(RES2, "00_shared_genes.csv")
if (!file.exists(f_g)) {
  a <- feat("P4"); b <- feat("P2")
  g <- merge(a, b, by = "id", suffixes = c("_v20", "_v21")); g[, `:=`(id_v21 = id, match = "id")]
  ra <- a[!id %in% b$id]; rb <- b[!id %in% a$id]
  rs <- merge(ra[!duplicated(symbol)], rb[!duplicated(symbol)], by = "symbol")
  g <- rbind(g[, .(id, id_v21, symbol_v20, symbol_v21, match)],
             rs[, .(id = id.x, id_v21 = id.y, symbol_v20 = symbol, symbol_v21 = symbol, match = "symbol")])
  g <- g[!grepl("^MT-", symbol_v21)]
  # display name = 2024-A symbol; duplicated symbols get the ID appended
  g[, gene := symbol_v21][gene %in% gene[duplicated(gene)], gene := paste0(gene, "_", id)]
  fwrite(g, f_g); cat("shared genes (non-MT):", nrow(g), "| by ID", sum(g$match == "id"), "| by symbol", sum(g$match == "symbol"), "\n")
}
args <- commandArgs(TRUE); if (!length(args) || args[1] == "genes") quit(save = "no")
s <- args[1]; stopifnot(s %in% c("P1", "P2", "P3", "P4")); g <- fread(f_g)

ts(s, "read 16 um counts")
m <- Read10X_h5(file.path(dirname(mdir(s)), "filtered_feature_bc_matrix.h5"), use.names = FALSE)
idcol <- if (s == "P2") "id_v21" else "id"
m <- m[match(g[[idcol]], rownames(m)), ]; rownames(m) <- g$id; stopifnot(!anyNA(rownames(m)))
B <- readRDS(file.path(NICHE_DIR, sprintf("00_%s_niche.rds", s)))$bins
# immune-aggregate tiles (48 um = 3 x 3 bins of 16 um)
tl <- readRDS(file.path(IMMUNE_DIR, "03_tiles48.rds")); tl <- tl[sample == s & immune_agg == TRUE]
B[, `:=`(tr = r %/% 3L, tc = c %/% 3L)]
sel <- list()
for (rg in names(REGIONS)) {
  d <- unlist(NICHE[sample == s & role == REGIONS[rg]]$dom)
  sel[[rg]] <- B$barcode[B$domain %in% d & B[[FLAG[rg]]] %in% TRUE]
}
sel$immune <- B$barcode[paste(B$tr, B$tc) %in% paste(tl$tr, tl$tc)]
sel$whole <- colnames(m)
X <- sapply(sel, function(bc) Matrix::rowSums(m[, intersect(bc, colnames(m)), drop = FALSE]))
info <- data.table(sample = s, response = RESP[s], region = names(sel), n_bins = lengths(sel), UMI = colSums(X))
print(info)
saveRDS(list(counts = X, info = info), file.path(RES2, sprintf("01_%s_pseudobulk.rds", s)))
ts(s, "done")
