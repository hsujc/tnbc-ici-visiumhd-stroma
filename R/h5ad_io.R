# Minimal h5ad readers (rhdf5; no Python needed) used to build the breast reference.
suppressPackageStartupMessages({ library(Matrix); library(rhdf5) })

.h5_col <- function(f, path) {
  x <- tryCatch(h5read(f, path), error = function(e) NULL)
  if (is.null(x)) return(NULL)
  if (is.list(x) && all(c("categories", "codes") %in% names(x))) {   # categorical
    codes <- as.integer(x$codes); cats <- as.character(x$categories)
    out <- rep(NA_character_, length(codes)); ok <- codes >= 0
    out[ok] <- cats[codes[ok] + 1L]
    return(out)
  }
  if (is.list(x) && all(c("values", "mask") %in% names(x))) {        # nullable array
    v <- x$values; v[as.logical(x$mask)] <- NA; return(as.vector(v))
  }
  if (is.list(x)) return(NULL)
  as.vector(x)
}

# obs table (selected columns), row names = cell IDs
h5ad_obs <- function(f, cols = NULL) {
  l <- h5ls(f, recursive = 2, datasetinfo = FALSE)
  nm <- l$name[l$group == "/obs"]
  idx <- h5readAttributes(f, "/obs")[["_index"]]; if (is.null(idx)) idx <- "_index"
  ids <- as.character(h5read(f, paste0("/obs/", idx)))
  nm <- setdiff(nm, c(idx, "__categories"))
  if (!is.null(cols)) nm <- intersect(nm, cols)
  out <- data.frame(row.names = ids, stringsAsFactors = FALSE)[seq_along(ids), , drop = FALSE]
  rownames(out) <- ids
  for (n in nm) { v <- .h5_col(f, paste0("/obs/", n)); if (!is.null(v) && length(v) == length(ids)) out[[n]] <- v }
  out
}

# Raw counts (genes x cells, dgCMatrix, rows = gene symbols) of selected cells (1-based obs rows), read in chunks
# from a CSR matrix (raw/X preferred). CELLxGENE "_ENSG..." suffixes are removed; duplicated / Ensembl-only symbols dropped.
h5ad_counts_subset <- function(f, cells, prefer_raw = TRUE, chunk = 40000) {
  l <- h5ls(f, recursive = 2, datasetinfo = FALSE)
  has_raw <- prefer_raw && any(l$group == "/raw" & l$name == "X")
  xg <- if (has_raw) "/raw/X" else "/X"; vg <- if (has_raw) "/raw/var" else "/var"
  at <- h5readAttributes(f, xg); stopifnot(identical(at[["encoding-type"]], "csr_matrix"))
  shp <- as.integer(at[["shape"]]); ng <- shp[2]
  ptr <- as.numeric(h5read(f, paste0(xg, "/indptr")))
  cells <- sort(unique(cells)); out <- list()
  for (b in split(cells, ceiling(cells / chunk))) {
    r0 <- min(b); r1 <- max(b); s <- ptr[r0]; e <- ptr[r1 + 1]
    if (e <= s) { out[[length(out) + 1]] <- Matrix(0, ng, length(b), sparse = TRUE); next }
    x <- as.numeric(h5read(f, paste0(xg, "/data"), start = s + 1, count = e - s))
    i <- as.integer(h5read(f, paste0(xg, "/indices"), start = s + 1, count = e - s))
    p <- ptr[r0:(r1 + 1)] - s
    m <- sparseMatrix(i = i + 1L, p = as.integer(p), x = x, dims = c(ng, r1 - r0 + 1))
    out[[length(out) + 1]] <- m[, b - r0 + 1, drop = FALSE]
    rm(x, i, m); gc(verbose = FALSE)
  }
  m <- do.call(cbind, out)
  vidx <- h5readAttributes(f, vg)[["_index"]]; if (is.null(vidx)) vidx <- "_index"
  vid <- as.character(h5read(f, paste0(vg, "/", vidx)))
  sym <- .h5_col(f, paste0(vg, "/feature_name")); if (is.null(sym) || length(sym) != length(vid)) sym <- vid
  sym <- sub("_ENSG[0-9]+$", "", sym)
  oidx <- h5readAttributes(f, "/obs")[["_index"]]; if (is.null(oidx)) oidx <- "_index"
  colnames(m) <- as.character(h5read(f, paste0("/obs/", oidx)))[cells]
  keep <- !is.na(sym) & !duplicated(sym) & !grepl("^ENSG[0-9]+", sym)
  m <- m[keep, , drop = FALSE]; rownames(m) <- sym[keep]
  m
}

check_raw_counts <- function(m, name = "") {
  x <- m@x[seq_len(min(length(m@x), 2e6))]
  is_int <- all(abs(x - round(x)) < 1e-6)
  message(sprintf("[%s] %d genes x %d cells; max = %.1f; integer = %s", name, nrow(m), ncol(m), max(x), is_int))
  if (!is_int) stop(name, ": matrix is not raw counts")
  invisible(TRUE)
}
