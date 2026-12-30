#!/usr/bin/env Rscript
# Institutional pre-treatment biopsies: pCR vs non-pCR (descriptive, 2 vs 2)
#   Samples : QC pass only (HISAT2 overall alignment >= 60%): pCR P5-pre, P1-pre vs non-pCR P4-pre, P6-pre
#   DE      : DESeq2 on featureCounts gene counts, filter counts >= 10 in >= 2 samples, Wald test,
#             apeglm-shrunk log2FC (positive = higher in pCR)
#   GSEA    : fgsea on the Wald statistic (genes collapsed to symbols by highest baseMean);
#             MSigDB Hallmark / KEGG_MEDICUS / GO:BP (15-500 genes) and project gene sets (>= 3 genes)
#   ssGSEA  : GSVA ssgseaParam on log2(TPM + 1), protein-coding non-mitochondrial genes
#             (TPM from featureCounts: counts / gene length in kb, rescaled to 1e6 per sample)
#             2 vs 2 allows 6 labelings, so the smallest two-sided exact p is 1/3.
# Outputs: results/bulk/{DE,GSEA,ssGSEA}/  (Table S4 = GSEA_Hallmark; Fig S2, S3 read these)
suppressPackageStartupMessages({
  library(data.table); library(DESeq2); library(apeglm); library(fgsea); library(msigdbr); library(GSVA)
  library(org.Hs.eg.db); library(AnnotationDbi)
})
source("R/config.R"); source("R/bulk_io.R"); source("R/bagaev_sets.R")
OUT <- res_dir("bulk")
for (d in c("DE", "GSEA", "ssGSEA")) dir.create(file.path(OUT, d), showWarnings = FALSE)
padj_cutoff <- 0.05; lfc_cutoff <- 1; min_count <- 10
group1 <- "pCR"; group2 <- "nonpCR"
set.seed(20261106)

# ---------------- samples ----------------
lab <- merge(SAMPLES[assay == "bulk_rnaseq", .(SampleID = code, response, ord = .I)], read_bulk_qc(), by = "SampleID")
lab[, Group := factor(ifelse(response == "pCR", group1, group2), levels = c(group2, group1))]
meta <- as.data.frame(lab[qc_pass == TRUE][order(Group, ord)]); rownames(meta) <- meta$SampleID
print(lab)
stopifnot(nrow(meta) == 4)
n_small <- min(table(meta$Group))

# ---------------- counts + annotation ----------------
fc  <- read_featurecounts()
ann <- as.data.table(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, fc$Geneid,
                                                            c("SYMBOL", "ENTREZID", "GENETYPE"), "ENSEMBL")))
ann <- ann[!is.na(SYMBOL)][, if (uniqueN(SYMBOL) == 1) .SD[1], by = ENSEMBL]    # drop ambiguous Ensembl IDs
fc[, `:=`(Symbol = ann$SYMBOL[match(Geneid, ann$ENSEMBL)], gtype = ann$GENETYPE[match(Geneid, ann$ENSEMBL)],
          chr = sub(";.*", "", Chr))]
cts <- as.matrix(fc[, meta$SampleID, with = FALSE]); rownames(cts) <- fc$Geneid

# ---------------- DESeq2 ----------------
dds  <- DESeqDataSetFromMatrix(cts, meta, design = ~ Group)
keep <- rowSums(counts(dds) >= min_count) >= n_small
dds  <- dds[keep, ]
cat(sprintf("genes after filter (counts >= %d in >= %d samples): %d of %d\n", min_count, n_small, sum(keep), length(keep)))
dds  <- DESeq(dds)
res_raw <- results(dds, contrast = c("Group", group1, group2))
coef_name <- paste0("Group_", group1, "_vs_", group2); stopifnot(coef_name %in% resultsNames(dds))
res_shr <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
res <- data.table(Geneid = rownames(res_raw), as.data.frame(res_raw))
res[, `:=`(Symbol = fc$Symbol[match(Geneid, fc$Geneid)], gene_type = fc$gtype[match(Geneid, fc$Geneid)],
           shrunk_log2FC = res_shr$log2FoldChange, shrunk_lfcSE = res_shr$lfcSE)]
res[, Significance := fcase(!is.na(padj) & padj < padj_cutoff & shrunk_log2FC >  lfc_cutoff, "Up in pCR",
                            !is.na(padj) & padj < padj_cutoff & shrunk_log2FC < -lfc_cutoff, "Up in non-pCR",
                            default = "Not sig")]
setcolorder(res, c("Geneid", "Symbol", "gene_type", "baseMean", "log2FoldChange", "shrunk_log2FC", "lfcSE",
                   "shrunk_lfcSE", "stat", "pvalue", "padj", "Significance"))
res <- res[order(padj, pvalue)]
fwrite(res, file.path(OUT, "DE", "DESeq2_pCR_vs_nonpCR.csv"))
print(res[, .N, by = Significance])

# ---------------- gene sets ----------------
get_msig <- function(coll, sub = NULL) {
  d <- if (is.null(sub)) msigdbr(species = "Homo sapiens", collection = coll)
       else msigdbr(species = "Homo sapiens", collection = coll, subcollection = sub)
  split(d$gene_symbol, d$gs_name)
}
gmt  <- strsplit(readLines("resources/project_genesets.gmt"), "\t")
proj <- setNames(lapply(gmt, function(x) unique(x[-(1:2)])), sapply(gmt, `[`, 1))
caf  <- fread("resources/caf_signatures.tsv")
proj <- c(proj, read_bagaev(), setNames(strsplit(caf$genes, ","), caf$set))
sets <- list(Hallmark = get_msig("H"), KEGG = get_msig("C2", "CP:KEGG_MEDICUS"), GOBP = get_msig("C5", "GO:BP"),
             Project = proj)
min_size <- c(Hallmark = 15, KEGG = 15, GOBP = 15, Project = 3)

# ---------------- GSEA (fgsea, Wald stat) ----------------
rk <- res[!is.na(stat) & !is.na(Symbol)][order(-baseMean)][!duplicated(Symbol)]
ranks <- sort(setNames(rk$stat, rk$Symbol), decreasing = TRUE)
cat(sprintf("GSEA ranked genes: %d symbols\n", length(ranks)))
gsea <- rbindlist(lapply(names(sets), function(db) {
  r <- fgsea(sets[[db]], ranks, minSize = min_size[[db]], maxSize = 500, eps = 0)
  r[, leadingEdge := vapply(leadingEdge, paste, "", collapse = ",")]
  cbind(collection = db, r[order(padj, pval)])
}))
for (db in names(sets)) fwrite(gsea[collection == db], file.path(OUT, "GSEA", sprintf("GSEA_%s_pCR_vs_nonpCR.csv", db)))
print(gsea[, .(n_sets = .N, padj_0.05 = sum(padj < 0.05), up_pCR_0.05 = sum(padj < 0.05 & NES > 0),
               up_non_0.05 = sum(padj < 0.05 & NES < 0)), by = collection])

# ---------------- ssGSEA (log2 TPM+1, protein-coding non-MT) ----------------
pc  <- fc[gtype == "protein-coding" & chr != "MT" & !is.na(Symbol)]
rpk <- as.matrix(pc[, meta$SampleID, with = FALSE]) / (pc$Length / 1e3)
tpm <- sweep(rpk, 2, colSums(rpk), "/") * 1e6
tpm <- rowsum(tpm, pc$Symbol)                                          # same-symbol TPM summed
tpm <- tpm[rowSums(tpm) > 0, ]
expr <- log2(tpm + 1)
cat(sprintf("ssGSEA input: %d protein-coding symbols x %d samples\n", nrow(expr), ncol(expr)))
ss_sets <- c(sets$Hallmark, sets$Project)
ss <- gsva(ssgseaParam(expr, ss_sets, minSize = 3), verbose = FALSE)
y  <- as.integer(meta$Group == group1)
perm <- combn(length(y), sum(y))
ssr <- rbindlist(lapply(rownames(ss), function(s) {
  x <- ss[s, meta$SampleID]; d <- mean(x[y == 1]) - mean(x[y == 0])
  null <- apply(perm, 2, function(j) mean(x[j]) - mean(x[-j]))
  data.table(gene_set = s, collection = ifelse(s %in% names(sets$Hallmark), "Hallmark", "Project"),
             n_genes = sum(ss_sets[[s]] %in% rownames(expr)),
             mean_pCR = mean(x[y == 1]), mean_nonpCR = mean(x[y == 0]), diff_pCR_minus_non = d,
             separated = ifelse(min(x[y == 1]) > max(x[y == 0]), "pCR > non-pCR",
                                ifelse(max(x[y == 1]) < min(x[y == 0]), "pCR < non-pCR", "overlap")),
             exact_p_two_sided = mean(abs(null) >= abs(d) - 1e-12), t(x))
}))
fwrite(ssr[order(collection, -abs(diff_pCR_minus_non))], file.path(OUT, "ssGSEA", "ssGSEA_scores_pCR_vs_nonpCR.csv"))
fwrite(data.table(gene_set = rownames(ss), ss), file.path(OUT, "ssGSEA", "ssGSEA_scores_matrix.csv"))
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_01.txt"))
