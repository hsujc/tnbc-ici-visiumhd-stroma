#!/usr/bin/env Rscript
# Expression-based check for duplicate patients between GSE173839 and GSE194040: top 2,000 variable genes, per-gene
# z within cohort, Pearson r; a duplicate would show a best match clearly above the second best (gap).
#   Output: v411_cohort_overlap_check.csv
suppressPackageStartupMessages(library(data.table))
source("R/config.R")
DATA <- file.path(PUBLIC_DIR, "GEO")
RES  <- res_dir("external")
a1 <- fread(file.path(PUBLIC_DIR, "GEO", "GSE194040_samples_annot.csv"))
m1 <- as.matrix(read.delim(gzfile(file.path(PUBLIC_DIR, "GEO", "GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz")),check.names=FALSE,row.names=1))
colnames(m1) <- gsub("^X","",colnames(m1))
lines <- readLines(gzfile(file.path(DATA, "GSE173839_series_matrix.txt.gz")))
gf <- function(p){h<-grep(paste0("^",p,"\t"),lines,value=TRUE);lapply(h,function(x)gsub('^"|"$','',strsplit(x,"\t")[[1]][-1]))}
meta <- data.table(id=trimws(gsub("\"","",gf("!Sample_title")[[1]])))
for(ch in gf("!Sample_characteristics_ch1")){kv<-strsplit(ch,": ",fixed=TRUE);meta[[tolower(kv[[1]][1])]]<-sapply(kv,function(z)z[2])}
dt2 <- fread(file.path(DATA, "GSE173839_expr.txt.gz"), header=TRUE)
m2 <- as.matrix(dt2[,-1]); rownames(m2) <- dt2[[1]]
print(head(meta$id));print(head(colnames(m2)));cat("ncol m2", ncol(m2), " in meta:", sum(colnames(m2) %in% meta$id), "\n")
print(table(meta$arm, paste(meta$hr,meta$her2)))
g <- intersect(rownames(m1), rownames(m2)); cat("shared genes", length(g), "\n")
# top variable genes in m1
x1 <- m1[g,]; x2 <- m2[g, intersect(colnames(m2),meta$id)]
v <- apply(x1,1,var,na.rm=TRUE); top <- names(sort(v,decreasing=TRUE))[1:2000]
x1 <- x1[top,]; x2 <- x2[top,]
x1 <- t(scale(t(x1))); x2 <- t(scale(t(x2)))
C <- cor(x2, x1, use="pairwise.complete.obs")
best <- apply(C,1,max); second <- apply(C,1,function(r) sort(r,decreasing=TRUE)[2])
bestid <- colnames(C)[apply(C,1,which.max)]
res <- data.table(id=rownames(C), best=best, second=second, bestid=bestid)
res <- merge(res, meta[,.(id,arm,hr,her2,pcr)], by="id")
res <- merge(res, a1[,.(bestid=as.character(pid),arm19=arm,pcr19=pcr,hr19=hr,her219=her2)], by="bestid", all.x=TRUE)
res[, gap:=best-second]
print(summary(res$best)); print(summary(res$gap))
print(res[order(-gap)][1:25])
cat("\nlikely matches (gap>0.15):\n"); print(res[gap>0.15, table(arm, arm19)])
cat("pcr concordance among gap>0.15:", res[gap>0.15, mean(as.integer(pcr)==pcr19)], "\n")
fwrite(res, file.path(RES, "v411_cohort_overlap_check.csv"))
