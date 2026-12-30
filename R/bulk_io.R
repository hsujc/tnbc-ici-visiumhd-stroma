# Readers for the institutional pre-treatment bulk RNA-seq inputs (see workflow/02_bulk_processing.md).
#   BULK_COUNTS  : featureCounts table (Ensembl 102), one column per library named by study code
#                  (a column header may also keep the original BAM path, e.g. /x/P5-pre.sorted.bam)
#   BULK_MULTIQC : MultiQC general stats with a Sample column of study codes
MIN_ALIGN <- 60   # pre-specified QC rule: HISAT2 overall alignment >= 60%

read_featurecounts <- function(path = cfg_path("BULK_COUNTS")) {
  fc <- data.table::fread(path, skip = 1)
  smp <- sub("[.]sorted[.]bam$", "", basename(names(fc)[7:ncol(fc)]))
  data.table::setnames(fc, 7:ncol(fc), smp)
  fc
}

read_bulk_qc <- function(path = cfg_path("BULK_MULTIQC")) {
  qc <- data.table::fread(path)[, .(SampleID = Sample, align_pct = `hisat2-overall_alignment_rate`)]
  qc[, qc_pass := align_pct >= MIN_ALIGN][]
}
