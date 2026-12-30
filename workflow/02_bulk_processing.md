# Institutional pre-treatment bulk RNA-seq: upstream processing

Six pre-treatment core needle biopsies were sequenced (Illumina, 2 x 150 bp). Read QC, alignment and gene counting
were done by the sequencing provider; the analysis in this repository starts from the featureCounts table.

| Step | Tool | Settings |
|---|---|---|
| Read QC | FastQC 0.12.1, MultiQC | |
| Alignment | HISAT2 | GRCh38; output `<library>.sorted.bam` |
| Gene counts | featureCounts 2.1.1 | `featureCounts -p -T 32 -a Homo_sapiens.GRCh38.102.gtf -o featureCounts.txt <library>.sorted.bam ...` |

Quality control rule (fixed before any analysis): HISAT2 overall alignment rate >= 60%. Two libraries failed
(alignment 49.9% and 34.2%) and are excluded from all analyses except the CIBERSORTx mixture, which was run on all six
libraries; four biopsies remain (pCR: P5-pre, P1-pre; non-pCR: P4-pre, P6-pre).

Input expected by `analysis/02_bulk_pretx` (paths in `config/config.sh`):

- `BULK_COUNTS`: the featureCounts table, with each library column named by its study code
  (`P5-pre`, `P1-pre`, `P4-pre`, `P6-pre`, `QC1-pre`, `QC2-pre`; a BAM-path header such as `/x/P5-pre.sorted.bam` also works)
- `BULK_MULTIQC`: MultiQC `multiqc_general_stats.txt` with the `Sample` column renamed to the same codes

TPM used for ssGSEA, ESTIMATE and CIBERSORTx is computed in the analysis scripts from the featureCounts counts:
protein-coding, non-mitochondrial genes (org.Hs.eg.db), counts / gene length in kb, rescaled to 1e6 per library.
The provider's StringTie abundances were not used (StringTie was run without `-e`, so most TPM was assigned to
unannotated loci).
