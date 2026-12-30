#!/usr/bin/env bash
# Space Ranger count for the four Visium HD sections (FFPE, CytAssist, Visium Human Transcriptome Probe Set v2).
#   P1, P3, P4: Space Ranger 3.1.3, refdata-gex-GRCh38-2020-A, probe set v2.0 (GRCh38-2020-A)
#   P2        : Space Ranger 4.1.0, refdata-gex-GRCh38-2024-A, probe set v2.1.0 (GRCh38-2024-A)
#               (same probe panel paired with the updated annotation; 18,039 shared genes)
# Per-specimen inputs are read from a local sheet (not distributed):
#   workflow/spaceranger_samples.tsv  columns: code  fastq_prefix  slide  area  cytaimage  image  version
# Output: $VISIUM_DIR/<code>/outs
set -euo pipefail
: "${VISIUM_DIR:?source config/config.sh first}"
: "${FASTQ_DIR:?set FASTQ_DIR}"; : "${REFS:?set REFS (folder with refdata-gex-GRCh38-2020-A / 2024-A)}"
: "${SR313:?set SR313 (spaceranger-3.1.3 folder)}"; : "${SR410:?set SR410 (spaceranger-4.1.0 folder)}"
SHEET=${SHEET:-workflow/spaceranger_samples.tsv}
mkdir -p "$VISIUM_DIR"; cd "$VISIUM_DIR"
tail -n +2 "$SHEET" | while IFS=$'\t' read -r code prefix slide area cytaimage image version; do
  if [ "$version" = "3.1.3" ]; then
    SR=$SR313/spaceranger; TX=$REFS/refdata-gex-GRCh38-2020-A
    PROBE=$SR313/probe_sets/Visium_Human_Transcriptome_Probe_Set_v2.0_GRCh38-2020-A.csv; EXTRA=()
  else
    SR=$SR410/spaceranger; TX=$REFS/refdata-gex-GRCh38-2024-A
    PROBE=$SR410/probe_sets/Visium_Human_Transcriptome_Probe_Set_v2.1.0_GRCh38-2024-A.csv; EXTRA=(--custom-bin-size=16)
  fi
  "$SR" count --id="$code" --transcriptome="$TX" --fastqs="$FASTQ_DIR" --sample="$prefix" \
    --cytaimage="$cytaimage" --image="$image" --slide="$slide" --area="$area" \
    --probe-set="$PROBE" --create-bam false --localcores=20 --localmem=90 "${EXTRA[@]}"
done
