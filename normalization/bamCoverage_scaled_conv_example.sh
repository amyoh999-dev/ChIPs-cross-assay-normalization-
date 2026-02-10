#!/usr/bin/env bash
set -euo pipefail

BAM="convChIP_stg5_H3K27me3.bam"
OUT="convChIP_stg5_H3K27me3.scaled.bw"
SCALE_FACTOR=" " #your_value

bamCoverage -b "$BAM" -o "$OUT" \
  --binSize 50 \
  --normalizeUsing CPM \
  --minMappingQuality 30 \
  --scaleFactor "$SCALE_FACTOR" \
  --ignoreDuplicates
