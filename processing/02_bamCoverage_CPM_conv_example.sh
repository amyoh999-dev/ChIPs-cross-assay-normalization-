#!/usr/bin/env bash
set -euo pipefail

BAM="convChIP_stg5_H3K27me3.markdup.MAPQ10.bam"
OUT="convChIP_stg5_H3K27me3.CPM.bw"

bamCoverage -b "$BAM" -o "$OUT" \
  --binSize 50 \
  --normalizeUsing CPM \
  --minMappingQuality 30 \
  --ignoreDuplicates
