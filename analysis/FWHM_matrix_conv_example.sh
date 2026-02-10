#!/usr/bin/env bash
set -euo pipefail

UNION="stg5_H3K27me3_union_peaks.bed"
BW="convChIP_stg5_H3K27me3.scaled.bw"
OUT_PREFIX="conv_stg5_H3K27me3_FWHM_matrix"

computeMatrix reference-point \
  --referencePoint center \
  -R "$UNION" \
  -S "$BW" \
  -b 3000 -a 3000 -bs 50 \
  -out "${OUT_PREFIX}.gz" \
  --outFileNameMatrix "${OUT_PREFIX}.tab"
