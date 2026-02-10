#!/usr/bin/env bash
set -euo pipefail

BAM="dcChIP_stg5_H3K27me3.bam"
NAME="dc_K27me3"

macs2 callpeak -t "$BAM" -f BAMPE -g hs -q 0.05 \
  --broad --broad-cutoff 0.1 \
  -B --SPMR -n "$NAME"
