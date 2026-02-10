#!/usr/bin/env bash
set -euo pipefail

BAM="convChIP_stg5_H3K27me3.bam"
NAME="conv_K27me3"

macs2 callpeak -t "$BAM" -f BAM -g hs -q 0.05 \
  --nomodel --extsize 200 \
  --broad --broad-cutoff 0.1 \
  -B --SPMR -n "$NAME"
