#!/usr/bin/env bash
set -euo pipefail

BW1="CR_stg5_H3K27me3_rep1.CPM.bw"
BW2="CR_stg5_H3K27me3_rep2.CPM.bw"
OUT="CR_stg5_H3K27me3_mean.CPM.bw"

bigwigCompare -b1 "$BW1" -b2 "$BW2" --operation mean --binSize 50 -o "$OUT"
