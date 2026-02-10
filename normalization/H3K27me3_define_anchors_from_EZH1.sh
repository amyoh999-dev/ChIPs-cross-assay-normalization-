#!/usr/bin/env bash
set -euo pipefail

REP1_NPK="EZH1_rep1_peaks.narrowPeak"
REP2_NPK="EZH1_rep2_peaks.narrowPeak"
PROM="promoters_2kb.bed"

sort -k1,1 -k2,2n "$REP1_NPK" > EZH1_1.npk
sort -k1,1 -k2,2n "$REP2_NPK" > EZH1_2.npk

bedtools intersect -a EZH1_1.npk -b EZH1_2.npk -r -f 0.5 \
  | cat - <(bedtools intersect -a EZH1_2.npk -b EZH1_1.npk -r -f 0.5) \
  | sort -k1,1 -k2,2n \
  | bedtools merge -i - \
  > EZH1_consensus.bed

bedtools intersect -u -a "$PROM" -b EZH1_consensus.bed \
  | sort -k1,1 -k2,2n \
  > PcG_promoters_from_EZH1.bed

awk 'BEGIN{OFS="\t"}{m=int(($2+$3)/2); print $1,m-2000,m+2000}' EZH1_consensus.bed \
  | bedtools intersect -u -a - -b PcG_promoters_from_EZH1.bed \
  | sort -k1,1 -k2,2n \
  > anchors.candidate.bed
