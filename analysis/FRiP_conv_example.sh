#!/usr/bin/env bash
set -euo pipefail

BAM="conv.norm.bam"
PEAK="conv_K27me3_peaks.broadPeak"
PREFIX="stg5_H3K27me3_conv"

PEAK_BED="${PREFIX}_peaks.bed"
cut -f1-3 "$PEAK" | awk 'BEGIN{OFS="\t"} $2<$3' > "$PEAK_BED"

total=$(samtools view -c -F 0x4 "$BAM")
in_peaks=$(bedtools intersect -abam "$BAM" -b "$PEAK_BED" | samtools view -c -F 0x4 -)

frip=$(python3 - <<PY
t=$total; x=$in_peaks
print(x/t if t>0 else 0)
PY
)

outtxt="${PREFIX}_FRiP.tsv"
printf "sample\tbam\tpeak_bed\ttotal_reads\treads_in_peaks\tFRiP\n" > "$outtxt"
printf "%s\t%s\t%s\t%d\t%d\t%.6f\n" "$PREFIX" "$BAM" "$PEAK_BED" "$total" "$in_peaks" "$frip" >> "$outtxt"
