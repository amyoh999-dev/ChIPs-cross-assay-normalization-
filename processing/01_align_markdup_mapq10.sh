#!/usr/bin/env bash
set -euo pipefail

FASTQ="convChIP_stg5_H3K27me3_SE.fastq.gz"
REF="hg38.fa"

OUT_SORTED="convChIP_stg5_H3K27me3.sorted.bam"
OUT_MARKDUP="convChIP_stg5_H3K27me3.markdup.bam"
OUT_METRICS="convChIP_stg5_H3K27me3.markdup.metrics.txt"
OUT_MAPQ10="convChIP_stg5_H3K27me3.markdup.MAPQ10.bam"

bwa mem "$REF" "$FASTQ" \
  | samtools view -bS - \
  | samtools sort -o "$OUT_SORTED" -

picard MarkDuplicates I="$OUT_SORTED" O="$OUT_MARKDUP" M="$OUT_METRICS"

samtools view -b -q 10 "$OUT_MARKDUP" > "$OUT_MAPQ10"
samtools index "$OUT_MAPQ10"
