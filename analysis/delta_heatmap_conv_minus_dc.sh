#!/usr/bin/env bash
set -euo pipefail

bigwigCompare \
  -b1 convChIP_stg5_H3K27me3.scaled.bw \
  -b2 dcChIP_stg5_H3K27me3.scaled.bw \
  --operation subtract \
  -of bigwig \
  -o REV_delta_conv_minus_dc.bw

computeMatrix scale-regions \
  -R anchors.candidate.bed \
  -S REV_delta_conv_minus_dc.bw \
  -b 10000 -a 10000 -bs 50 \
  --skipZeros --missingDataAsZero \
  -o REV_delta_conv_dc.mat.gz

plotHeatmap -m REV_delta_conv_dc.mat.gz -out REV_delta_conv_dc_heatmap.png \
  --colorMap RdBu_r \
  --samplesLabel "Δ(conv−dc)" \
  --heatmapWidth 9 --heatmapHeight 27 --dpi 300
