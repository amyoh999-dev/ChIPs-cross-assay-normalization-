#!/usr/bin/env bash
set -euo pipefail

R="anchors.candidate.bed"

CPM_MAT="stg5_H3K27me3_CPM_10kb.mat.gz"
SCALED_MAT="stg5_H3K27me3_scaled_10kb.mat.gz"

computeMatrix scale-regions \
  -R "$R" \
  -S convChIP_stg5_H3K27me3.CPM.bw dcChIP_stg5_H3K27me3.CPM.bw CR_stg5_H3K27me3_mean.CPM.bw CT_stg5_H3K27me3_mean.CPM.bw \
  -b 10000 -a 10000 -bs 50 \
  --skipZeros --missingDataAsZero \
  --sortRegions descend --sortUsing mean \
  -o "$CPM_MAT"

computeMatrix scale-regions \
  -R "$R" \
  -S convChIP_stg5_H3K27me3.scaled.bw dcChIP_stg5_H3K27me3.scaled.bw CR_stg5_H3K27me3_mean.scaled.bw CT_stg5_H3K27me3_mean.scaled.bw \
  -b 10000 -a 10000 -bs 50 \
  --skipZeros --missingDataAsZero \
  --sortRegions descend --sortUsing mean \
  -o "$SCALED_MAT"

plotHeatmap -m "$CPM_MAT" -out stg5_H3K27me3_CPM_10kb.png \
  --samplesLabel conv_CPM dc_CPM CR_CPM CT_CPM \
  --heatmapWidth 9 --heatmapHeight 27 --dpi 300

plotHeatmap -m "$SCALED_MAT" -out stg5_H3K27me3_scaled_10kb.png \
  --samplesLabel conv_scaled dc_scaled CR_scaled CT_scaled \
  --heatmapWidth 9 --heatmapHeight 27 --dpi 300

plotProfile -m "$CPM_MAT" -out profile_overlay_CPM.png \
  --plotType lines --averageType mean \
  --samplesLabel conv_CPM dc_CPM CR_CPM CT_CPM \
  --legendLocation upper-right --perGroup

plotProfile -m "$SCALED_MAT" -out profile_overlay_scaled.png \
  --plotType lines --averageType mean \
  --samplesLabel conv_scaled dc_scaled CR_scaled CT_scaled \
  --legendLocation upper-right --perGroup
