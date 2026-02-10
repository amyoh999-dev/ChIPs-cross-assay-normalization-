#!/usr/bin/env bash
set -euo pipefail

BED="anchors.candidate.bed" or "invProm_top30.bed"

multiBigwigSummary BED-file \
  -b convChIP.CPM.bw dcChIP.CPM.bw CR.CPM.bw CT.CPM.bw \
  --BED "$BED" \
  -out anchors.npz \
  --outRawCounts anchors.signal.tab
