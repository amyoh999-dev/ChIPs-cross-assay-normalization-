#!/usr/bin/env bash
set -euo pipefail

BAM="convChIP_stg1_EZH2.bam"
NAME="conv_EZH2"

macs2 callpeak -t "$BAM" -f BAMPE -g hs -q 0.05 -B --SPMR -n "$NAME"
