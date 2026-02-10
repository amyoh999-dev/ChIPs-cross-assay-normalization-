#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

CHROMS="hg38.chrom.sizes"
PROMOTERS="promoters_2kb.bed"

CT27_REP1_BW="CT_stg1_27me3_rep1.CPM.bw"
CT27_REP2_BW="CT_stg1_27me3_rep2.CPM.bw"

OUT_PREFIX="stg1_CT27me3"
Q=90
TILE=20000
MERGE_D=20000
MIN_LEN=40000
TOP_FRAC=0.30

need(){ command -v "$1" >/dev/null 2>&1 || { echo "Missing: $1" >&2; exit 1; }; }
need bedtools
need bigWigAverageOverBed
need python3

[[ -s "$CHROMS" ]] || exit 1
[[ -s "$PROMOTERS" ]] || exit 1
[[ -s "$CT27_REP1_BW" ]] || exit 1
[[ -s "$CT27_REP2_BW" ]] || exit 1

tiles_bed="${OUT_PREFIX}.20kb.bed"
tiles_named_bed="${OUT_PREFIX}.20kb.named.bed"

bedtools makewindows -g "$CHROMS" -w "$TILE" > "$tiles_bed"
awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"tile_"NR}' "$tiles_bed" > "$tiles_named_bed"

rep1_tab="${OUT_PREFIX}.rep1.20kb.tab"
rep2_tab="${OUT_PREFIX}.rep2.20kb.tab"
bigWigAverageOverBed "$CT27_REP1_BW" "$tiles_named_bed" "$rep1_tab"
bigWigAverageOverBed "$CT27_REP2_BW" "$tiles_named_bed" "$rep2_tab"

rep1_thr=$(python3 - <<PY
import numpy as np, pandas as pd
df=pd.read_csv("$rep1_tab", sep="\t")
v=pd.to_numeric(df.iloc[:,-1], errors="coerce").dropna()
print(np.percentile(v, $Q) if len(v)>0 else "nan")
PY
)
rep2_thr=$(python3 - <<PY
import numpy as np, pandas as pd
df=pd.read_csv("$rep2_tab", sep="\t")
v=pd.to_numeric(df.iloc[:,-1], errors="coerce").dropna()
print(np.percentile(v, $Q) if len(v)>0 else "nan")
PY
)

rep1_top="${OUT_PREFIX}.rep1.top${Q}.bed"
rep2_top="${OUT_PREFIX}.rep2.top${Q}.bed"

python3 - <<PY
import pandas as pd, numpy as np
df=pd.read_csv("$rep1_tab", sep="\t")
mean=pd.to_numeric(df.iloc[:,-1], errors="coerce")
keep=mean>=float("$rep1_thr")
out=df.loc[keep, ["chrom","start","end"]]
out.to_csv("$rep1_top", sep="\t", header=False, index=False)
PY

python3 - <<PY
import pandas as pd, numpy as np
df=pd.read_csv("$rep2_tab", sep="\t")
mean=pd.to_numeric(df.iloc[:,-1], errors="coerce")
keep=mean>=float("$rep2_thr")
out=df.loc[keep, ["chrom","start","end"]]
out.to_csv("$rep2_top", sep="\t", header=False, index=False)
PY

both_top="${OUT_PREFIX}.top${Q}.intersect.bed"
bedtools intersect -a "$rep1_top" -b "$rep2_top" > "$both_top"

blocks_raw="${OUT_PREFIX}_invariant_Q${Q}.raw.bed"
bedtools sort -i "$both_top" \
  | bedtools merge -d "$MERGE_D" \
  | awk -v L="$MIN_LEN" 'BEGIN{OFS="\t"} ($3-$2)>=L' \
  > "$blocks_raw"

invprom_all="${OUT_PREFIX}_invariant_promoters.bed"
bedtools intersect -a "$PROMOTERS" -b "$blocks_raw" -u \
  | bedtools sort -i - \
  > "$invprom_all"

invprom_named="${OUT_PREFIX}_invProm.named.bed"
awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"prom_"NR}' "$invprom_all" > "$invprom_named"

inv_rep1_tab="${OUT_PREFIX}_invProm.rep1.tab"
inv_rep2_tab="${OUT_PREFIX}_invProm.rep2.tab"
bigWigAverageOverBed "$CT27_REP1_BW" "$invprom_named" "$inv_rep1_tab"
bigWigAverageOverBed "$CT27_REP2_BW" "$invprom_named" "$inv_rep2_tab"

inv_mean_tsv="${OUT_PREFIX}_invProm_withMean.tsv"
python3 - <<PY
import pandas as pd, numpy as np
r1=pd.read_csv("$inv_rep1_tab", sep="\t")
r2=pd.read_csv("$inv_rep2_tab", sep="\t")
m1=pd.to_numeric(r1.iloc[:,-1], errors="coerce")
m2=pd.to_numeric(r2.iloc[:,-1], errors="coerce")
mean=(m1+m2)/2
name=r1["name"].astype(str)
coords=name.str.split(":", n=1, expand=True)
chr_=coords[0]
pos=coords[1].str.split("-", n=1, expand=True)
start=pos[0].astype(int)
end=pos[1].astype(int)
out=pd.DataFrame({"chr":chr_, "start":start, "end":end, "mean":mean})
out=out.dropna()
out.to_csv("$inv_mean_tsv", sep="\t", header=False, index=False)
PY

inv_primary_tsv="${OUT_PREFIX}_invProm_withMean.primary.tsv"
awk 'BEGIN{OFS="\t"} $1 ~ /^chr([0-9]+|X|Y)$/ {print $1,$2,$3,$4}' "$inv_mean_tsv" > "$inv_primary_tsv"

N=$(wc -l < "$inv_primary_tsv" | tr -d ' ')
topK=$(python3 - <<PY
import math
print(max(1, math.ceil($N * $TOP_FRAC)))
PY
)

inv_top30_bed="${OUT_PREFIX}_invProm_top30.bed"
awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$4}' "$inv_primary_tsv" \
  | sort -k4,4nr \
  | awk -v K="$topK" 'BEGIN{OFS="\t"} NR<=K {print $1,$2,$3}' \
  > "$inv_top30_bed"

