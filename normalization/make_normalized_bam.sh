##bash script for making normalized bam

set -euo pipefail

SEED=42

BAM="convChIP_stg5_H3K27me3.bam"
COMMON_CHROMS="common.chroms.txt"

sf_conv=" " #your_value
max_sf=" " #your_value

clean="conv.clean.bam"
norm="conv.norm.bam"

samtools view -@ "$THREADS" -bh "$BAM" $(tr '\n' ' ' < "$COMMON_CHROMS") > "$clean"
samtools index -@ "$THREADS" "$clean"

downsample_pair_safe () {
  local inbam="$1"; local outbam="$2"; local frac="$3"
  local seed="$4"; local threads="$5"
  local sf digits

  if awk -v f="$frac" 'BEGIN{exit !(f>=1.0)}'; then
    sf="${seed}.1"
  else
    digits=$(python3 - <<PY
f=float("$frac")
print(f"{f:.6f}".split(".")[1])
PY
)
    sf="${seed}.${digits}"
  fi

  samtools collate -O "$inbam" ".${outbam}.collate" \
    | samtools view -s "$sf" -bh - \
    | samtools fixmate -m - - \
    | samtools sort -o "$outbam" -
  samtools index "$outbam"
}

frac=$(python3 - <<PY
print(float("$sf_conv")/float("$max_sf"))
PY
)

downsample_pair_safe "$clean" "$norm" "$frac" "$SEED"

/
