#!/usr/bin/env python3
import numpy as np
import pandas as pd

INFILE = "anchors.signal.tab"
OUTFILE = "sizefactors.tsv"

K = 0.4
MIN_PRESENT = 2

df = pd.read_csv(INFILE, sep="\t")
df.columns = (
    df.columns
      .str.replace("^#'", "", regex=True)
      .str.replace("^#", "", regex=True)
      .str.replace("'", "", regex=True)
)

rename_map = {}
for c in df.columns[:3]:
    lc = c.lower()
    if lc == "chr" or lc.endswith("chr"):
        rename_map[c] = "chr"
    elif lc == "start":
        rename_map[c] = "start"
    elif lc == "end":
        rename_map[c] = "end"
df = df.rename(columns=rename_map)

signal = df.drop(columns=["chr", "start", "end"])
tracks = signal.columns.tolist()

X0 = signal.replace(0, np.nan)
X0 = X0[X0.notna().sum(axis=1) >= MIN_PRESENT]

g = np.exp(np.log(X0).mean(axis=1))
valid = np.isfinite(g) & (g > 0)

X0 = X0.loc[valid]
g = g.loc[valid]

g_median = np.nanmedian(g)
floor = g_median * K

keep = g >= floor
X = X0.loc[keep]
g_sub = g.loc[keep]

ratios = X.divide(g_sub, axis=0)

size_factors = ratios.median(skipna=True)
scale_factors = 1.0 / size_factors

out = pd.DataFrame({
    "assay": tracks,
    "sizeFactor": size_factors.values,
    "scaleFactor": scale_factors.values
})
out.to_csv(OUTFILE, sep="\t", index=False, float_format="%.6g")
