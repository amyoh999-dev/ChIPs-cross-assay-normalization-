# ChIPs-cross-assay-normalization-
Code for cross-assay normalization and comparative analysis of conventional ChIP-seq, double-crosslink ChIP-seq, CUT&amp;RUN, and CUT&amp;Tag

# ChIPs (Figure-generating analysis scripts)

This repository contains the analysis scripts used to generate the figures (processing → normalization → downstream analyses) for the ChIPs project, focusing on cross-assay normalization and fair comparison of chromatin profiling methods (ConvChIP-seq, dcChIP-seq, CUT&RUN, CUT&Tag).

The code covers the full workflow from basic processing to normalization and downstream statistical analyses.

## Dependencies
- bwa, samtools, picard, bedtools, MACS2
- deepTools: bamCoverage, bigwigCompare, computeMatrix, plotHeatmap, plotProfile, multiBigwigSummary
- Python: pandas, numpy
- R: data.table, ggplot2, effsize, patchwork, tidyverse, clusterProfiler, org.Hs.eg.db

## Conventions
- Inputs are referenced by filename as used in the project directory.
- Scripts are written as minimal “run scripts” (no verbose logging).
- Duplicate handling was applied uniformly across assays according to the BAM files provided.
- All BigWig files were generated using the same `bamCoverage` settings, without assay-specific branching in downstream analysis scripts.

## Directory layout
- `processing/` : alignment, duplicate handling, MAPQ filtering, CPM bigWig generation, replicate mean bigWig.
- `visualization/` : computeMatrix / plotHeatmap / plotProfile for heatmaps and profiles.
- `peaks/` : MACS2 peak calling examples (broad and narrow).
- `normalization/` : cross-assay normalization (anchor definition, size/scale factor calculation, scaled bigWig/bam generation); and optional downsampling example.
- `analysis/` : Wilcoxon + Cliff’s delta, GO enrichment, FRiP, FWHM, FRiP-vs-sharpness, delta heatmap and statistical analysis

Each script is intended to be edited only at the top (input filenames / parameters).
