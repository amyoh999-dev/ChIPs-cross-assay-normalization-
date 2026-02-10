#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(tidyverse)
})

prefix <- "stg5_H3K27me3"
methods <- c("conv","dc","CR","CT")
bin_size <- 50

calc_fwhm <- function(v, bin_size=50) {
  if (all(is.na(v))) return(NA_real_)
  v[is.na(v)] <- 0
  maxv <- max(v)
  if (maxv <= 0) return(NA_real_)
  half <- maxv * 0.5
  above <- which(v >= half)
  if (length(above) < 2) return(NA_real_)
  (max(above) - min(above) + 1) * bin_size
}

fwhm_all <- map_dfr(methods, function(m){
  tabfile <- sprintf("%s_%s_FWHM_matrix.tab", m, prefix)
  tab <- read.delim(tabfile, comment.char="#", check.names=FALSE)
  mat <- as.matrix(tab[, -(1:6), drop=FALSE])
  fwhm_vec <- apply(mat, 1, calc_fwhm, bin_size=bin_size)
  tibble(method=m, FWHM=fwhm_vec)
})

fwhm_summary <- fwhm_all %>%
  filter(!is.na(FWHM)) %>%
  group_by(method) %>%
  summarise(
    FWHM_median   = median(FWHM),
    FWHM_IQR_low  = quantile(FWHM, 0.25),
    FWHM_IQR_high = quantile(FWHM, 0.75),
    .groups="drop"
  )

frip <- read_tsv(sprintf("%s_FRiP.txt", prefix), comment = "", col_types = cols()) %>%
  select(method, FRiP_union) %>%
  distinct()

merged <- inner_join(frip, fwhm_summary, by="method") %>%
  mutate(Sharpness = 1 / FWHM_median)

write_tsv(merged, sprintf("%s_FRiP_FWHM_merged.tsv", prefix))

p <- ggplot(merged, aes(x=FRiP_union, y=Sharpness, color=method)) +
  geom_point(size=4) +
  theme_bw(base_size=14) +
  labs(x="FRiP (union peaks)", y="Sharpness (1 / median FWHM)", color="Method")

ggsave(sprintf("%s_FRiP_vs_Sharpness.png", prefix), p, width=6, height=5, dpi=300)
