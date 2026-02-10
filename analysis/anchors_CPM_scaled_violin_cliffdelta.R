#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(optparse)
})

option_list <- list(
  make_option(c("--raw"), type="character", default="REV_anchors.signal.tab"),
  make_option(c("--scaled"), type="character", default="REV_anchors.scaled_signal.tab"),
  make_option(c("-o","--outPrefix"), type="character", default="REV_anchors"),
  make_option(c("--meta_cols"), type="integer", default=3),
  make_option(c("--value_transform"), type="character", default="log1p"),
  make_option(c("--width_violin"), type="double", default=12),
  make_option(c("--height_violin"), type="double", default=4.5),
  make_option(c("--width_heatmap"), type="double", default=8),
  make_option(c("--height_heatmap"), type="double", default=4.5)
)
opt <- parse_args(OptionParser(option_list=option_list))

strip_quotes <- function(x) str_replace_all(x, "^['\"]|['\"]$", "")
trim_all <- function(x) str_trim(strip_quotes(x))

read_sig <- function(path, meta_cols=3) {
  dt <- fread(path)
  if (ncol(dt) <= meta_cols) stop("Not enough columns. Check --meta_cols.")
  sig <- dt[, (meta_cols+1):ncol(dt), with=FALSE]
  for (j in seq_len(ncol(sig))) sig[[j]] <- as.numeric(sig[[j]])
  cn <- trim_all(colnames(sig))
  colnames(sig) <- cn
  sig
}

assign_method <- function(sample) {
  s <- tolower(sample)
  dplyr::case_when(
    str_detect(s, "dcchip") | str_detect(s, "^dc")   | str_detect(s, "[._-]dc")   ~ "dc",
    str_detect(s, "convchip")| str_detect(s, "^conv")| str_detect(s, "[._-]conv") ~ "conv",
    str_detect(s, "cut.?run")| str_detect(s, "(^|[._-])cr($|[._-])")              ~ "CR",
    str_detect(s, "cut.?tag")| str_detect(s, "(^|[._-])ct($|[._-])")              ~ "CT",
    TRUE ~ NA_character_
  )
}

to_long <- function(sig, phase_label, value_transform=c("log1p","none")) {
  value_transform <- match.arg(value_transform)
  df <- as.data.frame(sig) %>%
    pivot_longer(cols = everything(), names_to="sample", values_to="value") %>%
    mutate(
      sample = trim_all(sample),
      phase  = phase_label,
      method = assign_method(sample)
    ) %>%
    filter(!is.na(method))

  if (value_transform == "log1p") df <- df %>% mutate(value_t = log1p(value))
  else df <- df %>% mutate(value_t = value)

  df
}

cliffs_delta <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  nx <- length(x); ny <- length(y)
  if (nx == 0 || ny == 0) return(NA_real_)
  r <- rank(c(x, y), ties.method="average")
  rx <- sum(r[1:nx])
  Ux <- rx - nx*(nx+1)/2
  (2*Ux)/(nx*ny) - 1
}

pairwise_cliff <- function(df_phase, methods=c("conv","dc","CR","CT")) {
  pairs <- t(combn(methods, 2))
  out <- lapply(seq_len(nrow(pairs)), function(i) {
    A <- pairs[i,1]; B <- pairs[i,2]
    x <- df_phase %>% filter(method == A) %>% pull(value)
    y <- df_phase %>% filter(method == B) %>% pull(value)
    cd <- cliffs_delta(x, y)
    data.frame(A=A, B=B, cliffs_delta=cd)
  })
  bind_rows(out)
}

build_lower_only_delta_mat <- function(pair_df, methods=c("conv","dc","CR","CT"),
                                       blank_diagonal=FALSE) {
  idx <- setNames(seq_along(methods), methods)
  pair_df <- pair_df %>% mutate(A=as.character(A), B=as.character(B))
  lookup <- setNames(pair_df$cliffs_delta, paste(pair_df$A, pair_df$B, sep="__"))

  grid <- expand.grid(A=methods, B=methods, stringsAsFactors=FALSE) %>%
    rowwise() %>%
    mutate(
      i = idx[[A]],
      j = idx[[B]],
      val = {
        if (i < j) {
          NA_real_
        } else if (i == j) {
          if (blank_diagonal) NA_real_ else 0
        } else {
          key <- paste(B, A, sep="__")
          if (!key %in% names(lookup)) NA_real_ else -lookup[[key]]
        }
      }
    ) %>%
    ungroup() %>%
    select(A, B, val)

  grid
}

save_png <- function(p, filename, w, h) {
  ggsave(filename, p, width=w, height=h, dpi=300)
}

raw_sig    <- read_sig(opt$raw, opt$meta_cols)
scaled_sig <- read_sig(opt$scaled, opt$meta_cols)

df <- bind_rows(
  to_long(raw_sig,    "pre(CPM)",     opt$value_transform),
  to_long(scaled_sig, "post(scaled)", opt$value_transform)
) %>%
  filter(
    (phase=="pre(CPM)"       & str_detect(sample, "CPM\\.bw$")) |
      (phase=="post(scaled)" & str_detect(sample, "scaled\\.bw$"))
  ) %>%
  mutate(
    phase  = factor(phase, levels=c("pre(CPM)", "post(scaled)")),
    method = factor(method, levels=c("conv","dc","CR","CT"))
  )

if (nrow(df) == 0) stop("No data left after filtering. Check headers/suffixes.")

p_violin <- ggplot(df, aes(x=method, y=value_t)) +
  geom_violin(scale="width", trim=TRUE, alpha=0.55, color=NA) +
  geom_boxplot(width=0.18, outlier.shape=NA, fill="white", color="black") +
  facet_wrap(~phase, scales="free_y", nrow=1) +
  theme_bw(base_size=12) +
  theme(
    legend.position="none",
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle=20, hjust=1)
  ) +
  labs(y=paste0("signal (", opt$value_transform, ")"))

out_violin <- paste0(opt$outPrefix, ".violin.pre_post.png")
save_png(p_violin, out_violin, opt$width_violin, opt$height_violin)

methods <- c("conv","dc","CR","CT")
pair_pre  <- pairwise_cliff(df %>% filter(phase=="pre(CPM)"), methods) %>% mutate(phase="pre(CPM)")
pair_post <- pairwise_cliff(df %>% filter(phase=="post(scaled)"), methods) %>% mutate(phase="post(scaled)")
pair_all  <- bind_rows(pair_pre, pair_post)

out_pair <- paste0(opt$outPrefix, ".cliffdelta_pairwise.tsv")
fwrite(pair_all, out_pair, sep="\t")

hm_pre  <- build_lower_only_delta_mat(pair_pre,  methods, blank_diagonal=FALSE) %>% mutate(phase="pre(CPM)")
hm_post <- build_lower_only_delta_mat(pair_post, methods, blank_diagonal=FALSE) %>% mutate(phase="post(scaled)")

hm <- bind_rows(hm_pre, hm_post) %>%
  mutate(
    phase = factor(phase, levels=c("pre(CPM)", "post(scaled)")),
    A = factor(A, levels=methods),
    B = factor(B, levels=rev(methods))
  )

p_heat <- ggplot(hm, aes(x=A, y=B, fill=val)) +
  geom_tile(color="grey90", linewidth=0.2, na.rm=TRUE) +
  geom_text(
    data = hm %>% filter(!is.na(val)),
    aes(label=sprintf("%.2f", val)),
    size=3.6
  ) +
  scale_fill_gradient2(
    low="#2166AC", mid="white", high="#B2182B",
    midpoint=0, limits=c(-1,1), na.value="white"
  ) +
  facet_wrap(~phase, nrow=1, drop=FALSE) +
  coord_fixed() +
  theme_bw(base_size=13) +
  theme(axis.title = element_blank()) +
  labs(fill="Cliff's δ")

out_heat <- paste0(opt$outPrefix, ".cliffdelta.heatmap.pre_post.png")
save_png(p_heat, out_heat, opt$width_heatmap, opt$height_heatmap)

