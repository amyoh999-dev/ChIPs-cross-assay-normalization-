#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(effsize)
  library(patchwork)
})

anchors_file    <- "anchors.tsv"
background_file <- "background.tsv"
out_prefix      <- "anchor_vs_background"

assay_levels <- c("convChIP", "dcChIP", "CR", "CT")

wilcox_neglog10p <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  n1 <- length(x); n2 <- length(y)
  if (n1 < 2 || n2 < 2) return(list(W=NA_real_, z=NA_real_, neglog10p=NA_real_))

  N <- n1 + n2
  xy <- c(x, y)

  r <- rank(xy, ties.method="average")
  W <- sum(r[seq_len(n1)])
  mu <- n1 * (N + 1) / 2

  tab <- table(xy)
  t <- as.numeric(tab[tab > 1])
  tie_term <- if (length(t) == 0) 0 else sum(t^3 - t)

  varW <- (n1 * n2 / 12) * ((N + 1) - tie_term / (N * (N - 1)))
  if (!is.finite(varW) || varW <= 0) return(list(W=W, z=NA_real_, neglog10p=NA_real_))

  z <- (W - mu) / sqrt(varW)
  logp <- log(2) + pnorm(-abs(z), log.p=TRUE)
  neglog10p <- -logp / log(10)

  list(W=W, z=z, neglog10p=neglog10p)
}

anc <- fread(anchors_file)
bgr <- fread(background_file)

required <- c("id","chr","start","end", assay_levels)
if (!all(required %in% colnames(anc))) stop("Missing columns in anchors")
if (!all(required %in% colnames(bgr))) stop("Missing columns in background")

anc_long <- melt(anc, id.vars=c("id","chr","start","end"),
                 measure.vars=assay_levels, variable.name="assay", value.name="signal")
anc_long[, type := "anchor"]

bgr_long <- melt(bgr, id.vars=c("id","chr","start","end"),
                 measure.vars=assay_levels, variable.name="assay", value.name="signal")
bgr_long[, type := "background"]

dt <- rbindlist(list(anc_long, bgr_long), use.names=TRUE)
dt <- dt[is.finite(signal) & signal > 0]
dt[, assay := factor(assay, levels=assay_levels)]
dt[, type  := factor(type, levels=c("anchor","background"))]
dt[, yplot := log1p(signal)]

stats_list <- lapply(assay_levels, function(a) {
  sub <- dt[assay == a]
  x <- sub[type=="anchor", signal]
  y <- sub[type=="background", signal]

  res <- wilcox_neglog10p(x, y)
  cd  <- cliff.delta(x, y)$estimate

  data.table(
    assay = a,
    n_anchor = length(x),
    n_background = length(y),
    W = res$W,
    z = res$z,
    neg_log10_p = res$neglog10p,
    cliff_delta = as.numeric(cd)
  )
})

stats_dt <- rbindlist(stats_list)
fwrite(stats_dt, paste0(out_prefix, "_stats.tsv"), sep="\t", quote=FALSE)

label_dt <- copy(stats_dt)
label_dt[, label := paste0("\u2212log10(p)=", sprintf("%.1f", neg_log10_p),
                           " | Cliff \u03B4=", sprintf("%.2f", cliff_delta))]
ymax_dt <- dt[, .(ymax = max(yplot, na.rm=TRUE)), by=assay]
label_dt <- merge(label_dt, ymax_dt, by="assay", all.x=TRUE)
label_dt[, ylab := ymax * 1.05]

base_panel <- function(d, lab_row) {
  ggplot(d, aes(x=type, y=yplot)) +
    geom_violin(scale="width", trim=TRUE, alpha=0.55, color=NA) +
    geom_boxplot(width=0.18, outlier.shape=NA, fill="white", color="black") +
    theme_bw(base_size=12) +
    theme(legend.position="none", axis.title.x = element_blank()) +
    labs(y="log1p(signal)", title=as.character(unique(d$assay))) +
    geom_text(data = lab_row, aes(x=1.5, y=ylab, label=label),
              inherit.aes=FALSE, size=3.2) +
    coord_cartesian(clip="off")
}

get_lab <- function(a) label_dt[assay == a]
p_conv <- base_panel(dt[assay=="convChIP"], get_lab("convChIP"))
p_dc   <- base_panel(dt[assay=="dcChIP"],   get_lab("dcChIP"))
p_cr   <- base_panel(dt[assay=="CR"],       get_lab("CR"))
p_ct   <- base_panel(dt[assay=="CT"],       get_lab("CT"))

p <- (p_conv | p_dc) / (p_cr | p_ct)
ggsave(paste0(out_prefix, "_violin.png"), p, width=11, height=7, dpi=300)
