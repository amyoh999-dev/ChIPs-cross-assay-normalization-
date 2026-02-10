#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
})

kb <- "3kb"

read_gene_set <- function(path) {
  x <- readLines(path, warn = FALSE)
  x <- trimws(x)
  unique(x[x != ""])
}

prom_df <- read_tsv(
  "promoters_3kb.bed",
  col_names = c("chr", "start", "end", "gene"),
  col_types = "ciic",
  show_col_types = FALSE
)

bg_genes <- prom_df$gene |>
  as.character() |>
  trimws() |>
  (\(x) unique(x[x != "" & !is.na(x)]))()

gene_files <- c(
  conv     = "conv.promoter3kb.genes.txt",
  dc       = "dc.promoter3kb.genes.txt",
  CRmerged = "CRmerged.promoter3kb.genes.txt",
  CTmerged = "CTmerged.promoter3kb.genes.txt"
)

gene_sets <- lapply(gene_files, read_gene_set)
union_genes <- sort(unique(unlist(gene_sets)))

ego <- enrichGO(
  gene          = union_genes,
  universe      = bg_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE
)

ego_df <- as.data.frame(ego)

out_all   <- paste0("GO_BP_union_stg5_27me3_conv_dc_CRmerged_CTmerged_", kb, ".tsv")
out_top10 <- paste0("GO_BP_union_stg5_27me3_conv_dc_CRmerged_CTmerged_", kb, "_top10.tsv")
out_png   <- paste0("GO_BP_union_stg5_27me3_top10_dotplot_", kb, ".png")

write_tsv(ego_df, out_all)
if (nrow(ego_df) == 0) quit(save = "no", status = 0)

ord <- order(ego_df$p.adjust, na.last = NA)
top_n <- min(10, length(ord))
ego_top10 <- ego_df[ord[1:top_n], ]

ego_top10$GeneRatioNum <-
  as.numeric(sub("/.*", "", ego_top10$GeneRatio)) /
  as.numeric(sub(".*/", "", ego_top10$GeneRatio))

ego_top10 <- ego_top10[order(ego_top10$GeneRatioNum), ]
ego_top10$Description <- factor(ego_top10$Description, levels = ego_top10$Description)

write_tsv(ego_top10, out_top10)

p <- ggplot(ego_top10, aes(x = GeneRatioNum, y = Description)) +
  geom_point(aes(size = Count, color = -log10(p.adjust))) +
  scale_color_gradient(low = "#f2e5ff", high = "#4b0082") +
  scale_size(range = c(3, 8)) +
  labs(
    title = paste0("Top 10 GO BP (stg5 27me3 \u2013 ", kb, ")"),
    x     = "Gene Ratio",
    y     = NULL,
    color = "-log10(adj p)",
    size  = "Gene count"
  ) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.y = element_text(size = 9))

ggsave(out_png, p, width = 10, height = 5, dpi = 300)
