#!/usr/bin/env Rscript
# ggplot2 rendering of the per-chromosome SNP precision/recall benchmark, matching the layout
# and information content of the interactive Artifact (open dot = pre-reliability, filled = post,
# a connecting segment showing what the reliability filter did on that chromosome), one panel per
# method (graph_only, graph_plus_rbh).
#
# Input:  benchmark_SNP_by_chrom.tsv, as written by evaluate_het_calls_unified.py --out-by-chrom
# Output: <out-prefix>_graph_only.png, <out-prefix>_graph_plus_rbh.png, <out-prefix>_combined.pdf
#
# Usage: Rscript plot_per_chrom_pr.R <benchmark_SNP_by_chrom.tsv> <out_prefix>

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(forcats)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: plot_per_chrom_pr.R <benchmark_SNP_by_chrom.tsv> <out_prefix>")
in_tsv <- args[1]
out_prefix <- args[2]
# The benchmark now reports two call scopes. Default to noncensat_calls: calls inside censat have
# no truth available to match (the truth population is non-censat) and are FP by construction, so
# all_calls precision is dominated by an artefact rather than by caller behaviour.
scope_want <- if (length(args) >= 3) args[3] else "noncensat_calls"

chrom_order <- paste0("chr", 1:22)

df <- read_tsv(in_tsv, comment = "#", show_col_types = FALSE)
if ("scope" %in% names(df)) df <- dplyr::filter(df, scope == scope_want)
df <- df %>%
  mutate(
    chrom = factor(chrom, levels = rev(chrom_order)),   # rev() so chr1 plots at the top
    stage = factor(stage, levels = c("pre", "post"), labels = c("Pre-reliability", "Post-reliability"))
  )

method_labels <- c(graph_only = "Graph only", graph_plus_rbh = "Graph + RBH")
method_colors <- c(graph_only = "#2a78d6", graph_plus_rbh = "#d9762a")   # same categorical pair as the Artifact

# One long-format table -> one plot per (method, metric) via facets, so precision and recall share
# axes/scales the same way across both method panels.
long <- df %>%
  select(chrom, method, stage, precision, recall) %>%
  pivot_longer(c(precision, recall), names_to = "metric", values_to = "value") %>%
  mutate(metric = factor(metric, levels = c("precision", "recall"),
                         labels = c("Precision", "Recall")))

# Segment (pre -> post) needs pre/post side by side per (chrom, method, metric)
seg <- long %>%
  pivot_wider(names_from = stage, values_from = value) %>%
  rename(pre = `Pre-reliability`, post = `Post-reliability`)

make_panel <- function(m, show_legend = TRUE) {
  ld <- long %>% filter(method == m)
  sg <- seg %>% filter(method == m)
  col <- method_colors[[m]]

  ggplot() +
    geom_segment(data = sg, aes(x = pre, xend = post, y = chrom, yend = chrom),
                 color = col, linewidth = 0.5, alpha = 0.55) +
    geom_point(data = ld, aes(x = value, y = chrom, shape = stage),
               color = col, fill = col, size = 2.6, stroke = 1.1, show.legend = show_legend) +
    scale_shape_manual(values = c("Pre-reliability" = 21, "Post-reliability" = 19),
                       name = NULL) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                       labels = scales::number_format(accuracy = 0.01)) +
    facet_wrap(~metric, nrow = 1) +
    labs(title = paste0(method_labels[[m]], "  (", scope_want, ")"), x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
      panel.grid.major.x = element_line(color = "grey92", linewidth = 0.3),
      strip.text = element_text(face = "bold", size = 10),
      plot.title = element_text(face = "bold", size = 12, color = col),
      legend.position = "bottom",
      axis.text.y = element_text(family = "mono", size = 8.5)
    )
}

# Standalone panels each carry their own legend; in the combined figure the shape meaning
# (open=pre, filled=post) is shared, so showing it once avoids two identically-labelled legends
# in different colors sitting side by side.
p_graph <- make_panel("graph_only", show_legend = TRUE)
p_rbh   <- make_panel("graph_plus_rbh", show_legend = TRUE)

ggsave(paste0(out_prefix, "_graph_only.png"), p_graph, width = 7, height = 8, dpi = 150)
ggsave(paste0(out_prefix, "_graph_plus_rbh.png"), p_rbh, width = 7, height = 8, dpi = 150)

# Combined figure: both methods side by side, sharing the chromosome axis -- the single-file
# version worth attaching to a writeup.
combined <- (p_graph + make_panel("graph_plus_rbh", show_legend = FALSE)) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
ggsave(paste0(out_prefix, "_combined.pdf"), combined, width = 12, height = 8)
ggsave(paste0(out_prefix, "_combined.png"), combined, width = 12, height = 8, dpi = 150)

cat("wrote:\n",
    paste0(out_prefix, "_graph_only.png"), "\n",
    paste0(out_prefix, "_graph_plus_rbh.png"), "\n",
    paste0(out_prefix, "_combined.png"), "\n",
    paste0(out_prefix, "_combined.pdf"), "\n")
