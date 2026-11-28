#!/usr/bin/env Rscript
# =====================================================================================
# Anchor counts surviving each filter stage, from the wide funnel TSVs.
#
# The funnel TSV is one ROW per configuration with four numbers per stage, which is compact for
# joining into summary.tsv but unreadable as a progression. This reshapes it long (one row per
# stage per metric), writes that out, and plots it.
#
# TWO THINGS THE PLOT IS MEANT TO MAKE OBVIOUS
#   1. how much of the HET signal -- the part that actually drives phasing -- each filter removes,
#      which aggregate anchor counts hide;
#   2. that hom_sites can RISE across a stage. A het site that loses one of its two slots to a
#      filter becomes a one-slot site, and a one-slot site reads as homozygous. So a jump in
#      "hom" is not anchors appearing, it is het sites being demoted. The dashed line marks the
#      raw het level to keep that visible.
#
# usage:  Rscript scripts/plot_anchor_funnel.R <out_prefix> <funnel.tsv> [funnel.tsv ...]
# =====================================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: plot_anchor_funnel.R <out_prefix> <funnel.tsv> [...]")
prefix <- args[1]
files  <- args[-1]

METRIC_COLORS <- c("anchor_rows" = "#332288", "sites" = "#44AA99",
                   "hom_sites"   = "#4477AA", "het_sites" = "#CC6677")
METRIC_LABELS <- c("anchor_rows" = "anchors (rows)", "sites" = "sites",
                   "hom_sites" = "hom sites", "het_sites" = "het sites")

theme_plain <- function(base = 12) {
  theme_bw(base_size = base) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey93", linewidth = 0.3),
          panel.border     = element_rect(colour = "grey70", linewidth = 0.4),
          plot.title       = element_text(face = "bold", size = base + 1),
          plot.subtitle    = element_text(colour = "grey35", size = base - 2),
          legend.position  = "top", legend.title = element_blank(),
          strip.background = element_rect(fill = "grey95", colour = "grey70", linewidth = 0.4),
          strip.text       = element_text(face = "bold", size = base - 1))
}

# ---- wide -> long, keeping the stage order the header was written in ------------------
read_one <- function(path) {
  w <- read_tsv(path, show_col_types = FALSE, col_types = cols(.default = "c"))
  metric_cols <- grep("_(anchor_rows|sites|hom_sites|het_sites)$", names(w), value = TRUE)
  # stage order = order of first appearance, which anchor_funnel_stats.py writes in pipeline order
  stages <- unique(sub("_(anchor_rows|hom_sites|het_sites|sites)$", "", metric_cols))
  w %>%
    select(label, all_of(metric_cols)) %>%
    pivot_longer(-label, names_to = "col", values_to = "count") %>%
    mutate(
      # Longest suffix FIRST and tested explicitly. A single regex with a greedy `.*_` prefix
      # silently captures "sites" out of "raw_hom_sites", collapsing hom/het into the site total.
      metric = case_when(
        grepl("_anchor_rows$", col) ~ "anchor_rows",
        grepl("_hom_sites$",   col) ~ "hom_sites",
        grepl("_het_sites$",   col) ~ "het_sites",
        grepl("_sites$",       col) ~ "sites",
        TRUE ~ NA_character_
      ),
      stage  = sub("_(anchor_rows|hom_sites|het_sites|sites)$", "", col),
      stage  = factor(stage, levels = stages),
      count  = as.numeric(count)
    ) %>%
    select(label, stage, metric, count)
}

d <- bind_rows(lapply(files, read_one)) %>%
  mutate(metric = factor(metric, levels = names(METRIC_COLORS)))

write_tsv(d %>% arrange(label, stage, metric), paste0(prefix, ".tidy.tsv"))

# retention against the raw stage, which is what the question is actually about
raw_het <- d %>% filter(metric == "het_sites") %>% group_by(label) %>%
  slice(1) %>% select(label, raw_het = count)
d <- d %>% left_join(raw_het, by = "label")

n_cfg <- length(unique(d$label))

p <- ggplot(d, aes(x = stage, y = count, colour = metric, group = metric)) +
  geom_hline(data = raw_het, aes(yintercept = raw_het), linetype = "dashed",
             colour = "grey60", linewidth = 0.35) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.6) +
  scale_colour_manual(values = METRIC_COLORS, labels = METRIC_LABELS) +
  scale_y_continuous(labels = comma, limits = c(0, NA)) +
  labs(
    title = "Anchors surviving each filter stage",
    subtitle = paste0(
      "dashed line = raw het-site count, the phasing signal the filters start from.\n",
      "hom rising across a stage means het sites losing a slot and being counted as hom, ",
      "not new anchors."),
    x = NULL, y = "count"
  ) +
  theme_plain()

if (n_cfg > 1) p <- p + facet_wrap(~ label, scales = "free_y")

h <- if (n_cfg > 1) 3.2 * ceiling(n_cfg / 2) + 1.5 else 6
w <- if (n_cfg > 1) 12 else 8
ggsave(paste0(prefix, ".png"), p, width = w, height = h, dpi = 300, bg = "white")
if (capabilities("cairo")) {
  cairo_pdf(paste0(prefix, ".pdf"), width = w, height = h); print(p); invisible(dev.off())
}
cat("wrote", paste0(prefix, c(".png", ".pdf", ".tidy.tsv")), sep = "\n  ")
cat("\n\n-- het retention --\n")
d %>% filter(metric == "het_sites") %>%
  mutate(pct_of_raw = sprintf("%.1f%%", 100 * count / raw_het)) %>%
  select(label, stage, het_sites = count, pct_of_raw) %>%
  as.data.frame() %>% print(row.names = FALSE)
