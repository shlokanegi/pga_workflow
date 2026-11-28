#!/usr/bin/env Rscript
# Per-chromosome map of where the isolated false hets actually sit.
#
# Each chromosome is one facet holding two thin haplotype bars (MAT above, PAT below); every false
# het is a vertical tick at its assembly coordinate on that haplotype. The x range is per-facet
# (each haplotype pair scaled to its own length), so positions are legible on small chromosomes --
# lengths are NOT comparable between facets.
#
# WHY A HET APPEARS ON BOTH BARS: a false het is ONE call, but a het snarl is claimed on both
# haplotype assemblies (71.5% of them are), and MAT and PAT have different coordinates for the same
# locus -- chr1 is 244.0 Mb on MAT and 252.1 Mb on PAT. So a single false het contributes one tick
# to each bar it was claimed on. It is still ONE false positive: the count is the `is_primary`
# rows, which is what the benchmark's FP column reports. Ticks are positions, not a tally.
#
# Input:  false_hets_SNP.tsv (evaluate_het_calls_unified.py --dump-false-hets)
#         hg002v1.1.fasta.fai (haplotype contig lengths)
# Output: <out_prefix>_<stage>.png / .pdf
#
# Usage: Rscript plot_false_het_positions.R <false_hets.tsv> <fasta.fai> <out_prefix> [stage]
#        stage defaults to "post" (the deployed pipeline); use "pre" for the unfiltered set.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: plot_false_het_positions.R <false_hets.tsv> <fasta.fai> <out_prefix> [stage]")
}
fp_tsv     <- args[1]
fai_path   <- args[2]
out_prefix <- args[3]
stage_want <- if (length(args) >= 4) args[4] else "post"
censat_bed <- if (length(args) >= 5) args[5] else NA_character_
# "all" keeps every false het; "noncensat" drops the ones inside cenSat, which are FP by
# construction (the truth population is non-censat) and would otherwise dominate the picture.
fp_scope   <- if (length(args) >= 6) args[6] else "all"

chrom_order <- paste0("chr", 1:22)
HAP_Y   <- c(MAT = 2, PAT = 1)     # MAT on top
BAR_HALF <- 0.30                   # thin bars
src_colors <- c(graph_snarl = "#2a78d6", rbh = "#d9762a")
src_labels <- c(graph_snarl = "Graph snarl", rbh = "RBH")

# ---- haplotype contig lengths -------------------------------------------------
fai <- read_tsv(fai_path, col_names = c("contig", "length", "offset", "lb", "lw"),
                col_types = cols_only(contig = col_character(), length = col_double())) %>%
  filter(grepl("_(MATERNAL|PATERNAL)$", contig)) %>%
  mutate(chrom = sub("_(MATERNAL|PATERNAL)$", "", contig),
         hap   = ifelse(grepl("_MATERNAL$", contig), "MAT", "PAT")) %>%
  filter(chrom %in% chrom_order)

# ---- false hets ---------------------------------------------------------------
# NOT comment = "#": RBH call_ids embed '#' (e.g. "0:284#0"), so readr's comment stripping would
# truncate every RBH row mid-field and silently drop the entire source from the plot. Skip the
# leading banner lines by counting them instead.
head_lines <- readLines(fp_tsv, n = 50)
n_skip <- which(!grepl("^#", head_lines))[1] - 1L    # banner lines before the header row
fp <- read_tsv(fp_tsv, skip = n_skip, show_col_types = FALSE) %>%
  filter(stage == stage_want) %>%
  mutate(chrom = sub("_(MATERNAL|PATERNAL)$", "", contig),
         hap   = ifelse(grepl("_MATERNAL$", contig), "MAT", "PAT"),
         pos   = (start + end) / 2) %>%
  filter(chrom %in% chrom_order)

if (fp_scope == "noncensat") {
  if (!"in_censat" %in% names(fp)) stop("dump has no in_censat column; re-run the evaluator")
  fp <- fp %>% filter(in_censat == "no")
}

n_calls <- fp %>% filter(is_primary == "yes") %>% nrow()
cat(sprintf("stage=%s: %s false hets (is_primary rows), %s haplotype ticks\n",
            stage_want, comma(n_calls), comma(nrow(fp))))

# censat bands: the dominant explanation for the dense blocks. 81% of graph false hets sit inside
# censat, where they are FP by construction (the truth population is non-censat), so showing the
# satellite footprint underneath the ticks is what makes the picture interpretable.
censat <- NULL
if (!is.na(censat_bed)) {
  # The cenSat BED carries a UCSC `track ...` header and 9 columns; read positionally and keep
  # the first three, so neither the header line nor the extra columns break the parse.
  cen_lines <- readLines(censat_bed)
  cen_lines <- cen_lines[!grepl("^(track|browser|#)", cen_lines) & nzchar(cen_lines)]
  censat <- read_tsv(I(cen_lines), col_names = FALSE, show_col_types = FALSE,
                     col_types = cols(.default = col_character())) %>%
    transmute(contig = X1, start = as.numeric(X2), end = as.numeric(X3)) %>%
    filter(!is.na(start), grepl("_(MATERNAL|PATERNAL)$", contig)) %>%
    mutate(chrom = sub("_(MATERNAL|PATERNAL)$", "", contig),
           hap   = ifelse(grepl("_MATERNAL$", contig), "MAT", "PAT")) %>%
    filter(chrom %in% chrom_order) %>%
    mutate(y = HAP_Y[hap], ymin = y - BAR_HALF, ymax = y + BAR_HALF,
           chrom = factor(chrom, levels = chrom_order))
  cat(sprintf("censat: %s intervals drawn as bands\n", format(nrow(censat), big.mark = ",")))
}

bars <- fai %>%
  mutate(y = HAP_Y[hap], ymin = y - BAR_HALF, ymax = y + BAR_HALF,
         chrom = factor(chrom, levels = chrom_order))

ticks <- fp %>%
  mutate(y = HAP_Y[hap], ymin = y - BAR_HALF, ymax = y + BAR_HALF,
         chrom = factor(chrom, levels = chrom_order),
         source = factor(source, levels = names(src_colors)))

p <- ggplot() +
  geom_rect(data = bars,
            aes(xmin = 0, xmax = length, ymin = ymin, ymax = ymax),
            fill = "grey95", color = "grey75", linewidth = 0.25) +
  {if (!is.null(censat)) geom_rect(data = censat,
       aes(xmin = start, xmax = end, ymin = ymin, ymax = ymax),
       fill = "#c9b8d8", color = NA) } +
  geom_segment(data = ticks,
               aes(x = pos, xend = pos, y = ymin, yend = ymax, color = source),
               linewidth = 0.09, alpha = 0.22) +
  facet_wrap(~chrom, ncol = 1, scales = "free_x", strip.position = "left") +
  scale_x_continuous(labels = function(x) paste0(x / 1e6, " Mb"),
                     expand = expansion(mult = c(0.005, 0.005))) +
  scale_y_continuous(breaks = unname(HAP_Y), labels = names(HAP_Y),
                     limits = c(1 - BAR_HALF - 0.15, 2 + BAR_HALF + 0.15)) +
  scale_color_manual(values = src_colors, labels = src_labels, name = NULL,
                     guide = guide_legend(override.aes = list(linewidth = 2, alpha = 1))) +
  labs(
    title = sprintf("Where the isolated false hets sit  (SNP, %s-reliability, %s)",
                    stage_want, if (fp_scope == "noncensat") "cenSat calls removed" else "all calls"),
    subtitle = paste0(
      comma(n_calls), " false hets -- called at zygosity>=2 with no truth SNP within 100 bp.\n",
      "One tick per haplotype claim: a het snarl claimed on both haplotypes appears on both bars, ",
      "since MAT and PAT\nhold different coordinates for the same locus. Still one false positive ",
      "each. X range is per-chromosome -- widths are not comparable.\n",
      if (fp_scope == "noncensat")
        "Lilac bands = cenSat. Calls inside them are EXCLUDED here -- what remains is the scoreable false-het population."
      else
        paste0("Lilac bands = cenSat. Calls inside them are FP BY CONSTRUCTION (truth is ",
               "non-censat), which is 81% of graph false hets.")),
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "grey93", linewidth = 0.25),
    strip.text.y.left = element_text(angle = 0, face = "bold", family = "mono",
                                     size = 9, hjust = 1),
    axis.text.y = element_text(family = "mono", size = 7, color = "grey35"),
    axis.text.x = element_text(size = 7, color = "grey35"),
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 8.5, color = "grey30", lineheight = 1.25),
    panel.spacing.y = unit(1.5, "pt")
  )

ggsave(paste0(out_prefix, "_", stage_want, "_", fp_scope, ".png"), p, width = 14, height = 17, dpi = 150,
       limitsize = FALSE)
ggsave(paste0(out_prefix, "_", stage_want, "_", fp_scope, ".pdf"), p, width = 14, height = 17, limitsize = FALSE)

# density summary, so the visual can be checked against numbers
summ <- fp %>%
  count(chrom, hap, source) %>%
  tidyr::pivot_wider(names_from = c(hap, source), values_from = n, values_fill = 0) %>%
  arrange(match(chrom, chrom_order))
print(as.data.frame(summ))

cat("wrote:\n ", paste0(out_prefix, "_", stage_want, "_", fp_scope, ".png"), "\n ",
    paste0(out_prefix, "_", stage_want, "_", fp_scope, ".pdf"), "\n")
