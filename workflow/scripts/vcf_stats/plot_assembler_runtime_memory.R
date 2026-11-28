#!/usr/bin/env Rscript
# Two-panel bar plot of assembler runtime and peak memory.
# Panels share x-axis (assembler) and use stable per-tool colors that match
# the SV-benchmarking script. Designed to live next to the SV concordance plot
# on the same slide.
#
# Data is provided via --inputs (CSV-like triplets) so it stays self-describing
# at the call-site:
#   <Label>,<runtime_hours>,<memory_gb>

suppressPackageStartupMessages({
  library(optparse)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(ggrepel)
})

# --- Global font: Helvetica ---------------------------------------------------
PLOT_FONT <- "Helvetica"
ggplot2::update_geom_defaults("text",  list(family = PLOT_FONT))
ggplot2::update_geom_defaults("label", list(family = PLOT_FONT))

# --- Helper: wrap labels at '_' (same convention as the SV script) -----------
wrap_text <- function(x, w = 18) {
  vapply(x, function(s) {
    spaced <- gsub("_", " ", s, fixed = TRUE)
    wrapped <- paste(strwrap(spaced, width = w), collapse = "\n")
    gsub(" ", "_", wrapped, fixed = TRUE)
  }, character(1))
}

# --- CLI ----------------------------------------------------------------------
option_list <- list(
  make_option("--output", type = "character", default = NULL,
              help = "Output PNG path."),
  make_option("--width",  type = "double",    default = 8.0,
              help = "Plot width  (inches) [default %default]"),
  make_option("--height", type = "double",    default = 4.5,
              help = "Plot height (inches) [default %default]")
)
parser <- OptionParser(option_list = option_list)
opts <- parse_args(parser, positional_arguments = TRUE)

# Each positional arg is "Label,runtime_hours,memory_gb"
if (length(opts$args) == 0 || is.null(opts$options$output)) {
  cat("Usage: Rscript plot_assembler_runtime_memory.R \\\n")
  cat("    --output OUT.png \\\n")
  cat("    'Hifiasm,15,220' 'Hifiasm_without_error_correction,6,70' 'PGA,4,250'\n")
  quit(status = 1)
}

parse_triplet <- function(s) {
  p <- strsplit(s, ",", fixed = TRUE)[[1]]
  if (length(p) != 3) stop(sprintf("Bad triplet '%s'", s))
  data.frame(
    label   = p[1],
    runtime = as.numeric(p[2]),
    memory  = as.numeric(p[3]),
    stringsAsFactors = FALSE
  )
}

df <- do.call(rbind, lapply(opts$args, parse_triplet))
cat("Parsed:\n"); print(df)

# --- color map (kept in sync with the SV plot) -------------------------------
LABEL_COLOR_MAP <- c(
  "Hapdiff (PGA)"             = "#1C3F94",
  "Hapdiff (Hifiasm_noEC)"    = "#7497C3",
  "Hapdiff (Hifiasm)"         = "#D79051",
  "Hapdiff (Hifiasm_HiC)"     = "#E37D7E",
  "Hapdiff (PGA_gfase)"       = "#2ca02c",
  "Hapdiff (Shasta0_HapDup)"  = "#8c564b",
  "Sniffles"                  = "#9467bd",
  "CuteSV"                    = "#17becf",
  "PGA"                              = "#1C3F94",
  "Hifiasm"                          = "#D79051",
  "Hifiasm_with_error_correction"    = "#D79051",
  "Hifiasm_without_error_correction" = "#7497C3",
  "Shasta_HapDup"                    = "#8c564b",
  "Shasta0_HapDup"                   = "#8c564b"
)
FALLBACK_PALETTE <- c(
  "#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd",
  "#8c564b","#e377c2","#7f7f7f","#bcbd22","#17becf"
)
color_for_label <- function(label) {
  if (label %in% names(LABEL_COLOR_MAP)) return(LABEL_COLOR_MAP[[label]])
  h <- sum(utf8ToInt(label)) %% length(FALLBACK_PALETTE) + 1
  FALLBACK_PALETTE[h]
}
df$tool_color <- vapply(df$label, color_for_label, character(1))
TOOL_COLORS <- setNames(df$tool_color, df$label)

# Order: ascending runtime (fastest left). Ties → memory ascending.
df <- df %>% arrange(runtime, memory)
df$label_f <- factor(df$label, levels = df$label)

# --- dual-axis dot plot -------------------------------------------------------
# Runtime points use the LEFT y-axis directly. Memory points are scaled into
# the same axis-range, then a sec_axis() inverts the scaling for right-side
# tick labels in GB.
runtime_max <- max(df$runtime, na.rm = TRUE) * 1.20
memory_max  <- max(df$memory,  na.rm = TRUE) * 1.20
# Round axis tops to nice numbers
runtime_top <- ceiling(runtime_max / 5) * 5         # nearest 5h
memory_top  <- ceiling(memory_max  / 50) * 50       # nearest 50GB
SCALE <- runtime_top / memory_top                   # scale memory -> runtime axis

# Per-tool colors for x-axis labels (vector matches the order of label_f levels).
# These are the ONLY colored bits of the plot — everything else is black.
xaxis_colors <- TOOL_COLORS[levels(df$label_f)]

dot_plot <- ggplot(df, aes(x = label_f)) +
  # runtime point (left axis), outlined-only shape
  geom_point(aes(y = runtime, shape = "Runtime (h)"),
             color = "black", size = 7, stroke = 1.6) +
  # memory point (scaled into runtime axis range), outlined-only shape
  geom_point(aes(y = memory * SCALE, shape = "Peak memory (GB)"),
             color = "black", size = 7, stroke = 1.6) +
  scale_shape_manual(name = NULL,
                     values = c("Runtime (h)" = 1, "Peak memory (GB)" = 2),
                     breaks = c("Runtime (h)", "Peak memory (GB)"),
                     guide  = guide_legend(override.aes = list(
                       size = 7, stroke = 1.6, color = "black"))) +
  scale_y_continuous(name = "Runtime (hours)",
                     limits = c(0, runtime_top),
                     breaks = pretty(c(0, runtime_top), n = 6),
                     sec.axis = sec_axis(~ . / SCALE,
                                         name = "Peak memory (GB)",
                                         breaks = pretty(c(0, memory_top), n = 6))) +
  scale_x_discrete(labels = function(x) wrap_text(x, 18),
                   expand = expansion(add = c(0.6, 0.9))) +
  labs(x = NULL) +
  theme_bw(base_size = 14, base_family = PLOT_FONT) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_line(color = "lightgrey", linetype = "dotted"),
        # x-axis tool names are the ONLY colored text in the plot
        axis.text.x  = element_text(face = "bold", size = 13, colour = xaxis_colors),
        axis.text.y       = element_text(size = 12, color = "black"),
        axis.text.y.left  = element_text(color = "black"),
        axis.text.y.right = element_text(color = "black"),
        axis.title.y       = element_text(face = "bold", size = 15, color = "black"),
        axis.title.y.right = element_text(face = "bold", size = 15, color = "black"),
        legend.position    = "bottom",
        legend.justification = "center",
        legend.text  = element_text(face = "bold", size = 13, color = "black"),
        plot.margin = margin(10, 16, 10, 10))

ggsave(opts$options$output, dot_plot,
       width = opts$options$width, height = opts$options$height,
       dpi = 300, bg = "white")
cat("Plot saved to ", opts$options$output, "\n", sep = "")

# Also write a TSV alongside for reference
tsv_path <- sub("\\.png$", "_summary.tsv", opts$options$output)
write.table(
  df %>% select(Assembly = label, Runtime_h = runtime, Memory_GB = memory),
  tsv_path, sep = "\t", row.names = FALSE, quote = FALSE)
cat("TSV summary saved to ", tsv_path, "\n", sep = "")
