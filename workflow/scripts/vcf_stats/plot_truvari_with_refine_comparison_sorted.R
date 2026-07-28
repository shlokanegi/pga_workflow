#!/usr/bin/env Rscript
# Plot Truvari refine F1, Recall, Precision per tool.
#   - Bar plot:   3 panels (F1 / Recall / Precision), bars sorted desc per panel.
#   - Dot plot:   horizontal — Y = assembler, X = value, three colored dots per
#                 row (Recall / F1 / Precision) connected by a grey line.
# Drops the genotype-accuracy panel. Colours stable per tool label across panels.

suppressPackageStartupMessages({
  library(optparse)
  library(jsonlite)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

# --- Global font: Helvetica ---------------------------------------------------
PLOT_FONT <- "Helvetica"
# Apply to every geom that draws text or labels
ggplot2::update_geom_defaults("text",  list(family = PLOT_FONT))
ggplot2::update_geom_defaults("label", list(family = PLOT_FONT))

# --- Helper: Wrap long text labels --------------------------------------------
# Treats '_' as a word boundary so identifiers like
# "Hifiasm_without_error_correction" can be wrapped onto multiple lines.
wrap_text <- function(x, w = 18) {
  vapply(x, function(s) {
    spaced <- gsub("_", " ", s, fixed = TRUE)
    wrapped <- paste(strwrap(spaced, width = w), collapse = "\n")
    # restore original separator within each line so the displayed identifier
    # remains visually consistent with the source label
    gsub(" ", "_", wrapped, fixed = TRUE)
  }, character(1))
}

# --- CLI ----------------------------------------------------------------------
option_list <- list(
  make_option("--inputs", type = "character", default = NULL,
              help = paste0("Comma-separated triplets refined.json,summary.json,Label. ",
                            "Pass multiple via --inputs ',,,;,,;...' OR repeat the flag.")),
  make_option("--output", type = "character", default = NULL,
              help = "Output bar-plot path (PNG). Companion '*_lines.png' is also written."),
  make_option("--title",  type = "character", default = "Truvari Benchmark Results",
              help = "Main title (currently used only in console messages)."),
  # Increased default width slightly to accommodate longer labels
  make_option("--width",  type = "double", default = 8.5,  help = "Bar plot width (inches)"),
  make_option("--height", type = "double", default = 4.0,  help = "Bar plot height (inches)")
)
parser <- OptionParser(option_list = option_list)
opts <- parse_args(parser, positional_arguments = TRUE)

# Allow either: a single --inputs containing many triplets separated by ';'
# OR positional triplets (one triplet per argument).
input_strings <- character()
if (!is.null(opts$options$inputs)) {
  input_strings <- strsplit(opts$options$inputs, ";", fixed = TRUE)[[1]]
}
if (length(opts$args) > 0) {
  input_strings <- c(input_strings, opts$args)
}
input_strings <- input_strings[nzchar(input_strings)]

if (length(input_strings) == 0 || is.null(opts$options$output)) {
  cat("Usage: Rscript plot_truvari_with_refine_comparison_sorted.R \\\n")
  cat("    --output OUT.png \\\n")
  cat("    refined.json,summary.json,Label   refined.json,summary.json,Label   ...\n")
  cat("  OR\n")
  cat("    --inputs 'refined.json,summary.json,Label;refined.json,summary.json,Label'\n")
  quit(status = 1)
}

# --- color maps ---------------------------------------------------------------
LABEL_COLOR_MAP <- c(
  "Hapdiff (PGA)"             = "#1C3F94",
  "Hapdiff (Hifiasm_noEC)"    = "#7497C3",
  "Hapdiff (Hifiasm)"         = "#D79051",
  "Hapdiff (Hifiasm_HiC)"     = "#E37D7E",
  "Hapdiff (PGA_gfase)"       = "#2ca02c",
  "Hapdiff (Shasta0_HapDup)"  = "#8c564b",
  "Sniffles"                  = "#9467bd",
  "CuteSV"                    = "#17becf",
  # Short-form aliases used in some runs
  "PGA"                              = "#1C3F94",
  "Hifiasm"                          = "#D79051",
  "Hifiasm_with_error_correction"    = "#D79051",
  "Hifiasm_without_error_correction" = "#7497C3",
  "Shasta_HapDup"                    = "#8c564b"
)
FALLBACK_PALETTE <- c(
  "#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd",
  "#8c564b","#e377c2","#7f7f7f","#bcbd22","#17becf"
)
color_for_label <- function(label) {
  if (label %in% names(LABEL_COLOR_MAP)) return(LABEL_COLOR_MAP[[label]])
  # Deterministic hash-based fallback
  h <- sum(utf8ToInt(label)) %% length(FALLBACK_PALETTE) + 1
  FALLBACK_PALETTE[h]
}

# Okabe-Ito (colorblind-safe) for the three metrics
METRIC_COLOR <- c(
  "Recall"    = "#009E73",  # bluish-green
  "F1-score"  = "#D55E00",  # vermillion
  "Precision" = "#0072B2"   # blue
)
# Plot order: recall < F1 < precision (matches typical x-axis ordering)
METRIC_ORDER <- c("Recall", "F1-score", "Precision")

# --- load data ----------------------------------------------------------------
load_one <- function(spec) {
  parts <- strsplit(spec, ",", fixed = TRUE)[[1]]
  if (length(parts) < 3) {
    stop(sprintf("Bad input spec '%s' — need refined.json,summary.json,Label", spec))
  }
  refined_path <- parts[1]
  summary_path <- parts[2]
  label <- paste(parts[-c(1, 2)], collapse = ",")

  d <- jsonlite::read_json(refined_path, simplifyVector = TRUE)
  rec  <- if (!is.null(d$recall))    as.numeric(d$recall)    else 0
  prec <- if (!is.null(d$precision)) as.numeric(d$precision) else 0
  f1   <- if (!is.null(d$f1))        as.numeric(d$f1)        else 0
  tp   <- if (!is.null(d$TP))        as.integer(d$TP)
          else if (!is.null(d[["TP-comp"]])) as.integer(d[["TP-comp"]])
          else 0L
  tp_b <- if (!is.null(d[["TP-base"]])) as.integer(d[["TP-base"]])
          else as.integer(tp)
  fp   <- if (!is.null(d$FP)) as.integer(d$FP) else 0L
  fn   <- if (!is.null(d$FN)) as.integer(d$FN) else 0L

  gt_acc <- 0
  if (file.exists(summary_path)) {
    s <- tryCatch(jsonlite::read_json(summary_path, simplifyVector = TRUE),
                  error = function(e) NULL)
    if (!is.null(s) && !is.null(s$gt_concordance))
      gt_acc <- as.numeric(s$gt_concordance)
  }

  data.frame(
    label = label,
    f1 = f1, recall = rec, precision = prec,
    tp_count = tp, tp_base = tp_b, fp = fp, fn = fn,
    gt_accuracy = gt_acc,
    stringsAsFactors = FALSE
  )
}

cat("Parsing inputs...\n")
results <- do.call(rbind, lapply(input_strings, function(s) {
  cat("  - Loading: ", s, "\n", sep = "")
  load_one(s)
}))
if (nrow(results) == 0) {
  stop("No valid inputs loaded.")
}

# Stable color per label
results$tool_color <- vapply(results$label, color_for_label, character(1))
TOOL_COLORS <- setNames(results$tool_color, results$label)

# --- bar plot helpers ---------------------------------------------------------
make_metric_panel <- function(df, metric_col, panel_title, y_min, y_max, y_step) {
  d <- df %>%
    mutate(value = .data[[metric_col]]) %>%
    arrange(desc(value), label) %>%
    mutate(rank = row_number(),
           label_f = factor(label, levels = label))

  ticks <- seq(y_min, y_max, by = y_step)
  tick_labels <- ifelse(seq_along(ticks) %% 2 == 1, sprintf("%.2f", ticks), "")
  label_offset <- (y_max - y_min) * 0.012
  tp_label_y <- y_min + 0.01

  p <- ggplot(d, aes(x = label_f, y = value, fill = label)) +
    geom_col(width = 0.8, color = "black", linewidth = 0.3) +
    geom_text(aes(y = pmin(value + label_offset, y_max - label_offset),
                  label = sprintf("%.3f", value)),
              vjust = 0, size = 6, fontface = "bold") +
    scale_fill_manual(values = TOOL_COLORS, guide = "none") +
    scale_y_continuous(breaks = ticks, labels = tick_labels, expand = c(0, 0)) +
    coord_cartesian(ylim = c(y_min, y_max), clip = "off") +
    labs(x = NULL, y = NULL, title = panel_title) +
    theme_bw(base_size = 13, base_family = PLOT_FONT) +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor   = element_blank(),
          panel.grid.major.y = element_line(color = "lightgrey"),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.text.y = element_text(size = 16),
          plot.title = element_text(face = "bold", hjust = 0.5, size = 18))

  # F1 panel: add rotated TP=N labels inside the bar
  if (metric_col == "f1") {
    p <- p + geom_text(aes(y = tp_label_y, label = sprintf("TP = %s", format(tp_count, big.mark = ","))),
                       angle = 90, hjust = 0, size = 6, color = "white", fontface = "bold")
  }
  p
}

# --- bar plot -----------------------------------------------------------------
metrics_def <- list(
  list(col = "f1",        title = "F1-score",  ymin = 0.80, ymax = 0.90, step = 0.02),
  list(col = "recall",    title = "Recall",    ymin = 0.70, ymax = 0.80, step = 0.02),
  list(col = "precision", title = "Precision", ymin = 0.90, ymax = 1.00, step = 0.02)
)
panels <- lapply(metrics_def, function(m)
  make_metric_panel(results, m$col, m$title, m$ymin, m$ymax, m$step))

# Build a top-row legend showing one swatch per tool
legend_df <- data.frame(label = factor(results$label, levels = results$label),
                        x = seq_len(nrow(results)), y = 1)
legend_p <- ggplot(legend_df, aes(x = x, y = y, fill = label)) +
  geom_tile(width = 0.6, height = 0.6) +
  # Wrapped text and increased xlim so the legend doesn't get cut off
  geom_text(aes(label = wrap_text(label, 15)), nudge_x = 0.5, hjust = 0, size = 5, fontface = "bold", lineheight = 0.8) +
  scale_fill_manual(values = TOOL_COLORS, guide = "none") +
  coord_cartesian(xlim = c(0.5, nrow(results) + 6), ylim = c(0.5, 1.5)) +
  theme_void()

bar_plot <- (legend_p / (panels[[1]] | panels[[2]] | panels[[3]])) +
  plot_layout(heights = c(1, 8))

ggsave(opts$options$output, bar_plot,
       width = opts$options$width, height = opts$options$height,
       dpi = 300, bg = "white")
cat("Plot saved to ", opts$options$output, "\n", sep = "")

# --- dot plot (horizontal) ----------------------------------------------------
# Reshape to long so we get one row per (tool, metric)
long_df <- results %>%
  transmute(label, Recall = recall, `F1-score` = f1, Precision = precision) %>%
  pivot_longer(-label, names_to = "metric", values_to = "value")
long_df$metric <- factor(long_df$metric, levels = METRIC_ORDER)

# Order tools by F1 descending so the best assembler appears LEFT-most on the x-axis
tool_order <- results %>% arrange(desc(f1)) %>% pull(label)
long_df$label <- factor(long_df$label, levels = tool_order)

# Per-tool min/max for the connecting grey line (vertical span)
range_df <- long_df %>%
  group_by(label) %>%
  summarise(vmin = min(value), vmax = max(value), .groups = "drop")

n_tools <- length(tool_order)
# Vertical layout: width grows with #tools, height fixed for the value range
fig_w_lines <- max(6.0, 1.4 * n_tools + 2.0)
fig_h_lines <- 6.0

# Tighten y-axis to the actual data range (with a bit of padding)
data_min <- min(long_df$value)
data_max <- max(long_df$value)
y_lo <- max(0.5, floor((data_min - 0.02) * 20) / 20)
y_hi <- min(1.0, ceiling((data_max + 0.02) * 20) / 20)
y_breaks <- seq(y_lo, y_hi, by = 0.05)

dot_plot <- ggplot() +
  # connecting grey vertical line per tool
  geom_segment(data = range_df,
               aes(x = label, xend = label, y = vmin, yend = vmax),
               color = "lightgrey", linewidth = 1.6) +
  # 3 colored dots per column
  geom_point(data = long_df,
             aes(x = label, y = value, color = metric),
             size = 5, stroke = 0.7) +
  # value labels to the RIGHT of each point (so they don't collide vertically)
  geom_text(data = long_df,
            aes(x = label, y = value, label = sprintf("%.3f", value), color = metric),
            nudge_x = 0.18, hjust = 0, fontface = "bold", size = 7,
            show.legend = FALSE) +
  scale_color_manual(values = METRIC_COLOR, breaks = METRIC_ORDER, name = NULL,
                     guide = guide_legend(override.aes = list(size = 6))) +
  scale_y_continuous(limits = c(y_lo, y_hi),
                     breaks = y_breaks,
                     labels = sprintf("%.2f", y_breaks),
                     expand = expansion(mult = c(0.02, 0.02))) +
  # Wrap long labels on the X-axis (assembler names)
  scale_x_discrete(labels = function(x) wrap_text(x, 18),
                   expand = expansion(add = c(0.6, 0.9))) +
  labs(x = NULL, y = "Value") +
  theme_bw(base_size = 18, base_family = PLOT_FONT) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(color = "lightgrey", linetype = "dotted"),
        axis.text.x = element_text(face = "bold", size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.y = element_text(face = "bold", size = 18),
        legend.position = "bottom",
        legend.justification = "center",
        legend.text = element_text(face = "bold", size = 15),
        legend.key.width = unit(2.0, "cm"),
        plot.margin = margin(10, 16, 15, 10))

dot_out <- sub("\\.png$", "_lines.png", opts$options$output)
if (dot_out == opts$options$output) dot_out <- paste0(opts$options$output, "_lines.png")
ggsave(dot_out, dot_plot, width = fig_w_lines, height = fig_h_lines, dpi = 300, bg = "white")
cat("Line plot saved to ", dot_out, "\n", sep = "")

# --- TSV summary --------------------------------------------------------------
tsv_path <- sub("\\.png$", "_summary.tsv", opts$options$output)
results_sorted <- results %>% arrange(desc(f1))
write.table(
  data.frame(
    Assembly    = results_sorted$label,
    F1          = sprintf("%.4f", results_sorted$f1),
    Precision   = sprintf("%.4f", results_sorted$precision),
    Recall      = sprintf("%.4f", results_sorted$recall),
    GT_Accuracy = sprintf("%.4f", results_sorted$gt_accuracy),
    `TP-base`   = results_sorted$tp_base,
    FP          = results_sorted$fp,
    FN          = results_sorted$fn,
    check.names = FALSE),
  tsv_path, sep = "\t", row.names = FALSE, quote = FALSE)
cat("TSV summary saved to ", tsv_path, "\n", sep = "")
