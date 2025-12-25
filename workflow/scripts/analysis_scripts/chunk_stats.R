#!/usr/bin/env Rscript
#
# USAGE: Rscript chunk_stats.R <tsv_file> [-o <output_prefix>]
# EXAMPLE: Rscript chunk_stats.R chunks_fixed_with_orientations_distance_t40k_m20k.tsv -o chunk_stats

# This script reads a TSV file with chunk information and generates plots
# for chunk statistics.
#
# Plot 1: Histogram of chunk length distribution.

# Load libraries
suppressPackageStartupMessages({
  library(ggplot2)
  library(readr)
  library(dplyr)
  library(scales)
  library(stringr)
})

# --- Argument Parsing ---
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript chunk_stats.R <tsv_file> [-o <output_prefix>]", call. = FALSE)
}

tsv_file <- args[1]
output_prefix <- "chunk_stats"
if (length(args) >= 3 && args[2] == "-o") {
  output_prefix <- args[3]
}

# Extract target_snarl_counts and max_last_snarl from TSV file name.
# Egs: chunks_fixed_with_orientations_distance_t40k_m20k.tsv. 
# Here target_snarl_counts = 40k = 40000 and max_last_snarl = 20k = 20000.
chunking_params <- str_extract(tsv_file, "t(\\d+)k_m(\\d+)k")
target_snarl_counts <- as.integer(str_match(chunking_params, "t(\\d+)k")[,2]) * 1000
max_last_snarl <- as.integer(str_match(chunking_params, "m(\\d+)k")[,2]) * 1000

# Check if file exists
if (!file.exists(tsv_file)) {
  stop(paste("Error: Input file not found:", tsv_file), call. = FALSE)
}

# --- Data Loading ---
cat("Loading data from", tsv_file, "...\n")
data <- read_tsv(
  tsv_file,
  col_types = cols(
    start_node = col_character(),
    start_orientation = col_character(),
    end_node = col_character(),
    end_orientation = col_character(),
    leaf_snarls = col_double(),
    path_name = col_character(),
    root_chain_id = col_character(),
    approximate_length_bp = col_double()
  ),
  show_col_types = FALSE
)

# Verify required column
if (!"approximate_length_bp" %in% colnames(data)) {
  stop("Error: Required column 'approximate_length_bp' not found in the input file.", call. = FALSE)
}

# --- Plot 1: Chunk Length Distribution ---
cat("Generating plot 1: Histogram of chunk length distribution...\n")

# Convert to megabases for better readability
data <- data %>%
  mutate(length_mb = approximate_length_bp / 1e6)

# Create the histogram
p1 <- ggplot(data, aes(x = length_mb)) +
  geom_histogram(binwidth = 1, fill = "#125d7b", color = "black", alpha = 0.7) +
  scale_x_continuous(labels = comma) +
  scale_y_continuous(labels = comma) +
  labs(
    title = "Distribution of chunk sizes",
    subtitle = paste0("Target snarl counts: ", target_snarl_counts, ", Max last snarl: ", max_last_snarl),
    x = "Estimated chunk size (Mb)",
    y = "Number of chunks"
  ) +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold")
  )

# Save the plot
output_file_1 <- paste0(output_prefix, "_length_distribution_t", target_snarl_counts, "_m", max_last_snarl, ".png")
ggsave(output_file_1, plot = p1, width = 8, height = 6, dpi = 300)
cat("Plot 1 saved to", output_file_1, "\n")


# --- Summary Statistics for Length ---
summary_stats <- summary(data$length_mb)
cat("\nSummary statistics for chunk length (Mb):\n")
print(summary_stats)
