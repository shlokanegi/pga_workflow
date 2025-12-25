#!/usr/bin/env Rscript
# Plot number of leaf snarls per chromosome from TSV file.
#
# This script reads a TSV file with top-level chain information and creates
# a stacked bar plot showing the number of leaf snarls per chromosome,
# with each stack segment representing a different top-level chain.

# USAGE: Rscript graph_index_stats.R <tsv_file> [-o <output.png>]
# TSV file location: /private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/snarl_tree_builder_cpp/chunks_fixed_with_orientations.tsv
# OUTPUT: leaf_snarls_per_chromosome.png


suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(scales)
  library(ggrepel)
})

# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript graph_index_stats.R <tsv_file> [-o output.png]")
}

tsv_file <- args[1]
output_file <- if (length(args) >= 3 && args[2] == "-o") {
  args[3]
} else {
  "leaf_snarls_per_chromosome.png"
}

# Function to extract chromosome from path name
extract_chromosome <- function(path_name) {
  match <- str_extract(path_name, "chr[0-9XYM]+")
  return(match)
}

# Read and process TSV file
cat("Loading data from", tsv_file, "...\n")

if (!file.exists(tsv_file)) {
  stop("Error: TSV file not found: ", tsv_file)
}

# Read the file
data <- read.table(
  tsv_file, 
  header = TRUE, 
  sep = "\t", 
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = "",
  fill = TRUE,
  check.names = FALSE,
  colClasses = c(
    start_node = "character",
    start_orientation = "character",
    end_node = "character",
    end_orientation = "character",
    leaf_snarls = "numeric",
    path_name = "character",
    root_chain_id = "character"
  )
)

# Verify required columns
required_cols <- c("path_name", "leaf_snarls", "root_chain_id")
missing_cols <- setdiff(required_cols, colnames(data))
if (length(missing_cols) > 0) {
  stop("Error: Missing required columns: ", paste(missing_cols, collapse = ", "), 
       "\nAvailable columns: ", paste(colnames(data), collapse = ", "))
}

# Extract chromosome and clean data
data <- data %>%
  mutate(
    chromosome = extract_chromosome(path_name),
    root_chain_id = str_trim(root_chain_id)
  ) %>%
  filter(
    !is.na(chromosome), 
    !is.na(leaf_snarls), 
    !is.na(root_chain_id),
    chromosome != "", 
    root_chain_id != ""
  )

cat("Found", length(unique(data$chromosome)), "chromosomes\n")
cat("Found", length(unique(data$root_chain_id)), "unique top-level chains\n")

# Aggregate: Sum leaf_snarls for all segments of each root_chain_id
# Each root chain may span multiple consecutive segments
agg_data <- data %>%
  group_by(chromosome, root_chain_id) %>%
  summarise(total_leaf_snarls = sum(leaf_snarls), .groups = "drop")

# Sort chromosomes naturally (chr1, chr2, ..., chr22, chrX, chrY, chrM)
chromosome_order <- function(chr) {
  match <- str_match(chr, "chr(\\d+|X|Y|M)")
  if (is.na(match[1, 1])) {
    return(c(2, chr))
  }
  num <- match[1, 2]
  if (grepl("^\\d+$", num)) {
    return(c(0, as.numeric(num)))
  } else if (num == "X") {
    return(c(1, 23))
  } else if (num == "Y") {
    return(c(1, 24))
  } else if (num == "M") {
    return(c(1, 25))
  }
  return(c(2, chr))
}

# Create sorted chromosome levels
chr_order <- sapply(unique(agg_data$chromosome), chromosome_order)
chr_order_df <- data.frame(
  chromosome = unique(agg_data$chromosome),
  sort_key1 = chr_order[1, ],
  sort_key2 = chr_order[2, ]
)
chr_order_df <- chr_order_df[order(chr_order_df$sort_key1, chr_order_df$sort_key2), ]
sorted_chromosomes <- chr_order_df$chromosome

agg_data$chromosome <- factor(agg_data$chromosome, levels = sorted_chromosomes)

# Order chains within each chromosome by total_leaf_snarls descending
agg_data <- agg_data %>%
  group_by(chromosome) %>%
  arrange(desc(total_leaf_snarls), .by_group = TRUE) %>%
  ungroup()

# Create light grey color palette
all_chains <- unique(agg_data$root_chain_id)
num_chains <- length(all_chains)

grey_shades <- grey.colors(n = min(num_chains, 10), start = 0.6, end = 0.85)
chain_colors <- setNames(
  rep(grey_shades, length.out = num_chains),
  all_chains
)

# Calculate total per chromosome
chr_totals <- agg_data %>%
  group_by(chromosome) %>%
  summarise(total = sum(total_leaf_snarls), .groups = "drop")

# Print summary
cat("\nTotal leaf snarls per chromosome:\n")
print(chr_totals, n = Inf)

# Calculate positions for manual stacking
# We manually calculate ymin and ymax for each segment
agg_data <- agg_data %>%
  arrange(chromosome, desc(total_leaf_snarls)) %>%
  group_by(chromosome) %>%
  mutate(
    # Calculate cumulative positions in linear space
    ymax = cumsum(total_leaf_snarls),
    ymin = ymax - total_leaf_snarls,
    # Position label at center of each segment (arithmetic mean for linear scale)
    y_pos = (ymin + ymax) / 2,
    # Format the label without extra whitespace padding
    label_text = prettyNum(total_leaf_snarls, big.mark = ",", scientific = FALSE, trim = TRUE),
    # Create numeric x position for geom_rect
    x_num = as.numeric(chromosome)
  ) %>%
  ungroup()

# Create stacked bar plot using geom_rect with linear scale
p <- ggplot(agg_data) +
  geom_rect(
    aes(xmin = x_num - 0.4, xmax = x_num + 0.4, 
        ymin = ymin, ymax = ymax, fill = root_chain_id),
    color = "black", linewidth = 0.8
  ) +
  geom_label_repel(
    aes(x = x_num, y = y_pos, label = label_text),
    size = 4,
    fontface = "bold",
    color = "black",
    fill = "white",
    label.padding = unit(0.1, "lines"),
    label.r = unit(0.15, "lines"),
    label.size = 0.4,
    min.segment.length = 0,
    box.padding = 0.5,
    point.padding = 0.5,
    direction = "both",
    max.overlaps = Inf,
    force = 10,
    force_pull = 2,
    max.iter = 10000,
    max.time = 2
  ) +
  # free both x and y scales
  facet_wrap(~ chromosome, scales = "free_x", nrow = 2) +
  scale_fill_manual(values = chain_colors, name = "Top-Level Chain") +
  scale_x_continuous(
    breaks = seq_along(sorted_chromosomes),
    labels = sorted_chromosomes
  ) +
  scale_y_continuous(
    labels = comma_format()
  ) +
  # Commented out log scale transformation
  # scale_y_continuous(
  #   trans = "log10",
  #   labels = comma_format(),
  #   breaks = c(1, 10, 100, 1000, 10000, 100000, 1000000)
  # ) +
  labs(
    x = "Chromosome",
    y = "Number of Leaf Snarls",
    title = "Number of Leaf Snarls per Chromosome (Stacked by Top-Level Chain)"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 14, face = "bold"),
    axis.ticks.x = element_blank(),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    strip.text = element_text(size = 13),
    panel.grid.major.y = element_line(color = "gray90", linetype = "dashed"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = if (num_chains <= 20) "right" else "none"
  )

# Save plot
ggsave(output_file, plot = p, width = 15, height = 8, dpi = 300, units = "in")
cat("\nPlot saved to", output_file, "\n")

# Print overall statistics
total_leaf_snarls <- sum(agg_data$total_leaf_snarls)
cat("Total leaf snarls across all chromosomes:", format(total_leaf_snarls, big.mark = ","), "\n")
avg_per_chr <- total_leaf_snarls / length(unique(agg_data$chromosome))
cat("Average leaf snarls per chromosome:", format(round(avg_per_chr), big.mark = ","), "\n")
cat("Done!\n")
