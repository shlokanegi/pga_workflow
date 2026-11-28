# Load libraries
library(dplyr)
library(data.table)
library(ggplot2)
library(jsonlite)
library(purrr)
library(tidyr)
library(cowplot)

# Input files
sample_dir <- "/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/results_hs/hs-16/PAW70337/"

# tsv_a16 <- file.path(sample_dir, "chr13-4Mb-alen16/extended_anchor_stats/ont_r10_chr13-4Mb-alen16_anchors_master_table.tsv")
# tsv_a24 <- file.path(sample_dir, "chr13-4Mb-alen24/extended_anchor_stats/ont_r10_chr13-4Mb-alen24_anchors_master_table.tsv")
# tsv_a40 <- file.path(sample_dir, "chr13-4Mb-alen40/extended_anchor_stats/ont_r10_chr13-4Mb-alen40_anchors_master_table.tsv")
# tsv_a60 <- file.path(sample_dir, "chr13-4Mb-alen60/extended_anchor_stats/ont_r10_chr13-4Mb-alen60_anchors_master_table.tsv")

# tsv_a16 <- file.path(sample_dir, "PDPK-4Mb-alen16/extended_anchor_stats/ont_r10_PDPK-4Mb-alen16_anchors_master_table.tsv")
# tsv_a24 <- file.path(sample_dir, "PDPK-4Mb-alen24/extended_anchor_stats/ont_r10_PDPK-4Mb-alen24_anchors_master_table.tsv")
# tsv_a40 <- file.path(sample_dir, "PDPK-4Mb-alen40/extended_anchor_stats/ont_r10_PDPK-4Mb-alen40_anchors_master_table.tsv")
# tsv_a60 <- file.path(sample_dir, "PDPK-4Mb-alen60/extended_anchor_stats/ont_r10_PDPK-4Mb-alen60_anchors_master_table.tsv")

tsv_a16 <- file.path(sample_dir, "rccx-4Mb-alen16/extended_anchor_stats/ont_r10_rccx-4Mb-alen16_anchors_master_table.tsv")
tsv_a24 <- file.path(sample_dir, "rccx-4Mb-alen24/extended_anchor_stats/ont_r10_rccx-4Mb-alen24_anchors_master_table.tsv")
tsv_a40 <- file.path(sample_dir, "rccx-4Mb-alen40/extended_anchor_stats/ont_r10_rccx-4Mb-alen40_anchors_master_table.tsv")
tsv_a60 <- file.path(sample_dir, "rccx-4Mb-alen60/extended_anchor_stats/ont_r10_rccx-4Mb-alen60_anchors_master_table.tsv")

colnames <- c("Anchor_path", "Anchor_length", "bp_matched_reads", "snarl_id", "snarl_rank", "Sentinel_node", "Anchor_pos_in_ref_path", "Anchor_nodes_copypaste_bandage", "Paths_associated_with_anchor", "nodes_matching_reads", "forward_id", "reverse_id", "chrom", "start", "end", "zygosity")


process_anchor_tsv <- function(file_path, min_anchor_length) {
  df <- fread(file_path, col.names = colnames)
  df_filtered <- df %>%
    filter(Anchor_length >= min_anchor_length) %>%
    dplyr::select(Anchor_length, bp_matched_reads, Anchor_pos_in_ref_path, zygosity) %>%
    mutate(min_anchor_length = min_anchor_length)
  return(df_filtered)
}

# Process the input files
df_a16 <- process_anchor_tsv(tsv_a16, min_anchor_length = 16)
df_a24 <- process_anchor_tsv(tsv_a24, min_anchor_length = 24)
df_a40 <- process_anchor_tsv(tsv_a40, min_anchor_length = 40)
df_a60 <- process_anchor_tsv(tsv_a60, min_anchor_length = 60)

# Concatenate dataframes
df_combined <- bind_rows(df_a16, df_a24, df_a40, df_a60) %>%
  mutate(
    min_anchor_length = factor(min_anchor_length, levels = c(16, 24, 40, 60)),
    zygosity = as.factor(zygosity)
  )

# Plot 1: Violin plot of bp_matched_reads vs min_anchor_length
p1 <- df_combined %>%
  ggplot(aes(x = min_anchor_length, y = bp_matched_reads, fill = zygosity, color = zygosity)) +
  geom_violin(position = position_dodge(width = 0.8), alpha = 0.5) +
#   geom_jitter(position = position_jitterdodge(jitter.width = 0.5, jitter.height = 0.1, dodge.width = 0.8), size = 0.2, alpha = 0.3) + 
  geom_boxplot(position = position_dodge(width = 0.8), width = 0.1, fill = "white", alpha = 0.9, outlier.shape = NA) +
  # --- Add this line to mark the median ---
  stat_summary(
    fun = median,
    geom = "text",
    # Use after_stat(y) to get the calculated median value
    # round(..., 1) will round it to one decimal place
    aes(label = after_stat(round(y, 2))), 
    position = position_dodge(width = 0.8),
    vjust = -0.5,     # Nudges the text just above the median line
    hjust = 0.5,
    size = 4,
    color = "black"   # Set a fixed color so it's readable
  ) +
  labs(
    title = "Coverage vs Minimum Anchor Length",
    x = "Minimum Anchor Length",
    y = "Coverage"
  ) +
  scale_fill_brewer(palette = "Set2", name = "Zygosity") +
  scale_color_brewer(palette = "Set2", name = "Zygosity") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    legend.position = "bottom"
  )

# Plot 2: Number of anchors vs min_anchor_length, stratified by zygosity
df_counts <- df_combined %>%
  count(min_anchor_length, zygosity, name = "num_anchors")

p2 <- ggplot(df_counts, aes(x = min_anchor_length, y = num_anchors, fill = zygosity)) +
  # --- FIX: Removed duplicated alpha = 1 ---
  geom_bar(stat = "identity", position = "dodge", alpha = 1) +
  geom_text(
    aes(label = num_anchors), # Use num_anchors as the label
    position = position_dodge(width = 0.9), # Match the bar dodge
    vjust = -0.5,  # Nudge text to be just above the bar
    size = 4       # Adjust size as needed
  ) +
  scale_fill_brewer(palette = "Set2", name = "Zygosity") +
  labs(
    title = "# of Anchors vs Minimum Anchor Length",
    x = "Minimum Anchor Length",
    y = "# of Anchors"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    legend.position = "bottom"
  )

# Save plots
ggsave("cov_vs_min_anchor_length.png", p1, width = 8, height = 6, dpi = 300)
ggsave("num_anchors_vs_min_anchor_length.png", p2, width = 8, height = 6, dpi = 300)


## Table 1: sort by anchor_pos_in_ref_path and find distance between consecutive anchors and plot, sort in decreasing order, and plot that as a line plot.

# Calculate distances between consecutive anchors
df_distances <- df_combined %>%
  mutate(zygosity = as.integer(zygosity)) %>%
  filter(zygosity >= 2) %>%  
  mutate(zygosity = as.factor(zygosity)) %>%
  # Filter for non-NA/empty positions first
  filter(!is.na(Anchor_pos_in_ref_path) & Anchor_pos_in_ref_path != "") %>%
  # Convert the column to numeric, calling it ref_pos
  mutate(ref_pos = as.numeric(Anchor_pos_in_ref_path)) %>%
  filter(!is.na(ref_pos)) %>% # Ensure conversion worked
  group_by(min_anchor_length) %>%
  distinct(min_anchor_length, ref_pos, .keep_all = FALSE) %>% # only keep unique refpos within each min_anchor_length group
  # Sort by position to find consecutive anchors
  arrange(ref_pos) %>%
  
  # --- UPDATED: Calculate gap to next anchor's position ---
  mutate(
    anchor_pos = as.integer(ref_pos), # Current anchor position
    next_pos = as.integer(lead(ref_pos)), # Next anchor position
    distance = next_pos - anchor_pos # Gap from current to next anchor
  ) %>%
  # Remove anchors with no next anchor (NA distance)
  filter(!is.na(distance)) %>%
  # Filter out negative/zero gaps (overlapping or identical positions)
  filter(distance > 0) %>% 
  ungroup() %>%
  
  # Select relevant columns
  select(
    min_anchor_length, 
    anchor_pos, 
    next_pos, 
    distance
  )

# For each min_anchor_length, sort distances in decreasing order and add rank/index
df_distances_sorted <- df_distances %>%
  group_by(min_anchor_length) %>%
  arrange(min_anchor_length, desc(distance)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

# Output the sorted distances table
fwrite(df_distances_sorted, "anchor_distances_sorted.tsv", sep = "\t")
cat("Distances table saved to: anchor_distances_sorted.tsv\n")
cat("Total distances:", nrow(df_distances_sorted), "\n\n")

# Check which anchor positions create the maximum gap for each category
cat("Maximum gap details by min_anchor_length:\n")
max_gaps <- df_distances_sorted %>%
  group_by(min_anchor_length) %>%
  filter(rank == 1) %>%
  # --- FIX: Removed duplicated select() line ---
  select(min_anchor_length, anchor_pos, next_pos, distance)
print(max_gaps)
cat("\n")

# Check if the maximum gap is between the same anchor positions in all categories
if (nrow(max_gaps) > 1) {
  unique_positions <- max_gaps %>%
    select(anchor_pos, next_pos) %>%
    distinct()
  if (nrow(unique_positions) == 1) {
    cat("NOTE: The maximum gap (", max_gaps$distance[1], ") is between the same anchor positions\n")
    cat("      (", max_gaps$anchor_pos[1], " -> ", max_gaps$next_pos[1], ") in all categories.\n")
  }
}

# --- ADDED: Table 2: Gap Summary Statistics ---
cat("\n--- Table 2: Gap Summary Statistics ---\n")

df_gap_summary <- df_distances %>%
  group_by(min_anchor_length) %>%
  summarise(
    count = n(),
    mean_gap = mean(distance, na.rm = TRUE),
    median_gap = median(distance, na.rm = TRUE),
    max_gap = max(distance, na.rm = TRUE),
    gaps_over_1k = sum(distance > 1000, na.rm = TRUE),
    gaps_over_10k = sum(distance > 10000, na.rm = TRUE)
  ) %>%
  arrange(min_anchor_length)

print(df_gap_summary)

# Save summary table
fwrite(df_gap_summary, "anchor_gap_summary.tsv", sep = "\t")
cat("\nGap summary table saved to: anchor_gap_summary.tsv\n")

