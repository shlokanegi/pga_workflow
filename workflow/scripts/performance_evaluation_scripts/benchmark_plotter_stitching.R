#!/usr/bin/env Rscript

# Load necessary libraries
suppressPackageStartupMessages(library(argparse))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(fs))
suppressPackageStartupMessages(library(scales))
suppressPackageStartupMessages(library(patchwork)) # For combining plots

parse_snakemake_rules <- function(smk_file) {
  "
  Parses Snakemake file to extract rule names and their benchmark filename patterns.
  Returns a mapping from benchmark filename pattern to actual rule name.
  "
  if (!file_exists(smk_file)) {
    print(paste("Warning: Snakemake file not found:", smk_file))
    return(list())
  }
  
  smk_content <- readLines(smk_file)
  rule_mapping <- list()
  current_rule <- NULL
  
  i <- 1
  while (i <= length(smk_content)) {
    line <- smk_content[i]
    
    # Match rule definition: "rule rule_name:"
    rule_match <- str_match(line, "^\\s*rule\\s+(\\w+)\\s*:")
    if (!is.na(rule_match[1, 1])) {
      current_rule <- rule_match[1, 2]
    }
    
    # Match benchmark line: "benchmark: \"...\""
    if (!is.null(current_rule)) {
      benchmark_match <- str_match(line, 'benchmark:\\s*"([^"]+)"')
      if (!is.na(benchmark_match[1, 1])) {
        benchmark_pattern <- benchmark_match[1, 2]
        
        # Extract the filename pattern from the benchmark path
        # Pattern examples:
        # - "benchmarks/.../{chunk_id}_{next_chunk_id}_graph_unique_minimizers_for_ovlp_region.benchmark.txt"
        # - "benchmarks/.../combine_stitched_gfas_per_chromosome_{p_k_c}.benchmark.txt"
        
        # Extract the filename part (last component of path)
        filename_part <- str_extract(benchmark_pattern, "[^/]+\\.benchmark\\.txt$")
        if (!is.na(filename_part)) {
          # Remove .benchmark.txt
          base_pattern <- str_remove(filename_part, "\\.benchmark\\.txt$")
          
          # For stitched rules: remove {chunk_id}_{next_chunk_id}_ prefix
          # For merged rules: remove _{p_k_c} suffix
          if (str_detect(base_pattern, "\\{chunk_id\\}_\\{next_chunk_id\\}_")) {
            # Stitched rule pattern - remove wildcard prefix
            pattern <- str_remove(base_pattern, "\\{chunk_id\\}_\\{next_chunk_id\\}_")
          } else if (str_detect(base_pattern, "_\\{p_k_c\\}$")) {
            # Merged rule pattern - remove wildcard suffix
            pattern <- str_remove(base_pattern, "_\\{p_k_c\\}$")
          } else {
            # Fallback: try to extract pattern by removing known wildcard patterns
            # This handles cases where the pattern might be slightly different
            pattern <- base_pattern
          }
          
          # Store mapping: pattern -> rule_name
          if (nchar(pattern) > 0) {
            rule_mapping[[pattern]] <- current_rule
          }
        }
      }
    }
    
    i <- i + 1
  }
  
  return(rule_mapping)
}

get_rule_name_mapping <- function(smk_file = NULL) {
  "
  Returns a mapping from benchmark filename patterns to actual rule names.
  If smk_file is provided, parses it. Otherwise uses a default mapping.
  "
  if (!is.null(smk_file) && file_exists(smk_file)) {
    return(parse_snakemake_rules(smk_file))
  }
  
  # Fallback: default mapping based on known patterns
  rule_mapping <- list(
    "graph_unique_minimizers_for_ovlp_region" = "extract_graph_unique_minimizers_for_ovlp_region",
    "find_assembly_contigs_with_ovlp_minimizers" = "find_assembly_contigs_with_ovlp_minimizers",
    "find_candidate_paths_for_stitching" = "find_candidate_paths_for_stitching",
    "align_next_chunk_to_current_chunk" = "align_next_chunk_to_current_chunk",
    "generate_stitched_gfa" = "generate_stitched_gfa",
    "postprocess_stitched_assembly" = "postprocess_stitched_assembly",
    "combine_stitched_gfas_per_chromosome" = "combine_stitched_gfas_per_chromosome",
    "postprocess_combined_assembly" = "postprocess_combined_assembly"
  )
  return(rule_mapping)
}

extract_rule_name <- function(filename, folder_type, rule_mapping) {
  "
  Extracts the actual rule name from benchmark filename based on Snakemake patterns.
  
  For stitched rules: {chunk_id}_{next_chunk_id}_{rule_name_pattern}.benchmark.txt
    - Remove leading numeric_numeric_ prefix, then map to actual rule name
  For merged rules: {rule_name}_{p_k_c}.benchmark.txt  
    - Remove trailing _p{num}_k{num}_c{num} suffix, then map to actual rule name
  "
  # Remove .benchmark.txt extension
  base_name <- str_remove(filename, "\\.benchmark\\.txt$")
  
  # Extract the pattern from filename
  if (folder_type == "stitched") {
    # Pattern: {chunk_id}_{next_chunk_id}_{rule_name_pattern}
    # Remove leading \d+_\d+_ prefix
    pattern <- str_remove(base_name, "^\\d+_\\d+_")
  } else if (folder_type == "merged") {
    # Pattern: {rule_name}_{p_k_c} where p_k_c is like p0.25_k16_c3
    # Remove trailing _p{num}_k{num}_c{num} suffix
    pattern <- str_remove(base_name, "_p\\d+\\.?\\d*_k\\d+_c\\d+$")
  } else {
    # Fallback: use the base name as-is
    pattern <- base_name
  }
  
  # Map pattern to actual rule name
  if (length(rule_mapping) > 0 && pattern %in% names(rule_mapping)) {
    return(rule_mapping[[pattern]])
  } else {
    # If no mapping found, return the pattern as-is
    return(pattern)
  }
}

parse_benchmarks <- function(root_dir, smk_file = NULL) {
  "
  Parses benchmark files from chromosome directories.
  Looks for merged/ and stitched/ folders within each chromosome directory.
  Extracts chromosome, folder_type, rule_name, chunk_id, and key benchmark stats.
  Filters out entries with NA values for key metrics.
  
  Args:
    root_dir: Root directory containing chromosome subdirectories
    smk_file: Path to Snakemake file to parse for rule name mappings (optional)
  "
  print(paste("Starting benchmark parse in:", root_dir))
  
  # Parse Snakemake file to get rule name mappings
  rule_mapping <- get_rule_name_mapping(smk_file)
  if (length(rule_mapping) > 0) {
    print(paste("Loaded", length(rule_mapping), "rule name mappings from Snakemake file"))
  }
  
  # Find all chromosome directories
  all_dirs <- dir_ls(root_dir, type = "directory") %>% path_file()
  chr_dirs <- all_dirs[str_detect(all_dirs, "^chr")]
  
  if (length(chr_dirs) == 0) {
    print("No chromosome directories found. Exiting.")
    return(NULL)
  }
  
  print(paste("Found", length(chr_dirs), "chromosome directories"))
  
  all_benchmark_data <- map_dfr(chr_dirs, function(chr_name) {
    chr_path <- path(root_dir, chr_name)
    
    # Look for merged and stitched folders
    merged_path <- path(chr_path, "merged")
    stitched_path <- path(chr_path, "stitched")
    
    # Collect benchmark files from both folders
    benchmark_files <- c()
    
    if (dir_exists(merged_path)) {
      merged_files <- dir_ls(merged_path, recurse = TRUE, glob = "*.benchmark.txt")
      benchmark_files <- c(benchmark_files, merged_files)
    }
    
    if (dir_exists(stitched_path)) {
      stitched_files <- dir_ls(stitched_path, recurse = TRUE, glob = "*.benchmark.txt")
      benchmark_files <- c(benchmark_files, stitched_files)
    }
    
    if (length(benchmark_files) == 0) {
      return(NULL)
    }
    
    # Parse each benchmark file
    map_dfr(benchmark_files, function(filepath) {
      tryCatch({
        filename <- path_file(filepath)
        
        # Determine folder type (merged or stitched)
        folder_type <- if (str_detect(filepath, "/merged/")) {
          "merged"
        } else if (str_detect(filepath, "/stitched/")) {
          "stitched"
        } else {
          NA_character_
        }
        
        # Extract the actual rule name from filename
        rule_name <- extract_rule_name(filename, folder_type, rule_mapping)
        
        # Extract chunk information
        # For stitched rules: filename contains {chunk_id}_{next_chunk_id}
        # For merged rules: no chunk information
        chunk_id <- NA_integer_
        next_chunk_id <- NA_integer_
        
        if (folder_type == "stitched") {
          # Extract chunk_id and next_chunk_id from filename pattern: {chunk_id}_{next_chunk_id}_{rule_name}
          chunk_match <- str_match(filename, "^(\\d+)_(\\d+)_")
          if (!is.na(chunk_match[1, 1])) {
            chunk_id <- as.integer(chunk_match[1, 2])
            next_chunk_id <- as.integer(chunk_match[1, 3])
          }
        } else {
          # For merged rules, try to extract from parent directory if it's numeric
          parent_dir <- path_dir(filepath) %>% basename()
          if (str_detect(parent_dir, "^\\d+$")) {
            chunk_id <- as.integer(parent_dir)
          }
        }
        
        df_file <- read_tsv(filepath, col_types = cols(.default = "c"), na = c("", "NA", "N/A")) %>%
          mutate(across(any_of(c("s", "max_rss", "max_vms", "max_uss", "max_pss", 
                                 "io_in", "io_out", "mean_load", "cpu_time")), 
                        ~ suppressWarnings(as.numeric(.x))))
        
        if (nrow(df_file) == 0) {
          print(paste("Skipping empty benchmark file:", filepath))
          return(NULL)
        }
        
        data_row <- df_file[1, ]
        
        # Extract values, handling NA - values are already converted to numeric or NA_real_
        runtime_s <- if (!is.na(data_row$s)) {
          as.numeric(data_row$s)
        } else {
          NA_real_
        }
        
        mem_pss_mb <- if (!is.na(data_row$max_pss)) {
          as.numeric(data_row$max_pss)
        } else if (!is.na(data_row$max_rss)) {
          as.numeric(data_row$max_rss)
        } else {
          NA_real_
        }
        
        io_in_mb <- if (!is.na(data_row$io_in)) {
          as.numeric(data_row$io_in)
        } else {
          NA_real_
        }
        
        io_out_mb <- if (!is.na(data_row$io_out)) {
          as.numeric(data_row$io_out)
        } else {
          NA_real_
        }
        
        cpu_time_s <- if (!is.na(data_row$cpu_time)) {
          as.numeric(data_row$cpu_time)
        } else {
          NA_real_
        }
        
        mean_load_percent <- if (!is.na(data_row$mean_load)) {
          as.numeric(data_row$mean_load)
        } else {
          NA_real_
        }
        
        # Create chunk_pair identifier for stitched rules (e.g., "1_2", "2_3")
        chunk_pair <- if (!is.na(chunk_id) && !is.na(next_chunk_id)) {
          paste(chunk_id, next_chunk_id, sep = "_")
        } else {
          NA_character_
        }
        
        tibble(
          chromosome = chr_name,
          folder_type = folder_type,
          rule_name = rule_name,
          chunk_id = chunk_id,
          next_chunk_id = next_chunk_id,
          chunk_pair = chunk_pair,
          runtime_s = runtime_s,
          runtime_hms = data_row$`h:m:s` %||% "0:00:00",
          mem_pss_mb = mem_pss_mb,
          io_in_mb = io_in_mb,
          io_out_mb = io_out_mb,
          cpu_time_s = cpu_time_s,
          mean_load_percent = mean_load_percent
        )
        
      }, error = function(e) {
        print(paste("Error parsing", filepath, ":", e$message))
        return(NULL)
      })
    })
  })
  
  if (is.null(all_benchmark_data) || nrow(all_benchmark_data) == 0) {
    print("No benchmark data found. Exiting.")
    return(NULL)
  }
  
  print(paste("Successfully parsed", nrow(all_benchmark_data), "benchmark files."))
  
  # Filter out entries with NA for key metrics (runtime and memory)
  all_benchmark_data <- all_benchmark_data %>%
    filter(!is.na(runtime_s) & !is.na(mem_pss_mb))
  
  print(paste("After filtering NA values:", nrow(all_benchmark_data), "entries remaining."))
  
  all_benchmark_data <- all_benchmark_data %>%
    mutate(
      mem_pss_gb = mem_pss_mb / 1024,
      io_in_gb = if_else(!is.na(io_in_mb), io_in_mb / 1024, 0),
      io_out_gb = if_else(!is.na(io_out_mb), io_out_mb / 1024, 0),
      io_total_gb = io_in_gb + io_out_gb,
      cpu_efficiency_cores = if_else(runtime_s > 0 & !is.na(cpu_time_s), cpu_time_s / runtime_s, 0)
    )
  
  return(all_benchmark_data)
}

generate_summary_table <- function(df) {
  "
  Generates a summary DataFrame aggregated by rule.
  "
  grouped <- df %>%
    group_by(rule_name)
    
  summary_df <- grouped %>%
    summarize(
      n_jobs = n(),
      mean_runtime_s = round(mean(runtime_s, na.rm = TRUE), 2),
      std_runtime_s = round(sd(runtime_s, na.rm = TRUE), 2),
      min_runtime_s = round(min(runtime_s, na.rm = TRUE), 2),
      max_runtime_s = round(max(runtime_s, na.rm = TRUE), 2),
      mean_mem_pss_mb = round(mean(mem_pss_mb, na.rm = TRUE), 2),
      std_mem_pss_mb = round(sd(mem_pss_mb, na.rm = TRUE), 2),
      min_mem_pss_mb = round(min(mem_pss_mb, na.rm = TRUE), 2),
      max_mem_pss_mb = round(max(mem_pss_mb, na.rm = TRUE), 2),
      mean_io_out_gb = round(mean(io_out_gb, na.rm = TRUE), 2),
      mean_cpu_time_s = round(mean(cpu_time_s, na.rm = TRUE), 2),
      mean_cpu_load = round(mean(mean_load_percent, na.rm = TRUE), 2),
      .groups = 'drop'
    ) %>%
    mutate(
      mean_mem_mb = sprintf("%.2f ± %.2f", mean_mem_pss_mb, std_mem_pss_mb)
    ) %>%
    select(
      rule_name, 
      n_jobs, 
      mean_runtime_s, 
      std_runtime_s, 
      min_runtime_s, 
      max_runtime_s,
      mean_mem_mb,
      min_mem_pss_mb,
      max_mem_pss_mb,
      mean_io_out_gb, 
      mean_cpu_time_s, 
      mean_cpu_load
    ) %>%
    arrange(desc(mean_runtime_s))
    
  return(summary_df)
}

save_plots <- function(df, output_dir) {
  "
  Creates all 3 Matplotlib/Seaborn figures and saves them as PNGs.
  "
  print(paste("Generating and saving plots to", output_dir))
  
  # Create the output directory if it doesn't exist
  dir_create(output_dir)
  
  # Get a consistent order for rules, sorted by median runtime
  rule_order <- df %>%
    group_by(rule_name) %>%
    summarize(median_runtime = median(runtime_s, na.rm = TRUE)) %>%
    arrange(median_runtime) %>%
    pull(rule_name)
    
  # Set rule_name as a factor to respect the order
  df <- df %>%
    mutate(rule_name = factor(rule_name, levels = rule_order))

  # --- 1. NEW: Combined Runtime and Memory Plot ---
  
  # Calculate means for labels
  df_means <- df %>%
    group_by(rule_name) %>%
    summarize(
      mean_mem = mean(mem_pss_mb, na.rm = TRUE),
      mean_runtime = mean(runtime_s, na.rm = TRUE),
      .groups = 'drop'
    ) %>%
    # Ensure means data also respects factor order
    mutate(rule_name = factor(rule_name, levels = rule_order))

  # Plot 1 (Runtime) - This one will have the Y-axis labels
  p_runtime <- ggplot(df, aes(x = runtime_s, y = rule_name)) +
    geom_boxplot(fill = "darkorange", alpha = 0.7) +
    # Add mean labels
    geom_text(
      data = df_means, 
      aes(x = mean_runtime, label = sprintf("%.1f s", mean_runtime)),
      nudge_y = 0.45, size = 4, color = "black", fontface = "bold"
    ) +
    scale_y_discrete(limits = rule_order, drop = FALSE) +
    labs(x = "Runtime (seconds)", y = "Rule") +
    theme_bw(base_size = 14) +
    theme(panel.grid.minor = element_blank())

  # Plot 2 (Memory) - This one will hide the Y-axis labels
  p_mem <- ggplot(df, aes(x = mem_pss_mb, y = rule_name)) +
    geom_boxplot(fill = "steelblue", alpha = 0.7) +
    # Add mean labels
    geom_text(
      data = df_means, 
      aes(x = mean_mem, label = sprintf("%.0f MB", mean_mem)),
      nudge_y = 0.45, size = 4, color = "black", fontface = "bold"
    ) +
    scale_y_discrete(limits = rule_order, drop = FALSE) +
    labs(x = "Memory (MB, Max PSS)", y = NULL) +
    theme_bw(base_size = 14) +
    theme(
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid.minor = element_blank()
    )
    
  # Combine plots side-by-side
  p_combined <- p_runtime + p_mem + 
    plot_layout(widths = c(1, 1)) + # Give them equal space
    plot_annotation(title = 'Runtime and Memory Distribution by Rule',
                    theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5)))
  
  ggsave(file.path(output_dir, "1_runtime_and_memory.png"), p_combined, width = 16, height = 8, dpi = 150)
  
  
  # --- 2. Runtime v/s memory used (Bubble plot) ---
  
  # Scale bubble size based on IO, ensuring a minimum visible size
  df_bubble <- df %>%
      mutate(bubble_size = pmax(io_total_gb * 100, 10)) # Scale and set min size
  
  p3 <- ggplot(df_bubble, aes(x = runtime_s, y = mem_pss_mb, color = rule_name)) +
    geom_point(aes(size = bubble_size), alpha = 0.6, shape = 21, stroke = 1) +
    scale_size_continuous(range = c(1, 15)) + # Adjust bubble size range
    labs(
      title = "Runtime vs Memory (Bubble Size = Total I/O)",
      x = "Runtime (seconds)",
      y = "Memory (MB, Max PSS)",
      color = "Rule Name"
    ) +
    guides(size = "none") + # Hide the bubble size legend
    theme_bw(base_size = 14) +
    theme(legend.position = "right")
  ggsave(file.path(output_dir, "2_runtime_vs_memory.png"), p3, width = 12, height = 8, dpi = 150)


  # --- 3. CPU parallelization efficiency (Boxplot) ---
  p4 <- ggplot(df, aes(x = cpu_efficiency_cores, y = rule_name)) +
    geom_boxplot() +
    geom_vline(xintercept = 1.0, linetype = "dashed", color = "red") +
    annotate("text", x = 1.1, y = 0.75, label = "1 Core Equivalent", color = "red", angle = 90, vjust = 1, size = 3.5) +
    labs(
      title = "CPU Parallelization Efficiency (Avg Cores Used)",
      x = "Average Cores Used (cpu_time / runtime)",
      y = "Rule"
    ) +
    theme_bw(base_size = 14)
  ggsave(file.path(output_dir, "3_cpu_efficiency.png"), p4, width = 10, height = 8, dpi = 150)
  
  print("All plots saved.")
}

save_verbose_plots <- function(df, output_dir) {
  "
  Creates detailed per-rule plots showing per-chunk-pair statistics.
  Generates runtime, memory, and CPU efficiency bar plots for each rule.
  Uses chunk_pair (e.g., '1_2', '2_3') for stitched rules.
  "
  print(paste("Generating verbose plots to", output_dir))
  
  # Create verbose subdirectory
  verbose_dir <- file.path(output_dir, "verbose")
  dir_create(verbose_dir)
  
  # Filter to only include entries with chunk_pair (for stitched rules) or chunk_id (for merged rules)
  df_chunks <- df %>%
    filter(!is.na(chunk_pair) | !is.na(chunk_id)) %>%
    mutate(
      # Use chunk_pair if available, otherwise use chunk_id as string
      chunk_label = if_else(!is.na(chunk_pair), chunk_pair, as.character(chunk_id))
    ) %>%
    arrange(rule_name, chunk_id)
  
  if (nrow(df_chunks) == 0) {
    print("No chunk data found for verbose plots.")
    return()
  }
  
  # Get unique rules
  unique_rules <- unique(df_chunks$rule_name)
  
  print(paste("Generating verbose plots for", length(unique_rules), "rules"))
  
  for (rule in unique_rules) {
    rule_data <- df_chunks %>%
      filter(rule_name == rule)
    
    if (nrow(rule_data) == 0) {
      next
    }
    
    # Sort by chunk_id for consistent ordering
    rule_data <- rule_data %>%
      arrange(chunk_id)
    
    # Sanitize rule name for filename
    rule_filename <- str_replace_all(rule, "[^A-Za-z0-9_]", "_")
    
    # Calculate plot width, capped at 20 inches
    n_chunks <- length(unique(rule_data$chunk_label))
    plot_width <- min(20, max(8, n_chunks * 0.5))
    
    # 1. Runtime per chunk bar plot
    p1 <- ggplot(rule_data, aes(x = reorder(as.factor(chunk_label), runtime_s), y = runtime_s)) +
      geom_bar(stat = "identity", fill = "darkorange", alpha = 0.7) +
      labs(
        title = paste("Runtime per Chunk Pair:", rule),
        x = "Chunk Pair (sorted by runtime)",
        y = "Runtime (seconds)"
      ) +
      theme_bw(base_size = 12) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    ggsave(file.path(verbose_dir, paste0(rule_filename, "_runtime_per_chunk.png")), 
           p1, width = plot_width, height = 6, dpi = 150, limitsize = FALSE)
    
    # 2. Memory per chunk bar plot
    p2 <- ggplot(rule_data, aes(x = reorder(as.factor(chunk_label), mem_pss_mb), y = mem_pss_mb)) +
      geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
      labs(
        title = paste("Memory per Chunk Pair:", rule),
        x = "Chunk Pair (sorted by memory)",
        y = "Memory (MB, Max PSS)"
      ) +
      theme_bw(base_size = 12) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    ggsave(file.path(verbose_dir, paste0(rule_filename, "_memory_per_chunk.png")), 
           p2, width = plot_width, height = 6, dpi = 150, limitsize = FALSE)
    
    # 3. CPU efficiency per chunk bar plot
    p3 <- ggplot(rule_data, aes(x = reorder(as.factor(chunk_label), cpu_efficiency_cores), y = cpu_efficiency_cores)) +
      geom_bar(stat = "identity", fill = "darkgreen", alpha = 0.7) +
      geom_hline(yintercept = 1.0, linetype = "dashed", color = "red") +
      labs(
        title = paste("CPU Efficiency per Chunk Pair:", rule),
        x = "Chunk Pair (sorted by CPU efficiency)",
        y = "Average Cores Used (cpu_time / runtime)"
      ) +
      theme_bw(base_size = 12) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    ggsave(file.path(verbose_dir, paste0(rule_filename, "_cpu_efficiency_per_chunk.png")), 
           p3, width = plot_width, height = 6, dpi = 150, limitsize = FALSE)
    
    # 4. Combined 3-panel plot (sorted by chunk_id for consistent ordering)
    # Create factor with levels sorted by chunk_id
    chunk_levels <- rule_data %>%
      arrange(chunk_id) %>%
      pull(chunk_label) %>%
      unique()
    
    rule_data$chunk_label_factor <- factor(rule_data$chunk_label, levels = chunk_levels)
    
    # Panel 1: Runtime (sorted by chunk_id)
    p_runtime_combined <- ggplot(rule_data, aes(x = chunk_label_factor, y = runtime_s)) +
      geom_bar(stat = "identity", fill = "darkorange", alpha = 0.7) +
      labs(
        title = "Runtime per Chunk Pair",
        x = "Chunk Pair",
        y = "Runtime (seconds)"
      ) +
      theme_bw(base_size = 11) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    # Panel 2: Memory (sorted by chunk_id)
    p_memory_combined <- ggplot(rule_data, aes(x = chunk_label_factor, y = mem_pss_mb)) +
      geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
      labs(
        title = "Memory per Chunk Pair",
        x = "Chunk Pair",
        y = "Memory (MB, Max PSS)"
      ) +
      theme_bw(base_size = 11) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    # Panel 3: CPU Efficiency (sorted by chunk_id)
    p_cpu_combined <- ggplot(rule_data, aes(x = chunk_label_factor, y = cpu_efficiency_cores)) +
      geom_bar(stat = "identity", fill = "darkgreen", alpha = 0.7) +
      geom_hline(yintercept = 1.0, linetype = "dashed", color = "red") +
      labs(
        title = "CPU Efficiency per Chunk Pair",
        x = "Chunk Pair",
        y = "Average Cores Used"
      ) +
      theme_bw(base_size = 11) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    # Combine the three panels
    combined_width <- min(20, max(10, n_chunks * 0.6))
    p_combined <- p_runtime_combined / p_memory_combined / p_cpu_combined +
      plot_annotation(title = paste("Per-Chunk-Pair Statistics:", rule),
                      theme = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5)))
    
    ggsave(file.path(verbose_dir, paste0(rule_filename, "_combined_per_chunk.png")), 
           p_combined, width = combined_width, height = 12, dpi = 150, limitsize = FALSE)
  }
  
  print(paste("Verbose plots saved to", verbose_dir))
}

main <- function() {
  parser <- ArgumentParser(description = "Create PNG plots and a summary TSV from Snakemake benchmark files.")
  parser$add_argument(
    "benchmark_directory", 
    type = "character", 
    help = "Root directory containing the .benchmark.txt files."
  )
  parser$add_argument(
    "output_directory", 
    type = "character", 
    help = "Path to the directory where PNG plots will be saved."
  )
  parser$add_argument(
    "output_tsv", 
    type = "character", 
    help = "Path for the output summary TSV file."
  )
  parser$add_argument(
    "--smk_file",
    type = "character",
    default = NULL,
    help = "Path to Snakemake file to parse for rule name mappings (optional)."
  )
  parser$add_argument(
    "--verbose",
    action = "store_true",
    help = "Generate detailed per-rule, per-chunk plots."
  )
  
  args <- parser$parse_args()

  # 1. Parse all benchmark files
  df <- parse_benchmarks(args$benchmark_directory, args$smk_file)
  
  if (!is.null(df) && nrow(df) > 0) {
    # 2. Generate Summary TSV
    summary_df <- generate_summary_table(df)
    write_tsv(summary_df, args$output_tsv)
    print(paste("Successfully generated summary table:", args$output_tsv))
    
    # 3. Generate and save PNG plots
    save_plots(df, args$output_directory)
    
    # 4. Generate verbose plots if requested
    if (args$verbose) {
      save_verbose_plots(df, args$output_directory)
    }
    
    print("Successfully generated all outputs.")
  } else {
    print("No data parsed, exiting.")
  }
}

# Run the main function
main()
