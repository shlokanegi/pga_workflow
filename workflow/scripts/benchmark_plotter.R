#!/usr/bin/env Rscript

# Load necessary libraries
suppressPackageStartupMessages(library(argparse))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(fs))
suppressPackageStartupMessages(library(scales))
suppressPackageStartupMessages(library(patchwork)) # For combining plots

parse_benchmarks <- function(root_dir) {
  "
  Recursively finds and parses all .benchmark.txt files in a directory.
  Extracts rule_name, chunk_id, and key benchmark stats.
  "
  print(paste("Starting benchmark parse in:", root_dir))
  
  benchmark_files <- dir_ls(root_dir, recurse = TRUE, glob = "*.benchmark.txt")
  
  if (length(benchmark_files) == 0) {
    print("No benchmark data found. Exiting.")
    return(NULL)
  }
  
  all_benchmark_data <- map_dfr(benchmark_files, function(filepath) {
    tryCatch({
      rule_name <- path_file(filepath) %>% str_remove("\\.benchmark\\.txt$")
      
      parent_dir <- path_dir(filepath) %>% basename()
      chunk_id <- if (str_detect(parent_dir, "^\\d+$")) {
        as.integer(parent_dir)
      } else {
        NA_integer_
      }
      
      df_file <- read_tsv(filepath, col_types = cols(.default = "c")) %>%
        mutate(across(any_of(c("s", "max_rss", "max_vms", "max_uss", "max_pss", 
                               "io_in", "io_out", "mean_load", "cpu_time")), 
                      as.numeric))
      
      if (nrow(df_file) == 0) {
        print(paste("Skipping empty benchmark file:", filepath))
        return(NULL)
      }
      
      data_row <- df_file[1, ]
      
      tibble(
        rule_name = rule_name,
        chunk_id = chunk_id,
        runtime_s = data_row$s %||% 0,
        runtime_hms = data_row$`h:m:s` %||% "0:00:00",
        mem_pss_mb = data_row$max_pss %||% data_row$max_rss %||% 0,
        io_in_mb = data_row$io_in %||% 0,
        io_out_mb = data_row$io_out %||% 0,
        cpu_time_s = data_row$cpu_time %||% 0,
        mean_load_percent = data_row$mean_load %||% 0
      )
      
    }, error = function(e) {
      print(paste("Error parsing", filepath, ":", e$message))
      return(NULL)
    })
  })
  
  print(paste("Successfully parsed", nrow(all_benchmark_data), "benchmark files."))
  
  all_benchmark_data <- all_benchmark_data %>%
    mutate(
      mem_pss_gb = mem_pss_mb / 1024,
      io_in_gb = io_in_mb / 1024,
      io_out_gb = io_out_mb / 1024,
      io_total_gb = io_in_gb + io_out_gb,
      cpu_efficiency_cores = if_else(runtime_s > 0, cpu_time_s / runtime_s, 0)
    )
  
  return(all_benchmark_data)
}

generate_summary_table <- function(df) {
  "
  Generates a summary DataFrame aggregated by rule.
  "
  grouped <- df %>%
    filter(!is.na(chunk_id)) %>%
    group_by(rule_name)
    
  summary_df <- grouped %>%
    summarize(
      n_jobs = n(),
      mean_runtime_s = round(mean(runtime_s, na.rm = TRUE), 2),
      std_runtime_s = round(sd(runtime_s, na.rm = TRUE), 2),
      min_runtime_s = round(min(runtime_s, na.rm = TRUE), 2),
      max_runtime_s = round(max(runtime_s, na.rm = TRUE), 2),
      mean_mem_pss_gb = round(mean(mem_pss_gb, na.rm = TRUE), 2),
      std_mem_pss_gb = round(sd(mem_pss_gb, na.rm = TRUE), 2),
      mean_io_out_gb = round(mean(io_out_gb, na.rm = TRUE), 2),
      mean_cpu_time_s = round(mean(cpu_time_s, na.rm = TRUE), 2),
      mean_cpu_load = round(mean(mean_load_percent, na.rm = TRUE), 2),
      .groups = 'drop'
    ) %>%
    mutate(
      mean_mem_gb = sprintf("%.2f ± %.2f", mean_mem_pss_gb, std_mem_pss_gb)
    ) %>%
    select(
      rule_name, 
      n_jobs, 
      mean_runtime_s, 
      std_runtime_s, 
      min_runtime_s, 
      max_runtime_s,
      mean_mem_gb, 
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
      mean_mem = mean(mem_pss_gb, na.rm = TRUE),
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
  p_mem <- ggplot(df, aes(x = mem_pss_gb, y = rule_name)) +
    geom_boxplot(fill = "steelblue", alpha = 0.7) +
    # Add mean labels
    geom_text(
      data = df_means, 
      aes(x = mean_mem, label = sprintf("%.1f GB", mean_mem)),
      nudge_y = 0.45, size = 4, color = "black", fontface = "bold"
    ) +
    scale_y_discrete(limits = rule_order, drop = FALSE) +
    labs(x = "Memory (GB, Max PSS)", y = NULL) +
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
  
  ggsave(file.path(output_dir, "1_runtime_and_memory.png"), p_combined, width = 14, height = 8, dpi = 150)
  
  
  # --- 2. Runtime v/s memory used (Bubble plot) ---
  
  # Scale bubble size based on IO, ensuring a minimum visible size
  df_bubble <- df %>%
      mutate(bubble_size = pmax(io_total_gb * 100, 10)) # Scale and set min size
  
  p3 <- ggplot(df_bubble, aes(x = runtime_s, y = mem_pss_gb, color = rule_name)) +
    geom_point(aes(size = bubble_size), alpha = 0.6, shape = 21, fill_opacity = 0.4, stroke=1) +
    scale_size_continuous(range = c(1, 15)) + # Adjust bubble size range
    labs(
      title = "Runtime vs Memory (Bubble Size = Total I/O)",
      x = "Runtime (seconds)",
      y = "Memory (GB, Max PSS)",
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
  
  args <- parser$parse_args()

  # 1. Parse all benchmark files
  df <- parse_benchmarks(args$benchmark_directory)
  
  if (!is.null(df) && nrow(df) > 0) {
    # 2. Generate Summary TSV
    summary_df <- generate_summary_table(df)
    write_tsv(summary_df, args$output_tsv)
    print(paste("Successfully generated summary table:", args$output_tsv))
    
    # 3. Generate and save PNG plots
    save_plots(df, args$output_directory)
    
    print("Successfully generated all outputs.")
  } else {
    print("No data parsed, exiting.")
  }
}

# Run the main function
main()
