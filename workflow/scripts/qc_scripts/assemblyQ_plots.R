#!/usr/bin/env Rscript
##
## Q50-style plot for assembly quality.
## Reads pafAnalyzer CSV(s), sorts contigs by Q (low to high), accumulates contig
## lengths, finds Q where cumulative length crosses 50% (Q50), and plots
## genomic coverage % vs Q (similar to N50).
## Generates 4 Q50 step plots + 4 violin plots + 4 scatter plots (length vs Q) in one PDF.
## Page 1: Q50-style step plots (Identity/Mismatch/Insert/Delete Q).
## Page 2: Violin plots of per-contig Q (with jitter); compare skew.
## Page 3: Scatter contig length (log) vs Q; point alpha = 0.1; ref lines Q20/30/40.
## Supports multiple CSV files for comparison (different assemblies/assemblers).
##
## Usage:
##   Rscript assemblyQ_plots.R -i <input1.csv> [<input2.csv> ...] [-o <output.pdf>] [--labels "label1,label2,..."]
##

library(getopt)
library(ggplot2)
library(gridExtra)

opts <- getopt(matrix(c(
  "input",   "i", 1, "character",
  "output",  "o", 2, "character",
  "labels",  "l", 2, "character"
), byrow = TRUE, ncol = 4))

if (is.null(opts$input)) {
  message("Usage: Rscript assemblyQ_plots.R -i <input1.csv> [<input2.csv> ...] [-o <output.pdf>] [--labels \"label1,label2,...\"]")
  message("  Multiple CSV files can be provided as comma-separated: -i file1.csv,file2.csv,file3.csv")
  message("  Or use --labels to provide custom names for each assembly")
  quit(save = "no", status = 1)
}

INF_REPLACEMENT <- 1e6   # finite value for "inf" when sorting
Q_COLS <- c("Identity Q", "Mismatch Q", "Insert Q", "Delete Q")
GENOME_LENGTH <- 3.1e9

## Parse input files (comma-separated)
input_files <- strsplit(opts$input, ",")[[1]]
input_files <- trimws(input_files)
n_files <- length(input_files)

if (n_files == 0) {
  stop("No input files provided")
}

message("Reading ", n_files, " CSV file(s)...")

## Parse labels if provided
labels <- NULL
if (!is.null(opts$labels)) {
  labels <- strsplit(opts$labels, ",")[[1]]
  labels <- trimws(labels)
  if (length(labels) != n_files) {
    stop("Number of labels (", length(labels), ") must match number of input files (", n_files, ")")
  }
} else {
  ## Use basename without extension as labels
  labels <- sub("\\.[^.]*$", "", basename(input_files))
}

## Function to read and process one CSV file
read_and_process <- function(csv_file, label) {
  message("  Reading: ", csv_file)
  d <- read.csv(csv_file, check.names = FALSE, stringsAsFactors = FALSE)
  
  if (!"Contig name" %in% names(d) || !"Contig length" %in% names(d)) {
    stop("CSV must contain 'Contig name' and 'Contig length': ", csv_file)
  }
  has_A <- "A" %in% names(d)
  
  for (qcol in Q_COLS) {
    if (!qcol %in% names(d)) {
      stop("CSV must contain '", qcol, "': ", csv_file)
    }
  }
  
  d$contig <- d$"Contig name"
  d$len <- as.numeric(d$"Contig length")
  d <- d[!is.na(d$len), ]
  d$A <- if (has_A) as.numeric(d$A) else NA_real_
  d$assembly <- label
  
  return(d)
}

## Read all CSV files
all_data <- lapply(seq_along(input_files), function(i) {
  read_and_process(input_files[i], labels[i])
})
all_data <- do.call(rbind, all_data)

## Function to compute Q50 and plot data for a given Q column and assembly
compute_plot_data <- function(d_sub, q_col) {
  ## Parse Q: "inf" -> INF_REPLACEMENT, else numeric
  q_raw <- d_sub[[q_col]]
  q_num <- ifelse(
    toupper(trimws(as.character(q_raw))) == "INF",
    INF_REPLACEMENT,
    as.numeric(q_raw)
  )
  d_sub <- d_sub[!is.na(q_num), ]
  d_sub$Q_parsed <- q_num[!is.na(q_num)]
  
  if (nrow(d_sub) == 0) {
    return(list(Q50 = NA, df = NULL, total = 0))
  }
  
  ## Aggregate by contig: length = Contig length, Q = min Q across alignments
  agg <- aggregate(
    list(Q = d_sub$Q_parsed),
    by = list(contig = d_sub$contig),
    FUN = min
  )
  len_one <- aggregate(list(length = d_sub$len), by = list(contig = d_sub$contig), FUN = function(x) x[1])
  agg <- merge(agg, len_one, by = "contig")
  
  if (nrow(agg) == 0) {
    return(list(Q50 = NA, df = NULL, total = 0))
  }
  
  ## Sort by Q ascending (worst first)
  agg <- agg[order(agg$Q), ]
  # total <- sum(agg$length)
  ## Use total genome length (common denominator)
  total <- GENOME_LENGTH
  agg$cum_len <- cumsum(agg$length)
  agg$cum_pct <- 100 * agg$cum_len / total
  
  ## Q50: Q at which cumulative length crosses 50%
  ix50 <- which(agg$cum_pct >= 50)[1]
  Q50 <- if (is.na(ix50)) NA else agg$Q[ix50]
  if (!is.na(Q50) && Q50 >= INF_REPLACEMENT - 1) Q50 <- Inf
  
  ## Build data frame for plotting: step at each contig
  ## Add point at (0, first Q) for step plot
  df <- data.frame(
    coverage_pct = c(0, agg$cum_pct),
    Q = c(agg$Q[1], agg$Q),
    Q_display = c(pmin(agg$Q[1], 100), pmin(agg$Q, 100))
  )
  df$Q_display[df$Q >= INF_REPLACEMENT - 1] <- 100
  df$assembly <- d_sub$assembly[1]
  df$Q_type <- q_col
  
  return(list(Q50 = Q50, df = df, total = total))
}

## Compute data for all Q columns and all assemblies
all_plot_data <- list()
all_q50s <- list()

for (q_col in Q_COLS) {
  q50_list <- list()
  df_list <- list()
  
  for (label in labels) {
    d_sub <- all_data[all_data$assembly == label, ]
    pd <- compute_plot_data(d_sub, q_col)
    
    if (!is.null(pd$df)) {
      df_list[[label]] <- pd$df
    }
    q50_list[[label]] <- pd$Q50
    
    if (!is.null(pd$total) && pd$total > 0) {
      message("  ", label, " - ", q_col, " Q50: ", 
              if (is.na(pd$Q50)) "NA" else if (is.infinite(pd$Q50)) "inf" else round(pd$Q50, 2),
              " (total length: ", format(pd$total, big.mark = ","), ")")
    }
  }
  
  all_plot_data[[q_col]] <- do.call(rbind, df_list)
  all_q50s[[q_col]] <- q50_list
}

## Build per-contig Q data for violin plots (one row per contig per Q type per assembly)
message("Building per-contig Q data for violin plots...")
violin_rows <- list()

for (label in labels) {
  d_sub <- all_data[all_data$assembly == label, ]
  for (q_col in Q_COLS) {
    q_raw <- d_sub[[q_col]]
    q_num <- ifelse(
      toupper(trimws(as.character(q_raw))) == "INF",
      INF_REPLACEMENT,
      as.numeric(q_raw)
    )
    d_sub$Q_val <- q_num
    d_q <- d_sub[!is.na(d_sub$Q_val), ]
    if (nrow(d_q) == 0) next
    agg <- aggregate(
      list(Q = d_q$Q_val),
      by = list(contig = d_q$contig),
      FUN = min
    )
    agg$assembly <- label
    agg$Q_type <- q_col
    agg$Q_display <- pmin(agg$Q, 100)
    agg$Q_display[agg$Q >= INF_REPLACEMENT - 1] <- 100
    violin_rows[[length(violin_rows) + 1]] <- agg
  }
}

violin_data <- if (length(violin_rows) > 0) {
  do.call(rbind, violin_rows)
} else {
  data.frame(contig = character(), assembly = character(), Q_type = character(),
             Q = numeric(), Q_display = numeric(), stringsAsFactors = FALSE)
}

## Build scatter data (contig length, Q, aligned fraction) and N50 per assembly
message("Building scatter data (length vs Q) and N50...")
contig_stats <- list()
for (label in labels) {
  d_sub <- all_data[all_data$assembly == label, ]
  st <- aggregate(
    list(sum_A = d_sub$A),
    by = list(contig = d_sub$contig),
    FUN = function(x) sum(as.numeric(x), na.rm = TRUE)
  )
  len_one <- aggregate(list(length = d_sub$len), by = list(contig = d_sub$contig), FUN = function(x) x[1])
  st <- merge(st, len_one, by = "contig")
  st$aligned_frac <- ifelse(st$length > 0, st$sum_A / st$length, NA_real_)
  st$assembly <- label
  contig_stats[[label]] <- st
}

scatter_rows <- list()
n50_per_assembly <- list()

for (label in labels) {
  st <- contig_stats[[label]]
  ord <- order(-st$length)
  st <- st[ord, ]
  total <- sum(st$length)
  st$cum <- cumsum(st$length)
  ix50 <- which(st$cum >= 0.5 * total)[1]
  n50_per_assembly[[label]] <- if (is.na(ix50)) NA_real_ else st$length[ix50]

  d_sub <- all_data[all_data$assembly == label, ]
  for (q_col in Q_COLS) {
    q_raw <- d_sub[[q_col]]
    q_num <- ifelse(toupper(trimws(as.character(q_raw))) == "INF", INF_REPLACEMENT, as.numeric(q_raw))
    d_sub$Q_val <- q_num
    d_q <- d_sub[!is.na(d_sub$Q_val), ]
    if (nrow(d_q) == 0) next
    q_agg <- aggregate(list(Q = d_q$Q_val), by = list(contig = d_q$contig), FUN = min)
    m <- merge(st[, c("contig", "length", "aligned_frac", "assembly")], q_agg, by = "contig")
    m$Q_type <- q_col
    m$Q_display <- pmin(m$Q, 100)
    m$Q_display[m$Q >= INF_REPLACEMENT - 1] <- 100
    scatter_rows[[length(scatter_rows) + 1]] <- m
  }
}

scatter_data <- if (length(scatter_rows) > 0) do.call(rbind, scatter_rows) else {
  data.frame(contig = character(), assembly = character(), length = numeric(),
             aligned_frac = numeric(), Q = numeric(), Q_type = character(),
             Q_display = numeric(), stringsAsFactors = FALSE)
}

out <- if (is.null(opts$output)) {
  base <- sub("\\.[^.]*$", "", basename(input_files[1]))
  paste0(base, "_Q50_plot.pdf")
} else {
  opts$output
}
message("Writing plot: ", out)

## Create plots with ggplot2
plots <- list()

for (q_col in Q_COLS) {
  df_plot <- all_plot_data[[q_col]]
  
  if (is.null(df_plot) || nrow(df_plot) == 0) {
    p <- ggplot() + 
      annotate("text", x = 50, y = 50, label = "No data", size = 5) +
      labs(x = "Genomic coverage (%)", y = paste0("Q (", q_col, ")"),
           title = paste0("Q50 plot: ", q_col)) +
      xlim(0, 100) + ylim(0, 100) +
      theme_bw()
    plots[[q_col]] <- p
    next
  }
  
  ## Determine y-axis limits
  ymax <- max(df_plot$Q_display, na.rm = TRUE)
  if (!is.finite(ymax) || ymax <= 0) ymax <- 100
  ymax <- min(100, ymax * 1.05)
  
  ## Create step plot
  p <- ggplot(df_plot, aes(x = coverage_pct, y = Q_display, color = assembly, linetype = assembly)) +
    geom_step(linewidth = 1.2, direction = "hv") +
    geom_vline(xintercept = 50, linetype = "dashed", color = "gray40", alpha = 0.7) +
    labs(x = "Genomic coverage (%)", 
         y = paste0("Q (", q_col, ")"),
         title = paste0("Q50 plot: ", q_col),
         color = "Assembly", linetype = "Assembly") +
    xlim(0, 100) +
    ylim(0, ymax) +
    theme_bw() +
    theme(
      plot.title = element_text(size = 12, face = "bold"),
      legend.position = "bottom",
      legend.box = "horizontal",
      panel.grid.minor = element_blank()
    ) +
    scale_color_brewer(palette = "Set1", type = "qual") +
    scale_linetype_manual(values = rep(c("solid", "dashed", "dotted", "dotdash", "longdash"), length.out = n_files))
  
  ## Add Q50 annotations
  q50_text <- c()
  for (label in labels) {
    Q50 <- all_q50s[[q_col]][[label]]
    if (!is.na(Q50)) {
      if (is.infinite(Q50)) {
        q50_text <- c(q50_text, paste0(label, ": Q50 = inf"))
      } else {
        q50_text <- c(q50_text, paste0(label, ": Q50 = ", round(Q50, 2)))
      }
    }
  }
  
  if (length(q50_text) > 0) {
    p <- p + annotate("text", x = 5, y = ymax * 0.95, 
                     label = paste(q50_text, collapse = "\n"),
                     hjust = 0, vjust = 1, size = 3, color = "black")
  }
  
  plots[[q_col]] <- p
}

## Violin plots: per-contig Q distribution by assembly (4 panels)
violin_plots <- list()

for (q_col in Q_COLS) {
  vd <- violin_data[violin_data$Q_type == q_col, ]
  vd <- vd[is.finite(vd$Q_display), , drop = FALSE]
  
  if (is.null(vd) || nrow(vd) == 0) {
    pv <- ggplot() +
      annotate("text", x = 1, y = 50, label = "No data", size = 5) +
      labs(x = "Assembly", y = paste0("Q (", q_col, ")"),
           title = paste0("Q distribution: ", q_col)) +
      theme_bw()
    violin_plots[[q_col]] <- pv
    next
  }
  
  ymax <- max(vd$Q_display, na.rm = TRUE)
  if (!is.finite(ymax) || ymax <= 0) ymax <- 100
  ymax <- min(100, ymax * 1.05)
  
  pv <- ggplot(vd, aes(x = assembly, y = Q_display, fill = assembly)) +
    geom_violin(trim = TRUE, scale = "width", alpha = 0.7) +
    geom_boxplot(width = 0.15, fill = NA, colour = "gray25", outlier.size = 0.5, alpha = 0) +
    labs(x = "Assembly",
         y = paste0("Q (", q_col, ")"),
         title = paste0("Q distribution: ", q_col),
         subtitle = "Per-contig min Q (violin)") +
    ylim(0, ymax) +
    theme_bw() +
    theme(
      plot.title = element_text(size = 12, face = "bold"),
      plot.subtitle = element_text(size = 9, color = "gray40"),
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.minor = element_blank()
    ) +
    scale_fill_brewer(palette = "Set1", type = "qual")
  
  violin_plots[[q_col]] <- pv
}

## Scatter plots: contig length (log) vs Q; alpha = 0.1; ref lines Q20/30/40

scatter_plots <- list()
for (q_col in Q_COLS) {
  sd <- scatter_data[scatter_data$Q_type == q_col, ]
  sd <- sd[is.finite(sd$Q_display) & is.finite(sd$length) & sd$length > 0, , drop = FALSE]

  if (nrow(sd) == 0) {
    sp <- ggplot() +
      annotate("text", x = 1e4, y = 50, label = "No data", size = 5) +
      labs(x = "Contig length (bp)", y = paste0("Q (", q_col, ")"),
           title = paste0("Length vs Q: ", q_col)) +
      scale_x_log10() + theme_bw()
    scatter_plots[[q_col]] <- sp
    next
  }

  sp <- ggplot(sd, aes(x = length, y = Q_display, colour = assembly)) +
    geom_point(alpha = 0.1, size = 1.5, shape = 16) +
    geom_hline(yintercept = c(20, 30, 40), linetype = "dashed", colour = "gray50", linewidth = 0.5) +
    scale_x_log10() +
    labs(x = "Contig length (bp)", y = paste0("Q (", q_col, ")"),
         title = paste0("Length vs Q: ", q_col),
         subtitle = "H: Q20/Q30/Q40") +
    theme_bw() +
    theme(plot.title = element_text(size = 12, face = "bold"),
          plot.subtitle = element_text(size = 9, colour = "gray40"),
          legend.position = "bottom", panel.grid.minor = element_blank()) +
    scale_color_brewer(palette = "Set1", type = "qual")

  scatter_plots[[q_col]] <- sp
}

## Write PDF: page 1 = Q50 step, page 2 = violin, page 3 = scatter
pdf(out, width = 14, height = 12)
grid.arrange(
  plots[["Identity Q"]],
  plots[["Mismatch Q"]],
  plots[["Insert Q"]],
  plots[["Delete Q"]],
  ncol = 2,
  nrow = 2
)
grid.arrange(
  violin_plots[["Identity Q"]],
  violin_plots[["Mismatch Q"]],
  violin_plots[["Insert Q"]],
  violin_plots[["Delete Q"]],
  ncol = 2,
  nrow = 2
)
grid.arrange(
  scatter_plots[["Identity Q"]],
  scatter_plots[["Mismatch Q"]],
  scatter_plots[["Insert Q"]],
  scatter_plots[["Delete Q"]],
  ncol = 2,
  nrow = 2
)
dev.off()

message("Done.")
