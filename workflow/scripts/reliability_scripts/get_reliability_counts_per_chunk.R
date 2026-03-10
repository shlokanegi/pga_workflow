library(tidyverse)
library(ggplot2)
library(data.table)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
    stop("Usage: Rscript get_reliability_counts_per_chunk.R <results_dir> <output_file>", call. = FALSE)
}
results_dir <- args[1]
output_file <- args[2]

# Get chunk IDs (numeric folder names only)
chunk_ids <- list.files(results_dir, pattern = "^[0-9]+$")
# Initialize empty list (faster than rbind in loop)
dt_list <- list()

for (chunk_id in chunk_ids) {

    chunk_dir <- file.path(results_dir, chunk_id)
    reliable_snarls_file <- file.path(chunk_dir, "anchors", "subgraph.anchors.json.reliable_snarls.tsv")

    if (file.exists(reliable_snarls_file)) {

        dt <- fread(reliable_snarls_file, header = TRUE) %>% dplyr::select(-linked_snarls) %>% filter(zygosity!=1)

        # Ensure consistent column types
        dt$chunk_id <- as.integer(chunk_id)
        dt$is_reliable <- as.integer(dt$is_reliable)

        dt_list[[chunk_id]] <- dt
    }
}

# Combine everything into one whole-genome dataframe
probabilistic_method_reliable_df <- rbindlist(dt_list, use.names = TRUE, fill = TRUE)

# Ensure output directory exists
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)

write.table(probabilistic_method_reliable_df %>% arrange(chunk_id), output_file, sep = "\t", quote = FALSE, row.names = FALSE)

