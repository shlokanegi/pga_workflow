#!/usr/bin/env python3

import argparse
import configparser
from datetime import datetime

def parse_vg_anchor_log_file(filepath):
    anchor_params = {}
    try:
        with open(filepath, 'r') as f:
            line_number=1
            for line in f:
                stripped_line = line.strip()
                if line_number >= 5 and stripped_line and not stripped_line.startswith('#'):
                    if '=' in stripped_line:
                        key, value = stripped_line.split('=', 1)
                        anchor_params[key.strip()] = value.strip()
                line_number+=1
    except FileNotFoundError:
        print(f"Warning: Could not find file {filepath}. Some parameters will be missing.")
    except Exception as e:
        print(f"Warning: Error parsing file {filepath}: {e}. Some parameters will be missing.")
    return anchor_params

def main():
    parser = argparse.ArgumentParser(description="Generate a summary log from various workflow configuration files.")
    parser.add_argument('--params-log', required=True, help="Path to the params_run.log file from anchor generation.")
    parser.add_argument('--shasta-conf', required=True, help="Path to the shasta anchors config file.")
    parser.add_argument('--output-log', required=True, help="Path for the final output log file (pga_run.log).")
    parser.add_argument('--run-mode', required=True, help="Value of RUN_MODE from the main config.")
    parser.add_argument('--region-id', required=True, help="Value of region_id from the main config.")
    parser.add_argument('--asm-preset', required=True, help="Value of MINIMAP:asmPreset from the main config.")
    parser.add_argument('--read-type', required=True, help="Value of READ_TYPE from the main config.")
    parser.add_argument('--run-gbz-query', required=True, help="Value of RUN_GBZ_QUERY from the main config.")
    parser.add_argument('--use-full-graph', required=True, help="Value of USE_FULL_GRAPH from the main config.")
    parser.add_argument('--run-debugging', required=True, help="Value of RUN_DEBUGGING from the main config.")
    args = parser.parse_args()

    params_from_run = parse_vg_anchor_log_file(args.params_log)
    shasta_config = configparser.ConfigParser()
    shasta_config.read(args.shasta_conf)

    anchor_params_str = "\n".join([f"{key} = {value}" for key, value in sorted(params_from_run.items())])

    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    log_content = f"""
PARAMETER LOG FOR WORKFLOW RUN
Timestamp: {timestamp}
==================================================

--- Parameters for Anchor Generation ({args.params_log}) ---
{anchor_params_str}

--- Parameters for Shasta ({args.shasta_conf}) ---
k = {shasta_config.get('Kmers', 'k', fallback='N/A')}
Probability = {shasta_config.get('Kmers', 'probability', fallback='N/A')}
mode3.minAnchorCoverage = {shasta_config.get('Assembly', 'mode3.minAnchorCoverage', fallback='N/A')}
mode3.primaryGraph.maxLoss = {shasta_config.get('Assembly', 'mode3.primaryGraph.maxLoss', fallback='N/A')}
mode3.assemblyGraph.suppressBubbleCleanup = {shasta_config.get('Assembly', 'mode3.assemblyGraph.suppressBubbleCleanup', fallback='N/A')}
mode3.assemblyGraph.bubbleErrorThreshold = {shasta_config.get('Assembly', 'mode3.assemblyGraph.bubbleErrorThreshold', fallback='N/A')}

--- Parameters for Snakemake main workflow ---
RUN_MODE = {args.run_mode}
region_id = {args.region_id}
MINIMAP:asmPreset = {args.asm_preset}
READ_TYPE = {args.read_type}
RUN_GBZ_QUERY = {args.run_gbz_query}
USE_FULL_GRAPH = {args.use_full_graph}
RUN_DEBUGGING = {args.run_debugging}

==================================================
"""

    with open(args.output_log, "w") as f:
        f.write(log_content.strip())

if __name__ == '__main__':
    main()
