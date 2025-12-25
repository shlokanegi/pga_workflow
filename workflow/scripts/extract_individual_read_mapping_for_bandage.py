#!/usr/bin/env python

import argparse
import pandas as pd
import re

def main():
    """
    This program takes a read ID and a processed TSV file as input,
    and creates a CSV file for Bandage with node IDs and a color column.
    """
    parser = argparse.ArgumentParser(
        description="Extract a read's mapping path for Bandage visualization."
    )
    parser.add_argument(
        "processed_tsv",
        type=str,
        help="Path to the read processed TSV file.",
    )
    parser.add_argument(
        "read_id", 
        type=str, 
        help="The ID of the read to extract."
    )
    args = parser.parse_args()

    col_names = [
        "read_name", "read_len", "relative_strand", "mapq", "div", 
        "path_start", "path_end", "node_list", "orientation_list", "cs_line"
    ]

    try:
        df = pd.read_csv(args.processed_tsv, sep='\t', header=None, names=col_names)
    except FileNotFoundError:
        print(f"Error: The file {args.processed_tsv} was not found.")
        return

    read_data = df[df['read_name'] == args.read_id]

    if read_data.empty:
        print(f"Error: Read ID '{args.read_id}' not found in {args.processed_tsv}.")
        return

    node_list_str = read_data.iloc[0]['node_list']
    
    # Extract all numbers from the node_list string, assuming they are the node IDs.
    # This is robust against different delimiters like ',' or '>'.
    nodes = re.findall(r'\d+', str(node_list_str))

    if not nodes:
        print(f"Warning: No nodes found for read ID '{args.read_id}'.")
        return

    bandage_df = pd.DataFrame({
        'Node': nodes,
        'color': '#FF0000'
    })

    output_filename = f"{args.read_id}.bandage.csv"
    bandage_df.to_csv(output_filename, index=False)
    print(f"Successfully created Bandage CSV file: {output_filename}")

if __name__ == "__main__":
    main()
