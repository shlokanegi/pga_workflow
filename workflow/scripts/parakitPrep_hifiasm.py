#!/usr/bin/env python3

import sys
import os
import csv
import argparse
from collections import defaultdict

def parse_fasta(fasta_file):
    """
    Parses a FASTA file efficiently, yielding headers and their complete sequences.
    This handles multi-line sequences correctly.
    """
    header = None
    sequence_parts = []
    try:
        with open(fasta_file, 'r') as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if line.startswith('>'):
                    if header:
                        yield header, ''.join(sequence_parts)
                    # Store only the ID part of the header (before any space)
                    header = line[1:].split()[0]
                    sequence_parts = []
                else:
                    sequence_parts.append(line)
            if header:
                yield header, ''.join(sequence_parts)
    except FileNotFoundError:
        print(f"Error: FASTA file not found at {fasta_file}", file=sys.stderr)
        return

def process_csv_files(csv_files, tsv_output_path):
    """
    Reads one or more CSV files, extracts relevant columns, 
    and writes them to a single TSV file.
    
    Args:
        csv_files (list): A list of paths to the input CSV files.
        tsv_output_path (str): The path for the output TSV file.
    
    Returns:
        list: A list of dictionaries, where each dictionary represents a row 
              with the required data.
    """
    print(f"Step 1: Parsing CSV files and writing to {tsv_output_path}...")
    
    required_columns = ["Assembled name", "Assembled begin", "Assembled end"]
    extracted_data = []

    try:
        with open(tsv_output_path, 'w', newline='') as tsv_f:
            writer = csv.writer(tsv_f, delimiter='\t')
            # Write the new header for the TSV file
            writer.writerow(["assembled_contig", "assembly_start", "assembly_end"])

            for file_path in csv_files:
                print(f"  - Processing {file_path}...")
                with open(file_path, 'r') as csv_f:
                    # Use DictReader to handle the header row automatically
                    reader = csv.DictReader(csv_f)
                    
                    # Verify that all required columns are present
                    if not all(col in reader.fieldnames for col in required_columns):
                        print(f"Error: CSV file {file_path} is missing one of the required columns: {', '.join(required_columns)}", file=sys.stderr)
                        sys.exit(1)

                    for row in reader:
                        contig = row["Assembled name"]
                        start = row["Assembled begin"]
                        end = row["Assembled end"]
                        
                        # Write to the TSV file
                        writer.writerow([contig, start, end])
                        # Also store it in memory for the next step
                        extracted_data.append({
                            "assembled_contig": contig,
                            "assembly_start": int(start),
                            "assembly_end": int(end)
                        })
        print("Step 1: Complete.\n")
        return extracted_data
    except FileNotFoundError:
        print(f"Error: Input CSV file not found at {file_path}", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"An error occurred during CSV processing: {e}", file=sys.stderr)
        sys.exit(1)


def extract_sequences(fasta_files, regions_to_extract, output_fasta_path):
    """
    Extracts subsequences from FASTA files based on a list of regions.

    Args:
        fasta_files (list): A list of paths to the source FASTA files.
        regions_to_extract (list): A list of dictionaries with region info.
        output_fasta_path (str): The path for the final output FASTA file.
    """
    print("Step 2: Loading FASTA files and extracting subsequences...")
    
    # Load all sequences from all provided FASTA files into memory
    # This is efficient because we only read the FASTA files once.
    sequences = {}
    for f_path in fasta_files:
        print(f"  - Loading sequences from {f_path}...")
        for header, seq in parse_fasta(f_path):
            if header in sequences:
                print(f"Warning: Duplicate header '{header}' found. Overwriting.", file=sys.stderr)
            sequences[header] = seq
    
    print("  - Writing subsequences...")
    with open(output_fasta_path, 'w') as out_f:
        for region in regions_to_extract:
            contig_name = region["assembled_contig"]
            start = region["assembly_start"] - 100000
            end = region["assembly_end"] + 100000

            if contig_name in sequences:
                full_sequence = sequences[contig_name]
                
                # Adjust for 1-based coordinates and inclusive end from TSV
                # Python slicing is 0-based and exclusive of the end index
                subsequence = full_sequence[start - 1:end]
                
                # Write the new header and the subsequence
                new_header = f">{contig_name}_{start}-{end}"
                out_f.write(f"{new_header}\n{subsequence}\n")
            else:
                print(f"Warning: Contig '{contig_name}' not found in any provided FASTA file. Skipping.", file=sys.stderr)
    
    print(f"Step 2: Complete. Final output written to {output_fasta_path}")


def main():
    """Main function to orchestrate the two-step process."""
    parser = argparse.ArgumentParser(
        description="Extracts assembled contig coordinates from CSVs and then extracts the corresponding sequences from FASTA files.",
        formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument('--csv1', required=True, help="Path to the first input CSV file.")
    parser.add_argument('--csv2', required=True, help="Path to the second input CSV file.")
    parser.add_argument('--fasta1', required=True, help="Path to the first FASTA file (e.g., haplotype 1).")
    parser.add_argument('--fasta2', required=True, help="Path to the second FASTA file (e.g., haplotype 2).")
    parser.add_argument('--output-tsv', required=True, help="Path for the intermediate TSV file that will be created.")
    parser.add_argument('--output-fasta', required=True, help="Path for the final combined FASTA file.")
    
    args = parser.parse_args()

    # Step 1: Process CSVs and create the TSV
    regions = process_csv_files([args.csv1, args.csv2], args.output_tsv)
    
    # Step 2: Use the data to extract sequences from FASTA files
    extract_sequences([args.fasta1, args.fasta2], regions, args.output_fasta)

if __name__ == "__main__":
    main()
