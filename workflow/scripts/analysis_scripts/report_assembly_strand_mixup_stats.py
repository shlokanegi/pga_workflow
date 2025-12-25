#!/usr/bin/env python3
"""
Report assembly strand mixup statistics.

This script identifies reads that have inconsistent anchor orientations
(i.e., reads that pass through both + and - oriented anchors).
"""

import argparse
import csv
import sys


def parse_read_id(oriented_read_id):
    """
    Parse oriented read ID to extract base read ID.
    
    Args:
        oriented_read_id: String in format '<readID-orientation>'
        
    Returns:
        Base read ID (without orientation suffix)
    """
    if '-' in oriented_read_id:
        return oriented_read_id.rsplit('-', 1)[0]
    return oriented_read_id


def load_read_mapping(mapping_file):
    """
    Load read ID to read name mapping from CSV file.
    
    Args:
        mapping_file: Path to CSV file with columns Component, OrientedReadId, ReadName
        
    Returns:
        Dictionary mapping readID to readName
    """
    read_mapping = {}
    with open(mapping_file, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            oriented_read_id = row['OrientedReadId']
            read_id = parse_read_id(oriented_read_id)
            read_name = row['ReadName']
            # Store mapping (may overwrite if same readID appears multiple times, but that's okay)
            read_mapping[read_id] = read_name
    return read_mapping


def analyze_reads(input_file, read_mapping):
    """
    Analyze reads to find inconsistent ones (with both + and - anchors).
    
    Only uses the forward orientation (ending in -0) for each readID.
    
    Args:
        input_file: Path to CSV file with read IDs and anchors
        read_mapping: Dictionary mapping readID to readName
        
    Returns:
        List of dictionaries with inconsistent read statistics
    """
    # Store stats per readID (only from -0 orientation)
    read_stats = {}
    
    with open(input_file, 'r') as f:
        reader = csv.reader(f)
        for row in reader:
            if not row or not row[0]:
                continue
                
            oriented_read_id = row[0].strip()
            
            # Only process forward orientation entries (ending in -0)
            if not oriented_read_id.endswith('-0'):
                continue
            
            read_id = parse_read_id(oriented_read_id)
            
            # Skip if we've already processed this readID (shouldn't happen, but be safe)
            if read_id in read_stats:
                continue
            
            # Count + and - anchors for this orientation
            plus_count = 0
            minus_count = 0
            
            # Check all columns after the first (read ID)
            for col in row[1:]:
                col = col.strip()
                if not col:
                    continue
                    
                # Check if anchor ends with + or -
                if col.endswith('+'):
                    plus_count += 1
                elif col.endswith('-'):
                    minus_count += 1
            
            # Store counts for this readID (from -0 orientation only)
            read_stats[read_id] = {
                'plus': plus_count,
                'minus': minus_count
            }
    
    # Find inconsistent reads (those with both + and - anchors)
    inconsistent_reads = []
    for read_id, stats in read_stats.items():
        if stats['plus'] > 0 and stats['minus'] > 0:
            read_name = read_mapping.get(read_id, 'Unknown')
            inconsistent_reads.append({
                'readID': read_id,
                'readName': read_name,
                'count_plus_anchors': stats['plus'],
                'count_minus_anchors': stats['minus']
            })
    
    return inconsistent_reads


def write_output(inconsistent_reads, output_file):
    """
    Write inconsistent read statistics to TSV file.
    
    Args:
        inconsistent_reads: List of dictionaries with read statistics
        output_file: Path to output TSV file
    """
    with open(output_file, 'w', newline='') as f:
        writer = csv.DictWriter(
            f,
            fieldnames=['Inconsistent_readID', 'Inconsistent_readName', 
                       'count_plus_anchors', 'count_minus_anchors'],
            delimiter='\t'
        )
        writer.writeheader()
        for read in inconsistent_reads:
            writer.writerow({
                'Inconsistent_readID': read['readID'],
                'Inconsistent_readName': read['readName'],
                'count_plus_anchors': read['count_plus_anchors'],
                'count_minus_anchors': read['count_minus_anchors']
            })


def main():
    parser = argparse.ArgumentParser(
        description='Report assembly strand mixup statistics for inconsistent reads'
    )
    parser.add_argument(
        'input_csv',
        help='Input CSV file with oriented read IDs and anchors'
    )
    parser.add_argument(
        'mapping_csv',
        help='Mapping CSV file with Component, OrientedReadId, ReadName columns'
    )
    parser.add_argument(
        '-o', '--output',
        default='strand_mixup_stats.tsv',
        help='Output TSV file (default: strand_mixup_stats.tsv)'
    )
    
    args = parser.parse_args()
    
    # Load read mapping
    print(f"Loading read mapping from {args.mapping_csv}...", file=sys.stderr)
    read_mapping = load_read_mapping(args.mapping_csv)
    print(f"Loaded {len(read_mapping)} read mappings", file=sys.stderr)
    
    # Analyze reads
    print(f"Analyzing reads from {args.input_csv}...", file=sys.stderr)
    inconsistent_reads = analyze_reads(args.input_csv, read_mapping)
    print(f"Found {len(inconsistent_reads)} inconsistent reads", file=sys.stderr)
    
    # Write output
    print(f"Writing results to {args.output}...", file=sys.stderr)
    write_output(inconsistent_reads, args.output)
    print(f"Done!", file=sys.stderr)


if __name__ == '__main__':
    main()

