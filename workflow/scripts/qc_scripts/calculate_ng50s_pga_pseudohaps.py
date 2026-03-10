#!/usr/bin/env python3
"""
Calculate N50 statistics and haplotype lengths from pseudo-ploidy assignments TSV.

Input: TSV file with columns: chromosome, assembled_chain_id, contig_id, ploidy, context, length
Output: Statistics including N50 for all contigs, N50 for diploid contigs, and total lengths for Hap-1 and Hap-2
"""

import sys
import argparse
from typing import List, Tuple
import matplotlib
matplotlib.use('Agg')  # Use non-interactive backend
import matplotlib.pyplot as plt


def calculate_n50(lengths: List[int]) -> int:
    """
    Calculate N50 statistic from a list of contig lengths.
    
    N50 is the length of the shortest contig such that contigs of this length
    or longer account for at least 50% of the total assembly length.
    
    Args:
        lengths: List of contig lengths (will be sorted internally)
    
    Returns:
        N50 value (0 if no contigs)
    """
    if not lengths:
        return 0
    
    sorted_lengths = sorted(lengths, reverse=True)
    total_length = sum(sorted_lengths)
    cumulative_length = 0
    
    for length in sorted_lengths:
        cumulative_length += length
        if cumulative_length >= total_length / 2:
            return length
    
    return 0


def calculate_ng50(lengths: List[int], reference_length: int) -> int:
    """
    Calculate NG50 statistic from a list of contig lengths and reference genome length.
    
    NG50 is the length of the shortest contig such that contigs of this length
    or longer account for at least 50% of the reference genome length.
    
    Args:
        lengths: List of contig lengths (will be sorted internally)
        reference_length: Total reference genome length
    
    Returns:
        NG50 value (0 if no contigs or reference_length is 0)
    """
    if not lengths or reference_length == 0:
        return 0
    
    sorted_lengths = sorted(lengths, reverse=True)
    target_length = reference_length / 2  # 50% of reference genome
    cumulative_length = 0
    
    for length in sorted_lengths:
        cumulative_length += length
        if cumulative_length >= target_length:
            return length
    
    return 0


def parse_tsv(tsv_file: str) -> List[dict]:
    """
    Parse the pseudo-ploidy assignments TSV file.
    
    Args:
        tsv_file: Path to the TSV file
    
    Returns:
        List of dictionaries with parsed row data
    """
    contigs = []
    
    with open(tsv_file, 'r') as f:
        header = f.readline().strip().split('\t')
        
        # Expected columns: chromosome, assembled_chain_id, contig_id, ploidy, context, length
        expected_cols = ['chromosome', 'assembled_chain_id', 'contig_id', 'ploidy', 'context', 'length']
        
        # Verify header
        if header != expected_cols:
            print(f"Warning: Header doesn't match expected format. Expected: {expected_cols}, Got: {header}", file=sys.stderr)
        
        for line_num, line in enumerate(f, start=2):
            line = line.strip()
            if not line:
                continue
            
            fields = line.split('\t')
            if len(fields) != len(header):
                print(f"Warning: Line {line_num} has {len(fields)} fields, expected {len(header)}. Skipping.", file=sys.stderr)
                continue
            
            row = dict(zip(header, fields))
            
            # Convert length to int
            try:
                row['length'] = int(row['length'])
            except ValueError:
                print(f"Warning: Line {line_num} has invalid length value: {row['length']}. Skipping.", file=sys.stderr)
                continue
            
            contigs.append(row)
    
    return contigs


def parse_fai(fai_file: str, skip_chromosomes: List[str] = []) -> int:
    """
    Parse a .fai file and calculate total reference genome length.
    
    Args:
        fai_file: Path to the .fai file
    
    Returns:
        Total reference genome length
    """
    total_length = 0
    
    with open(fai_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            
            fields = line.split('\t')
            if len(fields) < 2:
                continue
            chromosome = fields[0].split('_')[0]
            if chromosome in skip_chromosomes:
                print(f"Skipping chromosome {chromosome} for Ngx plots", file=sys.stderr)
                continue
            try:
                seq_length = int(fields[1])
                total_length += seq_length
            except ValueError:
                print(f"Warning: Invalid sequence length in .fai file: {fields[1]}", file=sys.stderr)
    
    return total_length


def calculate_ngx_curve(contig_lengths: List[int], reference_length: int) -> Tuple[List[float], List[int]]:
    """
    Calculate Ngx curve: for each percentage (0-100%), find the minimum contig length
    such that x% of the reference genome is covered by contigs at least that length.
    
    Args:
        contig_lengths: List of contig lengths
        reference_length: Total reference genome length
    
    Returns:
        Tuple of (percentages, ngx_values) where ngx_values[i] is Ngx at percentages[i]%
    """
    if not contig_lengths or reference_length == 0:
        return list(range(101)), [0] * 101
    
    # Sort contigs by length in descending order
    sorted_lengths = sorted(contig_lengths, reverse=True)
    total_assembly_length = sum(sorted_lengths)
    
    percentages = list(range(101))  # 0 to 100
    ngx_values = []
    
    # For each percentage, calculate Ngx
    for percent in percentages:
        target_coverage = (percent / 100.0) * reference_length
        
        if target_coverage == 0:
            # For 0%, Ngx is the largest contig (or 0 if no contigs)
            ngx_values.append(sorted_lengths[0] if sorted_lengths else 0)
            continue
        
        if target_coverage > total_assembly_length:
            # If target exceeds assembly length, Ngx is 0 (or smallest contig)
            ngx_values.append(0)
            continue
        
        # Calculate cumulative coverage starting from largest contigs
        cumulative_coverage = 0
        ngx = 0
        
        for length in sorted_lengths:
            cumulative_coverage += length
            ngx = length  # Current contig length
            
            # If we've reached or exceeded target coverage, this is our Ngx
            if cumulative_coverage >= target_coverage:
                break
        
        ngx_values.append(ngx)
    
    return percentages, ngx_values


def plot_ngx(percentages: List[float], ngx_values: List[int], output_file: str, title: str):
    """
    Create an Ngx plot (NGx values based on reference genome length).
    
    Args:
        percentages: List of percentages (0-100)
        ngx_values: List of Ngx values corresponding to each percentage (based on reference length)
        output_file: Path to save the plot
        title: Plot title
    """
    plt.figure(figsize=(10, 6))
    
    # Convert values to kb for y-axis
    ngx_values_kb = [v / 1000.0 for v in ngx_values]
    plt.plot(percentages, ngx_values_kb, linewidth=2)
    
    # Add vertical line at 50% and annotate with NG50 value (from Ngx curve)
    if len(ngx_values) > 50:
        ng50_value = ngx_values[50]  # NG50 is at index 50 (50% of reference coverage)
        ng50_kb = ng50_value / 1000.0
        plt.axvline(x=50, color='red', linestyle='--', linewidth=1.5, alpha=0.7, label=f'NG50 = {ng50_kb:.1f} kb')
        # Add text annotation
        y_max = max(ngx_values_kb) if ngx_values_kb else 0
        plt.text(50, y_max * 0.5, f'NG50 = {ng50_kb:.1f} kb', 
                rotation=90, verticalalignment='bottom', horizontalalignment='right',
                bbox=dict(boxstyle='round,pad=0.3', facecolor='yellow', alpha=0.7),
                fontsize=10)
        plt.legend(loc='best')
    
    plt.xlabel('Percent Genome Coverage', fontsize=12)
    plt.ylabel('Contig Length (kb)', fontsize=12)
    plt.title(title, fontsize=14, fontweight='bold')
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()


def calculate_statistics(contigs: List[dict], reference_length: int = 0) -> dict:
    """
    Calculate all requested statistics from contig data.
    
    Args:
        contigs: List of contig dictionaries
        reference_length: Total reference genome length (for NG50 calculation)
    
    Returns:
        Dictionary with calculated statistics
    """
    stats = {}
    
    # Get all lengths
    all_lengths = [c['length'] for c in contigs]
    stats['n50_all'] = calculate_n50(all_lengths)
    if reference_length > 0:
        stats['ng50_all'] = calculate_ng50(all_lengths, reference_length)
    else:
        stats['ng50_all'] = 0
    stats['total_length_all'] = sum(all_lengths)
    stats['num_contigs_all'] = len(all_lengths)
    
    # Get diploid lengths
    diploid_lengths = [c['length'] for c in contigs if c['ploidy'] == 'diploid']
    stats['n50_diploid'] = calculate_n50(diploid_lengths)
    if reference_length > 0:
        stats['ng50_diploid'] = calculate_ng50(diploid_lengths, reference_length)
    else:
        stats['ng50_diploid'] = 0
    stats['total_length_diploid'] = sum(diploid_lengths)
    stats['num_contigs_diploid'] = len(diploid_lengths)
    
    # Calculate Hap-1 length: haploid contigs + diploid contigs that appear only in Hap-1
    hap1_length = 0
    for c in contigs:
        if c['ploidy'] == 'haploid':
            hap1_length += c['length']
        elif c['ploidy'] == 'diploid' and c['context'] == 'appears_only_in_hap1':
            hap1_length += c['length']
    
    stats['total_length_hap1'] = hap1_length
    
    # Calculate Hap-2 length: haploid contigs + diploid contigs that appear only in Hap-2
    hap2_length = 0
    for c in contigs:
        if c['ploidy'] == 'haploid':
            hap2_length += c['length']
        elif c['ploidy'] == 'diploid' and c['context'] == 'appears_only_in_hap2':
            hap2_length += c['length']
    
    stats['total_length_hap2'] = hap2_length
    
    return stats


def main():
    parser = argparse.ArgumentParser(description='Calculate N50 statistics and haplotype lengths from pseudo-ploidy assignments TSV')
    parser.add_argument('-i', '--input', type=str, required=True, help='Path to pseudo-ploidy assignments TSV file')
    parser.add_argument('-o', '--output', type=str, default=None, help='Output TSV file path (default: stdout)')
    parser.add_argument('--fai', type=str, required=True, help='Path to reference genome .fai file')
    parser.add_argument('--skip_chromosomes', type=str, default='', help='Comma-separated list of chromosomes to skip for Ngx plots')
    parser.add_argument('--plot1', type=str, default=None, help='Output path for whole genome Ngx plot (Hap1+Hap2)')
    parser.add_argument('--plot2', type=str, default=None, help='Output path for phased contigs Ngx plot (diploid only)')
    
    args = parser.parse_args()
    
    # Parse TSV file
    contigs = parse_tsv(args.input)
    
    if not contigs:
        print("Error: No contigs found in input file.", file=sys.stderr)
        sys.exit(1)
    
    # Parse skip_chromosomes from comma-separated string to list
    skip_chromosomes = [c.strip() for c in args.skip_chromosomes.split(',') if c.strip()] if args.skip_chromosomes else []
    
    # Parse reference genome length
    reference_length = parse_fai(args.fai, skip_chromosomes)
    if reference_length == 0:
        print("Error: Could not parse reference genome length from .fai file.", file=sys.stderr)
        sys.exit(1)
    
    # Calculate statistics (pass reference_length for NG50 calculation)
    stats = calculate_statistics(contigs, reference_length)
    
    # Prepare output
    output_lines = [
        f"Num_contigs_all\t{stats['num_contigs_all']}",
        f"Num_contigs_diploid\t{stats['num_contigs_diploid']}",
        f"Total_length_all\t{stats['total_length_all']}",
        f"Total_length_diploid\t{stats['total_length_diploid']}",
        f"Total_Hap1_length\t{stats['total_length_hap1']}",
        f"Total_Hap2_length\t{stats['total_length_hap2']}",
        f"N50_all_contigs\t{stats['n50_all']}",
        f"N50_diploid_contigs\t{stats['n50_diploid']}",
        f"NG50_all_contigs\t{stats['ng50_all']}",
        f"NG50_diploid_contigs\t{stats['ng50_diploid']}"
    ]
    
    output_text = '\n'.join(output_lines) + '\n'
    
    # Write output
    if args.output:
        with open(args.output, 'w') as f:
            f.write(output_text)
    else:
        print(output_text, end='')
    
    # Generate Ngx plots
    # Plot 1: Whole genome Ngx plot using Hap1 + Hap2 contigs
    # Get all contigs that contribute to Hap1 or Hap2
    hap1_hap2_lengths = []
    for c in contigs:
        if c['ploidy'] == 'haploid':
            # Haploid contigs appear in both haplotypes, count once for the combined plot
            hap1_hap2_lengths.append(c['length'])
        elif c['ploidy'] == 'diploid':
            # Diploid contigs appear in one or both haplotypes
            hap1_hap2_lengths.append(c['length'])
    
    if args.plot1:
        percentages, ngx_values = calculate_ngx_curve(hap1_hap2_lengths, reference_length)
        # Plot shows NGx values (based on reference genome length, excluding skipped chromosomes)
        plot_ngx(percentages, ngx_values, args.plot1, 'Whole Genome NGx Plot (Hap1 + Hap2)')
        print(f"Generated whole genome NGx plot: {args.plot1}", file=sys.stderr)
    
    # Plot 2: Phased contigs NGx plot using only diploid contigs
    if args.plot2:
        diploid_lengths = [c['length'] for c in contigs if c['ploidy'] == 'diploid']
        percentages, ngx_values = calculate_ngx_curve(diploid_lengths, reference_length)
        # Plot shows NGx values (based on reference genome length, excluding skipped chromosomes)
        plot_ngx(percentages, ngx_values, args.plot2, 'Phased Contigs NGx Plot (Diploid Only)')
        print(f"Generated phased contigs NGx plot: {args.plot2}", file=sys.stderr)


if __name__ == '__main__':
    main()
