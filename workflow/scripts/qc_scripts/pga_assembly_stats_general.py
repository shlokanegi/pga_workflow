#!/usr/bin/env python3
"""
Calculate general PGA assembly statistics:
1. N50 of P0, P1, P2, ... Pn contigs
2. Plot and stats with number of assembled chains per chromosome
3. For each chromosome, plot the approximate length of each assembled chain (hap1 + hap2 lengths)
"""

import sys
import argparse
import re
from collections import defaultdict
from typing import Dict, List, Tuple
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def calculate_n50(lengths: List[int]) -> int:
    """
    Calculate N50 statistic from a list of contig lengths.
    
    Args:
        lengths: List of contig lengths
    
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


def parse_ploidy_assignments(tsv_file: str) -> Tuple[Dict[str, int], Dict[str, List[int]]]:
    """
    Parse pseudo-ploidy assignments TSV file.
    
    Args:
        tsv_file: Path to pseudo-ploidy assignments TSV
    
    Returns:
        Tuple of (contig_lengths_dict, ploidy_lengths_dict)
        - contig_lengths_dict: mapping of contig_id -> length
        - ploidy_lengths_dict: mapping of ploidy_level (P0, P1, etc.) -> list of lengths
    """
    contig_lengths = {}
    ploidy_lengths = defaultdict(list)
    
    with open(tsv_file, 'r') as f:
        header = f.readline().strip().split('\t')
        
        for line in f:
            line = line.strip()
            if not line:
                continue
            
            fields = line.split('\t')
            if len(fields) != len(header):
                continue
            
            row = dict(zip(header, fields))
            contig_id = row['contig_id']
            length = int(row['length'])
            
            contig_lengths[contig_id] = length
            
            # Extract ploidy level (P0, P1, P2, etc.) from contig_id
            match = re.search(r'-P(\d+)$', contig_id)
            if match:
                ploidy_level = f"P{match.group(1)}"
                ploidy_lengths[ploidy_level].append(length)
    
    return contig_lengths, ploidy_lengths


def parse_pseudohaplotypes(tsv_file: str, contig_lengths: Dict[str, int]) -> Tuple[Dict[str, int], Dict[str, List[Tuple[int, int]]]]:
    """
    Parse pseudo-pseudohaplotypes TSV file and calculate chain lengths.
    
    Args:
        tsv_file: Path to pseudo-pseudohaplotypes TSV
        contig_lengths: Dictionary mapping contig_id -> length
    
    Returns:
        Tuple of (chains_per_chromosome, chain_lengths_per_chromosome)
        - chains_per_chromosome: mapping of chromosome -> number of chains
        - chain_lengths_per_chromosome: mapping of chromosome -> list of (chain_id, length) tuples
    """
    chains_per_chromosome = defaultdict(int)
    chain_lengths_per_chromosome = defaultdict(list)
    
    # Track which chains we've seen to avoid double counting
    seen_chains = set()
    
    with open(tsv_file, 'r') as f:
        header = f.readline().strip().split('\t')
        
        # Group by chromosome and chain_id
        chain_data = defaultdict(lambda: {'hap1_path': '', 'hap2_path': ''})
        
        for line in f:
            line = line.strip()
            if not line:
                continue
            
            fields = line.split('\t')
            if len(fields) != len(header):
                continue
            
            row = dict(zip(header, fields))
            chromosome = row['chromosome']
            chain_id = row['assembled_chain_id']
            haplotype_id = row['haplotype_id']
            path = row['path']
            
            chain_key = (chromosome, chain_id)
            
            # hap2 may span multiple graph-connected sub-chains (one row each,
            # distinguished by the subchain_id column); accumulate their paths
            # so the chain length is not undercounted.
            key = 'hap1_path' if haplotype_id == '1' else 'hap2_path' if haplotype_id == '2' else None
            if key is not None:
                if chain_data[chain_key][key]:
                    chain_data[chain_key][key] += ',' + path
                else:
                    chain_data[chain_key][key] = path
        
        # Process each chain
        for (chromosome, chain_id), data in chain_data.items():
            if (chromosome, chain_id) in seen_chains:
                continue
            seen_chains.add((chromosome, chain_id))
            
            chains_per_chromosome[chromosome] += 1
            
            # Calculate total length for this chain (hap1 + hap2)
            total_length = 0
            
            # Parse hap1 path
            if data['hap1_path']:
                contigs_hap1 = [c.strip() for c in data['hap1_path'].split(',')]
                for contig_id in contigs_hap1:
                    if contig_id in contig_lengths:
                        total_length += contig_lengths[contig_id]
            
            # Parse hap2 path
            if data['hap2_path']:
                contigs_hap2 = [c.strip() for c in data['hap2_path'].split(',')]
                for contig_id in contigs_hap2:
                    if contig_id in contig_lengths:
                        total_length += contig_lengths[contig_id]
            
            chain_lengths_per_chromosome[chromosome].append((int(chain_id), total_length))
    
    return chains_per_chromosome, chain_lengths_per_chromosome


def plot_chains_per_chromosome(chains_per_chromosome: Dict[str, int], output_file: str):
    """
    Plot number of assembled chains per chromosome.
    
    Args:
        chains_per_chromosome: Dictionary mapping chromosome -> number of chains
        output_file: Output file path for the plot
    """
    # Sort chromosomes by chain count (descending)
    sorted_chromosomes = sorted(chains_per_chromosome.items(), key=lambda x: x[1], reverse=True)
    chromosomes = [chr for chr, _ in sorted_chromosomes]
    chain_counts = [count for _, count in sorted_chromosomes]
    
    plt.figure(figsize=(14, 6))
    bars = plt.bar(range(len(chromosomes)), chain_counts, color='steelblue', alpha=0.7)
    
    # Add text labels on each bar
    for i, (bar, count) in enumerate(zip(bars, chain_counts)):
        plt.text(bar.get_x() + bar.get_width()/2, bar.get_height() + max(chain_counts)*0.01,
                str(count), ha='center', va='bottom', fontsize=10, fontweight='bold')
    
    plt.xlabel('Chromosome', fontsize=12)
    plt.ylabel('Number of Assembled Chains', fontsize=12)
    plt.title('Number of Assembled Chains per Chromosome', fontsize=14, fontweight='bold')
    plt.xticks(range(len(chromosomes)), chromosomes, rotation=45, ha='right')
    plt.grid(True, alpha=0.3, axis='y')
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()


def plot_chain_lengths_per_chromosome(chain_lengths_per_chromosome: Dict[str, List[Tuple[int, int]]], output_file: str):
    """
    Plot approximate length of each assembled chain per chromosome.
    Creates multiple subplots (one per chromosome) with bar plots.
    
    Args:
        chain_lengths_per_chromosome: Dictionary mapping chromosome -> list of (chain_id, length) tuples
        output_file: Output file path for the plot
    """
    chromosomes = sorted(chain_lengths_per_chromosome.keys())
    
    # Filter out chromosomes with no chains
    chromosomes_with_data = [chr for chr in chromosomes if chain_lengths_per_chromosome[chr]]
    
    if not chromosomes_with_data:
        print("Warning: No chain data to plot", file=sys.stderr)
        return
    
    # Calculate grid dimensions for subplots
    n_chromosomes = len(chromosomes_with_data)
    n_cols = min(4, n_chromosomes)  # Max 4 columns
    n_rows = (n_chromosomes + n_cols - 1) // n_cols  # Ceiling division
    
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(20, 5 * n_rows))
    if n_chromosomes == 1:
        axes = [axes]
    else:
        axes = axes.flatten() if n_rows > 1 else axes
    
    for idx, chromosome in enumerate(chromosomes_with_data):
        ax = axes[idx]
        
        # Get chain data and sort by length (descending)
        chain_data = chain_lengths_per_chromosome[chromosome]
        sorted_chains = sorted(chain_data, key=lambda x: x[1], reverse=True)
        
        chain_ids = [str(chain_id) for chain_id, _ in sorted_chains]
        lengths_kb = [length / 1000.0 for _, length in sorted_chains]
        
        # Create bar plot
        bars = ax.bar(range(len(chain_ids)), lengths_kb, color='steelblue', alpha=0.7)
        
        # Set labels and title
        ax.set_xlabel('Chain ID', fontsize=10)
        ax.set_ylabel('Chain Length (kb)', fontsize=10)
        ax.set_title(f'{chromosome}', fontsize=12, fontweight='bold')
        ax.set_xticks(range(len(chain_ids)))
        ax.set_xticklabels(chain_ids, rotation=45, ha='right', fontsize=8)
        ax.grid(True, alpha=0.3, axis='y')
    
    # Hide unused subplots
    for idx in range(n_chromosomes, len(axes)):
        axes[idx].set_visible(False)
    
    fig.suptitle('Approximate Length of Assembled Chains per Chromosome\n(Hap1 + Hap2 lengths, haploid contigs repeated)', 
                 fontsize=14, fontweight='bold', y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.98])
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()


def main():
    parser = argparse.ArgumentParser(
        description='Calculate general PGA assembly statistics'
    )
    parser.add_argument('-i', '--pseudohaplotypes', type=str, required=True,
                        help='Path to pseudo-pseudohaplotypes TSV file')
    parser.add_argument('-p', '--ploidy_assignments', type=str, required=True,
                        help='Path to pseudo-ploidy assignments TSV file')
    parser.add_argument('-o', '--output', type=str, required=True,
                        help='Output TSV file path for statistics')
    parser.add_argument('--plot_chains', type=str, default=None,
                        help='Output path for chains per chromosome plot')
    parser.add_argument('--plot_lengths', type=str, default=None,
                        help='Output path for chain lengths per chromosome plot')
    
    args = parser.parse_args()
    
    # Parse ploidy assignments to get contig lengths and ploidy-level lengths
    print("Parsing ploidy assignments...", file=sys.stderr)
    contig_lengths, ploidy_lengths = parse_ploidy_assignments(args.ploidy_assignments)
    print(f"Found {len(contig_lengths)} contigs", file=sys.stderr)
    
    # Parse pseudohaplotypes to get chain statistics
    print("Parsing pseudohaplotypes...", file=sys.stderr)
    chains_per_chromosome, chain_lengths_per_chromosome = parse_pseudohaplotypes(
        args.pseudohaplotypes, contig_lengths
    )
    print(f"Found chains for {len(chains_per_chromosome)} chromosomes", file=sys.stderr)
    
    # Calculate N50 for each ploidy level
    print("Calculating N50 statistics...", file=sys.stderr)
    n50_stats = {}
    for ploidy_level in sorted(ploidy_lengths.keys(), key=lambda x: int(x[1:]) if x[1:].isdigit() else 999):
        lengths = ploidy_lengths[ploidy_level]
        n50 = calculate_n50(lengths)
        n50_stats[ploidy_level] = {
            'n50': n50,
            'num_contigs': len(lengths),
            'total_length': sum(lengths)
        }
    
    # Write output TSV
    print(f"Writing statistics to {args.output}...", file=sys.stderr)
    with open(args.output, 'w') as f:
        # Write header
        f.write("Statistic\tValue\n")
        
        # Write N50 statistics for each ploidy level
        for ploidy_level in sorted(n50_stats.keys(), key=lambda x: int(x[1:]) if x[1:].isdigit() else 999):
            stats = n50_stats[ploidy_level]
            f.write(f"N50_{ploidy_level}\t{stats['n50']}\n")
            f.write(f"Num_contigs_{ploidy_level}\t{stats['num_contigs']}\n")
            f.write(f"Total_length_{ploidy_level}\t{stats['total_length']}\n")
        
        # Write chains per chromosome statistics
        f.write("\n# Chains per chromosome statistics\n")
        for chromosome in sorted(chains_per_chromosome.keys()):
            num_chains = chains_per_chromosome[chromosome]
            f.write(f"Num_chains_{chromosome}\t{num_chains}\n")
    
    # Generate plots
    if args.plot_chains:
        print(f"Generating chains per chromosome plot: {args.plot_chains}", file=sys.stderr)
        plot_chains_per_chromosome(chains_per_chromosome, args.plot_chains)
    
    if args.plot_lengths:
        print(f"Generating chain lengths plot: {args.plot_lengths}", file=sys.stderr)
        plot_chain_lengths_per_chromosome(chain_lengths_per_chromosome, args.plot_lengths)
    
    print("Done!", file=sys.stderr)


if __name__ == '__main__':
    main()
