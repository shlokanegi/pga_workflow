#!/usr/bin/env python3
"""
Calculate N50/NG50 statistics from phase_0, phase_1, and unphased FASTA files.

Input: 3 FASTA files (phase_0, phase_1, unphased)
Output: Statistics including N50/NG50 for all contigs, diploid contigs, and total lengths for asm1/asm2
"""

import sys
import argparse
from typing import List, Dict, Set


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


def parse_fasta(fasta_file: str) -> Dict[str, int]:
    """
    Parse a FASTA file and extract contig IDs and their lengths.
    
    Args:
        fasta_file: Path to the FASTA file
    
    Returns:
        Dictionary mapping contig_id to sequence length
    """
    contigs = {}
    current_id = None
    current_seq = []
    
    with open(fasta_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            
            if line.startswith('>'):
                # Save previous contig if exists
                if current_id is not None:
                    contigs[current_id] = len(''.join(current_seq))
                
                # Start new contig
                current_id = line[1:].split()[0]  # Get ID (first word after >)
                current_seq = []
            else:
                # Accumulate sequence
                current_seq.append(line)
        
        # Save last contig
        if current_id is not None:
            contigs[current_id] = len(''.join(current_seq))
    
    return contigs


def get_base_contig_id(contig_id: str) -> str:
    """
    Extract the base contig ID from a contig identifier.
    
    For gFAse contigs, the format is typically:
    - base_id#path_info (e.g., "99#2-4-9-0-P2") -> base_id is "99"
    - gfase_hap_X_YYY -> base_id is the full ID (no base extraction)
    
    Args:
        contig_id: Full contig identifier
    
    Returns:
        Base contig ID (part before '#' if '#' exists, otherwise full ID)
    """
    if '#' in contig_id:
        return contig_id.split('#')[0]
    return contig_id


def parse_fai(fai_file: str, skip_chromosomes: List[str] = []) -> int:
    """
    Parse a .fai file and calculate total reference genome length.
    
    Args:
        fai_file: Path to the .fai file
        skip_chromosomes: List of chromosome names to skip
    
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
                print(f"Skipping chromosome {chromosome} for NG50 calculation", file=sys.stderr)
                continue
            try:
                seq_length = int(fields[1])
                total_length += seq_length
            except ValueError:
                print(f"Warning: Invalid sequence length in .fai file: {fields[1]}", file=sys.stderr)
    
    return total_length


def calculate_statistics(
    phase0_contigs: Dict[str, int],
    phase1_contigs: Dict[str, int],
    unphased_contigs: Dict[str, int],
    reference_length: int = 0
) -> dict:
    """
    Calculate all requested statistics from the three FASTA files.
    
    Args:
        phase0_contigs: Dictionary of contig_id -> length from phase_0 FASTA
        phase1_contigs: Dictionary of contig_id -> length from phase_1 FASTA
        unphased_contigs: Dictionary of contig_id -> length from unphased FASTA
        reference_length: Total reference genome length (for NG50 calculation)
    
    Returns:
        Dictionary with calculated statistics
    """
    stats = {}
    
    # Get all contig IDs (union of all three files)
    all_contig_ids = set(phase0_contigs.keys()) | set(phase1_contigs.keys()) | set(unphased_contigs.keys())
    
    # Get all lengths (from all three files)
    # If a contig appears in multiple files, use the length from the first file found
    # (typically contigs shouldn't overlap between files, but handle it gracefully)
    all_lengths = []
    seen_contigs = set()
    for contig_id in all_contig_ids:
        if contig_id in seen_contigs:
            continue  # Skip if already added
        if contig_id in phase0_contigs:
            all_lengths.append(phase0_contigs[contig_id])
            seen_contigs.add(contig_id)
        elif contig_id in phase1_contigs:
            all_lengths.append(phase1_contigs[contig_id])
            seen_contigs.add(contig_id)
        elif contig_id in unphased_contigs:
            all_lengths.append(unphased_contigs[contig_id])
            seen_contigs.add(contig_id)
    
    stats['n50_all'] = calculate_n50(all_lengths)
    if reference_length > 0:
        stats['ng50_all'] = calculate_ng50(all_lengths, reference_length)
    else:
        stats['ng50_all'] = 0
    stats['total_length_all'] = sum(all_lengths)
    stats['num_contigs_all'] = len(all_lengths)
    
    # Get diploid contigs: ALL contigs in phase_0 and phase_1 are diploid
    # If a contig appears in both phase_0 and phase_1, count it only once (use phase_0 length)
    diploid_contig_ids = set(phase0_contigs.keys()) | set(phase1_contigs.keys())
    diploid_lengths = []
    for contig_id in diploid_contig_ids:
        # Prefer phase_0 length if available, otherwise use phase_1
        if contig_id in phase0_contigs:
            diploid_lengths.append(phase0_contigs[contig_id])
        elif contig_id in phase1_contigs:
            diploid_lengths.append(phase1_contigs[contig_id])
    
    stats['n50_diploid'] = calculate_n50(diploid_lengths)
    if reference_length > 0:
        stats['ng50_diploid'] = calculate_ng50(diploid_lengths, reference_length)
    else:
        stats['ng50_diploid'] = 0
    stats['total_length_diploid'] = sum(diploid_lengths)
    stats['num_contigs_diploid'] = len(diploid_lengths)
    
    # Calculate asm1 total length (phase0 + unphased)
    # If a contig appears in both phase0 and unphased, count it only once (use phase0 length)
    asm1_contig_ids = set(phase0_contigs.keys()) | set(unphased_contigs.keys())
    asm1_length = 0
    for contig_id in asm1_contig_ids:
        if contig_id in phase0_contigs:
            asm1_length += phase0_contigs[contig_id]
        elif contig_id in unphased_contigs:
            asm1_length += unphased_contigs[contig_id]
    stats['total_length_asm1'] = asm1_length
    
    # Calculate asm2 total length (phase1 + unphased)
    # If a contig appears in both phase1 and unphased, count it only once (use phase1 length)
    asm2_contig_ids = set(phase1_contigs.keys()) | set(unphased_contigs.keys())
    asm2_length = 0
    for contig_id in asm2_contig_ids:
        if contig_id in phase1_contigs:
            asm2_length += phase1_contigs[contig_id]
        elif contig_id in unphased_contigs:
            asm2_length += unphased_contigs[contig_id]
    stats['total_length_asm2'] = asm2_length
    
    return stats


def main():
    parser = argparse.ArgumentParser(
        description='Calculate N50/NG50 statistics from phase_0, phase_1, and unphased FASTA files'
    )
    parser.add_argument('--phase0', type=str, required=True, help='Path to phase_0 FASTA file')
    parser.add_argument('--phase1', type=str, required=True, help='Path to phase_1 FASTA file')
    parser.add_argument('--unphased', type=str, required=True, help='Path to unphased FASTA file')
    parser.add_argument('--fai', type=str, default=None, help='Path to reference genome .fai file (for NG50 calculation)')
    parser.add_argument('--skip_chromosomes', type=str, default='', help='Comma-separated list of chromosomes to skip for NG50 calculation')
    parser.add_argument('-o', '--output', type=str, default=None, help='Output TSV file path (default: stdout)')
    
    args = parser.parse_args()
    
    # Parse FASTA files
    print("Parsing phase_0 FASTA file...", file=sys.stderr)
    phase0_contigs = parse_fasta(args.phase0)
    print(f"Found {len(phase0_contigs)} contigs in phase_0", file=sys.stderr)
    if phase0_contigs:
        sample_ids = list(phase0_contigs.keys())[:5]
        print(f"  Sample phase_0 contig IDs: {sample_ids}", file=sys.stderr)
    
    print("Parsing phase_1 FASTA file...", file=sys.stderr)
    phase1_contigs = parse_fasta(args.phase1)
    print(f"Found {len(phase1_contigs)} contigs in phase_1", file=sys.stderr)
    if phase1_contigs:
        sample_ids = list(phase1_contigs.keys())[:5]
        print(f"  Sample phase_1 contig IDs: {sample_ids}", file=sys.stderr)
    
    print("Parsing unphased FASTA file...", file=sys.stderr)
    unphased_contigs = parse_fasta(args.unphased)
    print(f"Found {len(unphased_contigs)} contigs in unphased", file=sys.stderr)
    
    # All contigs in phase_0 and phase_1 are diploid
    phase0_ids = set(phase0_contigs.keys())
    phase1_ids = set(phase1_contigs.keys())
    exact_overlap = phase0_ids & phase1_ids
    total_diploid = len(phase0_ids | phase1_ids)
    print(f"Total diploid contigs (all contigs in phase_0 and phase_1): {total_diploid}", file=sys.stderr)
    print(f"  Contigs in phase_0 only: {len(phase0_ids - phase1_ids)}", file=sys.stderr)
    print(f"  Contigs in phase_1 only: {len(phase1_ids - phase0_ids)}", file=sys.stderr)
    print(f"  Contigs in both phase_0 and phase_1: {len(exact_overlap)}", file=sys.stderr)
    
    if not phase0_contigs and not phase1_contigs and not unphased_contigs:
        print("Error: No contigs found in any input file.", file=sys.stderr)
        sys.exit(1)
    
    # Parse reference genome length if provided
    reference_length = 0
    if args.fai:
        skip_chromosomes = [c.strip() for c in args.skip_chromosomes.split(',') if c.strip()] if args.skip_chromosomes else []
        reference_length = parse_fai(args.fai, skip_chromosomes)
        if reference_length == 0:
            print("Warning: Could not parse reference genome length from .fai file. NG50 will be 0.", file=sys.stderr)
        else:
            print(f"Reference genome length (excluding skipped chromosomes): {reference_length:,} bp", file=sys.stderr)
    
    # Calculate statistics
    stats = calculate_statistics(phase0_contigs, phase1_contigs, unphased_contigs, reference_length)
    
    # Prepare output
    output_lines = [
        f"Num_contigs_all\t{stats['num_contigs_all']}",
        f"Num_contigs_diploid\t{stats['num_contigs_diploid']}",
        f"Total_length_all\t{stats['total_length_all']}",
        f"Total_length_diploid\t{stats['total_length_diploid']}",
        f"Total_length_asm1\t{stats['total_length_asm1']}",
        f"Total_length_asm2\t{stats['total_length_asm2']}",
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
        print(f"Statistics written to {args.output}", file=sys.stderr)
    else:
        print(output_text, end='')


if __name__ == '__main__':
    main()
