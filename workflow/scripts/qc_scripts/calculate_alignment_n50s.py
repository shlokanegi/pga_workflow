#!/usr/bin/env python3
"""
Analyze PAF alignment file for Shasta assembly aligned to HG002 diploid reference.
Calculates reference-based statistics with overlap resolution.

Statistics calculated:
1. Total assembled bases on reference (unique covered bases, overlaps resolved)
2. Total assembled bases on assembly (raw assembly size, no overlap resolution)
3. Aligned NG50 for MAT and PAT (based on reference-aligned lengths and reference genome size)

Logic:
- Diploid contigs (MAPQ > 0): align uniquely to either MAT or PAT
- Haploid contigs (MAPQ = 0): align to both MAT and PAT, counted in both calculations
- Censat regions are trimmed from alignments (not discarded entirely)
- Reference sizes can be supplied via FAI index for consistency across assemblies
"""

import sys
import argparse
from collections import defaultdict

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    MATPLOTLIB_AVAILABLE = True
except ImportError:
    MATPLOTLIB_AVAILABLE = False
    print("Warning: matplotlib not available. NGx plots will not be generated.", file=sys.stderr)


def merge_intervals(intervals):
    """
    Merge overlapping intervals and return total unique coverage.

    Args:
        intervals: list of (start, end) tuples

    Returns:
        total_unique_length: total unique bases covered
        merged_intervals: list of merged (start, end) tuples
    """
    if not intervals:
        return 0, []

    sorted_intervals = sorted(intervals)    # [(0,100), (75,1000), (500, 5000)]
    merged = [sorted_intervals[0]]          # [(0,100)]

    for current in sorted_intervals[1:]:    # range [(75,1000), (500, 5000)]
        last = merged[-1]                   # (0,100)
        if current[0] <= last[1]:
            merged[-1] = (last[0], max(last[1], current[1]))    # (0, 1000)
        else:
            merged.append(current)

    total_length = sum(end - start for start, end in merged)
    return total_length, merged


def parse_fai(fai_file, exclude_chroms=None):
    """
    Parse a FASTA index (.fai) file to get chromosome names and lengths.

    Args:
        fai_file: path to .fai file
        exclude_chroms: set of chromosome names to exclude

    Returns:
        mat_ref_lengths: dict of chrom -> length for MAT chromosomes
        pat_ref_lengths: dict of chrom -> length for PAT chromosomes
    """
    if exclude_chroms is None:
        exclude_chroms = set()

    def is_excluded(name):
        if name in exclude_chroms:
            return True
        for prefix in exclude_chroms:
            if name.startswith(prefix + '_') or name.startswith(prefix + '.'):  # For egs: to match chr1_MATERNAL or chr1.MATERNAL
                return True
        return False

    mat_ref_lengths = {}
    pat_ref_lengths = {}

    with open(fai_file, 'r') as f:
        for line in f:
            fields = line.strip().split('\t')
            if len(fields) < 2:
                continue

            chrom = fields[0]
            length = int(fields[1])

            if is_excluded(chrom):
                continue

            chrom_lower = chrom.lower()
            is_mat = 'mat' in chrom_lower or chrom.endswith('.1') or '_mat' in chrom_lower
            is_pat = 'pat' in chrom_lower or chrom.endswith('.2') or '_pat' in chrom_lower

            if is_mat:
                mat_ref_lengths[chrom] = length     # {chr1_MATERNAL: length, chr2_MATERNAL: length, ....}
            elif is_pat:
                pat_ref_lengths[chrom] = length

    return mat_ref_lengths, pat_ref_lengths


def parse_censat_bed(bed_file):
    """
    Parse censat BED file and return excluded regions per chromosome.
    Regions are merged per chromosome to handle overlapping annotations.

    Args:
        bed_file: path to BED file with censat regions

    Returns:
        censat_regions: dict of chrom -> [(start, end), ...] (sorted and merged)
    """
    censat_regions_raw = defaultdict(list)

    if not bed_file:
        return defaultdict(list)

    try:
        with open(bed_file, 'r') as f:
            for line in f:
                if line.startswith('#') or line.startswith('track') or line.strip() == '':
                    continue

                fields = line.strip().split('\t')
                if len(fields) < 3:
                    continue

                chrom = fields[0]
                start = int(fields[1])
                end = int(fields[2])

                censat_regions_raw[chrom].append((start, end))

        # Merge overlapping censat regions per chromosome for efficient lookup
        censat_regions = defaultdict(list)
        total_bases = 0
        for chrom, intervals in censat_regions_raw.items():
            merged_len, merged = merge_intervals(intervals)
            censat_regions[chrom] = merged
            total_bases += merged_len

        print(f"Loaded censat regions from: {bed_file}", file=sys.stderr)
        print(f"  Chromosomes with censat regions: {len(censat_regions)}", file=sys.stderr)
        print(f"  Total censat bases (merged): {total_bases:,} bp", file=sys.stderr)

    except Exception as e:
        print(f"Warning: Could not parse censat BED file: {e}", file=sys.stderr)
        return defaultdict(list)

    return censat_regions


def subtract_intervals(aln_start, aln_end, censat_intervals):
    """
    Subtract censat intervals from an alignment interval.
    Returns the remaining non-censat sub-intervals.

    Args:
        aln_start: alignment start position
        aln_end: alignment end position
        censat_intervals: sorted, merged list of (start, end) censat regions for the chromosome

    Returns:
        remaining: list of (start, end) tuples after censat subtraction
        bases_trimmed: number of bases removed due to censat overlap
    """
    remaining = [(aln_start, aln_end)]
    bases_trimmed = 0

    for cs, ce in censat_intervals:
        if cs >= aln_end:
            break
        if ce <= aln_start:
            continue

        new_remaining = []
        for rs, re in remaining:
            if ce <= rs or cs >= re:
                new_remaining.append((rs, re))
            else:
                overlap_start = max(rs, cs)
                overlap_end = min(re, ce)
                bases_trimmed += overlap_end - overlap_start

                if rs < cs:
                    new_remaining.append((rs, cs))
                if re > ce:
                    new_remaining.append((ce, re))
        remaining = new_remaining

        if not remaining:
            break

    return remaining, bases_trimmed


def parse_paf(paf_file, exclude_chroms=None, censat_regions=None):
    """
    Parse PAF file and extract alignment information.
    Alignments overlapping censat regions are trimmed, not discarded.

    Args:
        paf_file: path to PAF file
        exclude_chroms: set of chromosome names to exclude
        censat_regions: dict of chrom -> [(start, end)] for censat trimming

    Returns:
        contig_lengths: dict of contig_name -> length
        mat_data: dict with reference info and alignments
        pat_data: dict with reference info and alignments
        excluded_stats: dict with exclusion statistics
    """
    contig_lengths = {}

    mat_contig_alignments = defaultdict(list)
    pat_contig_alignments = defaultdict(list)

    # These are populated from PAF and used as fallback if no FAI is provided
    mat_ref_lengths_from_paf = {}
    pat_ref_lengths_from_paf = {}

    if exclude_chroms is None:
        exclude_chroms = set()

    if censat_regions is None:
        censat_regions = {}

    def is_excluded_chrom(chrom_name):
        """Check if chromosome should be excluded using prefix matching.
        e.g., 'chrX' in exclude_chroms matches 'chrX_MATERNAL', 'chrX_PATERNAL', etc."""
        if chrom_name in exclude_chroms:
            return True
        for prefix in exclude_chroms:
            if chrom_name.startswith(prefix + '_') or chrom_name.startswith(prefix + '.'):
                return True
        return False

    excluded_chrom_count = 0
    trimmed_count = 0
    fully_trimmed_count = 0
    total_bases_trimmed = 0
    total_alignments = 0

    with open(paf_file, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue

            fields = line.strip().split('\t')
            if len(fields) < 12:
                continue

            total_alignments += 1

            query_name = fields[0]
            query_length = int(fields[1])
            query_start = int(fields[2])
            query_end = int(fields[3])
            strand = fields[4]
            target_name = fields[5]
            target_length = int(fields[6])
            target_start = int(fields[7])
            target_end = int(fields[8])
            num_matches = int(fields[9])
            align_block_length = int(fields[10])
            mapq = int(fields[11])

            if is_excluded_chrom(target_name):
                excluded_chrom_count += 1
                continue

            contig_lengths[query_name] = max(contig_lengths.get(query_name, 0), query_length)

            target_lower = target_name.lower()
            is_mat = 'mat' in target_lower or target_name.endswith('.1') or '_mat' in target_lower
            is_pat = 'pat' in target_lower or target_name.endswith('.2') or '_pat' in target_lower

            if not is_mat and not is_pat:
                print(f"Warning: Could not determine haplotype for target: {target_name}", file=sys.stderr)
                continue

            # Trim alignment by censat regions
            if target_name in censat_regions:
                trimmed_intervals, bases_removed = subtract_intervals(
                    target_start, target_end, censat_regions[target_name]
                )
                total_bases_trimmed += bases_removed

                if not trimmed_intervals:
                    fully_trimmed_count += 1
                    # Still record ref length from PAF even for fully trimmed alignments
                    if is_mat:
                        mat_ref_lengths_from_paf[target_name] = max(
                            mat_ref_lengths_from_paf.get(target_name, 0), target_length)
                    elif is_pat:
                        pat_ref_lengths_from_paf[target_name] = max(
                            pat_ref_lengths_from_paf.get(target_name, 0), target_length)
                    continue
                elif bases_removed > 0:
                    trimmed_count += 1
            else:
                trimmed_intervals = [(target_start, target_end)]

            trimmed_ref_length = sum(e - s for s, e in trimmed_intervals)

            if is_mat:
                mat_ref_lengths_from_paf[target_name] = max(
                    mat_ref_lengths_from_paf.get(target_name, 0), target_length)
                mat_contig_alignments[query_name].append({
                    'target_name': target_name,
                    'target_start': target_start,
                    'target_end': target_end,
                    'target_length': target_length,
                    'query_start': query_start,
                    'query_end': query_end,
                    'mapq': mapq,
                    'align_length': align_block_length,
                    'num_matches': num_matches,
                    'ref_aligned_length': trimmed_ref_length,
                    'trimmed_intervals': trimmed_intervals
                })
            elif is_pat:
                pat_ref_lengths_from_paf[target_name] = max(
                    pat_ref_lengths_from_paf.get(target_name, 0), target_length)
                pat_contig_alignments[query_name].append({
                    'target_name': target_name,
                    'target_start': target_start,
                    'target_end': target_end,
                    'target_length': target_length,
                    'query_start': query_start,
                    'query_end': query_end,
                    'mapq': mapq,
                    'align_length': align_block_length,
                    'num_matches': num_matches,
                    'ref_aligned_length': trimmed_ref_length,
                    'trimmed_intervals': trimmed_intervals
                })

    kept_alignments = total_alignments - excluded_chrom_count - fully_trimmed_count
    excluded_stats = {
        'total_alignments': total_alignments,
        'excluded_chrom': excluded_chrom_count,
        'fully_in_censat': fully_trimmed_count,
        'partially_trimmed': trimmed_count,
        'total_bases_trimmed': total_bases_trimmed,
        'kept_alignments': kept_alignments
    }

    if excluded_chrom_count > 0:
        print(f"Excluded {excluded_chrom_count:,} alignments to excluded chromosomes", file=sys.stderr)
    print(f"Censat trimming:", file=sys.stderr)
    print(f"  Alignments fully within censat (removed): {fully_trimmed_count:,}", file=sys.stderr)
    print(f"  Alignments partially trimmed: {trimmed_count:,}", file=sys.stderr)
    print(f"  Total bases trimmed: {total_bases_trimmed:,}", file=sys.stderr)
    print(f"Kept {kept_alignments:,} / {total_alignments:,} alignments ({100*kept_alignments/total_alignments:.1f}%)", file=sys.stderr)

    mat_data = {
        'ref_lengths_from_paf': mat_ref_lengths_from_paf,
        'contig_alignments': mat_contig_alignments
    }

    pat_data = {
        'ref_lengths_from_paf': pat_ref_lengths_from_paf,
        'contig_alignments': pat_contig_alignments
    }

    return contig_lengths, mat_data, pat_data, excluded_stats


def _pick_best_alignment(alignments):
    """
    Select the single best alignment from a list.
    Criteria: highest MAPQ first, then longest ref_aligned_length as tiebreaker.

    Args:
        alignments: list of alignment dicts (from parse_paf contig_alignments)

    Returns:
        best alignment dict, or None if list is empty
    """
    if not alignments:
        return None
    return max(alignments, key=lambda a: (a['mapq'], a['ref_aligned_length']))


def select_best_alignments(contig_lengths, mat_contig_alignments, pat_contig_alignments, mapq_threshold):
    """
    For each contig, select the single best alignment per haplotype,
    classify the contig, and build filtered reference intervals.

    Args:
        contig_lengths: dict of contig_name -> length
        mat_contig_alignments: dict of contig_name -> [alignment_dicts] for MAT
        pat_contig_alignments: dict of contig_name -> [alignment_dicts] for PAT
        mapq_threshold: MAPQ threshold for diploid classification

    Returns:
        dict with keys:
            mat_ref_intervals, pat_ref_intervals,
            mat_contig_ref_lengths, pat_contig_ref_lengths,
            mat_contig_raw_lengths, pat_contig_raw_lengths,
            classification_counts, per_contig_details
    """
    mat_ref_intervals = defaultdict(list)
    pat_ref_intervals = defaultdict(list)

    mat_contig_ref_lengths = []
    pat_contig_ref_lengths = []
    mat_contig_raw_lengths = []
    pat_contig_raw_lengths = []

    diploid_mat_count = 0
    diploid_pat_count = 0
    haploid_count = 0
    unaligned_count = 0

    per_contig_details = []

    for contig_name, contig_length in contig_lengths.items():
        mat_alns = mat_contig_alignments.get(contig_name, [])
        pat_alns = pat_contig_alignments.get(contig_name, [])

        best_mat = _pick_best_alignment(mat_alns)
        best_pat = _pick_best_alignment(pat_alns)

        mat_mapq = best_mat['mapq'] if best_mat else -1
        pat_mapq = best_pat['mapq'] if best_pat else -1
        mat_ref_len = best_mat['ref_aligned_length'] if best_mat else 0
        pat_ref_len = best_pat['ref_aligned_length'] if best_pat else 0

        # Classification logic (same branching as original)
        keep_mat = False
        keep_pat = False
        classification = 'unaligned'

        if mat_mapq >= mapq_threshold and pat_mapq < mapq_threshold:
            keep_mat = True
            classification = 'diploid_mat'
            diploid_mat_count += 1
        elif pat_mapq >= mapq_threshold and mat_mapq < mapq_threshold:
            keep_pat = True
            classification = 'diploid_pat'
            diploid_pat_count += 1
        elif mat_mapq == 0 and pat_mapq == 0:
            keep_mat = True
            keep_pat = True
            classification = 'haploid'
            haploid_count += 1
        elif mat_mapq < 0 and pat_mapq < 0:
            classification = 'unaligned'
            unaligned_count += 1
        else:
            # Both have some alignment; pick by MAPQ, tie = haploid
            if mat_mapq > pat_mapq:
                keep_mat = True
                classification = 'diploid_mat'
                diploid_mat_count += 1
            elif pat_mapq > mat_mapq:
                keep_pat = True
                classification = 'diploid_pat'
                diploid_pat_count += 1
            else:
                keep_mat = True
                keep_pat = True
                classification = 'haploid'
                haploid_count += 1

        # Build filtered ref_intervals and collect lengths
        if keep_mat and best_mat:
            for s, e in best_mat['trimmed_intervals']:
                mat_ref_intervals[best_mat['target_name']].append((s, e))
            mat_contig_ref_lengths.append(mat_ref_len)
            mat_contig_raw_lengths.append(contig_length)

        if keep_pat and best_pat:
            for s, e in best_pat['trimmed_intervals']:
                pat_ref_intervals[best_pat['target_name']].append((s, e))
            pat_contig_ref_lengths.append(pat_ref_len)
            pat_contig_raw_lengths.append(contig_length)

        # Build detail record for sanity-check output
        kept_haps = []
        if keep_mat:
            kept_haps.append('MAT')
        if keep_pat:
            kept_haps.append('PAT')

        per_contig_details.append({
            'contig_name': contig_name,
            'contig_length': contig_length,
            'classification': classification,
            'kept_haplotypes': ','.join(kept_haps) if kept_haps else 'NONE',
            'num_mat_alignments': len(mat_alns),
            'best_mat_target': best_mat['target_name'] if best_mat else 'NA',
            'best_mat_mapq': mat_mapq,
            'best_mat_ref_aligned_length': mat_ref_len,
            'best_mat_target_start': best_mat['target_start'] if best_mat else 'NA',
            'best_mat_target_end': best_mat['target_end'] if best_mat else 'NA',
            'num_pat_alignments': len(pat_alns),
            'best_pat_target': best_pat['target_name'] if best_pat else 'NA',
            'best_pat_mapq': pat_mapq,
            'best_pat_ref_aligned_length': pat_ref_len,
            'best_pat_target_start': best_pat['target_start'] if best_pat else 'NA',
            'best_pat_target_end': best_pat['target_end'] if best_pat else 'NA',
        })

    # Sort details by contig name for reproducibility
    per_contig_details.sort(key=lambda d: d['contig_name'])

    return {
        'mat_ref_intervals': mat_ref_intervals,
        'pat_ref_intervals': pat_ref_intervals,
        'mat_contig_ref_lengths': mat_contig_ref_lengths,
        'pat_contig_ref_lengths': pat_contig_ref_lengths,
        'mat_contig_raw_lengths': mat_contig_raw_lengths,
        'pat_contig_raw_lengths': pat_contig_raw_lengths,
        'classification_counts': {
            'diploid_mat': diploid_mat_count,
            'diploid_pat': diploid_pat_count,
            'haploid': haploid_count,
            'unaligned': unaligned_count,
        },
        'per_contig_details': per_contig_details,
    }


def write_contig_details_tsv(per_contig_details, output_path):
    """
    Write per-contig best alignment details to a TSV file for sanity checking.
    """
    header_fields = [
        'contig_name', 'contig_length', 'classification', 'kept_haplotypes',
        'num_mat_alignments', 'best_mat_target', 'best_mat_mapq',
        'best_mat_ref_aligned_length', 'best_mat_target_start', 'best_mat_target_end',
        'num_pat_alignments', 'best_pat_target', 'best_pat_mapq',
        'best_pat_ref_aligned_length', 'best_pat_target_start', 'best_pat_target_end',
    ]

    with open(output_path, 'w') as out:
        out.write('\t'.join(header_fields) + '\n')
        for detail in per_contig_details:
            row = [str(detail[f]) for f in header_fields]
            out.write('\t'.join(row) + '\n')


def compute_uncovered_intervals(covered_intervals, chrom_length):
    """
    Given merged covered intervals on a chromosome, return the uncovered gaps.

    Args:
        covered_intervals: sorted, merged list of (start, end) tuples
        chrom_length: total chromosome length

    Returns:
        uncovered: list of (start, end) tuples for uncovered regions
    """
    uncovered = []
    prev_end = 0
    for start, end in covered_intervals:
        if start > prev_end:
            uncovered.append((prev_end, start))
        prev_end = max(prev_end, end)
    if prev_end < chrom_length:
        uncovered.append((prev_end, chrom_length))
    return uncovered


def calculate_ng50(contig_ref_lengths, reference_size):
    """
    Calculate NG50 based on reference genome size.
    """
    if not contig_ref_lengths or reference_size == 0:
        return 0

    sorted_lengths = sorted(contig_ref_lengths, reverse=True)
    target = reference_size / 2

    cumsum = 0
    for length in sorted_lengths:
        cumsum += length
        if cumsum >= target:
            return length

    return sorted_lengths[-1] if sorted_lengths else 0


def calculate_n50(contig_lengths):
    """
    Calculate traditional N50 based on total assembly size.
    """
    if not contig_lengths:
        return 0

    sorted_lengths = sorted(contig_lengths, reverse=True)
    total_length = sum(sorted_lengths)
    target = total_length / 2

    cumsum = 0
    for length in sorted_lengths:
        cumsum += length
        if cumsum >= target:
            return length

    return sorted_lengths[-1] if sorted_lengths else 0


def plot_per_chrom_coverage(per_chrom_data, output_path):
    """
    Generate a grouped bar chart of per-chromosome coverage, MAT vs PAT side by side.

    Args:
        per_chrom_data: list of dicts with keys: haplotype, chrom, coverage_pct, uncovered_bases
        output_path: path for the output PNG
    """
    if not MATPLOTLIB_AVAILABLE:
        return None

    import re

    mat_by_chrom = {}
    pat_by_chrom = {}
    for d in per_chrom_data:
        base = re.sub(r'[._](MATERNAL|PATERNAL|MAT|PAT|1|2)$', '', d['chrom'], flags=re.IGNORECASE)
        if not base:
            base = d['chrom']
        if d['haplotype'] == 'MAT':
            mat_by_chrom[base] = d
        else:
            pat_by_chrom[base] = d

    def chrom_sort_key(name):
        num = name.replace('chr', '')
        try:
            return int(num)
        except ValueError:
            return 99

    labels = sorted(set(mat_by_chrom.keys()) | set(pat_by_chrom.keys()), key=chrom_sort_key)

    mat_vals = [mat_by_chrom[c]['coverage_pct'] if c in mat_by_chrom else 0 for c in labels]
    pat_vals = [pat_by_chrom[c]['coverage_pct'] if c in pat_by_chrom else 0 for c in labels]
    mat_uncov = [mat_by_chrom[c]['uncovered_bases'] if c in mat_by_chrom else 0 for c in labels]
    pat_uncov = [pat_by_chrom[c]['uncovered_bases'] if c in pat_by_chrom else 0 for c in labels]

    import numpy as np
    x = np.arange(len(labels))
    width = 0.35

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(16, 10), height_ratios=[2, 1])

    bars_mat = ax1.bar(x - width/2, mat_vals, width, label='MAT', color='#2E86AB', alpha=0.85)
    bars_pat = ax1.bar(x + width/2, pat_vals, width, label='PAT', color='#F18F01', alpha=0.85)

    ax1.set_ylabel('Coverage (%)', fontsize=12, fontweight='bold')
    ax1.set_title('Per-Chromosome Reference Coverage: MAT vs PAT', fontsize=14, fontweight='bold')
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, rotation=45, ha='right', fontsize=10)
    ax1.legend(fontsize=11, loc='lower left')
    ax1.grid(True, axis='y', alpha=0.3, linestyle=':')

    from matplotlib.ticker import MultipleLocator

    y_min = min(min(mat_vals), min(pat_vals))
    y_bottom = np.floor(y_min * 2) / 2  # round down to nearest 0.5%
    ax1.set_ylim(max(0, y_bottom - 0.5), 100)
    ax1.yaxis.set_major_locator(MultipleLocator(0.5))

    for i in range(len(labels)):
        diff = abs(mat_vals[i] - pat_vals[i])
        if diff > 0.5:
            worse_val = min(mat_vals[i], pat_vals[i])
            ax1.annotate(f'{diff:.1f}%',
                         xy=(x[i], worse_val), xytext=(0, -15),
                         textcoords='offset points', ha='center', fontsize=8,
                         color='red', fontweight='bold')

    mat_uncov_mb = [u / 1_000_000 for u in mat_uncov]
    pat_uncov_mb = [u / 1_000_000 for u in pat_uncov]

    bars_mat2 = ax2.bar(x - width/2, mat_uncov_mb, width, label='MAT uncovered', color='#2E86AB', alpha=0.85)
    bars_pat2 = ax2.bar(x + width/2, pat_uncov_mb, width, label='PAT uncovered', color='#F18F01', alpha=0.85)

    for bar, val in list(zip(bars_mat2, mat_uncov_mb)) + list(zip(bars_pat2, pat_uncov_mb)):
        if val >= 0.05:
            ax2.text(bar.get_x() + bar.get_width() / 2, bar.get_height(),
                     f'{val:.1f}', ha='center', va='bottom', fontsize=7, fontweight='bold')

    ax2.set_ylabel('Uncovered (Mb)', fontsize=12, fontweight='bold')
    ax2.set_xlabel('Chromosome', fontsize=12, fontweight='bold')
    ax2.set_title('Uncovered Euchromatic Bases per Chromosome', fontsize=12, fontweight='bold')
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, rotation=45, ha='right', fontsize=10)
    ax2.legend(fontsize=11, loc='upper right')
    ax2.grid(True, axis='y', alpha=0.3, linestyle=':')

    y2_max = max(max(mat_uncov_mb), max(pat_uncov_mb))
    ax2.set_ylim(0, np.ceil(y2_max))
    ax2.yaxis.set_major_locator(MultipleLocator(1))

    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()

    return output_path


def plot_ngx(contig_ref_lengths, reference_size, ng50, output_prefix, haplotype, censat_excluded=0):
    """
    Generate NGx plot showing assembled reference coverage % vs reference-aligned lengths.
    """
    if not MATPLOTLIB_AVAILABLE or not contig_ref_lengths:
        return None

    sorted_lengths = sorted(contig_ref_lengths, reverse=True)

    cumulative_coverage = []
    cumsum = 0
    for length in sorted_lengths:
        cumsum += length
        coverage_pct = (cumsum / reference_size) * 100
        cumulative_coverage.append(coverage_pct)

    fig, ax = plt.subplots(figsize=(10, 6))

    ax.plot(cumulative_coverage, sorted_lengths, linewidth=2, color='#2E86AB', label='NGx curve')
    ax.axvline(x=50, color='#A23B72', linestyle='--', linewidth=1.5, label='NG50 threshold')

    ng50_idx = None
    max_coverage = cumulative_coverage[-1] if cumulative_coverage else 0

    for i, cov in enumerate(cumulative_coverage):
        if cov >= 50:
            ng50_idx = i
            break

    if ng50_idx is None and cumulative_coverage:
        ng50_idx = len(cumulative_coverage) - 1

    if ng50_idx is not None:
        ax.plot(cumulative_coverage[ng50_idx], sorted_lengths[ng50_idx],
                'o', markersize=10, color='#F18F01', label=f'NG50 = {ng50:,} bp')

    subtitle_parts = []
    if max_coverage < 50:
        subtitle_parts.append(f'Assembly coverage = {max_coverage:.1f}% (< 50% threshold)')

    if censat_excluded > 0:
        censat_mb = censat_excluded / 1_000_000
        subtitle_parts.append(f'Censat regions excluded from ref size: {censat_mb:.1f} Mb')

    ax.set_xlabel('Assembled Reference Coverage (%)', fontsize=12, fontweight='bold')
    ax.set_ylabel('Reference-Aligned Contig Length (bp)', fontsize=12, fontweight='bold')

    main_title = f'NGx Plot - {haplotype} Haplotype'
    if subtitle_parts:
        subtitle = ' | '.join(subtitle_parts)
        ax.set_title(f'{main_title}\n{subtitle}', fontsize=14, fontweight='bold')
    else:
        ax.set_title(main_title, fontsize=14, fontweight='bold')
    ax.grid(True, alpha=0.3, linestyle=':', linewidth=0.5)
    ax.legend(loc='upper right', fontsize=10, framealpha=0.9)
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, p: f'{int(x):,}'))
    ax.set_xlim(0, 100)
    ax.set_ylim(bottom=0)
    plt.tight_layout()

    plot_filename = f"{output_prefix}_{haplotype}_NGx.png"
    plt.savefig(plot_filename, dpi=300, bbox_inches='tight')
    plt.close()

    return plot_filename


def main():
    parser = argparse.ArgumentParser(
        description='Calculate reference-based assembly statistics from PAF alignment to diploid reference'
    )
    parser.add_argument('paf_file', help='Input PAF alignment file')
    parser.add_argument('-o', '--output', default='assembly_stats.tsv',
                        help='Output TSV file (default: assembly_stats.tsv)')
    parser.add_argument('-m', '--mapq-threshold', type=int, default=1,
                        help='MAPQ threshold for diploid contigs (default: 1)')
    parser.add_argument('--no-plots', action='store_true',
                        help='Disable NGx plot generation')
    parser.add_argument('--censat-bed', type=str, default=None,
                        help='BED file with centromere/satellite regions to trim from alignments and exclude from reference size')
    parser.add_argument('--exclude-chroms', type=str, default=None,
                        help='Comma-separated list of chromosomes to exclude (e.g., "chrX,chrY,chrM")')
    parser.add_argument('--reference-fai', type=str, default=None,
                        help='Reference FASTA index (.fai) file for consistent reference sizes across assemblies. '
                             'If not provided, reference sizes are inferred from PAF target lengths.')
    parser.add_argument('--per-chrom-stats', type=str, default=None,
                        help='Output TSV with per-chromosome coverage statistics')
    parser.add_argument('--uncovered-bed', type=str, default=None,
                        help='Output prefix for BED files of uncovered reference regions. '
                             'Generates {prefix}_MAT.bed and {prefix}_PAT.bed')
    parser.add_argument('--contig-details', type=str, default=None,
                        help='Output TSV with per-contig best alignment details for sanity checking')

    args = parser.parse_args()

    # Parse excluded chromosomes
    exclude_chroms = set()
    if args.exclude_chroms:
        exclude_chroms = set(chrom.strip() for chrom in args.exclude_chroms.split(','))
        print(f"Excluding chromosomes: {', '.join(sorted(exclude_chroms))}", file=sys.stderr)

    # Parse reference FAI if provided
    fai_mat_ref_lengths = None
    fai_pat_ref_lengths = None
    if args.reference_fai:
        # Validate that the file looks like a .fai index (not a FASTA file)
        fai_path = args.reference_fai
        if not fai_path.endswith(('.fai')):
            print(f"Error: --reference-fai expects a .fai index file.", file=sys.stderr)
            print(f"  Generate it with: samtools faidx reference.fasta", file=sys.stderr)
            sys.exit(1)

        print(f"Loading reference sizes from FAI: {fai_path}", file=sys.stderr)
        fai_mat_ref_lengths, fai_pat_ref_lengths = parse_fai(fai_path, exclude_chroms)
        print(f"  MAT chromosomes from FAI: {len(fai_mat_ref_lengths)}", file=sys.stderr)
        print(f"  PAT chromosomes from FAI: {len(fai_pat_ref_lengths)}", file=sys.stderr)
        print(f"  MAT total size from FAI: {sum(fai_mat_ref_lengths.values()):,} bp", file=sys.stderr)
        print(f"  PAT total size from FAI: {sum(fai_pat_ref_lengths.values()):,} bp", file=sys.stderr)

        if len(fai_mat_ref_lengths) == 0 and len(fai_pat_ref_lengths) == 0:
            print(f"Error: No MAT or PAT chromosomes found in FAI file.", file=sys.stderr)
            print(f"  Check that chromosome names contain 'MAT'/'PAT' or end in '.1'/'.2'", file=sys.stderr)
            print(f"  First few lines of FAI file:", file=sys.stderr)
            with open(fai_path, 'r') as f:
                for i, line in enumerate(f):
                    if i >= 5:
                        break
                    print(f"    {line.strip()}", file=sys.stderr)
            sys.exit(1)

    # Parse censat BED file
    censat_regions = parse_censat_bed(args.censat_bed)

    # Parse PAF file
    print(f"Parsing PAF file: {args.paf_file}", file=sys.stderr)
    contig_lengths, mat_data, pat_data, excluded_stats = parse_paf(args.paf_file, exclude_chroms, censat_regions)

    # Calculate total assembled bases (raw assembly size)
    total_assembly_bases = sum(contig_lengths.values())
    total_contigs = len(contig_lengths)

    print(f"Total contigs: {total_contigs}", file=sys.stderr)
    print(f"Total assembled bases (raw): {total_assembly_bases:,}", file=sys.stderr)

    # Select best alignments per contig and classify
    print(f"\nSelecting best alignments per contig...", file=sys.stderr)
    selected = select_best_alignments(
        contig_lengths,
        mat_data['contig_alignments'],
        pat_data['contig_alignments'],
        args.mapq_threshold
    )

    filtered_mat_ref_intervals = selected['mat_ref_intervals']
    filtered_pat_ref_intervals = selected['pat_ref_intervals']
    mat_contig_ref_lengths = selected['mat_contig_ref_lengths']
    pat_contig_ref_lengths = selected['pat_contig_ref_lengths']
    mat_contig_raw_lengths = selected['mat_contig_raw_lengths']
    pat_contig_raw_lengths = selected['pat_contig_raw_lengths']
    counts = selected['classification_counts']

    diploid_mat_count = counts['diploid_mat']
    diploid_pat_count = counts['diploid_pat']
    haploid_count = counts['haploid']
    unaligned_count = counts['unaligned']

    # Calculate unique covered bases on reference from SELECTED alignments only
    mat_unique_bases = 0
    for ref_name, intervals in filtered_mat_ref_intervals.items():
        unique_length, _ = merge_intervals(intervals)
        mat_unique_bases += unique_length

    pat_unique_bases = 0
    for ref_name, intervals in filtered_pat_ref_intervals.items():
        unique_length, _ = merge_intervals(intervals)
        pat_unique_bases += unique_length

    total_ref_covered_bases = mat_unique_bases + pat_unique_bases

    print(f"Total assembled bases on MAT reference: {mat_unique_bases:,}", file=sys.stderr)
    print(f"Total assembled bases on PAT reference: {pat_unique_bases:,}", file=sys.stderr)
    print(f"Total assembled bases on reference (both): {total_ref_covered_bases:,}", file=sys.stderr)

    # Determine reference sizes: use FAI if provided, otherwise fall back to PAF
    if fai_mat_ref_lengths is not None:
        mat_ref_lengths = fai_mat_ref_lengths
        pat_ref_lengths = fai_pat_ref_lengths
        ref_size_source = "FAI"
    else:
        mat_ref_lengths = mat_data['ref_lengths_from_paf']
        pat_ref_lengths = pat_data['ref_lengths_from_paf']
        ref_size_source = "PAF"

    mat_ref_size_raw = sum(mat_ref_lengths.values())
    pat_ref_size_raw = sum(pat_ref_lengths.values())

    # Calculate censat excluded bases for reference size adjustment
    mat_censat_excluded = 0
    pat_censat_excluded = 0
    censat_on_excluded_chroms = 0

    # Helper for prefix-based chromosome exclusion
    def is_excluded_chrom(name):
        if name in exclude_chroms:
            return True
        for prefix in exclude_chroms:
            if name.startswith(prefix + '_') or name.startswith(prefix + '.'):
                return True
        return False

    if censat_regions:
        for chrom, intervals in censat_regions.items():
            if is_excluded_chrom(chrom):
                excluded_length = sum(e - s for s, e in intervals)
                censat_on_excluded_chroms += excluded_length
                continue

            # intervals are already merged from parse_censat_bed
            excluded_length = sum(e - s for s, e in intervals)

            chrom_lower = chrom.lower()
            is_mat = 'mat' in chrom_lower or chrom.endswith('.1') or '_mat' in chrom_lower
            is_pat = 'pat' in chrom_lower or chrom.endswith('.2') or '_pat' in chrom_lower

            # Use the authoritative ref_lengths dict (from FAI or PAF)
            if is_mat and chrom in mat_ref_lengths:
                mat_censat_excluded += excluded_length
            elif is_pat and chrom in pat_ref_lengths:
                pat_censat_excluded += excluded_length

        print(f"\nCensat regions excluded from reference size:", file=sys.stderr)
        print(f"  MAT: {mat_censat_excluded:,} bp", file=sys.stderr)
        print(f"  PAT: {pat_censat_excluded:,} bp", file=sys.stderr)
        if censat_on_excluded_chroms > 0:
            print(f"  Note: {censat_on_excluded_chroms:,} bp of censat on excluded chromosomes (not counted)", file=sys.stderr)

    # Adjust reference sizes
    mat_ref_size = mat_ref_size_raw - mat_censat_excluded
    pat_ref_size = pat_ref_size_raw - pat_censat_excluded

    print(f"\nReference size calculation (source: {ref_size_source}):", file=sys.stderr)
    if exclude_chroms:
        print(f"  Note: Reference sizes exclude chromosomes: {', '.join(sorted(exclude_chroms))}", file=sys.stderr)
    print(f"MAT reference size (raw): {mat_ref_size_raw:,} bp", file=sys.stderr)
    if mat_censat_excluded > 0:
        print(f"MAT censat excluded: {mat_censat_excluded:,} bp", file=sys.stderr)
    print(f"MAT reference size (adjusted): {mat_ref_size:,} bp", file=sys.stderr)
    print(f"PAT reference size (raw): {pat_ref_size_raw:,} bp", file=sys.stderr)
    if pat_censat_excluded > 0:
        print(f"PAT censat excluded: {pat_censat_excluded:,} bp", file=sys.stderr)
    print(f"PAT reference size (adjusted): {pat_ref_size:,} bp", file=sys.stderr)

    # Calculate NG50s and N50s
    mat_ng50 = calculate_ng50(mat_contig_ref_lengths, mat_ref_size)
    pat_ng50 = calculate_ng50(pat_contig_ref_lengths, pat_ref_size)
    mat_n50 = calculate_n50(mat_contig_raw_lengths)
    pat_n50 = calculate_n50(pat_contig_raw_lengths)

    # Generate NGx plots
    plot_files = []
    if not args.no_plots and MATPLOTLIB_AVAILABLE:
        output_prefix = args.output.rsplit('.', 1)[0] if '.' in args.output else args.output

        print(f"\nGenerating NGx plots...", file=sys.stderr)

        mat_plot = plot_ngx(mat_contig_ref_lengths, mat_ref_size, mat_ng50, output_prefix, 'MAT', mat_censat_excluded)
        if mat_plot:
            plot_files.append(mat_plot)
            print(f"  MAT plot saved: {mat_plot}", file=sys.stderr)

        pat_plot = plot_ngx(pat_contig_ref_lengths, pat_ref_size, pat_ng50, output_prefix, 'PAT', pat_censat_excluded)
        if pat_plot:
            plot_files.append(pat_plot)
            print(f"  PAT plot saved: {pat_plot}", file=sys.stderr)

    # Calculate coverage percentages
    mat_coverage_pct = (mat_unique_bases / mat_ref_size * 100) if mat_ref_size > 0 else 0
    pat_coverage_pct = (pat_unique_bases / pat_ref_size * 100) if pat_ref_size > 0 else 0

    # Print summary
    print(f"\nContig classification:", file=sys.stderr)
    print(f"  Diploid MAT-specific: {diploid_mat_count}", file=sys.stderr)
    print(f"  Diploid PAT-specific: {diploid_pat_count}", file=sys.stderr)
    print(f"  Haploid (collapsed): {haploid_count}", file=sys.stderr)
    print(f"  Unaligned: {unaligned_count}", file=sys.stderr)
    print(f"\nMAT aligned contigs: {len(mat_contig_ref_lengths)}", file=sys.stderr)
    print(f"PAT aligned contigs: {len(pat_contig_ref_lengths)}", file=sys.stderr)
    print(f"\nMAT NG50 (reference-based): {mat_ng50:,} bp", file=sys.stderr)
    print(f"PAT NG50 (reference-based): {pat_ng50:,} bp", file=sys.stderr)
    print(f"MAT N50 (contig-based): {mat_n50:,} bp", file=sys.stderr)
    print(f"PAT N50 (contig-based): {pat_n50:,} bp", file=sys.stderr)
    print(f"MAT coverage: {mat_coverage_pct:.2f}%", file=sys.stderr)
    print(f"PAT coverage: {pat_coverage_pct:.2f}%", file=sys.stderr)

    # Write output TSV
    with open(args.output, 'w') as out:
        out.write("Metric\tValue\n")

        out.write(f"Total_Assembled_Bases_On_Reference\t{total_ref_covered_bases}\n")
        out.write(f"Total_Assembled_Bases_Raw\t{total_assembly_bases}\n")
        out.write(f"MAT_Aligned_NG50\t{mat_ng50}\n")
        out.write(f"PAT_Aligned_NG50\t{pat_ng50}\n")
        out.write(f"MAT_Aligned_N50\t{mat_n50}\n")
        out.write(f"PAT_Aligned_N50\t{pat_n50}\n")

        out.write(f"MAT_Assembled_Bases_On_Reference\t{mat_unique_bases}\n")
        out.write(f"PAT_Assembled_Bases_On_Reference\t{pat_unique_bases}\n")
        out.write(f"MAT_Reference_Size\t{mat_ref_size}\n")
        out.write(f"PAT_Reference_Size\t{pat_ref_size}\n")
        out.write(f"MAT_Reference_Size_Raw\t{mat_ref_size_raw}\n")
        out.write(f"PAT_Reference_Size_Raw\t{pat_ref_size_raw}\n")
        out.write(f"Reference_Size_Source\t{ref_size_source}\n")
        out.write(f"MAT_Censat_Excluded_Bases\t{mat_censat_excluded}\n")
        out.write(f"PAT_Censat_Excluded_Bases\t{pat_censat_excluded}\n")
        out.write(f"MAT_Coverage_Percent\t{mat_coverage_pct:.2f}\n")
        out.write(f"PAT_Coverage_Percent\t{pat_coverage_pct:.2f}\n")

        out.write(f"Total_Contigs\t{total_contigs}\n")
        out.write(f"Diploid_MAT_Contigs\t{diploid_mat_count}\n")
        out.write(f"Diploid_PAT_Contigs\t{diploid_pat_count}\n")
        out.write(f"Haploid_Contigs\t{haploid_count}\n")
        out.write(f"Unaligned_Contigs\t{unaligned_count}\n")
        out.write(f"MAT_Total_Aligned_Contigs\t{len(mat_contig_ref_lengths)}\n")
        out.write(f"PAT_Total_Aligned_Contigs\t{len(pat_contig_ref_lengths)}\n")

        out.write(f"Total_Alignments_In_PAF\t{excluded_stats['total_alignments']}\n")
        out.write(f"Alignments_Excluded_Chromosomes\t{excluded_stats['excluded_chrom']}\n")
        out.write(f"Alignments_Fully_In_Censat\t{excluded_stats['fully_in_censat']}\n")
        out.write(f"Alignments_Partially_Trimmed\t{excluded_stats['partially_trimmed']}\n")
        out.write(f"Total_Bases_Trimmed_By_Censat\t{excluded_stats['total_bases_trimmed']}\n")
        out.write(f"Alignments_Kept\t{excluded_stats['kept_alignments']}\n")

    print(f"\nResults written to: {args.output}", file=sys.stderr)
    if plot_files:
        print(f"NGx plots generated: {', '.join(plot_files)}", file=sys.stderr)

    # Write per-contig sanity check details
    if args.contig_details:
        write_contig_details_tsv(selected['per_contig_details'], args.contig_details)
        print(f"Per-contig details written to: {args.contig_details}", file=sys.stderr)

    # Per-chromosome coverage stats
    if args.per_chrom_stats:
        with open(args.per_chrom_stats, 'w') as out:
            out.write("Haplotype\tChromosome\tReference_Size_Raw\tCensat_Excluded\t"
                      "Reference_Size_Adjusted\tCovered_Bases\tUncovered_Bases\tCoverage_Percent\n")

            for hap_label, ref_lengths_dict, ref_intervals, censat_regs in [
                ("MAT", mat_ref_lengths, filtered_mat_ref_intervals, censat_regions),
                ("PAT", pat_ref_lengths, filtered_pat_ref_intervals, censat_regions),
            ]:
                for chrom in sorted(ref_lengths_dict.keys()):
                    raw_size = ref_lengths_dict[chrom]

                    chrom_censat = 0
                    if chrom in censat_regs:
                        chrom_censat = sum(e - s for s, e in censat_regs[chrom])

                    adj_size = raw_size - chrom_censat

                    intervals = ref_intervals.get(chrom, [])
                    if intervals:
                        covered, _ = merge_intervals(intervals)
                    else:
                        covered = 0

                    uncovered = adj_size - covered
                    cov_pct = (covered / adj_size * 100) if adj_size > 0 else 0

                    out.write(f"{hap_label}\t{chrom}\t{raw_size}\t{chrom_censat}\t"
                              f"{adj_size}\t{covered}\t{uncovered}\t{cov_pct:.2f}\n")

        print(f"Per-chromosome stats written to: {args.per_chrom_stats}", file=sys.stderr)

        if MATPLOTLIB_AVAILABLE:
            per_chrom_plot_data = []
            for hap_label, ref_lengths_dict, ref_intervals_dict in [
                ("MAT", mat_ref_lengths, filtered_mat_ref_intervals),
                ("PAT", pat_ref_lengths, filtered_pat_ref_intervals),
            ]:
                for chrom in sorted(ref_lengths_dict.keys()):
                    raw_size = ref_lengths_dict[chrom]
                    chrom_censat = 0
                    if chrom in censat_regions:
                        chrom_censat = sum(e - s for s, e in censat_regions[chrom])
                    adj_size = raw_size - chrom_censat
                    intervals = ref_intervals_dict.get(chrom, [])
                    covered = merge_intervals(intervals)[0] if intervals else 0
                    uncovered = adj_size - covered
                    cov_pct = (covered / adj_size * 100) if adj_size > 0 else 0
                    per_chrom_plot_data.append({
                        'haplotype': hap_label,
                        'chrom': chrom,
                        'coverage_pct': cov_pct,
                        'uncovered_bases': uncovered
                    })

            plot_path = args.per_chrom_stats.rsplit('.', 1)[0] + '_coverage.png'
            result = plot_per_chrom_coverage(per_chrom_plot_data, plot_path)
            if result:
                print(f"Per-chromosome coverage plot: {result}", file=sys.stderr)

    # Uncovered regions BED files
    if args.uncovered_bed:
        prefix = args.uncovered_bed

        for hap_label, ref_lengths_dict, ref_intervals, censat_regs in [
            ("MAT", mat_ref_lengths, filtered_mat_ref_intervals, censat_regions),
            ("PAT", pat_ref_lengths, filtered_pat_ref_intervals, censat_regions),
        ]:
            bed_path = f"{prefix}_{hap_label}.bed"
            total_uncovered = 0
            region_count = 0

            with open(bed_path, 'w') as out:
                for chrom in sorted(ref_lengths_dict.keys()):
                    raw_size = ref_lengths_dict[chrom]

                    intervals = ref_intervals.get(chrom, [])
                    if intervals:
                        _, merged = merge_intervals(intervals)
                    else:
                        merged = []

                    # Also subtract censat: uncovered = not-covered AND not-censat
                    chrom_censat = censat_regs.get(chrom, [])

                    uncovered = compute_uncovered_intervals(merged, raw_size)

                    for us, ue in uncovered:
                        # Subtract censat from uncovered intervals so we only report
                        # euchromatic gaps (censat gaps are expected)
                        non_censat_gaps, _ = subtract_intervals(us, ue, chrom_censat)
                        for gs, ge in non_censat_gaps:
                            out.write(f"{chrom}\t{gs}\t{ge}\n")
                            total_uncovered += ge - gs
                            region_count += 1

            print(f"{hap_label} uncovered BED: {bed_path} "
                  f"({region_count:,} regions, {total_uncovered:,} bp)", file=sys.stderr)


if __name__ == '__main__':
    main()
