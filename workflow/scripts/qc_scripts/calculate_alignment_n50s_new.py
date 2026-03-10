#!/usr/bin/env python3
"""
Analyze PAF alignment file for assembly contigs aligned to a diploid reference.
Calculates whole-genome alignment assembly statistics.

For each contig, independently finds the best alignment to MAT and PAT reference
haplotypes.

Best alignment selection (per contig, per haplotype):
  1. If multiple primary alignments (tp:A:P) to same haplotype exist -> split alignment.
     Keep individual reference intervals from each primary part (NO envelope merging).
     All supplementary/secondary alignments to this haplotype are discarded.
  2. If exactly one primary -> use it.
  3. If no primary -> pick alignment with most matches (tiebreak: higher MAPQ).

Coverage: every contig's best alignment intervals to each haplotype contribute to
that haplotype's coverage. A contig can contribute to BOTH haplotypes independently.

NG50: uses the sum of individual reference-aligned lengths per contig (after censat
trimming), NOT the envelope span.

Classification is implicit (not MAPQ-based):
  - MAT-only: contig has best alignment to MAT but not PAT
  - PAT-only: contig has best alignment to PAT but not MAT
  - Both: contig has best alignment to both haplotypes
  - Unaligned: no kept alignment to either haplotype

Censat regions are trimmed from best alignment reference spans.
Reference sizes can be supplied via FAI index for consistency across assemblies.
"""

import sys
import os
import argparse
from collections import defaultdict

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    MATPLOTLIB_AVAILABLE = True
except ImportError:
    MATPLOTLIB_AVAILABLE = False
    print("Warning: matplotlib not available. Plots will not be generated.", file=sys.stderr)


# ---------------------------------------------------------------------------
# Interval utilities
# ---------------------------------------------------------------------------

def merge_intervals(intervals):
    """Merge overlapping intervals. Returns (total_length, merged_list)."""
    if not intervals:
        return 0, []
    s = sorted(intervals)
    merged = [s[0]]
    for cur in s[1:]:
        last = merged[-1]
        if cur[0] <= last[1]:
            merged[-1] = (last[0], max(last[1], cur[1]))
        else:
            merged.append(cur)
    return sum(e - s for s, e in merged), merged


def subtract_intervals(aln_start, aln_end, censat_intervals):
    """Subtract censat intervals from [aln_start, aln_end). Returns (remaining, bases_trimmed)."""
    remaining = [(aln_start, aln_end)]
    trimmed = 0
    for cs, ce in censat_intervals:
        if cs >= aln_end:
            break
        if ce <= aln_start:
            continue
        new = []
        for rs, re in remaining:
            if ce <= rs or cs >= re:
                new.append((rs, re))
            else:
                trimmed += min(re, ce) - max(rs, cs)
                if rs < cs:
                    new.append((rs, cs))
                if re > ce:
                    new.append((ce, re))
        remaining = new
        if not remaining:
            break
    return remaining, trimmed


def invert_intervals(covered_merged, chrom_length):
    """Return uncovered gap intervals given sorted merged covered intervals."""
    gaps = []
    prev = 0
    for s, e in covered_merged:
        if s > prev:
            gaps.append((prev, s))
        prev = e
    if prev < chrom_length:
        gaps.append((prev, chrom_length))
    return gaps


# ---------------------------------------------------------------------------
# Haplotype detection helpers
# ---------------------------------------------------------------------------

def classify_haplotype(name):
    """Return 'MAT', 'PAT', or None."""
    nl = name.lower()
    if 'mat' in nl or name.endswith('.1') or '_mat' in nl:
        return 'MAT'
    if 'pat' in nl or name.endswith('.2') or '_pat' in nl:
        return 'PAT'
    return None


def is_excluded_chrom(name, exclude_set):
    """Prefix-based exclusion: 'chrX' excludes 'chrX_MATERNAL', etc."""
    if name in exclude_set:
        return True
    for prefix in exclude_set:
        if name.startswith(prefix + '_') or name.startswith(prefix + '.'):
            return True
    return False


# ---------------------------------------------------------------------------
# File parsers
# ---------------------------------------------------------------------------

def parse_fai(fai_file, exclude_chroms=None):
    """Parse .fai -> (mat_ref_lengths, pat_ref_lengths) dicts."""
    if exclude_chroms is None:
        exclude_chroms = set()
    mat, pat = {}, {}
    with open(fai_file, 'r') as f:
        for line in f:
            fields = line.strip().split('\t')
            if len(fields) < 2:
                continue
            chrom, length = fields[0], int(fields[1])
            if is_excluded_chrom(chrom, exclude_chroms):
                continue
            hap = classify_haplotype(chrom)
            if hap == 'MAT':
                mat[chrom] = length
            elif hap == 'PAT':
                pat[chrom] = length
    return mat, pat


def parse_censat_bed(bed_file):
    """Parse censat BED -> dict of chrom -> sorted merged [(start, end)]."""
    raw = defaultdict(list)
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
                raw[fields[0]].append((int(fields[1]), int(fields[2])))
        merged = defaultdict(list)
        total = 0
        for chrom, ivs in raw.items():
            ml, mi = merge_intervals(ivs)
            merged[chrom] = mi
            total += ml
        print(f"Loaded censat regions from: {bed_file}", file=sys.stderr)
        print(f"  Chromosomes with censat: {len(merged)}", file=sys.stderr)
        print(f"  Total censat bases (merged): {total:,} bp", file=sys.stderr)
    except Exception as e:
        print(f"Warning: Could not parse censat BED: {e}", file=sys.stderr)
        return defaultdict(list)
    return merged


def extract_tp_tag(fields):
    """Extract tp (alignment type) tag from PAF optional fields.
    Returns 'P' (primary), 'S' (supplementary), 'I' (inversion), or None."""
    for f in fields[12:]:
        if f.startswith('tp:A:'):
            return f[5:]
    return None


def parse_paf(paf_file, exclude_chroms, plus_strand_only=True):
    """
    Parse PAF file. Exclude specified chromosomes.
    If plus_strand_only=True, filter to + strand only.
    No censat trimming at this stage — that happens after best alignment selection.

    Returns:
        contig_lengths: dict contig -> length (ALL contigs in PAF, any strand)
        contig_alns: dict contig -> {'MAT': [aln_dict, ...], 'PAT': [aln_dict, ...]}
        ref_lengths_from_paf: {'MAT': {chrom: len}, 'PAT': {chrom: len}}
        parse_stats: dict with filtering counts
    """
    contig_lengths = {}
    contig_alns = defaultdict(lambda: {'MAT': [], 'PAT': []})
    mat_ref_lens = {}
    pat_ref_lens = {}

    stats = {
        'total': 0, 'minus_strand': 0, 'excl_chrom': 0,
        'unclassified_target': 0, 'kept': 0,
    }

    with open(paf_file, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            if len(fields) < 12:
                continue

            stats['total'] += 1
            qname, qlen = fields[0], int(fields[1])
            qstart, qend = int(fields[2]), int(fields[3])
            strand = fields[4]
            tname, tlen = fields[5], int(fields[6])
            tstart, tend = int(fields[7]), int(fields[8])
            matches, alen = int(fields[9]), int(fields[10])
            mapq = int(fields[11])

            # Always record contig length (even for - strand / excluded)
            contig_lengths[qname] = max(contig_lengths.get(qname, 0), qlen)

            if strand == '-':
                stats['minus_strand'] += 1
                if plus_strand_only:
                    continue

            if is_excluded_chrom(tname, exclude_chroms):
                stats['excl_chrom'] += 1
                continue

            hap = classify_haplotype(tname)
            if hap is None:
                stats['unclassified_target'] += 1
                continue

            if hap == 'MAT':
                mat_ref_lens[tname] = max(mat_ref_lens.get(tname, 0), tlen)
            else:
                pat_ref_lens[tname] = max(pat_ref_lens.get(tname, 0), tlen)

            tp = extract_tp_tag(fields)

            aln = {
                'target_name': tname, 'target_start': tstart, 'target_end': tend,
                'target_length': tlen, 'query_start': qstart, 'query_end': qend,
                'strand': strand, 'mapq': mapq, 'align_length': alen,
                'num_matches': matches, 'tp': tp,
            }

            contig_alns[qname][hap].append(aln)
            stats['kept'] += 1

    print(f"\nPAF parsing: {paf_file}", file=sys.stderr)
    print(f"  Strand mode: {'+ strand only' if plus_strand_only else 'both strands'}", file=sys.stderr)
    print(f"  Total alignments: {stats['total']:,}", file=sys.stderr)
    print(f"  Minus strand{' (filtered)' if plus_strand_only else ''}: {stats['minus_strand']:,}", file=sys.stderr)
    print(f"  Excluded chromosomes: {stats['excl_chrom']:,}", file=sys.stderr)
    if stats['unclassified_target'] > 0:
        print(f"  Unclassified target (filtered): {stats['unclassified_target']:,}", file=sys.stderr)
    print(f"  Kept: {stats['kept']:,}", file=sys.stderr)

    ref_from_paf = {'MAT': mat_ref_lens, 'PAT': pat_ref_lens}
    return contig_lengths, contig_alns, ref_from_paf, stats


# ---------------------------------------------------------------------------
# Best alignment selection
# ---------------------------------------------------------------------------

def _format_parts_detail(parts):
    """Format alignment parts into a debug summary string.
    e.g. 'chr5_MAT:6209239-9151347(-),chr5_MAT:178739419-179528845(+)'"""
    descs = []
    for p in sorted(parts, key=lambda a: a['target_start']):
        descs.append(f"{p['target_name']}:{p['target_start']}-{p['target_end']}({p['strand']})")
    return ';'.join(descs)


def find_best_alignment(alignments):
    """
    Find the best alignment for a contig to one haplotype.

    Logic:
      1. Multiple primaries (tp:A:P) -> split alignment -> keep individual
         reference intervals from each part (no envelope). Discard supplementary/secondary.
         If primaries span multiple chromosomes, keep those on the chromosome
         with the most total matches.
      2. Exactly one primary -> use it.
      3. No primary -> pick alignment with most matches (tiebreak: higher MAPQ).

    Returns dict with:
        target_name, ref_intervals [(start, end), ...], query_start, query_end,
        mapq, num_matches, is_split, num_parts, strands, parts_detail
    Or None if no alignments.
    """
    if not alignments:
        return None

    primaries = [a for a in alignments if a.get('tp') == 'P']

    if len(primaries) > 1:
        # Split alignment: multiple primaries to this haplotype
        # Group by target chromosome
        by_chrom = defaultdict(list)
        for p in primaries:
            by_chrom[p['target_name']].append(p)

        # Pick the chromosome with the most total matches
        best_chrom = max(by_chrom.keys(),
                         key=lambda c: sum(a['num_matches'] for a in by_chrom[c]))
        parts = by_chrom[best_chrom]

        ref_intervals = [(p['target_start'], p['target_end']) for p in parts]
        strands = ''.join(sorted(set(p['strand'] for p in parts)))

        return {
            'target_name': parts[0]['target_name'],
            'ref_intervals': ref_intervals,
            'target_length': parts[0]['target_length'],
            'query_start': min(a['query_start'] for a in parts),
            'query_end': max(a['query_end'] for a in parts),
            'mapq': max(a['mapq'] for a in parts),
            'num_matches': sum(a['num_matches'] for a in parts),
            'is_split': True,
            'num_parts': len(parts),
            'strands': strands,
            'parts_detail': _format_parts_detail(parts),
        }

    elif len(primaries) == 1:
        p = primaries[0]
        return {
            'target_name': p['target_name'],
            'ref_intervals': [(p['target_start'], p['target_end'])],
            'target_length': p['target_length'],
            'query_start': p['query_start'],
            'query_end': p['query_end'],
            'mapq': p['mapq'],
            'num_matches': p['num_matches'],
            'is_split': False,
            'num_parts': 1,
            'strands': p['strand'],
            'parts_detail': _format_parts_detail([p]),
        }

    else:
        # No primary: pick by most matches, tiebreak by higher MAPQ
        best = max(alignments, key=lambda a: (a['num_matches'], a['mapq']))
        return {
            'target_name': best['target_name'],
            'ref_intervals': [(best['target_start'], best['target_end'])],
            'target_length': best['target_length'],
            'query_start': best['query_start'],
            'query_end': best['query_end'],
            'mapq': best['mapq'],
            'num_matches': best['num_matches'],
            'is_split': False,
            'num_parts': 1,
            'strands': best['strand'],
            'parts_detail': _format_parts_detail([best]),
        }


# ---------------------------------------------------------------------------
# Contig processing
# ---------------------------------------------------------------------------

def _trim_censat_from_intervals(ref_intervals, tname, censat_regions, censat_stats):
    """
    Trim censat from a list of reference intervals on the same chromosome.
    Returns (trimmed_intervals, total_trimmed_length) or ([], 0) if fully in censat.
    Updates censat_stats in-place.
    """
    all_trimmed = []
    total_removed = 0
    for ts, te in ref_intervals:
        if tname in censat_regions:
            remaining, removed = subtract_intervals(ts, te, censat_regions[tname])
            total_removed += removed
            all_trimmed.extend(remaining)
        else:
            all_trimmed.append((ts, te))

    censat_stats['bases_trimmed'] += total_removed
    if not all_trimmed:
        censat_stats['fully_censat'] += 1
        return [], 0
    if total_removed > 0:
        censat_stats['partial_trim'] += 1

    total_len = sum(e - s for s, e in all_trimmed)
    return all_trimmed, total_len


def process_contigs(contig_lengths, contig_alns, censat_regions):
    """
    For each contig, find best alignment to MAT and PAT independently.
    Trim censat from the best alignment's individual ref intervals.
    Both haplotypes' best alignments contribute to their respective coverage.

    Returns dict with:
        mat_ref_intervals, pat_ref_intervals,
        mat_contig_ref_lengths, pat_contig_ref_lengths,
        counts, details, censat_stats
    """
    mat_ref_ivs = defaultdict(list)
    pat_ref_ivs = defaultdict(list)
    mat_crl = []  # per-contig censat-trimmed ref-aligned lengths for NG50
    pat_crl = []

    counts = {'mat_only': 0, 'pat_only': 0, 'both': 0, 'unaligned': 0}
    censat_stats = {'fully_censat': 0, 'partial_trim': 0, 'bases_trimmed': 0}
    details = []

    for cname in sorted(contig_lengths.keys()):
        clen = contig_lengths[cname]
        alns = contig_alns.get(cname)
        if alns is None:
            alns = {'MAT': [], 'PAT': []}

        mat_best = find_best_alignment(alns['MAT'])
        pat_best = find_best_alignment(alns['PAT'])

        # --- Process MAT best alignment: trim censat, collect intervals ---
        mat_ref_len = 0
        if mat_best is not None:
            tname = mat_best['target_name']
            trimmed, tlen = _trim_censat_from_intervals(
                mat_best['ref_intervals'], tname, censat_regions, censat_stats)
            if not trimmed:
                mat_best = None
            else:
                mat_ref_len = tlen
                for iv in trimmed:
                    mat_ref_ivs[tname].append(iv)
                mat_crl.append(mat_ref_len)

        # --- Process PAT best alignment: trim censat, collect intervals ---
        pat_ref_len = 0
        if pat_best is not None:
            tname = pat_best['target_name']
            trimmed, tlen = _trim_censat_from_intervals(
                pat_best['ref_intervals'], tname, censat_regions, censat_stats)
            if not trimmed:
                pat_best = None
            else:
                pat_ref_len = tlen
                for iv in trimmed:
                    pat_ref_ivs[tname].append(iv)
                pat_crl.append(pat_ref_len)

        # --- Classification (implicit) ---
        has_mat = mat_best is not None
        has_pat = pat_best is not None
        if has_mat and has_pat:
            classification = 'both'
            counts['both'] += 1
        elif has_mat:
            classification = 'mat_only'
            counts['mat_only'] += 1
        elif has_pat:
            classification = 'pat_only'
            counts['pat_only'] += 1
        else:
            classification = 'unaligned'
            counts['unaligned'] += 1

        # --- Detail record ---
        details.append({
            'contig_name': cname,
            'contig_length': clen,
            'classification': classification,
            # MAT details
            'num_mat_alns_raw': len(alns['MAT']),
            'mat_target': mat_best['target_name'] if mat_best else 'NA',
            'mat_mapq': mat_best['mapq'] if mat_best else -1,
            'mat_matches': mat_best['num_matches'] if mat_best else 0,
            'mat_strands': mat_best['strands'] if mat_best else 'NA',
            'mat_is_split': mat_best['is_split'] if mat_best else False,
            'mat_num_parts': mat_best['num_parts'] if mat_best else 0,
            'mat_query_span': f"{mat_best['query_start']}-{mat_best['query_end']}" if mat_best else 'NA',
            'mat_ref_aligned_length': mat_ref_len,
            'mat_parts_detail': mat_best['parts_detail'] if mat_best else 'NA',
            # PAT details
            'num_pat_alns_raw': len(alns['PAT']),
            'pat_target': pat_best['target_name'] if pat_best else 'NA',
            'pat_mapq': pat_best['mapq'] if pat_best else -1,
            'pat_matches': pat_best['num_matches'] if pat_best else 0,
            'pat_strands': pat_best['strands'] if pat_best else 'NA',
            'pat_is_split': pat_best['is_split'] if pat_best else False,
            'pat_num_parts': pat_best['num_parts'] if pat_best else 0,
            'pat_query_span': f"{pat_best['query_start']}-{pat_best['query_end']}" if pat_best else 'NA',
            'pat_ref_aligned_length': pat_ref_len,
            'pat_parts_detail': pat_best['parts_detail'] if pat_best else 'NA',
        })

    return {
        'mat_ref_intervals': mat_ref_ivs,
        'pat_ref_intervals': pat_ref_ivs,
        'mat_contig_ref_lengths': mat_crl,
        'pat_contig_ref_lengths': pat_crl,
        'counts': counts,
        'details': details,
        'censat_stats': censat_stats,
    }


# ---------------------------------------------------------------------------
# N50 / NG50
# ---------------------------------------------------------------------------

def calculate_ng50(lengths, ref_size):
    if not lengths or ref_size == 0:
        return 0
    sl = sorted(lengths, reverse=True)
    target = ref_size / 2
    cs = 0
    for l in sl:
        cs += l
        if cs >= target:
            return l
    return sl[-1]


def calculate_n50(lengths):
    if not lengths:
        return 0
    sl = sorted(lengths, reverse=True)
    target = sum(sl) / 2
    cs = 0
    for l in sl:
        cs += l
        if cs >= target:
            return l
    return sl[-1]


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def plot_ngx(contig_ref_lengths, reference_size, ng50, output_prefix, haplotype, censat_excluded=0):
    if not MATPLOTLIB_AVAILABLE or not contig_ref_lengths:
        return None

    sl = sorted(contig_ref_lengths, reverse=True)
    cum = []
    cs = 0
    for l in sl:
        cs += l
        cum.append((cs / reference_size) * 100)

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(cum, sl, linewidth=2, color='#2E86AB', label='NGx curve')
    ax.axvline(x=50, color='#A23B72', linestyle='--', linewidth=1.5, label='NG50 threshold')

    ng50_idx = next((i for i, c in enumerate(cum) if c >= 50), len(cum) - 1 if cum else None)
    if ng50_idx is not None:
        ax.plot(cum[ng50_idx], sl[ng50_idx], 'o', markersize=10, color='#F18F01',
                label=f'NG50 = {ng50:,} bp')

    subs = []
    max_cov = cum[-1] if cum else 0
    if max_cov < 50:
        subs.append(f'Assembly coverage = {max_cov:.1f}% (< 50% threshold)')
    if censat_excluded > 0:
        subs.append(f'Censat excluded from ref size: {censat_excluded/1e6:.1f} Mb')

    ax.set_xlabel('Assembled Reference Coverage (%)', fontsize=12, fontweight='bold')
    ax.set_ylabel('Reference-Aligned Contig Length (bp)', fontsize=12, fontweight='bold')
    title = f'NGx Plot - {haplotype} Haplotype'
    if subs:
        title += '\n' + ' | '.join(subs)
    ax.set_title(title, fontsize=14, fontweight='bold')
    ax.grid(True, alpha=0.3, linestyle=':', linewidth=0.5)
    ax.legend(loc='upper right', fontsize=10, framealpha=0.9)
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda x, p: f'{int(x):,}'))
    ax.set_xlim(0, 100)
    ax.set_ylim(bottom=0)
    plt.tight_layout()

    fname = f"{output_prefix}_{haplotype}_NGx.png"
    plt.savefig(fname, dpi=300, bbox_inches='tight')
    plt.close()
    return fname


def plot_per_chrom_coverage(per_chrom_data, output_path):
    if not MATPLOTLIB_AVAILABLE:
        return None
    import re
    from matplotlib.ticker import MultipleLocator

    mat_by, pat_by = {}, {}
    for d in per_chrom_data:
        base = re.sub(r'[._](MATERNAL|PATERNAL|MAT|PAT|1|2)$', '', d['chrom'], flags=re.IGNORECASE) or d['chrom']
        (mat_by if d['haplotype'] == 'MAT' else pat_by)[base] = d

    def sort_key(n):
        num = n.replace('chr', '')
        try:
            return int(num)
        except ValueError:
            return 99

    labels = sorted(set(mat_by) | set(pat_by), key=sort_key)
    mv = [mat_by.get(c, {}).get('coverage_pct', 0) for c in labels]
    pv = [pat_by.get(c, {}).get('coverage_pct', 0) for c in labels]
    mu = [mat_by.get(c, {}).get('uncovered_bases', 0) for c in labels]
    pu = [pat_by.get(c, {}).get('uncovered_bases', 0) for c in labels]

    x = np.arange(len(labels))
    w = 0.35
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(16, 10), height_ratios=[2, 1])

    ax1.bar(x - w/2, mv, w, label='MAT', color='#2E86AB', alpha=0.85)
    ax1.bar(x + w/2, pv, w, label='PAT', color='#F18F01', alpha=0.85)
    ax1.set_ylabel('Coverage (%)', fontsize=12, fontweight='bold')
    ax1.set_title('Per-Chromosome Reference Coverage: MAT vs PAT', fontsize=14, fontweight='bold')
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, rotation=45, ha='right', fontsize=10)
    ax1.legend(fontsize=11, loc='lower left')
    ax1.grid(True, axis='y', alpha=0.3, linestyle=':')
    y_min = min(min(mv) if mv else 0, min(pv) if pv else 0)
    ax1.set_ylim(max(0, np.floor(y_min * 2) / 2 - 0.5), 100)
    ax1.yaxis.set_major_locator(MultipleLocator(0.5))

    for i in range(len(labels)):
        diff = abs(mv[i] - pv[i])
        if diff > 0.5:
            ax1.annotate(f'{diff:.1f}%', xy=(x[i], min(mv[i], pv[i])),
                         xytext=(0, -15), textcoords='offset points',
                         ha='center', fontsize=8, color='red', fontweight='bold')

    mu_mb = [u / 1e6 for u in mu]
    pu_mb = [u / 1e6 for u in pu]
    b1 = ax2.bar(x - w/2, mu_mb, w, label='MAT uncovered', color='#2E86AB', alpha=0.85)
    b2 = ax2.bar(x + w/2, pu_mb, w, label='PAT uncovered', color='#F18F01', alpha=0.85)
    for bar, val in list(zip(b1, mu_mb)) + list(zip(b2, pu_mb)):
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
    max_uncov = max(max(mu_mb) if mu_mb else 0, max(pu_mb) if pu_mb else 0)
    ax2.set_ylim(0, np.ceil(max_uncov) if max_uncov > 0 else 1)
    ax2.yaxis.set_major_locator(MultipleLocator(1))

    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    return output_path


# ---------------------------------------------------------------------------
# Output writers
# ---------------------------------------------------------------------------

def write_contig_details(details, path):
    fields = [
        'contig_name', 'contig_length', 'classification',
        'num_mat_alns_raw', 'mat_target', 'mat_mapq', 'mat_matches',
        'mat_strands', 'mat_is_split', 'mat_num_parts', 'mat_query_span',
        'mat_ref_aligned_length', 'mat_parts_detail',
        'num_pat_alns_raw', 'pat_target', 'pat_mapq', 'pat_matches',
        'pat_strands', 'pat_is_split', 'pat_num_parts', 'pat_query_span',
        'pat_ref_aligned_length', 'pat_parts_detail',
    ]
    with open(path, 'w') as out:
        out.write('\t'.join(fields) + '\n')
        for d in details:
            out.write('\t'.join(str(d[f]) for f in fields) + '\n')


def write_per_chrom_stats(path, mat_ref_lengths, pat_ref_lengths,
                          mat_ref_ivs, pat_ref_ivs, censat_regions):
    """Write per-chromosome coverage TSV and return data for plotting."""
    plot_data = []
    with open(path, 'w') as out:
        out.write("Haplotype\tChromosome\tRef_Size_Raw\tCensat_Excluded\t"
                  "Ref_Size_Adjusted\tCovered_Bases\tUncovered_Bases\tCoverage_Pct\n")
        for hap, rl, rivs in [('MAT', mat_ref_lengths, mat_ref_ivs),
                               ('PAT', pat_ref_lengths, pat_ref_ivs)]:
            for chrom in sorted(rl.keys()):
                raw = rl[chrom]
                cs_bases = sum(e - s for s, e in censat_regions.get(chrom, []))
                adj = raw - cs_bases
                ivs = rivs.get(chrom, [])
                covered = merge_intervals(ivs)[0] if ivs else 0
                uncov = adj - covered
                pct = (covered / adj * 100) if adj > 0 else 0
                out.write(f"{hap}\t{chrom}\t{raw}\t{cs_bases}\t{adj}\t"
                          f"{covered}\t{uncov}\t{pct:.2f}\n")
                plot_data.append({'haplotype': hap, 'chrom': chrom,
                                  'coverage_pct': pct, 'uncovered_bases': uncov})
    return plot_data


def write_uncovered_bed(prefix, mat_ref_lengths, pat_ref_lengths,
                        mat_ref_ivs, pat_ref_ivs, censat_regions):
    for hap, rl, rivs in [('MAT', mat_ref_lengths, mat_ref_ivs),
                           ('PAT', pat_ref_lengths, pat_ref_ivs)]:
        bed_path = f"{prefix}_{hap}.bed"
        total, count = 0, 0
        with open(bed_path, 'w') as out:
            for chrom in sorted(rl.keys()):
                ivs = rivs.get(chrom, [])
                _, merged = merge_intervals(ivs) if ivs else (0, [])
                gaps = invert_intervals(merged, rl[chrom])
                cs = censat_regions.get(chrom, [])
                for gs, ge in gaps:
                    non_cs, _ = subtract_intervals(gs, ge, cs)
                    for ns, ne in non_cs:
                        out.write(f"{chrom}\t{ns}\t{ne}\n")
                        total += ne - ns
                        count += 1
        print(f"{hap} uncovered BED: {bed_path} ({count:,} regions, {total:,} bp)", file=sys.stderr)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description='Calculate reference-based assembly statistics from PAF alignment to diploid reference'
    )
    parser.add_argument('paf_file', help='Input PAF alignment file')
    parser.add_argument('-o', '--output', default='assembly_stats.tsv',
                        help='Output TSV file (default: assembly_stats.tsv)')
    parser.add_argument('--no-plots', action='store_true',
                        help='Disable all plot generation')
    parser.add_argument('--censat-bed', default=None,
                        help='BED file with censat regions to trim and exclude from ref size')
    parser.add_argument('--exclude-chroms', default=None,
                        help='Comma-separated chromosome prefixes to exclude (e.g., "chrX,chrY,chrM")')
    parser.add_argument('--reference-fai', default=None,
                        help='Reference .fai index for consistent ref sizes across assemblies')
    parser.add_argument('--per-chrom-stats', default=None,
                        help='Output TSV with per-chromosome coverage stats (also generates plot)')
    parser.add_argument('--uncovered-bed', default=None,
                        help='Output prefix for uncovered region BED files ({prefix}_MAT.bed, {prefix}_PAT.bed)')
    parser.add_argument('--contig-details', default=None,
                        help='Output TSV with per-contig assignment details for sanity checking')
    parser.add_argument('--both-strands', action='store_true',
                        help='Use both + and - strand alignments (default: + strand only)')

    args = parser.parse_args()

    # --- Excluded chromosomes ---
    exclude_chroms = set()
    if args.exclude_chroms:
        exclude_chroms = set(c.strip() for c in args.exclude_chroms.split(','))
        print(f"Excluding chromosomes: {', '.join(sorted(exclude_chroms))}", file=sys.stderr)

    # --- Reference FAI ---
    fai_mat, fai_pat = None, None
    if args.reference_fai:
        fai_path = args.reference_fai
        if fai_path.endswith(('.fasta', '.fa', '.fna')):
            candidate = fai_path + '.fai'
            if os.path.exists(candidate):
                print(f"Note: You passed a FASTA file. Using {candidate} instead.", file=sys.stderr)
                fai_path = candidate
            else:
                print(f"Error: --reference-fai expects a .fai file, not FASTA.", file=sys.stderr)
                print(f"  Generate with: samtools faidx {fai_path}", file=sys.stderr)
                sys.exit(1)

        print(f"Loading reference sizes from FAI: {fai_path}", file=sys.stderr)
        fai_mat, fai_pat = parse_fai(fai_path, exclude_chroms)
        print(f"  MAT chromosomes: {len(fai_mat)}  ({sum(fai_mat.values()):,} bp)", file=sys.stderr)
        print(f"  PAT chromosomes: {len(fai_pat)}  ({sum(fai_pat.values()):,} bp)", file=sys.stderr)

        if not fai_mat and not fai_pat:
            print(f"Error: No MAT/PAT chromosomes in FAI. Check naming convention.", file=sys.stderr)
            with open(fai_path) as f:
                for i, line in enumerate(f):
                    if i >= 5:
                        break
                    print(f"    {line.strip()}", file=sys.stderr)
            sys.exit(1)

    # --- Censat ---
    censat = parse_censat_bed(args.censat_bed)

    # --- Parse PAF ---
    plus_strand_only = not args.both_strands
    contig_lengths, contig_alns, ref_from_paf, parse_stats = \
        parse_paf(args.paf_file, exclude_chroms, plus_strand_only=plus_strand_only)

    total_assembly_bases = sum(contig_lengths.values())
    total_contigs = len(contig_lengths)
    print(f"\nTotal contigs in PAF: {total_contigs:,}", file=sys.stderr)
    print(f"Total assembled bases (raw): {total_assembly_bases:,}", file=sys.stderr)

    # --- Process contigs: find best alignments, compute coverage ---
    print(f"\nSelecting best alignments per contig per haplotype...", file=sys.stderr)
    result = process_contigs(contig_lengths, contig_alns, censat)
    c = result['counts']
    cs = result['censat_stats']

    # --- Reference sizes ---
    if fai_mat is not None:
        mat_rl, pat_rl = fai_mat, fai_pat
        src = "FAI"
    else:
        mat_rl = ref_from_paf['MAT']
        pat_rl = ref_from_paf['PAT']
        src = "PAF"

    mat_raw_size = sum(mat_rl.values())
    pat_raw_size = sum(pat_rl.values())

    # Censat exclusion from ref size
    mat_cs_excl, pat_cs_excl = 0, 0
    if censat:
        for chrom, ivs in censat.items():
            if is_excluded_chrom(chrom, exclude_chroms):
                continue
            excl_len = sum(e - s for s, e in ivs)
            hap = classify_haplotype(chrom)
            if hap == 'MAT' and chrom in mat_rl:
                mat_cs_excl += excl_len
            elif hap == 'PAT' and chrom in pat_rl:
                pat_cs_excl += excl_len
        print(f"\nCensat excluded from ref size: MAT={mat_cs_excl:,}, PAT={pat_cs_excl:,}", file=sys.stderr)

    mat_ref_size = mat_raw_size - mat_cs_excl
    pat_ref_size = pat_raw_size - pat_cs_excl

    print(f"\nReference sizes (source: {src}):", file=sys.stderr)
    print(f"  MAT: {mat_raw_size:,} raw -> {mat_ref_size:,} adjusted", file=sys.stderr)
    print(f"  PAT: {pat_raw_size:,} raw -> {pat_ref_size:,} adjusted", file=sys.stderr)

    # --- Coverage ---
    mat_unique = sum(merge_intervals(ivs)[0] for ivs in result['mat_ref_intervals'].values())
    pat_unique = sum(merge_intervals(ivs)[0] for ivs in result['pat_ref_intervals'].values())
    total_ref_covered = mat_unique + pat_unique

    mat_cov = (mat_unique / mat_ref_size * 100) if mat_ref_size > 0 else 0
    pat_cov = (pat_unique / pat_ref_size * 100) if pat_ref_size > 0 else 0

    # --- NG50 / N50 ---
    mat_ng50 = calculate_ng50(result['mat_contig_ref_lengths'], mat_ref_size)
    pat_ng50 = calculate_ng50(result['pat_contig_ref_lengths'], pat_ref_size)
    mat_n50 = calculate_n50(result['mat_contig_ref_lengths'])
    pat_n50 = calculate_n50(result['pat_contig_ref_lengths'])

    # --- Summary to stderr ---
    print(f"\nContig classification:", file=sys.stderr)
    print(f"  MAT-only:   {c['mat_only']:,}", file=sys.stderr)
    print(f"  PAT-only:   {c['pat_only']:,}", file=sys.stderr)
    print(f"  Both:       {c['both']:,}", file=sys.stderr)
    print(f"  Unaligned:  {c['unaligned']:,}", file=sys.stderr)
    print(f"\nMAT aligned contigs: {len(result['mat_contig_ref_lengths']):,}  |  "
          f"PAT aligned contigs: {len(result['pat_contig_ref_lengths']):,}", file=sys.stderr)
    print(f"MAT covered: {mat_unique:,} ({mat_cov:.2f}%)  |  "
          f"PAT covered: {pat_unique:,} ({pat_cov:.2f}%)", file=sys.stderr)
    print(f"MAT NG50: {mat_ng50:,}  N50: {mat_n50:,}", file=sys.stderr)
    print(f"PAT NG50: {pat_ng50:,}  N50: {pat_n50:,}", file=sys.stderr)

    if cs['fully_censat'] > 0 or cs['partial_trim'] > 0:
        print(f"\nCensat trimming on best alignments:", file=sys.stderr)
        print(f"  Fully within censat (removed): {cs['fully_censat']:,}", file=sys.stderr)
        print(f"  Partially trimmed: {cs['partial_trim']:,}", file=sys.stderr)
        print(f"  Total bases trimmed: {cs['bases_trimmed']:,}", file=sys.stderr)

    # --- NGx plots ---
    if not args.no_plots and MATPLOTLIB_AVAILABLE:
        pfx = args.output.rsplit('.', 1)[0] if '.' in args.output else args.output
        for hap, crl, rs, ng, cs_ex in [
            ('MAT', result['mat_contig_ref_lengths'], mat_ref_size, mat_ng50, mat_cs_excl),
            ('PAT', result['pat_contig_ref_lengths'], pat_ref_size, pat_ng50, pat_cs_excl)
        ]:
            p = plot_ngx(crl, rs, ng, pfx, hap, cs_ex)
            if p:
                print(f"  {hap} NGx plot: {p}", file=sys.stderr)

    # --- Write main stats TSV ---
    with open(args.output, 'w') as out:
        def w(k, v):
            out.write(f"{k}\t{v}\n")
        w("Metric", "Value")
        w("Total_Assembled_Bases_On_Reference", total_ref_covered)
        w("Total_Assembled_Bases_Raw", total_assembly_bases)
        w("MAT_Aligned_NG50", mat_ng50)
        w("PAT_Aligned_NG50", pat_ng50)
        w("MAT_Aligned_N50", mat_n50)
        w("PAT_Aligned_N50", pat_n50)
        w("MAT_Assembled_Bases_On_Reference", mat_unique)
        w("PAT_Assembled_Bases_On_Reference", pat_unique)
        w("MAT_Reference_Size", mat_ref_size)
        w("PAT_Reference_Size", pat_ref_size)
        w("MAT_Reference_Size_Raw", mat_raw_size)
        w("PAT_Reference_Size_Raw", pat_raw_size)
        w("Reference_Size_Source", src)
        w("MAT_Censat_Excluded_Bases", mat_cs_excl)
        w("PAT_Censat_Excluded_Bases", pat_cs_excl)
        w("MAT_Coverage_Percent", f"{mat_cov:.2f}")
        w("PAT_Coverage_Percent", f"{pat_cov:.2f}")
        w("Total_Contigs", total_contigs)
        w("MAT_Only_Contigs", c['mat_only'])
        w("PAT_Only_Contigs", c['pat_only'])
        w("Both_Haplotype_Contigs", c['both'])
        w("Unaligned_Contigs", c['unaligned'])
        w("MAT_Total_Aligned_Contigs", len(result['mat_contig_ref_lengths']))
        w("PAT_Total_Aligned_Contigs", len(result['pat_contig_ref_lengths']))
        w("Total_Alignments_In_PAF", parse_stats['total'])
        w("Alignments_Minus_Strand", parse_stats['minus_strand'])
        w("Alignments_Excluded_Chromosomes", parse_stats['excl_chrom'])
        w("Alignments_Kept_Plus_Strand", parse_stats['kept'])
        w("Best_Alns_Fully_In_Censat", cs['fully_censat'])
        w("Best_Alns_Partially_Trimmed", cs['partial_trim'])
        w("Total_Bases_Trimmed_By_Censat", cs['bases_trimmed'])

    print(f"\nResults written to: {args.output}", file=sys.stderr)

    # --- Contig details ---
    if args.contig_details:
        write_contig_details(result['details'], args.contig_details)
        print(f"Per-contig details: {args.contig_details}", file=sys.stderr)

    # --- Per-chromosome stats ---
    if args.per_chrom_stats:
        pcd = write_per_chrom_stats(args.per_chrom_stats, mat_rl, pat_rl,
                                     result['mat_ref_intervals'], result['pat_ref_intervals'], censat)
        print(f"Per-chromosome stats: {args.per_chrom_stats}", file=sys.stderr)
        if not args.no_plots and MATPLOTLIB_AVAILABLE:
            pp = args.per_chrom_stats.rsplit('.', 1)[0] + '_coverage.png'
            r = plot_per_chrom_coverage(pcd, pp)
            if r:
                print(f"Per-chromosome plot: {r}", file=sys.stderr)

    # --- Uncovered BED ---
    if args.uncovered_bed:
        write_uncovered_bed(args.uncovered_bed, mat_rl, pat_rl,
                            result['mat_ref_intervals'], result['pat_ref_intervals'], censat)


if __name__ == '__main__':
    main()
