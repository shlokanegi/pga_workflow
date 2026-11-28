#!/usr/bin/env python3
"""
Map PGA assembly anchors to HG002 diploid reference coordinates using PAF alignments.

For each anchor in each chunk or regional run AssemblyDetails CSV:
1. Get the anchor's position on its contig (from AssemblyDetails)
2. Get the anchor's snarl path (from AnchorsFromJson.csv)
3. Project contig position to reference position via PAF CIGAR alignment

Chunked layout: run_dir/<chunk>/shasta/<shasta-param>/
Regional layout: run_dir/shasta/ShastaRun/ (fixed; not affected by --shasta-param).
  Regional contig names are the chain id only (e.g. 1-0-0-P0), matching PAF query names.

Outputs:
- TSV with full details (anchor_id, snarl_path, contig, contig_pos, ref_chrom, ref_pos, etc.)
- BED for IGV visualization (ref_chrom, ref_start, ref_end, label)
"""

import argparse
import bisect
import csv
import re
import os
import sys
import subprocess
import tempfile
from collections import defaultdict

# Regional runs always use this directory: region_dir/shasta/ShastaRun/
REGIONAL_SHASTA_DIRNAME = 'ShastaRun'


def parse_anchors_from_json(path):
    """Parse AnchorsFromJson.csv: snarl_path -> (fwd_id, rev_id)"""
    mapping = {}  # shasta_id (e.g. "0") -> snarl_path
    with open(path) as f:
        for line in f:
            parts = line.strip().split(',')
            if len(parts) < 3:
                continue
            snarl_path = parts[0]
            fwd = parts[1]  # e.g. "0+" or "Discarded due to coverage"
            rev = parts[2]  # e.g. "0-" or coverage number
            if fwd.endswith('+'):
                fwd_id = fwd[:-1]  # strip +
                mapping[fwd_id] = snarl_path
            if rev.endswith('-'):
                rev_id = rev[:-1]  # strip -
                mapping[rev_id] = snarl_path
    return mapping


def parse_assembly_details(path, chunk_id, regional=False):
    """Parse AssemblyDetails-X.csv, return list of anchor records on contigs.

    Chunked: contig is "{chunk_id}#{chain}" (must match PAF).
    Regional: contig is the chain id only (e.g. 1-0-0-P0).
    """
    anchors = []
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            if row['Type'] != 'E':  # only anchor entries (E), skip segments (S)
                continue
            anchor_id_raw = row['Anchor id']
            if not anchor_id_raw:
                continue
            anchor_id = anchor_id_raw.rstrip('+-')
            anchor_orient = anchor_id_raw[-1] if anchor_id_raw[-1] in '+-' else '+'
            chain = row['Chain']
            contig_name = chain if regional else f"{chunk_id}#{chain}"
            seq_begin = int(row['Sequence begin'])
            seq_end = int(row['Sequence end'])
            coverage = row.get('Coverage', '')
            anchors.append({
                'anchor_id': anchor_id,
                'anchor_orient': anchor_orient,
                'anchor_id_raw': anchor_id_raw,
                'chain': chain,
                'contig': contig_name,
                'contig_start': seq_begin,
                'contig_end': seq_end,
                'coverage': coverage,
            })
    return anchors


def parse_cigar(cigar_str):
    """Parse CIGAR string into list of (length, op) tuples."""
    return [(int(x[:-1]), x[-1]) for x in re.findall(r'\d+[MIDNSHP=X]', cigar_str)]


def build_contig_to_ref_map(cigar_ops, ref_start, strand, query_len, q_offset=0):
    """
    Build a mapping function: contig_position -> reference_position.

    Returns a list of (query_consumed, ref_consumed, query_pos, ref_pos) blocks
    that can be binary-searched.
    """
    # q coordinates are base indices in the alignment's orientation (forward query for '+', its reverse
    # complement for '-'); minimap2's cg:Z covers only the aligned part, so start at the aligned offset.
    blocks = []
    q_pos = q_offset
    r_pos = ref_start

    for length, op in cigar_ops:
        if op in ('M', '=', 'X'):
            blocks.append((q_pos, q_pos + length, r_pos, r_pos + length))
            q_pos += length
            r_pos += length
        elif op == 'I':
            q_pos += length
        elif op == 'D':
            r_pos += length
        elif op in ('S', 'H'):
            if op == 'S':
                q_pos += length
        elif op == 'N':
            r_pos += length

    return blocks


def project_base(blocks, contig_base, strand, query_len, qstarts=None):
    """Reference base aligned to query BASE contig_base (0-based, forward query), or None."""
    q = contig_base if strand == '+' else query_len - 1 - contig_base
    if qstarts is not None:   # blocks are in increasing q order: binary search instead of a linear scan
        i = bisect.bisect_right(qstarts, q) - 1
        return blocks[i][2] + (q - blocks[i][0]) if i >= 0 and q < blocks[i][1] else None
    for q_start, q_end, r_start, r_end in blocks:
        if q_start <= q < q_end:
            return r_start + (q - q_start)
    return None


def project_interval(blocks, contig_start, contig_end, strand, query_len, qstarts=None):
    """Project [contig_start, contig_end) through its first and last base -> (ref_start, ref_end) or None.
    (Projecting the exclusive end as if it were a base lost anchors on a contig's last base.)"""
    last = contig_end - 1 if contig_end > contig_start else contig_start
    a = project_base(blocks, contig_start, strand, query_len, qstarts)
    b = project_base(blocks, last, strand, query_len, qstarts)
    if a is None or b is None:
        return None
    return min(a, b), max(a, b) + 1


def parse_paf(paf_path):
    """
    Parse PAF file, return dict: contig_name -> list of alignments.
    Each alignment: {ref_chrom, ref_start, ref_end, strand, query_len,
                     query_start, query_end, mapq, tp, cigar_blocks}
    """
    alignments = defaultdict(list)
    with open(paf_path) as f:
        for line in f:
            fields = line.strip().split('\t')
            contig = fields[0]
            query_len = int(fields[1])
            query_start = int(fields[2])
            query_end = int(fields[3])
            strand = fields[4]
            ref_chrom = fields[5]
            ref_start = int(fields[7])
            ref_end = int(fields[8])
            mapq = int(fields[11])

            tp = 'P'
            cigar = None
            for tag in fields[12:]:
                if tag.startswith('tp:A:'):
                    tp = tag[5:]
                elif tag.startswith('cg:Z:'):
                    cigar = tag[5:]

            if cigar is None:
                continue

            cigar_ops = parse_cigar(cigar)
            blocks = build_contig_to_ref_map(cigar_ops, ref_start, strand, query_len,
                                             query_start if strand == '+' else query_len - query_end)

            alignments[contig].append({
                'ref_chrom': ref_chrom,
                'ref_start': ref_start,
                'ref_end': ref_end,
                'strand': strand,
                'query_len': query_len,
                'query_start': query_start,
                'query_end': query_end,
                'mapq': mapq,
                'tp': tp,
                'blocks': blocks,
            })
    return alignments


def run_liftover(records, chain_path, liftover_bin, min_match):
    """
    Liftover mapped records using UCSC liftOver.
    Returns dict: record_index -> (new_chrom, new_start, new_end) for successfully lifted records.
    """
    mapped_indices = []
    with tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False) as tmp_in:
        tmp_in_path = tmp_in.name
        for i, rec in enumerate(records):
            if rec['ref_chrom'] == '.':
                continue
            # BED: chrom start end name(=index)
            tmp_in.write(f"{rec['ref_chrom']}\t{rec['ref_start']}\t{rec['ref_end']}\t{i}\n")
            mapped_indices.append(i)

    tmp_out_path = tmp_in_path + '.lifted'
    tmp_unmapped_path = tmp_in_path + '.unmapped'

    try:
        cmd = [
            liftover_bin,
            f'-minMatch={min_match}',
            tmp_in_path,
            chain_path,
            tmp_out_path,
            tmp_unmapped_path,
        ]
        result = subprocess.run(cmd, capture_output=True, text=True)
        if result.returncode != 0:
            print(f"liftOver stderr:\n{result.stderr}", file=sys.stderr)
            raise RuntimeError(f"liftOver failed with return code {result.returncode}")

        # Parse lifted output
        lifted = {}
        with open(tmp_out_path) as f:
            for line in f:
                parts = line.strip().split('\t')
                idx = int(parts[3])
                lifted[idx] = (parts[0], int(parts[1]), int(parts[2]))

        # Count unmapped
        n_unmapped = 0
        with open(tmp_unmapped_path) as f:
            for line in f:
                if not line.startswith('#'):
                    n_unmapped += 1

        print(f"  Liftover: {len(lifted)}/{len(mapped_indices)} records lifted, "
              f"{n_unmapped} unmapped", file=sys.stderr)
        return lifted

    finally:
        for p in (tmp_in_path, tmp_out_path, tmp_unmapped_path):
            if os.path.exists(p):
                os.unlink(p)


def discover_shasta_jobs(run_dir, shasta_param, chunks, regional_mode):
    """
    Return (layout_name, list of (chunk_label, shasta_dir)).

    Chunked: run_dir/<n>/shasta/<shasta_param>/
    Regional: run_dir/shasta/ShastaRun/
    """
    shasta_regional = os.path.join(run_dir, 'shasta', REGIONAL_SHASTA_DIRNAME)

    if chunks is not None:
        jobs = []
        for c in chunks:
            sd = os.path.join(run_dir, str(c), 'shasta', shasta_param)
            jobs.append((str(c), sd))
        return 'chunked', jobs

    if regional_mode:
        if not os.path.isdir(shasta_regional):
            print(f"Regional mode: missing directory {shasta_regional}", file=sys.stderr)
            sys.exit(1)
        return 'regional', [('.', shasta_regional)]

    digit_chunks = sorted(
        int(d) for d in os.listdir(run_dir)
        if d.isdigit()
        and os.path.isdir(os.path.join(run_dir, d, 'shasta', shasta_param))
    )
    if digit_chunks:
        jobs = [
            (str(c), os.path.join(run_dir, str(c), 'shasta', shasta_param))
            for c in digit_chunks
        ]
        return 'chunked', jobs

    if os.path.isdir(shasta_regional):
        return 'regional', [('.', shasta_regional)]

    print(
        f"No Shasta output found under {run_dir!r} (tried chunk "
        f"*/shasta/{shasta_param} and shasta/{REGIONAL_SHASTA_DIRNAME}).",
        file=sys.stderr,
    )
    sys.exit(1)


def main():
    parser = argparse.ArgumentParser(description='Map PGA anchors to reference coordinates')
    parser.add_argument('--run-dir', required=True, help='Run directory: chunk subdirs (chunked) or regional root with shasta/')
    parser.add_argument('--paf', required=True, help='PAF file with contig-to-reference alignments')
    parser.add_argument('--shasta-param', default='ShastaRun_p0.25_k16_c10', help='Shasta subdirectory under each chunk (chunked only; regional uses ShastaRun)')
    parser.add_argument('--chunks', nargs='*', type=int, default=None, help='Chunk IDs to process (chunked only; default: all discovered)')
    parser.add_argument('--regional-mode', action='store_true', help='Force regional layout: run_dir/shasta/ShastaRun/')
    parser.add_argument('--liftover-chain', default=None,
                        help='Chain file for liftover (e.g. hg002v1.1_to_CHM13v2.0.chain.gz). '
                             'If provided, output coords will be in the target reference.')
    parser.add_argument('--target-ref', default=None,
                        help='Name of the target reference (e.g. CHM13v2.0). Used in output labels.')
    parser.add_argument('--liftover-bin', default='liftOver',
                        help='Path to UCSC liftOver binary (default: liftOver)')
    parser.add_argument('--liftover-minmatch', default=0.95, type=float,
                        help='liftOver -minMatch parameter (default: 0.95)')
    parser.add_argument('--out-tsv', required=True, help='Output TSV path')
    parser.add_argument('--out-bed', required=True, help='Output BED path')
    parser.add_argument('--primary-only', action='store_true',
                        help='Only write records whose PAF alignment is primary (tp:A:P). '
                             'Secondary (tp:A:S) and inversion (tp:A:I) alignments are dropped '
                             'from both TSV and BED, regardless of mapq. Unmapped anchors '
                             '(ref_chrom=".") are still written to TSV.')
    args = parser.parse_args()

    if args.liftover_chain and not args.target_ref:
        parser.error('--target-ref is required when --liftover-chain is provided')

    print(f"Parsing PAF: {args.paf}", file=sys.stderr)
    paf_alignments = parse_paf(args.paf)
    print(f"  Loaded alignments for {len(paf_alignments)} contigs", file=sys.stderr)

    layout, jobs = discover_shasta_jobs(
        args.run_dir,
        args.shasta_param,
        args.chunks,
        args.regional_mode,
    )
    n_jobs = len(jobs)
    print(f"Layout: {layout} — processing {n_jobs} Shasta job(s)", file=sys.stderr)

    all_records = []
    stats = {'anchors': 0, 'mapped': 0, 'unmapped_no_aln': 0, 'unmapped_no_cigar': 0}

    for ji, (chunk_label, shasta_dir) in enumerate(jobs):
        if not os.path.isdir(shasta_dir):
            continue

        afj_path = os.path.join(shasta_dir, 'AnchorsFromJson.csv')
        if not os.path.exists(afj_path):
            continue
        anchor_to_snarl = parse_anchors_from_json(afj_path)

        for fname in sorted(os.listdir(shasta_dir)):
            if not fname.startswith('AssemblyDetails-') or not fname.endswith('.csv'):
                continue
            ad_path = os.path.join(shasta_dir, fname)
            anchors = parse_assembly_details(
                ad_path, chunk_label, regional=(layout == 'regional'))

            for anc in anchors:
                stats['anchors'] += 1
                snarl_path = anchor_to_snarl.get(anc['anchor_id'], '')

                alns = paf_alignments.get(anc['contig'], [])
                if not alns:
                    stats['unmapped_no_aln'] += 1
                    all_records.append({
                        **anc, 'snarl_path': snarl_path,
                        'ref_chrom': '.', 'ref_start': '.', 'ref_end': '.',
                        'aln_strand': '.', 'aln_type': '.', 'mapq': '.',
                    })
                    continue

                mapped = False
                for aln in alns:
                    if anc['contig_start'] < aln['query_start'] or anc['contig_end'] > aln['query_end']:
                        continue

                    proj = project_interval(
                        aln['blocks'], anc['contig_start'], anc['contig_end'], aln['strand'], aln['query_len'],
                        aln.setdefault('qstarts', [b[0] for b in aln['blocks']]))

                    if proj is not None:
                        mapped = True
                        r_start, r_end = proj
                        all_records.append({
                            **anc, 'snarl_path': snarl_path,
                            'ref_chrom': aln['ref_chrom'],
                            'ref_start': r_start,
                            'ref_end': r_end,
                            'aln_strand': aln['strand'],
                            'aln_type': aln['tp'],
                            'mapq': aln['mapq'],
                        })

                if not mapped:
                    stats['unmapped_no_cigar'] += 1
                    all_records.append({
                        **anc, 'snarl_path': snarl_path,
                        'ref_chrom': '.', 'ref_start': '.', 'ref_end': '.',
                        'aln_strand': '.', 'aln_type': '.', 'mapq': '.',
                    })
                else:
                    stats['mapped'] += 1

        if layout == 'chunked' and (ji + 1) % 10 == 0:
            print(f"  Processed {ji + 1}/{n_jobs} chunks", file=sys.stderr)

    print(f"\nWriting {len(all_records)} records", file=sys.stderr)
    print(f"  Anchors: {stats['anchors']}", file=sys.stderr)
    print(f"  Mapped to ref: {stats['mapped']}", file=sys.stderr)
    print(f"  Unmapped (no alignment): {stats['unmapped_no_aln']}", file=sys.stderr)
    print(f"  Unmapped (outside CIGAR): {stats['unmapped_no_cigar']}", file=sys.stderr)

    # Liftover to target reference if requested
    if args.liftover_chain:
        print(f"\nLifting over to {args.target_ref} using {args.liftover_chain}", file=sys.stderr)
        lifted = run_liftover(all_records, args.liftover_chain, args.liftover_bin, args.liftover_minmatch)
        for i, rec in enumerate(all_records):
            if i in lifted:
                rec['ref_chrom'], rec['ref_start'], rec['ref_end'] = lifted[i]
            elif rec['ref_chrom'] != '.':
                # Was mapped to HG002 but liftover failed — mark unmapped
                rec['ref_chrom'] = '.'
                rec['ref_start'] = '.'
                rec['ref_end'] = '.'
                rec['aln_strand'] = '.'
                rec['aln_type'] = '.'
                rec['mapq'] = '.'

    # Ensure output directories exist
    os.makedirs(os.path.dirname(args.out_tsv), exist_ok=True)
    os.makedirs(os.path.dirname(args.out_bed), exist_ok=True)

    tsv_header = [
        'chunk', 'contig', 'chain', 'anchor_id_raw', 'snarl_path',
        'contig_start', 'contig_end', 'coverage',
        'ref_chrom', 'ref_start', 'ref_end',
        'aln_strand', 'aln_type', 'mapq'
    ]

    from collections import defaultdict as _dd
    anchor_key_to_best_mapq = _dd(lambda: -1)
    for rec in all_records:
        if rec['ref_chrom'] == '.':
            continue
        key = (rec['contig'], rec['anchor_id_raw'])
        mq = int(rec['mapq']) if rec['mapq'] != '.' else -1
        if mq > anchor_key_to_best_mapq[key]:
            anchor_key_to_best_mapq[key] = mq

    n_primary_kept = 0
    n_nonprimary_dropped = 0

    with open(args.out_tsv, 'w') as tsv_f, open(args.out_bed, 'w') as bed_f:
        track_name = f"PGA_anchors_{args.target_ref}" if args.target_ref else "PGA_anchors"
        bed_f.write(f'track name="{track_name}" itemRgb="On"\n')
        tsv_f.write('\t'.join(tsv_header) + '\n')

        for rec in all_records:
            is_mapped = rec['ref_chrom'] != '.'
            is_best = False
            mq = -1
            if is_mapped:
                key = (rec['contig'], rec['anchor_id_raw'])
                mq = int(rec['mapq']) if rec['mapq'] != '.' else -1
                best_mq = anchor_key_to_best_mapq[key]
                is_best = (mq == best_mq)

            if args.primary_only and is_mapped and rec['aln_type'] != 'P':
                n_nonprimary_dropped += 1
                continue
            if args.primary_only and is_mapped and rec['aln_type'] == 'P':
                n_primary_kept += 1

            chunk = rec['contig'].split('#', 1)[0] if '#' in rec['contig'] else '.'
            tsv_f.write('\t'.join([
                chunk, rec['contig'], rec['chain'], rec['anchor_id_raw'],
                rec['snarl_path'],
                str(rec['contig_start']), str(rec['contig_end']),
                str(rec['coverage']),
                str(rec['ref_chrom']), str(rec['ref_start']), str(rec['ref_end']),
                str(rec['aln_strand']), str(rec['aln_type']), str(rec['mapq']),
            ]) + '\n')

            if is_mapped:
                color = '0,0,255' if is_best else '255,0,0'
                label = f"{rec['anchor_id_raw']}|{rec['contig']}|{rec['aln_type']}|cov={rec['coverage']}"
                r_start = rec['ref_start']
                r_end = rec['ref_end']
                bed_f.write(f"{rec['ref_chrom']}\t{r_start}\t{r_end}\t{label}\t"
                            f"{mq}\t{rec['aln_strand']}\t{r_start}\t{r_end}\t{color}\n")

    if args.primary_only:
        print(f"  --primary-only (tp:A:P): kept {n_primary_kept} primary records, "
              f"dropped {n_nonprimary_dropped} non-primary mapped records", file=sys.stderr)

    print(f"Wrote: {args.out_tsv}", file=sys.stderr)
    print(f"Wrote: {args.out_bed}", file=sys.stderr)


if __name__ == '__main__':
    main()
