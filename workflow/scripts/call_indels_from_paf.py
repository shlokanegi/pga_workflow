#!/usr/bin/env python3
"""
Call small indel errors (1bp to <max_size) from a PAF file with cs tags.
Only uses primary alignments (tp:A:P).

Outputs:
  - TSV with per-indel details
  - Summary TSV with counts per contig/alignment
"""

import argparse
import sys
import gzip
from collections import defaultdict


def parse_cs_tag(cs_string):
    """
    Parse a cs tag into operations.
    :N = match, *XY = sub, +seq = ins, -seq = del
    """
    ops = []
    i = 0
    while i < len(cs_string):
        if cs_string[i] == ':':
            j = i + 1
            while j < len(cs_string) and cs_string[j].isdigit():
                j += 1
            ops.append(('M', int(cs_string[i+1:j])))
            i = j
        elif cs_string[i] == '*':
            ops.append(('S', (cs_string[i+1], cs_string[i+2])))
            i += 3
        elif cs_string[i] == '+':
            j = i + 1
            while j < len(cs_string) and cs_string[j].isalpha():
                j += 1
            ops.append(('I', cs_string[i+1:j]))
            i = j
        elif cs_string[i] == '-':
            j = i + 1
            while j < len(cs_string) and cs_string[j].isalpha():
                j += 1
            ops.append(('D', cs_string[i+1:j]))
            i = j
        else:
            i += 1
    return ops


def call_indels_from_paf(paf_path, min_size=1, max_size=50):
    """
    Parse PAF and extract indels where min_size <= len < max_size
    from primary alignments.
    """
    indels = []

    open_fn = gzip.open if paf_path.endswith('.gz') else open
    with open_fn(paf_path, 'rt') as f:
        for line in f:
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 12:
                continue

            qname = fields[0]
            qlen = int(fields[1])
            qstart = int(fields[2])
            qend = int(fields[3])
            strand = fields[4]
            tname = fields[5]
            tlen = int(fields[6])
            tstart = int(fields[7])
            tend = int(fields[8])
            nmatch = int(fields[9])
            alen = int(fields[10])
            mapq = int(fields[11])

            # Only primary alignments
            tp = None
            cs = None
            for tag in fields[12:]:
                if tag.startswith('tp:A:'):
                    tp = tag[5]
                elif tag.startswith('cs:Z:'):
                    cs = tag[5:]

            if tp != 'P':
                continue
            if cs is None:
                continue

            ops = parse_cs_tag(cs)
            ref_pos = tstart
            query_pos = qstart
            aln_identity = nmatch / alen if alen > 0 else 0

            for op, val in ops:
                if op == 'M':
                    ref_pos += val
                    query_pos += val
                elif op == 'S':
                    ref_pos += 1
                    query_pos += 1
                elif op == 'I':
                    seq = val
                    indel_len = len(seq)
                    if min_size <= indel_len < max_size:
                        indels.append({
                            'chrom': tname,
                            'start': ref_pos,
                            'end': ref_pos,
                            'indel_type': 'INS',
                            'indel_len': indel_len,
                            'seq': seq.upper(),
                            'contig': qname,
                            'contig_len': qlen,
                            'strand': strand,
                            'mapq': mapq,
                            'aln_ref_start': tstart,
                            'aln_ref_end': tend,
                            'aln_identity': aln_identity,
                        })
                    query_pos += indel_len
                elif op == 'D':
                    seq = val
                    indel_len = len(seq)
                    if min_size <= indel_len < max_size:
                        indels.append({
                            'chrom': tname,
                            'start': ref_pos,
                            'end': ref_pos + indel_len,
                            'indel_type': 'DEL',
                            'indel_len': indel_len,
                            'seq': seq.upper(),
                            'contig': qname,
                            'contig_len': qlen,
                            'strand': strand,
                            'mapq': mapq,
                            'aln_ref_start': tstart,
                            'aln_ref_end': tend,
                            'aln_identity': aln_identity,
                        })
                    ref_pos += indel_len

    indels.sort(key=lambda x: (x['chrom'], x['start']))
    return indels


def write_tsv(indels, output_path):
    header = [
        'chrom', 'start', 'end', 'indel_type', 'indel_len', 'seq',
        'contig', 'contig_len', 'strand', 'mapq',
        'aln_ref_start', 'aln_ref_end', 'aln_identity'
    ]
    with open(output_path, 'w') as f:
        f.write('\t'.join(header) + '\n')
        for ind in indels:
            row = [
                ind['chrom'], str(ind['start']), str(ind['end']),
                ind['indel_type'], str(ind['indel_len']), ind['seq'],
                ind['contig'], str(ind['contig_len']),
                ind['strand'], str(ind['mapq']),
                str(ind['aln_ref_start']), str(ind['aln_ref_end']),
                f"{ind['aln_identity']:.4f}"
            ]
            f.write('\t'.join(row) + '\n')


def main():
    parser = argparse.ArgumentParser(
        description="Call small indels (1bp to <max_size) from PAF cs tags, primary alignments only")
    parser.add_argument("paf", help="Input PAF file (with cs tags)")
    parser.add_argument("-o", "--output-prefix", required=True,
                        help="Output prefix for TSV files")
    parser.add_argument("--min-size", type=int, default=1,
                        help="Minimum indel size in bp [1]")
    parser.add_argument("--max-size", type=int, default=50,
                        help="Maximum indel size (exclusive) in bp [50]")
    args = parser.parse_args()

    print(f"Parsing PAF: {args.paf}", file=sys.stderr)
    print(f"Indel size range: {args.min_size} to <{args.max_size} bp", file=sys.stderr)

    indels = call_indels_from_paf(args.paf, min_size=args.min_size, max_size=args.max_size)

    n_del = sum(1 for x in indels if x['indel_type'] == 'DEL')
    n_ins = sum(1 for x in indels if x['indel_type'] == 'INS')
    print(f"Found {len(indels)} indels: {n_del} DEL, {n_ins} INS", file=sys.stderr)

    # Size distribution summary
    for itype in ['DEL', 'INS']:
        sizes = [x['indel_len'] for x in indels if x['indel_type'] == itype]
        if sizes:
            print(f"  {itype}: {len(sizes)} total, median {sorted(sizes)[len(sizes)//2]} bp, "
                  f"range {min(sizes)}-{max(sizes)} bp", file=sys.stderr)
            # Size bins
            for lo, hi, label in [(1,1,'1bp'), (2,5,'2-5bp'), (6,10,'6-10bp'),
                                   (11,20,'11-20bp'), (21,49,'21-49bp')]:
                cnt = sum(1 for s in sizes if lo <= s <= hi)
                print(f"    {label}: {cnt}", file=sys.stderr)

    tsv_all = f"{args.output_prefix}.indels.all.tsv"
    write_tsv(indels, tsv_all)
    print(f"Wrote TSV (all): {tsv_all}", file=sys.stderr)

    tsv_del = f"{args.output_prefix}.indels.DEL.tsv"
    write_tsv([x for x in indels if x['indel_type'] == 'DEL'], tsv_del)
    print(f"Wrote TSV (DEL): {tsv_del} ({n_del})", file=sys.stderr)

    tsv_ins = f"{args.output_prefix}.indels.INS.tsv"
    write_tsv([x for x in indels if x['indel_type'] == 'INS'], tsv_ins)
    print(f"Wrote TSV (INS): {tsv_ins} ({n_ins})", file=sys.stderr)


if __name__ == "__main__":
    main()
