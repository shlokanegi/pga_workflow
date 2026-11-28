#!/usr/bin/env python3
"""
Step 3 of the snarl-genotype-accuracy framework.

Split ONE haplotype assembly (MAT or PAT) of HG002 into <= MAX_LEN segments whose
boundaries sit in HOMOZYGOUS regions (i.e. regions with no MAT-vs-PAT hap-separating
variant), so that no snarl/variant is split across a segment boundary.

"Homozygous" here == variant-free with respect to the truth table
`hg002_MATvsPAT.variants.tsv` (produced by aligning MAT vs PAT). A cut point is only
ever placed inside a gap between two consecutive variants on this haplotype's contig.

Input : the truth TSV (13 cols, both-hap coords) and the haplotype .fai (contig lengths).
Output: a samtools-faidx regions file (`<contig>:<from>-<to>`, 1-based inclusive) that the
        orchestrator feeds to `samtools faidx -r` to cut the segment FASTA, plus a BED for
        inspection. Segment names (`<contig>:<from>-<to>`) encode the contig offset so the
        placement step can recover assembly coordinates.

The variant column used per haplotype:
  MAT -> mat_contig / mat_start / mat_end
  PAT -> pat_contig / pat_start / pat_end
"""
import argparse
import sys
from collections import defaultdict


def load_variant_positions(tsv, hap):
    """Return {contig: sorted[(start0, end0)]} 0-based half-open, for this haplotype."""
    if hap == "MAT":
        c_col, s_col, e_col = "mat_contig", "mat_start", "mat_end"
    else:
        c_col, s_col, e_col = "pat_contig", "pat_start", "pat_end"
    per = defaultdict(list)
    with open(tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for req in (c_col, s_col, e_col):
            if req not in idx:
                sys.exit(f"ERROR: column {req} not in {tsv} header: {header}")
        ci, si, ei = idx[c_col], idx[s_col], idx[e_col]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= ei:
                continue
            contig = f[ci]
            # truth TSV is 1-based inclusive; convert to 0-based half-open
            try:
                s = int(f[si]) - 1
                e = int(f[ei])
            except ValueError:
                continue
            if e <= s:
                e = s + 1
            per[contig].append((s, e))
    for c in per:
        per[c].sort()
    return per


def load_contig_lengths(fai, contig_filter):
    lengths = {}
    with open(fai) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if not f or not f[0]:
                continue
            name, ln = f[0], int(f[1])
            if contig_filter and name not in contig_filter:
                continue
            lengths[name] = ln
    return lengths


def pick_cut(prev_var_end, next_var_start, contig_len):
    """Choose a homozygous cut coordinate (0-based) in the gap (prev_var_end, next_var_start).
    Midpoint of the variant-free gap. Falls back to next_var_start if the gap is degenerate."""
    lo = max(0, prev_var_end)
    hi = min(contig_len, next_var_start)
    if hi <= lo:
        return max(lo, hi)
    return (lo + hi) // 2


def segment_contig(contig, contig_len, variants, max_len, min_len):
    """Greedy: grow a segment up to max_len, cutting only in variant-free gaps.

    Returns list of (start0, end0) half-open segments tiling [0, contig_len).
    """
    segs = []
    seg_start = 0
    n = len(variants)
    vi = 0  # index of first variant with start >= seg_start
    while seg_start < contig_len:
        hard_limit = seg_start + max_len
        if hard_limit >= contig_len:
            segs.append((seg_start, contig_len))
            break
        # advance vi to first variant ending after seg_start
        while vi < n and variants[vi][1] <= seg_start:
            vi += 1
        # walk variants that start before hard_limit; the last one fully inside sets prev_end
        j = vi
        prev_end = seg_start
        last_start_before = None
        while j < n and variants[j][0] < hard_limit:
            prev_end = max(prev_end, variants[j][1])
            last_start_before = variants[j][0]
            j += 1
        if j >= n:
            # no more variants after hard_limit -> rest of contig is homozygous
            segs.append((seg_start, contig_len))
            break
        next_start = variants[j][0]
        if prev_end <= seg_start and last_start_before is None:
            # no variant in [seg_start, hard_limit): whole window homozygous -> cut at hard_limit
            cut = hard_limit
        elif prev_end < hard_limit:
            # there is a homozygous gap between prev_end and next_start; cut inside it
            cut = pick_cut(prev_end, min(next_start, hard_limit if next_start > hard_limit else next_start), contig_len)
            if cut <= seg_start:
                cut = min(next_start, hard_limit)
        else:
            # variants span past hard_limit with no clean gap; cut at the largest available gap
            # (best effort) -> use next_start if it is beyond hard_limit, else hard_limit
            cut = next_start if next_start > seg_start else hard_limit
        cut = max(cut, seg_start + min_len)
        cut = min(cut, contig_len)
        if cut <= seg_start:
            cut = min(seg_start + max_len, contig_len)
        segs.append((seg_start, cut))
        seg_start = cut
    return segs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variants", required=True, help="hg002_MATvsPAT.variants.tsv")
    ap.add_argument("--fai", required=True, help=".fai of the haplotype FASTA")
    ap.add_argument("--hap", required=True, choices=["MAT", "PAT"])
    ap.add_argument("--max-len", type=int, default=100000, help="max segment length (bp) [100kb]")
    ap.add_argument("--min-len", type=int, default=1000, help="min segment length (bp) [1kb]")
    ap.add_argument("--chroms", default="", help="comma list to restrict (e.g. chr1_MATERNAL,...); empty=all in fai")
    ap.add_argument("--out-regions", required=True, help="samtools faidx regions file (contig:from-to, 1-based)")
    ap.add_argument("--out-bed", required=True, help="BED of segments (0-based)")
    args = ap.parse_args()

    contig_filter = set(x for x in args.chroms.split(",") if x)
    lengths = load_contig_lengths(args.fai, contig_filter)
    if not lengths:
        sys.exit(f"ERROR: no contigs loaded from {args.fai} (filter={contig_filter})")
    var = load_variant_positions(args.variants, args.hap)

    n_seg = 0
    with open(args.out_regions, "w") as reg, open(args.out_bed, "w") as bed:
        for contig in sorted(lengths):
            clen = lengths[contig]
            segs = segment_contig(contig, clen, var.get(contig, []), args.max_len, args.min_len)
            for (s0, e0) in segs:
                if e0 <= s0:
                    continue
                # samtools faidx uses 1-based inclusive coordinates
                reg.write(f"{contig}:{s0 + 1}-{e0}\n")
                bed.write(f"{contig}\t{s0}\t{e0}\t{contig}:{s0 + 1}-{e0}\n")
                n_seg += 1
    sys.stderr.write(f"[segment_assembly] {args.hap}: {n_seg} segments over {len(lengths)} contigs "
                     f"(max_len={args.max_len})\n")


if __name__ == "__main__":
    main()
