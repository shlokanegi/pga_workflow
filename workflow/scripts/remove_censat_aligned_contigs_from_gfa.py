#!/usr/bin/env python3

"""
remove_censat_aligned_contigs_from_gfa.py

Reads:
  1) censat BED file (regions on reference)
  2) PAF file (contig -> reference alignments)
  3) GFA file

Removes all contigs from the GFA that have ANY alignment overlapping
any censat BED region.

Outputs:
  - text file listing removed contig names
  - filtered GFA with those contigs (and any L lines touching them) removed

Usage:
  python remove_censat_aligned_contigs_from_gfa.py \
      --bed censat.bed \
      --paf alignments.paf \
      --gfa input.gfa \
      --out-gfa output.filtered.gfa \
      --out-removed removed_contigs.txt
"""

import argparse
from collections import defaultdict

def parse_bed(bed_path):
    """Return dict: chrom -> list of (start, end) intervals."""
    bed = defaultdict(list)
    with open(bed_path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip().split("\t")
            if len(parts) < 3:
                continue
            chrom = parts[0]
            start = int(parts[1])
            end = int(parts[2])
            bed[chrom].append((start, end))

    # sort intervals for faster overlap checks
    for chrom in bed:
        bed[chrom].sort()
    return bed


def intervals_overlap(a_start, a_end, b_start, b_end):
    return not (a_end <= b_start or b_end <= a_start)


def hits_censat(chrom, aln_start, aln_end, bed_intervals):
    """Return True if alignment overlaps any BED interval on that chrom."""
    if chrom not in bed_intervals:
        return False

    for b_start, b_end in bed_intervals[chrom]:
        # early exit if BED interval starts beyond alignment
        if b_start >= aln_end:
            break
        if intervals_overlap(aln_start, aln_end, b_start, b_end):
            return True
    return False


def parse_paf_and_find_contigs(paf_path, bed_intervals):
    """Return set of contig names that overlap censat regions."""
    bad_contigs = set()

    with open(paf_path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip().split("\t")
            if len(parts) < 12:
                continue

            # PAF fields
            qname = parts[0]
            qstart = int(parts[2])
            qend = int(parts[3])
            tname = parts[5]
            tstart = int(parts[7])
            tend = int(parts[8])

            if hits_censat(tname, tstart, tend, bed_intervals):
                bad_contigs.add(qname)

    return bad_contigs


def filter_gfa(gfa_path, bad_contigs, out_gfa_path):
    """Write new GFA without S/L lines touching bad contigs."""
    kept_lines = []

    with open(gfa_path) as f:
        for line in f:
            if not line.strip():
                continue

            parts = line.rstrip().split("\t")
            rec_type = parts[0]

            if rec_type == "S":
                seg_name = parts[1]
                if seg_name in bad_contigs:
                    continue

            elif rec_type == "L":
                from_seg = parts[1]
                to_seg = parts[3]
                if from_seg in bad_contigs or to_seg in bad_contigs:
                    continue

            kept_lines.append(line)

    with open(out_gfa_path, "w") as out:
        for line in kept_lines:
            out.write(line)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bed", required=True, help="Censat BED file")
    ap.add_argument("--paf", required=True, help="PAF alignments file")
    ap.add_argument("--gfa", required=True, help="Input GFA")
    ap.add_argument("--out-gfa", required=True, help="Filtered GFA output")
    ap.add_argument("--out-removed", required=True, help="Removed contig list")
    args = ap.parse_args()

    bed_intervals = parse_bed(args.bed)
    bad_contigs = parse_paf_and_find_contigs(args.paf, bed_intervals)

    # write removed contigs
    with open(args.out_removed, "w") as out:
        for c in sorted(bad_contigs):
            out.write(c + "\n")

    filter_gfa(args.gfa, bad_contigs, args.out_gfa)

    print(f"Removed {len(bad_contigs)} contigs")


if __name__ == "__main__":
    main()
