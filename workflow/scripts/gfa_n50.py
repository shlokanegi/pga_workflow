#!/usr/bin/env python3
"""
Compute a simple N50 (and a few basic size stats) over the SEGMENTS of a GFA assembly.

Segment length is taken from the `LN:i:<len>` tag when present, otherwise from the length of
the sequence field. N50 = the segment length L such that segments of length >= L cover at
least half of the total assembled bases (segments sorted longest-first). L50 = how many
segments that takes.

Usage:
  gfa_n50.py --gfa Assembly-Final.gfa --out Assembly-Final.n50.tsv
"""

import argparse
import sys


def read_segment_lengths(gfa_path):
    """Yield the length of every S (segment) line in the GFA."""
    lengths = []
    with open(gfa_path) as handle:
        for line in handle:
            if not line.startswith("S\t"):
                continue
            fields = line.rstrip("\n").split("\t")
            length = None
            for tag in fields[3:]:            # optional tags, e.g. LN:i:34177
                if tag.startswith("LN:i:"):
                    length = int(tag[len("LN:i:"):])
                    break
            if length is None:                # fall back to the sequence length
                sequence = fields[2] if len(fields) > 2 else "*"
                length = 0 if sequence == "*" else len(sequence)
            lengths.append(length)
    return lengths


def compute_n50(lengths):
    """Return (n50, l50). n50 is 0 for an empty assembly."""
    if not lengths:
        return 0, 0
    lengths_longest_first = sorted(lengths, reverse=True)
    half_total = sum(lengths_longest_first) / 2
    running_total = 0
    for rank, length in enumerate(lengths_longest_first, start=1):
        running_total += length
        if running_total >= half_total:
            return length, rank
    return lengths_longest_first[-1], len(lengths_longest_first)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--gfa", required=True, nargs="+",
                        help="one or more input GFAs; segment lengths are POOLED across all of "
                             "them (a single N50 over the combined set, e.g. all selected chroms)")
    parser.add_argument("--out", required=True, help="output TSV of size stats")
    args = parser.parse_args()

    lengths = []
    for gfa in args.gfa:
        lengths.extend(read_segment_lengths(gfa))
    num_gfas = len(args.gfa)
    num_segments = len(lengths)
    total_bp = sum(lengths)
    n50, l50 = compute_n50(lengths)
    largest_segment_bp = max(lengths) if lengths else 0

    with open(args.out, "w") as handle:
        handle.write("metric\tvalue\n")
        handle.write(f"num_gfas\t{num_gfas}\n")
        handle.write(f"num_segments\t{num_segments}\n")
        handle.write(f"total_bp\t{total_bp}\n")
        handle.write(f"n50\t{n50}\n")
        handle.write(f"l50\t{l50}\n")
        handle.write(f"largest_segment_bp\t{largest_segment_bp}\n")

    print(f"gfas={num_gfas} num_segments={num_segments} total_bp={total_bp} "
          f"n50={n50} l50={l50} largest_segment_bp={largest_segment_bp}", file=sys.stderr)


if __name__ == "__main__":
    main()
