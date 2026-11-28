#!/usr/bin/env python3
"""
Surgically fix an extended anchors JSON so shasta2 seats every anchor on a REAL base.

Background
----------
shasta2 (via test_shasta2.py `convert`, run with --k 0) seats each anchor on a read at a
SINGLE position taken from `read_start` only (it ignores `read_end`):
    forward (strand 0): position = read_start                (the anchor's first base)
    reverse (strand 1): position = readLength - read_start    (MarkerInfo::reverseComplement)
and it requires each oriented read's anchor positions to be STRICTLY increasing
(Journeys.cpp), else: "Invalid Journey ... two anchors at the same position".

For a reverse anchor stored as [read_start, read_end) in the revcomp frame, `L - read_start`
is the anchor's forward EXCLUSIVE-END (one past its last base). When a reverse anchor abuts a
forward anchor (read entering a shared node from opposite sides), the reverse anchor's
forward-end equals the forward anchor's forward-start -> same position -> shasta2 error, even
though the intervals don't overlap.

Fix
---
Seat reverse anchors on their LAST real base instead of the exclusive boundary: for strand 1,
`read_start += 1` (and `read_end += 1` to keep the interval well-formed; shasta2 ignores end,
so this is cosmetic but keeps start < end for 0/1 bp anchors). Forward anchors are untouched.

This resolves forward<->reverse ABUTMENT collisions. It does NOT resolve same-start
duplicates (two same-strand anchors at the same read_start, e.g. a read-based het duplicating
a snarl anchor) -- pass --reads-fasta to REPORT any residual same-position collisions so you
know whether a position-dedup is still needed.

Usage
-----
  python fix_reverse_anchor_boundary.py --in anchors.jsonl --out anchors.fixed.jsonl \
      [--reads-fasta subregion.fasta]     # fasta only needed for the collision report
"""

import argparse
import json
import sys


def load_read_lengths(path):
    lengths = {}
    name = None
    n = 0
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = n
                name = line[1:].split()[0]
                n = 0
            else:
                n += len(line.strip())
        if name is not None:
            lengths[name] = n
    return lengths


def count_position_collisions(data, read_lens):
    """Per read, seated position = start (s0) / L-start (s1); count entries landing on an
    already-occupied position (shasta2's exact collision criterion)."""
    occ = {}
    collisions = 0
    for _ap, reads in data:
        for e in reads:
            rid, strand, start = e[0], e[1], e[2]
            L = read_lens.get(rid)
            if L is None:
                continue
            pos = start if strand == 0 else L - start
            s = occ.setdefault(rid, set())
            if pos in s:
                collisions += 1
            else:
                s.add(pos)
    return collisions


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inp", required=True, help="input extended.jsonl")
    ap.add_argument("--out", required=True, help="output extended.jsonl (fixed)")
    ap.add_argument("--reads-fasta", default=None,
                    help="optional; if given, report same-position collisions before/after")
    args = ap.parse_args()

    with open(args.inp) as f:
        data = json.load(f)

    read_lens = load_read_lengths(args.reads_fasta) if args.reads_fasta else {}
    if read_lens:
        before = count_position_collisions(data, read_lens)

    # --- the fix: reverse anchors get read_start (+ read_end) += 1 -----------------------
    n_reverse = 0
    for _ap, reads in data:
        for e in reads:
            if e[1] == 1:            # strand 1 (reverse)
                e[2] += 1            # read_start += 1  -> seat on the anchor's last real base
                e[3] += 1            # read_end   += 1  -> keep interval well-formed
                n_reverse += 1

    with open(args.out, "w") as f:
        json.dump(data, f)

    n_anchors = len(data)
    n_entries = sum(len(reads) for _ap, reads in data)
    print(f"anchors={n_anchors} read_entries={n_entries} reverse_entries_shifted={n_reverse}",
          file=sys.stderr)
    if read_lens:
        after = count_position_collisions(data, read_lens)
        print(f"same-position collisions: before={before} after={after}", file=sys.stderr)
        if after:
            print(f"  NOTE: {after} residual same-position collisions remain (same-start "
                  f"duplicates) -- these need a position-dedup, not the +1.", file=sys.stderr)


if __name__ == "__main__":
    main()
