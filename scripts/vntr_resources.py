#!/usr/bin/env python3
"""The two per-chromosome inputs of VNTR pruning (vntr_pruning_dev stage 3), from the graph:

  --out-walk          the chromosome's reference path as one oriented node walk (>id>id<id...),
                      from its `vg paths -A` GAF line on stdin
  --out-node-lengths  node_id<TAB>length for every node in the chromosome's node-ID block, cut
                      from the whole graph's node lengths with the same block the anchor split uses
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from split_anchors_by_chrom import chrom_block  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ranges", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--node-lengths", required=True, help="node_id<TAB>length for the whole graph")
    ap.add_argument("--out-walk", required=True)
    ap.add_argument("--out-node-lengths", required=True)
    a = ap.parse_args()

    lines = [l for l in sys.stdin if l.strip() and not l.startswith("@")]
    if len(lines) != 1:
        sys.exit(f"ERROR: expected one reference path for {a.chrom} on stdin, got {len(lines)}")
    walk = lines[0].split("\t")[5]
    with open(a.out_walk, "w") as out:
        out.write(walk + "\n")

    lo, hi = chrom_block(a.ranges, a.chrom)
    n = 0
    with open(a.node_lengths) as fh, open(a.out_node_lengths, "w") as out:
        for line in fh:
            if lo <= int(line.split("\t", 1)[0]) < hi:
                out.write(line)
                n += 1
    print(f"{a.chrom}: walk of {walk.count('>') + walk.count('<')} steps, {n} nodes in [{lo}, {hi})")


if __name__ == "__main__":
    main()
