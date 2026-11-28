#!/usr/bin/env python3
"""chrom<TAB>first_node<TAB>last_node from reference paths as GAF (`vg paths -x G -S REF -A`) on stdin.

The chromosome is the path name's last '#' field, without a [start-end] fragment suffix; fragments
of one chromosome are merged. Rows are sorted by first_node. Exits non-zero if two chromosomes'
blocks overlap, because then a node ID would not say which chromosome it is on.
"""

import re
import sys

FRAGMENT = re.compile(r"\[[^\]]*\]$")
NODE = re.compile(r"\d+")

blocks = {}
for line in sys.stdin:
    f = line.split("\t", 6)
    if len(f) < 6:
        continue
    chrom = FRAGMENT.sub("", f[0]).split("#")[-1]
    ids = [int(x) for x in NODE.findall(f[5])]
    if not ids:
        continue
    lo, hi = min(ids), max(ids)
    if chrom in blocks:
        lo, hi = min(lo, blocks[chrom][0]), max(hi, blocks[chrom][1])
    blocks[chrom] = (lo, hi)

if not blocks:
    sys.exit("ERROR: no reference paths on stdin")

rows = sorted(blocks.items(), key=lambda kv: kv[1][0])
bad = [(a[0], b[0]) for a, b in zip(rows, rows[1:]) if a[1][1] >= b[1][0]]
if bad:
    sys.exit("ERROR: node-ID blocks overlap for " + ", ".join(f"{x}/{y}" for x, y in bad))

for chrom, (lo, hi) in rows:
    print(f"{chrom}\t{lo}\t{hi}")
print(f"{len(rows)} chromosomes, blocks disjoint", file=sys.stderr)
