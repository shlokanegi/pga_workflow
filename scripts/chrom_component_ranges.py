#!/usr/bin/env python3
"""Each chromosome's node-ID ranges from the graph's connected components.

A chromosome is the component(s) holding its reference path. Every node is labelled with its component (edges
from the graph's GFA L lines, scipy connected_components), each component takes the chromosome of the reference
path nodes in it, and each chromosome's nodes are summarised as ID ranges. Compared with the CHM13-span blocks
(chrom_node_ranges.tsv) and with split_anchors_by_chrom.py's rule (a chromosome owns up to the next one's first
node), it reports how many nodes each rule places differently.

Inputs: --nodes (one node ID per line), --edges (two node IDs per line), --ref-gaf (`vg paths -S <ref> -A`).
Output (--out): chrom<TAB>lo<TAB>hi, one row per contiguous ID run of the chromosome's nodes (runs broken only by
another component's nodes; IDs absent from the graph do not break a run). Fails if a component holds two
chromosomes' reference nodes.
"""
import argparse
import re
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--nodes", required=True)
ap.add_argument("--edges", required=True)
ap.add_argument("--ref-gaf", required=True)
ap.add_argument("--ranges", help="chrom_node_ranges.tsv, to compare with")
ap.add_argument("--out", required=True)
a = ap.parse_args()

def log(*x):
    print(*x, file=sys.stderr, flush=True)

nodes = np.fromfile(a.nodes, dtype=np.int64, sep=" ")
edges = np.fromfile(a.edges, dtype=np.int64, sep=" ").reshape(-1, 2)
n = int(max(nodes.max(), edges.max())) + 1
log(f"{len(nodes):,} nodes, {len(edges):,} edges, IDs up to {n - 1:,}")
g = coo_matrix((np.ones(len(edges), dtype=np.int8), (edges[:, 0], edges[:, 1])), shape=(n, n)).tocsr()
del edges
ncomp, label = connected_components(g, directed=False)
del g
is_node = np.zeros(n, dtype=bool)
is_node[nodes] = True
comps = np.unique(label[nodes])
log(f"{len(comps):,} components with nodes")

# chromosome of each component, from the reference path nodes in it
FRAGMENT = re.compile(r"\[[^\]]*\]$")
comp_chrom = {}
ref_nodes = {}
for line in open(a.ref_gaf):
    f = line.split("\t", 6)
    if len(f) < 6:
        continue
    chrom = FRAGMENT.sub("", f[0]).split("#")[-1]
    ids = np.fromiter((int(x) for x in re.findall(r"\d+", f[5])), dtype=np.int64)
    ref_nodes.setdefault(chrom, []).append(ids)
    for c in np.unique(label[ids]):
        c = int(c)
        if comp_chrom.setdefault(c, chrom) != chrom:
            sys.exit(f"ERROR: component {c} holds reference nodes of {comp_chrom[c]} and {chrom}")
chroms = sorted(ref_nodes, key=lambda c: min(int(x.min()) for x in ref_nodes[c]))
log(f"{len(comp_chrom)} components hold reference nodes, of {len(chroms)} chromosomes")

# label every node with its chromosome (index into chroms; -1 = component without reference nodes)
cidx = {c: i for i, c in enumerate(chroms)}
comp_to_idx = np.full(ncomp, -1, dtype=np.int32)
for c, chrom in comp_chrom.items():
    comp_to_idx[c] = cidx[chrom]
node_chrom = comp_to_idx[label[nodes]]
order = np.argsort(nodes)
ids_sorted = nodes[order]
ch_sorted = node_chrom[order]

# contiguous runs (over the sorted node IDs present) of one chromosome
brk = np.flatnonzero(np.diff(ch_sorted) != 0) + 1
starts = np.concatenate(([0], brk))
ends = np.concatenate((brk, [len(ids_sorted)]))
runs = [(int(ch_sorted[s]), int(ids_sorted[s]), int(ids_sorted[e - 1]), int(e - s)) for s, e in zip(starts, ends)]
with open(a.out, "w") as out:
    for ci, lo, hi, cnt in runs:
        if ci >= 0:
            out.write(f"{chroms[ci]}\t{lo}\t{hi}\n")
per = {}
for ci, lo, hi, cnt in runs:
    per.setdefault(ci, []).append((lo, hi, cnt))
for i, chrom in enumerate(chroms):
    r = per.get(i, [])
    log(f"{chrom}\t{len(r)} ID run(s): " + ", ".join(f"{lo:,}-{hi:,} ({cnt:,} nodes)" for lo, hi, cnt in r))
un = per.get(-1, [])
log(f"nodes in components without reference nodes: {sum(c for _, _, c in un):,} in {len(un)} run(s)"
    + ("; e.g. " + ", ".join(f"{lo:,}-{hi:,} ({cnt:,})" for lo, hi, cnt in un[:8]) if un else ""))

# compare with the CHM13-span blocks and with split_anchors_by_chrom.py's rule
if a.ranges:
    rows = [l.split("\t") for l in open(a.ranges) if l.strip()]
    rows = sorted(((r[0], int(r[1]), int(r[2])) for r in rows), key=lambda r: r[1])
    span_lo = np.array([r[1] for r in rows]); span_hi = np.array([r[2] for r in rows])
    span_idx = np.array([cidx.get(r[0], -2) for r in rows])
    k = np.searchsorted(span_lo, ids_sorted, side="right") - 1
    inside = (k >= 0) & (ids_sorted <= span_hi[np.clip(k, 0, None)])
    by_span = np.where(inside, span_idx[np.clip(k, 0, None)], -1)
    by_next = span_idx[np.clip(k, 0, None)]          # owns up to the next chromosome's first node; lowest owns below
    for name, other in (("CHM13-span blocks", by_span), ("blocks extended to the next chromosome", by_next)):
        diff = other != ch_sorted
        log(f"{name}: {int(diff.sum()):,} nodes placed differently from the components")
        if diff.any():
            pairs = {}
            for x, y in zip(ch_sorted[diff], other[diff]):
                key = (chroms[x] if x >= 0 else "none", chroms[y] if y >= 0 else "none")
                pairs[key] = pairs.get(key, 0) + 1
            for (x, y), cnt in sorted(pairs.items(), key=lambda kv: -kv[1])[:12]:
                log(f"    component says {x}, rule says {y}: {cnt:,} nodes")
