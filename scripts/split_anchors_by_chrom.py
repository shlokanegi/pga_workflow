#!/usr/bin/env python3
"""Cut chromosomes out of a whole-genome vg-call anchors TSV (and, optionally, its VCF).

The anchors file has no contig column. Each chromosome is its own graph component with its own
block of node IDs, so a chromosome is the A rows (and their R rows) whose node falls in its block.
--ranges gives each chromosome's block as the first node ID it owns; it owns everything up to the
next chromosome's first node.

Each output is a valid anchors file of the same version: every header line, then only the #read
lines that chromosome's R rows use, with their original ids (the converter looks ids up by value),
and #reads-interned set to that count. A `#split` line records the cut; consumers skip unknown
'#' lines.

--chrom may repeat: all the chromosomes are cut in the same two passes over the input, and --out
(and --vcf-out) must then contain {chrom}. Memory is one set of read ids per chromosome rather
than the chromosomes' rows.

--vcf splits the whole-genome VCF the same way, by its CHROM column, every header line going to
each output. A record whose snarl (its ID, e.g. >96335358>96335360, or >96335358>96335360_0 for a
block record) has a node outside its
chromosome's block refuses the cut, which would mean the blocks are not chromosomes.
--check-vcf does that check alone, on one chromosome's own VCF (one --chrom only).
"""

import argparse
import bisect
import re
import sys


def load_ranges(path):
    starts, chroms = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            chrom, first = line.split("\t")[:2]
            chroms.append(chrom)
            starts.append(int(first))
    order = sorted(range(len(starts)), key=lambda i: starts[i])
    return [starts[i] for i in order], [chroms[i] for i in order]


def chrom_block(ranges_path, chrom):
    """[lo, hi) of node IDs owned by chrom. A component's off-reference nodes can sit outside its
    reference path's span, so each chromosome owns up to the next one's first node, and the lowest
    owns everything below it."""
    starts, chroms = load_ranges(ranges_path)
    if chrom not in chroms:
        sys.exit(f"ERROR: {chrom} is not in {ranges_path}")
    i = chroms.index(chrom)
    lo = starts[i] if i > 0 else 0
    hi = starts[i + 1] if i + 1 < len(starts) else float("inf")
    return lo, hi


def check_vcf_records(path, blocks, out_pattern=None):
    """Count each chromosome's records, refusing any whose snarl leaves its block; with out_pattern,
    also write each wanted chromosome's records, after the whole header, to its own file."""
    n_rec = {c: 0 for c in blocks}
    n_out = {c: 0 for c in blocks}
    header = []
    outs = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                header.append(line)
                continue
            fields = line.split("\t", 3)
            chrom = fields[0]
            if chrom not in blocks:
                continue
            lo, hi = blocks[chrom]
            n_rec[chrom] += 1
            # Only the node IDs (each after > or <): block records add a suffix of their own, e.g. >77330739>77333041_0.
            if any(not lo <= int(x) < hi for x in re.findall(r"[<>](\d+)", fields[2])):
                n_out[chrom] += 1
            if out_pattern is not None:
                if chrom not in outs:
                    outs[chrom] = open(out_pattern.replace("{chrom}", chrom), "w")
                    outs[chrom].writelines(header)
                outs[chrom].write(line)
    for fh in outs.values():
        fh.close()
    for chrom in blocks:
        lo, hi = blocks[chrom]
        if n_rec[chrom] == 0:
            sys.exit(f"ERROR: {path} has no {chrom} records; is {chrom} the VCF's contig name?")
        if n_out[chrom]:
            sys.exit(f"ERROR: {n_out[chrom]} of {n_rec[chrom]} {chrom} VCF records have snarl nodes outside [{lo}, {hi})")
        print(f"{chrom}: all {n_rec[chrom]} VCF records' snarls inside [{lo}, {hi})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--anchors", required=True, help="whole-genome anchors TSV")
    ap.add_argument("--ranges", required=True, help="chrom<TAB>first_node<TAB>last_node, one block per chromosome")
    ap.add_argument("--chrom", required=True, action="append", help="chromosome to cut (may repeat)")
    ap.add_argument("--out", required=True, help="output anchors TSV; with several --chrom, a path with {chrom}")
    ap.add_argument("--vcf", help="whole-genome VCF to split by CHROM alongside the anchors (needs --vcf-out)")
    ap.add_argument("--vcf-out", help="output VCF per chromosome, a path with {chrom}")
    ap.add_argument("--check-vcf", help="this chromosome's VCF; every record's snarl must lie in the block")
    a = ap.parse_args()

    chroms = list(dict.fromkeys(a.chrom))
    if len(chroms) > 1 and "{chrom}" not in a.out:
        sys.exit("ERROR: with several --chrom, --out must contain {chrom}")
    if a.check_vcf and len(chroms) > 1:
        sys.exit("ERROR: --check-vcf takes one chromosome's VCF; use --vcf/--vcf-out with several --chrom")
    if bool(a.vcf) != bool(a.vcf_out) or (a.vcf_out and "{chrom}" not in a.vcf_out):
        sys.exit("ERROR: --vcf needs --vcf-out, a path with {chrom}")
    blocks = {c: chrom_block(a.ranges, c) for c in chroms}

    if a.check_vcf:
        check_vcf_records(a.check_vcf, blocks)
    if a.vcf:
        check_vcf_records(a.vcf, blocks, a.vcf_out)

    # The block owning a node: the chromosome with the largest first node at or below it (the lowest
    # chromosome also owns everything below its first node), kept only if it is being cut.
    starts, all_chroms = load_ranges(a.ranges)
    wanted = set(chroms)

    def owner(node):
        c = all_chroms[max(0, bisect.bisect_right(starts, node) - 1)]
        return c if c in wanted else None

    keep_ids = {c: set() for c in chroms}
    n_anchor = {c: 0 for c in chroms}
    n_read = {c: 0 for c in chroms}
    current = None
    with open(a.anchors) as fh:
        for line in fh:
            c = line[0]
            if c == "A":
                current = owner(int(line.split("\t", 2)[1]))
                if current:
                    n_anchor[current] += 1
            elif c == "R" and current:
                keep_ids[current].add(line.split("\t", 2)[1])
                n_read[current] += 1

    empty = [c for c in chroms if n_anchor[c] == 0]
    if empty:
        sys.exit(f"ERROR: no anchors in the node blocks of {', '.join(empty)}")

    outs = {c: open(a.out.replace("{chrom}", c), "w") for c in chroms}
    try:
        with open(a.anchors) as fh:
            current = None
            for line in fh:
                c = line[0]
                if c == "#":
                    if line.startswith("#read\t"):
                        rid = line.split("\t", 2)[1]
                        for chrom in chroms:
                            if rid in keep_ids[chrom]:
                                outs[chrom].write(line)
                    elif line.startswith("#reads-interned\t"):
                        for chrom in chroms:
                            lo, hi = blocks[chrom]
                            outs[chrom].write(f"#split\tchrom={chrom} nodes=[{lo},{hi}) from={a.anchors}\n")
                            outs[chrom].write(f"#reads-interned\t{len(keep_ids[chrom])}\n")
                    else:
                        for out in outs.values():
                            out.write(line)
                elif c == "A":
                    current = owner(int(line.split("\t", 2)[1]))
                    if current:
                        outs[current].write(line)
                elif c == "R" and current:
                    outs[current].write(line)
    finally:
        for out in outs.values():
            out.close()

    for chrom in chroms:
        lo, hi = blocks[chrom]
        print(f"{chrom}: nodes [{lo}, {hi}) -> {n_anchor[chrom]} anchors, {n_read[chrom]} read rows, "
              f"{len(keep_ids[chrom])} distinct reads")


if __name__ == "__main__":
    main()
