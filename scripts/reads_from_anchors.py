#!/usr/bin/env python3
"""Each chromosome's reads FASTA: the reads its anchors TSV names (its #read lines), pulled from the full
reads FASTA in ONE sequential pass for all chromosomes.

    reads_from_anchors.py --full E821.fasta --anchors '<dir>/{chrom}.anchors.tsv' \
        --out '<dir>/{chrom}.reads.fasta' --chrom chr1 --chrom chr2 ...

Fetching each chromosome's reads by name (samtools faidx -r) made one random read of the full FASTA per
read, ~20 reads a second on the shared filesystem; reading the file once from start to end runs at its
sequential speed. A read named by several chromosomes' anchors goes to each of them. Writes <out>.partial
and renames it when done; exits 1 unless every named read was found exactly once.
"""
import argparse
import os
import sys


def named_reads(path):
    """The read names in an anchors TSV's #read table, which comes before the first A row."""
    names = []
    with open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b"#read\t"):
                names.append(line.rstrip(b"\n").split(b"\t")[2])
            elif not line.startswith(b"#"):
                break
    return names


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", required=True)
    ap.add_argument("--anchors", required=True, help="path with {chrom}")
    ap.add_argument("--out", required=True, help="path with {chrom}")
    ap.add_argument("--chrom", action="append", required=True)
    a = ap.parse_args()

    targets = {}
    wanted = {}
    for k, chrom in enumerate(a.chrom):
        names = named_reads(a.anchors.format(chrom=chrom))
        wanted[chrom] = len(set(names))
        for name in set(names):
            targets.setdefault(name, []).append(k)
        print(f"{chrom}: {wanted[chrom]:,} reads named", file=sys.stderr)
    outs = [open(a.out.format(chrom=c) + ".partial", "wb", buffering=1 << 22) for c in a.chrom]
    found = [0] * len(a.chrom)
    seen = set()
    current = ()
    with open(a.full, "rb", buffering=1 << 24) as fh:
        for line in fh:
            if line.startswith(b">"):
                name = line[1:].split(None, 1)[0]
                current = targets.get(name, ())
                if current:
                    if name in seen:
                        sys.exit(f"ERROR: read {name.decode()} appears twice in {a.full}")
                    seen.add(name)
                    for k in current:
                        found[k] += 1
            for k in current:
                outs[k].write(line)
    for f in outs:
        f.close()
    bad = 0
    for k, chrom in enumerate(a.chrom):
        print(f"{chrom}: {found[k]:,} of {wanted[chrom]:,} reads extracted", file=sys.stderr)
        if found[k] != wanted[chrom]:
            bad += 1
    if bad:
        sys.exit(f"ERROR: {bad} chromosomes are missing reads")
    for chrom in a.chrom:
        os.replace(a.out.format(chrom=chrom) + ".partial", a.out.format(chrom=chrom))


if __name__ == "__main__":
    main()
