#!/usr/bin/env python3
"""Rewrite a vg-call anchors TSV so its pin offsets reach shasta2 as the junctions they describe.

    fix_pin_offsets.py <in.tsv[.gz]> <read_lengths.tsv> <out.tsv[.gz]> [--drop-collisions]

A .gz input or output is read or written gzipped, anything else as plain text. <read_lengths.tsv> is
read name, tab, length per line: a reads FASTA's .fai works. The workflow runs this in its vg call
step (rules vg_call and vg_call_wholegenome) on every call it makes.

The TSV gives each pin as the index of the last base before it, read in the site's direction
(strand 0: the pin follows base `offset`; strand 1: it precedes base `offset`). Shasta2 places an
anchor at a junction, the number of bases before it in the oriented read, and moves it to the other
strand as (read length - position). vgcall_anchors_to_json.py passes the strand-0 offset through and
writes strand 1 as (length - 1 - offset), the base index, so every pin lands one base short of its
junction. On one strand that is a uniform shift; across strands it is 2 bp, and two pins that are
2 bp apart on opposite strands reach shasta2 at the same position ("Invalid Journey ... Two anchors
at the same position of an oriented read").

So that the unchanged converter emits junctions:
    strand 0: offset + 1   (converter keeps it: the junction after the base)
    strand 1: offset - 1   (converter writes length - 1 - (offset - 1) = length - offset)
A pin at the very end of a read (strand 0 after its last base, strand 1 before its first) has no
read sequence past it and would land on position = length, which the converter rejects; those
R rows are dropped and counted.

Then checks the output as shasta2 will see it: every converted position inside the read, and no two
pins of one read at the same junction. Pins that still share a junction after the shift (two anchors
truly at one read position, e.g. 2 pins in 2 reads of 765 million in E821's whole-genome call on the
gref-realigned graph) make it exit 1; with --drop-collisions their R rows are instead removed from the
output (that read's pins at that junction; it keeps its other anchors), listed with their anchors, and
the output is checked again.
"""
import gzip
import os
import sys
from collections import defaultdict

src, lens_path, dst = sys.argv[1:4]
drop_collisions = "--drop-collisions" in sys.argv[4:]


def open_tsv(path, mode, gz=None):
    """gzip for a .gz path (or gz=True), plain text otherwise."""
    if path.endswith(".gz") if gz is None else gz:
        return gzip.open(path, mode, compresslevel=3) if "w" in mode else gzip.open(path, mode)
    return open(path, mode)



lens = {}
with open(lens_path) as fh:
    for line in fh:
        f = line.split("\t")
        if len(f) >= 2 and f[1].strip().isdigit():
            lens[f[0]] = int(f[1])

names = {}
junctions = defaultdict(list)          # read id -> junctions in the strand-0 frame, as shasta2 sees them
n_r = n_shift = n_end0 = n_end1 = 0
note_written = False
with open_tsv(src, "rt") as fh, open_tsv(dst, "wt") as out:
    for line in fh:
        if line[0] == "#":
            if line.startswith("#read\t"):
                _, i, nm = line.rstrip("\n").split("\t", 2)
                names[i] = nm
            elif not note_written and not line.startswith("#anchors-version"):
                out.write("#note\tgapfix: offsets rewritten by scripts/fix_pin_offsets.py "
                          "(strand 0 +1, strand 1 -1) so that vgcall_anchors_to_json.py emits junction positions "
                          "for shasta2; R rows for pins at a read's very end are dropped\n")
                note_written = True
            out.write(line)
            continue
        if line[0] != "R":
            out.write(line)
            continue
        n_r += 1
        f = line.rstrip("\n").split("\t")
        rid, strand, off = f[1], int(f[2]), int(f[3])
        L = lens.get(names.get(rid))
        if L is None:
            sys.exit(f"ERROR: no length for read id {rid} ({names.get(rid)!r})")
        new = off + 1 if strand == 0 else off - 1
        if strand == 0 and new >= L:
            n_end0 += 1
            continue
        if strand == 1 and new < 0:
            n_end1 += 1
            continue
        f[3] = str(new)
        n_shift += 1
        out.write("\t".join(f) + "\n")
        # converter: strand 0 -> new, strand 1 -> L-1-new; shasta2 strand-0 frame: strand 1 -> L - (L-1-new)
        conv = new if strand == 0 else L - 1 - new
        assert 0 <= conv < L, (rid, strand, off, L)
        junctions[rid].append(new if strand == 0 else new + 1)

dups = 0
reads_dup = 0
for rid, v in junctions.items():
    d = len(v) - len(set(v))
    dups += d
    reads_dup += d > 0
print(f"R rows {n_r:,}; rewritten {n_shift:,}; dropped end-of-read pins: strand 0 {n_end0:,}, strand 1 {n_end1:,}")
print(f"pins sharing a junction with another pin of the same read: {dups:,} (in {reads_dup:,} reads)")
if dups and drop_collisions:
    from collections import Counter
    bad = {rid: {j for j, n in Counter(v).items() if n > 1} for rid, v in junctions.items() if len(v) != len(set(v))}
    del junctions
    tmp = dst + ".tmp"
    dropped = []
    anchor = None
    with open_tsv(dst, "rt") as fh, open_tsv(tmp, "wt", gz=dst.endswith(".gz")) as out:
        for line in fh:
            if line[0] == "A":
                anchor = line.rstrip("\n")
            elif line[0] == "R":
                f = line.split("\t", 4)
                rid, strand, off = f[1], int(f[2]), int(f[3])
                if rid in bad and (off if strand == 0 else off + 1) in bad[rid]:
                    dropped.append((names.get(rid, rid), anchor, line.rstrip("\n")))
                    continue
            out.write(line)
    os.replace(tmp, dst)
    for name, a, r in dropped:
        print(f"dropped: read {name} | {a} | {r}")
    print(f"--drop-collisions: removed {len(dropped):,} R rows at {sum(map(len, bad.values())):,} shared junctions "
          f"in {len(bad):,} reads")
    sys.exit(0)
sys.exit(1 if dups else 0)
