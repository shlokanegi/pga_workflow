#!/usr/bin/env python3
"""Write a GFA without segment sequences, for viewing in Bandage.

    gfa_to_nosequence.py <in.gfa> <out.gfa> [<segments.fasta>]

Every S line gets "*" for its sequence, with LN:i: set to the segment's length, in the same layout
as shasta2's own Assembly-Final-NoSequence.gfa. All other lines and tags are copied unchanged.

The length comes from, in order: the FASTA record of the same name (when a FASTA is given), the
sequence on the S line, or the S line's existing LN:i: tag. Shasta2's Assembly-Pseudo.gfa already
writes "*" for its long pseudo-contigs, with an LN:i: that is an estimate; Assembly-Pseudo.fasta
holds their actual sequence, so give it as <segments.fasta> to get the actual lengths.
"""
import sys


def fasta_lengths(path):
    lengths = {}
    name = None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name is not None:
                lengths[name] += len(line.strip())
    return lengths


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    in_gfa, out_gfa = sys.argv[1], sys.argv[2]
    lengths = fasta_lengths(sys.argv[3]) if len(sys.argv) == 4 else {}
    segments = from_fasta = 0
    with open(in_gfa) as fin, open(out_gfa, "w") as fout:
        for line in fin:
            if not line.startswith("S\t"):
                fout.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            name, seq, tags = fields[1], fields[2], fields[3:]
            old_ln = next((t for t in tags if t.startswith("LN:i:")), None)
            if name in lengths:
                length = lengths[name]
                from_fasta += 1
            elif seq != "*":
                length = len(seq)
            elif old_ln is not None:
                length = int(old_ln[5:])
            else:
                sys.exit(f"segment {name} has no sequence, no LN:i: tag and no FASTA record")
            tags = [t for t in tags if not t.startswith("LN:i:")]
            fout.write("\t".join(["S", name, "*", f"LN:i:{length}"] + tags) + "\n")
            segments += 1
    if lengths and from_fasta != len(lengths):
        print(f"warning: {len(lengths) - from_fasta} FASTA records have no segment in {in_gfa}",
              file=sys.stderr)
    print(f"wrote {out_gfa}: {segments} segments ({from_fasta} lengths from the FASTA)")


if __name__ == "__main__":
    main()
