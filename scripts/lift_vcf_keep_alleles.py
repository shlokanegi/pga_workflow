#!/usr/bin/env python3
"""Lift a VCF's coordinates with a chain, keeping every record's alleles and genotypes as they were called.

    lift_vcf_keep_alleles.py <in.vcf> <chain.gz> <target .fai> <out.vcf> [--crossmap CrossMap]

CrossMap vcf rewrites REF to the target genome's base and drops an ALT that then equals REF, which leaves
records with an empty ALT whose genotypes point at alleles that no longer exist (IGV refuses them). Here
each record's REF span [POS-1, POS-1+len(REF)) is lifted as an interval (CrossMap bed), and the record is
kept, with only CHROM and POS changed, when every lifted piece of the span is on one target sequence and on
the + strand; POS is the lifted start of the span. A span crossing an indel between the two genomes or a
chain gap is kept (it lifts to a different length, or in pieces), counted in the summary. REF may then
differ from the target bases: the alleles stay those of the original call.
Other records go to <out.vcf>.unmap with the reason. ##contig lines are rewritten from the target .fai.
"""
import argparse
import os
import subprocess
import tempfile


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("vcf")
    ap.add_argument("chain")
    ap.add_argument("fai")
    ap.add_argument("out")
    ap.add_argument("--crossmap", default="CrossMap")
    a = ap.parse_args()

    header, records = [], []
    with open(a.vcf) as fh:
        for line in fh:
            if line.startswith("#"):
                header.append(line)
            else:
                records.append(line.rstrip("\n").split("\t"))
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(a.out))) as tmp:
        src, dst = f"{tmp}/spans.bed", f"{tmp}/spans.lifted.bed"
        with open(src, "w") as fh:
            for i, r in enumerate(records):
                s = int(r[1]) - 1
                fh.write(f"{r[0]}\t{s}\t{s + len(r[3])}\t{i}\t0\t+\n")
        subprocess.run([a.crossmap, "bed", a.chain, src, dst], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        hits = {}
        with open(dst) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                hits.setdefault(int(f[3]), []).append((f[0], int(f[1]), int(f[2]), f[5]))
    contigs = []
    with open(a.fai) as fh:
        for line in fh:
            f = line.split("\t")
            contigs.append(f"##contig=<ID={f[0]},length={f[1]}>\n")
    kept, why, changed = [], {}, 0
    unmap = []
    for i, r in enumerate(records):
        h = hits.get(i, [])
        reason = None
        if not h:
            reason = "no_chain"
        elif len({x[0] for x in h}) > 1:
            reason = "split_across_sequences"
        elif any(x[3] != "+" for x in h):
            reason = "minus_strand"
        if reason:
            why[reason] = why.get(reason, 0) + 1
            unmap.append("\t".join(r) + f"\t# {reason}\n")
            continue
        if len(h) > 1 or h[0][2] - h[0][1] != len(r[3]):
            changed += 1
        kept.append((h[0][0], min(x[1] for x in h) + 1, i))
    used = {c for c, _, _ in kept}
    with open(a.out, "w") as fh:
        for line in header:
            if line.startswith("##contig="):
                continue
            if line.startswith("#CHROM"):
                fh.writelines(c for c in contigs if c.split(",")[0][13:] in used)
                fh.write(f"##liftover=lift_vcf_keep_alleles.py {os.path.basename(a.chain)}: CHROM/POS lifted, "
                         "REF/ALT/genotypes as called (REF may differ from this genome)\n")
            fh.write(line)
        for c, pos, i in sorted(kept):
            r = records[i]
            fh.write("\t".join([c, str(pos)] + r[2:]) + "\n")
    with open(a.out + ".unmap", "w") as fh:
        fh.writelines(unmap)
    print(f"{len(records)} records: {len(kept)} lifted ({changed} of them span an indel or chain gap); not lifted: "
          + (", ".join(f"{k} {v}" for k, v in sorted(why.items())) or "none"))


if __name__ == "__main__":
    main()
