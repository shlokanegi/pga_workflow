#!/usr/bin/env python3
"""Copy the site-level anchor statistics onto their VCF records.

vg-call writes gqn and reliability per SITE into the anchors TSV, and the VCF's ID
column is that site's snarl, so the two join on snarl with no coordinate maths. gqn
already reaches the VCF as FORMAT/GQN; reliability does not reach it at all. Both are
written here as INFO so a single `bcftools view -i` expression can filter on either.

INFO/ANCHOR_GQN is therefore a deliberate duplicate of FORMAT/GQN. The two are compared
as the file is written and any disagreement is reported, which doubles as a check that
the snarl join landed on the right rows.

Run before the liftover, not after: annotating the source VCF lets Picard carry the
fields onto every lifted haplotype, instead of needing one annotation pass per output.
"""

import argparse
import sys

import pysam


def load_site_stats(anchors_path):
    """snarl -> (gqn, reliability) from the anchors TSV's A rows.

    Layout is `A node snarl slot allele gqn explained reliability`. Both values are
    site-level and repeat across the site's slots, so the first row for a snarl wins.
    vg-call writes '.' for a gqn it could not normalise, which is not the same as 0.
    """
    stats = {}
    with open(anchors_path) as handle:
        for line in handle:
            if not line.startswith("A\t"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            snarl = f[2]
            if snarl in stats:
                continue
            gqn = None if f[5] == "." else float(f[5])
            reliability = None if f[7] == "." else float(f[7])
            stats[snarl] = (gqn, reliability)
    return stats


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--anchors", required=True, help="vg-call anchors TSV")
    ap.add_argument("--vcf-in", required=True)
    ap.add_argument("--vcf-out", required=True, help="bgzipped output")
    a = ap.parse_args()

    stats = load_site_stats(a.anchors)
    print(f"anchors: {len(stats):,} unique snarls", file=sys.stderr)

    vcf_in = pysam.VariantFile(a.vcf_in)
    header = vcf_in.header
    header.add_meta("INFO", items=[
        ("ID", "ANCHOR_GQN"), ("Number", "1"), ("Type", "Float"),
        ("Description", "Site-level normalised genotype quality, joined from the "
                        "anchors TSV on the snarl in the ID column. Signed in [-1,1]: "
                        "negative means the linkage layer called against the reads. "
                        "Duplicates FORMAT/GQN so INFO-level filters can use it."),
    ])
    header.add_meta("INFO", items=[
        ("ID", "RELIABILITY"), ("Number", "1"), ("Type", "Float"),
        ("Description", "Site's mean read score over the reads it emitted, each read "
                        "counted once across both pins and both slots; the quantity "
                        "--phase-min-q thresholds. Ceiling is phred(--mismap-min). Low "
                        "exactly where reads cannot tell the site's alleles apart."),
    ])

    vcf_out = pysam.VariantFile(a.vcf_out, "wz", header=header)

    n = matched = 0
    gqn_agree = gqn_differ = 0
    examples = []
    for rec in vcf_in:
        n += 1
        hit = stats.get(rec.id)
        if hit is None:
            vcf_out.write(rec)
            continue
        matched += 1
        gqn, reliability = hit
        if gqn is not None:
            rec.info["ANCHOR_GQN"] = gqn
            vcf_gqn = rec.samples[0].get("GQN")
            if vcf_gqn is not None:
                if abs(vcf_gqn - gqn) <= 1e-3:
                    gqn_agree += 1
                else:
                    gqn_differ += 1
                    if len(examples) < 5:
                        examples.append((rec.chrom, rec.pos, rec.id, vcf_gqn, gqn))
        if reliability is not None:
            rec.info["RELIABILITY"] = reliability
        vcf_out.write(rec)

    vcf_out.close()
    vcf_in.close()

    print(f"records            {n:,}", file=sys.stderr)
    print(f"snarl matched      {matched:,} ({100 * matched / n:.2f}%)", file=sys.stderr)
    print(f"unmatched          {n - matched:,}", file=sys.stderr)
    print(f"GQN agrees         {gqn_agree:,}", file=sys.stderr)
    print(f"GQN differs        {gqn_differ:,}", file=sys.stderr)
    for e in examples:
        print(f"  differ {e}", file=sys.stderr)


if __name__ == "__main__":
    main()
