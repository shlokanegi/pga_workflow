#!/usr/bin/env python3
"""Keep a vg-call VCF's records whose site passes the anchor quality filter (filter_quality, norbh):
gqn >= --min-gqn and reliability >= --min-reliability, a missing value failing.

    filter_vcf_by_anchor_quality.py <in.vcf[.gz]> <anchors.anchor_meta.tsv> <out.vcf> [--min-gqn 0.3] [--min-reliability 8.0]

gqn and reliability are the site's (every anchor of a site carries the same values), so a record is judged by the
anchor_meta rows whose snarl is its ID. A record whose site has no anchor fails, as an anchor with a missing value
does. The record's own FORMAT GQN is checked against the anchors' gqn, and disagreements are counted. Works on the
CHM13 VCF and on lifted copies alike (the ID is kept). Writes <out.vcf> and prints the counts by outcome.
"""
import argparse
import gzip


def num(x):
    try:
        return float(x)
    except ValueError:
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("vcf")
    ap.add_argument("anchor_meta")
    ap.add_argument("out")
    ap.add_argument("--min-gqn", type=float, default=0.3)
    ap.add_argument("--min-reliability", type=float, default=8.0)
    a = ap.parse_args()

    site = {}
    with open(a.anchor_meta) as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        i_s, i_g, i_r = cols.index("snarl"), cols.index("gqn"), cols.index("reliability")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            site.setdefault(f[i_s], (num(f[i_g]), num(f[i_r])))

    counts = {"kept": 0, "low_gqn": 0, "low_reliability": 0, "low_both": 0, "missing_gqn": 0, "no_anchor": 0}
    gqn_mismatch = 0
    opener = gzip.open if a.vcf.endswith(".gz") else open
    with opener(a.vcf, "rt") as fh, open(a.out, "w") as out:
        for line in fh:
            if line.startswith("##"):
                out.write(line)
                continue
            if line.startswith("#"):
                out.write(f"##filter_vcf_by_anchor_quality=sites with anchor gqn >= {a.min_gqn} and reliability >= "
                          f"{a.min_reliability} (as filter_quality, norbh), from {a.anchor_meta}\n")
                out.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            q = site.get(f[2])
            if q is None:
                counts["no_anchor"] += 1
                continue
            g, r = q
            fmt = f[8].split(":")
            if "GQN" in fmt and len(f) > 9:
                v = num(f[9].split(":")[fmt.index("GQN")]) if fmt.index("GQN") < len(f[9].split(":")) else None
                if (v is None) != (g is None) or (v is not None and abs(v - g) > 0.001):
                    gqn_mismatch += 1
            if g is None:
                counts["missing_gqn"] += 1
                continue
            lg, lr = g < a.min_gqn, r is None or r < a.min_reliability
            if lg and lr:
                counts["low_both"] += 1
            elif lg:
                counts["low_gqn"] += 1
            elif lr:
                counts["low_reliability"] += 1
            else:
                counts["kept"] += 1
                out.write(line)
    total = sum(counts.values())
    print(f"{total} records: " + ", ".join(f"{k} {v}" for k, v in counts.items())
          + f"; FORMAT GQN differing from the anchors' gqn: {gqn_mismatch}")


if __name__ == "__main__":
    main()
