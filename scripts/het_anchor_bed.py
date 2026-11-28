#!/usr/bin/env python3
"""Keep only the heterozygous anchors of an anchor-annotation BED (anchors_to_ref_bed_for_shasta2.py).

    het_anchor_bed.py --bed all_anchors_asm10.sorted.bed --vcf calls.vcf[.gz] \
        --meta <set>/anchors/raw/anchors.anchor_meta.tsv \
        --out all_anchors_asm10.het.sorted.bed [--track-name NAME]

A site is the anchor name up to its first "@s" (<site>@s<slot>@n<node>[@p<pin>]); off-panel sites
(op...) are named the same way. Its zygosity comes from the call that made the anchors:
  - a site with a VCF record (ID <site>, or <site>_0, <site>_1, ... for block records) is
    heterozygous when any of its records has a GT with two different alleles;
  - a site with no record of its own (about half of them, mostly nested sites) is heterozygous when
    the raw anchor set (--meta, before any filtering) has anchors in both slots, and homozygous when
    it has slot 0 only. On sites that do have a record these two rules agree on >98% of sites.
    A site with slot 1 only and no record is left out as unknown: on sites with a record, such
    sites are het only 8-60% of the time.
RBH anchors (<left snarl>@rbh<k>@a<allele>) are read-based het sites and are always kept.
"""
import argparse
import collections
import gzip
import re
import sys


def vcf_het(vcf):
    """Site ID (block suffix removed) -> True if any of the site's records is heterozygous."""
    sites = {}
    with (gzip.open(vcf, "rt") if vcf.endswith(".gz") else open(vcf)) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t", 10)
            site = re.sub(r"_\d+$", "", f[2])
            alleles = {a for a in re.split(r"[|/]", f[9].split(":", 1)[0]) if a != "."}
            sites[site] = sites.get(site, False) or len(alleles) > 1
    return sites


def meta_slots(meta):
    """Site -> set of slots with anchors in the raw anchor set."""
    slots = collections.defaultdict(set)
    with open(meta) as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        i_site, i_slot = cols.index("snarl"), cols.index("slot")
        for line in fh:
            f = line.split("\t")
            slots[f[i_site]].add(f[i_slot])
    return slots


def zygosity(site, het, slots):
    if site in het:
        return "het" if het[site] else "hom"
    s = slots.get(site)
    if not s:
        return "unknown"
    if len(s) > 1:
        return "het"
    return "hom" if s == {"0"} else "unknown"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bed", required=True)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--meta", required=True, help="the anchor set's raw anchor_meta.tsv")
    ap.add_argument("--out", required=True)
    ap.add_argument("--track-name", default="shasta2_anchors_het")
    a = ap.parse_args()

    het, slots = vcf_het(a.vcf), meta_slots(a.meta)
    n = collections.Counter()
    with open(a.bed) as fin, open(a.out, "w") as out:
        for line in fin:
            if line.startswith("track"):
                out.write(f'track name="{a.track_name}" itemRgb="On"\n')
                continue
            label = line.split("\t", 4)[3].split("|")
            name = next((p[5:] for p in label if p.startswith("name=")), "-")
            if name == "-":
                kind = "no anchor name"
            elif "@rbh" in name:
                kind = "rbh"
            else:
                kind = zygosity(name.split("@s", 1)[0], het, slots)
            n[kind] += 1
            if kind in ("het", "rbh"):
                out.write(line)
    print(f"{a.out}: {sum(n.values()):,} BED rows; kept {n['het'] + n['rbh']:,} (het {n['het']:,}, "
          f"rbh {n['rbh']:,}); dropped hom {n['hom']:,}, unknown {n['unknown']:,}, "
          f"no anchor name {n['no anchor name']:,}", file=sys.stderr)


if __name__ == "__main__":
    main()
