#!/usr/bin/env python3
"""Step 3: cross-tabs over sites.tsv.gz, written as flat TSVs for the report to read.

Every table is long-format (`... \t count`) so the HTML can consume them without reshaping, and
so a new question usually means a new grouping here rather than a new pass over the raw anchors.

  summary_overlap.tsv               the five categories, sites and anchors, vs the leaf denominator
  summary_by_vganchors_type.tsv     categories x which vg-anchors anchor types are present
  summary_zygosity_crosstab.tsv     vg-call zygosity x vg-anchors zygosity on shared sites
  summary_contribution_profile.tsv  category x zyg x (snarl, rbh, homflank) presence
  summary_by_quality.tsv            category x binned quality, each method's own metrics
  summary_anchor_counts.tsv         category x how many anchors each method put on the site
"""
import argparse
import gzip
import os
import sys
from collections import Counter

CATEGORY_ORDER = ["shared", "vgcall_only_leaf", "vgcall_only_nonleaf", "vganchors_only", "neither"]

# vg-call gqn and reliability, and vg-anchors corrected_pvalue, are continuous; these bins are the
# ones the thresholds in use elsewhere fall on (gqn 0.3, reliability 9.5, pvalue 0.05).
GQN_BINS = [(0.0, 0.1), (0.1, 0.3), (0.3, 0.5), (0.5, 0.8), (0.8, 1.01)]
REL_BINS = [(0.0, 6.0), (6.0, 9.5), (9.5, 12.0), (12.0, 13.02)]
PVAL_BINS = [(0.0, 0.001), (0.001, 0.01), (0.01, 0.05), (0.05, 1.01)]


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def read_tsv(path):
    with opener(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(h):
                yield dict(zip(h, f))


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def binlabel(v, bins):
    if v is None:
        return "missing"
    for lo, hi in bins:
        if lo <= v < hi:
            return f"[{lo:g},{hi:g})"
    return "out_of_range"


def write_long(path, header, rows):
    with open(path, "w") as out:
        out.write("\t".join(header) + "\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")
    sys.stderr.write(f"  wrote {os.path.basename(path)}\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--anchors-vgcall", required=True)
    ap.add_argument("--anchors-vganchors", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    od = args.out_dir

    site_cat = {}
    cat_sites = Counter()
    leaf_sites = 0
    by_type = Counter()
    zyg_x = Counter()
    profile = Counter()
    qual = Counter()
    anchor_counts = Counter()
    sitedef = Counter()

    for s in read_tsv(args.sites):
        c = s["category"]
        key = s["site_key"]
        site_cat[key] = c
        cat_sites[c] += 1
        if s["is_leaf_snarl"] == "yes":
            leaf_sites += 1
        sitedef[(c, s["va_site_def"])] += 1

        has_snarl = int(s["va_n_snarl_anchors"]) > 0
        has_rbh = int(s["va_n_rbh_anchors"]) > 0
        has_hom = int(s["va_n_homflank_anchors"]) > 0
        types = "+".join([n for n, p in (("snarl", has_snarl), ("rbh", has_rbh),
                                         ("homflank", has_hom)) if p]) or "none"
        by_type[(c, types)] += 1
        profile[(c, s["va_zyg_class"], s["vc_zyg_class"], types)] += 1

        if c == "shared":
            zyg_x[(s["vc_zyg_class"], s["va_zyg_class"])] += 1

        qual[(c, "vc_gqn", binlabel(fnum(s["vc_gqn"]), GQN_BINS))] += 1
        qual[(c, "vc_reliability", binlabel(fnum(s["vc_reliability"]), REL_BINS))] += 1
        qual[(c, "va_corrected_pvalue", binlabel(fnum(s["va_pvalue"]), PVAL_BINS))] += 1
        qual[(c, "va_is_reliable", s["va_is_reliable"] or "missing")] += 1
        qual[(c, "va_variant_type", s["va_variant_type"] or "missing")] += 1

        anchor_counts[(c, "vgcall", s["vc_n_anchors"])] += 1
        anchor_counts[(c, "vganchors_snarl", s["va_n_snarl_anchors"])] += 1

    # anchor-level totals per category, so the report can say how many ANCHORS (not just sites)
    # each category accounts for
    cat_anchors = Counter()
    for a in read_tsv(args.anchors_vgcall):
        cat_anchors[(site_cat.get(a["site_key"], "unmapped"), "vgcall", "all")] += 1
    for a in read_tsv(args.anchors_vganchors):
        t = a["anchor_type"]
        if t == "hom_node":
            # counted once per anchor, attributed to its FIRST flanking site, so the total stays
            # equal to the anchor count rather than double counting the two sites it flanks
            c = site_cat.get(a["site_key"], "unmapped")
        else:
            c = site_cat.get(a["site_key"], "unmapped")
        cat_anchors[(c, "vganchors", t)] += 1

    total_sites = sum(cat_sites.values())
    rows = [["site_category", c, cat_sites[c],
             f"{100.0 * cat_sites[c] / total_sites:.2f}"] for c in CATEGORY_ORDER]
    rows += [["denominator", "union_sites", total_sites, "100.00"],
             ["denominator", "leaf_snarl_universe", leaf_sites,
              f"{100.0 * leaf_sites / total_sites:.2f}"]]
    for (c, m, t), n in sorted(cat_anchors.items()):
        rows.append([f"anchors_{m}", f"{c}|{t}", n, ""])
    write_long(os.path.join(od, "summary_overlap.tsv"),
               ["group", "label", "count", "pct_of_union_sites"], rows)

    write_long(os.path.join(od, "summary_by_vganchors_type.tsv"),
               ["category", "vganchors_types_present", "sites"],
               [[c, t, n] for (c, t), n in sorted(by_type.items(),
                                                  key=lambda x: (CATEGORY_ORDER.index(x[0][0]), -x[1]))])

    write_long(os.path.join(od, "summary_zygosity_crosstab.tsv"),
               ["vgcall_zyg", "vganchors_zyg", "shared_sites"],
               [[a, b, n] for (a, b), n in sorted(zyg_x.items(), key=lambda x: -x[1])])

    write_long(os.path.join(od, "summary_contribution_profile.tsv"),
               ["category", "vganchors_zyg", "vgcall_zyg", "vganchors_types_present", "sites"],
               [[c, vz, cz, t, n] for (c, vz, cz, t), n in
                sorted(profile.items(), key=lambda x: (CATEGORY_ORDER.index(x[0][0]), -x[1]))])

    write_long(os.path.join(od, "summary_by_quality.tsv"),
               ["category", "metric", "bin", "sites"],
               [[c, m, b, n] for (c, m, b), n in
                sorted(qual.items(), key=lambda x: (CATEGORY_ORDER.index(x[0][0]), x[0][1], x[0][2]))])

    write_long(os.path.join(od, "summary_anchor_counts.tsv"),
               ["category", "method", "n_anchors_on_site", "sites"],
               [[c, m, k, n] for (c, m, k), n in
                sorted(anchor_counts.items(),
                       key=lambda x: (CATEGORY_ORDER.index(x[0][0]), x[0][1], int(x[0][2])))])

    write_long(os.path.join(od, "summary_site_definition.tsv"),
               ["category", "va_site_def", "sites"],
               [[c, d, n] for (c, d), n in
                sorted(sitedef.items(), key=lambda x: (CATEGORY_ORDER.index(x[0][0]), -x[1]))])


if __name__ == "__main__":
    main()
