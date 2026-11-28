#!/usr/bin/env python3
"""Step 2: collapse both per-anchor tables onto one row per snarl site.

`sites.tsv.gz` is the master structure for this comparison. One row per canonical boundary-node
pair, carrying what EACH method produced at that site, so "shared" and "exclusive" can be read
alongside the evidence rather than as bare set membership.

--------------------------------------------------------------------------------------------
THE SITE UNIVERSE, AND WHY IT IS NOT JUST THE UNION OF THE TWO METHODS
--------------------------------------------------------------------------------------------
The rows are the union of:
  * the graph's COMPLETE leaf-snarl decomposition (subgraph.forward_dict.csv over the chunks), and
  * every site vg-call anchored.

The leaf-snarl set is the denominator. Without it, a site one method reports and the other does
not is ambiguous between two very different things:

  vgcall_only_leaf     vg-anchors HAD this snarl in its decomposition and built no anchor on it.
                       A genuine anchoring difference.
  vgcall_only_nonleaf  the snarl is not in vg-anchors' leaf decomposition at all. A DECOMPOSITION
                       difference -- the methods disagree about what the snarls are, which is a
                       different finding and must not be pooled with the above.

It also makes `neither` visible: leaf snarls that both methods declined to anchor.

--------------------------------------------------------------------------------------------
TWO DEFENSIBLE DEFINITIONS OF "vg-anchors HAS THIS SITE"
--------------------------------------------------------------------------------------------
vg-anchors touches more sites than it builds snarl anchors on, because RBH anchors attach to a
site and hom node anchors flank two. Rather than bake one definition in, both are columns:

  va_site_def = snarl_anchor   at least one snarl-based anchor sits on this site
                any_anchor     no snarl anchor, but an RBH anchor attaches or a hom anchor flanks
                none           untouched

`category` uses the SNARL_ANCHOR definition, because that is the like-for-like comparison with
vg-call (both are then "the method built an anchor on this snarl"). Re-cut on `va_site_def` to
see the other view.

--------------------------------------------------------------------------------------------
ZYGOSITY ON BOTH SIDES
--------------------------------------------------------------------------------------------
  vg-call     slot count. 1 slot = hom, 2 slots = het. A slot is a settled phased allele; a hom
              site collapses to one.
  vg-anchors  the `zygosity` column of reliable_snarls.tsv. 1 = hom, >=2 = het.
`zyg_concordance` cross-tabs them on sites both methods anchored.
"""
import argparse
import gzip
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from snarl_key import load_leaf_snarl_universe, die  # noqa: E402

COLS = [
    "site_key", "node_lo", "node_hi", "is_leaf_snarl", "chunks",
    # vg-call contribution
    "vc_n_anchors", "vc_n_slots", "vc_n_pins", "vc_n_alleles", "vc_zyg_class",
    "vc_gqn", "vc_explained", "vc_reliability", "vc_n_reads_max",
    # vg-anchors contribution
    "va_n_snarl_anchors", "va_n_rbh_anchors", "va_n_homflank_anchors",
    "va_zygosity", "va_zyg_class", "va_is_reliable", "va_pvalue", "va_variant_type",
    "va_n_reads_max", "va_site_def",
    # classification
    "category", "zyg_concordance",
]


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def _num(x, default=0):
    try:
        return int(x)
    except (TypeError, ValueError):
        try:
            return float(x)
        except (TypeError, ValueError):
            return default


def load_vgcall(path):
    """site_key -> aggregate of its anchors."""
    agg = defaultdict(lambda: dict(n=0, slots=set(), pins=set(), alleles=set(),
                                   gqn="", explained="", reliability="", reads=0))
    with opener(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        i = {n: j for j, n in enumerate(h)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(h):
                continue
            a = agg[f[i["site_key"]]]
            a["n"] += 1
            a["slots"].add(f[i["slot"]])
            a["pins"].add(f[i["pin_node"]])
            a["alleles"].add(f[i["allele"]])
            # gqn / explained / reliability are SITE-level in vg-call: they repeat across the
            # site's rows, so taking the first is exact, not an approximation.
            for col in ("gqn", "explained", "reliability"):
                if not a[col]:
                    a[col] = f[i[col]]
            a["reads"] = max(a["reads"], _num(f[i["n_reads"]]))
    return agg


def load_vganchors(path):
    """site_key -> aggregate. hom_node anchors contribute to BOTH of their flanking sites."""
    agg = defaultdict(lambda: dict(snarl=0, rbh=0, homflank=0, zyg="", zygc="", isrel="",
                                   pval="", vtype="", reads=0))
    with opener(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        i = {n: j for j, n in enumerate(h)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(h):
                continue
            kind = f[i["anchor_type"]]
            reads = _num(f[i["n_reads"]])
            if kind == "hom_node":
                for col in ("site_key", "site_key_b"):
                    k = f[i[col]]
                    if k:
                        agg[k]["homflank"] += 1
                continue
            k = f[i["site_key"]]
            if not k:
                continue
            a = agg[k]
            a["snarl" if kind == "snarl" else "rbh"] += 1
            a["reads"] = max(a["reads"], reads)
            # zygosity/reliability/variant type are the SITE's, repeated across its anchors.
            # Prefer the snarl anchor's values: an RBH anchor's row is keyed by `<site>#<allele>`,
            # which is a different row in reliable_snarls.tsv from the site itself.
            if kind == "snarl":
                for src, col in (("zygosity", "zyg"), ("zyg_class", "zygc"),
                                 ("is_reliable", "isrel"), ("corrected_pvalue", "pval"),
                                 ("variant_type", "vtype")):
                    if not a[col]:
                        a[col] = f[i[src]]
    return agg


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--region-dir", required=True)
    ap.add_argument("--chunks", required=True)
    ap.add_argument("--anchors-vgcall", required=True)
    ap.add_argument("--anchors-vganchors", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    chunks = [c.strip() for c in args.chunks.split(",") if c.strip()]
    os.makedirs(args.out_dir, exist_ok=True)

    sys.stderr.write("loading leaf-snarl universe ...\n")
    universe = load_leaf_snarl_universe(args.region_dir, chunks)
    sys.stderr.write(f"  {len(universe):,} leaf snarls across chunks {','.join(chunks)}\n")

    vc = load_vgcall(args.anchors_vgcall)
    va = load_vganchors(args.anchors_vganchors)
    sys.stderr.write(f"  vg-call sites {len(vc):,} | vg-anchors sites touched {len(va):,}\n")

    all_keys = set(universe) | set(vc) | set(va)
    sys.stderr.write(f"  union {len(all_keys):,} sites\n")

    cat = Counter()
    sitedef = Counter()
    conc = Counter()
    out_path = os.path.join(args.out_dir, "sites.tsv.gz")

    with gzip.open(out_path, "wt") as out:
        out.write("\t".join(COLS) + "\n")
        for key in sorted(all_keys, key=lambda k: tuple(int(x) for x in k.split("-"))):
            lo, hi = key.split("-")
            is_leaf = key in universe
            c = vc.get(key)
            a = va.get(key)

            vc_n = c["n"] if c else 0
            vc_slots = len(c["slots"]) if c else 0
            vc_zyg = "" if not c else ("het" if vc_slots >= 2 else "hom")

            va_snarl = a["snarl"] if a else 0
            va_rbh = a["rbh"] if a else 0
            va_hom = a["homflank"] if a else 0

            if va_snarl > 0:
                sd = "snarl_anchor"
            elif va_rbh > 0 or va_hom > 0:
                sd = "any_anchor"
            else:
                sd = "none"
            sitedef[sd] += 1

            if vc_n > 0 and va_snarl > 0:
                category = "shared"
            elif vc_n > 0:
                category = "vgcall_only_leaf" if is_leaf else "vgcall_only_nonleaf"
            elif va_snarl > 0:
                category = "vganchors_only"
            else:
                category = "neither"
            cat[category] += 1

            va_zygc = a["zygc"] if a else ""
            if category == "shared" and vc_zyg and va_zygc:
                zc = (f"both_{vc_zyg}" if vc_zyg == va_zygc
                      else f"vc_{vc_zyg}_va_{va_zygc}")
            else:
                zc = "na"
            conc[zc] += 1

            out.write("\t".join(map(str, [
                key, lo, hi, "yes" if is_leaf else "no",
                ",".join(universe[key]) if is_leaf else "",
                vc_n, vc_slots, len(c["pins"]) if c else 0, len(c["alleles"]) if c else 0,
                vc_zyg or "absent",
                c["gqn"] if c else "", c["explained"] if c else "",
                c["reliability"] if c else "", c["reads"] if c else 0,
                va_snarl, va_rbh, va_hom,
                a["zyg"] if a else "", va_zygc or "absent",
                a["isrel"] if a else "", a["pval"] if a else "", a["vtype"] if a else "",
                a["reads"] if a else 0, sd,
                category, zc,
            ])) + "\n")

    sys.stderr.write(f"wrote {out_path}\n")
    for k, v in cat.most_common():
        sys.stderr.write(f"  {k:22} {v:,}\n")

    if sum(cat.values()) != len(all_keys):
        die(f"category counts {sum(cat.values())} != union {len(all_keys)}")

    report = os.path.join(args.out_dir, "build_site_table.report.tsv")
    with open(report, "w") as out:
        out.write("metric\tvalue\n")
        out.write(f"leaf_snarl_universe\t{len(universe)}\n")
        out.write(f"vgcall_sites\t{len(vc)}\n")
        out.write(f"vganchors_sites_touched\t{len(va)}\n")
        out.write(f"union_sites\t{len(all_keys)}\n")
        for k, v in cat.most_common():
            out.write(f"category_{k}\t{v}\n")
        for k, v in sitedef.most_common():
            out.write(f"va_site_def_{k}\t{v}\n")
        for k, v in conc.most_common():
            out.write(f"zyg_concordance_{k}\t{v}\n")
    sys.stderr.write(f"wrote {report}\n")


if __name__ == "__main__":
    main()
