#!/usr/bin/env python3
"""Put back the anchors of heterozygous SV sites that the quality and coverage filters dropped.

A run's anchors pass two filters before shasta2: gqn/reliability (filter_quality) and reads per anchor
(filter_coverage, mac). vg call's gqn is systematically low at SV sites -- on run15 chr1, 357 of its 1,364 het SV
sites lose anchors at gqn < 0.3, most with reliability >= 8 and slots that match the reads' true haplotypes -- and
the long allele of an SV is often placed by few reads, so the 10-read minimum drops it. This script takes the
filtered triple (--kept) and adds back, from the triple the filters started from (--source), every anchor that
  * sits at a site whose phased GT in the anchor set's vg-call VCF is heterozygous with alleles differing in length
    by >= --min-len bp (an SV site; the VCF ID is the snarl, a _k suffix is stripped), and
  * has reliability >= --min-reliability (a '.' fails) and >= --min-reads read placements.
Anchors keep the source order (the TSV is node-ordered and the order is used downstream); records are never edited.
Writes the triple under --out-prefix and adds an "sv_rescue" record to the meta.json.
"""
import argparse
import json
import os
import sys


def triple(prefix):
    return prefix + ".jsonl", prefix + ".anchor_meta.tsv", prefix + ".meta.json"


def sv_sites(vcf, min_len):
    sites = {}
    with open(vcf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 10)
            al = f[9].split(":", 1)[0].replace("/", "|").split("|")
            if len(al) != 2 or "." in al or al[0] == al[1]:
                continue
            lens = [len(f[3])] + [len(a) for a in f[4].split(",")]
            d = abs(lens[int(al[0])] - lens[int(al[1])])
            if d >= min_len:
                sid = f[2].split("_")[0]
                sites[sid] = max(sites.get(sid, 0), d)
    return sites


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", required=True, help="prefix of the triple the filters started from")
    ap.add_argument("--kept", required=True, help="prefix of the filtered triple")
    ap.add_argument("--vcf", required=True, help="the anchor set's vg-call VCF for this chromosome")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--min-len", type=int, default=50)
    ap.add_argument("--min-reads", type=int, default=3)
    ap.add_argument("--min-reliability", type=float, default=8.0)
    a = ap.parse_args()

    src_json, src_meta, _ = triple(a.source)
    kept_json, _, kept_mj = triple(a.kept)
    out_json, out_meta, out_mj = triple(a.out_prefix)
    if os.path.exists(out_json):
        sys.exit(f"ERROR: {out_json} exists; refusing to overwrite")

    sites = sv_sites(a.vcf, a.min_len)
    with open(kept_json) as fh:
        kept = {rec[0] for rec in json.load(fh)}
    meta_rows, cand = {}, {}
    with open(src_meta) as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        i = {c: k for k, c in enumerate(cols)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            meta_rows[f[i["anchor_name"]]] = line
            rel = f[i["reliability"]]
            if f[i["snarl"]].split("_")[0] in sites and rel != "." and float(rel) >= a.min_reliability:
                cand[f[i["anchor_name"]]] = f[i["snarl"]].split("_")[0]
    with open(src_json) as fh:
        recs = json.load(fh)

    out, added, added_sites = [], 0, set()
    for rec in recs:
        name = rec[0]
        if name in kept:
            out.append(rec)
        elif name in cand and len(rec[1]) >= a.min_reads:
            out.append(rec)
            added += 1
            added_sites.add(cand[name])
    missing = kept - {r[0] for r in recs}
    if missing:
        sys.exit(f"ERROR: {len(missing)} kept anchors are not in the source triple (e.g. {next(iter(missing))!r})")

    with open(out_json, "w") as fh:
        json.dump(out, fh, separators=(",", ":"))
    with open(out_meta, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for rec in out:
            fh.write(meta_rows[rec[0]])
    meta = {}
    if os.path.exists(kept_mj):
        with open(kept_mj) as fh:
            meta = json.load(fh)
    meta["sv_rescue"] = {
        "tool": "rescue_sv_anchors.py", "source": os.path.abspath(src_json), "vcf": os.path.abspath(a.vcf),
        "min_len": a.min_len, "min_reads": a.min_reads, "min_reliability": a.min_reliability,
        "het_sv_sites_in_vcf": len(sites), "anchors_kept_before": len(kept), "anchors_added": added,
        "sites_with_added_anchors": len(added_sites), "anchors_out": len(out),
    }
    with open(out_mj, "w") as fh:
        json.dump(meta, fh, indent=1)
    sys.stderr.write(f"het SV sites (>= {a.min_len} bp) in VCF: {len(sites):,}; added {added:,} anchors at "
                     f"{len(added_sites):,} sites to {len(kept):,} -> {len(out):,}\n")


if __name__ == "__main__":
    main()
