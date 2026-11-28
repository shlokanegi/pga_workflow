#!/usr/bin/env python3
"""Step 4: attach each anchor's supporting read set to its site key.

This step answers nothing on its own. It exists so the read-level questions -- do the two methods
support a shared site with the SAME reads, or merely with the same locus? -- become a join on
`site_key` rather than another pass over two sets of very large JSON files.

OUTPUT  site_reads.tsv.gz
        site_key  site_key_b  method  anchor_type  anchor_name  strand_frame  n_reads  read_ids

  site_key_b   set only for vg-anchors hom_node anchors, which flank TWO sites
  read_ids     comma-separated read names, sorted, so two rows can be set-compared directly
  strand_frame the coordinate frame the source JSON was written in, carried through for the
               later per-read offset comparison. vg-call here is `anchor_oriented`; vg-anchors
               writes read-local offsets in the read's own orientation.

NAME RECONCILIATION
-------------------
The vg-anchors TSV and JSONL disagree on what a snarl anchor is called (bare node id vs the walk),
which is why Step 1 recorded `jsonl_name`. This step joins on that column, so no name munging
happens here. RBH names are chunk-local and were namespaced as `<chunk>_<name>` in Step 1; the
per-chunk JSONL uses the bare name, so the chunk being read supplies the prefix.

MEMORY
------
Each input is ONE JSON document on one line despite the .jsonl suffix, so it is read with a single
json.load and needs roughly 10x the file size in RAM. Files are processed one at a time and only
the read names are retained.
"""
import argparse
import gzip
import json
import os
import sys
from collections import Counter


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def read_tsv(path):
    with opener(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(h):
                yield dict(zip(h, f))


def emit(out, site_key, site_key_b, method, atype, name, frame, entries, stats):
    """entries is [[read, strand, start, end], ...]; only the names are kept."""
    reads = sorted({e[0] for e in entries if e})
    out.write("\t".join([site_key, site_key_b, method, atype, name, frame,
                         str(len(reads)), ",".join(reads)]) + "\n")
    stats[f"{method}_rows"] += 1
    stats[f"{method}_read_entries"] += len(entries)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--anchors-vgcall", required=True, help="anchors_vgcall.tsv.gz from Step 1")
    ap.add_argument("--anchors-vganchors", required=True)
    ap.add_argument("--vgcall-json", required=True, help="rg3.anchors.json.extended.jsonl")
    ap.add_argument("--region-dir", required=True)
    ap.add_argument("--chunks", required=True)
    ap.add_argument("--vgcall-frame", default="anchor_oriented",
                    help="coordinate frame of --vgcall-json, from its .meta.json")
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    chunks = [c.strip() for c in args.chunks.split(",") if c.strip()]
    os.makedirs(args.out_dir, exist_ok=True)
    out_path = os.path.join(args.out_dir, "site_reads.tsv.gz")
    stats = Counter()

    sys.stderr.write("indexing anchor -> site ...\n")
    vc_site = {a["anchor_name"]: a["site_key"] for a in read_tsv(args.anchors_vgcall)}
    va_site = {}
    for a in read_tsv(args.anchors_vganchors):
        va_site[a["jsonl_name"] if a["anchor_type"] != "rbh" else a["uid"]] = (
            a["site_key"], a["site_key_b"], a["anchor_type"])
    sys.stderr.write(f"  vg-call {len(vc_site):,} | vg-anchors {len(va_site):,}\n")

    with gzip.open(out_path, "wt") as out:
        out.write("site_key\tsite_key_b\tmethod\tanchor_type\tanchor_name\tstrand_frame\t"
                  "n_reads\tread_ids\n")

        sys.stderr.write(f"reading {args.vgcall_json} ...\n")
        with open(args.vgcall_json) as fh:
            for name, entries in json.load(fh):
                key = vc_site.get(name)
                if key is None:
                    stats["vgcall_unmapped"] += 1
                    continue
                emit(out, key, "", "vgcall", "pin", name, args.vgcall_frame, entries, stats)

        for chunk in chunks:
            path = os.path.join(args.region_dir, str(chunk), "anchors",
                                "subgraph.anchors.json.extended.jsonl")
            sys.stderr.write(f"reading {path} ...\n")
            with open(path) as fh:
                for name, entries in json.load(fh):
                    # RBH names are chunk-local; Step 1 namespaced them the same way
                    hit = va_site.get(name) or va_site.get(f"{chunk}_{name}")
                    if hit is None:
                        stats["vganchors_unmapped"] += 1
                        continue
                    key, key_b, atype = hit
                    emit(out, key, key_b, "vganchors", atype, name, "read_local", entries, stats)

    for k in sorted(stats):
        sys.stderr.write(f"  {k:26} {stats[k]:,}\n")
    sys.stderr.write(f"wrote {out_path}\n")

    report = os.path.join(args.out_dir, "build_site_reads.report.tsv")
    with open(report, "w") as fh:
        fh.write("metric\tvalue\n")
        for k in sorted(stats):
            fh.write(f"{k}\t{stats[k]}\n")


if __name__ == "__main__":
    main()
