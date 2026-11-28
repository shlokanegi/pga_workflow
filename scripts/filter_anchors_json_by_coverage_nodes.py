#!/usr/bin/env python3
"""The coverage filter (filter_anchors_json_by_coverage.py: coverage = read entries on an anchor, len(record[1])) with a
lower minimum for anchors on a given set of graph nodes (2026-11-19, opt_chr20 loop; qual key cen_min_cov).

    filter_anchors_json_by_coverage_nodes.py --in-json <x>.jsonl --out-prefix <prefix> --min-coverage N \
        --nodes <node list> --nodes-min-coverage M

An anchor is kept with >= M read entries if its node (the 'node' column of <x>.anchor_meta.tsv, in step with the JSON)
is in the node list (one node id per line, '#' lines ignored), else with >= N. Use: the chr20 centromere's
parent-specific nodes, where reads from look-alike array copies split over copies and anchors hold 4-9 reads, so the
usual minimum of 10 empties 30-60 kb stretches and the anchor graph breaks there
(vg-call-testing-wf/analysis/run32_model_anchors/array_mixing/README.md, "Why the graph is in pieces").
Writes <prefix>.jsonl, <prefix>.anchor_meta.tsv and <prefix>.meta.json as filter_anchors_json_by_coverage.py does;
with an empty node list or M = N its JSON and anchor_meta are byte-identical to that script's."""
import argparse
import json
import os
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-json", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--min-coverage", type=int, required=True)
    ap.add_argument("--nodes", required=True)
    ap.add_argument("--nodes-min-coverage", type=int, required=True)
    args = ap.parse_args()
    out_json = args.out_prefix + ".jsonl"
    if os.path.exists(out_json):
        sys.exit(f"ERROR: {out_json} exists; refusing to overwrite")
    nodes = set()
    for line in open(args.nodes):
        line = line.strip()
        if line and not line.startswith("#"):
            nodes.add(int(line))
    sys.stderr.write(f"reading {args.in_json} ...\n")
    with open(args.in_json) as fh:
        recs = json.load(fh)
    meta_in = args.in_json.replace(".jsonl", "") + ".anchor_meta.tsv"
    with open(meta_in) as fh:
        hdr = fh.readline()
        cols = hdr.rstrip("\n").split("\t")
        rows = fh.readlines()
    if len(rows) != len(recs):
        sys.exit(f"ERROR: {meta_in} has {len(rows)} rows for {len(recs)} anchors")
    i_name, i_node = cols.index("anchor_name"), cols.index("node")
    i_n = cols.index("n_reads") if "n_reads" in cols else None
    keep, n_in, n_out, n_low, n_on_nodes = [], 0, 0, 0, 0
    for k, (rec, row) in enumerate(zip(recs, rows)):
        if not (isinstance(rec, list) and len(rec) == 2 and isinstance(rec[1], list)):
            sys.exit(f"ERROR: record {k} is not a [name, reads] pair: {rec!r:.200}")
        f = row.rstrip("\n").split("\t")
        if f[i_name] != rec[0]:
            sys.exit(f"ERROR: meta row {k} names {f[i_name]!r}, the JSON {rec[0]!r}")
        cov = len(rec[1])
        if i_n is not None and int(f[i_n]) != cov:
            sys.exit(f"ERROR: {meta_in} says n_reads={f[i_n]} for {f[i_name]!r} but the JSON holds {cov} read entries")
        n_in += cov
        on = int(f[i_node]) in nodes
        n_on_nodes += on
        if cov >= (args.nodes_min_coverage if on else args.min_coverage):
            keep.append(k)
            n_out += cov
            n_low += on and cov < args.min_coverage
    with open(out_json, "w") as fh:
        json.dump([recs[k] for k in keep], fh, separators=(",", ":"))
    with open(args.out_prefix + ".anchor_meta.tsv", "w") as fh:
        fh.write(hdr)
        for k in keep:
            fh.write(rows[k])
    meta_json = args.in_json.replace(".jsonl", "") + ".meta.json"
    meta = json.load(open(meta_json)) if os.path.exists(meta_json) else {}
    meta["coverage_filter"] = {
        "tool": "filter_anchors_json_by_coverage_nodes.py", "input_json": os.path.abspath(args.in_json),
        "min_coverage": args.min_coverage, "nodes": os.path.abspath(args.nodes), "node_count": len(nodes),
        "nodes_min_coverage": args.nodes_min_coverage,
        "definition": "coverage = number of read entries on the anchor; nodes_min_coverage applies on the listed nodes",
        "anchors_in": len(recs), "anchors_on_nodes": n_on_nodes, "anchors_kept": len(keep),
        "kept_below_min_coverage_on_nodes": n_low, "read_entries_in": n_in, "read_entries_kept": n_out}
    with open(args.out_prefix + ".meta.json", "w") as fh:
        json.dump(meta, fh, indent=1)
    sys.stderr.write(f"kept {len(keep)}/{len(recs)} anchors ({100.0 * len(keep) / max(1, len(recs)):.1f}%), "
                     f"{n_low} of them on the {len(nodes)} listed nodes with {args.nodes_min_coverage}-"
                     f"{args.min_coverage - 1} reads; {n_out}/{n_in} read entries\nwrote {out_json}\n")


if __name__ == "__main__":
    main()
