#!/usr/bin/env python3
"""Drop low-coverage anchors from an anchors-JSON file written by vgcall_anchors_to_json.py.

An anchor's coverage is the number of read entries attached to it, i.e. `len(record[1])`. This
filter keeps a record whole or drops it whole; it never edits a record's read list, so every
surviving anchor is byte-identical to its input form and the coordinate frame is carried across
untouched.

INPUT   <in>.jsonl            [ ["<name>", [[read, strand, start, end], ...]], ... ]
        <in>.anchor_meta.tsv  optional sidecar, one row per anchor (subset in step with the JSON)
        <in>.meta.json        optional sidecar, provenance (extended with this filter's record)

OUTPUT  the same three files under --out-prefix, holding only the anchors that passed.

The input is ONE JSON document on one line despite the .jsonl suffix, so it is read with a single
json.load and needs roughly 10x the file size in RAM.

Assumptions, all checked at runtime:
 1. The input parses as a JSON array of [name, reads] pairs. A different shape aborts.
 2. Coverage means read-entry count. The meta sidecar's own `n_reads` column is cross-checked
    against it for every anchor and a mismatch aborts, since it would mean the two files disagree
    about the same anchor.
 3. Input order is preserved; the source order is meaningful (the vg-call TSV is node-ordered).
 4. --min-coverage is an ADDITIONAL filter on top of whatever the input already had applied.
    The output meta.json records both, so the effective threshold is always recoverable.
"""
import argparse
import json
import os
import sys


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-json", required=True, help="input anchors JSON (.jsonl)")
    ap.add_argument("--out-prefix", required=True,
                    help="output path prefix; writes <prefix>.jsonl and the two sidecars")
    ap.add_argument("--min-coverage", type=int, required=True,
                    help="keep anchors with at least this many read entries")
    args = ap.parse_args()

    out_json = args.out_prefix + ".jsonl"
    if os.path.exists(out_json):
        sys.exit(f"ERROR: {out_json} exists; refusing to overwrite")

    sys.stderr.write(f"reading {args.in_json} ...\n")
    with open(args.in_json) as fh:
        recs = json.load(fh)
    if not isinstance(recs, list):
        sys.exit(f"ERROR: expected a JSON array, got {type(recs).__name__}")

    kept, kept_names, n_entries_in, n_entries_out = [], set(), 0, 0
    for i, rec in enumerate(recs):
        if not (isinstance(rec, list) and len(rec) == 2 and isinstance(rec[1], list)):
            sys.exit(f"ERROR: record {i} is not a [name, reads] pair: {rec!r:.200}")
        cov = len(rec[1])
        n_entries_in += cov
        if cov >= args.min_coverage:
            kept.append(rec)
            kept_names.add(rec[0])
            n_entries_out += cov

    sys.stderr.write(f"kept {len(kept)}/{len(recs)} anchors "
                     f"({100.0 * len(kept) / max(1, len(recs)):.1f}%), "
                     f"{n_entries_out}/{n_entries_in} read entries\n")

    with open(out_json, "w") as fh:
        json.dump(kept, fh, separators=(",", ":"))

    # --- sidecars ------------------------------------------------------------------------
    in_meta_tsv = args.in_json.replace(".jsonl", "") + ".anchor_meta.tsv"
    n_meta = 0
    if os.path.exists(in_meta_tsv):
        with open(in_meta_tsv) as fh, open(args.out_prefix + ".anchor_meta.tsv", "w") as out:
            hdr = fh.readline()
            out.write(hdr)
            cols = hdr.rstrip("\n").split("\t")
            i_name = cols.index("anchor_name")
            i_n = cols.index("n_reads") if "n_reads" in cols else None
            cov_of = {r[0]: len(r[1]) for r in kept}
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[i_name] not in kept_names:
                    continue
                if i_n is not None and int(f[i_n]) != cov_of[f[i_name]]:
                    sys.exit(f"ERROR: {in_meta_tsv} says n_reads={f[i_n]} for {f[i_name]!r} but "
                             f"the JSON holds {cov_of[f[i_name]]} read entries")
                out.write(line)
                n_meta += 1
        if n_meta != len(kept):
            sys.exit(f"ERROR: wrote {n_meta} meta rows for {len(kept)} kept anchors")

    in_meta_json = args.in_json.replace(".jsonl", "") + ".meta.json"
    meta = {}
    if os.path.exists(in_meta_json):
        with open(in_meta_json) as fh:
            meta = json.load(fh)
    meta["coverage_filter"] = {
        "tool": "filter_anchors_json_by_coverage.py",
        "input_json": os.path.abspath(args.in_json),
        "min_coverage": args.min_coverage,
        "definition": "coverage = number of read entries on the anchor",
        "anchors_in": len(recs),
        "anchors_kept": len(kept),
        "read_entries_in": n_entries_in,
        "read_entries_kept": n_entries_out,
    }
    with open(args.out_prefix + ".meta.json", "w") as fh:
        json.dump(meta, fh, indent=1)

    sys.stderr.write(f"wrote {out_json}\n")


if __name__ == "__main__":
    main()
