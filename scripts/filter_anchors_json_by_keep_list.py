#!/usr/bin/env python3
"""The coverage stage as a keep-list (2026-11-20, cov_select; Snakefile `cov_policies` / path component mac<tag>).

    filter_anchors_json_by_keep_list.py --in-json <x>.jsonl --out-prefix <prefix> --keep-list <names.txt[.gz]>

Keeps EXACTLY the anchors of <x>.jsonl whose anchor_name is in the keep-list (one name per line; blank lines and lines
starting with '#' are ignored; a list ending in .gz is read through gzip) and drops every other anchor. No coverage
minimum is applied: which anchors survive is decided entirely by the list, so any coverage policy (per anchor kind,
per region, relative to local depth, ...) is one list per chromosome.

Like filter_anchors_json_by_coverage.py (coverage = read entries on an anchor, len(record[1])) it keeps a record whole
or drops it whole, preserves the input order, and writes <prefix>.jsonl, <prefix>.anchor_meta.tsv and
<prefix>.meta.json with the same JSON formatting. A keep-list holding the names with n_reads >= N therefore gives a
JSON and an anchor_meta byte-identical to that script's --min-coverage N (checked on run35 chr20 with N = 10, see
cov_select/pipeline_test/LOG.md). The meta.json differs only in its "coverage_filter" record, which names this tool
and the list instead of a minimum.

Checked at run time, each a hard error:
 - the JSON is an array of [name, reads] pairs, and <x>.anchor_meta.tsv has one row per record with the same names in
   the same order and n_reads equal to the number of read entries;
 - anchor names are unique in the input (a list of names could not otherwise pick one record);
 - every listed name is an anchor of the input, so a list made from another anchor set, chromosome or quality stage
   cannot silently keep the wrong thing (--allow-missing turns this into a count in the meta.json);
 - the list keeps at least one anchor.
The whole JSON is read with one json.load, as the other coverage filters do (measured on chr20: 3.6 GB peak for the
0.64 GB qual.jsonl, 1.5 min)."""
import argparse
import gzip
import hashlib
import json
import os
import sys


def read_keep_list(path):
    """-> (set of names, number of name lines, sha256 of the list's text)."""
    names, n_lines, digest = set(), 0, hashlib.sha256()
    with (gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb")) as fh:
        for raw in fh:
            digest.update(raw)
            line = raw.decode().strip()
            if not line or line.startswith("#"):
                continue
            n_lines += 1
            names.add(line)
    return names, n_lines, digest.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-json", required=True, help="input anchors JSON (.jsonl), e.g. the quality stage's qual.jsonl")
    ap.add_argument("--out-prefix", required=True, help="writes <prefix>.jsonl, .anchor_meta.tsv and .meta.json")
    ap.add_argument("--keep-list", required=True, help="anchor names to keep, one per line (.gz allowed)")
    ap.add_argument("--allow-missing", action="store_true",
                    help="listed names that are not anchors of the input are counted, not an error")
    args = ap.parse_args()

    out_json = args.out_prefix + ".jsonl"
    if os.path.exists(out_json):
        sys.exit(f"ERROR: {out_json} exists; refusing to overwrite")
    in_prefix = args.in_json[: -len(".jsonl")] if args.in_json.endswith(".jsonl") else args.in_json

    wanted, n_listed, list_sha = read_keep_list(args.keep_list)
    if not wanted:
        sys.exit(f"ERROR: {args.keep_list} names no anchor")
    sys.stderr.write(f"keep-list {args.keep_list}: {len(wanted)} names on {n_listed} lines\nreading {args.in_json} ...\n")
    with open(args.in_json) as fh:
        recs = json.load(fh)
    if not isinstance(recs, list):
        sys.exit(f"ERROR: expected a JSON array, got {type(recs).__name__}")

    meta_in = in_prefix + ".anchor_meta.tsv"
    with open(meta_in) as fh:
        hdr = fh.readline()
        cols = hdr.rstrip("\n").split("\t")
        rows = fh.readlines()
    if len(rows) != len(recs):
        sys.exit(f"ERROR: {meta_in} has {len(rows)} rows for {len(recs)} anchors")
    i_name = cols.index("anchor_name")
    i_n = cols.index("n_reads") if "n_reads" in cols else None
    i_kind = cols.index("kind") if "kind" in cols else None

    keep, seen, by_kind = [], set(), {}
    n_in = n_out = 0
    kept_min = dropped_max = None
    for k, (rec, row) in enumerate(zip(recs, rows)):
        if not (isinstance(rec, list) and len(rec) == 2 and isinstance(rec[1], list)):
            sys.exit(f"ERROR: record {k} is not a [name, reads] pair: {rec!r:.200}")
        f = row.rstrip("\n").split("\t")
        name, cov = rec[0], len(rec[1])
        if f[i_name] != name:
            sys.exit(f"ERROR: meta row {k} names {f[i_name]!r}, the JSON {name!r}")
        if i_n is not None and int(f[i_n]) != cov:
            sys.exit(f"ERROR: {meta_in} says n_reads={f[i_n]} for {name!r} but the JSON holds {cov} read entries")
        if name in seen:
            sys.exit(f"ERROR: anchor name {name!r} occurs more than once in {args.in_json}; "
                     f"a list of names cannot tell its records apart")
        seen.add(name)
        n_in += cov
        count = by_kind.setdefault(f[i_kind] if i_kind is not None else "all", {"in": 0, "kept": 0})
        count["in"] += 1
        if name in wanted:
            keep.append(k)
            n_out += cov
            count["kept"] += 1
            kept_min = cov if kept_min is None else min(kept_min, cov)
        else:
            dropped_max = cov if dropped_max is None else max(dropped_max, cov)

    missing = wanted - seen
    if missing and not args.allow_missing:
        sys.exit(f"ERROR: {len(missing)} of the {len(wanted)} listed names are not anchors of {args.in_json} "
                 f"(e.g. {', '.join(sorted(missing)[:5])}); is the list for this chromosome, anchor set and quality "
                 f"stage? (--allow-missing to ignore them)")
    if not keep:
        sys.exit(f"ERROR: {args.keep_list} keeps none of the {len(recs)} anchors of {args.in_json}")

    with open(out_json, "w") as fh:
        json.dump([recs[k] for k in keep], fh, separators=(",", ":"))
    with open(args.out_prefix + ".anchor_meta.tsv", "w") as fh:
        fh.write(hdr)
        for k in keep:
            fh.write(rows[k])

    meta_json = in_prefix + ".meta.json"
    meta = {}
    if os.path.exists(meta_json):
        with open(meta_json) as fh:
            meta = json.load(fh)
    meta["coverage_filter"] = {
        "tool": "filter_anchors_json_by_keep_list.py",
        "input_json": os.path.abspath(args.in_json),
        "keep_list": os.path.abspath(args.keep_list),
        "keep_list_sha256": list_sha,
        "keep_list_names": len(wanted),
        "keep_list_names_not_in_input": len(missing),
        "definition": "an anchor is kept if and only if its anchor_name is in the keep-list; no coverage minimum is "
                      "applied (coverage = number of read entries on the anchor)",
        "anchors_in": len(recs),
        "anchors_kept": len(keep),
        "read_entries_in": n_in,
        "read_entries_kept": n_out,
        "kept_min_coverage": kept_min,
        "dropped_max_coverage": dropped_max,
        "by_kind": {kind: by_kind[kind] for kind in sorted(by_kind)},
    }
    with open(args.out_prefix + ".meta.json", "w") as fh:
        json.dump(meta, fh, indent=1)

    sys.stderr.write(f"kept {len(keep)}/{len(recs)} anchors ({100.0 * len(keep) / max(1, len(recs)):.1f}%), "
                     f"{n_out}/{n_in} read entries; lowest kept coverage {kept_min}, highest dropped {dropped_max}\n")
    for kind in sorted(by_kind):
        sys.stderr.write(f"  {kind}: kept {by_kind[kind]['kept']}/{by_kind[kind]['in']}\n")
    sys.stderr.write(f"wrote {out_json}\n")


if __name__ == "__main__":
    main()
