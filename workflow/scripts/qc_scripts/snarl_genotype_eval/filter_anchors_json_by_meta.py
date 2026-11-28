#!/usr/bin/env python3
"""Drop anchors from an anchors-JSON file by thresholding the A-row columns in its meta sidecar.

Companion to filter_anchors_json_by_coverage.py, which thresholds the READ COUNT. This one
thresholds the site-level annotations vg-call attaches to each anchor -- `gqn`, `reliability`,
`explained`, or any other numeric A column present in the sidecar.

Those columns are SITE-level: vg-call repeats them across every slot and both boundary pins of a
site. So a threshold on one of them keeps or drops a whole site, never half of one. The run report
prints the site count alongside the anchor count so that is visible rather than assumed.

INPUT   <in>.jsonl            [ ["<name>", [[read, strand, start, end], ...]], ... ]
        <in>.anchor_meta.tsv  REQUIRED -- the JSON carries no annotations, only names and reads
        <in>.meta.json        optional provenance, extended with this filter's record

OUTPUT  the same three files under --out-prefix, holding only the anchors that passed.

Thresholds are inclusive and are ANDed: --min gqn=0.3 --min reliability=9.5 keeps an anchor only
when both hold; --combine or keeps it when any one holds. A record is kept or dropped whole; its read
list is never edited, so the coordinate frame carries across untouched.

Assumptions, all checked at runtime:
 1. Every anchor in the JSON has a row in the sidecar, and every sidecar row names a distinct
    anchor. A JSON name with no row aborts rather than being silently kept or silently dropped.
 2. Named columns exist in the sidecar. A missing COLUMN aborts, listing what is available.
    A missing VALUE -- vg-call writes "." where a quantity is undefined, e.g. gqn at a site with
    nothing to compare against -- is not an error but a policy choice, --missing:
      fail (default)  the anchor is dropped. A threshold asserts something positive about the
                      anchor, and an absent value cannot support that assertion.
      pass            the anchor is kept. Use when "." means "not applicable" rather than "bad".
    Under --combine or, the policy decides only that one threshold: with fail, an anchor whose gqn is
    "." is still kept if its reliability passes.
    Either way the count is reported, so a filter silently resting on this stays visible. Any
    other unparseable value still aborts, naming the anchor.
 2b. --always-keep COL=PREFIX (repeatable) keeps every anchor whose COL value starts with PREFIX
    without testing any threshold, e.g. --always-keep snarl=fill for vg-call v10 fill anchors (points
    in unbranched stretches, which carry no site quality: gqn and reliability are "."), while site
    anchors are still thresholded exactly as without it. Their count is reported.
 3. Input order is preserved -- the source TSV is node-ordered and must not be sorted.
 4. These thresholds are ADDITIONAL to whatever the input's own `#filters` header already applied
    (vg-call's own min-gqn, for instance). The output meta.json records both.
"""
import argparse
import json
import os
import sys


def parse_thresholds(pairs, kind):
    out = {}
    for p in pairs or ():
        if "=" not in p:
            sys.exit(f"ERROR: --{kind} expects COLUMN=VALUE, got {p!r}")
        col, _, val = p.partition("=")
        try:
            out[col.strip()] = float(val)
        except ValueError:
            sys.exit(f"ERROR: --{kind} {p!r}: {val!r} is not a number")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-json", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--min", action="append", metavar="COL=VALUE",
                    help="keep anchors whose COL is >= VALUE; repeatable, ANDed (see --combine)")
    ap.add_argument("--max", action="append", metavar="COL=VALUE",
                    help="keep anchors whose COL is <= VALUE; repeatable, ANDed (see --combine)")
    ap.add_argument("--combine", choices=("and", "or"), default="and",
                    help="and (default): an anchor must pass every threshold; or: any one is enough")
    ap.add_argument("--missing", choices=("fail", "pass"), default="fail",
                    help="what a '.' in a thresholded column does: fail (default) drops the "
                         "anchor, pass keeps it. See ASSUMPTIONS 2.")
    ap.add_argument("--missing-marker", default=".",
                    help="the sidecar's marker for an undefined value (default '.')")
    ap.add_argument("--always-keep", action="append", metavar="COL=PREFIX",
                    help="keep anchors whose COL starts with PREFIX without testing the thresholds; "
                         "repeatable. See ASSUMPTIONS 2b.")
    args = ap.parse_args()

    mins = parse_thresholds(args.min, "min")
    maxs = parse_thresholds(args.max, "max")
    always = []
    for p in args.always_keep or ():
        if "=" not in p:
            sys.exit(f"ERROR: --always-keep expects COLUMN=PREFIX, got {p!r}")
        col, _, pre = p.partition("=")
        if not pre:
            sys.exit(f"ERROR: --always-keep {p!r}: empty prefix would keep every anchor")
        always.append((col.strip(), pre))
    if not mins and not maxs:
        sys.exit("ERROR: no thresholds given; pass at least one --min or --max")

    out_json = args.out_prefix + ".jsonl"
    if os.path.exists(out_json):
        sys.exit(f"ERROR: {out_json} exists; refusing to overwrite")

    stem = args.in_json[:-len(".jsonl")] if args.in_json.endswith(".jsonl") else args.in_json
    in_meta_tsv = stem + ".anchor_meta.tsv"
    if not os.path.exists(in_meta_tsv):
        sys.exit(f"ERROR: {in_meta_tsv} not found. The JSON holds no annotations, so the sidecar "
                 f"is the only source for {sorted(set(mins) | set(maxs))}.")

    # --- decide pass/fail from the sidecar ------------------------------------------------
    sys.stderr.write(f"reading {in_meta_tsv} ...\n")
    passed, meta_rows, sites_all, sites_kept = set(), {}, set(), set()
    n_missing = 0
    with open(in_meta_tsv) as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(cols)}
        for c in sorted(set(mins) | set(maxs) | {c for c, _ in always}):
            if c not in idx:
                sys.exit(f"ERROR: column {c!r} is not in {in_meta_tsv}. Available: {cols}")
        i_name = idx["anchor_name"]
        i_site = idx.get("snarl")
        n_always = 0
        for line in fh:
            f = line.rstrip("\n").split("\t")
            name = f[i_name]
            if name in meta_rows:
                sys.exit(f"ERROR: duplicate anchor {name!r} in {in_meta_tsv}")
            meta_rows[name] = line
            if i_site is not None:
                sites_all.add(f[i_site])
            if any(f[idx[c]].startswith(pre) for c, pre in always):
                n_always += 1
                passed.add(name)
                if i_site is not None:
                    sites_kept.add(f[i_site])
                continue
            results, saw_missing = [], False
            for c, v, want_min in ([(c, v, True) for c, v in mins.items()]
                                   + [(c, v, False) for c, v in maxs.items()]):
                raw = f[idx[c]]
                if raw == args.missing_marker:
                    saw_missing = True
                    results.append(args.missing == "pass")
                    continue
                try:
                    x = float(raw)
                except ValueError:
                    sys.exit(f"ERROR: {c}={raw!r} on anchor {name!r} is neither a number nor the "
                             f"missing marker {args.missing_marker!r}")
                results.append(x >= v if want_min else x <= v)
            ok = any(results) if args.combine == "or" else all(results)
            if saw_missing:
                n_missing += 1
            if ok:
                passed.add(name)
                if i_site is not None:
                    sites_kept.add(f[i_site])

    # --- apply it to the JSON --------------------------------------------------------------
    sys.stderr.write(f"reading {args.in_json} ...\n")
    with open(args.in_json) as fh:
        recs = json.load(fh)
    if not isinstance(recs, list):
        sys.exit(f"ERROR: expected a JSON array, got {type(recs).__name__}")

    kept, n_in, n_out = [], 0, 0
    for i, rec in enumerate(recs):
        if not (isinstance(rec, list) and len(rec) == 2 and isinstance(rec[1], list)):
            sys.exit(f"ERROR: record {i} is not a [name, reads] pair")
        if rec[0] not in meta_rows:
            sys.exit(f"ERROR: anchor {rec[0]!r} is in the JSON but has no row in {in_meta_tsv}. "
                     f"The two files describe different anchor sets.")
        n_in += len(rec[1])
        if rec[0] in passed:
            kept.append(rec)
            n_out += len(rec[1])

    terms = [f"{c}>={v:g}" for c, v in mins.items()] + [f"{c}<={v:g}" for c, v in maxs.items()]
    sys.stderr.write(
        f"filter: {(' ' + args.combine.upper() + ' ').join(terms)}\n"
        f"kept {len(kept)}/{len(recs)} anchors ({100.0 * len(kept) / max(1, len(recs)):.1f}%), "
        f"{n_out}/{n_in} read entries ({100.0 * n_out / max(1, n_in):.1f}%)\n")
    if n_missing:
        verdict = "passed" if args.missing == "pass" else "failed"
        sys.stderr.write(f"{n_missing} anchors had {args.missing_marker!r} in a thresholded "
                         f"column; --missing={args.missing} so they were "
                         + (f"{'kept' if args.missing == 'pass' else 'dropped'}\n" if args.combine == "and" else
                            f"counted as having {verdict} that threshold (another can still keep them)\n"))
    if always:
        sys.stderr.write(f"{n_always} anchors kept without thresholds by --always-keep "
                         f"{' '.join(f'{c}={p}' for c, p in always)}\n")
    if sites_all:
        sys.stderr.write(f"sites: {len(sites_kept)}/{len(sites_all)} "
                         f"({100.0 * len(sites_kept) / len(sites_all):.1f}%)\n")

    with open(out_json, "w") as fh:
        json.dump(kept, fh, separators=(",", ":"))

    with open(args.out_prefix + ".anchor_meta.tsv", "w") as out:
        out.write("\t".join(cols) + "\n")
        for rec in kept:
            out.write(meta_rows[rec[0]])

    meta = {}
    if os.path.exists(stem + ".meta.json"):
        with open(stem + ".meta.json") as fh:
            meta = json.load(fh)
    meta["meta_filter"] = {
        "tool": "filter_anchors_json_by_meta.py",
        "input_json": os.path.abspath(args.in_json),
        "min": mins, "max": maxs, "combine": args.combine,
        "missing_policy": args.missing, "missing_marker": args.missing_marker,
        "anchors_with_missing_value": n_missing,
        "always_keep": [f"{c}={p}" for c, p in always], "anchors_always_kept": n_always,
        "note": f"thresholds are inclusive and {'ORed' if args.combine == 'or' else 'ANDed'}; the columns "
                "are site-level, so a site is kept or dropped whole",
        "anchors_in": len(recs), "anchors_kept": len(kept),
        "read_entries_in": n_in, "read_entries_kept": n_out,
        "sites_in": len(sites_all), "sites_kept": len(sites_kept),
    }
    with open(args.out_prefix + ".meta.json", "w") as fh:
        json.dump(meta, fh, indent=1)
    sys.stderr.write(f"wrote {out_json}\n")


if __name__ == "__main__":
    main()
