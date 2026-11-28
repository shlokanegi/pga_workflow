#!/usr/bin/env python3
"""Stage 8: remove a list of anchors from a vg-call anchor JSON triple.

Input and output are the `anchor_oriented` triple the vg-call-testing-wf pipeline passes between
stages: <prefix>.jsonl (one-line JSON array of [name, [[read, strand, s, e], ...]]),
<prefix>.anchor_meta.tsv (first column = anchor name) and <prefix>.meta.json. Records not on the
drop list are written back unchanged and in their original order; the meta.json gains a
`vntr_pruning` block recording what was removed.

Optionally (--drop-pins / --drop-reads, from stage 11) single read pins are removed too: a (read, anchor) pair from
the anchor's read list, or a read from every anchor; an anchor left without reads is dropped, and anchor_meta's
n_reads follows the new read lists.

Every name on the drop list must exist in the input. The lists are built from this same raw set
(vntr_pruning_dev stage 7), so a missing name means the list was built from a different anchor set --
that is refused rather than silently pruning nothing.

  python3 08_apply_drops.py --in-prefix raw/anchors --drop-list drop_P50.txt --out-prefix pruned/anchors
"""

import argparse
import json
from collections import defaultdict
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import check_coordinate_frame, iter_json_array, log  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-prefix", required=True)
    ap.add_argument("--drop-list", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--drop-pins", default="", help="TSV of read name, anchor name: pins removed from kept anchors")
    ap.add_argument("--drop-reads", default="", help="read names removed from every kept anchor")
    args = ap.parse_args()

    meta = check_coordinate_frame(args.in_prefix + ".meta.json")
    drop = {l.strip() for l in open(args.drop_list) if l.strip()}
    log(f"{len(drop):,} anchors on the drop list {args.drop_list}")
    pin_drop = defaultdict(set)
    if args.drop_pins:
        with open(args.drop_pins) as fh:
            for l in fh:
                f = l.rstrip("\n").split("\t")
                if len(f) >= 2:
                    pin_drop[f[1]].add(f[0])
    read_drop = {l.strip() for l in open(args.drop_reads) if l.strip()} if args.drop_reads else set()
    if pin_drop or read_drop:
        log(f"{sum(len(v) for v in pin_drop.values()):,} read pins and {len(read_drop):,} whole reads to remove")
    emptied, new_n, pins_removed = set(), {}, 0
    os.makedirs(os.path.dirname(os.path.abspath(args.out_prefix)), exist_ok=True)

    seen, kept, dropped, kept_entries, dropped_entries = set(), 0, 0, 0, 0
    with open(args.out_prefix + ".jsonl", "w") as out:
        out.write("[")
        first = True
        for rec in iter_json_array(args.in_prefix + ".jsonl", log=log):
            if rec[0] in drop:
                seen.add(rec[0])
                dropped += 1
                dropped_entries += len(rec[1])
                continue
            if read_drop or rec[0] in pin_drop:
                bad = pin_drop.get(rec[0], set())
                kept_reads = [x for x in rec[1] if x[0] not in read_drop and x[0] not in bad]
                if len(kept_reads) != len(rec[1]):
                    pins_removed += len(rec[1]) - len(kept_reads)
                    if not kept_reads:
                        emptied.add(rec[0])
                        continue
                    rec = [rec[0], kept_reads] + list(rec[2:])
                    new_n[rec[0]] = len(kept_reads)
            out.write(("" if first else ",") + json.dumps(rec, separators=(",", ":")))
            first = False
            kept += 1
            kept_entries += len(rec[1])
        out.write("]")
    missing = drop - seen
    if missing:
        os.remove(args.out_prefix + ".jsonl")
        sys.exit(f"ERROR: {len(missing):,} drop-list names are not in {args.in_prefix}.jsonl "
                 f"(e.g. {sorted(missing)[:3]}); the list was built from a different anchor set")

    n_meta = 0
    with open(args.in_prefix + ".anchor_meta.tsv") as fin, open(args.out_prefix + ".anchor_meta.tsv", "w") as fout:
        header = fin.readline()
        fout.write(header)
        cols = header.rstrip("\n").split("\t")
        nr_i = cols.index("n_reads") if "n_reads" in cols else None
        for line in fin:
            name = line.split("\t", 1)[0]
            if name in drop or name in emptied:
                continue
            if name in new_n and nr_i is not None:
                f = line.rstrip("\n").split("\t")
                f[nr_i] = str(new_n[name])
                line = "\t".join(f) + "\n"
            fout.write(line)
            n_meta += 1
    if n_meta != kept:
        sys.exit(f"ERROR: anchor_meta rows kept ({n_meta:,}) != JSON records kept ({kept:,})")

    meta = dict(meta)
    meta["vntr_pruning"] = {"source_prefix": os.path.abspath(args.in_prefix),
                            "drop_list": os.path.abspath(args.drop_list),
                            "anchors_dropped": dropped, "read_entries_dropped": dropped_entries,
                            "anchors_kept": kept, "read_entries_kept": kept_entries}
    if pin_drop or read_drop:
        meta["vntr_pruning"].update({"drop_pins": os.path.abspath(args.drop_pins) if args.drop_pins else None,
                                     "drop_reads": os.path.abspath(args.drop_reads) if args.drop_reads else None,
                                     "read_pins_removed": pins_removed, "anchors_emptied": len(emptied),
                                     "anchors_with_pins_removed": len(new_n)})
    meta.setdefault("counts", {})
    meta["counts"]["records"] = kept
    meta["counts"]["read_entries"] = kept_entries
    with open(args.out_prefix + ".meta.json", "w") as fh:
        json.dump(meta, fh, indent=1)
    log(f"kept {kept:,} anchors ({kept_entries:,} read entries), dropped {dropped:,} ({dropped_entries:,})")


if __name__ == "__main__":
    main()
