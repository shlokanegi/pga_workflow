#!/usr/bin/env python3
"""Post-run checks on a merged RBH anchor set.  Run it on every real output, not just once.

The three that matter, in order of how badly they fail if violated:

1. JOURNEY INVARIANT -- no two anchors may occupy the same (read, strand, position). shasta2
   aborts the whole assembly with "Invalid Journey ... Two anchors at the same position of an
   oriented read" if this is broken, and RBH anchors are the only thing here that can break it.
   The engine enforces it per-pair and globally, but a sharded run reconstructs that global step,
   so it is re-checked on the finished file.

2. CONSERVATION -- every input anchor still present, unchanged, and every anchor has exactly one
   sidecar row. Guards the pass-through/merge writer.

3. STRAND FRAME -- the silent one. If the oriented-frame assumption were wrong, reads would be
   sliced from the wrong end and the failure would show up as a raised strand_frame_mismatch rate
   and a strand-dependent gap length, not as an error.
"""

import argparse
import json
import statistics
import sys
from collections import Counter, defaultdict


def iter_array(path):
    dec = json.JSONDecoder()
    buf = open(path).read()
    i = buf.index("[") + 1
    while True:
        while i < len(buf) and buf[i] in " ,\n\t\r":
            i += 1
        if i >= len(buf) or buf[i] == "]":
            return
        rec, i = dec.raw_decode(buf, i)
        yield rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--merged-jsonl", required=True)
    ap.add_argument("--merged-meta", required=True)
    ap.add_argument("--original-jsonl", required=True)
    ap.add_argument("--pair-stats", default=None)
    a = ap.parse_args()

    fails = []

    # ---- 1. journey invariant -------------------------------------------------------------
    occupied = defaultdict(set)
    collisions = []
    n_rbh = n_total = 0
    merged = {}
    for rec in iter_array(a.merged_jsonl):
        name, reads = rec[0], rec[1]
        n_total += 1
        if "@rbh" in name:
            n_rbh += 1
        merged[name] = reads
        for rd, strand, s, e in reads:
            key = (rd, strand)
            for pos in range(s, max(e, s + 1)):
                if pos in occupied[key]:
                    if len(collisions) < 5:
                        collisions.append((name, rd, strand, pos))
                else:
                    occupied[key].add(pos)
    if collisions:
        fails.append(f"JOURNEY INVARIANT: {len(collisions)}+ colliding positions, "
                     f"e.g. {collisions[:3]} -- shasta2 will abort")
    print(f"1. journey invariant : {'FAIL' if collisions else 'ok'} "
          f"({n_total:,} anchors, {n_rbh:,} RBH)")

    # ---- 2. conservation ------------------------------------------------------------------
    n_in = 0
    changed = []
    for rec in iter_array(a.original_jsonl):
        n_in += 1
        got = merged.get(rec[0])
        if got is None:
            changed.append(f"{rec[0]} missing from output")
        elif got != rec[1]:
            changed.append(f"{rec[0]} read list changed")
        if len(changed) > 3:
            break
    if changed:
        fails.append(f"CONSERVATION: {changed[:3]}")
    if n_total != n_in + n_rbh:
        fails.append(f"CONSERVATION: {n_total} out != {n_in} in + {n_rbh} rbh")
    print(f"2. conservation      : {'FAIL' if changed or n_total != n_in + n_rbh else 'ok'} "
          f"({n_in:,} in + {n_rbh:,} rbh = {n_total:,} out)")

    # sidecar 1:1
    side = set()
    dupes = 0
    with open(a.merged_meta) as fh:
        fh.readline()
        for line in fh:
            nm = line.split("\t", 1)[0]
            if nm in side:
                dupes += 1
            side.add(nm)
    missing = set(merged) - side
    extra = side - set(merged)
    if dupes or missing or extra:
        fails.append(f"SIDECAR: {dupes} dupes, {len(missing)} json-only, {len(extra)} tsv-only")
    print(f"   sidecar 1:1       : {'FAIL' if dupes or missing or extra else 'ok'} "
          f"({len(side):,} rows)")

    # ---- 3. strand frame ------------------------------------------------------------------
    if a.pair_stats:
        status = Counter()
        by_strand = defaultdict(list)
        with open(a.pair_stats) as fh:
            hdr = None
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if hdr is None:
                    hdr = {c: i for i, c in enumerate(f)}
                    continue
                status[f[hdr["status"]]] += 1
                if f[hdr["status"]] != "ok":
                    continue
                strands = f[hdr["common_reads_strands"]].split(",")
                spans = f[hdr["readspans"]].split(",")
                for st, sp in zip(strands, spans):
                    if sp:
                        by_strand[st].append(int(sp))
        tot = sum(status.values())
        mism = status.get("strand_frame_mismatch", 0)
        rate = 100 * mism / max(tot, 1)
        bad = rate > 5.0
        print(f"3. strand frame      : {'FAIL' if bad else 'ok'} "
              f"(strand_frame_mismatch {mism:,}/{tot:,} = {rate:.2f}%)")
        if bad:
            fails.append(f"STRAND FRAME: mismatch rate {rate:.1f}% -- the oriented-frame "
                         f"assumption may be wrong")
        if len(by_strand) == 2:
            m0 = statistics.median(by_strand["0"])
            m1 = statistics.median(by_strand["1"])
            ratio = max(m0, m1) / max(min(m0, m1), 1)
            skew = ratio > 1.5
            print(f"   gap len by strand : {'FAIL' if skew else 'ok'} "
                  f"(strand0 median {m0}, strand1 median {m1}, ratio {ratio:.2f})")
            if skew:
                fails.append(f"STRAND FRAME: gap length differs by strand ({m0} vs {m1}); "
                             f"strand-1 reads may be sliced from the wrong end")
        print(f"   POA status        : {dict(status.most_common())}")

    print()
    if fails:
        print("FAILED:")
        for f in fails:
            print(f"  - {f}")
        sys.exit(1)
    print("all checks passed")


if __name__ == "__main__":
    main()
