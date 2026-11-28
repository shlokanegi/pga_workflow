#!/usr/bin/env python3
"""Put back dropped homozygous anchors inside long anchor steps, so that no shasta2 edge has to span them.

shasta2 assembles the sequence of an anchor-to-anchor edge with abpoa when the longest read sequence in it is at most
5,000 bp, and with Theseus above that (LocalAssembly7::Options::maxAbpoaLength, hard-wired). In run15's Finals, steps
>= 5 kb come out >= 50 bp longer than shasta2's own read-based estimate 1.4-4.4% of the time (< 1 kb: 0.003%), and the
large insertions GQC calls inside them are one read's insertion copied into the consensus (chr1 35.77 Mb: 738 bp that
only read 0ab02fdb carries, in a 5.3 kb edge of 17 reads). vg call only places anchors at snarls, so long steps are
low-diversity stretches whose few anchors the quality filter removed (gqn 0.04 or '.').

This takes the filtered triple (--kept) and adds back, from the triple the filters started from (--source), every
anchor that
  * belongs to a homozygous site (its snarl has slot 0 only in the source set),
  * has >= --min-reads read placements,
  * is not in CHM13 cenSat +/- --censat-flank (by --anchors-scored chm13_pos; unplaced anchors are left out), and
  * sits in a long step: on >= --min-frac of its reads (and on >= 2), the kept anchor before it on that read has a
    median step to its next kept anchor > --min-step, or the kept anchor after it has a median step from its previous
    kept anchor > --min-step. Steps are measured along reads in the anchor_oriented frame, per (read, strand).
Anchors keep the source order; records are never edited. Writes the triple under --out-prefix, a per-candidate table
<out-prefix>.long_step_rescue.tsv, and adds a "long_step_rescue" record to the meta.json.
"""
import argparse
import bisect
import csv
import json
import os
import statistics
import sys
from collections import defaultdict


def triple(prefix):
    return prefix + ".jsonl", prefix + ".anchor_meta.tsv", prefix + ".meta.json"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", required=True, help="prefix of the triple the filters started from")
    ap.add_argument("--kept", required=True, help="prefix of the filtered triple")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--min-step", type=int, default=5000)
    ap.add_argument("--min-reads", type=int, default=10)
    ap.add_argument("--min-frac", type=float, default=0.5)
    ap.add_argument("--anchors-scored", required=True, help="the set's vntr/anchors_scored.tsv (chm13_pos per anchor)")
    ap.add_argument("--censat-bed", required=True, help="CHM13 cenSat BED")
    ap.add_argument("--censat-flank", type=int, default=30000)
    ap.add_argument("--chrom", required=True)
    a = ap.parse_args()

    src_json, src_meta, _ = triple(a.source)
    kept_json, _, kept_mj = triple(a.kept)
    out_json, out_meta, out_mj = triple(a.out_prefix)
    if os.path.exists(out_json):
        sys.exit(f"ERROR: {out_json} exists; refusing to overwrite")

    cen = []
    with open(a.censat_bed) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) >= 3 and f[0] == a.chrom:
                cen.append((int(f[1]) - a.censat_flank, int(f[2]) + a.censat_flank))
    pos = {}
    with open(a.anchors_scored) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                pos[r["name"]] = float(r["chm13_pos"])
            except ValueError:
                pass

    with open(kept_json) as fh:
        kept_recs = json.load(fh)
    kept = {rec[0] for rec in kept_recs}
    meta_rows, slots, snarl_of = {}, defaultdict(set), {}
    with open(src_meta) as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        i = {c: k for k, c in enumerate(cols)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            n = f[i["anchor_name"]]
            meta_rows[n] = line
            slots[f[i["snarl"]]].add(f[i["slot"]])
            snarl_of[n] = f[i["snarl"]]
    with open(src_json) as fh:
        recs = json.load(fh)
    missing = kept - {r[0] for r in recs}
    if missing:
        sys.exit(f"ERROR: {len(missing)} kept anchors are not in the source triple (e.g. {next(iter(missing))!r})")

    # kept anchors along each (read, strand), and each kept anchor's median step to its next / from its previous one
    per_read = defaultdict(list)
    for rec in kept_recs:
        for read, strand, st, _en in rec[1]:
            per_read[(read, int(strand))].append((st, rec[0]))
    nxt, prv = defaultdict(list), defaultdict(list)
    for v in per_read.values():
        v.sort()
        for (p1, n1), (p2, n2) in zip(v, v[1:]):
            nxt[n1].append(p2 - p1)
            prv[n2].append(p2 - p1)
    step_after = {n: statistics.median(d) for n, d in nxt.items()}
    step_before = {n: statistics.median(d) for n, d in prv.items()}
    offs = {k: [p for p, _ in v] for k, v in per_read.items()}

    def in_censat(p):
        return any(lo <= p < hi for lo, hi in cen)

    report, rescued = [], set()
    n_cand = 0
    for rec in recs:
        n = rec[0]
        if n in kept or len(slots[snarl_of[n]]) != 1 or len(rec[1]) < a.min_reads:
            continue
        p = pos.get(n)
        if p is None or in_censat(p):
            continue
        n_cand += 1
        tot = ins = 0
        for read, strand, st, _en in rec[1]:
            k = (read, int(strand))
            v, P = per_read.get(k, []), offs.get(k, [])
            j = bisect.bisect_left(P, st)
            A = v[j - 1][1] if j > 0 else None
            B = v[j][1] if j < len(v) else None
            tot += 1
            if (A and step_after.get(A, 0) > a.min_step) or (B and step_before.get(B, 0) > a.min_step):
                ins += 1
        ok = tot >= 2 and ins >= a.min_frac * tot
        report.append((n, int(p), tot, ins, int(ok)))
        if ok:
            rescued.add(n)

    out = [rec for rec in recs if rec[0] in kept or rec[0] in rescued]
    with open(out_json, "w") as fh:
        json.dump(out, fh, separators=(",", ":"))
    with open(out_meta, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for rec in out:
            fh.write(meta_rows[rec[0]])
    with open(a.out_prefix + ".long_step_rescue.tsv", "w") as fh:
        fh.write("anchor\tchm13_pos\tread_instances\tinstances_in_long_step\trescued\n")
        for r in report:
            fh.write("\t".join(map(str, r)) + "\n")
    meta = {}
    if os.path.exists(kept_mj):
        with open(kept_mj) as fh:
            meta = json.load(fh)
    meta["long_step_rescue"] = {
        "tool": "rescue_long_step_anchors.py", "source": os.path.abspath(src_json), "min_step": a.min_step,
        "min_reads": a.min_reads, "min_frac": a.min_frac, "censat_flank": a.censat_flank,
        "candidates": n_cand, "anchors_kept_before": len(kept), "anchors_added": len(rescued), "anchors_out": len(out),
    }
    with open(out_mj, "w") as fh:
        json.dump(meta, fh, indent=1)
    sys.stderr.write(f"homozygous dropped anchors outside cenSat with >= {a.min_reads} reads: {n_cand:,}; "
                     f"in steps > {a.min_step:,} bp and added: {len(rescued):,}; {len(kept):,} -> {len(out):,}\n")


if __name__ == "__main__":
    main()
