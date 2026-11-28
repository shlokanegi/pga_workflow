#!/usr/bin/env python3
"""Stage 11: lone-outlier reads -> read pins to drop (not anchors).

shasta2 builds each anchor-to-anchor edge from the reads on both anchors, and in long edges (longest read > 5,000 bp,
Theseus) one odd read can put its own sequence into the contig: run15 chr12 MAT 118.04 Mb (+206 bp from the one 5,021 bp
read of 18), chr1 MAT 187.03 Mb (+150, the one read 240 bp short), chr6 PAT 101.06 Mb (+564 from read d92a6aff, +977 bp
long in the next edge, the only read so). This finds such reads from the pins alone and drops them locally.

Per read, each pair of consecutive pins (a, b) gives delta = its distance - the median distance of edge a->b over all
reads (edges with >= --min-edge-reads reads). An outlier has |delta| >= --min-delta, is not undone by the read's
previous or next pair (one misplaced pin; the VNTR rules' business), and both anchors are placed on CHM13 outside cenSat.
It is LONE when fewer than --support-reads reads (itself included) have an outlier of the same sign and a similar size
(within max(15 bp, 20%)) linked to it along CHM13 (outliers of every read with |delta| >= --support-delta, chained when
<= --link bp apart): reads that agree on a length change -- a real allele, or a repeat expansion each read puts in a
different edge (the scattered-length rule's case) -- are never dropped.
For each lone outlier the read's pins from two before a to two after b are dropped (a snarl's two pins are 1-3 bp
apart), so it no longer supports the edges around that stretch.
A read with >= --whole-read-outliers lone outliers within --whole-read-window bp (a chimeric or otherwise odd read) is
dropped from every anchor.

Outputs (--out-dir): drop_pins.tsv (read name, anchor name), drop_reads.txt, lone_outliers.tsv, summary.json
"""
import argparse
import csv
import json
import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import log  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-dir", required=True, help="stage 1-3 directory (instances.npz, edges.npz, reads.txt, anchors_scored.tsv)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--censat-bed", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--min-delta", type=float, default=100.0)
    ap.add_argument("--support-delta", type=float, default=50.0)
    ap.add_argument("--support-reads", type=int, default=3)
    ap.add_argument("--min-edge-reads", type=int, default=4)
    ap.add_argument("--link", type=float, default=2000.0)
    ap.add_argument("--whole-read-outliers", type=int, default=2)
    ap.add_argument("--whole-read-window", type=float, default=20000.0)
    args = ap.parse_args()
    d = args.in_dir
    os.makedirs(args.out_dir, exist_ok=True)

    names, cpos = [], []
    with open(os.path.join(d, "anchors_scored.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            names.append(r["name"])
            try:
                cpos.append(float(r["chm13_pos"]))
            except ValueError:
                cpos.append(np.nan)
    cpos = np.array(cpos)
    N = len(names)
    with open(os.path.join(d, "reads.txt")) as fh:
        reads = [l.rstrip("\n") for l in fh]
    with open(args.censat_bed) as fh:
        cen = sorted((int(f[1]), int(f[2])) for f in (l.split("\t") for l in fh) if len(f) >= 3 and f[0] == args.chrom)

    E = np.load(os.path.join(d, "edges.npz"))
    ekey = E["a"].astype(np.int64) * N + E["b"]
    eo = np.argsort(ekey)
    ekey, emed, en = ekey[eo], E["median"][eo], E["n"][eo]
    I = np.load(os.path.join(d, "instances.npz"))
    R, O, A = I["read"], I["offset"], I["anchor"]
    m = (R[1:] == R[:-1]) & (A[1:] != A[:-1])
    j = np.flatnonzero(m)
    pa, pb, rd = A[j], A[j + 1], R[j]
    k = pa.astype(np.int64) * N + pb
    ix = np.clip(np.searchsorted(ekey, k), 0, len(ekey) - 1)
    ok = ekey[ix] == k
    delta = (O[j + 1] - O[j]).astype(float) - np.where(ok, emed[ix], np.nan)
    valid = ok & (np.where(ok, en[ix], 0) >= args.min_edge_reads)
    adj_next = np.r_[j[1:] == j[:-1] + 1, False]
    adj_prev = np.r_[False, adj_next[:-1]]
    tolc = np.maximum(10, 0.25 * np.abs(delta))
    comp = (adj_next & (np.abs(delta + np.r_[delta[1:], np.nan]) < tolc)) | \
           (adj_prev & (np.abs(delta + np.r_[np.nan, delta[:-1]]) < tolc))
    plo, phi = np.fmin(cpos[pa], cpos[pb]), np.fmax(cpos[pa], cpos[pb])
    placed = ~np.isnan(plo) & ~np.isnan(phi)
    if cen:
        starts = np.array([c0 for c0, _ in cen])
        ends = np.array([c1 for _, c1 in cen])
        i0 = np.clip(np.searchsorted(starts, np.where(placed, phi, 0), side="right") - 1, 0, len(cen) - 1)
        in_cen = placed & (starts[i0] < phi) & (ends[i0] > plo)
    else:
        in_cen = np.zeros(len(j), bool)
    base = valid & ~comp & placed & ~in_cen
    sup = np.flatnonzero(base & (np.abs(delta) >= args.support_delta))
    sup = sup[np.argsort(plo[sup])]
    # chain the support-level outliers along CHM13; within a chain count the reads agreeing with each candidate
    lone, cur, cur_hi = [], [], -1.0

    def judge(chain):
        if not chain:
            return
        ch = np.array(chain)
        dl, rr = delta[ch], rd[ch]
        for e in ch[np.abs(delta[ch]) >= args.min_delta]:
            x = delta[e]
            same = (np.sign(dl) == np.sign(x)) & (np.abs(dl - x) <= max(15.0, 0.2 * abs(x)))
            if len(np.unique(rr[same])) < args.support_reads:
                lone.append(int(e))
    for e in sup:
        if cur and plo[e] > cur_hi + args.link:
            judge(cur)
            cur, cur_hi = [], -1.0
        cur.append(e)
        cur_hi = max(cur_hi, phi[e])
    judge(cur)

    # reads with several lone outliers close together are dropped whole
    by_read = defaultdict(list)
    for e in lone:
        by_read[int(rd[e])].append(e)
    whole = set()
    for r_, es in by_read.items():
        p = sorted(plo[e] for e in es)
        if any(p[i + args.whole_read_outliers - 1] - p[i] <= args.whole_read_window
               for i in range(len(p) - args.whole_read_outliers + 1)):
            whole.add(r_)
    pins = set()
    for e in lone:
        r_ = int(rd[e])
        if r_ in whole:
            continue
        # the read's pins from two before a to two after b: a snarl's two pins sit 1-3 bp apart, so the neighbouring
        # edge (where the odd sequence may sit, as for d92a6aff) loses the read too
        for t in range(max(0, j[e] - 2), min(len(R), j[e] + 4)):
            if R[t] == r_:
                pins.add((reads[r_], names[int(A[t])]))
    with open(os.path.join(args.out_dir, "drop_pins.tsv"), "w") as fh:
        for r_, a_ in sorted(pins):
            fh.write(f"{r_}\t{a_}\n")
    with open(os.path.join(args.out_dir, "drop_reads.txt"), "w") as fh:
        for r_ in sorted(reads[x] for x in whole):
            fh.write(r_ + "\n")
    with open(os.path.join(args.out_dir, "lone_outliers.tsv"), "w") as fh:
        fh.write("read\tanchor_a\tanchor_b\tchm13_lo\tchm13_hi\tread_distance\tedge_median\tdelta\tedge_reads\twhole_read_dropped\n")
        for e in sorted(lone, key=lambda e: plo[e]):
            fh.write(f"{reads[int(rd[e])]}\t{names[int(pa[e])]}\t{names[int(pb[e])]}\t{int(plo[e])}\t{int(phi[e])}\t"
                     f"{int(O[j[e] + 1] - O[j[e]])}\t{emed[ix[e]]:.0f}\t{delta[e]:+.0f}\t{int(en[ix[e]])}\t{int(int(rd[e]) in whole)}\n")
    n_reads = len(np.unique(R))
    summ = {"params": vars(args), "read_pairs": int(len(j)), "support_level_outliers": int(len(sup)),
            "lone_outliers": len(lone), "reads_with_lone_outliers": len(by_read), "reads_dropped_whole": len(whole),
            "reads_total": int(n_reads), "pins_dropped": len(pins)}
    with open(os.path.join(args.out_dir, "summary.json"), "w") as fh:
        json.dump(summ, fh, indent=1)
    log(json.dumps({k: v for k, v in summ.items() if k != "params"}))


if __name__ == "__main__":
    main()
