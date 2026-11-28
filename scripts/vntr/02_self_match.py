#!/usr/bin/env python3
"""Stage 2: local self-match of each anchor's read context.

For a sampled anchor instance at oriented offset o, take the k-mer immediately LEFT of the pin
(oseq[o-k+1 : o+1], ending at the last base before the pin) and the k-mer immediately RIGHT
(oseq[o+1 : o+1+k]), and count how many extra times each occurs (overlaps allowed) within
oseq[o-W : o+W]. A pin deep inside a tandem repeat has repeat sequence on BOTH sides, so both
k-mers recur once per unit; a pin at a repeat's edge has unique sequence on one side, which is
what anchors its position. So the per-instance flag used downstream is `both`: both sides recur.
`any` (either side) is reported too.

k defaults to 12 so single ONT errors inside a unit rarely erase every copy's exact match; a repeat
with >= 3 copies in the window still shows extra hits. Up to --max-reads instances per anchor are
sampled (the per-anchor fraction does not need every read), and each read is fetched once.

Output: anchor_selfmatch.tsv
  idx, n_sampled, frac_left, frac_right, frac_both, frac_any, mean_extra_left, mean_extra_right
"""

import argparse
import os
import sys
from multiprocessing import Pool

import numpy as np
import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import log, revcomp, write_tsv  # noqa: E402

K = W = FASTA = None


def _init(k, w, fasta):
    global K, W, FASTA
    K, W, FASTA = k, w, pysam.FastaFile(fasta)


def count_occ(hay, needle):
    c, i = 0, hay.find(needle)
    while i != -1:
        c += 1
        i = hay.find(needle, i + 1)
    return c


def _work(chunk):
    """chunk: list of (read_name, strand_array, offset_array, instance_index_array)."""
    out_idx, out_l, out_r = [], [], []
    for name, strands, offsets, idxs in chunk:
        seq = FASTA.fetch(name).upper()
        rc = None
        L = len(seq)
        for st, o, ix in zip(strands, offsets, idxs):
            if st == 1:
                if rc is None:
                    rc = revcomp(seq)
                oseq = rc
            else:
                oseq = seq
            lo, hi = max(0, o - W), min(L, o + W + 1)
            win = oseq[lo:hi]
            el = er = -1
            if o - K + 1 >= 0:
                km = oseq[o - K + 1:o + 1]
                if "N" not in km:
                    el = count_occ(win, km) - 1
            if o + 1 + K <= L:
                km = oseq[o + 1:o + 1 + K]
                if "N" not in km:
                    er = count_occ(win, km) - 1
            out_idx.append(ix)
            out_l.append(el)
            out_r.append(er)
    return np.array(out_idx, dtype=np.int64), np.array(out_l, dtype=np.int32), np.array(out_r, dtype=np.int32)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-dir", required=True, help="stage-1 output directory")
    ap.add_argument("--reads-fasta", required=True)
    ap.add_argument("-k", type=int, default=12)
    ap.add_argument("-w", "--window", type=int, default=500)
    ap.add_argument("--max-reads", type=int, default=15)
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    inst = np.load(os.path.join(args.in_dir, "instances.npz"))
    R, O, A, S = inst["read"], inst["offset"], inst["anchor"], inst["strand"]
    names = open(os.path.join(args.in_dir, "reads.txt")).read().split("\n")
    N = int(A.max()) + 1

    # sample up to --max-reads instances per anchor, uniformly at random
    rng = np.random.default_rng(args.seed)
    perm = rng.permutation(len(A))
    ps = perm[np.argsort(A[perm], kind="stable")]
    a_sorted = A[ps]
    first = np.r_[0, np.flatnonzero(a_sorted[1:] != a_sorted[:-1]) + 1]
    grp_start = np.repeat(first, np.diff(np.r_[first, len(a_sorted)]))
    rank = np.arange(len(a_sorted)) - grp_start
    sel = np.sort(ps[rank < args.max_reads])     # instance rows, still grouped by read
    log(f"sampled {len(sel):,} of {len(A):,} instances (<= {args.max_reads}/anchor)")

    # one work item per read
    rs = R[sel]
    b = np.r_[0, np.flatnonzero(rs[1:] != rs[:-1]) + 1, len(rs)]
    items = [(names[rs[b[i]]], S[sel[b[i]:b[i + 1]]].tolist(), O[sel[b[i]:b[i + 1]]].tolist(),
              sel[b[i]:b[i + 1]].tolist()) for i in range(len(b) - 1)]
    chunks = [items[i:i + 200] for i in range(0, len(items), 200)]
    log(f"{len(items):,} reads in {len(chunks):,} chunks, {args.threads} workers")

    ex_l = np.full(len(A), -2, dtype=np.int32)   # -2 = not sampled, -1 = too close to read end
    ex_r = np.full(len(A), -2, dtype=np.int32)
    with Pool(args.threads, initializer=_init, initargs=(args.k, args.window, args.reads_fasta)) as pool:
        for j, (ix, el, er) in enumerate(pool.imap_unordered(_work, chunks)):
            ex_l[ix], ex_r[ix] = el, er
            if (j + 1) % 50 == 0:
                log(f"  {j + 1:,}/{len(chunks):,} chunks")

    s_ = ex_l > -2
    vl = ex_l >= 0
    vr = ex_r >= 0
    vb = vl & vr
    def per_anchor(mask, weights=None):
        return np.bincount(A[mask], weights=None if weights is None else weights[mask], minlength=N)
    n_s = per_anchor(s_)
    n_l, n_r, n_b = per_anchor(vl), per_anchor(vr), per_anchor(vb)
    hit_l = per_anchor(vl & (ex_l > 0))
    hit_r = per_anchor(vr & (ex_r > 0))
    hit_b = per_anchor(vb & (ex_l > 0) & (ex_r > 0))
    hit_any = per_anchor(vb & ((ex_l > 0) | (ex_r > 0)))
    sum_l = per_anchor(vl, np.minimum(ex_l, 50).astype(np.float64))
    sum_r = per_anchor(vr, np.minimum(ex_r, 50).astype(np.float64))

    def frac(h, d):
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(d > 0, h / np.maximum(d, 1), np.nan)
    fl, fr, fb, fa = frac(hit_l, n_l), frac(hit_r, n_r), frac(hit_b, n_b), frac(hit_any, n_b)
    ml, mr = frac(sum_l, n_l), frac(sum_r, n_r)
    write_tsv(os.path.join(args.in_dir, "anchor_selfmatch.tsv"),
              ["idx", "n_sampled", "frac_left", "frac_right", "frac_both", "frac_any",
               "mean_extra_left", "mean_extra_right"],
              ((i, int(n_s[i]), *(None if np.isnan(v) else round(float(v), 4)
                                   for v in (fl[i], fr[i], fb[i], fa[i], ml[i], mr[i])))
               for i in range(N)))
    log(f"anchors with frac_both >= 0.5: {(np.nan_to_num(fb) >= 0.5).sum():,} / {N:,}")
    log("done")


if __name__ == "__main__":
    main()
