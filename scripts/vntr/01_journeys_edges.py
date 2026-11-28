#!/usr/bin/env python3
"""Stage 1: anchor instances -> per-read journeys -> adjacent-anchor edges.

Every (read, offset) instance of every anchor is loaded into flat numpy arrays and sorted by
(read, offset). That sorted order IS each read's journey: in the `anchor_oriented` frame an offset
increases along the genome on both strands, so no strand handling is needed here. Consecutive
instances of two DIFFERENT anchors in one read give one observation of edge A->B, with distance
d = offset(B) - offset(A).

Per edge we keep n, median, MAD and a few quantiles of d. A clean edge's distances agree to within
the ONT error; an edge inside a tandem repeat does not, because reads place its anchors a whole
number of repeat units apart (stutter). Scoring that against a background comes in stage 3.

Also counted per anchor: `n_revisit_reads`, the number of reads that carry the SAME anchor at two
or more offsets. That is the signature of a repeat collapsed into a graph cycle.

Outputs (in --out-dir):
  anchors.tsv       idx, name, snarl, slot, node, n_inst, n_reads, n_revisit_reads
  edges.npz         a, b, n, median, mad, q10, q90, dmin, dmax   (one row per distinct A->B)
  instances.npz     read, offset, anchor, strand -- sorted by (read, offset); stage 2/4 reuse it
  reads.txt         read name per read index
"""

import argparse
import array
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import check_coordinate_frame, iter_json_array, log, parse_anchor_name, write_tsv  # noqa: E402


def group_bounds(sorted_keys):
    starts = np.flatnonzero(np.r_[True, sorted_keys[1:] != sorted_keys[:-1]])
    ends = np.r_[starts[1:], len(sorted_keys)]
    return starts, ends


def grouped_median(values_sorted_within_group, starts, n):
    """Median per group, for values already sorted ascending within each group."""
    lo = values_sorted_within_group[starts + (n - 1) // 2]
    hi = values_sorted_within_group[starts + n // 2]
    return (lo + hi) / 2.0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--anchors-jsonl", required=True)
    ap.add_argument("--anchors-meta-json", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    check_coordinate_frame(args.anchors_meta_json)
    os.makedirs(args.out_dir, exist_ok=True)

    read_ids = {}
    r_arr, o_arr, a_arr, s_arr = array.array("i"), array.array("i"), array.array("i"), array.array("b")
    anchors = []
    log(f"streaming {args.anchors_jsonl}")
    for ai, rec in enumerate(iter_json_array(args.anchors_jsonl, log=log)):
        name, entries = rec[0], rec[1]
        snarl, slot, node = parse_anchor_name(name)
        for read, strand, s, _e in entries:
            ri = read_ids.get(read)
            if ri is None:
                ri = len(read_ids)
                read_ids[read] = ri
            r_arr.append(ri)
            o_arr.append(s)
            a_arr.append(ai)
            s_arr.append(strand)
        anchors.append((name, snarl, slot, node, len(entries)))
    N = len(anchors)
    R = np.frombuffer(r_arr, dtype=np.int32).copy()
    O = np.frombuffer(o_arr, dtype=np.int32).copy()
    A = np.frombuffer(a_arr, dtype=np.int32).copy()
    S = np.frombuffer(s_arr, dtype=np.int8).copy()
    del r_arr, o_arr, a_arr, s_arr
    log(f"{N:,} anchors, {len(A):,} instances, {len(read_ids):,} reads")

    order = np.lexsort((O, R))
    R, O, A, S = R[order], O[order], A[order], S[order]

    # reads per anchor, and reads that carry an anchor more than once
    key = R.astype(np.int64) * N + A
    uk, cnt = np.unique(key, return_counts=True)
    n_reads = np.bincount((uk % N).astype(np.int64), minlength=N)
    n_revisit = np.bincount((uk[cnt > 1] % N).astype(np.int64), minlength=N)
    log(f"anchors carried twice+ by some read: {(n_revisit > 0).sum():,}")

    # consecutive instances within a read -> edges
    same = R[1:] == R[:-1]
    ea, eb = A[:-1][same], A[1:][same]
    ed = (O[1:] - O[:-1])[same]
    keep = ea != eb
    ea, eb, ed = ea[keep], eb[keep], ed[keep]
    ekey = ea.astype(np.int64) * N + eb
    o2 = np.lexsort((ed, ekey))
    ekey, ed = ekey[o2], ed[o2].astype(np.float64)
    starts, ends = group_bounds(ekey)
    n = ends - starts
    med = grouped_median(ed, starts, n)
    absdev = np.abs(ed - np.repeat(med, n))
    o3 = np.lexsort((absdev, np.repeat(np.arange(len(n)), n)))
    mad = grouped_median(absdev[o3], starts, n)
    q10 = ed[starts + np.floor(0.10 * (n - 1)).astype(np.int64)]
    q90 = ed[starts + np.floor(0.90 * (n - 1)).astype(np.int64)]
    gk = ekey[starts]
    log(f"{len(ed):,} adjacent-pair observations -> {len(n):,} distinct edges "
        f"({(n >= 5).sum():,} with >=5 reads)")

    np.savez_compressed(os.path.join(args.out_dir, "edges.npz"),
                        a=(gk // N).astype(np.int32), b=(gk % N).astype(np.int32),
                        n=n.astype(np.int32), median=med, mad=mad, q10=q10, q90=q90,
                        dmin=ed[starts], dmax=ed[ends - 1])
    np.savez_compressed(os.path.join(args.out_dir, "instances.npz"), read=R, offset=O, anchor=A, strand=S)
    names = [None] * len(read_ids)
    for r, i in read_ids.items():
        names[i] = r
    with open(os.path.join(args.out_dir, "reads.txt"), "w") as fh:
        fh.write("\n".join(names) + "\n")
    write_tsv(os.path.join(args.out_dir, "anchors.tsv"),
              ["idx", "name", "snarl", "slot", "node", "n_inst", "n_reads", "n_revisit_reads"],
              ((i, a[0], a[1], a[2], a[3], a[4], int(n_reads[i]), int(n_revisit[i]))
               for i, a in enumerate(anchors)))
    log("done")


if __name__ == "__main__":
    main()
