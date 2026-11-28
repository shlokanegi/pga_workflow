#!/usr/bin/env python3
"""Load-balance the POA stage.

WHY THIS EXISTS
---------------
abPOA cost is strongly superlinear in the length of the gap being aligned. Measured on this
cluster (abPOA 1.5.6, read counts taken from the p50/p90/p99 of a real vg-anchors run):

    36 reads x    75 bp      4.3 ms
    47 reads x   400 bp     22.4 ms
    57 reads x 1,300 bp    132.9 ms
    60 reads x 9,000 bp  5,378.5 ms        <- 1250x the 75 bp case

Against vg-call's measured gap distribution (p50 181 bp, p90 1,001 bp, p99 3,045 bp, max 52,945 bp)
this makes the work extremely skewed: the top 10% of pairs carry ~60% of the total cost, and a
single worst-case pair takes minutes.

That matters because of HOW the engine parallelises. `_run_pairs_parallel` splits the pair list
into `threads * 4` CONTIGUOUS slices and `pool.map`s them. Contiguous slicing of a list that is
sorted (the engine sorts by snarl_sort_key, so adjacent pairs are genomically adjacent, and long
gaps cluster) hands one worker a run of expensive pairs while others idle.

Rather than patch the engine, the pair list is pre-permuted here so that every contiguous slice
gets a balanced mix: sort by estimated cost descending (longest-processing-time-first) and deal
round-robin into `threads * 4` buckets, then concatenate the buckets. LPT is the standard greedy
makespan heuristic and is within 4/3 of optimal; dealing into exactly the slices the engine will
cut means the balance survives its chunking.
"""

import bisect
import math

# (gap_bp, milliseconds) measured as described above.
_CAL_X = [75, 400, 1300, 9000]
_CAL_Y = [4.3, 22.4, 132.9, 5378.5]


def estimate_cost_ms(gap_bp, n_reads=40):
    """Projected abPOA wall time for one pair, in ms.

    Log-log interpolation between the calibration points, linear below the first and quadratic
    above the last (POA is ~O(L^2) in the band where it stops fitting in cache). Scaled linearly
    in read count off the ~40-read baseline the calibration was taken at. Only ever used for
    RELATIVE ordering, so absolute accuracy past the measured range does not matter -- what
    matters is that a 9 kb pair sorts far ahead of a 200 bp one.
    """
    L = max(int(gap_bp), 1)
    if L <= _CAL_X[0]:
        ms = _CAL_Y[0] * L / _CAL_X[0]
    elif L >= _CAL_X[-1]:
        ms = _CAL_Y[-1] * (L / _CAL_X[-1]) ** 2
    else:
        i = bisect.bisect_left(_CAL_X, L)
        x0, x1, y0, y1 = _CAL_X[i - 1], _CAL_X[i], _CAL_Y[i - 1], _CAL_Y[i]
        t = (math.log(L) - math.log(x0)) / (math.log(x1) - math.log(x0))
        ms = math.exp(math.log(y0) + t * (math.log(y1) - math.log(y0)))
    return ms * max(n_reads, 1) / 40.0


def median_gap_for_pair(pair, snarl_reads):
    """Median inter-snarl gap over the reads a pair shares, mirroring the engine's own slicing.

    Returns (gap_bp, n_common_reads); (0, 0) when the snarls share no reads. Uses the same
    `aHi:bLo` / `bHi:aLo` rule as `_process_snarl_pair` so the estimate tracks the work actually
    done, and ignores reads on opposite strands for the same reason the engine drops them.
    """
    a, b = pair
    da = snarl_reads.get(a)
    db = snarl_reads.get(b)
    if not da or not db:
        return 0, 0
    if len(db) < len(da):
        da, db = db, da
        a, b = b, a
    gaps = []
    for name, (sa, a_lo, a_hi) in da.items():
        other = db.get(name)
        if other is None:
            continue
        sb, b_lo, b_hi = other
        if sa != sb:
            continue
        if a_hi <= b_lo:
            gaps.append(b_lo - a_hi)
        elif b_hi <= a_lo:
            gaps.append(a_lo - b_hi)
    if not gaps:
        return 0, 0
    gaps.sort()
    return gaps[len(gaps) // 2], len(gaps)


def balance_pairs(pairs, snarl_reads, threads, log=print):
    """Permute `pairs` so the engine's contiguous `threads*4` slices carry equal estimated cost.

    Returns (permuted_pairs, diagnostics). The permutation is a pure reordering -- no pair is
    added or dropped -- so results are unchanged; only the makespan is.
    """
    if threads <= 1 or len(pairs) <= 1:
        return list(pairs), {}

    costed = []
    for p in pairs:
        gap, n = median_gap_for_pair(p, snarl_reads)
        costed.append((estimate_cost_ms(gap, n or 40), p))
    costed.sort(key=lambda t: -t[0])

    n_buckets = min(len(pairs), threads * 4)
    buckets = [[] for _ in range(n_buckets)]
    loads = [0.0] * n_buckets
    # Deal LPT round-robin: with costs already descending, round-robin IS the greedy assignment
    # for equal-capacity buckets, and is O(n) rather than a heap per item.
    for i, (cost, p) in enumerate(costed):
        b = i % n_buckets
        buckets[b].append(p)
        loads[b] += cost

    out = [p for b in buckets for p in b]
    total = sum(loads)
    diag = {
        "n_pairs": len(pairs),
        "n_buckets": n_buckets,
        "est_total_serial_s": total / 1000.0,
        "est_makespan_s": max(loads) / 1000.0,
        "imbalance": (max(loads) / (total / n_buckets)) if total else 1.0,
        "max_single_pair_s": costed[0][0] / 1000.0 if costed else 0.0,
    }
    log(f"  cost model: est. {diag['est_total_serial_s'] / 3600:.2f} h serial, "
        f"worst single pair {diag['max_single_pair_s']:.1f} s, "
        f"balanced across {n_buckets} slices (imbalance {diag['imbalance']:.2f}x)")
    return out, diag
