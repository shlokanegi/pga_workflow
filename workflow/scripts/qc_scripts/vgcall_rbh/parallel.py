#!/usr/bin/env python3
"""A better-balanced drop-in for the engine's POA dispatcher.

WHY PATCH RATHER THAN PRE-SORT
------------------------------
The obvious way to load-balance is to hand `find_read_based_hets` a permuted pair list. That does
nothing: the engine dedups and RE-SORTS the pairs itself (het_generator.py:812-818,
`sorted(uniq, key=snarl_sort_key)`), so any ordering chosen by the caller is discarded before the
work is split. The only effective injection point is the dispatcher itself.

WHAT THE STOCK DISPATCHER DOES, AND WHY IT STRAGGLES
----------------------------------------------------
`_run_pairs_parallel` cuts the (now snarl-ordered) list into `threads * 4` CONTIGUOUS slices and
`pool.map`s them. Snarl order is genomic order, and long gaps cluster genomically, so one slice can
inherit a run of multi-second pairs while the rest finish early. With the measured cost skew --
top 10% of pairs carrying ~60% of the work, worst single pair ~3 min (see cost_model) -- that is
the difference between a 10-minute and a 40-minute stage.

WHAT THIS DOES INSTEAD
----------------------
Longest-processing-time-first with DYNAMIC dispatch: cost every pair, sort descending, cut into
many small chunks (~`threads * 16`), and feed them through `imap_unordered`. Workers pull the
expensive chunks first and backfill with cheap ones, which is robust to the cost model being
imperfect in a way that static bucketing is not.

DETERMINISM
-----------
The stock dispatcher notes that `pool.map` is ordered "so the outcome is deterministic". That
matters: `_resolve_site_overlaps_by_coverage` breaks coverage ties by list position (Python's sort
is stable), so a different site order can resolve an overlapping tied pair differently.
`imap_unordered` gives up that ordering, so this re-sorts sites and pair rows into a canonical key
before returning. Determinism is therefore restored explicitly rather than inherited from the
scheduler -- which also makes it hold across shard counts.
"""

import gc
import multiprocessing

from cost_model import estimate_cost_ms, median_gap_for_pair


def _site_sort_key(site):
    """Canonical, scheduler-independent ordering for emitted sites."""
    first = ""
    for entries in site.get("alleles", ()):
        if entries:
            first = str(entries[0][0])
            break
    return (site.get("s1"), site.get("s2"), site.get("variant_type", ""),
            tuple(site.get("seqs", ())), first)


def make_balanced_dispatcher(het_generator, log=print, diag_out=None):
    """Return a `_run_pairs_parallel`-compatible callable with LPT dynamic scheduling."""

    def _run_pairs_parallel_balanced(pairs, snarl_reads, read_sequences, read_anchor_intervals,
                                     params, threads):
        costed = []
        for p in pairs:
            gap, n = median_gap_for_pair(p, snarl_reads)
            costed.append((estimate_cost_ms(gap, n or 40), p))
        costed.sort(key=lambda t: -t[0])
        ordered = [p for _c, p in costed]

        total_ms = sum(c for c, _ in costed)
        worst_s = costed[0][0] / 1000.0 if costed else 0.0
        log(f"  cost model: {len(pairs):,} pairs, est. {total_ms / 3.6e6:.2f} h serial "
            f"(~{total_ms / 1000.0 / max(threads, 1) / 60:.1f} min on {threads} threads), "
            f"worst single pair {worst_s:.1f} s")
        if diag_out is not None:
            diag_out.update({"est_serial_h": total_ms / 3.6e6,
                             "est_worst_pair_s": worst_s, "n_pairs": len(pairs)})

        # Many small chunks so the pool can backfill; chunk 1 holds the most expensive pairs.
        n_chunks = min(len(ordered), max(threads * 16, 1))
        size = (len(ordered) + n_chunks - 1) // n_chunks
        chunks = [ordered[i:i + size] for i in range(0, len(ordered), size)]

        het_generator._RBH_SHARED = {
            "snarl_reads": snarl_reads, "read_sequences": read_sequences,
            "read_anchor_intervals": read_anchor_intervals, "params": params,
        }
        # Move everything already allocated out of the GC's sight before forking. Without this the
        # collector walks these objects in the parent, touching refcounts on shared pages and
        # forcing copy-on-write to duplicate several GB per worker.
        gc.freeze()
        sites, pair_rows = [], []
        stats = het_generator._new_stats()
        try:
            with multiprocessing.Pool(processes=threads,
                                      initializer=het_generator._rbh_worker_init) as pool:
                done = 0
                for chunk_sites, chunk_stats, chunk_rows in pool.imap_unordered(
                        het_generator._process_pair_chunk, chunks, chunksize=1):
                    sites.extend(chunk_sites)
                    pair_rows.extend(chunk_rows)
                    for k, v in chunk_stats.items():
                        stats[k] += v
                    done += 1
                    if done % max(1, len(chunks) // 10) == 0:
                        log(f"    POA {done}/{len(chunks)} chunks")
        finally:
            het_generator._RBH_SHARED = None
            gc.unfreeze()

        # Restore a deterministic order (see module docstring).
        sites.sort(key=_site_sort_key)
        pair_rows.sort(key=lambda r: (r.get("snarl_1"), r.get("snarl_2")))
        return sites, stats, pair_rows

    return _run_pairs_parallel_balanced


def install(het_generator, log=print, diag_out=None):
    """Swap the engine's dispatcher for the balanced one. Returns the original, for restoring."""
    original = het_generator._run_pairs_parallel
    het_generator._run_pairs_parallel = make_balanced_dispatcher(het_generator, log, diag_out)
    return original
