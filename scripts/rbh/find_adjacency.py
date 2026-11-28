#!/usr/bin/env python3
"""Adjacent snarl pairs for vg-call anchors.

This is the ONE part of the vg-anchors RBH pipeline that cannot be reused verbatim, and the reason
is worth stating precisely because getting it wrong is silent.

`het_generator.find_adjacent_snarl_pairs` (lines 45-54) swaps prev/succ for strand-1 reads:

    if strand == 0:                        else:
        prev[prev_snarl] += 1                  prev[succ_snarl] += 1
        succ[succ_snarl] += 1                  succ[prev_snarl] += 1

That swap is correct THERE because vg-anchors builds journeys from GAF traversal order, which for a
reverse-aligned read runs genomically backwards -- the swap normalises it.

It is wrong HERE. vg-call's `anchor_oriented` offsets are positions in
`oriented = seq if strand==0 else revcomp(seq)`, and in that frame position increases with genomic
coordinate for BOTH strands. So sorting a read's snarls by offset (vgcall_adapter.load_vgcall_anchors)
already yields genomic order, and applying the swap would reverse strand-1 reads a second time --
producing a prev/succ vote that is a mixture of two opposite conventions. The failure mode is not a
crash: it is a quietly worse adjacency graph, which becomes quietly missing RBH sites.

So: same majority-vote logic, no swap. Everything downstream (the POA, the variant calling, the
overlap resolution) is the borrowed engine, unmodified.
"""

from collections import Counter, defaultdict


def find_adjacent_snarl_pairs_vgcall(journeys, min_pair_reads=2, log=print):
    """Majority-vote predecessor/successor per snarl over genomically-ordered read journeys.

    Mirrors het_generator.find_adjacent_snarl_pairs (take each snarl's most common neighbour on
    either side, emit both edges) minus the strand swap, and adds a support threshold.

    Parameters
    ----------
    journeys : {read_id: [snarl_surrogate, ...]} in genomic order
    min_pair_reads : a neighbour must be seen on at least this many reads to be emitted. The
        engine has no such gate (it takes the mode however weak); at chromosome scale with no
        hom-node anchors the tail of one-read adjacencies is pure POA cost for no yield.

    Returns
    -------
    (pairs, support) where pairs is a sorted list of canonical (lo, hi) surrogate tuples and
    support maps each pair to its read count.
    """
    prev_votes = defaultdict(Counter)
    succ_votes = defaultdict(Counter)
    pair_support = Counter()

    for journey in journeys.values():
        for i, sid in enumerate(journey):
            if i > 0:
                prev_votes[sid][journey[i - 1]] += 1
            if i + 1 < len(journey):
                succ_votes[sid][journey[i + 1]] += 1
        for a, b in zip(journey, journey[1:]):
            if a != b:
                pair_support[(a, b) if a < b else (b, a)] += 1

    pairs = set()
    for sid in set(prev_votes) | set(succ_votes):
        if prev_votes[sid]:
            other = prev_votes[sid].most_common(1)[0][0]
            if other != sid:
                pairs.add((other, sid) if other < sid else (sid, other))
        if succ_votes[sid]:
            other = succ_votes[sid].most_common(1)[0][0]
            if other != sid:
                pairs.add((sid, other) if sid < other else (other, sid))

    kept = sorted(p for p in pairs if pair_support[p] >= min_pair_reads)
    log(f"  adjacency: {len(pairs):,} candidate pairs, {len(kept):,} with >= {min_pair_reads} "
        f"supporting reads")
    return kept, {p: pair_support[p] for p in kept}
