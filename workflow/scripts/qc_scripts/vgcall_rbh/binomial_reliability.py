#!/usr/bin/env python3
"""vg-anchors' pairwise-linkage binomial reliability test, over vg-call snarl sites + RBH sites.

WHAT IS BEING TESTED
--------------------
Not "is this site well covered" -- that is what vg-call's own `reliability` column measures (the
mean per-read phred score at the site). This asks a different question:

    do this site's two alleles PHASE CONSISTENTLY with some neighbouring het site's two alleles?

A real het site inherits a haplotype, so reads carrying allele A here should overwhelmingly carry
one particular allele at a linked site. A spurious het (paralog confusion, an alignment artefact)
splits reads roughly at random with respect to its neighbours. Mirrors
`aligner.py:_binomial_pvalue` / `find_reliable_snarls` (L96-120, L3540-3576).

For each pair of sites sharing reads, build the 2x2 table of allele co-occurrence, take
`n = total informative reads` and `k = max(n00+n11, n01+n10)` -- the better of the two possible
phasings -- and compute the one-sided `P(X >= k)` for `X ~ Binomial(n, 0.5)`. Each site keeps its
single best (smallest-p) partner, Bonferroni-corrected by the number of tests actually performed
times two (for having taken the max over two phasings).

THESE TWO "RELIABILITY" NUMBERS MUST NOT BE CONFLATED
-----------------------------------------------------
vg-call `reliability` : site's mean per-read phred score, ceiling 13.01. Measures whether reads can
                        TELL THE ALLELES APART.
this `is_reliable`    : linkage-phasing binomial. Measures whether the allele split AGREES WITH
                        NEIGHBOURING SITES.
They are kept in separate columns everywhere, and a site can easily pass one and fail the other.

NO SCIPY
--------
vg-anchors calls `scipy.stats.binomtest`, and scipy is not installed on this cluster. The
one-sided binomial tail at p=0.5 is exactly `sum(C(n,i) for i in k..n) / 2**n`, which `math.comb`
computes in exact integer arithmetic -- no float error, no dependency, and identical to scipy's
result. Memoised because (n, k) repeats heavily across sites.
"""

import math
from collections import defaultdict
from functools import lru_cache


@lru_cache(maxsize=1 << 20)
def binomial_sf(n, k):
    """One-sided P(X >= k) for X ~ Binomial(n, 0.5), exact.

    Equivalent to scipy.stats.binomtest(k, n, 0.5, alternative='greater').pvalue.
    """
    if n <= 0:
        return 1.0
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    # Sum the shorter tail in exact integers, then divide once.
    total = sum(math.comb(n, i) for i in range(k, n + 1))
    return total / (1 << n)


def build_site_alleles(read_allele, rbh_sites):
    """{site_id: {read: allele_index}} for every biallelic site, vg-call and RBH alike.

    vg-call sites use the slot as the allele (slot 0 / slot 1 are the two phased haplotypes at a
    het site; a hom site collapses to one slot and is therefore not biallelic and not testable).
    RBH sites use allele 0 / 1 from the POA.
    """
    out = {}
    for sid, per_read in read_allele.items():
        if len(set(per_read.values())) >= 2:
            out[sid] = per_read
    for site_id, entries_by_allele in rbh_sites.items():
        d = {}
        for allele_idx, entries in enumerate(entries_by_allele):
            for row in entries:
                d[row[0]] = allele_idx
        if len(set(d.values())) >= 2:
            out[site_id] = d
    return out


def _site_order(site_id):
    """Total order over a MIXED set of site ids.

    This stage is the one place the two id namespaces meet: vg-call sites are integer surrogates,
    RBH sites are strings ('>96335358>96335360@rbh0'). A bare sort raises
    TypeError: '<' not supported between 'str' and 'int'. Ints first, then strings, so the order
    is stable and the 2x2 tables below are always built with the same (si, sj) orientation.
    """
    return (1, "", site_id) if isinstance(site_id, str) else (0, "", str(site_id).zfill(12))


def compute_reliability(site_alleles, pvalue_threshold, min_linked_reads=2, log=print):
    """Run the linkage test over all biallelic sites.

    Returns {site_id: dict(...)} with the columns vg-anchors writes to reliable_snarls.tsv.
    """
    # Invert to read -> [(site, allele)] so linked pairs are found without an all-vs-all scan.
    read_sites = defaultdict(list)
    for site, per_read in site_alleles.items():
        for rd, al in per_read.items():
            read_sites[rd].append((site, al))

    # 2x2 counts per unordered site pair.
    tables = defaultdict(lambda: [0, 0, 0, 0])   # n00, n01, n10, n11
    for rd, items in read_sites.items():
        if len(items) < 2:
            continue
        items.sort(key=lambda t: _site_order(t[0]))
        for i in range(len(items)):
            si, ai = items[i]
            for j in range(i + 1, len(items)):
                sj, aj = items[j]
                tables[(si, sj)][(1 if ai else 0) * 2 + (1 if aj else 0)] += 1

    per_site_best = {}
    per_site_linked = defaultdict(list)
    per_site_ntests = defaultdict(int)
    per_site_sums = defaultdict(lambda: [0, 0])   # sum_n, sum_k

    for (si, sj), (n00, n01, n10, n11) in tables.items():
        n = n00 + n01 + n10 + n11
        if n < min_linked_reads:
            continue
        k = max(n00 + n11, n01 + n10)
        p = binomial_sf(n, k)
        for a, b in ((si, sj), (sj, si)):
            per_site_ntests[a] += 1
            per_site_linked[a].append(b)
            s = per_site_sums[a]
            s[0] += n
            s[1] += k
            cur = per_site_best.get(a)
            if cur is None or p < cur[0]:
                per_site_best[a] = (p, n, k, (n00, n01, n10, n11))

    out = {}
    for site in site_alleles:
        ntests = per_site_ntests.get(site, 0)
        best = per_site_best.get(site)
        if best is None or ntests == 0:
            out[site] = dict(site_id=site, is_reliable=False, corrected_pvalue=1.0,
                             num_binary_linked=ntests, best_n=0, best_k=0,
                             best_2x2=(0, 0, 0, 0), sum_n=0, weighted_kn=0.0,
                             linked_sites=[])
            continue
        p, n, k, t = best
        corrected = min(p * ntests * 2, 1.0)
        sum_n, sum_k = per_site_sums[site]
        out[site] = dict(
            site_id=site,
            is_reliable=corrected < pvalue_threshold,
            corrected_pvalue=corrected,
            num_binary_linked=ntests,
            best_n=n, best_k=k, best_2x2=t,
            sum_n=sum_n,
            weighted_kn=(sum_k / sum_n) if sum_n else 0.0,
            linked_sites=per_site_linked[site],
        )

    n_rel = sum(1 for v in out.values() if v["is_reliable"])
    log(f"  binomial reliability: {len(out):,} biallelic sites tested, {n_rel:,} reliable "
        f"({100 * n_rel / max(len(out), 1):.1f}%) at corrected p < {pvalue_threshold}")
    return out


def write_reliable_sites_tsv(path, reliability, name_of=lambda s: s):
    cols = ["site_id", "is_reliable", "corrected_pvalue", "num_binary_linked", "sum_n",
            "weighted_kn", "best_n", "best_k", "best_n00", "best_n01", "best_n10", "best_n11",
            "num_linked"]
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for site, v in sorted(reliability.items(), key=lambda kv: str(kv[0])):
            n00, n01, n10, n11 = v["best_2x2"]
            fh.write("\t".join(str(x) for x in [
                name_of(site), v["is_reliable"], f"{v['corrected_pvalue']:.6g}",
                v["num_binary_linked"], v["sum_n"], f"{v['weighted_kn']:.4f}",
                v["best_n"], v["best_k"], n00, n01, n10, n11, len(v["linked_sites"]),
            ]) + "\n")
