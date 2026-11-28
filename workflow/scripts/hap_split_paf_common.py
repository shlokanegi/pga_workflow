#!/usr/bin/env python3
"""
Shared helpers for assigning shasta2 per-chromosome contigs to hap1/hap2 from their alignment to
the DIPLOID HG002 reference (chr<N>_MATERNAL / chr<N>_PATERNAL), by COVERAGE COMPETITION.

Used by:
  * split_shasta2_default_haps_by_paf.py   -- the whole default assembly (no graph info)
  * split_shasta2_haps_by_snarls.py        -- as a secondary check on the contigs the snarl method
                                              could not pair (it left them homozygous / both haps)

Core idea: contigs whose best alignment intervals OVERLAP on the same parental haplotype are
competing for the same locus -- i.e. the two alleles of a diploid region. Cluster contigs into
loci (connected components of the overlap graph) and 2-colour, so two contigs at one locus are
forced into opposite haps (never duplicated within one hap). A locus with a single contig is
homozygous unless it maps CONFIDENTLY (large mapq gap) to one parent. Convention: hap1 = PAT,
hap2 = MAT; homozygous / unaligned -> BOTH.
"""

from collections import defaultdict


def parent_of_target(target_name, chromosome):
    """'mat' / 'pat' / None for a PAF target chromosome name (restricted to `chromosome`)."""
    if target_name == f"{chromosome}_MATERNAL":
        return "mat"
    if target_name == f"{chromosome}_PATERNAL":
        return "pat"
    return None


def parse_paf(paf_path, chromosome):
    """contig -> {"qlen": int, "mat": [aln...], "pat": [aln...]}, aln = dict(ts,te,matches,mapq)."""
    per = {}
    with open(paf_path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            parent = parent_of_target(f[5], chromosome)
            if parent is None:
                continue
            try:
                qlen = int(f[1])
                ts, te = int(f[7]), int(f[8])
                matches = int(f[9])
                mapq = int(f[11])
            except ValueError:
                continue
            rec = per.setdefault(f[0], {"qlen": qlen, "mat": [], "pat": []})
            rec["qlen"] = max(rec["qlen"], qlen)
            rec[parent].append({"ts": ts, "te": te, "matches": matches, "mapq": mapq})
    return per


def best(alns):
    """alignment with the most matched bases, or None."""
    return max(alns, key=lambda a: a["matches"]) if alns else None


def overlap_edges(intervals, adj, min_overlap_frac):
    """intervals: list of (contig, ts, te). Add an edge between two contigs whose intervals overlap
    by >= min_overlap_frac of the shorter interval. Sweep-line over sorted starts."""
    ordered = sorted(intervals, key=lambda x: x[1])
    active = []  # (te, contig, ts)
    for contig, ts, te in ordered:
        active = [a for a in active if a[0] > ts]
        for ate, acontig, ats in active:
            if acontig == contig:
                continue
            ov = min(te, ate) - max(ts, ats)
            if ov <= 0:
                continue
            shorter = min(te - ts, ate - ats)
            if shorter > 0 and ov >= min_overlap_frac * shorter:
                adj[contig].add(acontig)
                adj[acontig].add(contig)
        active.append((te, contig, ts))


class UnionFind:
    def __init__(self):
        self.parent = {}

    def find(self, x):
        self.parent.setdefault(x, x)
        root = x
        while self.parent[root] != root:
            root = self.parent[root]
        while self.parent[x] != root:
            self.parent[x], x = root, self.parent[x]
        return root

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[ra] = rb


def two_color(component, adj):
    """BFS 2-colouring of one component. Returns (color{contig->0/1}, n_conflicts)."""
    color = {}
    conflicts = 0
    color[component[0]] = 0
    queue = [component[0]]
    while queue:
        u = queue.pop()
        for v in adj[u]:
            if v not in color:
                color[v] = 1 - color[u]
                queue.append(v)
            elif color[v] == color[u]:
                conflicts += 1
    return color, conflicts


def coverage_competition(contigs, per, min_matches, min_overlap_frac, secondary_min_frac, mapq_diff):
    """Assign `contigs` to hap1/hap2/both by coverage competition against the diploid PAF (`per`).

    Returns (results, n_conflicts) where results[contig] = dict(assignment, reason, component_id,
    component_size, mat_matches, pat_matches, mat_mapq, pat_mapq). assignment in {hap1,hap2,both}.
    Only `contigs` are clustered/assigned (so the external caller can restrict this to the contigs
    its snarl method left unpaired).
    """
    contigs = list(contigs)

    best_mat, best_pat, has_mat, has_pat = {}, {}, {}, {}
    for c in contigs:
        rec = per.get(c, {"mat": [], "pat": []})
        bm = best([a for a in rec["mat"] if a["matches"] >= min_matches])
        bp = best([a for a in rec["pat"] if a["matches"] >= min_matches])
        best_mat[c], best_pat[c] = bm, bp
        contig_best = max((bm["matches"] if bm else 0), (bp["matches"] if bp else 0))
        floor = secondary_min_frac * contig_best
        has_mat[c] = bool(bm and bm["matches"] >= floor)
        has_pat[c] = bool(bp and bp["matches"] >= floor)

    results = {}
    n_conflicts = 0

    # A contig that aligns to only ONE parent has an unambiguous hap: assign it directly and keep it
    # OUT of the competition graph. Otherwise a tiny bridging contig can chain a MAT-only allele and a
    # PAT-only allele into one component, where 2-colouring co-assigns them and the orientation drags
    # one onto the wrong hap. FLEX = aligns to both parents (the genuinely ambiguous contigs).
    flex = []
    for c in contigs:
        if has_mat[c] and has_pat[c]:
            flex.append(c)
        elif has_mat[c]:
            results[c] = _row("hap2", "hap_specific_mat_only", "NA", 1, best_mat[c], best_pat[c])
        elif has_pat[c]:
            results[c] = _row("hap1", "hap_specific_pat_only", "NA", 1, best_mat[c], best_pat[c])
        else:
            results[c] = _row("both", "unaligned", "NA", 1, best_mat[c], best_pat[c])

    # competition graph among FLEX contigs only
    fset = set(flex)
    adj = defaultdict(set)
    overlap_edges([(c, best_mat[c]["ts"], best_mat[c]["te"]) for c in flex], adj, min_overlap_frac)
    overlap_edges([(c, best_pat[c]["ts"], best_pat[c]["te"]) for c in flex], adj, min_overlap_frac)
    uf = UnionFind()
    for c in flex:
        uf.find(c)
    for u in list(adj):
        for v in adj[u]:
            if u in fset and v in fset:
                uf.union(u, v)
    members = defaultdict(list)
    for c in flex:
        members[uf.find(c)].append(c)

    cid = 0
    for root, mem in members.items():
        if len(mem) == 1:
            c = mem[0]
            gap = abs(best_mat[c]["mapq"] - best_pat[c]["mapq"])
            if gap >= mapq_diff:
                if best_pat[c]["mapq"] > best_mat[c]["mapq"]:
                    a, r = "hap1", "mapq_hap_specific_pat"
                else:
                    a, r = "hap2", "mapq_hap_specific_mat"
            else:
                a, r = "both", "homozygous"
            results[c] = _row(a, r, cid, 1, best_mat[c], best_pat[c])
        else:
            color, conf = two_color(mem, adj)
            n_conflicts += conf
            aff = {0: 0.0, 1: 0.0}
            for c in mem:
                aff[color[c]] += best_mat[c]["matches"] - best_pat[c]["matches"]
            mat_color = 0 if aff[0] >= aff[1] else 1
            for c in mem:
                if color[c] == mat_color:
                    a, r = "hap2", "diploid_split_mat"
                else:
                    a, r = "hap1", "diploid_split_pat"
                results[c] = _row(a, r, cid, len(mem), best_mat[c], best_pat[c])
        cid += 1
    return results, n_conflicts


def _row(assignment, reason, comp_id, comp_size, bm, bp):
    return {
        "assignment": assignment, "reason": reason,
        "component_id": comp_id, "component_size": comp_size,
        "mat_matches": bm["matches"] if bm else 0, "pat_matches": bp["matches"] if bp else 0,
        "mat_mapq": bm["mapq"] if bm else -1, "pat_mapq": bp["mapq"] if bp else -1,
    }
