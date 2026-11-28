#!/usr/bin/env python3
"""
Place read-based-het (RBH) synthetic anchors on the graph, for ONE chunk.

RBH sites are named "{root}#{k}_a{idx}" (root = left real snarl of the adjacent-snarl-pair chain
the site sits in; k = a serial counter over that chain's kept het columns; idx = allele index).
The name alone does NOT encode which (s1, s2) pair the site came from -- that would require
replaying the exact worker-pool order used at naming time (aligner.py _find_and_integrate_
read_based_hets), which is fragile. Instead we go straight to source: each RBH allele's
`bp_matched_reads` list (surviving in `subgraph.anchors.json.extended.jsonl`) gives
[read_id, strand, read_start, read_end] for every supporting HG002 ONT read -- the SAME 4 fields
a real graph anchor stores, in the same read-forward-orientation coordinate frame as that read's
own GAF record (query start/end).

For each supporting read we:
  1. look up its line in this chunk's `query/subgraph.gaf` (the exact GAF fed to `get-anchors`),
  2. walk its cs tag (gaf_cs_utils.node_at_query_pos) to find which graph NODE covers the
     midpoint of [read_start, read_end),
  3. take the MAJORITY node across all supporting reads of that allele (ties/disagreement are
     flagged, not silently resolved) -- this is the allele's placed graph node.

That node is then just an ordinary graph node: place_variants_in_snarls.py (or the wholegenome
orchestrator) can check whether it appears on a MAT/PAT assembly segment's own GAF path and, if
so, compute its exact assembly coordinate with the SAME cs-walk used for regular snarls.

Output: one row per RBH allele with its chunk-local site id, allele idx, consensus node, and an
agreement fraction (reads_supporting_consensus / reads_placed) so low-confidence placements can be
filtered downstream.
"""
import argparse
import bisect
import json
import sys
from collections import Counter, defaultdict

from gaf_cs_utils import PATH_TOKEN, get_tag, node_boundary_query_map, load_node_lengths

RBH_NAME = __import__("re").compile(r"^(\d+#\d+)_a(\d+)$")


def load_rbh_alleles(anchors_json):
    """Return {site_id(root#k): {allele_idx: [[read_id,strand,start,end], ...]}}.

    Auto-detects the two on-disk shapes, so the SAME placement logic can be run at either
    reliability stage (this matters: comparing a post-filter RBH set against a pre-filter graph
    set is not apples-to-apples):
      * POST-reliability `...extended.jsonl`            -> a flat LIST of [name_or_path, reads]
      * PRE-reliability  `...pre_reliable_anchor_reads.jsonl`
                                                        -> a DICT {snarl_id: [[name_or_path, reads], ...]}
    In both, an RBH allele is identified by its `<root>#<k>_a<idx>` anchor name (graph-derived
    anchors carry a `>node>node` path string instead and are skipped here).
    """
    with open(anchors_json) as fh:
        data = json.load(fh)
    sites = defaultdict(dict)

    def _take(entry):
        if not entry or not isinstance(entry[0], str):
            return
        m = RBH_NAME.match(entry[0])
        if not m:
            return
        sites[m.group(1)][int(m.group(2))] = entry[1]

    if isinstance(data, dict):          # pre-reliability: keyed by snarl_id
        for _snarl_id, anchor_list in data.items():
            if not isinstance(anchor_list, list):
                continue
            for entry in anchor_list:
                _take(entry)
    else:                               # post-reliability: flat list of anchors
        for entry in data:
            _take(entry)
    return sites


def load_chunk_gaf(gaf_path):
    """Return {read_id: fields-list} for the chunk's read-to-subgraph GAF (best mapq kept)."""
    best = {}
    with open(gaf_path) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            try:
                mapq = int(f[11])
            except ValueError:
                continue
            prev = best.get(f[0])
            if prev is None or mapq > int(prev[11]):
                best[f[0]] = f
    return best


def build_read_index(gaf_rec, node_len):
    """Walk a read's cs tag ONCE and return a sorted list of (qa, qb, node_id) intervals (query
    coords normalized so qa<=qb) covering its whole alignment -- reused for every RBH query
    against this read, instead of re-walking the cs tag per query (the O(alleles*reads*path)
    -> O(unique_reads*path) fix; a single ONT read's path can be thousands of nodes, and the
    naive per-query re-walk made whole-chunk placement impractically slow)."""
    try:
        qlen = int(gaf_rec[1]); qstart = int(gaf_rec[2]); qend = int(gaf_rec[3])
        strand = gaf_rec[4]; pstart = int(gaf_rec[7]); pend = int(gaf_rec[8])
    except (ValueError, IndexError):
        return None
    nodes = PATH_TOKEN.findall(gaf_rec[5])
    if len(nodes) < 1:
        return None
    cs = get_tag(gaf_rec, "cs:Z:")
    qmap_by_index, _ = node_boundary_query_map(nodes, node_len, pstart, pend, qstart, qend, strand, cs)
    intervals = []
    for i, (_, nid) in enumerate(nodes):
        if i not in qmap_by_index:
            continue
        qa, qb = qmap_by_index[i]
        lo, hi = (qa, qb) if qa <= qb else (qb, qa)
        intervals.append((lo, hi, nid))
    intervals.sort()
    return intervals, qstart, qend, qlen


def node_at_query_pos_cached(read_index, los, q_target):
    """los = precomputed [iv[0] for iv in intervals], passed in so callers querying the same
    read many times don't rebuild it. Checks a small bounded neighborhood around the bisect
    point (consecutive per-node intervals are contiguous modulo small indel gaps)."""
    if read_index is None:
        return None
    intervals, qstart, qend, _qlen = read_index
    if q_target < qstart or q_target > qend:
        return None
    i = bisect.bisect_right(los, q_target) - 1
    for j in (i, i - 1, i + 1):
        if 0 <= j < len(intervals):
            lo, hi, nid = intervals[j]
            if lo <= q_target <= hi:
                return nid
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--extended-jsonl", required=True, help="chunk's subgraph.anchors.json.extended.jsonl")
    ap.add_argument("--chunk-gaf", required=True, help="chunk's query/subgraph.gaf (reads-to-subgraph)")
    ap.add_argument("--node-lengths", required=True)
    ap.add_argument("--chunk-id", required=True, help="chunk id, for provenance in the output")
    ap.add_argument("--min-agreement", type=float, default=0.5,
                    help="min fraction of placeable reads that must agree on the consensus node")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    sites = load_rbh_alleles(args.extended_jsonl)
    sys.stderr.write(f"[rbh] chunk {args.chunk_id}: {len(sites)} RBH sites "
                     f"({sum(len(a) for a in sites.values())} alleles)\n")
    gaf = load_chunk_gaf(args.chunk_gaf)
    sys.stderr.write(f"[rbh] chunk {args.chunk_id}: {len(gaf)} reads in subgraph.gaf\n")
    node_len = load_node_lengths(args.node_lengths)

    # Only the reads actually referenced by an RBH allele need indexing (not all of subgraph.gaf).
    needed_reads = {entry[0] for alleles in sites.values() for reads in alleles.values()
                    for entry in reads if len(entry) == 4}
    sys.stderr.write(f"[rbh] chunk {args.chunk_id}: indexing {len(needed_reads)} referenced reads ...\n")
    read_index_cache = {}   # read_id -> (intervals, qstart, qend) or None
    read_los_cache = {}     # read_id -> [iv[0] for iv in intervals]
    for rid in needed_reads:
        rec = gaf.get(rid)
        ridx = build_read_index(rec, node_len) if rec is not None else None
        read_index_cache[rid] = ridx
        read_los_cache[rid] = [iv[0] for iv in ridx[0]] if ridx is not None else []
    sys.stderr.write(f"[rbh] chunk {args.chunk_id}: read indexing done\n")

    n_placed = n_noconsensus = n_unplaceable = 0
    with open(args.out, "w") as out:
        out.write("chunk_id\tsite_id\tallele_idx\tconsensus_node\tn_reads_total\t"
                  "n_reads_placed\tn_reads_agree\tagreement_frac\n")
        for site_id, alleles in sites.items():
            for allele_idx, reads in sorted(alleles.items()):
                votes = Counter()
                n_total = len(reads)
                for entry in reads:
                    if len(entry) != 4:
                        continue
                    rid, entry_strand, rstart, rend = entry
                    ridx = read_index_cache.get(rid)
                    if ridx is None:
                        continue
                    # bp_matched_reads stores (start,end) in an "anchor-oriented" frame: when
                    # entry_strand==1 the read encountered the anchor on its reverse strand, and
                    # the coords were reflected into that canonical frame at collection time (see
                    # hom_node_anchor.py's `raw_lo`/`read_lo, read_hi = read_len - read_hi, ...`
                    # comment -- RBH anchors reuse the same bp_matched_reads convention). Un-reflect
                    # using this read's OWN length (GAF qlen) to recover its native forward-query
                    # coordinate before looking up a node -- confirmed empirically: without this,
                    # a site's supporting reads scatter across unrelated nodes (0/10 consensus);
                    # with it, all 10 reads of a test site converged on one node.
                    qlen = ridx[3]
                    if entry_strand == 1:
                        rstart, rend = qlen - rend, qlen - rstart
                    q_mid = (rstart + rend) // 2
                    node = node_at_query_pos_cached(ridx, read_los_cache[rid], q_mid)
                    if node is not None:
                        votes[node] += 1
                n_placed_here = sum(votes.values())
                if n_placed_here == 0:
                    n_unplaceable += 1
                    out.write(f"{args.chunk_id}\t{site_id}\t{allele_idx}\t.\t{n_total}\t0\t0\t0.0\n")
                    continue
                node, agree = votes.most_common(1)[0]
                frac = agree / n_placed_here
                if frac < args.min_agreement:
                    n_noconsensus += 1
                    out.write(f"{args.chunk_id}\t{site_id}\t{allele_idx}\t.\t{n_total}\t"
                              f"{n_placed_here}\t{agree}\t{frac:.3f}\n")
                else:
                    n_placed += 1
                    out.write(f"{args.chunk_id}\t{site_id}\t{allele_idx}\t{node}\t{n_total}\t"
                              f"{n_placed_here}\t{agree}\t{frac:.3f}\n")

    sys.stderr.write(f"[rbh] chunk {args.chunk_id}: placed={n_placed} "
                     f"no_consensus={n_noconsensus} unplaceable={n_unplaceable}\n")


if __name__ == "__main__":
    main()
