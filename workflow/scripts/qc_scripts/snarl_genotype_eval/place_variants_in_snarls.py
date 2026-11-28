#!/usr/bin/env python3
"""
Steps 5 & 6 of the snarl-genotype-accuracy framework, for ONE haplotype (MAT or PAT).

Given:
  - the whole-genome anchor dictionary produced by `vg-anchors build` on the full graph
    (`<prefix>.sizes.tsv`, which lists per snarl_id every allele's Anchor_path = an oriented
    node walk `>b_start>...>b_end`; interior nodes are the allele-distinguishing sentinels),
  - node lengths for every node that appears in the segment GAF paths / snarl walks,
  - the GAF of this haplotype's assembly SEGMENTS aligned to the graph (vg giraffe --r10),
  - the truth variant table (this haplotype's coords),

this script:
  Step 5  - walks each segment's GAF path and records which leaf snarls the segment traverses
            (a snarl is traversed when its boundary_start .. boundary_end node walk is embedded
            in the segment's path); the interior nodes actually taken = the allele of THIS hap.
  Step 6  - projects, via the GAF cs/cg alignment, the ASSEMBLY (query) coordinate interval that
            each traversed snarl occupies (the exact offsets of the snarl boundary/sentinel nodes
            on this haplotype's assembly path); then a truth variant is "represented by a snarl"
            iff its assembly coordinate falls inside a traversed snarl's assembly interval.

Outputs (per hap):
  - <out_prefix>.associated.tsv   : one row per (variant, snarl) it maps into  (Step 6 deliverable)
  - <out_prefix>.unassociated.tsv : truth variants that fall in no traversed snarl (sample-specific
                                    or not represented in the graph)
  - <out_prefix>.snarls_traversed.tsv : one row per (segment, snarl) traversal + allele + interval
  - <out_prefix>.summary.tsv      : counts by variant type

Coordinate model
  GAF cols (0-based): 0 qname 1 qlen 2 qstart 3 qend 4 strand 5 path 6 plen 7 pstart 8 pend
                      9 nmatch 10 alnlen 11 mapq ; then tags incl. cs:Z: (and maybe cg:Z:).
  Query (q) coordinates are always on the forward segment. `path` is the oriented node walk; the
  aligned path region is [pstart, pend). We build q<->path breakpoints at every node boundary by
  walking the cs tag, so any node boundary path-position -> forward-query coordinate. Segment names
  are `<contig>:<from>-<to>` (samtools, 1-based), so contig coord = (from-1) + q.
"""
import argparse
import bisect
import re
import sys
from collections import defaultdict

from gaf_cs_utils import PATH_TOKEN, get_tag, node_boundary_query_map


# ----------------------------------------------------------------------------- snarl dictionary
def load_snarls(sizes_files):
    """Parse one or more `<prefix>.sizes.tsv` files from `vg-anchors build` and MERGE them,
    deduplicating snarls that recur across overlapping chunks.

    Columns: Sentinel_node snarl_id Anchor_length Anchor_pos_in_ref_path
             Anchor_path Anchor_nodes_copypaste_bandage Paths_associated_with_anchor

    IMPORTANT: `snarl_id` restarts from 1 in every chunk, so it is NOT unique across chunks.
    Node ids, however, are graph-global, so a leaf snarl is keyed here by its boundary node pair.
    Overlapping chunks that re-emit the same snarl land on the same key and their alleles unioned.

    The key is CANONICAL (boundary nodes sorted numerically), not the stored traversal order.
    vg-anchors may emit the alleles of one snarl in opposite directions -- e.g. snarl 62005 has
    `>94217428>94217429>94217432>94217433` alongside `<94217433<94217432>94217431<94217428` --
    so a direction-sensitive key ("<walk[0]>-<walk[-1]>") splits ONE physical snarl into two
    buckets with disjoint allele sets, and a haplotype traversing it the "wrong" way is then
    scored against a bucket that cannot contain its allele (a spurious novel / allele_idx = -1).
    In chunk 0 that split 3,476 of 70,689 snarls, misfiling 7,155 allele rows. Sorting the pair
    collapses 74,165 direction-keyed buckets to exactly 70,689 -- matching vg-anchors' own
    distinct snarl_id count.

    NOTE on `Sentinel_node`: that column is vg-anchors' lookup key for ONE anchor row (one
    allele path), not a property of the snarl -- a multi-allele snarl can carry a different
    Sentinel_node per row. It is deliberately NOT stored here. The per-allele node walks live in
    `alleles`, and the per-haplotype sentinel actually taken is derived at runtime from the GAF
    sub-walk (`allele_interior` in find_snarls_in_path / snarls_traversed.tsv).

    Returns:
      snarls[key] = {
         'boundary': (start_node, end_node),
         'alleles': { tuple(node_ids_of_walk): allele_index },
         'interior_nodes': set(interior node ids across all alleles),
      }
      interior2snarl[node_id] -> set(key)
    """
    snarls = {}
    interior2snarl = defaultdict(set)
    n_files = 0
    for sizes_tsv in sizes_files:
        n_files += 1
        with open(sizes_tsv) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            idx = {name: i for i, name in enumerate(header)}
            c_path = idx.get("Anchor_path", 4)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) <= c_path:
                    continue
                walk = [n for _, n in PATH_TOKEN.findall(f[c_path])]
                if len(walk) < 2:
                    continue
                # canonical, direction-insensitive identity (see docstring)
                lo, hi = sorted((walk[0], walk[-1]), key=int)
                key = f"{lo}-{hi}"
                s = snarls.get(key)
                if s is None:
                    s = {"boundary": (lo, hi), "alleles": {}, "interior_nodes": set()}
                    snarls[key] = s
                wt = tuple(walk)
                if wt not in s["alleles"]:
                    s["alleles"][wt] = len(s["alleles"])
                for interior in walk[1:-1]:
                    s["interior_nodes"].add(interior)
                    interior2snarl[interior].add(key)
    sys.stderr.write(f"[place] loaded {len(snarls)} unique snarls (deduped across {n_files} "
                     f"chunk file(s)), {len(interior2snarl)} interior nodes\n")
    return snarls, interior2snarl


def load_node_lengths(path):
    from gaf_cs_utils import load_node_lengths as _load
    nl = _load(path)
    sys.stderr.write(f"[place] loaded lengths for {len(nl)} nodes\n")
    return nl


# ----------------------------------------------------------------------------- variants
def load_variants(tsv, hap):
    """Return {contig: sorted list of variant dicts (0-based half-open pos)}."""
    if hap == "MAT":
        c_col, s_col, e_col = "mat_contig", "mat_start", "mat_end"
    else:
        c_col, s_col, e_col = "pat_contig", "pat_start", "pat_end"
    per = defaultdict(list)
    with open(tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        ci, si, ei = idx[c_col], idx[s_col], idx[e_col]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= ei:
                continue
            try:
                s = int(f[si]) - 1
                e = int(f[ei])
            except ValueError:
                continue
            if e <= s:
                e = s + 1
            per[f[ci]].append({"start": s, "end": e, "row": f, "idx": idx})
    for c in per:
        per[c].sort(key=lambda v: v["start"])
    return per, header


# ----------------------------------------------------------------------------- GAF walk
def parse_segment_name(qname):
    """`<contig>:<from>-<to>` (samtools, 1-based) -> (contig, offset0)."""
    m = re.match(r"^(.*):(\d+)-(\d+)$", qname)
    if not m:
        return qname, 0
    return m.group(1), int(m.group(2)) - 1


def _allele_idx(s, sub):
    """Classify an observed sub-walk against a snarl's known alleles, in FORWARD or REVERSE node
    order (-1 = novel). Alleles in sizes.tsv are node-id tuples with no per-node orientation, so
    reverse-tuple equality is the matching rule that fits the data model; orientation-aware
    matching is deliberately not attempted."""
    idx = s["alleles"].get(sub)
    if idx is None:
        idx = s["alleles"].get(sub[::-1], -1)
    return idx


def find_snarls_in_path(nodes, snarls, interior2snarl):
    """Scan the path node list; return list of (snarl_id, i_start, i_end, allele_tuple, allele_idx)
    where i_start/i_end are path indices of the snarl's boundary_start/boundary_end nodes.
    A snarl is reported when its boundary_start and boundary_end bracket a contiguous sub-walk;
    that sub-walk is classified against the snarl's known alleles in either forward or reverse
    node order (else allele_idx = -1 = novel). The returned allele_tuple is always the OBSERVED
    forward sub-walk -- reverse equivalence affects classification only, never the coordinates or
    the walk reported downstream."""
    node_ids = [n for _, n in nodes]
    pos_by_node = defaultdict(list)
    for i, nid in enumerate(node_ids):
        pos_by_node[nid].append(i)
    seen = set()
    out = []
    for i, nid in enumerate(node_ids):
        cand = interior2snarl.get(nid)
        if not cand:
            continue
        for snarl_id in cand:
            if snarl_id in seen:
                continue
            s = snarls[snarl_id]
            bstart, bend = s["boundary"]
            # The boundary pair is CANONICAL (sorted by node id), so it does not tell us which
            # end the observed path enters from -- try both role assignments and keep the tighter
            # bracket. Without this, a haplotype traversing the snarl in the descending direction
            # brackets against neither end and the snarl is silently skipped entirely.
            best = None
            for (bs, be) in ((bstart, bend), (bend, bstart)):
                starts = [j for j in pos_by_node.get(bs, []) if j <= i]
                ends = [k for k in pos_by_node.get(be, []) if k >= i]
                if not starts or not ends:
                    continue
                j, k = max(starts), min(ends)
                if k <= j or (k - j) > 64:   # snarl walk should be short
                    continue
                if best is None or (k - j) < (best[1] - best[0]):
                    best = (j, k)
                if bs == be:                  # degenerate self-boundary: both orders identical
                    break
            if best is None:
                continue
            j, k = best
            sub = tuple(node_ids[j:k + 1])
            allele_idx = _allele_idx(s, sub)
            out.append((snarl_id, j, k, sub, allele_idx))
            seen.add(snarl_id)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sizes", required=True, nargs="+",
                    help="one or more <prefix>.sizes.tsv from vg-anchors build; multiple chunk "
                         "files are merged and deduped by global boundary-node identity")
    ap.add_argument("--node-lengths", required=True, help="tsv: node_id <tab> length")
    ap.add_argument("--gaf", required=True, help="segment GAF (plain text; decompress .zst first)")
    ap.add_argument("--variants", required=True, help="hg002_MATvsPAT.variants.tsv")
    ap.add_argument("--hap", required=True, choices=["MAT", "PAT"])
    ap.add_argument("--min-mapq", type=int, default=5)
    ap.add_argument("--out-prefix", required=True)
    args = ap.parse_args()

    snarls, interior2snarl = load_snarls(args.sizes)
    node_len = load_node_lengths(args.node_lengths)
    variants, vheader = load_variants(args.variants, args.hap)

    # Every node belonging to THIS dictionary (a single chunk, or the whole genome). A segment
    # is considered to map into this region iff its GAF path touches one of these nodes; this
    # scopes the variant denominator so a chunk run does not count variants from other chunks
    # as "unassociated". In whole-genome mode this set contains all nodes -> every aligned
    # segment is in-region (backward compatible).
    chunk_node_set = set(interior2snarl.keys())
    for s in snarls.values():
        chunk_node_set.add(s["boundary"][0])
        chunk_node_set.add(s["boundary"][1])

    # snarl assembly intervals collected across all segments, per contig, for interval overlap.
    # entry: (claim_lo, claim_hi, snarl_id, allele_idx, allele_interior)
    snarl_intervals = defaultdict(list)
    inchunk_intervals = defaultdict(list)   # contig -> [(lo,hi)] assembly spans of in-region segments

    trav_fh = open(f"{args.out_prefix}.snarls_traversed.tsv", "w")
    trav_fh.write("segment\tcontig\tsnarl_id\tboundary_start\tboundary_end\tallele_interior_nodes\t"
                  "allele_idx\tallele_path\tasm_bnd_start\tasm_bnd_end\tallele_asm_pos\n")

    n_lines = n_used = 0
    with open(args.gaf) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            n_lines += 1
            try:
                qlen = int(f[1]); qstart = int(f[2]); qend = int(f[3])
                strand = f[4]; pstart = int(f[7]); pend = int(f[8]); mapq = int(f[11])
            except ValueError:
                continue
            if mapq < args.min_mapq:
                continue
            nodes = PATH_TOKEN.findall(f[5])  # list of (orient, node_id)
            if len(nodes) < 2:
                continue
            cs = get_tag(f, "cs:Z:")
            contig, seg_off = parse_segment_name(f[0])
            qmap_by_index, _ = node_boundary_query_map(nodes, node_len, pstart, pend,
                                                       qstart, qend, strand, cs)
            if not qmap_by_index:
                continue
            # does this segment map into this (chunk's) region? if so record its assembly span
            if any(nid in chunk_node_set for _, nid in nodes):
                qs = [q for pair in qmap_by_index.values() for q in pair]
                if qs:
                    inchunk_intervals[contig].append((seg_off + min(qs), seg_off + max(qs)))
            found = find_snarls_in_path(nodes, snarls, interior2snarl)
            if not found:
                continue
            n_used += 1
            for (snarl_id, j, k, sub, allele_idx) in found:
                if j not in qmap_by_index or k not in qmap_by_index:
                    continue
                qa1, qa2 = qmap_by_index[j]      # boundary_start node q-span
                qb1, qb2 = qmap_by_index[k]      # boundary_end node q-span
                asm_bnd_lo = seg_off + min(qa1, qa2, qb1, qb2)   # boundary-to-boundary (reported)
                asm_bnd_hi = seg_off + max(qa1, qa2, qb1, qb2)
                # TIGHT claim span = the snarl INTERIOR (the allele nodes between the boundaries),
                # so a variant is assigned to the single snarl it sits in, not to a neighbour that
                # merely shares a boundary node. Empty allele (deletion/insertion absent-side, where
                # the path goes boundary_start>boundary_end) -> the junction point between boundaries.
                if k > j + 1:
                    iq = []
                    ok = True
                    for idx in range(j + 1, k):
                        if idx in qmap_by_index:
                            iq.extend(qmap_by_index[idx])
                        else:
                            ok = False
                            break
                    if not ok or not iq:
                        continue
                    claim_lo = seg_off + min(iq)
                    claim_hi = seg_off + max(iq)
                else:
                    junction = seg_off + qmap_by_index[j][1]     # meeting coord of node j and node k
                    claim_lo = claim_hi = junction
                # the interior node(s) THIS haplotype actually took = its allele's sentinel(s)
                allele_interior = ";".join(sub[1:-1]) if len(sub) > 2 else "."
                sent_pos = ""
                if len(sub) > 2 and (j + 1) in qmap_by_index:
                    sp1, sp2 = qmap_by_index[j + 1]
                    sent_pos = seg_off + min(sp1, sp2)
                trav_fh.write(f"{f[0]}\t{contig}\t{snarl_id}\t{snarls[snarl_id]['boundary'][0]}\t"
                              f"{snarls[snarl_id]['boundary'][1]}\t{allele_interior}\t{allele_idx}\t"
                              f"{'>'.join(sub)}\t{asm_bnd_lo}\t{asm_bnd_hi}\t{sent_pos}\n")
                snarl_intervals[contig].append(
                    (claim_lo, claim_hi, snarl_id, allele_idx, allele_interior))
    trav_fh.close()
    sys.stderr.write(f"[place] GAF lines={n_lines} with-snarls={n_used}\n")

    # sort snarl intervals per contig; keep a parallel starts[] for bisect
    for c in snarl_intervals:
        snarl_intervals[c].sort(key=lambda x: x[0])
    snarl_starts = {c: [iv[0] for iv in lst] for c, lst in snarl_intervals.items()}

    # merge in-region segment spans per contig -> sorted, non-overlapping, for membership test
    inchunk_merged = {}
    inchunk_starts = {}
    for c, lst in inchunk_intervals.items():
        lst.sort()
        merged = []
        for lo, hi in lst:
            if merged and lo <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
            else:
                merged.append((lo, hi))
        inchunk_merged[c] = merged
        inchunk_starts[c] = [m[0] for m in merged]

    def in_region(contig, vs, ve):
        mg = inchunk_merged.get(contig)
        if not mg:
            return False
        i = bisect.bisect_right(inchunk_starts[contig], ve) - 1   # last span starting <= ve
        if i < 0:
            return False
        return mg[i][1] >= vs                                     # non-overlapping -> single candidate

    MAXSPAN = 500000   # cap on how far left to scan for an overlapping snarl (snarls are small)

    def snarl_hits(contig, vs, ve):
        lst = snarl_intervals.get(contig)
        if not lst:
            return []
        starts = snarl_starts[contig]
        i = bisect.bisect_right(starts, ve) - 1
        hits = []
        while i >= 0 and starts[i] >= vs - MAXSPAN:
            iv = lst[i]
            if iv[0] <= ve and iv[1] >= vs:
                hits.append(iv)
            i -= 1
        return hits

    assoc = open(f"{args.out_prefix}.associated.tsv", "w")
    unassoc = open(f"{args.out_prefix}.unassociated.tsv", "w")
    outof = open(f"{args.out_prefix}.outofchunk.tsv", "w")
    base_cols = vheader + ["hap"]
    assoc.write("\t".join(base_cols + ["snarl_id", "allele_idx", "allele_interior",
                                       "claim_start", "claim_end"]) + "\n")
    unassoc.write("\t".join(base_cols) + "\n")
    outof.write("\t".join(base_cols) + "\n")

    counts = defaultdict(lambda: [0, 0])  # type -> [assoc, unassoc]  (in-region variants only)
    n_outof = 0
    for contig, vlist in variants.items():
        for v in vlist:
            idx = v["idx"]
            vtype = v["row"][idx["type"]] if "type" in idx else "NA"
            vs, ve = v["start"], v["end"]
            if not in_region(contig, vs, ve):
                n_outof += 1
                outof.write("\t".join(v["row"] + [args.hap]) + "\n")
                continue
            hits = snarl_hits(contig, vs, ve)
            if hits:
                counts[vtype][0] += 1
                for (a_s, a_e, snarl_id, allele_idx, allele_interior) in hits:
                    assoc.write("\t".join(v["row"] + [args.hap, snarl_id, str(allele_idx),
                                allele_interior, str(a_s), str(a_e)]) + "\n")
            else:
                counts[vtype][1] += 1
                unassoc.write("\t".join(v["row"] + [args.hap]) + "\n")
    assoc.close()
    unassoc.close()
    outof.close()

    with open(f"{args.out_prefix}.summary.tsv", "w") as sm:
        sm.write("hap\tvar_type\tassociated_with_snarl\tunassociated\ttotal_in_region\n")
        tot_a = tot_u = 0
        for vtype in sorted(counts):
            a, u = counts[vtype]
            tot_a += a; tot_u += u
            sm.write(f"{args.hap}\t{vtype}\t{a}\t{u}\t{a + u}\n")
        sm.write(f"{args.hap}\tALL\t{tot_a}\t{tot_u}\t{tot_a + tot_u}\n")
        sm.write(f"{args.hap}\tOUT_OF_REGION\t0\t0\t{n_outof}\n")
    sys.stderr.write(f"[place] {args.hap}: in-region associated={tot_a} unassociated={tot_u} "
                     f"| out-of-region(excluded)={n_outof}\n")


if __name__ == "__main__":
    main()
