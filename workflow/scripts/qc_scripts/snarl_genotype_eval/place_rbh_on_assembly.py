#!/usr/bin/env python3
"""
Project RBH consensus graph nodes (from place_rbh_sites.py, concatenated across all chunks) onto
the MAT/PAT assembly segments -- the SAME giraffe GAF (ALL.segments.gaf) already used for regular
snarl placement. A consensus node is just an ordinary graph node at this point, so it is placed
exactly like a snarl's sentinel node: if it appears on a segment's own GAF path, project it via
the cs-tag walk to an assembly coordinate.

Only nodes actually needed (the consensus nodes from the RBH table) are targeted, so this stays a
single fast pass over the ~59k segment GAF lines regardless of how many total nodes those segments
touch.

Output: one row per (site_id, allele_idx, hap) placement:
  chunk_id  site_id  allele_idx  consensus_node  hap  contig  asm_pos  agreement_frac
"""
import argparse
import sys
from collections import defaultdict

from gaf_cs_utils import PATH_TOKEN, get_tag, node_boundary_query_map, load_node_lengths


def parse_segment_name(qname):
    import re
    m = re.match(r"^(.*):(\d+)-(\d+)$", qname)
    if not m:
        return qname, 0
    return m.group(1), int(m.group(2)) - 1


def load_rbh_table(paths):
    """chunk_id, site_id, allele_idx, consensus_node, ..., agreement_frac -- keep placed rows only."""
    rows = []
    for p in paths:
        with open(p) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            idx = {n: i for i, n in enumerate(header)}
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) <= idx["consensus_node"] or f[idx["consensus_node"]] == ".":
                    continue
                rows.append({
                    "chunk_id": f[idx["chunk_id"]], "site_id": f[idx["site_id"]],
                    "allele_idx": f[idx["allele_idx"]], "node": f[idx["consensus_node"]],
                    "agreement_frac": f[idx["agreement_frac"]],
                })
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rbh-tables", required=True, nargs="+", help="per-chunk place_rbh_sites.py outputs")
    ap.add_argument("--segments-gaf", required=True, help="ALL.segments.gaf (MAT+PAT assembly segments)")
    ap.add_argument("--node-lengths", required=True, help="whole-genome node_lengths.tsv (same as used "
                    "for snarl placement -- segment node ids are in the full-graph id space)")
    ap.add_argument("--min-mapq", type=int, default=5)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    rbh_rows = load_rbh_table(args.rbh_tables)
    target_nodes = {r["node"] for r in rbh_rows}
    sys.stderr.write(f"[rbh-asm] {len(rbh_rows)} placed RBH alleles, {len(target_nodes)} unique target nodes\n")

    node_len = load_node_lengths(args.node_lengths)
    sys.stderr.write(f"[rbh-asm] loaded lengths for {len(node_len)} nodes\n")

    # node -> list of (hap, contig, asm_pos)
    node_placements = defaultdict(list)
    n_lines = n_hit_segments = 0
    with open(args.segments_gaf) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            n_lines += 1
            nodes = PATH_TOKEN.findall(f[5])
            node_ids_here = {nid for _, nid in nodes}
            hits = node_ids_here & target_nodes
            if not hits:
                continue
            try:
                mapq = int(f[11])
            except ValueError:
                continue
            if mapq < args.min_mapq:
                continue
            n_hit_segments += 1
            try:
                qstart = int(f[2]); qend = int(f[3])
                strand = f[4]; pstart = int(f[7]); pend = int(f[8])
            except ValueError:
                continue
            cs = get_tag(f, "cs:Z:")
            qmap_by_index, _ = node_boundary_query_map(nodes, node_len, pstart, pend, qstart, qend, strand, cs)
            if not qmap_by_index:
                continue
            contig, seg_off = parse_segment_name(f[0])
            hap = "MAT" if contig.endswith("_MATERNAL") else ("PAT" if contig.endswith("_PATERNAL") else "?")
            for i, (_, nid) in enumerate(nodes):
                if nid not in hits or i not in qmap_by_index:
                    continue
                qa, qb = qmap_by_index[i]
                pos = seg_off + min(qa, qb)
                node_placements[nid].append((hap, contig, pos))
    sys.stderr.write(f"[rbh-asm] scanned {n_lines} segments, {n_hit_segments} contained a target node, "
                     f"{len(node_placements)}/{len(target_nodes)} target nodes placed\n")

    with open(args.out, "w") as out:
        out.write("chunk_id\tsite_id\tallele_idx\tconsensus_node\tagreement_frac\thap\tcontig\tasm_pos\n")
        n_written = 0
        for r in rbh_rows:
            for (hap, contig, pos) in node_placements.get(r["node"], []):
                out.write(f"{r['chunk_id']}\t{r['site_id']}\t{r['allele_idx']}\t{r['node']}\t"
                          f"{r['agreement_frac']}\t{hap}\t{contig}\t{pos}\n")
                n_written += 1
    sys.stderr.write(f"[rbh-asm] wrote {n_written} (allele x placement) rows -> {args.out}\n")


if __name__ == "__main__":
    main()
