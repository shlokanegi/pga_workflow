#!/usr/bin/env python3
"""How many RBH SITES are purely RBH -- not already covered by a called graph snarl?

`rbh_redundant` in the benchmark counts CLUSTERS, and a site placed on both haplotypes yields one
cluster per haplotype, so that figure cannot be read as a site count. This resolves it at site
level: a site is PURELY RBH if at least one of its placements falls outside every called graph
snarl's claim, and FULLY REDUNDANT if every placement sits inside one.

Usage: count_pure_rbh.py <region_dir> <wholegenome_dir> [window]
"""
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate_het_calls_unified import (build_claim_index, cluster_rbh_calls,   # noqa: E402
                                        load_called, load_graph_claims, overlaps_claim)
from evaluate_het_calls import load_rbh_placements                              # noqa: E402


def main():
    region = sys.argv[1]
    wg = sys.argv[2]
    window = int(sys.argv[3]) if len(sys.argv) > 3 else 100

    g_called, r_called, _ = load_called(region, "SNP")
    claims = load_graph_claims([f"{wg}/results/MAT.snarls_traversed.tsv",
                                f"{wg}/results/PAT.snarls_traversed.tsv"], g_called["pre"])

    print(f"{'stage':6s} {'called':>9s} {'placed':>9s} {'fully redundant':>17s} "
          f"{'PURELY RBH':>12s} {'unplaced':>9s}")
    for stage in ("pre", "post"):
        place = load_rbh_placements(f"{wg}/rbh/rbh_assembly_placements.{stage}.tsv")
        idx = build_claim_index(claims, g_called[stage])
        clusters, unplaced = cluster_rbh_calls(r_called[stage], place, window)
        free, seen = defaultdict(bool), set()
        for cl in clusters:
            red = overlaps_claim(idx, cl["hap"], cl["contig"], cl["lo"], cl["hi"], window)
            for sid in cl["members"]:
                seen.add(sid)
                if not red:
                    free[sid] = True
        pure = sum(1 for s in seen if free.get(s))
        print(f"{stage:6s} {len(r_called[stage]):9,} {len(seen):9,} {len(seen)-pure:17,} "
              f"{pure:12,} {unplaced:9,}")


if __name__ == "__main__":
    main()
