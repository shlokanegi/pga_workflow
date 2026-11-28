#!/usr/bin/env python3
"""
Flag which `no_snarl` (sample-specific, not represented by any graph leaf snarl) truth variants
are RECOVERED by read-based-het (RBH) detection -- i.e. an RBH placement lands near the variant
on the SAME haplotype.

An RBH allele's "consensus_node" is a real, nearby graph node inferred from its supporting reads'
own alignments (place_rbh_sites.py + place_rbh_on_assembly.py) -- an anchor POINT close to, not
necessarily exactly at, the het. So recovery is a WINDOW match (--window bp), not exact-position:
a no_snarl variant is `recovered_by_rbh=yes` if some RBH placement on the same hap+contig falls
within `window` bp of it. This is the approximation the framework was scoped to (RBH pairs don't
carry exact graph positions; we only ever get "close to").

Output: appends recovered_by_rbh / rbh_site_id / rbh_distance_bp to the input TSV (only rows with
represented_by_snarl == no are eligible; all other rows pass through with recovered_by_rbh = n/a).
Also writes a recovery summary restricted to non-censat no_snarl variants (by type).
"""
import argparse
import bisect
import sys
from collections import defaultdict


def load_rbh_placements(path):
    """(hap, contig) -> sorted [(pos, site_id, allele_idx)]."""
    per = defaultdict(list)
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= idx["asm_pos"]:
                continue
            hap, contig, pos = f[idx["hap"]], f[idx["contig"]], int(f[idx["asm_pos"]])
            per[(hap, contig)].append((pos, f[idx["site_id"]], f[idx["allele_idx"]]))
    for k in per:
        per[k].sort()
    return per


def nearest(per, hap, contig, pos, window):
    lst = per.get((hap, contig))
    if not lst:
        return None
    positions = [x[0] for x in lst]
    i = bisect.bisect_left(positions, pos)
    best = None
    for j in (i - 1, i, i + 1):
        if 0 <= j < len(lst):
            d = abs(lst[j][0] - pos)
            if d <= window and (best is None or d < best[0]):
                best = (d, lst[j][1], lst[j][2])
    return best


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-tsv", required=True, help="variant_snarl_representation.tsv (censat-flagged)")
    ap.add_argument("--rbh-assembly-placements", required=True)
    ap.add_argument("--window", type=int, default=100, help="max bp distance to count as recovered")
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--summary", required=True)
    args = ap.parse_args()

    rbh = load_rbh_placements(args.rbh_assembly_placements)
    sys.stderr.write(f"[rbh-recover] loaded RBH placements for {len(rbh)} (hap,contig) groups\n")

    counts = defaultdict(lambda: [0, 0])   # non-censat no_snarl: type -> [recovered, not]
    n_eligible = n_recovered = 0
    with open(args.in_tsv) as fh, open(args.out_tsv, "w") as out:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(header)}
        mc, ms = idx["mat_contig"], idx["mat_start"]
        pc, ps = idx["pat_contig"], idx["pat_start"]
        ri, ti, ini = idx["represented_by_snarl"], idx["type"], idx["in_censat"]
        out.write("\t".join(header + ["recovered_by_rbh", "rbh_site_id", "rbh_distance_bp"]) + "\n")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= ini:
                continue
            if f[ri] != "no":
                out.write("\t".join(f + ["n/a", ".", "."]) + "\n")
                continue
            mat_pos = int(f[ms])   # 1-based truth coord; RBH asm_pos is 0-based -> compare with -1
            pat_pos = int(f[ps])
            hit = nearest(rbh, "MAT", f[mc], mat_pos - 1, args.window)
            if hit is None:
                hit = nearest(rbh, "PAT", f[pc], pat_pos - 1, args.window)
            if hit is not None:
                d, site_id, allele_idx = hit
                out.write("\t".join(f + ["yes", f"{site_id}_a{allele_idx}", str(d)]) + "\n")
                n_recovered += 1
                rep = 0
            else:
                out.write("\t".join(f + ["no", ".", "."]) + "\n")
                rep = 1
            n_eligible += 1
            if f[ini] == "no":
                counts[f[ti]][rep] += 1

    with open(args.summary, "w") as sm:
        sm.write(f"# RBH recovery of no_snarl (sample-specific) variants, window={args.window}bp, "
                 "NON-censat only\n")
        sm.write("var_type\trecovered\tnot_recovered\ttotal\tpct_recovered\n")
        ta = tn = 0
        for t in sorted(counts):
            a, u = counts[t]
            ta += a; tn += u
            tot = a + u
            if tot:
                sm.write(f"{t}\t{a}\t{u}\t{tot}\t{100.0 * a / tot:.1f}\n")
        tot = ta + tn
        if tot:
            sm.write(f"ALL\t{ta}\t{tn}\t{tot}\t{100.0 * ta / tot:.1f}\n")

    sys.stderr.write(f"[rbh-recover] no_snarl variants checked={n_eligible} recovered={n_recovered}\n")


if __name__ == "__main__":
    main()
