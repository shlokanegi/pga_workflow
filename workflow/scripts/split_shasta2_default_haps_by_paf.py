#!/usr/bin/env python3
"""
Split a per-chromosome shasta2 DEFAULT assembly (a single mixed-haplotype FASTA) into two
haplotype FASTAs (hap1 / hap2) for hapdiff, using the assembly's alignment to the DIPLOID
HG002 v1.1 reference (chr<N>_MATERNAL / chr<N>_PATERNAL).

The default assembly builds its own internal anchors, so the graph/snarl method used for the
external assembly does not apply -- we use the reference PAF, but by COVERAGE COMPETITION rather
than per-contig mapq (which mis-assigns two alleles to the SAME hap when a contig maps comparably
to both parents). See hap_split_paf_common.coverage_competition:

    - two contigs whose best intervals overlap on the same parent -> the two alleles of a locus
      -> 2-coloured into opposite haps (never duplicated within one hap)
    - a locus with one contig aligning to both parents -> homozygous -> BOTH haps, UNLESS it maps
      confidently (|mapq_mat - mapq_pat| >= --mapq-diff) to one parent -> that hap
    - a contig aligning to only one parent -> that parent's hap
    - a contig with no (significant) alignment -> BOTH haps (unaligned)
Convention: hap1 = PATERNAL, hap2 = MATERNAL (hapdiff is run as --pat hap1 --mat hap2).

Outputs (fixed basenames inside --out-dir): hap1.fasta, hap2.fasta, hap_assignments.tsv.

Usage:
  split_shasta2_default_haps_by_paf.py --assembly Assembly-Final.fasta \
      --paf asm_to_hg002.paf --chromosome chr14 --out-dir .../haps \
      [--min-matches 1000] [--min-overlap-frac 0.5] [--secondary-min-frac 0.5] [--mapq-diff 10]
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hap_split_paf_common as pafc


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assembly", required=True, help="shasta2 default Assembly-Final.fasta")
    ap.add_argument("--paf", required=True, help="assembly -> HG002 v1.1 diploid alignment PAF")
    ap.add_argument("--chromosome", required=True, help="chr<N>; restrict to its MAT/PAT targets")
    ap.add_argument("--out-dir", required=True,
                    help="output dir; writes hap1.fasta, hap2.fasta, hap_assignments.tsv")
    ap.add_argument("--min-matches", type=int, default=1000,
                    help="ignore alignments with fewer matched bases (default 1000)")
    ap.add_argument("--min-overlap-frac", type=float, default=0.5,
                    help="overlap (of the shorter interval) to call two contigs a locus (default 0.5)")
    ap.add_argument("--secondary-min-frac", type=float, default=0.5,
                    help="a hap counts for a contig only if its best alignment is >= this fraction "
                         "of the contig's overall best (default 0.5); filters weak paralog hits")
    ap.add_argument("--mapq-diff", type=int, default=10,
                    help="a lone contig aligning to both parents is called hap-specific (not "
                         "homozygous) if |mapq_mat - mapq_pat| >= this (default 10)")
    args = ap.parse_args()

    per = pafc.parse_paf(args.paf, args.chromosome)

    # assign EVERY contig present in the FASTA (competition runs over all of them)
    fasta_contigs = []
    with open(args.assembly) as fh:
        for line in fh:
            if line.startswith(">"):
                fasta_contigs.append(line[1:].split()[0])

    results, n_conflicts = pafc.coverage_competition(
        fasta_contigs, per, args.min_matches, args.min_overlap_frac,
        args.secondary_min_frac, args.mapq_diff)

    os.makedirs(args.out_dir, exist_ok=True)
    hap1_path = os.path.join(args.out_dir, "hap1.fasta")
    hap2_path = os.path.join(args.out_dir, "hap2.fasta")
    tsv_path = os.path.join(args.out_dir, "hap_assignments.tsv")

    lengths, order = {}, []
    with open(args.assembly) as fh, open(hap1_path, "w") as o1, open(hap2_path, "w") as o2:
        cur, buf, length = None, [], 0

        def flush():
            if cur is None:
                return
            a = results.get(cur, {}).get("assignment", "both")
            text = "".join(buf)
            if a in ("hap1", "both"):
                o1.write(text)
            if a in ("hap2", "both"):
                o2.write(text)
            lengths[cur] = length
            order.append(cur)

        for line in fh:
            if line.startswith(">"):
                flush()
                cur, buf, length = line[1:].split()[0], [line], 0
            else:
                buf.append(line)
                length += len(line.strip())
        flush()

    with open(tsv_path, "w") as fh:
        fh.write("contig\tlength\tmat_matches\tpat_matches\tmat_mapq\tpat_mapq\t"
                 "component_id\tcomponent_size\tassignment\treason\n")
        for c in order:
            r = results.get(c, {})
            fh.write("\t".join(str(x) for x in (
                c, lengths.get(c, 0),
                r.get("mat_matches", 0), r.get("pat_matches", 0),
                r.get("mat_mapq", -1), r.get("pat_mapq", -1),
                r.get("component_id", "NA"), r.get("component_size", 1),
                r.get("assignment", "both"), r.get("reason", "unaligned"),
            )) + "\n")

    n_both = sum(1 for c in order if results.get(c, {}).get("assignment", "both") == "both")
    n_split = sum(1 for c in order if results.get(c, {}).get("reason", "").startswith("diploid_split"))
    n_mapq = sum(1 for c in order if results.get(c, {}).get("reason", "").startswith("mapq_hap_specific"))
    n_hapspec = sum(1 for c in order if results.get(c, {}).get("reason", "").startswith("hap_specific"))
    n_hap1 = sum(1 for c in order if results.get(c, {}).get("assignment", "both") in ("hap1", "both"))
    n_hap2 = sum(1 for c in order if results.get(c, {}).get("assignment", "both") in ("hap2", "both"))
    print(f"[{args.chromosome}] contigs={len(order)} diploid_split={n_split} "
          f"mapq_hap_specific={n_mapq} hap_specific_single={n_hapspec} "
          f"both(homozygous/unaligned)={n_both} nonbipartite_conflicts={n_conflicts} | "
          f"hap1={n_hap1} hap2={n_hap2}", file=sys.stderr)


if __name__ == "__main__":
    main()
