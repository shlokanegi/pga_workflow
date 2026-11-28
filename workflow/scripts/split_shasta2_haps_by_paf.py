#!/usr/bin/env python3
"""
Split a per-chromosome shasta2 assembly (a single mixed-haplotype FASTA) into two haplotype
FASTAs (hap1 / hap2) for hapdiff, using the assembly's alignment to the DIPLOID HG002 v1.1
reference (chromosomes named chr<N>_MATERNAL / chr<N>_PATERNAL).

Assignment is by MAPPING QUALITY (mapq), not raw matched bases:
  minimap2 gives the *secondary* of two overlapping alignments mapq 0, so when a contig maps
  to both parental copies the mapq gap between them measures how confidently the aligner can
  tell the two haplotypes apart. A LARGE gap => the contig is confidently haplotype-specific;
  a SMALL gap (e.g. mapq 1 vs 0, or 0 vs 0) => the two parents are indistinguishable here, i.e.
  the region is homozygous.

Per contig, take the mapq of its best (most-matched-bases) alignment to each parent, then:
    - aligns to neither parent            -> BOTH haps (unaligned)
    - aligns to only one parent           -> that parent  (hap-specific)
    - aligns to both, |mapq_mat-mapq_pat| >= --mapq-diff -> higher-mapq parent (hap-specific)
    - aligns to both, gap < --mapq-diff    -> BOTH haps (homozygous)
Convention: hap1 = PATERNAL, hap2 = MATERNAL (hapdiff is run as --pat hap1 --mat hap2); a
homozygous / unaligned contig goes into BOTH.

Outputs (fixed basenames inside --out-dir):
  hap1.fasta              PATERNAL + homozygous + unaligned contigs
  hap2.fasta              MATERNAL + homozygous + unaligned contigs
  hap_assignments.tsv     per-contig table (matches + mapq per parent, gap, assignment, reason)

Usage:
  split_shasta2_haps_by_paf.py --assembly Assembly-Final.fasta \
      --paf asm_to_hg002.paf --chromosome chr21 --out-dir .../haps \
      [--mapq-diff 10] [--min-matches 0]
"""

import argparse
import os
import sys
from collections import defaultdict


def parse_fasta(path):
    """Return (dict name -> full record text, ordered list of names)."""
    records, order = {}, []
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(chunks)
                    order.append(name)
                name = line[1:].split()[0]
                chunks = [line]
            else:
                chunks.append(line)
        if name is not None:
            records[name] = "".join(chunks)
            order.append(name)
    return records, order


def parent_of_target(target_name, chromosome):
    """Return 'mat' / 'pat' / None for a PAF target chromosome name."""
    if chromosome is not None:
        if target_name == f"{chromosome}_MATERNAL":
            return "mat"
        if target_name == f"{chromosome}_PATERNAL":
            return "pat"
        return None
    if target_name.endswith("_MATERNAL"):
        return "mat"
    if target_name.endswith("_PATERNAL"):
        return "pat"
    return None


def parse_paf_per_contig(paf_path, chromosome):
    """Per contig+parent: total matched bases, and the mapq of the best (most-matched) alignment.

    Returns  contig -> {"mat": {"total_matches", "best_matches", "mapq"} or None, "pat": ...}
    """
    stats = {}
    with open(paf_path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            contig, target = fields[0], fields[5]
            try:
                matches = int(fields[9])   # col 10: residue matches
                mapq = int(fields[11])     # col 12: mapping quality
            except ValueError:
                continue
            parent = parent_of_target(target, chromosome)
            if parent is None:
                continue
            per = stats.setdefault(contig, {"mat": None, "pat": None})
            entry = per[parent]
            if entry is None:
                entry = per[parent] = {"total_matches": 0, "best_matches": -1, "mapq": 0}
            entry["total_matches"] += matches
            if matches > entry["best_matches"]:      # representative = the biggest alignment
                entry["best_matches"] = matches
                entry["mapq"] = mapq
    return stats


def assign_contig(mat, pat, mapq_diff, min_matches):
    """Return (assignment, reason). assignment in {'hap1','hap2','both'}.

    hap1 = PATERNAL, hap2 = MATERNAL.
    """
    floor = max(1, min_matches)
    has_mat = mat is not None and mat["total_matches"] >= floor
    has_pat = pat is not None and pat["total_matches"] >= floor
    if not has_mat and not has_pat:
        return "both", "unaligned"
    if has_mat and not has_pat:
        return "hap2", "hap_specific_mat_only"
    if has_pat and not has_mat:
        return "hap1", "hap_specific_pat_only"
    # aligns to both parents -> decide by the mapq gap
    if abs(mat["mapq"] - pat["mapq"]) >= mapq_diff:
        return ("hap1", "hap_specific_pat_mapq") if pat["mapq"] > mat["mapq"] \
            else ("hap2", "hap_specific_mat_mapq")
    return "both", "homozygous_mapq"


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assembly", required=True, help="shasta2 Assembly-Final.fasta")
    ap.add_argument("--paf", required=True, help="assembly -> HG002 v1.1 alignment PAF")
    ap.add_argument("--out-dir", required=True,
                    help="output directory; writes hap1.fasta, hap2.fasta, hap_assignments.tsv")
    ap.add_argument("--chromosome", default=None,
                    help="restrict binning to this chromosome's parents (chr<N>_MATERNAL/_PATERNAL)")
    ap.add_argument("--mapq-diff", type=int, default=10,
                    help="min |mapq_mat - mapq_pat| to call a contig haplotype-specific; below "
                         "this the two parents are indistinguishable -> homozygous -> both haps "
                         "(default 10)")
    ap.add_argument("--min-matches", type=int, default=0,
                    help="a parent counts as aligned only if its total matched bases reach this "
                         "(default 0 -> any alignment)")
    args = ap.parse_args()

    records, order = parse_fasta(args.assembly)
    stats = parse_paf_per_contig(args.paf, args.chromosome)

    hap1_names, hap2_names, rows = [], [], []
    counts = defaultdict(int)
    for contig in order:
        per = stats.get(contig, {"mat": None, "pat": None})
        mat, pat = per["mat"], per["pat"]
        assignment, reason = assign_contig(mat, pat, args.mapq_diff, args.min_matches)
        if assignment in ("hap1", "both"):
            hap1_names.append(contig)
        if assignment in ("hap2", "both"):
            hap2_names.append(contig)
        counts[reason] += 1

        mat_matches = mat["total_matches"] if mat else 0
        pat_matches = pat["total_matches"] if pat else 0
        mat_mapq = mat["mapq"] if mat else -1
        pat_mapq = pat["mapq"] if pat else -1
        mapq_gap = abs(mat_mapq - pat_mapq) if (mat and pat) else "NA"
        seq_len = sum(len(l.rstrip("\n")) for l in records[contig].splitlines()[1:])
        rows.append((contig, seq_len, mat_matches, pat_matches, mat_mapq, pat_mapq,
                     mapq_gap, assignment, reason))

    os.makedirs(args.out_dir, exist_ok=True)
    hap1_path = os.path.join(args.out_dir, "hap1.fasta")
    hap2_path = os.path.join(args.out_dir, "hap2.fasta")
    tsv_path = os.path.join(args.out_dir, "hap_assignments.tsv")

    with open(hap1_path, "w") as fh:
        for contig in hap1_names:
            fh.write(records[contig])
    with open(hap2_path, "w") as fh:
        for contig in hap2_names:
            fh.write(records[contig])
    with open(tsv_path, "w") as fh:
        fh.write("contig\tlength\tmat_matches\tpat_matches\tmat_mapq\tpat_mapq\tmapq_gap\t"
                 "assignment\treason\n")
        for row in rows:
            fh.write("\t".join(str(x) for x in row) + "\n")

    print(f"contigs={len(order)} hap1={len(hap1_names)} hap2={len(hap2_names)} | "
          f"hap_specific_pat={counts['hap_specific_pat_mapq'] + counts['hap_specific_pat_only']} "
          f"hap_specific_mat={counts['hap_specific_mat_mapq'] + counts['hap_specific_mat_only']} "
          f"homozygous={counts['homozygous_mapq']} unaligned={counts['unaligned']}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
