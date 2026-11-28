#!/usr/bin/env python3
"""Write the uncovered-region BED for one PAF, using the EXACT same truth mask and kept-contig
selection as paf_metrics.py's `uncovered_bp` column -- so a region in this BED is precisely why
that TSV cell is nonzero, and the two never drift apart.

Truth mask = full haplotype chromosome length (from .fai) minus cenSat +/- --censat-flank (see
paf_metrics.build_truth). "Uncovered" = truth mask minus the union of KEPT contigs' reference
spans (best-nmatch alignment per contig, filtered by --min-mapq/--min-contig-len/--min-mismatch-q
-- see paf_metrics.main), restricted OUTSIDE cenSat by construction of the mask itself.

Reuses paf_metrics.py's functions directly rather than reimplementing the mask/coverage logic, so
this can never silently disagree with the metrics TSVs it is meant to explain.

USAGE
-----
  python3 emit_uncovered_bed.py --paf <paf> --fai <fai> --censat-bed <bed> --chrom chr20 \
      --censat-flank 10000 --min-mapq 1 --min-contig-len 10 --min-mismatch-q 20 \
      --out-bed uncovered.bed [--haplotype MAT|PAT|BOTH]

Output BED columns: chrom, start, end -- one row per uncovered interval, sorted. `--haplotype
BOTH` (default) writes both MAT and PAT chromosomes' rows into one file; MAT/PAT restricts to
one haplotype's own chromosome.
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paf_metrics import (  # noqa: E402
    Mask, best_per_contig, build_truth, count_cs_ops_unmasked, haplotype_of, merge_ivs,
    phred_clip, subtract_ivs, MAX_Q,
)


def kept_contigs(paf, mask, min_mapq, min_contig_len, min_mismatch_q):
    """Mirrors paf_metrics.main()'s kept-contig filter exactly (mapq, length, mismatch-Q)."""
    best, _ = best_per_contig(paf, mask, None)
    kept = []
    for _q, b in best.items():
        if b["mapq"] < min_mapq or b["contig_len"] < min_contig_len:
            continue
        if b["cs"]:
            mm_all, _, _ = count_cs_ops_unmasked(b["cs"])
            mm_q = phred_clip(mm_all / b["alen"]) if b["alen"] > 0 else MAX_Q
        else:
            mm_q = MAX_Q
        if mm_q < min_mismatch_q:
            continue
        kept.append(b)
    return kept


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--paf", required=True)
    ap.add_argument("--fai", required=True)
    ap.add_argument("--censat-bed", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--censat-flank", type=int, default=10000)
    ap.add_argument("--min-mapq", type=int, default=1)
    ap.add_argument("--min-contig-len", type=int, default=10)
    ap.add_argument("--min-mismatch-q", type=float, default=20.0)
    ap.add_argument("--haplotype", choices=("MAT", "PAT", "BOTH"), default="BOTH")
    ap.add_argument("--out-bed", required=True)
    a = ap.parse_args()

    mask_by_chrom, truth_bp = build_truth(a.fai, a.censat_bed, a.chrom, a.censat_flank)
    mask = Mask(mask_by_chrom)

    if not (os.path.exists(a.paf) and os.path.getsize(a.paf) > 0):
        sys.exit(f"ERROR: PAF missing/empty: {a.paf}")
    kept = kept_contigs(a.paf, mask, a.min_mapq, a.min_contig_len, a.min_mismatch_q)

    per_chrom_spans = {}
    for b in kept:
        h = haplotype_of(b["chrom"])
        if h is None or b["ref_end"] <= b["ref_begin"]:
            continue
        per_chrom_spans.setdefault(b["chrom"], []).append((b["ref_begin"], b["ref_end"]))

    want_haps = ("MAT", "PAT") if a.haplotype == "BOTH" else (a.haplotype,)
    rows = []
    for chrom, truth_ivs in sorted(mask_by_chrom.items()):
        h = haplotype_of(chrom)
        if h not in want_haps:
            continue
        covered = merge_ivs(per_chrom_spans.get(chrom, []))
        uncov = subtract_ivs(truth_ivs, covered)
        for s, e in uncov:
            rows.append((chrom, s, e))

    total_bp = sum(e - s for _c, s, e in rows)
    with open(a.out_bed, "w") as fh:
        for c, s, e in rows:
            fh.write(f"{c}\t{s}\t{e}\n")

    sys.stderr.write(
        f"[uncovered-bed] {a.paf}\n"
        f"  kept contigs: {len(kept)}  truth_bp({a.haplotype})="
        f"{sum(truth_bp[h] for h in want_haps):,}\n"
        f"  uncovered intervals: {len(rows):,}  uncovered_bp: {total_bp:,}\n"
        f"  wrote {a.out_bed}\n"
    )


if __name__ == "__main__":
    main()
