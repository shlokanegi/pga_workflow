#!/usr/bin/env python3
"""Per-base error BEDs (mismatches, indels) for one PAF, consistent with paf_metrics.py's counts.

Emits the reference-anchored POSITIONS behind the `mismatches` / `ins_bp` / `del_bp` columns of a
paf_metrics.py TSV, using the same truth mask and the same kept-contig selection, so a row here is
precisely one of the errors that TSV counted.

The cs walk below mirrors paf_metrics.masked_cs_counts() operation for operation -- same mask
tests, same coordinate advances -- and then --verify re-runs that function and asserts the emitted
totals match. Without that check the two could drift apart silently, which is the whole failure
mode these files exist to rule out.

OUTPUTS
-------
<prefix>.mismatches.bed   chrom  start  end  contig        (one 1 bp row per masked `*` op)
<prefix>.indels.bed       chrom  start  end  type  len  contig

  DEL rows span the deleted reference interval, clipped to the mask (a deletion running off the
  edge of a cenSat-excluded region contributes only its in-mask part, exactly as del_bp counts it).
  INS rows are 1 bp at the insertion point, because an insertion has NO reference span -- its size
  is in the `len` column, not the interval. Summing INS interval lengths is meaningless; sum `len`.

USAGE
-----
  python3 emit_error_beds.py --paf <paf> --fai <fai> --censat-bed <bed> --chrom chr20 \
      --censat-flank 10000 --min-mapq 1 --min-contig-len 10 --min-mismatch-q 20 \
      --out-prefix <dir>/<tag>
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paf_metrics import (  # noqa: E402
    Mask, best_per_contig, build_truth, count_cs_ops_unmasked, haplotype_of, intersect_ivs,
    masked_cs_counts, phred_clip, MAX_Q,
)


def kept_contigs(paf, mask, min_mapq, min_contig_len, min_mismatch_q):
    """Identical filter to paf_metrics.main() and emit_uncovered_bed.py."""
    best, _ = best_per_contig(paf, mask, None)
    kept = []
    for q, b in best.items():
        if b["mapq"] < min_mapq or b["contig_len"] < min_contig_len:
            continue
        if b["cs"]:
            mm_all, _, _ = count_cs_ops_unmasked(b["cs"])
            mm_q = phred_clip(mm_all / b["alen"]) if b["alen"] > 0 else MAX_Q
        else:
            mm_q = MAX_Q
        if mm_q < min_mismatch_q:
            continue
        b["contig"] = q
        kept.append(b)
    return kept


def walk_cs_positions(cs, ref_start, chrom, mask, mask_by_chrom):
    """Mirror of paf_metrics.masked_cs_counts, yielding positions instead of counts.

    Returns (mismatch_positions, indel_rows) where indel_rows are
    (start, end, "INS"|"DEL", length).
    """
    mms, indels = [], []
    pos = ref_start
    i, L = 0, len(cs)
    while i < L:
        c = cs[i]
        if c == ":":
            i += 1
            j = i
            while j < L and cs[j].isdigit():
                j += 1
            pos += int(cs[i:j])
            i = j
        elif c == "*":
            if mask.contains(chrom, pos):
                mms.append(pos)
            pos += 1
            i += 3
        elif c == "+":
            i += 1
            j = i
            while j < L and cs[j].isalpha():
                j += 1
            if mask.contains(chrom, pos):
                # No reference span: 1 bp marker at the insertion point, true size in `len`.
                indels.append((pos, pos + 1, "INS", j - i))
            i = j
        elif c == "-":
            i += 1
            j = i
            while j < L and cs[j].isalpha():
                j += 1
            dlen = j - i
            # Clipped to the mask, matching mask.overlap_len() in masked_cs_counts.
            for s, e in intersect_ivs([(pos, pos + dlen)], mask_by_chrom.get(chrom, [])):
                indels.append((s, e, "DEL", e - s))
            pos += dlen
            i = j
        else:
            i += 1
    return mms, indels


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
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--no-verify", action="store_true",
                    help="skip the cross-check against paf_metrics.masked_cs_counts (don't)")
    a = ap.parse_args()

    mask_by_chrom, _truth_bp = build_truth(a.fai, a.censat_bed, a.chrom, a.censat_flank)
    mask = Mask(mask_by_chrom)

    if not (os.path.exists(a.paf) and os.path.getsize(a.paf) > 0):
        sys.exit(f"ERROR: PAF missing/empty: {a.paf}")
    kept = kept_contigs(a.paf, mask, a.min_mapq, a.min_contig_len, a.min_mismatch_q)

    mm_rows, indel_rows = [], []
    exp_mm = exp_ins = exp_del = 0
    for b in kept:
        if haplotype_of(b["chrom"]) is None or not b["cs"]:
            continue
        mms, indels = walk_cs_positions(b["cs"], b["ref_begin"], b["chrom"], mask, mask_by_chrom)
        for p in mms:
            mm_rows.append((b["chrom"], p, p + 1, b["contig"]))
        for s, e, kind, ln in indels:
            indel_rows.append((b["chrom"], s, e, kind, ln, b["contig"]))
        if not a.no_verify:
            cmm, cins, cdel = masked_cs_counts(b["cs"], b["ref_begin"], b["chrom"], mask)
            exp_mm += cmm
            exp_ins += cins
            exp_del += cdel

    mm_rows.sort(key=lambda r: (r[0], r[1]))
    indel_rows.sort(key=lambda r: (r[0], r[1]))

    mm_path = f"{a.out_prefix}.mismatches.bed"
    indel_path = f"{a.out_prefix}.indels.bed"
    os.makedirs(os.path.dirname(os.path.abspath(mm_path)) or ".", exist_ok=True)
    with open(mm_path, "w") as fh:
        for c, s, e, q in mm_rows:
            fh.write(f"{c}\t{s}\t{e}\t{q}\n")
    with open(indel_path, "w") as fh:
        for c, s, e, k, ln, q in indel_rows:
            fh.write(f"{c}\t{s}\t{e}\t{k}\t{ln}\t{q}\n")

    got_ins = sum(r[4] for r in indel_rows if r[3] == "INS")
    got_del = sum(r[4] for r in indel_rows if r[3] == "DEL")
    sys.stderr.write(
        f"[error-beds] {a.paf}\n"
        f"  kept contigs: {len(kept)}\n"
        f"  mismatches: {len(mm_rows):,} -> {mm_path}\n"
        f"  indels: {len(indel_rows):,} rows "
        f"(INS {sum(1 for r in indel_rows if r[3]=='INS'):,} / {got_ins:,} bp, "
        f"DEL {sum(1 for r in indel_rows if r[3]=='DEL'):,} / {got_del:,} bp) -> {indel_path}\n"
    )

    if not a.no_verify:
        bad = []
        if len(mm_rows) != exp_mm:
            bad.append(f"mismatches {len(mm_rows)} != {exp_mm}")
        if got_ins != exp_ins:
            bad.append(f"ins_bp {got_ins} != {exp_ins}")
        if got_del != exp_del:
            bad.append(f"del_bp {got_del} != {exp_del}")
        if bad:
            sys.exit("ERROR: emitted BEDs disagree with paf_metrics.masked_cs_counts -- "
                     "the cs walks have drifted apart: " + "; ".join(bad))
        sys.stderr.write(f"  verify OK: totals match paf_metrics "
                         f"(mm={exp_mm:,} ins_bp={exp_ins:,} del_bp={exp_del:,})\n")


if __name__ == "__main__":
    main()
