#!/usr/bin/env python3
"""Score one assembly's PAF against the HG002 truth: uncovered bp, mismatches, indels, NG50.

This reproduces the cenSat-excluded Metric-2 + NG50 computation from
`workflow/scripts/notebooks/assembly_evaluations_E821_chrom.ipynb` (cells 11 / 22 / 24 / 25),
which is the table `assembly_completeness_aware_QV_metric2_nocensat_plus_N50.tsv` comes from.
Lower uncovered_bp / mismatches / ins_bp / del_bp is better; higher aligned_phased_ng50 is better.

--------------------------------------------------------------------------------------------
THE ONE DELIBERATE DIFFERENCE FROM THE NOTEBOOK, AND WHY
--------------------------------------------------------------------------------------------
The notebook defaults to USE_FULL_CHROM_TRUTH = False, deriving the truth window as the
INTERSECTION OF EVERY ASSEMBLY'S ALIGNMENT SPAN. That is a sensible way to compare a handful of
assemblies side by side, but it is wrong for a grid search, for three reasons:

  * the denominator would differ per grid point, so `uncovered_bp` would not be comparable;
  * adding a grid point would retroactively change every other point's numbers;
  * the result would depend on which configs happen to be in the comparison set.

So this script scores each assembly INDEPENDENTLY against a FIXED truth, in one of two bases
(recorded per row in the `truth_basis` column, so the denominator is never ambiguous):

  full_chrom_minus_censat        (default) full chromosome MAT+PAT from the .fai, minus cenSat
                                 padded by --censat-flank.
  hifiasm_covered_minus_censat   (--hifiasm-paf) the above, further intersected with the region
                                 a reference assembly actually reached.

THIS GRID USES THE DEFAULT (full_chrom_minus_censat), deliberately. Chromosome lengths come from
the .fai, so the denominator is a constant of the REFERENCE and depends on no assembly at all:
it cannot drift between grid points, between runs, or when someone regenerates an assembly.

The hifiasm basis answers a different and sometimes more sensitive question -- "how close to an
achievable ceiling did this configuration get" -- because the full chromosome's denominator is
dominated by sequence that no assembly recovers, which compresses the differences that matter.
It is still fixed across grid points, so it is legitimate. But it makes every number depend on
one particular hifiasm run, and that dependency is not hypothetical: the reference notebook's
own hifiasm truth_bp moved 117,664,805 -> 117,822,851 within a single day. A denominator that
can move is exactly what a grid search must not have, so the option stays available but off.

If you want to reproduce a notebook number exactly, use the default basis, and the notebook must
be set to USE_FULL_CHROM_TRUTH = True with the same flank; otherwise expect a different (larger)
truth_bp here and correspondingly larger uncovered_bp.

--------------------------------------------------------------------------------------------
DEFINITIONS (identical to the notebook)
--------------------------------------------------------------------------------------------
  best alignment per contig : the PAF row with the largest `nmatch` among rows overlapping the
                              target. Filters (MAPQ, contig length, mismatch-Q) are applied to
                              that best row, not to all rows.
  errors                    : counted by walking the `cs` tag REFERENCE-ANCHORED, so only the
                              parts falling inside the non-cenSat mask are counted.
  covered_bp                : union of kept contigs' reference spans, intersected with the mask.
  uncovered_bp              : truth_bp - covered_bp.
  total_errors              : mismatches + ins_bp + del_bp + uncovered_bp   (the notebook's
                              completeness-aware definition -- uncovered sequence is an error).
  QV                        : phred of total_errors / truth_bp.
  aligned_phased_ng50       : N50 over per-contig non-cenSat aligned reference span, with the
                              non-cenSat truth length as the denominator (so it is an NG50).

A missing or empty PAF is NOT an error: it is written out as a row with zero coverage, which is
the correct score for "this configuration produced no usable assembly". A grid search must be
able to record a failure rather than halt on it.
"""
import argparse
import bisect
import csv
import gzip
import math
import os
import sys
from collections import defaultdict

MAX_Q = 99.0


def phred_clip(rate):
    if rate is None or (isinstance(rate, float) and math.isnan(rate)):
        return float("nan")
    if rate <= 0:
        return MAX_Q
    return min(MAX_Q, -10.0 * math.log10(rate))


def haplotype_of(chrom):
    if chrom.endswith("_MATERNAL"):
        return "MAT"
    if chrom.endswith("_PATERNAL"):
        return "PAT"
    return None


def merge_ivs(intervals):
    if not intervals:
        return []
    iv = sorted(intervals)
    out = [list(iv[0])]
    for s, e in iv[1:]:
        if s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(s, e) for s, e in out]


def subtract_ivs(target_ivs, minus_ivs):
    """Parts of target_ivs not covered by minus_ivs (same chrom)."""
    target, minus = merge_ivs(target_ivs), merge_ivs(minus_ivs)
    if not target:
        return []
    if not minus:
        return list(target)
    out = []
    for t_s, t_e in target:
        cur = t_s
        for m_s, m_e in minus:
            if m_e <= cur:
                continue
            if m_s >= t_e:
                break
            if m_s > cur:
                out.append((cur, min(m_s, t_e)))
            cur = max(cur, m_e)
            if cur >= t_e:
                break
        if cur < t_e:
            out.append((cur, t_e))
    return out


def build_truth(fai, censat_bed, chrom, flank):
    """-> (mask_by_chrom, truth_bp_by_hap). Fixed: full chrom length minus padded cenSat."""
    lengths = {}
    with open(fai) as fh:
        for line in fh:
            f = line.split("\t")
            lengths[f[0]] = int(f[1])
    full = {}
    for hap in ("MATERNAL", "PATERNAL"):
        cn = f"{chrom}_{hap}"
        if cn not in lengths:
            sys.exit(f"ERROR: {cn} not in {fai}")
        full[cn] = [(0, lengths[cn])]

    censat = defaultdict(list)
    with open(censat_bed) as fh:
        for line in fh:
            if not line.startswith("chr"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] in full:
                s, e = int(f[1]), int(f[2])
                censat[f[0]].append((max(0, s - flank), e + flank))

    mask = {c: subtract_ivs(ivs, censat.get(c, [])) for c, ivs in full.items()}
    truth_bp = {"MAT": 0, "PAT": 0}
    for c, ivs in mask.items():
        h = haplotype_of(c)
        if h:
            truth_bp[h] += sum(e - s for s, e in ivs)
    return mask, truth_bp


class Mask:
    """Reference-anchored non-cenSat mask with fast overlap/point queries."""

    def __init__(self, mask_by_chrom):
        self.ivs = mask_by_chrom
        self.starts = {c: [s for s, _ in v] for c, v in mask_by_chrom.items()}

    def overlap_len(self, chrom, s, e):
        ivs = self.ivs.get(chrom)
        if not ivs or e <= s:
            return 0
        starts = self.starts[chrom]
        j = max(0, bisect.bisect_right(starts, s) - 1)
        tot = 0
        for k in range(j, len(ivs)):
            ms, me = ivs[k]
            if ms >= e:
                break
            lo, hi = max(s, ms), min(e, me)
            if hi > lo:
                tot += hi - lo
        return tot

    def contains(self, chrom, p):
        ivs = self.ivs.get(chrom)
        if not ivs:
            return False
        starts = self.starts[chrom]
        j = bisect.bisect_right(starts, p) - 1
        if j < 0:
            return False
        ms, me = ivs[j]
        return ms <= p < me

    def overlaps(self, chrom, s, e):
        return self.overlap_len(chrom, s, e) > 0


def masked_cs_counts(cs, ref_start, chrom, mask):
    """Walk a short-form cs tag, counting only what falls inside the mask (ref-anchored)."""
    mm = ins = dl = 0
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
                mm += 1
            pos += 1
            i += 3
        elif c == "+":
            i += 1
            j = i
            while j < L and cs[j].isalpha():
                j += 1
            if mask.contains(chrom, pos):
                ins += j - i
            i = j
        elif c == "-":
            i += 1
            j = i
            while j < L and cs[j].isalpha():
                j += 1
            dl += mask.overlap_len(chrom, pos, pos + (j - i))
            pos += j - i
            i = j
        else:
            i += 1
    return mm, ins, dl


def count_cs_ops_unmasked(cs):
    """Unmasked walk, used only for the mismatch-Q filter (which the notebook computes on the
    whole alignment before masking)."""
    mm = ins = dl = 0
    i, L = 0, len(cs)
    while i < L:
        c = cs[i]
        if c == ":":
            i += 1
            while i < L and cs[i].isdigit():
                i += 1
        elif c == "*":
            mm += 1
            i += 3
        elif c in "+-":
            i += 1
            j = i
            while j < L and cs[j].isalpha():
                j += 1
            if c == "+":
                ins += j - i
            else:
                dl += j - i
            i = j
        else:
            i += 1
    return mm, ins, dl


def best_per_contig(paf, mask, strand_filter=None):
    best = {}
    opener = gzip.open if paf.endswith(".gz") else open
    n_rows = 0
    with opener(paf, "rt") as fh:
        for line in fh:
            ff = line.rstrip("\n").split("\t")
            if len(ff) < 12:
                continue
            n_rows += 1
            if strand_filter is not None and ff[4] != strand_filter:
                continue
            tname, tstart, tend = ff[5], int(ff[7]), int(ff[8])
            if not mask.overlaps(tname, tstart, tend):
                continue
            qname, qlen = ff[0], int(ff[1])
            nmatch, alen, mapq = int(ff[9]), int(ff[10]), int(ff[11])
            cur = best.get(qname)
            if cur is not None and nmatch <= cur["nmatch"]:
                continue
            cs = None
            for tag in ff[12:]:
                if tag.startswith("cs:Z:"):
                    cs = tag[5:]
                    break
            best[qname] = dict(chrom=tname, ref_begin=tstart, ref_end=tend, mapq=mapq,
                               contig_len=qlen, nmatch=nmatch, alen=alen, cs=cs)
    return best, n_rows


def intersect_ivs(a_ivs, b_ivs):
    """Intervals present in BOTH lists (same chrom)."""
    a, b = merge_ivs(a_ivs), merge_ivs(b_ivs)
    out, j = [], 0
    for s, e in a:
        while j < len(b) and b[j][1] <= s:
            j += 1
        k = j
        while k < len(b) and b[k][0] < e:
            lo, hi = max(s, b[k][0]), min(e, b[k][1])
            if hi > lo:
                out.append((lo, hi))
            k += 1
    return merge_ivs(out)


def hifiasm_covered_mask(hifiasm_paf, base_mask, chrom, min_mapq, min_contig_len, min_mismatch_q):
    """Restrict the truth mask to the region a REFERENCE assembly (hifiasm) actually reached.

    WHY: scoring against the full chromosome charges every assembly for sequence that nothing
    resolves, so the denominator is dominated by a constant nobody can recover. Scoring against
    what hifiasm reached asks the more useful question -- how close to an achievable ceiling did
    this configuration get -- while STILL being a fixed denominator (hifiasm's coverage does not
    change between grid points), which is the property that makes points comparable at all.

    The reference assembly is put through the SAME best-alignment-per-contig selection and the
    SAME filters as the assembly being scored. Using a laxer rule for the reference would inflate
    the denominator with regions we would not credit an assembly for covering.
    """
    best, _ = best_per_contig(hifiasm_paf, Mask(base_mask), None)
    spans = defaultdict(list)
    for b in best.values():
        if b["mapq"] < min_mapq or b["contig_len"] < min_contig_len:
            continue
        if b["cs"]:
            mm_all, _, _ = count_cs_ops_unmasked(b["cs"])
            mm_q = phred_clip(mm_all / b["alen"]) if b["alen"] > 0 else MAX_Q
        else:
            mm_q = MAX_Q
        if mm_q < min_mismatch_q:
            continue
        if b["ref_end"] > b["ref_begin"]:
            spans[b["chrom"]].append((b["ref_begin"], b["ref_end"]))

    restricted = {}
    for c, ivs in base_mask.items():
        restricted[c] = intersect_ivs(ivs, spans.get(c, []))
    return restricted


def n50(sizes, denom):
    if not sizes or denom <= 0:
        return 0
    half, run = 0.5 * denom, 0
    for s in sorted(sizes, reverse=True):
        run += s
        if run >= half:
            return s
    return 0


def l50(sizes, denom):
    if not sizes or denom <= 0:
        return 0
    half, run = 0.5 * denom, 0
    for i, s in enumerate(sorted(sizes, reverse=True), 1):
        run += s
        if run >= half:
            return i
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--paf", required=True)
    ap.add_argument("--fai", required=True)
    ap.add_argument("--censat-bed", required=True)
    ap.add_argument("--chrom", default="chr20")
    ap.add_argument("--censat-flank", type=int, default=10000)
    ap.add_argument("--min-mapq", type=int, default=1)
    ap.add_argument("--min-contig-len", type=int, default=10)
    ap.add_argument("--min-mismatch-q", type=float, default=20.0)
    ap.add_argument("--strand-filter", default=None, choices=[None, "+", "-"])
    ap.add_argument("--hifiasm-paf", default=None,
                    help="restrict the truth denominator to the region this reference assembly "
                         "(hifiasm) reached, instead of the full chromosome minus cenSat. Still a "
                         "FIXED denominator across grid points; see hifiasm_covered_mask().")
    ap.add_argument("--label", default="", help="carried through into the output rows")
    ap.add_argument("--extra-col", action="append", default=[],
                    help="NAME=VALUE added as a column to every row; repeatable "
                         "(this is how the grid's parameter values get into the table)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    extra = {}
    for kv in args.extra_col:
        if "=" not in kv:
            sys.exit(f"ERROR: --extra-col expects NAME=VALUE, got {kv!r}")
        k, _, v = kv.partition("=")
        extra[k] = v

    mask_by_chrom, truth_bp = build_truth(args.fai, args.censat_bed, args.chrom,
                                          args.censat_flank)

    truth_basis = "full_chrom_minus_censat"
    if args.hifiasm_paf:
        if not (os.path.exists(args.hifiasm_paf) and os.path.getsize(args.hifiasm_paf) > 0):
            sys.exit(f"ERROR: --hifiasm-paf not usable: {args.hifiasm_paf}. The denominator must "
                     f"be identical for every grid point, so falling back silently to the "
                     f"full-chromosome truth would make this point incomparable to the others.")
        mask_by_chrom = hifiasm_covered_mask(args.hifiasm_paf, mask_by_chrom, args.chrom,
                                             args.min_mapq, args.min_contig_len,
                                             args.min_mismatch_q)
        truth_bp = {"MAT": 0, "PAT": 0}
        for c, ivs in mask_by_chrom.items():
            h = haplotype_of(c)
            if h:
                truth_bp[h] += sum(e - s for s, e in ivs)
        truth_basis = "hifiasm_covered_minus_censat"

    mask = Mask(mask_by_chrom)
    truth_bp["BOTH"] = truth_bp["MAT"] + truth_bp["PAT"]
    sys.stderr.write(f"[truth] basis={truth_basis}  MAT={truth_bp['MAT']:,}  "
                     f"PAT={truth_bp['PAT']:,}  BOTH={truth_bp['BOTH']:,}\n")

    have_paf = os.path.exists(args.paf) and os.path.getsize(args.paf) > 0
    if not have_paf:
        # A configuration that produced nothing still gets a row. Zero coverage is its true
        # score, and the grid needs the point recorded rather than the run halted.
        sys.stderr.write(f"[warn] no usable PAF at {args.paf}; emitting zero-coverage rows\n")
        best, n_rows = {}, 0
    else:
        best, n_rows = best_per_contig(args.paf, mask, args.strand_filter)

    # Assembly N50 is a property of the assembly, so -- as in the notebook -- it is taken over
    # EVERY contig whose best alignment lands in the target. The Metric-2 filters (MAPQ, length,
    # mismatch-Q) select the smaller subset used for errors, coverage and the aligned NG50.
    qlens = {"MAT": [], "PAT": []}
    kept = []
    for q, b in best.items():
        h = haplotype_of(b["chrom"])
        if h is not None:
            qlens[h].append(b["contig_len"])
        if b["mapq"] < args.min_mapq or b["contig_len"] < args.min_contig_len:
            continue
        if b["cs"]:
            mm_all, _, _ = count_cs_ops_unmasked(b["cs"])
            mm_q = phred_clip(mm_all / b["alen"]) if b["alen"] > 0 else MAX_Q
        else:
            mm_q = MAX_Q
        if mm_q < args.min_mismatch_q:
            continue
        kept.append(b)

    per_chrom = {"MAT": defaultdict(list), "PAT": defaultdict(list)}
    err = {"MAT": dict(mm=0, ins=0, dl=0, n=0), "PAT": dict(mm=0, ins=0, dl=0, n=0)}
    spans = {"MAT": [], "PAT": []}
    for b in kept:
        h = haplotype_of(b["chrom"])
        if h is None:
            continue
        if b["ref_end"] > b["ref_begin"]:
            per_chrom[h][b["chrom"]].append((b["ref_begin"], b["ref_end"]))
        if b["cs"]:
            mm, ins, dl = masked_cs_counts(b["cs"], b["ref_begin"], b["chrom"], mask)
        else:
            mm = ins = dl = 0
        err[h]["mm"] += mm
        err[h]["ins"] += ins
        err[h]["dl"] += dl
        err[h]["n"] += 1
        sp = mask.overlap_len(b["chrom"], b["ref_begin"], b["ref_end"])
        if sp > 0:
            spans[h].append(sp)

    rows = []
    for h in ("MAT", "PAT"):
        covered = sum(mask.overlap_len(c, s, e)
                      for c, ivs in per_chrom[h].items() for s, e in merge_ivs(ivs))
        uncov = max(0, truth_bp[h] - covered)
        e = err[h]
        total = e["mm"] + e["ins"] + e["dl"] + uncov
        rate = total / truth_bp[h] if truth_bp[h] else float("nan")
        rows.append(dict(haplotype=h, truth_bp=truth_bp[h], covered_bp=covered,
                         uncovered_bp=uncov, mismatches=e["mm"], ins_bp=e["ins"],
                         del_bp=e["dl"], total_errors=total, error_rate=rate,
                         QV=phred_clip(rate), n_kept_contigs=e["n"],
                         n_contigs_all=len(qlens[h]), assembly_bp_sum=sum(qlens[h]),
                         kept_aligned_noncensat_bp=sum(spans[h]),
                         longest_contig_bp=max(qlens[h]) if qlens[h] else 0,
                         n50=n50(qlens[h], sum(qlens[h])), l50=l50(qlens[h], sum(qlens[h])),
                         aligned_phased_ng50=n50(spans[h], truth_bp[h]),
                         aligned_phased_lg50=l50(spans[h], truth_bp[h])))

    both_q = qlens["MAT"] + qlens["PAT"]
    both_sp = spans["MAT"] + spans["PAT"]
    cov_sum = sum(r["covered_bp"] for r in rows)
    err_sum = sum(r["total_errors"] for r in rows)
    rate = err_sum / truth_bp["BOTH"] if truth_bp["BOTH"] else float("nan")
    rows.append(dict(haplotype="BOTH", truth_bp=truth_bp["BOTH"], covered_bp=cov_sum,
                     uncovered_bp=max(0, truth_bp["BOTH"] - cov_sum),
                     mismatches=sum(r["mismatches"] for r in rows),
                     ins_bp=sum(r["ins_bp"] for r in rows),
                     del_bp=sum(r["del_bp"] for r in rows),
                     total_errors=err_sum, error_rate=rate, QV=phred_clip(rate),
                     n_kept_contigs=sum(r["n_kept_contigs"] for r in rows),
                     n_contigs_all=len(both_q), assembly_bp_sum=sum(both_q),
                     kept_aligned_noncensat_bp=sum(both_sp),
                     longest_contig_bp=max(both_q) if both_q else 0,
                     n50=n50(both_q, sum(both_q)), l50=l50(both_q, sum(both_q)),
                     aligned_phased_ng50=n50(both_sp, truth_bp["BOTH"]),
                     aligned_phased_lg50=l50(both_sp, truth_bp["BOTH"])))

    cols = (["label"] + list(extra) + ["haplotype", "truth_bp", "covered_bp", "uncovered_bp",
            "mismatches", "ins_bp", "del_bp", "total_errors", "error_rate", "QV",
            "n_kept_contigs", "n_contigs_all", "assembly_bp_sum",
            "kept_aligned_noncensat_bp", "longest_contig_bp", "n50", "l50",
            "aligned_phased_ng50", "aligned_phased_lg50", "paf_present", "n_paf_rows",
            "truth_basis"])
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({"label": args.label, **extra, **r,
                        "paf_present": int(bool(have_paf)), "n_paf_rows": n_rows,
                        "truth_basis": truth_basis})

    b = rows[-1]
    sys.stderr.write(
        f"{args.label}  BOTH  truth={b['truth_bp']/1e6:.2f}Mb  uncov={b['uncovered_bp']/1e6:.2f}Mb  "
        f"mm={b['mismatches']:,}  ins={b['ins_bp']:,}  del={b['del_bp']:,}  "
        f"QV={b['QV']:.2f}  NG50={b['aligned_phased_ng50']/1e6:.2f}Mb\n")


if __name__ == "__main__":
    main()
