#!/usr/bin/env python3
"""
Collapse the per-haplotype placement results into ONE per-variant table telling, for every
ground-truth MAT-vs-PAT variant, whether it is represented by a leaf snarl in the graph AND
whether each haplotype's allele is actually present in the graph (matches a known snarl allele).

A truth variant is one row in hg002_MATvsPAT.variants.tsv (both MAT and PAT coords). It is placed
twice -- via the MAT assembly path and via the PAT assembly path. Here we join those views:

  assessable          : whether this variant could be evaluated AT ALL -- see below
  represented_by_snarl : yes if the variant falls in a leaf snarl on MAT and/or PAT (site is a snarl)
  allele_representation : which parental alleles are present in the graph AT that snarl --
      both_alleles      -> MAT allele AND PAT allele both match a known graph allele (allele_idx>=0)
      mat_allele_only   -> only MAT's allele is a known graph allele (PAT novel or not traversed)
      pat_allele_only   -> only PAT's allele is a known graph allele
      novel_only        -> site is a snarl but neither hap's allele matches a known graph allele
      no_snarl          -> variant is in no leaf snarl

`allele_idx = -1` means the haplotype traversed the snarl's boundaries but along a walk that is not
any graph allele (i.e. that parental allele is absent from every graph haplotype).

ASSESSABILITY -- why `no_snarl` alone is not enough
---------------------------------------------------
`place_variants_in_snarls.py` can only judge a variant whose assembly position is actually covered
by an aligned segment (mapq >= --min-mapq, and inside the aligned walk rather than an unaligned
end). Variants failing that test are written to `<hap>.outofchunk.tsv` -- the method never looked
at them.

Without joining those files back in, such a variant silently lands in `no_snarl`, i.e. it is scored
as "the graph does not represent this variant" when the truth is "we could not check". That
inflates FN and blames the graph for an alignment gap. So:

  assessable       : yes if the variant was in-region on at least one haplotype (it had a chance)
  assessable_haps  : which haplotypes could see it -- MAT, PAT, "MAT,PAT", or "none"

A variant with `assessable = no` was in-region on NEITHER haplotype and should be excluded from any
recall denominator (and reported separately, so the exclusion stays visible). Note that a variant
blind on one hap but visible on the other is still `assessable = yes` -- it could have been placed
via the other haplotype, so it is a genuine miss if it was not.

Input: the placement `*.associated.tsv` (cols: 13 truth, hap, snarl_id, allele_idx, allele_interior,
claim_start, claim_end) and, optionally, the `*.outofchunk.tsv` (13 truth cols + hap).
Output: one row per truth variant with the fields above + per-hap allele.
"""
import argparse
import sys
from collections import defaultdict

N_TRUTH = 13
C_SNARL, C_AIDX, C_AINT = 14, 15, 16


def read_associated(path):
    """key(13-col truth row) -> {snarl_id: (allele_idx, allele_interior)}."""
    rep = defaultdict(dict)
    if not path:
        return rep
    with open(path) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= C_AINT:
                continue
            key = "\t".join(f[:N_TRUTH])
            d = rep[key]
            if f[C_SNARL] not in d:
                d[f[C_SNARL]] = (f[C_AIDX], f[C_AINT])
    return rep


def read_outofchunk(path):
    """Keys (13-col truth row) the placement could NOT assess on this haplotype.

    Empty set when no path is given, which makes every variant look assessable -- the
    backward-compatible behaviour, and why the orchestrator always passes these files.
    """
    keys = set()
    if not path:
        return keys
    with open(path) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < N_TRUTH:
                continue
            keys.add("\t".join(f[:N_TRUTH]))
    return keys


def known(ai):
    try:
        return int(ai) >= 0
    except (TypeError, ValueError):
        return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--mat-associated", required=True)
    ap.add_argument("--pat-associated", required=True)
    ap.add_argument("--mat-outofchunk", help="MAT.outofchunk.tsv -- variants no aligned segment "
                                             "covered on MAT. Omit and everything is treated as "
                                             "assessable (old behaviour).")
    ap.add_argument("--pat-outofchunk", help="PAT.outofchunk.tsv (see --mat-outofchunk)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--autosomes-only", action="store_true")
    args = ap.parse_args()

    mat = read_associated(args.mat_associated)
    pat = read_associated(args.pat_associated)
    sys.stderr.write(f"[combine] variants with a MAT snarl: {len(mat)}  PAT snarl: {len(pat)}\n")

    blind = {"MAT": read_outofchunk(args.mat_outofchunk),
             "PAT": read_outofchunk(args.pat_outofchunk)}
    if not (args.mat_outofchunk and args.pat_outofchunk):
        sys.stderr.write("[combine] WARNING: outofchunk file(s) not supplied -- every variant will "
                         "be marked assessable=yes, so alignment gaps will be scored as graph "
                         "misses downstream.\n")
    else:
        sys.stderr.write(f"[combine] not assessable on MAT: {len(blind['MAT'])}  "
                         f"PAT: {len(blind['PAT'])}\n")

    autosomes = {f"chr{i}" for i in range(1, 23)}
    rep_counts = defaultdict(lambda: [0, 0])          # type -> [represented, not]
    allele_counts = defaultdict(lambda: defaultdict(int))  # type -> allele_representation -> n
    n_unassessable = defaultdict(int)                 # type -> n (in-region on NEITHER hap)
    n = 0
    with open(args.truth) as fh, open(args.out, "w") as out:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        ci, ti = idx.get("chrom", 0), idx.get("type", 1)
        out.write("\t".join(header + [
            "represented_by_snarl", "haps_represented", "allele_representation", "snarl_id",
            "mat_allele_idx", "mat_allele_interior", "pat_allele_idx", "pat_allele_interior",
            "assessable", "assessable_haps"]) + "\n")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < N_TRUTH:
                continue
            if args.autosomes_only and f[ci] not in autosomes:
                continue
            key = "\t".join(f[:N_TRUTH])
            mset = mat.get(key, {})
            pset = pat.get(key, {})
            n += 1

            haps = []
            if mset:
                haps.append("MAT")
            if pset:
                haps.append("PAT")
            represented = "yes" if haps else "no"

            shared = set(mset) & set(pset)
            if shared:
                s = sorted(shared)[0]
                snarl = s
                m_ai, m_int = mset[s]
                p_ai, p_int = pset[s]
            else:
                m_s = sorted(mset)[0] if mset else None
                p_s = sorted(pset)[0] if pset else None
                snarl = "|".join(x for x in (m_s, p_s) if x) or "."
                m_ai, m_int = mset[m_s] if m_s else (".", ".")
                p_ai, p_int = pset[p_s] if p_s else (".", ".")

            mk = bool(mset) and known(m_ai)
            pk = bool(pset) and known(p_ai)
            if mk and pk:
                allele_rep = "both_alleles"
            elif mk:
                allele_rep = "mat_allele_only"
            elif pk:
                allele_rep = "pat_allele_only"
            elif mset or pset:
                allele_rep = "novel_only"
            else:
                allele_rep = "no_snarl"

            # Assessability is independent of representation: it asks whether an aligned segment
            # covered this position at all, not whether a snarl was found there.
            seen_haps = [h for h in ("MAT", "PAT") if key not in blind[h]]
            assessable = "yes" if seen_haps else "no"

            out.write("\t".join(f + [represented, ",".join(haps) if haps else ".",
                                     allele_rep, snarl,
                                     m_ai if mset else ".", m_int if mset else ".",
                                     p_ai if pset else ".", p_int if pset else ".",
                                     assessable, ",".join(seen_haps) if seen_haps else "none"])
                      + "\n")
            rep_counts[f[ti]][0 if haps else 1] += 1
            allele_counts[f[ti]][allele_rep] += 1
            if assessable == "no":
                n_unassessable[f[ti]] += 1

    # brief breakdown to stderr (all variants; censat split is done downstream)
    sys.stderr.write(f"[combine] wrote {n} variants -> {args.out}\n")
    states = ["both_alleles", "mat_allele_only", "pat_allele_only", "novel_only", "no_snarl"]
    tot = defaultdict(int)
    for t in sorted(allele_counts):
        parts = " ".join(f"{st}={allele_counts[t][st]}" for st in states)
        sys.stderr.write(f"[combine]   {t}: {parts}\n")
        for st in states:
            tot[st] += allele_counts[t][st]
    sys.stderr.write("[combine]   ALL: " + " ".join(f"{st}={tot[st]}" for st in states) + "\n")
    if n_unassessable:
        parts = " ".join(f"{t}={n_unassessable[t]}" for t in sorted(n_unassessable))
        sys.stderr.write(f"[combine]   NOT ASSESSABLE (no aligned segment on either hap): {parts} "
                         f"| total={sum(n_unassessable.values())}\n")


if __name__ == "__main__":
    main()
