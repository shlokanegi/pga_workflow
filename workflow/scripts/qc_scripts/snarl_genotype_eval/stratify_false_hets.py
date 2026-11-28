#!/usr/bin/env python3
"""Overlap the isolated false hets with genomic stratification tracks (censat / tandem repeats /
segmental duplications) in HG002 v1.1 haplotype coordinates.

For each track it reports:
  * the share of false-het positions that fall inside it,
  * the share of the haplotype assembly it covers (the background rate),
  * the fold enrichment of the first over the second,
  * the same share for the TRUTH SNP positions, as a second reference -- variation is not uniform
    either, so "FPs are in repeats" is only interesting if FPs are in repeats MORE than real
    variants are.

A NOTE ON CENSAT, WHICH IS NOT A FINDING BUT AN ARTEFACT
--------------------------------------------------------
The benchmark's truth population is non-censat only, while the CALL set is not censat-filtered.
So a call sitting inside censat has no truth variant available to match against and is scored FP
*by construction*, whether or not a real (censat) variant sits under it. Any censat enrichment
below is therefore mostly a property of the scoring setup, not evidence that the caller misbehaves
in satellite DNA. It is quantified here precisely so it can be discounted -- and so the tandem
repeat and segdup numbers can be re-read with censat positions removed, which is the comparison
that actually carries information.

Usage:
  stratify_false_hets.py --false-hets FILE --representation-tsv FILE --fai FILE \\
      --track NAME=MAT_BED,PAT_BED [--track ...] [--stage post] [--out TSV]
"""
import argparse
import bisect
import gzip
import sys
from collections import defaultdict


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def load_bed(path):
    """-> {contig: (starts, ends)} merged, sorted, half-open. Skips browser/track/comment lines."""
    raw = defaultdict(list)
    with opener(path) as fh:
        for line in fh:
            if not line or line[0] == "#" or line.startswith(("track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            try:
                raw[f[0]].append((int(f[1]), int(f[2])))
            except ValueError:
                continue
    out = {}
    for contig, iv in raw.items():
        iv.sort()
        starts, ends = [], []
        cs, ce = iv[0]
        for s, e in iv[1:]:
            if s <= ce:
                ce = max(ce, e)
            else:
                starts.append(cs); ends.append(ce)
                cs, ce = s, e
        starts.append(cs); ends.append(ce)
        out[contig] = (starts, ends)
    return out


def covered_bp(track):
    return sum(e - s for starts, ends in track.values() for s, e in zip(starts, ends))


def inside(track, contig, pos):
    entry = track.get(contig)
    if not entry:
        return False
    starts, ends = entry
    i = bisect.bisect_right(starts, pos) - 1     # last interval starting at or before pos
    return i >= 0 and pos < ends[i]              # merged -> disjoint, only this one can contain it


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--false-hets", required=True)
    ap.add_argument("--representation-tsv", required=True)
    ap.add_argument("--fai", required=True)
    ap.add_argument("--track", action="append", required=True,
                    metavar="NAME=MAT_BED,PAT_BED")
    ap.add_argument("--stage", default="post")
    ap.add_argument("--type", default="SNP")
    ap.add_argument("--out")
    args = ap.parse_args()

    autosomes = {f"chr{i}" for i in range(1, 23)}

    def chrom_of(contig):
        return contig.rsplit("_", 1)[0]

    # ---- assembly size (background denominator) ----
    hap_len = 0
    for line in open(args.fai):
        f = line.split("\t")
        if len(f) < 2 or not f[0].endswith(("_MATERNAL", "_PATERNAL")):
            continue
        if chrom_of(f[0]) in autosomes:
            hap_len += int(f[1])

    # ---- false het positions (all haplotype claims, not just primary: we want POSITIONS) ----
    fp_pos = []
    with open(args.false_hets) as fh:
        hdr = None
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if hdr is None:
                hdr = {n: j for j, n in enumerate(f)}
                continue
            if f[hdr["stage"]] != args.stage:
                continue
            contig = f[hdr["contig"]]
            if chrom_of(contig) not in autosomes:
                continue
            fp_pos.append((f[hdr["source"]], contig,
                           (int(f[hdr["start"]]) + int(f[hdr["end"]])) // 2))
    sys.stderr.write(f"[strat] {len(fp_pos):,} false-het positions (stage={args.stage})\n")

    # ---- truth SNP positions, as the second reference ----
    truth_pos = []
    with open(args.representation_tsv) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        i = {n: j for j, n in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= i["pat_start"] or f[i["type"]] != args.type:
                continue
            for c_contig, c_pos in (("mat_contig", "mat_start"), ("pat_contig", "pat_start")):
                contig, pos = f[i[c_contig]], f[i[c_pos]]
                if not contig or contig == "." or chrom_of(contig) not in autosomes:
                    continue
                try:
                    truth_pos.append((contig, int(pos)))
                except ValueError:
                    continue
    sys.stderr.write(f"[strat] {len(truth_pos):,} truth {args.type} positions (all, incl. censat)\n")

    rows = []
    censat_track = None
    for spec in args.track:
        name, _, paths = spec.partition("=")
        mat_bed, _, pat_bed = paths.partition(",")
        track = load_bed(mat_bed)
        track.update(load_bed(pat_bed))
        track = {c: v for c, v in track.items() if chrom_of(c) in autosomes}
        if name.lower() == "censat":
            censat_track = track

        cov = covered_bp(track)
        bg = cov / hap_len if hap_len else 0.0

        n_fp = sum(1 for (_s, c, p) in fp_pos if inside(track, c, p))
        n_tr = sum(1 for (c, p) in truth_pos if inside(track, c, p))
        f_fp = n_fp / len(fp_pos) if fp_pos else 0.0
        f_tr = n_tr / len(truth_pos) if truth_pos else 0.0
        rows.append(dict(track=name, covered_bp=cov, genome_frac=bg,
                         fp_in=n_fp, fp_frac=f_fp, fp_fold=(f_fp / bg) if bg else 0.0,
                         truth_in=n_tr, truth_frac=f_tr, truth_fold=(f_tr / bg) if bg else 0.0,
                         fp_vs_truth=(f_fp / f_tr) if f_tr else 0.0))
        sys.stderr.write(f"[strat]   {name}: genome {100*bg:.2f}%  FP {100*f_fp:.2f}% "
                         f"({(f_fp/bg) if bg else 0:.1f}x)  truth {100*f_tr:.2f}%\n")

    # ---- the informative version: drop censat positions, then re-measure ----
    extra = []
    if censat_track is not None:
        fp_nc = [(s, c, p) for (s, c, p) in fp_pos if not inside(censat_track, c, p)]
        tr_nc = [(c, p) for (c, p) in truth_pos if not inside(censat_track, c, p)]
        sys.stderr.write(f"[strat] censat removed -> {len(fp_nc):,} FP, {len(tr_nc):,} truth\n")
        for spec in args.track:
            name, _, paths = spec.partition("=")
            if name.lower() == "censat":
                continue
            mat_bed, _, pat_bed = paths.partition(",")
            track = load_bed(mat_bed)
            track.update(load_bed(pat_bed))
            track = {c: v for c, v in track.items() if chrom_of(c) in autosomes}
            # background also has to exclude censat bp to stay comparable
            cov = sum(e - s for c, (ss, ee) in track.items() for s, e in zip(ss, ee)
                      if not inside(censat_track, c, (s + e) // 2))
            bg = cov / hap_len if hap_len else 0.0
            n_fp = sum(1 for (_s, c, p) in fp_nc if inside(track, c, p))
            n_tr = sum(1 for (c, p) in tr_nc if inside(track, c, p))
            f_fp = n_fp / len(fp_nc) if fp_nc else 0.0
            f_tr = n_tr / len(tr_nc) if tr_nc else 0.0
            extra.append(dict(track=name + " (censat removed)", covered_bp=cov, genome_frac=bg,
                              fp_in=n_fp, fp_frac=f_fp, fp_fold=(f_fp / bg) if bg else 0.0,
                              truth_in=n_tr, truth_frac=f_tr, truth_fold=(f_tr / bg) if bg else 0.0,
                              fp_vs_truth=(f_fp / f_tr) if f_tr else 0.0))
            sys.stderr.write(f"[strat]   {name} (censat removed): genome {100*bg:.2f}%  "
                             f"FP {100*f_fp:.2f}% ({(f_fp/bg) if bg else 0:.1f}x)  "
                             f"truth {100*f_tr:.2f}%\n")

    cols = ["track", "covered_bp", "genome_frac", "fp_in", "fp_frac", "fp_fold",
            "truth_in", "truth_frac", "truth_fold", "fp_vs_truth"]
    out = open(args.out, "w") if args.out else sys.stdout
    out.write(f"# False-het stratification overlap, stage={args.stage}, type={args.type}\n")
    out.write("# fp_frac  = share of false-het POSITIONS (one per haplotype claim) inside the track\n")
    out.write("# truth_frac = same for all truth positions, incl. censat -- the second reference,\n")
    out.write("#   because variation itself is not uniform; fp_vs_truth is fp_frac / truth_frac.\n")
    out.write("# fp_fold  = fp_frac / genome_frac (enrichment over the assembly background)\n")
    out.write("# CENSAT IS AN ARTEFACT, NOT A RESULT: truth is non-censat only while calls are not\n")
    out.write("#   censat-filtered, so any call in censat is FP by construction. The rows marked\n")
    out.write("#   '(censat removed)' are the ones that carry information.\n")
    out.write("\t".join(cols) + "\n")
    for r in rows + extra:
        out.write("\t".join(
            f"{r[c]:.4f}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
    if args.out:
        out.close()
        sys.stderr.write(f"[strat] wrote {args.out}\n")


if __name__ == "__main__":
    main()
