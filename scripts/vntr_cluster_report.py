#!/usr/bin/env python3
"""Genome-wide VNTR anchor clusters of one anchor set, ranked by evidence of misplaced anchors, on CHM13 and HG002.

    vntr_cluster_report.py --run-dir results/<run> --set <anchor set> --vcf-dir <vgcall_dir>/<set>/chroms \
        --out-dir results/<run>/vntr_clusters --source "<one line on the call the anchors came from>"

Reads, per chromosome, what vntr_pruning_dev wrote for the set's interiorH10A20 VNTR pruning (rules vntr_detect and
vntr_droplist): <set>_vntrInteriorH10A20/vntr/clusters.tsv (stages 1-3) and prune_interiorH10A20/prune_candidates_L1.tsv
and prune_clusters_L1.tsv (stage 7), plus the set's raw anchor_meta.tsv and its chromosome VCF (anchor zygosity).
Only clusters of class `vntr` (stutter AND self-match) are reported. Writes into --out-dir:

  vntr_clusters.chm13v2.<chroms>.bed            every VNTR cluster on CHM13 v2.0, position-sorted
  vntr_clusters.hg002v1.1.<chroms>.bed          the same lifted to HG002 v1.1 MAT/PAT (both ends lifted separately with
                                                the CHM13v2.0_to_hg002v1.1 chains; an end in a chain gap is moved outward
                                                10 bp..5 kb until it lifts; pad_bp records how far)
  *.ranked.bed (CHM13 and HG002)                ranked by misplacement evidence, with tier, hom/het anchor counts
  vntr_clusters.chm13v2.<chroms>.{tierA,ranked.tierA}.bed   tier A only
  *.tiers.igv.bed (CHM13 and HG002)             BED9 coloured by tier for IGV

Ranking. Per cluster, from stage 7's per-anchor counts (each anchor's read placements measured from the nearer flanking
anchor, grouped by anchor, flank side and haplotype, misplaced when > max(10 bp, 4x background noise) from the group
median): counted per SITE, keeping one pin per site and slot (the two pins of one allele carry the same reads) and adding
the slots (different reads). A site is evaluated with >= 5 placements. misplaced_frac = misplaced / evaluated placements.
evidence: strong >= 3 sites and >= 30 placements; moderate >= 2 and >= 15; weak >= 1 site; none.
tier: A misplaced_frac >= 0.25 with strong evidence; B >= 0.10 with strong/moderate; C any other misplacement;
D none, with strong/moderate evidence; low_evidence otherwise.
"""
import argparse
import collections
import csv
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from het_anchor_bed import vcf_het, meta_slots, zygosity  # noqa: E402

# From the environment: CrossMap, the CHM13v2.0 -> HG002 v1.1 liftover chains ('{}' = MATERNAL / PATERNAL),
# and the CHM13 v2.0 .fai.
CROSSMAP = os.environ.get("CROSSMAP", "CrossMap")
CHAINS = os.environ.get("VNTR_CHAINS", "")
CHM13_FAI = os.environ.get("CHM13_FAI", "")
PADS = [0, 10, 50, 100, 250, 500, 1000, 2500, 5000]
TIER_RANK = {"A": 0, "B": 1, "C": 2, "D": 3, "low_evidence": 4}
TIER_RGB = {"A": "178,24,43", "B": "244,109,67", "C": "230,171,2", "D": "69,117,180", "low_evidence": "150,150,150"}
PLAIN_COLS = ["chrom", "start", "end", "name", "span_bp", "n_anchors", "n_snarls", "max_stutter", "median_stutter",
              "frac_selfmatch", "strata_class", "long_ge1kb", "median_read_span"]
RANK_LEAD = ["tier", "repeat_len_reads_bp", "GIAB_strata_class", "n_anchors", "n_snarls", "n_hom_anchors", "n_het_anchors",
             "n_unknown_zyg_anchors", "misplaced_frac", "evidence", "n_sites_eval", "n_eval_placements",
             "n_misplaced_placements", "n_sites_misplaced_ge25pct", "max_stutter", "median_stutter", "frac_selfmatch",
             "long_ge1kb"]
RANK_NOTE = (
    "# Ranking: each anchor's read placements are measured from the nearer stable flanking anchor and grouped by anchor,\n"
    "# flank side and haplotype (groups >= 3 reads); a placement is misplaced when it is more than max(10 bp, 4x background\n"
    "# noise) from its group's median (vntr_pruning_dev stage 7). Counted per SITE: one pin per site and slot (the two pins of\n"
    "# one allele carry the same reads), slots added. A site is evaluated with >= 5 placements; misplaced_frac = misplaced /\n"
    "# evaluated placements. evidence: strong >= 3 sites and >= 30 placements; moderate >= 2 and >= 15; weak >= 1 site; none.\n"
    "# tier: A misplaced_frac >= 0.25 with strong evidence; B >= 0.10 with strong/moderate; C any other misplacement (incl.\n"
    "# high fractions on weak evidence); D no misplacement with strong/moderate evidence; low_evidence otherwise.\n"
    "# repeat_len_reads_bp = median distance in reads between the two flanking anchors ('.' when a flank is missing);\n"
    "# GIAB_strata_class = GIAB CHM13 stratification class; n_hom/het/unknown_zyg_anchors = member anchors whose site is\n"
    "# homozygous / heterozygous (VCF genotype; for nested sites without a record: both slots = het, slot 0 only = hom) /\n"
    "# unknown (slot 1 only, no record).\n")


def chrom_key(c):
    base = c.split("_")[0][3:]
    num = {"X": 23, "Y": 24, "M": 25}.get(base)
    return (num if num is not None else int(base), c)


def write(path, header, rows):
    with open(path, "w") as fh:
        fh.write(header)
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


def collect(a):
    """Per VNTR cluster: the plain row, site-level misplacement counts and hom/het/unknown member anchors."""
    plain, stats, zyg = [], {}, {}
    for chrom in a.chroms:
        d = f"{a.run_dir}/{chrom}/{a.set}_vntr{a.vntr_mode[0].upper()}{a.vntr_mode[1:]}/vntr"
        pr = f"{d}/prune_{a.vntr_mode}"
        prune = {r["cluster"]: r for r in csv.DictReader(open(f"{pr}/prune_clusters_L1.tsv"), delimiter="\t")}
        per = collections.defaultdict(dict)
        for r in csv.DictReader(open(f"{pr}/prune_candidates_L1.tsv"), delimiter="\t"):
            site, rest = r["name"].split("@s", 1)
            slot = rest.split("@", 1)[0]
            ev, mis = int(r["n_eval"]), int(r["n_misplaced"])
            if ev > per[r["cluster"]].get((site, slot), (0, 0))[0]:
                per[r["cluster"]][(site, slot)] = (ev, mis)
        meta = f"{a.run_dir}/{chrom}/{a.set}/anchors/raw/anchors.anchor_meta.tsv"
        het, slots = vcf_het(f"{a.vcf_dir}/{chrom}.vcf"), meta_slots(meta)
        with open(meta) as fh:
            fh.readline()
            site_of = [line.split("\t", 3)[2] for line in fh]
        for r in csv.DictReader(open(f"{d}/clusters.tsv"), delimiter="\t"):
            if r["class"] != "vntr":
                continue
            name = f"{chrom}_cl{r['cluster']}"
            p = prune.get(r["cluster"], {})
            plain.append([r["chrom"], int(r["start"]), int(r["end"]), name, r["span_bp"], r["n_anchors"], r["n_snarls"],
                          r["max_stutter"], r["median_stutter"], r["frac_selfmatch"], r["strata_class"],
                          p.get("long", "."), p.get("median_read_span", ".")])
            sites = collections.defaultdict(lambda: [0, 0])
            for (site, slot), (ev, mis) in per.get(r["cluster"], {}).items():
                sites[site][0] += ev
                sites[site][1] += mis
            good = [s for s in sites.values() if s[0] >= 5]
            stats[name] = (len(good), sum(s[0] for s in good), sum(s[1] for s in good),
                           sum(1 for s in good if s[1] / s[0] >= 0.25))
            c = collections.Counter(zygosity(site_of[int(m)], het, slots) for m in r["members"].split(","))
            zyg[name] = (c["hom"], c["het"], c["unknown"])
        print(f"{chrom}: {sum(1 for x in plain if x[0] == chrom):,} VNTR clusters", file=sys.stderr)
    plain.sort(key=lambda x: (chrom_key(x[0]), x[1]))
    return plain, stats, zyg


def lift(plain, tmp):
    """Each cluster's ends lifted to HG002 MAT and PAT; rows [chrom, start, end, name, span, pad, chm13 chrom/start/end] + rest."""
    if not CHAINS or not CHM13_FAI:
        sys.exit("set VNTR_CHAINS (CHM13v2.0 -> HG002 v1.1 chains, '{}' = MATERNAL / PATERNAL) and CHM13_FAI")
    L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(CHM13_FAI)}
    with open(f"{tmp}.ends.bed", "w") as fh:
        for i, r in enumerate(plain):
            s, e = r[1], r[2]
            for p in PADS:
                if s - p >= 0:
                    fh.write(f"{r[0]}\t{s - p}\t{s - p + 1}\t{i}:s:{p}\t0\t+\n")
                if e - 1 + p < L[r[0]]:
                    fh.write(f"{r[0]}\t{e - 1 + p}\t{e + p}\t{i}:e:{p}\t0\t+\n")
    out, stats = [], collections.Counter()
    for hap in ("PATERNAL", "MATERNAL"):
        subprocess.run([CROSSMAP, "bed", CHAINS.format(hap), f"{tmp}.ends.bed", f"{tmp}.{hap}.bed"], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        pos = {}
        for l in open(f"{tmp}.{hap}.bed"):
            f = l.rstrip("\n").split("\t")
            pos[f[3]] = (f[0], int(f[1]), f[5])
        for i, r in enumerate(plain):
            best = None
            for ps in PADS:
                a_ = pos.get(f"{i}:s:{ps}")
                if not a_:
                    continue
                for pe in PADS:
                    b_ = pos.get(f"{i}:e:{pe}")
                    if b_ and a_[0] == b_[0] and a_[2] == b_[2] and (best is None or ps + pe < best[0]):
                        best = (ps + pe, ps, pe, a_, b_)
            if best is None:
                stats[f"{hap} not lifted"] += 1
                continue
            _, ps, pe, a_, b_ = best
            s, e = sorted((a_[1], b_[1]))
            e += 1
            if e - s > 10 * (r[2] - r[1] + ps + pe) + 10000:
                stats[f"{hap} not lifted (span > 10x)"] += 1
                continue
            stats[f"{hap} lifted" + ("" if ps + pe == 0 else " with padding")] += 1
            out.append([a_[0], s, e, r[3], e - s, f"{ps},{pe}", r[0], r[1], r[2]] + r[4:])
    for f in (f"{tmp}.ends.bed", f"{tmp}.PATERNAL.bed", f"{tmp}.MATERNAL.bed", f"{tmp}.PATERNAL.bed.unmap",
              f"{tmp}.MATERNAL.bed.unmap"):
        if os.path.exists(f):
            os.remove(f)
    out.sort(key=lambda x: (chrom_key(x[0]), x[1]))
    for k, v in sorted(stats.items()):
        print(f"  {k}: {v:,}", file=sys.stderr)
    return out


def tier_of(st):
    ns, npl, nmis, _ = st
    frac = nmis / npl if npl else None
    ev = "strong" if ns >= 3 and npl >= 30 else "moderate" if ns >= 2 and npl >= 15 else "weak" if ns >= 1 else "none"
    if frac is not None and frac >= 0.25 and ev == "strong":
        t = "A"
    elif frac is not None and frac >= 0.10 and ev in ("strong", "moderate"):
        t = "B"
    elif frac is not None and frac > 0:
        t = "C"
    elif frac == 0 and ev in ("strong", "moderate"):
        t = "D"
    else:
        t = "low_evidence"
    return frac, ev, t


def ranked(rows, cols, stats, zyg, span_col, tail):
    """rows (with header cols) -> ranked rows in the RANK layout, most misplaced first."""
    ci = {c: k for k, c in enumerate(cols)}
    out = []
    for r in rows:
        g = lambda c: r[ci[c]]
        st = stats.get(g("name"), (0, 0, 0, 0))
        frac, ev, t = tier_of(st)
        hom, het_, unk = zyg[g("name")]
        rl = str(g("median_read_span"))
        vals = {"tier": t, "repeat_len_reads_bp": "." if rl in ("0", ".") else rl, "GIAB_strata_class": g("strata_class"),
                "n_hom_anchors": hom, "n_het_anchors": het_, "n_unknown_zyg_anchors": unk,
                "misplaced_frac": "." if frac is None else f"{frac:.3f}", "evidence": ev, "n_sites_eval": st[0],
                "n_eval_placements": st[1], "n_misplaced_placements": st[2], "n_sites_misplaced_ge25pct": st[3]}
        row = [g("chrom"), g("start"), g("end"), g("name"), g(span_col)]
        row += [vals[c] if c in vals else g(c) for c in RANK_LEAD] + [g(c) for c in tail]
        # the fraction as printed, so equal printed fractions are ordered by the number of placements
        key = (TIER_RANK[t], -round(frac or 0, 3), -st[1], -float(g("max_stutter")), -int(g("n_anchors")), g("name"),
               g("chrom"))
        out.append((key, row))
    out.sort(key=lambda x: x[0])
    return [r for _, r in out]


def igv(rows, path, track, desc):
    """BED9 coloured by tier from ranked rows (columns 0-4 then RANK_LEAD), position-sorted."""
    ci = {c: 5 + k for k, c in enumerate(RANK_LEAD)}
    with open(path, "w") as fh:
        fh.write(f'track name="{track}" description="{desc}" itemRgb="On"\n')
        for f in sorted(rows, key=lambda x: (chrom_key(x[0]), int(x[1]))):
            t, mf = f[ci["tier"]], f[ci["misplaced_frac"]]
            name = f"{f[3]}|{t}|misp={mf}|{f[ci['evidence']]}|{f[ci['GIAB_strata_class']]}"
            score = 0 if mf == "." else int(round(float(mf) * 1000))
            fh.write("\t".join(map(str, [f[0], f[1], f[2], name, score, ".", f[1], f[2], TIER_RGB[t]])) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--set", required=True, help="the unpruned anchor set (its pruned copy is <set>_vntr<Mode>)")
    ap.add_argument("--vntr-mode", default="interiorH10A20")
    ap.add_argument("--vcf-dir", required=True, help="the set's per-chromosome VCFs, <chrom>.vcf")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--source", required=True, help="one line describing the call the anchors came from")
    ap.add_argument("--chroms", nargs="+", default=[f"chr{i}" for i in range(1, 23)])
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    tag = f"{a.chroms[0]}-{a.chroms[-1][3:]}" if len(a.chroms) > 1 else a.chroms[0]
    P = lambda s: os.path.join(a.out_dir, f"vntr_clusters.{s}")

    plain, stats, zyg = collect(a)
    src = f"# Anchors: {a.source}\n"
    write(P(f"chm13v2.{tag}.bed"),
          "# VNTR anchor clusters on CHM13 v2.0 (0-based, half-open), detected BEFORE any pruning by vntr_pruning_dev\n"
          "# stages 1-3 (03_score_cluster.py). class 'vntr' = clusters of read-adjacent anchors whose spacing stutters\n"
          "# between reads beyond the background AND whose flanking k-mers self-match locally (selfmatch_only and\n"
          "# stutter_only clusters left out). long_ge1kb: 1 if max(median read span between flanks, CHM13 span) >= 1 kb,\n"
          "# the clusters interior pruning drops; median_read_span 0 = not measurable (a flank missing).\n"
          + src + "#" + "\t".join(PLAIN_COLS) + "\n", plain)

    lifted = lift(plain, os.path.join(a.out_dir, ".tmp_lift"))
    hg_cols = ["chrom", "start", "end", "name", "hg002_span_bp", "pad_bp", "chm13_chrom", "chm13_start", "chm13_end",
               "chm13_span_bp"] + PLAIN_COLS[5:]
    write(P(f"hg002v1.1.{tag}.bed"),
          f"# The VNTR anchor clusters of vntr_clusters.chm13v2.{tag}.bed lifted to HG002 v1.1 (chrN_MATERNAL /\n"
          "# chrN_PATERNAL), 0-based half-open. Each cluster's first and last CHM13 base is lifted separately with the\n"
          "# CHM13v2.0_to_hg002v1.1.{PATERNAL,MATERNAL} chains (CrossMap), so the HG002 span includes any expansion of the\n"
          "# repeat in HG002. An end in a chain gap is moved outward (10 bp ... 5 kb) until it lifts; pad_bp gives the CHM13\n"
          "# bp added at the start and end (0,0 = exact). A cluster appears once per haplotype. Not lifted: no padding up to\n"
          "# 5 kb lands both ends on one contig and strand, or HG002 span > 10x CHM13 + 10 kb.\n"
          + src + "#" + "\t".join(hg_cols) + "\n", lifted)

    rk_chm = ranked(plain, PLAIN_COLS, stats, zyg, "span_bp", [])
    head_chm = (f"# vntr_clusters.chm13v2.{tag}.bed ranked by evidence that the cluster's anchors are misplaced (most first).\n"
                + src + RANK_NOTE + "#" + "\t".join(["chrom", "start", "end", "name", "span_bp"] + RANK_LEAD) + "\n")
    write(P(f"chm13v2.{tag}.ranked.bed"), head_chm, rk_chm)
    tail = ["pad_bp", "chm13_chrom", "chm13_start", "chm13_end", "chm13_span_bp"]
    rk_hg = ranked(lifted, hg_cols, stats, zyg, "hg002_span_bp", tail)
    write(P(f"hg002v1.1.{tag}.ranked.bed"),
          f"# vntr_clusters.hg002v1.1.{tag}.bed ranked as vntr_clusters.chm13v2.{tag}.ranked.bed (per cluster, so both\n"
          "# haplotype rows of a cluster carry the same values and sit together).\n" + src + RANK_NOTE
          + "#" + "\t".join(["chrom", "start", "end", "name", "hg002_span_bp"] + RANK_LEAD + tail) + "\n", rk_hg)

    ti = 5 + RANK_LEAD.index("tier")
    tA = [r for r in rk_chm if r[ti] == "A"]
    names = {r[3] for r in tA}
    first = f"# Tier A only (see vntr_clusters.chm13v2.{tag}.ranked.bed): {len(tA)} of {len(rk_chm):,} clusters.\n"
    write(P(f"chm13v2.{tag}.ranked.tierA.bed"), first + head_chm, tA)
    write(P(f"chm13v2.{tag}.tierA.bed"), first + "# Sorted by position; ranked.tierA.bed has them most-misplaced first.\n"
          + src + "#" + "\t".join(PLAIN_COLS) + "\n", [r for r in plain if r[3] in names])

    desc = "VNTR clusters by tier: A red, B orange, C gold, D blue, low_evidence grey"
    igv(rk_chm, P(f"chm13v2.{tag}.tiers.igv.bed"), "vntr_clusters_chm13_tiers", desc)
    igv(rk_hg, P(f"hg002v1.1.{tag}.tiers.igv.bed"), "vntr_clusters_hg002_tiers", desc)

    c = collections.Counter(r[ti] for r in rk_chm)
    print(f"{len(plain):,} VNTR clusters ({sum(int(r[4]) for r in plain) / 1e6:.2f} Mb of CHM13); tiers: "
          + ", ".join(f"{t} {c[t]:,}" for t in TIER_RANK) + f"; HG002 rows {len(lifted):,}", file=sys.stderr)


if __name__ == "__main__":
    main()
