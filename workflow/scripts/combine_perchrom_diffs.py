#!/usr/bin/env python3
"""
Combine the per-chromosome FN/FP diff VCFs (produced by diff_fn_fp_per_chromosome) into one
genome-wide set under benchmarking_per_chrom/combined_diff/, per method-pair.

For each pair (e.g. shasta2_default__vs__hifiasm) and each of the 6 diff categories
(fn|fp x both|first_only|second_only) it bcftools-concats every chromosome's file, sorts, and
writes combined_diff/{region}/{pair}/{category}.vcf.gz. It also writes:
  * diff_summary.tsv          -- per-category record counts summed across chromosomes
  * fp_first_only_clusters.tsv-- the shasta-specific FPs (first_only) grouped into positional
                                 clusters (FPs within --cluster-window bp), largest first, so a
                                 mis-assembled locus that spits out many FPs is obvious.

Usage:
  combine_perchrom_diffs.py --benchmark-dir <benchmarking_per_chrom> [--cluster-window 50000]
"""

import argparse
import glob
import gzip
import os
import re
import subprocess
import sys
from collections import defaultdict

CATEGORIES = [f"{k}.{s}" for k in ("fn", "fp") for s in ("both", "first_only", "second_only")]


def chrom_sort_key(name):
    m = re.match(r"chr(\w+)", name)
    v = m.group(1) if m else name
    return (int(v), "") if v.isdigit() else (99, v)


def sh(cmd):
    subprocess.run(cmd, check=True)


def count_records(vcf_gz):
    if not os.path.exists(vcf_gz):
        return 0
    n = 0
    with gzip.open(vcf_gz, "rt") as fh:
        for line in fh:
            if not line.startswith("#"):
                n += 1
    return n


def read_fp_records(vcf_gz):
    recs = []
    with gzip.open(vcf_gz, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            svt = re.search(r"SVTYPE=([^;]+)", f[7])
            svl = re.search(r"SVLEN=(-?\d+)", f[7])
            recs.append((f[0], int(f[1]), svt.group(1) if svt else ".",
                         int(svl.group(1)) if svl else 0))
    return recs


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--benchmark-dir", required=True, help="benchmarking_per_chrom root")
    ap.add_argument("--out-subdir", default="combined_diff", help="output dir name (default combined_diff)")
    ap.add_argument("--cluster-window", type=int, default=50000,
                    help="FPs within this many bp form one cluster (default 50000)")
    args = ap.parse_args()

    bdir = args.benchmark_dir
    # discover region(s) and pair(s) from the per-chrom tree
    diff_dirs = glob.glob(os.path.join(bdir, "chr*", "truvari", "*", "diffs", "*"))
    regions_pairs = defaultdict(set)   # region -> {pair}
    for d in diff_dirs:
        parts = d.split(os.sep)
        region = parts[-3]
        pair = parts[-1]
        regions_pairs[region].add(pair)

    if not regions_pairs:
        print("No per-chrom diff dirs found.", file=sys.stderr)
        sys.exit(1)

    for region, pairs in regions_pairs.items():
        for pair in sorted(pairs):
            out_dir = os.path.join(bdir, args.out_subdir, region, pair)
            os.makedirs(out_dir, exist_ok=True)
            summary_rows = []
            for cat in CATEGORIES:
                files = glob.glob(os.path.join(bdir, "chr*", "truvari", region, "diffs", pair, f"{cat}.vcf.gz"))
                files = sorted(files, key=lambda p: chrom_sort_key(
                    [x for x in p.split(os.sep) if x.startswith("chr")][0]))
                out_vcf = os.path.join(out_dir, f"{cat}.vcf.gz")
                if not files:
                    continue
                # concat across chroms then sort
                tmp = out_vcf + ".unsorted.bcf"
                sh(["bcftools", "concat", "-Ob", "-o", tmp, *files])
                sh(["bcftools", "sort", "-Oz", "-o", out_vcf, tmp])
                os.remove(tmp)
                sh(["bcftools", "index", "-t", "-f", out_vcf])
                summary_rows.append((cat, count_records(out_vcf)))

            # combined diff_summary.tsv
            with open(os.path.join(out_dir, "diff_summary.tsv"), "w") as fh:
                fh.write("category\tcount\tpair\n")
                for cat, n in summary_rows:
                    fh.write(f"{cat}\t{n}\t{pair}\n")

            # cluster the FIRST-only FPs (the method-A-specific FPs) genome-wide
            fp_first = os.path.join(out_dir, "fp.first_only.vcf.gz")
            if os.path.exists(fp_first):
                recs = read_fp_records(fp_first)
                by_chrom = defaultdict(list)
                for r in recs:
                    by_chrom[r[0]].append(r)
                clusters = []
                for c, rs in by_chrom.items():
                    rs.sort(key=lambda r: r[1])
                    cur = []
                    for r in rs:
                        if cur and r[1] - cur[-1][1] <= args.cluster_window:
                            cur.append(r)
                        else:
                            if cur:
                                clusters.append(cur)
                            cur = [r]
                    if cur:
                        clusters.append(cur)
                clusters.sort(key=len, reverse=True)
                with open(os.path.join(out_dir, "fp_first_only_clusters.tsv"), "w") as fh:
                    fh.write("chrom\tstart\tend\tspan_bp\tn_fp\tn_INS\tn_DEL\tn_other\n")
                    for cl in clusters:
                        t = defaultdict(int)
                        for r in cl:
                            t[r[2]] += 1
                        fh.write(f"{cl[0][0]}\t{cl[0][1]}\t{cl[-1][1]}\t{cl[-1][1]-cl[0][1]}\t"
                                 f"{len(cl)}\t{t.get('INS',0)}\t{t.get('DEL',0)}\t"
                                 f"{sum(v for k,v in t.items() if k not in ('INS','DEL'))}\n")
                print(f"[{region}/{pair}] fp.first_only={len(recs)} in {len(clusters)} clusters "
                      f"(largest={len(clusters[0]) if clusters else 0})", file=sys.stderr)


if __name__ == "__main__":
    main()
