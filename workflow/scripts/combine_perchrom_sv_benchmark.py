#!/usr/bin/env python3
"""
Combine per-chromosome SV benchmarking results across the selected chromosomes into a single
"combined" result per method -- WITHOUT rerunning truvari.

Chromosomes are disjoint genomic regions, so the raw truvari counts are additive: for each
method we sum TP-base / TP-comp / FP / FN across chromosomes and recompute
  precision = TP-comp / (TP-comp + FP)
  recall    = TP-base / (TP-base + FN)
  f1        = 2*precision*recall / (precision + recall)
Counts come from each chromosome's truvari REFINE json (to match the per-chromosome
"bench & refine" plot). Genotype concordance is a fraction, so it is combined as a
TP-comp-weighted average of the per-chromosome bench SUMMARY gt_concordance (truvari does not
expose the raw concordant-call count, so an exact re-derivation isn't possible).

Inputs are the per-chromosome, per-method truvari jsons; chromosome and method are recovered
from each path (.../benchmarking_per_chrom/<chrom>/.../<method>_vs_truth/<file>). The script
writes, per method, a COMBINED refine.variant_summary.json + summary.json (so the same
per-chromosome plot script can render the combined figure) plus a flat combined TSV.

Usage:
  combine_perchrom_sv_benchmark.py --inputs <json> [<json> ...] \
      --methods shasta2_external shasta2_default hifiasm sniffles \
      --out-dir .../benchmarking_per_chrom/combined_chroms \
      --out-tsv .../benchmarking_per_chrom/combined_chroms/combined_sv_summary.tsv
"""

import argparse
import json
import os
import re
import sys
from collections import defaultdict


def method_from_path(path):
    m = re.search(r"/([^/]+)_vs_truth/", path)
    return m.group(1) if m else None


def chrom_from_path(path):
    m = re.search(r"/benchmarking_per_chrom/([^/]+)/", path)
    return m.group(1) if m else None


def is_refine(path):
    return os.path.basename(path) == "refine.variant_summary.json"


def is_summary(path):
    return os.path.basename(path) == "summary.json"


def load_json(path):
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return {}
    try:
        with open(path) as fh:
            return json.load(fh)
    except (json.JSONDecodeError, ValueError):
        return {}


def as_int(value):
    try:
        return int(value or 0)
    except (TypeError, ValueError):
        return 0


def as_float(value):
    try:
        return float(value or 0)
    except (TypeError, ValueError):
        return 0.0


def safe_ratio(num, den):
    return (num / den) if den > 0 else 0.0


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", nargs="+", required=True,
                    help="per-chromosome per-method truvari jsons (refine.variant_summary.json "
                         "and summary.json)")
    ap.add_argument("--methods", nargs="+", required=True,
                    help="method order for the combined outputs (e.g. shasta2_external ...)")
    ap.add_argument("--out-dir", required=True, help="combined output directory")
    ap.add_argument("--out-tsv", required=True, help="combined summary TSV")
    args = ap.parse_args()

    # accumulators per method
    counts = defaultdict(lambda: {"TP-base": 0, "TP-comp": 0, "FP": 0, "FN": 0})  # from refine
    gt_num = defaultdict(float)   # sum(gt_concordance * weight)  from summary
    gt_den = defaultdict(float)   # sum(weight)
    chroms_seen = defaultdict(set)

    for path in args.inputs:
        method = method_from_path(path)
        chrom = chrom_from_path(path)
        if method is None:
            continue
        data = load_json(path)
        if is_refine(path):
            c = counts[method]
            c["TP-base"] += as_int(data.get("TP-base") or data.get("TP"))
            c["TP-comp"] += as_int(data.get("TP-comp") or data.get("TP"))
            c["FP"] += as_int(data.get("FP"))
            c["FN"] += as_int(data.get("FN"))
            chroms_seen[method].add(chrom)
        elif is_summary(path):
            gt = as_float(data.get("gt_concordance"))
            # weight by the bench TP-comp (fallback TP-base, then 1) so bigger chromosomes count more
            weight = as_int(data.get("TP-comp") or data.get("TP") or data.get("TP-base")) or 1
            gt_num[method] += gt * weight
            gt_den[method] += weight

    os.makedirs(args.out_dir, exist_ok=True)
    rows = []
    for method in args.methods:
        c = counts.get(method, {"TP-base": 0, "TP-comp": 0, "FP": 0, "FN": 0})
        precision = safe_ratio(c["TP-comp"], c["TP-comp"] + c["FP"])
        recall = safe_ratio(c["TP-base"], c["TP-base"] + c["FN"])
        f1 = safe_ratio(2 * precision * recall, precision + recall)
        gt_conc = safe_ratio(gt_num.get(method, 0.0), gt_den.get(method, 0.0))
        n_chroms = len(chroms_seen.get(method, set()))

        # combined refine.variant_summary.json (counts + recomputed metrics) for the plot script
        method_dir = os.path.join(args.out_dir, f"{method}_vs_truth")
        os.makedirs(method_dir, exist_ok=True)
        combined_refine = {
            "TP-base": c["TP-base"], "TP-comp": c["TP-comp"], "TP": c["TP-comp"],
            "FP": c["FP"], "FN": c["FN"],
            "precision": precision, "recall": recall, "f1": f1,
            "n_chromosomes": n_chroms,
        }
        with open(os.path.join(method_dir, "refine.variant_summary.json"), "w") as fh:
            json.dump(combined_refine, fh, indent=2)
        # combined summary.json (gt concordance) for the plot script
        with open(os.path.join(method_dir, "summary.json"), "w") as fh:
            json.dump({"gt_concordance": gt_conc, "TP-comp": c["TP-comp"]}, fh, indent=2)

        rows.append((method, n_chroms, c["TP-base"], c["TP-comp"], c["FP"], c["FN"],
                     precision, recall, f1, gt_conc))

    with open(args.out_tsv, "w") as fh:
        fh.write("method\tn_chromosomes\tTP-base\tTP-comp\tFP\tFN\t"
                 "precision\trecall\tf1\tgt_concordance\n")
        for r in rows:
            (method, n_chroms, tpb, tpc, fp, fn, p, rc, f1, gt) = r
            fh.write(f"{method}\t{n_chroms}\t{tpb}\t{tpc}\t{fp}\t{fn}\t"
                     f"{p:.4f}\t{rc:.4f}\t{f1:.4f}\t{gt:.4f}\n")

    print(f"Combined {len(rows)} methods over selected chromosomes -> {args.out_tsv}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
