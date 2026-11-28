#!/usr/bin/env python3
"""
Aggregate per-chromosome truvari `summary.json` files into one TSV.

Each input path looks like:
  .../benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/R_.../{method}_vs_truth/summary.json
so the chromosome and method are recovered from the path. Emits one row per (chromosome,
method) with the core truvari metrics.

Usage:
  aggregate_truvari_perchrom.py --out per_chrom_sv_summary.tsv summary1.json summary2.json ...
"""

import argparse
import json
import os
import re
import sys

# truvari summary.json keys we surface (defensive: not all versions emit every key)
FIELDS = ["TP-base", "TP-comp", "FP", "FN", "precision", "recall", "f1", "gt_concordance"]


def chrom_and_method_from_path(path):
    """Recover (chromosome, method) from the standard per-chrom benchmarking path."""
    chrom = "NA"
    method = "NA"
    m = re.search(r"/benchmarking_per_chrom/([^/]+)/", path)
    if m:
        chrom = m.group(1)
    m = re.search(r"/([^/]+)_vs_truth/summary\.json$", path)
    if m:
        method = m.group(1)
    return chrom, method


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="output TSV")
    ap.add_argument("summaries", nargs="+", help="truvari summary.json files")
    args = ap.parse_args()

    rows = []
    for path in args.summaries:
        chrom, method = chrom_and_method_from_path(path)
        data = {}
        if os.path.exists(path) and os.path.getsize(path) > 0:
            try:
                with open(path) as fh:
                    data = json.load(fh)
            except (json.JSONDecodeError, ValueError):
                data = {}
        values = [data.get(k, "NA") for k in FIELDS]
        rows.append([chrom, method] + values)

    # sort by chromosome (natural-ish) then method
    def chrom_key(row):
        c = row[0].replace("chr", "")
        return (0, int(c)) if c.isdigit() else (1, row[0])
    rows.sort(key=lambda r: (chrom_key(r), r[1]))

    with open(args.out, "w") as fh:
        fh.write("chromosome\tmethod\t" + "\t".join(FIELDS) + "\n")
        for row in rows:
            fh.write("\t".join(str(x) for x in row) + "\n")

    print(f"wrote {len(rows)} rows to {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
