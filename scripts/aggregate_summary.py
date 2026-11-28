#!/usr/bin/env python3
"""Join every configuration's BOTH-row metrics with its hom/het anchor funnel into one table.

Two things are deliberately kept in one row:

  * assembly outcome   -- QV, uncovered_bp, mismatches, phased NG50, contig counts
  * anchor funnel      -- hom/het SITES surviving each filter stage

because the recurring question in this project is not "which config scored best" but "did that
config score worse because it threw away het anchors". Those two halves have to be readable side
by side or that question needs a manual join every time.

The funnel is per (rbh_mode, qual, mac) -- it is shared across shasta2 parameter sets, since
shasta2 params cannot change which anchors were handed to it -- so its columns repeat across the
rows that share those three axes. That is intentional, not a join bug.
"""

import argparse
import csv
import os
import sys


def read_both_row(path):
    """The BOTH-haplotype row of a paf_metrics.py TSV (MAT/PAT/BOTH are three rows)."""
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("haplotype") == "BOTH":
                return row
    return None


def read_funnel(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return rows[0] if rows else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metrics", nargs="+", required=True)
    ap.add_argument("--funnels", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    # funnel key = (chrom, anchor_set, rbh, qual, mac), recovered from the path:
    #   results/<run>/<chrom>/<aset>/funnel/<rbh>__<qual>__mac<mac>.tsv
    funnels = {}
    for p in a.funnels:
        aset_dir = os.path.dirname(os.path.dirname(p))
        aset = os.path.basename(aset_dir)
        chrom = os.path.basename(os.path.dirname(aset_dir))
        rbh, qual, mactag = os.path.basename(p)[: -len(".tsv")].split("__")
        row = read_funnel(p)
        if row:
            funnels[(chrom, aset, rbh, qual, mactag)] = row

    metric_cols = ["QV", "uncovered_bp", "covered_bp", "mismatches", "ins_bp", "del_bp",
                   "total_errors", "aligned_phased_ng50", "n_kept_contigs", "n_contigs_all",
                   "longest_contig_bp", "n50", "truth_bp", "n_paf_rows"]
    axis_cols = ["chrom", "anchor_set", "vg_commit", "rbh_mode", "qual", "mac", "shasta2", "polish"]

    out_rows, funnel_cols = [], []
    for p in sorted(a.metrics):
        m = read_both_row(p)
        if m is None:
            sys.stderr.write(f"WARN: no BOTH row in {p}; skipping\n")
            continue
        rec = {c: m.get(c, "") for c in axis_cols + metric_cols}
        f = funnels.get((m.get("chrom"), m.get("anchor_set"), m.get("rbh_mode"), m.get("qual"),
                         f"mac{m.get('mac')}"))
        if f:
            for k, v in f.items():
                if k in ("label",):
                    continue
                col = f"funnel_{k}"
                rec[col] = v
                if col not in funnel_cols:
                    funnel_cols.append(col)
        out_rows.append(rec)

    cols = axis_cols + metric_cols + funnel_cols
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in out_rows:
            w.writerow(r)

    print(f"wrote {a.out}: {len(out_rows)} configurations, {len(cols)} columns")
    if out_rows:
        hdr = ["chrom", "anchor_set", "vg_commit", "rbh_mode", "qual", "mac", "shasta2", "polish",
               "QV", "uncovered_bp", "mismatches", "aligned_phased_ng50"]
        widths = [max(len(h), max((len(str(r.get(h, ""))) for r in out_rows), default=0))
                  for h in hdr]
        print("  " + "  ".join(h.ljust(w) for h, w in zip(hdr, widths)))
        for r in sorted(out_rows, key=lambda r: -float(r.get("QV") or 0)):
            print("  " + "  ".join(str(r.get(h, "")).ljust(w) for h, w in zip(hdr, widths)))


if __name__ == "__main__":
    main()
