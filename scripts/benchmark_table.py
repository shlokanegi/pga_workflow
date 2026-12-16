#!/usr/bin/env python3
"""One call's variant benchmark as a table.

    benchmark_table.py <aardvark summary.tsv> <truvari summary.json> <truvari refine.variant_summary.json> <out.tsv>
                       [name=value ...]

Rows: SNV, INDEL and ALL small from Aardvark's genotype (GT) comparison over all regions; SV raw from truvari
bench and SV refined from truvari refine. Columns: each name=value given (e.g. the read set, the graph and the vg
builds, so tables of several calls can be stacked), then class, TP, FN, FP, precision, recall, F1. TP and FN
count truth variants, FP called ones.
"""
import csv
import json
import sys

AARDVARK = (("SNV", "Snv"), ("INDEL", "JointIndel"), ("ALL small", "ALL"))


def aardvark_rows(path):
    with open(path) as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if r["region_label"] == "ALL" and r["comparison"] == "GT"]
    for name, variant_type in AARDVARK:
        r = next(x for x in rows if x["variant_type"] == variant_type)
        yield name, r["truth_tp"], r["truth_fn"], r["query_fp"], r["metric_precision"], r["metric_recall"], r["metric_f1"]


def truvari_row(name, path):
    with open(path) as f:
        d = json.load(f)
    return name, d["TP-base"], d["FN"], d["FP"], d["precision"], d["recall"], d["f1"]


def main():
    small, bench, refine, out = sys.argv[1:5]
    labels = [a.split("=", 1) for a in sys.argv[5:]]
    rows = list(aardvark_rows(small)) + [truvari_row("SV raw", bench), truvari_row("SV refined", refine)]
    with open(out, "w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([k for k, _ in labels] + ["class", "TP", "FN", "FP", "precision", "recall", "F1"])
        for name, tp, fn, fp, *rates in rows:
            w.writerow([v for _, v in labels] + [name, tp, fn, fp] + [f"{float(x):.4f}" for x in rates])


if __name__ == "__main__":
    main()
