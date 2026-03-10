#!/usr/bin/env python

import argparse
import gzip
import pandas as pd
from collections import defaultdict

def open_vcf(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")

def classify_variant(ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    elif len(ref) < len(alt):
        return "INS"
    elif len(ref) > len(alt):
        return "DEL"
    else:
        return "OTHER"

def classify_gt(gt):
    if gt is None or gt in (".", "./.", ".|."):
        return None
    gt = gt.replace("|", "/")
    a1, a2 = gt.split("/")
    if a1 == "0" and a2 == "0":
        return None
    elif a1 != "0" and a2 != "0":
        return "HOM-ALT"
    else:
        return "HET"

def parse_vcf(vcf, bp_threshold, skip_chrs):
    variants = []
    with open_vcf(vcf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            chrom, pos, vid, ref, alt, qual, flt, info = fields[:8]
            gt = fields[9].split(":")[0] if len(fields) > 9 else None

            if chrom in skip_chrs:
                continue

            var_len = abs(len(ref) - len(alt))
            if var_len >= bp_threshold:
                continue

            vtype = classify_variant(ref, alt)

            variants.append({
                "chrom": chrom,
                "pos": int(pos),
                "id": vid,
                "ref": ref,
                "alt": alt,
                "type": vtype,
                "length": var_len,
                "gt": gt,
                "gt_class": classify_gt(gt),
                "line": line.rstrip()
            })
    return variants

def write_pass_vcf(input_vcf, variants, out_prefix):
    out_vcf = f"{out_prefix}_PASS.vcf"
    headers = []

    with open_vcf(input_vcf) as f:
        for line in f:
            if line.startswith("#"):
                headers.append(line.rstrip())
            else:
                break

    with open(out_vcf, "w") as out:
        for h in headers:
            out.write(h + "\n")
        for v in variants:
            out.write(v["line"] + "\n")

    print(f"PASS VCF written to {out_vcf}")

def write_stats(variants, out_prefix):
    stats = defaultdict(lambda: {"TOTAL": 0, "HET": 0, "HOM-ALT": 0})

    for v in variants:
        stats[v["type"]]["TOTAL"] += 1
        if v["gt_class"]:
            stats[v["type"]][v["gt_class"]] += 1

    rows = []
    for vtype, ct in stats.items():
        rows.append({
            "VARIANT_TYPE": vtype,
            "TOTAL": ct["TOTAL"],
            "HET": ct["HET"],
            "HOM-ALT": ct["HOM-ALT"]
        })

    df = pd.DataFrame(rows).sort_values("VARIANT_TYPE")
    out_tsv = f"{out_prefix}_smallvar_stats.tsv"
    df.to_csv(out_tsv, sep="\t", index=False)
    print(f"Stats TSV written to {out_tsv}")

def main():
    parser = argparse.ArgumentParser(
        description="Postprocess dipcall VCF to extract small variants"
    )
    parser.add_argument("vcf", help="Input dipcall VCF (.vcf or .vcf.gz)")
    parser.add_argument("--out-prefix", required=True, help="Output prefix")
    parser.add_argument(
        "--bp-threshold",
        type=int,
        default=50,
        help="Max variant size to keep (default: 50bp)"
    )
    parser.add_argument(
        "--skip-chrs",
        default="",
        help="Comma-separated chromosomes to skip"
    )

    args = parser.parse_args()
    skip_chrs = set(args.skip_chrs.split(",")) if args.skip_chrs else set()

    print(f"Small variant threshold: < {args.bp_threshold} bp")
    if skip_chrs:
        print(f"Skipping chromosomes: {', '.join(sorted(skip_chrs))}")

    variants = parse_vcf(
        args.vcf,
        args.bp_threshold,
        skip_chrs
    )

    print(f"Retained {len(variants)} small variants")

    pd.DataFrame(variants).drop(columns=["line"]).to_csv(
        f"{args.out_prefix}_all_smallvars.tsv",
        sep="\t",
        index=False
    )

    write_pass_vcf(args.vcf, variants, args.out_prefix)
    write_stats(variants, args.out_prefix)

if __name__ == "__main__":
    main()
