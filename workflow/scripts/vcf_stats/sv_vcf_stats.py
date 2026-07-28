#!/usr/bin/env python

import argparse
import os
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from collections import defaultdict

class BedRegions:
    def __init__(self, bed_file, censat_flank=0):
        self.regions = defaultdict(list)
        self.enabled = False
        if bed_file is None:
            return
        try:
            with open(bed_file) as f:
                for line in f:
                    line = line.strip()
                    if line.startswith("#") or not line:
                        continue
                    fields = line.split()
                    if len(fields) < 3:
                        continue
                    chrom, start, end = fields[0], fields[1], fields[2]
                    try:
                        start, end = int(start), int(end)
                        # add flanks to the regions
                        start -= censat_flank
                        end += censat_flank
                        self.regions[chrom].append((start, end))
                    except ValueError:
                        continue
            self.enabled = True
            print(f"Loaded {sum(len(v) for v in self.regions.values())} regions from {bed_file}")
        except FileNotFoundError:
            print(f"Warning: BED file {bed_file} not found. Proceeding without cenSat filtering.")

    def overlaps(self, chrom, sv_start, sv_end):
        if not self.enabled or chrom not in self.regions:
            return False
        for start, end in self.regions[chrom]:
            if sv_end > start and sv_start < end:
                return True
        return False

def parse_vcf(vcf_file):
    open_func = open
    if vcf_file.endswith(".gz"):
        import gzip
        open_func = gzip.open
    with open_func(vcf_file, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            chrom, pos, id_, ref, alt, qual, filter_, info = fields[:8]
            svtype = ""
            svlen = None
            info_dict = {}
            if ";" in info:
                for x in info.split(";"):
                    if "=" in x:
                        k, v = x.split("=", 1)
                        info_dict[k] = v
                    else:
                        info_dict[x] = True
            if "SVTYPE" in info_dict:
                svtype = info_dict["SVTYPE"]
            if "SVLEN" in info_dict:
                try:
                    val = info_dict["SVLEN"].split(",")[0]
                    svlen = abs(int(val))
                except:
                    pass
            if svlen is None:
                svlen = abs(len(ref) - len(alt))
            if not svtype:
                if len(ref) > len(alt):
                    svtype = "DEL"
                elif len(alt) > len(ref):
                    svtype = "INS"
                else:
                    svtype = "BND"
            gt = None
            if len(fields) >= 10:
                gt = fields[9].split(":")[0]
            yield {
                "chrom": chrom,
                "pos": int(pos),
                "id": id_,
                "ref": ref,
                "alt": alt,
                "svtype": svtype,
                "svlen": svlen,
                "gt": gt,
                "line": line.strip()
            }

def classify_gt(gt):
    if gt is None or gt in (".", "./.", ".|."):
        return None
    alleles = gt.replace("|","/").split("/")
    if len(alleles) != 2:
        return None
    a1, a2 = alleles
    if a1 == "0" and a2 == "0":
        return None
    elif a1 != "0" and a2 != "0":
        return "HOM-ALT"
    else:
        return "HET"

def determine_region(sv, censat, censat_flank, skip_chrs, min_sv_len, disable_genotype_filter=False):
    """
    Determine if variant should be filtered.
    Returns "PASS" if variant passes all filters, otherwise returns reason(s) for filtering.
    """
    reasons = []
    
    # 1. Check Genotype (Must not be 0/0 or ./.), unless explicitly disabled
    if not disable_genotype_filter:
        gt_class = classify_gt(sv['gt'])
        if gt_class is None:
            reasons.append("LowQualGT")

    # 2. Check SV Length (Must be >= min_sv_len)
    if sv['svlen'] < min_sv_len and sv['svtype'] != "BND":
        reasons.append("ShortSV")

    # 3. Check if chromosome should be skipped
    # Logic: Skip if exact match OR if it starts with "skip_chr" + "_"
    # This ensures skipping 'chrX' also skips 'chrX_KI...' but skipping 'chr1' doesn't skip 'chr10'
    if skip_chrs:
        is_skipped = False
        if sv['chrom'] in skip_chrs:
            is_skipped = True
        else:
            for s in skip_chrs:
                if sv['chrom'].startswith(f"{s}_"):
                    is_skipped = True
                    break
        
        if is_skipped:
            reasons.append("SkippedChr")
    
    # 4. Check cenSat overlap only if censat filtering is enabled
    if censat and censat.enabled:
        sv_end = sv['pos'] + (sv['svlen'] if sv['svlen'] else 1)
        if censat.overlaps(sv['chrom'], sv['pos'], sv_end):
            reasons.append("CenSat")
    
    if not reasons:
        return "PASS"
    return ";".join(reasons)

def unphase_genotype_line(line):
    """
    Parses a VCF line, modifies the GT field to be unphased and sorted (e.g. 1|0 -> 0/1),
    and returns the reconstructed line.
    """
    fields = line.split("\t")
    if len(fields) < 10:
        return line # No sample column
    
    sample_col = fields[9]
    format_parts = sample_col.split(":")
    
    # GT is typically the first field
    gt = format_parts[0]
    
    # Unphase and sort alleles
    if "|" in gt or "/" in gt:
        alleles = gt.replace("|", "/").split("/")
        alleles.sort()
        new_gt = "/".join(alleles)
        format_parts[0] = new_gt
    
    fields[9] = ":".join(format_parts)
    return "\t".join(fields)

def write_stats_tsv(svs, out_prefix):
    categories = ["ALL", "PASS"]
    counts = {cat: defaultdict(lambda: {"HET": 0, "HOM-ALT": 0, "TOTAL": 0}) for cat in categories}
    for sv in svs:
        svtype = sv['svtype']
        gt_class = classify_gt(sv.get("gt"))
        counts["ALL"][svtype]["TOTAL"] += 1
        if gt_class:
            counts["ALL"][svtype][gt_class] += 1
        if sv['region'] == "PASS":
            counts["PASS"][svtype]["TOTAL"] += 1
            if gt_class:
                counts["PASS"][svtype][gt_class] += 1
    rows = []
    for cat in categories:
        for svtype, ct in counts[cat].items():
            row = {
                "Category": cat,
                "SVTYPE": svtype,
                "HET": ct["HET"],
                "HOM-ALT": ct["HOM-ALT"],
                "TOTAL": ct["TOTAL"]
            }
            rows.append(row)
    df = pd.DataFrame(rows)
    df = df.sort_values(["Category", "SVTYPE"])
    df.to_csv(f"{out_prefix}_sv_stats.tsv", sep="\t", index=False)
    print(f"SV stats saved to {out_prefix}_sv_stats.tsv")

def write_pass_vcf(input_vcf, svs, out_prefix):
    """Write uncompressed VCF containing only PASS variants with unphased genotypes"""
    out_vcf = f"{out_prefix}_PASS.vcf"
    header_lines = []
    open_func = open
    if input_vcf.endswith(".gz"):
        import gzip
        open_func = gzip.open
    with open_func(input_vcf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                header_lines.append(line.strip())
            else:
                break
    with open(out_vcf, "w") as fout:
        for h in header_lines:
            fout.write(h + "\n")
        for sv in svs:
            if sv["region"] == "PASS":
                # Unphase the genotype before writing
                new_line = unphase_genotype_line(sv["line"])
                fout.write(new_line + "\n")
    print(f"PASSed VCF saved to {out_vcf} (Genotypes unphased)")

def plot_sv_lengths_mirror(all_svs, out_prefix, min_sv_len):
    pass_svs = [sv for sv in all_svs if sv['region'] == "PASS"]
    # Log scale requires positive lower bound
    plot_min_len = max(1, min_sv_len)
    if not pass_svs:
        print("No PASS variants found. Skipping plot.")
        return

    # use provided threshold
    max_sv_len = 10_000_000
    
    dels = [sv['svlen'] for sv in pass_svs if sv['svtype'] == "DEL" and sv['svlen'] >= min_sv_len]
    ins = [sv['svlen'] for sv in pass_svs if sv['svtype'] == "INS" and sv['svlen'] >= min_sv_len]
    
    if not dels and not ins:
        print(f"No insertions or deletions >= {min_sv_len}bp found in PASS set. Skipping plot.")
        return

    bins = np.logspace(np.log10(plot_min_len), np.log10(max_sv_len), 100)
    bin_centers = (bins[:-1] + bins[1:]) / 2
    del_counts, _ = np.histogram(dels, bins=bins)
    ins_counts, _ = np.histogram(ins, bins=bins)
    
    fig, (ax_del, ax_ins) = plt.subplots(1, 2, figsize=(14, 6), sharey=True)
    plt.subplots_adjust(wspace=0.05)
    
    # Deletions (Left)
    ax_del.plot(bin_centers, del_counts, color='#4E79A7', linewidth=2)
    ax_del.set_xscale('log'); ax_del.set_yscale('log'); ax_del.invert_xaxis()
    ax_del.text(0.05, 0.95, "DELETIONS", transform=ax_del.transAxes, fontsize=14, fontweight='bold', va='top', ha='left')
    ax_del.set_ylabel("SV Count", fontsize=12, fontweight='bold')
    ax_del.grid(True, which="major", linestyle='-', linewidth=0.5, alpha=0.5)
    ax_del.grid(True, which="minor", linestyle=':', linewidth=0.5, alpha=0.3)
    ax_del.axvline(plot_min_len, color='black', linestyle='--', linewidth=1.5)
    
    # Insertions (Right)
    ax_ins.plot(bin_centers, ins_counts, color='#4E79A7', linewidth=2)
    ax_ins.set_xscale('log'); ax_ins.set_yscale('log')
    ax_ins.text(0.95, 0.95, "INSERTIONS", transform=ax_ins.transAxes, fontsize=14, fontweight='bold', va='top', ha='right')
    ax_ins.grid(True, which="major", linestyle='-', linewidth=0.5, alpha=0.5)
    ax_ins.grid(True, which="minor", linestyle=':', linewidth=0.5, alpha=0.3)
    ax_ins.axvline(plot_min_len, color='black', linestyle='--', linewidth=1.5)
    
    ticks = [50, 200, 1000, 10000, 100000, 1000000]; labels = ['50bps', '200bps', '1Kb', '10Kb', '100Kb', '1Mb']
    for ax in [ax_del, ax_ins]:
        ax.set_xticks(ticks); ax.set_xticklabels(labels); ax.set_xlim(left=plot_min_len, right=max_sv_len)
        if ax == ax_del: ax.set_xlim(right=plot_min_len, left=max_sv_len)
    
    fig.text(0.5, 0.02, 'SV Length', ha='center', fontsize=14, fontweight='bold')
    fig.legend(handles=[plt.Line2D([], [], color='#4E79A7', linewidth=2)], labels=['PASS SVs'], loc='lower center', bbox_to_anchor=(0.5, -0.05), frameon=False, ncol=1)
    
    plt.tight_layout(rect=[0, 0.03, 1, 1])
    out_file = f"{out_prefix}_sv_lengths_mirror.png"
    plt.savefig(out_file, dpi=300, bbox_inches='tight')
    print(f"Plot saved to {out_file}")
    plt.close()

def main(vcf_file, out_prefix, censat_bed, censat_flank, skip_chrs, min_sv_len, disable_genotype_filter):
    # Parse skip chromosomes
    skip_chrs_set = set(skip_chrs.split(",")) if skip_chrs else set()
    
    # Initialize cenSat regions (will be disabled if bed_file is None)
    censat = BedRegions(censat_bed, censat_flank)
    
    # Print filtering configuration
    print("\n=== Filtering Configuration ===")
    print(f"Min SV Length: {min_sv_len}bp")
    if disable_genotype_filter:
        print("Genotype Filter: DISABLED")
    else:
        print("Genotype Filter: Remove 0/0 and ./.")
    print(f"Genotype Format: Converting phased (|) to unphased sorted (/)")
    if skip_chrs_set:
        print(f"Skipping chromosomes: {', '.join(sorted(skip_chrs_set))} (and related contigs e.g. chrX_*)")
    else:
        print("No chromosomes will be skipped")
    
    if censat.enabled:
        print(f"CenSat filtering: ENABLED")
    else:
        print("CenSat filtering: DISABLED")
    print("=" * 31 + "\n")

    print("Parsing VCF...")
    all_svs = []
    for sv in parse_vcf(vcf_file):
        sv['region'] = determine_region(
            sv,
            censat,
            censat_flank,
            skip_chrs_set,
            min_sv_len,
            disable_genotype_filter=disable_genotype_filter,
        )
        all_svs.append(sv)
    print(f"Parsed {len(all_svs)} SVs.")
    
    # Count filtered variants
    pass_count = sum(1 for sv in all_svs if sv['region'] == "PASS")
    filtered_count = len(all_svs) - pass_count
    print(f"PASS variants: {pass_count}")
    print(f"Filtered variants: {filtered_count}")

    df = pd.DataFrame(all_svs)
    df.to_csv(f"{out_prefix}_all_svs.tsv", sep="\t", index=False)
    print(f"Saved SV details to {out_prefix}_all_svs.tsv")

    write_stats_tsv(all_svs, out_prefix)
    write_pass_vcf(vcf_file, all_svs, out_prefix)

    print("Generating plot...")
    plot_sv_lengths_mirror(all_svs, out_prefix, min_sv_len)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="SV VCF stats with filtering and genotype unphasing",
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("vcf", help="Input VCF file (can be gzipped)")
    parser.add_argument("--out-prefix", required=True, help="Output prefix")
    parser.add_argument("--censat-bed", default=None, help="BED file of cenSat regions (optional)")
    parser.add_argument("--censat-flank", type=int, default=0, help="Flank size to add to cenSat regions (optional)")
    parser.add_argument("--skip-chrs", default=None, help="Comma-separated chromosomes to skip (optional)")
    parser.add_argument("--min-sv-len", type=int, default=0, help="Minimum SV length to keep (default: 0bp, no filtering)")
    parser.add_argument("--disable-genotype-filter", action="store_true", help="Disable genotype filtering (keep 0/0 and ./. calls)")
    args = parser.parse_args()
    main(
        args.vcf,
        args.out_prefix,
        args.censat_bed,
        args.censat_flank,
        args.skip_chrs,
        args.min_sv_len,
        args.disable_genotype_filter,
    )
