#!/usr/bin/env python

import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import sys

def parse_args():
    parser = argparse.ArgumentParser(
        description="Compare SV Length Distributions for multiple SV callers."
    )
    parser.add_argument(
        "--inputs", 
        nargs='+', 
        required=True, 
        help="List of input files and labels in format: 'file1.tsv,Label1' 'file2.tsv,Label2' ..."
    )
    parser.add_argument(
        "--out", 
        required=True, 
        help="Output filename for the plot (e.g., comparison_plot.png)"
    )
    parser.add_argument(
        "--min-len", 
        type=int, 
        default=50, 
        help="Minimum SV length to plot (default: 50)"
    )
    parser.add_argument(
        "--max-len", 
        type=int, 
        default=10_000_000, 
        help="Maximum SV length to plot (default: 10Mb)"
    )
    return parser.parse_args()

def load_data(input_arg):
    try:
        path, label = input_arg.split(',')
    except ValueError:
        print(f"Error: Input '{input_arg}' must be in format 'filename.tsv,Label'")
        sys.exit(1)
        
    try:
        df = pd.read_csv(path, sep='\t')
    except FileNotFoundError:
        print(f"Error: File {path} not found.")
        sys.exit(1)
        
    required_cols = {'svtype', 'svlen', 'region'}
    if not required_cols.issubset(df.columns):
        print(f"Error: File {path} missing required columns {required_cols}")
        sys.exit(1)
        
    return df, label

def get_binned_counts(df, bins, sv_type, min_len):
    # Filter for PASS regions and specific SV type
    subset = df[
        (df['region'] == 'PASS') & 
        (df['svtype'] == sv_type) & 
        (df['svlen'] >= min_len)
    ]
    
    # Calculate histogram
    counts, _ = np.histogram(subset['svlen'], bins=bins)
    return counts

def main():
    args = parse_args()
    
    # 1. Define Comparison Datasets
    # Colors for plotting (Tableau 10 style)
    colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b']
    datasets = []
    
    for i, inp in enumerate(args.inputs):
        df, label = load_data(inp)
        datasets.append({
            'label': label,
            'df': df,
            'color': colors[i % len(colors)]
        })
    
    # 2. Define Global Bins (Logarithmic)
    # 100 bins from min_len to max_len
    bins = np.logspace(np.log10(args.min_len), np.log10(args.max_len), 100)
    bin_centers = (bins[:-1] + bins[1:]) / 2
    
    # 3. Setup Plot
    fig, (ax_del, ax_ins) = plt.subplots(1, 2, figsize=(16, 7), sharey=True)
    plt.subplots_adjust(wspace=0.05)
    
    # 4. Plot Comparisons
    for ds in datasets:
        # Deletions
        del_counts = get_binned_counts(ds['df'], bins, "DEL", args.min_len)
        ax_del.plot(bin_centers, del_counts, color=ds['color'], linewidth=2, label=ds['label'], alpha=0.8)
        
        # Insertions
        ins_counts = get_binned_counts(ds['df'], bins, "INS", args.min_len)
        ax_ins.plot(bin_centers, ins_counts, color=ds['color'], linewidth=2, label=ds['label'], alpha=0.8)

    # 5. Styling & Formatting (Replicating the Paper's Look)
    
    # --- Deletions (Left Panel) ---
    ax_del.set_xscale('log')
    ax_del.set_yscale('log')
    ax_del.invert_xaxis() # Mirror effect
    ax_del.set_ylabel("SV Count", fontsize=14, fontweight='bold')
    ax_del.text(0.02, 0.98, "DELETIONS", transform=ax_del.transAxes, 
                fontsize=16, fontweight='bold', va='top', ha='left')
    ax_del.axvline(args.min_len, color='black', linestyle='--', linewidth=1.5)
    ax_del.grid(True, which="major", linestyle='-', linewidth=0.5, alpha=0.5)
    ax_del.grid(True, which="minor", linestyle=':', linewidth=0.5, alpha=0.3)

    # --- Insertions (Right Panel) ---
    ax_ins.set_xscale('log')
    ax_ins.set_yscale('log')
    ax_ins.text(0.98, 0.98, "INSERTIONS", transform=ax_ins.transAxes, 
                fontsize=16, fontweight='bold', va='top', ha='right')
    ax_ins.axvline(args.min_len, color='black', linestyle='--', linewidth=1.5)
    ax_ins.grid(True, which="major", linestyle='-', linewidth=0.5, alpha=0.5)
    ax_ins.grid(True, which="minor", linestyle=':', linewidth=0.5, alpha=0.3)
    
    # Legend (only needed on one side)
    ax_ins.legend(fontsize=12, frameon=False, loc='upper right', bbox_to_anchor=(1, 0.90))

    # --- Common Axis Labels ---
    # Define custom ticks to match the reference image style
    ticks = [50, 200, 1000, 10000, 100000, 1000000]
    labels = ['50bps', '200bps', '1Kb', '10Kb', '100Kb', '1Mb']
    
    for ax in [ax_del, ax_ins]:
        ax.set_xticks(ticks)
        ax.set_xticklabels(labels)
        # Fix limits to ensure ticks are visible
        ax.set_xlim(left=args.min_len, right=args.max_len) 
        if ax == ax_del:
            ax.set_xlim(right=args.min_len, left=args.max_len)

    fig.text(0.5, 0.02, 'SV Length', ha='center', fontsize=14, fontweight='bold')
    
    # Save
    plt.tight_layout(rect=[0, 0.03, 1, 1])
    plt.savefig(args.out, dpi=300, bbox_inches='tight')
    print(f"Comparison plot saved to {args.out}")

if __name__ == "__main__":
    main()
