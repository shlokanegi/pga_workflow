#!/usr/bin/env python

import argparse
import csv
import hashlib
import json
import os
import matplotlib.pyplot as plt
import sys

# Stable color mapping: colors are chosen by label, not by input order.
# This prevents colors from shifting when plotting a subset.
LABEL_COLOR_MAP = {
    "Hapdiff (PGA)": "#1C3F94",
    "Hapdiff (Hifiasm_noEC)": "#7497C3",
    "Hapdiff (Hifiasm)": "#D79051",
    "Hapdiff (Hifiasm_HiC)": "#E37D7E",
    "Hapdiff (PGA_gfase)": "#2ca02c",
    "Hapdiff (Shasta0_HapDup)": "#8c564b",
    "Sniffles": "#9467bd",
    "CuteSV": "#17becf",
}

FALLBACK_PALETTE = [
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
    "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
]


def _normalized_label(label: str) -> str:
    return (label or "").strip()


def color_for_label(label: str) -> str:
    norm = _normalized_label(label)
    if norm in LABEL_COLOR_MAP:
        return LABEL_COLOR_MAP[norm]
    # Deterministic fallback based on label hash
    h = hashlib.md5(norm.encode("utf-8")).hexdigest()
    idx = int(h[:8], 16) % len(FALLBACK_PALETTE)
    return FALLBACK_PALETTE[idx]

def parse_args():
    parser = argparse.ArgumentParser(description="Plot Truvari SV Benchmarks from Refined/Summary triplets.")
    
    # Input format: refined.json,summary.json,Label
    parser.add_argument("--inputs", nargs='+', required=True, 
                        help="List of inputs in format: refined.json,summary.json,Label")
    
    parser.add_argument("--output", required=True, help="Output image filename")
    parser.add_argument("--title", default="Truvari Benchmark Results", help="Main title of the plot")
    return parser.parse_args()

def load_data(refined_path, summary_path, label):
    """
    Parses Truvari JSONs to extract stats.
    - refined.json: Recall, Precision, F1, TP count
    - summary.json: Genotype Concordance
    """
    stats = {'label': label}
    
    # 1. Load Refined Metrics
    try:
        with open(refined_path, 'r') as f:
            data = json.load(f)
            stats['recall'] = data.get('recall') or 0
            stats['precision'] = data.get('precision') or 0
            stats['f1'] = data.get('f1') or 0
            # Truvari refined.json usually uses 'TP', but sometimes 'TP-base'/'TP-comp'.
            # We check 'TP' first as requested.
            stats['tp_count'] = int(data.get('TP') or data.get('TP-comp') or 0)
            stats['tp_base'] = int(data.get('TP-base') or data.get('TP') or 0)
            stats['fp'] = int(data.get('FP') or 0)
            stats['fn'] = int(data.get('FN') or 0)
    except FileNotFoundError:
        print(f"Error: Refined file {refined_path} not found.", file=sys.stderr)
        sys.exit(1)
    except json.JSONDecodeError:
        print(f"Error: File {refined_path} is not valid JSON.", file=sys.stderr)
        sys.exit(1)

    # 2. Load Summary Metrics (GT Concordance)
    try:
        with open(summary_path, 'r') as f:
            s_data = json.load(f)
            stats['gt_accuracy'] = s_data.get('gt_concordance') or 0
    except FileNotFoundError:
        print(f"Warning: Summary file {summary_path} not found. GT Concordance set to 0.", file=sys.stderr)
        stats['gt_accuracy'] = 0
    except json.JSONDecodeError:
        print(f"Error: File {summary_path} is not valid JSON.", file=sys.stderr)
        stats['gt_accuracy'] = 0

    return stats

def main():
    args = parse_args()
    
    # 1. Parse Inputs and Load Data
    results = []
    print("Parsing inputs...")
    for item in args.inputs:
        # Split by comma
        parts = item.split(',')
        if len(parts) < 3:
            print(f"Error: Input '{item}' is not formatted as refined.json,summary.json,Label")
            continue
            
        refined = parts[0]
        summary = parts[1]
        # Handle cases where Label might contain commas
        label = ",".join(parts[2:])
        
        print(f"  - Loading: {label}")
        results.append(load_data(refined, summary, label))
    
    if not results:
        print("No valid data loaded. Exiting.")
        sys.exit(1)

    # 2. Define Metrics and Colors
    # Order matches your previous script: F1, Recall, Precision, GT Accuracy
    metrics = [
        ('f1', 'F1-score'), 
        ('recall', 'Recall'), 
        ('precision', 'Precision'), 
        ('gt_accuracy', 'Genotype accuracy')
    ]
    
    # 3. Setup Plot
    fig, axes = plt.subplots(1, 4, figsize=(12, 6), sharey=True)
    plt.subplots_adjust(wspace=0.1) 
    
    y_min = 0.5
    y_max = 1.0  # Headroom for labels
    
    # 4. Plot Each Metric
    for ax_idx, (metric_key, metric_title) in enumerate(metrics):
        ax = axes[ax_idx]
        
        # Determine bar width based on number of items to prevent overcrowding
        bar_width = 0.8
        
        for i, res in enumerate(results):
            val = res[metric_key]
            current_color = color_for_label(res["label"])
            
            # Draw Bar
            rects = ax.bar(i, val, color=current_color, width=bar_width)
            
            # Label on TOP (Value)
            ax.text(i, val + 0.015, f"{val:.3f}", 
                    ha='center', va='bottom', fontsize=8, fontweight='bold', color='black')
            
            # Label INSIDE (TP Count) - Only for F1 column
            if metric_key == 'f1':
                tp_text = f"TP = {res['tp_count']:,}"
                # Add text at the bottom of the bar
                # We use a white color and rotation for visibility
                ax.text(i, 0.52, tp_text,
                        ha='center', va='bottom', fontsize=9, color='white',
                        rotation=90, fontweight='bold')

        # Formatting
        ax.set_title(metric_title, fontsize=12, fontweight='bold')
        ax.set_ylim(y_min, y_max)
        
        # Clean Y-axis ticks
        ax.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
        
        # Hide X ticks
        ax.set_xticks([]) 
        
        # Grid lines behind bars
        ax.yaxis.grid(True, linestyle='-', which='major', color='lightgrey', alpha=0.5)
        ax.set_axisbelow(True)
        
        # Remove left spine for all except the first plot
        if ax_idx > 0:
            ax.tick_params(left=False)
            ax.spines['left'].set_visible(False)
        else:
            ax.tick_params(axis='y', labelsize=11)

    # 5. Legend and Title
    # Create proxy artists for legend
    patches = [plt.Rectangle((0, 0), 1, 1, color=color_for_label(r["label"])) for r in results]
    labels = [r['label'] for r in results]
    
    # Legend position
    fig.legend(patches, labels, loc='upper center', bbox_to_anchor=(0.5, 0.95), 
               ncol=min(len(results), 4), frameon=False, fontsize=10)
    
    # Main Title
    plt.suptitle(args.title, fontsize=14, fontweight='bold', y=0.98)
    
    # Tight layout with rect to leave space for title/legend
    plt.tight_layout(rect=[0, 0, 1, 0.90]) 

    # Save plot
    plt.savefig(args.output, dpi=300, bbox_inches='tight')
    print(f"Plot saved to {args.output}")

    # Save TSV summary
    tsv_path = os.path.splitext(args.output)[0] + '_summary.tsv'
    with open(tsv_path, 'w', newline='') as tsvfile:
        writer = csv.writer(tsvfile, delimiter='\t')
        writer.writerow(['Assembly', 'F1', 'Precision', 'Recall', 'GT_Accuracy', 'TP-base', 'FP', 'FN'])
        for res in results:
            writer.writerow([
                res['label'],
                f"{res['f1']:.4f}",
                f"{res['precision']:.4f}",
                f"{res['recall']:.4f}",
                f"{res['gt_accuracy']:.4f}",
                res['tp_base'],
                res['fp'],
                res['fn'],
            ])
    print(f"TSV summary saved to {tsv_path}")

if __name__ == "__main__":
    main()
