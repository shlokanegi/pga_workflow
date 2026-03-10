#!/usr/bin/env python

import argparse
import json
import matplotlib.pyplot as plt
import numpy as np
import sys

def parse_args():
    parser = argparse.ArgumentParser(description="Plot Truvari SV Benchmarks.")
    parser.add_argument("--inputs", nargs='+', required=True, help="List of input files and labels in format: 'summary.json,Label'")
    parser.add_argument("--output", required=True, help="Output image filename")
    parser.add_argument("--title", default="SV concordance benchmark", help="Main title of the plot")
    return parser.parse_args()

def load_data(input_arg):
    try:
        path, label = input_arg.split(',')
    except ValueError:
        print(f"Error: Input '{input_arg}' must be in format 'filename.json,Label'")
        sys.exit(1)
        
    try:
        with open(path, 'r') as f:
            data = json.load(f)
    except FileNotFoundError:
        print(f"Error: File {path} not found.")
        sys.exit(1)
    except json.JSONDecodeError:
        print(f"Error: File {path} is not valid JSON.")
        sys.exit(1)
        
    # FIX: Use (data.get(key) or 0) to handle both missing keys AND null values
    return {
        'label': label,
        'f1': data.get('f1') or 0,
        'recall': data.get('recall') or 0,
        'precision': data.get('precision') or 0,
        'gt_accuracy': data.get('gt_concordance') or 0,
        'tp_count': int(data.get('TP-comp') or 0)
    }

def main():
    args = parse_args()
    
    # 1. Load Data
    results = []
    for inp in args.inputs:
        results.append(load_data(inp))
    
    # --- FORCE SORT ORDER ---
    desired_order = ["Hapdiff (PGA)", "Hapdiff (Hifiasm_noEC)", "Hapdiff (Hifiasm)"]
    order_map = {label: i for i, label in enumerate(desired_order)}
    results.sort(key=lambda x: order_map.get(x['label'].strip(), 999))
    # ------------------------

    metrics = [
        ('f1', 'F1-score'), 
        ('recall', 'Recall'), 
        ('precision', 'Precision'), 
        ('gt_accuracy', 'Genotype accuracy')
    ]
    
    colors = ['#1C3F94', '#7497C3', '#D79051', '#E37D7E', '#2ca02c', '#9467bd', "#8c564b"]
    
    # 2. Setup Plot
    fig, axes = plt.subplots(1, 4, figsize=(10, 6), sharey=True)
    plt.subplots_adjust(wspace=0.1) 
    
    # --- CHANGED: Increase Y-Max for Headroom ---
    y_min = 0.0
    y_max = 1.15  # Increased from 1.0 to 1.15 to give labels space
    # --------------------------------------------

    # 3. Plot Each Metric
    for ax_idx, (metric_key, metric_title) in enumerate(metrics):
        ax = axes[ax_idx]
        
        for i, res in enumerate(results):
            val = res[metric_key]
            
            # Draw Bar
            ax.bar(i, val, color=colors[i % len(colors)], width=0.8)
            
            # Label on TOP (Value)
            ax.text(i, val + 0.015, f"{val:.3f}", 
                    ha='center', va='bottom', fontsize=6, fontweight='bold', color='black')
            
            # Label INSIDE (TP Count) - Only for F1
            if metric_key == 'f1':
                tp_text = f"TP = {res['tp_count']:,}"
                text_y = 0.02 
                ax.text(i, text_y, tp_text, 
                        ha='center', va='bottom', fontsize=10, color='white', rotation=90, fontweight='bold')

        # Formatting
        ax.set_title(metric_title, fontsize=12, fontweight='bold')
        
        # --- CHANGED: Apply limits and fix ticks ---
        ax.set_ylim(y_min, y_max) 
        # Manually set ticks so we don't see an ugly "1.1" or "1.15" on the axis
        ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        # -------------------------------------------
        
        ax.set_xticks([]) 
        
        ax.yaxis.grid(True, linestyle='-', which='major', color='lightgrey', alpha=0.5)
        ax.set_axisbelow(True)
        
        if ax_idx > 0:
            ax.tick_params(left=False)
            ax.spines['left'].set_visible(False)
        else:
            ax.tick_params(axis='y', labelsize=11)

    # 4. Legend and Title
    patches = [plt.Rectangle((0,0),1,1, color=colors[i % len(colors)]) for i in range(len(results))]
    labels = [r['label'] for r in results]
    
    # Position legend just below the title area
    fig.legend(patches, labels, loc='upper center', bbox_to_anchor=(0.5, 0.95), 
               ncol=len(results), frameon=False, fontsize=10)
    
    # Title and Layout
    plt.suptitle(args.title, fontsize=14, fontweight='bold', y=0.98)
    
    plt.tight_layout(rect=[0, 0, 1, 0.90]) 

    plt.savefig(args.output, dpi=300, bbox_inches='tight')
    print(f"Plot saved to {args.output}")

if __name__ == "__main__":
    main()
