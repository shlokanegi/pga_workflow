#!/usr/bin/env python

import argparse
import csv
import pandas as pd
import matplotlib.pyplot as plt
import sys
import os


def parse_args():
    parser = argparse.ArgumentParser(
        description="Plot sveval SV Benchmarks from prcurve TSV outputs."
    )
    # Input format: /path/to/sveval_out-prcurve.tsv,Label
    parser.add_argument(
        "--inputs",
        nargs="+",
        required=True,
        help="List of inputs in format: /path/to/sveval_out-prcurve.tsv,Label",
    )
    parser.add_argument("--output", required=True, help="Output image filename")
    parser.add_argument(
        "--title",
        default="sveval SV Benchmark Results",
        help="Main title of the plot",
    )
    return parser.parse_args()


def load_sveval_tsv(tsv_path, label):
    """
    Parse an sveval prcurve TSV.
    Extracts the Total row at qual=0 only.
    Returns a dict with label, f1, recall, precision, tp, fp, fn.
    """
    if not os.path.exists(tsv_path):
        print(f"Error: File '{tsv_path}' not found.", file=sys.stderr)
        sys.exit(1)

    try:
        df = pd.read_csv(tsv_path, sep="\t")
    except Exception as e:
        print(f"Error reading '{tsv_path}': {e}", file=sys.stderr)
        sys.exit(1)

    df.columns = df.columns.str.strip()

    required_cols = {"type", "qual", "precision", "recall", "F1", "TP", "FP", "FN", "TP.baseline"}
    missing = required_cols - set(df.columns)
    if missing:
        print(
            f"Error: '{tsv_path}' is missing columns: {missing}. "
            f"Found: {list(df.columns)}",
            file=sys.stderr,
        )
        sys.exit(1)

    # Filter: qual == 0, type == "Total"
    row = df[(df["qual"] == 0) & (df["type"].str.strip() == "Total")]

    if row.empty:
        print(
            f"Warning: No Total row with qual=0 found in '{tsv_path}'. "
            "Values will be 0.",
            file=sys.stderr,
        )
        return {
            "label": label, "f1": 0.0, "recall": 0.0,
            "precision": 0.0, "tp": 0, "fp": 0, "fn": 0,
        }

    row = row.iloc[0]

    def safe_float(val):
        try:
            v = float(val)
            return v if pd.notna(v) else 0.0
        except (ValueError, TypeError):
            return 0.0

    return {
        "label":     label,
        "f1":        safe_float(row["F1"]),
        "recall":    safe_float(row["recall"]),
        "precision": safe_float(row["precision"]),
        "tp":        int(row["TP"])          if pd.notna(row["TP"])          else 0,
        "fp":        int(row["FP"])          if pd.notna(row["FP"])          else 0,
        "fn":        int(row["FN"])          if pd.notna(row["FN"])          else 0,
        "tp_base":   int(row["TP.baseline"]) if pd.notna(row["TP.baseline"]) else 0,
    }


def main():
    args = parse_args()

    # ── Parse inputs ──────────────────────────────────────────────────────────
    results = []
    print("Parsing inputs...")
    for item in args.inputs:
        parts = item.split(",")
        if len(parts) < 2:
            print(
                f"Error: Input '{item}' must be formatted as path.tsv,Label",
                file=sys.stderr,
            )
            continue
        tsv_path = parts[0]
        label = ",".join(parts[1:])
        print(f"  Loading: {label}  ({tsv_path})")
        results.append(load_sveval_tsv(tsv_path, label))

    if not results:
        print("No valid data loaded. Exiting.")
        sys.exit(1)

    # ── Metrics — sveval has no GT concordance column, so 3 panels ───────────
    metrics = [
        ("f1",        "F1-score"),
        ("recall",    "Recall"),
        ("precision", "Precision"),
    ]

    # Exact colours from the reference truvari plot (same order)
    colors = [
        "#1C3F94",  # dark navy
        "#7497C3",  # steel blue
        "#D79051",  # amber
        "#E37D7E",  # salmon pink
        "#2ca02c",  # green
        "#9467bd",  # purple
        "#8c564b",  # brown
    ]

    n_samples = len(results)
    bar_width = 0.8

    # ── Figure — identical proportions to reference plot ─────────────────────
    fig, axes = plt.subplots(1, len(metrics), figsize=(12, 6), sharey=True)
    plt.subplots_adjust(wspace=0.1)

    y_min, y_max = 0.5, 1.0

    # ── Draw bars ─────────────────────────────────────────────────────────────
    for ax_idx, (metric_key, metric_title) in enumerate(metrics):
        ax = axes[ax_idx]

        for i, res in enumerate(results):
            val = res[metric_key]
            color = colors[i % len(colors)]

            ax.bar(i, val, color=color, width=bar_width)

            # Value label on top of bar
            ax.text(
                i, val + 0.015,
                f"{val:.3f}",
                ha="center", va="bottom",
                fontsize=8, fontweight="bold", color="black",
            )

            # TP count rotated inside F1 bar only
            if metric_key == "f1" and val > 0.15:
                ax.text(
                    i, 0.52,
                    f"TP = {res['tp']:,}",
                    ha="center", va="bottom",
                    fontsize=10, color="white",
                    rotation=90, fontweight="bold",
                )

        # Formatting — matches reference exactly
        ax.set_title(metric_title, fontsize=12, fontweight="bold")
        ax.set_ylim(y_min, y_max)
        ax.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
        ax.set_xticks([])
        ax.yaxis.grid(True, linestyle="-", which="major", color="lightgrey", alpha=0.5)
        ax.set_axisbelow(True)

        if ax_idx > 0:
            ax.tick_params(left=False)
            ax.spines["left"].set_visible(False)
        else:
            ax.tick_params(axis="y", labelsize=11)

    # ── Legend ────────────────────────────────────────────────────────────────
    patches = [
        plt.Rectangle((0, 0), 1, 1, color=colors[i % len(colors)])
        for i in range(n_samples)
    ]
    labels = [r["label"] for r in results]

    fig.legend(
        patches, labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.90),
        ncol=min(n_samples, 4),
        frameon=False,
        fontsize=10,
    )

    plt.suptitle(args.title, fontsize=14, fontweight="bold", y=1.00)
    plt.tight_layout(rect=[0, 0, 1, 0.85])
    plt.savefig(args.output, dpi=300, bbox_inches="tight")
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
                "N/A",
                res.get('tp_base', res['tp']),
                res['fp'],
                res['fn'],
            ])
    print(f"TSV summary saved to {tsv_path}")


if __name__ == "__main__":
    main()
