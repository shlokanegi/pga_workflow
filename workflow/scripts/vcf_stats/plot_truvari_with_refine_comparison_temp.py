#!/usr/bin/env python
"""Plot Truvari refine F1, Recall, Precision per tool, with bars within each
panel sorted descending by value (best on the left). Drops GT accuracy panel.
Colors are stable per tool label across panels."""

import argparse
import csv
import hashlib
import json
import os
import sys

import matplotlib.pyplot as plt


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


def color_for_label(label: str) -> str:
    norm = (label or "").strip()
    if norm in LABEL_COLOR_MAP:
        return LABEL_COLOR_MAP[norm]
    h = hashlib.md5(norm.encode("utf-8")).hexdigest()
    return FALLBACK_PALETTE[int(h[:8], 16) % len(FALLBACK_PALETTE)]


def parse_args():
    p = argparse.ArgumentParser(
        description="Plot Truvari Refine F1/Recall/Precision sorted descending per panel."
    )
    p.add_argument("--inputs", nargs="+", required=True,
                   help="List of inputs in format: refined.json,summary.json,Label")
    p.add_argument("--output", required=True, help="Output image filename")
    p.add_argument("--title", default="Truvari Benchmark Results", help="Main title")
    return p.parse_args()


def load_data(refined_path, summary_path, label):
    stats = {"label": label}
    try:
        with open(refined_path) as f:
            data = json.load(f)
        stats["recall"] = data.get("recall") or 0
        stats["precision"] = data.get("precision") or 0
        stats["f1"] = data.get("f1") or 0
        stats["tp_count"] = int(data.get("TP") or data.get("TP-comp") or 0)
        stats["tp_base"] = int(data.get("TP-base") or data.get("TP") or 0)
        stats["fp"] = int(data.get("FP") or 0)
        stats["fn"] = int(data.get("FN") or 0)
    except FileNotFoundError:
        print(f"Error: refined file {refined_path} not found.", file=sys.stderr)
        sys.exit(1)
    except json.JSONDecodeError:
        print(f"Error: {refined_path} is not valid JSON.", file=sys.stderr)
        sys.exit(1)

    # gt_accuracy still loaded for the TSV (not plotted)
    try:
        with open(summary_path) as f:
            s = json.load(f)
        stats["gt_accuracy"] = s.get("gt_concordance") or 0
    except (FileNotFoundError, json.JSONDecodeError):
        stats["gt_accuracy"] = 0

    return stats


def main():
    args = parse_args()

    results = []
    print("Parsing inputs...")
    for item in args.inputs:
        parts = item.split(",")
        if len(parts) < 3:
            print(f"Skipping malformed input: {item}", file=sys.stderr)
            continue
        refined, summary = parts[0], parts[1]
        label = ",".join(parts[2:])
        print(f"  - Loading: {label}")
        results.append(load_data(refined, summary, label))

    if not results:
        print("No valid data loaded. Exiting.", file=sys.stderr)
        sys.exit(1)

    # Three panels: F1, Recall, Precision.
    metrics = [
        ("f1", "F1-score"),
        ("recall", "Recall"),
        ("precision", "Precision"),
    ]

    fig, axes = plt.subplots(1, 3, figsize=(11, 6), sharey=True)
    plt.subplots_adjust(wspace=0.1)

    y_min = 0.5
    y_max = 1.0

    for ax_idx, (metric_key, metric_title) in enumerate(metrics):
        ax = axes[ax_idx]

        # Sort tools desc by metric for THIS panel; ties broken by label for stability.
        ranked = sorted(
            results,
            key=lambda r: (-r[metric_key], r["label"]),
        )

        bar_width = 0.8
        for i, res in enumerate(ranked):
            val = res[metric_key]
            color = color_for_label(res["label"])
            ax.bar(i, val, color=color, width=bar_width)

            # Value label on top
            ax.text(i, val + 0.015, f"{val:.3f}",
                    ha="center", va="bottom",
                    fontsize=8, fontweight="bold", color="black")

            # TP-count label inside bar (F1 panel only, like the original)
            if metric_key == "f1":
                tp_text = f"TP = {res['tp_count']:,}"
                ax.text(i, 0.52, tp_text,
                        ha="center", va="bottom", fontsize=9, color="white",
                        rotation=90, fontweight="bold")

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

    # Legend: one entry per tool (color stable across panels)
    patches = [plt.Rectangle((0, 0), 1, 1, color=color_for_label(r["label"])) for r in results]
    labels = [r["label"] for r in results]
    fig.legend(patches, labels,
               loc="upper center", bbox_to_anchor=(0.5, 0.95),
               ncol=min(len(results), 4), frameon=False, fontsize=10)

    plt.suptitle(args.title, fontsize=14, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.86])

    plt.savefig(args.output, dpi=300, bbox_inches="tight")
    print(f"Plot saved to {args.output}")

    # TSV summary (unchanged structure)
    tsv_path = os.path.splitext(args.output)[0] + "_summary.tsv"
    with open(tsv_path, "w", newline="") as tf:
        writer = csv.writer(tf, delimiter="\t")
        writer.writerow(["Assembly", "F1", "Precision", "Recall", "GT_Accuracy",
                         "TP-base", "FP", "FN"])
        for res in sorted(results, key=lambda r: -r["f1"]):
            writer.writerow([
                res["label"],
                f"{res['f1']:.4f}",
                f"{res['precision']:.4f}",
                f"{res['recall']:.4f}",
                f"{res['gt_accuracy']:.4f}",
                res["tp_base"], res["fp"], res["fn"],
            ])
    print(f"TSV summary saved to {tsv_path}")


if __name__ == "__main__":
    main()
