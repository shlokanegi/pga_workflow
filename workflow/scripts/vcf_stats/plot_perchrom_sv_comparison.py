#!/usr/bin/env python3
"""
Per-chromosome SV benchmark bar plots for the combine-per-chromosome shasta2 assemblies vs
baselines (one figure per chromosome).

Same 4-panel "bench & refine" layout as the whole-genome comparison: F1-score, Recall,
Precision, and Genotype accuracy side by side, one bar per method, value on top of each bar,
and the supporting raw count printed INSIDE each bar (TP for F1, FN for Recall, FP for
Precision), y-axis from 0.5 to 1.0. Recall/Precision/F1/TP/FN/FP come from each method's
truvari REFINE json; Genotype accuracy comes from its bench SUMMARY json.

Method colors are a fixed, colorblind-safe categorical order (validated palette, worst
adjacent CVD deltaE 9.1), assigned by method identity so colors are stable across chromosomes
and when a method is absent.

Input: one --inputs entry per method, formatted  refine.json,summary.json,Label
Usage:
  plot_perchrom_sv_comparison.py \
      --inputs sh_ext/refine.variant_summary.json,sh_ext/summary.json,"Shasta2_external (PGA)" \
               hifiasm/refine.variant_summary.json,hifiasm/summary.json,"Hifiasm" \
      --output chr21/bench_with_refine_results.png --title "..."
"""

import argparse
import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Fixed method identity -> hex (validated colorblind-safe categorical palette).
# Labels are space-free so they survive shell arg-splitting without quoting.
LABEL_COLOR_MAP = {
    "Shasta2_external": "#2a78d6",  # blue  (PGA / external anchors)
    "Shasta2_default":  "#eb6834",  # orange
    "Hifiasm":          "#1baf7a",  # aqua
    "Sniffles":         "#eda100",  # yellow/gold
    "Shasta0_HapDup":   "#e87ba4",  # magenta
}
FALLBACK_PALETTE = ["#e34948", "#4a3aa7", "#008300", "#e87ba4", "#8c564b", "#17becf"]


def color_for_label(label):
    norm = (label or "").strip()
    if norm in LABEL_COLOR_MAP:
        return LABEL_COLOR_MAP[norm]
    idx = sum(norm.encode("utf-8")) % len(FALLBACK_PALETTE)
    return FALLBACK_PALETTE[idx]


def load_json(path):
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return {}
    try:
        with open(path) as fh:
            return json.load(fh)
    except (json.JSONDecodeError, ValueError):
        return {}


def load_method(refine_path, summary_path, label):
    """Recall/Precision/F1/TP from the refine json; GT concordance from the summary json."""
    refine = load_json(refine_path)
    summary = load_json(summary_path)
    return {
        "label": label,
        "recall": refine.get("recall") or 0,
        "precision": refine.get("precision") or 0,
        "f1": refine.get("f1") or 0,
        "tp_count": int(refine.get("TP") or refine.get("TP-comp") or 0),
        "tp_base": int(refine.get("TP-base") or refine.get("TP") or 0),
        "fp": int(refine.get("FP") or 0),
        "fn": int(refine.get("FN") or 0),
        "gt_accuracy": summary.get("gt_concordance") or 0,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", nargs="+", required=True,
                    help="one per method: refine.json,summary.json,Label")
    ap.add_argument("--output", required=True, help="output PNG")
    ap.add_argument("--title", default="Per-chromosome SV concordance (bench & refine)")
    args = ap.parse_args()

    results = []
    for item in args.inputs:
        parts = item.split(",")
        if len(parts) < 3:
            print(f"Skipping malformed --inputs entry: {item}", file=sys.stderr)
            continue
        refine, summary = parts[0], parts[1]
        label = ",".join(parts[2:])
        results.append(load_method(refine, summary, label))

    if not results:
        print("No valid inputs; nothing to plot.", file=sys.stderr)
        sys.exit(1)

    metrics = [
        ("f1", "F1-score"),
        ("recall", "Recall"),
        ("precision", "Precision"),
        ("gt_accuracy", "Genotype accuracy"),
    ]
    # count printed INSIDE each bar: (label, result-key). F1->TP, Recall->FN, Precision->FP.
    INSIDE_COUNT = {
        "f1": ("TP", "tp_count"),
        "recall": ("FN", "fn"),
        "precision": ("FP", "fp"),
    }

    fig, axes = plt.subplots(1, 4, figsize=(12, 6), sharey=True)
    plt.subplots_adjust(wspace=0.1)
    y_min, y_max = 0.5, 1.0

    for ax_idx, (metric_key, metric_title) in enumerate(metrics):
        ax = axes[ax_idx]
        # order the bars within THIS subplot from highest to lowest value (colors follow the
        # method via the legend, so identity is preserved even though positions differ per panel)
        ordered = sorted(results, key=lambda r: r[metric_key], reverse=True)
        for i, res in enumerate(ordered):
            val = res[metric_key]
            ax.bar(i, val, color=color_for_label(res["label"]), width=0.8, zorder=3)
            ax.text(i, val + 0.008, f"{val:.3f}", ha="center", va="bottom",
                    fontsize=8, fontweight="bold", color="black")
            if metric_key in INSIDE_COUNT:
                tag, reskey = INSIDE_COUNT[metric_key]
                ax.text(i, 0.52, f"{tag} = {res[reskey]:,}", ha="center", va="bottom",
                        fontsize=9, color="white", rotation=90, fontweight="bold")
        ax.set_title(metric_title, fontsize=12, fontweight="bold")
        ax.set_ylim(y_min, y_max)
        ax.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
        ax.set_xticks([])
        ax.yaxis.grid(True, linestyle="-", color="lightgrey", alpha=0.5, zorder=0)
        ax.set_axisbelow(True)
        if ax_idx > 0:
            ax.tick_params(left=False)
            ax.spines["left"].set_visible(False)
        else:
            ax.tick_params(axis="y", labelsize=11)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)

    patches = [plt.Rectangle((0, 0), 1, 1, color=color_for_label(r["label"])) for r in results]
    labels = [r["label"] for r in results]
    fig.legend(patches, labels, loc="upper center", bbox_to_anchor=(0.5, 0.95),
               ncol=min(len(results), 4), frameon=False, fontsize=10)
    plt.suptitle(args.title, fontsize=14, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.90])
    plt.savefig(args.output, dpi=300, bbox_inches="tight")
    print(f"Plot saved to {args.output}", file=sys.stderr)

    # companion TSV next to the PNG
    tsv_path = os.path.splitext(args.output)[0] + "_summary.tsv"
    with open(tsv_path, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["method", "F1", "precision", "recall", "gt_accuracy", "TP-base", "FP", "FN"])
        for res in results:
            writer.writerow([res["label"], f"{res['f1']:.4f}", f"{res['precision']:.4f}",
                             f"{res['recall']:.4f}", f"{res['gt_accuracy']:.4f}",
                             res["tp_base"], res["fp"], res["fn"]])
    print(f"TSV summary saved to {tsv_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
