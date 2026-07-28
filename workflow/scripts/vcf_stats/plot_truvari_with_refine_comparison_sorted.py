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
    # Short-form aliases used in some runs
    "PGA": "#1C3F94",
    # "Hifiasm": "#D79051",
    "Hifiasm_with_error_correction": "#D79051",
    "Hifiasm_without_error_correction": "#7497C3",
    "Shasta_HapDup": "#8c564b",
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

    # Three panels: F1, Recall, Precision. Per-panel y-axis ranges + 0.01 tick spacing.
    metrics = [
        ("f1",        "F1-score",  0.80, 0.88, 0.02),
        ("recall",    "Recall",    0.70, 0.86, 0.02),
        ("precision", "Precision", 0.90, 0.98, 0.02),
    ]

    # sharey=False because each panel now has its own y-axis range.
    fig, axes = plt.subplots(1, 3, figsize=(8, 4.5), sharey=False)
    plt.subplots_adjust(wspace=0.18)

    def _frange(start, stop, step):
        # robust against float drift
        ticks = []
        n = 0
        while True:
            v = round(start + n * step, 6)
            if v > stop + 1e-9:
                break
            ticks.append(v)
            n += 1
        return ticks

    for ax_idx, (metric_key, metric_title, y_min, y_max, y_step) in enumerate(metrics):
        ax = axes[ax_idx]

        # Sort tools desc by metric for THIS panel; ties broken by label for stability.
        ranked = sorted(
            results,
            key=lambda r: (-r[metric_key], r["label"]),
        )

        bar_width = 0.8
        # Place the in-bar TP label slightly above the panel-bottom
        tp_label_y = y_min + 0.01

        for i, res in enumerate(ranked):
            val = res[metric_key]
            color = color_for_label(res["label"])
            ax.bar(i, val, color=color, width=bar_width)

            # Value label on top of the bar
            label_offset = (y_max - y_min) * 0.012
            ax.text(i, val + label_offset, f"{val:.3f}",
                    ha="center", va="bottom",
                    fontsize=8, fontweight="bold", color="black")

            # TP-count label inside the bar (F1 panel only)
            if metric_key == "f1":
                tp_text = f"TP = {res['tp_count']:,}"
                ax.text(i, tp_label_y, tp_text,
                        ha="center", va="bottom", fontsize=9, color="white",
                        rotation=90, fontweight="bold")

        # ax.set_title(metric_title, fontsize=12, fontweight="bold")
        ax.set_ylim(y_min, y_max)
        ticks = _frange(y_min, y_max, y_step)
        ax.set_yticks(ticks)
        # Only label every other tick to keep axis readable at 0.01 spacing
        tick_labels = [f"{t:.2f}" if i % 2 == 0 else "" for i, t in enumerate(ticks)]
        ax.set_yticklabels(tick_labels)
        ax.set_xticks([])
        ax.yaxis.grid(True, linestyle="-", which="major", color="lightgrey", alpha=0.5)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", labelsize=10)

    # Legend: one entry per tool (color stable across panels)
    patches = [plt.Rectangle((0, 0), 1, 1, color=color_for_label(r["label"])) for r in results]
    labels = [r["label"] for r in results]
    fig.legend(patches, labels,
               loc="upper center", bbox_to_anchor=(0.5, 1.0),
               ncol=min(len(results), 4), frameon=False, fontsize=9)

    plt.tight_layout(rect=[0, 0, 1, 0.93])

    plt.savefig(args.output, dpi=300, bbox_inches="tight")
    print(f"Plot saved to {args.output}")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Companion plot: horizontal dot-plot.
    # Y-axis = assembler. For each assembler, 3 points (Precision, Recall, F1)
    # plotted at their value on the X-axis, connected by a horizontal line that
    # spans min->max so you can read each tool's metric spread at a glance.
    # Points are colored by metric (Precision / Recall / F1).
    # ------------------------------------------------------------------
    # Colorblind-safe palette (Okabe-Ito)
    metric_color = {
        "precision": "#0072B2",   # blue
        "recall":    "#009E73",   # bluish-green
        "f1":        "#D55E00",   # vermillion
    }
    metric_label = {"precision": "Precision", "recall": "Recall", "f1": "F1-score"}
    # Plot order matches the typical x-axis ordering observed: recall < F1 < precision
    metric_keys = ["recall", "f1", "precision"]

    # Order assemblers by F1 (best at top after y-axis natural top-down reading).
    ordered = sorted(results, key=lambda r: r["f1"])

    n = len(ordered)
    # Sized for a presentation slide
    fig2, ax2 = plt.subplots(figsize=(11, max(3.5, 1.0 * n + 2.0)))

    for y_pos, res in enumerate(ordered):
        vals = {k: res[k] for k in metric_keys}
        vmin, vmax = min(vals.values()), max(vals.values())
        ax2.plot([vmin, vmax], [y_pos, y_pos],
                 color="lightgrey", linewidth=2.5, zorder=1)
        for k in metric_keys:
            ax2.scatter(vals[k], y_pos,
                        color=metric_color[k], s=180, zorder=3,
                        edgecolor="black", linewidth=0.8)
            ax2.text(vals[k], y_pos + 0.22, f"{vals[k]:.3f}",
                     ha="center", va="bottom",
                     fontsize=15, color=metric_color[k], fontweight="bold")

    ax2.set_yticks(range(n))
    ax2.set_yticklabels([r["label"] for r in ordered],
                        fontsize=14, fontweight="bold")
    ax2.set_xlabel("Value", fontsize=14, fontweight="bold")
    ax2.set_xlim(0.70, 1.00)
    ax2.set_xticks([round(0.70 + 0.02 * i, 2) for i in range(16)])
    ax2.set_xticklabels([f"{x:.2f}" if i % 2 == 0 else "" for i, x in
                         enumerate([0.70 + 0.02 * i for i in range(16)])],
                        fontsize=12)
    ax2.tick_params(axis="x", which="major", labelsize=12)
    ax2.xaxis.grid(True, linestyle=":", linewidth=0.6, alpha=0.7)
    ax2.set_axisbelow(True)
    ax2.set_ylim(-0.7, n - 0.3)

    plt.tight_layout()
    # Reserve a strip at the bottom for the custom legend
    plt.subplots_adjust(bottom=0.18)

    # Custom "legend" axes at the bottom of the figure.
    # Mimics the in-plot dot-line-dot-line-dot motif so the legend visually
    # matches the data row structure: recall (●) ── F1 (●) ── precision (●).
    leg_ax = fig2.add_axes([0.18, 0.04, 0.64, 0.07])  # [left, bottom, w, h] in figure fraction
    leg_ax.set_xlim(0, 1)
    leg_ax.set_ylim(0, 1)
    leg_ax.axis("off")

    leg_xs = [0.15, 0.50, 0.85]  # left, middle, right anchor positions
    # connecting grey line spanning the three points
    leg_ax.plot([leg_xs[0], leg_xs[-1]], [0.6, 0.6],
                color="lightgrey", linewidth=2.5, zorder=1, transform=leg_ax.transAxes)
    for x, k in zip(leg_xs, metric_keys):
        leg_ax.scatter(x, 0.6, color=metric_color[k], s=180, zorder=3,
                       edgecolor="black", linewidth=0.8, transform=leg_ax.transAxes)
        leg_ax.text(x, 0.05, metric_label[k],
                    ha="center", va="bottom",
                    fontsize=13, fontweight="bold",
                    color=metric_color[k], transform=leg_ax.transAxes)

    base, ext = os.path.splitext(args.output)
    line_out = f"{base}_lines{ext}"
    plt.savefig(line_out, dpi=300, bbox_inches="tight")
    print(f"Line plot saved to {line_out}")
    plt.close(fig2)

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
