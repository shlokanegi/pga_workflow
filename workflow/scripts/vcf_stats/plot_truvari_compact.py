#!/usr/bin/env python
"""
Compact Truvari SV benchmark plots, reading refine.variant_summary.json directly.

Three styles:
  --style pr    Precision-Recall scatter with iso-F1 contours  (all 3 metrics, ONE panel)
  --style dot   Cleveland dot plot, one row per caller, 3 metric columns
  --style bars  Classic 3-panel bar chart (F1 / Recall / Precision), sorted

TP labels use TP-comp (the number of *comp* calls matched to truth), which is the
field the original plot_truvari_with_refine_comparison.py displayed as "TP =".
Note TP-base (also in the JSON, and the value stored in the *_summary.tsv column
confusingly named "TP-base") is a different, larger number.

Example:
    python plot_truvari_compact.py --style pr \
        --inputs "Hapdiff (PGA)=/path/pga_vs_truth/refine.variant_summary.json" \
                 "Sniffles=/path/sniffles_vs_truth/refine.variant_summary.json" \
        --output pr.png --title "..."
"""

import argparse
import hashlib
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Stable color mapping: colors follow the label, not the sorted order.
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


def color_for_label(label):
    norm = (label or "").strip()
    if norm in LABEL_COLOR_MAP:
        return LABEL_COLOR_MAP[norm]
    h = hashlib.md5(norm.encode("utf-8")).hexdigest()
    return FALLBACK_PALETTE[int(h[:8], 16) % len(FALLBACK_PALETTE)]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--inputs", nargs="+", required=True,
                   help='One or more "Label=/path/to/refine.variant_summary.json"')
    p.add_argument("--output", required=True)
    p.add_argument("--title", default="Truvari benchmark")
    p.add_argument("--style", default="pr", choices=["pr", "dot", "bars"])
    p.add_argument("--exclude", nargs="*", default=[], help="Labels to drop")
    p.add_argument("--sort-by", default="f1", choices=["f1", "precision", "recall"])
    p.add_argument("--annotate-tp", action="store_true",
                   help="Include TP-comp counts in the point/row annotations")
    p.add_argument("--font-scale", type=float, default=1.0,
                   help="Multiply all font/marker sizes. Use ~1.7-2.0 for posters.")
    p.add_argument("--width", type=float, default=7.2, help="Figure width (inches)")
    p.add_argument("--height", type=float, default=5.6, help="Figure height (inches)")
    p.add_argument("--dpi", type=int, default=300)
    return p.parse_args()


def load(inputs, exclude):
    exclude = {e.strip() for e in exclude}
    rows = []
    for item in inputs:
        if "=" not in item:
            sys.exit(f"Bad --inputs entry (need Label=path): {item}")
        label, path = item.split("=", 1)
        label = label.strip()
        if label in exclude:
            continue
        if not os.path.exists(path):
            sys.exit(f"Missing JSON for {label}: {path}")
        d = json.load(open(path))
        rows.append({
            "label": label,
            "f1": float(d["f1"]),
            "precision": float(d["precision"]),
            "recall": float(d["recall"]),
            # TP-comp is what the original plot showed as "TP ="
            "tp": int(d["TP-comp"]),
            "tp_base": int(d["TP-base"]),
            "fp": int(d["FP"]),
            "fn": int(d["FN"]),
        })
    if not rows:
        sys.exit("No rows left after --exclude.")
    return rows


def pad(lo, hi, frac=0.28, floor=0.0, ceil=1.0):
    span = hi - lo
    if span <= 0:
        span = 0.01
    return max(floor, lo - span * frac), min(ceil, hi + span * frac)


def _pr_annotation_text(r, args):
    # TP on its own line: inline it gets too wide at poster font scales.
    txt = f"{r['label']}\nF1 = {r['f1']:.3f}"
    if args.annotate_tp:
        txt += f"\nTP = {r['tp']:,}"
    return txt


def _pr_annotate(ax, results, args, fs, extra_dy=None):
    """Labels always to the RIGHT of the point, offset slightly down.

    Points trend up-and-right with increasing F1, so a down-right label never
    collides with the next point down the ladder -- except when two points sit
    close together in precision, which extra_dy (per-label extra downward
    pixel offset, from the declutter pass below) pushes apart.
    """
    extra_dy = extra_dy or {}
    arts = []
    for r in results:
        arts.append(ax.annotate(
            _pr_annotation_text(r, args),
            xy=(r["recall"], r["precision"]),
            xytext=(11 * fs, -13 * fs - extra_dy.get(r["label"], 0.0)),
            textcoords="offset points",
            fontsize=9 * fs, color=color_for_label(r["label"]),
            fontweight="bold", zorder=6, ha="left", va="top"))
    return arts


def _declutter_dy(ax, fig, results, args, fs, min_gap_pt=4.0):
    """Vertical decluttering: labels are drawn top-to-bottom (by precision);
    each subsequent label is pushed further down if it would otherwise
    overlap the one above it. Returns {label: extra_dy_pixels}.
    """
    order = sorted(results, key=lambda r: r["precision"], reverse=True)
    extra_dy = {r["label"]: 0.0 for r in results}
    renderer = fig.canvas.get_renderer()
    min_gap_px = min_gap_pt * fig.dpi / 72.0

    prev_bottom = None
    for r in order:
        art = ax.annotate(
            _pr_annotation_text(r, args),
            xy=(r["recall"], r["precision"]),
            xytext=(11 * fs, -13 * fs), textcoords="offset points",
            fontsize=9 * fs, color=color_for_label(r["label"]),
            fontweight="bold", zorder=6, ha="left", va="top")
        fig.canvas.draw()
        bb = art.get_window_extent(renderer=renderer)
        top, bottom = bb.y1, bb.y0
        if prev_bottom is not None and top > prev_bottom - min_gap_px:
            shift = top - (prev_bottom - min_gap_px)
            extra_dy[r["label"]] += shift
            bottom -= shift
        prev_bottom = bottom
        art.remove()
    return extra_dy


def plot_pr(results, args):
    """Precision-Recall scatter with iso-F1 contours: all three metrics in one panel."""
    fs = args.font_scale
    fig, ax = plt.subplots(figsize=(args.width, args.height))

    recs = [r["recall"] for r in results]
    precs = [r["precision"] for r in results]

    xlo, xhi = pad(min(recs), max(recs), frac=0.42)
    # Extra vertical headroom at larger font scales: taller multi-line labels
    # need more clearance from the top-edge contour labels above them.
    ylo, yhi = pad(min(precs), max(precs), frac=0.42 + 0.28 * max(0.0, fs - 1.0))

    # Fix the axes' position within the figure BEFORE measuring anything: at
    # narrow figure widths, axis-title/tick-label margins (fixed point sizes)
    # eat a much bigger relative share of the canvas, so tight_layout() shrinks
    # the axes rect substantially. If that shrinkage happened only once at the
    # very end (after these measurements), the measurements below would have
    # assumed a wider axes than what's actually available, under-estimating
    # the padding needed and clipping labels off the right/top edge. Setting
    # the (content-bearing) axis titles/ticks/title now and calling
    # tight_layout() up front means the rect is already final before we
    # measure -- ax.clear() later does not reset the figure-level subplot
    # position tight_layout() set, so it holds for the real render too.
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(ylo, yhi)
    ax.set_xlabel("Recall", fontsize=16 * fs, fontweight="bold")
    ax.set_ylabel("Precision", fontsize=16 * fs, fontweight="bold")
    ax.tick_params(axis="both", labelsize=9.5 * fs)
    ax.set_title(args.title, fontsize=11 * fs, fontweight="bold", pad=12 * fs)
    fig.tight_layout()

    # Pass 1: labels all sit to the right, so the axis must be wide enough to
    # hold the widest one. Draw them, measure in data coords, then extend xhi.
    probes = _pr_annotate(ax, results, args, fs)
    fig.canvas.draw()
    inv = ax.transData.inverted()
    needed = xhi
    for a in probes:
        bb = a.get_window_extent(renderer=fig.canvas.get_renderer())
        needed = max(needed, inv.transform((bb.x1, bb.y0))[0])
    for a in probes:
        a.remove()
    if needed > xhi:
        xhi = needed + 0.03 * (needed - xlo)

    # Pass 1b: with final x-limits set, measure label heights top-to-bottom
    # and push any label down that would otherwise overlap the one above it.
    ax.set_xlim(xlo, xhi)
    extra_dy = _declutter_dy(ax, fig, results, args, fs)
    ax.clear()

    # Pass 2: real render, with the contour grid built over the FINAL limits so
    # the iso-F1 lines span the whole panel.
    gx = np.linspace(xlo, xhi, 400)
    gy = np.linspace(ylo, yhi, 400)
    GX, GY = np.meshgrid(gx, gy)
    F1 = 2 * GX * GY / (GX + GY)

    f1s = [r["f1"] for r in results]
    step = 0.005 if (max(f1s) - min(f1s)) < 0.05 else 0.01
    lo = np.floor(F1.min() / step) * step
    hi = np.ceil(F1.max() / step) * step
    levels = np.arange(lo, hi + step / 2, step)

    cs = ax.contour(GX, GY, F1, levels=levels, colors="#b0b0b0",
                    linewidths=0.8 * fs, linestyles="--", zorder=1)

    # Place contour labels along the left edge, where no data points sit, so they
    # never collide with the markers. On an iso-F1 curve: P = F1*R / (2R - F1).
    xlab = xlo + 0.07 * (xhi - xlo)
    ylab = yhi - (0.05 + 0.05 * max(0.0, fs - 1.0)) * (yhi - ylo)
    manual = []
    for lev in levels:
        # first try the left edge: P = F1*R / (2R - F1) at R = xlab
        denom = 2 * xlab - lev
        p = lev * xlab / denom if denom > 0 else None
        if p is not None and ylo + 0.02 * (yhi - ylo) < p < yhi - 0.02 * (yhi - ylo):
            manual.append((xlab, p))
            continue
        # higher-F1 curves leave through the top: R = F1*P / (2P - F1) at P = ylab
        denom = 2 * ylab - lev
        if denom <= 0:
            continue
        rr = lev * ylab / denom
        if xlo + 0.02 * (xhi - xlo) < rr < xhi - 0.02 * (xhi - xlo):
            manual.append((rr, ylab))
    clabel_kw = dict(inline=True, fmt=lambda v: f"F1={v:.3f}",
                     fontsize=7.5 * fs, colors="#8a8a8a")
    ax.clabel(cs, manual=manual, **clabel_kw) if manual else ax.clabel(cs, **clabel_kw)

    # points, largest F1 drawn last so it sits on top
    for r in sorted(results, key=lambda r: r["f1"]):
        ax.scatter(r["recall"], r["precision"], s=190 * fs ** 1.7,
                   color=color_for_label(r["label"]),
                   edgecolor="white", linewidth=1.8 * fs, zorder=5)

    _pr_annotate(ax, results, args, fs, extra_dy=extra_dy)

    ax.set_xlim(xlo, xhi)
    ax.set_ylim(ylo, yhi)
    ax.set_xlabel("Recall", fontsize=16 * fs, fontweight="bold")
    ax.set_ylabel("Precision", fontsize=16 * fs, fontweight="bold")
    ax.tick_params(axis="both", labelsize=9.5 * fs)
    ax.grid(True, color="#eeeeee", linewidth=0.8 * fs, zorder=0)
    ax.set_axisbelow(True)
    # Closed ggplot-style panel border (all four spines), rather than the
    # matplotlib-default open left/bottom axes.
    for s in ("top", "right", "left", "bottom"):
        ax.spines[s].set_visible(True)
        ax.spines[s].set_color("black")
        ax.spines[s].set_linewidth(1.0 * fs)

    ax.set_title(args.title, fontsize=11 * fs, fontweight="bold", pad=12 * fs)
    # No second tight_layout() call here: the axes position was already fixed
    # up front (see comment above pass 1), before the width/declutter
    # measurements were taken. Calling it again here could shrink the axes
    # rect from what those measurements assumed, reopening the clipping bug.
    return fig


def plot_dot(results, args):
    """Cleveland dot plot: one row per caller, one column per metric."""
    results = sorted(results, key=lambda r: r[args.sort_by])  # low->high, top row = best
    metrics = [("f1", "F1-score"), ("recall", "Recall"), ("precision", "Precision")]

    fig, axes = plt.subplots(1, 3, figsize=(9.5, 0.46 * len(results) + 1.5), sharey=True)

    ypos = np.arange(len(results))
    for ax, (key, title) in zip(axes, metrics):
        vals = [r[key] for r in results]
        lo, hi = pad(min(vals), max(vals), frac=0.55)

        for y, r in zip(ypos, results):
            c = color_for_label(r["label"])
            ax.hlines(y, lo, r[key], color=c, alpha=0.30, linewidth=2.0, zorder=1)
            ax.scatter(r[key], y, s=115, color=c, edgecolor="white",
                       linewidth=1.4, zorder=3)
            ax.annotate(f"{r[key]:.3f}", xy=(r[key], y), xytext=(9, 0),
                        textcoords="offset points", va="center",
                        fontsize=8.5, fontweight="bold", color="#222222")

        ax.set_xlim(lo, hi + (hi - lo) * 0.16)
        # tighten row spacing so few-row plots don't float in whitespace
        ax.set_ylim(-0.7, len(results) - 0.3)
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.set_yticks(ypos)
        ax.set_yticklabels([r["label"] for r in results], fontsize=9.5)
        ax.grid(axis="x", color="#eeeeee", linewidth=0.8)
        ax.set_axisbelow(True)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.tick_params(axis="x", labelsize=8)

    fig.suptitle(args.title, fontsize=11, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    return fig


def plot_bars(results, args):
    """Classic 3-panel bars, sorted high->low, TP-comp printed inside the F1 bars."""
    results = sorted(results, key=lambda r: r[args.sort_by], reverse=True)
    metrics = [("f1", "F1-score"), ("recall", "Recall"), ("precision", "Precision")]

    fig, axes = plt.subplots(1, 3, figsize=(9, 6), sharey=True)
    plt.subplots_adjust(wspace=0.1)

    for ax_idx, (key, title) in enumerate(metrics):
        ax = axes[ax_idx]
        for i, r in enumerate(results):
            val = r[key]
            ax.bar(i, val, color=color_for_label(r["label"]), width=0.8)
            ax.text(i, val + 0.015, f"{val:.3f}", ha="center", va="bottom",
                    fontsize=8, fontweight="bold", color="black")
            if key == "f1":
                ax.text(i, 0.52, f"TP = {r['tp']:,}", ha="center", va="bottom",
                        fontsize=9, color="white", rotation=90, fontweight="bold")

        ax.set_title(title, fontsize=12, fontweight="bold")
        ax.set_ylim(0.5, 1.0)
        ax.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
        ax.set_xticks([])
        ax.yaxis.grid(True, linestyle="-", color="lightgrey", alpha=0.5)
        ax.set_axisbelow(True)
        if ax_idx > 0:
            ax.tick_params(left=False)
            ax.spines["left"].set_visible(False)
        else:
            ax.tick_params(axis="y", labelsize=11)

    patches = [plt.Rectangle((0, 0), 1, 1, color=color_for_label(r["label"])) for r in results]
    fig.legend(patches, [r["label"] for r in results], loc="upper center",
               bbox_to_anchor=(0.5, 0.95), ncol=min(len(results), 4),
               frameon=False, fontsize=10)
    plt.suptitle(args.title, fontsize=14, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.90])
    return fig


def main():
    args = parse_args()
    results = load(args.inputs, args.exclude)
    results.sort(key=lambda r: r[args.sort_by], reverse=True)

    fig = {"pr": plot_pr, "dot": plot_dot, "bars": plot_bars}[args.style](results, args)
    fig.savefig(args.output, dpi=args.dpi, bbox_inches="tight")
    print(f"[{args.style}] saved to {args.output}")
    for r in results:
        print(f"  {r['label']:28} F1={r['f1']:.4f}  P={r['precision']:.4f}  "
              f"R={r['recall']:.4f}  TP-comp={r['tp']:,}")


if __name__ == "__main__":
    main()
