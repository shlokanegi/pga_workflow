#!/usr/bin/env python3
"""Plot per-process RSS/VSZ curves from sample_shasta2_mem.py output.

Usage:
  python plot_shasta2_mem.py SAMPLES.tsv --out shasta2_mem.png [--metric rss_kb|vsz_kb|both]

Each shasta2 run is keyed on (pid, start_unix) so re-used PIDs produce separate
traces. The chunk id and assembly mode are pulled out of the cmdline for labels:
  - chunk_id   : the `/<int>/` segment after the region path
  - mode       : `external_aN` | `default` | `verbose` | etc., extracted from cmdline
"""
import argparse, re, sys
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def label_from_cmd(cmd):
    """Pull (chunk_id, mode) out of a shasta2 cmdline; fall back to '?' if not found."""
    # chunk_id: the first /<digits>/ that appears INSIDE the snakemake results path.
    m_chunk = re.search(r"/(\d+)/(?:shasta2_external|shasta2_default|shasta/)", cmd)
    chunk_id = m_chunk.group(1) if m_chunk else "?"

    # Mode: external_aN, default, verbose, etc.
    m_mode = re.search(r"shasta2_(external_a\d+\w*|default\w*)", cmd)
    mode = m_mode.group(1) if m_mode else "?"

    return chunk_id, mode


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input_tsv")
    ap.add_argument("--out", default="./shasta2_mem.png")
    ap.add_argument("--metric", choices=["rss_kb", "vsz_kb", "both"], default="rss_kb")
    ap.add_argument("--title", default=None)
    args = ap.parse_args()

    df = pd.read_csv(args.input_tsv, sep="\t")
    if df.empty:
        print("no samples in TSV, nothing to plot", file=sys.stderr)
        sys.exit(1)

    df["chunk_id"], df["mode"] = zip(*df["cmd"].fillna("").map(label_from_cmd))
    # Stable per-process key (pid alone isn't enough — PIDs get re-used).
    df["proc_key"] = df["pid"].astype(str) + "_" + df["start_unix"].round(0).astype("Int64").astype(str)

    df["rss_gb"] = df["rss_kb"] / 1024 / 1024
    df["vsz_gb"] = df["vsz_kb"] / 1024 / 1024

    # Elapsed minutes since each process's start.
    df["elapsed_min"] = (df["timestamp"] - df["start_unix"]) / 60.0

    metrics = ["rss_gb", "vsz_gb"] if args.metric == "both" else [args.metric.replace("kb", "gb")]
    fig, axes = plt.subplots(len(metrics), 1, figsize=(13, 4 * len(metrics)), sharex=True)
    if len(metrics) == 1:
        axes = [axes]

    # Color per chunk so multiple metrics of the same run share a color.
    chunks_in_order = sorted(df["chunk_id"].unique(), key=lambda x: (x == "?", int(x) if x.isdigit() else 9999))
    cmap = plt.get_cmap("tab20")
    color_for_chunk = {c: cmap(i % 20) for i, c in enumerate(chunks_in_order)}

    for ax, metric in zip(axes, metrics):
        for proc_key, g in df.sort_values("timestamp").groupby("proc_key"):
            chunk = g["chunk_id"].iloc[0]
            mode  = g["mode"].iloc[0]
            label = f"chunk {chunk} ({mode}) pid={proc_key.split('_')[0]}"
            ax.plot(g["elapsed_min"], g[metric], linewidth=1.4,
                    color=color_for_chunk.get(chunk, "gray"),
                    label=label)
            # Mark the last sample if the process died (no further samples for this proc_key).
            last = g.iloc[-1]
            ax.plot([last["elapsed_min"]], [last[metric]], marker="x", markersize=7,
                    color=color_for_chunk.get(chunk, "gray"))

        ax.set_ylabel(f"{metric.upper().replace('_GB',' (GB)')}")
        ax.grid(True, alpha=0.3)
        # Deduplicate legend entries (same chunk may have multiple proc_keys -> one entry per chunk).
        seen = set()
        handles, labels = [], []
        for line in ax.get_lines():
            if not line.get_label() or line.get_label().startswith("_"):
                continue
            key = line.get_label().split(" pid=")[0]
            if key in seen:
                continue
            seen.add(key)
            handles.append(Line2D([0], [0], color=line.get_color(), linewidth=2))
            labels.append(key)
        ax.legend(handles, labels, fontsize=8, loc="best", ncol=2)

    axes[-1].set_xlabel("elapsed minutes since shasta2 process start")
    title = args.title or f"shasta2 memory over time  (n_runs={df['proc_key'].nunique()}, n_chunks={df['chunk_id'].nunique()})"
    fig.suptitle(title, y=1.0)
    plt.tight_layout()
    fig.savefig(args.out, dpi=120, bbox_inches="tight")
    print(f"wrote {args.out}  ({len(df):,} samples, {df['proc_key'].nunique()} processes, "
          f"{df['chunk_id'].nunique()} chunks)")

    # Per-run peak-RSS summary printed to stdout.
    summary = (df.groupby(["chunk_id", "mode", "proc_key"], dropna=False)
                 .agg(start=("timestamp", "min"),
                      end=("timestamp", "max"),
                      n_samples=("timestamp", "count"),
                      peak_rss_gb=("rss_gb", "max"),
                      peak_vsz_gb=("vsz_gb", "max"))
                 .reset_index())
    summary["duration_min"] = (summary["end"] - summary["start"]) / 60
    summary = summary[["chunk_id", "mode", "proc_key", "n_samples",
                       "duration_min", "peak_rss_gb", "peak_vsz_gb"]]
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
