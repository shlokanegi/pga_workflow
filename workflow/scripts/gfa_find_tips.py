#!/usr/bin/env python3
"""Find tips in a (Shasta2) assembly GFA and annotate them with their anchors.

A "tip" is a segment (contig/node) that has a free end:
  - only_entry_no_exit : has entry (left-end) links but NO exit (right-end) links
  - only_exit_no_entry : has exit  (right-end) links but NO entry (left-end) links
  - isolated           : no links on either end

GFA link convention (GFA1): `L a oa b ob ov` attaches
  - segment a at its RIGHT end if oa == '+', else its LEFT end
  - segment b at its LEFT  end if ob == '+', else its RIGHT end
We call LEFT-end degree the "entry" degree and RIGHT-end degree the "exit" degree.
A segment is a tip iff entry_degree == 0 or exit_degree == 0.

Anchors per segment come from AssemblyDetails-*.csv: walking the steps in order,
the anchor chain is [step0.AnchorIdA, step0.AnchorIdB, step1.AnchorIdB, ...].
"""
import argparse, csv, sys
from collections import defaultdict


def parse_gfa(path):
    """Return (length[seg], entry_deg[seg], exit_deg[seg]) for every segment."""
    length = {}
    entry = defaultdict(int)   # left-end degree
    exit_ = defaultdict(int)   # right-end degree
    with open(path) as f:
        for line in f:
            if line[0] == "S":
                c = line.rstrip("\n").split("\t")
                name, seq = c[1], c[2]
                ln = None
                for t in c[3:]:
                    if t.startswith("LN:i:"):
                        ln = int(t[5:]); break
                if ln is None:
                    ln = 0 if seq == "*" else len(seq)
                length[name] = ln
                entry[name] += 0; exit_[name] += 0   # ensure presence
            elif line[0] == "L":
                c = line.rstrip("\n").split("\t")
                a, oa, b, ob = c[1], c[2], c[3], c[4]
                # a: right end if '+', left end if '-'
                (exit_ if oa == "+" else entry)[a] += 1
                # b: left end if '+', right end if '-'
                (entry if ob == "+" else exit_)[b] += 1
    return length, entry, exit_


def parse_anchors(path):
    """SegmentId -> ordered anchor chain (list of anchor ids like '2+')."""
    steps = defaultdict(list)
    with open(path) as f:
        r = csv.DictReader(f)
        for row in r:
            seg = (row.get("SegmentId") or "").strip()
            if not seg:
                continue
            try:
                st = int(row["Step"])
            except (KeyError, ValueError):
                continue
            steps[seg].append((st, (row.get("AnchorIdA") or "").strip(),
                                    (row.get("AnchorIdB") or "").strip()))
    chains = {}
    for seg, rows in steps.items():
        rows.sort(key=lambda x: x[0])
        chain = []
        if rows:
            if rows[0][1]:
                chain.append(rows[0][1])
            for _, _a, b in rows:
                if b:
                    chain.append(b)
        chains[seg] = chain
    return chains


def classify(entry_d, exit_d):
    if entry_d == 0 and exit_d == 0:
        return "isolated"
    if exit_d == 0:
        return "only_entry_no_exit"
    if entry_d == 0:
        return "only_exit_no_entry"
    return None  # not a tip


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gfa", required=True)
    ap.add_argument("--details", required=True, help="AssemblyDetails-*.csv")
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-plot", required=True, help="length-distribution PNG")
    args = ap.parse_args()

    length, entry, exit_ = parse_gfa(args.gfa)
    chains = parse_anchors(args.details)

    tips = []
    for seg in length:
        ed, xd = entry[seg], exit_[seg]
        t = classify(ed, xd)
        if t is None:
            continue
        chain = chains.get(seg, [])
        tips.append({
            "node_id": seg,
            "length_bp": length[seg],
            "tip_type": t,
            "entry_degree": ed,
            "exit_degree": xd,
            "num_anchors": len(chain),
            "anchors": ",".join(chain),
        })

    # sort: longest tips first (node_id as a stable tie-breaker)
    tips.sort(key=lambda d: (-d["length_bp"], d["node_id"]))

    cols = ["node_id", "length_bp", "tip_type", "entry_degree", "exit_degree",
            "num_anchors", "anchors"]
    with open(args.out_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(tips)

    # ---- summary to stderr ----
    n_seg = len(length)
    by_type = defaultdict(int)
    for t in tips:
        by_type[t["tip_type"]] += 1
    sys.stderr.write(f"[gfa_find_tips] segments={n_seg}  tips={len(tips)} "
                     f"({100*len(tips)/n_seg:.1f}%)\n")
    for k in ("only_entry_no_exit", "only_exit_no_entry", "isolated"):
        sys.stderr.write(f"    {k}: {by_type[k]}\n")
    sys.stderr.write(f"    wrote {args.out_tsv}\n")

    # ---- plot length distribution ----
    plot_length_dist(tips, by_type, n_seg, args.out_plot)
    sys.stderr.write(f"    wrote {args.out_plot}\n")


def plot_length_dist(tips, by_type, n_seg, out_png):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    lengths = np.array([t["length_bp"] for t in tips], dtype=float)
    if lengths.size == 0:
        fig, ax = plt.subplots(figsize=(7, 4.5))
        ax.text(0.5, 0.5, "No tips found", ha="center", va="center")
        ax.axis("off"); fig.savefig(out_png, dpi=150, bbox_inches="tight"); return

    # log-spaced bins when the range is wide, else linear
    lo, hi = lengths.min(), lengths.max()
    use_log = hi / max(lo, 1) > 50
    if use_log:
        bins = np.logspace(np.log10(max(lo, 1)), np.log10(hi + 1), 40)
    else:
        bins = 40

    colors = {"only_entry_no_exit": "#2b8cbe",
              "only_exit_no_entry": "#e34a33",
              "isolated": "#31a354"}
    series = {k: np.array([t["length_bp"] for t in tips if t["tip_type"] == k], float)
              for k in colors}

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.hist([series[k] for k in colors], bins=bins, stacked=True,
            color=[colors[k] for k in colors],
            label=[f"{k} (n={by_type[k]})" for k in colors],
            edgecolor="white", linewidth=0.3)
    if use_log:
        ax.set_xscale("log")
    med = np.median(lengths)
    ax.axvline(med, color="black", ls="--", lw=1, label=f"median = {med:,.0f} bp")

    ax.set_xlabel("Tip length (bp)")
    ax.set_ylabel("Number of tips")
    ax.set_title(f"GFA tip length distribution\n"
                 f"{len(tips)} tips of {n_seg} segments "
                 f"({100*len(tips)/n_seg:.1f}%)")
    ax.legend(frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
