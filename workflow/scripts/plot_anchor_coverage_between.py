#!/usr/bin/env python3
"""
Plot read-coverage of every snarl between two user-provided anchors.

Given:
  - AnchorsFromJson.csv      (snarl_path -> shasta_id, accepted/discarded)
  - subgraph.anchors.json.subgraph.sizes.extended.tsv
                             (snarl_id -> anchor_path, bp_matched_reads)
  - anchor A and anchor B    (either shasta_id like '37295', '37295+'
                              or snarl_path like '>80261130>80261132>80261133')

Walk the extended.tsv to enumerate every snarl_id between A's snarl_id and B's
snarl_id (inclusive), then for each snarl draw a grouped bar — one bar per anchor
in that snarl — coloured by what Shasta did with that anchor:

  dark-blue   = anchor present in AnchorsFromJson AND accepted (cov >= min)
                  labelled with its Shasta integer id
  red         = anchor present in AnchorsFromJson but Shasta dropped it
                  (discarded marker, OR coverage < min)
  light-blue  = anchor present in extended.tsv but NOT in AnchorsFromJson
                  (filtered upstream, e.g. anchor length below threshold)

Same colour scheme as workflow/scripts/sv_anchor_analysis.py's plot_dropped_anchors;
this script is a standalone driver — you give it two anchors directly instead of
extracting them from an SV TSV.

Outputs:
  --out-png      the bar plot
  --out-tsv      (optional) per-snarl-per-anchor details (one row per bar)
"""

import argparse
import csv
import os
import re
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch


DISCARDED_RE = re.compile(r"^Discarded\b", re.IGNORECASE)


def load_anchors_from_json(path):
    """anchor_path -> {shasta_id, discarded, reason, coverage}."""
    out = {}
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split(",")
            anchor_path = parts[0]
            if len(parts) >= 2 and DISCARDED_RE.match(parts[1] or ""):
                reason = parts[1]
                cov = None
                if len(parts) >= 3 and parts[2].strip():
                    try:
                        cov = int(parts[2])
                    except ValueError:
                        pass
                out[anchor_path] = {"shasta_id": None, "discarded": True,
                                    "reason": reason, "coverage": cov}
            else:
                shasta_id = None
                if len(parts) >= 2 and parts[1].endswith("+"):
                    shasta_id = parts[1][:-1]
                elif len(parts) >= 3 and parts[2].endswith("-"):
                    shasta_id = parts[2][:-1]
                out[anchor_path] = {"shasta_id": shasta_id, "discarded": False,
                                    "reason": None, "coverage": None}
    return out


def load_extended_sizes(path):
    """Returns (by_path, by_snarl).
      by_path:  anchor_path -> {snarl_id, coverage}
      by_snarl: snarl_id    -> list[{anchor_path, coverage}]
    """
    by_path = {}
    by_snarl = defaultdict(list)
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for r in reader:
            try:
                snarl_id = int(r["snarl_id"])
            except (ValueError, KeyError):
                continue
            try:
                cov = int(r["bp_matched_reads"])
            except (ValueError, KeyError):
                cov = None
            anchor_path = r["Anchor_path"]
            by_path[anchor_path] = {"snarl_id": snarl_id, "coverage": cov}
            by_snarl[snarl_id].append({"anchor_path": anchor_path, "coverage": cov})
    return by_path, by_snarl


def resolve_anchor_to_snarl_id(user_input, by_path, afj):
    """User can pass either a snarl_path ('>...' or '<...') or a shasta_id ('37295',
    '37295+', '37295-'). Return the snarl_id (int) and the matched anchor_path."""
    s = user_input.strip()
    if not s:
        raise ValueError("empty anchor")

    # snarl_path form
    if s.startswith(">") or s.startswith("<"):
        info = by_path.get(s)
        if info is None:
            raise ValueError(f"snarl_path {s!r} not found in extended.tsv")
        return info["snarl_id"], s

    # shasta_id form — strip optional + / - orientation
    stripped = s.rstrip("+-")
    if not stripped.isdigit():
        raise ValueError(f"can't parse {s!r} as a snarl_path or shasta_id "
                         "(expected '>...' or digits with optional +/-)")
    # Look up shasta_id in afj reverse map.
    target_id = stripped
    for anchor_path, meta in afj.items():
        if meta.get("shasta_id") == target_id:
            info = by_path.get(anchor_path)
            if info is None:
                raise ValueError(
                    f"shasta_id {target_id!r} maps to {anchor_path!r} in "
                    "AnchorsFromJson but that anchor isn't in extended.tsv"
                )
            return info["snarl_id"], anchor_path
    raise ValueError(f"shasta_id {target_id!r} not found in AnchorsFromJson.csv")


def plot_coverage_between(snarl_ids, by_snarl, afj, min_cov, title, out_path,
                          highlight_snarls=()):
    """Grouped bar chart: x = snarl_id, one bar per anchor.

    highlight_snarls: snarl_ids to highlight (vertical band) — typically the
    two endpoint snarls A and B.
    """
    n = len(snarl_ids)
    fig_w = max(8.0, n * 0.5 + 2)
    fig, ax = plt.subplots(figsize=(fig_w, 6))

    bar_w = 0.8
    x_positions = list(range(n))
    sid_to_x = {sid: xi for xi, sid in enumerate(snarl_ids)}

    for xi, sid in enumerate(snarl_ids):
        anchors = sorted(by_snarl.get(sid, []), key=lambda a: a["anchor_path"])
        k = len(anchors)
        if k == 0:
            continue
        group_start = xi - bar_w / 2
        sub_w = bar_w / k
        for j, a in enumerate(anchors):
            cov = a["coverage"] if a["coverage"] is not None else 0
            xpos = group_start + sub_w * (j + 0.5)
            meta = afj.get(a["anchor_path"])
            if meta is None:
                color = "lightblue"
                label = None
            else:
                dropped = bool(meta.get("discarded")) or cov < min_cov
                color = "tab:red" if dropped else "tab:blue"
                label = None if dropped else meta.get("shasta_id")
            ax.bar(xpos, cov, width=sub_w * 0.9, color=color,
                   edgecolor="black", linewidth=0.3)
            if label:
                ax.text(xpos, cov, label, ha="center", va="bottom",
                        fontsize=7, rotation=90)

    for sid in highlight_snarls:
        if sid in sid_to_x:
            ax.axvspan(sid_to_x[sid] - 0.5, sid_to_x[sid] + 0.5,
                       alpha=0.12, color="gold", zorder=0)

    threshold_line = ax.axhline(min_cov, color="black", linestyle="--",
                                linewidth=1, label=f"minAnchorCoverage = {min_cov}")
    ax.set_xticks(x_positions)
    ax.set_xticklabels([str(s) for s in snarl_ids], rotation=90, fontsize=8)
    ax.set_xlabel("snarl_id")
    ax.set_ylabel("read coverage (bp_matched_reads)")
    ax.set_title(title)
    legend_handles = [
        Patch(facecolor="tab:blue",  edgecolor="black",
              label="accepted by Shasta"),
        Patch(facecolor="tab:red",   edgecolor="black",
              label="discarded by Shasta (cov < min or marked)"),
        Patch(facecolor="lightblue", edgecolor="black",
              label="not provided to Shasta (e.g. length < threshold)"),
        Patch(facecolor="gold",      edgecolor="black", alpha=0.4,
              label="endpoint anchor (A or B)"),
        threshold_line,
    ]
    ax.legend(handles=legend_handles, loc="upper right", fontsize=8)
    plt.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--anchors-from-json", required=True,
                    help="Path to AnchorsFromJson.csv")
    ap.add_argument("--extended-tsv", required=True,
                    help="Path to subgraph.anchors.json.subgraph.sizes.extended.tsv")
    ap.add_argument("--anchor-a", required=True,
                    help="First anchor (snarl_path like '>80261130>...' or shasta_id like '37295' / '37295+').")
    ap.add_argument("--anchor-b", required=True,
                    help="Second anchor (same format options as --anchor-a).")
    ap.add_argument("--min-cov", type=int, default=10,
                    help="Shasta minAnchorCoverage threshold (default 10). Anchors with "
                         "coverage below this are coloured red even if accepted in AnchorsFromJson.csv.")
    ap.add_argument("--out-png", required=True, help="Output bar plot PNG")
    ap.add_argument("--out-tsv", default=None,
                    help="(optional) Per-anchor-in-range details TSV.")
    ap.add_argument("--title", default=None,
                    help="(optional) Custom plot title.")
    ap.add_argument("--strictly-between", action="store_true",
                    help="If set, exclude the two endpoint snarls from the plot.")
    args = ap.parse_args()

    if not os.path.isfile(args.anchors_from_json):
        ap.error(f"AnchorsFromJson.csv not found: {args.anchors_from_json}")
    if not os.path.isfile(args.extended_tsv):
        ap.error(f"extended.tsv not found: {args.extended_tsv}")

    print(f"Loading {args.anchors_from_json}", file=sys.stderr)
    afj = load_anchors_from_json(args.anchors_from_json)
    print(f"  {len(afj)} anchor entries", file=sys.stderr)

    print(f"Loading {args.extended_tsv}", file=sys.stderr)
    by_path, by_snarl = load_extended_sizes(args.extended_tsv)
    print(f"  {len(by_path)} anchor paths across {len(by_snarl)} snarls", file=sys.stderr)

    snA, pathA = resolve_anchor_to_snarl_id(args.anchor_a, by_path, afj)
    snB, pathB = resolve_anchor_to_snarl_id(args.anchor_b, by_path, afj)
    print(f"anchor A: input={args.anchor_a!r} -> snarl_id={snA}  anchor_path={pathA}",
          file=sys.stderr)
    print(f"anchor B: input={args.anchor_b!r} -> snarl_id={snB}  anchor_path={pathB}",
          file=sys.stderr)

    lo, hi = sorted([snA, snB])
    if args.strictly_between:
        between_ids = sorted(s for s in by_snarl if lo < s < hi)
    else:
        between_ids = sorted(s for s in by_snarl if lo <= s <= hi)
    print(f"snarls in range [{lo},{hi}]"
          f"{' (strictly between)' if args.strictly_between else ''}: "
          f"{len(between_ids)}", file=sys.stderr)

    accepted = dropped = not_provided = 0
    rows_out = []
    for sid in between_ids:
        for a in sorted(by_snarl[sid], key=lambda x: x["anchor_path"]):
            cov = a["coverage"] if a["coverage"] is not None else 0
            meta = afj.get(a["anchor_path"])
            if meta is None:
                status = "not_provided"
                not_provided += 1
                shasta_id, reason = "", ""
            elif meta.get("discarded") or cov < args.min_cov:
                status = "shasta_dropped"
                dropped += 1
                shasta_id = meta.get("shasta_id") or ""
                reason = meta.get("reason") or (f"cov<{args.min_cov}" if cov < args.min_cov else "")
            else:
                status = "accepted"
                accepted += 1
                shasta_id = meta.get("shasta_id") or ""
                reason = ""
            rows_out.append({
                "snarl_id":     sid,
                "anchor_path":  a["anchor_path"],
                "coverage":     cov,
                "shasta_id":    shasta_id,
                "status":       status,
                "reason":       reason,
                "is_endpoint":  sid == snA or sid == snB,
            })
    print(f"  accepted={accepted}  shasta_dropped={dropped}  not_provided={not_provided}",
          file=sys.stderr)

    if args.out_tsv:
        os.makedirs(os.path.dirname(args.out_tsv) or ".", exist_ok=True)
        with open(args.out_tsv, "w") as f:
            f.write("\t".join(["snarl_id", "anchor_path", "coverage", "shasta_id",
                               "status", "reason", "is_endpoint"]) + "\n")
            for r in rows_out:
                f.write("\t".join(str(r[c]) for c in
                                  ["snarl_id", "anchor_path", "coverage", "shasta_id",
                                   "status", "reason", "is_endpoint"]) + "\n")
        print(f"Wrote {args.out_tsv}  ({len(rows_out)} rows)", file=sys.stderr)

    title = args.title or (
        f"Coverage of anchors between snarl {snA} (A={args.anchor_a}) "
        f"and snarl {snB} (B={args.anchor_b})  "
        f"[accepted={accepted}, dropped={dropped}, not_provided={not_provided}]"
    )
    os.makedirs(os.path.dirname(args.out_png) or ".", exist_ok=True)
    plot_coverage_between(between_ids, by_snarl, afj, args.min_cov, title,
                          args.out_png, highlight_snarls=(snA, snB))
    print(f"Wrote {args.out_png}", file=sys.stderr)


if __name__ == "__main__":
    main()
