#!/usr/bin/env python3
"""
For each SV in the input TSV:
  - Find the contig's chunk and load the chunk's anchor projection TSV
    (produced by anchors_to_ref_bed.py).
  - Identify anchor A (closest primary anchor upstream of the SV on the contig)
    and anchor B (closest primary anchor downstream).
  - Look up each anchor's snarl_id from the chunk's extended sizes TSV.
  - Write an annotated TSV with anchor_A/B columns inserted right after
    column "aln_ref_end" (column 13 of the input).
  - For each SV that has anchors of any snarl between snarl_A and snarl_B in
    AnchorsFromJson.csv, render a plot of per-snarl read coverage with dropped
    anchors highlighted.

Inputs:
  --sv-tsv      : input SV TSV
  --run-dir     : region directory (parent of per-chunk subdirs)
  --anchor-dir  : directory holding chunk<ID>.tsv/.bed from anchors_to_ref_bed.py
  --out-tsv     : output annotated TSV
  --plots-dir   : directory to write dropped-anchor plots
  --shasta-param: shasta subdir name (default ShastaRun_p0.25_k16_c10)
  --min-cov     : Shasta minAnchorCoverage threshold (default 10)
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


# Columns of the input SV TSV after which the anchor columns are inserted.
ANCHOR_INSERT_AFTER = "aln_ref_end"

# New columns inserted after aln_ref_end.
ANCHOR_COLUMNS = [
    "anchor_A_id", "anchor_A_contig_start", "anchor_A_contig_end",
    "anchor_A_snarl_path", "anchor_A_snarl_id", "anchor_A_coverage",
    "anchor_B_id", "anchor_B_contig_start", "anchor_B_contig_end",
    "anchor_B_snarl_path", "anchor_B_snarl_id", "anchor_B_coverage",
    "anchor_A_prime_id", "anchor_A_prime_contig_start", "anchor_A_prime_contig_end",
    "anchor_A_prime_snarl_path", "anchor_A_prime_snarl_id", "anchor_A_prime_coverage",
    "anchor_B_prime_id", "anchor_B_prime_contig_start", "anchor_B_prime_contig_end",
    "anchor_B_prime_snarl_path", "anchor_B_prime_snarl_id", "anchor_B_prime_coverage",
    "flank_recovered",
    "snarls_between",
    "accepted_anchors_between", "shasta_dropped_count", "not_provided_count",
    "plot_path", "sv_category",
]

# Per-anchor counts EXCLUDE A and B themselves (by anchor_path). They cover
# anchors at snarl_ids in [snA, snB] that are not A and not B.
#
#   accepted_anchors_between : in AnchorsFromJson.csv AND accepted by Shasta
#                              (cov >= min). Dark-blue bars.
#   shasta_dropped_count     : in AnchorsFromJson.csv but discarded by Shasta
#                              (cov < min or marked discarded). Red bars.
#   not_provided_count       : NOT in AnchorsFromJson.csv (light-blue bars,
#                              typically dropped by upstream length filter).
#
# sv_category values (after applying A'/B' recovery when needed):
#   flank_missing             : effective A or B still missing after recovery
#   afj_unavailable           : the chunk's AnchorsFromJson.csv could not be
#                               loaded (e.g. failed Shasta run), so we can't
#                               tell which anchors were provided vs not
#   dropped_anchors_between   : >=1 anchor between A,B AND >=1 of them is in
#                               AnchorsFromJson.csv. Includes the case where
#                               those in-afj anchors are accepted-but-not-on-
#                               this-contig (dark blue) and the case where
#                               they are shasta-discarded (red).
#   not_provided_between      : >=1 anchor between A,B AND ALL of them are NOT
#                               in AnchorsFromJson.csv (only light-blue bars).
#                               Typically the upstream MIN_ANCHOR_LENGTH
#                               filter dropped them.
#   truly_adjacent            : no other anchors between A,B in extended.tsv
# flank_recovered values: "" (neither), "A", "B", or "A,B" — indicates that
# the primary-alignment anchor was missing and we substituted A'/B' from a
# non-primary anchor on the contig.


CLIP_SUFFIX_RE = re.compile(r"^(.*?)::clip_\d+_\d+$")


def parse_contig(contig):
    """Strip optional ``::clip_<start>_<end>`` suffix to recover the base
    Shasta chain contig name used in chunk<ID>.tsv.

    Note: ``contig_start``/``contig_end`` in the SV TSV are in the original
    chain frame (matching chunk<ID>.tsv), so no coordinate offset is applied;
    the suffix only records which sub-range of the chain survived clipping.
    """
    m = CLIP_SUFFIX_RE.match(contig)
    if m is None:
        return contig
    return m.group(1)


def chunk_id_of_contig(contig):
    """Chunk ID is the prefix before '#' (after stripping any clip suffix)."""
    base = parse_contig(contig)
    if "#" not in base:
        return None
    return base.split("#", 1)[0]


def load_chunk_anchor_tsv(path):
    """Return list of unique anchor rows from chunk<ID>.tsv, deduped on
    (contig, anchor_id_raw). When an anchor appears multiple times (one row
    per alignment), prefer the row with aln_type='P', otherwise keep any.
    The returned rows still carry the aln_type field so the caller can
    decide whether to filter to primary-only or include unmapped anchors.
    """
    by_key = {}
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for r in reader:
            key = (r["contig"], r["anchor_id_raw"])
            r["contig_start"] = int(r["contig_start"])
            r["contig_end"] = int(r["contig_end"])
            try:
                r["coverage"] = int(r["coverage"]) if r["coverage"] else None
            except ValueError:
                r["coverage"] = None
            existing = by_key.get(key)
            if existing is None or (
                existing.get("aln_type") != "P" and r.get("aln_type") == "P"
            ):
                by_key[key] = r
    return list(by_key.values())


def index_by_contig(anchor_rows, primary_only=False):
    """contig -> list of anchor rows sorted by contig_start, contig_end.
    If primary_only=True, keep only rows with aln_type='P'."""
    out = defaultdict(list)
    for r in anchor_rows:
        if primary_only and r.get("aln_type") != "P":
            continue
        out[r["contig"]].append(r)
    for k in out:
        out[k].sort(key=lambda x: (x["contig_start"], x["contig_end"]))
    return out


def find_flanking_anchors(contig_anchors, sv_start, sv_end):
    """Return (A, B) where:
       A = anchor with largest contig_end <= sv_start
       B = anchor with smallest contig_start >= sv_end
       Either may be None.
    """
    A, B = None, None
    for r in contig_anchors:
        if r["contig_end"] <= sv_start:
            if A is None or r["contig_end"] > A["contig_end"]:
                A = r
        if r["contig_start"] >= sv_end:
            if B is None or r["contig_start"] < B["contig_start"]:
                B = r
    return A, B


def load_extended_sizes(path):
    """Parse subgraph.anchors.json.subgraph.sizes.extended.tsv.

    Returns:
      by_path: anchor_path -> {snarl_id:int, coverage:int}
      by_snarl: snarl_id:int -> list of {anchor_path, coverage}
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
            entry = {"anchor_path": anchor_path, "coverage": cov}
            by_path[anchor_path] = {"snarl_id": snarl_id, "coverage": cov}
            by_snarl[snarl_id].append(entry)
    return by_path, by_snarl


DISCARDED_RE = re.compile(r"^Discarded\b", re.IGNORECASE)


def load_anchors_from_json(path):
    """Parse AnchorsFromJson.csv.

    Returns: anchor_path -> {shasta_id: str or None, discarded: bool,
                             reason: str or None, coverage: int or None}
    """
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
                        cov = None
                out[anchor_path] = {
                    "shasta_id": None, "discarded": True,
                    "reason": reason, "coverage": cov,
                }
            else:
                # Accepted: parts[1]=ID+, parts[2]=ID-
                shasta_id = None
                if len(parts) >= 2 and parts[1].endswith("+"):
                    shasta_id = parts[1][:-1]
                elif len(parts) >= 3 and parts[2].endswith("-"):
                    shasta_id = parts[2][:-1]
                out[anchor_path] = {
                    "shasta_id": shasta_id, "discarded": False,
                    "reason": None, "coverage": None,
                }
    return out


def plot_dropped_anchors(snarl_ids, by_snarl, afj, min_cov, title, out_path):
    """Grouped bar chart: x=snarl_id, one bar per anchor, y = read coverage
    from extended.tsv (bp_matched_reads).

    Bar colors:
      blue       = anchor provided to Shasta AND accepted (labeled with Shasta ID)
      red        = anchor provided to Shasta but discarded (e.g. cov < min_cov)
      lightblue  = anchor present in extended.tsv but NOT provided to Shasta
                   (filtered upstream, e.g. anchor length < threshold)
    """
    from matplotlib.patches import Patch

    n = len(snarl_ids)
    fig_w = max(8.0, n * 0.6 + 2)
    fig, ax = plt.subplots(figsize=(fig_w, 6))

    bar_w = 0.8  # total group width
    x_positions = list(range(n))

    for xi, sid in enumerate(snarl_ids):
        anchors = by_snarl.get(sid, [])
        if not anchors:
            continue
        anchors_sorted = sorted(anchors, key=lambda a: a["anchor_path"])
        k = len(anchors_sorted)
        group_start = xi - bar_w / 2
        sub_w = bar_w / max(k, 1)
        for j, a in enumerate(anchors_sorted):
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

    threshold_line = ax.axhline(min_cov, color="black", linestyle="--",
                                 linewidth=1,
                                 label=f"minAnchorCoverage = {min_cov}")
    ax.set_xticks(x_positions)
    ax.set_xticklabels([str(s) for s in snarl_ids], rotation=90, fontsize=8)
    ax.set_xlabel("snarl_id")
    ax.set_ylabel("read coverage")
    ax.set_title(title)
    legend_handles = [
        Patch(facecolor="tab:blue", edgecolor="black",
              label="accepted by Shasta"),
        Patch(facecolor="tab:red", edgecolor="black",
              label="discarded by Shasta (cov < min)"),
        Patch(facecolor="lightblue", edgecolor="black",
              label="not provided to Shasta (e.g. length < threshold)"),
        threshold_line,
    ]
    ax.legend(handles=legend_handles, loc="upper right", fontsize=8)
    plt.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sv-tsv", required=True)
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--anchor-dir", required=True)
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--plots-dir", required=True)
    ap.add_argument("--shasta-param", default="ShastaRun_p0.25_k16_c10")
    ap.add_argument("--min-cov", type=int, default=10)
    args = ap.parse_args()

    os.makedirs(args.plots_dir, exist_ok=True)

    # Cache per-chunk loaded data.
    chunk_cache = {}

    def load_chunk(chunk_id):
        if chunk_id in chunk_cache:
            return chunk_cache[chunk_id]
        anchor_tsv = os.path.join(args.anchor_dir, f"chunk{chunk_id}.tsv")
        ext_tsv = os.path.join(
            args.run_dir, chunk_id, "anchors",
            "subgraph.anchors.json.subgraph.sizes.extended.tsv",
        )
        afj_csv = os.path.join(
            args.run_dir, chunk_id, "shasta", args.shasta_param,
            "AnchorsFromJson.csv",
        )
        if not os.path.isfile(anchor_tsv):
            print(f"[chunk {chunk_id}] missing {anchor_tsv}", file=sys.stderr)
            chunk_cache[chunk_id] = None
            return None
        anchor_rows = load_chunk_anchor_tsv(anchor_tsv)
        contig_idx = index_by_contig(anchor_rows, primary_only=True)
        contig_idx_all = index_by_contig(anchor_rows, primary_only=False)
        by_path, by_snarl = ({}, {})
        if os.path.isfile(ext_tsv):
            by_path, by_snarl = load_extended_sizes(ext_tsv)
        else:
            print(f"[chunk {chunk_id}] missing {ext_tsv}", file=sys.stderr)
        afj = {}
        if os.path.isfile(afj_csv):
            afj = load_anchors_from_json(afj_csv)
        else:
            print(f"[chunk {chunk_id}] missing {afj_csv}", file=sys.stderr)
        chunk_cache[chunk_id] = {
            "contig_idx": contig_idx,
            "contig_idx_all": contig_idx_all,
            "by_path": by_path,
            "by_snarl": by_snarl,
            "afj": afj,
        }
        return chunk_cache[chunk_id]

    # Read SV TSV.
    with open(args.sv_tsv) as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        rows = list(reader)

    if ANCHOR_INSERT_AFTER not in header:
        print(f"ERROR: expected column '{ANCHOR_INSERT_AFTER}' in SV TSV header",
              file=sys.stderr)
        sys.exit(1)
    insert_at = header.index(ANCHOR_INSERT_AFTER) + 1

    new_header = header[:insert_at] + ANCHOR_COLUMNS + header[insert_at:]
    out_rows = []

    needed = ["contig", "contig_start", "contig_end", "chrom", "start", "end", "sv_type"]
    col_idx = {c: header.index(c) for c in needed if c in header}

    for raw in rows:
        # Pad if short.
        while len(raw) < len(header):
            raw.append("")
        contig = raw[col_idx["contig"]]
        base_contig = parse_contig(contig)
        chunk_id = chunk_id_of_contig(contig)
        try:
            sv_cs = int(raw[col_idx["contig_start"]])
            sv_ce = int(raw[col_idx["contig_end"]])
        except (ValueError, KeyError):
            sv_cs = sv_ce = None

        extra = {k: "" for k in ANCHOR_COLUMNS}

        if chunk_id and sv_cs is not None:
            data = load_chunk(chunk_id)
            if data is not None:
                contig_anchors = data["contig_idx"].get(base_contig, [])
                A, B = find_flanking_anchors(contig_anchors, sv_cs, sv_ce)
                by_path = data["by_path"]

                # Recovery: if A or B is missing, look in the all-anchors index
                # (includes anchors with no primary alignment / unmapped) for
                # the nearest anchor on the contig and call it A' or B'.
                A_prime = None
                B_prime = None
                if A is None or B is None:
                    contig_anchors_all = data["contig_idx_all"].get(base_contig, [])
                    A_all, B_all = find_flanking_anchors(
                        contig_anchors_all, sv_cs, sv_ce
                    )
                    if A is None:
                        A_prime = A_all
                    if B is None:
                        B_prime = B_all

                def fill(prefix, anchor):
                    if anchor is None:
                        return
                    extra[f"{prefix}_id"] = anchor["anchor_id_raw"]
                    extra[f"{prefix}_contig_start"] = str(anchor["contig_start"])
                    extra[f"{prefix}_contig_end"] = str(anchor["contig_end"])
                    extra[f"{prefix}_snarl_path"] = anchor["snarl_path"]
                    sn = by_path.get(anchor["snarl_path"], {})
                    if "snarl_id" in sn:
                        extra[f"{prefix}_snarl_id"] = str(sn["snarl_id"])
                    if anchor.get("coverage") is not None:
                        extra[f"{prefix}_coverage"] = str(anchor["coverage"])

                fill("anchor_A", A)
                fill("anchor_B", B)
                fill("anchor_A_prime", A_prime)
                fill("anchor_B_prime", B_prime)

                recovered = []
                if A_prime is not None:
                    recovered.append("A")
                if B_prime is not None:
                    recovered.append("B")
                extra["flank_recovered"] = ",".join(recovered)

                # Effective A/B for between-analysis: prefer original, fall
                # back to prime.
                eff_A = A if A is not None else A_prime
                eff_B = B if B is not None else B_prime

                # Step 3.1: find dropped/in-between anchors.
                if eff_A is not None and eff_B is not None:
                    snA = by_path.get(eff_A["snarl_path"], {}).get("snarl_id")
                    snB = by_path.get(eff_B["snarl_path"], {}).get("snarl_id")
                    if snA is not None and snB is not None:
                        lo, hi = sorted([snA, snB])
                        between_ids = sorted(
                            s for s in data["by_snarl"].keys() if lo <= s <= hi
                        )
                        # Tally per-anchor outcomes for snarls STRICTLY between
                        # snA and snB (exclusive). A's snarl and B's snarl are
                        # the endpoints and don't count toward "between".
                        afj = data["afj"]
                        accepted_between = 0  # in afj, accepted (dark blue)
                        shasta_dropped = 0    # in afj, discarded (red)
                        not_provided = 0      # not in afj (light blue)
                        for sid in between_ids:
                            if sid == lo or sid == hi:
                                continue
                            for a in data["by_snarl"][sid]:
                                cov = a["coverage"] or 0
                                if a["anchor_path"] not in afj:
                                    not_provided += 1
                                    continue
                                meta = afj[a["anchor_path"]]
                                if meta.get("discarded") or cov < args.min_cov:
                                    shasta_dropped += 1
                                else:
                                    accepted_between += 1
                        extra["snarls_between"] = str(len(between_ids))
                        extra["accepted_anchors_between"] = str(accepted_between)
                        extra["shasta_dropped_count"] = str(shasta_dropped)
                        extra["not_provided_count"] = str(not_provided)
                        in_afj_total = accepted_between + shasta_dropped

                        subdir = None
                        if not afj:
                            # No provided-vs-not-provided info; plot would be
                            # uniformly light-blue and misleading. Skip.
                            pass
                        elif in_afj_total > 0:
                            subdir = "dropped_anchors_between"
                        elif not_provided > 0:
                            subdir = "not_provided_between"
                        if subdir is not None:
                            sv_type = raw[col_idx.get("sv_type", -1)] if "sv_type" in col_idx else "SV"
                            chrom = raw[col_idx.get("chrom", -1)] if "chrom" in col_idx else "chr?"
                            sv_s = raw[col_idx.get("start", -1)] if "start" in col_idx else "?"
                            sv_e = raw[col_idx.get("end", -1)] if "end" in col_idx else "?"
                            safe_contig = (
                                contig.replace("/", "_").replace("#", "_").replace(":", "_")
                            )
                            fname = (
                                f"chunk{chunk_id}__{safe_contig}__"
                                f"{chrom}_{sv_s}_{sv_e}_{sv_type}.png"
                            )
                            subdir_path = os.path.join(args.plots_dir, subdir)
                            os.makedirs(subdir_path, exist_ok=True)
                            plot_path = os.path.join(subdir_path, fname)
                            title = (
                                f"Chunk {chunk_id}  contig {contig}  "
                                f"{sv_type} {chrom}:{sv_s}-{sv_e}  "
                                f"snarls {snA} -> {snB}  "
                                f"(accepted={accepted_between}, shasta_dropped="
                                f"{shasta_dropped}, not_provided={not_provided})"
                            )
                            plot_dropped_anchors(
                                between_ids, data["by_snarl"], afj,
                                args.min_cov, title, plot_path,
                            )
                            extra["plot_path"] = os.path.relpath(
                                plot_path, start=args.plots_dir
                            )

        # Determine sv_category from collected fields.
        def _int_or_zero(s):
            try:
                return int(s) if s else 0
            except ValueError:
                return 0

        eff_A_id = extra["anchor_A_id"] or extra["anchor_A_prime_id"]
        eff_B_id = extra["anchor_B_id"] or extra["anchor_B_prime_id"]
        eff_A_snarl = extra["anchor_A_snarl_id"] or extra["anchor_A_prime_snarl_id"]
        eff_B_snarl = extra["anchor_B_snarl_id"] or extra["anchor_B_prime_snarl_id"]

        # afj_unavailable: chunk's AnchorsFromJson.csv is missing/empty, so the
        # provided-vs-not-provided distinction can't be made.
        afj_loaded = bool(
            chunk_cache.get(chunk_id) and chunk_cache[chunk_id].get("afj")
        )

        accepted_n = _int_or_zero(extra["accepted_anchors_between"])
        dropped_n = _int_or_zero(extra["shasta_dropped_count"])
        not_provided_n = _int_or_zero(extra["not_provided_count"])
        in_afj_n = accepted_n + dropped_n

        if not eff_A_id or not eff_B_id:
            extra["sv_category"] = "flank_missing"
        elif not eff_A_snarl or not eff_B_snarl:
            extra["sv_category"] = "snarl_unknown"
        elif not afj_loaded:
            extra["sv_category"] = "afj_unavailable"
        elif in_afj_n > 0:
            extra["sv_category"] = "dropped_anchors_between"
        elif not_provided_n > 0:
            extra["sv_category"] = "not_provided_between"
        else:
            extra["sv_category"] = "truly_adjacent"

        new_row = (
            raw[:insert_at]
            + [extra[k] for k in ANCHOR_COLUMNS]
            + raw[insert_at:]
        )
        out_rows.append(new_row)

    with open(args.out_tsv, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(new_header)
        w.writerows(out_rows)

    cat_col = insert_at + ANCHOR_COLUMNS.index("sv_category")
    from collections import Counter
    counts = Counter(r[cat_col] for r in out_rows)
    print(f"Wrote {len(out_rows)} SV rows -> {args.out_tsv}")
    print("sv_category breakdown:")
    for k in ("dropped_anchors_between", "not_provided_between",
              "truly_adjacent", "afj_unavailable", "snarl_unknown",
              "flank_missing"):
        if counts.get(k):
            print(f"  {k}: {counts[k]}")


if __name__ == "__main__":
    main()
