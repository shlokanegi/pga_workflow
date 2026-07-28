#!/usr/bin/env python3
"""
Per-contig query→reference dot-plot with per-base error markers, one subplot
per alignment record (e.g. MAT primary on top, PAT secondary below) so you can
see haplotype switches as mismatch clusters that appear on one ref and vanish
on the other.

X-axis: forward query (contig) position.
Y-axis: target reference position (one subplot per target chromosome / alignment).

Plot elements (driven by the cs tag, falls back to the cg CIGAR):
  - thin gray polyline along the alignment trajectory (one segment per match run)
  - red dot (•)        per substitution      (`*xy` ops in cs / `X` in CIGAR)
  - green triangle (▲) per insertion         (`+seq` ops / `I` in CIGAR)
  - blue square (■)    per deletion          (`-seq` ops / `D` in CIGAR)

Usage:
  python plot_alignment_dotplot_with_errors.py \\
      --paf      .../shasta2_to_hg002.paf \\
      --contig   89958 \\
      --out-png  /tmp/89958_MAT_vs_PAT.png \\
      [--target-chroms chr1_MATERNAL,chr1_PATERNAL]
      [--query-region 580000-620000]   # zoom on a region of the contig
      [--max-alignments 4]
"""

import argparse
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection


def parse_cs_ops(cs):
    """Yield (op, length) tuples walking the minimap2 short-form cs tag.
    op is one of 'M' (match run), 'X' (substitution), 'I' (insertion), 'D' (deletion)."""
    i, L = 0, len(cs)
    while i < L:
        c = cs[i]
        if c == ':':
            i += 1; j = i
            while j < L and cs[j].isdigit(): j += 1
            yield 'M', int(cs[i:j])
            i = j
        elif c == '*':
            yield 'X', 1
            i += 3
        elif c == '+':
            i += 1; j = i
            while j < L and cs[j].isalpha(): j += 1
            yield 'I', j - i
            i = j
        elif c == '-':
            i += 1; j = i
            while j < L and cs[j].isalpha(): j += 1
            yield 'D', j - i
            i = j
        else:
            i += 1


def parse_cigar_ops(cigar):
    """Yield (op, length) walking a CIGAR. =/X give M/X; M without =/X is treated as M."""
    n = 0
    i, L = 0, len(cigar)
    while i < L:
        if cigar[i].isdigit():
            n = n * 10 + (ord(cigar[i]) - ord('0'))
            i += 1
        else:
            op = cigar[i]; i += 1
            mapped = {"M": "M", "=": "M", "X": "X", "I": "I", "D": "D",
                      "N": "D", "S": None, "H": None, "P": None}.get(op)
            if mapped is not None:
                yield mapped, n
            n = 0


def walk_alignment(ops_iter, qstart, qend, tstart, strand):
    """Walk the alignment in REF-forward order (which is how both cs and CIGAR are recorded).

    Yields (op, q_before, q_after, r_before, r_after) with q positions ALWAYS in forward
    query coordinates. For '-' strand, q walks BACKWARD (starts at qend, decreases) — that
    way the dot-plot's diagonal naturally slopes negative for reverse-strand alignments.
    """
    q_step = 1 if strand == '+' else -1
    q_pos = qstart if strand == '+' else qend
    r_pos = tstart
    for op, length in ops_iter:
        if op == 'M':
            q_after = q_pos + length * q_step
            r_after = r_pos + length
            yield op, q_pos, q_after, r_pos, r_after
            q_pos, r_pos = q_after, r_after
        elif op == 'X':
            q_after = q_pos + q_step
            r_after = r_pos + 1
            yield op, q_pos, q_after, r_pos, r_after
            q_pos, r_pos = q_after, r_after
        elif op == 'I':
            q_after = q_pos + length * q_step
            yield op, q_pos, q_after, r_pos, r_pos
            q_pos = q_after
        elif op == 'D':
            r_after = r_pos + length
            yield op, q_pos, q_pos, r_pos, r_after
            r_pos = r_after


def parse_paf_records(paf_path, contig, target_chroms=None):
    records = []
    with open(paf_path) as f:
        for line in f:
            ff = line.rstrip("\n").split("\t")
            if len(ff) < 12: continue
            if ff[0] != contig: continue
            target = ff[5]
            if target_chroms and target not in target_chroms: continue
            cs = None; cg = None; tp = "P"
            for tag in ff[12:]:
                if tag.startswith("cs:Z:"): cs = tag[5:]
                elif tag.startswith("cg:Z:"): cg = tag[5:]
                elif tag.startswith("tp:A:"): tp = tag[5:]
            if cs is None and cg is None: continue
            records.append({
                "qname": ff[0], "qlen": int(ff[1]),
                "qstart": int(ff[2]), "qend": int(ff[3]),
                "strand": ff[4], "tname": target,
                "tstart": int(ff[7]), "tend": int(ff[8]),
                "mapq": int(ff[11]), "tp": tp,
                "cs": cs, "cigar": cg,
            })
    return records


def collect_plot_data(rec):
    """Walk the alignment, return (match_segments, x_pts, i_pts, d_pts)."""
    if rec["cs"] is not None:
        ops_iter = parse_cs_ops(rec["cs"])
    else:
        ops_iter = parse_cigar_ops(rec["cigar"])

    match_segments = []
    x_pts = []
    i_pts = []
    d_pts = []
    for op, q0, q1, r0, r1 in walk_alignment(ops_iter, rec["qstart"], rec["qend"],
                                              rec["tstart"], rec["strand"]):
        if op == 'M':
            match_segments.append(((q0, r0), (q1, r1)))
        elif op == 'X':
            x_pts.append((q0, r0))
        elif op == 'I':
            i_pts.append((q0, r0))
        elif op == 'D':
            d_pts.append((q0, r0))
    return match_segments, x_pts, i_pts, d_pts


def plot_records(records, out_path, query_region=None, ref_region=None, title=None):
    n = len(records)
    fig, axes = plt.subplots(n, 1, figsize=(14, 4 * n + 1), sharex=True,
                              squeeze=False)
    axes = axes[:, 0]

    for ax, rec in zip(axes, records):
        match_segments, x_pts, i_pts, d_pts = collect_plot_data(rec)

        # Draw the alignment trajectory via LineCollection (cheap even for ~10k segments).
        lc = LineCollection(match_segments, colors="gray", linewidths=0.6, alpha=0.7)
        ax.add_collection(lc)

        if x_pts:
            qs, rs = zip(*x_pts)
            ax.scatter(qs, rs, c="red", s=18, marker="o",
                       label=f"X mismatch (n={len(x_pts):,})", zorder=3,
                       edgecolors="none")
        if i_pts:
            qs, rs = zip(*i_pts)
            ax.scatter(qs, rs, c="green", s=28, marker="^",
                       label=f"insertion (n={len(i_pts):,})", zorder=2,
                       alpha=0.25, edgecolors="none")
        if d_pts:
            qs, rs = zip(*d_pts)
            ax.scatter(qs, rs, c="blue", s=22, marker="s",
                       label=f"deletion  (n={len(d_pts):,})", zorder=2,
                       alpha=0.25, edgecolors="none")

        # Set sensible default limits from the alignment span.
        x_lo, x_hi = (rec["qstart"], rec["qend"])
        y_lo, y_hi = (rec["tstart"], rec["tend"])
        if query_region:
            x_lo, x_hi = query_region
        if ref_region and ref_region[0] == rec["tname"]:
            y_lo, y_hi = ref_region[1], ref_region[2]
        ax.set_xlim(x_lo, x_hi)
        ax.set_ylim(y_lo, y_hi)

        ax.set_title(
            f"{rec['qname']} → {rec['tname']}  "
            f"tp={rec['tp']}  strand={rec['strand']}  mapq={rec['mapq']}  "
            f"q[{rec['qstart']:,}-{rec['qend']:,}]  r[{rec['tstart']:,}-{rec['tend']:,}]"
        )
        ax.set_ylabel(f"{rec['tname']} position")
        ax.legend(loc="upper left", fontsize=9, framealpha=0.85)
        ax.grid(True, alpha=0.25)

    axes[-1].set_xlabel(f"{records[0]['qname']} query position (forward strand)")
    if title:
        fig.suptitle(title, y=1.005)
    plt.tight_layout()
    fig.savefig(out_path, dpi=120, bbox_inches="tight")
    plt.close(fig)


def _parse_region(s):
    """Parse 'CHR:START-END' or 'START-END'. Returns tuple or None."""
    if s is None: return None
    if ":" in s:
        chrom, span = s.split(":", 1)
    else:
        chrom, span = None, s
    lo, hi = span.replace(",", "").split("-")
    lo, hi = int(lo), int(hi)
    return (chrom, lo, hi) if chrom is not None else (lo, hi)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--paf", required=True, help="PAF file with cs and/or cg tags.")
    ap.add_argument("--contig", required=True, help="Query contig name to plot.")
    ap.add_argument("--out-png", required=True)
    ap.add_argument("--target-chroms", default=None,
                    help="Comma-separated ref chromosomes to keep "
                         "(e.g. 'chr1_MATERNAL,chr1_PATERNAL'). Default: all.")
    ap.add_argument("--max-alignments", type=int, default=None,
                    help="Cap on number of alignments to plot.")
    ap.add_argument("--query-region", default=None,
                    help="Zoom X-axis to 'START-END' on the contig (forward coords).")
    ap.add_argument("--ref-region", default=None,
                    help="Zoom Y-axis to 'CHR:START-END' for the matching subplot.")
    ap.add_argument("--title", default=None)
    args = ap.parse_args()

    target_chroms = set(args.target_chroms.split(",")) if args.target_chroms else None
    records = parse_paf_records(args.paf, args.contig, target_chroms)
    if not records:
        print(f"No alignment records found for contig {args.contig!r}"
              + (f" on chroms {target_chroms}" if target_chroms else ""),
              file=sys.stderr)
        sys.exit(1)
    if args.max_alignments:
        records = records[:args.max_alignments]

    qregion = _parse_region(args.query_region)
    rregion = _parse_region(args.ref_region)

    print(f"Plotting {len(records)} alignment(s) for contig {args.contig}:",
          file=sys.stderr)
    for r in records:
        print(f"  → {r['tname']:<20s}  tp={r['tp']}  strand={r['strand']}  "
              f"mapq={r['mapq']:>3d}  q[{r['qstart']:,}-{r['qend']:,}]  "
              f"r[{r['tstart']:,}-{r['tend']:,}]", file=sys.stderr)

    plot_records(records, args.out_png,
                 query_region=qregion, ref_region=rregion,
                 title=args.title or f"{args.contig}: query→ref with per-base errors")
    print(f"Wrote {args.out_png}", file=sys.stderr)


if __name__ == "__main__":
    main()
