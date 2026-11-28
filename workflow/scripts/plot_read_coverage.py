#!/usr/bin/env python3
"""
Read-coverage track for a chunk's giraffe alignment (query/subgraph.gaf).

Idea: a region where reads don't map with mapq > 0 is a dead zone — no hope of anchors
there. This streams the chunk GAF, keeps reads with mapq >= --min-mapq, and computes
SPANNING coverage (read depth) along the graph's node-id axis: each read contributes +1
across the span of its alignment (its first..last node id in the path), so a coverage
dip = a stretch that few/no confident reads cross.

Node id is used as the linear coordinate — in these reference-based pangenome subgraphs
node ids increase monotonically along the backbone, so node-id order ≈ genomic order for
the chunk (it is a proxy, not basepairs).

Outputs:
  --out-tsv : bin_index, node_start, node_end, coverage
  --out-png : coverage vs node-id, median line, dropout regions shaded red

GAF columns used (1-based): 6 = path (>n>n<n...), 12 = mapq.
"""
import argparse
import re
import statistics
import sys

_FIRST = re.compile(r"[<>](\d+)")   # first node id, anchored at the start of the path


def stream_footprints(gaf_path, min_mapq):
    """Yield (rmin, rmax) node-id span for each read passing the mapq filter.

    Only the FIRST and LAST node id of the path are needed (the read's graph endpoints =
    its footprint). Both are extracted in O(len) with an anchored match + rfind — never a
    ``$``-anchored regex, which backtracks O(n^2) on the ~45 kB path strings."""
    total = kept = 0
    with open(gaf_path) as f:
        for line in f:
            total += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            mapq_str = fields[11]
            if not mapq_str.isdigit() or int(mapq_str) < min_mapq:
                continue
            path = fields[5]
            m1 = _FIRST.match(path)
            if not m1:
                continue
            sep = max(path.rfind("<"), path.rfind(">"))  # last orientation mark
            tail = path[sep + 1:]
            if not tail.isdigit():
                continue
            a, b = int(m1.group(1)), int(tail)
            kept += 1
            yield (a, b) if a <= b else (b, a)
    stream_footprints.total = total
    stream_footprints.kept = kept


def compute_coverage(footprints, bins, clip):
    """Spanning coverage per node-id bin via a difference array.

    The axis range is set to the [clip, 1-clip] percentiles of read endpoints, not the raw
    min/max — otherwise a single outlier read (e.g. one that touches a high-id alt/variant
    node) stretches the axis and fabricates a long low-coverage 'dropout' tail. Footprints
    that fall outside the clipped range still contribute coverage up to the boundary."""
    lows = sorted(a for a, _ in footprints)
    highs = sorted(b for _, b in footprints)
    n = len(footprints)
    gmin = lows[min(n - 1, int(clip * n))]
    gmax = highs[min(n - 1, int((1 - clip) * n))]
    if gmax <= gmin:                      # degenerate -> fall back to raw range
        gmin, gmax = lows[0], highs[-1]
    span = max(gmax - gmin, 1)
    width = span / bins
    diff = [0] * (bins + 1)
    clipped = 0
    for a, b in footprints:
        if a < gmin or b > gmax:
            clipped += 1
        ca = min(max(a, gmin), gmax)
        cb = min(max(b, gmin), gmax)
        i0 = min(bins - 1, int((ca - gmin) / width))
        i1 = min(bins - 1, int((cb - gmin) / width))
        diff[i0] += 1
        diff[i1 + 1] -= 1
    cov, run = [], 0
    for d in diff[:bins]:
        run += d
        cov.append(run)
    node_starts = [int(gmin + i * width) for i in range(bins)]
    node_ends = [int(gmin + (i + 1) * width) for i in range(bins)]
    return gmin, gmax, width, node_starts, node_ends, cov, clipped


def merge_dropouts(node_starts, node_ends, cov, thresh):
    """Contiguous bins with coverage <= thresh -> (node_start, node_end, min_cov) regions."""
    regions, i, n = [], 0, len(cov)
    while i < n:
        if cov[i] <= thresh:
            j = i
            while j + 1 < n and cov[j + 1] <= thresh:
                j += 1
            regions.append((node_starts[i], node_ends[j], min(cov[i:j + 1])))
            i = j + 1
        else:
            i += 1
    return regions


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gaf", required=True, help="chunk query/subgraph.gaf")
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-png", required=True)
    ap.add_argument("--min-mapq", type=int, default=1, help="keep reads with mapq >= this (default 1 => mapq>0)")
    ap.add_argument("--bins", type=int, default=1000)
    ap.add_argument("--dropout-frac", type=float, default=0.25,
                    help="shade bins with coverage < this fraction of the median (default 0.25)")
    ap.add_argument("--clip", type=float, default=0.005,
                    help="set the node-id axis to the [clip, 1-clip] percentiles of read "
                         "endpoints, so outlier reads don't fabricate dropout tails (default 0.005)")
    ap.add_argument("--title", default=None)
    args = ap.parse_args()

    footprints = list(stream_footprints(args.gaf, args.min_mapq))
    total, kept = stream_footprints.total, stream_footprints.kept
    print(f"[read-coverage] reads: {total} total, {kept} kept (mapq >= {args.min_mapq})", file=sys.stderr)
    if not footprints:
        # still write empty outputs so the rule succeeds deterministically
        open(args.out_tsv, "w").write("bin\tnode_start\tnode_end\tcoverage\n")
        _write_empty_png(args.out_png, args.title or args.gaf)
        print("[read-coverage] no reads passed the filter — wrote empty outputs", file=sys.stderr)
        return

    gmin, gmax, width, node_starts, node_ends, cov, clipped = compute_coverage(
        footprints, args.bins, args.clip)
    med = statistics.median(cov)
    thresh = max(0, args.dropout_frac * med)
    dropouts = merge_dropouts(node_starts, node_ends, cov, thresh)

    with open(args.out_tsv, "w") as f:
        f.write("bin\tnode_start\tnode_end\tcoverage\n")
        for i in range(args.bins):
            f.write(f"{i}\t{node_starts[i]}\t{node_ends[i]}\t{cov[i]}\n")

    print(f"[read-coverage] node-id axis {gmin}..{gmax} (clip {args.clip}; {clipped} reads "
          f"extend beyond)  bins={args.bins}  median_cov={med:.0f}  min_cov={min(cov)}  "
          f"max_cov={max(cov)}", file=sys.stderr)
    print(f"[read-coverage] {len(dropouts)} dropout region(s) (cov <= {thresh:.1f}):", file=sys.stderr)
    for ns, ne, mc in dropouts[:20]:
        print(f"    nodes {ns}..{ne}  (min cov {mc})", file=sys.stderr)

    _plot(node_starts, cov, med, thresh, dropouts, args.out_png,
          args.title or args.gaf, args.min_mapq, kept, total)
    print(f"[read-coverage] wrote {args.out_tsv} and {args.out_png}", file=sys.stderr)


def _plot(node_starts, cov, med, thresh, dropouts, out_png, title, min_mapq, kept, total):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(16, 4))
    ax.fill_between(node_starts, cov, step="post", color="#4a7fb5", alpha=0.85, linewidth=0)
    ax.axhline(med, color="#333", ls="--", lw=1, label=f"median = {med:.0f}")
    if thresh > 0:
        ax.axhline(thresh, color="#d00000", ls=":", lw=1, label=f"dropout < {thresh:.0f}")
    for ns, ne, _mc in dropouts:
        ax.axvspan(ns, ne, color="#d00000", alpha=0.18, linewidth=0)
    ax.set_xlabel("graph node id  (≈ genomic position along the chunk)")
    ax.set_ylabel(f"read coverage (mapq ≥ {min_mapq})")
    ax.set_ylim(bottom=0)
    ax.set_title(f"{title}\nreads kept {kept}/{total};  {len(dropouts)} dropout region(s) shaded red",
                 fontsize=9)
    ax.legend(loc="upper right", fontsize=8)
    ax.margins(x=0)
    fig.tight_layout()
    fig.savefig(out_png, dpi=130)
    plt.close(fig)


def _write_empty_png(out_png, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(16, 4))
    ax.text(0.5, 0.5, "no reads passed the mapq filter", ha="center", va="center")
    ax.set_title(title, fontsize=9)
    fig.savefig(out_png, dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    main()
