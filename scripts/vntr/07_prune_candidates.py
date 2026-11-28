#!/usr/bin/env python3
"""Stage 7: per-anchor misplacement inside VNTR clusters -> conservative drop lists.

For every VNTR cluster the flanks L and R are chosen as in stage 4 (best-spanned pair of slot-agnostic
pin groups). Every read instance of a cluster anchor is measured from the NEARER flank the read
carries (offset - offset(L), or offset(R) - offset), so ONT length noise accumulates over at most
half the repeat. Instances are grouped by (anchor, flank side, read haplotype); each group's median
is where "the reads" put that anchor, and an instance is MISPLACED when it deviates from that median
by more than

    tau(d) = max(--tau-floor, --tau-mult * background MAD threshold at distance d)

with the background thresholds taken from stage 3's baseline.tsv. An anchor's misplacement rate is
misplaced / evaluated instances.

Drop levels (flank pin groups are never dropped; nothing outside VNTR clusters is touched):
  L1  conservative: anchors of LONG VNTR clusters with >= --min-eval evaluated instances and a
      misplacement rate >= --drop-rate. Anchors that cannot be evaluated are KEPT.
  L2  interior:     every member anchor of a LONG VNTR cluster.
A cluster is LONG when max(median L..R read span, CHM13 span) >= --vntr-min-span (default: --min-span;
0 makes every VNTR cluster long, so L2 drops the interior of every VNTR cluster).

--selfmatch-het-per-kb N (off by default) adds to the interior list the member anchors of every
self-match-only cluster (repetitive but positionally stable, so not a VNTR cluster) whose CHM13 span is
>= --min-span and which holds >= N het sites per kb of that span (a het site: a snarl with an anchor on
slot 1). Their flank candidates are kept. On chr20 such clusters are where vg-call's het sites follow
panel paths through a repeat HG002's own sequence is missing from (e.g. the 1.89 Mb VNTR); listed in
prune_selfmatch_dense<tag>.tsv.

--array-min-stutter T (off by default; needs --array-bed and --censat-bed) adds to the interior list every
anchor whose CHM13 position lies inside a long tandem-repeat array (--array-bed, e.g. GIAB CHM13
AllTandemRepeats >= 10 kb; pieces closer than --array-merge-gap merged; arrays touching --censat-bed left
out) that holds a VNTR-detection cluster of any class with max stutter >= T. Such arrays have long units
(kb) that the +/-500 bp self-match cannot see, and the high stutter is reads disagreeing on the array's
length: HG002 carries copies the graph lacks, reads from them are pinned to the graph's copies, and the
assembly collapses (chr1 2.09 Mb in run09: 128 + 38 kb deleted, phase switch). Anchors outside the array
are kept. Listed in prune_arrays<tag>.tsv.

--scatter-min-delta D (off by default; uses --censat-bed) adds to the interior list the anchors inside "scattered
length" windows: reads agree on an extra or missing length but each read puts it in a DIFFERENT anchor edge (the
read's alignment places the extra repeat units anywhere along a repeat), so no edge sees more than a read or two
disagree and shasta2's per-edge consensus drops the length (chr1 2.42 Mb in run15: 6 MAT reads carry +3.7 kb of
40-bp VNTR units, each in another edge, and the Final contig misses all of it). Per read, each pair of consecutive
pins (a, b) gives delta = its distance - the edge's median distance (edges.npz; with --scatter-ref graph, the CHM13 path
distance between the two anchors when both are placed on the path); an outlier has |delta| >= D on an
edge with >= --scatter-min-edge-reads reads and is not undone by the read's previous or next edge (one misplaced
pin, the VNTR rules' business). Outliers are linked along CHM13 (gap <= --scatter-link). In each group, the largest
set of outliers of one sign and similar size (within max(15 bp, 15%)) whose reads' summed delta over the whole
window equals that size must hold >= --scatter-min-reads reads on >= --scatter-min-edges edges; every anchor
strictly inside the window's CHM13 span is dropped (its two outermost pins are kept). Windows touching cenSat are
left alone. Listed in prune_scatter<tag>.tsv.

Calibration: the same rule applied to background edges (both ends outside GIAB TR/HP/segdup) -- the
fraction whose per-read distances would count as misplaced at the same rate. That is the rule's
false-drop rate where nothing is wrong.

Outputs: prune_candidates.tsv (per anchor), prune_clusters.tsv (per cluster),
         drop_<tag>.txt (L1) / drop_interior.txt (L2), prune_summary_<tag>.json
"""

import argparse
import json
import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import log, write_tsv  # noqa: E402

BIN_EDGES = [0, 5, 20, 50, 100, 200, 500, 1000, 2000, 5000, np.inf]


def read_tsv(path):
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        return h, [l.rstrip("\n").split("\t") for l in fh]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-dir", required=True)
    ap.add_argument("--filtered-meta", default="",
                    help="optional anchor_meta.tsv of the set that feeds shasta2; only used for the "
                         "reaches_shasta2 statistics, never for choosing drops (so pruning can run "
                         "before the filters in a workflow)")
    ap.add_argument("--out-dir", default="", help="where outputs go (default: --in-dir)")
    ap.add_argument("--min-span", type=int, default=1000)
    ap.add_argument("--vntr-min-span", type=int, default=None,
                    help="span from which a VNTR cluster is LONG (default: --min-span); the self-match-only rule "
                         "keeps --min-span")
    ap.add_argument("--tau-floor", type=float, default=10.0)
    ap.add_argument("--tau-mult", type=float, default=4.0)
    ap.add_argument("--min-eval", type=int, default=5)
    ap.add_argument("--drop-rate", type=float, default=0.25)
    ap.add_argument("--tag", default="", help="suffix for outputs, e.g. P50 -> drop_P50.txt, prune_summary_P50.json")
    ap.add_argument("--array-min-stutter", type=float, default=0.0,
                    help="also drop (interior list) every anchor inside a long tandem-repeat array holding a "
                         "cluster with max stutter >= this (0 = off)")
    ap.add_argument("--array-bed", default="", help="CHM13 tandem-repeat arrays (BED, .gz ok)")
    ap.add_argument("--censat-bed", default="", help="CHM13 cenSat BED; arrays touching it are left out")
    ap.add_argument("--array-merge-gap", type=int, default=100)
    ap.add_argument("--scatter-min-delta", type=float, default=0.0,
                    help="also drop (interior list) the anchors inside scattered-length windows (0 = off; needs --censat-bed)")
    ap.add_argument("--scatter-ref", choices=("median", "graph"), default="median",
                    help="what a read's pair distance is compared with: the edge's median over all reads, or the CHM13 path "
                         "distance between the two anchors where both are placed on the path (median otherwise)")
    ap.add_argument("--scatter-min-reads", type=int, default=3)
    ap.add_argument("--scatter-min-edges", type=int, default=2)
    ap.add_argument("--scatter-min-edge-reads", type=int, default=4)
    ap.add_argument("--scatter-link", type=float, default=2000.0)
    ap.add_argument("--scatter-max-window", type=float, default=20000.0)
    ap.add_argument("--scatter-hom-only", action="store_true",
                    help="drop only homozygous anchors (snarls with slot 0 only) inside a window: het anchors carry the "
                         "phasing shasta2 needs, hom anchors only split the length change across edges")
    ap.add_argument("--scatter-max-span", type=float, default=0.0,
                    help="largest CHM13 span of a window (0 = no limit): a real scattered allele sits in one repeat")
    ap.add_argument("--selfmatch-het-per-kb", type=float, default=0.0,
                    help="also drop (interior list) members of long self-match-only clusters with >= this many "
                         "het sites per kb of CHM13 span (0 = off)")
    args = ap.parse_args()
    vntr_min_span = args.min_span if args.vntr_min_span is None else args.vntr_min_span
    sfx = f"_{args.tag}" if args.tag else ""
    d = args.in_dir

    base = read_tsv(os.path.join(d, "baseline.tsv"))[1]
    thr_bins = np.array([float(r[3]) for r in base])

    def tau(dist):
        b = np.digitize(np.abs(dist), BIN_EDGES[1:-1])
        return np.maximum(args.tau_floor, args.tau_mult * thr_bins[b])

    ah, arows = read_tsv(os.path.join(d, "anchors_scored.tsv"))
    ai = {k: i for i, k in enumerate(ah)}
    N = len(arows)
    name = [r[ai["name"]] for r in arows]
    snarl = [r[ai["snarl"]] for r in arows]
    node = [r[ai["node"]] for r in arows]
    slot = np.array([int(r[ai["slot"]]) for r in arows])
    in_bg = np.array([int(r[ai["in_background"]]) for r in arows], dtype=bool)
    het = {snarl[i] for i in range(N) if slot[i] >= 1}
    pin_group = defaultdict(list)
    for i in range(N):
        pin_group[(snarl[i], node[i])].append(i)
    surv, have_surv = set(), bool(args.filtered_meta)
    if have_surv:
        with open(args.filtered_meta) as fh:
            next(fh)
            for line in fh:
                surv.add(line.split("\t", 1)[0])
    out_dir = args.out_dir or d
    os.makedirs(out_dir, exist_ok=True)

    I = np.load(os.path.join(d, "instances.npz"))
    R, O, A = I["read"], I["offset"], I["anchor"]
    by_a = np.argsort(A, kind="stable")
    a_lo = np.searchsorted(A[by_a], np.arange(N))
    a_hi = np.searchsorted(A[by_a], np.arange(N), side="right")
    nr = int(R.max()) + 1
    r_lo = np.searchsorted(R, np.arange(nr))
    r_hi = np.searchsorted(R, np.arange(nr), side="right")

    def group_offsets(a):
        return {int(R[j]): int(O[j]) for g in pin_group[(snarl[a], node[a])] for j in by_a[a_lo[g]:a_hi[g]]}

    ch, crows = read_tsv(os.path.join(d, "clusters.tsv"))
    ci = {k: i for i, k in enumerate(ch)}

    per_anchor = {}          # idx -> dict
    crow_out = []
    for r in crows:
        if r[ci["class"]] != "vntr":
            continue
        cid = int(r[ci["cluster"]])
        mem = [int(x) for x in r[ci["members"]].split(",")]
        mset = set(mem)
        Lc = [] if r[ci["flank_L_cands"]] == "." else [int(x) for x in r[ci["flank_L_cands"]].split(",")]
        Rc = [] if r[ci["flank_R_cands"]] == "." else [int(x) for x in r[ci["flank_R_cands"]].split(",")]
        chm_span = 0 if r[ci["span_bp"]] == "." else int(r[ci["span_bp"]])
        best = None
        for l_ in Lc or [-1]:
            gl = group_offsets(l_) if l_ >= 0 else {}
            for r_ in Rc or [-1]:
                gr = group_offsets(r_) if r_ >= 0 else {}
                sp = [x for x in gl if x in gr and gr[x] > gl[x]]
                if best is None or len(sp) > len(best[4]):
                    best = (l_, r_, gl, gr, sp)
        L, Rr, gl, gr, sp = best
        flank_set = (set(pin_group[(snarl[L], node[L])]) if L >= 0 else set()) | \
                    (set(pin_group[(snarl[Rr], node[Rr])]) if Rr >= 0 else set())
        spans = [gr[x] - gl[x] for x in sp]
        med_span = float(np.median(spans)) if spans else 0.0
        long_ = max(med_span, chm_span) >= vntr_min_span

        # read haplotype from het snarls between the flanks it carries
        def hap(rd):
            lo_o = gl.get(rd, -10 ** 9)
            hi_o = gr.get(rd, 10 ** 9)
            seen = {}
            for j in range(r_lo[rd], r_hi[rd]):
                a = int(A[j])
                if snarl[a] in het and lo_o - 500 <= O[j] <= hi_o + 500:
                    seen[snarl[a]] = slot[a]
            v = list(seen.values())
            if not v:
                return "u"
            f1 = sum(1 for x in v if x == 1) / len(v)
            return "B" if f1 >= 0.7 else ("A" if f1 <= 0.3 else "m")
        hcache = {}
        # instances of members, measured from the nearer flank the read carries
        groups = defaultdict(list)   # (anchor, side, hap) -> [(rel, dist)]
        for m in mem:
            if m in flank_set:
                continue
            for j in by_a[a_lo[m]:a_hi[m]]:
                rd, o = int(R[j]), int(O[j])
                cand = []
                if rd in gl:
                    cand.append(("L", o - gl[rd]))
                if rd in gr:
                    cand.append(("R", gr[rd] - o))
                if not cand:
                    continue
                side, rel = min(cand, key=lambda t: abs(t[1]))
                if rd not in hcache:
                    hcache[rd] = hap(rd)
                groups[(m, side, hcache[rd])].append(rel)
        ev = defaultdict(int)
        mis = defaultdict(int)
        for (m, side, h_), rels in groups.items():
            if len(rels) < 3:
                continue
            rels = np.array(rels, dtype=float)
            med = np.median(rels)
            ev[m] += len(rels)
            mis[m] += int((np.abs(rels - med) > tau(med)).sum())
        n_l1 = n_l2 = s_l1 = s_l2 = n_ev = 0
        for m in mem:
            if m in flank_set:
                continue
            rate = mis[m] / ev[m] if ev[m] else None
            l1 = long_ and ev[m] >= args.min_eval and rate is not None and rate >= args.drop_rate
            l2 = long_
            ss = name[m] in surv
            per_anchor[m] = (cid, long_, ev[m], mis[m], rate, ss, l1, l2)
            n_ev += ev[m] >= args.min_eval
            n_l1 += l1
            n_l2 += l2
            s_l1 += l1 and ss
            s_l2 += l2 and ss
        crow_out.append((cid, int(long_), int(med_span), chm_span, len(sp), len(mem), n_ev, n_l1, n_l2, s_l1, s_l2,
                         name[L] if L >= 0 else None, name[Rr] if Rr >= 0 else None))

    # ---- dense self-match-only clusters (--selfmatch-het-per-kb) ---------------------------------
    sm_rows, sm_drop = [], set()
    if args.selfmatch_het_per_kb > 0:
        for r in crows:
            if r[ci["class"]] != "selfmatch_only" or r[ci["span_bp"]] == ".":
                continue
            span = int(r[ci["span_bp"]])
            if span < args.min_span:
                continue
            mem = [int(x) for x in r[ci["members"]].split(",")]
            het_sites = {snarl[m] for m in mem if snarl[m] in het}
            per_kb = len(het_sites) / (span / 1000)
            if per_kb < args.selfmatch_het_per_kb:
                continue
            flank = set()
            for col in ("flank_L_cands", "flank_R_cands"):
                if r[ci[col]] != ".":
                    for f_ in r[ci[col]].split(","):
                        flank |= set(pin_group[(snarl[int(f_)], node[int(f_)])])
            drop = [m for m in mem if m not in flank]
            sm_drop.update(drop)
            sm_rows.append((int(r[ci["cluster"]]), r[ci["start"]], r[ci["end"]], span, len(mem), len(het_sites),
                            round(per_kb, 3), len(drop)))
    write_tsv(os.path.join(out_dir, f"prune_selfmatch_dense{sfx}.tsv"),
              ["cluster", "chm13_start", "chm13_end", "chm13_span", "n_members", "het_sites", "het_per_kb", "n_drop"],
              sorted(sm_rows))

    # ---- long tandem-repeat arrays with high stutter (--array-min-stutter) -----------------------
    arr_rows, arr_drop = [], set()
    if args.array_min_stutter > 0:
        if not (args.array_bed and args.censat_bed):
            sys.exit("--array-min-stutter needs --array-bed and --censat-bed")
        import gzip
        chrom = next((r[ci["chrom"]] for r in crows if r[ci["chrom"]] not in ("", ".")), None)

        def read_bed(path):
            op = gzip.open if path.endswith(".gz") else open
            with op(path, "rt") as fh:
                return sorted((int(f[1]), int(f[2])) for f in (l.split("\t") for l in fh)
                              if len(f) >= 3 and f[0] == chrom and f[1].isdigit())
        arrays = []
        for a, b in read_bed(args.array_bed):
            if arrays and a - arrays[-1][1] <= args.array_merge_gap:
                arrays[-1][1] = max(arrays[-1][1], b)
            else:
                arrays.append([a, b])
        cen = read_bed(args.censat_bed)
        arrays = [x for x in arrays if not any(c0 < x[1] and c1 > x[0] for c0, c1 in cen)]
        placed = [r for r in crows if r[ci["start"]] != "."]
        flagged = []
        for a, b in arrays:
            st = [float(r[ci["max_stutter"]]) for r in placed if int(r[ci["start"]]) < b and int(r[ci["end"]]) > a]
            if st and max(st) >= args.array_min_stutter:
                flagged.append((a, b, max(st)))
        if flagged:
            import bisect
            starts = [a for a, _, _ in flagged]
            pos_i = ah.index("chm13_pos")
            n_in = defaultdict(int)
            for i, r in enumerate(arows):
                if r[pos_i] in ("", ".", "NA"):
                    continue
                p = int(r[pos_i])
                j = bisect.bisect_right(starts, p) - 1
                if j >= 0 and flagged[j][0] <= p < flagged[j][1]:
                    arr_drop.add(i)
                    n_in[j] += 1
            arr_rows = [(a, b, b - a, round(mx, 3), n_in[j]) for j, (a, b, mx) in enumerate(flagged)]
    write_tsv(os.path.join(out_dir, f"prune_arrays{sfx}.tsv"),
              ["chm13_start", "chm13_end", "chm13_span", "max_stutter", "n_anchors_dropped"], arr_rows)

    # ---- scattered-length windows (--scatter-min-delta) -------------------------------------------
    sc_rows, sc_drop = [], set()
    if args.scatter_min_delta > 0:
        if not args.censat_bed:
            sys.exit("--scatter-min-delta needs --censat-bed")
        chrom = next((r[ci["chrom"]] for r in crows if r[ci["chrom"]] not in ("", ".")), None)
        with open(args.censat_bed) as fh:
            cen = [(int(f[1]), int(f[2])) for f in (l.split("\t") for l in fh) if len(f) >= 3 and f[0] == chrom]
        pos_i = ah.index("chm13_pos")
        cpos = np.array([float(r[pos_i]) if r[pos_i] not in ("", ".", "NA") else np.nan for r in arows])
        E = np.load(os.path.join(d, "edges.npz"))
        ekey = E["a"].astype(np.int64) * N + E["b"]
        eo = np.argsort(ekey)
        ekey, emed, en = ekey[eo], E["median"][eo], E["n"][eo]
        m = (R[1:] == R[:-1]) & (A[1:] != A[:-1])
        j = np.flatnonzero(m)                       # pair k = instances (j, j+1), sorted by read
        pa, pb, rd = A[j], A[j + 1], R[j]
        pd = (O[j + 1] - O[j]).astype(float)
        k = pa.astype(np.int64) * N + pb
        ix = np.clip(np.searchsorted(ekey, k), 0, len(ekey) - 1)
        ok = ekey[ix] == k
        ref = np.where(ok, emed[ix], np.nan)
        if args.scatter_ref == "graph":
            # the median is the wrong yardstick when half an edge's reads carry the change (a 2-copy duplication whose
            # extra copy reads put in either of two edges: chr12 PAT 79.95 Mb, 5 + 5 PAT reads)
            src_i = ah.index("pos_source")
            on_path = np.array([r[src_i] == "path" for r in arows])
            g = on_path[pa] & on_path[pb]
            ref = np.where(g, np.abs(cpos[pb] - cpos[pa]), ref)
        delta = pd - ref
        valid = ok & (np.where(ok, en[ix], 0) >= args.scatter_min_edge_reads)
        adj_next = np.r_[j[1:] == j[:-1] + 1, False]
        adj_prev = np.r_[False, adj_next[:-1]]
        tolc = np.maximum(10, 0.25 * np.abs(delta))
        comp = (adj_next & (np.abs(delta + np.r_[delta[1:], np.nan]) < tolc)) | \
               (adj_prev & (np.abs(delta + np.r_[np.nan, delta[:-1]]) < tolc))
        plo, phi = np.fmin(cpos[pa], cpos[pb]), np.fmax(cpos[pa], cpos[pb])
        out = valid & (np.abs(delta) >= args.scatter_min_delta) & ~comp & ~np.isnan(plo) & ~np.isnan(phi) & \
            ((phi - plo) < args.scatter_max_window)
        ev = np.flatnonzero(out)
        ev = ev[np.argsort(plo[ev])]
        groups, cur, cur_hi = [], [], -1.0
        for e in ev:
            if cur and plo[e] > cur_hi + args.scatter_link:
                groups.append(cur); cur, cur_hi = [], -1.0
            cur.append(e); cur_hi = max(cur_hi, phi[e])
        if cur:
            groups.append(cur)
        p_lo = np.searchsorted(rd, np.arange(int(rd.max()) + 2)) if len(rd) else np.zeros(1, int)
        order = np.argsort(cpos)
        spos = cpos[order]
        for g in groups:
            g = np.array(g)
            dl = delta[g]
            best = None
            for x in dl:
                gg = g[(np.sign(dl) == np.sign(x)) & (np.abs(dl - x) <= max(15, 0.15 * abs(x)))]
                nr_ = len(np.unique(rd[gg]))
                if best is None or nr_ > best[0]:
                    best = (nr_, gg)
            gg = best[1]
            if best[0] < args.scatter_min_reads or len({(int(pa[e]), int(pb[e])) for e in gg}) < args.scatter_min_edges:
                continue
            wlo, whi = plo[gg].min(), phi[gg].max()
            x0 = float(np.median(delta[gg]))
            tol = max(15, 0.15 * abs(x0))
            good = set()
            for r_ in np.unique(rd[gg]):     # the read's whole-window change must be its outlier, not undone inside
                q = np.arange(p_lo[r_], p_lo[r_ + 1])
                q = q[valid[q] & (plo[q] >= wlo - 1) & (phi[q] <= whi + 1)]
                if abs(np.nansum(delta[q]) - x0) <= tol:
                    good.add(int(r_))
            gg = np.array([e for e in gg if int(rd[e]) in good], dtype=int)
            edges_ = {(int(pa[e]), int(pb[e])) for e in gg}
            if len(good) < args.scatter_min_reads or len(edges_) < args.scatter_min_edges:
                continue
            wlo, whi = plo[gg].min(), phi[gg].max()
            if args.scatter_max_span > 0 and whi - wlo > args.scatter_max_span:
                continue
            if any(c0 < whi and c1 > wlo for c0, c1 in cen):
                continue
            inside = order[np.searchsorted(spos, wlo, side="right"):np.searchsorted(spos, whi, side="left")]
            if args.scatter_hom_only:
                inside = np.array([x for x in inside if snarl[x] not in het], dtype=int)
            sc_drop.update(int(x) for x in inside)
            top = max(sum(1 for e in gg if (int(pa[e]), int(pb[e])) == ed) for ed in edges_)
            sc_rows.append((int(wlo), int(whi), int(whi - wlo), len(good), len(edges_), top, int(round(x0)), len(inside)))
    write_tsv(os.path.join(out_dir, f"prune_scatter{sfx}.tsv"),
              ["chm13_start", "chm13_end", "chm13_span", "reads", "edges", "top_edge_reads", "median_delta",
               "n_anchors_dropped"], sorted(sc_rows))

    write_tsv(os.path.join(out_dir, f"prune_candidates{sfx}.tsv"),
              ["idx", "name", "cluster", "long", "n_eval", "n_misplaced", "misplaced_rate", "reaches_shasta2",
               "drop_L1", "drop_L2"],
              ((m, name[m], v[0], int(v[1]), v[2], v[3], None if v[4] is None else round(v[4], 3), int(v[5]),
                int(v[6]), int(v[7])) for m, v in sorted(per_anchor.items())))
    write_tsv(os.path.join(out_dir, f"prune_clusters{sfx}.tsv"),
              ["cluster", "long", "median_read_span", "chm13_span", "n_spanning", "n_members", "n_evaluable",
               "n_drop_L1", "n_drop_L2", "n_drop_L1_in_shasta2", "n_drop_L2_in_shasta2", "flank_L", "flank_R"],
              sorted(crow_out))
    for lvl, k in ((args.tag or "L1", 6), ("interior", 7)):
        drop = {m for m, v in per_anchor.items() if v[k]} | (sm_drop | arr_drop | sc_drop if lvl == "interior" else set())
        with open(os.path.join(out_dir, f"drop_{lvl}.txt"), "w") as fh:
            fh.write("\n".join(name[m] for m in sorted(drop)) + "\n")

    # ---- calibration on background edges ---------------------------------------------------
    same = R[1:] == R[:-1]
    ea, eb = A[:-1][same], A[1:][same]
    ed = (O[1:] - O[:-1])[same].astype(float)
    keep = (ea != eb) & in_bg[ea] & in_bg[eb]
    ea, eb, ed = ea[keep], eb[keep], ed[keep]
    key = ea.astype(np.int64) * N + eb
    o = np.lexsort((ed, key))
    key, ed = key[o], ed[o]
    st = np.flatnonzero(np.r_[True, key[1:] != key[:-1]])
    en = np.r_[st[1:], len(key)]
    n = en - st
    med = (ed[st + (n - 1) // 2] + ed[st + n // 2]) / 2
    medr = np.repeat(med, n)
    bad = np.abs(ed - medr) > tau(medr)
    nbad = np.add.reduceat(bad.astype(int), st)
    ok = n >= args.min_eval
    rate = nbad[ok] / n[ok]
    fired = rate >= args.drop_rate
    bins = np.digitize(med[ok], BIN_EDGES[1:-1])
    calib = {f"{BIN_EDGES[k]}-{BIN_EDGES[k + 1]}": {"edges": int((bins == k).sum()),
             "would_drop_pct": round(100 * float(fired[bins == k].mean()), 3) if (bins == k).any() else None}
             for k in range(len(BIN_EDGES) - 1)}

    v = list(per_anchor.values())
    summ = {
        "params": vars(args),
        "vntr_clusters": len(crow_out), "long_vntr_clusters": sum(r[1] for r in crow_out),
        "member_anchors_considered": len(v),
        "evaluable_anchors_in_long": sum(1 for x in v if x[1] and x[2] >= args.min_eval),
        "L1_drop": sum(x[6] for x in v), "L1_drop_reaching_shasta2": sum(x[6] and x[5] for x in v),
        "L2_drop": sum(x[7] for x in v), "L2_drop_reaching_shasta2": sum(x[7] and x[5] for x in v),
        "shasta2_set_size": len(surv),
        "selfmatch_het_per_kb": args.selfmatch_het_per_kb,
        "selfmatch_dense_clusters": len(sm_rows), "selfmatch_dense_interior_drop": len(sm_drop),
        "array_min_stutter": args.array_min_stutter, "arrays_flagged": len(arr_rows),
        "array_interior_drop": len(arr_drop),
        "scatter_min_delta": args.scatter_min_delta, "scatter_windows": len(sc_rows), "scatter_interior_drop": len(sc_drop),
        "background_calibration": {"edges": int(ok.sum()), "would_drop_pct": round(100 * float(fired.mean()), 3),
                                   "by_distance": calib},
    }
    if not have_surv:  # statistics that need the filtered set are unknown, not zero
        for k in [k for k in summ if "reaching_shasta2" in k] + ["shasta2_set_size"]:
            summ[k] = None
    with open(os.path.join(out_dir, f"prune_summary{sfx}.json"), "w") as fh:
        json.dump(summ, fh, indent=1)
    log(json.dumps({k: summ[k] for k in summ if k not in ("params",)}, indent=1))


if __name__ == "__main__":
    main()
