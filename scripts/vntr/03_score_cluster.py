#!/usr/bin/env python3
"""Stage 3: place anchors on CHM13, score edges and anchors, cluster, classify.

PLACEMENT. An anchor is a pin at a snarl boundary node. Its CHM13 coordinate is the node's start
on the CHM13#0#chr20 path, plus the node length when the pin sits on the node's right side (the
snarl interior continues to the right). ~96% of pin nodes lie on that path; the rest (boundaries of
nested, off-reference snarls) are placed from read-journey neighbours: placed neighbour position
+/- the edge's median distance, iterated so placement propagates along chains.

EDGE STUTTER. Judged edges need >= --min-edge-reads observations. The baseline is learned from
BACKGROUND edges -- both endpoints in GIAB's not-in-TR-or-homopolymer stratum and outside segdups:
MAD grows with distance, so edges are binned by median distance and each bin's threshold is the
--stutter-q quantile of background MAD (floored at --mad-floor bp, and forced non-decreasing with
distance). stutter_score = MAD / threshold; > 1 means flagged.

ANCHOR SELF-MATCH. Flagged when frac_both (stage 2: both flanking k-mers recur locally) is
>= --selfmatch-thr over >= --min-sampled sampled reads.

CLUSTERS. Keep an edge if it stutters, or if both endpoints self-match. Connected components of
kept edges are clusters -- they are built only from read-adjacent anchors, so "nearby" needs no
distance cutoff. Components within --merge-gap bp on CHM13 are then merged, so one clean anchor
inside a repeat does not split it. Class by which signals the cluster carries:
  vntr            stutter AND self-match (the target)
  selfmatch_only  low-complexity but positionally stable
  stutter_only    unstable distances without local repeats: paralog/segdup or mis-assigned SV
Flanks L/R are the most-supported outside predecessor/successor of the cluster in read journeys.
"""

import argparse
import json
import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (CLASS_ORDER, load_chm13_node_positions, load_strata, log, overlap_bp,  # noqa: E402
                    points_in, snarl_nodes, strata_class, write_tsv)

BIN_EDGES = [0, 5, 20, 50, 100, 200, 500, 1000, 2000, 5000, np.inf]


def read_tsv(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [l.rstrip("\n").split("\t") for l in fh]
    return header, rows


def fnum(x):
    return np.nan if x == "." else float(x)


class DSU:
    def __init__(self, n):
        self.p = np.arange(n)

    def find(self, x):
        p = self.p
        root = x
        while p[root] != root:
            root = p[root]
        while p[x] != root:
            p[x], x = root, p[x]
        return root

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[max(ra, rb)] = min(ra, rb)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-dir", required=True)
    ap.add_argument("--walk", required=True)
    ap.add_argument("--node-lengths", required=True)
    ap.add_argument("--filtered-meta", default="",
                    help="anchor_meta.tsv of the filtered set that feeds shasta2, to count survivors")
    ap.add_argument("--chrom", default="chr20")
    ap.add_argument("--min-edge-reads", type=int, default=5)
    ap.add_argument("--stutter-q", type=float, default=0.99)
    ap.add_argument("--mad-floor", type=float, default=2.0)
    ap.add_argument("--selfmatch-thr", type=float, default=0.5)
    ap.add_argument("--min-sampled", type=int, default=5)
    ap.add_argument("--cluster-selfmatch-frac", type=float, default=0.5,
                    help="a cluster 'has self-match' when at least this fraction of its judged anchors do")
    ap.add_argument("--merge-gap", type=int, default=200)
    ap.add_argument("--bin-size", type=int, default=10000, help="overview track bin size")
    args = ap.parse_args()
    d = args.in_dir

    # ---- anchors --------------------------------------------------------------------------
    ah, arows = read_tsv(os.path.join(d, "anchors.tsv"))
    N = len(arows)
    name = [r[1] for r in arows]
    snarl = [r[2] for r in arows]
    slot = np.array([int(r[3]) for r in arows])
    node = np.array([int(r[4]) for r in arows], dtype=np.int64)
    n_reads = np.array([int(r[6]) for r in arows])
    n_revisit = np.array([int(r[7]) for r in arows])

    sh, srows = read_tsv(os.path.join(d, "anchor_selfmatch.tsv"))
    n_sampled = np.array([int(r[1]) for r in srows])
    frac_both = np.array([fnum(r[4]) for r in srows])
    selfm = (n_sampled >= args.min_sampled) & (np.nan_to_num(frac_both) >= args.selfmatch_thr)
    sm_judged = n_sampled >= args.min_sampled

    # ---- CHM13 placement ------------------------------------------------------------------
    npos, nlen, total = load_chm13_node_positions(args.walk, args.node_lengths)
    log(f"CHM13 path: {len(npos):,} nodes, {total:,} bp")
    pos = np.full(N, np.nan)
    src = np.array(["none"] * N, dtype=object)
    for i in range(N):
        p = npos.get(int(node[i]))
        if p is None:
            continue
        # An off-panel site (anchors version 8 on, e.g. op35495.77.SC) lies inside one node and has no
        # boundary steps, so its pins are placed at the node's start.
        steps = [(s[0], int(s[1:])) for s in _steps(snarl[i]) if s[:1] in ("<", ">")]
        right_side = False
        if steps:
            if int(node[i]) == steps[0][1]:
                right_side = steps[0][0] == ">"
            elif int(node[i]) == steps[-1][1]:
                right_side = steps[-1][0] == "<"
        pos[i] = p + (nlen[int(node[i])] if right_side else 0)
        src[i] = "path"
    log(f"placed on CHM13 path: {np.isfinite(pos).sum():,} / {N:,}")

    E = np.load(os.path.join(d, "edges.npz"))
    ea, eb, en = E["a"], E["b"], E["n"]
    emed, emad = E["median"], E["mad"]

    # neighbour interpolation for off-path pins
    use = en >= 2
    for rnd in range(1000):               # until no further anchor can be placed
        need = ~np.isfinite(pos)
        if not need.any():
            break
        est_sum = np.zeros(N)
        est_w = np.zeros(N)
        m1 = use & need[eb] & np.isfinite(pos[ea])            # placed A -> unplaced B
        np.add.at(est_sum, eb[m1], (pos[ea[m1]] + emed[m1]) * en[m1])
        np.add.at(est_w, eb[m1], en[m1])
        m2 = use & need[ea] & np.isfinite(pos[eb])            # unplaced A -> placed B
        np.add.at(est_sum, ea[m2], (pos[eb[m2]] - emed[m2]) * en[m2])
        np.add.at(est_w, ea[m2], en[m2])
        got = need & (est_w > 0)
        if not got.any():
            break
        pos[got] = est_sum[got] / est_w[got]
        src[got] = "interp"
        log(f"  interpolation round {rnd + 1}: +{got.sum():,} placed")
    log(f"placed total: {np.isfinite(pos).sum():,} / {N:,}  (unplaced: {(~np.isfinite(pos)).sum():,})")

    # ---- strata ---------------------------------------------------------------------------
    strata = load_strata(args.chrom)
    ipos = np.where(np.isfinite(pos), pos, -1).astype(np.int64)
    in_bg = points_in(*strata["not_tr_hp"], ipos) & ~points_in(*strata["segdup"], ipos) & np.isfinite(pos)

    # ---- edge stutter baseline ------------------------------------------------------------
    judged = en >= args.min_edge_reads
    bg = judged & in_bg[ea] & in_bg[eb]
    bins = np.digitize(emed, BIN_EDGES[1:-1])
    thr = np.full(len(BIN_EDGES) - 1, np.nan)
    base_rows = []
    for k in range(len(BIN_EDGES) - 1):
        m = bg & (bins == k)
        if m.sum() >= 100:
            thr[k] = max(float(np.quantile(emad[m], args.stutter_q)), args.mad_floor)
        base_rows.append([f"{BIN_EDGES[k]}-{BIN_EDGES[k + 1]}", int(m.sum()),
                          None if np.isnan(thr[k]) else round(thr[k], 2)])
    # fill empty bins from the nearest populated one below, then force non-decreasing
    last = args.mad_floor
    for k in range(len(thr)):
        if np.isnan(thr[k]):
            thr[k] = last
        last = thr[k]
    thr = np.maximum.accumulate(thr)
    for k, r in enumerate(base_rows):
        r.append(round(float(thr[k]), 2))
    write_tsv(os.path.join(d, "baseline.tsv"), ["median_dist_bin", "n_background_edges",
                                                "q_mad", "threshold_used"], base_rows)
    ethr = thr[bins]
    score = emad / ethr
    stut = judged & (score > 1.0)
    log(f"judged edges: {judged.sum():,}  background: {bg.sum():,}  stutter-flagged: {stut.sum():,} "
        f"({100 * stut.sum() / max(judged.sum(), 1):.2f}%)  [background flag rate "
        f"{100 * (stut & bg).sum() / max(bg.sum(), 1):.2f}%; at most {100 * (1 - args.stutter_q):.0f}%, "
        f"lower where the --mad-floor sets the threshold]")

    # ---- clusters -------------------------------------------------------------------------
    rev = n_revisit >= 2
    kept = judged & (stut | (selfm[ea] & selfm[eb]) | rev[ea] | rev[eb])
    dsu = DSU(N)
    for a, b in zip(ea[kept], eb[kept]):
        dsu.union(int(a), int(b))
    comp = defaultdict(list)
    touched = np.zeros(N, dtype=bool)
    touched[ea[kept]] = True
    touched[eb[kept]] = True
    for i in np.flatnonzero(touched):
        comp[dsu.find(int(i))].append(int(i))
    comps = list(comp.values())
    log(f"kept edges: {kept.sum():,} -> {len(comps):,} components")

    # merge components that are close on CHM13
    spans = []
    for c in comps:
        p = pos[c][np.isfinite(pos[c])]
        spans.append((p.min(), p.max()) if len(p) else (np.inf, np.inf))
    order = sorted(range(len(comps)), key=lambda j: spans[j][0])
    clusters = []
    for j in order:
        s, e = spans[j]
        if clusters and np.isfinite(s) and s - clusters[-1]["end"] <= args.merge_gap:
            clusters[-1]["members"].extend(comps[j])
            clusters[-1]["end"] = max(clusters[-1]["end"], e)
        else:
            clusters.append({"members": list(comps[j]), "start": s, "end": e})
    log(f"after merging within {args.merge_gap} bp: {len(clusters):,} clusters")

    survivors = set()
    if args.filtered_meta:
        with open(args.filtered_meta) as fh:
            next(fh)
            for line in fh:
                survivors.add(line.split("\t", 1)[0])
    surv = np.array([nm in survivors for nm in name])

    # adjacency of judged edges, for flanks
    out_nb = defaultdict(list)
    in_nb = defaultdict(list)
    for a, b, n in zip(ea[judged], eb[judged], en[judged]):
        out_nb[int(a)].append((int(n), int(b)))
        in_nb[int(b)].append((int(n), int(a)))

    cluster_id = np.full(N, -1)
    ekey_index = {}
    jidx = np.flatnonzero(judged)
    for k in jidx:
        ekey_index[(int(ea[k]), int(eb[k]))] = k

    crow = []
    for cid, cl in enumerate(clusters):
        mem = sorted(set(cl["members"]))
        cl["members"] = mem
        mset = set(mem)
        cluster_id[mem] = cid
        # judged edges fully inside the cluster
        inner = [ekey_index[(a, b)] for a in mem for (_, b) in out_nb.get(a, []) if b in mset]
        sc = score[inner] if inner else np.array([0.0])
        n_st = int(stut[inner].sum()) if inner else 0
        jm = [m for m in mem if sm_judged[m]]
        fsm = float(selfm[jm].mean()) if jm else np.nan
        # flanks: outside read-neighbours that lie BEYOND the cluster's ends. Without the position
        # test a large cluster's best-supported neighbour can attach mid-cluster, giving "flanks"
        # a few bp apart. Top 5 kept per side; stage 4 picks the pair most reads actually span.
        s, e = cl["start"], cl["end"]
        tol = 50

        def beyond(x, left):
            if not np.isfinite(pos[x]) or not np.isfinite(s):
                return True
            return pos[x] <= s + tol if left else pos[x] >= e - tol
        preds, succs = {}, {}
        for m in mem:
            for (n, x) in in_nb.get(m, []):
                if x not in mset and beyond(x, True):
                    preds[x] = preds.get(x, 0) + n
            for (n, x) in out_nb.get(m, []):
                if x not in mset and beyond(x, False):
                    succs[x] = succs.get(x, 0) + n
        pc = [x for x, _ in sorted(preds.items(), key=lambda t: -t[1])[:5]]
        sc_ = [x for x, _ in sorted(succs.items(), key=lambda t: -t[1])[:5]]
        L = pc[0] if pc else -1
        Rr = sc_[0] if sc_ else -1
        frac = {}
        if np.isfinite(s):
            s_i, e_i = int(s), int(e) + 1
            for key, (st, en_) in strata.items():
                frac[key] = overlap_bp(st, en_, s_i, e_i) / max(e_i - s_i, 1)
        has_st = n_st >= 1 or bool(rev[mem].any())
        has_sm = (not np.isnan(fsm)) and fsm >= args.cluster_selfmatch_frac
        klass = "vntr" if (has_st and has_sm) else ("selfmatch_only" if has_sm else "stutter_only")
        crow.append({
            "cluster": cid, "class": klass, "strata_class": strata_class(frac) if frac else "none",
            "chrom": args.chrom, "start": None if not np.isfinite(s) else int(s),
            "end": None if not np.isfinite(e) else int(e) + 1,
            "span_bp": None if not np.isfinite(s) else int(e - s) + 1,
            "n_anchors": len(mem), "n_snarls": len({snarl[m] for m in mem}),
            "n_survive_filter": int(surv[mem].sum()), "max_reads": int(n_reads[mem].max()),
            "n_inner_edges": len(inner), "n_stutter_edges": n_st,
            "max_stutter": round(float(sc.max()), 3), "median_stutter": round(float(np.median(sc)), 3),
            "frac_selfmatch": None if np.isnan(fsm) else round(fsm, 3),
            "median_frac_both": None if not jm else round(float(np.nanmedian(frac_both[jm])), 3),
            "n_revisit_anchors": int(rev[mem].sum()),
            "flank_L": name[L] if L >= 0 else None, "flank_R": name[Rr] if Rr >= 0 else None,
            "flank_L_idx": L, "flank_R_idx": Rr,
            "flank_L_cands": ",".join(map(str, pc)) or None, "flank_R_cands": ",".join(map(str, sc_)) or None,
            **{f"ov_{k}": round(v, 3) for k, v in frac.items()},
            "members": ",".join(map(str, mem)),
        })

    # ---- write ----------------------------------------------------------------------------
    ckeys = [k for k in crow[0].keys() if k != "members"] + ["members"] if crow else []
    with open(os.path.join(d, "clusters.tsv"), "w") as fh:
        fh.write("\t".join(ckeys) + "\n")
        for r in crow:
            fh.write("\t".join("." if r.get(k) is None else str(r.get(k)) for k in ckeys) + "\n")
    with open(os.path.join(d, "clusters.bed"), "w") as fh:
        fh.write('track name="anchor_clusters" itemRgb="On"\n')
        rgb = {"vntr": "200,40,40", "stutter_only": "230,140,20", "selfmatch_only": "70,110,200"}
        for r in crow:
            if r["start"] is None:
                continue
            fh.write(f"{r['chrom']}\t{r['start']}\t{r['end']}\tcl{r['cluster']}|{r['class']}|n{r['n_anchors']}\t"
                     f"{min(1000, int(100 * r['max_stutter']))}\t.\t{r['start']}\t{r['end']}\t{rgb[r['class']]}\n")
    write_tsv(os.path.join(d, "anchors_scored.tsv"),
              ["idx", "name", "snarl", "slot", "node", "chm13_pos", "pos_source", "n_reads",
               "n_sampled", "frac_both", "selfmatch", "in_background", "cluster", "survives_filter"],
              ((i, name[i], snarl[i], int(slot[i]), int(node[i]),
                None if not np.isfinite(pos[i]) else int(pos[i]), src[i], int(n_reads[i]),
                int(n_sampled[i]), None if np.isnan(frac_both[i]) else round(float(frac_both[i]), 3),
                int(selfm[i]), int(in_bg[i]), int(cluster_id[i]), int(surv[i])) for i in range(N)))
    np.savez_compressed(os.path.join(d, "edges_scored.npz"), a=ea[judged], b=eb[judged], n=en[judged],
                        median=emed[judged], mad=emad[judged], thr=ethr[judged], score=score[judged],
                        stutter=stut[judged], kept=kept[judged], background=bg[judged])

    # overview bins: max edge stutter and self-match fraction per bin
    B = args.bin_size
    nb = int(total // B) + 1
    mid = (pos[ea] + pos[eb]) / 2
    okm = judged & np.isfinite(mid)
    # An anchor placed by interpolation near a chromosome end can land a few bp outside it (seen
    # on Benedict's 2026-10-04 chr20 graph: -80 at the p-telomere), so keep bin indices in range.
    bi = np.clip((mid[okm] // B).astype(np.int64), 0, nb - 1)
    bmax = np.zeros(nb)
    np.maximum.at(bmax, bi, score[okm])
    okp = np.isfinite(pos) & sm_judged
    pb = np.clip((pos[okp] // B).astype(np.int64), 0, nb - 1)
    n_an = np.bincount(pb, minlength=nb)
    n_sm = np.bincount(pb, weights=selfm[okp].astype(float), minlength=nb)
    trcov = []
    for b_ in range(nb):
        s_i, e_i = b_ * B, (b_ + 1) * B
        cov = sum(overlap_bp(*strata[k], s_i, e_i) for k in ("tr_51_200", "tr_201_10k", "tr_ge10k", "satellite"))
        trcov.append(min(1.0, cov / B))
    write_tsv(os.path.join(d, "overview_bins.tsv"), ["bin_start", "max_stutter", "n_anchors", "frac_selfmatch", "tr_gt50_cov"],
              ((b_ * B, round(float(bmax[b_]), 3), int(n_an[b_]),
                None if n_an[b_] == 0 else round(float(n_sm[b_] / n_an[b_]), 3), round(trcov[b_], 3))
               for b_ in range(nb)))

    by_class = defaultdict(lambda: [0, 0, 0])
    for r in crow:
        by_class[r["class"]][0] += 1
        by_class[r["class"]][1] += r["n_anchors"]
        by_class[r["class"]][2] += r["n_survive_filter"]
    summary = {
        "anchors": N, "anchors_placed_path": int((src == "path").sum()),
        "anchors_placed_interp": int((src == "interp").sum()), "anchors_unplaced": int((src == "none").sum()),
        "anchors_selfmatch": int(selfm.sum()), "anchors_selfmatch_judged": int(sm_judged.sum()),
        "background_selfmatch_rate": round(float(selfm[in_bg & sm_judged].mean()), 4),
        "anchors_with_revisits": int((n_revisit > 0).sum()),
        "edges_judged": int(judged.sum()), "edges_background": int(bg.sum()),
        "edges_stutter": int(stut.sum()), "edges_kept": int(kept.sum()),
        "background_stutter_rate": round(float((stut & bg).sum() / max(bg.sum(), 1)), 5),
        "clusters": len(crow),
        "by_class": {k: {"clusters": v[0], "anchors": v[1], "anchors_surviving_filter": v[2]}
                     for k, v in by_class.items()},
        "filtered_set_size": len(survivors),
        "params": vars(args),
    }
    with open(os.path.join(d, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1, default=str)
    log(json.dumps(summary["by_class"], indent=1))
    log("done")


def _steps(snarl):
    """'>12<34' -> ['>12', '<34'] (orientation kept)."""
    out, cur = [], ""
    for ch in snarl:
        if ch in "<>":
            if cur:
                out.append(cur)
            cur = ch
        else:
            cur += ch
    if cur:
        out.append(cur)
    return out


if __name__ == "__main__":
    main()
