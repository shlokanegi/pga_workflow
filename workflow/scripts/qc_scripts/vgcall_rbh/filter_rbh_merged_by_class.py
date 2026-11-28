#!/usr/bin/env python3
"""Quality-filter a merged vg-call+RBH anchor set with a DIFFERENT rule per anchor class.

WHY THIS EXISTS RATHER THAN REUSING filter_anchors_json_by_meta.py
--------------------------------------------------------------------
That script applies one set of column thresholds to every anchor. It cannot express what is
wanted here: vg-call snarl anchors have gqn/reliability and should be thresholded on those; RBH
anchors have gqn/reliability = '.' (they were never genotyped by vg-call) and instead carry a
`corrected_pvalue`/`is_reliable` from the binomial linkage-reliability check
(find_rbh_from_vgcall.py --run-binomial-reliability-checking). A uniform threshold either drops
every RBH anchor (--missing fail) or keeps every one regardless of its own reliability
(--missing pass). Neither is "use the reliability-checked RBH hets."

THE JOIN
--------
`reliable_sites.tsv` keys by `site_id`. For a vg-call site that is the snarl's own path string
(the `name_of` callback in find_rbh_from_vgcall.write_outputs maps the int surrogate back to it);
for an RBH site it is the synthetic `<leftSnarl>@rbh<k>` id. Both are exactly what the sidecar's
`snarl` column holds for the corresponding anchor class -- so one join column serves both rules:

    anchor_class == vgcall_snarl  ->  keep if gqn >= min_gqn AND reliability >= min_reliability
    anchor_class == rbh           ->  keep if reliable_sites[snarl].is_reliable == True

A site with no row in reliable_sites.tsv (not enough linked reads to test) is dropped by default
(--rbh-missing keep to override) -- an RBH anchor that could not be corroborated is exactly the
population this filter exists to remove.

Whole records are kept or dropped -- read lists are never edited, so a surviving anchor is
byte-identical to its input form.
"""

import argparse
import csv
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vgcall_adapter import _iter_json_array  # noqa: E402


def load_sidecar(path):
    rows = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[f[0]] = dict(zip(header, f))
    return rows, header


def load_reliable_sites(path):
    out = {}
    with open(path) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            out[row["site_id"]] = row["is_reliable"] == "True"
    return out


def sparse_rescue(a, all_recs, sidecar, kept_names):
    """Decide which rejected RBH sites to rescue (see --sparse-rescue). Distances are measured along reads:
    each instance's anchor_oriented offset is converted to a forward-read position with the read length."""
    import bisect
    from collections import defaultdict
    rows = {}
    with open(a.reliable_sites) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows[r["site_id"]] = r
    rlen = {}
    with open(a.read_lengths) as fh:
        for l in fh:
            f = l.split("\t")
            rlen[f[0]] = int(f[1])
    # accepted hets: vg-call snarls keeping anchors on >= 2 slots, plus RBH sites that passed
    slots = defaultdict(set)
    for n in kept_names:
        r = sidecar[n]
        if r["anchor_class"] == "vgcall_snarl":
            slots[r["snarl"]].add(r["slot"])
    het = {sn for sn, sl in slots.items() if len(sl) > 1}
    cand = {sid for sid, r in rows.items() if "@rbh" in sid and r["is_reliable"] != "True"
            and int(r["best_n"]) >= a.sparse_min_n and int(r["best_k"]) == int(r["best_n"])}
    acc = defaultdict(list); inst = defaultdict(list); site_anchors = defaultdict(set)
    def fwd(read, strand, off):
        return off if int(strand) == 0 else rlen[read] - 1 - off
    for rec in all_recs:
        r = sidecar[rec[0]]
        if rec[0] in kept_names and ((r["anchor_class"] == "vgcall_snarl" and r["snarl"] in het) or r["anchor_class"] == "rbh"):
            for read, strand, st, en in rec[1]:
                if read in rlen: acc[read].append(fwd(read, strand, st))
        elif r["anchor_class"] == "rbh" and r["snarl"] in cand:
            site_anchors[r["snarl"]].add(rec[0])
            for read, strand, st, en in rec[1]:
                if read in rlen: inst[r["snarl"]].append((read, fwd(read, strand, st)))
    for v in acc.values(): v.sort()
    D = a.sparse_max_dist; sites = {}; report = []
    for sid in cand:
        best, spans = 10 ** 12, False
        for read, p in inst[sid]:
            L = acc.get(read, []); i = bisect.bisect_left(L, p)
            for j in (i - 1, i):
                if 0 <= j < len(L): best = min(best, abs(L[j] - p))
            spans |= (p >= D and rlen[read] - 1 - p >= D)
        ok = best > D and spans
        report.append((sid, rows[sid]["best_n"], rows[sid]["best_k"], rows[sid]["corrected_pvalue"], len(inst[sid]),
                       best if best < 10 ** 12 else "none", int(spans), int(ok)))
        if ok: sites[sid] = site_anchors[sid]
    with open(a.out_prefix + ".sparse_rescue.tsv", "w") as fh:
        fh.write("site_id\tbest_n\tbest_k\tcorrected_pvalue\tread_instances\tnearest_accepted_het_bp\t"
                 "read_spans_max_dist_both_sides\trescued\n")
        for r in sorted(report): fh.write("\t".join(map(str, r)) + "\n")
    return {"n_candidates": len(cand), "sites": sites, "anchors": set().union(*sites.values()) if sites else set()}


def desert_rescue(a, all_recs, sidecar, kept_names, hom_snarls):
    """Rescue dropped HOMOZYGOUS vg-call anchors that sit in an anchor desert (see --desert-rescue-vcf).
    Everything is measured along reads, so no reference is used. Order and distance use the anchor_oriented offsets as
    given, per (read, strand): that frame runs in the same genomic direction on both strands (converting to forward read
    positions would flip 'next' and 'previous' on strand-1 reads)."""
    # step(A -> next) for a kept anchor A = median over its reads of the distance to the next kept anchor; if no read
    # reaches one, the longest stretch its reads run past A without one. A candidate instance is in a desert when the kept
    # anchor before it on that read has step-after > D, or the kept anchor after it has step-before > D.
    import bisect, statistics
    from collections import defaultdict
    rlen = {}
    with open(a.read_lengths) as fh:
        for l in fh:
            f = l.split("\t"); rlen[f[0]] = int(f[1])
    exclude = set()
    if a.desert_exclude:
        with open(a.desert_exclude) as fh: exclude = {l.strip() for l in fh if l.strip()}
    per_read = defaultdict(list); cand = []
    for rec in all_recs:
        n = rec[0]; r = sidecar[n]
        if n in kept_names:
            for read, strand, st, en in rec[1]:
                if read in rlen: per_read[(read, int(strand))].append((st, n))
        elif r["anchor_class"] == "vgcall_snarl" and r["snarl"] in hom_snarls and n not in exclude:
            cand.append(rec)
    for v in per_read.values(): v.sort()
    nxt, prv = defaultdict(list), defaultdict(list); tail, head = defaultdict(int), defaultdict(int)
    for (read, strand), v in per_read.items():
        for (p1, n1), (p2, n2) in zip(v, v[1:]):
            nxt[n1].append(p2 - p1); prv[n2].append(p2 - p1)
        tail[v[-1][1]] = max(tail[v[-1][1]], rlen[read] - 1 - v[-1][0]); head[v[0][1]] = max(head[v[0][1]], v[0][0])
    D = a.desert_min_step
    memo_a, memo_b = {}, {}
    def desert_after(n):
        if n not in memo_a: memo_a[n] = (statistics.median(nxt[n]) > D) if nxt.get(n) else tail.get(n, 0) > D
        return memo_a[n]
    def desert_before(n):
        if n not in memo_b: memo_b[n] = (statistics.median(prv[n]) > D) if prv.get(n) else head.get(n, 0) > D
        return memo_b[n]
    pos = {read: [p for p, _ in v] for read, v in per_read.items()}
    rescued, report = set(), []
    for rec in cand:
        n = rec[0]; tot = ins = 0
        for read, strand, st, en in rec[1]:
            if read not in rlen: continue
            tot += 1; p = st; v = per_read.get((read, int(strand)), []); P = pos.get((read, int(strand)), [])
            i = bisect.bisect_left(P, p)
            A = v[i - 1][1] if i > 0 else None; B = v[i][1] if i < len(v) else None
            if (A and desert_after(A)) or (B and desert_before(B)) or (A is None and B is None and rlen[read] > D):
                ins += 1
        ok = tot >= 2 and ins >= a.desert_min_frac * tot
        report.append((n, sidecar[n]["gqn"], sidecar[n]["reliability"], tot, ins, int(ok)))
        if ok: rescued.add(n)
    with open(a.out_prefix + ".desert_rescue.tsv", "w") as fh:
        fh.write("anchor\tgqn\treliability\tread_instances\tinstances_in_desert\trescued\n")
        for r in sorted(report): fh.write("\t".join(map(str, r)) + "\n")
    return {"n_candidates": len(cand), "anchors": rescued}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-json", required=True, help="merged vg-call+RBH .jsonl")
    ap.add_argument("--anchor-meta", required=True, help="its .anchor_meta.tsv sidecar")
    ap.add_argument("--reliable-sites", required=True,
                    help=".reliable_sites.tsv from --run-binomial-reliability-checking")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--min-gqn", type=float, default=0.3)
    ap.add_argument("--min-reliability", type=float, default=8.0)
    ap.add_argument("--rbh-missing", choices=("drop", "keep"), default="drop",
                    help="policy for an RBH anchor whose site has no reliable_sites.tsv row "
                         "(default: drop -- untested is not the same as reliable)")
    ap.add_argument("--sparse-rescue", action="store_true",
                    help="also keep RBH sites the binomial test rejected when (a) their best partner agrees on "
                         "EVERY read (best_k == best_n >= --sparse-min-n) and (b) no accepted het lies within "
                         "--sparse-max-dist bp on any of the site's reads (read coordinates, reference-free), "
                         "with at least one read extending that far on both sides. Targets isolated true hets in "
                         "near-homozygous stretches, where few reads reach a partner and the Bonferroni factor "
                         "(x2 x linked sites) pushes a perfectly concordant site just over the cut-off.")
    ap.add_argument("--keep-missing-gqn", action="store_true",
                    help="keep a vg-call snarl anchor whose gqn is '.' (vg-call: 'no gap to normalise', which is not 0) "
                         "when its reliability passes --min-reliability. Default: drop every gqn '.' anchor.")
    ap.add_argument("--keep-hom-vcf",
                    help="vg-call VCF: keep EVERY anchor of a homozygous vg-call snarl regardless of gqn/reliability "
                         "(GQN/reliability measure whether the genotype can be determined, not whether the anchor sits "
                         "correctly on the reads). Homozygous = the snarl has anchors on one slot in the input AND its "
                         "genotype is a|a, or it has no VCF record (the VCF lists variant sites only: hom-ref). Haploid "
                         "sites (GT with '.') and het-called sites are still filtered on gqn/reliability.")
    ap.add_argument("--desert-rescue-vcf",
                    help="vg-call VCF: after the normal filter, keep a dropped HOMOZYGOUS vg-call anchor (same definition as "
                         "--keep-hom-vcf) only if it sits in an anchor desert: on >= --desert-min-frac of its reads the kept "
                         "anchor before/after it has a step to its neighbour longer than --desert-min-step (median over "
                         "that anchor's reads, read coordinates). Needs --read-lengths.")
    ap.add_argument("--desert-min-step", type=int, default=20000)
    ap.add_argument("--desert-exclude",
                    help="file of anchor names never rescued by --desert-rescue-vcf (e.g. anchors in cenSat, where the "
                         "graph is thin and anchor deserts are expected rather than a sign of over-filtering)")
    ap.add_argument("--desert-min-frac", type=float, default=0.5)
    ap.add_argument("--sparse-min-n", type=int, default=6)
    ap.add_argument("--sparse-max-dist", type=int, default=10000)
    ap.add_argument("--read-lengths", help="read<TAB>length (required with --sparse-rescue)")
    a = ap.parse_args()
    if a.sparse_rescue and not a.read_lengths:
        sys.exit("ERROR: --sparse-rescue needs --read-lengths")
    if a.desert_rescue_vcf and not a.read_lengths:
        sys.exit("ERROR: --desert-rescue-vcf needs --read-lengths")
    if a.desert_rescue_vcf and a.keep_hom_vcf:
        sys.exit("ERROR: use --keep-hom-vcf or --desert-rescue-vcf, not both")

    out_json = a.out_prefix + ".jsonl"
    if os.path.exists(out_json):
        sys.exit(f"ERROR: {out_json} exists; refusing to overwrite")

    sidecar, header = load_sidecar(a.anchor_meta)
    reliable = load_reliable_sites(a.reliable_sites)
    if "anchor_class" not in header:
        sys.exit(f"ERROR: {a.anchor_meta} has no anchor_class column -- is this a merged "
                 f"vg-call+RBH sidecar (from find_rbh_from_vgcall.py)?")

    hom_snarls = set()
    hom_vcf = a.keep_hom_vcf or a.desert_rescue_vcf
    if hom_vcf:
        from collections import defaultdict as _dd
        gt = {}
        with open(hom_vcf) as fh:
            for l in fh:
                if l[0] == "#": continue
                f = l.split("\t", 10)
                gt.setdefault(f[2], f[9].split(":", 1)[0])
        slots = _dd(set)
        for r in sidecar.values():
            if r.get("anchor_class") == "vgcall_snarl": slots[r["snarl"]].add(r["slot"])
        for sn, sl in slots.items():
            if len(sl) != 1: continue
            g = gt.get(sn)
            if g is None: hom_snarls.add(sn); continue
            al = g.replace("|", "/").split("/")
            if len(al) == 2 and "." not in al and al[0] == al[1]: hom_snarls.add(sn)
        sys.stderr.write(f"homozygous vg-call snarls (one slot; hom GT or no VCF record): {len(hom_snarls):,}\n")
    n_hom_rescued = 0

    kept, kept_names = [], set()
    n_in = n_vgcall_in = n_vgcall_kept = n_rbh_in = n_rbh_kept = n_rbh_untested = 0
    n_missing_gqn = n_missing_gqn_kept = 0

    all_recs = []   # (rec, kept) in input order; only filled with --sparse-rescue
    for rec in _iter_json_array(a.in_json, progress_every=0):
        name = rec[0]
        n_in += 1
        if a.sparse_rescue or a.desert_rescue_vcf:
            all_recs.append(rec)
        row = sidecar.get(name)
        if row is None:
            sys.exit(f"ERROR: anchor {name!r} present in JSON but missing from the sidecar")
        cls = row["anchor_class"]

        if cls == "vgcall_snarl":
            n_vgcall_in += 1
            gqn, rel = row["gqn"], row["reliability"]
            if a.keep_hom_vcf and row["snarl"] in hom_snarls:
                passes = gqn != "." and rel != "." and float(gqn) >= a.min_gqn and float(rel) >= a.min_reliability
                kept.append(rec)
                kept_names.add(name)
                n_vgcall_kept += 1
                n_hom_rescued += not passes
                continue
            if gqn == ".":
                n_missing_gqn += 1
                if a.keep_missing_gqn and rel != "." and float(rel) >= a.min_reliability:
                    kept.append(rec)
                    kept_names.add(name)
                    n_vgcall_kept += 1
                    n_missing_gqn_kept += 1
                continue
            if rel == ".":
                continue
            if float(gqn) >= a.min_gqn and float(rel) >= a.min_reliability:
                kept.append(rec)
                kept_names.add(name)
                n_vgcall_kept += 1
        elif cls == "rbh":
            n_rbh_in += 1
            site = row["snarl"]
            is_rel = reliable.get(site)
            if is_rel is None:
                n_rbh_untested += 1
                if a.rbh_missing == "keep":
                    kept.append(rec)
                    kept_names.add(name)
                    n_rbh_kept += 1
                continue
            if is_rel:
                kept.append(rec)
                kept_names.add(name)
                n_rbh_kept += 1
        else:
            sys.exit(f"ERROR: unrecognised anchor_class {cls!r} for {name!r}")

    rescue = None
    if a.sparse_rescue:
        rescue = sparse_rescue(a, all_recs, sidecar, kept_names)
        kept = [rec for rec in all_recs if rec[0] in kept_names or rec[0] in rescue["anchors"]]
        kept_names |= rescue["anchors"]
        n_rbh_kept += len(rescue["anchors"])

    desert = None
    if a.desert_rescue_vcf:
        desert = desert_rescue(a, all_recs, sidecar, kept_names, hom_snarls)
        kept = [rec for rec in all_recs if rec[0] in kept_names or rec[0] in desert["anchors"]]
        kept_names |= desert["anchors"]
        n_vgcall_kept += len(desert["anchors"])
        sys.stderr.write(f"desert rescue: {desert['n_candidates']:,} dropped homozygous-snarl anchors; "
                         f"{len(desert['anchors']):,} sit in anchor steps > {a.desert_min_step:,} bp and are kept\n")

    sys.stderr.write(
        f"vg-call snarl anchors: kept {n_vgcall_kept:,}/{n_vgcall_in:,} "
        f"(gqn>={a.min_gqn}, reliability>={a.min_reliability})\n"
        f"RBH anchors: kept {n_rbh_kept:,}/{n_rbh_in:,} (binomial is_reliable=True; "
        f"{n_rbh_untested:,} untested, policy={a.rbh_missing})\n"
        f"total kept: {len(kept):,}/{n_in:,}\n"
        f"vg-call anchors with gqn '.': {n_missing_gqn:,}; kept by --keep-missing-gqn: {n_missing_gqn_kept:,}\n"
        f"homozygous-snarl anchors kept that the gqn/reliability thresholds would drop (--keep-hom-vcf): {n_hom_rescued:,}\n"
    )
    if rescue:
        sys.stderr.write(f"sparse rescue: {rescue['n_candidates']:,} rejected RBH sites with a perfect partner "
                         f"(n>={a.sparse_min_n}); {len(rescue['sites']):,} isolated (no accepted het within "
                         f"{a.sparse_max_dist:,} bp on their reads) -> rescued {len(rescue['anchors']):,} anchors\n")

    with open(out_json, "w") as fh:
        json.dump(kept, fh, separators=(",", ":"))

    with open(a.out_prefix + ".anchor_meta.tsv", "w") as out:
        out.write("\t".join(header) + "\n")
        for rec in kept:
            row = sidecar[rec[0]]
            out.write("\t".join(row[c] for c in header) + "\n")

    meta = {}
    meta_json_in = a.in_json.replace(".jsonl", "") + ".meta.json"
    if os.path.exists(meta_json_in):
        with open(meta_json_in) as fh:
            meta = json.load(fh)
    meta["class_aware_reliability_filter"] = {
        "tool": "filter_rbh_merged_by_class.py",
        "min_gqn": a.min_gqn, "min_reliability": a.min_reliability,
        "rbh_missing_policy": a.rbh_missing,
        "vgcall_in": n_vgcall_in, "vgcall_kept": n_vgcall_kept,
        "rbh_in": n_rbh_in, "rbh_kept": n_rbh_kept, "rbh_untested": n_rbh_untested,
        "vgcall_missing_gqn": n_missing_gqn, "keep_missing_gqn": a.keep_missing_gqn, "vgcall_missing_gqn_kept": n_missing_gqn_kept,
        "keep_hom_vcf": a.keep_hom_vcf, "hom_snarls": len(hom_snarls), "hom_anchors_rescued": n_hom_rescued,
        "desert_rescue_vcf": a.desert_rescue_vcf, "desert_min_step": a.desert_min_step, "desert_min_frac": a.desert_min_frac,
        "desert_exclude": a.desert_exclude, "desert_candidates": desert["n_candidates"] if desert else 0, "desert_rescued": len(desert["anchors"]) if desert else 0,
    }
    if rescue:
        meta["class_aware_reliability_filter"]["sparse_rescue"] = {
            "min_n": a.sparse_min_n, "max_dist": a.sparse_max_dist, "candidates": rescue["n_candidates"],
            "sites_rescued": len(rescue["sites"]), "anchors_rescued": len(rescue["anchors"])}
    with open(a.out_prefix + ".meta.json", "w") as fh:
        json.dump(meta, fh, indent=2)

    sys.stderr.write(f"wrote {out_json}\n")


if __name__ == "__main__":
    main()
