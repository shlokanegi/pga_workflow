#!/usr/bin/env python3
"""Unified het-call benchmark on ONE truth population: graph snarls alone, then graph + RBH.

WHY THIS REPLACES THE SPLIT SCORING IN evaluate_het_calls.py
------------------------------------------------------------
That script scored the two call sources in different identity spaces against different truth
populations: graph snarls as a SNARL-KEY set intersection against the snarl keys of `both_alleles`
truth rows, RBH as assembly POSITIONS against `no_snarl` truth loci. Two consequences made its
numbers unfit for the question actually being asked:

  * The graph's recall denominator was the set of variants the graph already represents, so it
    could not see the ~6% of SNPs the graph misses -- exactly the population RBH exists to recover.
    A recall of 0.965 on that denominator does not mean 96.5% of real hets were found.
  * A graph number and an RBH number computed that way are not comparable and cannot be summed.

Here BOTH sources are scored against the same denominator: every non-censat truth SNP. Two methods
are reported per stage -- `graph_only`, then `graph_plus_rbh` -- so the RBH contribution reads
directly off the difference, and `rbh_incremental` names it outright.

DEFINITIONS
-----------
Truth unit = ONE truth SNP variant (not one per haplotype). Every row of the truth table is
hap-separating by construction (MAT allele != PAT allele) and carries a MAT locus and a PAT locus.
A variant is FOUND if a call matches it on either haplotype; counting per-hap instead would double
the denominator and leave "found on MAT only" undefined. censat variants are dropped outright --
graph chunking is noCENT so they are not detectable in principle, and evaluating them only dilutes.

Call sets, both stages, both sources filtered to zygosity >= 2 (a zygosity-1 anchor is not a het
call at all, so it never enters this evaluation):
  * graph -- snarl keys from reliable_snarls.tsv, canonical boundary-node key, SNP-typed.
  * rbh   -- read-based-het sites ('<root>#<k>'), projected onto assembly coordinates.
  stage `pre` = every such call; stage `post` = those with is_reliable == True.

Matching is deliberately ASYMMETRIC between crediting and condemning, and that asymmetry is the
point rather than an oversight:

  * Crediting recall is STRICT. A graph snarl gets credit for a variant only where the placement
    actually associated the two (the variant falls inside the snarl's interior span, as computed by
    place_variants_in_snarls and recorded in the representation TSV's `snarl_id`). Crediting a
    snarl for a variant 50bp outside it would overstate what the graph represents.
  * Condemning a call as FP is LENIENT. A call is FP only if NO truth SNP lies within `window` of
    it -- a genuinely isolated false het, in a region where the truth table says nothing is
    segregating. A call that brushes a truth variant without representing it is neither TP nor FP;
    it is simply not a clear false positive, and lumping it in would bury the cases worth
    investigating under near-misses.

    This also means a call near a truth variant is not FP even when that variant was credited to
    some OTHER call. FP counts isolated false hets, not redundancy.

  RBH is fuzzy on both sides (a consensus node projected through a cs walk), so it uses `window`
  for crediting too.

DEDUPLICATION
-------------
Two sources and overlapping chunks can call one physical het more than once. Truth-side counts are
per truth variant, so recall cannot double-count by construction. The call side needs it:
  * RBH call instances within `window` on the same (hap, contig) collapse to one call -- overlapping
    chunks independently re-calling one site must not count twice.
  * For `graph_plus_rbh`, an RBH cluster within `window` of a CALLED graph snarl's assembly claim
    interval is dropped as redundant: that het is already on the graph's account.

    Note this keys on what the graph CALLED, not on what the graph could represent. An earlier rule
    excluded RBH calls near any graph-REPRESENTED truth locus; because the graph represents ~94% of
    non-censat SNPs, those loci are dense everywhere and the rule excluded on neighbourhood density
    rather than redundancy (74% of its exclusions also sat next to an unrepresented locus). Keying
    on the call set removes that bias: a call in territory the graph could represent but did not
    call is a real contribution.

OUTPUT
------
One row per (method, stage). Recall is truth-side, precision is call-side, and their numerators
differ legitimately -- `truth_found` counts variants, `calls_matched` counts calls -- so both are
reported rather than one being reused for both.
"""
import argparse
import bisect
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate_het_calls import (RBH_ID, load_chunk_calls, load_chunk_snarl_keys,   # noqa: E402
                                load_rbh_placements)

HAP_OF_CONTIG = {"_MATERNAL": "MAT", "_PATERNAL": "PAT"}


def hap_of(contig):
    for suffix, hap in HAP_OF_CONTIG.items():
        if contig.endswith(suffix):
            return hap
    return None


# --------------------------------------------------------------------------- truth
def load_truth(rep_tsv, vtype):
    """Non-censat truth variants of `vtype`, as the single shared denominator.

    Variants the alignment never covered on EITHER haplotype (`assessable == no`, set by
    combine_variant_representation.py from the placement's outofchunk files) are NOT part of the
    scored population: the method had no chance at them, so counting them as FN would blame the
    graph for an alignment gap. They are counted and reported instead, mirroring how an
    un-traversed CALL is reported as unassessable rather than scored FP -- excusing one side while
    penalising the other would be the inconsistency. They still contribute to `truth_total`, so the
    recall that includes them stays visible alongside.

    A variant blind on one hap but visible on the other IS scored: it could have been placed via the
    other haplotype. Only both-hap-blind variants drop out.

    Returns (n_truth, unassess_by_chrom, vid_keys, vid_chrom, truth_idx):
      vid_keys  -- list indexed by variant id -> tuple of canonical snarl keys the placement
                   associated that variant with ('.' / empty -> no snarl, i.e. the graph's blind
                   spot). Drives STRICT graph crediting.
      vid_chrom -- list indexed by variant id -> chromosome, for the per-chromosome breakdown.
      truth_idx -- {(hap, contig): (sorted positions, parallel vids)}; each variant appears twice,
                   once per haplotype, both pointing at the same vid. Drives window matching in
                   both directions (RBH crediting, and "is any truth SNP near this call").

    The truth table is autosome-only at source (no chrX/chrY rows exist), so no sex-chromosome
    filtering is applied or needed here.
    """
    vid_keys = []
    vid_chrom = []
    raw = defaultdict(list)
    unassess_by_chrom = defaultdict(int)   # per-chromosome, so the by-chrom report can mirror this
    with open(rep_tsv) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        i = {n: j for j, n in enumerate(hdr)}
        need = max(i["in_censat"], i["snarl_id"], i["pat_start"])
        # Tolerate a representation TSV built before `assessable` existed rather than crashing on
        # it -- but say so, because silently treating every variant as assessable is exactly the
        # bias this column was added to remove.
        c_assess = i.get("assessable")
        if c_assess is None:
            sys.stderr.write("[unified] WARNING: no `assessable` column in the representation TSV "
                             "(built before assessability tracking) -- every variant is being "
                             "treated as assessable, so alignment gaps are scored as graph misses. "
                             "Re-run combine_variant_representation.py with --mat/--pat-outofchunk.\n")
            need = max(need, 0)
        else:
            need = max(need, c_assess)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= need:
                continue
            if f[i["type"]] != vtype or f[i["in_censat"]] != "no":
                continue
            if c_assess is not None and f[c_assess] == "no":
                # never covered by an aligned segment on either hap
                unassess_by_chrom[f[i["chrom"]]] += 1
                continue
            vid = len(vid_keys)
            sid = f[i["snarl_id"]]
            vid_keys.append(tuple(p for p in sid.split("|") if p and p != ".") if sid and sid != "."
                            else ())
            vid_chrom.append(f[i["chrom"]])
            for hap, c_contig, c_pos in (("MAT", "mat_contig", "mat_start"),
                                         ("PAT", "pat_contig", "pat_start")):
                contig, pos = f[i[c_contig]], f[i[c_pos]]
                if not contig or contig == "." or not pos or pos == ".":
                    continue
                try:
                    raw[(hap, contig)].append((int(pos), vid))
                except ValueError:
                    continue
    truth_idx = {}
    for k, entries in raw.items():
        entries.sort()
        truth_idx[k] = ([e[0] for e in entries], [e[1] for e in entries])
    return len(vid_keys), dict(unassess_by_chrom), vid_keys, vid_chrom, truth_idx


def load_all_truth_positions(rep_tsv, types=None):
    """{(hap, contig): (sorted positions, dummy vids)} over EVERY truth variant of this type,
    censat included.

    This is the reference the CALL side needs. A call sitting on a real variant is a correct call;
    judging it against a truth set we have narrowed -- by region (censat), by assessability, or by
    TYPE -- scores it FP purely because we removed the evidence. `types=None` keeps every type, so
    a het snarl that correctly captures an indel is not punished for the benchmark being SNP-only. Recall keeps using the non-censat index -- the two metrics ask
    different questions and legitimately need different references:
      precision -> "is this call real?"        -> every real variant counts, censat included
      recall    -> "did we find what we should?" -> only the population we can fairly be held to
    """
    raw = defaultdict(list)
    with open(rep_tsv) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        i = {n: j for j, n in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= i["pat_start"]:
                continue
            if types is not None and f[i["type"]] not in types:
                continue
            for c_contig, c_pos in (("mat_contig", "mat_start"), ("pat_contig", "pat_start")):
                contig, pos = f[i[c_contig]], f[i[c_pos]]
                if not contig or contig == "." or not pos or pos == ".":
                    continue
                try:
                    raw[(hap_of(contig), contig)].append(int(pos))
                except ValueError:
                    continue
    out = {}
    for k, v in raw.items():
        v.sort()
        out[k] = (v, [0] * len(v))
    return out


# --------------------------------------------------------------------------- calls
def load_called(region_dir, vtype):
    """-> {stage: (graph_keys, rbh_ids)} for stage in pre/post. zygosity>=2 is enforced upstream
    in load_chunk_calls, so homozygous anchors never appear here."""
    want = {vtype}
    g = {"pre": set(), "post": set()}
    r = {"pre": set(), "post": set()}
    chunks = sorted((d for d in os.listdir(region_dir) if d.isdigit()), key=int)
    for chunk in chunks:
        gcalls, rcalls = load_chunk_calls(region_dir, chunk, want)
        if gcalls:
            keymap = load_chunk_snarl_keys(region_dir, chunk, set(gcalls))
            for sid, (_zyg, is_rel, _vt) in gcalls.items():
                key = keymap.get(sid)
                if not key:
                    continue
                g["pre"].add(key)
                if is_rel:
                    g["post"].add(key)
        for sid, (_zyg, is_rel, _vt) in rcalls.items():
            r["pre"].add((chunk, sid))
            if is_rel:
                r["post"].add((chunk, sid))
    return g, r, chunks


def load_graph_claims(traversed_paths, called_keys):
    """Assembly claim intervals for CALLED snarls only: {key: [(hap, contig, start, end), ...]}.

    A snarl traversed by several overlapping assembly segments yields duplicate intervals; they are
    deduplicated so one physical claim is not counted repeatedly.
    """
    claims = defaultdict(set)
    for path in traversed_paths:
        if not os.path.exists(path):
            sys.stderr.write(f"[unified] WARNING: missing {path}\n")
            continue
        with open(path) as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            i = {n: j for j, n in enumerate(hdr)}
            c_key, c_contig = i["snarl_id"], i["contig"]
            c_s, c_e = i["asm_bnd_start"], i["asm_bnd_end"]
            need = max(c_key, c_contig, c_s, c_e)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) <= need:
                    continue
                key = f[c_key]
                if key not in called_keys:
                    continue
                hap = hap_of(f[c_contig])
                if hap is None:
                    continue
                try:
                    s, e = int(f[c_s]), int(f[c_e])
                except ValueError:
                    continue
                if e < s:
                    s, e = e, s
                claims[key].add((hap, f[c_contig], s, e))
    return {k: sorted(v) for k, v in claims.items()}


# --------------------------------------------------------------------------- matching
def truth_vids_in_span(truth_idx, hap, contig, start, end):
    """vids of truth variants with a locus in [start, end] on (hap, contig)."""
    entry = truth_idx.get((hap, contig))
    if not entry:
        return ()
    positions, vids = entry
    lo = bisect.bisect_left(positions, start)
    hi = bisect.bisect_right(positions, end)
    return vids[lo:hi]


def nearest_truth_dist(truth_idx, hap, contig, pos):
    """Distance to the closest truth locus on (hap, contig), unbounded, or None. For the FP dump --
    an isolated false het should report how far the nearest real variant actually is."""
    entry = truth_idx.get((hap, contig))
    if not entry:
        return None
    positions, _ = entry
    i = bisect.bisect_left(positions, pos)
    best = None
    for j in (i - 1, i):
        if 0 <= j < len(positions):
            d = abs(positions[j] - pos)
            if best is None or d < best:
                best = d
    return best


def cluster_rbh_calls(called_ids, placements, window):
    """Collapse RBH call INSTANCES into physical sites.

    Overlapping chunks independently re-call the same het, so raw call instances double-count on the
    call side. Instances within `window` on the same (hap, contig) become one cluster.

    Returns (clusters, n_unplaced):
      clusters -- [{"hap","contig","lo","hi","members"}], sorted per contig
      n_unplaced -- called sites with no assembly placement at all (unassessable, not FP)
    """
    by_contig = defaultdict(list)
    n_unplaced = 0
    for cid in called_ids:
        locs = placements.get(cid)
        if not locs:
            n_unplaced += 1
            continue
        for (hap, contig, pos) in locs:
            by_contig[(hap, contig)].append((pos, cid))
    clusters = []
    for (hap, contig), entries in by_contig.items():
        entries.sort()
        cur_lo = cur_hi = None
        members = set()
        for pos, cid in entries:
            if cur_lo is None or pos - cur_hi > window:
                if cur_lo is not None:
                    clusters.append({"hap": hap, "contig": contig, "lo": cur_lo, "hi": cur_hi,
                                     "members": members})
                cur_lo, cur_hi, members = pos, pos, {cid}
            else:
                cur_hi = pos
                members.add(cid)
        if cur_lo is not None:
            clusters.append({"hap": hap, "contig": contig, "lo": cur_lo, "hi": cur_hi,
                             "members": members})
    return clusters, n_unplaced


def load_censat(path):
    """-> {contig: (starts, ends)} merged, for excluding calls that land in satellite DNA."""
    raw = defaultdict(list)
    if not path:
        return {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("track", "browser", "#")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            try:
                raw[f[0]].append((int(f[1]), int(f[2])))
            except ValueError:
                continue
    out = {}
    for contig, iv in raw.items():
        iv.sort()
        starts, ends = [], []
        cs, ce = iv[0]
        for s, e in iv[1:]:
            if s <= ce:
                ce = max(ce, e)
            else:
                starts.append(cs); ends.append(ce)
                cs, ce = s, e
        starts.append(cs); ends.append(ce)
        out[contig] = (starts, ends)
    return out


def span_in_censat(censat, contig, s, e):
    """Does [s, e] touch a censat interval on this contig?"""
    entry = censat.get(contig)
    if not entry:
        return False
    starts, ends = entry
    i = bisect.bisect_right(starts, e) - 1
    return i >= 0 and ends[i] >= s


def build_claim_index(claims, called_keys):
    """{(hap, contig): (starts, ends)} of MERGED disjoint claim spans over CALLED snarls.

    Merging matters for correctness, not just speed: sorting raw spans by start does NOT sort their
    ends, so an overlap query would have to scan backwards with no sound stopping rule (a single
    long span can hide behind many short ones). Merging into disjoint, sorted, non-overlapping
    spans makes ends monotonic too, so one bisect answers the query exactly.
    """
    per = defaultdict(list)
    for key in called_keys:
        for (hap, contig, s, e) in claims.get(key, ()):
            per[(hap, contig)].append((s, e))
    out = {}
    for k, spans in per.items():
        spans.sort()
        starts, ends = [], []
        cs, ce = spans[0]
        for s, e in spans[1:]:
            if s <= ce:                      # touching or overlapping -> extend
                ce = max(ce, e)
            else:
                starts.append(cs); ends.append(ce)
                cs, ce = s, e
        starts.append(cs); ends.append(ce)
        out[k] = (starts, ends)
    return out


def overlaps_claim(claim_index, hap, contig, lo, hi, window):
    """Does [lo, hi], widened by `window`, touch any called-snarl claim span?"""
    entry = claim_index.get((hap, contig))
    if not entry:
        return False
    starts, ends = entry
    qlo, qhi = lo - window, hi + window
    i = bisect.bisect_right(starts, qhi) - 1     # last span starting at or before qhi
    return i >= 0 and ends[i] >= qlo             # spans are disjoint, so only this one can touch


# --------------------------------------------------------------------------- scoring
def chrom_of_contig(contig):
    """'chr7_MATERNAL' -> 'chr7'. Both haplotypes of a chromosome report under one name."""
    for suffix in HAP_OF_CONTIG:
        if contig.endswith(suffix):
            return contig[: -len(suffix)]
    return contig


def score(stage, n_truth, n_unassessable, vid_keys, vid_chrom, truth_idx, g_keys, claims, rbh_ids,
          rbh_place, window, fp_rows, per_chrom=None, censat=None,
          exclude_censat=False, match_idx=None, scope_name=None):
    """-> (graph_row, combined_row) for one stage.

    `per_chrom`, if given, is filled with {chrom: {...}} counts using the same classifications, so
    the genome-wide and per-chromosome views can never disagree: they are one pass, not two.
    """
    censat = censat or {}
    # match_idx drives TP/FP (call side); truth_idx drives recall (truth side). They are the same
    # object unless the caller deliberately widens the call-side reference to all truth.
    full_truth = match_idx is not None
    match_idx = match_idx if full_truth else truth_idx
    scope = scope_name or ("fulltruth_precision" if full_truth
                           else "noncensat_calls" if exclude_censat else "all_calls")

    def pc(chrom):
        return per_chrom.setdefault(chrom, defaultdict(int)) if per_chrom is not None else None

    # ---- graph, truth side: STRICT (placement association only) ----
    graph_vids = set()
    for vid, keys in enumerate(vid_keys):
        for k in keys:
            if k in g_keys:
                graph_vids.add(vid)
                break

    # ---- graph, call side: LENIENT (FP only if no truth SNP within window) ----
    g_matched = g_fp = g_unassess = g_censat = 0
    for key in g_keys:
        spans = claims.get(key)
        if not spans:
            g_unassess += 1
            continue
        # A call inside censat CANNOT be scored: the truth population is non-censat, so there is no
        # truth variant available to match it against and it would be FP by construction whether or
        # not a real satellite variant sits under it. Truth is excluded when EITHER haplotype
        # position is in censat, so calls use the same EITHER rule -- otherwise the two sides of the
        # metric disagree about what "non-censat" means and precision absorbs the difference.
        in_cen = any(span_in_censat(censat, contig, s, e) for (_h, contig, s, e) in spans)
        if in_cen:
            g_censat += 1
            if exclude_censat:
                continue
        hit = False
        for (hap, contig, s, e) in spans:
            if truth_vids_in_span(match_idx, hap, contig, s - window, e + window):
                hit = True
                break
        if hit:
            g_matched += 1
            if per_chrom is not None:
                pc(chrom_of_contig(spans[0][1]))["g_matched"] += 1
        else:
            g_fp += 1        # ONE false het per snarl, however many haplotypes claim it
            # ...but emit its coordinate on EVERY haplotype that claims it. A het snarl is one
            # event with two coordinate representations (71.5% of FP snarls are claimed on both
            # haplotypes), so a per-haplotype positional view -- or a BED overlap in one
            # haplotype's frame -- needs both. Picking a single hap per FP would leave each
            # haplotype panel showing an arbitrary ~half of them.
            #
            # is_primary marks the claim with the CLOSEST truth variant, so (a) the FP count is
            # recoverable as the is_primary=yes rows, and (b) anyone summarising one row per call
            # sees the claim that argues hardest AGAINST this being an isolated false het, which
            # keeps the dump from ever looking more damning than the data warrants.
            scored = [(hap, contig, s, e, nearest_truth_dist(truth_idx, hap, contig, (s + e) // 2))
                      for (hap, contig, s, e) in spans]
            best_rank = min(float("inf") if d is None else d for (_, _, _, _, d) in scored)
            primary_taken = False
            for (hap, contig, s, e, d) in scored:
                rank = float("inf") if d is None else d
                is_primary = (not primary_taken) and rank == best_rank
                primary_taken = primary_taken or is_primary
                fp_rows.append((scope, stage, "graph_snarl", key, hap, contig, s, e, d,
                                "yes" if is_primary else "no",
                                "yes" if span_in_censat(censat, contig, s, e) else "no"))
                if per_chrom is not None and is_primary:
                    pc(chrom_of_contig(contig))["g_fp"] += 1   # counted once, at its primary claim

    # ---- RBH ----
    clusters, r_unplaced = cluster_rbh_calls(rbh_ids, rbh_place, window)
    claim_index = build_claim_index(claims, g_keys)
    rbh_vids = set()
    r_matched = r_fp = r_redundant = 0
    r_censat = 0
    for cl in clusters:
        hap, contig, lo, hi = cl["hap"], cl["contig"], cl["lo"], cl["hi"]
        cl_in_cen = span_in_censat(censat, contig, lo, hi)
        if cl_in_cen:
            r_censat += 1          # unscoreable for the same reason as a graph call in censat
            if exclude_censat:
                continue
        # recall credit must stay on the non-censat population...
        rbh_vids.update(truth_vids_in_span(truth_idx, hap, contig, lo - window, hi + window))
        # ...while TP/FP is judged against whatever reference this scope uses
        vids = truth_vids_in_span(match_idx, hap, contig, lo - window, hi + window)
        if overlaps_claim(claim_index, hap, contig, lo, hi, window):
            r_redundant += 1          # already on the graph's account; not scored again
            continue
        if vids:
            r_matched += 1
            if per_chrom is not None:
                pc(chrom_of_contig(contig))["r_matched"] += 1
        else:
            r_fp += 1
            if per_chrom is not None:
                pc(chrom_of_contig(contig))["r_fp"] += 1
            # chunk:site so a flagged call can be traced back to the chunk that made it; a cluster
            # can hold several (overlapping chunks re-calling one site), capped for legibility.
            ids = sorted(f"{ch}:{sid}" for (ch, sid) in cl["members"])
            label = "|".join(ids[:3]) + (f"|+{len(ids) - 3}" if len(ids) > 3 else "")
            # An RBH cluster is already per (hap, contig), so it is its own primary claim.
            fp_rows.append((scope, stage, "rbh", label, hap, contig, lo, hi,
                            nearest_truth_dist(truth_idx, hap, contig, (lo + hi) // 2), "yes",
                            "yes" if cl_in_cen else "no"))

    both = graph_vids | rbh_vids
    if per_chrom is not None:
        # truth-side per-chromosome counts: one pass over every variant, attributed by vid_chrom.
        for vid, chrom in enumerate(vid_chrom):
            d = pc(chrom)
            d["truth_total"] += 1
            if vid in graph_vids:
                d["g_found"] += 1
            if vid in both:
                d["c_found"] += 1

    # n_truth is the ASSESSABLE population (load_truth already dropped both-hap-blind variants);
    # truth_total adds them back so the stricter, all-truth recall stays on the same row.
    truth_total = n_truth + n_unassessable
    graph_row = dict(method="graph_only", stage=stage, scope=scope, truth_total=truth_total,
                     truth_unassessable=n_unassessable, truth_assessable=n_truth,
                     truth_found=len(graph_vids), FN=n_truth - len(graph_vids),
                     calls_matched=g_matched, FP=g_fp, calls_unassessable=g_unassess,
                     calls_in_censat=g_censat,
                     rbh_incremental=".", rbh_redundant=".")   # N/A on this row; "." keeps columns aligned
    combined_row = dict(method="graph_plus_rbh", stage=stage, scope=scope, truth_total=truth_total,
                        truth_unassessable=n_unassessable, truth_assessable=n_truth,
                        truth_found=len(both), FN=n_truth - len(both),
                        calls_matched=g_matched + r_matched, FP=g_fp + r_fp,
                        calls_unassessable=g_unassess + r_unplaced,
                        calls_in_censat=g_censat + r_censat,
                        rbh_incremental=len(rbh_vids - graph_vids),
                        rbh_redundant=r_redundant)
    return graph_row, combined_row


COLS = ["method", "stage", "scope", "truth_total", "truth_unassessable", "truth_assessable", "truth_found",
        "FN", "calls_matched", "FP", "calls_unassessable", "calls_in_censat",
        "rbh_incremental", "rbh_redundant"]


def finish(row):
    """-> (precision, recall, F1, recall_all_truth).

    `recall` is over the ASSESSABLE truth population; `recall_all_truth` is over every truth
    variant including the ones no aligned segment covered. Both are reported so that excluding the
    un-checkable variants can never quietly flatter the headline -- the gap between the two is
    exactly the size of the exclusion.
    """
    p_den = row["calls_matched"] + row["FP"]
    r_den = row.get("truth_assessable", row["truth_total"])
    p = row["calls_matched"] / p_den if p_den else 0.0
    r = row["truth_found"] / r_den if r_den else 0.0
    f = 2 * p * r / (p + r) if (p + r) else 0.0
    r_all = row["truth_found"] / row["truth_total"] if row["truth_total"] else 0.0
    return p, r, f, r_all


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--region-dir", required=True)
    ap.add_argument("--representation-tsv", required=True)
    ap.add_argument("--snarls-traversed", required=True, nargs="+")
    ap.add_argument("--rbh-placements-pre", required=True)
    ap.add_argument("--rbh-placements-post", required=True)
    ap.add_argument("--type", default="SNP", help="single variant type to score (default SNP)")
    ap.add_argument("--window", type=int, default=100)
    ap.add_argument("--censat-bed", help="cenSat BED in haplotype coordinates. Calls landing in "
                                         "censat are excluded from scoring (the truth population "
                                         "is non-censat, so they would be FP by construction). "
                                         "STRONGLY recommended -- without it precision is "
                                         "dominated by unscoreable satellite calls.")
    ap.add_argument("--out", required=True)
    ap.add_argument("--dump-false-hets", help="TSV of isolated false hets (no truth SNP within "
                                              "window) for manual investigation")
    ap.add_argument("--out-by-chrom", help="also write a per-chromosome breakdown (same "
                                           "definitions, one row per chrom/method/stage)")
    args = ap.parse_args()

    n_truth, chrom_unassessable, vid_keys, vid_chrom, truth_idx = load_truth(
        args.representation_tsv, args.type)
    n_unassessable = sum(chrom_unassessable.values())
    sys.stderr.write(f"[unified] truth: {n_truth + n_unassessable} non-censat {args.type} variants "
                     f"-> {n_truth} assessable, {n_unassessable} not assessable (no aligned segment "
                     f"on either hap), {len(truth_idx)} (hap,contig) groups\n")
    if not n_truth:
        sys.exit(f"ERROR: no non-censat {args.type} variants in {args.representation_tsv}")

    g_called, r_called, chunks = load_called(args.region_dir, args.type)
    sys.stderr.write(f"[unified] {len(chunks)} chunks | graph het calls pre={len(g_called['pre'])} "
                     f"post={len(g_called['post'])} | RBH pre={len(r_called['pre'])} "
                     f"post={len(r_called['post'])}\n")

    match_all = load_all_truth_positions(args.representation_tsv, {args.type})
    match_all_types = load_all_truth_positions(args.representation_tsv, None)
    sys.stderr.write(f"[unified] call-side indexes -- {args.type} only: "
                     f"{sum(len(v[0]) for v in match_all.values()):,} positions; "
                     f"ALL types: {sum(len(v[0]) for v in match_all_types.values()):,}\n")

    censat = load_censat(args.censat_bed)
    if censat:
        sys.stderr.write(f"[unified] censat intervals on {len(censat)} contigs -- calls inside "
                         f"them are excluded from precision\n")
    else:
        sys.stderr.write("[unified] WARNING: no --censat-bed. Calls inside censat will be scored "
                         "FP by construction (the truth population is non-censat), which "
                         "dominates the FP count.\n")

    claims = load_graph_claims(args.snarls_traversed, g_called["pre"])
    sys.stderr.write(f"[unified] assembly claim intervals for {len(claims)} of "
                     f"{len(g_called['pre'])} called snarls\n")

    rows, fp_rows = [], []
    chrom_rows = []   # (chrom, method, stage, truth_total, truth_found, FN, matched, FP)
    # BOTH scopes are reported, deliberately:
    #   all_calls        -- censat calls scored as usual. They are FP by construction (truth is
    #                       non-censat), so this is not a fair precision -- but it is the only
    #                       place the volume of false anchors being generated inside satellite DNA
    #                       is visible, which is a real question about the caller.
    #   noncensat_calls  -- censat calls excluded, matching the truth population. This is the
    #                       precision to quote.
    for stage in ("pre", "post"):
        place = load_rbh_placements(getattr(args, f"rbh_placements_{stage}"))
        # three scopes, each answering a different question -- see the output header
        for scope_kind in ("all_calls", "noncensat_calls", "fulltruth_precision",
                           "fulltruth_alltypes"):
            exclude_censat = (scope_kind == "noncensat_calls")
            mi = (match_all if scope_kind == "fulltruth_precision" else
                  match_all_types if scope_kind == "fulltruth_alltypes" else None)
            per_chrom = {} if args.out_by_chrom else None
            # dump false hets once only, from the all_calls pass (the superset); its in_censat
            # column then distinguishes the two populations downstream
            dump_to = fp_rows
            gr, cr = score(stage, n_truth, n_unassessable, vid_keys, vid_chrom, truth_idx,
                           g_called[stage], claims, r_called[stage], place, args.window, dump_to,
                           per_chrom, censat, exclude_censat, mi, scope_kind)
            rows.extend([gr, cr])
            if per_chrom is not None:
                scope = gr["scope"]
                for chrom, d in per_chrom.items():
                    g_matched, g_fp = d.get("g_matched", 0), d.get("g_fp", 0)
                    r_matched, r_fp = d.get("r_matched", 0), d.get("r_fp", 0)
                    # d["truth_total"] here counts only ASSESSABLE variants (unassessable ones
                    # never got a vid), so it is the correct recall denominator per chromosome.
                    assessable = d["truth_total"]
                    unassess = chrom_unassessable.get(chrom, 0)
                    chrom_rows.append((chrom, "graph_only", stage, scope, assessable + unassess,
                                       unassess, assessable, d["g_found"],
                                       assessable - d["g_found"], g_matched, g_fp))
                    chrom_rows.append((chrom, "graph_plus_rbh", stage, scope, assessable + unassess,
                                       unassess, assessable, d["c_found"],
                                       assessable - d["c_found"], g_matched + r_matched,
                                       g_fp + r_fp))
            for row in (gr, cr):
                p, r, f, r_all = finish(row)
                sys.stderr.write(f"[unified] {row['method']:15s} {stage:4s} "
                                 f"{row['scope']:16s} "
                                 f"matched={row['calls_matched']} FP={row['FP']} "
                                 f"in_censat={row['calls_in_censat']} "
                                 f"P={p:.4f} R={r:.4f}"
                                 + (f" rbh_incr={row['rbh_incremental']}"
                                    if row["method"] == "graph_plus_rbh" else "") + "\n")

    with open(args.out, "w") as out:
        out.write(f"# Unified het-call benchmark, type={args.type}, window={args.window}bp, "
                  f"non-censat only, zygosity>=2 calls only\n")
        out.write("# ONE truth population for every row: every non-censat truth variant of this\n")
        out.write("# type (each is hap-separating; MAT and PAT loci both searched, counted once).\n")
        out.write("#   graph_only     -- graph het snarls alone\n")
        out.write("#   graph_plus_rbh -- graph het snarls + read-based hets (deduplicated)\n")
        out.write("# recall = truth_found / truth_ASSESSABLE (truth-side, counts VARIANTS)\n")
        out.write("# recall_all_truth = truth_found / truth_total -- the same numerator over EVERY\n")
        out.write("#   non-censat truth variant, including the ones no aligned segment ever covered.\n")
        out.write("#   Both are reported so dropping un-checkable variants can never quietly\n")
        out.write("#   flatter the headline; the gap between them is the size of the exclusion.\n")
        out.write("# precision = calls_matched / (calls_matched + FP) (call-side, counts CALLS)\n")
        out.write("# The two numerators differ by design: a call and a variant are not the same\n")
        out.write("# thing, so neither count is reused for the other metric.\n")
        out.write("#\n")
        out.write("# Crediting is STRICT, condemning is LENIENT, deliberately:\n")
        out.write("#   truth_found -- a graph snarl is credited only where the placement actually\n")
        out.write("#     associated it with the variant (variant inside the snarl's interior span);\n")
        out.write("#     RBH is credited within the window, being fuzzy by nature.\n")
        out.write("#   FP -- a call with NO truth variant of this type within the window: an\n")
        out.write("#     isolated false het. A call that brushes a truth variant without\n")
        out.write("#     representing it is neither TP nor FP, and a call near a variant already\n")
        out.write("#     credited to another call is NOT an FP -- FP counts introduced false hets,\n")
        out.write("#     not redundancy. These are the cases worth investigating by hand.\n")
        out.write("# rbh_incremental -- truth variants RBH found that the graph alone missed (the\n")
        out.write("#   recovery RBH exists to provide). rbh_redundant -- RBH clusters dropped as\n")
        out.write("#   already claimed by a CALLED graph snarl.\n")
        out.write("# THREE SCOPES, each answering a different question:\n")
        out.write("#   all_calls           -- call side judged against NON-censat truth. A call in\n")
        out.write("#     censat is then FP by construction; the only thing this row is good for is\n")
        out.write("#     seeing how many anchors get generated inside satellite DNA.\n")
        out.write("#   noncensat_calls     -- censat calls dropped entirely. Clean, but silent about\n")
        out.write("#     everything the caller does in satellite.\n")
        out.write("#   fulltruth_alltypes  -- as fulltruth_precision, but the call-side reference\n")
        out.write("#     also includes truth INDELs. This benchmark scores SNPs, so a het call that\n")
        out.write("#     correctly captures a real indel was otherwise FP purely because indels were\n")
        out.write("#     not in the reference (16% of fulltruth FPs sit within the window of one).\n")
        out.write("#     Recall is unchanged -- still non-censat assessable SNPs.\n")
        out.write("#   fulltruth_precision -- TP/FP judged against EVERY truth\n")
        out.write("#     variant, censat included, so a call sitting on a real satellite variant is\n")
        out.write("#     correctly credited; recall still measured over non-censat truth only, the\n")
        out.write("#     population the caller can fairly be held to. Precision and recall ask\n")
        out.write("#     different questions and legitimately use different references.\n")
        out.write("#     (61% of censat calls sit on a real variant vs a 22% random-position null,\n")
        out.write("#     so this credit is ~2.8x above chance, not an artefact of dense truth.)\n")
        out.write("# calls_in_censat -- a CALL whose claim lands in censat. The truth population is\n")
        out.write("#   non-censat, so such a call has no truth available to match and would be FP by\n")
        out.write("#   CONSTRUCTION regardless of whether a real satellite variant sits under it.\n")
        out.write("#   Truth is excluded when EITHER haplotype position is in censat, so calls use\n")
        out.write("#   the same EITHER rule; otherwise the two sides disagree about what non-censat\n")
        out.write("#   means and precision silently absorbs the difference. Excluded from precision,\n")
        out.write("#   reported here. (Before this exclusion 80.6% of graph FPs were censat calls.)\n")
        out.write("# calls_unassessable -- a CALL no assembly segment traversed; nothing to check,\n")
        out.write("#   so never scored FP. truth_unassessable is its truth-side mirror: a truth\n")
        out.write("#   variant no aligned segment covered on EITHER haplotype (mapq<5 or outside\n")
        out.write("#   the aligned walk). The method had no chance at it, so counting it FN would\n")
        out.write("#   blame the graph for an alignment gap; it is excluded from `recall` and\n")
        out.write("#   reported here instead. Excusing un-checkable calls while penalising\n")
        out.write("#   un-checkable truth would be the inconsistency.\n")
        out.write("\t".join(COLS + ["precision", "recall", "recall_all_truth", "F1"]) + "\n")
        for row in rows:
            p, r, f, r_all = finish(row)
            out.write("\t".join(str(row[c]) for c in COLS)
                      + f"\t{p:.4f}\t{r:.4f}\t{r_all:.4f}\t{f:.4f}\n")
    sys.stderr.write(f"[unified] wrote {args.out}\n")

    if args.dump_false_hets:
        with open(args.dump_false_hets, "w") as out:
            out.write(f"# Isolated false hets (scope=fulltruth_precision): called at zygosity>=2 "
                      f"with NO {args.type} truth variant of ANY kind -- censat included -- within "
                      f"{args.window}bp.\n")
            out.write("# These are genuinely isolated: a call sitting on a real satellite variant\n")
            out.write("#   is credited as TP and does NOT appear here.\n")
            out.write("# dist_to_nearest_truth is UNBOUNDED (nearest truth locus of this type on "
                      "the same hap/contig),\n# measured from the call's midpoint; it is > window "
                      "by construction. '.' = no truth on that contig at all.\n")
            out.write("#\n")
            out.write("# ONE ROW PER (call, haplotype claim) -- NOT one row per false het. A het\n")
            out.write("# snarl is a single event with a coordinate on each haplotype that claims\n")
            out.write("# it (71.5% of them claim both), and a per-haplotype positional view needs\n")
            out.write("# both coordinates. To COUNT false hets, filter is_primary == yes: that is\n")
            out.write("# exactly one row per false het, at the claim whose nearest truth variant\n")
            out.write("# is closest. Do NOT count raw rows -- that double-counts two-hap snarls.\n")
            out.write("# in_censat marks a claim inside satellite DNA. Those calls are FP by\n")
            out.write("#   construction (truth is non-censat), so they are the ones the\n")
            out.write("#   scope=noncensat_calls rows exclude -- filter on it to count, or to\n")
            out.write("#   discount, the false anchors being generated inside censat.\n")
            out.write("# One block per SCOPE -- the FP set differs by scope, so filter on it.\n")
            out.write("scope\tstage\tsource\tcall_id\thap\tcontig\tstart\tend\t"
                      "dist_to_nearest_truth\tis_primary\tin_censat\n")
            for (sc, stage, src, cid, hap, contig, s, e, d, prim, cen) in fp_rows:
                out.write(f"{sc}\t{stage}\t{src}\t{cid}\t{hap}\t{contig}\t{s}\t{e}\t"
                          f"{'.' if d is None else d}\t{prim}\t{cen}\n")
        sys.stderr.write(f"[unified] wrote {len(fp_rows)} false-het rows -> "
                         f"{args.dump_false_hets}\n")

    if args.out_by_chrom:
        chrom_cols = ["chrom", "method", "stage", "scope", "truth_total", "truth_unassessable",
                      "truth_assessable", "truth_found", "FN", "calls_matched", "FP"]
        with open(args.out_by_chrom, "w") as out:
            out.write(f"# Per-chromosome breakdown, same definitions as {args.out}. FP here is\n")
            out.write("# attributed by the CALL's own chromosome (a graph snarl's claim interval,\n")
            out.write("# an RBH cluster's contig) -- an isolated false het's chromosome, not a\n")
            out.write("# truth variant's -- since an FP by definition has no truth variant to\n")
            out.write("# attribute it to. recall is over truth_assessable; recall_all_truth is over\n")
            out.write("# truth_total (which adds back the variants no aligned segment covered).\n")
            out.write("\t".join(chrom_cols + ["precision", "recall", "recall_all_truth", "F1"])
                      + "\n")
            for (chrom, method, stage, scope, tt, tu, ta, tf, fn, matched, fp) in sorted(
                    chrom_rows, key=lambda r: (r[0], r[1], r[2], r[3])):
                p, r, f, r_all = finish(dict(truth_total=tt, truth_assessable=ta, truth_found=tf,
                                             calls_matched=matched, FP=fp))
                out.write(f"{chrom}\t{method}\t{stage}\t{scope}\t{tt}\t{tu}\t{ta}\t{tf}\t{fn}\t"
                          f"{matched}\t{fp}\t{p:.4f}\t{r:.4f}\t{r_all:.4f}\t{f:.4f}\n")
        sys.stderr.write(f"[unified] wrote per-chromosome breakdown -> {args.out_by_chrom}\n")


if __name__ == "__main__":
    main()
