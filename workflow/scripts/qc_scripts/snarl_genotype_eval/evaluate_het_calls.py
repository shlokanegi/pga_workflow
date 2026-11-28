#!/usr/bin/env python3
"""
Precision / recall of HET calling, stage-consistent across BOTH call sources.

Two call sources, evaluated at TWO reliability stages from ONE common table
(`reliable_snarls.tsv`, which lists every pre-reliability candidate with its zygosity and its
is_reliable verdict, using integer ids for graph leaf snarls and `<root>#<k>` ids for RBH sites):

                     PRE-reliability            POST-reliability
    graph snarl      zygosity>=2                zygosity>=2 AND is_reliable
    RBH site         zygosity>=2                zygosity>=2 AND is_reliable

Ground truth comes from the MAT-vs-PAT assembly comparison already computed by this framework:

  graph snarl is a TRUE het  <- some truth variant maps into it with allele_representation
                                == 'both_alleles' (MAT and PAT genuinely take different graph
                                alleles there)

  TP = called AND true          FP = called AND assessable AND not true
  FN = true AND not called      (TN is the uninteresting bulk and is not reported)

RBH is scored differently, and deliberately so. It exists to recover what the graph does NOT
represent, so the question it must answer is: of the truth variants the graph misses, how well
does RBH find them -- without being credited for regions the graph-snarl evaluation already
covers. Its scoring is therefore scoped twice over:

  * truth population (precision AND recall): represented_by_snarl == 'no' hap-loci only.
  * call set: RBH calls landing within `--window` of a represented_by_snarl == 'yes' locus are
    EXCLUDED before scoring -- neither TP nor FP, and absent from the recall call set too, so
    precision and recall see exactly the same calls. Reported as excluded_graph_overlap.
  * a call with no assembly placement stays 'unassessable', as before.

  TP = filtered call near a no_snarl locus     FP = filtered call near none
  recovered = no_snarl locus with >=1 filtered call nearby       FN = the rest of that population

The pre->post delta in FN is the headline number: truth variants lost to reliability filtering.

CAVEAT on FP: a called het with no nearby truth variant is not necessarily a pipeline error --
the MAT-vs-PAT truth table can legitimately lack a real variant (assembly-alignment gaps, MNPs
split differently by the cs parser). FP is therefore an UPPER BOUND on false calls.

Only sites that could actually be checked are counted: a graph snarl never traversed by any
assembly segment, or an RBH site whose reads never placed, is "unassessable" and excluded from
FP (counted separately) rather than being scored as a false positive.
"""
import argparse
import bisect
import glob
import json
import os
import re
import sys
from collections import defaultdict

RBH_ID = re.compile(r"^\d+#\d+$")


# ------------------------------------------------------------------ per-chunk candidate tables
def load_chunk_calls(region_dir, chunk, want_types):
    """-> (graph_calls, rbh_calls) where each is {id: (zygosity, is_reliable, vtype)}."""
    rel = os.path.join(region_dir, chunk, "anchors", "subgraph.anchors.json.reliable_snarls.tsv")
    vt = os.path.join(region_dir, chunk, "anchors", "subgraph.anchors.json.snarl_variant_type.jsonl")
    if not (os.path.getsize(rel) if os.path.exists(rel) else 0):
        return {}, {}
    vtypes = {}
    if os.path.exists(vt):
        try:
            with open(vt) as fh:
                vtypes = json.load(fh)
        except (ValueError, OSError):
            vtypes = {}
    graph_calls, rbh_calls = {}, {}
    with open(rel) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(header)}
        c_id, c_zyg, c_rel = idx["snarl_id"], idx["zygosity"], idx["is_reliable"]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= c_rel:
                continue
            sid = f[c_id]
            try:
                zyg = int(f[c_zyg])
            except ValueError:
                continue
            if zyg < 2:                      # not a het call at EITHER stage
                continue
            vtype = vtypes.get(sid, "NA")
            if want_types and vtype not in want_types:
                continue
            rec = (zyg, f[c_rel] == "True", vtype)
            (rbh_calls if RBH_ID.match(sid) else graph_calls)[sid] = rec
    return graph_calls, rbh_calls


def load_chunk_snarl_keys(region_dir, chunk, wanted_ids):
    """Map this chunk's LOCAL integer snarl_id -> global boundary-node key '<lo>-<hi>'.
    snarl_id restarts per chunk, so the node-pair is the only cross-chunk-safe identity.

    The pair MUST be sorted numerically, exactly as place_variants_in_snarls.load_snarls does:
    vg-anchors can emit one snarl's alleles in opposite traversal directions, so an unsorted
    "<walk[0]>-<walk[-1]>" key both splits a snarl in two AND -- because only the first row per
    snarl_id is kept here -- picks whichever direction happened to appear first. That would not
    join against the truth-side keys and would inflate FP and FN together.
    """
    sizes = os.path.join(region_dir, chunk, "anchors", "subgraph.sizes.tsv")
    out = {}
    if not os.path.exists(sizes):
        return out
    tok = re.compile(r"[<>](\d+)")
    with open(sizes) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(header)}
        c_sn, c_path = idx.get("snarl_id", 1), idx.get("Anchor_path", 4)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= c_path:
                continue
            sid = f[c_sn]
            if sid not in wanted_ids or sid in out:
                continue
            walk = tok.findall(f[c_path])
            if len(walk) >= 2:
                lo, hi = sorted((walk[0], walk[-1]), key=int)
                out[sid] = f"{lo}-{hi}"
    return out


# ------------------------------------------------------------------ truth / assessability
def load_truth_snarls(rep_tsv, want_types):
    """From variant_snarl_representation.tsv (non-censat only):
       -> (true_het_snarl_keys, true_het_chrom, nosnarl_index, snarlyes_index)

    Both indexes are `{(hap, contig): (sorted_positions, metadata_list)}` (index-aligned), so a
    caller can window-match with `near()` on the positions and, for a non-match, pull the nearest
    record with `nearest()` for inspection.

    `nosnarl_index`  -- represented_by_snarl == 'no'. This is the ONLY truth population RBH is
      scored against, for BOTH precision and recall. RBH exists to recover what the graph cannot
      represent, so crediting a call for landing on a variant the graph already handles would
      measure redundancy rather than incremental value.
    `snarlyes_index` -- represented_by_snarl == 'yes'. Not scored against; used to FILTER OUT
      RBH calls that sit on graph-covered territory before precision/recall are computed (see
      classify_rbh_calls), so the two methods' evaluations don't double-count the same regions.

    `true_het_chrom` maps each true-het snarl key to its chromosome (the truth table's own
    `chrom` column) -- used only for the optional per-chromosome breakdown.
    """
    true_het = set()
    true_het_chrom = {}
    nosnarl_raw = defaultdict(list)          # (hap, contig) -> [(pos0, meta), ...]
    snarlyes_raw = defaultdict(list)
    with open(rep_tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i = {n: j for j, n in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= i["in_censat"]:
                continue
            if f[i["in_censat"]] != "no":
                continue
            vtype = f[i["type"]]
            if want_types and vtype not in want_types:
                continue
            if f[i["allele_representation"]] == "both_alleles":
                sid = f[i["snarl_id"]]
                if sid and sid != ".":
                    for part in sid.split("|"):
                        true_het.add(part)
                        true_het_chrom.setdefault(part, f[i["chrom"]])
            mpos, ppos = int(f[i["mat_start"]]) - 1, int(f[i["pat_start"]]) - 1
            meta = {
                "type": vtype, "represented_by_snarl": f[i["represented_by_snarl"]],
                "mat_contig": f[i["mat_contig"]], "mat_pos": f[i["mat_start"]],
                "pat_contig": f[i["pat_contig"]], "pat_pos": f[i["pat_start"]],
                "mat_allele": f[i["mat_allele"]], "pat_allele": f[i["pat_allele"]],
            }
            bucket = nosnarl_raw if f[i["represented_by_snarl"]] == "no" else snarlyes_raw
            bucket[("MAT", f[i["mat_contig"]])].append((mpos, meta))
            bucket[("PAT", f[i["pat_contig"]])].append((ppos, meta))

    def _finalize(raw):
        out = {}
        for k, entries in raw.items():
            entries.sort(key=lambda e: e[0])
            out[k] = ([e[0] for e in entries], [e[1] for e in entries])
        return out

    nosnarl = _finalize(nosnarl_raw)
    snarlyes = _finalize(snarlyes_raw)
    return true_het, true_het_chrom, nosnarl, snarlyes


def classify_rbh_calls(called_keys, placed, nosnarl_idx, snarlyes_idx, window):
    """Classify every RBH het call for one stage, ONCE, so the whole-genome and per-chromosome
    reports cannot drift apart.

    RBH is measured on the graph's blind spot only, so a call is first screened for graph-covered
    territory and then scored against the no_snarl truth population:

      unassessable -- no assembly placement at all; nothing to check (not TP/FP/excluded)
      excluded     -- the NEAREST in-window truth locus is a represented_by_snarl=='yes' one, i.e.
                      the call sits on territory the graph-snarl evaluation already covers. Removed
                      from BOTH the precision denominator and the recall call set, so the two
                      methods are not credited for the same regions.
      tp           -- not excluded, and within `window` of a no_snarl truth locus
      fp           -- not excluded, and near no no_snarl truth locus

    Attribution is NEAREST-WINS, not any-yes. An earlier any-yes rule ("exclude if *any* yes locus
    is in the window") excluded 12,160 calls genome-wide of which 8,999 (74%) were also next to a
    no_snarl locus. That rate is structural, not noise: the graph represents ~94% of non-censat
    SNPs, so yes-loci are dense almost everywhere and inside a 100bp window nearly any call in a
    SNP-dense neighbourhood brushes one. Any-yes therefore measured "is this call in a SNP-dense
    region", not "is this call graph-redundant", and discarded most genuine blind-spot hits along
    with the redundant ones. Attributing each call to its closest truth locus removes that density
    bias while keeping the intent (never credit RBH for territory the graph already covers).

    Ties (d_yes == d_no) resolve to the no_snarl locus -- equidistant is genuinely undecidable, and
    the whole point of the change is to stop over-excluding -- and are counted so the choice stays
    auditable. They are rare: exact distance ties need two truth loci the same distance away.

    Returns (outcome, filtered_positions, stats):
      outcome            -- {call_key: "unassessable"|"excluded"|"tp"|"fp"}
      filtered_positions -- {(hap, contig): sorted[pos]} from non-excluded PLACED calls; this is
                            the call set recall is computed against, so precision and recall see
                            exactly the same calls.
      stats              -- {"ambiguous": near BOTH a yes- and a no-locus,
                             "reclaimed":  ambiguous calls nearest-wins KEEPS that any-yes would
                                           have excluded (the recall the old rule was giving up),
                             "ties":       of those, ones decided by the tie rule}

    A call with several assembly placements is decided once, on the smallest distance seen at any
    of them, so precision (per-call) and recall (per-position) never disagree about a call.
    """
    outcome = {}
    filtered = defaultdict(list)
    n_ambiguous = n_reclaimed = n_ties = 0
    for key in called_keys:
        locs = placed.get(key)
        if not locs:
            outcome[key] = "unassessable"
            continue
        d_yes = d_no = None
        for (hap, contig, pos) in locs:
            dy = nearest_dist(snarlyes_idx.get((hap, contig), ([], []))[0], pos, window)
            dn = nearest_dist(nosnarl_idx.get((hap, contig), ([], []))[0], pos, window)
            if dy is not None and (d_yes is None or dy < d_yes):
                d_yes = dy
            if dn is not None and (d_no is None or dn < d_no):
                d_no = dn
        if d_yes is not None and d_no is not None:
            n_ambiguous += 1
        if d_yes is not None and (d_no is None or d_yes < d_no):
            outcome[key] = "excluded"
            continue
        if d_yes is not None:          # d_no <= d_yes: the blind-spot locus is the closer one
            n_reclaimed += 1
            if d_yes == d_no:
                n_ties += 1
        outcome[key] = "tp" if d_no is not None else "fp"
        for (hap, contig, pos) in locs:
            filtered[(hap, contig)].append(pos)
    for k in filtered:
        filtered[k].sort()
    return outcome, filtered, {"ambiguous": n_ambiguous, "reclaimed": n_reclaimed, "ties": n_ties}


def score_rbh_recall(nosnarl_idx, filtered_positions, window, per_chrom=False):
    """Truth-side recall over the no_snarl population, against the FILTERED call set.

    Returns (recovered, fn) or, when per_chrom, ({chrom: recovered}, {chrom: fn}).
    Recall is truth-side and precision is call-side, so their numerators legitimately differ; both
    are scoped to the same truth population and the same filtered calls.
    """
    rec_c, fn_c = defaultdict(int), defaultdict(int)
    seen = set()
    for (hap, contig), (positions, _metas) in nosnarl_idx.items():
        chrom = hap_contig_to_chrom(contig)
        hits = filtered_positions.get((hap, contig), [])
        for pos in positions:
            if (hap, contig, pos) in seen:
                continue
            seen.add((hap, contig, pos))
            if near(hits, pos, window):
                rec_c[chrom] += 1
            else:
                fn_c[chrom] += 1
    if per_chrom:
        return rec_c, fn_c
    return sum(rec_c.values()), sum(fn_c.values())


def hap_contig_to_chrom(contig):
    """'chr7_MATERNAL' / 'chr7_PATERNAL' -> 'chr7'."""
    for suffix in ("_MATERNAL", "_PATERNAL"):
        if contig.endswith(suffix):
            return contig[: -len(suffix)]
    return contig


def load_assessable_snarls(paths):
    """Global snarl keys that were actually traversed by an assembly segment (col 3), plus a
    key -> chromosome map (from that segment's own contig) for FP chromosome attribution -- a
    called-but-not-true snarl has no truth row to read a chromosome off of, so it needs this."""
    keys = set()
    chrom_of = {}
    for p in paths:
        if not os.path.exists(p):
            continue
        with open(p) as fh:
            fh.readline()
            for line in fh:
                f = line.split("\t", 4)
                if len(f) > 2:
                    key = f[2]
                    keys.add(key)
                    chrom_of.setdefault(key, hap_contig_to_chrom(f[1]))
    return keys, chrom_of


def near(sorted_pos, pos, window):
    if not sorted_pos:
        return False
    i = bisect.bisect_left(sorted_pos, pos)
    for j in (i - 1, i):
        if 0 <= j < len(sorted_pos) and abs(sorted_pos[j] - pos) <= window:
            return True
    return False


def nearest_dist(sorted_pos, pos, window):
    """Distance to the closest entry within `window`, or None if nothing is in range.

    The windowed counterpart of `near`: same predicate (`nearest_dist(...) is not None` iff
    `near(...)`), but it returns HOW close, which is what nearest-wins attribution compares.
    Only the two entries bracketing `pos` can be closest in a sorted list, so this stays O(log n).
    """
    if not sorted_pos:
        return None
    i = bisect.bisect_left(sorted_pos, pos)
    best = None
    for j in (i - 1, i):
        if 0 <= j < len(sorted_pos):
            d = abs(sorted_pos[j] - pos)
            if d <= window and (best is None or d < best):
                best = d
    return best


def nearest(truth_index, hap, contig, pos):
    """-> (distance_bp, meta) for the closest truth variant to `pos` on (hap, contig), or
    (None, None) if that (hap, contig) has no truth variants at all. Used only for the false-call
    diagnostic dump -- unlike `near`, this has no window cutoff, so a genuinely isolated call
    reports how far away the nearest real variant actually is."""
    entry = truth_index.get((hap, contig))
    if not entry:
        return None, None
    positions, metas = entry
    i = bisect.bisect_left(positions, pos)
    best_d, best_m = None, None
    for j in (i - 1, i):
        if 0 <= j < len(positions):
            d = abs(positions[j] - pos)
            if best_d is None or d < best_d:
                best_d, best_m = d, metas[j]
    return best_d, best_m


def load_rbh_placements(path):
    """-> {(chunk_id, site_id): [(hap, contig, pos), ...]}"""
    per = defaultdict(list)
    if not os.path.exists(path):
        return per
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i = {n: j for j, n in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= i["asm_pos"]:
                continue
            per[(f[i["chunk_id"]], f[i["site_id"]])].append(
                (f[i["hap"]], f[i["contig"]], int(f[i["asm_pos"]])))
    return per


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--region-dir", required=True)
    ap.add_argument("--representation-tsv", required=True)
    ap.add_argument("--snarls-traversed", required=True, nargs="+")
    ap.add_argument("--rbh-placements-pre", required=True)
    ap.add_argument("--rbh-placements-post", required=True)
    ap.add_argument("--types", default="SNP", help="comma list of variant types to score, or ALL")
    ap.add_argument("--window", type=int, default=100)
    ap.add_argument("--out", required=True)
    ap.add_argument("--dump-false-calls", help="write every RBH call with NO truth variant within "
                    "--window (either stage) to this TSV, one row per call, sorted by distance to "
                    "the nearest truth variant of any type -- so cases sitting just outside the "
                    "window sort first (a fuzzy-matching/threshold question) and cases with no "
                    "truth variant anywhere nearby sort last (genuinely unexplained calls)")
    ap.add_argument("--out-by-chrom", help="also write a per-chromosome breakdown (same TP/FP/FN/"
                    "recovered/precision/recall columns, plus a leading chrom column) to this TSV")
    args = ap.parse_args()

    # The two sides use different vocabularies: the CALL side (snarl_variant_type.jsonl) says
    # SNP / INDEL / MNP, while the TRUTH side (hg002 MAT-vs-PAT table) says SNP / DEL / INS.
    # Translate so a single --types flag selects the matching classes on both sides.
    CALL_VOCAB = {"SNP": {"SNP"}, "INDEL": {"INDEL"}, "MNP": {"MNP"}}
    TRUTH_VOCAB = {"SNP": {"SNP"}, "INDEL": {"DEL", "INS"}, "MNP": {"SNP"}}
    if args.types.upper() == "ALL":
        want_call, want_truth = set(), set()
    else:
        want_call, want_truth = set(), set()
        for t in args.types.split(","):
            want_call |= CALL_VOCAB.get(t, {t})
            want_truth |= TRUTH_VOCAB.get(t, {t})
    sys.stderr.write(f"[eval] scoring types -- calls:{sorted(want_call) or 'ALL'} "
                     f"truth:{sorted(want_truth) or 'ALL'}\n")

    true_het, true_het_chrom, nosnarl_pos, snarlyes_pos = load_truth_snarls(args.representation_tsv, want_truth)
    sys.stderr.write(f"[eval] truth het snarl keys={len(true_het)}  "
                     f"no_snarl truth loci groups={len(nosnarl_pos)}\n")
    assessable, assessable_chrom = load_assessable_snarls(args.snarls_traversed)
    sys.stderr.write(f"[eval] assessable (assembly-traversed) snarl keys={len(assessable)}\n")

    chunks = sorted([d for d in os.listdir(args.region_dir) if d.isdigit()], key=int)

    # ---- graph snarls: union across overlapping chunks (called in ANY chunk = called) --------
    g_called = {"pre": set(), "post": set()}
    for chunk in chunks:
        gcalls, _ = load_chunk_calls(args.region_dir, chunk, want_call)
        if not gcalls:
            continue
        keymap = load_chunk_snarl_keys(args.region_dir, chunk, set(gcalls))
        for sid, (_zyg, is_rel, _vt) in gcalls.items():
            gk = keymap.get(sid)
            if gk is None:
                continue
            g_called["pre"].add(gk)
            if is_rel:
                g_called["post"].add(gk)
    sys.stderr.write(f"[eval] graph het calls: pre={len(g_called['pre'])} post={len(g_called['post'])}\n")

    # ---- RBH sites: keyed per (chunk, site) -- ids are chunk-local, no cross-chunk merge -----
    rbh_place = {"pre": load_rbh_placements(args.rbh_placements_pre),
                 "post": load_rbh_placements(args.rbh_placements_post)}
    r_called = {"pre": set(), "post": set()}
    for chunk in chunks:
        _, rcalls = load_chunk_calls(args.region_dir, chunk, want_call)
        for sid, (_zyg, is_rel, _vt) in rcalls.items():
            r_called["pre"].add((chunk, sid))
            if is_rel:
                r_called["post"].add((chunk, sid))
    sys.stderr.write(f"[eval] RBH het calls: pre={len(r_called['pre'])} post={len(r_called['post'])}\n")

    rows = []
    for stage in ("pre", "post"):
        # ---------------- graph snarls ----------------
        called = g_called[stage]
        tp = len(called & true_het)
        fp = len({k for k in called if k not in true_het and k in assessable})
        unassess = len({k for k in called if k not in true_het and k not in assessable})
        fn = len(true_het - called)
        rows.append(("graph_snarl", stage, tp, fp, fn, unassess, tp, 0))  # recovered == TP: one snarl
                                                                           # is the same identity on
                                                                           # both sides; no exclusion
                                                                           # concept applies here

        # ---------------- RBH ----------------
        # Scored ONLY on the graph's blind spot: graph-covered calls are filtered out first, then
        # both precision and recall are measured against the no_snarl truth population. See
        # classify_rbh_calls for the full outcome definitions.
        #
        # Precision and recall still need SEPARATE numerators, unlike the graph-snarl block above.
        # There, one snarl is the same identity on the call side and the truth side, so a single
        # set-intersection count is simultaneously correct for both. An RBH call and a truth locus
        # are NOT the same identity space -- overlapping chunks can independently call the same
        # physical het twice, or one call can sit near more than one truth locus -- so reusing one
        # call-side TP for both precision (a call-side question) and recall (a truth-side
        # question) silently mixes two different populations. TP/FP below are call-side (drive
        # precision); `recovered`/FN are truth-side (drive recall).
        placed = rbh_place[stage]
        outcome, filtered_pos, amb = classify_rbh_calls(
            r_called[stage], placed, nosnarl_pos, snarlyes_pos, args.window)
        tp = sum(1 for v in outcome.values() if v == "tp")
        fp = sum(1 for v in outcome.values() if v == "fp")
        unassess = sum(1 for v in outcome.values() if v == "unassessable")
        excluded = sum(1 for v in outcome.values() if v == "excluded")
        sys.stderr.write(
            f"[eval] rbh {stage}: excluded {excluded} calls whose NEAREST truth locus is "
            f"graph-represented; {amb['ambiguous']} calls were near both a yes- and a no-locus, of "
            f"which nearest-wins keeps {amb['reclaimed']} ({amb['ties']} by the tie rule) that an "
            f"any-yes rule would have thrown away\n")

        false_calls = []   # for --dump-false-calls: FILTERED calls scored FP (no no_snarl nearby)
        if args.dump_false_calls:
            for key, verdict in outcome.items():
                if verdict != "fp":
                    continue
                # One row PER placement instance (a call can place on both MAT and PAT), each with
                # its OWN nearest-truth lookup -- a call's instances can be near very different
                # regions, so a single call-level "best" reused across rows would (and, in an
                # earlier version of this script, did) pair one instance's position with a
                # DIFFERENT instance's nearest-truth distance/metadata.
                chunk_id, site_id = key
                for (hap, contig, pos) in placed.get(key, []):
                    d, meta = nearest(nosnarl_pos, hap, contig, pos)      # no_snarl truth only
                    d_yes, _ = nearest(snarlyes_pos, hap, contig, pos)    # debug: graph-covered
                    false_calls.append((chunk_id, site_id, hap, contig, pos, d, meta, d_yes))

        if args.dump_false_calls and false_calls:
            # one output file per stage (this loop runs both pre and post)
            out_path = (args.dump_false_calls[:-4] + f".{stage}.tsv" if args.dump_false_calls.endswith(".tsv")
                       else f"{args.dump_false_calls}.{stage}")
            false_calls.sort(key=lambda r: (r[5] if r[5] is not None else float("inf")))
            with open(out_path, "w") as fh:
                fh.write("# FILTERED RBH calls scored FP: placed, NOT graph-overlapping, and with no\n")
                fh.write("# no_snarl truth variant within the window. Distances are to no_snarl truth;\n")
                fh.write("# nearest_snarl_yes_distance_bp is diagnostic only (it is > window by\n")
                fh.write("# construction, else the call would have been excluded).\n")
                fh.write("chunk_id\tsite_id\tcall_hap\tcall_contig\tcall_pos\tnearest_truth_distance_bp\t"
                         "nearest_truth_type\tnearest_truth_represented_by_snarl\t"
                         "nearest_truth_mat_contig\tnearest_truth_mat_pos\tnearest_truth_pat_contig\t"
                         "nearest_truth_pat_pos\tnearest_truth_mat_allele\tnearest_truth_pat_allele\t"
                         "nearest_snarl_yes_distance_bp\n")
                for (chunk_id, site_id, hap, contig, pos, d, meta, d_yes) in false_calls:
                    dy = "NA" if d_yes is None else d_yes
                    if meta is None:
                        fh.write(f"{chunk_id}\t{site_id}\t{hap}\t{contig}\t{pos}\tNA\t"
                                 f"NA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t{dy}\n")
                    else:
                        fh.write(f"{chunk_id}\t{site_id}\t{hap}\t{contig}\t{pos}\t{d}\t"
                                 f"{meta['type']}\t{meta['represented_by_snarl']}\t"
                                 f"{meta['mat_contig']}\t{meta['mat_pos']}\t"
                                 f"{meta['pat_contig']}\t{meta['pat_pos']}\t"
                                 f"{meta['mat_allele']}\t{meta['pat_allele']}\t{dy}\n")
            sys.stderr.write(f"[eval] wrote {len(false_calls)} false RBH calls ({stage}) -> {out_path}\n")

        recovered, fn = score_rbh_recall(nosnarl_pos, filtered_pos, args.window)
        rows.append(("rbh", stage, tp, fp, fn, unassess, recovered, excluded))

    with open(args.out, "w") as out:
        out.write(f"# HET-call precision/recall, types={args.types}, window={args.window}bp, non-censat\n")
        out.write("# FP is an UPPER BOUND (truth table can legitimately lack a real variant)\n")
        out.write("# TP drives precision (call-side: called sites that are correct); `recovered`\n")
        out.write("# drives recall (truth-side: true positives that were found) -- for graph_snarl\n")
        out.write("# these are the same count (one snarl = one identity on both sides); for rbh they\n")
        out.write("# differ (a call and a truth locus are not the same identity space).\n")
        out.write("#\n")
        out.write("# RBH is scored ONLY on the graph's blind spot, so its numbers answer: of the truth\n")
        out.write("# variants the graph does NOT represent, how well does RBH find them?\n")
        out.write("#   * truth population (precision AND recall): represented_by_snarl == 'no' only\n")
        out.write("#   * excluded_graph_overlap: calls whose NEAREST in-window truth locus is a\n")
        out.write("#     represented_by_snarl == 'yes' one are dropped BEFORE scoring -- neither TP\n")
        out.write("#     nor FP, and absent from the recall call set -- so the two methods are not\n")
        out.write("#     credited for the same regions. Attribution is nearest-wins, NOT any-yes:\n")
        out.write("#     the graph represents ~94% of non-censat SNPs, so yes-loci are dense enough\n")
        out.write("#     that an any-yes rule excludes on region density rather than on redundancy\n")
        out.write("#     (it discarded 74% of its exclusions to calls that also sat next to a\n")
        out.write("#     no_snarl locus). Distance ties resolve to the no_snarl locus.\n")
        out.write("#   * unassessable: no assembly placement at all; nothing to check.\n")
        out.write("# excluded_graph_overlap is RBH-only and is reported as 0 on graph_snarl rows.\n")
        out.write("method\tstage\tTP\tFP\tFN\trecovered\tunassessable\texcluded_graph_overlap\t"
                  "precision\trecall\tF1\n")
        for (method, stage, tp, fp, fn, un, recovered, excluded) in rows:
            prec = tp / (tp + fp) if (tp + fp) else 0.0
            rec = recovered / (recovered + fn) if (recovered + fn) else 0.0
            f1 = 2 * prec * rec / (prec + rec) if (prec + rec) else 0.0
            out.write(f"{method}\t{stage}\t{tp}\t{fp}\t{fn}\t{recovered}\t{un}\t{excluded}\t"
                      f"{prec:.4f}\t{rec:.4f}\t{f1:.4f}\n")
            sys.stderr.write(f"[eval] {method:12s} {stage:4s} TP={tp} FP={fp} FN={fn} recovered={recovered} "
                             f"unassessable={un} excluded={excluded} P={prec:.3f} R={rec:.3f}\n")
    sys.stderr.write(f"[eval] wrote {args.out}\n")

    if args.out_by_chrom:
        write_by_chrom(args, g_called, r_called, rbh_place, true_het, true_het_chrom,
                       nosnarl_pos, snarlyes_pos, assessable, assessable_chrom)


def write_by_chrom(args, g_called, r_called, rbh_place, true_het, true_het_chrom,
                   nosnarl_pos, snarlyes_pos, assessable, assessable_chrom):
    """Same TP/FP/FN/recovered definitions as main(), bucketed by chromosome instead of summed
    genome-wide. Single pass per stage per method over the SAME already-loaded call/truth sets
    (no re-reading chunks), and the RBH side calls the SAME classify_rbh_calls / score_rbh_recall
    helpers main() uses, so the two reports cannot drift apart.

    Chromosome attribution:
      graph TP/FN -> the matching truth row's own `chrom` column (true_het_chrom)
      graph FP    -> the called snarl's own chromosome, from the assembly segment that traversed
                     it (assessable_chrom) -- it has no truth row to read a chromosome off of
      rbh   TP/FP -> the call's own placement contig (hap suffix stripped)
      rbh   recovered/FN -> the truth locus's own contig (hap suffix stripped)
      rbh   excluded/unassessable -> NOT attributed per chromosome (an excluded call is dropped
                     before scoring and an unassessable one has no placement to locate); both are
                     reported as genome-wide totals in the main --out file instead.
    """
    rows = defaultdict(list)   # chrom -> [(method, stage, TP, FP, FN, unassessable, recovered, excl)]

    for stage in ("pre", "post"):
        # ---------------- graph snarls ----------------
        called = g_called[stage]
        tp_c, fn_c, fp_c, un_c = (defaultdict(int) for _ in range(4))
        for key in true_het:
            c = true_het_chrom.get(key, "unknown")
            if key in called:
                tp_c[c] += 1
            else:
                fn_c[c] += 1
        for key in called:
            if key in true_het:
                continue
            c = assessable_chrom.get(key, "unknown")
            if key in assessable:
                fp_c[c] += 1
            else:
                un_c[c] += 1
        for c in set(tp_c) | set(fn_c) | set(fp_c) | set(un_c):
            rows[c].append(("graph_snarl", stage, tp_c[c], fp_c[c], fn_c[c], un_c[c], tp_c[c], 0))

        # ---------------- RBH ----------------
        placed = rbh_place[stage]
        outcome, filtered_pos, _amb = classify_rbh_calls(
            r_called[stage], placed, nosnarl_pos, snarlyes_pos, args.window)
        tp_c, fp_c = defaultdict(int), defaultdict(int)
        for key, verdict in outcome.items():
            if verdict not in ("tp", "fp"):
                continue        # excluded / unassessable: no per-chromosome attribution
            c = hap_contig_to_chrom(placed[key][0][1])
            (tp_c if verdict == "tp" else fp_c)[c] += 1

        recovered_c, fn_c = score_rbh_recall(nosnarl_pos, filtered_pos, args.window, per_chrom=True)
        for c in set(tp_c) | set(fp_c) | set(recovered_c) | set(fn_c):
            rows[c].append(("rbh", stage, tp_c[c], fp_c[c], fn_c[c], 0, recovered_c[c], 0))

    with open(args.out_by_chrom, "w") as out:
        out.write(f"# HET-call precision/recall BY CHROMOSOME, types={args.types}, "
                 f"window={args.window}bp, non-censat\n")
        out.write("# Same definitions as the whole-genome file (RBH: no_snarl truth only, with\n")
        out.write("# graph-overlapping calls excluded before scoring). RBH rows report 0 for both\n")
        out.write("# unassessable and excluded_graph_overlap: neither has a chromosome to attribute\n")
        out.write("# to, so both are given as genome-wide totals in the main --out file instead.\n")
        out.write("chrom\tmethod\tstage\tTP\tFP\tFN\trecovered\tunassessable\texcluded_graph_overlap\t"
                  "precision\trecall\tF1\n")
        chrom_order = [f"chr{i}" for i in range(1, 23)]
        for c in sorted(rows, key=lambda x: (chrom_order.index(x) if x in chrom_order else 99, x)):
            for (method, stage, tp, fp, fn, un, recovered, excluded) in rows[c]:
                prec = tp / (tp + fp) if (tp + fp) else 0.0
                rec = recovered / (recovered + fn) if (recovered + fn) else 0.0
                f1 = 2 * prec * rec / (prec + rec) if (prec + rec) else 0.0
                out.write(f"{c}\t{method}\t{stage}\t{tp}\t{fp}\t{fn}\t{recovered}\t{un}\t{excluded}\t"
                         f"{prec:.4f}\t{rec:.4f}\t{f1:.4f}\n")
    sys.stderr.write(f"[eval] wrote per-chromosome breakdown -> {args.out_by_chrom}\n")


if __name__ == "__main__":
    main()
