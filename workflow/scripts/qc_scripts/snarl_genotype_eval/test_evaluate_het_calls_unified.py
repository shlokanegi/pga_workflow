#!/usr/bin/env python3
"""Tests for the unified graph_only / graph_plus_rbh benchmark.

The delicate parts are the deliberate asymmetries and the dedup, all of which fail silently:
  * strict crediting (placement association) vs lenient condemning (no truth within window)
  * a call near a truth variant already credited elsewhere is NOT an FP
  * RBH instances from overlapping chunks collapsing to one physical call
  * RBH clusters already claimed by a CALLED graph snarl dropping out of the combined call set
  * merged claim spans answering overlap exactly (a long span hiding behind short ones)

Run: python3 test_evaluate_het_calls_unified.py
"""
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate_het_calls_unified import (build_claim_index, cluster_rbh_calls,   # noqa: E402
                                        finish, hap_of, load_truth, nearest_truth_dist,
                                        overlaps_claim, score, truth_vids_in_span)

PASS = FAIL = 0
W = 100

# field order of the rows score() appends to fp_rows; keep in step with the dump writer
FP_FIELDS = ["scope", "stage", "source", "call_id", "hap", "contig", "start", "end",
             "dist_to_nearest_truth", "is_primary", "in_censat"]


def fprow(row):
    """Positional fp_rows tuple -> dict, so tests never depend on column order."""
    assert len(row) == len(FP_FIELDS), f"fp_rows shape changed: {len(row)} fields, {row!r}"
    return dict(zip(FP_FIELDS, row))


MC, PC = "chr1_MATERNAL", "chr1_PATERNAL"


def check(label, cond, got=None):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  ok   {label}")
    else:
        FAIL += 1
        print(f"  FAIL {label}" + (f"  {got!r}" if got is not None else ""))


REP_HDR = ["chrom", "type", "mat_contig", "mat_start", "mat_end", "pat_contig", "pat_start",
           "pat_end", "mat_allele", "pat_allele", "len", "strand", "mapq",
           "represented_by_snarl", "haps_represented", "allele_representation", "snarl_id",
           "mat_allele_idx", "mat_allele_interior", "pat_allele_idx", "pat_allele_interior",
           "assessable", "assessable_haps", "in_censat"]


def rep_row(mat_pos, pat_pos, snarl_id, vtype="SNP", censat="no", chrom="chr1",
            assessable="yes", assessable_haps="MAT,PAT"):
    r = dict.fromkeys(REP_HDR, ".")
    r.update(chrom=chrom, type=vtype, mat_contig=f"{chrom}_MATERNAL", mat_start=str(mat_pos),
             mat_end=str(mat_pos), pat_contig=f"{chrom}_PATERNAL", pat_start=str(pat_pos),
             pat_end=str(pat_pos), snarl_id=snarl_id, in_censat=censat,
             assessable=assessable, assessable_haps=assessable_haps)
    return "\t".join(r[c] for c in REP_HDR)


def write_rep(rows):
    fd, path = tempfile.mkstemp(suffix=".rep.tsv")
    with os.fdopen(fd, "w") as fh:
        fh.write("\t".join(REP_HDR) + "\n")
        for r in rows:
            fh.write(r + "\n")
    return path


# ------------------------------------------------------------------ 1. truth loading
def test_truth_loading():
    print("\n[1] truth: non-censat only, one vid per variant, both haps indexed")
    path = write_rep([
        rep_row(1000, 5000, "10-11"),
        rep_row(2000, 6000, "."),            # blind spot: no snarl
        rep_row(3000, 7000, "20-21|22-23"),  # multi-snarl
        rep_row(4000, 8000, "30-31", censat="yes"),   # dropped
        rep_row(4500, 8500, "40-41", vtype="DEL"),    # wrong type, dropped
    ])
    try:
        n, unassess, vid_keys, vid_chrom, idx = load_truth(path, "SNP")
    finally:
        os.unlink(path)
    check("3 non-censat SNP variants", n == 3, n)
    check("vid_chrom parallels vid_keys", vid_chrom == ["chr1", "chr1", "chr1"], vid_chrom)
    check("censat and non-SNP rows excluded", len(vid_keys) == 3, vid_keys)
    check("no-snarl variant has empty key tuple", vid_keys[1] == (), vid_keys[1])
    check("multi-snarl variant keeps both keys", vid_keys[2] == ("20-21", "22-23"), vid_keys[2])
    check("MAT loci indexed", idx[("MAT", MC)][0] == [1000, 2000, 3000], idx[("MAT", MC)][0])
    check("PAT loci indexed", idx[("PAT", PC)][0] == [5000, 6000, 7000], idx[("PAT", PC)][0])
    check("both haps point at the SAME vid", idx[("MAT", MC)][1] == idx[("PAT", PC)][1],
          (idx[("MAT", MC)][1], idx[("PAT", PC)][1]))


def test_unassessable_truth_is_excluded_and_counted():
    print("\n[1b] truth the alignment never covered is excluded from scoring, not counted FN")
    path = write_rep([
        rep_row(1000, 5000, "10-11"),
        rep_row(2000, 6000, ".", assessable="no", assessable_haps="none"),   # never looked at
        rep_row(3000, 7000, ".", assessable="yes", assessable_haps="PAT"),   # blind on MAT only
        rep_row(4000, 8000, ".", assessable="no", assessable_haps="none", chrom="chr2"),
    ])
    try:
        n, unassess, vid_keys, vid_chrom, idx = load_truth(path, "SNP")
    finally:
        os.unlink(path)
    check("both-hap-blind variants dropped from the scored population", n == 2, n)
    check("counted per chromosome", unassess == {"chr1": 1, "chr2": 1}, unassess)
    check("one-hap-blind variant IS still scored (it had a chance via the other hap)",
          vid_chrom == ["chr1", "chr1"], vid_chrom)
    check("dropped variants leave no truth locus behind",
          idx[("MAT", MC)][0] == [1000, 3000], idx[("MAT", MC)][0])

    # a file predating the column must not crash, and must fall back to "all assessable"
    hdr_no_assess = [c for c in REP_HDR if c not in ("assessable", "assessable_haps")]
    fd, p2 = tempfile.mkstemp(suffix=".rep.tsv")
    with os.fdopen(fd, "w") as fh:
        fh.write("\t".join(hdr_no_assess) + "\n")
        r = dict.fromkeys(hdr_no_assess, ".")
        r.update(chrom="chr1", type="SNP", mat_contig=MC, mat_start="1000", mat_end="1000",
                 pat_contig=PC, pat_start="5000", pat_end="5000", snarl_id="10-11", in_censat="no")
        fh.write("\t".join(r[c] for c in hdr_no_assess) + "\n")
    try:
        n2, unassess2, _, _, _ = load_truth(p2, "SNP")
    finally:
        os.unlink(p2)
    check("legacy TSV without the column still loads", n2 == 1, n2)
    check("and reports nothing unassessable", unassess2 == {}, unassess2)


def test_assessable_denominator_in_scored_rows():
    print("\n[1c] recall uses the assessable denominator; recall_all_truth keeps the full one")
    # 2 assessable variants, 1 found; plus 2 that were never assessable.
    n_truth, n_unassess, vid_keys, vid_chrom = 2, 2, [("A",), ()], ["chr1", "chr1"]
    truth_idx = {("MAT", MC): ([1000, 5000], [0, 1]), ("PAT", PC): ([2000, 6000], [0, 1])}
    claims = {"A": [("MAT", MC, 990, 1010)]}
    g, c = score("pre", n_truth, n_unassess, vid_keys, vid_chrom, truth_idx, {"A"}, claims,
                 set(), {}, W, [])
    check("truth_total adds the unassessable back", g["truth_total"] == 4, g)
    check("truth_assessable is the scored population", g["truth_assessable"] == 2, g)
    check("truth_unassessable reported", g["truth_unassessable"] == 2, g)
    check("FN counts only assessable misses", g["FN"] == 1, g)
    p, r, f, r_all = finish(g)
    check("recall over assessable = 1/2", abs(r - 0.5) < 1e-9, r)
    check("recall_all_truth over everything = 1/4", abs(r_all - 0.25) < 1e-9, r_all)


def test_fulltruth_scope_credits_censat_calls_without_inflating_recall():
    print("\n[1d] fulltruth scope: a call on a censat variant is TP, but recall stays non-censat")
    # v0 = non-censat truth (in the recall population). A censat truth SNP sits at 50,000, which is
    # NOT in the recall population but IS a real variant.
    n_truth, vid_keys, vid_chrom = 1, [("A",)], ["chr1"]
    truth_idx = {("MAT", MC): ([1000], [0]), ("PAT", PC): ([2000], [0])}          # recall reference
    match_all = {("MAT", MC): ([1000, 50000], [0, 0]),                             # call-side ref
                 ("PAT", PC): ([2000], [0])}
    claims = {"A": [("MAT", MC, 990, 1010)],
              "S": [("MAT", MC, 49990, 50010)]}     # sits on the censat variant

    # default reference: "S" has no non-censat truth nearby -> FP
    g_def, _ = score("pre", n_truth, 0, vid_keys, vid_chrom, truth_idx, {"A", "S"}, claims,
                     set(), {}, W, [])
    check("without full truth, the censat call is FP", g_def["FP"] == 1, g_def)
    check("scope labelled all_calls", g_def["scope"] == "all_calls", g_def["scope"])

    # full-truth reference: "S" is on a real variant -> TP, not FP
    g_ft, _ = score("pre", n_truth, 0, vid_keys, vid_chrom, truth_idx, {"A", "S"}, claims,
                    set(), {}, W, [], None, None, False, match_all)
    check("with full truth, it is credited instead", g_ft["FP"] == 0, g_ft)
    check("and counted as a matched call", g_ft["calls_matched"] == 2, g_ft)
    check("scope labelled fulltruth_precision",
          g_ft["scope"] == "fulltruth_precision", g_ft["scope"])
    check("recall denominator untouched by the censat variant",
          g_ft["truth_assessable"] == 1, g_ft)
    check("and recall itself unchanged", g_ft["truth_found"] == g_def["truth_found"],
          (g_ft["truth_found"], g_def["truth_found"]))


def test_hap_of():
    print("\n[2] hap_of maps contig suffix -> haplotype")
    check("MATERNAL -> MAT", hap_of(MC) == "MAT")
    check("PATERNAL -> PAT", hap_of(PC) == "PAT")
    check("unknown -> None", hap_of("chr1") is None, hap_of("chr1"))


# ------------------------------------------------------------------ 3. span queries
def test_span_and_distance():
    print("\n[3] span query is inclusive; nearest distance is unbounded")
    idx = {("MAT", MC): ([100, 500, 900], [0, 1, 2])}
    check("inclusive at both ends", list(truth_vids_in_span(idx, "MAT", MC, 100, 500)) == [0, 1],
          list(truth_vids_in_span(idx, "MAT", MC, 100, 500)))
    check("empty gap -> nothing", not truth_vids_in_span(idx, "MAT", MC, 600, 800))
    check("unknown contig -> nothing", not truth_vids_in_span(idx, "PAT", PC, 0, 10_000))
    check("nearest is unbounded", nearest_truth_dist(idx, "MAT", MC, 5000) == 4100,
          nearest_truth_dist(idx, "MAT", MC, 5000))
    check("no truth on contig -> None", nearest_truth_dist(idx, "PAT", PC, 100) is None)


# ------------------------------------------------------------------ 4. merged claim index
def test_claim_index_merges_and_answers_exactly():
    print("\n[4] claim spans merge into disjoint spans and answer overlap exactly")
    claims = {
        "a": [("MAT", MC, 1000, 1100)],
        "b": [("MAT", MC, 1050, 1200)],     # overlaps a -> merges
        "c": [("MAT", MC, 5000, 5010)],
        "d": [("MAT", MC, 2000, 9000)],     # LONG span; the case a backward scan would miss
    }
    ci = build_claim_index(claims, {"a", "b", "c", "d"})
    starts, ends = ci[("MAT", MC)]
    check("a+b merged, d absorbs c", (starts, ends) == ([1000, 2000], [1200, 9000]),
          (starts, ends))
    check("inside the merged span", overlaps_claim(ci, "MAT", MC, 1150, 1150, 0))
    check("inside the long span (would be missed by a naive back-scan)",
          overlaps_claim(ci, "MAT", MC, 8000, 8000, 0))
    check("in the gap -> no overlap", not overlaps_claim(ci, "MAT", MC, 1500, 1500, 0))
    check("in the gap but within window -> overlap",
          overlaps_claim(ci, "MAT", MC, 1500, 1500, 600))
    check("before everything -> no overlap", not overlaps_claim(ci, "MAT", MC, 10, 10, 0))
    check("after everything -> no overlap", not overlaps_claim(ci, "MAT", MC, 99_999, 99_999, 0))
    check("unknown contig -> no overlap", not overlaps_claim(ci, "PAT", PC, 1150, 1150, 0))


# ------------------------------------------------------------------ 5. RBH clustering
def test_rbh_clustering_collapses_overlapping_chunk_calls():
    print("\n[5] RBH instances within window collapse to one physical call")
    called = {("0", "1#0"), ("1", "7#0"), ("2", "9#0")}
    placements = {
        ("0", "1#0"): [("MAT", MC, 1000)],
        ("1", "7#0"): [("MAT", MC, 1040)],     # same site via an overlapping chunk
        ("2", "9#0"): [("MAT", MC, 50_000)],   # far away -> its own cluster
    }
    clusters, unplaced = cluster_rbh_calls(called, placements, W)
    check("two clusters, not three", len(clusters) == 2, clusters)
    check("nothing unplaced", unplaced == 0, unplaced)
    big = [c for c in clusters if len(c["members"]) == 2]
    check("the two nearby instances share a cluster", len(big) == 1, clusters)

    # a called site with no placement is unassessable, not FP
    clusters, unplaced = cluster_rbh_calls(called | {("3", "5#0")}, placements, W)
    check("unplaced call counted separately", unplaced == 1, unplaced)
    check("and adds no cluster", len(clusters) == 2, clusters)

    # window boundary: exactly `window` apart still merges, one beyond splits
    c1, _ = cluster_rbh_calls({("0", "a#0"), ("0", "b#0")},
                             {("0", "a#0"): [("MAT", MC, 1000)],
                              ("0", "b#0"): [("MAT", MC, 1100)]}, W)
    check("exactly window apart merges", len(c1) == 1, c1)
    c2, _ = cluster_rbh_calls({("0", "a#0"), ("0", "b#0")},
                             {("0", "a#0"): [("MAT", MC, 1000)],
                              ("0", "b#0"): [("MAT", MC, 1101)]}, W)
    check("one bp beyond splits", len(c2) == 2, c2)


# ------------------------------------------------------------------ 6. the asymmetry
def test_strict_credit_lenient_condemn():
    print("\n[6] crediting is strict (association), condemning is lenient (no truth in window)")
    # v0 is associated with snarl A; v1 sits 40bp from snarl B's claim but is associated with nothing.
    n_truth, vid_keys, truth_idx = 2, [("A",), ()], {
        ("MAT", MC): ([1000, 5000], [0, 1]),
        ("PAT", PC): ([2000, 6000], [0, 1]),
    }
    claims = {
        "A": [("MAT", MC, 990, 1010)],
        "B": [("MAT", MC, 4900, 4960)],    # 40bp from v1's locus at 5000
    }
    fp = []
    g, c = score("pre", n_truth, 0, vid_keys, ["chr1"] * n_truth, truth_idx, {"A", "B"}, claims, set(), {}, W, fp)
    check("only the ASSOCIATED variant is credited", g["truth_found"] == 1, g)
    check("the un-associated one is FN", g["FN"] == 1, g)
    check("snarl B is NOT an FP (truth within window)", g["FP"] == 0, g)
    check("both snarls count as matched calls", g["calls_matched"] == 2, g)
    check("no false-het rows emitted", not fp, fp)

    # move v1 far away: now B is genuinely isolated -> FP
    truth_idx2 = {("MAT", MC): ([1000, 900_000], [0, 1]),
                  ("PAT", PC): ([2000, 900_000], [0, 1])}
    fp2 = []
    g2, _ = score("pre", n_truth, 0, vid_keys, ["chr1"] * n_truth, truth_idx2, {"A", "B"}, claims, set(), {}, W, fp2)
    check("isolated snarl B is FP", g2["FP"] == 1, g2)
    check("and is dumped for investigation",
          len(fp2) == 1 and fprow(fp2[0])["source"] == "graph_snarl", fp2)
    check("with an unbounded distance to the nearest truth",
          fprow(fp2[0])["dist_to_nearest_truth"] > W, fp2[0])


def test_two_hap_fp_counts_once_but_dumps_both_coordinates():
    print("\n[6b] a two-hap FP snarl is ONE false het but has a coordinate on each haplotype")
    n_truth, vid_keys, vid_chrom = 1, [("A",)], ["chr1"]
    truth_idx = {("MAT", MC): ([1000], [0]), ("PAT", PC): ([2000], [0])}
    # B_fp is claimed on both haplotypes and is isolated on both; MAT's claim is nearer to truth.
    claims = {"A": [("MAT", MC, 990, 1010)],
              "B_fp": [("MAT", MC, 400_000, 400_010), ("PAT", PC, 900_000, 900_010)]}
    fp = []
    g, _ = score("pre", n_truth, 0, vid_keys, vid_chrom, truth_idx, {"A", "B_fp"}, claims,
                 set(), {}, W, fp)
    check("counted as exactly ONE false het", g["FP"] == 1, g)
    rows = [fprow(r) for r in fp if fprow(r)["call_id"] == "B_fp"]
    check("but dumped once per haplotype claim", len(rows) == 2, rows)
    check("covering both haplotypes", {r["hap"] for r in rows} == {"MAT", "PAT"}, rows)
    prim = [r for r in rows if r["is_primary"] == "yes"]
    check("exactly one row is primary", len(prim) == 1, rows)
    check("primary is the claim nearest a truth variant (MAT here)",
          prim and prim[0]["hap"] == "MAT", prim)
    check("FP count is recoverable by filtering is_primary",
          sum(1 for r in fp if fprow(r)["is_primary"] == "yes") == g["FP"], fp)

    # a single-hap FP still yields exactly one row, and it is primary
    claims1 = {"A": [("MAT", MC, 990, 1010)], "C_fp": [("PAT", PC, 700_000, 700_010)]}
    fp1 = []
    g1, _ = score("pre", n_truth, 0, vid_keys, vid_chrom, truth_idx, {"A", "C_fp"}, claims1,
                  set(), {}, W, fp1)
    rows1 = [fprow(r) for r in fp1 if fprow(r)["call_id"] == "C_fp"]
    check("single-hap FP -> one row, primary",
          len(rows1) == 1 and rows1[0]["is_primary"] == "yes", rows1)
    check("and still counts once", g1["FP"] == 1, g1)


def test_call_near_already_credited_variant_is_not_fp():
    print("\n[7] a call near a variant credited to ANOTHER call is not an FP")
    # Both A and B claim territory around v0's locus; only A is associated with it.
    n_truth, vid_keys = 1, [("A",)]
    truth_idx = {("MAT", MC): ([1000], [0]), ("PAT", PC): ([2000], [0])}
    claims = {"A": [("MAT", MC, 990, 1010)], "B": [("MAT", MC, 1020, 1060)]}
    fp = []
    g, _ = score("pre", n_truth, 0, vid_keys, ["chr1"] * n_truth, truth_idx, {"A", "B"}, claims, set(), {}, W, fp)
    check("B is not penalised for redundancy", g["FP"] == 0, g)
    check("v0 credited exactly once", g["truth_found"] == 1, g)


# ------------------------------------------------------------------ 8. combined + incremental
def test_combined_and_incremental_recovery():
    print("\n[8] graph_plus_rbh: RBH recovers the blind spot, redundant RBH is dropped")
    # v0 -> found by graph snarl A. v1 -> no snarl (blind spot), recovered by RBH. v2 -> nobody.
    n_truth, vid_keys = 3, [("A",), (), ()]
    truth_idx = {("MAT", MC): ([1000, 5000, 9000], [0, 1, 2]),
                 ("PAT", PC): ([2000, 6000, 10000], [0, 1, 2])}
    claims = {"A": [("MAT", MC, 990, 1010)]}
    rbh_ids = {("0", "1#0"), ("0", "2#0")}
    placements = {
        ("0", "1#0"): [("MAT", MC, 5010)],   # recovers v1 -> incremental
        ("0", "2#0"): [("MAT", MC, 1000)],   # sits on snarl A's claim -> redundant
    }
    fp = []
    g, c = score("pre", n_truth, 0, vid_keys, ["chr1"] * n_truth, truth_idx, {"A"}, claims, rbh_ids, placements, W, fp)
    check("graph alone finds 1 of 3", g["truth_found"] == 1, g)
    check("combined finds 2 of 3", c["truth_found"] == 2, c)
    check("v2 remains FN for both", (g["FN"], c["FN"]) == (2, 1), (g["FN"], c["FN"]))
    check("rbh_incremental names the recovery", c["rbh_incremental"] == 1, c)
    check("the redundant RBH cluster is dropped", c["rbh_redundant"] == 1, c)
    check("redundant call is neither TP nor FP: matched = graph 1 + rbh 1",
          c["calls_matched"] == 2, c)
    check("no FPs here", c["FP"] == 0, c)
    # '.' rather than '' on the N/A columns: an empty field is invisible to `column -t`, which
    # collapses it and silently shifts precision/recall left into the wrong header.
    check("graph_only row marks the rbh columns N/A with '.'",
          g["rbh_incremental"] == "." and g["rbh_redundant"] == ".", g)


def test_isolated_rbh_call_is_fp_and_dumped():
    print("\n[9] an RBH call with no truth nearby is FP and lands in the dump")
    n_truth, vid_keys = 1, [("A",)]
    truth_idx = {("MAT", MC): ([1000], [0]), ("PAT", PC): ([2000], [0])}
    claims = {"A": [("MAT", MC, 990, 1010)]}
    fp = []
    g, c = score("pre", n_truth, 0, vid_keys, ["chr1"] * n_truth, truth_idx, {"A"}, claims,
                 {("0", "9#0")}, {("0", "9#0"): [("MAT", MC, 700_000)]}, W, fp)
    check("combined FP = 1", c["FP"] == 1, c)
    check("graph_only FP = 0", g["FP"] == 0, g)
    rbh_fp = [fprow(r) for r in fp if fprow(r)["source"] == "rbh"]
    check("dumped as an rbh row", len(rbh_fp) == 1, fp)
    check("call id traces back to chunk:site",
          rbh_fp and rbh_fp[0]["call_id"] == "0:9#0", rbh_fp)


# ------------------------------------------------------------------ 10. metric arithmetic
def test_metric_arithmetic():
    print("\n[10] precision/recall use the right denominators")
    row = dict(truth_total=100, truth_found=80, calls_matched=60, FP=20)
    p, r, f, r_all = finish(row)
    check("precision = matched/(matched+FP)", abs(p - 0.75) < 1e-9, p)
    check("recall = found/total", abs(r - 0.80) < 1e-9, r)
    check("F1 from those two", abs(f - 2 * .75 * .8 / 1.55) < 1e-9, f)
    p0, r0, f0, _ = finish(dict(truth_total=0, truth_found=0, calls_matched=0, FP=0))
    check("degenerate case does not divide by zero", (p0, r0, f0) == (0.0, 0.0, 0.0))
    # unassessable must not enter precision
    row2 = dict(truth_total=100, truth_found=80, calls_matched=60, FP=20, unassessable=999)
    check("unassessable excluded from precision", abs(finish(row2)[0] - 0.75) < 1e-9)


# ------------------------------------------------------------------ 11. per-chromosome accounting
def test_per_chrom_matches_genome_wide():
    print("\n[11] per-chromosome counts sum back to the genome-wide row -- one pass, not two")
    # v0 (chr1, found by graph A), v1 (chr1, blind spot, recovered by RBH), v2 (chr2, missed
    # entirely), plus an isolated FP on each chromosome so FP attribution is exercised too.
    n_truth, vid_keys = 3, [("A",), (), ()]
    vid_chrom = ["chr1", "chr1", "chr2"]
    truth_idx = {("MAT", "chr1_MATERNAL"): ([1000, 5000], [0, 1]),
                 ("PAT", "chr1_PATERNAL"): ([2000, 6000], [0, 1]),
                 ("MAT", "chr2_MATERNAL"): ([9000], [2]),
                 ("PAT", "chr2_PATERNAL"): ([10000], [2])}
    claims = {"A": [("MAT", "chr1_MATERNAL", 990, 1010)],
             "B_fp": [("MAT", "chr2_MATERNAL", 500_000, 500_010)]}   # isolated -> chr2 graph FP
    rbh_ids = {("0", "1#0"), ("0", "iso#0")}
    placements = {("0", "1#0"): [("MAT", "chr1_MATERNAL", 5010)],       # recovers v1 on chr1
                 ("0", "iso#0"): [("MAT", "chr1_MATERNAL", 700_000)]}  # isolated -> chr1 rbh FP
    fp = []
    per_chrom = {}
    g, c = score("pre", n_truth, 0, vid_keys, vid_chrom, truth_idx, {"A", "B_fp"}, claims, rbh_ids,
                 placements, W, fp, per_chrom)
    check("both chromosomes appear", set(per_chrom) == {"chr1", "chr2"}, per_chrom)
    check("chr1 truth_total=2, chr2 truth_total=1",
          per_chrom["chr1"]["truth_total"] == 2 and per_chrom["chr2"]["truth_total"] == 1,
          per_chrom)
    check("chr1 graph_only found=1 (only v0)", per_chrom["chr1"]["g_found"] == 1, per_chrom["chr1"])
    check("chr1 combined found=2 (v0 + RBH-recovered v1)", per_chrom["chr1"]["c_found"] == 2,
          per_chrom["chr1"])
    check("chr2 found=0 for both methods (v2 is a clean miss)",
          per_chrom["chr2"]["g_found"] == 0 and per_chrom["chr2"]["c_found"] == 0, per_chrom["chr2"])
    check("chr1 has the isolated RBH FP", per_chrom["chr1"].get("r_fp", 0) == 1, per_chrom["chr1"])
    check("chr2 has the isolated graph FP", per_chrom["chr2"].get("g_fp", 0) == 1, per_chrom["chr2"])
    # sum back to the genome-wide row computed in the SAME call
    check("sum of per-chrom truth_total == genome-wide n_truth",
          sum(d["truth_total"] for d in per_chrom.values()) == n_truth)
    check("sum of per-chrom graph_only found == genome-wide graph truth_found",
          sum(d["g_found"] for d in per_chrom.values()) == g["truth_found"], (per_chrom, g))
    check("sum of per-chrom combined found == genome-wide combined truth_found",
          sum(d["c_found"] for d in per_chrom.values()) == c["truth_found"], (per_chrom, c))
    check("sum of per-chrom graph FP == genome-wide graph FP",
          sum(d.get("g_fp", 0) for d in per_chrom.values()) == g["FP"], (per_chrom, g))


def main():
    test_truth_loading()
    test_unassessable_truth_is_excluded_and_counted()
    test_assessable_denominator_in_scored_rows()
    test_fulltruth_scope_credits_censat_calls_without_inflating_recall()
    test_hap_of()
    test_span_and_distance()
    test_claim_index_merges_and_answers_exactly()
    test_rbh_clustering_collapses_overlapping_chunk_calls()
    test_strict_credit_lenient_condemn()
    test_two_hap_fp_counts_once_but_dumps_both_coordinates()
    test_call_near_already_credited_variant_is_not_fp()
    test_combined_and_incremental_recovery()
    test_isolated_rbh_call_is_fp_and_dumped()
    test_metric_arithmetic()
    test_per_chrom_matches_genome_wide()
    print(f"\n{PASS} passed, {FAIL} failed")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
