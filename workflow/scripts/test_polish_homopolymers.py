#!/usr/bin/env python3
"""Tests for the homopolymer-polishing correctness core.

The whole safety argument of polish_homopolymers_from_pangenome.py rests on three claims:
  1. homopolymer compression gives an exact run correspondence WITHOUT alignment, and refuses to
     when the sequences differ by anything other than run lengths;
  2. that check catches MOST mis-oriented (reverse-complemented) extractions -- but provably not
     all, so orientation is decided from walk topology and the check is only a backstop;
  3. corrections only happen where the panel is deep, agrees, and does not itself contain the
     contig's length -- so real (including heterozygous) variation survives.

Run: python3 test_polish_homopolymers.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from polish_homopolymers_from_pangenome import (          # noqa: E402
    NodeRunStore, anchor_node_walk, build_windows, find_long_runs, find_str_runs,
    find_tandem_runs, flip_signed, flip_walk, hpc_key, hpc_locate, locate_key, locate_walk,
    max_run, parse_walk, parse_walk_signed, rebuild_with_edits, revcomp, rle, span_runs,
    to_signed, transfer_decisions, transfer_str_decision, walk_sequence, _is_primitive,
    _str_flank_match,
)

PASS = FAIL = 0


def check(label, cond, got=None):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  ok   {label}")
    else:
        FAIL += 1
        print(f"  FAIL {label}" + (f"  {got!r}" if got is not None else ""))


def decisions(contig, panel, min_hp_run=6, min_haps=3, agree_frac=0.8, max_contig_support=0.0):
    """Only feed panel alleles that pass the hpc check, as the real caller does."""
    c = rle(contig)
    ok = [rle(p) for p in panel if hpc_key(rle(p)) == hpc_key(c)]
    return transfer_decisions(c, ok, min_hp_run, min_haps, agree_frac, max_contig_support), ok


# --------------------------------------------------------------------- 1. RLE / hpc basics
def test_rle_and_hpc():
    print("\n[1] run-length encoding and the homopolymer-compressed key")
    check("rle splits runs", rle("AACCCGT") == [("A", 2), ("C", 3), ("G", 1), ("T", 1)], rle("AACCCGT"))
    check("rle of empty is empty", rle("") == [])
    check("hpc_key drops counts", hpc_key(rle("AAACCG")) == "ACG", hpc_key(rle("AAACCG")))
    check("max_run finds the longest run", max_run("ATTTTTTGC") == 6, max_run("ATTTTTTGC"))
    # Pure length differences share the key -> runs correspond 1:1.
    check("pure length difference shares the key",
          hpc_key(rle("AAATTTTGC")) == hpc_key(rle("ATTGC")), None)
    # A SNP changes the key -> correspondence refused.
    check("a SNP breaks the key (correspondence refused)",
          hpc_key(rle("AAATTTTGC")) != hpc_key(rle("AAATTTTCC")), None)
    # An indel of a whole new run also breaks it.
    check("an inserted run breaks the key",
          hpc_key(rle("AAATTTTGC")) != hpc_key(rle("AAATTTTAGC")), None)


# ------------------------------------------------- 2. orientation: what the key can and cannot do
def test_orientation_is_caught():
    print("\n[2] the hpc key catches MOST mis-orientations, but provably not all")
    # hpc key "ACGTA" is not its own reverse complement, so a flip is caught.
    contig = "AACCCGGTTTTA"
    good = "AACCCCCGGTTTTTTA"           # same bases, two runs longer
    bad = revcomp(good)
    check("hpc key of the test case", hpc_key(rle(contig)) == "ACGTA", hpc_key(rle(contig)))
    check("correctly-oriented allele passes the key",
          hpc_key(rle(good)) == hpc_key(rle(contig)), (hpc_key(rle(good)), hpc_key(rle(contig))))
    check("reverse-complemented allele fails the key",
          hpc_key(rle(bad)) != hpc_key(rle(contig)), (hpc_key(rle(bad)), hpc_key(rle(contig))))
    _d, used = decisions(contig, [bad, bad, bad])
    check("so a mis-oriented panel contributes zero alleles to the vote", used == [], used)

    # BUT: an hpc key that is its own reverse complement slips through. "ACGT" is the smallest
    # such case (complement TGCA, reversed -> ACGT). This is why orientation MUST be decided from
    # the walk topology (which direction the anchor's node walk appears in the haplotype's walk),
    # with the key as a secondary consistency check only. Documented here so the limitation is
    # not rediscovered as a silent wrong-length bug.
    pal = "AACCCGGGTT"                   # hpc key ACGT
    check("a revcomp-palindromic hpc key is NOT caught by the key alone",
          hpc_key(rle(pal)) == hpc_key(rle(revcomp(pal))) == "ACGT",
          (hpc_key(rle(pal)), hpc_key(rle(revcomp(pal)))))


# --------------------------------------------- 2b. placing the contig slice inside a graph window
def test_hpc_placement():
    print("\n[2b] the contig slice is placed in the graph window by unique hpc match")
    # An anchor's node walk is much longer than the core shasta2 positions, so the graph window
    # overshoots the assembled slice by an unknown amount. Placement therefore comes from the hpc
    # spelling, not from a coordinate convention.
    span = "TTT" + "GGG" + "A" * 9 + "CCC" + "TTTT"      # hpc: T G A C T
    slice_ = "G" + "A" * 6 + "CC"                        # hpc: G A C  -> offset 1, unique
    offs = hpc_locate(rle(slice_), rle(span))
    check("unique placement found at the right run offset", offs == [1], offs)

    # a slice whose hpc spelling is absent
    check("absent spelling -> no placement",
          hpc_locate(rle("GTG"), rle(span)) == [], hpc_locate(rle("GTG"), rle(span)))

    # AMBIGUOUS: (GA)n style sequence places in more than one spot. Seen in the real data
    # (GGAAGGAAGGGAGGG...), and exactly where we must not guess.
    rep_span = "GAGAGAGA"
    offs = hpc_locate(rle("GAGAGA"), rle(rep_span))
    check("repeat places ambiguously -> caller must skip", len(offs) > 1, offs)

    # once placed, the aligned window slices out index-aligned panel runs for the vote
    span_runs, slice_runs = rle(span), rle(slice_)
    o = hpc_locate(slice_runs, span_runs)[0]
    aligned = span_runs[o:o + len(slice_runs)]
    check("aligned panel runs share the contig's hpc key",
          hpc_key(aligned) == hpc_key(slice_runs), (hpc_key(aligned), hpc_key(slice_runs)))
    d = transfer_decisions(slice_runs, [aligned] * 5, 6, 3, 0.8, 0.0)
    got = [r for r in d if r["run_index"] == 1][0]
    check("and the interior run is corrected 6 -> 9",
          got["decision"] == "corrected" and got["new_len"] == 9,
          (got["decision"], got["new_len"]))


# ------------------------------------------------- 2c. orientation comes from walk topology
def test_locate_walk_gives_orientation():
    print("\n[2c] an anchor is located by its whole walk, and that fixes the orientation")
    node_seq = {1: "AC", 2: "GGG", 3: "TT", 4: "CA"}
    # locate_walk operates on SIGNED int arrays (+id forward, -id reverse) so the slice comparison
    # runs at C level; the index is keyed by the signed node id.
    hap = to_signed([(1, True), (2, True), (3, True), (4, True)])
    idx = {}
    for i, sn in enumerate(hap):
        idx.setdefault(sn, []).append(i)
    hits = locate_walk(to_signed([(2, True), (3, True)]), hap, idx)
    check("forward walk located once", len(hits) == 1 and hits[0][:2] == (1, 3), hits)
    # the SAME anchor spelled from the other end must also be found, flipped
    hits = locate_walk(to_signed([(3, False), (2, False)]), hap, idx)
    check("reverse-spelled walk located, and reports the forward orientation",
          len(hits) == 1 and list(hits[0][2]) == [2, 3], hits)
    check("flip_walk is an involution (tuple form, kept for the naive path)",
          flip_walk(flip_walk([(1, True), (2, False)])) == [(1, True), (2, False)])
    check("walk_sequence honours per-node orientation",
          walk_sequence([(1, True), (2, False)], node_seq) == "AC" + "CCC",
          walk_sequence([(1, True), (2, False)], node_seq))
    # a walk that is not present is not invented
    check("absent walk -> no hit", locate_walk(to_signed([(2, True), (4, True)]), hap, idx) == [])


# ------------------------------------------------------------------ 3. the voting rules
def test_voting_rules():
    print("\n[3] when a run is corrected, and when it is deliberately left alone")
    # flanked by non-edge runs so the run of interest is interior
    def mk(n):     # G, A*n, T
        return "G" + "A" * n + "T"

    # unanimous panel at 12, contig under-called at 9, 9 absent from panel -> correct
    d, used = decisions(mk(9), [mk(12)] * 9)
    got = [r for r in d if r["run_index"] == 1]
    check("9 reads of panel depth used", len(used) == 9, len(used))
    check("under-called run corrected to the modal panel length",
          got and got[0]["decision"] == "corrected" and got[0]["new_len"] == 12,
          got and (got[0]["decision"], got[0]["new_len"]))

    # split panel (5x12, 4x9) -> polymorphic, no edit
    d, _ = decisions(mk(9), [mk(12)] * 5 + [mk(9)] * 4)
    got = [r for r in d if r["run_index"] == 1][0]
    check("split panel -> flagged_polymorphic, not corrected",
          got["decision"] == "flagged_polymorphic" and got["new_len"] == got["contig_len"],
          (got["decision"], got["new_len"]))

    # panel agrees at 12 but the contig's 9 also appears -> real allele, leave alone
    d, _ = decisions(mk(9), [mk(12)] * 9 + [mk(9)])
    got = [r for r in d if r["run_index"] == 1][0]
    check("contig length present in the panel -> not corrected",
          got["decision"] == "contig_len_in_panel", (got["decision"], got["votes"]))

    # thin panel
    d, _ = decisions(mk(9), [mk(12)] * 2)
    got = [r for r in d if r["run_index"] == 1][0]
    check("panel below --min-haps -> insufficient_panel",
          got["decision"] == "insufficient_panel", got["decision"])

    # already right
    d, _ = decisions(mk(12), [mk(12)] * 9)
    got = [r for r in d if r["run_index"] == 1][0]
    check("contig already matches the panel -> agrees, no edit",
          got["decision"] == "agrees" and got["new_len"] == 12, got["decision"])

    # short runs are not even considered
    d, _ = decisions("GAAT", ["GAAAT"] * 9, min_hp_run=6)
    check("runs shorter than --min-hp-run are ignored entirely", d == [], d)

    # a jump too big to be a homopolymer miscall is reported, not applied
    d, _ = decisions("G" + "A" * 6 + "T", ["GAT"] * 9)
    got = [r for r in d if r["run_index"] == 1][0]
    check("6 -> 1 against a unanimous panel is NOT applied (likely a real indel)",
          got["decision"] == "implausible_delta" and got["new_len"] == 6,
          (got["decision"], got["new_len"]))
    # ...but a plausible few-base correction still is
    d, _ = decisions("G" + "A" * 6 + "T", ["G" + "A" * 9 + "T"] * 9)
    got = [r for r in d if r["run_index"] == 1][0]
    check("6 -> 9 is within --max-delta and is applied",
          got["decision"] == "corrected" and got["new_len"] == 9,
          (got["decision"], got["new_len"]))

    # a long run in the PANEL alone still triggers consideration (ONT under-calls long runs)
    d, _ = decisions("G" + "A" * 5 + "T", ["G" + "A" * 9 + "T"] * 9, min_hp_run=6)
    got = [r for r in d if r["run_index"] == 1]
    check("a run long only in the panel is still considered, and corrected 5 -> 9",
          got and got[0]["decision"] == "corrected" and got[0]["new_len"] == 9,
          got and (got[0]["decision"], got[0]["new_len"]))
    # ...but a jump that large from a 2-mer is a placement smell, not a miscall
    d, _ = decisions("GAAT", ["G" + "A" * 9 + "T"] * 9, min_hp_run=6)
    got = [r for r in d if r["run_index"] == 1][0]
    check("2 -> 9 is rejected as implausible", got["decision"] == "implausible_delta",
          got["decision"])


# ---------------------------------------------------------- 4. interval-edge truncation
def test_interval_edges_are_skipped():
    print("\n[4] runs touching an interval boundary are never rewritten (may be truncated)")
    # an anchor can sit INSIDE a homopolymer, so the first/last run of an interval can be a
    # fragment of a longer run; rewriting a fragment's length would be wrong.
    contig = "A" * 8 + "G" + "T" * 8
    panel = ["A" * 12 + "G" + "T" * 12] * 9
    d, _ = decisions(contig, panel)
    by_i = {r["run_index"]: r for r in d}
    check("first run skipped as an interval edge",
          by_i[0]["decision"] == "skipped_interval_edge", by_i[0]["decision"])
    check("last run skipped as an interval edge",
          by_i[2]["decision"] == "skipped_interval_edge", by_i[2]["decision"])
    check("no edit is proposed for either edge",
          all(by_i[i]["new_len"] == by_i[i]["contig_len"] for i in (0, 2)))


# ------------------------------------------------------------------- 5. applying edits
def test_rebuild():
    print("\n[5] applying edits to a contig")
    seq = "GGG" + "A" * 9 + "CCC" + "T" * 5 + "GG"
    a_at, t_at = 3, 3 + 9 + 3
    out = rebuild_with_edits(seq, {a_at: ("A", 9, 12), t_at: ("T", 5, 4)})
    check("both runs rewritten, everything else preserved",
          out == "GGG" + "A" * 12 + "CCC" + "T" * 4 + "GG", out)
    check("length change is the net of the edits", len(out) - len(seq) == 3 - 1,
          len(out) - len(seq))
    check("no edits -> unchanged", rebuild_with_edits(seq, {}) == seq)
    # guards
    for bad, why in (({a_at: ("C", 9, 12)}, "wrong base"),
                     ({a_at: ("A", 20, 12)}, "run longer than reality")):
        try:
            rebuild_with_edits(seq, bad)
            check(f"raises on {why}", False, "no exception")
        except ValueError:
            check(f"raises on {why}", True)
    try:
        rebuild_with_edits(seq, {a_at: ("A", 9, 12), a_at + 1: ("A", 3, 4)})
        check("raises on overlapping edits", False, "no exception")
    except ValueError:
        check("raises on overlapping edits", True)


# ------------------------------------------------------------ 6. anchor name -> node walk
def test_anchor_walks():
    print("\n[6] node walks recovered from anchor names")
    check("bandage forward/reverse",
          parse_walk(">62260493<62260494") == [(62260493, True), (62260494, False)],
          parse_walk(">62260493<62260494"))
    check("graph anchor name", anchor_node_walk(">77332766>77332769>77332770") ==
          [(77332766, True), (77332769, True), (77332770, True)])
    check("hom node anchor name (multi-node, offset stops the scan)",
          anchor_node_walk("node3000_node3001_off13_s10_s20") == [(3000, True), (3001, True)],
          anchor_node_walk("node3000_node3001_off13_s10_s20"))
    check("single-node hom anchor from the real run",
          anchor_node_walk("node77333325_off11_s561_s563") == [(77333325, True)])
    check("read-based het anchor has no graph nodes", anchor_node_walk("570#0_a1") == [])


# ----------------------------------------- 7. the compact graph representation is equivalent
def test_span_runs_matches_naive():
    print("\n[7] span_runs equals rle(walk_sequence(...)) -- the optimisation changes nothing")
    import random
    random.seed(11)
    # Include nodes deliberately CHOSEN so boundary runs collide: node 1 ends in G and node 2
    # starts with G, so their runs must MERGE. A missed merge yields two adjacent equal bases,
    # which a real RLE can never contain, and placement would silently break.
    seqs = {1: "AACCGGG", 2: "GGGTTA", 3: "T", 4: "CCCCCC", 5: "ACGTACGT"}
    store = NodeRunStore()
    for nid, sq in seqs.items():
        store.add(nid, sq)
    check("store holds every node", len(store) == 5, len(store))
    check("per-node length recorded", [store.node_length(n) for n in seqs] ==
          [len(seqs[n]) for n in seqs])

    def naive(walk):                       # the original path, for comparison
        return "".join(seqs[n] if f else revcomp(seqs[n]) for n, f in walk)

    cases = [
        [(1, True), (2, True)],                        # boundary GGG|GGG  -> must merge
        [(1, True), (3, True), (2, True)],             # single-base node between
        [(4, True), (4, True)],                        # CCCCCC|CCCCCC     -> one 12-run
        [(2, False), (1, False)],                      # the same walk, reversed
        [(5, True), (5, False), (5, True)],            # mixed orientations
        [(1, True), (2, True), (3, False), (4, True), (5, False)],
    ]
    for walk in cases:
        want_seq = naive(walk)
        want = rle(want_seq)
        key, lens, total = span_runs(to_signed(walk), store)
        got = list(zip(key, list(lens)))
        label = "".join(("+" if f else "-") + str(n) for n, f in walk)
        check(f"{label}: runs identical to the naive path", got == want,
              (got[:6], want[:6]))
        check(f"{label}: hpc key identical", key == hpc_key(want), (key, hpc_key(want)))
        check(f"{label}: total bp identical", total == len(want_seq), (total, len(want_seq)))
        check(f"{label}: no two adjacent runs share a base",
              all(a != b for a, b in zip(key, key[1:])), key)


# ------------------------------------------------- 8. signed walk encoding round-trips
def test_signed_walks():
    print("\n[8] the signed-array walk encoding is equivalent to the tuple form")
    spec = ">10<20>30<40"
    tup = parse_walk(spec)
    sig = parse_walk_signed(spec)
    check("regex parse matches the char-loop parse", to_signed(tup) == sig,
          (list(sig), list(to_signed(tup))))
    check("signed values carry orientation", list(sig) == [10, -20, 30, -40], list(sig))
    check("flip_signed matches flip_walk", flip_signed(sig) == to_signed(flip_walk(tup)),
          (list(flip_signed(sig)), list(to_signed(flip_walk(tup)))))
    check("flip_signed is an involution", flip_signed(flip_signed(sig)) == sig)
    # node id 0 cannot be sign-encoded and must fail loudly rather than lose its orientation
    try:
        parse_walk_signed(">0>5")
        check("node id 0 raises rather than silently mis-orienting", False, "no exception")
    except ValueError:
        check("node id 0 raises rather than silently mis-orienting", True)


# --------------------------------------------------- 9. locate_key matches hpc_locate
def test_locate_key():
    print("\n[9] locate_key (keys precomputed) matches hpc_locate (keys rebuilt)")
    span = "TTT" + "GGG" + "A" * 9 + "CCC" + "TTTT"
    sl = "G" + "A" * 6 + "CC"
    sruns, cruns = rle(span), rle(sl)
    check("same offsets as hpc_locate",
          locate_key(hpc_key(cruns), hpc_key(sruns)) == hpc_locate(cruns, sruns),
          (locate_key(hpc_key(cruns), hpc_key(sruns)), hpc_locate(cruns, sruns)))
    check("absent needle -> no offsets", locate_key("GTG", hpc_key(sruns)) == [])
    check("empty needle -> no offsets", locate_key("", hpc_key(sruns)) == [])
    check("needle longer than haystack -> no offsets", locate_key("A" * 99, "AC") == [])


# ---------------------------------------- 10. window mode: runs split by an anchor are rescued
def test_find_long_runs():
    print("\n[10] long-run finding")
    seq = "AC" + "G" * 7 + "T" + "A" * 5 + "CC" + "T" * 9
    runs = find_long_runs(seq, 6)
    check("finds only runs >= min_run", runs == [(2, 9), (17, 26)], runs)
    check("the 5-mer is excluded at min_run=6", (10, 15) not in runs)
    check("it is included at min_run=5", (10, 15) in find_long_runs(seq, 5),
          find_long_runs(seq, 5))
    check("no runs in run-free sequence", find_long_runs("ACGTACGT", 6) == [])
    check("a whole-sequence run is found", find_long_runs("A" * 8, 6) == [(0, 8)])


def test_windows_rescue_split_runs():
    print("\n[11] a homopolymer split by an anchor gets a WIDER window, not a refusal")
    # contig: 0..10 filler, a 12bp poly-A at 10..22, filler to 40.
    contig = "CGCGCGCGCG" + "A" * 12 + "CGCGCGCGCGCGCGCGCG"
    # steps tile the contig; anchor boundaries at 0, 10, 16, 22, 40.
    # The boundary at 16 sits INSIDE the poly-A run -- the case that used to lose both halves.
    steps = [("s", 0, "a0", "a1", 0, 10),
             ("s", 1, "a1", "a2", 10, 16),
             ("s", 2, "a2", "a3", 16, 22),
             ("s", 3, "a3", "a4", 22, 40)]
    wins, unflanked = build_windows(steps, contig, 6)
    check("one window for the one long run", len(wins) == 1, wins)
    a, b, ws, we, owned = wins[0]
    check("the anchor INSIDE the run (at 16) is skipped", "a2" not in (a, b), (a, b))
    # Anchors at 10 and 22 sit exactly ON the run's boundaries. Using one as the window edge would
    # make the run the window's first/last run -- the truncation case transfer_decisions refuses --
    # so the window must widen past them too. Hence a0..a4, not a1..a3.
    check("the window extends STRICTLY beyond the run on both sides", ws < 10 and we > 22,
          (ws, we))
    check("so it widens to the anchors outside the boundary ones", (a, b) == ("a0", "a4"), (a, b))
    check("the run start is owned by exactly this window", owned == {10}, owned)
    check("nothing unflanked here", unflanked == 0, unflanked)

    # The common case: anchors well away from the run leave the window tight.
    contig_t = "CGCGCG" + "A" * 8 + "CGCGCGCGCG"
    steps_t = [("s", 0, "t0", "t1", 0, 4), ("s", 1, "t1", "t2", 4, 20),
               ("s", 2, "t2", "t3", 20, 24)]
    wins_t, _u = build_windows(steps_t, contig_t, 6)
    check("anchors clear of the run -> window is just that interval",
          len(wins_t) == 1 and wins_t[0][:4] == ("t1", "t2", 4, 20), wins_t)

    # the run is now INTERIOR to the window, so transfer_decisions will not edge-skip it
    cruns = rle(contig[ws:we])
    check("the owned run is not the window's first or last run",
          0 < [i for i, (bs, c) in enumerate(cruns) if bs == "A" and c == 12][0] < len(cruns) - 1,
          cruns)


def test_windows_ownership_and_edges():
    print("\n[12] window ownership prevents double-editing; contig-end runs are skipped")
    contig = "A" * 8 + "CGCG" + "T" * 7 + "CGCG" + "G" * 9
    steps = [("s", 0, "a0", "a1", 0, 12),
             ("s", 1, "a1", "a2", 12, 23),
             ("s", 2, "a2", "a3", 23, 32)]
    wins, unflanked = build_windows(steps, contig, 6)
    # the leading poly-A starts at 0: no anchor STRICTLY before it -> skipped
    # the trailing poly-G ends at the contig end: no anchor strictly after -> skipped
    check("runs at the contig ends have no flanking anchor and are skipped", unflanked == 2,
          unflanked)
    check("only the interior run yields a window", len(wins) == 1, wins)
    check("every run start is owned by exactly one window",
          sum(len(w[4]) for w in wins) == len({x for w in wins for x in w[4]}),
          [w[4] for w in wins])

    # Runs whose flanking anchors differ get separate windows, and those windows may OVERLAP.
    # That is exactly why ownership exists: each run belongs to one window, so no contig position
    # is ever edited twice.
    contig2 = "CGCG" + "A" * 7 + "CG" + "T" * 7 + "CGCG"
    steps2 = [("s", 0, "b0", "b1", 0, 4), ("s", 1, "b1", "b2", 4, 20),
              ("s", 2, "b2", "b3", 20, 24)]
    wins2, _u = build_windows(steps2, contig2, 6)
    check("two runs -> two windows here (their flanking anchors differ)", len(wins2) == 2, wins2)
    check("the windows do overlap", wins2[0][3] > wins2[1][2], (wins2[0][2:4], wins2[1][2:4]))
    all_owned = [x for w in wins2 for x in w[4]]
    check("but ownership is disjoint, so no run is edited twice",
          sorted(all_owned) == [4, 13] and len(all_owned) == len(set(all_owned)), all_owned)

    # Two runs that DO share a flanking pair collapse into one window owning both.
    contig3 = "CGCGCG" + "A" * 7 + "CG" + "T" * 7 + "CGCGCG"
    steps3 = [("s", 0, "c0", "c1", 0, 3), ("s", 1, "c1", "c2", 3, 27),
              ("s", 2, "c2", "c3", 27, 30)]
    wins3, _u = build_windows(steps3, contig3, 6)
    check("runs sharing a flanking pair share one window", len(wins3) == 1, wins3)
    check("and that window owns both run starts", wins3[0][4] == {6, 15}, wins3[0][4])


# --------------------------------------------------------- 13. STR run finding
def test_str_run_finding():
    print("\n[13] STR run finding: primitivity, periods, and overlap resolution")
    check("CAG is primitive", _is_primitive("CAG"))
    check("AA is not (it is A x2)", not _is_primitive("AA"))
    check("ATAT is not (it is AT x2)", not _is_primitive("ATAT"))
    check("CAGCAG is not (it is CAG x2)", not _is_primitive("CAGCAG"))

    # A homopolymer must NOT be reported as a period-2+ STR: 'TT' is non-primitive, so the
    # period-2 scan rejects it. Otherwise every long homopolymer would be double-corrected by
    # both passes, at different coordinates, on the same bases.
    seq = "ACGT" + "T" * 12 + "ACGT"
    check("a pure homopolymer yields no STR at any period",
          find_str_runs(seq, 2, 6, 3) == [], find_str_runs(seq, 2, 6, 3))

    seq = "GGCC" + "CAG" * 6 + "TTTTTTTT" + "AT" * 5 + "GGCC"
    runs = find_str_runs(seq, 2, 6, 3)
    # Two runs, neither of them the poly-T (period 1 belongs to the hp pass). The AT run reports
    # length 11, not 10: the poly-T's final T continues the alternating pattern, so maximal
    # extension correctly absorbs it as a partial copy -- leaving it out would put a repeat base
    # into polish_str's flank.
    check("finds two runs, periods 3 and 2, and not the poly-T",
          [(len(r[2]), r[1] - r[0]) for r in runs] == [(3, 18), (2, 11)], runs)
    check("the period-3 run covers exactly the CAG stretch",
          seq[runs[0][0]:runs[0][1]] == "CAG" * 6, seq[runs[0][0]:runs[0][1]])

    # min_units gate
    check("2 copies rejected at min_units=3", find_str_runs("GG" + "CAG" * 2 + "TT", 2, 6, 3) == [])
    check("3 copies accepted at min_units=3", len(find_str_runs("GG" + "CAG" * 3 + "TT", 2, 6, 3)) == 1)

    # A period-6 regex can also match inside a period-3 repeat (CAGCAG x3 == CAG x6). Primitivity
    # kills the period-6 candidate, so the run is reported ONCE, at period 3.
    only = find_str_runs("GG" + "CAG" * 6 + "TT", 2, 6, 3)
    check("a CAG x6 run is reported once, at period 3",
          len(only) == 1 and len(only[0][2]) == 3, only)

    # BOUNDARIES MUST BE MAXIMAL. The regex stops on whole-copy boundaries and starts at the
    # leftmost feasible phase, so it can leave a partial copy unclaimed -- and an unclaimed base
    # lands in polish_str's flank, where a haplotype with a different copy count then mismatches
    # and the locus is silently lost. WHICH phase is reported does not matter (GCA and CAG
    # describe the same repeat); that the run is maximal does.
    def maximal(seq, runs):
        for st, en, mo in runs:
            p = len(mo)
            if st > 0 and seq[st - 1] == seq[st - 1 + p]:
                return False                      # could extend left
            if en < len(seq) and seq[en] == seq[en - p]:
                return False                      # could extend right
            if seq[st:st + p] != mo:
                return False                      # motif must match the reported start
        return True

    for seq in ("GG" + "CAG" * 6 + "TT",
                "GGCC" + "CAG" * 6 + "TTTTTTTT" + "AT" * 5 + "GGCC",
                "A" + "AT" * 5 + "C",
                "GGCC" + "CAG" * 5 + "CA" + "TT"):
        runs = find_str_runs(seq, 2, 6, 3)
        check(f"maximal on both sides: {seq[:18]}...", maximal(seq, runs), runs)

    # A trailing PARTIAL copy belongs to the run, not to the flank.
    partial = find_str_runs("GGCC" + "CAG" * 5 + "CA" + "TT", 2, 6, 3)
    check("a partial trailing copy is absorbed into the run",
          partial and partial[0][1] - partial[0][0] == 17, partial)


# ------------------------------------------------- 14. STR flank matching refuses ambiguity
def test_str_flank_match():
    print("\n[14] STR flank matching demands exact, unique flanks and an intact motif")
    L, R = "ACGTACGTACGT", "TTGGTTGGTTGG"
    check("clean 5-copy match", _str_flank_match(L + "CAG" * 5 + R, L, "CAG", R) == 5)
    check("different copy count still matches (that is the point)",
          _str_flank_match(L + "CAG" * 8 + R, L, "CAG", R) == 8)
    check("zero copies is a legitimate answer",
          _str_flank_match(L + R, L, "CAG", R) == 0)

    # A single base wrong INSIDE the repeat unit refuses the haplotype -- only the COUNT may
    # differ, never the unit's identity. Same discipline as the homopolymer hpc check.
    check("a SNP inside the repeat refuses",
          _str_flank_match(L + "CAG" * 2 + "CAT" + "CAG" * 2 + R, L, "CAG", R) is None)
    check("a partial trailing unit refuses",
          _str_flank_match(L + "CAG" * 3 + "CA" + R, L, "CAG", R) is None)
    check("missing flank refuses", _str_flank_match("CAG" * 5 + R, L, "CAG", R) is None)

    # An AMBIGUOUS flank must refuse rather than guess which occurrence is ours.
    dup = L + "CAG" * 5 + R + "NNNN" + L + "CAG" * 9 + R
    check("a left flank occurring twice refuses", _str_flank_match(dup, L, "CAG", R) is None)
    check("empty flank refuses", _str_flank_match(L + "CAG" * 5 + R, "", "CAG", R) is None)


# ------------------------------------------------------- 15. the STR voting ladder
def test_transfer_str_decision():
    print("\n[15] STR voting: stricter than hp, and refuses the same dangerous cases")
    d = dict(min_haps=5, agree_frac=0.9, max_contig_support=0.0, max_delta_units=1)

    def call(contig_bp, haps):
        return transfer_str_decision("CAG", contig_bp, haps, d["min_haps"], d["agree_frac"],
                                     d["max_contig_support"], d["max_delta_units"])

    r = call(15, [18] * 6)
    check("unanimous panel one unit up -> corrected 15->18",
          r["decision"] == "corrected" and r["new_len"] == 18, (r["decision"], r["new_len"]))
    check("panel_depth reported", r["panel_depth"] == 6, r["panel_depth"])

    r = call(18, [18] * 6)
    check("already agrees -> no edit", r["decision"] == "agrees" and r["new_len"] == 18)

    r = call(15, [18] * 3)
    check("below --str-min-haps -> insufficient_panel", r["decision"] == "insufficient_panel")

    r = call(15, [18] * 4 + [21] * 2)
    check("split panel (0.67 < 0.9) -> flagged_polymorphic, untouched",
          r["decision"] == "flagged_polymorphic" and r["new_len"] == 15, r["decision"])

    # The contig's own count present in the panel = a plausible real allele, never overwritten.
    # Needs a panel deep enough that the modal count still clears --str-agree-frac 0.9 while a
    # dissenter exists: 19/20 = 0.95 does, whereas 5/6 = 0.83 would trip flagged_polymorphic first
    # (both outcomes leave the contig untouched -- this pins WHICH guard fires).
    r = call(15, [18] * 19 + [15])
    check("contig count present in panel -> contig_len_in_panel",
          r["decision"] == "contig_len_in_panel" and r["new_len"] == 15, r["decision"])
    check("a shallower split panel trips flagged_polymorphic instead, also untouched",
          call(15, [18] * 5 + [15])["decision"] == "flagged_polymorphic")

    # More than one unit of change is more likely a real allele than stutter.
    r = call(15, [24] * 6)
    check("3-unit jump -> implausible_delta, untouched",
          r["decision"] == "implausible_delta" and r["new_len"] == 15, r["decision"])
    r = call(15, [12] * 6)
    check("one unit DOWN is still correctable",
          r["decision"] == "corrected" and r["new_len"] == 12, (r["decision"], r["new_len"]))


# ------------------------------------------- 16. multi-base units through rebuild_with_edits
def test_rebuild_multibase_units():
    print("\n[16] rebuild_with_edits handles motif units, not just single bases")
    seq = "GGCC" + "CAG" * 5 + "TTAA"
    out = rebuild_with_edits(seq, {4: ("CAG", 15, 18)})
    check("15bp -> 18bp expands by one whole motif copy",
          out == "GGCC" + "CAG" * 6 + "TTAA", out)
    check("shrinking works too",
          rebuild_with_edits(seq, {4: ("CAG", 15, 12)}) == "GGCC" + "CAG" * 4 + "TTAA")
    # A length that is not a whole number of copies is a bug in the caller, not something to
    # silently round -- it would corrupt the sequence.
    for bad, why in (({4: ("CAG", 15, 17)}, "new_len not a multiple of the motif"),
                     ({4: ("CAG", 16, 18)}, "old_len not a multiple of the motif")):
        try:
            rebuild_with_edits(seq, bad)
            check(f"raises on {why}", False, "no exception")
        except ValueError:
            check(f"raises on {why}", True)
    try:
        rebuild_with_edits(seq, {4: ("CAT", 15, 18)})
        check("raises when the motif does not match the sequence there", False, "no exception")
    except ValueError:
        check("raises when the motif does not match the sequence there", True)
    # single-base units still behave exactly as before (the hp pass depends on this)
    check("single-base unit unchanged",
          rebuild_with_edits("GG" + "A" * 5 + "TT", {2: ("A", 5, 8)}) == "GG" + "A" * 8 + "TT")


# ------------------------------------------------- 17. end-to-end: both passes, and pass ORDER
class _Args:
    min_hp_run=6; min_haps=3; agree_frac=0.8; max_contig_support=0.0; max_delta=5
    max_graph_gap=20000; mode="window"; threads=1
    str_min_period=2; str_max_period=6; str_min_units=3; str_min_haps=3
    str_agree_frac=0.9; str_max_delta_units=1; str_flank_bp=10


def _both_passes_fixture():
    """A window holding an under-called poly-A (8, truth 10) AND an under-called CAG repeat
    (5 copies, truth 6). Spacers are verified non-repetitive and do not abut either run's base, so
    run boundaries are unambiguous -- hand-picked spacers kept accidentally merging into the runs.
    """
    import polish_homopolymers_from_pangenome as P
    A_, B_, C_, D_, E_ = ("CTCGCTATGAAT", "CAGTTCCATCAC", "TTAATTCCGAAT",
                          "TAAGCCGTCGGT", "GGTTACGTTACG")
    contig = A_ + B_ + "A" * 8 + C_ + "CAG" * 5 + D_ + E_
    truth = A_ + B_ + "A" * 10 + C_ + "CAG" * 6 + D_ + E_
    store = P.NodeRunStore()
    for i, sq in enumerate([A_, B_, "A" * 10, C_, "CAG" * 6, D_, E_], start=1):
        store.add(i, sq)
    walks = {f"h{i}#0#c#0": P.array("q", [1, 2, 3, 4, 5, 6, 7]) for i in range(6)}
    idx = P.index_walks(walks, {1, 7})
    steps = [("seg1", 0, "a+", "b+", len(A_), len(contig) - len(E_))]
    return contig, truth, store, walks, idx, {"a+": ">1", "b+": ">7"}, steps


def _run_order(order):
    import polish_homopolymers_from_pangenome as P
    contig, truth, store, walks, idx, anchor_name, steps = _both_passes_fixture()
    cs = {"seg1": contig}
    seen = []
    for cls in order:
        fn = P.polish_parallel if cls == "hp" else P.polish_str_parallel
        e, r, _n = fn(steps, cs, anchor_name, None, store, walks, idx, _Args, lambda _m: None)
        seen.extend((x["decision"], x["region_kind"]) for x in r)
        if sum(len(v) for v in e.values()):
            cs = {k: P.rebuild_with_edits(v, e.get(k, {})) for k, v in cs.items()}
    return cs["seg1"], truth, contig, seen


def test_both_passes_end_to_end():
    print("\n[17] end-to-end: str before hp recovers both; hp before str does not")
    got, truth, contig, seen = _run_order(["str", "hp"])
    check("str,hp reaches the truth (both runs corrected)", got == truth, got)
    check("and reports one row of each region_kind",
          sorted(k for d, k in seen if d == "corrected") == ["clean_run", "str_run"], seen)

    # The ordering is NOT arbitrary: hp places a window by matching the WHOLE window's hpc key,
    # and an uncorrected STR copy-count difference changes that key, so hp silently no-ops.
    got_wrong, truth, contig, seen_wrong = _run_order(["hp", "str"])
    check("hp,str does NOT reach the truth (hp cannot place past the STR)",
          got_wrong != truth, got_wrong)
    check("specifically, hp corrects nothing in that order",
          not [1 for d, k in seen_wrong if d == "corrected" and k == "clean_run"], seen_wrong)

    # Each class in isolation only does its own work; 'none' is a true no-op.
    got_hp, _t, contig, _s = _run_order(["hp"])
    check("hp alone leaves the contig unchanged here (blocked by the STR)", got_hp == contig)
    got_str, _t, _c, s_str = _run_order(["str"])
    check("str alone corrects only the STR",
          got_str != contig and [k for d, k in s_str if d == "corrected"] == ["str_run"], s_str)
    got_none, _t, contig, s_none = _run_order([])
    check("no classes -> no rows and no change", got_none == contig and s_none == [])


def main():
    test_rle_and_hpc()
    test_orientation_is_caught()
    test_hpc_placement()
    test_locate_walk_gives_orientation()
    test_voting_rules()
    test_interval_edges_are_skipped()
    test_rebuild()
    test_anchor_walks()
    test_span_runs_matches_naive()
    test_signed_walks()
    test_locate_key()
    test_find_long_runs()
    test_windows_rescue_split_runs()
    test_windows_ownership_and_edges()
    test_str_run_finding()
    test_str_flank_match()
    test_transfer_str_decision()
    test_rebuild_multibase_units()
    test_both_passes_end_to_end()
    print(f"\n{PASS} passed, {FAIL} failed")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
