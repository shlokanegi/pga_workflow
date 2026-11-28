#!/usr/bin/env python3
"""Tests for RBH call attribution in evaluate_het_calls.classify_rbh_calls.

Covers the nearest-wins rule that replaced any-yes exclusion. Under any-yes, a call was excluded
whenever ANY represented_by_snarl=='yes' truth locus fell in the window; because the graph
represents ~94% of non-censat SNPs, that excluded on neighbourhood density rather than on genuine
redundancy (74% of its exclusions were calls that also sat next to a no_snarl locus). Nearest-wins
attributes each call to its closest in-window truth locus instead.

Run: python3 test_evaluate_het_calls.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate_het_calls import classify_rbh_calls, nearest_dist, near   # noqa: E402

PASS = FAIL = 0
W = 100          # the production window
HC = ("MAT", "chr1_MATERNAL")


def check(label, cond, got=None):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  ok   {label}")
    else:
        FAIL += 1
        print(f"  FAIL {label}" + (f"  {got!r}" if got is not None else ""))


def idx(*positions):
    """Build the (sorted_positions, metas) shape load_truth_snarls produces."""
    ps = sorted(positions)
    return {HC: (ps, [{} for _ in ps])}


def classify(call_pos, yes_at, no_at, window=W):
    placed = {"c": [(HC[0], HC[1], call_pos)]}
    return classify_rbh_calls(["c"], placed, idx(*no_at), idx(*yes_at), window)


# ------------------------------------------------------------------ 1. nearest_dist agrees with near
def test_nearest_dist_matches_near():
    print("\n[1] nearest_dist is the windowed distance form of the same predicate as near")
    ps = [100, 500, 900]
    for pos in (0, 99, 100, 150, 201, 480, 1000, 1001):
        check(f"pos={pos}: (nearest_dist is not None) == near",
              (nearest_dist(ps, pos, W) is not None) == near(ps, pos, W), pos)
    check("returns the true minimum distance", nearest_dist(ps, 480, W) == 20,
          nearest_dist(ps, 480, W))
    check("nothing in range -> None", nearest_dist(ps, 300, W) is None, nearest_dist(ps, 300, W))
    check("empty list -> None", nearest_dist([], 300, W) is None)
    check("picks the nearer of the two bracketing entries",
          nearest_dist([100, 150], 140, W) == 10, nearest_dist([100, 150], 140, W))


# ------------------------------------------------------------------ 2. the regression this fixes
def test_nearer_no_locus_is_reclaimed():
    print("\n[2] a call ON a no_snarl locus with a yes-locus further off is TP, not excluded")
    # This is exactly the case any-yes got wrong: d_no=0, d_yes=50 -> the call plainly found the
    # blind-spot variant, yet any-yes threw it out because a yes locus was within 100bp.
    outcome, filtered, amb = classify(1000, yes_at=[1050], no_at=[1000])
    check("scored tp", outcome["c"] == "tp", outcome)
    check("counted as ambiguous (near both)", amb["ambiguous"] == 1, amb)
    check("counted as reclaimed from any-yes", amb["reclaimed"] == 1, amb)
    check("not a tie", amb["ties"] == 0, amb)
    check("its position enters the recall call set", filtered.get(HC) == [1000], dict(filtered))


def test_nearer_yes_locus_is_excluded():
    print("\n[3] a call ON a yes locus with a no-locus further off is excluded")
    outcome, filtered, amb = classify(1000, yes_at=[1000], no_at=[1050])
    check("scored excluded", outcome["c"] == "excluded", outcome)
    check("still counted as ambiguous", amb["ambiguous"] == 1, amb)
    check("NOT reclaimed", amb["reclaimed"] == 0, amb)
    check("absent from the recall call set", HC not in filtered, dict(filtered))


# ------------------------------------------------------------------ 4. unambiguous cases unchanged
def test_unambiguous_cases_are_unchanged():
    print("\n[4] calls near only one kind of locus behave exactly as before")
    o, f, a = classify(1000, yes_at=[], no_at=[1010])
    check("only a no-locus in range -> tp", o["c"] == "tp", o)
    check("  and it is not ambiguous", a["ambiguous"] == 0, a)

    o, f, a = classify(1000, yes_at=[1010], no_at=[])
    check("only a yes-locus in range -> excluded", o["c"] == "excluded", o)
    check("  and it is not ambiguous", a["ambiguous"] == 0, a)

    o, f, a = classify(1000, yes_at=[9999], no_at=[8888])
    check("nothing in range -> fp", o["c"] == "fp", o)
    check("  fp still enters the recall call set", f.get(HC) == [1000], dict(f))


def test_unassessable():
    print("\n[5] a call with no assembly placement is unassessable, not fp")
    outcome, filtered, amb = classify_rbh_calls(["c"], {}, idx(1000), idx(2000), W)
    check("scored unassessable", outcome["c"] == "unassessable", outcome)
    check("absent from the recall call set", not filtered, dict(filtered))
    check("not counted as ambiguous", amb["ambiguous"] == 0, amb)


# ------------------------------------------------------------------ 6. tie rule
def test_tie_resolves_to_no_snarl():
    print("\n[6] an exact distance tie resolves to the no_snarl locus and is counted")
    outcome, filtered, amb = classify(1000, yes_at=[1040], no_at=[960])
    check("tie -> tp (not excluded)", outcome["c"] == "tp", outcome)
    check("counted as a tie", amb["ties"] == 1, amb)
    check("and as reclaimed", amb["reclaimed"] == 1, amb)


# ------------------------------------------------------------------ 7. window edge
def test_window_is_inclusive_and_bounded():
    print("\n[7] the window is inclusive at exactly `window` bp and excludes beyond it")
    check("no-locus exactly at the window edge -> tp",
          classify(1000, yes_at=[], no_at=[1100])[0]["c"] == "tp")
    check("no-locus one bp beyond -> fp",
          classify(1000, yes_at=[], no_at=[1101])[0]["c"] == "fp")
    check("yes-locus exactly at the edge still excludes",
          classify(1000, yes_at=[1100], no_at=[])[0]["c"] == "excluded")
    check("a yes-locus OUT of range cannot exclude a tp",
          classify(1000, yes_at=[1101], no_at=[1050])[0]["c"] == "tp")


# ------------------------------------------------------------------ 8. multi-placement calls
def test_multiple_placements_decided_once_on_best_distance():
    print("\n[8] a multi-placement call is decided once, on the smallest distance at any placement")
    hc2 = ("MAT", "chr2_MATERNAL")
    placed = {"c": [(HC[0], HC[1], 1000), (hc2[0], hc2[1], 5000)]}
    # placement A is 60bp from a yes locus; placement B is right on a no locus.
    yes_idx = {HC: ([1060], [{}])}
    no_idx = {hc2: ([5000], [{}])}
    outcome, filtered, amb = classify_rbh_calls(["c"], placed, no_idx, yes_idx, W)
    check("the closer (no) locus wins across placements -> tp", outcome["c"] == "tp", outcome)
    check("both placements enter the recall call set",
          filtered.get(HC) == [1000] and filtered.get(hc2) == [5000], dict(filtered))
    # reverse the roles: nearest is now the yes locus, so the whole call is excluded
    yes_idx2 = {hc2: ([5000], [{}])}
    no_idx2 = {HC: ([1060], [{}])}
    outcome2, filtered2, _ = classify_rbh_calls(["c"], placed, no_idx2, yes_idx2, W)
    check("and symmetrically -> excluded", outcome2["c"] == "excluded", outcome2)
    check("with NEITHER placement in the recall call set", not filtered2, dict(filtered2))


# ------------------------------------------------------------------ 9. density bias is gone
def test_dense_yes_neighbourhood_no_longer_swallows_true_hits():
    print("\n[9] a dense yes-neighbourhood no longer swallows a call sitting on a no-locus")
    # The structural case: yes loci every 20bp (the ~94%-represented backdrop) and one no locus
    # that the call lands exactly on. Any-yes would exclude; nearest-wins must credit it.
    dense_yes = list(range(900, 1101, 20))          # includes 900..1100, but none at 1000
    dense_yes = [p for p in dense_yes if p != 1000]
    outcome, filtered, amb = classify(1000, yes_at=dense_yes, no_at=[1000])
    check("still tp despite 10 yes-loci in the window", outcome["c"] == "tp", outcome)
    check("reclaimed", amb["reclaimed"] == 1, amb)
    # but if the call is off the no-locus and closer to the dense backdrop, it IS excluded
    outcome2, _, _ = classify(1005, yes_at=dense_yes, no_at=[1090])
    check("a call closer to the yes backdrop is still excluded", outcome2["c"] == "excluded",
          outcome2)


# ------------------------------------------------------------------ 10. aggregate accounting
def test_counts_are_mutually_exclusive_and_total():
    print("\n[10] every call lands in exactly one bucket")
    placed, yes_ps, no_ps, keys = {}, [], [], []
    for i in range(50):
        k = f"c{i}"
        keys.append(k)
        pos = 10_000 * (i + 1)
        placed[k] = [(HC[0], HC[1], pos)]
        if i % 4 == 0:
            no_ps.append(pos)                 # tp
        elif i % 4 == 1:
            yes_ps.append(pos)                # excluded
        elif i % 4 == 2:
            no_ps.append(pos); yes_ps.append(pos + 50)    # ambiguous, no wins -> tp
        # i % 4 == 3: nothing nearby -> fp
    outcome, filtered, amb = classify_rbh_calls(keys, placed, idx(*no_ps), idx(*yes_ps), W)
    counts = {}
    for v in outcome.values():
        counts[v] = counts.get(v, 0) + 1
    check("all 50 calls classified", sum(counts.values()) == 50, counts)
    check("buckets are exactly the four known verdicts",
          set(counts) <= {"tp", "fp", "excluded", "unassessable"}, counts)
    check("13 tp (i%4==0) + 12 tp (i%4==2) = 25", counts.get("tp") == 25, counts)
    check("13 excluded (i%4==1)", counts.get("excluded") == 13, counts)
    check("12 fp (i%4==3)", counts.get("fp") == 12, counts)
    check("12 ambiguous, all reclaimed", amb["ambiguous"] == 12 and amb["reclaimed"] == 12, amb)
    check("recall call set holds every non-excluded placed call",
          len(filtered[HC]) == 25 + 12, len(filtered[HC]))
    check("and it is sorted", filtered[HC] == sorted(filtered[HC]))


def main():
    test_nearest_dist_matches_near()
    test_nearer_no_locus_is_reclaimed()
    test_nearer_yes_locus_is_excluded()
    test_unambiguous_cases_are_unchanged()
    test_unassessable()
    test_tie_resolves_to_no_snarl()
    test_window_is_inclusive_and_bounded()
    test_multiple_placements_decided_once_on_best_distance()
    test_dense_yes_neighbourhood_no_longer_swallows_true_hits()
    test_counts_are_mutually_exclusive_and_total()
    print(f"\n{PASS} passed, {FAIL} failed")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
