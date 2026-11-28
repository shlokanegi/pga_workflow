#!/usr/bin/env python3
"""Tests for the shasta2 --k 0 point transform, focused on residual-collision resolution.

REGRESSION (chunk 9 of E821): shasta2 aborted with
    Invalid Journey for oriented read 18829-0 detected near anchors 84265- 84264+.
    Two anchors at the same position of an oriented read?
where 84264 was a snarl anchor (`<126615400<126615399<126615397`) and 84265 a read-based het
anchor (`56549#0_a0`). The transform HAD detected the collision (residual_collisions=1) but
reported dropped=0 even with --drop-residual-collisions, so it shipped the collision to shasta2.

Cause: non-het anchors were processed first and claimed the position, so the collision was
detected on the HET side -- and het anchors may never be dropped. The collision was therefore
structurally unresolvable. Since hets can never be dropped they must claim FIRST; then a colliding
non-het is droppable and the collision actually resolves.

Run: python3 test_make_anchors_non_overlapping.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_anchors_non_overlapping import (                       # noqa: E402
    center_base, collapse_long_anchor, forward_journey_position, is_hom_node_anchor,
    is_read_based_het, parse_hom_node_path, parse_node_path, resolve_residual_collisions,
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


# ------------------------------------------------ 1. the exact chunk-9 collision now resolves
def test_het_vs_snarl_collision_resolves():
    print("\n[1] a het-vs-snarl collision is actually resolved (chunk 9 regression)")
    lengths = {"r0": 1000}
    # Both anchors land on forward-journey position 500 of read r0.
    snarl = ["<126615400<126615399<126615397", [["r0", 0, 500, 500], ["r1", 0, 700, 700]]]
    het = ["56549#0_a0", [["r0", 0, 500, 505]]]

    kept, n_col, n_drop, n_unres = resolve_residual_collisions([snarl, het], lengths, drop=False)
    check("without --drop-residual-collisions the collision is detected but left in place",
          (n_col, n_drop, len(kept)) == (1, 0, 2), (n_col, n_drop, len(kept)))

    kept, n_col, n_drop, n_unres = resolve_residual_collisions([snarl, het], lengths, drop=True)
    check("with the flag the collision is detected AND resolved",
          (n_col, n_drop) == (1, 1), (n_col, n_drop))
    names = [a[0] for a in kept]
    check("the het anchor survives (hets are never dropped)", "56549#0_a0" in names, names)
    check("the snarl anchor is the one dropped",
          "<126615400<126615399<126615397" not in names, names)
    check("no unresolvable collisions remain", n_unres == 0, n_unres)

    # And the kept set is genuinely collision-free -- the property shasta2 requires.
    seen = set()
    clash = False
    for _nm, entries in kept:
        for rid, strand, start, _end in entries:
            p = (rid, forward_journey_position(strand, start, lengths.get(rid, 1000)))
            if p in seen:
                clash = True
            seen.add(p)
    check("the surviving anchor set has no two anchors at one position", not clash)


# ------------------------------------------------------- 2. het-vs-het is reported, not hidden
def test_het_vs_het_is_reported():
    print("\n[2] a het-vs-het collision cannot be dropped, so it is counted loudly")
    lengths = {"r0": 1000}
    a = ["100#0_a0", [["r0", 0, 500, 505]]]
    b = ["200#0_a0", [["r0", 0, 500, 505]]]
    kept, n_col, n_drop, n_unres = resolve_residual_collisions([a, b], lengths, drop=True)
    check("both hets are kept", len(kept) == 2, len(kept))
    check("the collision is counted as unresolvable rather than silently passed",
          (n_col, n_drop, n_unres) == (1, 0, 1), (n_col, n_drop, n_unres))


# --------------------------------------------------- 3. non-het vs non-het: lower coverage loses
def test_snarl_vs_snarl_drops_lower_coverage():
    print("\n[3] between two snarl anchors, the lower-coverage one is dropped")
    lengths = {"r0": 1000, "r1": 1000, "r2": 1000}
    high = [">1>2", [["r0", 0, 500, 502], ["r1", 0, 600, 602], ["r2", 0, 700, 702]]]
    low = [">3>4", [["r0", 0, 500, 502]]]
    kept, n_col, n_drop, n_unres = resolve_residual_collisions([low, high], lengths, drop=True)
    check("one dropped", (n_col, n_drop) == (1, 1), (n_col, n_drop))
    check("the higher-coverage anchor survives", [a[0] for a in kept] == [">1>2"],
          [a[0] for a in kept])


# ------------------------------------------------------------- 4. no false positives
def test_no_collision_when_positions_differ():
    print("\n[4] distinct positions are not reported as collisions")
    lengths = {"r0": 1000}
    a = [">1>2", [["r0", 0, 500, 502]]]
    b = ["56549#0_a0", [["r0", 0, 600, 605]]]
    kept, n_col, n_drop, n_unres = resolve_residual_collisions([a, b], lengths, drop=True)
    check("nothing collides, nothing dropped",
          (n_col, n_drop, len(kept)) == (0, 0, 2), (n_col, n_drop, len(kept)))
    # strand-1 anchors are compared in the forward-journey frame, not the stored one
    check("forward_journey_position mirrors strand-1 coordinates",
          forward_journey_position(1, 400, 1000) == 600
          and forward_journey_position(0, 400, 1000) == 400)
    # a strand-0 and a strand-1 anchor at mirrored coordinates DO collide
    c = [">5>6", [["r0", 1, 400, 402]]]
    d = [">7>8", [["r0", 0, 600, 602]]]
    _k, n_col, n_drop, _u = resolve_residual_collisions([c, d], lengths, drop=True)
    check("mirrored strand coordinates are caught as a collision", (n_col, n_drop) == (1, 1),
          (n_col, n_drop))


# ------------------------------------------------------ 5. anchor-kind classification
def test_anchor_kinds():
    print("\n[5] anchor names are classified into the three kinds")
    check("snarl anchor", not is_read_based_het(">1>2") and not is_hom_node_anchor(">1>2"))
    check("read-based het", is_read_based_het("56549#0_a0"))
    check("hom node anchor", is_hom_node_anchor("node77333325_off11_s561_s563"))
    check("hom node anchor is not mistaken for a het",
          not is_read_based_het("node77333325_off11_s561_s563"))
    check("snarl walk parses", parse_node_path(">62260493<62260494") == [62260493, 62260494])
    check("hom walk parses", parse_hom_node_path("node3000_node3001_off13_s10_s20") == [3000, 3001])
    check("center base is strand-symmetric for an odd span", center_base(10, 13) == 11)
    check("long anchor collapses to its centre",
          collapse_long_anchor([["r0", 0, 10, 13]]) == [["r0", 0, 11, 11]],
          collapse_long_anchor([["r0", 0, 10, 13]]))


def main():
    test_het_vs_snarl_collision_resolves()
    test_het_vs_het_is_reported()
    test_snarl_vs_snarl_drops_lower_coverage()
    test_no_collision_when_positions_differ()
    test_anchor_kinds()
    print(f"\n{PASS} passed, {FAIL} failed")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
