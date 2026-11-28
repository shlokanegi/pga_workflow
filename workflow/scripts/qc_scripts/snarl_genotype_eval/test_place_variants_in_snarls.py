#!/usr/bin/env python3
"""Tests for allele classification in place_variants_in_snarls.find_snarls_in_path.

Covers the reverse-walk equivalence fix: alleles in sizes.tsv are node-id tuples with no per-node
orientation, so an observed sub-walk should classify against a known allele in FORWARD or REVERSE
node order rather than being reported as novel (allele_idx = -1).

Also covers the split-bucket fix: vg-anchors can emit one snarl's alleles in OPPOSITE traversal
directions, so keying a snarl by its stored "<walk[0]>-<walk[-1]>" order split one physical snarl
into two buckets with disjoint allele sets (3,476 of 70,689 snarls in chunk 0). Keys are now the
numerically sorted boundary pair, and because the canonical boundary no longer indicates which end
a path enters from, find_snarls_in_path brackets against BOTH role assignments.

Run: python3 test_place_variants_in_snarls.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from place_variants_in_snarls import _allele_idx, find_snarls_in_path   # noqa: E402

PASS = FAIL = 0


def check(label, cond, got=None):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  ok   {label}")
    else:
        FAIL += 1
        print(f"  FAIL {label}" + (f"  {got!r}" if got is not None else ""))


def make_snarl(boundary, allele_walks):
    """Mimic what load_snarls builds for one snarl key."""
    s = {"boundary": boundary, "alleles": {}, "interior_nodes": set()}
    for w in allele_walks:
        s["alleles"][tuple(w)] = len(s["alleles"])
        for interior in w[1:-1]:
            s["interior_nodes"].add(interior)
    return s


def path(*node_ids):
    """A GAF path node list as PATH_TOKEN.findall returns it: [(orient, node_id), ...]."""
    return [(">", n) for n in node_ids]


# The worked example from the change spec: snarl 1-4, two alleles.
SNARL_ID = "1-4"
SNARLS = {SNARL_ID: make_snarl(("1", "4"), [["1", "2", "4"], ["1", "3", "4"]])}
INTERIOR2SNARL = {"2": {SNARL_ID}, "3": {SNARL_ID}}


# ------------------------------------------------------------------ 1. forward match
def test_forward_walk_matches():
    print("\n[1] a forward walk matches its known allele")
    out = find_snarls_in_path(path("1", "2", "4"), SNARLS, INTERIOR2SNARL)
    check("one snarl reported", len(out) == 1, out)
    snarl_id, j, k, sub, allele_idx = out[0]
    check("allele 0 identified", allele_idx == 0, allele_idx)
    check("observed sub-walk preserved", sub == ("1", "2", "4"), sub)
    check("boundary indices bracket the walk", (j, k) == (0, 2), (j, k))

    out = find_snarls_in_path(path("1", "3", "4"), SNARLS, INTERIOR2SNARL)
    check("the other allele identified as 1", out[0][4] == 1, out[0][4])


# ------------------------------------------------------------------ 2. reverse tuple match
def test_reverse_tuple_matches():
    print("\n[2] _allele_idx matches a reversed node-id tuple to the same allele")
    s = SNARLS[SNARL_ID]
    check("forward (1,3,4) -> 1", _allele_idx(s, ("1", "3", "4")) == 1)
    check("reverse (4,3,1) -> 1", _allele_idx(s, ("4", "3", "1")) == 1,
          _allele_idx(s, ("4", "3", "1")))
    check("reverse (4,2,1) -> 0", _allele_idx(s, ("4", "2", "1")) == 0,
          _allele_idx(s, ("4", "2", "1")))


# ------------------------------------------------------------------ 3. genuinely novel
def test_unknown_interior_is_novel():
    print("\n[3] an unknown interior node is still novel (-1)")
    s = SNARLS[SNARL_ID]
    check("(1,9,4) is novel", _allele_idx(s, ("1", "9", "4")) == -1,
          _allele_idx(s, ("1", "9", "4")))
    # and through the full path scan, using a snarl that knows node 9 as an interior
    snarls = {SNARL_ID: make_snarl(("1", "4"), [["1", "2", "4"]])}
    i2s = {"2": {SNARL_ID}, "9": {SNARL_ID}}
    out = find_snarls_in_path(path("1", "9", "4"), snarls, i2s)
    check("novel walk reported with allele_idx -1", out and out[0][4] == -1, out)


# ------------------------------------------------------------------ 4. reverse must not alias
def test_reverse_does_not_alias_other_allele():
    print("\n[4] the reverse of one allele never matches a DIFFERENT allele")
    s = SNARLS[SNARL_ID]
    check("reverse of allele 1 is not classified as allele 0",
          _allele_idx(s, ("4", "3", "1")) == 1, _allele_idx(s, ("4", "3", "1")))
    check("reverse of allele 0 is not classified as allele 1",
          _allele_idx(s, ("4", "2", "1")) == 0, _allele_idx(s, ("4", "2", "1")))


# ------------------------------------------------------------------ 5. palindromic walk
def test_palindromic_walk():
    print("\n[5] a palindromic walk (sub == reversed sub) resolves to itself, once")
    s = make_snarl(("1", "1"), [["1", "5", "1"]])
    check("palindrome matches allele 0 by the forward lookup",
          _allele_idx(s, ("1", "5", "1")) == 0, _allele_idx(s, ("1", "5", "1")))
    # a non-matching palindrome is still novel
    check("a different palindrome is novel", _allele_idx(s, ("1", "6", "1")) == -1,
          _allele_idx(s, ("1", "6", "1")))


# ------------------------------------------------------------------ 6. reverse traversal works
def test_reverse_traversal_is_bracketed_and_matched():
    print("\n[6] a reverse traversal is bracketed (symmetric roles) and classified, not skipped")
    # Path visits the snarl backwards: 4 -> 3 -> 1. The canonical boundary is ('1','4'), so the
    # bracketing must try BOTH (bstart,bend) role assignments to find it.
    out = find_snarls_in_path(path("4", "3", "1"), SNARLS, INTERIOR2SNARL)
    check("reverse traversal is reported", len(out) == 1, out)
    if out:
        snarl_id, j, k, sub, allele_idx = out[0]
        check("observed (reverse) sub-walk preserved verbatim", sub == ("4", "3", "1"), sub)
        check("classified to the same allele as its forward form", allele_idx == 1, allele_idx)
        check("boundary indices bracket the observed walk", (j, k) == (0, 2), (j, k))


# ------------------------------------------------------------------ 6b. the split-bucket bug
def test_opposite_direction_alleles_share_one_bucket():
    print("\n[6b] alleles stored in OPPOSITE directions merge into ONE canonical snarl (ex. 62005)")
    import tempfile, os as _os
    from place_variants_in_snarls import load_snarls
    # Real chunk-0 rows for snarl 62005: two ascending alleles + one descending.
    rows = [
        "Sentinel_node\tsnarl_id\tAnchor_length\tAnchor_pos_in_ref_path\tAnchor_path\tbandage\tpaths",
        "94217429\t62005\t4\t0\t>94217428>94217429>94217432>94217433\tx\ty",
        "94217429\t62005\t4\t0\t>94217428>94217429>94217430>94217433\tx\ty",
        "94217431\t62005\t4\t0\t<94217433<94217432>94217431<94217428\tx\ty",
    ]
    fd, tmp = tempfile.mkstemp(suffix=".sizes.tsv")
    with _os.fdopen(fd, "w") as fh:
        fh.write("\n".join(rows) + "\n")
    try:
        snarls, i2s = load_snarls([tmp])
    finally:
        _os.unlink(tmp)

    check("one canonical bucket, not two", len(snarls) == 1, sorted(snarls))
    key = "94217428-94217433"
    check("keyed by the numerically sorted boundary pair", key in snarls, sorted(snarls))
    if key in snarls:
        s = snarls[key]
        check("all three alleles land in it", len(s["alleles"]) == 3, len(s["alleles"]))
        asc = ("94217428", "94217429", "94217432", "94217433")
        desc = ("94217433", "94217432", "94217431", "94217428")
        check("ascending allele classifies", _allele_idx(s, asc) >= 0, _allele_idx(s, asc))
        check("descending allele classifies (not novel)", _allele_idx(s, desc) >= 0,
              _allele_idx(s, desc))
        check("they are DIFFERENT alleles (a real het, not two 'allele 0's)",
              _allele_idx(s, asc) != _allele_idx(s, desc),
              (_allele_idx(s, asc), _allele_idx(s, desc)))

        # and end-to-end through the path scan, in both traversal directions
        out_f = find_snarls_in_path(path(*asc), snarls, i2s)
        out_r = find_snarls_in_path(path(*desc), snarls, i2s)
        check("ascending path reports the snarl", len(out_f) == 1, out_f)
        check("descending path reports the SAME snarl key", len(out_r) == 1 and out_r[0][0] == key,
              out_r)
        if out_f and out_r:
            check("and resolves them to different allele indices",
                  out_f[0][4] != out_r[0][4] and out_f[0][4] >= 0 and out_r[0][4] >= 0,
                  (out_f[0][4], out_r[0][4]))


# ------------------------------------------------------------------ 7. no regression
def test_multi_allele_and_no_false_positive():
    print("\n[7] multi-allele snarl: each allele keeps its own index, no cross-talk")
    s = make_snarl(("1", "4"), [["1", "2", "4"], ["1", "3", "4"], ["1", "4"]])
    check("allele 0", _allele_idx(s, ("1", "2", "4")) == 0)
    check("allele 1", _allele_idx(s, ("1", "3", "4")) == 1)
    check("allele 2 (skip/empty allele)", _allele_idx(s, ("1", "4")) == 2)
    check("reverse of the skip allele also resolves to 2", _allele_idx(s, ("4", "1")) == 2,
          _allele_idx(s, ("4", "1")))


def main():
    test_forward_walk_matches()
    test_reverse_tuple_matches()
    test_unknown_interior_is_novel()
    test_reverse_does_not_alias_other_allele()
    test_palindromic_walk()
    test_reverse_traversal_is_bracketed_and_matched()
    test_opposite_direction_alleles_share_one_bucket()
    test_multi_allele_and_no_false_positive()
    print(f"\n{PASS} passed, {FAIL} failed")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
