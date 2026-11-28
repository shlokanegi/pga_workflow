#!/usr/bin/env python3
"""Tests for the anchor-method comparison helpers.

Run: python3 test_anchor_method_comparison.py
The real-data tests are skipped (not failed) when the chr20 region dir is not reachable, so the
pure-logic tests still run anywhere.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "snarl_genotype_eval"))

from snarl_key import (canonical_key, key_from_pair, classify_snarl_id,  # noqa: E402
                       hom_flanking_snarl_ids, load_chunk_snarl_id_map,
                       load_leaf_snarl_universe)

REGION = ("/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/"
          "results_hs/hs-16/E821/chrom_level_SS_shasta2_fcad599")

n_pass = n_skip = 0


def check(cond, label):
    global n_pass
    assert cond, f"FAIL: {label}"
    n_pass += 1


def skip(label):
    global n_skip
    n_skip += 1
    print(f"  SKIP {label}")


# ---------------------------------------------------------------- canonical_key
check(canonical_key(">96336495>96336496>96336497") == "96336495-96336497",
      "walk -> boundary pair")
check(canonical_key(">96335294>96335665") == "96335294-96335665", "two-node walk")

# direction insensitivity: the whole reason the pair is sorted. vg-anchors can emit one snarl's
# alleles in opposite traversal directions; both must land in the same bucket.
check(canonical_key(">100>200") == canonical_key("<200<100") == "100-200",
      "reversed traversal gives the same key")
check(canonical_key(">96336497>96336496>96336495") == "96336495-96336497",
      "reversed walk gives the same key")

# mixed sigils inside the walk (real anchors do this, e.g. >a>b<c)
check(canonical_key(">99690740>99690742<99690752") == "99690740-99690752", "mixed sigils")

check(canonical_key(">123") is None, "single node -> None")
check(canonical_key("") is None, "empty -> None")
check(canonical_key("205#0_a0") is None, "non-walk name -> None")

# NUMERIC not lexicographic. This is the exact bug in get_anchor_stats_quick.py: as strings,
# "9" > "10", so a lexicographic sort puts these in a different order and the key does not join.
check(key_from_pair(9, 10) == "9-10", "numeric sort: 9 before 10")
check(key_from_pair(10, 9) == "9-10", "numeric sort is order independent")
check(key_from_pair("100", "99") == "99-100", "numeric sort: 99 before 100")

# ---------------------------------------------------------------- classify_snarl_id
check(classify_snarl_id("178") == ("snarl", "178"), "numeric snarl_id -> snarl anchor")
check(classify_snarl_id("583#h0") == ("hom_node", "583"), "#h -> hom node anchor")
check(classify_snarl_id("205#0") == ("rbh", "205"), "#k -> read-based het anchor")
check(classify_snarl_id("583#h12") == ("hom_node", "583"), "multi-digit hom index")
check(classify_snarl_id("weird") == ("unknown", None), "unrecognised shape flagged")

# The gotcha this package exists to avoid: in *.sizes.extended.tsv the anchor NAME for a snarl
# anchor is a bare node id, so classifying on the name finds no snarl anchors at all. The
# classifier must key off snarl_id.
check(classify_snarl_id("96336496")[0] == "snarl",
      "a bare node id in snarl_id is still a snarl anchor")
name_looks_numeric = "96336496"
check(not name_looks_numeric.startswith(">"),
      "Sentinel_node does NOT start with '>' -- name-based classification would miss it")

# ---------------------------------------------------------------- hom flanking
check(hom_flanking_snarl_ids("node96346875_off1_s583_s584") == ("583", "584"),
      "hom anchor carries its two flanking snarl ids")
check(hom_flanking_snarl_ids("node96876789_node96876790_node96876792_off12_s30518_s30519")
      == ("30518", "30519"), "multi-node hom anchor name")
check(hom_flanking_snarl_ids(">96336495>96336496") is None, "snarl anchor has no flanking ids")

# ---------------------------------------------------------------- real data
if not os.path.isdir(REGION):
    skip("real-data tests (region dir not reachable)")
else:
    sid2key = load_chunk_snarl_id_map(REGION, 87)
    check(len(sid2key) == 44689, f"chunk 87 has 44,689 snarl_ids (got {len(sid2key)})")
    check(sid2key["205"] == "96336397-96336399", "snarl 205 resolves to its known key")

    # Agreement with the existing implementation. If either drifts, this fails rather than the
    # two silently producing different keys for the same snarl.
    try:
        from evaluate_het_calls import load_chunk_snarl_keys
        wanted = set(list(sid2key)[:5000])
        ref = load_chunk_snarl_keys(REGION, "87", wanted)
        mismatched = [s for s in ref if sid2key.get(s) != ref[s]]
        check(ref and not mismatched,
              f"agrees with evaluate_het_calls.load_chunk_snarl_keys ({len(mismatched)} differ)")
    except ImportError as e:
        skip(f"cross-check against evaluate_het_calls ({e})")

    universe = load_leaf_snarl_universe(REGION, [87])
    check(len(universe) == 44689,
          f"forward_dict.csv is the full leaf-snarl set (got {len(universe)})")
    check(all(u == ["87"] for u in list(universe.values())[:100]), "chunk provenance recorded")

    uni3 = load_leaf_snarl_universe(REGION, [87, 88, 89])
    check(len(uni3) == 187689, f"chr20 leaf universe is 187,689 (got {len(uni3)})")
    check(any(len(v) > 1 for v in uni3.values()), "chunk overlap is visible, not silently merged")

print(f"\nOK: {n_pass} checks passed, {n_skip} skipped")
