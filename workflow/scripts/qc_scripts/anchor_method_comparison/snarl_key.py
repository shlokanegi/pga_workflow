#!/usr/bin/env python3
"""Canonical snarl identity, shared by every script in this package.

WHY A CANONICAL KEY
-------------------
The two anchor-generation methods being compared name their anchors differently, and vg-anchors'
own `snarl_id` restarts from 1 in every chunk, so it is not unique across chunks. Node ids, by
contrast, are graph-global. A leaf snarl is therefore identified here by its BOUNDARY NODE PAIR,
sorted NUMERICALLY, formatted "<lo>-<hi>".

The numeric sort is not cosmetic. vg-anchors can emit one snarl's alleles in opposite traversal
directions, so an unsorted "<walk[0]>-<walk[-1]>" splits one snarl into two buckets. In chunk 0
that was measured to split 3,476 of 70,689 snarls; sorting collapses 74,165 direction-keyed
buckets back to exactly 70,689, matching vg-anchors' own distinct snarl_id count.

This logic is deliberately identical to the two existing implementations in the repo:
  * snarl_genotype_eval/place_variants_in_snarls.py :: load_snarls
  * snarl_genotype_eval/evaluate_het_calls.py       :: load_chunk_snarl_keys
`test_anchor_method_comparison.py` asserts agreement with the latter on real chunk data, so the
three cannot drift apart silently.

DO NOT mix these keys with the ones from scripts/get_anchor_stats_quick.py: that sorts node ids
LEXICOGRAPHICALLY ("9" > "10") and uses a different format ("snarl<a>_<b>"). The two are
incompatible and a join across them fails quietly on roughly every pair spanning a digit count.
"""
import csv
import os
import re
import sys

# Same token regex as snarl_genotype_eval/gaf_cs_utils.py::PATH_TOKEN, restricted to the id.
NODE_TOKEN = re.compile(r"[<>](\d+)")

# vg-anchors `snarl_id` shapes. These, NOT the anchor name, are what classify an anchor:
# in *.sizes.extended.tsv the `Sentinel_node` column is a bare node id for snarl anchors, so
# classifying on the name silently yields zero snarl anchors.
RE_SNARL = re.compile(r"^\d+$")           # 178          -> snarl-based anchor
RE_HOM = re.compile(r"^(\d+)#h\d+$")      # 583#h0       -> hom node anchor
RE_RBH = re.compile(r"^(\d+)#\d+$")       # 205#0        -> read-based het anchor

# hom anchor names carry their two FLANKING snarl ids: node96346875_off1_s583_s584
RE_HOM_FLANK = re.compile(r"_s(\d+)_s(\d+)$")


def canonical_key(walk):
    """'>96336495>96336496>96336497' -> '96336495-96336497'. None if fewer than 2 nodes.

    Takes the FIRST and LAST node of the traversal (the boundary pair) and sorts them numerically.
    Interior nodes are irrelevant to snarl identity -- they are what differs between alleles of
    the same snarl.
    """
    nodes = NODE_TOKEN.findall(walk)
    if len(nodes) < 2:
        return None
    lo, hi = sorted((nodes[0], nodes[-1]), key=int)
    return f"{lo}-{hi}"


def key_from_pair(a, b):
    """Two node ids -> the same canonical form."""
    lo, hi = sorted((str(a), str(b)), key=int)
    return f"{lo}-{hi}"


def classify_snarl_id(snarl_id):
    """vg-anchors `snarl_id` -> ('snarl'|'hom_node'|'rbh'|'unknown', site_snarl_id).

    `site_snarl_id` is the numeric site the anchor belongs to, which for hom and RBH anchors is
    the prefix before the '#'. For an unknown shape the caller should count and report it rather
    than guess.
    """
    if RE_SNARL.match(snarl_id):
        return "snarl", snarl_id
    m = RE_HOM.match(snarl_id)
    if m:
        return "hom_node", m.group(1)
    m = RE_RBH.match(snarl_id)
    if m:
        return "rbh", m.group(1)
    return "unknown", None


def hom_flanking_snarl_ids(anchor_name):
    """'node96346875_off1_s583_s584' -> ('583', '584'); None if the name does not carry them.

    A hom node anchor sits BETWEEN two snarls, not at one, so it has no site of its own -- these
    are the two sites it flanks.
    """
    m = RE_HOM_FLANK.search(anchor_name)
    return (m.group(1), m.group(2)) if m else None


def load_chunk_snarl_id_map(region_dir, chunk):
    """chunk-local snarl_id -> canonical key, for EVERY snarl_id in the chunk.

    Reads <region_dir>/<chunk>/anchors/subgraph.sizes.tsv. Same file and same canonicalization as
    evaluate_het_calls.load_chunk_snarl_keys, but unfiltered -- that helper takes a `wanted_ids`
    set, and here every id is wanted.

    A snarl_id resolving to two different keys would mean the canonicalization is unsound, so it
    raises rather than silently keeping the first.
    """
    path = os.path.join(region_dir, str(chunk), "anchors", "subgraph.sizes.tsv")
    out = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(header)}
        c_sn, c_path = idx.get("snarl_id", 1), idx.get("Anchor_path", 4)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= c_path:
                continue
            key = canonical_key(f[c_path])
            if key is None:
                continue
            prev = out.get(f[c_sn])
            if prev is None:
                out[f[c_sn]] = key
            elif prev != key:
                raise ValueError(
                    f"{path}: snarl_id {f[c_sn]} maps to both {prev!r} and {key!r}. The boundary "
                    f"pair is assumed to identify a snarl; this input violates that.")
    return out


def load_leaf_snarl_universe(region_dir, chunks):
    """-> {canonical key: sorted list of chunks that contain it}.

    <chunk>/anchors/subgraph.forward_dict.csv is the graph's COMPLETE leaf-snarl decomposition --
    every leaf snarl, whether or not any anchor was built on it. Its row count equals the
    `leaf_snarl_count` the chunk-points file records for that chunk.

    This is the denominator the comparison needs: without it, a site one method reports and the
    other does not is ambiguous between "the other method saw this snarl and declined to anchor
    it" and "the other method never had this snarl in its decomposition at all".

    Format is `start_node,end_node,[interior, nodes, ...]` -- the interior list contains commas,
    so only the first two fields may be taken.
    """
    universe = {}
    for chunk in chunks:
        path = os.path.join(region_dir, str(chunk), "anchors", "subgraph.forward_dict.csv")
        with open(path) as fh:
            for row in csv.reader(fh):
                if len(row) < 2:
                    continue
                try:
                    key = key_from_pair(row[0].strip(), row[1].strip())
                except ValueError:
                    continue
                universe.setdefault(key, []).append(str(chunk))
    return universe


def die(msg):
    sys.exit(f"ERROR: {msg}")
