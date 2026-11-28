#!/usr/bin/env python3
"""Tests for the vg-call RBH adapter.  Run:  python3 test_vgcall_rbh.py

Plain asserts, no pytest (not installed here). The MSA-driven cases borrow the technique from
vg_anchors/assembler/test_sv_indel_0bp.py: monkeypatch `_run_abpoa_msa` to return a hand-built
alignment, so the whole candidate-building path is exercised deterministically with no abPOA.

The case that matters most is test_journey_order_is_strand_independent: it is the executable form
of the one place vg-call semantics differ from vg-anchors (see find_adjacency.__doc__), and the
failure it guards against is silent -- a worse adjacency graph, not a crash.
"""

import json
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import rbh_engine                                          # noqa: E402
from binomial_reliability import binomial_sf, compute_reliability   # noqa: E402
from cost_model import balance_pairs, estimate_cost_ms, median_gap_for_pair  # noqa: E402
from find_adjacency import find_adjacent_snarl_pairs_vgcall          # noqa: E402
from vgcall_adapter import load_vgcall_anchors, parse_anchor_name    # noqa: E402

PASS = []


def check(name, fn):
    try:
        fn()
        PASS.append((name, None))
        print(f"  ok   {name}")
    except AssertionError as e:
        PASS.append((name, str(e) or "assertion failed"))
        print(f"  FAIL {name}: {e}")
    except Exception as e:  # noqa: BLE001
        PASS.append((name, f"{type(e).__name__}: {e}"))
        print(f"  FAIL {name}: {type(e).__name__}: {e}")


# ---------------------------------------------------------------------------- name parsing ----
def test_parse_anchor_name():
    assert parse_anchor_name(">96335358>96335360@s0@n96335360") == \
        (">96335358>96335360", 0, 96335360)
    assert parse_anchor_name("<12>34@s1@n34") == ("<12>34", 1, 34)
    for bad in ("nosuffix", ">1>2@s0", ">1>2@x0@n2"):
        try:
            parse_anchor_name(bad)
            raise AssertionError(f"should have rejected {bad!r}")
        except ValueError:
            pass


def test_rbh_names_do_not_collide_with_vgcall():
    """RBH names must be distinguishable from vg-call names by the same parser."""
    rbh = ">96335358>96335360@rbh0@a0"
    try:
        parse_anchor_name(rbh)
        raise AssertionError("vg-call parser accepted an RBH name; the two namespaces collide")
    except ValueError:
        pass


# ------------------------------------------------------------------- adapter: spans/journeys ----
def _write_fixture(tmpdir, records):
    jsonl = os.path.join(tmpdir, "a.jsonl")
    meta = os.path.join(tmpdir, "a.meta.json")
    with open(jsonl, "w") as fh:
        json.dump(records, fh, separators=(",", ":"))
    with open(meta, "w") as fh:
        json.dump({"coordinate_frame": "anchor_oriented"}, fh)
    return jsonl, meta


def test_two_pins_collapse_to_span():
    with tempfile.TemporaryDirectory() as td:
        recs = [
            [">10>20@s0@n10", [["r1", 0, 100, 100]]],
            [">10>20@s0@n20", [["r1", 0, 140, 140]]],
        ]
        jsonl, meta = _write_fixture(td, recs)
        idx = load_vgcall_anchors(jsonl, meta, log=lambda *_: None)
        span_anchor = idx["snarl_anchors"][0][0]
        assert span_anchor.bp_matched_reads == [["r1", 0, 100, 140]], span_anchor.bp_matched_reads
        # right pin contributed separately so its position stays occupied (half-open span)
        assert idx["snarl_anchors"][0][1].bp_matched_reads == [["r1", 0, 140, 140]]


def test_single_pin_degenerates():
    with tempfile.TemporaryDirectory() as td:
        recs = [[">10>20@s0@n10", [["r1", 0, 100, 100]]]]
        jsonl, meta = _write_fixture(td, recs)
        idx = load_vgcall_anchors(jsonl, meta, log=lambda *_: None)
        assert idx["snarl_anchors"][0][0].bp_matched_reads == [["r1", 0, 100, 100]]
        assert len(idx["snarl_anchors"][0]) == 1, "no right-pin anchor when lo == hi"


def test_rejects_wrong_coordinate_frame():
    with tempfile.TemporaryDirectory() as td:
        jsonl = os.path.join(td, "a.jsonl")
        meta = os.path.join(td, "a.meta.json")
        with open(jsonl, "w") as fh:
            json.dump([], fh)
        with open(meta, "w") as fh:
            json.dump({"coordinate_frame": "as_sequenced"}, fh)
        try:
            load_vgcall_anchors(jsonl, meta, log=lambda *_: None)
            raise AssertionError("accepted as_sequenced; would reflect strand-1 offsets twice")
        except SystemExit:
            pass


def test_journey_order_is_strand_independent():
    """THE load-bearing test (see find_adjacency.__doc__).

    In vg-call's anchor_oriented frame, offsets increase with genomic position for BOTH strands.
    So a strand-1 read crossing the same snarls in the same genomic order must produce the SAME
    journey as a strand-0 read -- which is why the engine's strand swap must not be reapplied.
    """
    with tempfile.TemporaryDirectory() as td:
        recs = [
            [">10>20@s0@n10", [["fwd", 0, 100, 100], ["rev", 1, 300, 300]]],
            [">10>20@s0@n20", [["fwd", 0, 140, 140], ["rev", 1, 340, 340]]],
            [">30>40@s0@n30", [["fwd", 0, 200, 200], ["rev", 1, 400, 400]]],
            [">30>40@s0@n40", [["fwd", 0, 240, 240], ["rev", 1, 440, 440]]],
        ]
        jsonl, meta = _write_fixture(td, recs)
        idx = load_vgcall_anchors(jsonl, meta, log=lambda *_: None)
        assert idx["journeys"]["fwd"] == idx["journeys"]["rev"], (
            f'strand-0 journey {idx["journeys"]["fwd"]} != strand-1 {idx["journeys"]["rev"]}; '
            f"the oriented frame should already be genomic for both strands")


# ------------------------------------------------------------------------------- adjacency ----
def test_adjacency_majority_vote():
    journeys = {f"r{i}": [0, 1, 2] for i in range(5)}
    journeys["odd"] = [0, 7, 2]           # a minority path 0->7->2
    pairs, support = find_adjacent_snarl_pairs_vgcall(journeys, min_pair_reads=2,
                                                      log=lambda *_: None)
    assert (0, 1) in pairs and (1, 2) in pairs, pairs
    assert (0, 7) not in pairs, "single-read adjacency should fail min_pair_reads=2"


def test_adjacency_min_pair_reads():
    journeys = {"r1": [0, 1]}
    assert find_adjacent_snarl_pairs_vgcall(journeys, 2, log=lambda *_: None)[0] == []
    assert find_adjacent_snarl_pairs_vgcall(journeys, 1, log=lambda *_: None)[0] == [(0, 1)]


# ------------------------------------------------------------------------------ cost model ----
def test_cost_model_monotonic_and_balanced():
    assert estimate_cost_ms(75) < estimate_cost_ms(400) < estimate_cost_ms(9000)
    assert estimate_cost_ms(9000) / estimate_cost_ms(75) > 100, "should capture the superlinearity"

    snarl_reads = {}
    pairs = []
    # one very expensive pair among many cheap ones
    for i in range(0, 40, 2):
        lo = i * 1000
        gap = 8000 if i == 0 else 50
        snarl_reads[i] = {f"r{j}": (0, lo, lo + 10) for j in range(10)}
        snarl_reads[i + 1] = {f"r{j}": (0, lo + 10 + gap, lo + 20 + gap) for j in range(10)}
        pairs.append((i, i + 1))
    gap0, n0 = median_gap_for_pair(pairs[0], snarl_reads)
    assert gap0 == 8000 and n0 == 10, (gap0, n0)
    out, diag = balance_pairs(pairs, snarl_reads, threads=4, log=lambda *_: None)
    assert sorted(out) == sorted(pairs), "permutation must not add or drop pairs"
    assert out[0] == pairs[0], "most expensive pair should be dealt first"


# -------------------------------------------------------------------------------- binomial ----
def test_binomial_exact():
    # P(X>=k) for Binomial(n, 0.5), verified by hand / against scipy's documented values.
    assert abs(binomial_sf(10, 10) - 1 / 1024) < 1e-15
    assert abs(binomial_sf(10, 9) - 11 / 1024) < 1e-15
    assert abs(binomial_sf(1, 1) - 0.5) < 1e-15
    assert abs(binomial_sf(20, 10) - 0.5880985) < 1e-6
    assert binomial_sf(10, 0) == 1.0
    assert binomial_sf(10, 11) == 0.0
    # matches the vg-anchors row `565 696 9 6 0.25390625` from a real binomial_pairs.tsv
    assert abs(binomial_sf(9, 6) - 0.25390625) < 1e-15


def test_reliability_separates_linked_from_random():
    # two perfectly co-phased het sites -> reliable; one site split at random -> not.
    linked_a = {f"r{i}": (0 if i < 10 else 1) for i in range(20)}
    linked_b = {f"r{i}": (0 if i < 10 else 1) for i in range(20)}
    random_c = {f"r{i}": (i % 2) for i in range(20)}
    rel = compute_reliability({"A": linked_a, "B": linked_b, "C": random_c},
                              pvalue_threshold=0.05, log=lambda *_: None)
    assert rel["A"]["is_reliable"], rel["A"]
    assert rel["B"]["is_reliable"], rel["B"]
    assert not rel["C"]["is_reliable"], rel["C"]


# ------------------------------------------------------ engine integration with a stubbed MSA ----
def test_engine_calls_snp_from_stub_msa():
    """Drive the borrowed engine end-to-end with a hand-built MSA (no abPOA)."""
    hg = rbh_engine.het_generator
    from vgcall_adapter import DuckAnchor

    names = [f"r{i}" for i in range(10)]
    # gap sequence per read: identical except a clean 5/5 split at one column
    rows = {n: ("ACGT" + ("A" if i < 5 else "C") + "TGCA") for i, n in enumerate(names)}
    seqs = {n: "N" * 40 + rows[n] + "N" * 40 for n in names}

    snarl_reads_anchors = {
        0: [DuckAnchor([[n, 0, 30, 40] for n in names])],
        1: [DuckAnchor([[n, 0, 49, 60] for n in names])],
    }
    params = dict(abpoa_bin="unused", tmp_dir=tempfile.gettempdir(), min_reads=4, min_gap=3,
                  min_allele_frac=0.3, min_allele_reads=3, max_other_frac=0.1,
                  min_anchor_reads=2, call_indels=True, max_interval_bp=10000,
                  sv_indel_min_bp=30, threads=1)

    orig = hg._run_abpoa_msa
    hg._run_abpoa_msa = lambda abpoa_bin, named_seqs, tmp_fa: {n: s for n, s in named_seqs}
    try:
        sites = hg.find_read_based_hets([(0, 1)], snarl_reads_anchors, seqs, params,
                                        log=lambda *_: None)
    finally:
        hg._run_abpoa_msa = orig

    assert len(sites) == 1, f"expected one SNP site, got {sites}"
    s = sites[0]
    assert s["variant_type"] == "SNP", s
    a0, a1 = s["alleles"]
    assert len(a0) == 5 and len(a1) == 5, (len(a0), len(a1))
    assert s["seqs"][0] != s["seqs"][1]


def test_engine_respects_existing_anchor_overlap():
    """An RBH anchor must never be minted on top of an existing anchor position.

    This is the shasta2 'Invalid Journey ... two anchors at the same position' crash. Here the
    flanking snarls are placed so the only het column sits inside an existing anchor span.
    """
    hg = rbh_engine.het_generator
    from vgcall_adapter import DuckAnchor

    names = [f"r{i}" for i in range(10)]
    rows = {n: ("ACGT" + ("A" if i < 5 else "C") + "TGCA") for i, n in enumerate(names)}
    seqs = {n: "N" * 40 + rows[n] + "N" * 40 for n in names}
    # a third "snarl" whose anchor covers the whole gap -> every candidate overlaps it
    anchors = {
        0: [DuckAnchor([[n, 0, 30, 40] for n in names])],
        1: [DuckAnchor([[n, 0, 49, 60] for n in names])],
        2: [DuckAnchor([[n, 0, 40, 49] for n in names])],
    }
    params = dict(abpoa_bin="unused", tmp_dir=tempfile.gettempdir(), min_reads=4, min_gap=3,
                  min_allele_frac=0.3, min_allele_reads=3, max_other_frac=0.1,
                  min_anchor_reads=2, call_indels=True, max_interval_bp=10000,
                  sv_indel_min_bp=30, threads=1)
    orig = hg._run_abpoa_msa
    hg._run_abpoa_msa = lambda abpoa_bin, named_seqs, tmp_fa: {n: s for n, s in named_seqs}
    try:
        sites = hg.find_read_based_hets([(0, 1)], anchors, seqs, params, log=lambda *_: None)
    finally:
        hg._run_abpoa_msa = orig
    assert sites == [], f"expected the blocking anchor to suppress the site, got {sites}"


def test_output_drops_rbh_entry_on_other_strands_pin():
    """An RBH read entry that shasta2 would put on a pin of the read's OTHER strand is dropped.

    shasta2 places an entry by its start and mirrors it to L - start on the other strand. Read rA
    (100 bp) has a vg-call pin at 60 on strand 0 and an RBH entry starting at 40 on strand 1:
    100 - 40 = 60, so shasta2 aborts with "Invalid Journey" (run10 chr1 and chr10). The engine's
    per-(read, strand) overlap check cannot see this, so the output stage must drop the entry.
    """
    import argparse
    import find_rbh_from_vgcall as frv

    with tempfile.TemporaryDirectory() as d:
        reads = os.path.join(d, "reads.fasta")
        with open(reads + ".fai", "w") as fh:
            for r in ("rA", "rB", "rC", "rD", "rE", "rF", "rG"):
                fh.write(f"{r}\t100\t0\t100\t101\n")
        vg = [[">10>20@s0@n10", [["rA", 0, 60, 60], ["rB", 0, 10, 10]]],
              [">20>30@s0@n20", [["rA", 0, 70, 70], ["rG", 1, 25, 25]]]]
        with open(os.path.join(d, "in.jsonl"), "w") as fh:
            json.dump(vg, fh)
        with open(os.path.join(d, "in.anchor_meta.tsv"), "w") as fh:
            fh.write("\t".join(frv.BASE_COLS) + "\n")
            for name, n in ((">10>20@s0@n10", "10"), (">20>30@s0@n20", "20")):
                fh.write("\t".join([name, n, name.split("@")[0], "0", "0", "1", "1", "30", "2"])
                         + "\n")
        a = argparse.Namespace(
            anchors_jsonl=os.path.join(d, "in.jsonl"), anchor_meta=os.path.join(d, "in.anchor_meta.tsv"),
            reads_fasta=reads, out_prefix=os.path.join(d, "out"), min_anchor_reads=2,
            run_binomial_reliability_checking=False, binomial_pvalue_threshold=0.05,
            drop_unreliable=False, merge_shards=0, min_pair_reads=2, shard=None)
        idx = {"snarl_names": [">10>20", ">20>30"], "snarl_index": {">10>20": 0, ">20>30": 1},
               "read_allele": {}}
        sites = [
            # allele 0: rA's entry mirrors onto the pin at 60 -> dropped, rC and rD stay.
            # allele 1: rG's entry (strand 0, 75) lands on its own strand-1 pin (100 - 25) -> the
            #           allele falls to one read and is dropped.
            {"s1": 0, "s2": 1, "variant_type": "SNP", "seqs": ["A", "C"],
             "alleles": [[["rA", 1, 40, 43], ["rC", 1, 5, 8], ["rD", 1, 7, 10]],
                         [["rG", 0, 75, 78], ["rE", 0, 20, 23]]]},
            # untouched: rF's entries are clear of every anchor
            {"s1": 1, "s2": 0, "variant_type": "SNP", "seqs": ["G", "T"],
             "alleles": [[["rF", 0, 30, 31], ["rB", 0, 50, 51]], [["rE", 0, 80, 81], ["rC", 0, 90, 91]]]},
        ]
        frv.log = lambda *_: None
        frv.write_outputs(a, idx, sites, {}, {}, {}, 0.0)
        with open(os.path.join(d, "out.jsonl")) as fh:
            out = {rec[0]: rec[1] for rec in json.load(fh)}
        with open(os.path.join(d, "out.anchor_meta.tsv")) as fh:
            meta = {f[0]: f for f in (line.rstrip("\n").split("\t") for line in fh)}

    assert out[">10>20@s0@n10"] == vg[0][1] and out[">20>30@s0@n20"] == vg[1][1], "vg-call changed"
    a0 = [n for n in out if n.endswith("@a0") and n.startswith(">10>20@rbh")]
    assert a0, out.keys()
    assert out[a0[0]] == [["rC", 1, 5, 8], ["rD", 1, 7, 10]], out[a0[0]]
    assert meta[a0[0]][8] == "2", meta[a0[0]]
    assert not [n for n in out if n.startswith(">10>20@rbh0@a1")], "short allele kept"
    second = [n for n in out if n.startswith(">10>20@rbh1")]
    assert len(second) == 2 and all(len(out[n]) == 2 for n in second), second


def test_reliability_handles_mixed_id_namespaces():
    """vg-call sites are int surrogates, RBH sites are strings; the linkage test sees both.

    A bare sort over that mixture raises TypeError. This is a regression test: it is exactly how
    --run-binomial-reliability-checking first failed on real data.
    """
    sites = {
        3: {f"r{i}": (0 if i < 8 else 1) for i in range(16)},
        ">10>20@rbh0": {f"r{i}": (0 if i < 8 else 1) for i in range(16)},
        7: {f"r{i}": (i % 2) for i in range(16)},
    }
    rel = compute_reliability(sites, pvalue_threshold=0.05, log=lambda *_: None)
    assert set(rel) == set(sites)
    assert rel[3]["is_reliable"] and rel[">10>20@rbh0"]["is_reliable"]


def main():
    print("vgcall_rbh tests")
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            check(name[5:], fn)
    failed = [(n, e) for n, e in PASS if e]
    print(f"\n{len(PASS) - len(failed)}/{len(PASS)} passed")
    if failed:
        for n, e in failed:
            print(f"  FAILED {n}: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
