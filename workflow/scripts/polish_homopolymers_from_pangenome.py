#!/usr/bin/env python3
"""
Correct homopolymer run lengths in a shasta2 assembly using the pangenome haplotypes as truth.

Why this is possible here
-------------------------
Polishing a homopolymer needs two things: an accurate template, and certainty about WHERE in that
template the contig window sits. The HPRC haplotypes are T2T-quality, so the template is accurate.
The second part is normally the hard bit, and vg_anchors anchors solve it exactly: an anchor is a
specific node walk in the graph, so two consecutive anchors on a contig delimit a KNOWN graph
interval, and every haplotype that crosses both anchors supplies an error-free sequence for it.

Strategy
--------
For each pair of consecutive anchors on a contig:

  1. Take the assembled sequence between them (AssemblyDetails-Final-NoSequence.csv gives the
     contig interval directly).
  2. Skip unless it holds a homopolymer run >= --min-hp-run. Most intervals exit here, cheaply.
  3. Take the haplotypes that carry BOTH anchors, and extract each one's sequence for the same
     interval by walking its GFA W line.
  4. Establish the run correspondence by HOMOPOLYMER COMPRESSION, not alignment. Run-length encode
     the contig interval and each haplotype allele; if their base sequences agree once the counts
     are discarded, the runs are in exact 1:1 correspondence and lengths transfer with no alignment
     and no ambiguity. If the bases disagree there is a real sequence difference (SNP/indel) and
     that haplotype is skipped. This one rule is what keeps every edit a pure LENGTH change.

     Orientation is decided by WALK TOPOLOGY, not by this check: we locate the anchor's node walk
     inside the haplotype's walk and read off the direction it appears in. The hpc check is only a
     secondary consistency test, because it provably cannot catch every flip -- an hpc spelling
     that is its own reverse complement (the shortest is "ACGT") passes it in either orientation.
     See test_polish_homopolymers.py, test 2.
  5. Vote per run. Correct the contig to the modal haplotype length only when the panel is deep
     enough, agrees strongly, and the contig's own length is absent from the panel.

What is deliberately NOT corrected
----------------------------------
  * A split panel vote. That is the signature of a genuinely polymorphic homopolymer -- including a
    real heterozygous one, where forcing both sibling contigs to one consensus would destroy true
    variation. Those are reported as `flagged_polymorphic` and left alone.
  * A run touching either end of the interval, which may be truncated by the interval boundary (an
    anchor can sit inside a homopolymer). Correcting a partial run would be wrong.
  * Anything where fewer than --min-haps haplotypes pass the correspondence check.

STR (short tandem repeat) copy-number polishing is available via `--edits str,hp`, but is OFF by
default. It uses the SAME panel-as-truth rule as the homopolymer pass, with stricter thresholds,
because that rule is a WEAKER assumption for STRs: copy number mutates far faster than a
homopolymer miscall, so a real sample allele can easily be absent from a thin local panel (median
~9-16 haplotypes per locus on this graph). The fully safe design -- panel as a PRIOR with the
sample's own READS arbitrating -- needs read-level input this tool does not ingest.

PASS ORDER MATTERS: run `--edits str,hp`, not `hp,str`.
  The homopolymer pass places a window by matching the WHOLE window's homopolymer-compressed key
  against the panel's. An STR copy-count difference ANYWHERE in that window changes the key, so hp
  gets `no_placement` and silently corrects nothing -- including homopolymers far from the STR.
  Correcting the STR first repairs the key and lets hp place. Verified end-to-end: on a window
  holding both an under-called poly-A and an under-called CAG repeat, `str,hp` recovers both while
  `hp,str` recovers only the STR.

CLI
---
  polish_homopolymers_from_pangenome.py --chunk-dir <chunk> --shasta-subdir <name> \
      --out-fasta polished.fasta --report edits.tsv [--dry-run]
"""

import argparse
import bisect
import collections
import csv
import multiprocessing
import os
import re
import sys
from array import array

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq):
    return seq.translate(_COMP)[::-1]


# ------------------------------------------------------------------------------------------ #
# Pure sequence logic (the correctness core; unit-tested by test_polish_homopolymers.py)
# ------------------------------------------------------------------------------------------ #
def rle(seq):
    """'AACCCGT' -> [('A',2), ('C',3), ('G',1), ('T',1)]

    A plain Python loop on purpose: a regex scan (r"(.)\1*") was measured ~1.7x SLOWER here,
    because DNA is mostly length-1 runs so per-match overhead dominates.
    """
    out = []
    for base in seq:
        if out and out[-1][0] == base:
            out[-1][1] += 1
        else:
            out.append([base, 1])
    return [(b, c) for b, c in out]


def hpc_key(runs):
    """The homopolymer-compressed spelling: run bases with the counts discarded.

    Two sequences sharing an hpc_key differ ONLY in run lengths, so their runs are in exact
    positional correspondence. This is what lets lengths be transferred without alignment.
    """
    return "".join(b for b, _c in runs)


def max_run(seq):
    return max((c for _b, c in rle(seq)), default=0)


def hpc_locate(contig_runs, span_runs):
    """Run-index offsets where the contig's hpc spelling occurs inside the span's.

    This is how the contig interval is placed against the graph WITHOUT needing to know shasta2's
    coordinate convention. An anchor's full node walk is far longer than the anchor core shasta2
    positions (whole boundary nodes, up to ~1kb), so "the graph interval between the two node
    walks" overshoots the assembled slice by hundreds of bp and by a variable amount. Instead we
    take a generous, correctly-oriented graph window and find where the slice sits in it.

    Legitimate because the two differ only in run lengths under a homopolymer-error model, so their
    hpc spellings must coincide exactly. The caller REQUIRES a unique offset: a repeat that places
    ambiguously (common in hpc space for (GA)n-style sequence) is precisely where we must not be
    rewriting lengths, so ambiguity is a reason to skip, not to guess.
    """
    needle, hay = hpc_key(contig_runs), hpc_key(span_runs)
    if not needle or len(needle) > len(hay):
        return []
    out, start = [], 0
    while True:
        i = hay.find(needle, start)
        if i < 0:
            return out
        out.append(i)
        start = i + 1


# ------------------------------------------------------------------------------------------ #
# Compact graph representation.
#
# Profiling (cProfile, 6000 steps) put 82% of the runtime in rle() + hpc_key() over the graph span,
# recomputed per interval PER HAPLOTYPE, and 1.04 GB of the 3 GB RSS in haplotype walks held as
# Python tuple lists. Both are fixed here without changing a single decision the tool makes:
#
#   * walks become signed int arrays  (+id forward, -id reverse): 8x smaller, C-level compares
#   * node sequences become per-node RLE slices, so a span's HPC spelling is assembled with
#     bytes.join / array.extend (C level) instead of ~1300 per-base Python iterations
#
# NOTE the win is NOT that there are fewer runs than bases -- random DNA is ~0.75 runs/base. It is
# that the per-base work happens ONCE per node globally instead of once per traversal, and what
# remains per span is ~15 boundary checks around C-level concatenation.
# ------------------------------------------------------------------------------------------ #
_WALK_RE = re.compile(r"([><])(\d+)")
_COMP_BYTES = bytes.maketrans(b"ACGTN", b"TGCAN")


def parse_walk_signed(spec):
    """'>1<2' -> array('q', [1, -2]). Sign carries orientation.

    Regex-scanned: measured 1.7x faster than the per-character loop on a real 7.6MB W line, and it
    builds the array directly instead of materialising 850k tuples.
    """
    out = array("q")
    for sign, num in _WALK_RE.findall(spec):
        n = int(num)
        if n == 0:
            # 0 cannot carry a sign, so it would silently lose its orientation. vg node ids start
            # at 1; fail loudly rather than mis-orient.
            raise ValueError("node id 0 cannot be sign-encoded")
        out.append(n if sign == ">" else -n)
    return out


def to_signed(walk):
    """[(id, is_forward), ...] -> array('q') of signed ids."""
    return array("q", [n if f else -n for n, f in walk])


def flip_signed(arr):
    """The same walk traversed from the other end."""
    return array("q", [-x for x in reversed(arr)])


class NodeRunStore:
    """Per-node run-length encoding, held in three flat buffers.

    For each node: a slice of `bases` (its homopolymer-compressed spelling, one byte per run) and
    the parallel slice of `lens`. `runs()` returns those slices, reverse-complemented on demand --
    reversal and complement are both C-level (slice step -1, bytes.translate).
    """

    __slots__ = ("bases", "lens", "off", "slot", "nlen")

    def __init__(self):
        self.bases = bytearray()
        # int32, matching the span buffer below: array.extend refuses to mix typecodes, and
        # converting per node in the hot path (17M conversions over a chunk) would cost more than
        # the extra 2 bytes per run.
        self.lens = array("i")
        self.off = array("q", [0])
        self.slot = {}                  # node_id -> index into off
        self.nlen = array("i")          # node_id total length, for cheap span-length sums

    def add(self, node_id, seq):
        prev, run = None, 0
        b, l = self.bases, self.lens
        for ch in seq:
            if ch == prev:
                run += 1
            else:
                if prev is not None:
                    b.append(prev_ord)
                    l.append(run)
                prev, prev_ord, run = ch, ord(ch), 1
        if prev is not None:
            b.append(prev_ord)
            l.append(run)
        self.slot[node_id] = len(self.off) - 1
        self.off.append(len(b))
        self.nlen.append(len(seq))

    def runs(self, signed_node):
        """(bases, lens) for a node in the orientation given by the sign."""
        i = self.slot[abs(signed_node)]
        a, z = self.off[i], self.off[i + 1]
        if signed_node > 0:
            return bytes(self.bases[a:z]), self.lens[a:z]
        return bytes(self.bases[a:z])[::-1].translate(_COMP_BYTES), self.lens[a:z][::-1]

    def node_length(self, signed_node):
        return self.nlen[self.slot[abs(signed_node)]]

    def __len__(self):
        return len(self.slot)


def span_runs(walk_slice, store):
    """Assemble a walk's RLE from the per-node slices.

    Returns (hpc_key_str, lens_array, total_bp). Adjacent nodes whose boundary runs share a base
    MUST merge -- a real RLE never holds two adjacent equal bases, and a missed merge would silently
    corrupt the key and therefore the placement. That merge is the only per-node Python work here.
    """
    buf_b = bytearray()
    buf_l = array("i")
    total = 0
    for sn in walk_slice:
        b, l = store.runs(sn)
        if not b:
            continue
        total += store.node_length(sn)
        if buf_b and buf_b[-1] == b[0]:
            buf_l[-1] += l[0]
            buf_b.extend(b[1:])
            buf_l.extend(l[1:])
        else:
            buf_b.extend(b)
            buf_l.extend(l)
    return buf_b.decode("ascii"), buf_l, total


def locate_key(needle_key, hay_key):
    """Offsets where `needle_key` occurs in `hay_key`. Same contract as hpc_locate, but takes the
    keys directly so a span's key is never rebuilt per attempt (that was 25% of the runtime)."""
    if not needle_key or len(needle_key) > len(hay_key):
        return []
    out, start = [], 0
    while True:
        i = hay_key.find(needle_key, start)
        if i < 0:
            return out
        out.append(i)
        start = i + 1


def transfer_str_decision(motif, contig_bp_len, hap_bp_lengths, min_haps, agree_frac,
                          max_contig_support, max_delta_units):
    """Decide whether to rewrite ONE STR run's copy count, given the flank-verified bp lengths
    from each haplotype that placed for it. Mirrors transfer_decisions's voting ladder, but for a
    single candidate run rather than a run stream:

      * no interval-edge case -- a flank-anchored run is never boundary-truncated, since
        _str_flank_match REQUIRES a full flank on both sides before it will report a copy count;
      * no min-length gate here -- find_str_runs's --str-min-units already gated which runs are
        candidates at all, so every call here is already "long enough to consider".

    hap_bp_lengths: one bp length per haplotype whose flanks matched (may be FEWER than the
    haplotypes that placed the anchor pairing at all -- flank matching is per-run, unlike the
    homopolymer pass's single per-window hpc placement).
    """
    period = len(motif)
    rec = {"base": motif, "contig_len": contig_bp_len, "new_len": contig_bp_len,
          "panel_depth": len(hap_bp_lengths),
          "votes": dict(sorted(collections.Counter(hap_bp_lengths).items()))}
    if len(hap_bp_lengths) < min_haps:
        rec["decision"] = "insufficient_panel"
        return rec
    counts = collections.Counter(hap_bp_lengths)
    modal_len, modal_n = counts.most_common(1)[0]
    modal_frac = modal_n / len(hap_bp_lengths)
    contig_frac = counts.get(contig_bp_len, 0) / len(hap_bp_lengths)
    rec["modal_len"], rec["modal_frac"] = modal_len, round(modal_frac, 3)
    rec["contig_support_frac"] = round(contig_frac, 3)
    if modal_frac < agree_frac:
        rec["decision"] = "flagged_polymorphic"
    elif modal_len == contig_bp_len:
        rec["decision"] = "agrees"
    elif contig_frac > max_contig_support:
        rec["decision"] = "contig_len_in_panel"
    elif abs(modal_len - contig_bp_len) > max_delta_units * period:
        rec["decision"] = "implausible_delta"
    else:
        rec["decision"] = "corrected"
        rec["new_len"] = modal_len
    return rec


def _str_flank_match(hap_seq, left_flank, motif, right_flank):
    """Copy count of `motif` between EXACT, UNIQUE flanks in hap_seq, or None.

    Requires both flanks to occur exactly once -- an ambiguous flank is precisely where we must not
    guess which occurrence is ours, the same discipline as hpc_locate's unique-offset requirement --
    and the sequence between them to be a WHOLE number of copies of the SAME motif, so, exactly like
    the homopolymer path, the only thing that may differ from the contig is a length: one base of
    disagreement in the repeat unit itself refuses this haplotype rather than being silently
    corrected away.

    Right-flank uniqueness is checked only AFTER the left flank's end: an earlier, unrelated
    occurrence of the same short sequence elsewhere in the haplotype should not force a refusal.
    """
    if not left_flank or not right_flank:
        return None
    i = hap_seq.find(left_flank)
    if i < 0 or hap_seq.find(left_flank, i + 1) >= 0:
        return None
    left_end = i + len(left_flank)
    j = hap_seq.find(right_flank, left_end)
    if j < 0 or hap_seq.find(right_flank, j + 1) >= 0:
        return None
    mid = hap_seq[left_end:j]
    unit = len(motif)
    if unit == 0 or len(mid) % unit:
        return None
    copies = len(mid) // unit
    if mid != motif * copies:
        return None
    return copies


def transfer_decisions(contig_runs, panel_runs, min_hp_run, min_haps, agree_frac,
                       max_contig_support, max_delta=5, panel_len_cols=None):
    """Decide, per run of the contig interval, whether to rewrite its length.

    panel_runs: per-haplotype run data, already index-aligned with contig_runs (they passed the
    hpc_key check). Only its length (the panel depth) is read when `panel_len_cols` is supplied.

    panel_len_cols: optional pre-transposed lengths, one tuple of per-haplotype lengths per run
    index. Gathering these per run was 1.76M Python listcomps -- the hotspot once the span work was
    fixed -- because they were built BEFORE the cheap length gate that discards most runs. `zip`
    transposes the whole interval in one C-level call instead. Omit it and it is computed here, so
    the behaviour is identical either way.

    Returns a list of dicts, one per run considered (runs of no interest are omitted).
    """
    out = []
    n = len(contig_runs)
    if panel_len_cols is None:
        panel_len_cols = list(zip(*[[c for _b, c in p] for p in panel_runs])) or [()] * n
    depth = len(panel_runs)
    for i, (base, c_len) in enumerate(contig_runs):
        lengths = panel_len_cols[i]
        # Only homopolymers worth touching: long in the contig OR long in the panel (the latter
        # catches the dominant ONT failure, an under-called long run). Compared without building a
        # throwaway list per run.
        if c_len < min_hp_run and (not lengths or max(lengths) < min_hp_run):
            continue
        rec = {"run_index": i, "base": base, "contig_len": c_len,
               "panel_depth": len(lengths),
               "votes": dict(sorted(collections.Counter(lengths).items())),
               "new_len": c_len}
        # A run at either end of the interval may be truncated by the boundary; a partial run's
        # length is not comparable, so never rewrite it.
        if i == 0 or i == n - 1:
            rec["decision"] = "skipped_interval_edge"
            out.append(rec)
            continue
        if len(lengths) < min_haps:
            rec["decision"] = "insufficient_panel"
            out.append(rec)
            continue
        counts = collections.Counter(lengths)
        modal_len, modal_n = counts.most_common(1)[0]
        modal_frac = modal_n / len(lengths)
        contig_frac = counts.get(c_len, 0) / len(lengths)
        rec["modal_len"], rec["modal_frac"] = modal_len, round(modal_frac, 3)
        rec["contig_support_frac"] = round(contig_frac, 3)
        if modal_frac < agree_frac:
            rec["decision"] = "flagged_polymorphic"
        elif modal_len == c_len:
            rec["decision"] = "agrees"
        elif contig_frac > max_contig_support:
            # The contig's own length IS represented in the panel -- plausibly a real allele.
            rec["decision"] = "contig_len_in_panel"
        elif abs(modal_len - c_len) > max_delta or min(c_len, modal_len) < 2:
            # Two ways an edit stops being a homopolymer-length correction:
            #  * the jump is bigger than any real ONT miscall (--max-delta), or
            #  * one side is a single base, so there is no run there at all -- the difference is an
            #    insertion/deletion of a run, not a change in its length. Seen on real data as a
            #    contig 6-mer against a unanimous panel 1-mer, which is either a genuine 5bp indel
            #    in this sample or a run placed onto the wrong adjacent panel run.
            # Neither is ours to rewrite, so report for inspection instead of applying.
            rec["decision"] = "implausible_delta"
        else:
            rec["decision"] = "corrected"
            rec["new_len"] = modal_len
        out.append(rec)
    return out


def rebuild_with_edits(seq, edits):
    """Apply {absolute_start: (unit, old_len_bp, new_len_bp)} to `seq`, returning the new sequence.

    `unit` is a single base for a homopolymer edit or a motif string for an STR edit; lengths are
    ALWAYS in bp (a whole number of copies of `unit`), matching contig_len/new_len in the report, so
    an STR edit needs no special-casing here beyond repeating the whole unit instead of one base.

    Edits must not overlap. Applied left to right on the original coordinates, so the caller never
    has to track the drift introduced by earlier edits.
    """
    if not edits:
        return seq
    parts, cursor = [], 0
    for start in sorted(edits):
        unit, old_len, new_len = edits[start]
        k = len(unit)
        if old_len % k or new_len % k:
            raise ValueError(f"edit at {start}: {old_len}->{new_len} not a whole number of "
                             f"copies of unit {unit!r} (len {k})")
        if start < cursor:
            raise ValueError(f"overlapping edit at {start} (cursor {cursor})")
        if seq[start:start + old_len] != unit * (old_len // k):
            raise ValueError(f"edit at {start} does not sit on a {unit}x{old_len // k} run")
        parts.append(seq[cursor:start])
        parts.append(unit * (new_len // k))
        cursor = start + old_len
    parts.append(seq[cursor:])
    return "".join(parts)


def parse_walk(spec):
    """'>1<2' -> [(1, True), (2, False)]. Also the GFA W-line walk format."""
    out, i, n = [], 0, len(spec)
    while i < n:
        if spec[i] not in "><":
            break
        fwd = spec[i] == ">"
        j = i + 1
        while j < n and spec[j] not in "><":
            j += 1
        out.append((int(spec[i + 1:j]), fwd))
        i = j
    return out


def anchor_node_walk(anchor_name):
    """Node walk of an anchor from its NAME.

    Graph-derived anchors are named with the bandage spelling ('>77332766>77332769'). Homozygous
    node anchors use 'node<id>[_node<id>...]_off<N>_s<A>_s<B>' (orientation is not in the name, so
    forward is assumed -- they carry no haplotype membership today and are therefore never used as
    an interval endpoint here). Read-based het anchors have no graph nodes at all -> [].
    """
    if anchor_name.startswith(">") or anchor_name.startswith("<"):
        return parse_walk(anchor_name)
    if anchor_name.startswith("node") and "_off" in anchor_name:
        out = []
        for token in anchor_name.split("_"):
            if token.startswith("node") and token[4:].isdigit():
                out.append((int(token[4:]), True))
            else:
                break
        return out
    return []


def flip_walk(walk):
    """The same node walk traversed from the other end (order reversed, orientations flipped)."""
    return [(n, not f) for n, f in reversed(walk)]


# ------------------------------------------------------------------------------------------ #
# Loaders
# ------------------------------------------------------------------------------------------ #
def load_anchor_names(anchors_from_json):
    """shasta2 anchor id ('118548+') -> our anchor name. Both orientations map to the same name."""
    out = {}
    with open(anchors_from_json) as fh:
        for line in fh:
            p = line.rstrip("\n").split(",")
            if len(p) >= 3:
                for i in (1, 2):
                    out[p[i]] = p[0]
    return out


def load_anchor_haplotypes(sizes_tsv):
    """anchor name -> set of haplotype path names carrying that allele.

    Comes straight from Anchor.reference_paths_covered, which chunker_builder fills while walking
    every haplotype path to enumerate the snarl's alleles. Empty for hom node anchors and
    read-based het anchors (no graph provenance).
    """
    out = {}
    with open(sizes_tsv) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["Anchor_path"]] = {h for h in r["Paths_associated_with_anchor"].split(",") if h}
    return out


def load_gfa(gfa_path, wanted_nodes=None):
    """Per-node RLE store and signed haplotype walks from a GFA.

    W lines already carry each haplotype's full node walk, so no path-index library is needed --
    which also avoids depending on a working libbdsg. `wanted_nodes` is ignored for S lines (we
    need arbitrary interior nodes), but kept for symmetry with the walk index built below.
    """
    store, walks = NodeRunStore(), {}
    with open(gfa_path) as fh:
        for line in fh:
            if line[0] == "S":
                p = line.split("\t", 3)
                store.add(int(p[1]), p[2].strip().upper())
            elif line[0] == "W":
                p = line.rstrip("\n").split("\t")
                # PanSN-ish identity matching the path names in reference_paths_covered
                walks[f"{p[1]}#{p[2]}#{p[3]}#{p[4]}"] = parse_walk_signed(p[6])
    return store, walks


def index_walks(walks, wanted_nodes):
    """{haplotype: {signed_node_id: array of positions}} restricted to nodes we look up.

    Restricting to anchor-walk nodes keeps this index small: the full cross product over ~1M nodes
    x N haplotypes would not fit in memory.
    """
    out = {}
    for h, w in walks.items():
        idx = collections.defaultdict(lambda: array("i"))
        for i, sn in enumerate(w):
            if (sn if sn > 0 else -sn) in wanted_nodes:
                idx[sn].append(i)
        out[h] = dict(idx)
    return out


def load_fasta(path):
    seqs, cur, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line[0] == ">":
                if cur is not None:
                    seqs[cur] = "".join(buf).upper()
                cur, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
        if cur is not None:
            seqs[cur] = "".join(buf).upper()
    return seqs


def load_steps(assembly_details):
    """[(segment_id, step, anchor_id_a, anchor_id_b, seq_begin, seq_end)] in file order."""
    out = []
    with open(assembly_details) as fh:
        for r in csv.DictReader(fh):
            a, b = (r.get("AnchorIdA") or ""), (r.get("AnchorIdB") or "")
            if not a or not b:
                continue
            try:
                sb, se = int(r["Sequence begin"]), int(r["Sequence end"])
            except (ValueError, TypeError, KeyError):
                continue
            out.append((r["SegmentId"], int(r["Step"]), a, b, sb, se))
    return out


# ------------------------------------------------------------------------------------------ #
# Locating anchors on a haplotype walk
# ------------------------------------------------------------------------------------------ #
def locate_walk(anchor_walk, hap_walk, hap_index):
    """Every contiguous occurrence of `anchor_walk` in `hap_walk`, in either direction.

    Both are signed int arrays, so the slice comparison runs at C level. Returns
    [(start, end_exclusive, oriented_walk)]. Matching the WHOLE walk (not just a boundary node) is
    what makes this specific in a repeat-rich graph, and the direction that matched is what
    determines orientation -- topology, not sequence comparison.
    """
    hits = []
    for cand in (anchor_walk, flip_signed(anchor_walk)):
        if not len(cand):
            continue
        k = len(cand)
        for p in hap_index.get(cand[0], ()):
            if p + k <= len(hap_walk) and hap_walk[p:p + k] == cand:
                hits.append((p, p + k, cand))
    return hits


def walk_sequence(walk_slice, node_seq):
    return "".join(node_seq[n] if f else revcomp(node_seq[n]) for n, f in walk_slice)


# ------------------------------------------------------------------------------------------ #
# Window construction
# ------------------------------------------------------------------------------------------ #
_LONG_RUN_RE = {}


def find_long_runs(seq, min_run):
    """[(start, end)] of every homopolymer run of at least `min_run` bases.

    Regex-scanned, and here that IS the right tool: it matches only the LONG runs, so the engine
    skips over ordinary sequence at C speed. (Contrast rle(), where a regex was 1.7x slower because
    it had to match every length-1 run.)
    """
    rx = _LONG_RUN_RE.get(min_run)
    if rx is None:
        rx = _LONG_RUN_RE[min_run] = re.compile(r"(.)\1{%d,}" % (min_run - 1), re.DOTALL)
    return [(m.start(), m.end()) for m in rx.finditer(seq)]


def _is_primitive(motif):
    """False if `motif` is itself a whole-number repetition of a shorter unit.

    'AA' (-> 'A'x2), 'ATAT' (-> 'AT'x2) are not primitive: they are better described by their
    smaller period, which that period's OWN scan will find. Skipping non-primitive candidates here
    is what stops a homopolymer from also being reported as a spurious period-2+ "STR", and stops
    a period-4 repeat of a period-2 motif from being double-counted at both periods.
    """
    p = len(motif)
    for d in range(1, p):
        if p % d == 0 and motif == motif[:d] * (p // d):
            return False
    return True


_TANDEM_RE = {}


def find_tandem_runs(seq, period, min_units):
    """[(start, end, motif)] of every PRIMITIVE period-`period` tandem repeat with >= min_units
    copies. Regex with a backreference, mirroring find_long_runs's period-1 case (period=1 there is
    literally `(.)\\1{n,}`; this is the same idea generalised to a captured p-length group)."""
    key = (period, min_units)
    rx = _TANDEM_RE.get(key)
    if rx is None:
        rx = _TANDEM_RE[key] = re.compile(r"(.{%d})\1{%d,}" % (period, min_units - 1), re.DOTALL)
    out = []
    for m in rx.finditer(seq):
        motif = m.group(1)
        if not _is_primitive(motif):
            continue
        start, end = m.start(), m.end()
        p = len(motif)
        # MAXIMALLY EXTEND, then report the phase at the final left boundary.
        #
        # The regex is greedy left-to-right and stops at whole-copy boundaries, so it reports the
        # first position a period-p repeat can start and the last whole copy it can end on -- which
        # can leave a PARTIAL copy unclaimed at either end. In "GG CAGCAGCAGCAGCAGCAG TT" it gives
        # (1,19,'GCA'): the same 18 bases as the natural (2,20,'CAG'), just a different phase.
        #
        # Both phases are equally valid descriptions of the same tandem repeat, so there is no
        # "correct" one to recover -- but the BOUNDARIES must be maximal, because polish_str reads
        # the flanks from contig[rs-flank:rs] and contig[re:re+flank]. If a base that is really
        # part of the repeat is left outside the run, it lands in the flank; a haplotype with a
        # different copy count then has different flank content and fails to match, silently
        # discarding exactly the loci worth correcting.
        #
        # So: extend base-by-base while the neighbouring base continues the periodic pattern
        # (seq[i] == seq[i+p]), which absorbs partial copies at both ends, then read the motif off
        # the final start. Extending by BASE rather than by whole copies is the point -- a partial
        # copy is precisely what the regex could not claim.
        while start > 0 and seq[start - 1] == seq[start - 1 + p]:
            start -= 1
        while end < len(seq) and seq[end] == seq[end - p]:
            end += 1
        motif = seq[start:start + p]
        out.append((start, end, motif))
    return out


def find_str_runs(seq, min_period, max_period, min_units):
    """[(start, end, motif)] of tandem repeats across periods [min_period, max_period], with
    overlapping candidates (a period-4 regex can also fire inside a real period-2 repeat before the
    primitivity filter above, or two candidates can share sequence at a boundary) resolved by
    preferring the LONGEST span, then the SMALLEST period as a tie-break -- greedy interval
    scheduling, the same non-overlap discipline build_windows already uses for run ownership.
    """
    cands = []
    for period in range(max(2, min_period), max_period + 1):
        cands.extend(find_tandem_runs(seq, period, min_units))
    cands.sort(key=lambda c: (-(c[1] - c[0]), len(c[2]), c[0]))
    out, occupied = [], []
    for start, end, motif in cands:
        if any(start < o_end and o_start < end for o_start, o_end in occupied):
            continue
        out.append((start, end, motif))
        occupied.append((start, end))
    out.sort(key=lambda c: c[0])
    return out


def _group_runs_into_windows(seg_steps, runs):
    """Group each run interval with the nearest anchors that lie STRICTLY OUTSIDE it.

    Pure grouping logic factored out of build_windows so every run-finder (homopolymer, STR, ...)
    shares exactly one copy of the anchor-flanking rule -- `runs` is any iterable of (start, end,
    ...) tuples, extra trailing elements (e.g. STR's motif) are ignored here since window
    construction only needs the interval.

    Why not just use shasta2's anchor steps directly: an anchor frequently sits inside a run, which
    splits it across two steps. Neither half's length is then comparable to the panel, so the old
    interval-driven pass refused both (`skipped_interval_edge` -- 7,056 of them on chunk 1, MORE
    than it actually corrected, for homopolymers alone). Choosing the flanking anchors per run
    instead keeps the run whole and interior, so it becomes correctable.

    Anchors falling inside the run are skipped, which is what widens the window in exactly those
    cases and leaves it unchanged everywhere else.

    Returns [(anchor_a, anchor_b, win_start, win_end, owned_run_starts)], plus a count of runs with
    no flanking anchor (contig ends).
    """
    ordered = sorted(seg_steps, key=lambda st: st[1])
    if not ordered:
        return [], 0
    # Anchor positions along the contig: the first step's start, then every step's end.
    apos = [ordered[0][4]]
    aids = [ordered[0][2]]
    for st in ordered:
        apos.append(st[5])
        aids.append(st[3])

    groups = collections.OrderedDict()
    n_unflanked = 0
    for run in runs:
        rs, re_ = run[0], run[1]
        # STRICT inequalities: the window must start before the run and end after it, so the run is
        # interior and never mistaken for a boundary-truncated fragment.
        li = bisect.bisect_left(apos, rs) - 1
        ri = bisect.bisect_right(apos, re_)
        if li < 0 or ri >= len(apos):
            n_unflanked += 1
            continue
        groups.setdefault((li, ri), []).append(rs)
    out = []
    for (li, ri), starts in groups.items():
        out.append((aids[li], aids[ri], apos[li], apos[ri], set(starts)))
    return out, n_unflanked


def build_windows(seg_steps, contig, min_run):
    """Group each long homopolymer run with the nearest anchors that lie STRICTLY OUTSIDE it.

    See _group_runs_into_windows for why. Returns [(anchor_a, anchor_b, win_start, win_end,
    owned_run_starts)], plus a count of runs with no flanking anchor (contig ends).
    """
    return _group_runs_into_windows(seg_steps, find_long_runs(contig, min_run))


# ------------------------------------------------------------------------------------------ #
# Driver
# ------------------------------------------------------------------------------------------ #
_REPORT_COLS = ["segment", "step", "contig_pos", "base", "contig_len", "new_len", "decision",
                "region_kind", "panel_depth", "modal_len", "modal_frac", "contig_support_frac",
                "votes", "anchor_a", "anchor_b"]


def _resolve_haplotype_span(h, wa, wb, walks, walk_index, store, span_cache, args, n):
    """Locate anchors wa/wb on haplotype h's walk, pick the closest valid A/B pairing, and return
    that span's (hpc_key, run_lengths, total_bp) via span_runs -- or None, with the appropriate
    counter already bumped in `n`.

    Shared between the homopolymer pass and the STR pass: this is "which graph span on this
    haplotype corresponds to the window", identical for both. What differs downstream is how each
    pass compares the span's CONTENT to the contig (whole-window hpc placement for homopolymers,
    flank-anchored motif matching for STRs) -- extracted here as a pure code-move, verified against
    the full test suite (a behaviour change here would silently affect both passes at once).
    """
    hw, hidx = walks[h], walk_index[h]
    ha, hb = locate_walk(wa, hw, hidx), locate_walk(wb, hw, hidx)
    if not ha or not hb:
        n["anchor_walk_not_on_haplotype"] += 1
        return None
    # Closest non-overlapping A/B pairing, in EITHER direction along the haplotype walk.
    # shasta2 assembles a contig in an arbitrary orientation, so a contig that runs antiparallel to
    # this haplotype meets B before A on its walk. Requiring A-then-B only would discard every such
    # interval and, worse, hand downstream a span in the wrong orientation. `rc` records which case
    # applied, so the span is returned in the CONTIG's direction -- orientation from topology.
    best = None
    for a0, a1, _aw in ha:
        for b0, b1, _bw in hb:
            if b0 >= a1:                       # haplotype runs A -> B, same as the contig
                gap, lo, hi, rc = b0 - a1, a0, b1, False
            elif a0 >= b1:                     # haplotype runs B -> A, contig is reversed
                gap, lo, hi, rc = a0 - b1, b0, a1, True
            else:
                # The two walks OVERLAP. Adjacent snarls legitimately share a boundary node, so
                # A's last node is often B's first -- 2353 pairings in chunk 1. Take the union span
                # and infer direction from which anchor starts first.
                if a0 <= b0:
                    gap, lo, hi, rc = 0, a0, max(a1, b1), False
                else:
                    gap, lo, hi, rc = 0, b0, max(a1, b1), True
            if best is None or gap < best[0]:
                best = (gap, lo, hi, rc)
    if best is None or best[0] > args.max_graph_gap:
        n["no_plausible_anchor_pairing"] += 1
        return None
    _gap, lo, hi, rc = best
    # Orient the walk slice itself; span_runs then yields the span already in the contig's
    # direction (flipping a walk reverses node order AND every node's orientation, which is exactly
    # the reverse complement of the concatenation).
    oriented = flip_signed(hw[lo:hi]) if rc else hw[lo:hi]
    memo_key = oriented.tobytes()
    hit = span_cache.get(memo_key)
    if hit is None:
        hit = span_cache[memo_key] = span_runs(oriented, store)
    return hit


def polish(jobs, contigs, anchor_name, anchor_haps, store, walks, walk_index, args, log):
    """Returns (edits_by_segment, report_rows, counters).

    A job is (segment, label, anchor_a, anchor_b, slice_start, slice_end, owned_run_starts).
    `owned_run_starts` is None in interval mode (every long run in the slice is decided) or the set
    of absolute run starts this window owns in window mode -- which is what stops two overlapping
    windows both proposing an edit to the same run.
    """
    edits = collections.defaultdict(dict)
    rows = []
    n = collections.Counter()
    signed_cache = {}                 # anchor name -> signed node walk (parsed once, not per use)
    span_cache = {}                   # oriented walk slice -> (hpc key, run lengths, total bp)
    cur_seg = None
    for seg, step, aid, bid, sb, se, owned in jobs:
        if seg != cur_seg:
            # Bound the memo: haplotypes sharing a walk between two anchors give a byte-identical
            # span, which is common in the conserved sequence we polish, but the cache must not
            # grow for the whole run.
            span_cache.clear()
            cur_seg = seg
        n["steps"] += 1
        contig = contigs.get(seg)
        if contig is None:
            n["no_such_contig"] += 1
            continue
        cslice = contig[sb:se]
        if not cslice:
            n["empty_interval"] += 1
            continue
        # (2) cheap pre-filter -- most intervals leave here without touching the graph.
        # RLE once and read the longest run off it: max_run() would rle the same slice again, so
        # every step used to pay for two passes.
        cruns = rle(cslice)
        if max(c for _b, c in cruns) < args.min_hp_run:
            n["no_long_homopolymer"] += 1
            continue
        na, nb = anchor_name.get(aid), anchor_name.get(bid)
        if not na or not nb:
            n["anchor_name_unknown"] += 1
            continue
        wa = signed_cache.get(na)
        if wa is None:
            wa = signed_cache[na] = to_signed(anchor_node_walk(na))
        wb = signed_cache.get(nb)
        if wb is None:
            wb = signed_cache[nb] = to_signed(anchor_node_walk(nb))
        if not len(wa) or not len(wb):
            n["anchor_without_graph_nodes"] += 1
            continue
        if anchor_haps is None:
            # No precomputed membership: try every haplotype and let the walk-location step below
            # decide which ones actually carry both anchors. That IS the definition of
            # reference_paths_covered, recomputed from the same source of truth (the graph), so it
            # avoids depending on vg-anchors' optional OUTPUT_LOGGING_FILES debug TSV. It also picks
            # up hom node anchors, whose membership that TSV never records.
            shared = set(walks)
        else:
            shared = {h for h in ((anchor_haps.get(na) or set()) & (anchor_haps.get(nb) or set()))
                      if h in walks}
            if len(shared) < args.min_haps:
                n["too_few_shared_haplotypes"] += 1
                continue

        ckey = hpc_key(cruns)             # once per interval, not once per haplotype
        n_cruns = len(cruns)
        aligned = []                      # index-aligned panel runs, one per usable haplotype
        for h in sorted(shared):
            hit = _resolve_haplotype_span(h, wa, wb, walks, walk_index, store, span_cache, args, n)
            if hit is None:
                continue
            skey, slens, stotal = hit
            if stotal < len(cslice):
                n["span_shorter_than_slice"] += 1
                continue
            offs = locate_key(ckey, skey)
            if len(offs) != 1:
                n["ambiguous_placement" if len(offs) > 1 else "no_placement"] += 1
                continue
            o = offs[0]
            # Only the LENGTHS are needed downstream (the bases are guaranteed equal by the hpc
            # match), so keep the array slice and skip building tuples entirely.
            aligned.append(slens[o:o + n_cruns])
        if len(aligned) < args.min_haps:
            n["too_few_placed_haplotypes"] += 1
            continue
        n["intervals_evaluated"] += 1

        # Transpose once per interval (C level) instead of gathering per run.
        decisions = transfer_decisions(cruns, aligned, args.min_hp_run, args.min_haps,
                                       args.agree_frac, args.max_contig_support, args.max_delta,
                                       panel_len_cols=list(zip(*aligned)))
        # absolute contig position of each run
        pos = sb
        run_start = []
        for _b, c in cruns:
            run_start.append(pos)
            pos += c
        for rec in decisions:
            start = run_start[rec["run_index"]]
            if owned is not None and start not in owned:
                # Another window owns this run; deciding it here too would double-count and could
                # propose a conflicting edit at the same contig position.
                continue
            n[rec["decision"]] += 1
            rows.append({
                "segment": seg, "step": step, "contig_pos": start, "base": rec["base"],
                "contig_len": rec["contig_len"], "new_len": rec["new_len"],
                "decision": rec["decision"],
                # Every row today used the plain exact-hpc-key correspondence (rec never carries
                # anything else yet), but the column exists now so an "interrupted_run" mechanism
                # (a single stray base breaking an otherwise clean run) can be told apart from this
                # one later without a schema change.
                "region_kind": rec.get("region_kind", "clean_run"),
                "panel_depth": rec["panel_depth"],
                "modal_len": rec.get("modal_len", ""), "modal_frac": rec.get("modal_frac", ""),
                "contig_support_frac": rec.get("contig_support_frac", ""),
                "votes": ";".join(f"{k}:{v}" for k, v in rec["votes"].items()),
                "anchor_a": na, "anchor_b": nb,
            })
            if rec["decision"] == "corrected":
                prev = edits[seg].get(start)
                if prev is not None:
                    # Two steps proposing the same position should be impossible (intervals tile
                    # the contig), so make it loud rather than silently keeping one.
                    raise ValueError(f"conflicting edits at {seg}:{start}: {prev} vs "
                                     f"{(rec['base'], rec['contig_len'], rec['new_len'])}")
                edits[seg][start] = (rec["base"], rec["contig_len"], rec["new_len"])
        if n["steps"] % 20000 == 0:
            log(f"  ...{n['steps']} steps, {n['intervals_evaluated']} evaluated, "
                f"{n['corrected']} corrections")
    return edits, rows, n


def polish_str(jobs, contigs, anchor_name, anchor_haps, store, walks, walk_index, args, log):
    """STR (short tandem repeat) copy-number polishing -- the length-generalisation of polish(),
    but explicitly NOT the length-generalisation of its TRUST rule.

    Unlike a homopolymer, an STR absent from the local panel (median ~9-16 haplotypes per locus,
    measured on this graph) is a PLAUSIBLE REAL sample allele, not just ONT noise -- STR copy
    number mutates far faster than a homopolymer miscall does. This pass therefore defaults to
    stricter thresholds than the homopolymer pass (--str-min-haps, --str-agree-frac) and only runs
    when --edits explicitly includes "str". The fully safe design for STRs (panel as a PRIOR, with
    the sample's own READS arbitrating the final call) needs read-level input this tool does not
    ingest, and is not attempted here -- this is panel-as-truth, same rule as the homopolymer pass,
    applied more cautiously because the assumption is weaker.

    Correspondence is by FLANK-ANCHORED matching, not by hpc placement: for each candidate STR run
    (found on the whole contig by find_str_runs, in build_jobs_str), the exact sequence immediately
    flanking it -- NOT part of the repeat -- is located in each haplotype's reconstructed span, and
    the content between the flanks must be a WHOLE number of copies of the SAME motif. Any base
    disagreement in the unit itself refuses that haplotype, exactly like the homopolymer hpc check:
    only the copy count may differ, never the unit's identity.
    """
    edits = collections.defaultdict(dict)
    rows = []
    n = collections.Counter()
    signed_cache = {}
    span_cache = {}
    cur_seg = None
    flank = args.str_flank_bp
    for seg, step, aid, bid, sb, se, _owned, win_runs in jobs:
        if seg != cur_seg:
            span_cache.clear()
            cur_seg = seg
        n["steps"] += 1
        contig = contigs.get(seg)
        if contig is None:
            n["no_such_contig"] += 1
            continue
        if not win_runs:
            n["no_str_run"] += 1
            continue
        na, nb = anchor_name.get(aid), anchor_name.get(bid)
        if not na or not nb:
            n["anchor_name_unknown"] += 1
            continue
        wa = signed_cache.get(na)
        if wa is None:
            wa = signed_cache[na] = to_signed(anchor_node_walk(na))
        wb = signed_cache.get(nb)
        if wb is None:
            wb = signed_cache[nb] = to_signed(anchor_node_walk(nb))
        if not len(wa) or not len(wb):
            n["anchor_without_graph_nodes"] += 1
            continue
        if anchor_haps is None:
            shared = set(walks)
        else:
            shared = {h for h in ((anchor_haps.get(na) or set()) & (anchor_haps.get(nb) or set()))
                      if h in walks}
            if len(shared) < args.str_min_haps:
                n["too_few_shared_haplotypes"] += 1
                continue

        # Reconstruct each haplotype's raw sequence ONLY here -- windows with no candidate STR run
        # never pay this cost (the win_runs check above already gated that). This is the only
        # place _resolve_haplotype_span's RLE result is expanded back to bases: flank matching
        # needs real sequence, unlike the homopolymer pass's hpc-key comparison.
        hap_seqs = []
        for h in sorted(shared):
            hit = _resolve_haplotype_span(h, wa, wb, walks, walk_index, store, span_cache, args, n)
            if hit is None:
                continue
            skey, slens, _stotal = hit
            hap_seqs.append("".join(b * c for b, c in zip(skey, slens)))
        if len(hap_seqs) < args.str_min_haps:
            n["too_few_placed_haplotypes"] += 1
            continue
        n["intervals_evaluated"] += 1

        for rs, re_, motif in win_runs:
            contig_bp_len = re_ - rs
            if rs - flank < sb or re_ + flank > se:
                # Not enough room for a full flank inside THIS window (the window's own anchors,
                # not the contig's ends, are the relevant boundary: a flank reaching past them
                # would be compared against a haplotype span that was extracted for a DIFFERENT
                # anchor pair). Reuses the same decision name as the homopolymer pass's boundary
                # case -- region_kind already distinguishes which pass produced the row.
                n["skipped_interval_edge"] += 1
                rows.append({
                    "segment": seg, "step": step, "contig_pos": rs, "base": motif,
                    "contig_len": contig_bp_len, "new_len": contig_bp_len,
                    "decision": "skipped_interval_edge", "region_kind": "str_run",
                    "panel_depth": 0, "modal_len": "", "modal_frac": "", "contig_support_frac": "",
                    "votes": "", "anchor_a": na, "anchor_b": nb,
                })
                continue
            left_flank = contig[rs - flank:rs]
            right_flank = contig[re_:re_ + flank]
            hap_lens = []
            for hs in hap_seqs:
                copies = _str_flank_match(hs, left_flank, motif, right_flank)
                if copies is not None:
                    hap_lens.append(copies * len(motif))
                else:
                    n["str_flank_not_placed"] += 1
            rec = transfer_str_decision(motif, contig_bp_len, hap_lens, args.str_min_haps,
                                        args.str_agree_frac, args.max_contig_support,
                                        args.str_max_delta_units)
            n[rec["decision"]] += 1
            rows.append({
                "segment": seg, "step": step, "contig_pos": rs, "base": motif,
                "contig_len": rec["contig_len"], "new_len": rec["new_len"],
                "decision": rec["decision"], "region_kind": "str_run",
                "panel_depth": rec["panel_depth"], "modal_len": rec.get("modal_len", ""),
                "modal_frac": rec.get("modal_frac", ""),
                "contig_support_frac": rec.get("contig_support_frac", ""),
                "votes": ";".join(f"{k}:{v}" for k, v in rec["votes"].items()),
                "anchor_a": na, "anchor_b": nb,
            })
            if rec["decision"] == "corrected":
                prev = edits[seg].get(rs)
                if prev is not None:
                    raise ValueError(f"conflicting STR edits at {seg}:{rs}: {prev} vs "
                                     f"{(motif, contig_bp_len, rec['new_len'])}")
                edits[seg][rs] = (motif, contig_bp_len, rec["new_len"])
        if n["steps"] % 20000 == 0:
            log(f"  ...{n['steps']} str windows, {n['intervals_evaluated']} evaluated, "
                f"{n['corrected']} corrections")
    return edits, rows, n


# Assigned before forking so workers inherit the big read-only structures by copy-on-write rather
# than by pickling them -- the same pattern as assembler/hom_node_anchor.py (_HNA_SHARED) and
# assembler/het_generator.py. With walks as int arrays the COW footprint per worker is small.
_SHARED = None


def _worker(seg_jobs):
    sh = _SHARED
    return sh["fn"](seg_jobs, sh["contigs"], sh["anchor_name"], sh["anchor_haps"], sh["store"],
                    sh["walks"], sh["walk_index"], sh["args"], lambda _m: None)


def build_jobs(steps, contigs, args, log):
    """Turn shasta2 steps into jobs, per the selected mode."""
    if args.mode == "interval":
        return [(seg, st, a, b, sb, se, None) for seg, st, a, b, sb, se in steps]
    by_seg = collections.OrderedDict()
    for st in steps:
        by_seg.setdefault(st[0], []).append(st)
    jobs, n_unflanked = [], 0
    for seg, seg_steps in by_seg.items():
        contig = contigs.get(seg)
        if contig is None:
            continue
        wins, unflanked = build_windows(seg_steps, contig, args.min_hp_run)
        n_unflanked += unflanked
        for i, (a, b, ws, we, owned) in enumerate(wins):
            jobs.append((seg, i, a, b, ws, we, owned))
    log(f"[run] window mode: {len(jobs)} windows over {len(by_seg)} contigs "
        f"({n_unflanked} runs had no flanking anchor and were skipped)")
    return jobs


def build_jobs_str(steps, contigs, args, log):
    """Turn shasta2 steps into STR windows.

    Same anchor-flanking construction as build_jobs (via _group_runs_into_windows), but the
    run-finder is find_str_runs instead of find_long_runs, and the (start, end, motif) triples are
    threaded straight into each job rather than re-derived by re-scanning the window's own
    substring later. That is deliberate, not an optimisation: a run is found ONCE, on the whole
    contig, in absolute coordinates, so there is no separate "does a local re-scan of the window
    reproduce the same match" assumption to get subtly wrong at a window edge.
    """
    by_seg = collections.OrderedDict()
    for st in steps:
        by_seg.setdefault(st[0], []).append(st)
    jobs, n_unflanked = [], 0
    for seg, seg_steps in by_seg.items():
        contig = contigs.get(seg)
        if contig is None:
            continue
        runs = find_str_runs(contig, args.str_min_period, args.str_max_period, args.str_min_units)
        by_start = {r[0]: r for r in runs}
        wins, unflanked = _group_runs_into_windows(seg_steps, runs)
        n_unflanked += unflanked
        for i, (a, b, ws, we, owned) in enumerate(wins):
            win_runs = [by_start[s] for s in sorted(owned)]
            jobs.append((seg, i, a, b, ws, we, owned, win_runs))
    log(f"[run] str mode: {len(jobs)} windows over {len(by_seg)} contigs "
        f"({n_unflanked} runs had no flanking anchor and were skipped)")
    return jobs


def _run_pass_parallel(jobs, contigs, anchor_name, anchor_haps, store, walks, walk_index, args,
                       log, worker_fn):
    """Split `jobs` by contig and run `worker_fn` (polish or polish_str) over them, in parallel if
    threads > 1. The by-contig split and its no-cross-worker-merge safety property are identical
    for every pass, so this is the ONE place that logic lives; polish_parallel and
    polish_str_parallel are thin wrappers that just supply the job list and worker function.
    """
    threads = max(1, int(getattr(args, "threads", 1) or 1))
    by_seg = collections.OrderedDict()
    for st in jobs:
        by_seg.setdefault(st[0], []).append(st)
    if threads == 1 or len(by_seg) < 2:
        return worker_fn(jobs, contigs, anchor_name, anchor_haps, store, walks, walk_index, args,
                         log)

    order = sorted(by_seg, key=lambda k: -len(by_seg[k]))
    groups = [by_seg[k] for k in order]
    log(f"[run] {len(groups)} contigs over {min(threads, len(groups))} process(es)")

    global _SHARED
    # `fn` is a plain module-level function reference, not pickled: multiprocessing.Pool forks
    # (the default start method, which this module already relies on for copy-on-write access to
    # the other _SHARED entries), so the child inherits it directly rather than receiving it as a
    # pickled argument.
    _SHARED = {"contigs": contigs, "anchor_name": anchor_name, "anchor_haps": anchor_haps,
               "store": store, "walks": walks, "walk_index": walk_index, "args": args,
               "fn": worker_fn}
    try:
        with multiprocessing.Pool(processes=min(threads, len(groups))) as pool:
            results = pool.map(_worker, groups)
    finally:
        _SHARED = None

    # Re-assemble in the ORIGINAL contig order so output is identical to the serial run.
    per_seg_edits, per_seg_rows, total = {}, {}, collections.Counter()
    for seg, (e, r, c) in zip(order, results):
        per_seg_edits[seg] = e
        per_seg_rows[seg] = r
        total.update(c)
    edits = collections.defaultdict(dict)
    rows = []
    for seg in by_seg:
        edits.update(per_seg_edits.get(seg, {}))
        rows.extend(per_seg_rows.get(seg, []))
    return edits, rows, total


def polish_parallel(steps, contigs, anchor_name, anchor_haps, store, walks, walk_index, args, log):
    """Same result as polish(), computed over several processes. See _run_pass_parallel: work is
    split BY CONTIG, so a worker owns whole contigs and no edit ever needs merging across workers,
    and `pool.map` preserves order, so the report rows come back in a deterministic sequence.
    """
    jobs = build_jobs(steps, contigs, args, log)
    return _run_pass_parallel(jobs, contigs, anchor_name, anchor_haps, store, walks, walk_index,
                              args, log, polish)


def polish_str_parallel(steps, contigs, anchor_name, anchor_haps, store, walks, walk_index, args,
                        log):
    """Same result as polish_str(), computed over several processes. See _run_pass_parallel."""
    jobs = build_jobs_str(steps, contigs, args, log)
    return _run_pass_parallel(jobs, contigs, anchor_name, anchor_haps, store, walks, walk_index,
                              args, log, polish_str)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assembly-details", required=True,
                    help="ShastaRun/AssemblyDetails-Final-NoSequence.csv")
    ap.add_argument("--assembly-fasta", required=True, help="ShastaRun/Assembly-Final.fasta")
    ap.add_argument("--anchors-from-json", required=True, help="AnchorsFromJson.csv")
    ap.add_argument("--anchor-sizes-tsv", default=None,
                    help="OPTIONAL anchors/*.subgraph.sizes.extended.tsv. Only a speed-up: it "
                         "pre-filters which haplotypes to try. Omit it and membership is derived "
                         "from the GFA directly, which avoids depending on vg-anchors' optional "
                         "OUTPUT_LOGGING_FILES output and also covers hom node anchors.")
    ap.add_argument("--gfa", required=True, help="query/subgraph.gfa (S lines + W haplotype walks)")
    ap.add_argument("--out-fasta", default=None, help="polished FASTA (omitted with --dry-run)")
    ap.add_argument("--report", required=True, help="per-run decision TSV")
    ap.add_argument("--dry-run", action="store_true",
                    help="decide and report, but write no FASTA")
    ap.add_argument("--min-hp-run", type=int, default=6,
                    help="only consider homopolymer runs this long, in the contig OR the panel "
                         "(default 6, where ONT error concentrates)")
    ap.add_argument("--min-haps", type=int, default=3,
                    help="minimum haplotypes that must place before a run is judged (default 3)")
    ap.add_argument("--agree-frac", type=float, default=0.8,
                    help="modal panel length must hold at least this fraction, else the run is "
                         "reported as polymorphic and left alone (default 0.8)")
    ap.add_argument("--max-contig-support", type=float, default=0.0,
                    help="do not correct if the contig's own length holds more than this fraction "
                         "of the panel (default 0.0: the length must be absent to be overwritten)")
    ap.add_argument("--max-delta", type=int, default=5,
                    help="never change a run length by more than this many bases; a bigger jump is "
                         "more likely a real indel or a misplaced run (default 5)")
    ap.add_argument("--max-graph-gap", type=int, default=20000,
                    help="reject an anchor pairing further apart than this on a haplotype walk")
    ap.add_argument("--mode", choices=("window", "interval"), default="window",
                    help="window (default): group each long homopolymer with the nearest anchors "
                         "STRICTLY outside it, so a run split by an anchor is still correctable. "
                         "interval: the original one-job-per-anchor-step behaviour, kept for A/B "
                         "comparison.")
    ap.add_argument("--edits", default="hp",
                    help="comma-separated list of edit classes to apply, IN THE ORDER GIVEN. "
                         "'hp' = homopolymer run lengths (the validated default). 'str' = short "
                         "tandem repeat copy counts (OFF by default: panel-as-truth is a WEAKER "
                         "assumption for STRs than for homopolymers, since a real sample allele "
                         "can easily be absent from a thin local panel). 'none' disables all "
                         "editing. Unknown names are rejected rather than ignored. "
                         "ORDER MATTERS: put 'str' BEFORE 'hp' (i.e. --edits str,hp) when running "
                         "both -- see the note in the module docstring.")
    ap.add_argument("--str-min-period", type=int, default=2,
                    help="shortest STR motif length to consider (default 2; period 1 IS a "
                         "homopolymer and belongs to the hp pass)")
    ap.add_argument("--str-max-period", type=int, default=6,
                    help="longest STR motif length to consider (default 6)")
    ap.add_argument("--str-min-units", type=int, default=3,
                    help="minimum motif copies for a stretch to count as an STR (default 3)")
    ap.add_argument("--str-min-haps", type=int, default=5,
                    help="minimum haplotypes whose flanks match before an STR is judged "
                         "(default 5 -- deliberately stricter than --min-haps, see --edits)")
    ap.add_argument("--str-agree-frac", type=float, default=0.9,
                    help="modal panel copy count must hold at least this fraction (default 0.9 -- "
                         "deliberately stricter than --agree-frac, see --edits)")
    ap.add_argument("--str-max-delta-units", type=int, default=1,
                    help="never change an STR by more than this many motif COPIES (default 1: a "
                         "single-unit slip is the classic polymerase-stutter error; a larger jump "
                         "is more likely a real allele)")
    ap.add_argument("--str-flank-bp", type=int, default=12,
                    help="bp of exact, unique flanking sequence required on EACH side of an STR "
                         "before its copy count is compared (default 12)")
    ap.add_argument("--threads", type=int, default=1,
                    help="processes to split the contigs across (default 1). Output is identical "
                         "regardless of this value.")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    known = {"hp", "str", "none"}
    requested = [e.strip() for e in args.edits.split(",") if e.strip()]
    unknown = [e for e in requested if e not in known]
    if unknown:
        ap.error(f"--edits: unknown edit class(es) {unknown}; known: {sorted(known)}")
    if "none" in requested and len(requested) > 1:
        ap.error("--edits: 'none' cannot be combined with other classes")
    args.edit_classes = [] if requested == ["none"] else requested
    if args.str_min_period < 2:
        ap.error("--str-min-period must be >= 2 (period 1 is a homopolymer; use the hp pass)")

    def log(msg):
        if not args.quiet:
            print(msg, flush=True, file=sys.stderr)

    if not args.dry_run and not args.out_fasta:
        ap.error("--out-fasta is required unless --dry-run is given")

    log("[load] anchor names, haplotype sets, assembly...")
    anchor_name = load_anchor_names(args.anchors_from_json)
    anchor_haps = load_anchor_haplotypes(args.anchor_sizes_tsv) if args.anchor_sizes_tsv else None
    contigs = load_fasta(args.assembly_fasta)
    steps = load_steps(args.assembly_details)
    log(f"[load] {len(anchor_name)} anchor ids, {len(contigs)} contigs, {len(steps)} steps"
        + ("" if anchor_haps is None else f", {len(anchor_haps)} anchors with haplotype sets"))

    wanted = set()
    for _sg, _st, aid, bid in ((s[0], s[1], s[2], s[3]) for s in steps):
        for i in (aid, bid):
            nm = anchor_name.get(i)
            if nm:
                for nd, _f in anchor_node_walk(nm):
                    wanted.add(nd)
    log(f"[load] {len(wanted)} anchor-walk nodes to index; scanning GFA...")
    store, walks = load_gfa(args.gfa)
    walk_index = index_walks(walks, wanted)
    log(f"[load] {len(store)} nodes (RLE store), {len(walks)} haplotype walks")

    # Each requested pass runs on the output of the previous one. Applying the hp edits to
    # `contigs` before the str pass is what keeps the two independent: an STR's flanks, and its own
    # copy count, are read from ALREADY-hp-corrected sequence, so a homopolymer sitting in an STR
    # flank cannot make the flank fail to match, and the two passes can never propose overlapping
    # edits to the same bases (rebuild_with_edits rejects overlaps within a pass, but knows nothing
    # about a second pass's coordinates -- sequencing the passes sidesteps that entirely).
    edits, rows, n = collections.defaultdict(dict), [], collections.Counter()
    _PASSES = {"hp": ("evaluating homopolymer intervals", polish_parallel),
               "str": ("evaluating STR windows", polish_str_parallel)}
    for cls in args.edit_classes:
        label, fn = _PASSES[cls]
        log(f"[run] {label}...")
        p_edits, p_rows, p_n = fn(steps, contigs, anchor_name, anchor_haps, store, walks,
                                  walk_index, args, log)
        rows.extend(p_rows)
        for k, v in p_n.items():
            n[f"{cls}.{k}"] += v
        applied = sum(len(v) for v in p_edits.values())
        log(f"[run] {cls}: {applied} edits")
        if applied:
            contigs = {name: rebuild_with_edits(seq, p_edits.get(name, {}))
                       for name, seq in contigs.items()}
        # Keep a per-pass record for the summary; coordinates are pass-local by construction (each
        # was computed against the contigs as they stood when that pass ran), so they are NOT
        # merged into one coordinate space.
        edits[cls] = p_edits
    if not args.edit_classes:
        log("[run] --edits none: no passes run")

    with open(args.report, "w") as fh:
        fh.write("# homopolymer polishing decisions, one row per homopolymer run considered.\n"
                 "# decision: corrected | agrees | flagged_polymorphic (panel split -> possibly a\n"
                 "#   real, possibly heterozygous, polymorphic run) | contig_len_in_panel (the\n"
                 "#   contig's length is itself observed in the panel) | implausible_delta (change too\n"
                 "#   large to be a homopolymer miscall -- likely a real indel) | insufficient_panel |\n"
                 "#   skipped_interval_edge (run may be truncated by the interval boundary).\n"
                 "# region_kind: how the contig run was matched to the panel. clean_run = plain\n"
                 "#   run-length correspondence (today's only mechanism, so every row currently reads\n"
                 "#   this).\n"
                 "# votes lists panel_length:count. Only `corrected` rows change the FASTA.\n")
        w = csv.DictWriter(fh, fieldnames=_REPORT_COLS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    log(f"[out] report: {args.report}")

    per_pass = {cls: (sum(len(v) for v in pe.values()),
                      sum(new - old for v in pe.values() for _u, old, new in v.values()))
                for cls, pe in edits.items()}
    n_edits = sum(c for c, _d in per_pass.values())
    delta = sum(d for _c, d in per_pass.values())
    if args.dry_run:
        log("[out] DRY RUN -- no FASTA written")
    else:
        # `contigs` already carries every applied pass's edits (each pass rebuilt it in turn), so
        # this writes them out directly rather than re-applying -- re-applying here would double
        # the hp edits and, worse, apply the str pass's coordinates to the wrong sequence.
        with open(args.out_fasta, "w") as fh:
            for name, seq in contigs.items():
                fh.write(f">{name}\n")
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")
        log(f"[out] polished FASTA: {args.out_fasta}")

    print(f"edits={n_edits} net_bp={delta:+d} passes={','.join(args.edit_classes) or 'none'}")
    for cls in args.edit_classes:
        count, d = per_pass.get(cls, (0, 0))
        print(f"  [{cls}] steps={n[f'{cls}.steps']} "
              f"evaluated={n[f'{cls}.intervals_evaluated']} edits={count} net_bp={d:+d}")
        for k in ("no_long_homopolymer", "no_str_run", "too_few_shared_haplotypes",
                  "anchor_without_graph_nodes", "anchor_walk_not_on_haplotype",
                  "no_plausible_anchor_pairing", "span_shorter_than_slice", "ambiguous_placement",
                  "no_placement", "str_flank_not_placed", "too_few_placed_haplotypes",
                  "corrected", "agrees", "flagged_polymorphic", "contig_len_in_panel",
                  "implausible_delta", "insufficient_panel", "skipped_interval_edge"):
            if n[f"{cls}.{k}"]:
                print(f"    {k:32} {n[f'{cls}.{k}']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
