#!/usr/bin/env python3
"""Turn a vg-call anchor set into the in-memory structures the vg-anchors RBH engine expects.

WHAT HAS TO BE BRIDGED
----------------------
vg-call and vg-anchors describe the same thing differently:

  vg-call    one anchor = a ZERO-LENGTH PIN at one snarl boundary node, per slot.
             A snarl therefore has up to 4 anchors (2 boundaries x 2 slots).
             Snarl id is a path string, ">96335358>96335360".

  vg-anchors one anchor = an allele of a site, with a real span on each read.
             Snarl id is an int (synthetic ids hang off it as "<int>#<k>").

Three consequences, each handled below:

1. SPANS. The engine slices the gap BETWEEN two snarls as `aHi:bLo`, so it needs each snarl's
   extent on each read. vg-call gives that implicitly: the snarl's two pins on a read bracket it,
   so `lo, hi = min(pinA, pinB), max(pinA, pinB)`. A snarl with only one pin on a read (8,342 hom
   and 8 het sites chromosome-wide) degenerates to lo == hi, which the gap arithmetic handles.

2. IDS. `snarl_sort_key` parses a leading integer and falls back to `(inf, 0, str)` for anything
   else -- which would collapse the ordering of every vg-call snarl and make the engine's
   "<root>#<k>" naming unparseable. So every snarl path string gets a dense integer SURROGATE id
   for the duration of the engine run, translated back on output.

3. COORDINATE FRAME. The engine indexes into `oriented = seq if strand==0 else revcomp(seq)`.
   vg-call's `anchor_oriented` files have already reflected strand-1 offsets to `L-1-offset`,
   which is the same convention -- so offsets pass through untouched and `path_orientation` is
   left at its default True (making the engine's `_canonical_span` a no-op). This is only true
   for the `anchor_oriented` frame, so `load_vgcall_anchors` REFUSES any other frame rather than
   silently reflecting twice.

WHY TWO DUCK-ANCHORS PER SNARL
------------------------------
The engine reads `snarl_to_anchors_dictionary` twice, for two different purposes:

  * `snarl_reads` -- takes the FIRST entry it sees per (snarl, read), and wants the snarl's SPAN.
  * `read_anchor_intervals` -- walks EVERY anchor, and wants every position already occupied on a
    read, so a new RBH anchor never lands on one (shasta2 rejects a read journey with two anchors
    at the same position -- a real crash, see het_generator._spans_overlap).

A span [lo, hi) occupies the left pin and the interior but, being half-open, leaves the right pin
at `hi` free. So each snarl contributes a span anchor FIRST (claimed by snarl_reads) and then a
right-pin anchor (which only adds occupancy). Blocking the snarl interior as well is deliberate and
harmless: RBH anchors are built strictly inside inter-snarl gaps.
"""

import json
import os
import sys
from collections import defaultdict


class DuckAnchor:
    """Minimal stand-in for vg-anchors' Anchor.

    The engine only ever reads `.bp_matched_reads`, and `_anchor_path_orientation` defaults a
    missing `path_orientation` to True -- which is exactly right for vg-call's already-oriented
    offsets. Deliberately NOT subclassing vg-anchors' Anchor: that would re-introduce the
    BioPython import chain the engine shim exists to avoid.
    """

    __slots__ = ("bp_matched_reads",)

    def __init__(self, bp_matched_reads):
        self.bp_matched_reads = bp_matched_reads


def _iter_json_array(path, progress_every=100_000, log=print):
    """Yield records from vg-call's `.extended.jsonl`, which is ONE single-line JSON array.

    The `.jsonl` suffix is a misnomer -- the file contains no newlines, so line iteration yields
    one 724 MB string. `json.load` works but needs ~10x the file size in RAM. Reading the text once
    and walking it with raw_decode keeps the peak to the text plus the live objects, and lets the
    caller discard each record as it goes.
    """
    dec = json.JSONDecoder()
    with open(path) as fh:
        buf = fh.read()
    i = buf.index("[") + 1
    n = 0
    end = len(buf)
    while True:
        while i < end and buf[i] in " ,\n\t\r":
            i += 1
        if i >= end or buf[i] == "]":
            break
        rec, i = dec.raw_decode(buf, i)
        n += 1
        if progress_every and n % progress_every == 0:
            log(f"    ... {n:,} anchors parsed")
        yield rec
    del buf


def parse_anchor_name(name):
    """'>96335358>96335360@s0@n96335360' -> ('>96335358>96335360', 0, 96335360).

    The snarl is itself a path string containing '>'/'<', while the '@s..@n..' suffix never does,
    so splitting on '@' is unambiguous. A site inside one node (an off-panel edit, anchors version
    8 on) has both pins in that node, and its anchors carry a fourth part, '@p<pin>', the pin's place
    in the node, to keep the two names apart (vg-call-testing-wf's vgcall_anchors_to_json_pin.py):
    'op35495.77.SC@s0@n35495@p78' -> ('op35495.77.SC', 0, 35495).
    """
    parts = name.split("@")
    if (len(parts) not in (3, 4) or not parts[1].startswith("s") or not parts[2].startswith("n")
            or (len(parts) == 4 and not parts[3].startswith("p"))):
        raise ValueError(f"unrecognised vg-call anchor name: {name!r}")
    return parts[0], int(parts[1][1:]), int(parts[2][1:])


def check_coordinate_frame(meta_json_path):
    """Abort unless the input is in the `anchor_oriented` frame.

    Reflecting strand-1 offsets twice is silent corruption -- every strand-1 read would be sliced
    from the wrong end of the read and the POA would align mirror images. Cheap to check, so it is
    checked rather than assumed.
    """
    with open(meta_json_path) as fh:
        meta = json.load(fh)
    frame = meta.get("coordinate_frame")
    if frame != "anchor_oriented":
        raise SystemExit(
            f"ERROR: {meta_json_path} has coordinate_frame={frame!r}, expected 'anchor_oriented'.\n"
            f"       This adapter passes offsets through untouched because that frame already\n"
            f"       matches the engine's `oriented = seq if strand==0 else revcomp(seq)`.\n"
            f"       Re-run vgcall_anchors_to_json.py with --read-lengths to produce it."
        )
    return meta


def load_vgcall_anchors(jsonl_path, meta_json_path, log=print):
    """Read a vg-call anchor set into the engine's structures.

    Returns a dict with:
      snarl_names   list[str]                 -- surrogate id -> vg-call snarl path string
      snarl_index   {str: int}                -- the inverse
      snarl_anchors {int: [DuckAnchor, ...]}  -- span anchor first, then right-pin anchor
      journeys      {read: [surrogate, ...]}  -- genomic order (see module docstring, point 3)
      read_allele   {int: {read: slot}}       -- per-read slot, for the binomial stage only
      read_names    set[str]
      n_anchors_in  int
    """
    check_coordinate_frame(meta_json_path)

    # (snarl, read) -> [strand, lo, hi]; pins collapse into one span as they are seen.
    spans = defaultdict(dict)
    read_allele = defaultdict(dict)
    snarl_index = {}
    snarl_names = []
    n_anchors = 0

    log(f"  reading {jsonl_path}")
    for rec in _iter_json_array(jsonl_path, log=log):
        name, reads = rec[0], rec[1]
        snarl, slot, _node = parse_anchor_name(name)
        sid = snarl_index.get(snarl)
        if sid is None:
            sid = len(snarl_names)
            snarl_index[snarl] = sid
            snarl_names.append(snarl)
        d = spans[sid]
        a = read_allele[sid]
        for entry in reads:
            rd, strand, s, _e = entry[0], entry[1], entry[2], entry[3]
            cur = d.get(rd)
            if cur is None:
                d[rd] = [strand, s, s]
            else:
                if s < cur[1]:
                    cur[1] = s
                if s > cur[2]:
                    cur[2] = s
            a.setdefault(rd, slot)
        n_anchors += 1

    log(f"  {n_anchors:,} anchors over {len(snarl_names):,} snarls")

    # Duck-anchors. Span first so snarl_reads claims it; right pin second for exact occupancy.
    snarl_anchors = {}
    read_names = set()
    for sid, d in spans.items():
        span_rows = []
        pin_rows = []
        for rd, (strand, lo, hi) in d.items():
            span_rows.append([rd, strand, lo, hi])
            if hi != lo:
                pin_rows.append([rd, strand, hi, hi])
            read_names.add(rd)
        anchors = [DuckAnchor(span_rows)]
        if pin_rows:
            anchors.append(DuckAnchor(pin_rows))
        snarl_anchors[sid] = anchors

    # Journeys: each read's snarls in genomic order. vg-call's oriented offsets increase with
    # genomic position for BOTH strands, so a plain sort by offset is already genomic order --
    # which is exactly why find_adjacency must NOT re-apply the engine's strand swap.
    by_read = defaultdict(list)
    for sid, d in spans.items():
        for rd, (_strand, lo, _hi) in d.items():
            by_read[rd].append((lo, sid))
    journeys = {}
    for rd, items in by_read.items():
        items.sort()
        journeys[rd] = [sid for _off, sid in items]

    return {
        "snarl_names": snarl_names,
        "snarl_index": snarl_index,
        "snarl_anchors": snarl_anchors,
        "journeys": journeys,
        "read_allele": {k: dict(v) for k, v in read_allele.items()},
        "read_names": read_names,
        "n_anchors_in": n_anchors,
    }


def load_read_sequences(fasta_path, read_names, log=print, max_missing_frac=0.01):
    """{read_name: sequence} for exactly the reads the anchors reference.

    The engine needs a sequence for every read it might slice, and silently skips reads it cannot
    find -- so a missing-read problem would show up only as unexplained low coverage. Counted and
    reported here instead, and FATAL above `max_missing_frac`: a broken index makes every read look
    absent, and the run would otherwise finish "successfully" with 0 RBH anchors (seen 2026-09-27,
    when jobs racing to build a missing .fai left it empty). A few missing reads only warn.
    """
    import pysam

    fa = pysam.FastaFile(fasta_path)
    available = set(fa.references)
    missing = read_names - available
    if missing:
        frac = len(missing) / max(1, len(read_names))
        msg = (f"{len(missing):,}/{len(read_names):,} reads ({100 * frac:.1f}%) absent from "
               f"{fasta_path} (example: {next(iter(missing))})")
        if frac > max_missing_frac:
            fa.close()
            raise RuntimeError(
                f"{msg}; more than {100 * max_missing_frac:g}% missing. The FASTA index "
                f"({fasta_path}.fai) is probably empty, stale or from another file "
                f"({len(available):,} names in it): rebuild it with `samtools faidx {fasta_path}` "
                f"before any job opens the FASTA, or check --reads-fasta is the set the anchors "
                f"were called on. --max-missing-read-frac raises the limit.")
        log(f"  WARNING: {msg}; the engine will skip them")
    seqs = {}
    for rd in read_names:
        if rd in available:
            seqs[rd] = fa.fetch(rd)
    fa.close()
    total = sum(len(s) for s in seqs.values())
    log(f"  loaded {len(seqs):,} read sequences ({total / 1e9:.2f} Gbp)")
    return seqs
