#!/usr/bin/env python3
"""
Post-process a vg_anchors extended anchors JSON so the anchors become non-overlapping as
seen by shasta2's --k 0 external-anchor mode, by collapsing every vg_anchors anchor to a
single, carefully-chosen base (a 0-bp anchor).

Why this is needed
------------------
With --k 0, shasta2 represents each anchor on a read by a SINGLE position (read_start), and it
requires every anchor on an oriented read to sit at a DISTINCT position. Two anchors that abut
on a read (share a boundary node, entered from opposite sides) can collapse to the same
position and trigger shasta2's "Invalid Journey ... two anchors at the same position".

Strategy (see the module's accompanying notes)
----------------------------------------------
We collapse each vg_anchors anchor to one base, chosen so neighbours never share it, and
(importantly) chosen to be as STRAND-SYMMETRIC as possible so forward- and reverse-aligned
reads agree on where the anchor lives (an edge-based shift does NOT have this property and
corrupts assemblies; the center does).

  * Long anchors  (length >= 3): collapse each read to the CENTER base of its span. The center
    is an internal (non-boundary) base -> unique to this anchor -> cannot collide with a
    neighbour, and the center is strand-symmetric.

  * Short anchors (length <= 2): may have no internal base, so we look at node paths:
      - an "abutting pair" = two short anchors whose node paths share EXACTLY ONE node
        (sharing TWO nodes means sibling alleles of one snarl -> not abutting -> ignored);
      - each short anchor in a pair is collapsed to the base FARTHEST from the shared node
        (read_end-1 if the shared node is first in its path, else read_start), pushing the two
        members of the pair to opposite ends;
      - a short anchor with no short partner is collapsed to read_start (safe once the long
        anchors have moved to their centers).

Read-based het anchors (name contains '#') are passed through UNCHANGED.

Homozygous node anchors (name 'node<id>[_node<id>...]_off<N>_s<A>_s<B>') are graph-backed and are
collapsed by the SAME rules as bandage-named graph anchors; only their node-path spelling differs.
At the default HOM_ANCHOR_BP = 3 they are 'long', so each collapses to its center base.

Optional safety net (--reads-fasta): recompute each anchor's forward-journey position per read
(read_start for strand 0, readLength - read_start for strand 1), report residual same-position
collisions, and (with --drop-residual-collisions) drop the lower-coverage NON-het anchor of any
colliding pair. Het anchors are never edited and never dropped -- which is precisely why they are
given FIRST claim on positions; see resolve_residual_collisions.

CLI
---
  make_anchors_non_overlapping.py --in anchors.jsonl --out anchor-non-overlapping.json \
      [--reads-fasta subregion.fasta] [--drop-residual-collisions] [--report report.tsv]
"""

import argparse
import json
import sys
from collections import defaultdict


# Field positions inside a read entry: [read_id, strand, read_start, read_end].
READ_ID, STRAND, READ_START, READ_END = 0, 1, 2, 3

LONG_ANCHOR_MIN_BP = 3   # anchors this long or longer are guaranteed an internal base


# --------------------------------------------------------------------------------------- #
# Small helpers
# --------------------------------------------------------------------------------------- #
def is_read_based_het(anchor_name):
    """Read-based het anchors are named '<left_snarl>#<k>_a<idx>' (contain a '#')."""
    return "#" in anchor_name


def is_hom_node_anchor(anchor_name):
    """Homozygous node anchors are named 'node<id>[_node<id>...]_off<N>_s<A>_s<B>'.

    Unlike a read-based het anchor these ARE backed by graph nodes, so they get a real node path
    (below) and are collapsed by the same rules as any other graph anchor. They just don't use the
    bandage '>id<id' spelling, because the name also has to carry the offset that keeps several
    anchors inside one node distinct.
    """
    return anchor_name.startswith("node") and "_off" in anchor_name


def parse_hom_node_path(anchor_name):
    """'node3000_node3001_off13_s10_s20' -> [3000, 3001] (order preserved).

    The node run is a PREFIX of the name, so stop at the first token that is not 'node<digits>'
    (that is '_off...'). Orientation is not encoded in the name; only node identity matters here,
    since the node path is used solely to decide whether two short anchors abut.
    """
    node_ids = []
    for token in anchor_name.split("_"):
        if token.startswith("node") and token[4:].isdigit():
            node_ids.append(int(token[4:]))
        else:
            break
    return node_ids


def parse_node_path(anchor_name):
    """'>62260493>62260494<62260491' -> [62260493, 62260494, 62260491] (order preserved)."""
    node_ids = []
    digits = ""
    for char in anchor_name:
        if char in "><":
            if digits:
                node_ids.append(int(digits))
                digits = ""
        else:
            digits += char
    if digits:
        node_ids.append(int(digits))
    return node_ids


def anchor_length_bp(read_entries):
    """Representative anchor length in bp. vg_anchors anchors have a fixed length, so the
    first read's span is representative; fall back to the max if reads disagree."""
    if not read_entries:
        return 0
    spans = [entry[READ_END] - entry[READ_START] for entry in read_entries]
    return max(spans)


def center_base(read_start, read_end):
    """The center base of the half-open span [read_start, read_end). Strand-symmetric."""
    return (read_start + read_end) // 2


def as_zero_bp(read_entry, position):
    """Return a copy of read_entry collapsed to a 0-bp anchor at `position`."""
    return [read_entry[READ_ID], read_entry[STRAND], position, position]


def forward_journey_position(strand, read_start, read_length):
    """Where shasta2 places this anchor on the read's forward (strand-0) journey."""
    return read_start if strand == 0 else read_length - read_start


# --------------------------------------------------------------------------------------- #
# Collapsing rules
# --------------------------------------------------------------------------------------- #
def collapse_long_anchor(read_entries):
    """Collapse a long (>=3 bp) anchor to each read's center base."""
    collapsed = []
    for entry in read_entries:
        span = entry[READ_END] - entry[READ_START]
        if span >= LONG_ANCHOR_MIN_BP:
            position = center_base(entry[READ_START], entry[READ_END])
        else:
            # This read's copy is unexpectedly short; keep it at its start (defensive).
            position = entry[READ_START]
        collapsed.append(as_zero_bp(entry, position))
    return collapsed


def collapse_short_anchor_away_from(read_entries, node_path, shared_node):
    """Collapse a short anchor to the base FARTHEST from `shared_node` (toward its center)."""
    shared_node_is_first = bool(node_path) and node_path[0] == shared_node
    collapsed = []
    for entry in read_entries:
        if shared_node_is_first:
            # shared node sits at the read_start end -> go to the far (read_end) side
            position = max(entry[READ_START], entry[READ_END] - 1)
        else:
            # shared node sits at the read_end end (or path is a single node) -> go to read_start
            position = entry[READ_START]
        collapsed.append(as_zero_bp(entry, position))
    return collapsed


def collapse_short_anchor_at_start(read_entries):
    """Collapse an isolated short anchor to its start (no abutting short partner)."""
    return [as_zero_bp(entry, entry[READ_START]) for entry in read_entries]


# --------------------------------------------------------------------------------------- #
# Abutting-pair detection among short anchors
# --------------------------------------------------------------------------------------- #
def find_shared_node_for_short_anchors(short_indices, node_path_of):
    """For each short anchor, return one node it shares with ANOTHER short anchor via an
    'abutting' relationship (they share EXACTLY one node). Anchors that share two nodes are
    sibling alleles of one snarl and are NOT treated as abutting.

    Returns {short_anchor_index: shared_node}; absent keys have no short abutting partner.
    """
    node_to_short_anchors = defaultdict(list)
    node_set_of = {}
    for index in short_indices:
        nodes = set(node_path_of[index])
        node_set_of[index] = nodes
        for node in nodes:
            node_to_short_anchors[node].append(index)

    shared_node_for = {}
    for index in short_indices:
        if index in shared_node_for:
            continue
        my_nodes = node_set_of[index]
        for node in my_nodes:
            partner_found = False
            for other in node_to_short_anchors[node]:
                if other == index:
                    continue
                shared = my_nodes & node_set_of[other]
                if len(shared) == 1:                 # abutting: exactly one shared node
                    only_shared = next(iter(shared))
                    shared_node_for[index] = only_shared
                    shared_node_for[other] = only_shared
                    partner_found = True
                    break
            if partner_found:
                break
    return shared_node_for


# --------------------------------------------------------------------------------------- #
# Optional safety net: residual forward-position collisions
# --------------------------------------------------------------------------------------- #
def load_read_lengths(fasta_path):
    lengths = {}
    name = None
    length = 0
    with open(fasta_path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = length
                name = line[1:].split()[0]
                length = 0
            else:
                length += len(line.strip())
        if name is not None:
            lengths[name] = length
    return lengths


def resolve_residual_collisions(anchors, read_lengths, drop):
    """Find (and optionally drop) anchors that still share a forward-journey position with
    another anchor on the same read.

    Only NON-het anchors are ever dropped, so HET ANCHORS ARE PROCESSED FIRST and claim their
    positions before anything else. That ordering is what makes the invariant satisfiable: with
    non-hets going first (the original order) a het-vs-snarl collision was detected on the *het*
    side, refused because hets are undroppable, and then shipped to shasta2 anyway -- which is
    exactly the "Invalid Journey ... Two anchors at the same position" abort. Within each class,
    higher coverage claims first.

    A het-vs-het collision remains unresolvable here (neither side may be dropped); it is counted
    separately and reported so it cannot pass silently.

    Returns (kept_anchors, n_collisions, n_dropped, n_unresolvable).
    """
    # Priority: het first (they can never be dropped, so they must claim first), then coverage.
    order = sorted(
        range(len(anchors)),
        key=lambda i: (not is_read_based_het(anchors[i][0]), -len(anchors[i][1])),
    )
    occupied = defaultdict(set)          # read_id -> set of taken forward positions
    n_collisions = 0
    n_dropped = 0
    n_unresolvable = 0
    dropped_flags = [False] * len(anchors)
    for i in order:
        anchor_name, read_entries = anchors[i]
        het = is_read_based_het(anchor_name)
        collides = False
        for entry in read_entries:
            length = read_lengths.get(entry[READ_ID])
            if length is None:
                continue
            position = forward_journey_position(entry[STRAND], entry[READ_START], length)
            if position in occupied[entry[READ_ID]]:
                collides = True
                break
        if collides:
            n_collisions += 1
            if drop and not het:
                dropped_flags[i] = True
                n_dropped += 1
                continue                 # do not occupy positions for a dropped anchor
            if het:
                # Both sides are het (a non-het occupant would have been dropped above), so
                # neither can be removed under the never-drop-a-het rule.
                n_unresolvable += 1
        # Claim this anchor's positions. (Dropping only frees positions, so it can never create a
        # new collision -- no second pass is needed.)
        for entry in read_entries:
            length = read_lengths.get(entry[READ_ID])
            if length is None:
                continue
            position = forward_journey_position(entry[STRAND], entry[READ_START], length)
            occupied[entry[READ_ID]].add(position)

    kept = [anchors[i] for i in range(len(anchors)) if not dropped_flags[i]]
    return kept, n_collisions, n_dropped, n_unresolvable


# --------------------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------------------- #
def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--in", dest="input_path", required=True,
                        help="input extended anchors JSON")
    parser.add_argument("--out", dest="output_path", required=True,
                        help="output non-overlapping anchors JSON")
    parser.add_argument("--reads-fasta", default=None,
                        help="optional; enables the residual-collision safety net/report")
    parser.add_argument("--drop-residual-collisions", action="store_true",
                        help="with --reads-fasta, drop the lower-coverage NON-het anchor of any "
                             "residual collision (het anchors are never dropped)")
    parser.add_argument("--report", default=None, help="optional TSV with per-step counts")
    args = parser.parse_args()

    with open(args.input_path) as handle:
        anchors = json.load(handle)

    # Classify anchors.
    het_indices = []
    long_indices = []
    short_indices = []
    node_path_of = {}
    for index, (anchor_name, read_entries) in enumerate(anchors):
        if is_read_based_het(anchor_name):
            het_indices.append(index)
            continue
        # Hom node anchors are graph-backed like the bandage-named anchors, but spell their nodes
        # differently, so they need their own parser. Without this parse_node_path raised
        # ValueError on the whole name.
        if is_hom_node_anchor(anchor_name):
            node_path_of[index] = parse_hom_node_path(anchor_name)
        else:
            node_path_of[index] = parse_node_path(anchor_name)
        if anchor_length_bp(read_entries) >= LONG_ANCHOR_MIN_BP:
            long_indices.append(index)
        else:
            short_indices.append(index)

    # 1) Long anchors -> center base.
    for index in long_indices:
        anchors[index][1] = collapse_long_anchor(anchors[index][1])

    # 2) Short anchors -> away-from-shared-node (if abutting) else read_start.
    shared_node_for = find_shared_node_for_short_anchors(short_indices, node_path_of)
    n_short_paired = 0
    for index in short_indices:
        if index in shared_node_for:
            anchors[index][1] = collapse_short_anchor_away_from(
                anchors[index][1], node_path_of[index], shared_node_for[index])
            n_short_paired += 1
        else:
            anchors[index][1] = collapse_short_anchor_at_start(anchors[index][1])

    # 3) Optional safety net.
    n_collisions = n_dropped = None
    if args.reads_fasta:
        read_lengths = load_read_lengths(args.reads_fasta)
        anchors, n_collisions, n_dropped, n_unresolvable = resolve_residual_collisions(
            anchors, read_lengths, drop=args.drop_residual_collisions)

    with open(args.output_path, "w") as handle:
        json.dump(anchors, handle)

    message = (f"total={len(anchors)} het_passthrough={len(het_indices)} "
               f"long_centered={len(long_indices)} short={len(short_indices)} "
               f"short_in_abutting_pair={n_short_paired}")
    if n_collisions is not None:
        message += (f" residual_collisions={n_collisions} dropped={n_dropped}"
                    f" unresolvable_het_het={n_unresolvable}")
        if n_collisions and not args.drop_residual_collisions:
            message += ("  [WARNING: collisions left in place -- shasta2 --k 0 will abort with "
                        "'Invalid Journey ... Two anchors at the same position'. Pass "
                        "--drop-residual-collisions.]")
        if n_unresolvable:
            message += ("  [WARNING: het-vs-het collisions cannot be resolved by dropping; "
                        "shasta2 will still abort on these.]")
    print(message, file=sys.stderr)

    if args.report:
        with open(args.report, "w") as handle:
            handle.write("metric\tvalue\n")
            handle.write(f"total_anchors_out\t{len(anchors)}\n")
            handle.write(f"het_passthrough\t{len(het_indices)}\n")
            handle.write(f"long_centered\t{len(long_indices)}\n")
            handle.write(f"short_total\t{len(short_indices)}\n")
            handle.write(f"short_in_abutting_pair\t{n_short_paired}\n")
            if n_collisions is not None:
                handle.write(f"residual_collisions\t{n_collisions}\n")
                handle.write(f"dropped_residual\t{n_dropped}\n")
                handle.write(f"unresolvable_het_het\t{n_unresolvable}\n")


if __name__ == "__main__":
    main()
