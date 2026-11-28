#!/usr/bin/env python3
"""
Combine per-chunk shasta2-external anchor JSONs (subgraph.anchors.json.extended.jsonl)
for all chunks of ONE chromosome into a single, non-overlapping anchor set.

Each anchor is  [anchor_path, [[read_uuid, strand, start, end], ...]]  where each read
entry is that anchor's [start, end) span on that read. Anchor coverage = number of read
entries.

Steps:
  1. Load every input chunk JSON (JSON array of anchors). Read-based het (POA) anchor names
     ("{left_snarl}#{k}_a{idx}") use a PER-CHUNK counter, so the same name denotes DIFFERENT
     physical sites across chunks -- namespace them with the chunk id ("78_451#0_a0") so the
     by-path merge never conflates two distinct sites. Snarl anchors use globally-unique
     graph-path names and merge across chunks unchanged.
  2. Merge identical anchor paths across chunks: union their read entries, dropping exact
     duplicate entries (same read_uuid, strand, start, end) so overlapping chunk regions
     don't double-count.
  3. (optional) Drop anchors whose merged coverage < --min-coverage.
  4. Forward-frame POSITION dedup: shasta2 places each anchor on a read at a single position
     (start for a strand-0 read, readlen-start for a strand-1 read) and rejects two anchors at
     the same position on one oriented read. It collapses both strands onto ONE forward
     journey, so distinctness is enforced in that forward frame, per read, across ALL anchors
     and both strands. (Interval overlap is the WRONG test: a 0bp anchor collides at a position
     its widened interval doesn't even cover.) Snarl anchors are PRIMARY and processed first so
     they win; among the rest higher coverage wins; on a collision only the losing anchor's
     ENTRY for that read is dropped. Needs read lengths, hence --reads-fasta.

Output: a JSON array of the kept anchors, same schema, ready for test_shasta2.py convert.
"""

import argparse
import json
import os
import sys


def load_anchors(path):
    """Load one chunk's extended.jsonl (a JSON array of [path, [entries]])."""
    with open(path) as f:
        data = json.load(f)
    if not isinstance(data, list):
        raise ValueError(f"{path}: expected a top-level JSON array, got {type(data)}")
    return data


def load_read_lengths(path):
    """Map read name -> sequence length from a FASTA (used to project strand-1 positions)."""
    lengths = {}
    name = None
    n = 0
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = n
                name = line[1:].split()[0]
                n = 0
            else:
                n += len(line.strip())
        if name is not None:
            lengths[name] = n
    return lengths


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inputs", nargs="+", required=True,
                    help="One or more chunk extended.jsonl files for a single chromosome.")
    ap.add_argument("--out", required=True, help="Combined, deduped anchors JSON (array).")
    ap.add_argument("--reads-fasta", required=True,
                    help="Combined subregion FASTA for this chromosome; supplies read lengths "
                         "for projecting strand-1 positions into shasta2's forward frame.")
    ap.add_argument("--min-coverage", type=int, default=0,
                    help="Drop anchors whose merged read coverage is below this (default 0).")
    ap.add_argument("--report", default=None, help="Optional TSV with per-step counts.")
    args = ap.parse_args()

    read_lens = load_read_lengths(args.reads_fasta)

    # ---- 1 + 2: load and merge identical anchor paths ----------------------------------
    # by_path[path] -> (entries_list, seen_set) ; seen_set dedups exact-duplicate entries.
    by_path = {}
    n_raw = 0
    for path in args.inputs:
        # Chunk id = the directory just above this chunk's anchors/ dir, e.g.
        # results_hs/.../<chunk_id>/anchors/subgraph.anchors.json.extended.jsonl -> <chunk_id>.
        chunk_id = os.path.basename(os.path.dirname(os.path.dirname(path)))
        for rec in load_anchors(path):
            if not isinstance(rec, (list, tuple)) or len(rec) < 2:
                continue
            anchor_path, reads = rec[0], rec[1]
            # Read-based het (POA) anchor names look like "{left_snarl}#{k}_a{idx}" where the
            # "#{k}" is a PER-CHUNK counter, so the SAME name denotes DIFFERENT physical het
            # sites in different chunks. Namespace POA names with the chunk id (e.g.
            # "78_451#0_a0") so the by-path merge below never conflates two distinct sites --
            # conflating them unions unrelated read entries and puts one read at two positions
            # in a single anchor, which shasta2 rejects ("Duplicate ReadId"). Snarl anchors use
            # globally-unique graph-path names and MUST keep merging across chunks unchanged.
            if "#" in anchor_path:
                anchor_path = f"{chunk_id}_{anchor_path}"
            n_raw += 1
            slot = by_path.get(anchor_path)
            if slot is None:
                slot = by_path[anchor_path] = ([], set())
            entries, seen = slot
            for ent in reads:
                # ent = [read_uuid, strand, start, end]
                # shasta2 requires each ReadId to appear AT MOST ONCE per anchor
                # (Anchor.cpp: it sorts a single anchor's markerInfos by OrientedReadId and
                # throws "Duplicate ReadId" on any repeated getReadId(), REGARDLESS of strand).
                # A snarl anchor spanning a chunk boundary is contributed by several overlapping
                # chunks with the SAME raw interval, but the per-chunk non-overlapping transform
                # is context-dependent (it collapses a short anchor toward whichever side has an
                # abutting neighbor, and the neighbor set differs per chunk), so the same read
                # can land a base or two apart in different chunks. Keying on the full
                # (rid,strand,start,end) tuple keeps both -> duplicate ReadId in the anchor.
                # Dedup by read_uuid alone (first occurrence wins) to honor shasta's invariant;
                # the leftover base-level position difference is immaterial (both are 0bp points
                # and the forward-position dedup below still enforces cross-anchor distinctness).
                key = ent[0]
                if key not in seen:
                    seen.add(key)
                    entries.append(ent)
    n_unique_paths = len(by_path)

    # ---- 3: coverage + min-coverage filter --------------------------------------------
    anchors = []  # (coverage, anchor_path, entries)
    n_below_mac = 0
    for anchor_path, (entries, _seen) in by_path.items():
        cov = len(entries)
        if cov < args.min_coverage:
            n_below_mac += 1
            continue
        anchors.append((cov, anchor_path, entries))

    # ---- 4: forward-frame POSITION dedup -----------------------------------------------
    # shasta2 places each anchor on a read at a single POSITION -- start for a strand-0 read,
    # (readlen - start) for a strand-1 read -- and rejects two anchors sharing a position on
    # one oriented read ("Invalid Journey ... two anchors at the same position"). Because it
    # collapses both strands of a read onto ONE forward journey, distinctness must be enforced
    # in that forward frame, across ALL anchors and both strands. Interval overlap is NOT the
    # right test: a 0bp anchor collides at a position its widened interval doesn't even cover.
    #
    # Enforce distinct forward positions per read. Snarl (graph-path) anchors are PRIMARY and
    # processed first so they always win; among the rest higher coverage wins. On a collision
    # we drop only the losing anchor's ENTRY for that read (minimal; mirrors the per-chunk het
    # guard), and drop an anchor entirely only if it loses all its reads.
    def _is_poa(p):
        return "#" in p

    anchors.sort(key=lambda a: (_is_poa(a[1]), -a[0], a[1]))   # snarl first, then -coverage
    occ = {}            # read_uuid -> set of occupied forward positions
    kept = []
    n_dropped_entries = 0
    n_emptied = 0
    for cov, anchor_path, entries in anchors:
        keep_entries = []
        for ent in entries:
            rid, strand, s = ent[0], ent[1], ent[2]
            L = read_lens.get(rid)
            if L is None:
                keep_entries.append(ent)          # no length -> can't project; keep as-is
                continue
            fpos = s if strand == 0 else L - s
            occset = occ.get(rid)
            if occset is not None and fpos in occset:
                n_dropped_entries += 1
                continue                          # position already taken -> drop this read
            occ.setdefault(rid, set()).add(fpos)
            keep_entries.append(ent)
        if keep_entries:
            kept.append([anchor_path, keep_entries])
        else:
            n_emptied += 1

    with open(args.out, "w") as f:
        json.dump(kept, f)

    msg = (f"inputs={len(args.inputs)} raw_anchor_records={n_raw} "
           f"unique_paths={n_unique_paths} dropped_below_mac{args.min_coverage}={n_below_mac} "
           f"dropped_position_entries={n_dropped_entries} emptied_anchors={n_emptied} "
           f"kept={len(kept)}")
    print(msg, file=sys.stderr)
    if args.report:
        with open(args.report, "w") as f:
            f.write("metric\tvalue\n")
            f.write(f"input_chunks\t{len(args.inputs)}\n")
            f.write(f"raw_anchor_records\t{n_raw}\n")
            f.write(f"unique_anchor_paths\t{n_unique_paths}\n")
            f.write(f"dropped_below_min_coverage\t{n_below_mac}\n")
            f.write(f"dropped_position_entries\t{n_dropped_entries}\n")
            f.write(f"emptied_anchors\t{n_emptied}\n")
            f.write(f"kept_anchors\t{len(kept)}\n")


if __name__ == "__main__":
    main()
