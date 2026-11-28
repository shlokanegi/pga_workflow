#!/usr/bin/env python3
"""
Map shasta2-external assembly anchors to HG002 diploid reference coordinates.

Inputs:
  - AssemblyDetails-Final.csv from shasta2 (.../shasta2_external_aN/ShastaRun/)
    Columns:  SegmentId, Step, AnchorIdA, AnchorIdB, Coverage, Length, Sequence begin, Sequence end
    Each row describes ONE STEP in segment SegmentId; the assembled sequence of the step
    occupies contig offsets [Sequence begin, Sequence end). AnchorIdA's sequence is the
    leading --anchor-length bp of that range; AnchorIdB's is the trailing --anchor-length bp.
  - The PAF aligning the shasta2 assembly contigs to HG002 v1.1 (minimap2 with --cs).
    The PAF query names are SegmentId values (no chunk prefix), so the contig column in
    the output TSV equals SegmentId.
  - --anchor-length: anchor length in bp (e.g. 2). Required, since it isn't in the CSV.
  - Optional --anchors-from-json + --anchor-snarl-tsv: together map each shasta anchor id
    to a numeric snarl_id (anchor id -> node-path -> snarl_id). If given, the snarl_id column
    and BED label's snarl= field are filled in; otherwise they are "." / "-".

Outputs:
  - TSV with one row per anchor INSTANCE on its contig (each step contributes two anchor
    instances: anchorA at the start, anchorB at the end). Anchor IDs that appear as
    AnchorIdB of step N and AnchorIdA of step N+1 produce TWO rows (different physical
    positions in the contig).
  - BED for IGV visualization (chrom start end name score strand thickStart thickEnd itemRgb).
    BED rows are only written for anchors whose contig-position projects through a PAF CIGAR
    block; unmapped anchors still appear in the TSV with ref_chrom = ".".

This is the shasta2 analogue of the older anchors_to_ref_bed.py (shasta1). Shasta1 has its
own anchors-per-contig layout (one anchor row per chain step) and Type column; shasta2
encodes anchors as bounding pairs of a step, so the offsets are derived here.
"""

import argparse
import bisect
import csv
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict


def parse_anchors_from_json(path):
    """AnchorsFromJson.csv: shasta integer-id (+/- stripped) -> snarl path string."""
    mapping = {}
    with open(path) as f:
        for line in f:
            parts = line.strip().split(",")
            if len(parts) < 3:
                continue
            snarl_path, fwd, rev = parts[0], parts[1], parts[2]
            if fwd.endswith("+"):
                mapping[fwd[:-1]] = snarl_path
            if rev.endswith("-"):
                mapping[rev[:-1]] = snarl_path
    return mapping


def parse_anchor_snarl_ids(path):
    """Map anchor node-path -> numeric snarl_id from a vg-anchors sizes TSV
    (subgraph.anchors.json.subgraph.sizes.extended.tsv), which has columns
    'Anchor_path' (e.g. '>115641903>115641906>115641907') and 'snarl_id' (an int)."""
    mapping = {}
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            ap = (row.get("Anchor_path") or "").strip()
            sid = (row.get("snarl_id") or "").strip()
            if ap and sid:
                mapping[ap] = sid
    return mapping


def parse_cigar(cigar_str):
    return [(int(m.group(1)), m.group(2))
            for m in re.finditer(r"(\d+)([MIDNSHP=X])", cigar_str)]


def build_contig_to_ref_blocks(cigar_ops, ref_start, q_offset):
    """Walk CIGAR; emit (q_start, q_end, r_start, r_end) for each match-like block.

    q coordinates are base indices in the orientation the alignment reads the query: the forward
    query for '+', its reverse complement for '-'. minimap2's cg:Z: CIGAR covers only the aligned
    part of the query, so the walk starts at q_offset = query_start ('+') or query_len - query_end
    ('-'), not at 0 (starting at 0 shifted every anchor on an alignment that begins inside its contig).
    """
    blocks = []
    q_pos = q_offset
    r_pos = ref_start
    for length, op in cigar_ops:
        if op in ("M", "=", "X"):
            blocks.append((q_pos, q_pos + length, r_pos, r_pos + length))
            q_pos += length
            r_pos += length
        elif op == "I":
            q_pos += length
        elif op in ("D", "N"):
            r_pos += length
        elif op == "S":
            q_pos += length
        # H consumes neither query nor ref bases.
    return blocks


def project_base(blocks, contig_base, strand, query_len, qstarts=None):
    """Reference base aligned to the query BASE contig_base (0-based, forward query), or None if that
    base is in an insertion or outside the alignment. For '-' the base's index on the reverse
    complement is query_len - 1 - contig_base."""
    q = contig_base if strand == "+" else query_len - 1 - contig_base
    if qstarts is not None:   # blocks are in increasing q order: binary search instead of a linear scan
        i = bisect.bisect_right(qstarts, q) - 1
        return blocks[i][2] + (q - blocks[i][0]) if i >= 0 and q < blocks[i][1] else None
    for q_start, q_end, r_start, r_end in blocks:
        if q_start <= q < q_end:
            return r_start + (q - q_start)
    return None


def project_interval(blocks, contig_start, contig_end, strand, query_len, qstarts=None):
    """Project the contig interval [contig_start, contig_end) through its first and last BASE, so an
    anchor on a contig's first or last base projects too (projecting the exclusive end coordinate
    as if it were a base failed exactly there). -> (ref_start, ref_end) half-open, or None."""
    last = contig_end - 1 if contig_end > contig_start else contig_start
    r_a = project_base(blocks, contig_start, strand, query_len, qstarts)
    r_b = project_base(blocks, last, strand, query_len, qstarts)
    if r_a is None or r_b is None:
        return None
    return min(r_a, r_b), max(r_a, r_b) + 1


def parse_paf(paf_path):
    """contig -> list of alignments (each with parsed CIGAR blocks)."""
    alignments = defaultdict(list)
    with open(paf_path) as f:
        for line in f:
            ff = line.rstrip("\n").split("\t")
            if len(ff) < 12:
                continue
            contig = ff[0]
            query_len = int(ff[1])
            query_start = int(ff[2])
            query_end = int(ff[3])
            strand = ff[4]
            ref_chrom = ff[5]
            ref_start = int(ff[7])
            ref_end = int(ff[8])
            mapq = int(ff[11])
            tp = "P"
            cigar = None
            for tag in ff[12:]:
                if tag.startswith("tp:A:"):
                    tp = tag[5:]
                elif tag.startswith("cg:Z:"):
                    cigar = tag[5:]
            if cigar is None:
                continue
            alignments[contig].append({
                "ref_chrom": ref_chrom,
                "ref_start": ref_start,
                "ref_end": ref_end,
                "strand": strand,
                "query_len": query_len,
                "query_start": query_start,
                "query_end": query_end,
                "mapq": mapq,
                "tp": tp,
                "blocks": build_contig_to_ref_blocks(parse_cigar(cigar), ref_start,
                                                     query_start if strand == "+" else query_len - query_end),
            })
    return alignments


def split_anchor_id(raw):
    """'16258-' -> ('16258', '-');  '7+' -> ('7', '+');  '7' -> ('7', '+')."""
    if not raw:
        return "", "+"
    if raw[-1] in "+-":
        return raw[:-1], raw[-1]
    return raw, "+"


def parse_assembly_details(path, anchor_length):
    """Emit ONE record per unique anchor instance per segment.

    Boundary anchors — where AnchorIdB(step N) == AnchorIdA(step N+1) — are the SAME
    physical anchor in shasta2's anchor graph; emitting them twice (once as B of step N
    and again as A of step N+1) produces two BED rows for one anchor. Here we walk steps
    in order per segment and emit each anchor exactly once, with `cov_in` / `cov_out`
    columns carrying both adjacent steps' coverage so no edge info is lost.

    Layout:
      - First step's AnchorA      → starter anchor, only outgoing  step (cov_in='', step_in='')
      - Every step's AnchorB      → terminating anchor, position [seq_end-L, seq_end);
                                    cov_in = THIS step, cov_out = NEXT step (empty if last)
      - AnchorA of steps N > 0    → SKIPPED when it equals previous step's AnchorB (normal
                                    case in a contiguous anchor path). If it ever differs
                                    (non-contiguous steps within a segment — shouldn't
                                    happen in healthy shasta2 output), it IS emitted with
                                    step_in='' to flag the break.

    Canonical position used for shared boundary anchors: [seq_end_N - L, seq_end_N)
    (i.e. the AnchorB position of step N). The AnchorA position of step N+1 would have
    been [seq_begin_{N+1}, seq_begin_{N+1}+L); we pick AnchorB's side since that's the
    convention you used when describing the file ("anchorB's sequence at 424-426").
    """
    rows_by_segment = defaultdict(list)
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            seg = row.get("SegmentId", "").strip()
            if not seg:
                continue
            try:
                row["_seq_begin"] = int(row["Sequence begin"])
                row["_seq_end"] = int(row["Sequence end"])
                row["_step"] = int(row["Step"])
            except (KeyError, ValueError):
                continue
            rows_by_segment[seg].append(row)

    out = []
    for seg, steps in rows_by_segment.items():
        steps.sort(key=lambda r: r["_step"])

        def step_meta(row):
            # Shasta2 AssemblyDetails uses "Actual length" (assembled step length);
            # fall back to "Estimated length"/"Length" for older CSV schemas.
            length = (row.get("Actual length")
                      or row.get("Estimated length")
                      or row.get("Length", ""))
            return {"step": row["_step"], "cov": row.get("Coverage", ""),
                    "length": length}

        prev_b_raw = None  # the raw AnchorIdB of the previous step (e.g. "16257-")

        for i, step in enumerate(steps):
            seq_begin = step["_seq_begin"]
            seq_end = step["_seq_end"]
            raw_a = step.get("AnchorIdA", "").strip()
            raw_b = step.get("AnchorIdB", "").strip()
            meta = step_meta(step)

            # AnchorA: emit only when it isn't the same boundary anchor we just emitted
            # as AnchorB of the previous step.
            if raw_a and raw_a != prev_b_raw:
                anc_id, anc_orient = split_anchor_id(raw_a)
                out.append({
                    "contig": seg,
                    "anchor_id": anc_id,
                    "anchor_orient": anc_orient,
                    "anchor_id_raw": raw_a,
                    "contig_start": seq_begin,
                    "contig_end": seq_begin + anchor_length,
                    # No incoming step (this anchor isn't a shared boundary with prev step).
                    "step_in":   "",
                    "step_out":  meta["step"],
                    "cov_in":    "",
                    "cov_out":   meta["cov"],
                    "length_in": "",
                    "length_out": meta["length"],
                })

            # AnchorB: emit at [seq_end-L, seq_end). Carry this step's coverage as cov_in
            # and the next step's coverage (if any AND if AnchorA(N+1) matches this AnchorB)
            # as cov_out.
            if raw_b and (seq_end - anchor_length) >= 0:
                next_step = steps[i + 1] if i + 1 < len(steps) else None
                next_a_raw = next_step.get("AnchorIdA", "").strip() if next_step else ""
                merges_with_next = bool(next_step) and next_a_raw == raw_b
                next_meta = step_meta(next_step) if merges_with_next else None

                anc_id, anc_orient = split_anchor_id(raw_b)
                out.append({
                    "contig": seg,
                    "anchor_id": anc_id,
                    "anchor_orient": anc_orient,
                    "anchor_id_raw": raw_b,
                    "contig_start": seq_end - anchor_length,
                    "contig_end": seq_end,
                    "step_in":   meta["step"],
                    "step_out":  next_meta["step"] if next_meta else "",
                    "cov_in":    meta["cov"],
                    "cov_out":   next_meta["cov"] if next_meta else "",
                    "length_in": meta["length"],
                    "length_out": next_meta["length"] if next_meta else "",
                })
                prev_b_raw = raw_b
            else:
                prev_b_raw = None
    return out


def run_liftover(records, chain_path, liftover_bin, min_match):
    """Lift mapped records via UCSC liftOver. Returns index -> (new_chrom, new_start, new_end)."""
    mapped_indices = []
    with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as tmp_in:
        tmp_in_path = tmp_in.name
        for i, rec in enumerate(records):
            if rec["ref_chrom"] == ".":
                continue
            tmp_in.write(f"{rec['ref_chrom']}\t{rec['ref_start']}\t{rec['ref_end']}\t{i}\n")
            mapped_indices.append(i)

    tmp_out_path = tmp_in_path + ".lifted"
    tmp_unmapped_path = tmp_in_path + ".unmapped"

    try:
        cmd = [liftover_bin, f"-minMatch={min_match}",
               tmp_in_path, chain_path, tmp_out_path, tmp_unmapped_path]
        result = subprocess.run(cmd, capture_output=True, text=True)
        if result.returncode != 0:
            print(f"liftOver stderr:\n{result.stderr}", file=sys.stderr)
            raise RuntimeError(f"liftOver failed with return code {result.returncode}")

        lifted = {}
        with open(tmp_out_path) as f:
            for line in f:
                parts = line.strip().split("\t")
                lifted[int(parts[3])] = (parts[0], int(parts[1]), int(parts[2]))

        n_unmapped = sum(1 for line in open(tmp_unmapped_path) if not line.startswith("#"))
        print(f"  Liftover: {len(lifted)}/{len(mapped_indices)} lifted, "
              f"{n_unmapped} unmapped", file=sys.stderr)
        return lifted
    finally:
        for p in (tmp_in_path, tmp_out_path, tmp_unmapped_path):
            if os.path.exists(p):
                os.unlink(p)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assembly-details", required=True,
                    help="Path to shasta2 AssemblyDetails-Final.csv")
    ap.add_argument("--paf", required=True,
                    help="PAF of shasta2 assembly contigs aligned to HG002")
    ap.add_argument("--anchor-length", required=True, type=int,
                    help="Anchor length in bp (e.g. 2). Not stored in AssemblyDetails-Final.csv.")
    ap.add_argument("--anchors-from-json", default=None,
                    help="(optional) AnchorsFromJson.csv mapping shasta anchor id -> anchor "
                         "node-path; combined with --anchor-snarl-tsv to attach the numeric "
                         "snarl_id to each anchor.")
    ap.add_argument("--anchor-snarl-tsv", default=None,
                    help="(optional) vg-anchors sizes TSV "
                         "(subgraph.anchors.json.subgraph.sizes.extended.tsv) mapping "
                         "Anchor_path -> numeric snarl_id. Requires --anchors-from-json to "
                         "connect shasta anchor ids to paths; fills the snarl_id column and "
                         "the BED label's snarl= field with the numeric id.")
    ap.add_argument("--chunk-id", default=".",
                    help="Label for the 'chunk' TSV column (default '.').")
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-bed", required=True)
    ap.add_argument("--primary-only", action="store_true",
                    help="Drop non-primary (tp:A:S / tp:A:I) PAF rows from TSV/BED. "
                         "Unmapped anchors (ref_chrom='.') still go to TSV.")
    ap.add_argument("--liftover-chain", default=None,
                    help="If set, lift mapped coords to target ref via UCSC liftOver.")
    ap.add_argument("--target-ref", default=None,
                    help="Target ref name for BED track header (required with --liftover-chain).")
    ap.add_argument("--liftover-bin", default="liftOver")
    ap.add_argument("--liftover-minmatch", default=0.95, type=float)
    args = ap.parse_args()

    if args.liftover_chain and not args.target_ref:
        ap.error("--target-ref is required when --liftover-chain is provided")
    if args.anchor_length <= 0:
        ap.error("--anchor-length must be > 0")

    print(f"Parsing PAF: {args.paf}", file=sys.stderr)
    paf_alignments = parse_paf(args.paf)
    print(f"  Loaded alignments for {len(paf_alignments)} contigs", file=sys.stderr)

    anchor_to_snarl = {}
    if args.anchors_from_json:
        if not os.path.exists(args.anchors_from_json):
            print(f"warning: --anchors-from-json {args.anchors_from_json} does not exist; "
                  "snarl_id column will be '.'", file=sys.stderr)
        else:
            anchor_to_snarl = parse_anchors_from_json(args.anchors_from_json)
            print(f"  Loaded {len(anchor_to_snarl)} anchor->snarl mappings", file=sys.stderr)

    # anchor node-path -> numeric snarl_id (optional). Combined with anchor_to_snarl
    # (anchor_id -> path) this yields anchor_id -> numeric snarl_id for the BED label.
    path_to_snarl_id = {}
    if args.anchor_snarl_tsv:
        if not os.path.exists(args.anchor_snarl_tsv):
            print(f"warning: --anchor-snarl-tsv {args.anchor_snarl_tsv} does not exist; "
                  "snarl_id column will be '.'", file=sys.stderr)
        else:
            path_to_snarl_id = parse_anchor_snarl_ids(args.anchor_snarl_tsv)
            print(f"  Loaded {len(path_to_snarl_id)} path->snarl_id mappings", file=sys.stderr)

    print(f"Parsing AssemblyDetails-Final.csv: {args.assembly_details}", file=sys.stderr)
    anchors = parse_assembly_details(args.assembly_details, args.anchor_length)
    print(f"  Emitted {len(anchors)} anchor instances "
          f"(2 per step, A at start / B at end of each step's [seq_begin, seq_end))",
          file=sys.stderr)

    all_records = []
    stats = {"anchors": len(anchors), "mapped": 0,
             "unmapped_no_aln": 0, "unmapped_outside_cigar": 0}

    for anc in anchors:
        snarl_path = anchor_to_snarl.get(anc["anchor_id"], "")
        snarl_id = path_to_snarl_id.get(snarl_path, "")
        # snarl_id is only ever non-empty when --anchor-snarl-tsv (a vg-anchors-only file:
        # node-path -> numeric snarl_id) is ALSO given. Callers with no such file -- every
        # vg-call caller, which has no numeric snarl_id at all -- got an always-empty snarl_id
        # column and the already-resolved anchor NAME (snarl_path, from --anchors-from-json
        # alone) was silently discarded. anchor_name carries it regardless, so a caller with
        # only --anchors-from-json (no --anchor-snarl-tsv) still gets a usable identifier.
        anchor_name = snarl_path
        alns = paf_alignments.get(anc["contig"], [])
        if not alns:
            stats["unmapped_no_aln"] += 1
            all_records.append({**anc, "snarl_id": snarl_id, "anchor_name": anchor_name,
                                "ref_chrom": ".", "ref_start": ".", "ref_end": ".",
                                "aln_strand": ".", "aln_type": ".", "mapq": "."})
            continue

        any_mapped = False
        for aln in alns:
            # Skip alignments that don't cover this anchor's contig span.
            if anc["contig_start"] < aln["query_start"] or anc["contig_end"] > aln["query_end"]:
                continue
            proj = project_interval(aln["blocks"], anc["contig_start"], anc["contig_end"], aln["strand"], aln["query_len"],
                                    aln.setdefault("qstarts", [b[0] for b in aln["blocks"]]))
            if proj is None:
                continue
            any_mapped = True
            r_start, r_end = proj
            all_records.append({
                **anc, "snarl_id": snarl_id, "anchor_name": anchor_name,
                "ref_chrom": aln["ref_chrom"],
                "ref_start": r_start,
                "ref_end": r_end,
                "aln_strand": aln["strand"],
                "aln_type": aln["tp"],
                "mapq": aln["mapq"],
            })
        if not any_mapped:
            stats["unmapped_outside_cigar"] += 1
            all_records.append({**anc, "snarl_id": snarl_id, "anchor_name": anchor_name,
                                "ref_chrom": ".", "ref_start": ".", "ref_end": ".",
                                "aln_strand": ".", "aln_type": ".", "mapq": "."})
        else:
            stats["mapped"] += 1

    print(f"\nAnchor instances: {stats['anchors']}", file=sys.stderr)
    print(f"  Mapped to ref:                 {stats['mapped']}", file=sys.stderr)
    print(f"  Unmapped (no PAF alignment):   {stats['unmapped_no_aln']}", file=sys.stderr)
    print(f"  Unmapped (outside CIGAR span): {stats['unmapped_outside_cigar']}", file=sys.stderr)

    if args.liftover_chain:
        print(f"\nLifting to {args.target_ref} via {args.liftover_chain}", file=sys.stderr)
        lifted = run_liftover(all_records, args.liftover_chain,
                              args.liftover_bin, args.liftover_minmatch)
        for i, rec in enumerate(all_records):
            if i in lifted:
                rec["ref_chrom"], rec["ref_start"], rec["ref_end"] = lifted[i]
            elif rec["ref_chrom"] != ".":
                rec["ref_chrom"] = "."
                rec["ref_start"] = "."
                rec["ref_end"] = "."
                rec["aln_strand"] = "."
                rec["aln_type"] = "."
                rec["mapq"] = "."

    os.makedirs(os.path.dirname(args.out_tsv) or ".", exist_ok=True)
    os.makedirs(os.path.dirname(args.out_bed) or ".", exist_ok=True)

    tsv_header = [
        "chunk", "contig", "anchor_id_raw", "snarl_id",
        "contig_start", "contig_end",
        "step_in", "step_out", "cov_in", "cov_out", "length_in", "length_out",
        "ref_chrom", "ref_start", "ref_end",
        "aln_strand", "aln_type", "mapq",
        "anchor_name",  # appended, not inserted: existing column positions/counts are unchanged
    ]

    # For BED colouring: mark the highest-mapq projection of each (contig, anchor_id_raw,
    # contig_start) tuple as "best" (blue); others (e.g. ambiguous secondaries) as red.
    best_mapq = defaultdict(lambda: -1)
    for rec in all_records:
        if rec["ref_chrom"] == ".":
            continue
        key = (rec["contig"], rec["anchor_id_raw"], rec["contig_start"])
        try:
            mq = int(rec["mapq"])
        except (ValueError, TypeError):
            mq = -1
        if mq > best_mapq[key]:
            best_mapq[key] = mq

    n_primary_kept = n_nonprimary_dropped = 0
    with open(args.out_tsv, "w") as tsv_f, open(args.out_bed, "w") as bed_f:
        track_name = f"shasta2_anchors_{args.target_ref}" if args.target_ref else "shasta2_anchors"
        bed_f.write(f'track name="{track_name}" itemRgb="On"\n')
        tsv_f.write("\t".join(tsv_header) + "\n")

        for rec in all_records:
            is_mapped = rec["ref_chrom"] != "."
            if args.primary_only and is_mapped and rec["aln_type"] != "P":
                n_nonprimary_dropped += 1
                continue
            if args.primary_only and is_mapped:
                n_primary_kept += 1

            tsv_f.write("\t".join(str(x) for x in [
                args.chunk_id, rec["contig"], rec["anchor_id_raw"], rec["snarl_id"],
                rec["contig_start"], rec["contig_end"],
                rec["step_in"], rec["step_out"],
                rec["cov_in"], rec["cov_out"],
                rec["length_in"], rec["length_out"],
                rec["ref_chrom"], rec["ref_start"], rec["ref_end"],
                rec["aln_strand"], rec["aln_type"], rec["mapq"],
                rec["anchor_name"],
            ]) + "\n")

            if is_mapped:
                key = (rec["contig"], rec["anchor_id_raw"], rec["contig_start"])
                try:
                    mq = int(rec["mapq"])
                except (ValueError, TypeError):
                    mq = -1
                color = "0,0,255" if mq == best_mapq[key] else "255,0,0"
                # Step/coverage in/out are shown with "-" for empty (terminal anchors).
                s_in  = rec["step_in"]  if rec["step_in"]  != "" else "-"
                s_out = rec["step_out"] if rec["step_out"] != "" else "-"
                c_in  = rec["cov_in"]   if rec["cov_in"]   != "" else "-"
                c_out = rec["cov_out"]  if rec["cov_out"]  != "" else "-"
                # snarl = the numeric snarl_id the anchor belongs to (from the vg-anchors
                # sizes TSV via --anchor-snarl-tsv). "-" when there is no mapping (e.g.
                # shasta2-default, which has no vg-anchors snarls).
                snarl = rec["snarl_id"] if rec["snarl_id"] not in ("", ".") else "-"
                # anchor_name is the resolved --anchors-from-json name/path directly (e.g. a
                # vg-call snarl@slot@node string); "-" when no --anchors-from-json was given.
                aname = rec["anchor_name"] if rec["anchor_name"] not in ("", ".") else "-"
                label = (f"{rec['anchor_id_raw']}|{rec['contig']}|snarl={snarl}|name={aname}|"
                         f"step{s_in}->{s_out}|cov={c_in}->{c_out}|{rec['aln_type']}")
                bed_f.write("\t".join(str(x) for x in [
                    rec["ref_chrom"], rec["ref_start"], rec["ref_end"],
                    label, mq, rec["aln_strand"],
                    rec["ref_start"], rec["ref_end"], color,
                ]) + "\n")

    if args.primary_only:
        print(f"  --primary-only: kept {n_primary_kept} primary, "
              f"dropped {n_nonprimary_dropped} non-primary", file=sys.stderr)

    print(f"\nWrote: {args.out_tsv}", file=sys.stderr)
    print(f"Wrote: {args.out_bed}", file=sys.stderr)


if __name__ == "__main__":
    main()
