#!/usr/bin/env python3
"""
clip_censat_from_paf.py

Clips alignment segments that overlap centromeric satellite (CenSat) regions
from PAF files, producing a filtered PAF with updated coordinates, CIGAR (cg),
and cs tags.

Contigs that are clipped are renamed to encode the retained query region:
    {original_name}::clip_{qstart}_{qend}

Usage:
    python clip_censat_from_paf.py input.paf censat.bed -o output.paf
"""

import sys
import argparse
from collections import defaultdict
from bisect import bisect_left, bisect_right


def parse_args():
    parser = argparse.ArgumentParser(
        description="Clip censat-overlapping regions from PAF alignments"
    )
    parser.add_argument("paf", help="Input PAF file")
    parser.add_argument("censat_bed", help="CenSat regions BED file")
    parser.add_argument("-o", "--output", required=True, help="Output PAF file")
    parser.add_argument(
        "--min-aligned-length",
        type=int,
        default=1000,
        help="Minimum alignment block length after clipping to keep (default: 1000)",
    )
    parser.add_argument(
        "--skip-chrs",
        type=str,
        default=None,
        help="Comma-separated list of chromosomes to skip (e.g. chrX,chrY,chrM). "
             "Matches both exact names and names with suffixes like _MATERNAL, _PATERNAL.",
    )
    parser.add_argument(
        "--flanks",
        type=int,
        default=0,
        help="Extend each censat region by this many bases on both sides (default: 0).",
    )
    return parser.parse_args()


def build_skip_chrs_set(skip_chrs_str):
    """
    Build a set of chromosome base names to skip.
    E.g. 'chrX,chrY' -> {'chrX', 'chrY'}
    """
    if not skip_chrs_str:
        return set()
    return set(s.strip() for s in skip_chrs_str.split(",") if s.strip())


def should_skip_chrom(tname, skip_chrs):
    """
    Check if tname matches any chromosome in skip_chrs.
    Handles suffixed names like chrX_MATERNAL, chrX_PATERNAL.
    Matches if tname equals a skip chr exactly, or if tname starts with
    a skip chr followed by '_'.
    """
    if not skip_chrs:
        return False
    for chrom in skip_chrs:
        if tname == chrom or tname.startswith(chrom + "_"):
            return True
    return False


# ---------------------------------------------------------------------------
# CenSat BED loading
# ---------------------------------------------------------------------------

def load_censat_bed(bed_file, flanks=0):
    """Load censat regions from BED file, extend by flanks, merge overlapping, index by chrom."""
    regions = defaultdict(list)
    with open(bed_file) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("track"):
                continue
            parts = line.split("\t")
            chrom = parts[0]
            start = max(0, int(parts[1]) - flanks)
            end = int(parts[2]) + flanks
            regions[chrom].append((start, end))
    # Sort and merge
    for chrom in regions:
        regions[chrom] = merge_intervals(sorted(regions[chrom]))
    return regions


def merge_intervals(intervals):
    if not intervals:
        return []
    merged = [list(intervals[0])]
    for start, end in intervals[1:]:
        if start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return merged


def get_non_censat_intervals(tstart, tend, censat_list):
    """
    Given alignment target interval [tstart, tend) and sorted censat intervals,
    return the non-censat portions as list of (start, end).
    """
    if not censat_list:
        return [(tstart, tend)]

    # Find relevant censat intervals using binary search on starts
    starts = [c[0] for c in censat_list]
    # First censat that could overlap: its end > tstart
    # Last censat that could overlap: its start < tend
    result = []
    current = tstart
    for cs, ce in censat_list:
        if ce <= current:
            continue
        if cs >= tend:
            break
        if cs > current:
            result.append((current, min(cs, tend)))
        current = max(current, ce)
    if current < tend:
        result.append((current, tend))
    return result


# ---------------------------------------------------------------------------
# CIGAR parsing / reconstruction
# ---------------------------------------------------------------------------

def parse_cigar(cg_str):
    """Parse extended CIGAR string into list of (length, op) tuples.
    Ops: '=' (match), 'X' (mismatch), 'I' (insertion), 'D' (deletion).
    """
    ops = []
    num = 0
    for c in cg_str:
        if c.isdigit():
            num = num * 10 + int(c)
        else:
            ops.append((num, c))
            num = 0
    return ops


def cigar_to_string(ops):
    return "".join(f"{length}{op}" for length, op in ops)


def ref_consumed(op):
    """Does this CIGAR op consume reference bases?"""
    return op in ("=", "X", "D")


def query_consumed(op):
    """Does this CIGAR op consume query bases?"""
    return op in ("=", "X", "I")


# ---------------------------------------------------------------------------
# CS tag parsing / reconstruction
# ---------------------------------------------------------------------------

def parse_cs_short(cs_str):
    """
    Parse short-form cs tag into a list of operations.
    Each op is a dict with keys:
        'type': 'match' | 'mismatch' | 'ins' | 'del'
        'ref_len': bases consumed on reference
        'query_len': bases consumed on query
        'value': the raw representation (number for match, bases for others)
    """
    ops = []
    i = 0
    while i < len(cs_str):
        if cs_str[i] == ":":
            i += 1
            num = 0
            while i < len(cs_str) and cs_str[i].isdigit():
                num = num * 10 + int(cs_str[i])
                i += 1
            ops.append(
                {"type": "match", "ref_len": num, "query_len": num, "value": num}
            )
        elif cs_str[i] == "*":
            ref_base = cs_str[i + 1]
            query_base = cs_str[i + 2]
            ops.append(
                {
                    "type": "mismatch",
                    "ref_len": 1,
                    "query_len": 1,
                    "value": (ref_base, query_base),
                }
            )
            i += 3
        elif cs_str[i] == "+":
            i += 1
            seq = []
            while i < len(cs_str) and cs_str[i].isalpha():
                seq.append(cs_str[i])
                i += 1
            seq_str = "".join(seq)
            ops.append(
                {
                    "type": "ins",
                    "ref_len": 0,
                    "query_len": len(seq_str),
                    "value": seq_str,
                }
            )
        elif cs_str[i] == "-":
            i += 1
            seq = []
            while i < len(cs_str) and cs_str[i].isalpha():
                seq.append(cs_str[i])
                i += 1
            seq_str = "".join(seq)
            ops.append(
                {
                    "type": "del",
                    "ref_len": len(seq_str),
                    "query_len": 0,
                    "value": seq_str,
                }
            )
        else:
            i += 1
    return ops


def cs_op_to_string(op):
    if op["type"] == "match":
        return f":{op['value']}"
    elif op["type"] == "mismatch":
        return f"*{op['value'][0]}{op['value'][1]}"
    elif op["type"] == "ins":
        return f"+{op['value']}"
    elif op["type"] == "del":
        return f"-{op['value']}"


def cs_ops_to_string(ops):
    return "".join(cs_op_to_string(op) for op in ops)


# ---------------------------------------------------------------------------
# Core: clip an alignment to a target (reference) sub-interval
# ---------------------------------------------------------------------------

def clip_alignment_to_target_interval(cigar_ops, cs_ops, tstart, qstart, qlen,
                                       strand, clip_tstart, clip_tend):
    """
    Clip alignment so that only the portion mapping to [clip_tstart, clip_tend)
    on the reference is retained.

    Returns:
        new_cigar_ops, new_cs_ops, new_tstart, new_tend, new_qstart, new_qend,
        num_matches, num_mismatches, num_ins_bases, num_del_bases, block_len
        Or None if the clipped region is empty.
    """
    # Walk both cigar and cs in parallel, tracking target and query positions.
    # Both should describe the same alignment, so we walk cigar for coordinate
    # tracking and collect both.
    #
    # Strategy: expand everything to per-base operations is too slow for large
    # alignments. Instead, we walk operation by operation and split at boundaries.

    t_pos = tstart  # current target position
    # For + strand: q_pos starts at qstart, increases
    # For - strand: q_pos starts at qend (= qstart + total_query_consumed), decreases
    # We track query_consumed_so_far instead
    q_consumed = 0

    # We need to collect ops that fall within [clip_tstart, clip_tend) on target
    new_cigar = []
    new_cs = []

    # Stats
    num_matches = 0
    num_mismatches = 0
    num_ins_bases = 0
    num_del_bases = 0

    ci = 0  # cigar index
    si = 0  # cs index

    # We walk cigar ops. For each cigar op, we also advance through cs ops.
    # The cigar and cs should be consistent, so we process them together.

    # Actually, since cigar and cs represent the same alignment, it's easier
    # to walk them independently with the same target-position logic.
    # Let's walk cigar for cigar clipping, and cs for cs clipping, separately.

    new_cigar = _clip_cigar_ops(cigar_ops, tstart, clip_tstart, clip_tend)
    new_cs = _clip_cs_ops(cs_ops, tstart, clip_tstart, clip_tend)

    if not new_cigar:
        return None

    # Compute stats from new cigar
    num_matches = sum(l for l, op in new_cigar if op == "=")
    num_mismatches = sum(l for l, op in new_cigar if op == "X")
    num_ins_bases = sum(l for l, op in new_cigar if op == "I")
    num_del_bases = sum(l for l, op in new_cigar if op == "D")

    # Block length = ref bases consumed
    block_len = sum(l for l, op in new_cigar if ref_consumed(op))

    # Query bases consumed before clip_tstart and within clipped region
    q_before = _query_consumed_up_to_target(cigar_ops, tstart, clip_tstart)
    q_within = sum(l for l, op in new_cigar if query_consumed(op))

    # New target coords
    new_tstart_out = clip_tstart
    new_tend_out = clip_tstart + block_len

    # New query coords
    if strand == "+":
        new_qstart = qstart + q_before
        new_qend = qstart + q_before + q_within
    else:
        # For - strand: query coords go from qend backward
        # Original qend = qstart + total_query_consumed
        total_q = sum(l for l, op in cigar_ops if query_consumed(op))
        orig_qend = qstart + total_q
        new_qend = orig_qend - q_before
        new_qstart = orig_qend - q_before - q_within

    return (
        new_cigar, new_cs,
        new_tstart_out, new_tend_out,
        new_qstart, new_qend,
        num_matches, num_mismatches, num_ins_bases, num_del_bases,
        block_len,
    )


def _query_consumed_up_to_target(cigar_ops, tstart, target_pos):
    """Count query bases consumed before reaching target_pos on the reference."""
    t = tstart
    q = 0
    for length, op in cigar_ops:
        if t >= target_pos:
            break
        r = length if ref_consumed(op) else 0
        qc = length if query_consumed(op) else 0
        if r > 0 and t + r > target_pos:
            # Partial: only part of this op is before target_pos
            partial = target_pos - t
            if query_consumed(op):
                q += partial
            break
        t += r
        q += qc
    return q


def _clip_cigar_ops(cigar_ops, tstart, clip_tstart, clip_tend):
    """Extract cigar ops for the target interval [clip_tstart, clip_tend)."""
    t = tstart
    result = []
    for length, op in cigar_ops:
        r = length if ref_consumed(op) else 0
        qc = length if query_consumed(op) else 0

        op_tstart = t
        op_tend = t + r

        if r == 0:
            # Insertion: belongs to the position on its left in target coords
            # Include it if we're within the clip region
            if clip_tstart <= t < clip_tend:
                result.append((length, op))
            t += r
            continue

        # Check overlap with [clip_tstart, clip_tend)
        if op_tend <= clip_tstart:
            t += r
            continue
        if op_tstart >= clip_tend:
            break

        # There is overlap. Compute the overlapping portion.
        ov_start = max(op_tstart, clip_tstart)
        ov_end = min(op_tend, clip_tend)
        ov_len = ov_end - ov_start

        if op in ("=", "X", "D"):
            # These ops: each base is 1 ref + 1 query (for =/X) or 1 ref + 0 query (D)
            result.append((ov_len, op))
        # I ops handled above (r == 0)

        t += r

    # Merge adjacent same-type ops (e.g., two consecutive '=' runs)
    merged = []
    for length, op in result:
        if merged and merged[-1][1] == op and op in ("=", "D"):
            merged[-1] = (merged[-1][0] + length, op)
        else:
            merged.append((length, op))

    # Remove leading/trailing deletions (they don't contribute meaningful alignment)
    while merged and merged[0][1] == "D":
        merged.pop(0)
    while merged and merged[-1][1] == "D":
        merged.pop()

    return merged


def _clip_cs_ops(cs_ops, tstart, clip_tstart, clip_tend):
    """Extract cs ops for the target interval [clip_tstart, clip_tend)."""
    t = tstart
    result = []
    for op in cs_ops:
        r = op["ref_len"]
        op_tstart = t
        op_tend = t + r

        if r == 0:
            # Insertion: include if within clip region
            if clip_tstart <= t < clip_tend:
                result.append(op)
            t += r
            continue

        if op_tend <= clip_tstart:
            t += r
            continue
        if op_tstart >= clip_tend:
            break

        # Overlap
        ov_start = max(op_tstart, clip_tstart)
        ov_end = min(op_tend, clip_tend)
        ov_len = ov_end - ov_start

        if op["type"] == "match":
            result.append(
                {"type": "match", "ref_len": ov_len, "query_len": ov_len, "value": ov_len}
            )
        elif op["type"] == "mismatch":
            # Single base, fully within if we get here
            result.append(op)
        elif op["type"] == "del":
            # Clip the deletion sequence
            offset = ov_start - op_tstart
            clipped_seq = op["value"][offset : offset + ov_len]
            result.append(
                {"type": "del", "ref_len": ov_len, "query_len": 0, "value": clipped_seq}
            )
        t += r

    # Merge adjacent match ops
    merged = []
    for op in result:
        if merged and merged[-1]["type"] == "match" and op["type"] == "match":
            merged[-1] = {
                "type": "match",
                "ref_len": merged[-1]["ref_len"] + op["ref_len"],
                "query_len": merged[-1]["query_len"] + op["query_len"],
                "value": merged[-1]["value"] + op["value"],
            }
        else:
            merged.append(op)

    # Remove leading/trailing deletions
    while merged and merged[0]["type"] == "del":
        merged.pop(0)
    while merged and merged[-1]["type"] == "del":
        merged.pop()

    return merged


# ---------------------------------------------------------------------------
# PAF line parsing and writing
# ---------------------------------------------------------------------------

def parse_paf_line(line):
    """Parse a PAF line into fields and tags."""
    parts = line.rstrip("\n").split("\t")
    rec = {
        "qname": parts[0],
        "qlen": int(parts[1]),
        "qstart": int(parts[2]),
        "qend": int(parts[3]),
        "strand": parts[4],
        "tname": parts[5],
        "tlen": int(parts[6]),
        "tstart": int(parts[7]),
        "tend": int(parts[8]),
        "nmatch": int(parts[9]),
        "alen": int(parts[10]),
        "mapq": int(parts[11]),
        "tags": {},
        "tag_order": [],
    }
    for tag_str in parts[12:]:
        tag_parts = tag_str.split(":", 2)
        tag_name = tag_parts[0]
        tag_type = tag_parts[1]
        tag_val = tag_parts[2]
        rec["tags"][tag_name] = (tag_type, tag_val)
        rec["tag_order"].append(tag_name)
    return rec


def format_paf_line(rec):
    """Format a PAF record back to a line."""
    parts = [
        rec["qname"],
        str(rec["qlen"]),
        str(rec["qstart"]),
        str(rec["qend"]),
        rec["strand"],
        rec["tname"],
        str(rec["tlen"]),
        str(rec["tstart"]),
        str(rec["tend"]),
        str(rec["nmatch"]),
        str(rec["alen"]),
        str(rec["mapq"]),
    ]
    for tag_name in rec["tag_order"]:
        if tag_name in rec["tags"]:
            tag_type, tag_val = rec["tags"][tag_name]
            parts.append(f"{tag_name}:{tag_type}:{tag_val}")
    return "\t".join(parts)


# ---------------------------------------------------------------------------
# Main processing
# ---------------------------------------------------------------------------

def process_paf_record(rec, censat_regions, min_aligned_length):
    """
    Process one PAF alignment record. Clips censat regions and returns
    a list of new PAF records (may be 0 or more, since one alignment
    can be split into multiple non-censat pieces).
    """
    tname = rec["tname"]
    tstart = rec["tstart"]
    tend = rec["tend"]

    censat_list = censat_regions.get(tname, [])
    non_censat = get_non_censat_intervals(tstart, tend, censat_list)

    if not non_censat:
        return []

    # Check if alignment is entirely outside censat (no clipping needed)
    if len(non_censat) == 1 and non_censat[0][0] == tstart and non_censat[0][1] == tend:
        return [rec]

    # Parse CIGAR and cs
    cg_str = rec["tags"].get("cg", (None, None))[1]
    cs_str = rec["tags"].get("cs", (None, None))[1]

    if cg_str is None:
        # Cannot clip without CIGAR
        sys.stderr.write(
            f"WARNING: No cg tag for {rec['qname']}, skipping clipping\n"
        )
        return [rec]

    cigar_ops = parse_cigar(cg_str)
    cs_ops = parse_cs_short(cs_str) if cs_str else None

    results = []
    orig_qstart = rec["qstart"]
    orig_qend = rec["qend"]
    orig_qlen = rec["qlen"]

    for nc_start, nc_end in non_censat:
        clip_result = clip_alignment_to_target_interval(
            cigar_ops, cs_ops if cs_ops else [],
            tstart, rec["qstart"], rec["qlen"],
            rec["strand"],
            nc_start, nc_end,
        )
        if clip_result is None:
            continue

        (
            new_cig, new_cs,
            new_tstart, new_tend,
            new_qstart, new_qend,
            n_match, n_mismatch, n_ins, n_del,
            block_len,
        ) = clip_result

        # Skip very short alignments
        alen = block_len + n_ins  # alignment block length
        if alen < min_aligned_length:
            continue

        # Build new record
        new_rec = dict(rec)
        new_rec["tags"] = dict(rec["tags"])
        new_rec["tag_order"] = list(rec["tag_order"])

        # Rename contig if clipped
        if new_qstart != orig_qstart or new_qend != orig_qend:
            new_rec["qname"] = f"{rec['qname']}::clip_{new_qstart}_{new_qend}"

        new_rec["qstart"] = new_qstart
        new_rec["qend"] = new_qend
        # Update qlen to reflect the clipped contig length
        new_rec["qlen"] = new_qend - new_qstart
        new_rec["tstart"] = new_tstart
        new_rec["tend"] = new_tend
        new_rec["nmatch"] = n_match
        new_rec["alen"] = alen
        # mapq stays the same

        # Update tags
        new_cig_str = cigar_to_string(new_cig)
        new_rec["tags"]["cg"] = ("Z", new_cig_str)

        if cs_ops is not None and new_cs:
            new_cs_str = cs_ops_to_string(new_cs)
            new_rec["tags"]["cs"] = ("Z", new_cs_str)

        # Update NM (edit distance = mismatches + ins_bases + del_bases)
        nm = n_mismatch + n_ins + n_del
        new_rec["tags"]["NM"] = ("i", str(nm))

        # Update de (divergence = edit_distance / (matches + mismatches + ins_bases))
        aligned_qbases = n_match + n_mismatch + n_ins
        if aligned_qbases > 0:
            de = nm / aligned_qbases
            new_rec["tags"]["de"] = ("f", f"{de:.4f}")

        results.append(new_rec)

    return results


def main():
    args = parse_args()

    sys.stderr.write(f"Loading censat regions from {args.censat_bed}...\n")
    if args.flanks > 0:
        sys.stderr.write(f"Extending censat regions by {args.flanks} bp flanks on each side\n")
    censat_regions = load_censat_bed(args.censat_bed, flanks=args.flanks)
    total_regions = sum(len(v) for v in censat_regions.values())
    sys.stderr.write(f"Loaded {total_regions} censat regions across {len(censat_regions)} chromosomes\n")

    skip_chrs = build_skip_chrs_set(args.skip_chrs)
    if skip_chrs:
        sys.stderr.write(f"Skipping chromosomes: {', '.join(sorted(skip_chrs))}\n")

    total_in = 0
    total_out = 0
    total_skipped_censat = 0
    total_skipped_chrom = 0
    total_clipped = 0

    with open(args.paf) as fin, open(args.output, "w") as fout:
        for line in fin:
            if not line.strip():
                continue
            total_in += 1
            rec = parse_paf_line(line)

            # Skip alignments to excluded chromosomes
            if should_skip_chrom(rec["tname"], skip_chrs):
                total_skipped_chrom += 1
                continue

            new_recs = process_paf_record(rec, censat_regions, args.min_aligned_length)

            if not new_recs:
                total_skipped_censat += 1
                continue

            for new_rec in new_recs:
                if new_rec is not rec:
                    # Was clipped or split
                    total_clipped += 1
                fout.write(format_paf_line(new_rec) + "\n")
                total_out += 1

    sys.stderr.write(f"\nDone.\n")
    sys.stderr.write(f"  Input alignments:    {total_in}\n")
    sys.stderr.write(f"  Output alignments:   {total_out}\n")
    sys.stderr.write(f"  Skipped (chrom):     {total_skipped_chrom}\n")
    sys.stderr.write(f"  Skipped (censat):    {total_skipped_censat}\n")
    sys.stderr.write(f"  Clipped/split:       {total_clipped}\n")


if __name__ == "__main__":
    main()