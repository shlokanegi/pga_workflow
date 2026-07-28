#!/usr/bin/env python3
"""
Compare each anchor's 2-bp (or k-bp) sequence on the assembled contig to the
truth-reference sequence at its projected position.

Hypothesis being tested: with k=2 shasta2 anchors, the anchor's k bp are locked
into the assembled contig at the step boundary regardless of read consensus. If
the anchor sequence (from the input graph) disagrees with truth at that locus,
you get a guaranteed mismatch right at the anchor position — visible in IGV as
mismatches landing exactly on anchor BED features.

Inputs:
  --tsv             TSV produced by anchors_to_ref_bed_for_shasta2.py
  --assembly-fasta  the shasta2 Assembly-Final.fasta (its contig names must
                    match the TSV's 'contig' column = shasta2 SegmentId)
  --truth-fasta     diploid truth (e.g. hg002v1.1.fasta) with *_MATERNAL /
                    *_PATERNAL chromosomes

For each anchor row with a successful ref projection (ref_chrom != "."):
  contig_seq = assembly[contig][contig_start:contig_end]
  truth_seq  = truth[ref_chrom][ref_start:ref_end]
  When aln_strand == '-', truth_seq is reverse-complemented before comparison
  (PAF strand '-' means the contig was RC'd to align — so truth in forward
   orientation is the RC of what the contig spells in forward orientation).

Outputs:
  --out-tsv         per-anchor verdict TSV (one row per checked anchor)
  stderr summary:   counts of match / mismatch / undefined, mismatch breakdown
"""

import argparse
import csv
import os
import sys
from collections import Counter, defaultdict


_RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def rc(s):
    return s.translate(_RC_TABLE)[::-1]


def load_fasta_random_access(path):
    """Return a pysam.FastaFile-like object. Uses pysam if available; otherwise
    falls back to a minimal in-memory FASTA reader. The in-memory path is fine
    for the truth genome (~3 GB) on a node with enough RAM, but pysam is faster
    and lighter — install it (pip install pysam) if needed.
    """
    try:
        import pysam
        return pysam.FastaFile(path)
    except ImportError:
        print(f"pysam not installed; loading {path} into RAM (slower)",
              file=sys.stderr)
        seqs = {}
        name = None
        chunks = []
        with open(path) as f:
            for line in f:
                if line.startswith(">"):
                    if name is not None:
                        seqs[name] = "".join(chunks)
                    name = line[1:].split()[0]
                    chunks = []
                else:
                    chunks.append(line.strip())
        if name is not None:
            seqs[name] = "".join(chunks)
        class _DictFasta:
            def __init__(self, d): self._d = d
            def fetch(self, ref, start, end):
                s = self._d.get(ref)
                if s is None:
                    raise KeyError(ref)
                return s[start:end]
            def close(self): pass
            @property
            def references(self): return list(self._d.keys())
        return _DictFasta(seqs)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tsv", required=True,
                    help="TSV from anchors_to_ref_bed_for_shasta2.py")
    ap.add_argument("--assembly-fasta", required=True,
                    help="Assembled contig FASTA whose names match the TSV 'contig' column.")
    ap.add_argument("--truth-fasta", required=True,
                    help="Truth reference FASTA (e.g. hg002v1.1.fasta).")
    ap.add_argument("--out-tsv", required=True,
                    help="Per-anchor verdict TSV.")
    ap.add_argument("--primary-only", action="store_true",
                    help="Only check anchors whose alignment is primary (aln_type='P').")
    ap.add_argument("--min-mapq", type=int, default=0,
                    help="Skip anchors with mapq < this (default 0).")
    ap.add_argument("--max-rows", type=int, default=None,
                    help="(optional) Process only the first N qualifying rows.")
    ap.add_argument("--region", default=None,
                    help="(optional) Only check anchors landing in CHROM:START-END "
                         "on the truth reference. E.g. chr1_MATERNAL:104507000-104525000.")
    args = ap.parse_args()

    region_filter = None
    if args.region:
        try:
            chrom_part, range_part = args.region.split(":")
            rs, re_ = range_part.replace(",", "").split("-")
            region_filter = (chrom_part, int(rs), int(re_))
            print(f"Region filter active: {chrom_part}:{rs}-{re_}", file=sys.stderr)
        except ValueError:
            ap.error(f"--region must be CHROM:START-END, got {args.region!r}")

    print(f"Opening assembly FASTA: {args.assembly_fasta}", file=sys.stderr)
    asm = load_fasta_random_access(args.assembly_fasta)
    print(f"Opening truth FASTA:    {args.truth_fasta}", file=sys.stderr)
    truth = load_fasta_random_access(args.truth_fasta)

    n_total = n_checked = 0
    n_match = n_substitution = n_indel = 0
    n_skip_unmapped = n_skip_nonprimary = n_skip_lowmq = n_skip_region = 0
    n_err_contig_seq = n_err_truth_seq = 0
    sub_pairs = Counter()                # (contig_kbp, truth_kbp_oriented) -> count, same-length only
    per_anchor_id = defaultdict(lambda: {"match": 0, "substitution": 0, "indel": 0})

    os.makedirs(os.path.dirname(args.out_tsv) or ".", exist_ok=True)
    with open(args.tsv) as fin, open(args.out_tsv, "w") as fout:
        reader = csv.DictReader(fin, delimiter="\t")
        out_cols = [
            "contig", "anchor_id_raw", "contig_start", "contig_end",
            "ref_chrom", "ref_start", "ref_end", "aln_strand", "aln_type", "mapq",
            "contig_seq", "truth_seq_fwd", "truth_seq_oriented",
            "match", "reason",
        ]
        fout.write("\t".join(out_cols) + "\n")

        for row in reader:
            n_total += 1
            if args.max_rows is not None and n_checked >= args.max_rows:
                break

            if row.get("ref_chrom", ".") == "." or not row.get("ref_chrom"):
                n_skip_unmapped += 1
                continue
            if args.primary_only and row.get("aln_type") != "P":
                n_skip_nonprimary += 1
                continue
            try:
                mapq = int(row.get("mapq", "."))
            except ValueError:
                mapq = -1
            if mapq < args.min_mapq:
                n_skip_lowmq += 1
                continue

            try:
                c_start = int(row["contig_start"]); c_end = int(row["contig_end"])
                r_start = int(row["ref_start"]);    r_end = int(row["ref_end"])
            except (KeyError, ValueError):
                continue

            contig = row["contig"]
            ref_chrom = row["ref_chrom"]
            strand = row.get("aln_strand", "+")

            if region_filter is not None:
                rc_chrom, rc_lo, rc_hi = region_filter
                if ref_chrom != rc_chrom or r_end <= rc_lo or r_start >= rc_hi:
                    n_skip_region += 1
                    continue

            # Pull sequences.
            try:
                contig_seq = asm.fetch(contig, c_start, c_end).upper()
            except (KeyError, OSError, ValueError) as e:
                n_err_contig_seq += 1
                _write_row(fout, out_cols, row, "", "", "", "ERR",
                           f"assembly fetch failed: {e}")
                continue
            try:
                truth_seq_fwd = truth.fetch(ref_chrom, r_start, r_end).upper()
            except (KeyError, OSError, ValueError) as e:
                n_err_truth_seq += 1
                _write_row(fout, out_cols, row, contig_seq, "", "", "ERR",
                           f"truth fetch failed: {e}")
                continue

            truth_seq_oriented = rc(truth_seq_fwd) if strand == "-" else truth_seq_fwd

            n_checked += 1
            if len(contig_seq) != len(truth_seq_oriented):
                # Anchor straddles an indel in the alignment — the projection's ref
                # span has a different length than the contig anchor span. Not the
                # "anchor bp is wrong" signal — it's an indel ERROR near the anchor.
                verdict = "indel"
                n_indel += 1
                reason = f"indel_near_anchor (contig={len(contig_seq)}bp vs truth={len(truth_seq_oriented)}bp)"
            elif contig_seq == truth_seq_oriented:
                verdict = "match"
                n_match += 1
                reason = ""
            else:
                verdict = "substitution"
                n_substitution += 1
                reason = "anchor_bp_disagrees_with_truth"
                sub_pairs[(contig_seq, truth_seq_oriented)] += 1

            per_anchor_id[row.get("anchor_id_raw", "")][verdict] += 1

            _write_row(fout, out_cols, row, contig_seq, truth_seq_fwd,
                       truth_seq_oriented, verdict, reason)

    asm.close()
    truth.close()

    print("", file=sys.stderr)
    print(f"=== summary ===", file=sys.stderr)
    print(f"Total TSV rows:           {n_total:,}", file=sys.stderr)
    print(f"Checked:                  {n_checked:,}", file=sys.stderr)
    print(f"  match:                  {n_match:,}  "
          f"({100.0*n_match/max(n_checked,1):.3f}%)", file=sys.stderr)
    print(f"  substitution mismatch:  {n_substitution:,}  "
          f"({100.0*n_substitution/max(n_checked,1):.3f}%)  <- anchor bp disagrees with truth",
          file=sys.stderr)
    print(f"  indel near anchor:      {n_indel:,}  "
          f"({100.0*n_indel/max(n_checked,1):.3f}%)  <- length differs (indel in alignment)",
          file=sys.stderr)
    print(f"Skipped — unmapped:       {n_skip_unmapped:,}", file=sys.stderr)
    if args.primary_only:
        print(f"Skipped — non-primary:    {n_skip_nonprimary:,}", file=sys.stderr)
    if args.min_mapq > 0:
        print(f"Skipped — mapq<{args.min_mapq}:       {n_skip_lowmq:,}",
              file=sys.stderr)
    if region_filter is not None:
        print(f"Skipped — outside region: {n_skip_region:,}", file=sys.stderr)
    if n_err_contig_seq or n_err_truth_seq:
        print(f"Errors — assembly fetch:  {n_err_contig_seq:,}", file=sys.stderr)
        print(f"Errors — truth fetch:     {n_err_truth_seq:,}", file=sys.stderr)

    if sub_pairs:
        print("\nTop 10 substitution patterns (contig_seq -> truth_seq_oriented):",
              file=sys.stderr)
        for (c, t), n in sub_pairs.most_common(10):
            print(f"  {c!s:<6s} vs {t!s:<6s}  {n:>6,}", file=sys.stderr)

    # Per-anchor-id breakdown — same anchor ID hitting substitution in MULTIPLE
    # contig instances is the smoking gun that the anchor SEQUENCE is wrong.
    worst = sorted(
        ((aid, d["substitution"], d["indel"], d["match"])
         for aid, d in per_anchor_id.items() if d["substitution"] > 0),
        key=lambda x: (-x[1], x[0]),
    )[:10]
    if worst:
        print("\nTop 10 anchor IDs with most substitution mismatches "
              "(sub / indel / match):", file=sys.stderr)
        for aid, sub, ind, ok in worst:
            print(f"  {aid:<14s}  {sub:>4d} / {ind:<4d} / {ok:<4d}", file=sys.stderr)

    print(f"\nWrote {args.out_tsv}", file=sys.stderr)


def _write_row(fout, cols, row, contig_seq, truth_seq_fwd, truth_seq_oriented,
               match, reason):
    fout.write("\t".join([
        row.get("contig", ""), row.get("anchor_id_raw", ""),
        row.get("contig_start", ""), row.get("contig_end", ""),
        row.get("ref_chrom", ""), row.get("ref_start", ""), row.get("ref_end", ""),
        row.get("aln_strand", ""), row.get("aln_type", ""), row.get("mapq", ""),
        contig_seq, truth_seq_fwd, truth_seq_oriented, match, reason,
    ]) + "\n")


if __name__ == "__main__":
    main()
