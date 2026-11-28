#!/usr/bin/env python3
"""
Low-complexity anchor pruning using shasta2's own complexity functions.

Runs INSIDE the shasta2 container (needs `import shasta2` for the two
Paolo-provided, python-callable checks):

  * shasta2.countExactRepeatCopies(period, sequence)
        -> number of exact tandem-repeat copies of the given period.
           Flag as repeat if  count > repeat_thresholds[period-1].
  * shasta2.countDistinctSubkmers(subKmerLength, sequence)
        -> number of distinct sub-k-mers of the given length present.
           Flag as low-complexity if  count < distinct_thresholds[subKmerLength-1].

(These mirror the checks shasta2 applies internally to candidate anchors in
Anchor.cpp; internally the sequence goes through a shasta2::Kmer, so the
sequence length is capped at 128 -> here 2*k <= 128, i.e. k <= 64.)

For every anchor we take its point offset on each read and expand it by `k`
on both sides (a 2k window), reverse-complementing strand-1 reads so all
windows are on the anchor's strand. Each window is classified low-complexity
if EITHER check fires. If the fraction of full-window reads that are
low-complexity exceeds --flag-frac, the anchor is marked for pruning and
removed from the output JSON.

Input/Output JSON is the shasta2 external-anchors array:
    [ [ "<anchor_path>", [ [read_id, strand, pos, pos], ... ] ], ... ]

A per-anchor stats TSV is written (--report), joined to the snarl the anchor
belongs to (from the extended sizes TSV) and that snarl's reliability metrics
(from reliable_snarls.tsv), so a low-complexity anchor that sits in a reliably
phased snarl can be reviewed (and, with --keep-reliable, protected).
"""

import argparse
import json
import sys

import shasta2  # provided by the container; countExactRepeatCopies / countDistinctSubkmers

# JSON read-entry field indices.
READ_ID, STRAND, POS = 0, 1, 2

_COMP = str.maketrans("ACGTacgt", "TGCATGCA")


def revcomp(s):
    return s.translate(_COMP)[::-1]


def oriented_window(seq, strand, pos, k):
    """2k-bp window centered on the anchor point `pos`, on the anchor's strand.

    `pos` is in oriented-read coordinates (shasta2 convention). A full window
    needs k bases on each side; returns None if the read is too short there
    (edge/truncated) or the window contains a non-ACGT base (ambiguous)."""
    L = len(seq)
    if pos < k or pos + k > L:
        return None
    if strand == 0:
        win = seq[pos - k: pos + k]
    else:
        # oriented = revcomp(seq); oriented[pos-k:pos+k] == revcomp(seq[L-pos-k:L-pos+k])
        win = revcomp(seq[L - pos - k: L - pos + k])
    win = win.upper()
    if any(c not in "ACGT" for c in win):
        return None
    return win


def window_is_low_complexity(win, repeat_thresholds, distinct_thresholds):
    """True if either shasta2 check fires on the window."""
    for i, thr in enumerate(repeat_thresholds):
        period = i + 1
        if shasta2.countExactRepeatCopies(period, win) > thr:
            return True
    for i, thr in enumerate(distinct_thresholds):
        sub_len = i + 1
        if shasta2.countDistinctSubkmers(sub_len, win) < thr:
            return True
    return False


def load_read_seqs(fasta_path, needed):
    """Stream the FASTA once, keeping only sequences whose id is in `needed`.
    Read id = first whitespace-delimited token of the header."""
    seqs = {}
    cur_id = None
    keep = False
    chunks = []
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                if keep and cur_id is not None:
                    seqs[cur_id] = "".join(chunks)
                cur_id = line[1:].split()[0]
                keep = cur_id in needed
                chunks = []
            elif keep:
                chunks.append(line.strip())
        if keep and cur_id is not None:
            seqs[cur_id] = "".join(chunks)
    return seqs


def load_anchor_to_snarl(sizes_tsv):
    """Anchor_path -> snarl_id from the extended sizes TSV.
    Columns: Sentinel_node, snarl_id, Anchor_length, Anchor_pos_in_ref_path,
    Anchor_path, ..."""
    m = {}
    if not sizes_tsv:
        return m
    with open(sizes_tsv) as f:
        header = f.readline().rstrip("\n").split("\t")
        try:
            i_snarl = header.index("snarl_id")
            i_anchor = header.index("Anchor_path")
        except ValueError:
            return m
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) > max(i_snarl, i_anchor):
                m[cols[i_anchor]] = cols[i_snarl]
    return m


def load_reliable_snarls(tsv):
    """snarl_id -> {zygosity, is_reliable, corrected_pvalue} from reliable_snarls.tsv."""
    m = {}
    if not tsv:
        return m
    with open(tsv) as f:
        header = f.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if not cols or cols == [""]:
                continue
            sid = cols[idx["snarl_id"]]
            m[sid] = {
                "zygosity": cols[idx["zygosity"]] if "zygosity" in idx else "",
                "is_reliable": cols[idx["is_reliable"]] if "is_reliable" in idx else "",
                "corrected_pvalue": cols[idx["corrected_pvalue"]] if "corrected_pvalue" in idx else "",
            }
    return m


def load_snarl_json(path):
    """snarl_id -> value dict (snarl_coverage / snarl_variant_type jsonl are plain dicts)."""
    if not path:
        return {}
    try:
        with open(path) as f:
            return {str(k): v for k, v in json.load(f).items()}
    except Exception:
        return {}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="input_path", required=True,
                    help="input anchors JSON (extended.pre-pruning.jsonl)")
    ap.add_argument("--out", dest="output_path", required=True,
                    help="output pruned anchors JSON (extended.jsonl)")
    ap.add_argument("--reads-fasta", required=True, help="chunk subregion reads FASTA")
    ap.add_argument("--k", type=int, default=35,
                    help="expand each side by k bp -> 2k window (default 35; needs 2k<=128)")
    ap.add_argument("--repeat-thresholds", default="8,3,3,3,3",
                    help="max exact-repeat copies per period 1,2,... (default 8,3,3,3,3)")
    ap.add_argument("--distinct-thresholds", default="4,12,24",
                    help="min distinct sub-k-mers per length 1,2,... (default 4,12,24)")
    ap.add_argument("--flag-frac", type=float, default=0.5,
                    help="prune if > this fraction of full-window reads are low-complexity (default 0.5)")
    ap.add_argument("--min-reads", type=int, default=2,
                    help="need at least this many full-window reads to judge an anchor (default 2)")
    ap.add_argument("--sizes-tsv", default=None,
                    help="extended sizes TSV for Anchor_path->snarl_id")
    ap.add_argument("--reliable-snarls", default=None,
                    help="reliable_snarls.tsv for snarl reliability metrics")
    ap.add_argument("--snarl-variant-type", default=None, help="snarl_variant_type.jsonl (optional)")
    ap.add_argument("--snarl-coverage", default=None, help="snarl_coverage.jsonl (optional)")
    ap.add_argument("--keep-reliable", action="store_true",
                    help="do NOT prune a low-complexity anchor if its snarl is_reliable is True")
    ap.add_argument("--report", default=None, help="per-anchor stats TSV")
    args = ap.parse_args()

    if 2 * args.k > 128:
        sys.exit(f"ERROR: 2*k = {2*args.k} exceeds the shasta2 Kmer limit of 128 (use k <= 64).")

    repeat_thresholds = [int(x) for x in args.repeat_thresholds.split(",") if x != ""]
    distinct_thresholds = [int(x) for x in args.distinct_thresholds.split(",") if x != ""]

    with open(args.input_path) as f:
        anchors = json.load(f)

    needed = set()
    for entry in anchors:
        for r in entry[1]:
            needed.add(r[READ_ID])
    read_seqs = load_read_seqs(args.reads_fasta, needed)

    anchor_to_snarl = load_anchor_to_snarl(args.sizes_tsv)
    reliable = load_reliable_snarls(args.reliable_snarls)
    variant_type = load_snarl_json(args.snarl_variant_type)
    coverage = load_snarl_json(args.snarl_coverage)

    kept = []
    rows = []
    n_pruned = 0

    for entry in anchors:
        anchor = entry[0]
        reads = entry[1]
        n_reads = len(reads)
        n_full = 0
        n_trunc = 0
        n_lc = 0
        for r in reads:
            seq = read_seqs.get(r[READ_ID])
            if seq is None:
                n_trunc += 1
                continue
            win = oriented_window(seq, int(r[STRAND]), int(r[POS]), args.k)
            if win is None:
                n_trunc += 1
                continue
            n_full += 1
            if window_is_low_complexity(win, repeat_thresholds, distinct_thresholds):
                n_lc += 1

        frac = (n_lc / n_full) if n_full else 0.0

        snarl_id = anchor_to_snarl.get(anchor, "")
        rel = reliable.get(snarl_id, {})
        is_reliable = rel.get("is_reliable", "")

        if n_full < args.min_reads:
            prune = False
            reason = "insufficient_full_windows"
        elif frac > args.flag_frac:
            if args.keep_reliable and is_reliable == "True":
                prune = False
                reason = "low_complexity_but_reliable_snarl"
            else:
                prune = True
                reason = "low_complexity"
        else:
            prune = False
            reason = "ok"

        if prune:
            n_pruned += 1
        else:
            kept.append(entry)

        rows.append([
            anchor, snarl_id, n_reads, n_full, n_trunc, n_lc, f"{frac:.4f}",
            "prune" if prune else "keep", reason,
            rel.get("corrected_pvalue", ""), is_reliable, rel.get("zygosity", ""),
            variant_type.get(snarl_id, ""), coverage.get(snarl_id, ""),
        ])

    with open(args.output_path, "w") as f:
        json.dump(kept, f)

    print(f"[prune-shasta2] k={args.k} 2k-window flag-frac>{args.flag_frac} "
          f"anchors={len(anchors)} kept={len(kept)} pruned={n_pruned}", file=sys.stderr)

    if args.report:
        with open(args.report, "w") as f:
            f.write("anchor\tsnarl_id\tn_reads\tn_full_window\tn_truncated\t"
                    "n_low_complexity\tfrac_low_complexity\tdecision\treason\t"
                    "corrected_pvalue\tis_reliable\tzygosity\tsnarl_variant_type\tsnarl_coverage\n")
            for row in rows:
                f.write("\t".join(str(c) for c in row) + "\n")


if __name__ == "__main__":
    main()
