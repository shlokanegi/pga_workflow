#!/usr/bin/env python3
"""Step 2b: per-leaf-snarl diagnostic signals, to explain WHY a method anchored a site or did not.

The comparison says which sites each method anchored. This says what the snarl looked like, so
"vg-anchors missed 20,090 leaf snarls" can be answered rather than just stated.

THE KEY THAT MAKES THIS POSSIBLE
--------------------------------
vg-anchors' per-snarl signal files (coverage, allelic coverage, variant type, reliability) are
keyed by chunk-local `snarl_id`. An UNANCHORED snarl has no anchor row, so there is no obvious
way to recover its snarl_id -- which is exactly the population we need to diagnose.

`subgraph.forward_dict.csv` closes that gap: its ROW INDEX (1-based) IS the snarl_id. Verified
against subgraph.sizes.tsv across all three chr20 chunks -- 189,693 of 189,693 agree, zero
disagreements. So every leaf snarl, anchored or not, gets an id and joins to every signal file.

SIGNALS EMITTED (all per leaf snarl)
------------------------------------
  n_interior          interior nodes between the boundaries -- snarl complexity
  coverage            reads crossing the snarl (snarl_coverage.jsonl)
  n_alleles           distinct alleles observed (snarl_allelic_coverage.jsonl)
  allele_cov_min/max  depth of the thinnest / deepest allele
  variant_type        SNP / MNP / INDEL
  zygosity            1 = hom, >=2 = het
  is_reliable         vg-anchors' own reliability verdict
  n_candidate_anchors rows this snarl has in subgraph.sizes.tsv, i.e. anchors PROPOSED before
                      reads were matched to them
  max/min_anchor_len  candidate anchor lengths in bp
  reached_extended    whether any candidate survived into sizes.extended.tsv
  last_stage          the LAST pipeline stage this snarl still had an anchor in

`last_stage` is the one that explains a miss. vg-anchors writes its intermediate anchor tables to
disk, so a snarl can be followed through the funnel and the step that dropped it named:

    proposed      subgraph.sizes.tsv                     every leaf snarl starts here
    seq_matched   ...sizes.seq_matched.tsv               survived matching reads to alleles
    pre_reliable  ...sizes.pre_reliable.tsv              survived into the reliability stage
    extended      ...sizes.extended.tsv                  final -- this is an anchored site

A snarl whose last_stage is `pre_reliable` was NOT missed for want of reads or an anchor: it had
one, and the reliability filter removed it.
"""
import argparse
import csv
import gzip
import json
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from snarl_key import canonical_key, key_from_pair  # noqa: E402

COLS = ["site_key", "chunk", "snarl_id", "n_interior", "coverage", "n_alleles",
        "allele_cov_min", "allele_cov_max", "variant_type", "zygosity", "is_reliable",
        "n_candidate_anchors", "max_anchor_len", "min_anchor_len", "reached_extended",
        "last_stage"]

# in pipeline order; the last one a snarl appears in is its last_stage
STAGE_FILES = [("proposed", "subgraph.sizes.tsv"),
               ("seq_matched", "subgraph.anchors.json.subgraph.sizes.seq_matched.tsv"),
               ("pre_reliable", "subgraph.anchors.json.subgraph.sizes.pre_reliable.tsv"),
               ("extended", "subgraph.anchors.json.subgraph.sizes.extended.tsv")]


def stage_snarl_ids(path):
    """snarl_ids with at least one anchor row in this stage file. Rows whose snarl_id carries a
    '#' are RBH/hom anchors, which are not the snarl's own anchor, so they do not count."""
    out = set()
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        if "snarl_id" not in h:
            return out
        i_s = h.index("snarl_id")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > i_s and f[i_s].isdigit():
                out.add(f[i_s])
    return out


def load_json(path):
    if not os.path.exists(path):
        return {}
    with open(path) as fh:
        return json.load(fh)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--region-dir", required=True)
    ap.add_argument("--chunks", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    chunks = [c.strip() for c in args.chunks.split(",") if c.strip()]
    os.makedirs(args.out_dir, exist_ok=True)
    out_path = os.path.join(args.out_dir, "site_diagnostics.tsv.gz")

    stats = Counter()
    seen = set()
    with gzip.open(out_path, "wt") as out:
        out.write("\t".join(COLS) + "\n")
        for chunk in chunks:
            adir = os.path.join(args.region_dir, str(chunk), "anchors")
            cov = load_json(os.path.join(adir, "subgraph.anchors.json.snarl_coverage.jsonl"))
            acov = load_json(os.path.join(adir,
                                          "subgraph.anchors.json.snarl_allelic_coverage.jsonl"))
            vtype = load_json(os.path.join(adir,
                                           "subgraph.anchors.json.snarl_variant_type.jsonl"))

            zyg = {}
            rpath = os.path.join(adir, "subgraph.anchors.json.reliable_snarls.tsv")
            if os.path.exists(rpath):
                with open(rpath) as fh:
                    h = fh.readline().rstrip("\n").split("\t")
                    i = {n: j for j, n in enumerate(h)}
                    for line in fh:
                        f = line.rstrip("\n").split("\t")
                        if len(f) > i["zygosity"]:
                            zyg[f[i["snarl_id"]]] = (f[i["zygosity"]],
                                                     f[i["is_reliable"]].strip())

            # candidate anchors proposed before read matching
            cand = {}
            with open(os.path.join(adir, "subgraph.sizes.tsv")) as fh:
                h = fh.readline().rstrip("\n").split("\t")
                i_s, i_l = h.index("snarl_id"), h.index("Anchor_length")
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if len(f) <= i_l:
                        continue
                    try:
                        L = int(f[i_l])
                    except ValueError:
                        continue
                    e = cand.setdefault(f[i_s], [0, 0, 10 ** 9])
                    e[0] += 1
                    e[1] = max(e[1], L)
                    e[2] = min(e[2], L)

            # follow each snarl through the pipeline; the last stage it appears in explains
            # a miss far better than any property of the snarl itself
            last = {}
            for stage, fname in STAGE_FILES:
                for sid in stage_snarl_ids(os.path.join(adir, fname)):
                    last[sid] = stage
            reached = {sid for sid, st in last.items() if st == "extended"}

            # forward_dict: row index IS the snarl_id (see module docstring)
            with open(os.path.join(adir, "subgraph.forward_dict.csv")) as fh:
                for idx, row in enumerate(csv.reader(fh), start=1):
                    if len(row) < 2:
                        continue
                    sid = str(idx)
                    key = key_from_pair(row[0].strip(), row[1].strip())
                    if key in seen:            # chunk overlap: first chunk wins
                        stats["overlap_skipped"] += 1
                        continue
                    seen.add(key)
                    n_int = len([x for x in ",".join(row[2:]).strip(" []").split(",")
                                 if x.strip()])
                    a = acov.get(sid) or {}
                    depths = [v for v in a.values() if isinstance(v, (int, float))]
                    z, isrel = zyg.get(sid, ("", ""))
                    c0 = cand.get(sid)
                    out.write("\t".join(map(str, [
                        key, chunk, sid, n_int,
                        cov.get(sid, ""), len(a) if a else "",
                        min(depths) if depths else "", max(depths) if depths else "",
                        vtype.get(sid, ""), z, isrel,
                        c0[0] if c0 else 0, c0[1] if c0 else "", c0[2] if c0 else "",
                        "yes" if sid in reached else "no",
                        last.get(sid, "never_proposed"),
                    ])) + "\n")
                    stats["rows"] += 1

    sys.stderr.write(f"wrote {out_path}\n")
    for k in sorted(stats):
        sys.stderr.write(f"  {k:20} {stats[k]:,}\n")


if __name__ == "__main__":
    main()
