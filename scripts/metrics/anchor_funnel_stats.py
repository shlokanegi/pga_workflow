#!/usr/bin/env python3
"""
Count HOM vs HET anchors and sites at every stage of the vg-call filter funnel: raw -> mac
coverage filter -> gqn/rel filter -> (optionally) shasta2 AssemblyDetails-Final.csv. Answers
"how much real phasing signal is actually reaching the assembler" -- the question that mattered
in the vNEW investigation, where aggregate anchor counts looked fine but the assembly didn't.

ZYGOSITY: a snarl's zygosity is read off its SLOT COUNT (the vg-call anchor TSV header states
this directly): 1 distinct slot = homozygous, 2 = heterozygous. This is only valid when
hom-split is OFF (check the file's own #filters header line) -- with hom-split ON a homozygous
site is deliberately written as two slots carrying the same allele, and slot count alone can no
longer distinguish hom from het; use --raw-tsv's hom-split flag to catch this rather than
silently mislabelling.

STAGES: the raw TSV is stage 0. Every --stage NAME=PATH after that is a *.anchor_meta.tsv
sidecar from one filter step, IN APPLIED ORDER. A snarl's presence is checked directly in that
stage's own file -- this is not a "who dropped it" trace (see trace_variants_through_anchors.py
for that); it is a straight census of what's left at each point in the pipeline.

Pass --assembly-details to add a FINAL stage counting snarls that actually appear in shasta2's
AssemblyDetails-Final.csv (via the run's AnchorsFromJson.csv name mapping) -- the "reached the
assembler" vs "survived filtering" distinction matters, as vNEW showed.

OUTPUT: one row (to stdout and, with --out, a TSV) per pipeline, with hom/het ANCHOR and SITE
counts at each named stage. Designed to be merged into results/adhoc_comparison/both.tsv by
`label`, or read standalone.

USAGE
-----
  python3 anchor_funnel_stats.py --label v7adcff51f_mac10_gqn0.3_rel8.0 \\
      --raw-tsv .../anchors/HG002.chr20.ont.anchors.7adcff51f.tsv \\
      --stage "mac10=.../anchor_oriented_mac10/....anchor_meta.tsv" \\
      --stage "gqn0.3_rel8.0=.../anchor_oriented_mac10_gqn0.3_rel8.0/....anchor_meta.tsv" \\
      --run-dir .../shasta2_external_v7adcff51f_mac10_gqn0.3_rel8.0 \\
      --out results/adhoc_comparison/anchor_funnel.tsv --append
"""

import argparse
import csv
import gzip
import os
import sys
from collections import defaultdict


def open_maybe_gz(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def load_raw(raw_tsv):
    """-> (slots: snarl->set(slot), hom_split: bool). Reads only #filters + A rows."""
    slots = defaultdict(set)
    hom_split = None
    with open_maybe_gz(raw_tsv) as f:
        for line in f:
            if line.startswith("#filters"):
                hom_split = "hom-split=on" in line
                continue
            if not line.startswith("A\t"):
                continue
            p = line.rstrip("\n").split("\t")
            slots[p[2]].add(p[3])  # A  node  snarl  slot  ...
    if hom_split is None:
        sys.exit(f"ERROR: {raw_tsv} has no #filters header line -- cannot confirm hom-split "
                 f"state, and zygosity-by-slot-count is invalid if hom-split is on")
    return slots, hom_split


def load_stage(path):
    """-> snarl->set(slot), from a *.anchor_meta.tsv sidecar."""
    slots = defaultdict(set)
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            slots[r["snarl"]].add(r["slot"])
    return slots


def counts(slots):
    n_anchor = sum(len(v) for v in slots.values())
    # NOTE: this is slot-instances, not TSV row count (a slot can appear at 2 pins) -- see
    # count_rows for the row-level number, which is what "anchors" means elsewhere in this repo.
    n_site = len(slots)
    n_hom = sum(1 for v in slots.values() if len(v) == 1)
    n_het = sum(1 for v in slots.values() if len(v) >= 2)
    return n_site, n_hom, n_het, n_anchor


def count_rows_raw(raw_tsv):
    n = 0
    with open_maybe_gz(raw_tsv) as f:
        for line in f:
            if line.startswith("A\t"):
                n += 1
    return n


def count_rows_stage(path):
    with open(path) as f:
        return sum(1 for _ in f) - 1  # minus header


def load_assembly_snarls(run_dir):
    """snarls that appear in AssemblyDetails-Final.csv, via the run's AnchorsFromJson.csv."""
    afj = os.path.join(run_dir, "AnchorsFromJson.csv")
    details = os.path.join(run_dir, "ShastaRun", "AssemblyDetails-Final.csv")
    if not (os.path.exists(afj) and os.path.exists(details)):
        return None
    id_to_snarl_path = {}
    with open(afj) as f:
        for line in f:
            parts = line.rstrip("\n").split(",")
            if len(parts) < 3:
                continue
            path, fwd, rev = parts[0], parts[1], parts[2]
            if fwd.endswith("+"):
                id_to_snarl_path[fwd[:-1]] = path
            if rev.endswith("-"):
                id_to_snarl_path[rev[:-1]] = path
    used_ids = set()
    with open(details) as f:
        r = csv.DictReader(f)
        for row in r:
            for col in ("AnchorIdA", "AnchorIdB"):
                v = (row.get(col) or "").strip()
                if v:
                    used_ids.add(v[:-1] if v[-1] in "+-" else v)
    used_paths = {id_to_snarl_path[i] for i in used_ids if i in id_to_snarl_path}
    # anchor path is "<snarl>@s<slot>@n<node>" -- reduce to the snarl for a zygosity census
    slots = defaultdict(set)
    for p in used_paths:
        snarl = p.split("@")[0]
        slot = p.split("@s")[1].split("@")[0] if "@s" in p else "?"
        slots[snarl].add(slot)
    return slots


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--label", required=True, help="row label, matched to `label` in both.tsv")
    ap.add_argument("--raw-tsv", required=True)
    ap.add_argument("--stage", action="append", default=[], metavar="NAME=PATH",
                    help="filter stage NAME=<*.anchor_meta.tsv>, repeatable, IN APPLIED ORDER")
    ap.add_argument("--run-dir", default=None,
                    help="shasta2_external_* dir; adds a final 'in_assembly' stage via "
                         "AnchorsFromJson.csv + AssemblyDetails-Final.csv")
    ap.add_argument("--out", default=None)
    ap.add_argument("--append", action="store_true",
                    help="append to --out if it exists (matching header), instead of "
                         "overwriting -- use when building up one table across many configs")
    a = ap.parse_args()

    raw_slots, hom_split = load_raw(a.raw_tsv)
    if hom_split:
        print(f"# WARNING: {a.raw_tsv} has hom-split=ON -- slot count no longer distinguishes "
              f"hom from het (a hom site is deliberately written as 2 slots of the same "
              f"allele). Counts below will be wrong for this file.", file=sys.stderr)

    stages = [("raw", raw_slots, count_rows_raw(a.raw_tsv))]
    for spec in a.stage:
        if "=" not in spec:
            sys.exit(f"ERROR: --stage must be NAME=PATH, got {spec!r}")
        name, path = spec.split("=", 1)
        if not os.path.exists(path):
            sys.exit(f"ERROR: stage {name}: {path} does not exist")
        stages.append((name, load_stage(path), count_rows_stage(path)))

    if a.run_dir:
        asm_slots = load_assembly_snarls(a.run_dir)
        if asm_slots is None:
            print(f"# WARNING: --run-dir given but AnchorsFromJson.csv / AssemblyDetails-Final.csv "
                  f"not found under {a.run_dir} -- skipping the in_assembly stage", file=sys.stderr)
        else:
            stages.append(("in_assembly", asm_slots, sum(len(v) for v in asm_slots.values())))

    row = {"label": a.label, "hom_split": "on" if hom_split else "off"}
    print(f"\n=== {a.label} ===")
    print(f"{'stage':<20}{'anchor_rows':>13}{'sites':>10}{'hom_sites':>11}{'het_sites':>11}"
          f"{'pct_het_of_raw':>16}")
    print("-" * 81)
    raw_het = None
    for name, slots, n_rows in stages:
        n_site, n_hom, n_het, n_anchor_inst = counts(slots)
        if raw_het is None:
            raw_het = n_het
        pct = f"{100*n_het/raw_het:.1f}%" if raw_het else "-"
        print(f"{name:<20}{n_rows:>13,}{n_site:>10,}{n_hom:>11,}{n_het:>11,}{pct:>16}")
        row[f"{name}_anchor_rows"] = n_rows
        row[f"{name}_sites"] = n_site
        row[f"{name}_hom_sites"] = n_hom
        row[f"{name}_het_sites"] = n_het

    if a.out:
        cols = list(row.keys())
        mode, write_header = "w", True
        if a.append and os.path.exists(a.out):
            with open(a.out) as f:
                existing_cols = f.readline().rstrip("\n").split("\t")
            if existing_cols != cols:
                sys.exit(f"ERROR: --append but column layout differs from {a.out}\n"
                         f"  existing: {existing_cols}\n  new:      {cols}\n"
                         f"  (different --stage names/order between calls -- keep them "
                         f"consistent or write to a fresh --out)")
            mode, write_header = "a", False
        with open(a.out, mode, newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
            if write_header:
                w.writeheader()
            w.writerow(row)
        print(f"\nwrote {a.out}")


if __name__ == "__main__":
    main()
