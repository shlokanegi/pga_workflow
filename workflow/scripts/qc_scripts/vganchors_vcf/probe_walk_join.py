#!/usr/bin/env python3
"""Probe whether vg-anchors anchor walks can be joined to a catalogue VCF by node walk.

This is the experiment PLAN_vganchors_vcf_against_chm13.md §5.3 asks for before any code
is written. The whole tier-1/tier-2 design rests on the assumption that an anchor's
Anchor_path can be matched to a catalogue allele; if the match rate is low the design is
a sequence-placement problem rather than a join problem, and that is worth knowing in an
hour rather than after a deconstruct run.

Three increasingly permissive matches are counted, because they imply different designs:

  boundary  anchor's (first,last) node pair == a VCF record's snarl ID.
            The site exists in the catalogue at the same nesting depth. Pure join.
  allele    the full anchor walk == one of that record's AT traversals.
            The allele is also identified, so GT can be written directly.
  enclosed  neither, but the anchor's node span sits inside some record's snarl span.
            The catalogue emitted a COARSER site than vg-anchors anchored. Needs
            decomposition, not just a join.

Walks are canonicalised by orientation: a walk and its reverse complement are the same
site, so whichever direction has the smaller first node ID wins.
"""

import argparse
import bisect
import re
import sys
from collections import Counter

WALK_TOKEN = re.compile(r"([><])(\d+)")


def parse_walk(s):
    """'>1>2<3' -> [('>',1), ('>',2), ('<',3)]; '' -> []."""
    return [(o, int(n)) for o, n in WALK_TOKEN.findall(s)]


def canonical(steps):
    """Orientation-canonical string for a walk, so flipped anchors key the same."""
    if not steps:
        return ""
    fwd = "".join(f"{o}{n}" for o, n in steps)
    flip = {">": "<", "<": ">"}
    rev = "".join(f"{flip[o]}{n}" for o, n in reversed(steps))
    return min(fwd, rev)


def canonical_pair(steps):
    """Same idea but keyed only on the two boundary nodes."""
    if len(steps) < 2:
        return ""
    return canonical([steps[0], steps[-1]])


def merge_spans(spans):
    """Union of (lo,hi) node spans, so containment is an exact bisect not a bounded scan."""
    out = []
    for lo, hi in sorted(spans):
        if out and lo <= out[-1][1]:
            out[-1][1] = max(out[-1][1], hi)
        else:
            out.append([lo, hi])
    return out


def load_catalogue(vcf_path):
    """Index a catalogue VCF by snarl boundary and by full AT traversal."""
    by_boundary = {}          # canonical boundary pair -> record id
    by_allele = {}            # canonical full walk      -> (record id, allele index)
    spans = []                # (min_node, max_node, record id) from the snarl ID
    n_rec = 0

    with open(vcf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            n_rec += 1
            f = line.split("\t", 8)
            rec_id = f[2]
            steps = parse_walk(rec_id)
            if steps:
                by_boundary.setdefault(canonical_pair(steps), rec_id)
                nodes = [n for _, n in steps]
                spans.append((min(nodes), max(nodes), rec_id))

            info = f[7]
            for field in info.split(";"):
                if field.startswith("AT="):
                    for i, at in enumerate(field[3:].split(",")):
                        w = canonical(parse_walk(at))
                        if w:
                            by_allele.setdefault(w, (rec_id, i))
                    break

    spans.sort()
    return by_boundary, by_allele, spans, n_rec


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--anchors", required=True, help="…sizes.extended.tsv")
    ap.add_argument("--catalogue", required=True, help="catalogue VCF (plain text)")
    ap.add_argument("--examples", type=int, default=5)
    a = ap.parse_args()

    by_boundary, by_allele, spans, n_rec = load_catalogue(a.catalogue)
    merged = merge_spans([(lo, hi) for lo, hi, _ in spans])
    merged_lo = [lo for lo, _ in merged]
    print(f"catalogue: {n_rec:,} records  "
          f"{len(by_boundary):,} distinct snarl boundaries  "
          f"{len(by_allele):,} distinct AT traversals\n", file=sys.stderr)

    def enclosed_in_catalogue(lo, hi):
        """Exact: does [lo,hi] fall inside the catalogue's covered node space?"""
        i = bisect.bisect_right(merged_lo, lo) - 1
        return i >= 0 and hi <= merged[i][1]

    counts = Counter()
    len_of_miss = Counter()
    allele_idx = Counter()
    ex_enclosed, ex_miss = [], []
    # a site key that is safe to group on, unlike the chunk-local snarl_id
    sites_boundary, sites_snarlid = set(), set()
    catalogue_hit = set()

    with open(a.anchors) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            snarl_id, walk = f[1], f[4]
            if not snarl_id.isdigit():
                counts["skip_not_tier1"] += 1
                continue
            steps = parse_walk(walk)
            if len(steps) < 2:
                counts["skip_no_walk"] += 1
                continue

            counts["tier1"] += 1
            sites_snarlid.add(snarl_id)
            bkey, wkey = canonical_pair(steps), canonical(steps)
            sites_boundary.add(bkey)

            if wkey in by_allele:
                counts["allele_match"] += 1
                rid, idx = by_allele[wkey]
                allele_idx["REF (0)" if idx == 0 else "ALT (>=1)"] += 1
                catalogue_hit.add(rid)
            elif bkey in by_boundary:
                counts["boundary_only"] += 1
                catalogue_hit.add(by_boundary[bkey])
            else:
                nodes = [n for _, n in steps]
                if enclosed_in_catalogue(min(nodes), max(nodes)):
                    counts["enclosed"] += 1
                    if len(ex_enclosed) < a.examples:
                        ex_enclosed.append((snarl_id, walk))
                else:
                    counts["no_match"] += 1
                    len_of_miss[len(steps)] += 1
                    if len(ex_miss) < a.examples:
                        ex_miss.append((snarl_id, walk))

    t = counts["tier1"]
    print(f"tier-1 anchors with a walk: {t:,}\n")
    for k in ("allele_match", "boundary_only", "enclosed", "no_match"):
        v = counts[k]
        print(f"  {k:14s} {v:8,}  ({100 * v / t:5.2f}%)")
    print(f"\n  (skipped: {counts['skip_not_tier1']:,} non-tier-1, "
          f"{counts['skip_no_walk']:,} walkless)")

    print("\nmatched anchors by catalogue allele index:")
    for k, v in allele_idx.most_common():
        print(f"  {k:10s} {v:8,}  ({100 * v / max(1, counts['allele_match']):5.2f}%)")

    print("\nunmatched anchors by walk length (nodes):")
    for k, v in sorted(len_of_miss.items())[:6]:
        print(f"  {k:3d} nodes  {v:8,}")

    print(f"\ncatalogue records touched by >=1 anchor: {len(catalogue_hit):,}"
          f" / {n_rec:,}  ({100 * len(catalogue_hit) / n_rec:.1f}%)")

    print(f"\ndistinct sites by node-walk boundary : {len(sites_boundary):,}")
    print(f"distinct sites by raw snarl_id       : {len(sites_snarlid):,}"
          f"   <- collapses {len(sites_boundary) - len(sites_snarlid):,} real sites")

    if ex_enclosed:
        print("\nenclosed examples (catalogue site is coarser than the anchor):")
        for s, w in ex_enclosed:
            print(f"  snarl_id={s:>8s} anchor={w[:60]}")
    if ex_miss:
        print("\nunmatched examples:")
        for s, w in ex_miss:
            print(f"  snarl_id={s:>8s} anchor={w[:60]}")


if __name__ == "__main__":
    main()
