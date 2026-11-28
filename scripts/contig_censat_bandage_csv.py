#!/usr/bin/env python3
"""Bandage CSV colouring each assembly contig by where its PRIMARY alignments to HG002 land relative to cenSat.

Load in Bandage with the assembly GFA (ShastaRun/Assembly-Final*.gfa; segment names = contig names) via
File > Load CSV data. Bandage colours nodes from the 'Colour' column; the other columns become labels.

  censat          >= 50% of the reference span its primary alignments cover is cenSat     #c0392b (red)
  censat_partial  some, but < 50%, of that span is cenSat                                  #f1948a (light red)
  censat_flank    no overlap, but within --flank bp of cenSat (the metrics' exclusion)     #f5b041 (amber)
  outside         primary alignments clear of cenSat and its flank                        #2e86c1 (blue)
  unaligned       no primary alignment                                                    #bdc3c7 (grey)
censat_ref_bp: cenSat reference bases covered by the contig's primary alignments, each counted once (cenSat entries
overlap each other); censat_frac = censat_ref_bp / aligned_ref_bp (reference bases the primary alignments cover).

  contig_censat_bandage_csv.py --fasta Assembly-Final.fasta --paf X.paf --censat-bed censat.bed --flank 30000 --out out.csv
"""
import argparse, csv
from collections import defaultdict

COLOUR = {"censat": "#c0392b", "censat_partial": "#f1948a", "censat_flank": "#f5b041", "outside": "#2e86c1", "unaligned": "#bdc3c7"}

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True); ap.add_argument("--paf", required=True)
    ap.add_argument("--censat-bed", required=True); ap.add_argument("--flank", type=int, default=30000)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    lengths = {}
    with open(a.fasta) as fh:
        name = None
        for l in fh:
            if l[0] == ">": name = l[1:].split()[0]; lengths[name] = 0
            elif name: lengths[name] += len(l.rstrip("\n"))
    cen = defaultdict(list)
    for l in open(a.censat_bed):
        if not l.startswith("chr"): continue
        f = l.rstrip("\n").split("\t"); cen[f[0]].append((int(f[1]), int(f[2]), f[3].split("(")[0] if len(f) > 3 else "censat"))
    for v in cen.values(): v.sort()
    starts = {c: [s for s, e, n in v] for c, v in cen.items()}
    def overlap(c, s, e):
        """-> (overlap intervals, classes, distance to nearest cenSat) for reference interval [s, e) on c."""
        v = cen.get(c, []); ivs = []; cls = set(); near = None
        for k in range(len(v)):
            cs, ce, n = v[k]
            if ce + a.flank <= s: continue
            if cs >= e + a.flank: break
            lo, hi = max(s, cs), min(e, ce)
            if hi > lo: ivs.append((c, lo, hi)); cls.add(n)
            d = 0 if hi > lo else (cs - e if cs >= e else s - ce)
            near = d if near is None else min(near, d)
        return ivs, cls, near
    def merged_bp(ivs):
        tot = 0; cur = None
        for c, lo, hi in sorted(ivs):
            if cur and c == cur[0] and lo <= cur[2]: cur = (c, cur[1], max(cur[2], hi))
            else:
                if cur: tot += cur[2] - cur[1]
                cur = (c, lo, hi)
        return tot + (cur[2] - cur[1] if cur else 0)
    prim = defaultdict(list)
    for l in open(a.paf):
        f = l.rstrip("\n").split("\t")
        if len(f) < 12 or "tp:A:P" not in f[12:]: continue
        prim[f[0]].append((f[5], int(f[7]), int(f[8]), int(f[11])))
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Name", "Colour", "censat_status", "contig_length", "aligned_ref_bp", "censat_ref_bp", "censat_frac", "censat_classes", "nearest_censat_kb", "primary_alignments"])
        for c in sorted(lengths, key=lambda x: (not x.isdigit(), int(x) if x.isdigit() else 0, x)):
            al = prim.get(c, [])
            if not al:
                st, bp, span, cls, near = "unaligned", 0, 0, set(), None
            else:
                ivs, cls, near = [], set(), None
                for chrom, s, e, q in al:
                    iv, cl, n = overlap(chrom, s, e); ivs += iv; cls |= cl
                    if n is not None: near = n if near is None else min(near, n)
                bp = merged_bp(ivs); span = merged_bp([(chrom, s, e) for chrom, s, e, q in al])
                st = (("censat" if bp >= 0.5 * span else "censat_partial") if bp > 0 else
                      ("censat_flank" if near is not None and near <= a.flank else "outside"))
            w.writerow([c, COLOUR[st], st, lengths[c], span, bp, f"{bp / span:.3f}" if span else "0", ";".join(sorted(cls)) or "-",
                        "-" if near is None or near > a.flank else f"{near / 1000:.1f}",
                        ";".join(f"{ch}:{s:,}-{e:,}(MAPQ{q})" for ch, s, e, q in al) or "-"])

if __name__ == "__main__":
    main()
