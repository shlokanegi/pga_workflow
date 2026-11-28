#!/usr/bin/env python3
"""
Post-process the whole-genome `variant_snarl_representation.tsv`: add an `in_censat` flag for
truth variants that fall in a cenSat region (hg002v1.1 cenSat BED, contigs chrN_MATERNAL/PATERNAL),
and report a summary restricted to NON-censat variants -- i.e. how many HG002 truth variants are
represented by a snarl in the graph, in the part of the genome we actually care about.

A variant is flagged in_censat if EITHER its MAT position or its PAT position overlaps a cenSat
interval (the chunking is `noCENT`, so censat sites have no chunk and can't be assessed; we keep
them in the file but exclude them from the headline numbers).

Truth coords in the TSV are 1-based inclusive; the BED is 0-based half-open.
"""
import argparse
import bisect
import sys
from collections import defaultdict


def load_bed(path):
    per = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("track") or line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            try:
                s, e = int(f[1]), int(f[2])
            except ValueError:
                continue
            per[f[0]].append((s, e))
    merged, starts = {}, {}
    for c, lst in per.items():
        lst.sort()
        m = []
        for s, e in lst:
            if m and s <= m[-1][1]:
                m[-1] = (m[-1][0], max(m[-1][1], e))
            else:
                m.append((s, e))
        merged[c] = m
        starts[c] = [x[0] for x in m]
    return merged, starts


def overlaps(merged, starts, contig, vs, ve):
    """variant [vs, ve) 0-based half-open vs merged non-overlapping censat intervals."""
    m = merged.get(contig)
    if not m or ve <= vs:
        return False
    i = bisect.bisect_right(starts[contig], ve - 1) - 1   # last interval starting < ve
    return i >= 0 and m[i][1] > vs                          # its end past vs -> overlap


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-tsv", required=True, help="variant_snarl_representation.tsv")
    ap.add_argument("--censat-bed", required=True)
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--summary", required=True)
    args = ap.parse_args()

    merged, starts = load_bed(args.censat_bed)
    sys.stderr.write(f"[censat] loaded intervals for {len(merged)} contigs\n")

    counts = defaultdict(lambda: [0, 0])          # non-censat: type -> [represented, not]
    censat_counts = defaultdict(lambda: [0, 0])   # censat:     type -> [represented, not]
    STATES = ["both_alleles", "mat_allele_only", "pat_allele_only", "novel_only", "no_snarl"]
    al = {"no": defaultdict(lambda: defaultdict(int)),    # in_censat -> type -> state -> n
          "yes": defaultdict(lambda: defaultdict(int))}
    n = 0
    with open(args.in_tsv) as fh, open(args.out_tsv, "w") as out:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        mc, ms, me = idx["mat_contig"], idx["mat_start"], idx["mat_end"]
        pc, ps, pe = idx["pat_contig"], idx["pat_start"], idx["pat_end"]
        ti, ri = idx["type"], idx["represented_by_snarl"]
        ari = idx.get("allele_representation")     # present after the allele-aware combiner
        out.write("\t".join(header + ["in_censat"]) + "\n")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= ri:
                continue
            n += 1
            # 1-based inclusive -> 0-based half-open
            mat_hit = overlaps(merged, starts, f[mc], int(f[ms]) - 1, int(f[me]))
            pat_hit = overlaps(merged, starts, f[pc], int(f[ps]) - 1, int(f[pe]))
            in_cen = "yes" if (mat_hit or pat_hit) else "no"
            out.write("\t".join(f + [in_cen]) + "\n")
            (censat_counts if in_cen == "yes" else counts)[f[ti]][0 if f[ri] == "yes" else 1] += 1
            if ari is not None and len(f) > ari:
                al[in_cen][f[ti]][f[ari]] += 1

    with open(args.summary, "w") as sm:
        sm.write("# HG002 truth variants vs graph leaf snarls (censat split; focus on NON-censat)\n\n")
        sm.write("## site represented by a snarl (loose)\n")
        sm.write("set\tvar_type\trepresented\tnot_represented\ttotal\tpct_represented\n")

        def block(label, cnt):
            ta = tn = 0
            for t in sorted(cnt):
                a, u = cnt[t]
                ta += a; tn += u
                tot = a + u
                if tot:
                    sm.write(f"{label}\t{t}\t{a}\t{u}\t{tot}\t{100.0 * a / tot:.1f}\n")
            tot = ta + tn
            if tot:
                sm.write(f"{label}\tALL\t{ta}\t{tn}\t{tot}\t{100.0 * ta / tot:.1f}\n")
            return ta, tn

        na, nn = block("non_censat", counts)
        block("censat", censat_counts)

        # allele-level breakdown (both_alleles = variant correctly genotypeable from the graph)
        sm.write("\n## allele representation\n")
        sm.write("set\tvar_type\t" + "\t".join(STATES) + "\ttotal\tpct_both_alleles\n")

        def ablock(label, key):
            data = al[key]
            tot_state = {s: 0 for s in STATES}
            for t in sorted(data):
                row = [data[t][s] for s in STATES]
                tt = sum(row)
                for s, v in zip(STATES, row):
                    tot_state[s] += v
                if tt:
                    sm.write(f"{label}\t{t}\t" + "\t".join(map(str, row))
                             + f"\t{tt}\t{100.0 * data[t]['both_alleles'] / tt:.1f}\n")
            tt = sum(tot_state.values())
            if tt:
                sm.write(f"{label}\tALL\t" + "\t".join(str(tot_state[s]) for s in STATES)
                         + f"\t{tt}\t{100.0 * tot_state['both_alleles'] / tt:.1f}\n")
            return tot_state, tt

        ns_state, ns_tt = ablock("non_censat", "no")
        ablock("censat", "yes")

    sys.stderr.write(f"[censat] wrote {n} variants -> {args.out_tsv}\n")
    if (na + nn):
        sys.stderr.write(f"[censat] NON-CENSAT site-represented={na}/{na + nn} "
                         f"({100.0 * na / (na + nn):.1f}%)\n")
    if ns_tt:
        sys.stderr.write(f"[censat] NON-CENSAT both_alleles={ns_state['both_alleles']}/{ns_tt} "
                         f"({100.0 * ns_state['both_alleles'] / ns_tt:.1f}%)  "
                         f"mat_only={ns_state['mat_allele_only']} pat_only={ns_state['pat_allele_only']} "
                         f"novel_only={ns_state['novel_only']} no_snarl={ns_state['no_snarl']}\n")


if __name__ == "__main__":
    main()
