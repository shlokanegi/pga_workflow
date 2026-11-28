#!/usr/bin/env python3
"""
Split a per-chromosome shasta2 EXTERNAL (PGA) assembly (a single mixed-haplotype FASTA) into
two haplotype FASTAs (hap1 / hap2) for hapdiff, WITHOUT any reference alignment, by grouping
contigs that assemble the two alleles of the same graph snarls ("siblings").

Why not the PAF/mapq method
---------------------------
Aligning contigs to the diploid reference and binning by which parent they hit mis-assigns
contigs whenever both haplotype copies align comparably (segdups, low-divergence het regions):
two contigs of the SAME locus can land in the same hap. The graph already tells us, exactly,
which contigs are the two alleles of a locus -- so we use that instead.

Method
------
Every contig is a chain of anchors (AssemblyDetails-Final-NoSequence.csv: SegmentId + the
AnchorIdA/AnchorIdB at each step). Each anchor id -> an anchor NAME via AnchorsFromJson.csv
(line index == anchor id; col1 == name). Each anchor maps to a graph SNARL:

  * snarl-based anchor -- name is a node path like ">a>b>c" (or "<c<b<a"). Its snarl id is
    looked up in the per-chunk extended sizes TSVs (Anchor_path -> snarl_id), tagged by the
    chunk the TSV came from, giving the snarl key  "{chunk}_{snarl_id}".
  * read-based anchor  -- name like "6_61848#0_a2": chunk 6, snarl 61848, position 0, sibling
    a2. The snarl location is in the name; strip the "_a{N}" sibling suffix -> key "6_61848#0".

Two anchors that share a snarl key are "siblings" = the two (or more) alleles of that snarl.
A snarl key present in EXACTLY TWO contigs therefore marks those two contigs as the two
haplotypes at that locus. Counting such shared snarls over all loci pairs contigs up:

  * contigs that share many snarls  -> the two haps of a region  -> one to hap1, one to hap2
  * a contig that shares snarls with no other contig -> homozygous / haploid -> BOTH haps

To stay consistent when a region is fragmented into >2 contigs, contigs are 2-colored per
connected component of the "shares-a-locus" graph, so any two contigs sharing a locus land in
different haps. Isolated contigs (no shared locus) go into both haps. Snarl keys shared by
MORE than two contigs are repeat/paralog signal and are ignored for pairing.

Convention: hap1 / hap2 are arbitrary per component (no MAT/PAT identity is used); hapdiff is
run as --pat hap1 --mat hap2. A homozygous / isolated contig goes into BOTH.

Outputs (fixed basenames inside --out-dir):
  hap1.fasta              one allele of each locus + homozygous/isolated contigs
  hap2.fasta              the other allele of each locus + homozygous/isolated contigs
  hap_assignments.tsv     per-contig table (snarl/read key counts, partner, component, call)

Usage:
  split_shasta2_haps_by_snarls.py --assembly Assembly-Final.fasta \
      --assembly-details AssemblyDetails-Final-NoSequence.csv \
      --anchors-from-json AnchorsFromJson.csv \
      --chunk-sizes-tsvs chunk0.sizes.tsv chunk1.sizes.tsv ... \
      --chromosome chr1 --out-dir .../haps [--min-shared 3]
"""

import argparse
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hap_split_paf_common as pafc

_A_SUFFIX = re.compile(r"_a\d+$")            # read-based sibling suffix: "..._a0", "..._a12"
_CHUNK_FROM_PATH = re.compile(r"/(\d+)/anchors/subgraph\.anchors\.json\.subgraph\.sizes\.extended\.tsv$")


def chunk_of_tsv(path):
    """Recover the chunk id a per-chunk sizes TSV belongs to (needed to disambiguate the
    per-chunk snarl_id numbering). Falls back to the chunk directory name."""
    m = _CHUNK_FROM_PATH.search(path)
    if m:
        return m.group(1)
    # fallback: results_hs/.../{chunk}/anchors/<file>  -> two dirs up
    return os.path.basename(os.path.dirname(os.path.dirname(path)))


def load_anchor_names(afj_path):
    """anchor id (line index) -> anchor name (col1). Names never contain a comma."""
    names = []
    with open(afj_path) as fh:
        for line in fh:
            names.append(line.split(",", 1)[0])
    return names


def load_contig_anchor_ids(details_path):
    """SegmentId -> set(anchor id). Columns: SegmentId,Step,AnchorIdA,AnchorIdB,..."""
    contig_ids = defaultdict(set)
    with open(details_path) as fh:
        header = fh.readline()  # skip
        for line in fh:
            f = line.split(",")
            if len(f) < 4:
                continue
            seg = f[0]
            for tok in (f[2], f[3]):
                tok = tok.strip()
                if not tok:
                    continue
                num = tok[:-1] if tok[-1] in "+-" else tok
                try:
                    contig_ids[seg].add(int(num))
                except ValueError:
                    continue
    return contig_ids


def build_path_to_snarlkeys(tsv_paths, needed_paths):
    """Anchor_path -> set of "{chunk}_{snarl_id}" for the snarl-based anchor paths we need.

    A path can occur in several (overlapping) chunks; we keep every (chunk, snarl_id) it has.
    Both alleles of a snarl share the same snarl_id within a chunk, so they share the key."""
    path_keys = defaultdict(set)
    for tsv in tsv_paths:
        chunk = chunk_of_tsv(tsv)
        with open(tsv) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            try:
                ip = header.index("Anchor_path")
                isn = header.index("snarl_id")
            except ValueError:
                continue
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) <= max(ip, isn):
                    continue
                p = f[ip]
                if p in needed_paths:
                    path_keys[p].add(f"{chunk}_{f[isn]}")
    return path_keys


def snarl_key_for_read_anchor(name):
    """read-based anchor name -> snarl location key (drop the _a{N} sibling suffix)."""
    return _A_SUFFIX.sub("", name)


def two_color_components(contigs, adj):
    """2-color the shares-a-locus graph. Returns (color{contig->0/1}, comp_id{contig->int},
    comp_size{contig->int}, n_conflicts). Isolated contigs (no edges) are NOT colored."""
    color, comp_id, comp_members = {}, {}, {}
    conflicts = 0
    cid = 0
    for start in contigs:
        if start in color or not adj[start]:
            continue
        # BFS 2-coloring from this seed
        color[start] = 0
        comp_id[start] = cid
        members = [start]
        queue = [start]
        while queue:
            u = queue.pop()
            for v in adj[u]:
                if v not in color:
                    color[v] = 1 - color[u]
                    comp_id[v] = cid
                    members.append(v)
                    queue.append(v)
                elif color[v] == color[u]:
                    conflicts += 1  # non-bipartite edge (>2-copy region); left as-is
        for m in members:
            comp_members[m] = len(members)
        cid += 1
    return color, comp_id, comp_members, conflicts


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assembly", required=True, help="shasta2 Assembly-Final.fasta (headers == SegmentId)")
    ap.add_argument("--assembly-details", required=True,
                    help="AssemblyDetails-Final-NoSequence.csv (SegmentId -> AnchorIdA/B per step)")
    ap.add_argument("--anchors-from-json", required=True,
                    help="AnchorsFromJson.csv (line index == anchor id; col1 == anchor name)")
    ap.add_argument("--chunk-sizes-tsvs", nargs="+", required=True,
                    help="per-chunk subgraph.anchors.json.subgraph.sizes.extended.tsv for this chromosome")
    ap.add_argument("--out-dir", required=True,
                    help="output dir; writes hap1.fasta, hap2.fasta, hap_assignments.tsv")
    ap.add_argument("--chromosome", default=None, help="chromosome label (for logging only)")
    ap.add_argument("--min-shared", type=int, default=3,
                    help="min number of exactly-2-contig snarls two contigs must share to be "
                         "called the two haplotypes of a region (default 3)")
    ap.add_argument("--mutual-best-min-shared", type=int, default=1,
                    help="a near-homozygous pair may share only a handful of het snarls; if two "
                         "contigs that are otherwise unpaired are each other's BEST partner and "
                         "share at least this many snarls, still split them (default 1; 0 = off)")
    # secondary MAPQ check: the snarl method sends every UNPAIRED contig to BOTH haps (homozygous),
    # but some are actually hap-specific. If such a contig maps confidently (large mapq gap) to one
    # parental haplotype of the diploid truth, put it on that hap only.
    ap.add_argument("--paf", default=None,
                    help="optional assembly -> HG002 diploid PAF; enables a COVERAGE+MAPQ secondary "
                         "check on the contigs the snarl method left homozygous (both haps)")
    ap.add_argument("--mapq-diff", type=int, default=10,
                    help="a lone unpaired contig aligning to both parents is called hap-specific if "
                         "|mapq_mat - mapq_pat| >= this (default 10; below it stays in both haps)")
    ap.add_argument("--min-matches", type=int, default=1000,
                    help="ignore alignments with fewer matched bases in the secondary check (1000)")
    ap.add_argument("--min-overlap-frac", type=float, default=0.5,
                    help="in the secondary check, overlap (of shorter interval) to call two unpaired "
                         "contigs the two alleles of a locus and split them (default 0.5)")
    ap.add_argument("--secondary-min-frac", type=float, default=0.5,
                    help="in the secondary check, a parent counts for a contig only if its best "
                         "alignment is >= this fraction of the contig's overall best (default 0.5)")
    args = ap.parse_args()

    # ---- contig -> anchor ids; anchor id -> snarl key(s) ----------------------------------
    names = load_anchor_names(args.anchors_from_json)
    n_names = len(names)
    contig_ids = load_contig_anchor_ids(args.assembly_details)

    # classify each anchor a contig uses; snarl-based ones need a snarl_id lookup
    used_ids = set()
    for ids in contig_ids.values():
        used_ids.update(ids)
    anchor_readkey = {}                      # aid -> "{chunk}_{snarl}#{pos}" (read-based)
    anchor_pathname = {}                     # aid -> ">a>b>c"                (snarl-based)
    needed_paths = set()
    for aid in used_ids:
        if aid < 0 or aid >= n_names:
            continue
        name = names[aid]
        if name[:1] in (">", "<"):
            anchor_pathname[aid] = name
            needed_paths.add(name)
        elif "#" in name:
            anchor_readkey[aid] = snarl_key_for_read_anchor(name)
        # else: unrecognised anchor name -> ignored

    path_keys = build_path_to_snarlkeys(args.chunk_sizes_tsvs, needed_paths)

    def keys_of_anchor(aid):
        """(snarl keys, kind) for an anchor id. kind in {'read','snarl',None}."""
        if aid in anchor_readkey:
            return (anchor_readkey[aid],), "read"
        p = anchor_pathname.get(aid)
        if p is not None:
            return tuple(path_keys.get(p, ())), "snarl"
        return (), None

    # snarl key -> { contig -> set(anchor ids the contig uses at that snarl) }
    key_contig_anchors = defaultdict(lambda: defaultdict(set))
    contig_keys = defaultdict(set)           # contig -> {all snarl keys it touches}
    contig_nsnarl = defaultdict(int)
    contig_nread = defaultdict(int)
    for contig, ids in contig_ids.items():
        snarl_ks, read_ks = set(), set()
        for aid in ids:
            ks, kind = keys_of_anchor(aid)
            for k in ks:
                key_contig_anchors[k][contig].add(aid)
                contig_keys[contig].add(k)
                (snarl_ks if kind == "snarl" else read_ks).add(k)
        contig_nsnarl[contig] = len(snarl_ks)
        contig_nread[contig] = len(read_ks)

    # ---- vote: a snarl in EXACTLY 2 contigs pairs them, but ONLY if it is HETEROZYGOUS --
    # i.e. the two contigs use DIFFERENT anchors (alleles) at that snarl. A shared snarl where
    # both contigs carry the SAME anchor is homozygous -> no haplotype signal -> ignored.
    pair_votes = defaultdict(int)
    n_het = n_hom = 0
    for k, ca in key_contig_anchors.items():
        if len(ca) != 2:
            continue
        (a, sa), (b, sb) = sorted(ca.items())
        if sa.isdisjoint(sb):                # different alleles -> heterozygous snarl
            pair_votes[(a, b)] += 1
            n_het += 1
        else:                                # a shared anchor -> homozygous -> ignore
            n_hom += 1

    # ---- edges (>= min_shared shared het-snarls) -> 2-colour components --------------------
    adj = defaultdict(set)
    best_partner = {}
    best_shared = defaultdict(int)
    for (a, b), v in pair_votes.items():
        if v > best_shared[a]:
            best_shared[a] = v; best_partner[a] = b
        if v > best_shared[b]:
            best_shared[b] = v; best_partner[b] = a
        if v >= args.min_shared:
            adj[a].add(b)
            adj[b].add(a)

    all_contigs = list(contig_ids.keys())
    color, comp_id, comp_size, n_conflicts = two_color_components(all_contigs, adj)

    # ---- rescue near-homozygous pairs: two otherwise-isolated contigs that are each other's
    #      best partner (and share >= mutual_min snarls) are the two haps of a region that just
    #      happens to have very few het snarls -> split them so they don't both end up in both
    #      haps (which would duplicate the region in each haplotype).
    mutual_best = set()
    if args.mutual_best_min_shared > 0:
        next_cid = (max(comp_id.values()) + 1) if comp_id else 0
        for a in all_contigs:
            if a in color:
                continue
            b = best_partner.get(a)
            if (b is not None and b not in color
                    and best_shared.get(a, 0) >= args.mutual_best_min_shared
                    and best_partner.get(b) == a):
                # a < b guarantees we only handle the pair once and colour deterministically
                if a < b:
                    color[a] = 0; color[b] = 1
                    comp_id[a] = comp_id[b] = next_cid
                    comp_size[a] = comp_size[b] = 2
                    mutual_best.update((a, b))
                    next_cid += 1

    # ---- decide hap membership per contig -------------------------------------------------
    assign = {}     # contig -> 'hap1' | 'hap2' | 'both'
    reason = {}
    for contig in all_contigs:
        if contig in color:
            assign[contig] = "hap1" if color[contig] == 0 else "hap2"
            reason[contig] = "paired_mutual_best" if contig in mutual_best else "paired"
        else:
            assign[contig] = "both"
            reason[contig] = "homozygous_isolated" if contig_keys.get(contig) else "no_snarl_anchors"

    # ---- secondary check (coverage competition) on the UNPAIRED (both-hap) contigs --------
    # A contig the snarl method could not pair is called homozygous and put in both haps. Some are
    # actually (a) hap-specific -- confidently one parent -- or (b) the two alleles of a locus the
    # snarl method missed (few/no shared het snarls). Run the same coverage-competition used for the
    # default assembly on JUST these leftover contigs, so overlapping ones are split to opposite
    # haps (never both in one hap) and confidently-single ones are moved to their parent.
    paf_per = {}
    comp_row = {}                      # contig -> coverage_competition result row (for TSV / reason)
    n_refined = 0
    if args.paf:
        paf_per = pafc.parse_paf(args.paf, args.chromosome)
        both_contigs = [c for c in all_contigs if assign.get(c) == "both"]
        res, _ = pafc.coverage_competition(
            both_contigs, paf_per, args.min_matches, args.min_overlap_frac,
            args.secondary_min_frac, args.mapq_diff)
        for c, row in res.items():
            comp_row[c] = row
            if row["assignment"] != "both":
                assign[c], reason[c] = row["assignment"], row["reason"]
                n_refined += 1

    # best mat/pat per contig for the TSV (all contigs, for transparency)
    paf_best = {}
    for c in all_contigs:
        rec = paf_per.get(c)
        paf_best[c] = {"mat": pafc.best(rec["mat"]) if rec else None,
                       "pat": pafc.best(rec["pat"]) if rec else None}

    # ---- stream the FASTA: write each contig into hap1 and/or hap2, record length ----------
    os.makedirs(args.out_dir, exist_ok=True)
    hap1_path = os.path.join(args.out_dir, "hap1.fasta")
    hap2_path = os.path.join(args.out_dir, "hap2.fasta")
    tsv_path = os.path.join(args.out_dir, "hap_assignments.tsv")

    lengths = defaultdict(int)
    fasta_order = []
    with open(args.assembly) as fh, open(hap1_path, "w") as o1, open(hap2_path, "w") as o2:
        cur = None
        buf = []
        length = 0
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    a = assign.get(cur, "both")
                    text = "".join(buf)
                    if a in ("hap1", "both"):
                        o1.write(text)
                    if a in ("hap2", "both"):
                        o2.write(text)
                    lengths[cur] = length
                    fasta_order.append(cur)
                cur = line[1:].split()[0]
                buf = [line]
                length = 0
            else:
                buf.append(line)
                length += len(line.strip())
        if cur is not None:
            a = assign.get(cur, "both")
            text = "".join(buf)
            if a in ("hap1", "both"):
                o1.write(text)
            if a in ("hap2", "both"):
                o2.write(text)
            lengths[cur] = length
            fasta_order.append(cur)

    # contigs present in details/graph but somehow not in the FASTA -> report anyway (order last)
    order = fasta_order + [c for c in all_contigs if c not in lengths]

    def paf_cell(contig, parent, field):
        e = paf_best.get(contig, {}).get(parent)
        return e[field] if e else (-1 if field == "mapq" else 0)

    with open(tsv_path, "w") as fh:
        fh.write("contig\tlength\tn_snarl_keys\tn_read_keys\tbest_partner\tbest_shared\t"
                 "component_id\tcomponent_size\tmat_matches\tpat_matches\tmat_mapq\tpat_mapq\t"
                 "assignment\treason\n")
        for contig in order:
            fh.write("\t".join(str(x) for x in (
                contig,
                lengths.get(contig, 0),
                contig_nsnarl.get(contig, 0),
                contig_nread.get(contig, 0),
                best_partner.get(contig, "NA"),
                best_shared.get(contig, 0),
                comp_id.get(contig, "NA"),
                comp_size.get(contig, 1),
                paf_cell(contig, "mat", "matches"),
                paf_cell(contig, "pat", "matches"),
                paf_cell(contig, "mat", "mapq"),
                paf_cell(contig, "pat", "mapq"),
                assign.get(contig, "both"),
                reason.get(contig, "no_snarl_anchors"),
            )) + "\n")

    n_hap1 = sum(1 for c in order if assign.get(c) in ("hap1", "both"))
    n_hap2 = sum(1 for c in order if assign.get(c) in ("hap2", "both"))
    n_paired = sum(1 for c in order if reason.get(c) in ("paired", "paired_mutual_best"))
    n_both = sum(1 for c in order if assign.get(c) == "both")
    n_comp = len(set(comp_id.values()))
    print(f"[{args.chromosome}] contigs={len(order)} paired={n_paired} "
          f"(mutual_best={len(mutual_best)}) paf_refined={n_refined} "
          f"both(homozygous)={n_both} components={n_comp} nonbipartite_conflicts={n_conflicts} | "
          f"het_snarls_used={n_het} hom_snarls_ignored={n_hom} | hap1={n_hap1} hap2={n_hap2}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
