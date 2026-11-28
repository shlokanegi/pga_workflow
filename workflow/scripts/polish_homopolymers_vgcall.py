#!/usr/bin/env python3
"""Homopolymer polishing for shasta2 assemblies built from vg-call (and vg-call+RBH) anchors.

A separate script from polish_homopolymers_from_pangenome.py on purpose: that one resolves an
anchor's graph position by parsing its NAME as a multi-node walk the anchor's sequence spans,
which is true of vg-anchors' snarl anchors but not of vg-call's, which are zero-length PINS at a
single node ('>A>B@s0@n<node>' -- the '>A>B' only names the snarl). It is also depended on by the
vg-anchors Snakemake pipeline, so it is left untouched.

WHY THIS DOES NOT USE COORDINATES
---------------------------------
The obvious implementation maps a step's contig interval onto its graph node by a fixed offset.
That was measured and it does not hold. Comparing 600 boundary-node steps against the GFA node
sequence, the node sits at:

    contig[sb+1 : ...] forward   70.8%      contig[sb-3 : ...] forward    7.0%
    contig[sb-1 : ...] reverse   14.7%      ... and a scattered tail, 3 with no match at all

So there is no single (offset, orientation) rule to rely on, and being wrong by one base moves
every homopolymer run correspondence by one -- silent corruption, not a crash.

Instead, correspondence is established by SEQUENCE. A window is defined identically on both
sides as "the sequence strictly between these two anchor-node sequences":

  graph side   for each haplotype whose walk contains both flanking nodes, concatenate the node
               sequences strictly between them (orientation read off the walk)
  contig side  locate the two flanking node sequences by exact search in the contig near the
               step, and take what lies strictly between the two matches

If a flanking node cannot be found verbatim in the contig, the assembly has an error inside the
anchor node itself and the window is SKIPPED -- conservative by construction.

RUN CORRESPONDENCE, AS IN THE vg-anchors SCRIPT
-----------------------------------------------
Both sides are run-length encoded. If the compressed BASE strings are equal, the runs are in
exact 1:1 correspondence and lengths transfer with no alignment and no ambiguity. If they differ
there is a real sequence difference (SNP/indel) and that haplotype is dropped from the panel.

That single rule is also what makes it unnecessary to know which allele a snarl took: only
haplotypes carrying the contig's own allele survive the base-string check, so the panel that ends
up voting is automatically the right one.

WHAT IS DELIBERATELY NOT CORRECTED
----------------------------------
  * the FIRST or LAST run of a window. A run touching either end may continue past the boundary,
    so its length here is not the whole run and correcting it would edit a fragment.
  * a split panel vote -- the signature of a genuinely polymorphic homopolymer, including a real
    heterozygous one. Reported as `polymorphic`, left alone.
  * a run whose contig length is already present in the panel: some haplotype agrees with the
    assembly, so there is no basis to overrule it.
"""

import argparse
import csv
import os
import re
import sys
from collections import Counter, defaultdict

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
WALK_TOKEN = re.compile(r"([<>])(\d+)")


def rc(s):
    return s.translate(COMP)[::-1]


_RUN_RE = re.compile(r"(.)\1*", re.S)


def rle(s):
    """'AAGT' -> [('A',2), ('G',1), ('T',1)].

    Regex rather than a per-character loop: this runs over every window of every contig
    (~130M characters for one assembly), and the Python-level loop dominated the runtime.
    """
    return [(m.group(1), m.end() - m.start()) for m in _RUN_RE.finditer(s)]


def log(msg):
    sys.stderr.write(msg + "\n")
    sys.stderr.flush()


# ----------------------------------------------------------------------------- inputs ----
def load_anchor_pins(path):
    """AnchorsFromJson.csv -> {anchor_id: pin_node}. Non-vg-call names (RBH) map to None."""
    pins = {}
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split(",")
            if len(p) < 3:
                continue
            name = p[0]
            node = int(name.split("@n")[1]) if "@n" in name else None
            pins[p[1]] = node
            pins[p[2]] = node
    return pins


def load_contigs(path):
    contigs, cur, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    contigs[cur] = "".join(buf)
                cur, buf = line[1:].strip().split()[0], []
            else:
                buf.append(line.strip())
        if cur is not None:
            contigs[cur] = "".join(buf)
    return contigs


def load_windows(details_path, pins):
    """One window per assembly step that has a resolvable pin node at both ends."""
    wins = []
    with open(details_path) as fh:
        for r in csv.DictReader(fh):
            a = pins.get(r["AnchorIdA"].strip())
            b = pins.get(r["AnchorIdB"].strip())
            if a is None or b is None or a == b:
                # a == b is a boundary-node step: the window between the two pins of ONE node has
                # no graph interior to compare against, and those steps were measured to already
                # reproduce the node sequence. Nothing to polish.
                continue
            wins.append(dict(seg=r["SegmentId"], node_a=a, node_b=b,
                             sb=int(r["Sequence begin"]), se=int(r["Sequence end"])))
    return wins


def load_gfa(path, log=log):
    """-> (node_seq, walks) where walks is a list of (name, numpy-free list of (node, fwd))."""
    node_seq, walks = {}, []
    n_w = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith("S\t"):
                p = line.split("\t", 3)
                node_seq[int(p[1])] = p[2].strip().upper()
            elif line.startswith("W\t"):
                p = line.rstrip("\n").split("\t")
                if len(p) < 7:
                    continue
                name = f"{p[1]}#{p[2]}#{p[3]}"
                walk = [(int(n), s == ">") for s, n in WALK_TOKEN.findall(p[6])]
                walks.append((name, walk))
                n_w += 1
    log(f"  GFA: {len(node_seq):,} node sequences, {n_w} haplotype walks")
    return node_seq, walks


def index_walks(walks, wanted, log=log):
    """{node: {hap_index: position}} restricted to `wanted`, so the index stays small."""
    idx = defaultdict(dict)
    for h, (_name, walk) in enumerate(walks):
        for pos, (node, _fwd) in enumerate(walk):
            if node in wanted and h not in idx[node]:
                idx[node][h] = pos
    log(f"  walk index: {len(idx):,}/{len(wanted):,} flanking nodes located in >=1 haplotype")
    return idx


# ------------------------------------------------------------------------ graph side ----
def haplotype_between(walk, node_seq, ia, ib):
    """Sequence strictly between walk positions ia and ib, oriented as the walk traverses."""
    if ib < ia:
        ia, ib = ib, ia
        flip = True
    else:
        flip = False
    parts = []
    for node, fwd in walk[ia + 1:ib]:
        s = node_seq.get(node)
        if s is None:
            return None
        parts.append(s if fwd else rc(s))
    seq = "".join(parts)
    return rc(seq) if flip else seq


# ----------------------------------------------------------------------- contig side ----
def locate_between(contig, sb, se, seq_a, seq_b, pad):
    """Find seq_a and seq_b near the step and return (between, lo, hi, reversed_flag).

    lo/hi are contig coordinates delimiting the text strictly between the two matches, so a
    correction can be spliced straight back in. Returns None when either flank is not present
    verbatim -- i.e. the assembly has an error inside an anchor node, so this window is not a
    safe place to polish.
    """
    lo_w = max(0, sb - pad)
    hi_w = min(len(contig), se + pad)
    win = contig[lo_w:hi_w]

    for rev in (False, True):
        a = rc(seq_a) if rev else seq_a
        b = rc(seq_b) if rev else seq_b
        # in reverse orientation the contig meets b before a
        first, second = (b, a) if rev else (a, b)
        i = win.find(first)
        if i < 0:
            continue
        j = win.find(second, i + len(first))
        if j < 0:
            continue
        lo = lo_w + i + len(first)
        hi = lo_w + j
        if hi < lo:
            continue
        return contig[lo:hi], lo, hi, rev
    return None


# --------------------------------------------------------------------------- voting ----
def vote_runs(contig_between, hap_betweens, min_hp_run, min_haps, agree_frac, max_delta,
              context_runs=3):
    """Decide each homopolymer run by a LOCAL-CONTEXT vote. -> (corrected_seq|None, decisions).

    Correspondence is established per run, not per window. Requiring the whole window's
    compressed base string to match (as the vg-anchors script does) is right for ITS short
    inter-anchor intervals, but these vg-call windows run ~290 bp: one SNP anywhere in a
    haplotype disqualifies it for the entire window. Measured on a 5,000-window slice, that cost
    ~31% of windows to `too_few_haps` and left almost nothing polishable.

    So each run is matched on its own neighbourhood: the compressed BASES of the
    `context_runs` runs either side. A haplotype votes only if that context occurs EXACTLY ONCE
    in it -- uniqueness is what keeps a repetitive region from registering against the wrong run.
    Bases only, never counts: the context runs may themselves differ in length, which is the very
    thing being measured.

    Runs without full context on both sides are skipped: such a run may continue past the window
    edge, so its length here is a fragment.
    """
    c_rle = rle(contig_between)
    decisions = []          # only NOTABLE runs; see the counter below
    counts = Counter()
    new_counts = [n for _, n in c_rle]
    changed = False

    # Candidate runs first, BEFORE touching the haplotypes: most windows hold no run long enough
    # to polish, and extracting + indexing a panel for them is the dominant cost at 460k windows.
    #
    # The bulk statuses are COUNTED, not recorded as dicts. 99.9% of runs are `not_hp` (107,180 of
    # 107,334 in a 5,000-window sample), so allocating a dict per run meant ~10M dicts over the
    # full assembly -- which is what made the first full attempt take hours.
    candidates = []
    for i, (base, c_len) in enumerate(c_rle):
        if c_len < min_hp_run:
            counts["run_not_hp"] += 1
        elif i - context_runs < 0 or i + context_runs >= len(c_rle):
            counts["run_boundary_run"] += 1
        else:
            candidates.append(i)
    if not candidates:
        return None, decisions, counts

    hap_betweens = hap_betweens()          # lazily materialised by the caller
    h_rles = [rle(h) for h in hap_betweens]
    # One n-gram index per haplotype, built once per window and shared by every candidate run --
    # rescanning each haplotype per run is what made this quadratic.
    k = 2 * context_runs + 1
    h_index = []
    for hr in h_rles:
        hb = [b for b, _ in hr]
        d = defaultdict(list)
        for j in range(len(hb) - k + 1):
            d[tuple(hb[j:j + k])].append(j)
        h_index.append(d)

    for i in candidates:
        base, c_len = c_rle[i]
        lo = i - context_runs
        ctx = tuple(b for b, _ in c_rle[lo:i + context_runs + 1])
        off = i - lo

        lens = []
        for hr, d in zip(h_rles, h_index):
            found = d.get(ctx)
            if found and len(found) == 1:            # unique -> unambiguous correspondence
                lens.append(hr[found[0] + off][1])

        if len(lens) < min_haps:
            counts["run_too_few_haps"] += 1
            continue
        rec = dict(run=i, base=base, contig_len=c_len, n_panel=len(lens))
        modal, modal_n = Counter(lens).most_common(1)[0]
        frac = modal_n / len(lens)
        rec.update(modal=modal, agree=round(frac, 3), interior=True)
        if modal == c_len:
            rec["status"] = "agrees"
        elif c_len in lens:
            rec["status"] = "contig_supported"      # some haplotype backs the assembly as-is
        elif frac < agree_frac:
            rec["status"] = "polymorphic"           # genuinely variable, possibly a real het
        elif abs(modal - c_len) > max_delta:
            rec["status"] = "delta_too_large"
        else:
            rec["status"] = "CORRECTED"
            new_counts[i] = modal
            changed = True
        counts["run_" + rec["status"]] += 1
        # `agrees` is the common outcome once a run is a real candidate; keep it counted only.
        if rec["status"] != "agrees":
            decisions.append(rec)

    if not changed:
        return None, decisions, counts
    return "".join(b * n for (b, _), n in zip(c_rle, new_counts)), decisions, counts


# ----------------------------------------------------------------------------- main ----
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assembly-fasta", required=True)
    ap.add_argument("--assembly-details", required=True)
    ap.add_argument("--anchors-from-json", required=True)
    ap.add_argument("--gfa", required=True)
    ap.add_argument("--out-fasta")
    ap.add_argument("--report", required=True)
    ap.add_argument("--dry-run", action="store_true", help="report only, write no FASTA")
    ap.add_argument("--min-hp-run", type=int, default=6)
    ap.add_argument("--min-haps", type=int, default=3)
    ap.add_argument("--agree-frac", type=float, default=0.8)
    ap.add_argument("--max-delta", type=int, default=5)
    ap.add_argument("--context-runs", type=int, default=3,
                    help="compressed runs of context either side used to register a run against "
                         "a haplotype (must match uniquely)")
    ap.add_argument("--max-window-bp", type=int, default=20000,
                    help="skip windows longer than this (cost guard)")
    ap.add_argument("--limit-windows", type=int, default=0, help="debug: process only the first N")
    a = ap.parse_args()

    if not a.dry_run and not a.out_fasta:
        sys.exit("ERROR: --out-fasta is required unless --dry-run")

    log("[1/5] loading anchors + assembly")
    pins = load_anchor_pins(a.anchors_from_json)
    contigs = load_contigs(a.assembly_fasta)
    windows = load_windows(a.assembly_details, pins)
    log(f"  {len(contigs):,} contigs, {len(windows):,} candidate windows")
    if a.limit_windows:
        windows = windows[:a.limit_windows]
        log(f"  --limit-windows: {len(windows):,}")

    log("[2/5] loading GFA")
    node_seq, walks = load_gfa(a.gfa)

    log("[3/5] indexing haplotype walks at the flanking nodes")
    wanted = {w["node_a"] for w in windows} | {w["node_b"] for w in windows}
    widx = index_walks(walks, wanted)

    log("[4/5] polishing")
    hp_re = re.compile(r"(.)\1{" + str(max(a.min_hp_run - 1, 1)) + r",}", re.S)
    stats = Counter()
    edits_by_seg = defaultdict(list)   # seg -> (lo, hi, new_seq)
    rows = []
    for k, w in enumerate(windows):
        if k and k % 20000 == 0:
            log(f"    {k:,}/{len(windows):,} windows")
        seg, na, nb = w["seg"], w["node_a"], w["node_b"]
        contig = contigs.get(seg)
        sa, sbq = node_seq.get(na), node_seq.get(nb)
        if contig is None or sa is None or sbq is None:
            stats["missing_input"] += 1
            continue
        if w["se"] - w["sb"] > a.max_window_bp:
            stats["window_too_long"] += 1
            continue

        hits = locate_between(contig, w["sb"], w["se"], sa, sbq, pad=max(len(sa), len(sbq)) + 50)
        if hits is None:
            stats["flank_not_found_in_contig"] += 1
            continue
        c_between, lo, hi, rev = hits
        if not c_between:
            stats["empty_window"] += 1
            continue
        # Cheap C-level pre-filter: the great majority of windows hold no run long enough to be a
        # candidate, and this skips their RLE entirely. Same predicate vote_runs applies per run.
        if not hp_re.search(c_between):
            stats["no_long_run"] += 1
            continue

        # Deferred: vote_runs calls this only if the window actually holds a polishable run,
        # which is a small minority -- see the note in vote_runs.
        def extract_haps(na=na, nb=nb, rev=rev):
            out = []
            for h, pos_a in widx.get(na, {}).items():
                pos_b = widx.get(nb, {}).get(h)
                if pos_b is None:
                    continue
                s = haplotype_between(walks[h][1], node_seq, pos_a, pos_b)
                if s is not None:
                    out.append(rc(s) if rev else s)
            return out

        new_between, decisions, counts = vote_runs(
            c_between, extract_haps, a.min_hp_run, a.min_haps, a.agree_frac, a.max_delta,
            a.context_runs)
        stats.update(counts)
        for d in decisions:
            rows.append(dict(segment=seg, node_a=na, node_b=nb, lo=lo, hi=hi,
                             reversed=int(rev), **d))
        if new_between is not None:
            edits_by_seg[seg].append((lo, hi, new_between))
            stats["windows_edited"] += 1
        stats["windows_considered"] += 1

    log("[5/5] writing")
    with open(a.report, "w", newline="") as fh:
        cols = ["segment", "node_a", "node_b", "lo", "hi", "reversed", "run", "base",
                "contig_len", "modal", "n_panel", "agree", "interior", "status"]
        wtr = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        wtr.writeheader()
        for r in rows:
            wtr.writerow(r)

    if not a.dry_run:
        out = {}
        for seg, seq in contigs.items():
            edits = sorted(edits_by_seg.get(seg, []))
            # splice right-to-left so earlier coordinates stay valid as lengths change
            merged, last = [], -1
            for lo, hi, new in edits:
                if lo < last:          # overlapping windows: keep the first, drop the rest
                    stats["overlapping_edit_dropped"] += 1
                    continue
                merged.append((lo, hi, new))
                last = hi
            s = seq
            for lo, hi, new in reversed(merged):
                s = s[:lo] + new + s[hi:]
            out[seg] = s
        with open(a.out_fasta, "w") as fh:
            for seg, seq in out.items():
                fh.write(f">{seg}\n")
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")
        delta = sum(len(s) for s in out.values()) - sum(len(s) for s in contigs.values())
        log(f"  wrote {a.out_fasta}  (net length change {delta:+,} bp)")

    log("\nsummary:")
    for k, v in sorted(stats.items()):
        log(f"  {k:32s} {v:>10,}")
    log(f"  report -> {a.report}")


if __name__ == "__main__":
    main()
