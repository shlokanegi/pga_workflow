#!/usr/bin/env python3
"""Find read-based het (RBH) anchors in a vg-call anchor set, and emit a merged anchor JSON.

vg-call anchors every snarl the graph models, and nothing else. Any heterozygous site the
pangenome does not carry as a snarl is therefore unanchorable, and the assembler has no signal to
separate haplotypes there. This runs vg-anchors' read-based-het detection over the SAME anchor set
-- POA-aligning reads across the gap between each pair of adjacent snarls and minting a
sample-specific het anchor wherever the reads split cleanly into two alleles -- and writes one
merged JSON holding the original vg-call anchors plus the new RBH ones.

The detection itself is vg-anchors' own engine, imported unmodified (see rbh_engine). This script
is the adapter, the scheduler and the output writer.

OUTPUT IS DROP-IN
-----------------
The merged JSON keeps vg-call's exact schema, `[[name, [[read, strand, s, e], ...]], ...]`, and the
sidecar keeps its 9 standard columns, so the existing
filter_anchors_json_by_coverage / filter_anchors_json_by_meta / shasta2-convert chain consumes it
unchanged.

ONE THING TO KNOW BEFORE FILTERING THE OUTPUT
---------------------------------------------
RBH anchors carry `gqn = explained = reliability = "."`. Those are vg-call genotyper quantities;
an RBH anchor was never genotyped by vg-call, and inventing plausible-looking numbers would make
them silently comparable to real ones. `filter_anchors_json_by_meta.py` defaults to
`--missing fail`, so a default filter run would drop EVERY RBH anchor. Pass `--missing pass` and
filter RBH on its own `rbh_*` columns instead. The driver repeats this warning on exit.

EXAMPLE
-------
  python3 find_rbh_from_vgcall.py \
      --anchors-jsonl .../anchor_oriented/7adcff51f.anchors.json.extended.jsonl \
      --anchor-meta   .../anchor_oriented/7adcff51f.anchors.json.extended.anchor_meta.tsv \
      --meta-json     .../anchor_oriented/7adcff51f.anchors.json.extended.meta.json \
      --reads-fasta   .../shasta/E821.subregion.fasta \
      --out-prefix    .../anchor_oriented_rbh/7adcff51f.anchors.json.extended.rbh \
      --threads 32
"""

import argparse
import json
import os
import sys
import time
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import parallel                      # noqa: E402
import rbh_engine                    # noqa: E402
from binomial_reliability import (   # noqa: E402
    build_site_alleles, compute_reliability, write_reliable_sites_tsv,
)
from find_adjacency import find_adjacent_snarl_pairs_vgcall   # noqa: E402
from vgcall_adapter import load_read_sequences, load_vgcall_anchors, parse_anchor_name  # noqa: E402

DEFAULT_ABPOA = "abpoa"   # the workflow passes --abpoa-binary from config.yaml: abpoa_bin

# Standard vg-call sidecar columns, in order. Kept exactly so existing filters keep working; the
# rbh_* columns are appended after them (filter_anchors_json_by_meta reads columns by name and
# tolerates extras).
BASE_COLS = ["anchor_name", "node", "snarl", "slot", "allele", "gqn", "explained", "reliability",
             "n_reads"]
RBH_COLS = ["anchor_class", "rbh_site", "rbh_pair_left", "rbh_pair_right", "rbh_variant_type",
            "rbh_allele_seq", "rbh_support"]


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--anchors-jsonl", required=True)
    ap.add_argument("--anchor-meta", required=True)
    ap.add_argument("--meta-json", required=True)
    ap.add_argument("--reads-fasta", required=True)
    ap.add_argument("--max-missing-read-frac", type=float, default=0.01,
                    help="fail if more than this fraction of the anchors' reads is absent from "
                         "--reads-fasta (a broken .fai makes them all look absent); default 0.01")
    ap.add_argument("--out-prefix", required=True)

    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--abpoa-binary", default=DEFAULT_ABPOA)
    ap.add_argument("--tmp-dir", default=os.environ.get("TMPDIR", "/tmp"))

    ap.add_argument("--min-pair-reads", type=int, default=2,
                    help="reads required to call two snarls adjacent (default 2)")
    ap.add_argument("--limit-snarls", type=int, default=0,
                    help="debug: keep only the first N snarls by node order (0 = all)")

    # RBH thresholds -- vg-anchors production defaults, EXCEPT max-interval-bp (see below).
    ap.add_argument("--min-reads", type=int, default=6)
    ap.add_argument("--min-gap", type=int, default=10)
    ap.add_argument("--min-allele-frac", type=float, default=0.35)
    ap.add_argument("--min-allele-reads", type=int, default=3)
    ap.add_argument("--max-other-frac", type=float, default=0.10)
    ap.add_argument("--min-anchor-reads", type=int, default=2)
    ap.add_argument("--no-call-indels", action="store_true")
    ap.add_argument("--sv-indel-min-bp", type=int, default=30)
    ap.add_argument("--max-interval-bp", type=int, default=10000,
                    help="skip gaps longer than this (default 10000). vg-anchors ships 100000, "
                         "which is unsafe here: it relies on hom-node anchors to keep gaps short, "
                         "and vg-call has none. Measured vg-call gaps reach ~53 kb, and abPOA cost "
                         "is superlinear -- a single 53 kb pair costs minutes and risks an OOM. "
                         "10000 skips ~0.03%% of gaps.")

    ap.add_argument("--run-binomial-reliability-checking", action="store_true",
                    help="additionally run vg-anchors' pairwise-linkage binomial test over the "
                         "vg-call snarl sites AND the new RBH sites. Annotates only.")
    ap.add_argument("--binomial-pvalue-threshold", type=float, default=0.05)
    ap.add_argument("--drop-unreliable", action="store_true",
                    help="with the above, actually REMOVE sites that fail the test (default is "
                         "to annotate and keep, so the toggle never silently changes the set)")

    ap.add_argument("--shard", default=None, metavar="I/N",
                    help="process only shard I of N of the adjacent pairs (0-based) and write "
                         "just that shard's sites to <out-prefix>.shard<I>of<N>.sites.json. "
                         "Cross-site overlap resolution and RBH naming are GLOBAL, so shards "
                         "must be combined with --merge-shards, never concatenated. Measured "
                         "runtime says one job is enough (~3 h serial for chr20, ~10 min on 16 "
                         "threads); this exists for when it is not.")
    ap.add_argument("--merge-shards", type=int, default=0, metavar="N",
                    help="skip detection; combine the N shard site files written by --shard, "
                         "re-run the global overlap resolution over their union, assign final "
                         "names and write the merged output")
    return ap.parse_args()


def load_sidecar(path):
    rows = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[f[0]] = dict(zip(header, f))
    return rows, header


def forward_position(strand, start, length):
    """Where shasta2 puts an anchor's read entry, on the read's forward strand.

    The shasta2 converter passes only the entry's start, and shasta2 puts the anchor's
    reverse-complement copy at length - start on the other strand. Two entries of one read at the
    same forward position make shasta2 abort: "Invalid Journey ... Two anchors at the same
    position of an oriented read".
    """
    return start if strand == 0 else length - start


def load_read_lengths(fasta, names):
    """{read: length} for `names`, from the reads FASTA's .fai."""
    fai = fasta + ".fai"
    if not os.path.exists(fai):
        sys.exit(f"ERROR: {fai} not found; the journey check needs the reads' lengths")
    lengths = {}
    with open(fai) as fh:
        for line in fh:
            name, length = line.split("\t", 2)[:2]
            if name in names:
                lengths[name] = int(length)
    missing = names - lengths.keys()
    if missing:
        sys.exit(f"ERROR: {len(missing):,} reads of RBH anchors are not in {fai} "
                 f"(example: {next(iter(missing))})")
    return lengths


def rbh_journey_positions(sites, read_len):
    """{(read, forward position): [(site, allele, entry), ...]} for the RBH sites' read entries."""
    at = defaultdict(list)
    for si, site in enumerate(sites):
        for ai, entries in enumerate(site["alleles"]):
            for ei, e in enumerate(entries):
                at[(e[0], forward_position(e[1], e[2], read_len[e[0]]))].append((si, ai, ei))
    return at


def main():
    a = parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(a.out_prefix)) or ".", exist_ok=True)
    os.makedirs(a.tmp_dir, exist_ok=True)
    t_start = time.time()

    log("stage 1/4: indexing vg-call anchors")
    idx = load_vgcall_anchors(a.anchors_jsonl, a.meta_json, log=log)
    snarl_names = idx["snarl_names"]
    snarl_anchors = idx["snarl_anchors"]
    journeys = idx["journeys"]

    if a.limit_snarls:
        keep = set(range(min(a.limit_snarls, len(snarl_names))))
        snarl_anchors = {k: v for k, v in snarl_anchors.items() if k in keep}
        journeys = {r: [s for s in j if s in keep] for r, j in journeys.items()}
        journeys = {r: j for r, j in journeys.items() if len(j) >= 2}
        log(f"  --limit-snarls: restricted to {len(snarl_anchors):,} snarls, "
            f"{len(journeys):,} reads")

    if a.merge_shards:
        log(f"merge mode: combining {a.merge_shards} shards")
        sites = []
        for i in range(a.merge_shards):
            p = f"{a.out_prefix}.shard{i}of{a.merge_shards}.sites.json"
            if not os.path.exists(p):
                sys.exit(f"ERROR: shard file missing: {p}")
            with open(p) as fh:
                shard = json.load(fh)
            sites.extend(shard["sites"])
            log(f"  {p}: {len(shard['sites']):,} sites")
        # Each shard already resolved overlaps WITHIN itself; only this global pass can catch a
        # pair of sites that overlap across shard boundaries.
        before = len(sites)
        sites, n_dropped = rbh_engine.resolve_site_overlaps_by_coverage(sites)
        log(f"  global overlap resolution: {before:,} -> {len(sites):,} sites "
            f"({n_dropped:,} cross-shard overlaps dropped)")
        out = write_outputs(a, idx, sites, {}, {}, {}, t_start)
        log(f"done in {(time.time() - t_start) / 60:.1f} min")
        return

    log("stage 2/4: finding adjacent snarl pairs")
    pairs, pair_support = find_adjacent_snarl_pairs_vgcall(
        journeys, min_pair_reads=a.min_pair_reads, log=log)

    shard_i = shard_n = None
    if a.shard:
        shard_i, shard_n = (int(x) for x in a.shard.split("/"))
        pairs = [p for j, p in enumerate(pairs) if j % shard_n == shard_i]
        log(f"  --shard {a.shard}: {len(pairs):,} pairs in this shard")

    log("stage 3/4: POA + het calling")
    # Only the reads the surviving snarls actually reference -- with --limit-snarls this is the
    # difference between a few hundred MB and the whole 2.9 Gbp read set.
    needed_reads = set()
    for anchors in snarl_anchors.values():
        for anchor in anchors:
            for row in anchor.bp_matched_reads:
                needed_reads.add(row[0])
    read_seqs = load_read_sequences(a.reads_fasta, needed_reads, log=log,
                                    max_missing_frac=a.max_missing_read_frac)

    params = {
        "abpoa_bin": a.abpoa_binary,
        "tmp_dir": a.tmp_dir,
        "min_reads": a.min_reads,
        "min_gap": a.min_gap,
        "min_allele_frac": a.min_allele_frac,
        "min_allele_reads": a.min_allele_reads,
        "max_other_frac": a.max_other_frac,
        "min_anchor_reads": a.min_anchor_reads,
        "call_indels": not a.no_call_indels,
        "max_interval_bp": a.max_interval_bp,
        "sv_indel_min_bp": a.sv_indel_min_bp,
        "threads": a.threads,
    }

    sched_diag = {}
    parallel.install(rbh_engine.het_generator, log=log, diag_out=sched_diag)

    # Per-shard stats path: every shard writing to the same file would leave only the last one's
    # rows, and the status histogram in the meta.json would silently describe a fraction of the run.
    stats_path = (f"{a.out_prefix}.rbh_pair_stats.tsv" if not a.shard
                  else f"{a.out_prefix}.shard{shard_i}of{shard_n}.rbh_pair_stats.tsv")
    sites = rbh_engine.find_read_based_hets(
        pairs, snarl_anchors, read_seqs, params,
        log=log, pair_stats_out=stats_path, read_id_to_name=None,
    )
    log(f"  {len(sites):,} RBH sites emitted")

    if a.shard:
        # Stop here: naming and cross-site overlap resolution are global, so a shard must not
        # write anchors. It emits its sites and --merge-shards does the global work.
        p = f"{a.out_prefix}.shard{shard_i}of{shard_n}.sites.json"
        with open(p, "w") as fh:
            json.dump({"shard": a.shard, "n_pairs": len(pairs), "sites": sites}, fh)
        log(f"  wrote {p} ({len(sites):,} sites) -- run --merge-shards {shard_n} to finish")
        return

    log("stage 4/4: naming, merging, writing")
    out = write_outputs(a, idx, sites, pair_support, params, sched_diag, t_start)
    log(f"done in {(time.time() - t_start) / 60:.1f} min")

    if out["n_rbh_anchors"]:
        print()
        print("=" * 78)
        print("NOTE: RBH anchors carry gqn/explained/reliability = '.' (they were never genotyped")
        print("      by vg-call). filter_anchors_json_by_meta.py defaults to --missing fail, which")
        print("      would drop ALL of them. Pass --missing pass and filter RBH anchors on their")
        print("      own rbh_* sidecar columns instead.")
        print("=" * 78)


def name_rbh_sites(sites, snarl_names):
    """Assign final, globally deterministic RBH names.

    Mirrors vg-anchors' `<root>#<k>_a<allele>`: the left snarl of the pair plus a counter that
    restarts per left snarl. The counter is assigned HERE, over the fully-resolved global site
    list in a canonical order, rather than while sites are being produced -- a per-worker or
    per-shard counter would mint the same `k` for different sites.
    """
    ordered = sorted(sites, key=lambda s: (min(s["s1"], s["s2"]), max(s["s1"], s["s2"]),
                                           s.get("variant_type", ""), tuple(s.get("seqs", ()))))
    counter = Counter()
    named = []
    for site in ordered:
        left_sid, right_sid = min(site["s1"], site["s2"]), max(site["s1"], site["s2"])
        left = snarl_names[left_sid]
        k = counter[left]
        counter[left] += 1
        named.append({
            "site_id": f"{left}@rbh{k}",
            "left": left,
            "right": snarl_names[right_sid],
            "variant_type": site.get("variant_type", ""),
            "alleles": site["alleles"],
            "seqs": site.get("seqs", ["", ""]),
        })
    return named


def write_outputs(a, idx, sites, pair_support, params, sched_diag, t_start):
    snarl_names = idx["snarl_names"]
    named = name_rbh_sites(sites, snarl_names)

    # Reliability (optional) -------------------------------------------------------------------
    reliability, dropped_sites = {}, set()
    if a.run_binomial_reliability_checking:
        log("  running binomial reliability checking")
        rbh_by_site = {s["site_id"]: s["alleles"] for s in named}
        site_alleles = build_site_alleles(idx["read_allele"], rbh_by_site)
        reliability = compute_reliability(site_alleles, a.binomial_pvalue_threshold, log=log)
        write_reliable_sites_tsv(
            f"{a.out_prefix}.reliable_sites.tsv", reliability,
            name_of=lambda s: snarl_names[s] if isinstance(s, int) else s)
        if a.drop_unreliable:
            dropped_sites = {s for s, v in reliability.items() if not v["is_reliable"]}
            log(f"  --drop-unreliable: removing {len(dropped_sites):,} sites")

    # Journey check ------------------------------------------------------------------------------
    # The engine keeps a new RBH anchor off positions already taken on the read, but per (read,
    # strand). A read aligned both ways over the same bases has anchors on both strands, and shasta2
    # mirrors each entry onto the other strand (forward_position), so an RBH entry can land exactly
    # on a vg-call pin of the read's other strand (run10 chr1 and chr10, 2026-10-09). Such RBH
    # entries are dropped below; vg-call anchors stay byte-identical.
    sites_out = [s for s in named if s["site_id"] not in dropped_sites]
    rbh_reads = {e[0] for s in sites_out for entries in s["alleles"] for e in entries}
    read_len = load_read_lengths(a.reads_fasta, rbh_reads) if rbh_reads else {}
    rbh_at = rbh_journey_positions(sites_out, read_len)
    clash = {k for k, v in rbh_at.items() if len(v) > 1}   # RBH entries on top of each other
    min_anchor_reads = a.min_anchor_reads

    # Merged JSON + sidecar --------------------------------------------------------------------
    sidecar_rows, _hdr = load_sidecar(a.anchor_meta)
    json_path = f"{a.out_prefix}.jsonl"
    meta_path = f"{a.out_prefix}.anchor_meta.tsv"

    n_in = n_out = n_rbh = n_rbh_lost = 0
    dropped_vgcall = {s for s in dropped_sites if isinstance(s, int)}
    with open(json_path, "w") as jf, open(meta_path, "w") as mf:
        mf.write("\t".join(BASE_COLS + RBH_COLS) + "\n")
        jf.write("[")
        first = True

        # Pass 1: the original vg-call anchors, byte-identical read lists.
        from vgcall_adapter import _iter_json_array
        for rec in _iter_json_array(a.anchors_jsonl, progress_every=0):
            n_in += 1
            name = rec[0]
            snarl, _slot, _node = parse_anchor_name(name)
            if idx["snarl_index"].get(snarl) in dropped_vgcall:
                continue
            row = sidecar_rows.get(name)
            if row is None:
                sys.exit(f"ERROR: anchor {name!r} present in JSON but missing from the sidecar")
            if not first:
                jf.write(",")
            json.dump(rec, jf, separators=(",", ":"))
            first = False
            n_out += 1
            vals = [row.get(c, ".") for c in BASE_COLS]
            mf.write("\t".join(vals + ["vgcall_snarl"] + ["."] * (len(RBH_COLS) - 1)) + "\n")
            for e in rec[1]:
                if e[0] in read_len:
                    k = (e[0], forward_position(e[1], e[2], read_len[e[0]]))
                    if k in rbh_at:
                        clash.add(k)

        # Pass 2: the new RBH anchors, less the read entries that clash (journey check above). An
        # anchor that loses entries is dropped if fewer than --min-anchor-reads remain.
        drop = {x for k in clash for x in rbh_at[k]}
        for si, site in enumerate(sites_out):
            for allele_idx, entries in enumerate(site["alleles"]):
                kept = [e for ei, e in enumerate(entries) if (si, allele_idx, ei) not in drop]
                if len(kept) < len(entries) and len(kept) < min_anchor_reads:
                    n_rbh_lost += 1
                    continue
                entries = kept
                if not entries:
                    continue
                name = f"{site['site_id']}@a{allele_idx}"
                rec = [name, [[e[0], e[1], e[2], e[3]] for e in entries]]
                if not first:
                    jf.write(",")
                json.dump(rec, jf, separators=(",", ":"))
                first = False
                n_out += 1
                n_rbh += 1
                seq = site["seqs"][allele_idx] if allele_idx < len(site["seqs"]) else ""
                mf.write("\t".join([
                    name, ".", site["site_id"], str(allele_idx), str(allele_idx),
                    ".", ".", ".", str(len(entries)),
                    "rbh", site["site_id"], site["left"], site["right"],
                    site["variant_type"], seq or ".", str(len(entries)),
                ]) + "\n")
        jf.write("]")

    log(f"  wrote {json_path}: {n_out:,} anchors ({n_in:,} vg-call in, {n_rbh:,} RBH added)")
    log(f"  journey check: dropped {len(drop):,} RBH read entries at {len(clash):,} read positions "
        f"another anchor already holds, and {n_rbh_lost:,} RBH anchors left with fewer than "
        f"{min_anchor_reads} reads")

    # Union the per-shard stats files in merge mode, so the histogram describes the whole run.
    status_hist = Counter()
    stats_files = [f"{a.out_prefix}.rbh_pair_stats.tsv"]
    if a.merge_shards:
        stats_files = [f"{a.out_prefix}.shard{i}of{a.merge_shards}.rbh_pair_stats.tsv"
                       for i in range(a.merge_shards)]
    for ps in stats_files:
        if not os.path.exists(ps):
            continue
        with open(ps) as fh:
            for line in fh:
                if line.startswith("#") or line.startswith("snarl_1"):
                    continue
                f = line.split("\t")
                if len(f) > 2:
                    status_hist[f[2]] += 1

    meta = {
        "tool": "find_rbh_from_vgcall.py",
        "source_anchors_jsonl": os.path.abspath(a.anchors_jsonl),
        "coordinate_frame": "anchor_oriented",
        "params": params,
        "min_pair_reads": a.min_pair_reads,
        "shard": a.shard,
        "counts": {"anchors_in": n_in, "anchors_out": n_out, "rbh_anchors": n_rbh,
                   "rbh_sites": len(named), "snarls": len(snarl_names),
                   "rbh_read_entries_dropped_journey": len(drop),
                   "rbh_anchors_dropped_journey": n_rbh_lost},
        "poa_status_histogram": dict(status_hist),
        "scheduler": sched_diag,
        "binomial_reliability": {
            "ran": bool(a.run_binomial_reliability_checking),
            "threshold": a.binomial_pvalue_threshold,
            "dropped": len(dropped_sites),
            "note": "linkage-phasing statistic; NOT the same quantity as vg-call's "
                    "`reliability` column (mean per-read phred score)",
        },
        "rbh_gqn_note": "RBH anchors carry gqn/explained/reliability='.'; use --missing pass "
                        "in filter_anchors_json_by_meta.py or they are all dropped",
        "runtime_min": (time.time() - t_start) / 60,
    }
    with open(f"{a.out_prefix}.meta.json", "w") as fh:
        json.dump(meta, fh, indent=2)

    if status_hist:
        log(f"  POA status: {dict(status_hist.most_common())}")
    return {"n_rbh_anchors": n_rbh}


if __name__ == "__main__":
    main()
