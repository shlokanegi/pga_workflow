#!/usr/bin/env python3
"""Step 1: normalise both methods' anchors into two per-anchor tables sharing one site key.

Neither method is filtered here -- every generated anchor is carried across, including anchors
that a min-anchor-coverage (mac) step would later drop. Filtering, if wanted, is a downstream
choice on these tables.

OUTPUTS (both gzipped TSV, written under --out-dir)
  anchors_vganchors.tsv.gz   one row per vg-anchors anchor, all three types
  anchors_vgcall.tsv.gz      one row per vg-call anchor

Both carry `site_key`, the canonical boundary-node pair (see snarl_key.py), which is what joins
them in Step 2.

--------------------------------------------------------------------------------------------
THE THREE vg-anchors ANCHOR TYPES AND HOW EACH REACHES A SITE
--------------------------------------------------------------------------------------------
  snarl     `snarl_id` is numeric (178). The anchor IS a walk through the snarl, so its site is
            the canonical pair of the walk's first and last node.
  rbh       `snarl_id` is `<site>#<allele>` (205#0), a read-based het anchor built by POA over an
            adjacent snarl pair. Its site is `<site>`, resolved through the chunk's snarl_id map.
  hom_node  `snarl_id` is `<site>#h<k>` (583#h0). This anchor sits BETWEEN two snarls, so it has
            NO site of its own. The two flanking snarl ids come from its name
            (`node96346875_off1_s583_s584`) and are emitted as site_key + site_key_b. Downstream
            these are counted as FLANKING a site, never as evidence the site itself was anchored.

--------------------------------------------------------------------------------------------
TWO NAMING TRAPS IN THE vg-anchors FILES
--------------------------------------------------------------------------------------------
 1. In `*.sizes.extended.tsv` the first column `Sentinel_node` is a BARE NODE ID for snarl
    anchors, not the walk -- the walk is column `Anchor_path`. Classifying anchors by the name
    therefore finds zero snarl anchors. Everything here classifies on `snarl_id` instead.
 2. `*.extended.jsonl` names a snarl anchor by its WALK, so the TSV and the JSONL use different
    names for the same anchor. The `jsonl_name` column carries the JSONL spelling so Step 4 can
    join read lists without re-deriving it.

--------------------------------------------------------------------------------------------
CROSS-CHUNK DEDUP
--------------------------------------------------------------------------------------------
Adjacent chunks overlap (chr20: 88 and 89 overlap their predecessors by 445 and 403 leaf snarls),
so the same anchor can appear in two chunks. Rows are deduped on a globally unique `uid`:
  snarl     the walk            (node ids are graph-global, so this is unique on its own)
  hom_node  the anchor name     (embeds global node ids)
  rbh       "<chunk>_<name>"    (its snarl_id is chunk-local, so it MUST be namespaced -- this is
                                 the same prefixing vg-anchors' own combine step applies)
The `chunks` column lists every chunk a uid was seen in, so the overlap stays visible.
"""
import argparse
import gzip
import json
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from snarl_key import (canonical_key, classify_snarl_id, hom_flanking_snarl_ids,  # noqa: E402
                       load_chunk_snarl_id_map, die)

VA_COLS = ["uid", "anchor_name", "jsonl_name", "walk", "chunks", "anchor_type", "site_key",
           "site_key_b", "snarl_id_local", "site_snarl_id", "zygosity", "zyg_class",
           "is_reliable", "corrected_pvalue", "variant_type", "n_reads", "anchor_length"]

VC_COLS = ["anchor_name", "site_key", "snarl", "pin_node", "slot", "allele", "gqn", "explained",
           "reliability", "n_reads"]


def zyg_class(zygosity):
    """vg-anchors zygosity -> hom/het. 1 = hom, >=2 = het; anything else is unknown."""
    if zygosity is None or zygosity == "":
        return ""
    try:
        return "het" if int(zygosity) >= 2 else "hom"
    except ValueError:
        return ""


def load_reliable_snarls(path):
    """site id -> (zygosity, is_reliable, corrected_pvalue). Site ids are numeric or `<n>#<k>`."""
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(header)}
        c_s, c_z = idx["snarl_id"], idx["zygosity"]
        c_r, c_p = idx.get("is_reliable"), idx.get("corrected_pvalue")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= c_z:
                continue
            out[f[c_s]] = (f[c_z],
                           f[c_r].strip() if c_r is not None and len(f) > c_r else "",
                           f[c_p].strip() if c_p is not None and len(f) > c_p else "")
    return out


def load_variant_types(path):
    """site id -> 'SNP'|'MNP'|'INDEL'. Pretty-printed JSON dict, not line-delimited."""
    if not os.path.exists(path):
        return {}
    with open(path) as fh:
        return json.load(fh)


def build_vganchors(region_dir, chunks, out_path):
    rows, seen, chunks_of = [], {}, defaultdict(list)
    stats = Counter()

    for chunk in chunks:
        adir = os.path.join(region_dir, str(chunk), "anchors")
        sid2key = load_chunk_snarl_id_map(region_dir, chunk)
        rel = load_reliable_snarls(os.path.join(adir, "subgraph.anchors.json.reliable_snarls.tsv"))
        vtype = load_variant_types(
            os.path.join(adir, "subgraph.anchors.json.snarl_variant_type.jsonl"))

        ext = os.path.join(adir, "subgraph.anchors.json.subgraph.sizes.extended.tsv")
        with open(ext) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            idx = {n: i for i, n in enumerate(header)}
            for col in ("Sentinel_node", "snarl_id", "Anchor_path", "Anchor_length",
                        "bp_matched_reads"):
                if col not in idx:
                    die(f"{ext}: missing column {col!r}. Found: {header}")
            c_name, c_sid = idx["Sentinel_node"], idx["snarl_id"]
            c_path, c_len, c_reads = idx["Anchor_path"], idx["Anchor_length"], idx["bp_matched_reads"]

            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) <= c_reads:
                    continue
                name, sid = f[c_name], f[c_sid]
                kind, site_sid = classify_snarl_id(sid)
                stats[f"chunk{chunk}_{kind}"] += 1
                stats[f"type_{kind}"] += 1

                walk, site_key, site_key_b, jsonl_name = "", "", "", name
                if kind == "snarl":
                    walk = f[c_path]
                    jsonl_name = walk
                    site_key = canonical_key(walk) or ""
                    uid = walk
                elif kind == "rbh":
                    site_key = sid2key.get(site_sid, "")
                    uid = f"{chunk}_{name}"
                elif kind == "hom_node":
                    flank = hom_flanking_snarl_ids(name)
                    if flank:
                        site_key = sid2key.get(flank[0], "")
                        site_key_b = sid2key.get(flank[1], "")
                    else:
                        stats["hom_no_flank_in_name"] += 1
                    uid = name
                else:
                    stats["unknown_snarl_id_shape"] += 1
                    uid = f"{chunk}_{name}"

                if not site_key and kind != "unknown":
                    stats[f"unresolved_site_{kind}"] += 1

                if uid in seen:
                    stats["dedup_dropped"] += 1
                    chunks_of[uid].append(str(chunk))
                    continue
                seen[uid] = len(rows)
                chunks_of[uid].append(str(chunk))

                z, isrel, pval = rel.get(site_sid, ("", "", "")) if site_sid else ("", "", "")
                # an RBH anchor's own site row is keyed by the full `<site>#<allele>` id
                if kind == "rbh" and sid in rel:
                    z, isrel, pval = rel[sid]

                rows.append([uid, name, jsonl_name, walk, "", kind, site_key, site_key_b, sid,
                             site_sid or "", z, zyg_class(z), isrel, pval,
                             vtype.get(site_sid, "") if site_sid else "",
                             f[c_reads], f[c_len]])

    for uid, i in seen.items():
        rows[i][VA_COLS.index("chunks")] = ",".join(sorted(set(chunks_of[uid]), key=int))

    with gzip.open(out_path, "wt") as out:
        out.write("\t".join(VA_COLS) + "\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")
    return rows, stats


def build_vgcall(meta_tsv, out_path):
    rows, stats = [], Counter()
    with open(meta_tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(header)}
        for col in ("anchor_name", "node", "snarl", "slot", "allele", "gqn", "explained",
                    "n_reads"):
            if col not in idx:
                die(f"{meta_tsv}: missing column {col!r}. Found: {header}")
        c_rel = idx.get("reliability")           # only present from anchors-version 6
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= idx["n_reads"]:
                continue
            key = canonical_key(f[idx["snarl"]])
            if key is None:
                stats["unparseable_snarl"] += 1
                continue
            rows.append([f[idx["anchor_name"]], key, f[idx["snarl"]], f[idx["node"]],
                         f[idx["slot"]], f[idx["allele"]], f[idx["gqn"]], f[idx["explained"]],
                         f[c_rel] if c_rel is not None and len(f) > c_rel else "",
                         f[idx["n_reads"]]])
            stats["anchors"] += 1

    with gzip.open(out_path, "wt") as out:
        out.write("\t".join(VC_COLS) + "\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")
    return rows, stats


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--region-dir", required=True, help="vg-anchors region dir holding <chunk>/")
    ap.add_argument("--chunks", required=True, help="comma-separated chunk ids, e.g. 87,88,89")
    ap.add_argument("--vgcall-meta", required=True,
                    help="vg-call *.anchor_meta.tsv from vgcall_anchors_to_json.py")
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    chunks = [c.strip() for c in args.chunks.split(",") if c.strip()]
    os.makedirs(args.out_dir, exist_ok=True)

    va_path = os.path.join(args.out_dir, "anchors_vganchors.tsv.gz")
    vc_path = os.path.join(args.out_dir, "anchors_vgcall.tsv.gz")

    sys.stderr.write(f"[vg-anchors] chunks {','.join(chunks)}\n")
    va_rows, va_stats = build_vganchors(args.region_dir, chunks, va_path)
    sys.stderr.write(f"[vg-anchors] {len(va_rows):,} anchors -> {va_path}\n")
    for k in sorted(va_stats):
        if k.startswith("type_") or not k.startswith("chunk"):
            sys.stderr.write(f"    {k:28} {va_stats[k]:,}\n")

    sys.stderr.write(f"[vg-call]  {args.vgcall_meta}\n")
    vc_rows, vc_stats = build_vgcall(args.vgcall_meta, vc_path)
    sys.stderr.write(f"[vg-call]  {len(vc_rows):,} anchors -> {vc_path}\n")
    for k in sorted(vc_stats):
        sys.stderr.write(f"    {k:28} {vc_stats[k]:,}\n")

    # --- invariants: fail loudly rather than emit a table that quietly lost rows -------------
    if va_stats["unknown_snarl_id_shape"]:
        die(f"{va_stats['unknown_snarl_id_shape']} vg-anchors rows had an unrecognised snarl_id "
            f"shape; the classifier in snarl_key.py needs updating before these numbers mean "
            f"anything.")
    if vc_stats["unparseable_snarl"]:
        die(f"{vc_stats['unparseable_snarl']} vg-call rows had an unparseable snarl column.")

    report = os.path.join(args.out_dir, "build_anchor_tables.report.tsv")
    with open(report, "w") as out:
        out.write("metric\tvalue\n")
        out.write(f"vganchors_anchors\t{len(va_rows)}\n")
        for k in sorted(va_stats):
            out.write(f"vganchors_{k}\t{va_stats[k]}\n")
        out.write(f"vgcall_anchors\t{len(vc_rows)}\n")
    sys.stderr.write(f"wrote {report}\n")


if __name__ == "__main__":
    main()
