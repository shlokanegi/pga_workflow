#!/usr/bin/env python3
# vg-call-testing-wf copy of test_lr_giraffe_assembly/.../snarl_genotype_eval/vgcall_anchors_to_json.py
# (2026-10-14), changed only in how anchors are named: from anchors-version 8 a site inside one node
# (an off-panel edit, e.g. op35495.77.SC) has its start and end pins in the same node, told apart only
# by the `pin` column, so <snarl>@s<slot>@n<node> repeats. Those anchors, and only those, are named
# <snarl>@s<slot>@n<node>@p<pin>; every other name is as the shared converter writes it, so a set with
# no such sites converts byte-identically. The shared converter is left unchanged.
"""Convert a vg-call anchors TSV into the anchors-JSON array format.

This is a pure format converter. It rewrites one file into another shape, carrying every input
row across and losing nothing; it computes no biology and makes no judgement about the anchors.

--------------------------------------------------------------------------------------------
INPUT: vg-call anchors TSV (written for `#anchors-version 3`)
--------------------------------------------------------------------------------------------
A comment header, then two interleaved row types:

    #anchors-version 3            provenance/settings, one per line
    #graph / #sample / #reads     ...
    #H  A  node snarl slot allele gqn explained     <- column names for A rows
    #H  R  read_id strand offset score              <- column names for R rows
    #read  <id>  <name>                             read-name interning table
    A  <node>  <snarl>  <slot>  <allele>  <gqn>  <explained>
    R  <read_id>  <strand>  <offset>  <score>       belongs to the A row above it

Semantics quoted from the input's own header notes:
  * "an anchor is a zero-length pin at the junction between a snarl boundary node and the site
    interior. There is no anchor sequence and no length."
  * "R rows belong to the A row above them and do not repeat its key. The file is already ordered
    by node; do not sort it."
  * "offset is the 0-based index, in the read AS SEQUENCED, of the last base before the pin ...
    For the oriented read, use (read length - 1 - offset)."
  * "slot indexes the settled PHASED pair ... A homozygous site collapses to one slot".
  * "allele is the index into the site's candidate traversal set, which is NOT the VCF ALT
    number ... Use slot to join to GT".

--------------------------------------------------------------------------------------------
OUTPUT: a single JSON array
--------------------------------------------------------------------------------------------
    [ ["<anchor name>", [[read_name, strand, start, end], ...]], ... ]

Written as ONE JSON document on one line. Files of this kind carry a `.jsonl` suffix by
convention but are not line-delimited: the reference file used to derive this format contains no
newline at all and is read with a single `json.load`.

Two sidecars are written next to it:
  <out>.anchor_meta.tsv   every A-row column, per anchor, so nothing in the input is lost
  <out>.meta.json         provenance: input header verbatim, options used, counts, and the
                          coordinate frame the values are in

--------------------------------------------------------------------------------------------
MAPPING
--------------------------------------------------------------------------------------------
  one A row  ->  one output record            (grain is preserved exactly, 1:1)
  one R row  ->  one [name, strand, s, e]     (grain is preserved exactly, 1:1)

  name    "<snarl>@s<slot>@n<node>", e.g. ">96335294>96335665@s0@n96335665"
  s, e    both set to `offset`: the anchor is a zero-length pin, so the interval is empty

--------------------------------------------------------------------------------------------
ASSUMPTIONS -- each one is checked at runtime where that is possible
--------------------------------------------------------------------------------------------
 1. R rows attach to the preceding A row. Stated by the input header; relied upon absolutely.
    An R row appearing before any A row is counted and dropped (reported as `orphan_r_rows`).
 2. Column positions come from the `#H` lines, not from hard-coded indices, so a reordered or
    extended future version still parses. If `#H` is absent the documented v3 order is assumed
    and a warning is issued.
 3. `#anchors-version` is 3, 5, 6 or 7. All were read and confirmed to share the offset
    convention quoted above and the same (node, snarl, slot) grain, so they convert identically.
    What changed between them:
      v5  a nested HAPLOID site's `slot` now holds the strand, where v4 wrote 0 for both. That is
          a change in what `slot` MEANS, not in how it parses, and it makes v5 the safer input --
          under v4 the two strands of such a site collapse to one (node, snarl, slot) key, which
          this converter would reject as a duplicate anchor name.
      v6  A rows carry an extra trailing `reliability` column (the site's mean read score). Column
          positions come from the `#H` line, so it is picked up with no code change and lands in
          the .anchor_meta.tsv sidecar alongside the other A columns.
      v7  `gqn` becomes SIGNED, range [-1,1]: negative means the linkage layer called AGAINST the
          reads at this site (37.8% false-positive rate there, vs 8.6% overall, per the header).
          This converter never reads or interprets gqn -- it is carried through as an opaque
          string column exactly as before -- so the change is invisible here and matters only to
          a DOWNSTREAM consumer that thresholds on gqn (a plain `gqn >= 0.3` filter already
          excludes every negative value, which is probably the intent; a filter that wanted
          "linkage disagreed with the reads" specifically would instead select on gqn < 0).
    Any other version still converts but warns.
 4. Every R row's `read_id` resolves in the `#read` table. Unresolvable ids are counted and
    dropped (`reads_unresolved`); a non-zero count means the input is inconsistent.
 5. A zero-length pin is represented as start == end. This matches the reference file, where
    375,238 of 375,238 sampled read entries had start == end.
 6. Input order is preserved. The header says the file is already ordered by node and must not be
    sorted, so records are emitted in the order encountered.
 7. Anchor names must be unique, since a consumer may key on them. `(snarl, slot)` is NOT unique
    -- a site is pinned at BOTH of its boundary nodes -- so the node is part of the name. This is
    enforced: a duplicate name aborts the run rather than silently shadowing an earlier record.
 8. Free-form names are acceptable to the format. The reference file mixes path-style names
    (">n>n>n") with descriptive ones ("node96876904_off53_s30529_s30530"), so the "@s..@n.."
    suffix is within convention. The suffix contains no '<' or '>', so a reader tokenising the
    name with [<>](\\d+) still recovers exactly the snarl's boundary pair.

--------------------------------------------------------------------------------------------
LIMITS -- what this converter cannot do, and what would be needed
--------------------------------------------------------------------------------------------
 A. COORDINATE FRAME. Input offsets are "as sequenced", and are NOT pre-reflected: walking a
    read through the file's node order, strand-0 offsets rise and strand-1 offsets fall,
    monotonically, in 4,275/4,275 and 4,442/4,442 reads respectively. Raw as-sequenced values
    behave exactly that way; pre-reflected ones would rise on both strands.
      Converting strand 1 to the oriented frame (length - 1 - offset) needs each read's length,
    which the input does not carry -- it interns names only. Any table of read name -> length
    works, including one derived from the read FASTA, and `--read-lengths` then emits
    `"coordinate_frame": "anchor_oriented"`; the default stays `"as_sequenced"`.
      The two frames agree on strand 0 and differ on strand 1, so using the wrong one is invisible
    in aggregate and wrong per read. `.meta.json` always records which frame was written, and
    every offset is checked to fall inside its read so a length table for a different read set
    (trimmed, error-corrected) aborts instead of silently corrupting the output.
 B. FULL ALLELE WALKS. The input gives a boundary pair plus an `allele` index into a candidate
    traversal set it does not include, so interior nodes cannot be recovered from this file.
    Resolving them requires the graph named in the `#graph` header line.
 C. UPSTREAM FILTERS ALREADY APPLIED. The `#filters` header records what vg-call already removed
    (e.g. `min-reads=2`). `--min-reads` here is an ADDITIONAL filter on top of that, not a
    restatement of it.
"""
import argparse
import gzip
import json
import os
import sys

# versions whose header notes were read and confirmed to describe the same A/R columns and the
# same offset convention. See ASSUMPTIONS 3 for what differs between them.
KNOWN_VERSIONS = ("3", "5", "6", "7")
# fallback column order, used only if the file carries no #H lines
DEFAULT_COLS = {"A": ["node", "snarl", "slot", "allele", "gqn", "explained"],
                "R": ["read_id", "strand", "offset", "score"]}


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def load_read_lengths(path):
    """name -> length. Accepts any TSV whose first two columns are name and length, which covers
    a plain 2-column table, a .fai, and a GAF (qname, qlen)."""
    lens = {}
    with opener(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 2:
                continue
            try:
                lens[f[0]] = int(f[1])
            except ValueError:
                continue
    return lens


def read_header(path):
    """-> (cols, names, header_lines, version). cols[rowtype][colname] = field index in the row."""
    cols, names, header, version = {}, {}, [], None
    with opener(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "#H" and len(f) >= 3:
                # "#H  A  node snarl ..." -> field 0 is the row tag, so data starts at index 1
                cols[f[1]] = {name: i + 1 for i, name in enumerate(f[2:])}
            elif f[0] == "#read" and len(f) >= 3:
                names[f[1]] = f[2]
            else:
                header.append(line.rstrip("\n"))
                if f[0] == "#anchors-version" and len(f) >= 2:
                    version = f[1]
    return cols, names, header, version


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-tsv", required=True, help="vg-call anchors TSV (optionally .gz)")
    ap.add_argument("--out-json", required=True, help="output JSON array")
    ap.add_argument("--read-lengths", help="TSV/fai/GAF/FASTA-derived table of read name -> "
                                           "length. Supplying it converts strand-1 offsets to "
                                           "(length - 1 - offset); without it coordinates stay as "
                                           "sequenced. See LIMITS A.")
    ap.add_argument("--max-offset-violations", type=int, default=0,
                    help="abort if more than this many offsets fall outside their read "
                         "(offset >= length). An as-sequenced offset is an index INTO the read, so "
                         "any violation means the length table describes a different read set -- "
                         "e.g. error-corrected or trimmed reads. Default 0: fail on the first.")
    ap.add_argument("--het-only", action="store_true",
                    help="keep only snarls that settled into two slots, i.e. drop homozygous "
                         "sites, which collapse to a single slot")
    ap.add_argument("--min-reads", type=int, default=0,
                    help="drop anchors supported by fewer than this many reads. This is applied "
                         "ON TOP OF whatever the input's #filters line already removed.")
    args = ap.parse_args()

    lens = load_read_lengths(args.read_lengths) if args.read_lengths else None
    frame = "anchor_oriented" if lens else "as_sequenced"

    cols, names, header_lines, version = read_header(args.in_tsv)
    if version not in KNOWN_VERSIONS:
        sys.stderr.write(f"[convert] WARNING: #anchors-version is {version!r}; this converter was "
                         f"checked against {'/'.join(KNOWN_VERSIONS)}. Confirm the header notes "
                         f"still describe the same semantics before trusting the output.\n")
    else:
        sys.stderr.write(f"[convert] #anchors-version {version} (known-compatible)\n")
    for rt in ("A", "R"):
        if rt not in cols:
            sys.stderr.write(f"[convert] WARNING: no '#H {rt}' line; assuming the documented v3 "
                             f"column order {DEFAULT_COLS[rt]}\n")
            cols[rt] = {n: i + 1 for i, n in enumerate(DEFAULT_COLS[rt])}
    A, R = cols["A"], cols["R"]
    a_order = [c for c, _ in sorted(A.items(), key=lambda kv: kv[1])]   # A columns, in file order
    sys.stderr.write(f"[convert] interned reads: {len(names):,}\n")
    sys.stderr.write(f"[convert] A columns: {a_order}\n")

    # pass 1: how many slots each snarl settled into (only needed for --het-only)
    slots_per_snarl = {}
    if args.het_only:
        with opener(args.in_tsv) as fh:
            for line in fh:
                if line[0] == "A":
                    f = line.rstrip("\n").split("\t")
                    slots_per_snarl.setdefault(f[A["snarl"]], set()).add(f[A["slot"]])
        n2 = sum(1 for v in slots_per_snarl.values() if len(v) >= 2)
        sys.stderr.write(f"[convert] snarls: {len(slots_per_snarl):,} ({n2:,} with two slots)\n")

    # pass 1b: the (snarl, slot, node) keys more than one A row shares -- a site inside one node, whose
    # start and end pins are in that node. Those anchors are named with their pin as well.
    repeated = set()
    if "pin" in A:
        key_count = {}
        with opener(args.in_tsv) as fh:
            for line in fh:
                if line[0] == "A":
                    f = line.rstrip("\n").split("\t")
                    k = (f[A["snarl"]], f[A["slot"]], f[A["node"]])
                    key_count[k] = key_count.get(k, 0) + 1
        repeated = {k for k, n in key_count.items() if n > 1}
        del key_count
    sys.stderr.write(f"[convert] (snarl, slot, node) keys shared by several pins, named with @p: "
                     f"{len(repeated):,}\n")

    n_rec = n_read = n_hom = n_few = n_nolen = n_unres = n_orphan = n_badoff = 0
    n_pin_named = 0
    seen = set()
    side_path = os.path.splitext(args.out_json)[0] + ".anchor_meta.tsv"

    with opener(args.in_tsv) as fh, open(args.out_json, "w") as out, open(side_path, "w") as side:
        side.write("anchor_name\t" + "\t".join(a_order) + "\tn_reads\n")
        out.write("[")
        first = True
        cur, reads = None, []

        def flush():
            nonlocal first, cur, reads, n_rec, n_read, n_hom, n_few, n_pin_named
            if cur is None:
                return
            if args.het_only and len(slots_per_snarl.get(cur[A["snarl"]], ())) < 2:
                n_hom += 1
            elif len(reads) < args.min_reads:
                n_few += 1
            else:
                # node is part of the name because (snarl, slot) is not unique: a site is pinned
                # at both of its boundary nodes, so that pair alone collides on roughly half of
                # all records and would shadow one pin's reads in any name-keyed reader
                name = f"{cur[A['snarl']]}@s{cur[A['slot']]}@n{cur[A['node']]}"
                if repeated and (cur[A["snarl"]], cur[A["slot"]], cur[A["node"]]) in repeated:
                    name += f"@p{cur[A['pin']]}"
                    n_pin_named += 1
                if name in seen:
                    sys.exit(f"ERROR: duplicate anchor name {name!r}. Names must be unique; the "
                             f"input violates the assumed (node, snarl, slot) grain.")
                seen.add(name)
                out.write("" if first else ",")
                out.write(json.dumps([name, reads], separators=(",", ":")))
                side.write(name + "\t" + "\t".join(cur[A[c]] for c in a_order)
                           + f"\t{len(reads)}\n")
                n_rec += 1
                n_read += len(reads)
                first = False
            cur, reads = None, []

        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "A":
                flush()
                cur = f
            elif f[0] == "R":
                if cur is None:
                    n_orphan += 1
                    continue
                nm = names.get(f[R["read_id"]])
                if nm is None:
                    n_unres += 1
                    continue
                strand = int(f[R["strand"]])
                pos = int(f[R["offset"]])
                if lens is not None:
                    L = lens.get(nm)
                    if L is None:
                        if strand == 1:
                            n_nolen += 1
                    else:
                        # an as-sequenced offset indexes INTO the read, so it must be < length.
                        # A violation means this table is for a different read set (trimmed or
                        # error-corrected), which would silently corrupt every reflected value.
                        if pos >= L:
                            n_badoff += 1
                            if n_badoff > args.max_offset_violations:
                                sys.exit(
                                    f"ERROR: offset {pos} >= length {L} for read {nm!r}. The "
                                    f"--read-lengths table does not describe the reads this TSV "
                                    f"was built from. Reflecting with it would corrupt every "
                                    f"strand-1 coordinate. (Raise --max-offset-violations only if "
                                    f"you understand why they differ.)")
                        elif strand == 1:
                            pos = L - 1 - pos
                reads.append([nm, strand, pos, pos])   # zero-length pin
        flush()
        out.write("]")

    meta = {
        "converter": os.path.basename(__file__),
        "source_tsv": os.path.abspath(args.in_tsv),
        "source_header": header_lines,
        "source_anchors_version": version,
        "a_columns": a_order,
        "record_grain": "one record per A row, i.e. per (node, snarl, slot)",
        "anchor_name_format": "<snarl>@s<slot>@n<node>, plus @p<pin> where a site's pins share a node",
        "interval_convention": "start == end; a vg-call anchor is a zero-length pin",
        "coordinate_frame": frame,
        "coordinate_note": (
            "strand-1 offsets converted to (read_length - 1 - offset)" if lens else
            "AS SEQUENCED, exactly as the input records them. Strand-1 values have NOT been "
            "converted to the oriented frame; re-run with --read-lengths if the reader needs that."),
        "options": {"het_only": args.het_only, "min_reads": args.min_reads,
                    "read_lengths": os.path.abspath(args.read_lengths) if args.read_lengths else None},
        "counts": {"records": n_rec, "read_entries": n_read,
                   "dropped_homozygous": n_hom, "dropped_min_reads": n_few,
                   "reads_unresolved": n_unres, "orphan_r_rows": n_orphan,
                   "strand1_reads_missing_length": n_nolen,
                   "offsets_outside_read": n_badoff,
                   "anchors_named_with_pin": n_pin_named},
    }
    with open(os.path.splitext(args.out_json)[0] + ".meta.json", "w") as mh:
        json.dump(meta, mh, indent=1)

    sys.stderr.write(f"[convert] wrote {n_rec:,} anchors / {n_read:,} read entries -> "
                     f"{args.out_json}\n")
    sys.stderr.write(f"[convert] coordinate_frame={frame}\n")
    for label, n in (("unresolvable read ids", n_unres), ("orphan R rows", n_orphan),
                     ("strand-1 reads with no length", n_nolen),
                     ("offsets outside their read", n_badoff)):
        if n:
            sys.stderr.write(f"[convert] WARNING: {n:,} {label} (dropped or left unconverted)\n")
    if args.het_only:
        sys.stderr.write(f"[convert] dropped {n_hom:,} homozygous-site anchors\n")
    if args.min_reads:
        sys.stderr.write(f"[convert] dropped {n_few:,} anchors under --min-reads\n")


if __name__ == "__main__":
    main()
