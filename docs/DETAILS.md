# PGA workflow in detail

This page explains what each step does and why it is there, for anyone running, changing or reviewing the
workflow. The [README](../README.md) covers setup; [CHANGELOG.md](../CHANGELOG.md) has the exact tool versions.

- [Inputs made beforehand](#inputs-made-beforehand)
- [vg call](#vg-call)
- [Pin offsets](#pin-offsets)
- [Splitting the call per chromosome](#splitting-the-call-per-chromosome)
- [Reads per chromosome](#reads-per-chromosome)
- [Anchors TSV to JSON](#anchors-tsv-to-json)
- [VNTR pruning](#vntr-pruning)
- [Read-based het anchors (optional)](#read-based-het-anchors-optional)
- [Quality filter](#quality-filter)
- [Coverage filter](#coverage-filter)
- [shasta2](#shasta2)
- [Scoring](#scoring)
- [How the sweep shares work](#how-the-sweep-shares-work)
- [Resources](#resources)
- [Working on the workflow](#working-on-the-workflow)
- [Known limitations](#known-limitations)

## Inputs made beforehand

The workflow starts from a haplotype-sampled graph and the reads aligned to it. For PGA cov 10 these were made as
follows (vg versions in [CHANGELOG.md](../CHANGELOG.md)).

1. **Panel graph.** An unclipped HPRC Minigraph-Cactus graph on CHM13 (`hprc-oct9-mc-chm13-pgrealign-noclip`), with
   HG002's haplotypes removed so the sample is not in its own panel: 232 samples, 462 haplotypes.
2. **Haplotype index.** `vg haplotypes` index (`.hapl`) with `--kmer-length 29 --window-length 11
   --subchain-kmers`, built from the graph's r-index and its top-level distance index. On an unclipped graph the
   distance index needs `-P CHM13`; without it the index build stops with "top-level chain ... is a loop".
3. **Sampling.** `vg haplotypes --preset model --num-haplotypes 32 --include-reference --set-reference CHM13
   --ignore-homopolymers 8`, counting the 29-mers of the sample's own ONT reads (a KFF file), so one read set is used
   throughout. The model preset first picks the pair of panel haplotypes that best explains the k-mer counts along
   each chromosome, then adds haplotypes greedily in subchains of about 10 kb.
4. **Alignment.** The sampled graph without the CHM13 paths (`vg gbwt -R CHM13`), so reads are not drawn to the
   reference; `vg autoindex --workflow lr-giraffe`; `vg giraffe --parameter-preset r10`; the GAF sorted, bgzipped and
   indexed with `tabix -p gaf`. Removing the reference keeps every other node ID, so vg call reads these alignments
   against the sampled graph **with** the CHM13 paths, which name the chromosomes.
5. **Reads.** All reads as one FASTA (`vg_call.full_reads_fasta`), named as in the GAF.

## vg call

`vg call --read-likelihood` genotypes every snarl of the graph from the likelihood of the reads under each genotype.
With `--anchors-out` it also writes anchors: the reads at each genotyped snarl's boundaries, grouped by the called
allele they fit, plus **fill anchors**, points every 1 kb along unbranched stretches. Each anchor lists, per read,
the read, its strand and the offset of the pin.

PGA cov 10 calls the whole genome once:

```
vg call <sampled graph with CHM13> -S CHM13 -s HG002 -t 64 --read-likelihood \
    --preset ont --phased --ploidy-preset chm13v2.XY --anchors-min-q 10 \
    --gaf-reads <sorted GAF> --gaf-index <GAF .tbi> --anchors-out anchors.tsv > calls.vcf
```

| Option | Effect |
|---|---|
| `--preset ont` | Settings for ONT reads: read phasing, regenotyping, ONT gap costs |
| `--phased` | Phased genotypes from the linkage model |
| `--ploidy-preset chm13v2.XY` | One copy of chrX and chrY outside the pseudoautosomal regions |
| `--anchors-min-q 10` | A read joins an anchor only if its placement has confidence of at least Q10 |

- `wholegenome: true` makes this one call (`-S <ref_sample>`), split per chromosome afterwards. Without it, the
  workflow runs one call per chromosome (`-p <ref_sample>#0#<chrom>`).
- `vg_call.read_source: tabix` reads the sorted GAF through its tabix index; `gafbase` reads GBZ-base and GAF-base
  databases that the workflow builds first (rules `gbz_db`, `gaf_db`). For a whole-genome call tabix is the faster
  one.
- The read files are copied to node-local scratch first: every read window is a random read, which over a network
  filesystem pays the latency each time.
- `vg.info` beside the output records the build (commit, date, flags) and the exact command. A call fails if the
  anchors' `#vg-version` does not name the set's commit, or if its VCF has no records.
- vg is built with `scripts/build_vg.sh <commit>`: a static binary `vg_<sha9>` plus `vg_<sha9>.info`, built for the
  nehalem x86-64 target so it runs on any node. Unset `CPATH` and similar include-path variables first: headers
  from other installs on those paths can break the static link.

## Pin offsets

The anchors TSV gives each pin as the index of a base: on strand 0 the pin follows base `offset`, on strand 1 it
precedes it. shasta2 places an anchor at a junction, the number of bases before it in the oriented read, and moves
it to the other strand as `read length - position`. The converter writes strand 0 as given and strand 1 as
`length - 1 - offset`, so every pin lands one base short of its junction. On one strand that is a uniform shift;
across strands it is 2 bp, and two pins 2 bp apart on opposite strands reach shasta2 at the same read position.
shasta2 then stops with "Invalid Journey ... Two anchors at the same position of an oriented read".

`scripts/fix_pin_offsets.py` moves the pins so the converter emits junctions: strand 0 `offset + 1`, strand 1
`offset - 1`. It drops pins at the very end of a read, which have no sequence past them, and checks that no two pins
of a read share a junction. Anchors of neighbouring sites can share a read position genuinely; `--drop-collisions`
removes those pins (the read keeps its other anchors), lists them, and checks again. The output carries a `#note`
line saying it was rewritten.

The fix stays a manual step, run once on each anchors TSV before the workflow converts it (README, Quick start),
until vg call writes junctions itself. Converted anchors are never shifted twice: the workflow does not apply it.

## Splitting the call per chromosome

Rule `chrom_node_ranges` reads the first and last node of each CHM13 path. Each chromosome owns the block of node
IDs up to the next chromosome's first node, because the graph numbers every chromosome's nodes, non-reference ones
included, in one block. `scripts/split_anchors_by_chrom.py` cuts the anchors and the VCF by these blocks, all
chromosomes in one pass, and checks that every VCF record's snarl lies in its chromosome's block.

## Reads per chromosome

Each chromosome is assembled from its own reads, `reads_fasta` with `{chrom}` filled in.

- **The reads its anchors name** (rule `reads_from_anchors`, the default for whole-genome sets): every read in the
  chromosome's anchors, pulled from `full_reads_fasta`, all chromosomes in one pass. shasta2 with external anchors
  cannot use a read without anchors anyway.
- **The reads aligned to it** (rules `gaf_read_chroms`, `reads_from_gaf`, `check_gaf_reads`): every read whose
  alignment lies in the chromosome's node block, at any mapping quality. This set suits a comparison with another
  assembler on the same reads; `check_gaf_reads` fails unless it contains every read the anchors name.
- `reads_fasta_by_chrom: {chr20: <FASTA>}` overrides the reads for the chromosomes it names.

## Anchors TSV to JSON

Rule `tsv_to_json` converts a chromosome's anchors to the JSON the later steps read, in the `anchor_oriented` frame:
strand-1 offsets are reflected with the read length (rule `read_lengths`), so one coordinate means the same place
on both strands. Downstream scripts refuse the unreflected frame rather than reflect twice.

- Anchor names are `<snarl>@s<slot>@n<node>`. Two pins of a site can share a node (an off-panel edit inside one
  node); `scripts/vgcall_anchors_to_json_pin.py` names those `<snarl>@s<slot>@n<node>@p<pin>`.
- Beside the JSON: `anchors.anchor_meta.tsv`, the site annotations of every anchor (GQN, reliability and others),
  which the filters read, and `anchors.meta.json`, the provenance each step extends.

## VNTR pruning

In long VNTRs and tandem-repeat arrays, reads disagree about where an anchor is: ONT length errors add up over the
repeat, and HG002 can carry copies the graph lacks, whose reads are pinned to the graph's copies. shasta2 follows
those anchors and collapses or breaks the repeat. Pruning drops the anchors inside such repeats and keeps their
flanks, so shasta2 crosses the repeat on read overlap alone.

| Stage | Script | Output |
|---|---|---|
| 1 | `01_journeys_edges.py` | each read's anchor sequence and the edges between anchors |
| 2 | `02_self_match.py` | 12-mer self-matches around each anchor (repetitive sequence) |
| 3 | `03_score_cluster.py` | length stutter per edge, CHM13 placement, clusters (`vntr` = stutter and self-match; `selfmatch`-only) |
| 7 | `07_prune_candidates.py` | the drop list for the mode |
| 8 | `08_apply_drops.py` | the pruned anchors |

A mode is built from letters:

| Part | Drops |
|---|---|
| `interior` | every member anchor of a long VNTR cluster (flank anchors kept) |
| `S<n>` | a VNTR cluster counts as long from `n` bp of read or CHM13 span (default `vntr_pruning.min_span`); `S0` makes every VNTR cluster long |
| `H<n>` | also the members of long self-match-only clusters with at least `n` het sites per kb of CHM13 span |
| `A<s>` | also every anchor inside a long tandem-repeat array (`array_bed`; arrays touching cenSat left out) that holds a cluster with stutter of at least `s` |
| `X<d>`, `D<d>` | windows where reads agree on a length change of at least `d` bp but place it in different edges; single read pins |
| `P<n>` | instead: only the anchors misplaced in at least `n`% of their reads |

PGA cov 10 uses `interiorH10A20S0`. Each mode makes a copy `<set>_vntr<Mode>` of every anchor set, which reuses the
set's converted anchors through symlinks (rule `link_raw_anchors`). Stages 1 to 3 run once per set and chromosome
(about 3 minutes); the per-chromosome CHM13 walks they need come from the graph (rule `vntr_resources`).

## Read-based het anchors (optional)

`rbh_modes: [rbh]` adds anchors at heterozygous sites that the reads show between vg call's sites: the read segments
between two adjacent sites are aligned with abPOA, het alleles found, and their linkage to neighbouring sites
tested (binomial). The quality filter is then class-aware: vg call anchors by GQN and reliability, RBH anchors by
their linkage test. `rbhnobinom` skips the test and keeps every RBH anchor. Neither is part of the current method.

These modes load the het-finding code from a checkout of [vg_anchors](https://github.com/shlokanegi/vg_anchors)
(`vg_anchors_root`), as of its development branch `feature/chunk-point-finding`, and need `abpoa_bin`.
`snakemake results/<run>/<chrom>/<set>/anchors/rbh/verify.txt` writes a check of an RBH set (no two anchors at one
read position, conservation, strand frame).

## Quality filter

Each anchor carries its site's annotations from vg call. Two are thresholded:

- **GQN**: a normalized genotype quality in [-1, 1]; negative when the linkage model called against the reads.
- **Reliability**: the site's mean read score.

Both are site-level, so a site is kept or dropped whole. An anchor whose value is `.` (undefined) is dropped, except
fill anchors with `keep_fill: true`: they mark unbranched stretches and carry no site quality. PGA cov 10 keeps GQN
≥ 0.3 and reliability ≥ 8 with `keep_fill: true` (folder `gqn0.3_rel8.0_fill`). Further options, each adding a
suffix to the folder name, are documented at `qual_tag()` in the Snakefile (`combine: or`, SV and homozygous-anchor
rescues).

## Coverage filter

`macs: [10]` keeps anchors with at least 10 reads. A named keep-list can stand in for a number: `cov_policies:
{<tag>: {keep_list: <file with {chrom}>}}`, or `cov_policy_dir: <dir>` where every subfolder `<tag>/` holds
`<chrom>.txt`. The stage `mac<tag>/` then keeps exactly the anchors listed.

## shasta2

### Build

```bash
git clone https://github.com/paoloshasta/shasta2.git && cd shasta2
git checkout 325b9acdd3b0f3a504f8200767afe60a26c4b181
git apply /path/to/pga_workflow/patches/shasta2/325b9ac_bc1kmmpsc2pbx2pssd.diff
mkdir ../shasta2-build && cd ../shasta2-build
cmake ../shasta2 -DBUILD_PYTHON_MODULE=OFF && make all -j 16
cp Executable/shasta2 /path/to/shasta2_325b9ac_bc1kmmpsc2pbx2pssd
```

### The patch

[`patches/shasta2/325b9ac_bc1kmmpsc2pbx2pssd.diff`](../patches/shasta2/325b9ac_bc1kmmpsc2pbx2pssd.diff) changes
three files of shasta2 325b9ac. Its parts were added one at a time, and the binary is named after them.

| Part | What it changes | Why |
|---|---|---|
| `bc1kmm` | Bubble cleanup merges two branches only when their lengths differ by at least 1 kb | Merging heterozygous STR bubbles (differences under 1 kb) broke phasing in the arms; copy-number bubbles in satellite arrays differ by whole units |
| `psc2` | At the start of the pseudo-assembly step, each superbubble with at most 1 kb inside is replaced by its best-supported simple path (most anchors, then highest minimum coverage) | Pseudo-assembly paths ended at tiny unresolved tangles |
| `pbx2` | At the end of the pseudo-assembly step, each remaining superbubble is linked through its best path; its other edges stay as separate segments | Pseudo contigs ended at unphased bubbles; no sequence is dropped |
| `pss`, `psst` | Where the reads do not decide how a segment between two bubbles pairs its haplotypes, vg call's haplotype slots (`@s0` / `@s1` in anchor names) decide; reads win when they lead by at least one read and the other pairing has at most a fifth as many | In long homozygous stretches no read spans both bubbles, and shasta2 fell back on an arbitrary pairing; vg call phases through the panel |
| `pssc` | The slot orientation is carried through chains of bubbles that hold no slot information themselves | Long homozygous stretches are several such decisions in a row |
| `pssd` | A segment between two bubbles at the coverage of one branch (below 0.7 of the two branches' summed coverage) is attached to that haplotype only | Such a segment belongs to one parent; copying it into both haplotypes duplicated it falsely |

The pseudo-assembly step also logs every pairing decision to `ShastaRun/PseudoPhasing-opt20.tsv`.

### Configuration and run

- The conf, `ONT-R10.4.1-sup5.0.0-40x-60kb-Q25-pangenome-2026.10.08.conf`, ships in shasta2's `conf/` folder: settings
  for external anchors (anchor-graph edge coverage thresholds 6 reads and 0.25 as a fraction, superbubble distance
  100, MSA1, the R10.4.1 sup5.0.0 homopolymer model, pseudo-assembly on). PGA cov 10 overrides one setting:
  `--min-anchor-graph-edge-coverage-fraction 0.15`.
- The workflow adds `--external-anchors-name <anchors> --k 0 --min-read-length 0 --write-assembly-details
  --write-intermediate-assembly-stages=1`, then the parameter set's options. Options on the command line override
  the conf.
- shasta2 maps its binary data into memory, which fails on some network filesystems (SIGBUS), so it runs in
  node-local scratch (`$TMPDIR`, else `tmp_dir`) and the run is copied back.
- **Anchor conversion.** The JSON anchors are written in shasta2's binary `ExternalAnchors` format by shasta2's
  Python module, inside the image `quay.io/shnegi/test-shasta2:b2fe0b9`
  ([`containers/shasta2-convert/`](../containers/shasta2-convert/)). Read names become shasta2 read indices in the
  order of the reads FASTA. The image's module (shasta2 b2fe0b9) writes the format 325b9ac reads.
- Outputs: `Assembly-Final.fasta` (the assembly graph's contigs) and `Assembly-Pseudo.fasta` (the pseudo-assembly:
  two haplotype sequences per chromosome where the graph allows). The workflow scores the pseudo-assembly when the
  parameter set lists `--create-pseudo-assembly`.

## Scoring

`scripts/alignment_chain.sh` aligns each assembly to the HG002 Q100 v1.1 assembly (both haplotypes):

1. `minimap2 -cx asm10 --eqx --cs` to a PAF, then analyzePaf statistics;
2. `minimap2 -ax asm10` to a sorted, indexed BAM;
3. the PAF clipped to leave out cenSat (`scripts/metrics/clip_censats_from_paf.py`), and analyzePaf on it;
4. lassen.

`scripts/metrics/paf_metrics.py` then scores the assembly against a fixed truth: both haplotypes of the chromosome
minus cenSat ± 30 kb, so every assembly has the same denominator.

| Metric | Definition |
|---|---|
| covered bp | union of the reference spans of the kept contigs, inside the mask. A contig is scored by its best alignment and kept if that alignment has MAPQ ≥ 1 and at most 1% mismatches (Q20) |
| uncovered bp | truth bp − covered bp |
| mismatches, ins bp, del bp | from the alignment's `cs` tag, counted inside the mask |
| QV | phred of (mismatches + ins bp + del bp + uncovered bp) / truth bp |
| aligned phased NG50 | NG50 of the contigs' aligned reference spans inside the mask |

`uncovered.bed`, `mismatches.bed` and `indels.bed` list each counted error; both BED scripts check their totals
against `metrics.tsv` before they finish. Insertions are 1 bp markers at the insertion point, so sum their `len`
column, not their widths. `funnel/` counts homozygous and heterozygous sites at each filter stage, and
`summary.tsv` joins those counts to the metrics, one row per assembly, to show whether a setting scored worse
because it dropped het anchors.

## How the sweep shares work

The results path follows the steps, so each step is computed once and shared by everything after it:

```
results/<run>/<chrom>/<set>/anchors/<rbh>/<qual>/mac<N>/        anchors after each stage
results/<run>/<chrom>/<set>/asm/<rbh>/<qual>/mac<N>/<shasta2>/  one assembly
```

With 3 rbh modes, 2 quality filters and 3 coverage values, RBH runs 3 times, the quality filter 6 times and the
coverage filter 18 times, instead of 18 times each. A shasta2 parameter set's folder name joins its options' short
labels and values in order (`name:` replaces it); the workflow refuses two sets that would share a folder.

## Resources

Measured for PGA cov 10 on the 22 autosomes (Snakemake benchmark files; requests in the Snakefile are larger, see
below).

| Step | Jobs | Longest | Peak memory |
|---|---|---|---|
| vg call, whole genome, 64 threads | 1 | 41 min | 158 GB |
| split per chromosome | 1 | 5 min | 0.4 GB |
| reads per chromosome | 1 | 18 min | 1.3 GB |
| TSV to JSON | 22 | 1.5 min | 0.4 GB |
| VNTR detection, 16 threads | 22 | 5.5 min | 77 GB |
| VNTR drop list and pruning | 22 | 1 min | 4.2 GB |
| quality and coverage filters | 22 | 2.6 min | 10.5 GB |
| conversion to shasta2 format | 22 | 2 min | 10.3 GB |
| shasta2, 16 threads | 22 | 19 min | 30 GB |
| alignment and scoring, 8 threads | 22 | 30 min | 21 GB |

The rules' memory requests are sized for the largest runs on our cluster (shasta2 asks for 400 GB). Lower them with
`--set-resources`, e.g. `--set-resources shasta2_assembly:mem_mb=64000`, if your nodes are smaller. Every job writes
its run time and peak memory to `benchmarks/`.

## Working on the workflow

- After changing the Snakefile, rerun existing results with `--rerun-triggers mtime`. Otherwise Snakemake reruns
  every job whose command text changed.
- A run is driven best by its own overlay and an explicit list of targets, so adding a setting does not change what
  earlier runs ask for.
- Keep `config.template.yaml` and `configs/examples/` in step with the Snakefile, and add every change to
  [CHANGELOG.md](../CHANGELOG.md), with the commit of any tool whose version changed.

## Known limitations

- **Manual pin-offset step** between the vg call and the rest of the workflow ([Pin offsets](#pin-offsets)).
- **chrX and chrY are not scored**: the scoring needs both haplotypes of a chromosome.
- **Centromeres are not scored**: cenSat ± 30 kb is masked.
- **shasta2 325b9ac is not deterministic across runs**: on identical anchors, reruns can differ in contig names and
  order, and occasionally in sequence. Compare an assembly's evaluations only with evaluations of the same files.
- **The RBH modes** depend on a development branch of vg_anchors.
- **Cluster specifics**: SLURM and Snakemake 7 (`--cluster`); partition names default to `short`, `medium`, `long`
  and `gpu` (set `partitions:` for yours).
