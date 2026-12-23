# Changelog

What changed in the workflow, newest first. When the version of a tool changes, the entry links the new version.
The 2026-12-15 entry has the full list of tools.

## 2026-12-22

### Haplotype sampling from a graph in GBZ version 4

The pangenome graph can now be given in version 4 of the GBZ format, which stores repeated sequence only once. Haplotype
sampling then needs 96 GB instead of 200, in the same time. The new config entry is `graph.gbz_v4`: the workflow uses that
file if it exists, and `graph.gbz` as before if not.

- A version 4 graph must already be without the sample being assembled.
- Its results go to a folder of their own, `<graph.name>-gbz4`.
- The sampled haplotypes are not the same ones as from the older format, though they fit the reads' k-mers equally well.
  The variant calls from the two have not been compared yet.
- We now run on the Dec 7 HPRC graph instead of the Oct 9 one.

The sampling vg is now a merge of the pull request with vg master, which can read the format. On a graph in the older
format it samples the same graph as before. It also builds the graph's r-index and distance index now.
[docs/DETAILS.md](docs/DETAILS.md) says how to make a version 4 graph, and has a new table of the time and memory of each
step.

| Tool | Version | Used for |
|---|---|---|
| vg | [`000d49135`](https://github.com/shlokanegi/vg/commit/000d49135bcb7483b1579c7a78d5f4dd124996c8): [PR #5112](https://github.com/vgteam/vg/pull/5112) at `cafb4c5fd`, merged with vg master | pangenome graph indexes, haplotype sampling |

### vg call in less memory and time

The call now runs with two more options.

- `--dist-name`: vg call takes the graph's sites from a distance index instead of finding them itself, which needs
  about 30 GB less memory and gives the same calls. A new step builds that index from the sampled graph with the
  call's vg (4 minutes, 96 GB) and removes it after the call. There is nothing to set in the config, but the call's
  vg must have the option: [PR #5134](https://github.com/vgteam/vg/pull/5134) from 2026-12-17 on.
- `--assemble-no-realign`: vg call no longer maps the reads again to what hifiasm assembled, and calls each assembled
  site as its assembly. A whole-genome call takes about 10% less time. The calls at those sites can change, and their
  records have no AD, GQ or GL. In a config made before this change, add the option to the call's `args`.

With both, a whole-genome call of HG002 took 2.8 hours and 112 GB (measured at `35bbc2dde`), so the vg call job now
asks for 160 GB instead of 260.

### The assembly comes straight from vg call

vg call now writes the two haplotypes as FASTA itself (`--fasta-out`). Until now the workflow read them back from the
graph that vg call writes, which took 16 to 20 minutes and about 170 GB. What is left of that step is to rename the
sequences and split them by chromosome, which takes about 4 minutes and less than 1 GB. For the same call, the assembly
is the same as before. The graph (`--graph-out`) is now an optional output.

The option needs a newer vg call, so the call moves to a later commit of
[PR #5134](https://github.com/vgteam/vg/pull/5134). That version builds the read consensus with plegma, so its calls
and assemblies can differ a little from the previous version's, and it needs nodes with AVX2.

In a config made before this change, set the call's new `commit` and `binary`, and add `--fasta-out: called.fa.gz` to
its `outputs`. A call without that output makes no assembly.

| Tool | Version | Used for |
|---|---|---|
| vg | [`58019bb36`](https://github.com/vgteam/vg/commit/58019bb36c66e77ecdfdf0936f3330bdf97f69c7), [PR #5134](https://github.com/vgteam/vg/pull/5134) | vg call and its assemblies |

### Giraffe indexes: a second change to the k-mer count

The vg that builds the Giraffe indexes (`vg.index`) moves to a commit with a second change to the k-mer count: once a
k-mer is known to be frequent, its further hits are no longer recorded. The step takes 17 minutes instead of 18 on 16
threads (14 instead of 18 on 64), and the indexes are the same: on HG002 the new index has the same minimizers at the
same positions, and the first 20,000 reads map exactly as before.

| Tool | Version | Used for |
|---|---|---|
| vg | [`80b329d0d`](https://github.com/shlokanegi/vg/commit/80b329d0da5585b9fdbc574e1cfd859cda9fd0d6): `9dd45124a` with the faster k-mer count | Giraffe indexes |

## 2026-12-21

### Giraffe indexes built faster and in less memory

The Giraffe indexes are the same as before, but they are now built as two commands instead of `vg autoindex`, so
that the long-read minimizers can count their frequent k-mers in a quarter of the memory. In vg that count lets one
thread write at a time. A new, optional config entry, `vg.index`, names a vg for this step, and ours has a change that
lets all threads write. The step takes 18 minutes and 88 GB, down from 44 minutes and 154 GB (41 minutes without
`vg.index`), and the first 20,000 HG002 reads map exactly as with the old indexes.

| Tool | Version | Used for |
|---|---|---|
| vg | [`df076ef77`](https://github.com/shlokanegi/vg/commit/df076ef77e5cc785cb6a4ba09bfff37dedbf99fb): `9dd45124a` with the faster k-mer count | Giraffe indexes |

### Alignments sorted in less memory

The sort now works through small batches of reads kept in `tmp_dir` (about 60 GB), instead of holding nearly all of
them in memory. It takes 31 minutes and 19 GB, down from 46 minutes and 162 GB.

## 2026-12-18

### Newer vg for haplotype sampling

Haplotype sampling now uses the latest commit of [vg PR #5112](https://github.com/vgteam/vg/pull/5112). On HG002
it picks the same haplotypes as before, and it is much faster. Building the haplotype index takes 46 minutes on 48
threads, down from 15.7 hours on 16. The sampling takes 18 minutes on 32 threads, down from 56 minutes on 16. An
index made by the previous version cannot be read by this one, so the workflow builds it again.

| Tool | Version | Used for |
|---|---|---|
| vg | [`cafb4c5fd`](https://github.com/vgteam/vg/commit/cafb4c5fd0748df3a92dddc3126653ef581cdf3f), [PR #5112](https://github.com/vgteam/vg/pull/5112) | haplotype index, sampling |

### README and changelog made easier to read

The README now opens with what the workflow does, in five steps, and has a table of the options for ONT, HiFi and
short reads. The entries of this changelog were reworded in plainer language. Versions and results are unchanged.

### Smaller jobs for the haplotype index and the sampling

With the faster vg, these two jobs finish sooner. For a graph in the older format, the haplotype index job now asks for
48 threads, 450 GB and 4 hours (it was 16 threads, 620 GB and 36 hours), and the sampling job for 32 threads, 220 GB and
2 hours (it was 16 threads, 200 GB and 3 hours). For a version 4 graph they ask for 390 GB and 120 GB.

## 2026-12-15

### New workflow: the assembly now comes from vg call

vg call can now assemble the genome by itself ([vg PR #5134](https://github.com/vgteam/vg/pull/5134)). Where the
reads disagree with the calls it builds a consensus from the reads, and it runs hifiasm on the regions that the
pangenome haplotypes cannot explain. The workflow was rewritten around this and no longer uses shasta2.

It also starts earlier than before: from the pangenome graph and the reads, instead of from a finished vg call. It
removes the sample from the graph, samples the haplotypes that match the reads, maps the reads, runs vg call and
writes the two haplotypes as FASTA.

What else is new:

- vg versions are set in the config by commit, and the workflow checks that each binary matches.
  `scripts/build_vg.sh` builds any commit, including one from an open pull request.
- Several vg calls, with different versions or options, can share one sampling and mapping.
- ONT, HiFi and short reads are supported.
- Each step saves the settings it ran with. If a setting changes, the workflow stops instead of quietly reusing
  the old results.
- An optional benchmark scores each call against a truth set (Aardvark, truvari).
- Evaluating the assemblies is still done outside the workflow, with GQC.

The previous workflow (vg call + shasta2) is kept on branch
[`vg-call-shasta2-version`](https://github.com/shlokanegi/pga_workflow/tree/vg-call-shasta2-version), tag
`vg-call-shasta2-final`. The entries below describe it and the workflows before it.

| Tool | Version | Used for |
|---|---|---|
| vg | [`9dd45124a`](https://github.com/vgteam/vg/commit/9dd45124ad5a846a177e8e21d03101cbadf15d23) (master, 2026-11-13) | graph preparation, Giraffe |
| vg | [`8c884b1e3`](https://github.com/vgteam/vg/commit/8c884b1e3f3ea12aeba36bdd9a88569642b8c9d4), [PR #5112](https://github.com/vgteam/vg/pull/5112) | haplotype index, sampling |
| vg | [`5e5c070d8`](https://github.com/vgteam/vg/commit/5e5c070d8d28f5fbd9cbdca76c45b797fffdb449), [PR #5134](https://github.com/vgteam/vg/pull/5134) | vg call and its assemblies |
| hifiasm | [`28b7f8b`](https://github.com/shlokanegi/hifiasm/commit/28b7f8ba116908a08c9e21fca31245bd5bd5f448), branch [`overlap-cap`](https://github.com/shlokanegi/hifiasm/tree/overlap-cap) of our fork: 0.25.0 with a speed-up branch, and `--ovlp-cap` 3.5 by default | assemblies inside vg call |
| kmc | 3.2.1 | k-mer counts |
| samtools, bcftools | 1.13 | |
| htslib (bgzip, tabix) | 1.19.1-29-g3cfe876, with GAF indexing (released in 1.20) | |
| Aardvark | [v1.0.0](https://github.com/PacificBiosciences/aardvark/releases/tag/v1.0.0) | benchmark |
| truvari | 5.4.0 | benchmark |
| MAFFT | 7.505 | benchmark (truvari refine) |
| Snakemake | 7.28.3 | |
| GQC | [`482faf3`](https://github.com/shlokanegi/GQC/commit/482faf385993adcb3c75bf044b28479a11116439), branch [`pga-v1.1.2`](https://github.com/shlokanegi/GQC/tree/pga-v1.1.2) of our fork | evaluation, outside the workflow |

## 2026-12-03

### GQC from our fork

We now evaluate the assemblies with our own fork of GQC, branch
[`pga-v1.1.2`](https://github.com/shlokanegi/GQC/tree/pga-v1.1.2). It is GQC v1.1.2 plus the changes we were
already using, and two new ones. Every run writes a table with the numbers we compare assemblies by
(`<assembly>.extendedstats.tsv`), and plots are only drawn when asked for with `--plots`. Evaluation is still done
outside the workflow.

| Tool | Version | Used for |
|---|---|---|
| GQC | [`5c28ce9`](https://github.com/shlokanegi/GQC/commit/5c28ce9), branch `pga-v1.1.2`: [v1.1.2](https://github.com/marbl/GQC/commit/ce20203) plus [our changes](https://github.com/shlokanegi/GQC/blob/pga-v1.1.2/PGA_CHANGES.md) | evaluation (outside the workflow) |

## 2026-11-28

### shasta2 from our fork

Our changes to shasta2 now live on a branch of our shasta2 fork,
[`pga-325b9ac`](https://github.com/shlokanegi/shasta2/tree/pga-325b9ac), instead of in a patch file here. They are
still changing, and the fork keeps every version. The code itself is the same as before.
[PGA_CHANGES.md](https://github.com/shlokanegi/shasta2/blob/pga-325b9ac/PGA_CHANGES.md) in the fork explains what
each change does and why.

| Tool | Version | Used for |
|---|---|---|
| shasta2 | [`0ff150a`](https://github.com/shlokanegi/shasta2/commit/0ff150a2b957c09b5052c14cddcc98afa5834f45), branch `pga-325b9ac`: [`325b9ac`](https://github.com/paoloshasta/shasta2/commit/325b9acdd3b0f3a504f8200767afe60a26c4b181) plus our changes | assembly |

### Read-based het (RBH) anchors removed

vg call now does what the RBH step used to do, so the step is gone, along with its settings, its scripts and abPOA.

- The quality-filter options that only worked with RBH are gone too: `sparse_rescue`, `keep_missing_gqn`,
  `keep_hom` and `desert_rescue`. None of them is part of PGA cov 10.
- A config that still sets one of these, or asks for an RBH mode, stops with an error.
- The results folders no longer have an `<rbh mode>` level. Commit `b2a8ded` is the last one that can continue a
  run made with the old layout.

### Pin offsets are fixed inside the vg call step

vg call and shasta2 place anchors slightly differently: vg call gives the base before a junction, and shasta2
expects the junction itself. Until vg call writes junctions, the workflow shifts the positions right after each
call it makes. We used to do this by hand. On the first 4.2 million lines of PGA cov 10's call, the output is
identical to the hand-fixed file.

- Calls made before this change, or outside the workflow, are not shifted a second time.
- `fix_pin_offsets: false` on an anchor set skips the step, for a vg build that already writes junctions.
- The whole-genome call takes about 30 minutes longer.
- Editing the workflow no longer makes Snakemake redo jobs that have already finished.

### The workflow now stops at the assemblies

We now evaluate the assemblies with GQC, which compares them with the truth more precisely than the workflow's own
scores did. The workflow is also meant to assemble any genome, with or without a truth to compare against. So every
step that needed the HG002 truth was removed, and evaluation became a separate, optional step.

- Removed: the alignment of each assembly to HG002, the metrics and summary tables, the BED files of errors and
  uncovered regions, and the anchors placed on HG002, together with their scripts and settings.
- minimap2, lassen and analyzePaf are no longer needed.
- A run now ends with the assemblies (`Assembly-Final.fasta`), their anchor tables and the anchor funnel reports.

## 2026-11-27: the vg call workflow on master

Anchors now come from `vg call` instead of vg-anchors, and this workflow replaces the vg-anchors workflow on
`master`. The vg-anchors workflow, as last run in September 2026, is kept on branch
[`vg-anchors-version`](https://github.com/shlokanegi/pga_workflow/tree/vg-anchors-version), tag `vg-anchors-final`.

### Method: PGA cov 10

These are the default settings, also in
[`configs/examples/pga_cov10.overlay.yaml`](https://github.com/shlokanegi/pga_workflow/blob/vg-call-shasta2-version/configs/examples/pga_cov10.overlay.yaml):

- one whole-genome `vg call --read-likelihood --preset ont --phased --ploidy-preset chm13v2.XY --anchors-min-q 10`,
  with pin offsets moved to junctions, then split per chromosome
- VNTR pruning `interiorH10A20S0`
- a quality filter (GQN ≥ 0.3 and reliability ≥ 8, fill anchors kept) and a coverage filter (at least 10 reads)
- shasta2 325b9ac with our patch (`patches/shasta2/325b9ac_bc1kmmpsc2pbx2pssd.diff`), the R10.4.1 pangenome conf
  and `--min-anchor-graph-edge-coverage-fraction 0.15`

### Tool versions

| Tool | Version | Used for |
|---|---|---|
| vg | [`8d3cc33ef`](https://github.com/vgteam/vg/commit/8d3cc33ef72e07616489279736fe9f4a0ab1043a), 2026-11-16, head of [vgteam/vg#5083](https://github.com/vgteam/vg/pull/5083) | `vg call`; reading the graph (`graph_vg_commit`) |
| vg | [`8c884b1e3`](https://github.com/vgteam/vg/commit/8c884b1e3f3ea12aeba36bdd9a88569642b8c9d4), 2026-11-15, head of [vgteam/vg#5112](https://github.com/vgteam/vg/pull/5112) | input: haplotype index and sampling (`--preset model`) |
| vg | [`9dd45124a`](https://github.com/vgteam/vg/commit/9dd45124ad5a846a177e8e21d03101cbadf15d23), 2026-11-13, master | input: Giraffe indexes and alignment |
| shasta2 | [`325b9ac`](https://github.com/paoloshasta/shasta2/commit/325b9acdd3b0f3a504f8200767afe60a26c4b181), 2026-11-18, with [`patches/shasta2/325b9ac_bc1kmmpsc2pbx2pssd.diff`](https://github.com/shlokanegi/pga_workflow/blob/62bca69b3465e2e5e5559f3b37a9f379877a670b/patches/shasta2/325b9ac_bc1kmmpsc2pbx2pssd.diff) | assembly |
| shasta2 conf | `conf/ONT-R10.4.1-sup5.0.0-40x-60kb-Q25-pangenome-2026.10.08.conf` as of shasta2 325b9ac | assembly settings |
| shasta2 Python module | [`b2fe0b9`](https://github.com/paoloshasta/shasta2/commit/b2fe0b94a470f5c2b52bc12e7df0edcb6852628a), 2026-11-09, image `quay.io/shnegi/test-shasta2:b2fe0b9` | anchor conversion |
| lassen | [`b30715b`](https://github.com/paoloshasta/lassen/commit/b30715b1fa53d0cc4d8d56b9fae1c69824204ac0), 2026-08-05 | scoring |
| minimap2 | 2.31-r1302 | scoring |
| samtools | 1.13 | read files, scoring |
| abPOA | 1.5.6 | RBH modes only |
| Snakemake | 7.28.3 | |
| Python | 3.12.7 | |
| R | 4.4.1 | anchor funnel plots |
| Singularity CE | 3.10.3 | anchor conversion |

### Changes

- Anchors come from `vg call --anchors-out` on a haplotype-sampled graph instead of from vg-anchors.
- New steps: the vg call itself (whole genome or per chromosome), VNTR pruning, quality and coverage filters on the
  anchors, and optional read-based het (RBH) anchors.
- Every assembly is aligned to HG002 Q100 v1.1 and scored inside the workflow, with one row per assembly in
  `summary.tsv`.
- The scripts the workflow runs are included in `scripts/`.
- Paths that are specific to your site go in an untracked `config.yaml`, made from `config.template.yaml`. Two new
  settings: `tmp_dir` for scratch space and `partitions` for your cluster's partition names.
- `submit_workflow.sh` takes extra config files as arguments, `TARGETS=` for single files and `--check` for a dry
  run.
- The source of the shasta2 patch and of the anchor-conversion container are included.
