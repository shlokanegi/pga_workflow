# Changelog

Newest entry first. Each entry says what changed and why. When a tool's version changes, the entry gives the new
version with a link to its commit; the first entry lists every version in use.

## 2026-12-18

### Haplotype sampling with the head of PR #5112

The sampling vg moves to the head of [PR #5112](https://github.com/vgteam/vg/pull/5112). It reads only the final
format of the haplotype index, so an index made with `8c884b1e3` is built again. The index now takes 46 min on 48
threads instead of 15.7 h on 16, and the sampling 18 min on 32 threads instead of 56 min on 16. The sampled
haplotypes are the same: with HG002's ONT k-mers, the sampled graph is identical to the one from `8c884b1e3` apart
from one new metadata tag.

| Tool | Version | Used for |
|---|---|---|
| vg | [`cafb4c5fd`](https://github.com/vgteam/vg/commit/cafb4c5fd0748df3a92dddc3126653ef581cdf3f), [PR #5112](https://github.com/vgteam/vg/pull/5112) | haplotype index, sampling |

## 2026-12-15

### A whole-genome vg call workflow replaces the vg call + shasta2 workflow

vg call now assembles the genome itself ([vg PR #5134](https://github.com/vgteam/vg/pull/5134): a consensus of the
reads where they disagree with the calls, and hifiasm assemblies where the sampled haplotypes cannot explain them),
so the workflow is rebuilt around it, without shasta2. It also starts earlier: from the pangenome graph rather than
a finished vg call. It removes the sample from the graph, builds the haplotype index, samples haplotypes with the
reads' own k-mers, maps the reads to the sampled graph without CHM13, runs vg call, and writes the two called
haplotypes as FASTA. The vg call + shasta2 workflow is on branch
[`vg-call-shasta2-version`](https://github.com/shlokanegi/pga_workflow/tree/vg-call-shasta2-version) (tag
`vg-call-shasta2-final`); the entries below this one describe it and the workflows before it.

- Every vg build is named by commit in the config, and the workflow checks each binary against its commit.
  `scripts/build_vg.sh` builds a commit, also one that is only in an open pull request.
- Several vg calls (other builds, other options) share one sampling and mapping, each in its own folder.
- ONT, HiFi and short reads.
- Each step records its settings and where it ran; the workflow stops where the config asks for other settings
  than existing results were made with.
- An optional benchmark of each call's VCF against a truth set (Aardvark, truvari).
- Evaluating the assemblies stays outside the workflow (GQC).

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

Evaluation stays outside the workflow. The GQC we evaluate the assemblies with is now our fork, branch
[`pga-v1.1.2`](https://github.com/shlokanegi/GQC/tree/pga-v1.1.2): GQC v1.1.2 plus the changes our evaluations already used, one commit
each, and two new ones: every run writes `<assembly>.extendedstats.tsv` (the table of the numbers we compare
assemblies by), and plots are drawn only with `--plots`.

| Tool | Version | Used for |
|---|---|---|
| GQC | [`5c28ce9`](https://github.com/shlokanegi/GQC/commit/5c28ce9), branch `pga-v1.1.2`: [v1.1.2](https://github.com/marbl/GQC/commit/ce20203) plus [our changes](https://github.com/shlokanegi/GQC/blob/pga-v1.1.2/PGA_CHANGES.md) | evaluation (outside the workflow) |

## 2026-11-28

### shasta2 from our fork

Our changes to shasta2 are now commits on branch
[`pga-325b9ac`](https://github.com/shlokanegi/shasta2/tree/pga-325b9ac) of a shasta2 fork, one commit per tested
part, instead of a patch file here: they are still changing, and the fork keeps every version.
[PGA_CHANGES.md](https://github.com/shlokanegi/shasta2/blob/pga-325b9ac/PGA_CHANGES.md) there says what each part
changes and why. `patches/` is removed. The source is unchanged: the fork's commit is 325b9ac plus the former patch,
file for file, plus that summary.

| Tool | Version | Used for |
|---|---|---|
| shasta2 | [`0ff150a`](https://github.com/shlokanegi/shasta2/commit/0ff150a2b957c09b5052c14cddcc98afa5834f45), branch `pga-325b9ac`: [`325b9ac`](https://github.com/paoloshasta/shasta2/commit/325b9acdd3b0f3a504f8200767afe60a26c4b181) plus our changes | assembly |

### Read-based het (RBH) anchors removed

vg call now does what the RBH step did, so the step and everything that served it are gone:

- `rbh_modes` and the keys `rbh`, `abpoa_bin` and `vg_anchors_root`; rules `prepare_anchors` and `verify_rbh`;
  `scripts/rbh/`. The three helpers VNTR pruning took from it are now in `scripts/vntr/common.py`, unchanged.
- The quality-filter options that worked only with RBH: `sparse_rescue`, `keep_missing_gqn`, `keep_hom` and
  `desert_rescue`. None is part of PGA cov 10. A config that still sets one, or asks for an RBH mode, stops with
  an error.
- The `<rbh mode>` folder level of the results: `anchors/<qual>/`, `asm/<qual>/` and `aln/<qual>/` instead of
  `anchors/norbh/<qual>/` and so on, funnel files `<qual>__mac<N>.tsv`, and no `rbh_mode` column in `metrics.tsv`
  and `summary.tsv`. The workflow refuses a run made in the old layout; commit `b2a8ded` is the last that runs it.
- The quality filter reads the converted (or VNTR-pruned) anchors directly. Its command is otherwise unchanged.
- abPOA is no longer used.

### Pin offsets moved in the vg call step

vg call (8d3cc33ef) writes each pin as the index of the base before it, while shasta2 places anchors at junctions.
Until vg call writes junctions itself, the vg call step now runs `scripts/fix_pin_offsets.py --drop-collisions` on
every call it makes, with read lengths from `vg_call.full_reads_fasta`'s `.fai`. This replaces the manual step
between the call and the rest of the workflow.

- It runs only when vg call runs, so calls made before, or made elsewhere and placed in `<vgcall_dir>` (as PGA cov
  10's was, fixed by hand), are not shifted twice.
- `fix_pin_offsets: false` on an anchor set skips it, for a vg build that writes junctions itself.
- `scripts/fix_pin_offsets.py` reads and writes plain or gzipped TSV. On the first 4.2 million lines of PGA cov 10's
  call its output is identical to the hand-fixed TSV used in production.
- The whole-genome call's job takes about 30 minutes longer (25 GB for the fix), so the example's
  `wholegenome_runtime` is now 180 minutes.
- `submit_workflow.sh` runs Snakemake with `--rerun-triggers mtime`, as our own launchers do: an edit to the
  workflow no longer reruns finished jobs whose command changed (with Snakemake's default it would redo vg calls).

### Evaluation removed: the workflow stops at the assemblies

Assemblies are now evaluated with GQC, which compares them with the truth more precisely than the workflow's own
scores, and the workflow is meant to assemble any genome, with or without a truth to compare against. So everything
that needed the HG002 truth is gone; evaluation is a separate, optional step.

- Removed rules: `align_assembly` (minimap2 to HG002 v1.1, analyzePaf, BAM, lassen), `metrics`, `uncovered_bed`,
  `error_beds` and their `_pseudo` copies, `anchors_to_ref` (anchors placed on HG002), `contig_censat_csv`
  (Bandage colours by cenSat), and `summary`.
- Removed scripts: `alignment_chain.sh`, `metrics/paf_metrics.py`, `metrics/emit_uncovered_bed.py`,
  `metrics/emit_error_beds.py`, `metrics/clip_censats_from_paf.py`, `aggregate_summary.py`,
  `anchors_to_ref_bed_for_shasta2.py`, `contig_censat_bandage_csv.py`.
- Removed keys: `reference`, `fai`, `censat_bed`, `asm_preset`, `minimap2`, `analyze_paf`, `lassen`, `metrics` and
  their `scripts:` entries. `sample` now only names the sample for `vg call -s`.
- `rule all` asks for each assembly (`Assembly-Final.fasta`), its `AnchorsFromJson.csv`, the pseudo-assembly's
  graph without sequences for sets with `--create-pseudo-assembly`, and the anchor funnels.
- minimap2, lassen and analyzePaf are no longer used.

## 2026-11-27: the vg call workflow on master

The workflow that builds anchors with `vg call` replaces the vg-anchors workflow on `master`. The vg-anchors workflow
as last run (September 2026) is on branch
[`vg-anchors-version`](https://github.com/shlokanegi/pga_workflow/tree/vg-anchors-version), tag `vg-anchors-final`.

### Method: PGA cov 10

[`configs/examples/pga_cov10.overlay.yaml`](configs/examples/pga_cov10.overlay.yaml), also the defaults of
[`config.template.yaml`](config.template.yaml):

- one whole-genome `vg call --read-likelihood --preset ont --phased --ploidy-preset chm13v2.XY --anchors-min-q 10`,
  pin offsets moved to junctions, split per chromosome;
- VNTR pruning `interiorH10A20S0`;
- quality filter GQN ≥ 0.3 and reliability ≥ 8, fill anchors kept; coverage filter ≥ 10 reads;
- shasta2 325b9ac with `patches/shasta2/325b9ac_bc1kmmpsc2pbx2pssd.diff`, the R10.4.1 pangenome conf and
  `--min-anchor-graph-edge-coverage-fraction 0.15`.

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

- Anchors come from `vg call --anchors-out` on a haplotype-sampled graph instead of vg-anchors.
- New steps: whole-genome or per-chromosome vg call, split per chromosome, reads per chromosome, VNTR pruning,
  quality and coverage filters on vg call's site annotations, optional read-based het (RBH) anchors.
- Every assembly is aligned to HG002 Q100 v1.1 and scored inside the workflow; `summary.tsv` has one row per
  assembly.
- The scripts the workflow runs are bundled in `scripts/`.
- Site paths live in an untracked `config.yaml`, made from `config.template.yaml`. New keys: `tmp_dir` (scratch
  when `$TMPDIR` is unset) and `partitions` (your cluster's partition names).
- `submit_workflow.sh` takes overlays as arguments, `TARGETS=` for single files, and `--check` for a dry run.
- The source of the shasta2 build (`patches/shasta2/`) and of the anchor-conversion image (`containers/`) are
  included.
