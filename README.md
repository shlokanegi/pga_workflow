# PGA: Pangenome Guided Genome Assembly

A Snakemake workflow that assembles a diploid genome from ONT reads with help from a human pangenome. `vg call`
genotypes the reads against a haplotype-sampled pangenome graph and writes **anchors**: groups of read positions
that sit at the same place on the same haplotype. [shasta2](https://github.com/paoloshasta/shasta2) assembles from
those anchors instead of finding its own. The workflow runs everything from the vg call to scored assemblies, one
assembly per chromosome, and can sweep the settings of any step.

It is developed on HG002, so each assembly is also aligned to the HG002 Q100 v1.1 assembly and scored.

> **Branches.** `master` is the vg call workflow (November 2026 on). The earlier workflow, which built anchors with
> [vg_anchors](https://github.com/shlokanegi/vg_anchors), is on branch
> [`vg-anchors-version`](https://github.com/shlokanegi/pga_workflow/tree/vg-anchors-version) (tag `vg-anchors-final`).

## Pipeline

```
 ONT reads ─► haplotype-sampled graph ─► Giraffe alignments (sorted GAF)      made beforehand (docs/DETAILS.md)
                                              │
 1  vg call --read-likelihood --anchors-out                                   one whole-genome job
 ·  pin offsets moved to junctions (scripts/fix_pin_offsets.py)               a manual step, see Quick start
 2  split per chromosome; each chromosome's reads are the reads its anchors name
 3  anchors TSV ─► anchors JSON
 4  VNTR pruning              drop anchors that reads place inconsistently in long VNTRs and repeat arrays
 5  quality filter            GQN ≥ 0.3 and reliability ≥ 8; fill anchors kept
 6  coverage filter           anchors with ≥ 10 reads ("cov 10")
 7  shasta2                   assembly from the external anchors: Assembly-Final and Assembly-Pseudo
 8  scoring                   align to HG002 v1.1: QV, uncovered bp, mismatches, indels, NG50, error BEDs, lassen
```

Steps 4 to 7 are sweep axes. Give several values for any of them and every combination is assembled, with each
step computed once and shared by everything downstream of it.

## The current method: PGA cov 10

[`configs/examples/pga_cov10.overlay.yaml`](configs/examples/pga_cov10.overlay.yaml) is the configuration of the
current PGA assemblies; [CHANGELOG.md](CHANGELOG.md) lists every tool version with links.

| Step | Setting |
|---|---|
| Graph | Unclipped HPRC Minigraph-Cactus graph (CHM13) without HG002; `vg haplotypes --preset model`, 32 haplotypes plus CHM13, sampled with the reads' own k-mers |
| Alignment | `vg giraffe --parameter-preset r10` to the sampled graph without the CHM13 paths |
| Anchors | `vg call` 8d3cc33ef: `--read-likelihood --preset ont --phased --ploidy-preset chm13v2.XY --anchors-min-q 10`, whole genome |
| VNTR pruning | `interiorH10A20S0` |
| Filters | GQN ≥ 0.3 and reliability ≥ 8 (fill anchors kept), then ≥ 10 reads per anchor |
| Assembly | shasta2 325b9ac with our changes ([fork](https://github.com/shlokanegi/shasta2/tree/pga-325b9ac), commit `0ff150a`), conf `ONT-R10.4.1-sup5.0.0-40x-60kb-Q25-pangenome-2026.10.08`, `--min-anchor-graph-edge-coverage-fraction 0.15` |

## Requirements

- Linux and a SLURM cluster (each rule is submitted as its own job). Snakemake 7 (tested with 7.28.3; the
  launcher uses `--cluster`, which Snakemake 8 removed).
- Python 3.9 or later with numpy, scipy and pysam; PyYAML for `scripts/build_vg.sh`. R with ggplot2, dplyr, tidyr,
  readr and scales for the anchor funnel plots.
- vg, built with `scripts/build_vg.sh` at the commits in [CHANGELOG.md](CHANGELOG.md).
- shasta2 built from [our fork](https://github.com/shlokanegi/shasta2/tree/pga-325b9ac) at the commit in
  [CHANGELOG.md](CHANGELOG.md) ([docs/DETAILS.md](docs/DETAILS.md#build)), and Singularity (or Apptainer) for the
  anchor-conversion image ([`containers/shasta2-convert/`](containers/shasta2-convert/)).
- samtools, minimap2, [lassen](https://github.com/paoloshasta/lassen) and analyzePaf (a PAF statistics program from
  the shasta2 developers, not included here) for scoring.
- Reference data: the HG002 Q100 v1.1 assembly and its cenSat annotation (scoring); the CHM13 v2.0 cenSat
  annotation and the GIAB v3.6 CHM13 genome stratifications (VNTR pruning).
- Optional, for the read-based het (RBH) anchor modes: abPOA and a checkout of
  [vg_anchors](https://github.com/shlokanegi/vg_anchors).

Memory: the whole-genome vg call peaks at 158 GB (41 min on 64 threads); per chromosome, shasta2 stays under 30 GB
and VNTR detection under 80 GB.

## Quick start

```bash
git clone https://github.com/shlokanegi/pga_workflow.git && cd pga_workflow
cp config.template.yaml config.yaml                                       # your paths; stays untracked
cp configs/examples/pga_cov10.overlay.yaml configs/my_run.overlay.yaml    # your inputs; configs/ is untracked
scripts/build_vg.sh 8d3cc33ef                                             # into config.yaml's vg_call.builds
mkdir -p logs/slurm_controller
bash submit_workflow.sh --check configs/my_run.overlay.yaml               # dry run: prints the job count
```

The anchors need one manual step between the vg call and the rest of the workflow. vg call writes each pin as the
base before it, and shasta2 places anchors at the junction between bases, so the offsets are shifted first
([docs/DETAILS.md](docs/DETAILS.md#pin-offsets)):

```bash
# 1. the whole-genome vg call alone
TARGETS=results/vgcall_pga_cov10/bmwg_v8d3cc33ef_minq10/wholegenome/anchors.tsv \
    sbatch submit_workflow.sh configs/my_run.overlay.yaml

# 2. move the pins to junctions (reads.fasta is vg_call.full_reads_fasta; samtools faidx it if it has no .fai)
W=results/vgcall_pga_cov10/bmwg_v8d3cc33ef_minq10/wholegenome
gzip -c $W/anchors.tsv > $W/anchors.raw.tsv.gz
python3 scripts/fix_pin_offsets.py $W/anchors.raw.tsv.gz /path/to/reads.fasta.fai $W/anchors.pinfix.tsv.gz --drop-collisions
zcat $W/anchors.pinfix.tsv.gz > $W/anchors.tsv

# 3. everything else
sbatch submit_workflow.sh configs/my_run.overlay.yaml
```

Without SLURM, run Snakemake directly with `--cores N` and the same `--configfile config.yaml <overlay>` arguments
(`--configfile` takes every argument after it, so targets go before it).

## Configuration

`config.yaml` holds the paths and defaults for your site; an overlay holds one run's settings and is layered on it.
Later files win: lists are replaced, mappings are merged key by key, so anchor sets belong in overlays. Every key
is described in [`config.template.yaml`](config.template.yaml).

| Key | What it sweeps or sets |
|---|---|
| `anchor_sets` | Named sets of anchors: a vg build and its `vg call` options (`vg_commit`, `vg_args`, `wholegenome: true`), or an existing anchors TSV (`raw_tsv`, `chrom`) |
| `vntr_prune_modes` | VNTR pruning modes; each makes a pruned copy `<set>_vntr<Mode>` of every set |
| `rbh_modes` | `norbh` (vg call anchors only), or `rbh` / `rbhnobinom`, which add read-based het anchors (experimental) |
| `quals` | Quality filters: `{gqn, rel}`, plus options such as `keep_fill` |
| `macs` | Minimum reads per anchor, or named keep-list policies |
| `shasta2_params` | shasta2 parameter sets, each a list of options; they override the conf |
| `chroms`, `run_name` | Chromosomes to assemble; the name of the results folder |
| `compute_mode`, `partitions`, `tmp_dir` | Where jobs run and where they stage files |

The folder of each assembly spells out its settings, and every step is computed once and shared:

```
results/<run_name>/<chrom>/<anchor set>/asm/<rbh mode>/<quality filter>/mac<N>/<shasta2 set>/ShastaRun/
```

## Outputs

```
<vgcall_dir>/<set>/wholegenome/       anchors.tsv, calls.vcf, vg.info (build and exact command)
<vgcall_dir>/<set>/chroms/            per-chromosome anchors, VCF and reads
results/<run_name>/<chrom>/<set>/
  anchors/raw/, anchors/<rbh>/<qual>/mac<N>/      the anchors at each filter stage (JSON + metadata)
  vntr/                                           VNTR clusters and drop lists
  asm/<rbh>/<qual>/mac<N>/<shasta2 set>/ShastaRun/  Assembly-Final.fasta, Assembly-Pseudo.fasta, GFAs
  aln/<rbh>/<qual>/mac<N>/<shasta2 set>/raw/      alignment to HG002 v1.1 (PAF, BAM, analyzePaf, lassen)
      metrics/metrics.tsv                         QV, uncovered bp, mismatches, ins/del bp, NG50, contigs
      metrics/{uncovered,mismatches,indels}.bed   where each counted error is
  aln/.../pseudo/                                 the same for Assembly-Pseudo (parameter sets with --create-pseudo-assembly)
  funnel/                                         homozygous and heterozygous site counts at each filter stage
results/<run_name>/summary.tsv                    one row per assembly: settings, metrics and anchor funnel
logs/, benchmarks/                                each job's log, and its run time and peak memory
```

Scoring leaves out cenSat regions ± 30 kb. It needs both haplotypes of a chromosome, so chrX and chrY (one copy
each in HG002) are not scored. Haplotype-aware evaluation (GQC) is run separately and is not part of this
workflow.

## Documentation

- [docs/DETAILS.md](docs/DETAILS.md): inputs, each step and why it is there, our shasta2 changes, scoring,
  resources and known limitations.
- [CHANGELOG.md](CHANGELOG.md): what changed, when, and the exact version of every tool, with links.

## License

MIT, see [LICENSE.md](LICENSE.md).
