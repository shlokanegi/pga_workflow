# PGA: Pangenome Guided Genome Assembly

A Snakemake workflow that assembles a diploid human genome from long reads with help from a pangenome. It samples
from the pangenome the haplotypes that fit the reads, maps the reads to them, and runs `vg call`, which genotypes
the reads, assembles with hifiasm the regions the sampled haplotypes do not explain, and writes the two called
haplotypes. The workflow turns those into one FASTA per chromosome. It is developed on HG002 with ONT reads, and
can also take PacBio HiFi or short reads.

> **Branches.** `master` is this workflow (December 2026 on). Earlier workflows are on
> [`vg-call-shasta2-version`](https://github.com/shlokanegi/pga_workflow/tree/vg-call-shasta2-version) (anchors
> from vg call, assembled with shasta2) and
> [`vg-anchors-version`](https://github.com/shlokanegi/pga_workflow/tree/vg-anchors-version) (anchors from
> vg_anchors).

## Pipeline

```
 pangenome graph ─► remove HG002 ─► r-index + distance index ─► haplotype index (.hapl)
 reads ─► k-mer counts ──────────────────────────────────────────────┐   │
                              vg haplotypes: 32 haplotypes + CHM13 ◄──┴───┘
 sampled graph ─► remove CHM13 ─► Giraffe indexes ─► Giraffe ─► sorted alignments (GAF)
 sampled graph + alignments ─► vg call ─► VCF, and a graph with the two called haplotypes ─► assembly FASTA
 optional, for HG002: the VCF against the GIAB truth set (Aardvark, truvari)
```

CHM13 stays in the sampled graph because vg call reports positions on it, but it is removed for mapping, so that
reads are placed on the sampled haplotypes rather than on the reference.

## Current method

| Step | Version and settings |
|---|---|
| Graph | HPRC Minigraph-Cactus graph on CHM13, unclipped (`hprc-oct9-mc-chm13-pgrealign-noclip`), without HG002 |
| Sampling | vg [`8c884b1e3`](https://github.com/vgteam/vg/commit/8c884b1e3f3ea12aeba36bdd9a88569642b8c9d4) ([PR #5112](https://github.com/vgteam/vg/pull/5112)): `--preset model --num-haplotypes 32 --ignore-homopolymers 8`, with the reads' own k-mers |
| Mapping | vg [`9dd45124a`](https://github.com/vgteam/vg/commit/9dd45124ad5a846a177e8e21d03101cbadf15d23): Giraffe `--parameter-preset r10` |
| Calling and assembly | vg [`5e5c070d8`](https://github.com/vgteam/vg/commit/5e5c070d8d28f5fbd9cbdca76c45b797fffdb449) ([PR #5134](https://github.com/vgteam/vg/pull/5134)): `--preset ont --phased --ploidy-preset chm13v2.XY --anchors-min-q 10 --read-consensus --assemble-alleles`, with hifiasm from [our fork](https://github.com/shlokanegi/hifiasm/tree/overlap-cap) |

[CHANGELOG.md](CHANGELOG.md) lists every version in use, with links.

## Requirements

- Linux and a SLURM cluster. Snakemake 7 (tested with 7.28.3; the launcher uses `--cluster`, which Snakemake 8
  removed).
- vg at the commits above, built with `scripts/build_vg.sh` (it needs
  [vg's build dependencies](https://github.com/vgteam/vg#linux-install-dependencies): `make get-deps` on Ubuntu).
- hifiasm from our fork (`make` in its `overlap-cap` branch).
- kmc 3, samtools, bcftools, htslib 1.20 or later (`tabix -p gaf`), Python 3.
- For the benchmark: [Aardvark](https://github.com/PacificBiosciences/aardvark), truvari 5 and MAFFT.

## Quick start

```bash
git clone https://github.com/shlokanegi/pga_workflow.git && cd pga_workflow
cp config.template.yaml config.yaml                # set the paths; config.yaml stays untracked
export VG_BUILDS=/path/to/vg-builds
scripts/build_vg.sh 9dd45124a                      # vg master
scripts/build_vg.sh 8c884b1e3 5112                 # commits of pull requests: give the PR number
scripts/build_vg.sh 5e5c070d8 5134
mkdir -p logs/slurm_controller
bash submit_workflow.sh --check                    # dry run: lists the jobs
sbatch submit_workflow.sh                          # the run
```

## Outputs

```
results/graphs/<graph>/                      the panel graph and its indexes, shared by every read set
results/reads/<reads>/                       the reads' k-mer counts
  <graph>/sampled.vg<commit>/                the sampled graph
    giraffe-<preset>.vg<commit>/             the graph without CHM13, its Giraffe indexes, reads.gaf.gz
      call.vg<commit>[-<label>]/             one folder per vg call:
        calls.vcf.gz                           the phased VCF
        graph.gfa.gz                           the graph with the two called haplotypes
        assembly.fa, assembly.by_chrom/        the assembly: all chromosomes, and one FASTA per chromosome
        benchmark/benchmark.tsv                SNV, INDEL, SV: TP, FN, FP, precision, recall, F1 (when asked for)
```

Each step's folder also holds `logs/` and a settings record: what made the results, and on which node.

## Testing a vg build or option

Add an entry to `calls:`, in config.yaml or in an overlay file holding only a `calls:` list:

```bash
sbatch submit_workflow.sh configs/my_test.yaml
```

Only the new call and its assembly run; the steps before it are shared. Calls with the same vg commit need a
`label`, and `paths: [CHM13#0#chr20]` calls one chromosome. A newer commit of vg haplotypes or Giraffe gets
results folders of its own in the same way.

## Benchmark

For a sample with a truth set (we use HG002 with GIAB's v5.0q on CHM13v2.0), ask for the benchmark target:

```bash
TARGETS="all benchmark" sbatch submit_workflow.sh
```

It compares each call's VCF inside the truth set's benchmark regions: small variants with Aardvark, structural
variants with truvari bench and refine. `benchmark.tsv` in the alignments folder lists the calls in the config.

## Evaluation

The assemblies can be evaluated with GQC. We use our fork, branch
[`pga-v1.1.2`](https://github.com/shlokanegi/GQC/tree/pga-v1.1.2) at commit
[`482faf3`](https://github.com/shlokanegi/GQC/commit/482faf385993adcb3c75bf044b28479a11116439), on the
per-chromosome FASTA files; its README explains the inputs and options.

## Documentation

- [docs/DETAILS.md](docs/DETAILS.md): each step and why it is there, vg builds and pull requests, how results are
  reused, other read types, resources.
- [CHANGELOG.md](CHANGELOG.md): what changed, when, and the version of every tool.

## License

MIT, see [LICENSE.md](LICENSE.md).
