# PGA: Pangenome Guided Genome Assembly

PGA assembles a diploid human genome from long reads, using a pangenome as a guide. It is a Snakemake workflow
built around [vg](https://github.com/vgteam/vg). We develop it on HG002.

In short, the workflow:

1. removes the sample from the pangenome graph, if it is in there;
2. picks the haplotypes in the pangenome that best match the reads (haplotype sampling);
3. maps the reads to this smaller, personalized graph with Giraffe;
4. runs `vg call`, which genotypes and phases the sample, and assembles with hifiasm the regions that the
   pangenome haplotypes cannot explain;
5. writes the two haplotypes as FASTA, one file per chromosome, along with a phased VCF.

```
pangenome graph + reads ─► personalized graph ─► alignments ─► vg call ─► phased VCF + assembly (FASTA)
```

PacBio HiFi and short reads can be used too, but the hifiasm step only runs with ONT reads for now.

## Requirements

- Linux and a SLURM cluster whose nodes have AVX2 (nearly every x86 server of the last ten years)
- Snakemake 7 (Snakemake 8 is not supported yet)
- vg, built with `scripts/build_vg.sh` at the commits listed [below](#versions-and-settings). This needs
  [vg's build dependencies](https://github.com/vgteam/vg#linux-install-dependencies).
- hifiasm from [our fork](https://github.com/shlokanegi/hifiasm/tree/overlap-cap) (`make` in the `overlap-cap`
  branch)
- kmc 3, samtools, bcftools, htslib 1.20 or later, Python 3
- Only for the benchmark: [Aardvark](https://github.com/PacificBiosciences/aardvark), truvari 5 and MAFFT

## Quick start

```bash
git clone https://github.com/shlokanegi/pga_workflow.git && cd pga_workflow

# build the vg versions the workflow uses
# (a commit from an open pull request also needs the pull request's number, one on a fork the fork's name)
export VG_BUILDS=/path/to/vg-builds
scripts/build_vg.sh 9dd45124a
scripts/build_vg.sh 000d49135 shlokanegi/vg
scripts/build_vg.sh 80b329d0d shlokanegi/vg
scripts/build_vg.sh 58019bb36 5134

# say where your reads, graph and tools are
cp config.template.yaml config.yaml

# check what would run, then run it
mkdir -p logs/slurm_controller
bash submit_workflow.sh --check
sbatch submit_workflow.sh
```

`config.yaml` is where you set your reads, the pangenome graph, the sample name and the paths to the tools.
[config.template.yaml](config.template.yaml) explains each setting. `submit_workflow.sh` starts a small controller
job, which then submits every step to SLURM as a job of its own.

## Outputs

Results are nested by graph, read set and vg version, so runs with different versions never overwrite each other.
The files you will most likely want are in the last folder:

```
results/reads/<reads>/<graph>/sampled.vg<commit>/giraffe-<preset>.vg<commit>/call.vg<commit>/
  assembly.by_chrom/     the assembly, one FASTA per chromosome
  assembly.fa            the same sequences in one file
  calls.vcf.gz           the phased variant calls, on CHM13
  graph.gfa.gz           the graph with the two assembled haplotypes
```

Sequences are named by sample, haplotype, chromosome and phase block, for example `HG002_vgcall_hap1_chr20_ps152`.
The sampled graph and the read alignments are in the folders above, and every step keeps its logs.

## Trying another vg version or other options

To compare vg versions or options, add an entry under `calls:` in `config.yaml`. You can also put the new entry in
a small file of its own and give that file to the launcher:

```bash
sbatch submit_workflow.sh configs/my_test.yaml
```

Only the new call and its assembly run. The sampling and the mapping are reused. Two calls with the same vg commit
need a `label` to tell them apart. `paths: [CHM13#0#chr20]` runs a call on one chromosome only, which is handy for
a quick test.

## Benchmark

If your sample has a truth set, the workflow can also score the variant calls. We use HG002 with GIAB's v5.0q on
CHM13v2.0.

```bash
TARGETS="all benchmark" sbatch submit_workflow.sh
```

Small variants are compared with Aardvark and structural variants with truvari. Each call's folder gets a
`benchmark/benchmark.tsv` with precision, recall and F1 for SNVs, indels and SVs. When there are several calls, a
table with all of them is written next to the alignments.

## Evaluating the assembly

The workflow stops at the assembly. To evaluate it we use GQC, from
[our fork](https://github.com/shlokanegi/GQC/tree/pga-v1.1.2) at commit
[`482faf3`](https://github.com/shlokanegi/GQC/commit/482faf385993adcb3c75bf044b28479a11116439), on the
per-chromosome FASTA files. Its README explains how to run it.

## Versions and settings

| Step | Tool and version |
|---|---|
| Pangenome | HPRC Minigraph-Cactus graph on CHM13, unclipped (`hprc-dec7-mc-chm13.full`), with HG002 removed, in GBZ version 4 |
| Haplotype sampling | vg [`000d49135`](https://github.com/shlokanegi/vg/commit/000d49135bcb7483b1579c7a78d5f4dd124996c8): [PR #5112](https://github.com/vgteam/vg/pull/5112) at `cafb4c5fd`, with vg master merged in to read GBZ version 4 |
| Giraffe indexes | vg [`80b329d0d`](https://github.com/shlokanegi/vg/commit/80b329d0da5585b9fdbc574e1cfd859cda9fd0d6): `9dd45124a` with a faster k-mer count, same indexes |
| Mapping | vg Giraffe [`9dd45124a`](https://github.com/vgteam/vg/commit/9dd45124ad5a846a177e8e21d03101cbadf15d23) |
| Calling and assembly | vg call [`58019bb36`](https://github.com/vgteam/vg/commit/58019bb36c66e77ecdfdf0936f3330bdf97f69c7), from [PR #5134](https://github.com/vgteam/vg/pull/5134), with hifiasm from [our fork](https://github.com/shlokanegi/hifiasm/tree/overlap-cap) |

The options depend on the read type. ONT is the one we run and benchmark with this workflow.

| | ONT | PacBio HiFi | Short reads (Illumina NovaSeq) |
|---|---|---|---|
| Haplotype sampling (`vg haplotypes`) | `--preset model --num-haplotypes 32 --ignore-homopolymers 8` | `--preset model --num-haplotypes 32` | `--preset model --num-haplotypes 32` |
| Mapping (`vg giraffe`) | `--parameter-preset r10` | `--parameter-preset hifi` | `--parameter-preset default` |
| Calling (`vg call`) | `--preset ont --phased --ploidy-preset chm13v2.XY --anchors-min-q 10 --read-consensus --assemble-alleles --assemble-no-realign` | `--preset hifi --phased --ploidy-preset chm13v2.XY` | `--phased --ploidy-preset chm13v2.XY` |

`--ploidy-preset chm13v2.XY` is for a male sample; use `chm13v2.XX` for a female one. `--assemble-alleles` is the
hifiasm step, and it needs `--preset ont`. With `--assemble-no-realign`, vg call uses what hifiasm assembled as it is,
without mapping the reads to it again, which saves time. All of these are set in `config.yaml`, and
[config.template.yaml](config.template.yaml) comes with the ONT values. [CHANGELOG.md](CHANGELOG.md) lists the
version of every tool.

## More information

- [docs/DETAILS.md](docs/DETAILS.md) goes through each step: what it does, how long it takes and how much memory
  it needs. It also covers how results are reused between runs and how to run other read types.
- [CHANGELOG.md](CHANGELOG.md) lists what changed and when.

## Earlier versions

`master` is the current workflow, in use since December 2026. The two earlier ones are kept on their own branches:

- [`vg-call-shasta2-version`](https://github.com/shlokanegi/pga_workflow/tree/vg-call-shasta2-version): anchors
  from vg call, assembled with shasta2
- [`vg-anchors-version`](https://github.com/shlokanegi/pga_workflow/tree/vg-anchors-version): anchors from
  vg_anchors

## License

MIT, see [LICENSE.md](LICENSE.md).
