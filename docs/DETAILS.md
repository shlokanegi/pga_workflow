# PGA workflow: details

## Steps

Times and memory are from HG002 (about 40x ONT reads) on the unclipped HPRC graph (464 haplotypes), on AMD EPYC
nodes. The rules ask for about 30% more memory than was used.

| Step | What and why | Time / peak memory |
|---|---|---|
| panel graph | The pangenome graph without the sample being assembled (`graph.remove_samples`): its own haplotypes must not be among those it is compared with. `vg gbwt -R` removes the sample's paths; nodes keep their IDs. | 18 min / 216 GB |
| r-index, distance index | What the haplotype index is built from. The distance index covers the top-level chains only, oriented along CHM13 (`-P CHM13`); without `-P`, the unclipped graph has a top-level chain that is a loop and the index build fails after hours. | 17 min / 102 GB, 30 min / 172 GB |
| haplotype index | `vg haplotypes -H`: the top-level chains cut into subchains of about 10 kb, with the k-mers that tell each subchain's haplotypes apart (`--subchain-kmers`, which `--preset model` needs). Once per graph and sampling vg. | 15.7 h / 476 GB |
| k-mer counts | kmc, k = 29, of the reads that are mapped and called, so that one read set carries the whole run. | 31 min / 115 GB |
| sampling | `vg haplotypes --preset model`: the two haplotypes that best fit the k-mer counts, then 30 more chosen greedily, plus CHM13. `--ignore-homopolymers 8` leaves out k-mers with long homopolymers, which ONT reads get wrong. | 56 min / 153 GB |
| graph without CHM13 | With CHM13 in the graph, Giraffe can place a read that the sampled haplotypes fit imperfectly on the reference, away from the sample's alleles. Node IDs are kept, so the alignments are also valid in the sampled graph. | 6 min / 53 GB |
| Giraffe indexes, Giraffe | The indexes `vg autoindex` makes (long-read or short-read ones) on the graph without CHM13, built as two commands: the distance index (`vg index -j`), then the minimizers and zipcodes (`vg minimizer`). For long reads, `--save-memory` counts the frequent k-mers one middle base at a time, in a quarter of the memory; `vg.index` names a vg in which all threads take part in that count (with `vg.main` the step takes 41 min). Then Giraffe. Unmapped reads are dropped and the rest counted per mapping quality (`mapping_stats.tsv`). | 17 min / 88 GB on 16 threads, 2.6 h / 65 GB on 64 threads |
| sort | `vg gamsort -G` in batches of 50,000 reads kept in `tmp_dir` (60 GB), bgzip and `tabix -p gaf`, so that vg call can fetch each site's reads. | 31 min / 19 GB |
| distance index, vg call | On the sampled graph with CHM13. First its distance index, built by the call's vg (`vg index -j -P CHM13`) and removed after the call: vg call takes the graph's sites from it (`--dist-name`) instead of finding them itself, which needs about 30 GB less memory and gives the same calls. `-P` weights the ends of CHM13's paths, as vg call does when it finds the sites. Then the call: genotyping, then (`--read-consensus`) a consensus of each called haplotype's reads where it explains them better, and (`--assemble-alleles`) hifiasm assemblies of the reads around large sites the consensus cannot take. With `--assemble-no-realign` an assembled site is called as its assembly, without mapping the reads to it again: about 10% less time, and those records have no AD, GQ or GL. Writes the phased VCF, the two called haplotypes as FASTA (`--fasta-out`) and, with `--graph-out`, the graph with them as paths. The alignments are first copied to `tmp_dir` (70 GB), as reading them from shared storage is much slower. | 4 min / 96 GB, 2.8 h / 112 GB (5.5 h on older EPYC 7662 nodes; measured at `35bbc2dde`) |
| assembly | vg call's FASTA with the sequences renamed to `<sample>_vgcall_hap<1 or 2>_<chromosome>_ps<phase block>`, whole and split by chromosome. A chromosome's haplotype comes in more than one piece where phasing breaks. | 4 min / under 1 GB |

From scratch, a whole-genome run takes about 24 h; from the haplotype index on, about 8 h.

## vg builds and pull requests

The workflow builds nothing. Each vg entry in the config names a commit and a binary, and the workflow stops if
`<binary> version` does not report that commit. Steps run with these entries:

- `vg.main`, a vg release or master commit: graph preparation and Giraffe;
- `vg.sampling`, while the sampling we use is in pull request 5112: the haplotype index and the sampling;
- `vg.index`, optional: the Giraffe indexes. Ours is `vg.main`'s commit with one change, which builds the same
  indexes faster; without the entry, `vg.main` builds them;
- each call's `vg`, a commit of pull request 5134 for now.

`scripts/build_vg.sh <commit> [<pull request or fork>]` builds exactly the given commit or release tag as a static binary,
`$VG_BUILDS/vg_<first 9 characters of the commit>`, with a `.info` file saying what it was built from. A pull request's commits are
fetched from vgteam/vg, whichever fork they were pushed from; a commit that is only on a fork's branch is fetched
from the fork (`shlokanegi/vg`). The workflow never follows a pull request's newest
commit: to see it, `git ls-remote https://github.com/vgteam/vg refs/pull/5112/head`; to move to it, build it and
change the config. Results folders carry the commit, so the results of the old commit stay next to the new ones.

A new commit of `vg.sampling` builds a new haplotype index (about 16 h): the index format changed within pull
request 5112, so the workflow keeps one index per sampling commit. When the pull request is merged, point
`vg.sampling` at a master commit, or leave it out to use `vg.main`. A new `vg.main` commit redoes the mapping (about
4 h) and the calls after it, but not the graph preparation, which does not depend on the vg version.

## Settings records and reruns

The launcher runs Snakemake with `--rerun-triggers mtime`: a step reruns only when one of its inputs is newer than
its output. An edit to the workflow therefore never redoes finished steps, but neither would a changed setting. So
each step that a setting changes writes a record next to its output: the input files (path and size), the vg
options, the outputs, and under `run` the node, CPU, SLURM job and time it finished. Before every run the workflow
compares the records with the config, leaving out `run`, and stops where they differ, naming the folder and the
settings. Then either give the new settings a folder of their own (a new graph or read set name, or a `label`), or
delete the old results to make them again.

The graph and the reads given in the config are never remade, so their time stamps cannot make the steps after
them rerun. A new graph file needs a new `graph.name`.

## Reusing finished work

`graph.remove_samples: []` takes the graph as given, for example one already without the sample. Results made
elsewhere can be linked into the results folders in place of the files a step makes, with the step's settings
record written to match the config: Snakemake ages a link by the link itself, so the steps before it count as done.
A dry run (`bash submit_workflow.sh --check`) shows what would run.

## Read types

`reads.type` is `ont`, `hifi` or `short`. ONT and HiFi reads are one FASTQ or BAM, mapped with Giraffe's
long-read indexes; short reads are two FASTQs, mapped as pairs with the short-read indexes. The other settings
that differ go in the config:

| | ONT | HiFi | short reads |
|---|---|---|---|
| sampling | `--ignore-homopolymers 8` | | |
| `giraffe.preset` | `r10` | `hifi` | `default` |
| vg call | `--preset ont` | `--preset hifi` | no preset |

`--assemble-alleles` needs `--preset ont`; for HiFi and short reads, vg call writes the VCF and the called
haplotypes without assembling.

## Benchmark

`TARGETS=benchmark` compares each call's VCF with a truth set inside its benchmark regions. The calls are split into
one ALT per record and kept to the reference's sequences. Records below 50 bp go to Aardvark (PASS calls only,
genotype comparison); truvari bench (`--pick ac --passonly`) compares those of 50 bp or more, and truvari refine
compares again, after realignment with MAFFT, where calls and truth describe the same change differently. A call
on some paths (`paths:`) is compared inside those chromosomes' benchmark regions. For HG002 we use GIAB's v5.0q on CHM13v2.0, from
`https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/`.

## Resources

The threads, memory and time limit of each rule are at the top of the Snakefile; `resources` in the config replaces
any of them, and a call's own `resources` replaces those of its vg call. Jobs go to the partitions in
`partitions:` by their time limit: up to 1 h, up to 12 h, longer. `tmp_dir` must be on node-local disk with at
least 150 GB free.

The launcher asks SLURM for each job's state (`scripts/slurm_status.sh`), so a job that SLURM stops, for its time
limit or memory, fails its step; cancelling the controller cancels its jobs.
