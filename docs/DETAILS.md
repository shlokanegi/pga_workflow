# PGA workflow: details

## Steps

| Step | What and why |
|---|---|
| panel graph | The pangenome graph without the sample being assembled (`graph.remove_samples`): its own haplotypes must not be among those it is compared with. `vg gbwt -R` removes the sample's paths; nodes keep their IDs. Not needed with a version 4 graph, which comes without the sample. |
| r-index, distance index | What the haplotype index is built from. The distance index covers the top-level chains only, oriented along CHM13 (`-P CHM13`); without `-P`, the unclipped graph has a top-level chain that is a loop and the index build fails after hours. |
| haplotype index | `vg haplotypes -H`: the top-level chains cut into subchains of about 10 kb, with the k-mers that tell each subchain's haplotypes apart (`--subchain-kmers`, which `--preset model` needs). Once per graph and sampling vg. |
| k-mer counts | kmc, k = 29, of the reads that are mapped and called, so that one read set carries the whole run. |
| sampling | `vg haplotypes --preset model`: the two haplotypes that best fit the k-mer counts, then 30 more chosen greedily, plus CHM13. `--ignore-homopolymers 8` leaves out k-mers with long homopolymers, which ONT reads get wrong. |
| graph without CHM13 | With CHM13 in the graph, Giraffe can place a read that the sampled haplotypes fit imperfectly on the reference, away from the sample's alleles. Node IDs are kept, so the alignments are also valid in the sampled graph. |
| Giraffe indexes, Giraffe | The indexes `vg autoindex` makes (long-read or short-read ones) on the graph without CHM13, built as two commands: the distance index (`vg index -j`), then the minimizers and zipcodes (`vg minimizer`). For long reads, `--save-memory` counts the frequent k-mers one middle base at a time, in a quarter of the memory; `vg.index` names a vg in which all threads take part in that count (with `vg.main` the step takes 41 min). Then Giraffe. Unmapped reads are dropped and the rest counted per mapping quality (`mapping_stats.tsv`). |
| sort | `vg gamsort -G` in batches of 50,000 reads kept in `tmp_dir` (60 GB), bgzip and `tabix -p gaf`, so that vg call can fetch each site's reads. |
| distance index, vg call | On the sampled graph with CHM13. First its distance index, built by the call's vg (`vg index -j -P CHM13`) and removed after the call: vg call takes the graph's sites from it (`--dist-name`) instead of finding them itself, which needs about 30 GB less memory and gives the same calls. `-P` weights the ends of CHM13's paths, as vg call does when it finds the sites. Then the call: genotyping, then (`--read-consensus`) a consensus of each called haplotype's reads where it explains them better, and (`--assemble-alleles`) hifiasm assemblies of the reads around large sites the consensus cannot take. With `--assemble-no-realign` an assembled site is called as its assembly, without mapping the reads to it again: about 10% less time, and those records have no AD, GQ or GL. Writes the phased VCF, the two called haplotypes as FASTA (`--fasta-out`) and, with `--graph-out`, the graph with them as paths. The alignments are first copied to `tmp_dir` (70 GB), as reading them from shared storage is much slower. |
| assembly files | vg call's FASTA with the sequences renamed to `<sample>_vgcall_hap<1 or 2>_<chromosome>_ps<phase block>`, whole and split by chromosome. A chromosome's haplotype comes in more than one piece where phasing breaks. |

## Time and memory

From the haplotype sampling on, for HG002 (about 40x ONT reads), given an unclipped HPRC graph in GBZ version 4 that is
already without HG002 and has its indexes. Memory is the peak, in units of 10^9 bytes. Time in the cluster's queue is not
included.

| Step | Threads | Time | Peak memory |
|---|---|---|---|
| haplotype sampling | 64 | 20 min | 96 GB |
| graph without CHM13 | 4 | 5 min | 56 GB |
| Giraffe indexes | 16 | 17 min | 92 GB |
| Giraffe | 64 | 1 h 51 min | 96 GB |
| sort | 16 | 31 min | 19 GB |
| distance index for vg call | 8 | 4 min | 96 GB |
| vg call | 64 | 2 h 55 min | 112 GB |
| **total** | | **6 h 10 min** | **112 GB** |

vg call writes the assembly itself. Renaming its sequences and splitting it by chromosome takes another 4 min and under
1 GB, which the total includes.

The sampling also needs the reads' k-mer counts, which take 31 min and 121 GB on 32 threads. With a graph in the older
GBZ format, the sampling takes 200 GB. The steps after the sampling were measured on a graph sampled from the older
format. Giraffe and vg call were timed on AMD EPYC 9684X nodes; on the older EPYC 7662 they take 3 h 14 min and about
5 h 40 min. The vg call numbers are from commit `35bbc2dde`.

## The pangenome graph in GBZ version 4

Version 4 of the GBZ format stores repeated sequence only once. With the pangenome graph in that format
(`graph.gbz_v4`), haplotype sampling takes the same time and half the memory. If that file does not exist, the workflow
uses `graph.gbz`, in the older format. The sampled graph is written in the older format either way. Its haplotypes are
not the same ones: on HG002 the two forms gave different choices that fit the reads' k-mers equally well.

A version 4 graph must already be without the samples in `graph.remove_samples`, because vg writes every sequence out
again when it removes a sample. To make one, take the graph without the sample (the panel graph the workflow makes from
`graph.gbz`) and run `vg convert -p`, `vg mod -u`, `vg dedup` and `vg gbwt --gbz-version 4`. This took 13 hours and up
to 700 GB for the HPRC graph, and is done once per graph.

The two forms cut the graph into different nodes, so the results from a version 4 graph go to a folder of their own,
`<graph.name>-gbz4`.

## vg builds and pull requests

The workflow builds nothing. Each vg entry in the config names a commit and a binary, and the workflow stops if
`<binary> version` does not report that commit. Steps run with these entries:

- `vg.main`, a vg release or master commit: removing samples from graphs, and Giraffe;
- `vg.sampling`, while the sampling we use is in pull request 5112: the pangenome graph's indexes and the sampling. Ours
  is the pull request with vg master merged in, which reads GBZ version 4;
- `vg.index`, optional: the Giraffe indexes. Ours is `vg.main`'s commit with one change, which builds the same
  indexes faster; without the entry, `vg.main` builds them;
- each call's `vg`, a commit of pull request 5134 for now.

`scripts/build_vg.sh <commit> [<pull request or fork>]` builds exactly the given commit or release tag as a static binary,
`$VG_BUILDS/vg_<first 9 characters of the commit>`, with a `.info` file saying what it was built from. A pull request's commits are
fetched from vgteam/vg, whichever fork they were pushed from; a commit that is only on a fork's branch is fetched
from the fork (`shlokanegi/vg`). The workflow never follows a pull request's newest
commit: to see it, `git ls-remote https://github.com/vgteam/vg refs/pull/5112/head`; to move to it, build it and
change the config. Results folders carry the commit, so the results of the old commit stay next to the new ones.

A new commit of `vg.sampling` builds a new haplotype index (under an hour): the index format changed within pull
request 5112, so the workflow keeps one index per sampling commit. When the pull request is merged, point
`vg.sampling` at a master commit, or leave it out to use `vg.main`. A new `vg.main` commit redoes the mapping (about
3 h) and the calls after it, but not the graph preparation, which does not depend on the vg version.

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
