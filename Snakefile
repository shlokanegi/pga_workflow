# PGA: pangenome-guided genome assembly with vg call.
#
#   pangenome graph ─► panel graph (the sample removed) ─► haplotype index ─┐
#   reads ─► k-mer counts ───────────────────────────────────────────────────┴─► sampled graph
#   sampled graph ─► the same without the reference ─► Giraffe indexes ─► Giraffe ─► sorted alignments
#   sampled graph + alignments ─► vg call ─► VCF, and the two called haplotypes ─► assembly
#   TARGETS=benchmark (rules/benchmark.smk): each call's VCF against a truth set
#
# Settings: config.yaml (config.template.yaml describes every key). Launch: submit_workflow.sh.
# What each step does, why, and what it costs: docs/DETAILS.md.
import json
import os
import re
import shlex
import subprocess

configfile: "config.yaml"


# ---- settings -----------------------------------------------------------------------------------

def need(*keys):
    """config[keys[0]][keys[1]]..., or an error naming the key that is not set."""
    value = config
    for key in keys:
        value = value.get(key) if isinstance(value, dict) else None
        if value is None or value == "" or value == []:
            raise WorkflowError(f"config: {'.'.join(keys)} is not set (see config.template.yaml)")
    return value


def folder_name(value, where):
    """A config value that becomes part of a file or folder name."""
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", str(value)):
        raise WorkflowError(f"config: {where} = {value!r}: use letters, digits, '.', '_' and '-'")
    return str(value)


def label(setting, where):
    """'-<label>' for a setting's optional label, which tells its folder from another made with the same vg."""
    value = setting.get("label") or ""
    return "-" + folder_name(value, where + ".label") if value else ""


def given_file(path):
    """A file the config gives, as the settings records keep it: where it is and how large. A file that is gone
    has no size here; the steps that read it then stop on the missing input, and the others can still run."""
    return {"path": os.path.abspath(path), "bytes": os.path.getsize(path) if os.path.isfile(path) else None}


VG_VERSIONS = {}   # binary -> the version it reports


def pinned_vg(entry, where):
    """A config vg entry {commit, binary} as (commit, binary), after checking that the binary was built from that
    commit. `vg version` starts "vg version v1.78.0-1274-gcafb4c5fd": a release tag, then for a build after it the
    number of commits since and g<commit>. Folder names carry the commit, cut to 9 characters."""
    commit, binary = str(entry.get("commit") or ""), entry.get("binary") or ""
    if not commit or not binary:
        raise WorkflowError(f"config: {where} needs commit and binary")
    if binary not in VG_VERSIONS:
        try:
            out = subprocess.run([binary, "version"], capture_output=True, text=True, check=True).stdout
            VG_VERSIONS[binary] = out.split()[2]
        except (OSError, subprocess.CalledProcessError, IndexError) as error:
            raise WorkflowError(f"config: {where}: cannot run '{binary} version': {error}")
    version = VG_VERSIONS[binary]
    built = version.rsplit("-g", 1)[1] if "-g" in version else version
    same = commit == built or ("-g" in version and len(commit) >= 7
                               and (built.startswith(commit) or commit.startswith(built)))
    if not same:
        raise WorkflowError(f"config: {where}: {binary} is vg {version}, not commit {commit}. "
                            "Build that commit (scripts/build_vg.sh) or correct the entry.")
    short = commit[:9] if re.fullmatch(r"[0-9a-f]{9,40}", commit) else commit
    return folder_name(short, where + ".commit"), binary


SAMPLE = folder_name(need("sample"), "sample")
REF = folder_name(need("reference_sample"), "reference_sample")
TMP = config.get("tmp_dir") or "/tmp"
T = {**{t: t for t in ("samtools", "bgzip", "tabix", "bcftools", "kmc", "aardvark", "truvari", "mafft")},
     **(config.get("tools") or {})}

MAIN, VG_MAIN = pinned_vg(need("vg", "main"), "vg.main")
SAMPLING, VG_SAMPLING = pinned_vg(config["vg"].get("sampling") or config["vg"]["main"], "vg.sampling")
# The Giraffe indexes can come from another build than `main`: the same indexes, built faster.
_, VG_INDEX = pinned_vg(config["vg"].get("index") or config["vg"]["main"], "vg.index")

GRAPH = folder_name(need("graph", "name"), "graph.name")
REMOVE = [folder_name(s, "graph.remove_samples") for s in config["graph"].get("remove_samples") or []]
# The pangenome graph is graph.gbz_v4 if that file exists, else graph.gbz. GBZ version 4 stores repeated sequence once,
# which halves the memory of the sampling. It cuts the graph into other nodes, so its results get a folder of their
# own; once there are results from it, the workflow stays with it. When vg removes a sample it writes every sequence
# out again, so a version 4 graph has to come without the samples in graph.remove_samples.
GBZ_V4 = config["graph"].get("gbz_v4")
USE_V4 = bool(GBZ_V4) and (os.path.isfile(GBZ_V4) or os.path.exists(f"results/graphs/{GRAPH}-gbz4/graph.settings.json"))
if USE_V4 and os.path.isfile(GBZ_V4):
    with open(GBZ_V4, "rb") as f:
        version = int.from_bytes(f.read(8)[4:], "little")     # the header: "GBZ ", then the version
    if version < 4:
        raise WorkflowError(f"config: graph.gbz_v4 = {GBZ_V4} is GBZ version {version}: give it as graph.gbz")
GRAPH_GBZ = GBZ_V4 if USE_V4 else need("graph", "gbz")
GRAPH += "-gbz4" if USE_V4 else ""
MAKE_PANEL = bool(REMOVE) and not USE_V4
logger.info(f"pangenome graph: {GRAPH_GBZ}" + ("" if USE_V4 or not GBZ_V4 else f" (there is no {GBZ_V4})"))
K = int(need("sampling", "kmer_length"))
HAPL_ARGS = config["sampling"].get("hapl_args") or ""
SAMPLING_ARGS = need("sampling", "args")
PRESET = folder_name(need("giraffe", "preset"), "giraffe.preset")
GIRAFFE_ARGS = config["giraffe"].get("args") or ""

# Reads: ONT or PacBio HiFi as one FASTQ or BAM; short reads as two FASTQs, R1 and R2.
READS = folder_name(need("reads", "name"), "reads.name")
READ_TYPE = need("reads", "type")
READ_PATHS = need("reads", "path")
READ_PATHS = [str(p) for p in READ_PATHS] if isinstance(READ_PATHS, list) else [str(READ_PATHS)]
FROM_BAM = READ_PATHS[0].endswith(".bam")
if READ_PATHS[0].endswith(".cram"):
    raise WorkflowError("config: reads.path: give the reads as FASTQ or BAM (a CRAM needs its reference to be read)")
if READ_TYPE not in ("ont", "hifi", "short"):
    raise WorkflowError(f"config: reads.type is ont, hifi or short, not {READ_TYPE!r}")
if READ_TYPE == "short" and (len(READ_PATHS) != 2 or FROM_BAM):
    raise WorkflowError("config: reads.path: short reads are two FASTQs, [R1, R2]")
if READ_TYPE != "short" and len(READ_PATHS) != 1:
    raise WorkflowError(f"config: reads.path: {READ_TYPE} reads are one FASTQ or BAM")
# Giraffe's minimizers as vg autoindex makes them for this read type (sr-giraffe / lr-giraffe). For long reads the
# frequent k-mers are counted one middle base at a time (--save-memory): one quarter of the memory, same index.
INDEX_KIND, MINIMIZERS = ("shortread", "-k 29 -w 11") if READ_TYPE == "short" else \
    ("longread", "-k 31 -w 50 -W --save-memory")

# Results. Each folder filled by a pinned vg carries its commit, so the results of two builds never mix.
GDIR = f"results/graphs/{GRAPH}"
PANEL = f"{GDIR}/{GRAPH}.gbz" if MAKE_PANEL else GRAPH_GBZ      # nothing to remove: the graph as given
HAPL = f"{GDIR}/{GRAPH}.vg{SAMPLING}.hapl"
RDIR = f"results/reads/{READS}"
FASTQS = [f"{RDIR}/{READS}.fastq.gz"] if FROM_BAM else READ_PATHS
KFF = f"{RDIR}/{READS}.k{K}.kff"
SDIR = f"{RDIR}/{GRAPH}/sampled.vg{SAMPLING}" + label(config["sampling"], "sampling")
MDIR = f"{SDIR}/giraffe-{PRESET}.vg{MAIN}" + label(config["giraffe"], "giraffe")
GAF = f"{MDIR}/reads.gaf.gz"
CDIR = MDIR + "/{call}"

# The first line of each step's log: where and when it ran.
HOST = ('echo "node $(hostname -s), $(grep -m1 "model name" /proc/cpuinfo | cut -d: -f2 | xargs),'
        ' SLURM job ${SLURM_JOB_ID:-none}, started $(date "+%F %T")"')


# ---- cluster resources --------------------------------------------------------------------------
# Threads, memory (GB) and time limit (hours) of each rule: what the step took on HG002 (40x ONT reads, the
# unclipped HPRC graph of 464 haplotypes; docs/DETAILS.md) and about 30% more. config `resources` replaces any;
# a call's own `resources` replaces those of its vg call.

RESOURCES = {
    "panel_graph":       (8, 280, 2),
    "graph_rindex":      (16, 170, 2),
    "graph_distance":    (4, 230, 3),
    "haplotype_index":   (48, 450, 4),
    "reads_fastq":       (8, 8, 6),
    "count_kmers":       (32, 150, 2),
    "sample_haplotypes": (32, 220, 2),
    "remove_reference":  (4, 70, 1),
    "giraffe_index":     (16, 120, 2),
    "giraffe":           (64, 100, 6),
    "sort_gaf":          (16, 26, 2),
    "call_distance":     (8, 125, 1),
    "vg_call":           (64, 160, 10),
    "assembly":          (4, 4, 1),
    "benchmark_reference": (1, 8, 1),
    "split_calls":       (4, 4, 1),
    "aardvark":          (16, 16, 1),
    "truvari":           (16, 32, 2),
}
if USE_V4:
    RESOURCES.update({
        "graph_rindex":      (16, 90, 2),
        "graph_distance":    (4, 140, 3),
        "haplotype_index":   (48, 390, 4),
        "sample_haplotypes": (64, 120, 2),
    })


def slurm(rule_name, own=None):
    """A rule's threads, and its memory, time limit and partition as Snakemake resources."""
    threads, gb, hours = RESOURCES[rule_name]
    for given in ((config.get("resources") or {}).get(rule_name) or {}, own or {}):
        threads, gb, hours = given.get("threads", threads), given.get("mem_gb", gb), given.get("hours", hours)
    partition = need("partitions", "short" if hours <= 1 else "medium" if hours <= 12 else "long")
    return threads, dict(mem_mb=int(gb * 1000), runtime=int(hours * 60), slurm_partition=partition)


THREADS = {r: slurm(r)[0] for r in RESOURCES}
SLURM = {r: slurm(r)[1] for r in RESOURCES}


# ---- vg calls -----------------------------------------------------------------------------------

COMPRESSED = ("--graph-out", "--gaf-out", "--fasta-out")   # vg call outputs it writes compressed itself

CALLS = {}   # folder name -> the call's settings
for i, c in enumerate(need("calls")):
    where = f"calls[{i}]"
    commit, binary = pinned_vg(c.get("vg") or {}, where + ".vg")
    call = f"call.vg{commit}" + label(c, where)
    if call in CALLS:
        raise WorkflowError(f"config: {where}: a second call with vg {commit}; give one of them a label")
    args = c.get("args") or ""
    outputs = {}
    for option, name in (c.get("outputs") or {}).items():
        if not re.fullmatch(r"--[a-z][a-z-]*", str(option)):
            raise WorkflowError(f"config: {where}.outputs: {option!r} is not a vg call option")
        outputs[str(option)] = folder_name(name, f"{where}.outputs.{option}")
    if not outputs.get("--graph-out", ".gz").endswith(".gz") and "--graph-out-uncompressed" not in args:
        raise WorkflowError(f"config: {where}.outputs: vg call writes --graph-out compressed; name it graph.gfa.gz")
    if not outputs.get("--fasta-out", ".gz").endswith(".gz"):
        raise WorkflowError(f"config: {where}.outputs: vg call compresses --fasta-out only if its name ends in .gz; "
                            "name it called.fa.gz")
    if "--graph-out" in outputs and "--fasta-out" not in outputs:
        logger.info(f"{call}: no assembly will be made, as {where}.outputs has no --fasta-out")
    hifiasm = os.path.abspath(c["hifiasm"]) if c.get("hifiasm") else ""
    if hifiasm and not os.access(hifiasm, os.X_OK):
        raise WorkflowError(f"config: {where}.hifiasm = {hifiasm}: not an executable file")
    if "--assemble-alleles" in args and not hifiasm:
        raise WorkflowError(f"config: {where}: --assemble-alleles runs hifiasm; set {where}.hifiasm")
    if "--assemble-no-realign" in args and "--gaf-out" in outputs:
        raise WorkflowError(f"config: {where}: vg call cannot write --gaf-out with --assemble-no-realign, as that "
                            "output holds the reads aligned to the assembled alleles; leave one of the two out")
    threads, resources = slurm("vg_call", c.get("resources"))
    CALLS[call] = dict(binary=binary, args=args, outputs=outputs, hifiasm=hifiasm,
                       paths=[str(p) for p in c.get("paths") or []], threads=threads, resources=resources)

wildcard_constraints:
    call = "|".join(map(re.escape, CALLS))


# ---- settings records ---------------------------------------------------------------------------
# The launcher reruns a step only when one of its inputs is newer than its output (submit_workflow.sh), so a changed
# setting alone would leave the old results in place. Each step that a setting changes therefore writes a record of
# its settings next to its output, with where and when it ran (`run`), and the workflow stops if the config asks for
# other settings where results already are.

RECORDS = {
    f"{GDIR}/graph.settings.json":
        dict(graph=given_file(GRAPH_GBZ), remove_samples=REMOVE, reference_sample=REF),
    f"{HAPL}.settings.json": dict(kmer_length=K, hapl_args=HAPL_ARGS),
    f"{RDIR}/reads.settings.json":
        dict(type=READ_TYPE, reads=[given_file(p) for p in READ_PATHS]),
    f"{SDIR}/settings.json": dict(args=SAMPLING_ARGS, kmer_length=K, reference_sample=REF),
    f"{MDIR}/settings.json": dict(args=GIRAFFE_ARGS),
    **{f"{CDIR.format(call=call)}/settings.json":
           dict(sample=SAMPLE, **{k: c[k] for k in ("args", "outputs", "hifiasm", "paths")})
       for call, c in CALLS.items()},
}
RECORD = f"python3 {workflow.basedir}/scripts/settings_record.py"   # adds `run` and writes the record


def same(made, wanted):
    """Settings from a record and from the config agree; a file size the config cannot know agrees with any."""
    if isinstance(made, dict) and isinstance(wanted, dict):
        return made.keys() == wanted.keys() and all(
            (k == "bytes" and wanted[k] is None) or same(made[k], wanted[k]) for k in wanted)
    if isinstance(made, list) and isinstance(wanted, list):
        return len(made) == len(wanted) and all(same(m, w) for m, w in zip(made, wanted))
    return made == wanted


def check_records(records):
    for path, settings in records.items():
        if not os.path.exists(path):
            continue
        with open(path) as f:
            made_with = {k: v for k, v in json.load(f).items() if k != "run"}
        if not same(made_with, settings):
            keys = sorted(k for k in set(made_with) | set(settings) if not same(made_with.get(k), settings.get(k)))
            raise WorkflowError(
                f"The results next to {path} were made with other settings ({', '.join(keys)}) than the config "
                f"gives:\n  made with: {json.dumps({k: made_with.get(k) for k in keys})}\n"
                f"  config:    {json.dumps({k: settings.get(k) for k in keys})}\n"
                "Give the new settings a name or label of their own, or delete those results to make them again.")


def settings_json(wildcards, output):
    """The settings a step records (its output `settings`)."""
    return json.dumps(RECORDS[output.settings])


check_records(RECORDS)

# The graph's record is written by the first step that uses the graph: the removal, or the r-index when the graph is
# used as given.
GRAPH_RECORD = f"{GDIR}/graph.settings.json"


# ---- targets ------------------------------------------------------------------------------------

def call_results(call):
    """A call's VCF, and its assembly when the call writes the called haplotypes (--fasta-out)."""
    d = CDIR.format(call=call)
    return [f"{d}/calls.vcf.gz"] + ([f"{d}/assembly.fa"] if "--fasta-out" in CALLS[call]["outputs"] else [])


localrules: all, graph, alignments, benchmark

rule all:
    input: [f for call in CALLS for f in call_results(call)]

rule graph:
    """Target: the panel graph and its haplotype index."""
    input: PANEL, HAPL

rule alignments:
    """Target: everything up to the sorted alignments."""
    input: GAF, GAF + ".tbi"


# ---- 1. panel graph and haplotype index ---------------------------------------------------------

if MAKE_PANEL:
    rule panel_graph:
        """The pangenome graph without the samples in graph.remove_samples: the sample being assembled must not be
        among the haplotypes it is compared with. vg gbwt removes paths from a GBWT file only, so the GBZ's GBWT is
        copied out (-Z), the samples' paths are removed (-R), and the rest is written as a GBZ again. Nodes that only
        the removed samples visit go; the others keep their IDs."""
        output:
            gbz = PANEL,
            settings = GRAPH_RECORD,
        input: ancient(GRAPH_GBZ)
        params:
            removes = " ".join(f"-R {s}" for s in REMOVE),
            samples = " ".join(REMOVE),
            gbwt = f"{GDIR}/{GRAPH}.source.gbwt",
            settings = settings_json,
        log: f"{GDIR}/logs/panel_graph.log"
        benchmark: f"{GDIR}/logs/panel_graph.benchmark.tsv"
        threads: THREADS["panel_graph"]
        resources: **SLURM["panel_graph"]
        shell:
            r"""
            {HOST} > {log}
            {VG_MAIN} version | sed -n 1p >> {log}
            {VG_MAIN} gbwt -p -Z {input} -o {params.gbwt} >> {log} 2>&1
            {VG_MAIN} gbwt -p -x {input} {params.removes} -g {output.gbz}.partial {params.gbwt} >> {log} 2>&1
            rm -f {params.gbwt}
            {VG_MAIN} gbwt -M -Z {output.gbz}.partial >> {log} 2>&1
            left=$({VG_MAIN} gbwt -S -L -Z {output.gbz}.partial)
            for s in {params.samples}; do
                if grep -qxF "$s" <<< "$left"; then echo "sample $s is still in the graph" >> {log}; exit 1; fi
            done
            mv {output.gbz}.partial {output.gbz}
            {RECORD} {params.settings:q} > {output.settings}
            """

# The graph as given is never remade, so its time stamp must not make anything after it rerun.
PANEL_IN = PANEL if MAKE_PANEL else ancient(PANEL)


rule graph_rindex:
    """The panel graph's r-index, which the haplotype index is built from. For a graph used as given this is the first
    step, so it stops if a sample in graph.remove_samples is in the graph."""
    output:
        ri = f"{GDIR}/{GRAPH}.ri",
        **({} if MAKE_PANEL else {"settings": GRAPH_RECORD}),
    input: PANEL_IN
    params:
        samples = " ".join(REMOVE),
        settings = "" if MAKE_PANEL else json.dumps(RECORDS[GRAPH_RECORD]),
    log: f"{GDIR}/logs/graph_rindex.log"
    benchmark: f"{GDIR}/logs/graph_rindex.benchmark.tsv"
    threads: THREADS["graph_rindex"]
    resources: **SLURM["graph_rindex"]
    shell:
        "{HOST} > {log}; "
        + ("" if MAKE_PANEL or not REMOVE else
           "left=$({VG_SAMPLING} gbwt -S -L -Z {input} 2>> {log}); for s in {params.samples}; do "
           "if grep -qxF \"$s\" <<< \"$left\"; then echo \"sample $s is in {input}\" >> {log}; exit 1; fi; done; ")
        + "{VG_SAMPLING} gbwt -p --num-threads {threads} -r {output.ri} -Z {input} >> {log} 2>&1"
        + ("" if MAKE_PANEL else "; {RECORD} {params.settings:q} > {output.settings}")


rule graph_distance:
    """The panel graph's distance index over its top-level chains only (--no-nested-distance), which is all the
    haplotype index needs. -P orients the chains along the reference: without it the unclipped graph has a top-level
    chain that is a loop, and vg haplotypes stops on it after hours of work."""
    output: f"{GDIR}/{GRAPH}.dist"
    input: PANEL_IN
    log: f"{GDIR}/logs/graph_distance.log"
    benchmark: f"{GDIR}/logs/graph_distance.benchmark.tsv"
    threads: THREADS["graph_distance"]
    resources: **SLURM["graph_distance"]
    shell:
        "{HOST} > {log}; "
        "{VG_SAMPLING} index -p -t {threads} --no-nested-distance -P {REF} -j {output} {input} >> {log} 2>&1"


rule haplotype_index:
    """The haplotype information that vg haplotypes samples from (.hapl): the top-level chains cut into subchains
    of about 10 kb, with the k-mers that tell each subchain's haplotypes apart. Built by the sampling vg, which reads
    it. About 50 min for the unclipped HPRC graph on 48 threads."""
    output:
        hapl = HAPL,
        settings = f"{HAPL}.settings.json",
    input:
        gbz = PANEL_IN,
        ri = f"{GDIR}/{GRAPH}.ri",
        dist = f"{GDIR}/{GRAPH}.dist",
    params: settings = settings_json
    log: f"{GDIR}/logs/haplotype_index.vg{SAMPLING}.log"
    benchmark: f"{GDIR}/logs/haplotype_index.vg{SAMPLING}.benchmark.tsv"
    threads: THREADS["haplotype_index"]
    resources: **SLURM["haplotype_index"]
    shell:
        r"""
        {HOST} > {log}
        {VG_SAMPLING} version | sed -n 1p >> {log}
        {VG_SAMPLING} haplotypes -v 2 -t {threads} --kmer-length {K} {HAPL_ARGS} -d {input.dist} -r {input.ri} \
            -H {output.hapl} {input.gbz} >> {log} 2>&1
        {RECORD} {params.settings:q} > {output.settings}
        """


# ---- 2. the reads' k-mers and the sampled graph -------------------------------------------------

if FROM_BAM:
    rule reads_fastq:
        """Reads given as a BAM, as FASTQ for kmc and Giraffe: base qualities kept (vg call scores reads with
        them), secondary and supplementary records dropped."""
        output: FASTQS[0]
        input: ancient(READ_PATHS[0])
        log: f"{RDIR}/logs/reads_fastq.log"
        benchmark: f"{RDIR}/logs/reads_fastq.benchmark.tsv"
        threads: THREADS["reads_fastq"]
        resources: **SLURM["reads_fastq"]
        shell:
            "{HOST} > {log}; "
            "{T[samtools]} fastq -@ {threads} -F 0x900 {input} 2>> {log} | {T[bgzip]} -@ {threads} > {output}"

# Reads given as FASTQ are never remade, so their time stamps must not make anything after them rerun.
FASTQS_IN = FASTQS if FROM_BAM else [ancient(f) for f in FASTQS]


rule count_kmers:
    """k-mer counts of the reads, for haplotype sampling. They come from the reads that are mapped and called, so
    one read set carries the whole run."""
    output:
        kff = KFF,
        settings = f"{RDIR}/reads.settings.json",
    input: FASTQS_IN
    params:
        prefix = KFF[:-len(".kff")],
        mem_gb = lambda wc, resources: max(4, resources.mem_mb // 1000 - 8),
        settings = settings_json,
    log: f"{RDIR}/logs/count_kmers.log"
    benchmark: f"{RDIR}/logs/count_kmers.benchmark.tsv"
    threads: THREADS["count_kmers"]
    resources: **SLURM["count_kmers"]
    shell:
        r"""
        {HOST} > {log}
        tmp=$(mkdir -p {TMP} && mktemp -d {TMP}/pga_count_kmers.XXXXXX); trap 'rm -rf "$tmp"' EXIT
        printf '%s\n' {input} > "$tmp/inputs.txt"
        {T[kmc]} -k{K} -m{params.mem_gb} -okff -t{threads} -fq @"$tmp/inputs.txt" {params.prefix} "$tmp" >> {log} 2>&1
        {RECORD} {params.settings:q} > {output.settings}
        """


rule sample_haplotypes:
    """The sampled graph: the panel haplotypes that fit the reads' k-mers, and the reference, on which vg call
    reports positions."""
    output:
        gbz = f"{SDIR}/sampled.gbz",
        settings = f"{SDIR}/settings.json",
    input:
        gbz = PANEL_IN,
        hapl = HAPL,
        kff = KFF,
    params: settings = settings_json
    log: f"{SDIR}/logs/sample_haplotypes.log"
    benchmark: f"{SDIR}/logs/sample_haplotypes.benchmark.tsv"
    threads: THREADS["sample_haplotypes"]
    resources: **SLURM["sample_haplotypes"]
    shell:
        r"""
        {HOST} > {log}
        {VG_SAMPLING} version | sed -n 1p >> {log}
        {VG_SAMPLING} haplotypes -v 2 -t {threads} {SAMPLING_ARGS} --include-reference --set-reference {REF} \
            -i {input.hapl} -k {input.kff} -g {output.gbz} {input.gbz} >> {log} 2>&1
        {RECORD} {params.settings:q} > {output.settings}
        """


# ---- 3. alignments ------------------------------------------------------------------------------

rule remove_reference:
    """The sampled graph without the reference paths, for mapping: with them, Giraffe can place a read that the
    sampled haplotypes fit imperfectly on the reference, away from the sample's alleles. Nodes keep their IDs, so an
    alignment to this graph is also one to the sampled graph, which vg call runs on. Fails if a reference path is
    left."""
    output: f"{MDIR}/noref.gbz"
    input: f"{SDIR}/sampled.gbz"
    params: gbwt = f"{MDIR}/noref.source.gbwt"
    log: f"{MDIR}/logs/remove_reference.log"
    benchmark: f"{MDIR}/logs/remove_reference.benchmark.tsv"
    threads: THREADS["remove_reference"]
    resources: **SLURM["remove_reference"]
    shell:
        r"""
        {HOST} > {log}
        {VG_MAIN} gbwt -p -Z {input} -o {params.gbwt} >> {log} 2>&1
        {VG_MAIN} gbwt -p -x {input} -R {REF} -g {output}.partial {params.gbwt} >> {log} 2>&1
        rm -f {params.gbwt}
        {VG_MAIN} gbwt -M -Z {output}.partial >> {log} 2>&1
        left=$({VG_MAIN} paths -M -x {output}.partial | awk '$2 == "REFERENCE"' | wc -l)
        echo "reference paths left: $left" >> {log}
        [ "$left" = 0 ]
        mv {output}.partial {output}
        """


rule giraffe_index:
    """Giraffe's indexes of the graph without the reference (long-read or short-read ones, by the read type):
    distance index, minimizers and zipcodes. They describe the graph the reads are mapped to, so they are made after
    the reference is removed. The same indexes as vg autoindex makes, built as two commands so that the minimizers
    can count frequent k-mers in less memory. Built by config vg.index where given, else by vg.main."""
    output:
        dist = f"{MDIR}/noref.dist",
        minimizers = f"{MDIR}/noref.{INDEX_KIND}.withzip.min",
        zipcodes = f"{MDIR}/noref.{INDEX_KIND}.zipcodes",
    input: f"{MDIR}/noref.gbz"
    log: f"{MDIR}/logs/giraffe_index.log"
    benchmark: f"{MDIR}/logs/giraffe_index.benchmark.tsv"
    threads: THREADS["giraffe_index"]
    resources: **SLURM["giraffe_index"]
    shell:
        r"""
        {HOST} > {log}
        {VG_INDEX} version | sed -n 1p >> {log}
        {VG_INDEX} index -p -t {threads} -j {output.dist} {input} >> {log} 2>&1
        {VG_INDEX} minimizer -p -t {threads} {MINIMIZERS} -d {output.dist} -z {output.zipcodes} \
            -o {output.minimizers} {input} >> {log} 2>&1
        """


rule giraffe:
    """The reads mapped to the graph without the reference (short reads as pairs). scripts/gaf_mapping_stats.awk
    drops Giraffe's header lines (tabix reads them as broken records) and the unmapped reads (nothing to sort or
    index them by), and counts the reads per mapping quality."""
    output:
        gaf = temp(f"{MDIR}/reads.unsorted.gaf.gz"),
        stats = f"{MDIR}/mapping_stats.tsv",
        settings = f"{MDIR}/settings.json",
    input:
        reads = FASTQS_IN,
        gbz = f"{MDIR}/noref.gbz",
        dist = f"{MDIR}/noref.dist",
        minimizers = f"{MDIR}/noref.{INDEX_KIND}.withzip.min",
        zipcodes = f"{MDIR}/noref.{INDEX_KIND}.zipcodes",
        script = ancient(f"{workflow.basedir}/scripts/gaf_mapping_stats.awk"),
    params:
        fastqs = lambda wc, input: " ".join(f"-f {f}" for f in input.reads),
        settings = settings_json,
    log: f"{MDIR}/logs/giraffe.log"
    benchmark: f"{MDIR}/logs/giraffe.benchmark.tsv"
    threads: THREADS["giraffe"]
    resources: **SLURM["giraffe"]
    shell:
        r"""
        set -o pipefail
        {HOST} > {log}
        {VG_MAIN} version | sed -n 1p >> {log}
        {VG_MAIN} giraffe -t {threads} --parameter-preset {PRESET} {GIRAFFE_ARGS} -Z {input.gbz} -d {input.dist} \
            -m {input.minimizers} -z {input.zipcodes} {params.fastqs} --output-format gaf 2>> {log} \
            | awk -v stats={output.stats} -f {input.script} | {T[bgzip]} -@ 8 > {output.gaf}
        grep '^#' {output.stats} >> {log}
        {RECORD} {params.settings:q} > {output.settings}
        """


rule sort_gaf:
    """The alignments sorted by node, compressed and indexed, so that vg call can fetch each site's reads. gamsort
    sorts batches of 50,000 reads, 8 at a time, into files in tmp_dir and then merges them, keeping reads that tie in
    input order (-S). Its default batches of a million reads held nearly all the alignments in memory at once."""
    output:
        gaf = GAF,
        tbi = GAF + ".tbi",
    input: f"{MDIR}/reads.unsorted.gaf.gz"
    log: f"{MDIR}/logs/sort_gaf.log"
    benchmark: f"{MDIR}/logs/sort_gaf.benchmark.tsv"
    threads: THREADS["sort_gaf"]
    resources: **SLURM["sort_gaf"]
    shell:
        r"""
        set -o pipefail
        {HOST} > {log}
        tmp=$(mkdir -p {TMP} && mktemp -d {TMP}/pga_sort_gaf.XXXXXX); trap 'rm -rf "$tmp"' EXIT
        export TMPDIR="$tmp"
        {T[bgzip]} -dc -@ 8 {input} | {VG_MAIN} gamsort -G -p -t 8 -c 50000 -m 128 -S - 2>> {log} \
            | {T[bgzip]} -@ 8 > {output.gaf}
        {T[tabix]} -@ 8 -p gaf {output.gaf} >> {log} 2>&1
        """


# ---- 4. vg call and the assembly ----------------------------------------------------------------

rule call_distance:
    """The sampled graph's distance index, for vg call: it takes the graph's sites (snarls) from the index instead
    of finding them itself, which needs about 30 GB less memory. -P weights the ends of the reference paths, as vg
    call does when it finds the sites, so the sites are the same; Giraffe's index is of the graph without the
    reference and has no such weights. Built by the call's own vg, and removed once the call is done."""
    output: temp(CDIR + "/sampled.dist")
    input: f"{SDIR}/sampled.gbz"
    params: vg = lambda wc: CALLS[wc.call]["binary"]
    log: CDIR + "/logs/call_distance.log"
    benchmark: CDIR + "/logs/call_distance.benchmark.tsv"
    threads: THREADS["call_distance"]
    resources: **SLURM["call_distance"]
    shell:
        "{HOST} > {log}; {params.vg} version | sed -n 1p >> {log}; "
        "{params.vg} index -p -t {threads} -P {REF} -j {output} {input} >> {log} 2>&1"


rule vg_call:
    """vg call on the sampled graph (with the reference) and the alignments: the phased VCF, sorted and indexed, and
    the call's other outputs (config calls[].outputs); those vg call writes as plain text are compressed. The graph's
    sites come from the distance index (--dist-name). A whole-genome call reads most of the alignments through their
    index, which is much faster from local disk than from shared storage, so they are first copied to tmp_dir; a call
    on a few paths reads them in place."""
    output:
        vcf = CDIR + "/calls.vcf.gz",
        tbi = CDIR + "/calls.vcf.gz.tbi",
        settings = CDIR + "/settings.json",
    input:
        gbz = f"{SDIR}/sampled.gbz",
        dist = CDIR + "/sampled.dist",
        gaf = GAF,
        tbi = GAF + ".tbi",
    params:
        vg = lambda wc: CALLS[wc.call]["binary"],
        on = lambda wc: " ".join("-p " + shlex.quote(p) for p in CALLS[wc.call]["paths"]) or f"-S {REF}",
        copy_gaf = lambda wc: 0 if CALLS[wc.call]["paths"] else 1,
        args = lambda wc: CALLS[wc.call]["args"],
        outputs = lambda wc: " ".join(f"{o} {CDIR.format(call=wc.call)}/{f}"
                                      for o, f in CALLS[wc.call]["outputs"].items()),
        compress = lambda wc: " ".join(f"{CDIR.format(call=wc.call)}/{f}"
                                       for o, f in CALLS[wc.call]["outputs"].items() if o not in COMPRESSED),
        # every output file, and the compressed copy a plain one becomes
        old = lambda wc: " ".join(f"{CDIR.format(call=wc.call)}/{f} {CDIR.format(call=wc.call)}/{f}.gz"
                                  for f in CALLS[wc.call]["outputs"].values()),
        hifiasm = lambda wc: CALLS[wc.call]["hifiasm"],
        settings = settings_json,
    log: CDIR + "/logs/vg_call.log"
    benchmark: CDIR + "/logs/vg_call.benchmark.tsv"
    threads: lambda wc: CALLS[wc.call]["threads"]
    resources:
        mem_mb = lambda wc: CALLS[wc.call]["resources"]["mem_mb"],
        runtime = lambda wc: CALLS[wc.call]["resources"]["runtime"],
        slurm_partition = lambda wc: CALLS[wc.call]["resources"]["slurm_partition"],
    shell:
        r"""
        set -o pipefail
        {HOST} > {log}
        tmp=$(mkdir -p {TMP} && mktemp -d {TMP}/pga_vg_call.XXXXXX); trap 'rm -rf "$tmp"' EXIT
        export TMPDIR="$tmp"
        {params.vg} version | sed -n 1p >> {log}
        if [ -n "{params.hifiasm}" ]; then
            # vg call runs the hifiasm it finds on PATH.
            mkdir "$tmp/bin"; ln -s {params.hifiasm} "$tmp/bin/hifiasm"; export PATH="$tmp/bin:$PATH"
            echo "hifiasm: {params.hifiasm}, version $(hifiasm --version 2>&1 | sed -n 1p)" >> {log}
        fi
        # Earlier outputs, which may be links to files made elsewhere: vg call would write through them.
        rm -f {params.old}
        gaf={input.gaf}
        if [ {params.copy_gaf} = 1 ]; then
            cp {input.gaf} "$tmp/reads.gaf.gz"; cp {input.tbi} "$tmp/reads.gaf.gz.tbi"; gaf="$tmp/reads.gaf.gz"
        fi
        {params.vg} call {input.gbz} {params.on} -s {SAMPLE} -t {threads} --progress --read-likelihood \
            --dist-name {input.dist} --gaf-reads "$gaf" --gaf-index "$gaf.tbi" {params.args} {params.outputs} \
            > "$tmp/calls.vcf" 2>> {log}
        # vg call writes the contigs out of order.
        {T[bcftools]} sort -m 8G -T "$tmp/sort.XXXXXX" -Oz -o {output.vcf} "$tmp/calls.vcf" >> {log} 2>&1
        {T[tabix]} -p vcf {output.vcf}
        for f in {params.compress}; do {T[bgzip]} -f -@ {threads} "$f"; done
        {RECORD} {params.settings:q} > {output.settings}
        """


rule assembly:
    """The assembly: the two called haplotypes, from the FASTA vg call writes (--fasta-out). Each haplotype of a
    chromosome comes in one or more pieces. vg call names them <sample>.vgcall#<1|2>#<chromosome>#<phase block>; here
    they become <sample>_vgcall_hap<1|2>_<chromosome>_ps<phase block>, without the '#' and '.' some tools split names
    on. assembly.by_chrom/ holds the same sequences, one file per chromosome. vg call's FASTA is not a declared output
    of vg_call (calls choose their outputs), so this step waits on the call's VCF, which is made last."""
    output:
        fa = CDIR + "/assembly.fa",
        fai = CDIR + "/assembly.fa.fai",
        by_chrom = directory(CDIR + "/assembly.by_chrom"),
        summary = CDIR + "/assembly.summary.tsv",
    input: CDIR + "/calls.vcf.gz"
    params:
        called = lambda wc: f"{CDIR.format(call=wc.call)}/{CALLS[wc.call]['outputs']['--fasta-out']}",
    log: CDIR + "/logs/assembly.log"
    benchmark: CDIR + "/logs/assembly.benchmark.tsv"
    threads: THREADS["assembly"]
    resources: **SLURM["assembly"]
    shell:
        r"""
        set -o pipefail
        {HOST} > {log}
        rm -rf {output.by_chrom}; mkdir -p {output.by_chrom}
        {T[bgzip]} -dc -@ {threads} {params.called} 2>> {log} | awk -v dir={output.by_chrom} '
            /^>/ {{ split(substr($0, 2), p, "#"); gsub(/\./, "_", p[1])
                   $0 = ">" p[1] "_hap" p[2] "_" p[3] (p[4] == "" ? "" : "_ps" p[4]); out = dir "/" p[3] ".fa" }}
            {{ print; print > out }}' > {output.fa}
        {T[samtools]} faidx {output.fa}
        printf 'chromosome\tpieces\thap1_bp\thap2_bp\n' > {output.summary}
        for f in $(ls {output.by_chrom}/*.fa | sort -V); do
            {T[samtools]} faidx "$f"
            awk -v OFS='\t' -v c="$(basename "$f" .fa)" '
                {{ match($1, /_hap[0-9]+_/); bp[substr($1, RSTART + 4, RLENGTH - 5)] += $2 }}
                END {{ print c, NR, bp[1] + 0, bp[2] + 0 }}' "$f.fai" >> {output.summary}
        done
        """


# ---- optional: benchmark ------------------------------------------------------------------------

if config.get("benchmark"):
    include: "rules/benchmark.smk"
else:
    rule benchmark:
        shell: "echo 'TARGETS=benchmark needs a benchmark section in the config (see config.template.yaml)' >&2; exit 1"
