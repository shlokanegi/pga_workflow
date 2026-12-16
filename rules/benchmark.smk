# Each call's VCF against a truth set, inside the truth set's benchmark regions: small variants (below 50 bp) with
# Aardvark, structural variants with truvari bench and refine. Run with TARGETS=benchmark, for a sample that has a
# truth set (we use HG002 with GIAB's v5.0q on CHM13v2.0). Included by the Snakefile when the config has a
# benchmark section.

TRUTH_SAMPLE = need("benchmark", "truth_sample")
REF_GIVEN = need("benchmark", "reference_fasta")
REF_FA = "results/reference/" + re.sub(r"\.gz$", "", os.path.basename(REF_GIVEN))
TRUTH = {kind: {"vcf": need("benchmark", kind, "vcf"), "bed": need("benchmark", kind, "bed")} for kind in ("small", "sv")}
BDIR = CDIR + "/benchmark"


def called_contigs(wildcards):
    """The chromosomes of a call on some paths (CHM13#0#chr20 -> chr20), comma-separated; empty for every path."""
    return ",".join(p.split("#")[-1] for p in CALLS[wildcards.call]["paths"])


# The truth regions, cut to the called chromosomes when a call has paths: <bed> -> <out>.
CUT_REGIONS = ("if [ -n \"{params.contigs}\" ]; then awk -v c={params.contigs} "
               "'BEGIN {{ n = split(c, a, \",\"); for (i = 1; i <= n; i++) keep[a[i]] = 1 }} $1 in keep' "
               "{input.regions} > {params.regions}; else cp {input.regions} {params.regions}; fi")

BENCH_RECORDS = {f"{BDIR.format(call=call)}/settings.json":
                     dict(reference_fasta=REF_GIVEN, truth_sample=TRUTH_SAMPLE, **TRUTH) for call in CALLS}
check_records(BENCH_RECORDS)
RECORDS.update(BENCH_RECORDS)

localrules: benchmark_table


rule benchmark:
    """Target: every call's benchmark, and all of them in one table in the alignments folder, benchmark.tsv,
    rewritten at each run for the calls in the config."""
    input: [f"{BDIR.format(call=call)}/benchmark.tsv" for call in CALLS]
    shell: "awk 'FNR > 1 || NR == 1' {input} > {MDIR}/benchmark.tsv"


rule benchmark_reference:
    """The reference uncompressed, with its index (Aardvark reads it), and a BED of its sequences."""
    output:
        fa = REF_FA,
        fai = REF_FA + ".fai",
        genome = REF_FA + ".genome.bed",
    input: REF_GIVEN
    log: "results/reference/logs/benchmark_reference.log"
    threads: THREADS["benchmark_reference"]
    resources: **SLURM["benchmark_reference"]
    shell:
        r"""
        {HOST} > {log}
        zcat -f {input} > {output.fa}
        {T[samtools]} faidx {output.fa} >> {log} 2>&1
        awk -v OFS='\t' '{{ print $1, 0, $2 }}' {output.fai} > {output.genome}
        """


rule split_calls:
    """The calls with one ALT per record (truvari compares such records), kept to the reference's sequences, with
    the header's contigs from its index; and of those, the records below 50 bp, for the small-variant comparison."""
    output:
        split = BDIR + "/calls.split.vcf.gz",
        small = BDIR + "/calls.small.vcf.gz",
        settings = BDIR + "/settings.json",
    input:
        vcf = CDIR + "/calls.vcf.gz",
        fai = REF_FA + ".fai",
        genome = REF_FA + ".genome.bed",
    params: settings = settings_json
    log: BDIR + "/logs/split_calls.log"
    threads: THREADS["split_calls"]
    resources: **SLURM["split_calls"]
    shell:
        r"""
        set -o pipefail
        {HOST} > {log}
        {T[bcftools]} norm -m -any -Ou {input.vcf} 2>> {log} \
            | {T[bcftools]} view -T {input.genome} -Oz -o {output.split}.tmp.vcf.gz 2>> {log}
        # bcftools reheader cannot read from a pipe.
        {T[bcftools]} reheader --fai {input.fai} -o {output.split} {output.split}.tmp.vcf.gz 2>> {log}
        rm -f {output.split}.tmp.vcf.gz
        {T[tabix]} -f -p vcf {output.split}
        {T[bcftools]} view -i 'abs(strlen(REF)-strlen(ALT))<50' -Oz -o {output.small} {output.split} 2>> {log}
        {T[tabix]} -f -p vcf {output.small}
        {RECORD} {params.settings:q} > {output.settings}
        """


rule aardvark:
    """Small variants against the truth set with Aardvark. Aardvark ignores FILTER, so the calls are cut to PASS
    first."""
    output: BDIR + "/small/summary.tsv"
    input:
        calls = BDIR + "/calls.small.vcf.gz",
        truth = TRUTH["small"]["vcf"],
        regions = TRUTH["small"]["bed"],
        ref = REF_FA,
        fai = REF_FA + ".fai",
    params:
        dir = BDIR + "/small",
        contigs = called_contigs,
        regions = BDIR + "/small/regions.bed",
    log: BDIR + "/logs/aardvark.log"
    threads: THREADS["aardvark"]
    resources: **SLURM["aardvark"]
    shell:
        r"""
        {HOST} > {log}
        rm -rf {params.dir}; mkdir -p {params.dir}
        """ + CUT_REGIONS + r"""
        {T[bcftools]} view -f PASS,. -Oz -o {params.dir}/calls.pass.vcf.gz {input.calls} 2>> {log}
        {T[tabix]} -p vcf {params.dir}/calls.pass.vcf.gz
        {T[aardvark]} compare --reference {input.ref} --truth-vcf {input.truth} \
            --query-vcf {params.dir}/calls.pass.vcf.gz --regions {params.regions} --output-dir {params.dir} \
            --threads {threads} --truth-sample {TRUTH_SAMPLE} --query-sample {SAMPLE} >> {log} 2>&1
        """


rule truvari:
    """Structural variants against the truth set with truvari bench, then truvari refine, which realigns with MAFFT
    and compares again where calls and truth describe the same change differently."""
    output:
        bench = BDIR + "/sv/summary.json",
        refine = BDIR + "/sv/refine.variant_summary.json",
    input:
        calls = BDIR + "/calls.split.vcf.gz",
        truth = TRUTH["sv"]["vcf"],
        regions = TRUTH["sv"]["bed"],
        ref = REF_GIVEN,
    params:
        dir = BDIR + "/sv",
        contigs = called_contigs,
        regions = BDIR + "/sv.regions.bed",
        mafft_dir = os.path.dirname(T["mafft"]),
    log: BDIR + "/logs/truvari.log"
    threads: THREADS["truvari"]
    resources: **SLURM["truvari"]
    shell:
        r"""
        {HOST} > {log}
        if [ -n "{params.mafft_dir}" ]; then export PATH="{params.mafft_dir}:$PATH"; fi
        rm -rf {params.dir}
        """ + CUT_REGIONS + r"""
        {T[truvari]} bench -b {input.truth} -c {input.calls} -f {input.ref} -o {params.dir} \
            --bSample {TRUTH_SAMPLE} --cSample {SAMPLE} --pick ac --passonly --includebed {params.regions} >> {log} 2>&1
        # refine works on the regions bench could not settle; with none, bench's result stands.
        if [ -s {params.dir}/candidate.refine.bed ]; then
            {T[truvari]} refine -f {input.ref} -t {threads} -u -a mafft {params.dir} >> {log} 2>&1
        else
            cp {output.bench} {output.refine}
        fi
        """


rule benchmark_table:
    """One call's results: SNV, INDEL, ALL small, SV raw and SV refined, each with TP, FN, FP, precision, recall
    and F1, after columns that say which results they are."""
    output: BDIR + "/benchmark.tsv"
    input:
        vcf = CDIR + "/calls.vcf.gz",
        small = BDIR + "/small/summary.tsv",
        bench = BDIR + "/sv/summary.json",
        refine = BDIR + "/sv/refine.variant_summary.json",
        script = f"{workflow.basedir}/scripts/benchmark_table.py",
    params:
        sampling = os.path.basename(SDIR),
        mapping = os.path.basename(MDIR),
    shell:
        "python3 {input.script} {input.small} {input.bench} {input.refine} {output} "
        "date=$(date -r {input.vcf} +%F) reads={READS} graph={GRAPH} sampling={params.sampling} "
        "mapping={params.mapping} call={wildcards.call}"
