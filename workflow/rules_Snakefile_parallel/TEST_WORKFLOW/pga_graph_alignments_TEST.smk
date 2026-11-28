# --------- PGA workflow with raw reads --------- #

# At the top of pga.smk
import pandas as pd


# ---------- Input format detection ---------- #
# Determine per-sample whether the input is BAM or FASTQ based on file extension.
def _is_bam(sample_id):
    path = config["INPUT_READS"][sample_id]
    return path.endswith(".bam")

def _get_input_reads(wildcards):
    return config["INPUT_READS"][wildcards.sample_id]

def _get_fastq_for_sample(wildcards):
    """Return FASTQ path: original file for FASTQ samples, converted file for BAM samples."""
    if _is_bam(wildcards.sample_id):
        return "results/reads/{}.fastq".format(wildcards.sample_id)
    return config["INPUT_READS"][wildcards.sample_id]

_bam_samples = [s for s in config["SAMPLE_IDS"] if _is_bam(s)]

# Step 1: BAM -> FASTQ (only needed for BAM inputs)
if _bam_samples:
    rule convert_bam_to_fastq:
        """Convert BAM input to FASTQ."""
        output:
            fastq="results/reads/{sample_id}.fastq"
        input:
            reads=_get_input_reads
        wildcard_constraints:
            sample_id="|".join(_bam_samples)
        benchmark: "benchmarks/{sample_id}/convert_bam_to_fastq.benchmark.txt"
        log: "logs/{sample_id}/convert_bam_to_fastq.log"
        threads: 4
        resources:
            cores=4,
            mem_mb=10000,
            disk_mb=10000,
            slurm_partition="medium"
        shell:
            """
            samtools fastq -@ {threads} {input.reads} > {output.fastq} 2> {log}
            """

# Step 2: FASTQ -> FASTA (for all samples; BAM samples use the FASTQ from step 1)
rule convert_fq_to_fasta:
    """Convert FASTQ (plain or gzipped) to FASTA for downstream assembly."""
    output:
        fasta="results/reads/{sample_id}.fasta"
    input:
        reads=_get_fastq_for_sample
    benchmark: "benchmarks/{sample_id}/convert_fq_to_fasta.benchmark.txt"
    log: "logs/{sample_id}/convert_fq_to_fasta.log"
    resources:
        mem_mb=10000,
        disk_mb=10000,
        slurm_partition="medium"
    shell:
        """
        # Handle both plain and gzipped FASTQ
        if [[ "{input.reads}" == *.gz ]]; then
            zcat {input.reads}
        else
            cat {input.reads}
        fi | awk '{{if(NR%4==1) {{printf(">%s\\n",substr($0,2));}} else if(NR%4==2) print;}}' > {output.fasta} 2> {log}
        """

rule index_fasta_reads:
    output:
        fai="results/reads/{sample_id}.fasta.fai"
    input:
        fasta="results/reads/{sample_id}.fasta"
    benchmark: "benchmarks/{sample_id}/index_fasta_reads.benchmark.txt"
    log: "logs/{sample_id}/index_fasta_reads.log"
    resources:
        mem_mb=10000,
        disk_mb=10000,
        slurm_partition="medium"
    shell:
        """
        # Use a temporary directory on the compute node for faster I/O
        TMP_DIR=$(mktemp -d -p {config[TMPDIR]})
        LOCAL_FASTA=$TMP_DIR/$(basename {input.fasta})

        echo "Copying {input.fasta} to $LOCAL_FASTA for indexing..." > {log}
        # Copy input to fast local storage
        cp {input.fasta} $LOCAL_FASTA 2>> {log}

        echo "Running samtools faidx..." >> {log}
        # Run indexing on the local copy
        samtools faidx $LOCAL_FASTA 2>> {log}

        echo "Moving index to final location..." >> {log}
        # Move the index to the final destination
        mv $LOCAL_FASTA.fai {output.fai} 2>> {log}

        echo "Cleaning up..." >> {log}
        # Clean up the local copy
        rm -r $TMP_DIR 2>> {log}
        """

rule count_kmers:
    output:
        kff="results/reads/{sample_id}.kff"
    input:
        fasta="results/reads/{sample_id}.fasta"
    benchmark: "benchmarks/{sample_id}/count_kmers.benchmark.txt"
    threads: 32
    resources:
        mem_mb=125000,  # max_rss = 104393.51 MB (≈ 102 GB) + 20% buffer = 125000 MB
        disk_mb=125000,
        cores=32,
        runtime=30,
        slurm_partition="short"
    shell:
        """
        # Count kmers from sequencing reads
        mkdir -p results/reads/tmp_{wildcards.sample_id} 
        kmc -k29 -m128 -okff -t{threads} -fa {input.fasta} results/reads/{wildcards.sample_id} results/reads/tmp_{wildcards.sample_id}
        """

rule haplotype_sample_graph:
    output:
        sampled_gbz = "results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz"
    input:
        kff = "results/reads/{sample_id}.kff",
        graph_gbz = config["graph_base"] + ".gbz",
        graph_hapl = config["graph_base"] + ".hapl"
    params:
        k = config["HAPLOTYPE_SAMPLING"]["num_haps"],
        diploid_sampling = "--diploid-sampling" if config["HAPLOTYPE_SAMPLING"]["diploid_sampling"] else ""
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/haplotype_sample_graph.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/haplotype_sample_graph.log"
    threads: 8
    resources:
        mem_mb=90000,
        disk_mb=90000,
        cores=8,
        runtime=45,
        slurm_partition="short"
    shell:
        """
        vg haplotypes -v 2 -t {threads} --include-reference {params.diploid_sampling} --num-haplotypes {params.k} \
            -i {input.graph_hapl} -k {input.kff} -g {output.sampled_gbz} {input.graph_gbz} > {log} 2>&1
        """

rule vg_convert_graph:
    output:
        sampled_pg_vg="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg"
    input:
        sampled_gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/vg_convert_graph.benchmark.txt"
    threads: 2
    resources:
        mem_mb=35000,
        disk_mb=35000,
        cores=2,
        slurm_partition="medium"
    shell:
        """
        vg convert -t {threads} {input.sampled_gbz} -p > {output.sampled_pg_vg}
        """

rule compute_snarls:
    output:
        snarls="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.snarls"
    input:
        sampled_gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/compute_snarls.benchmark.txt"
    threads: 32
    resources:
        mem_mb=200000,
        disk_mb=105000,
        cores=32,
        runtime=30,
        slurm_partition="short"
    shell:
        """
        vg snarls -t {threads} -T {input.sampled_gbz} > {output.snarls}
        """

rule generate_sampled_graph_indexes:
    output:
        distance_index="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.dist",
        minimizer_index="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.withzip.min",
        zipcodes="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.zipcodes"
    input:
        sampled_gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/generate_sampled_graph_indexes.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/generate_sampled_graph_indexes.log"
    threads: 16
    resources:
        mem_mb=120000,
        disk_mb=120000,
        cores=16,
        runtime=360,
        slurm_partition="medium"
    shell:
        """
        vg autoindex -G {input.sampled_gbz} -t {threads} -p results_hs/graph/{wildcards.sample_id}/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-sampled -w lr-giraffe > {log} 2>&1
        """

rule align_reads_with_vg_giraffe:
    output:
        alignment="results_hs/alignment/hs-{k}{ds}/{sample_id}/{sample_id}.gaf.zst"
    input:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/process_out.awk",
        sampled_gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz",
        distance_index="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.dist",
        minimizer_index="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.withzip.min",
        zipcodes="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.zipcodes",
        reads=_get_fastq_for_sample
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/align_reads_with_vg_giraffe.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/align_reads_with_vg_giraffe.log"
    threads: 64
    resources:
        mem_mb=150000,
        disk_mb=150000,
        cores=64,
        runtime=480,
        slurm_partition="medium"
    shell:
        """
        vg giraffe -t {threads} --parameter-preset r10 -f {input.reads} -Z {input.sampled_gbz} -d {input.distance_index} -m {input.minimizer_index} -z {input.zipcodes} --output-format gaf 2> {log} | {input.script} | zstd > {output.alignment}
        """

# rule surject_unfiltered_gam_to_chm13:
#     output:
#         surjected_chm13_bam="results_hs/alignment/hs-{k}{ds}/{sample_id}/{sample_id}.surjected_to_chm13.sorted.bam"
#     input:
#         alignment="results_hs/alignment/hs-{k}{ds}/{sample_id}/{sample_id}.gaf.zst",
#         chm13_reference=config["chm13_ref"],
#         sampled_gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz"
#     log: "logs/{sample_id}/hs-{k}{ds}/surject_unfiltered_gam_to_chm13.log"
#     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/surject_unfiltered_gam_to_chm13.benchmark.txt"
#     threads: 64
#     resources:
#         mem_mb=100000,
#         cores=64,
#         slurm_partition="long",
#         tmpdir=config["TMPDIR"]
#     shell:
#         """
#         zstdcat {input.alignment} | vg surject -t {threads} -x {input.sampled_gbz} -G - -b -n CHM13 2> {log} | \
#             samtools sort -@ {threads} -T {resources.tmpdir}/{wildcards.sample_id}_unfiltered -o {resources.tmpdir}/{wildcards.sample_id}.unfiltered.surjected_to_chm13.sorted.bam - && \
#             samtools index -@ {threads} {resources.tmpdir}/{wildcards.sample_id}.unfiltered.surjected_to_chm13.sorted.bam && \
#             mv {resources.tmpdir}/{wildcards.sample_id}.unfiltered.surjected_to_chm13.sorted.bam {output.surjected_chm13_bam} && \
#             mv {resources.tmpdir}/{wildcards.sample_id}.unfiltered.surjected_to_chm13.sorted.bam.bai {output.surjected_chm13_bam}.bai 2>> {log}
#         """


rule parse_gaf:
    output:
        file="results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.gaf"
    input:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/parse_gaf.py",
        gaf="results_hs/alignment/hs-{k}{ds}/{sample_id}/{sample_id}.gaf.zst"
    log: "logs/{sample_id}/hs-{k}{ds}/parse_gaf.log"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/parse_gaf.benchmark.txt"
    resources:
        mem_mb=1000,
        disk_mb=1000,
        runtime=120,
        slurm_partition="medium"
    shell:
        """
        python3 {input.script} {input.gaf} > {output.file} 2> {log}
        """

# rule surject_filtered_gam_to_chm13:
#     output:
#         surjected_chm13_bam="results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.surjected_to_chm13.sorted.bam"
#     input:
#         processed_gaf="results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.gaf",
#         chm13_reference=config["chm13_ref"],
#         sampled_gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz"
#     log: "logs/{sample_id}/hs-{k}{ds}/surject_filtered_gam_to_chm13.log"
#     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/surject_filtered_gam_to_chm13.benchmark.txt"
#     threads: 64
#     resources:
#         mem_mb=100000,
#         cores=64,
#         slurm_partition="long",
#         tmpdir=config["TMPDIR"]
#     shell:
#         """
#         vg surject -t {threads} -x {input.sampled_gbz} -G {input.processed_gaf} -b -n CHM13 2> {log} | \
#             samtools sort -@ {threads} -T {resources.tmpdir}/{wildcards.sample_id}_filtered -o {resources.tmpdir}/{wildcards.sample_id}.filtered.surjected_to_chm13.sorted.bam - && \
#             samtools index -@ {threads} {resources.tmpdir}/{wildcards.sample_id}.filtered.surjected_to_chm13.sorted.bam && \
#             mv {resources.tmpdir}/{wildcards.sample_id}.filtered.surjected_to_chm13.sorted.bam {output.surjected_chm13_bam} && \
#             mv {resources.tmpdir}/{wildcards.sample_id}.filtered.surjected_to_chm13.sorted.bam.bai {output.surjected_chm13_bam}.bai 2>> {log}
#         """


rule extract_top_level_chains:
    output:
        chains="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.chains"
    input:
        gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz",
        distance_index="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.dist"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/extract_top_level_chains.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/extract_top_level_chains.log"
    resources:
        mem_mb=13000,
        runtime=5,
        slurm_partition="short"
    shell:
        """
        vg chains -p -o {output.chains} {input.gbz} {input.distance_index} > {log} 2>&1
        """

rule generate_gbz_db:
    output:
        gbz_db="results_hs/graph/{sample_id}/gbz_db/{sample_id}-{k}{ds}-sampled.gbz.db"
    input:
        gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz",
        chains="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.chains"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/generate_gbz_db.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/generate_gbz_db.log"
    resources:
        mem_mb=50000,
        runtime=60,
        slurm_partition="medium"
    shell:
        """
        gbz2db --chains {input.chains} --output {output.gbz_db} {input.gbz} 2> {log}
        """

rule generate_gaf_db:
    output:
        gbwt="results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gbwt",
        gaf="results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gaf.gz",
        gaf_db="results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gaf.db"
    input:
        combined_gaf="results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.gaf"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/generate_gaf_db.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/generate_gaf_db.log"
    threads: 2
    resources:
        mem_mb=210000,
        cores=2,
        runtime=300,
        slurm_partition="medium"
    shell:
        """
        set -e -o pipefail
        echo "Sorting GAF and creating GBWT index..."
        vg gamsort --progress --threads {threads} --gbwt-output {output.gbwt} --gaf-input {input.combined_gaf} | bgzip --threads 16 > {output.gaf}
        
        echo "Creating GAF database..."
        gaf2db -o {output.gaf_db} -g {output.gbwt} --block-size 10 {output.gaf}
        """
            

