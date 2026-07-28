# --------- PGA workflow with raw reads --------- #

# rule convert_fq_to_fasta:
#     output:
#         fasta="results/reads/{sample_id}.fasta"
#     input:
#         ont_r10_sequence="/private/groups/migalab/kkyriaki/experiments/data/GIAB_2025/HG002/{sample_id}/{sample_id}.fastq"
#     benchmark:
#         "benchmarks/{sample_id}/convert_fq_to_fasta.benchmark.txt"
#     log:
#         "logs/{sample_id}/convert_fq_to_fasta.log"
#     shell:
#         """
#         # Convert FASTQ to FASTA
#         cat {input.ont_r10_sequence} | awk '{{if(NR%4==1) {{printf(">%s\\n",substr($0,2));}} else if(NR%4==2) print;}}' > {output.fasta}
#         """

rule index_fasta_reads:
    output:
        fai="results/reads/{sample_id}.fasta.fai"
    input:
        fasta="results/reads/{sample_id}.fasta"
    benchmark:
        "benchmarks/{sample_id}/index_fasta_reads.benchmark.txt"
    log:
        "logs/{sample_id}/index_fasta_reads.log"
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
    benchmark:
        "benchmarks/{sample_id}/convert_fq_to_fasta.benchmark.txt"
    log:
        "logs/{sample_id}/convert_fq_to_fasta.log"
    threads: 32
    resources:
        mem_mb=125000,  # max_rss = 104393.51 MB (≈ 102 GB) + 20% buffer = 125000 MB
        runtime=2100,  # Runtime in seconds
        slurm_partition=choose_partition(40)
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
    benchmark:
        "benchmarks/{sample_id}/hs-{k}{ds}/haplotype_sample_graph.benchmark.txt"
    log:
        "logs/{sample_id}/hs-{k}{ds}/haplotype_sample_graph.log"
    threads: 8
    resources:
        mem_mb=90000,
        runtime=2400,
        slurm_partition=choose_partition(40)
    shell:
        """
        {VG_BIN} haplotypes -v 2 -t {threads} --include-reference {params.diploid_sampling} --num-haplotypes {params.k} \
            -i {input.graph_hapl} -k {input.kff} -g {output.sampled_gbz} {input.graph_gbz} > {log} 2>&1
        """

rule vg_convert_graph:
	output:
		sampled_pg_vg="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg"
	input:
		sampled_gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz"
	benchmark:
		"benchmarks/{sample_id}/hs-{k}{ds}/vg_convert_graph.benchmark.txt"
	threads: 2
	resources:
		mem_mb=35000,
		runtime=4800,
		slurm_partition=choose_partition(80)
	shell:
		"""
		{VG_BIN} convert -t {threads} {input.sampled_gbz} -p > {output.sampled_pg_vg}
		"""

rule compute_snarls:
	output:
		snarls="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.snarls"
	input:
		sampled_gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz"
	threads: 32
	shell:
		"""
		{VG_BIN} snarls -t {threads} -T {input.sampled_gbz} > {output.snarls}
		"""

rule generate_sampled_graph_indexes:
	output:
		distance_index="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.dist",
		minimizer_index="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.withzip.min",
		zipcodes="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.zipcodes"
	input:
		sampled_gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz"
	benchmark:
		"benchmarks/{sample_id}/hs-{k}{ds}/generate_sampled_graph_indexes.benchmark.txt"
	log:
		"logs/{sample_id}/hs-{k}{ds}/generate_sampled_graph_indexes.log"
	threads: 8
	resources:
		mem_mb=105000,
		runtime=5400,
		slurm_partition=choose_partition(90)
	shell:
		"""
		{VG_BIN} autoindex -G {input.sampled_gbz} -t {threads} -p results_hs/graph/{wildcards.sample_id}/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-sampled -w lr-giraffe > {log} 2>&1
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
        ont_r10_sequence=get_ont_r10_fastq
    benchmark:
        "benchmarks/{sample_id}/hs-{k}{ds}/align_reads_with_vg_giraffe.benchmark.txt"
    log:
        "logs/{sample_id}/hs-{k}{ds}/align_reads_with_vg_giraffe.log"
    threads: 32
    resources:
        mem_mb=150000,
        runtime=759*60,
        slurm_partition=choose_partition(759)
    shell:
        """
        {VG_BIN} giraffe -t {threads} --parameter-preset r10 -f {input.ont_r10_sequence} -Z {input.sampled_gbz} -d {input.distance_index} -m {input.minimizer_index} -z {input.zipcodes} --output-format gaf 2> {log} | {input.script} | zstd > {output.alignment}
        """

rule parse_gaf:
    output:
        file="results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.gaf"
    input:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/parse_gaf.py",
        gaf="results_hs/alignment/hs-{k}{ds}/{sample_id}/{sample_id}.gaf.zst"
    log:
        "logs/{sample_id}/hs-{k}{ds}/parse_gaf.log"
    shell:
        """
        python3 {input.script} {input.gaf} > {output.file} 2> {log}
        """

if config.get("RUN_GBZ_QUERY", False):
    ### Use GBZ base for DB construction and querying ###
    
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
            runtime=3*60,
            slurm_partition=choose_partition(3)
        shell:
            """
            {VG_BIN} chains -p -o {output.chains} {input.gbz} {input.distance_index} > {log} 2>&1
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
            mem_mb=7000,
            runtime=420,
            slurm_partition=choose_partition(7)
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
            runtime=15000,
            slurm_partition=choose_partition(250)
        shell:
            """
            set -e -o pipefail
            echo "Sorting GAF and creating GBWT index..."
            {VG_BIN} gamsort --progress --threads {threads} --gbwt-output {output.gbwt} --gaf-input {input.combined_gaf} | bgzip --threads 16 > {output.gaf}
            
            echo "Creating GAF database..."
            gaf2db -o {output.gaf_db} -g {output.gbwt} --block-size 10 {output.gaf}
            """

    ## QUERY USING GBZ DB
    rule query_gbz_gaf_db:
        output:
            subgraph_gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.gaf",
            subgraph_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.gfa",
            subgraph_pg_vg="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.pg.vg",
            subgraph_pg_dist="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.pg.dist"
        input:
            gbz_db="results_hs/graph/{sample_id}/gbz_db/{sample_id}-{k}{ds}-sampled.gbz.db",
            gaf_db="results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gaf.db"
        params:
            contig=config['region']['chromosome'],
            interval=config['region']['start'] + ".." + config['region']['end'],
            tmp_prefix=lambda wildcards: config['TMPDIR'] + f"/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-{wildcards.region_id}-query"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/query_gbz_gaf_db.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/query_gbz_gaf_db.log"
        threads: 16
        resources:
            mem_mb=15000,
            disk_mb=15000,
            slurm_partition="short"
        shell:
            """
            set -exo pipefail

            echo "Staging databases to tmpdir..." > {log}
            rsync -av --progress {input.gbz_db} {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-sampled.gbz.db 2>> {log}
            rsync -av --progress {input.gaf_db} {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-alignments-combined.processed.sorted.gaf.db 2>> {log}

            echo "Querying the given interval to get the reads and subgraph..." >> {log}
            query --sample CHM13 --contig {params.contig} --context 0 --snarls --interval {params.interval} \
                --gaf-base {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-alignments-combined.processed.sorted.gaf.db \
                --gaf-output {params.tmp_prefix}.subgraph.gaf {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-sampled.gbz.db > {params.tmp_prefix}.subgraph.gfa 2>> {log}

            echo "Converting GFA to pg.vg..." >> {log}
            {VG_BIN} convert -g {params.tmp_prefix}.subgraph.gfa -p > {params.tmp_prefix}.subgraph.pg.vg 2>> {log}

            echo "Building distance index..." >> {log}
            {VG_BIN} index {params.tmp_prefix}.subgraph.pg.vg --threads {threads} --dist-name {params.tmp_prefix}.subgraph.pg.dist 2>> {log}

            echo "Copying outputs to results directory..." >> {log}
            mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/query
            rsync -av --progress {params.tmp_prefix}.subgraph.gaf {output.subgraph_gaf} 2>> {log}
            rsync -av --progress {params.tmp_prefix}.subgraph.gfa {output.subgraph_gfa} 2>> {log}
            rsync -av --progress {params.tmp_prefix}.subgraph.pg.vg {output.subgraph_pg_vg} 2>> {log}
            rsync -av --progress {params.tmp_prefix}.subgraph.pg.dist {output.subgraph_pg_dist} 2>> {log}

            echo "Cleaning up tmpdir..." >> {log}
            rm -rf {params.tmp_prefix}.subgraph.* 2>> {log}
            """

    if not config.get("USE_FULL_GRAPH"):

        rule generate_anchors_dictionary_with_subgraph:
            output:
                anchors_dictionary="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.pkl"
            input:
                vg_anchors_config=config["VG_ANCHORS"]["conf"],
                subgraph_pg_dist="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.pg.dist",
                subgraph_pg_vg="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.pg.vg"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/generate_anchors_dictionary_with_subgraph.benchmark.txt"
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/generate_anchors_dictionary_with_subgraph.log"
            resources:
                mem_mb=800,
                slurm_partition="medium"
            shell:
                """
                vg-anchors --config {input.vg_anchors_config} build --graph {input.subgraph_pg_vg} --index {input.subgraph_pg_dist} \
                    --output-prefix results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph > {log} 2>&1
                """

        if not config.get("USE_SHASTA2"):
            
            rule get_anchors_from_gaf_with_subgraph:
                output:
                    anchors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.extended.jsonl",
                    params_log="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/params_run.log",
                    **({} if not config.get("RUN_DEBUGGING") else {"read_processed_tsv": "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.reads_processed.tsv"})
                input:
                    vg_anchors_config=config["VG_ANCHORS"]["conf"],
                    anchors_dictionary="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.pkl",
                    chunked_gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.gaf",
                    subgraph_pg_vg="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.pg.vg",
                    chunked_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/{sample_id}.subregion.fasta"
                params:
                    processes=8
                benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/get_anchors_from_gaf_with_subgraph.benchmark.txt"
                log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/get_anchors_from_gaf_with_subgraph.log"
                resources:
                    mem_mb=80000,
                    slurm_partition="medium"
                shell:
                    """
                    $(which vg-anchors) --config {input.vg_anchors_config} get-anchors \
                        --dictionary {input.anchors_dictionary} \
                        --threads {params.processes} \
                        --graph {input.subgraph_pg_vg} \
                        --alignment {input.chunked_gaf} \
                        --fasta {input.chunked_fasta} \
                        --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph.anchors.json > {log} 2>&1
                   """

        else:
            rule get_anchors_from_gaf_with_subgraph_using_shasta2:
                output:
                    anchors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.extended.jsonl",
                    params_log="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/params_run.log",
                    **({} if not config.get("RUN_DEBUGGING") else {"read_processed_tsv": "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.reads_processed.tsv"})
                input:
                    vg_anchors_config=config["VG_ANCHORS"]["conf"],
                    anchors_dictionary="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.pkl",
                    chunked_gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.gaf",
                    subgraph_pg_vg="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.pg.vg",
                    chunked_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/{sample_id}.subregion.fasta",
                    sampled_pg_vg="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg",
                params:
                    processes=16
                benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/get_anchors_from_gaf_with_subgraph_using_shasta2.benchmark.txt"
                log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/get_anchors_from_gaf_with_subgraph_using_shasta2.log"
                # container: "docker://quay.io/shnegi/pga_vg-anchors-shasta2:latest"    # Base Ubuntu 24.04
                resources:
                    mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=1000),
                    runtime=30*60,
                    slurm_partition=choose_partition(30)
                shell:
                    """
                    echo "Getting anchors from GAF with subgraph using Shasta2..."
                    vg-anchors --config {input.vg_anchors_config} get-anchors \
                        --dictionary {input.anchors_dictionary} \
                        --threads {params.processes} \
                        --graph {input.subgraph_pg_vg} \
                        --alignment {input.chunked_gaf} \
                        --fasta {input.chunked_fasta} \
                        --shasta2 \
                        --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph.anchors.json > {log} 2>&1
                    """

    else:
        rule generate_anchors_dictionary_with_full_graph_and_gbz_query:
            output:
                anchors_dictionary="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.pkl"
            input:
                vg_anchors_config=config["VG_ANCHORS"]["conf"],
                subgraph_pg_dist="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.pg.dist",
                sampled_pg_vg="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg",
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/generate_anchors_dictionary_with_full_graph_and_gbz_query.benchmark.txt"
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/generate_anchors_dictionary_with_full_graph_and_gbz_query.log"
            # resources:
            #     mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=1000),
            #     runtime=100*60,
            #     slurm_partition=choose_partition(100)
            shell:
                """
                echo "Generating anchors dictionary with full graph and GBZ query..."
                vg-anchors --config {input.vg_anchors_config} build --graph {input.sampled_pg_vg} --index {input.subgraph_pg_dist} \
                    --output-prefix results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph > {log} 2>&1
                """

        rule get_anchors_from_gaf_with_full_graph_and_gbz_query:
            output:
                anchors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.extended.jsonl",
                params_log="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/params_run.log",
                **({} if not config.get("RUN_DEBUGGING") else {"read_processed_tsv": "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.reads_processed.tsv"})
            input:
                vg_anchors_config=config["VG_ANCHORS"]["conf"],
                anchors_dictionary="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.pkl",
                chunked_gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.gaf",
                sampled_pg_vg="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg",
                chunked_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/{sample_id}.subregion.fasta"
            params:
                processes=32
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/get_anchors_from_gaf_with_full_graph_and_gbz_query.benchmark.txt"
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/get_anchors_from_gaf_with_full_graph_and_gbz_query.log"
            # resources:
            #     mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=1000),
            #     runtime=100*60,
            #     slurm_partition=choose_partition(100)
            shell:
                """
                echo "Getting anchors from GAF with full graph and GBZ query..."
                $(which vg-anchors) --config {input.vg_anchors_config} get-anchors \
                    --dictionary {input.anchors_dictionary} \
                    --threads {params.processes} \
                    --graph {input.sampled_pg_vg} \
                    --alignment {input.chunked_gaf} \
                    --fasta {input.chunked_fasta} \
                    --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph.anchors.json > {log} 2>&1
                """

else:


    rule sort_index_gaf:
        output:
            sorted_gaf = "results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.sorted.gaf.gz",
            gaf_index = "results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.sorted.gaf.gz.tbi"
        input:
            combined_gaf="results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.gaf"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/sort_index_gaf.benchmark.txt"
        threads: 64
        shell:
            """
            {VG_BIN} gamsort -t {threads} -p -G {input.combined_gaf} | bgzip -c > {output.sorted_gaf}
            tabix -@ {threads} -p gaf {output.sorted_gaf}
            """

    rule vg_chunk:
        output:
            subgraph_vg="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.vg",
            chunked_gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.gaf",
            subgraph_pg_vg="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.pg.vg",
            subgraph_pg_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.pg.gfa"
        input:
            sorted_gaf="results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.sorted.gaf.gz",
            sampled_gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz",
            snarls="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.snarls"
        params:
            region="CHM13#0#" + config['region']['chromosome'] + ":" + config['region']['start'] + "-" + config['region']['end'],
            region_underscore="_0_CHM13#0#" + config['region']['chromosome'] + "_" + config['region']['start'] + "_" + config['region']['end'],
            prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph",
            region_id=config["region_id"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/vg_chunk.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/vg_chunk.log"
        threads: 8
        resources:
            mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=1000),
            runtime=100*60,
            slurm_partition=choose_partition(100)
        shell:
            """
            {VG_BIN} chunk -a {input.sorted_gaf} -F -g -x {input.sampled_gbz} -p {params.region} -S {input.snarls} --trace -t {threads} -b {params.prefix} > {output.subgraph_vg}
            mv {params.prefix}{params.region_underscore}.gaf {output.chunked_gaf}
            {VG_BIN} convert -p {output.subgraph_vg} > {output.subgraph_pg_vg}
            {VG_BIN} convert -f {output.subgraph_pg_vg} > {output.subgraph_pg_gfa}
            """

    rule annotate_gam_gaf_with_refpos:
        output:
            chunked_gaf_uniq="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.uniq.gaf",
            chunked_gam="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.gam",
            annotated_gam="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.refpos.gam",
            annotated_gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.refpos.gaf"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/add_refpos_gam_to_gaf.py",
            sampled_gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz",
            chunked_gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.gaf"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/annotate_gam_gaf_with_refpos.benchmark.txt"
        threads: 16
        shell:
            """
            sort {input.chunked_gaf} | uniq > {output.chunked_gaf_uniq}
            {VG_BIN} convert --gaf-to-gam {output.chunked_gaf_uniq} {input.sampled_gbz} > {output.chunked_gam}
            {VG_BIN} annotate -x {input.sampled_gbz} -a {output.chunked_gam} -p -P -t {threads} > {output.annotated_gam}
            {VG_BIN} view -a {output.annotated_gam} -j | python {input.script} --gaf {output.chunked_gaf_uniq} --output {output.annotated_gaf}
            """

    rule vg_index_dist:
        output:
            subgraph_pg_dist="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.pg.dist"
        input:
            subgraph_pg_vg="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.pg.vg"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/vg_index_dist.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/vg_index_dist.log"
        threads: 16
        shell:
            """
            {VG_BIN} index {input.subgraph_pg_vg} --threads {threads} --dist-name {output.subgraph_pg_dist}
            """

    rule generate_anchors_dictionary:
        output:
            anchors_dictionary="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.pkl"
        input:
            vg_anchors_config=config["VG_ANCHORS"]["conf"],
            subgraph_pg_dist="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.pg.dist",
            sampled_pg_vg="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/generate_anchors_dictionary.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/generate_anchors_dictionary.log"
        # resources:
        #     mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=1000),
        #     runtime=100*60,
        #     slurm_partition=choose_partition(100)
        shell:
            """
            $(which vg-anchors) --config {input.vg_anchors_config} build --graph {input.sampled_pg_vg} --index {input.subgraph_pg_dist} \
                --output-prefix results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph > {log} 2>&1
            """

    rule get_anchors_from_gaf:
        output:
            anchors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.extended.jsonl",
            params_log="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/params_run.log",
            **({} if not config.get("RUN_DEBUGGING") else {"read_processed_tsv": "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.reads_processed.tsv"})
        input:
            vg_anchors_config=config["VG_ANCHORS"]["conf"],
            anchors_dictionary="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.pkl",
            chunked_gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.gaf",
            sampled_pg_vg="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg",
            chunked_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/{sample_id}.subregion.fasta"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/get_anchors_from_gaf.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/get_anchors_from_gaf.log"
        params:
            processes=64
        # resources:
        #     mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=1000),
        #     runtime=100*60,
        #     slurm_partition=choose_partition(100)
        shell:
            """
            $(which vg-anchors) --config {input.vg_anchors_config} get-anchors \
                --dictionary {input.anchors_dictionary} \
                --threads {params.processes} \
                --graph {input.sampled_pg_vg} \
                --alignment {input.chunked_gaf} \
                --fasta {input.chunked_fasta} \
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph.anchors.json > {log} 2>&1
            """


rule chunk_fasta:
    output:
        chunked_fasta = "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/{sample_id}.subregion.fasta"
    input:
        fasta="results/reads/{sample_id}.fasta",
        chunked_gaf=(
            "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.gaf"
            if config.get("RUN_GBZ_QUERY", False)
            else "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.gaf"
        )
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/chunk_fasta.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/chunk_fasta.log"
    container: "docker://pegi3s/seqkit:latest"
    resources:
        mem_mb=7000,
        runtime=100*60,
        slurm_partition=choose_partition(100)
    shell:
        """
        set -x
        seqkit faidx --region-file <(cut -f1 {input.chunked_gaf}) {input.fasta} > {output.chunked_fasta} 2> {log}
        """

# rule align_reads_to_linear_reference:
# 	output:
# 		alignment_bam = "results_hs/alignment_chm13/{sample_id}/{sample_id}_to_CHM13_minimap.bam",
# 		alignment_bam_idx = "results_hs/alignment_chm13/{sample_id}/{sample_id}_to_CHM13_minimap.bam.bai"
# 	input:
# 		fastq="/private/groups/migalab/kkyriaki/experiments/data/GIAB_2025/HG002/{sample_id}/{sample_id}.fastq",
# 		reference=config["chm13_ref"]
# 	params:
# 		mapMode="map-ont",
# 		kmerSize=config["MINIMAP"]["kmerSize"],
# 		minibatchSize=config["MINIMAP"]["minibatchSize"],
# 		mdString=config["MINIMAP"]["mdString"],
# 		eqxString=config["MINIMAP"]["eqxString"]
# 	benchmark: "benchmarks/{sample_id}/align_reads_to_linear_reference.benchmark.txt"
# 	log: "logs/{sample_id}/align_reads_to_linear_reference.log"
# 	container: "docker://mkolmogo/card_minimap2:2.23"
# 	threads: 64
# 	shell:
# 		"""
# 		minimap2 -ax {params.mapMode} {input.reference} {input.fastq} -k {params.kmerSize} -y -K {params.minibatchSize} -t {threads} {params.mdString} {params.eqxString} | samtools sort -@16 - > {output.alignment_bam}
# 		samtools index -@ {threads} {output.alignment_bam}
# 		"""

rule run_shasta_assembly:
	output: "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/ShastaRun/Assembly.fasta"
	input:
		shasta=config["SHASTA"]["bin"],
		shasta_conf=config["SHASTA"]["conf"],
		chunked_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/{sample_id}.subregion.fasta",
		anchors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.extended.jsonl"
	threads: 16
	benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/run_shasta_assembly.benchmark.txt"
	log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/run_shasta_assembly.log"
	priority: -1
	resources:
		mem_mb=50000,
		disk_mb=100000,
        cores=16,
		slurm_partition="medium"
	shell:
		"""
		set -x

		## make a copy of the anchors.json for Shasta
		rsync -av --progress {input.anchors} results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/shasta/anchors.json
		rm -rf results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/shasta/ShastaRun
		
		{input.shasta} --input {input.chunked_fasta} --assemblyDirectory results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/shasta/ShastaRun \
			--config {input.shasta_conf} --threads {threads} --anchors results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/shasta/anchors.json > {log} 2>&1
		"""

# {input.shasta} --input {input.chunked_fasta} --assemblyDirectory results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/shasta/ShastaRun \
# 	--config {input.shasta_conf} --memoryMode filesystem --memoryBacking disk --threads {threads} --anchors results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/shasta/anchors.json > {log} 2>&1

# rule align_assembly_to_reference:
# 	output:
# 		paf="results_hs/hs-{k}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_shasta_to_hg002_minimap_{asm_preset}.paf"
# 	input:
# 		analyzePaf_bin=config["ANALYSEPAF"]["bin"],
# 		hg002_reference=config["HG002v1_1_ref"],
# 		subregion_shasta_assembly="results_hs/hs-{k}/{sample_id}/{region_id}/shasta/ShastaRun/Assembly.fasta"
# 	params:
# 		asm_preset=config["MINIMAP"]["asmPreset"]
# 	benchmark: "benchmarks/{sample_id}/hs-{k}/{region_id}/align_assembly_to_reference_{asm_preset}.benchmark.txt"
# 	log: "logs/{sample_id}/hs-{k}/{region_id}/align_assembly_to_reference_{asm_preset}.log"
# 	container: "docker://mkolmogo/card_minimap2:2.23"
# 	threads: 64
# 	shell:
# 		"""
# 		minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 0M --eqx --cs {input.hg002_reference} {input.subregion_shasta_assembly} > {output.paf}
# 		{input.analyzePaf_bin} \
# 			--input {output.paf} \
# 			--output results_hs/hs-{wildcards.k}/{wildcards.sample_id}/{wildcards.region_id}/assembly_alignment/{wildcards.sample_id}_{wildcards.region_id}_shasta_to_hg002_minimap_{wildcards.asm_preset} \
# 			--pixelsPerMb 5 --minAlignmentQuality 0 --minAlignmentLength 0 > {log} 2>&1
# 		"""

if config.get("RUN_REGIONAL_MODE"):
    rule get_extended_anchor_stats:
        output:
            anchor_reads_info="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/extended_anchor_reads_info.tsv",
            anchor_stats_dir=directory("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/extended_anchor_stats")
        input:
            scripts_dir="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts",
            anchors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.extended.jsonl",
            subregion_shasta_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/ShastaRun/Assembly.fasta",
            chunked_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/{sample_id}.subregion.fasta"
        params:
            region=config['region']['chromosome'] + ":" + config['region']['start'] + "-" + config['region']['end'],
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/get_extended_anchor_stats.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/get_extended_anchor_stats.log"
        resources:
            mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=400),
            runtime=10*60,
            slurm_partition=choose_partition(10)
        shell:
            """
            mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/extended_anchor_stats
            # Since this JSON is confusing to interpret, convert it to a TSV...
            python3 {input.scripts_dir}/preprocess_vganchor_outfiles_extention.py -j {input.anchors}
            # Next, generate anchor stats plots...
            Rscript {input.scripts_dir}/get_extended_anchor_stats.R -d results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id} -o ont_r10_{wildcards.region_id} -r {params.region} > {log} 2>&1
            """

# #------- Generate anchor sequence TSV --------# (Can plug into rule above if needed)
# master_table_tsv=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/extended_anchor_stats/ont_r10_{wildcards.region_id}_anchors_master_table.tsv
# python {input.scripts_dir}/process_anchor_seqs.py -j {input.anchors} -m $master_table_tsv -f {input.chunked_fasta} -o results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/extended_anchor_stats/ont_r10_{wildcards.region_id}        


    rule get_reliable_snarl_stats:
        output:
            reliable_snarl_stats_dir=directory("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/reliable_snarl_stats"),
            snarl_compatibility_fractions="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/reliable_snarl_stats/snarl_compatibility_fractions.tsv"
        input:
            anchors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.extended.jsonl",
            scripts_dir="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts",
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/get_reliable_snarl_stats.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/get_reliable_snarl_stats.log"
        resources:
            mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=100),
            runtime=10*60,
            slurm_partition=choose_partition(10)
        shell:
            """
            #------- Generate reliable snarl stats --------#
            output_dir=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/reliable_snarl_stats
            reliable_snarls_tsv=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph.anchors.json.reliable_snarls.tsv
            snarl_compatibility_json=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph.anchors.json.snarl_compatibility.jsonl
            snarl_coverage_json=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph.anchors.json.snarl_coverage.jsonl
            snarl_allelic_coverage_json=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph.anchors.json.snarl_allelic_coverage.jsonl
            snarl_allelic_coverage_extended_json=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph.anchors.json.snarl_allelic_coverage_extended.jsonl
            snarl_variant_type_json=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph.anchors.json.snarl_variant_type.jsonl
            snarl_positions_tsv=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph.sizes.tsv

            Rscript {input.scripts_dir}/reliable_snarl_stats_test.R $reliable_snarls_tsv $snarl_compatibility_json $snarl_coverage_json $snarl_allelic_coverage_json $snarl_allelic_coverage_extended_json $snarl_variant_type_json $snarl_positions_tsv $output_dir >> {log} 2>&1
            """
    
    rule get_debugging_files:
        output:
            nodes_info_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/debugging/{region_id}_nodes_info.tsv",
            read_traversals_zip="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/debugging/{region_id}_read_traversals.zip",
            snarls_bandage_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/debugging/{region_id}_snarls.bandage.csv"
        input:
            script_dir="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts",
            read_processed_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.reads_processed.tsv",
            snarl_compatibility="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/reliable_snarl_stats/snarl_compatibility_fractions.tsv"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/get_debugging_files.benchmark.txt"
        resources:
            mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=100),
            runtime=15*60,
            slurm_partition=choose_partition(15)
        shell:
            """
            python {input.script_dir}/process_read_processed_for_bandage.py {input.read_processed_tsv} -o {output.nodes_info_tsv}
            # selected columns for bandage and convert to CSV
            cut -f1,2,5,7 {output.nodes_info_tsv} | tr '\\t' ',' > results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/debugging/{wildcards.region_id}_nodes_info.bandage.csv
            
            # read alignments for bandage
            python {input.script_dir}/extract_read_alignments_for_bandage.py {input.read_processed_tsv} {output.nodes_info_tsv} -o {output.read_traversals_zip}

            # reliable/unreliable snarls for bandage
            snarl_dict="results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph.forward_dict.csv"
            python {input.script_dir}/map_snarls_bandage.py $snarl_dict {input.snarl_compatibility} {output.nodes_info_tsv} -o {output.snarls_bandage_csv}
            """
        

rule align_assembly_to_chunked_reference:
	output:
		paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf",
		csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv"
	input:
		analyzePaf_bin=config["ANALYSEPAF"]["bin"],
		hg002_reference_chunked="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/hg002.chunked.fasta" if config.get("RUN_REGIONAL_MODE") else config["HG002v1_1_ref"],
		subregion_shasta_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/ShastaRun/Assembly.fasta"
	params:
		asm_preset=config["MINIMAP"]["asmPreset"]
	benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/align_assembly_to_reference_{asm_preset}.benchmark.txt"
	log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/align_assembly_to_reference_{asm_preset}.log"
	container: "docker://mkolmogo/card_minimap2:2.23"
	threads: 8
	resources:
		mem_mb=1000,
		cores=8,
		slurm_partition="short"
	shell:
		"""
		minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference_chunked} {input.subregion_shasta_assembly} > {output.paf}
		{input.analyzePaf_bin} \
			--input {output.paf} \
			--output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/assembly_alignment/{wildcards.sample_id}_{wildcards.region_id}_ZOOMED_shasta_to_hg002_minimap_{wildcards.asm_preset} \
			--pixelsPerMb 100 --minAlignmentQuality 1 --minAlignmentLength 1 > {log} 2>&1
		"""


rule align_assembly_to_chunked_reference_get_bam_bai:
    output:
        bam="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.bam",
        bai="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.bam.bai"
    input:
        hg002_reference=config["HG002v1_1_ref"],
        subregion_shasta_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/ShastaRun/Assembly.fasta"
    params:
        asm_preset=config["MINIMAP"]["asmPreset"]
    threads: 8
    resources:
        mem_mb=1000,
        cores=8,
        slurm_partition="short"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/align_assembly_to_chunked_reference_get_bam_bai_{asm_preset}.log"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/align_assembly_to_chunked_reference_get_bam_bai_{asm_preset}.benchmark.txt"
    shell:
        """        
        minimap2 -t {threads} -I 20G -ax {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference} {input.subregion_shasta_assembly} | \\
            samtools view -bS - | \\
            samtools sort -@ {threads} -o {output.bam} && \\
            samtools index {output.bam} {output.bai}
        """

if config.get("RUN_REGIONAL_MODE"):
    rule run_displayPafAlignments:
        output:
            csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}_displayPaf.csv"
        input:
            displayPaf_bin=config["DISPLAYPAF"]["bin"],
            hg002_reference_chunked="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/hg002.chunked.fasta",
            subregion_shasta_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/ShastaRun/Assembly.fasta",
            paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"],
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/run_displayPafAlignments_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/run_displayPafAlignments_{asm_preset}.log"
        resources:
            mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=100),
            runtime=10*60,
            slurm_partition=choose_partition(10)
        shell:
            """
            {input.displayPaf_bin} \
                --paf {input.paf} -r {input.hg002_reference_chunked} -a {input.subregion_shasta_assembly} \
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/assembly_alignment/{wildcards.sample_id}_{wildcards.region_id}_ZOOMED_shasta_to_hg002_minimap_{wildcards.asm_preset}_displayPaf \
                --minAlignmentQuality 1 --minAlignmentLength 0 > {log} 2>&1		
            """


if config.get("GENERATE_PSEUDOHAPLOTYPES"):
    rule generate_pga_regional_pseudo_haplotypes:
        output:
            pseudo_hap1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/pseudohaps/{sample_id}_{region_id}_pga_regional.pseudo_hap1.fasta",
            pseudo_hap2_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/pseudohaps/{sample_id}_{region_id}_pga_regional.pseudo_hap2.fasta"
        input:
            pga_assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/ShastaRun/Assembly.fasta"
        params:
            script="/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/assembler/pseudohaps_regional.py",
            output_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/pseudohaps/{sample_id}_{region_id}_pga_regional.pseudo",
        shell:
            """
            asm_dir=$(dirname {input.pga_assembly_fasta})
            gfa="$asm_dir"/Assembly.gfa
            python3 {params.script} -o {params.output_prefix} $gfa
            """

    rule run_accuracy_evaluations_for_pga_regional_assembly:
        output:
            switch_errors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/pseudohaps/{sample_id}_{region_id}_pga_regional_assembly_{asm_preset}_switch_errors.txt",
            alignment_plot="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/pseudohaps/{sample_id}_{region_id}_pga_regional_alignment_{asm_preset}_alignment_plots.png"
        input:
            switch_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/scripts/compute_switch_errors.py",
            alignment_plot_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/scripts/plot_dipgenie_alignment.py",
            paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        shell:
            """
            echo "Calculate switch errors..."
            python3 {input.switch_script} {input.paf} > {output.switch_errors}

            echo "Generate alignment plot..."
            python3 {input.alignment_plot_script} {input.paf} {output.alignment_plot}
            """

    if config.get("RUN_DIPCALL"):
        rule run_dipcall_on_pga_regional_assembly:
            output:
                dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/pga_regional/pga.dip.vcf.gz"
            input:
                reference_path=get_reference_path(),
                dipcall_kit_path="/private/groups/migalab/shnegi/apps/dipcall.kit",
                pseudo_hap1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/pseudohaps/{sample_id}_{region_id}_pga_regional.pseudo_hap1.fasta",
                pseudo_hap2_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/pseudohaps/{sample_id}_{region_id}_pga_regional.pseudo_hap2.fasta"
            params:
                reference=get_reference_name(),
                out_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/pga_regional/pga"
            shell:
                """
                if [[ {params.reference} == "CHM13" ]]; then
                    {input.dipcall_kit_path}/run-dipcall {params.out_prefix} {input.reference_path} {input.pseudo_hap1_fasta} {input.pseudo_hap2_fasta} > {params.out_prefix}.mak
                    make -j{threads} -f {params.out_prefix}.mak
                elif [[ {params.reference} == "GRCh38" ]]; then
                    {input.dipcall_kit_path}/run-dipcall -x {input.dipcall_kit_path}/hs38.PAR.bed {params.out_prefix} {input.reference_path} {input.pseudo_hap1_fasta} {input.pseudo_hap2_fasta} > {params.out_prefix}.mak
                    make -j{threads} -f {params.out_prefix}.mak
                else
                    echo "Reference genome not supported currently"
                    exit 1
                fi

                echo "Filtering dipcall VCF to < 50bp"
                bcftools norm -m -any -Ou {output.dipcall_vcf} | bcftools view -i 'TYPE="snp" || (TYPE="indel" && abs(strlen(REF)-strlen(ALT))<50)' -Oz -o {output.dipcall_vcf}.lt50.vcf.gz
                bcftools index -t {output.dipcall_vcf}.lt50.vcf.gz

                """

    if config.get("RUN_HAPDIFF"):
        rule run_hapdiff_with_pga_regional_assembly:
            output:
                hapdiff_unphased_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff/pga_regional/hapdiff_unphased.vcf.gz"
            input:
                reference_path=get_reference_path(),
                pseudo_hap1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/pseudohaps/{sample_id}_{region_id}_pga_regional.pseudo_hap1.fasta",
                pseudo_hap2_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/pseudohaps/{sample_id}_{region_id}_pga_regional.pseudo_hap2.fasta"
            params:
                hapdiff_output_dir="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff/pga_regional"
            threads: 8
            container: "docker://mkolmogo/hapdiff:0.9"
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/hapdiff/pga_regional/hapdiff_unphased.log"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/hapdiff/pga_regional/hapdiff_unphased.benchmark.txt"
            resources:
                mem_mb=10000,
                cores=8,
                slurm_partition="medium"
            shell:
                """
                hapdiff.py --reference {input.reference_path} --pat {input.pseudo_hap1_fasta} --mat {input.pseudo_hap2_fasta} --out-dir {params.hapdiff_output_dir} -t {threads} > {log} 2>&1
                """


#-------Using shasta alignment coordinates to hg002, chunk hg002 reference for hifiasm-------#
rule chunk_hg002_reference_for_hifiasm_using_shasta_alignment_coordinates:
    output:
        hg002_reference_chunked_for_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.fasta",
        coords_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.coords.tsv"
    input:
        hg002_reference=config["HG002v1_1_ref"],
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/chunk_hg002_reference_for_hifiasm_using_shasta_alignments.py",
        shasta_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv",
    params:
        asm_preset=config["MINIMAP"]["asmPreset"]
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/chunk_hg002_reference_for_hifiasm_using_shasta_alignment_coordinates_{asm_preset}.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/chunk_hg002_reference_for_hifiasm_using_shasta_alignment_coordinates_{asm_preset}.log"
    resources:
        mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=100),
        runtime=10*60,
        slurm_partition=choose_partition(10)
    shell:
        """
        python3 {input.script} {input.shasta_csv} {input.hg002_reference} \
            results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/hifiasm_assembly \
            hg002.chunked.{wildcards.asm_preset} > {log} 2>&1
        """


rule extract_hifiasm_subregion_assembly:
    output:
        hifiasm_subregion_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.subregion.fasta"
    input:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/extract_subregion_contigs.py",
        bam="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_hifiasm_to_hg002_minimap_{asm_preset}.bam",
        bai="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_hifiasm_to_hg002_minimap_{asm_preset}.bam.bai",
        coords_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.coords.tsv",
        hifiasm_fasta="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.fasta"
    params:
        asm_preset=config["MINIMAP"]["asmPreset"]
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/extract_hifiasm_subregion_assembly_{asm_preset}.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/extract_hifiasm_subregion_assembly_{asm_preset}.log"
    resources:
        mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=100),
        runtime=10*60,
        slurm_partition=choose_partition(10)
    shell:
        """
        python3 {input.script} {input.bam} {input.coords_tsv} {input.hifiasm_fasta} {output.hifiasm_subregion_assembly} > {log} 2>&1
        """


rule align_hifiasm_subregion_assembly_to_chunked_hg002_reference:
    output:
        paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_hifiasm_subregion_to_hg002_minimap_{asm_preset}.paf",
        csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_hifiasm_subregion_to_hg002_minimap_{asm_preset}.csv"
    input:
        analyzePaf_bin=config["ANALYSEPAF"]["bin"],
        hg002_reference_chunked_for_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.fasta",
        hifiasm_subregion_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.subregion.fasta"
    params:
        asm_preset=config["MINIMAP"]["asmPreset"]
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/align_hifiasm_subregion_assembly_to_chunked_hg002_reference_{asm_preset}.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/align_hifiasm_subregion_assembly_to_chunked_hg002_reference_{asm_preset}.log"
    threads: 16
    resources:
        mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=100),
        runtime=60*60,
        slurm_partition=choose_partition(60)
    shell:
        """
        minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference_chunked_for_hifiasm} {input.hifiasm_subregion_assembly} > {output.paf}
        {input.analyzePaf_bin} \
            --input {output.paf} \
            --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/hifiasm_assembly/{wildcards.sample_id}_{wildcards.region_id}_hifiasm_subregion_to_hg002_minimap_{wildcards.asm_preset} \
            --pixelsPerMb 1000 --minAlignmentQuality 0 > {log} 2>&1
        """


#------ Align r_utg hifiasm assembly to chunked hg002 reference for hifiasm assembly -------#
rule extract_r_utg_hifiasm_subregion_assembly:
    output:
        r_utg_hifiasm_subregion_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.r_utg.subregion.fasta"
    input:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/extract_subregion_contigs.py",
        bam="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_r_utg_to_hg002_minimap_{asm_preset}.bam",
        bai="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_r_utg_to_hg002_minimap_{asm_preset}.bam.bai",
        coords_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.coords.tsv",
        hifiasm_r_utg_fasta="results_hs/hs-{k}{ds}/{sample_id}/hifiasm/{sample_id}.bp.r_utg.fasta"
    params:
        asm_preset=config["MINIMAP"]["asmPreset"]
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/extract_r_utg_hifiasm_subregion_assembly_{asm_preset}.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/extract_r_utg_hifiasm_subregion_assembly_{asm_preset}.log"
    resources:
        mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=100),
        runtime=10*60,
        slurm_partition=choose_partition(10)
    shell:
        """
        python3 {input.script} {input.bam} {input.coords_tsv} {input.hifiasm_r_utg_fasta} {output.r_utg_hifiasm_subregion_assembly} > {log} 2>&1
        """

rule align_r_utg_hifiasm_subregion_assembly_to_chunked_hg002_reference:
    output:
        paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}.paf",
        csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}.csv"
    input:
        analyzePaf_bin=config["ANALYSEPAF"]["bin"],
        hg002_reference_chunked_for_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.fasta",
        r_utg_hifiasm_subregion_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.r_utg.subregion.fasta"
    params:
        asm_preset=config["MINIMAP"]["asmPreset"]
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/align_r_utg_hifiasm_subregion_assembly_to_chunked_hg002_reference_{asm_preset}.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/align_r_utg_hifiasm_subregion_assembly_to_chunked_hg002_reference_{asm_preset}.log"
    threads: 16
    resources:
        mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=100),
        runtime=60*60,
        slurm_partition=choose_partition(60)
    shell:
        """
        minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference_chunked_for_hifiasm} {input.r_utg_hifiasm_subregion_assembly} > {output.paf}
        {input.analyzePaf_bin} \
            --input {output.paf} \
            --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/hifiasm_assembly/{wildcards.sample_id}_{wildcards.region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{wildcards.asm_preset} \
            --pixelsPerMb 100 --minAlignmentQuality 1 > {log} 2>&1
        """

rule run_displayPafAlignments_for_r_utg_hifiasm_subregion_assembly:
	output:
		filtered_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}.filtered.paf",
		csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_alignment/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}_displayPaf.csv",
	input:
		displayPaf_bin=config["DISPLAYPAF"]["bin"],
		hg002_reference_chunked_for_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.fasta",
		r_utg_hifiasm_subregion_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.r_utg.subregion.fasta",
		paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}.paf",
		csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}.csv",
		py_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/filter_paf_to_csv_alignments.py"
	params:
		asm_preset=config["MINIMAP"]["asmPreset"],
	benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/run_displayPafAlignments_for_r_utg_hifiasm_subregion_assembly_{asm_preset}.benchmark.txt"
	log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/run_displayPafAlignments_for_r_utg_hifiasm_subregion_assembly_{asm_preset}.log"
	resources:
		mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=100),
		runtime=10*60,
		slurm_partition=choose_partition(10)
	shell:
		"""
		# FILTER paf to only include alignments in the CSV
		python {input.py_script} --csv {input.csv} --paf {input.paf} --output {output.filtered_paf}
		
		{input.displayPaf_bin} \
			--paf {output.filtered_paf} -r {input.hg002_reference_chunked_for_hifiasm} -a {input.r_utg_hifiasm_subregion_assembly} \
			--output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/hifiasm_alignment/{wildcards.sample_id}_{wildcards.region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{wildcards.asm_preset}_displayPaf \
			--minAlignmentQuality 1 --minAlignmentLength 0 > {log} 2>&1		
		"""

#------ Align shasta assembly to hifiasm assembly --------#
rule shasta_to_hifiasm_alignment:
	output:
		shasta_to_hifiasm_alignment_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta_to_hifiasm_alignment/{sample_id}_{region_id}_shasta_to_hifiasm_minimap_{asm_preset}.paf",
		shasta_to_hifiasm_alignment_bam="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta_to_hifiasm_alignment/{sample_id}_{region_id}_shasta_to_hifiasm_minimap_{asm_preset}.bam",
		shasta_to_hifiasm_alignment_bai="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta_to_hifiasm_alignment/{sample_id}_{region_id}_shasta_to_hifiasm_minimap_{asm_preset}.bam.bai",
	input:
		analyzePaf_bin=config["ANALYSEPAF"]["bin"],
		# the subregion assembly from the final hifiasm assembly
		# hifiasm_subregion_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.subregion.fasta",
		# the subregion assembly from the r_utg hifiasm assembly
		hifiasm_subregion_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.r_utg.subregion.fasta",
		shasta_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/ShastaRun/Assembly.fasta",
	params:
		asm_preset=config["MINIMAP"]["asmPreset"]
	benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/shasta_to_hifiasm_alignment_{asm_preset}.benchmark.txt"
	log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/shasta_to_hifiasm_alignment_{asm_preset}.log"
	threads: 16
	resources:
		mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=100),
		runtime=60*60,
		slurm_partition=choose_partition(60)
	shell:
		"""
		# Generate index for hifiasm assembly
		samtools faidx {input.hifiasm_subregion_assembly}

		minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs {input.hifiasm_subregion_assembly} {input.shasta_assembly} > {output.shasta_to_hifiasm_alignment_paf}

		minimap2 -t {threads} -I 20G -ax {params.asm_preset} -K 1M --eqx --cs {input.hifiasm_subregion_assembly} {input.shasta_assembly} | \
			samtools view -bS -F 256 - | \
			samtools sort -@ {threads} -o {output.shasta_to_hifiasm_alignment_bam} -
		
		# Index the BAM file
		samtools index {output.shasta_to_hifiasm_alignment_bam} {output.shasta_to_hifiasm_alignment_bai}

		# Generate analysePaf output
		{input.analyzePaf_bin} \
			--input {output.shasta_to_hifiasm_alignment_paf} \
			--output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/hifiasm_to_shasta_alignment/{wildcards.sample_id}_{wildcards.region_id}_hifiasm_to_shasta_minimap_{wildcards.asm_preset} \
			--pixelsPerMb 5000 --minAlignmentQuality 0 > {log} 2>&1
		"""

rule generate_alignment_plot_for_shasta_to_hifiasm_alignment:
	output:
		alignment_plots_pdf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta_to_hifiasm_alignment/{sample_id}_{region_id}_shasta_to_hifiasm_{asm_preset}_alignment_plots.pdf"
	input:
		r_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/generate_alignment_diagonal_plot.R",
		shasta_to_hifiasm_alignment_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta_to_hifiasm_alignment/{sample_id}_{region_id}_shasta_to_hifiasm_minimap_{asm_preset}.paf"
	params:
		asm_preset=config["MINIMAP"]["asmPreset"]
	benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/generate_alignment_plot_for_shasta_to_hifiasm_alignment_{asm_preset}.benchmark.txt"
	log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/generate_alignment_plot_for_shasta_to_hifiasm_alignment_{asm_preset}.log"
	resources:
		mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=100),
		runtime=60*60,
		slurm_partition=choose_partition(60)
	shell:
		"""
		# Create output directory
		mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/shasta_to_hifiasm_alignment
		
		# Generate alignment diagonal plots
		Rscript {input.r_script} \
			{input.shasta_to_hifiasm_alignment_paf} \
			results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/shasta_to_hifiasm_alignment \
			{wildcards.sample_id}_{wildcards.region_id}_shasta_to_hifiasm_{wildcards.asm_preset} > {log} 2>&1
		"""

rule generate_run_summary:
    output:
        pga_log="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/pga_run.log"
    input:
        params_log="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/params_run.log",
        shasta_conf=config["SHASTA"]["conf"],
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/generate_runlog.py"
    params:
        run_mode=config['RUN_MODE'],
        region_id=config['region_id'],
        asm_preset=config['MINIMAP']['asmPreset'],
        read_type=config.get('READ_TYPE'),
        run_gbz_query=config.get('RUN_GBZ_QUERY'),
        use_full_graph=config.get('USE_FULL_GRAPH'),
        run_debugging=config.get('RUN_DEBUGGING')
    shell:
        """
        python3 {input.script} --params-log {input.params_log} --shasta-conf {input.shasta_conf} --output-log {output.pga_log} --run-mode {params.run_mode} --region-id {params.region_id} --asm-preset {params.asm_preset} \
            --read-type {params.read_type} --run-gbz-query {params.run_gbz_query} --use-full-graph {params.use_full_graph} --run-debugging {params.run_debugging}
        """

