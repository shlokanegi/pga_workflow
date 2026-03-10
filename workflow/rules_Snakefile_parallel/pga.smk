# --------- PGA workflow with raw reads --------- #

# At the top of pga.smk
import pandas as pd

wildcard_constraints:
    chunk_id=r"[0-9]+",
    chromosome=r"chr[0-9XYM]+",
    p_k_c=r"p[0-9.]+_k[0-9]+_c[0-9]+"

def get_chain_bounds_for_chunk(wildcards):
    chunk_id = int(wildcards.chunk_id)
    start_node = chunk_df.loc[chunk_id, 'start_node']
    end_node = chunk_df.loc[chunk_id, 'end_node']
    start_orient = chunk_df.loc[chunk_id, 'start_orientation']
    end_orient = chunk_df.loc[chunk_id, 'end_orientation']
    return f"{start_node}{start_orient}:{end_node}{end_orient}"

def get_suffix_for_shastarun(shasta_conf):
    with open(shasta_conf, 'r') as f:
        for line in f:
            if line.startswith('probability = '):
                p = line.split('=')[1].strip()
            elif line.startswith('k = '):
                k = line.split('=')[1].strip()
            elif line.startswith('mode3.minAnchorCoverage ='):
                c = line.split('=')[1].strip()
    return f"p{p}_k{k}_c{c}"

# Load chunk definitions from the TSV
chunk_df = pd.read_csv(config["CHUNK_POINT_FINDING"]["tsv"], sep='\t')
# CHUNKS = list(map(str, chunk_df.index)) # A list of chunk IDs, e.g., ['0', '1', '2', ...]
# Filter out chunks on skipped chromosomes (chrX, chrY)
chunk_df_chromosomes = chunk_df['path_name'].str.split('#').str[2]
CHUNKS = list(map(str, chunk_df.index[~chunk_df_chromosomes.isin(SKIP_CHROMOSOMES)]))

P_K_C = get_suffix_for_shastarun(shasta_conf=config["SHASTA"]["conf"])
CHROMOSOMES = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
SKIP_CHROMOSOMES = ["chrX","chrY"]
CHROMOSOMES_TO_STITCH = [c for c in CHROMOSOMES if c not in SKIP_CHROMOSOMES]
# CHROMOSOMES = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
# CHROMOSOMES = ["chr3", "chr18", "chr20"]
# CHROMOSOMES = ["chr1"]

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
        vg haplotypes -v 2 -t {threads} --include-reference {params.diploid_sampling} --num-haplotypes {params.k} \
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
		vg convert -t {threads} {input.sampled_gbz} -p > {output.sampled_pg_vg}
		"""

rule compute_snarls:
	output:
		snarls="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.snarls"
	input:
		sampled_gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz"
	threads: 32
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
        ont_r10_sequence="/private/groups/migalab/kkyriaki/experiments/data/GIAB_2025/HG002/{sample_id}/{sample_id}.fastq"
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
        vg giraffe -t {threads} --parameter-preset r10 -f {input.ont_r10_sequence} -Z {input.sampled_gbz} -d {input.distance_index} -m {input.minimizer_index} -z {input.zipcodes} --output-format gaf 2> {log} | {input.script} | zstd > {output.alignment}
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
            vg gamsort --progress --threads {threads} --gbwt-output {output.gbwt} --gaf-input {input.combined_gaf} | bgzip --threads 16 > {output.gaf}
            
            echo "Creating GAF database..."
            gaf2db -o {output.gaf_db} -g {output.gbwt} --block-size 10 {output.gaf}
            """
            
    # rule find_chunk_points_for_parallelising_query:
    #     output:
    #         chunk_points_tsv="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.chunk_points.tsv"
    #     input:
    #         snarl_tree_map="/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/snarl_tree_builder_cpp/snarl_tree_map.json",
    #         pg_vg="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg",
    #         index="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.dist"
    #     params:
    #         chunk_point_finding=config["CHUNK_POINT_FINDING"]["bin"],
    #         target_leaf_snarls=config["CHUNK_POINT_FINDING"]["target_leaf_snarls"]
    #     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/find_chunk_points_for_parallelising_query.benchmark.txt"
    #     log: "logs/{sample_id}/hs-{k}{ds}/find_chunk_points_for_parallelising_query.log"
    #     threads: 64
    #     resources:
    #         mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=500),
    #         runtime=30*60,
    #         slurm_partition=choose_partition(30)
    #     shell:
    #         """
    #         {params.chunk_point_finding} -j {input.snarl_tree_map} -g {input.pg_vg} -i {input.index} \
    #         -c {output.chunk_points_tsv} -n {threads} -t {params.target_leaf_snarls} > {log} 2>&1
    #         """
    
    ## QUERY USING GBZ DB
    # rule query_gbz_gaf_db:
    #     output:
    #         subgraph_gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.gaf",
    #         subgraph_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.gfa",
    #         subgraph_pg_vg="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.pg.vg",
    #         subgraph_pg_dist="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.pg.dist"
    #     input:
    #         gbz_db="results_hs/graph/{sample_id}/gbz_db/{sample_id}-{k}{ds}-sampled.gbz.db",
    #         gaf_db="results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gaf.db"
    #     params:
    #         contig=config['region']['chromosome'],
    #         interval=config['region']['start'] + ".." + config['region']['end'],
    #     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/query_gbz_gaf_db.benchmark.txt"
    #     log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/query_gbz_gaf_db.log"
    #     threads: 16
    #     resources:
    #         mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=500),
    #         runtime=300*60,
    #         slurm_partition=choose_partition(300)
    #     shadow: "copy-minimal"
    #     run:
    #         import subprocess
    #         # query the given interval to get the reads and subgraph
    #         query_cmd = (
    #             f"query --sample CHM13 --contig {params.contig} --context 0 --snarls --interval {params.interval} "
    #             f"--gaf-base {input.gaf_db} --gaf-output {output.subgraph_gaf} {input.gbz_db} > {output.subgraph_gfa} 2>> {log}"
    #         )
    #         subprocess.run(query_cmd, shell=True, check=True)
            
    #         # Redirecting stderr to the log file for better debugging.
    #         subprocess.run(f"vg convert -g {output.subgraph_gfa} -p > {output.subgraph_pg_vg} 2>> {log}", shell=True, check=True)        
    #         subprocess.run(f"vg index {output.subgraph_pg_vg} --threads {threads} --dist-name {output.subgraph_pg_dist} 2>> {log}", shell=True, check=True)

    rule stage_reads_fasta:
        output:
            flag_for_done="results/reads/{sample_id}/done-staging.txt"
        input:
            fasta="results/reads/{sample_id}.fasta",
            fai="results/reads/{sample_id}.fasta.fai"
        benchmark: "benchmarks/{sample_id}/stage_reads_fasta.benchmark.txt"
        log: "logs/{sample_id}/stage_reads_fasta.log"
        resources:
            mem_mb=2000,  # Increased from 10M - rsync needs reasonable memory
            disk_mb=5000,
            slurm_partition="long"
        shell:
            """
            set -x

            echo "Staging FASTA and index to scratch..." > {log}
            rsync -av --progress {input.fasta} {config[TMPDIR]}/{wildcards.sample_id}.fasta 2>> {log}
            rsync -av --progress {input.fai} {config[TMPDIR]}/{wildcards.sample_id}.fasta.fai 2>> {log}

            if [ $? -eq 0 ]; then
                touch {output.flag_for_done}
            else
                echo "Error in query_gbz_gaf_db_using_between" >> {log}
                exit 1
            fi
            """

    rule stage_shared_dbs:
        output:
            flag_for_done="results_hs/hs-{k}{ds}/{sample_id}/query/done-staging.txt"
        input:
            gbz_db="results_hs/graph/{sample_id}/gbz_db/{sample_id}-{k}{ds}-sampled.gbz.db",
            gaf_db="results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gaf.db"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/stage_shared_dbs.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/stage_shared_dbs.log"
        resources:
            mem_mb=2000,  # Increased from 10M - rsync needs reasonable memory
            disk_mb=5000,
            slurm_partition="long"
        shell:
            """
            set -x

            echo "Staging GBZ database..." > {log}
            rsync -av --progress {input.gbz_db} {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-sampled.gbz.db 2>> {log}

            echo "Staging GAF database..." >> {log}
            rsync -av --progress {input.gaf_db} {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-alignments-combined.processed.sorted.gaf.db 2>> {log}

            touch {output.flag_for_done}
            """
    
    rule query_gbz_gaf_db_using_between:
        output:
            subgraph_gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.gaf",
            subgraph_pg_vg="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.pg.vg",
            subgraph_pg_dist="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.pg.dist",
            flag_for_query_done="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/done-query.txt"
        input:
            flag_for_done="results_hs/hs-{k}{ds}/{sample_id}/query/done-staging.txt"
        params:
            chain_bounds=get_chain_bounds_for_chunk,
            db_prefix=lambda wildcards: config['TMPDIR'] + f"/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}",
            chunk_files_prefix=lambda wildcards: config['TMPDIR'] + f"/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-{wildcards.region_id}-{wildcards.chunk_id}-query"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/query_gbz_gaf_db_using_between.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/query_gbz_gaf_db_using_between.log"
        threads: 1
        priority: 10
        resources:
            mem_mb=15000,
            query_slots=1,
            disk_mb=15000,
            slurm_partition="short"
        shell:
            """
            set -exo pipefail

            echo "Querying the given interval to get the reads and subgraph..." > {log}

            if [ -f {params.chunk_files_prefix}.subgraph.gaf ] && [ -f {params.chunk_files_prefix}.subgraph.pg.vg ] && [ -f {params.chunk_files_prefix}.subgraph.pg.dist ]; then
                echo "Subgraph files already exist, skipping query..." >> {log}
                rsync -av --progress {params.chunk_files_prefix}.subgraph.gaf {output.subgraph_gaf} 2>> {log}
                rsync -av --progress {params.chunk_files_prefix}.subgraph.pg.vg {output.subgraph_pg_vg} 2>> {log}
                rsync -av --progress {params.chunk_files_prefix}.subgraph.pg.dist {output.subgraph_pg_dist} 2>> {log}
                touch {output.flag_for_query_done}
                exit 0
            fi

            query --context 0 --snarls --between {params.chain_bounds} \
                --gaf-base {params.db_prefix}-alignments-combined.processed.sorted.gaf.db \
                --gaf-output {params.chunk_files_prefix}.subgraph.gaf {params.db_prefix}-sampled.gbz.db > {params.chunk_files_prefix}.subgraph.gfa 2>> {log}
            
            vg convert -g {params.chunk_files_prefix}.subgraph.gfa -p > {params.chunk_files_prefix}.subgraph.pg.vg 2>> {log}
            rm -rf {params.chunk_files_prefix}.subgraph.gfa
            
            vg index {params.chunk_files_prefix}.subgraph.pg.vg --threads {threads} --dist-name {params.chunk_files_prefix}.subgraph.pg.dist 2>> {log}

            echo "Copying outputs to results directory..." >> {log}
            mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/query
            rsync -av --progress {params.chunk_files_prefix}.subgraph.gaf {output.subgraph_gaf} 2>> {log}
            rsync -av --progress {params.chunk_files_prefix}.subgraph.pg.vg {output.subgraph_pg_vg} 2>> {log}
            rsync -av --progress {params.chunk_files_prefix}.subgraph.pg.dist {output.subgraph_pg_dist} 2>> {log}

            touch {output.flag_for_query_done}
            """

    # rule collect_query_results:
    #     output:
    #         subgraph_gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.gaf",
    #         subgraph_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.gfa",
    #         subgraph_pg_vg="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.pg.vg",
    #         subgraph_pg_dist="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.pg.dist"
    #     input:
    #         flag_for_done="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/done-{chunk_id}.txt"
    #     log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/collect_query_results.log"
    #     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/collect_query_results.benchmark.txt"
    #     group: "query"
    #     resources:
    #         mem_mb=50,
    #         # disk_mb=1000,
    #         slurm_partition="long"
    #     params:
    #         chunk_files_prefix=lambda wildcards: config['TMPDIR'] + f"/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-{wildcards.region_id}-{wildcards.chunk_id}"
    #     shell:
    #         """
    #         set -x

    #         # Simple, fast copy operations
    #         rsync -av --progress {params.chunk_files_prefix}.subgraph.gaf {output.subgraph_gaf} 2>> {log}
    #         rsync -av --progress {params.chunk_files_prefix}.subgraph.gfa {output.subgraph_gfa} 2>> {log}
    #         rsync -av --progress {params.chunk_files_prefix}.subgraph.pg.vg {output.subgraph_pg_vg} 2>> {log}
    #         rsync -av --progress {params.chunk_files_prefix}.subgraph.pg.dist {output.subgraph_pg_dist} 2>> {log}

    #         rm -rf {params.chunk_files_prefix}*
    #         """


    if not config.get("USE_FULL_GRAPH"):

        # rule generate_anchors_dictionary_with_subgraph:
        #     output:
        #         anchors_dictionary="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.pkl"
        #     input:
        #         vg_anchors_config=config["VG_ANCHORS"]["conf"],
        #         subgraph_pg_dist="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.pg.dist",
        #         subgraph_pg_vg="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.pg.vg"
        #     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/generate_anchors_dictionary_with_subgraph.benchmark.txt"
        #     log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/generate_anchors_dictionary_with_subgraph.log"
        #     group: "query"
        #     resources:
        #         mem_mb=1000,
        #         disk_mb=1000,
        #         slurm_partition="medium"
        #     shell:
        #         """
        #         vg-anchors --config {input.vg_anchors_config} build --graph {input.subgraph_pg_vg} --index {input.subgraph_pg_dist} \
        #             --output-prefix results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/anchors/subgraph > {log} 2>&1
        #         """

        rule anchor_generation_with_subgraph:
            output:
                anchors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl",
                reliable="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.reliable_snarls.tsv",
                # reads_processed_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.reads_processed.tsv",
                chunked_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/{sample_id}.subregion.fasta"
            input:
                vg_anchors_config=config["VG_ANCHORS"]["conf"],
                flag_for_staging="results/reads/{sample_id}/done-staging.txt",
                subgraph_gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.gaf",
                subgraph_pg_vg="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.pg.vg",
                subgraph_pg_dist="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.pg.dist"
            threads: 5
            params:
                output_all_files=config['RUN_DEBUGGING'],
                processes=8,
                chunk_files_prefix=lambda wildcards: config['TMPDIR'] + f"/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-{wildcards.region_id}-{wildcards.chunk_id}-query",
                anchors_files_prefix=lambda wildcards: config['TMPDIR'] + f"/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-{wildcards.region_id}-{wildcards.chunk_id}-anchors-subgraph"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/anchor_generation_with_subgraph.benchmark.txt"
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/anchor_generation_with_subgraph.log"
            resources:
                mem_mb=20000,
                disk_mb=20000,
                slurm_partition="medium"
            shell:
                """
                set -exo pipefail

                # Set LD_LIBRARY_PATH to use the correct libhandlegraph.so that has all required symbols
                export LD_LIBRARY_PATH=/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/libbdsg/build/lib.linux-x86_64-cpython-310:$LD_LIBRARY_PATH

                export VG_ANCHORS_DEBUG=1
                export VG_ANCHORS_DEBUG_PORT=5681
                if [ "{params.output_all_files}" = "True" ]; then
                    export OUTPUT_ALL_FILES="yes"
                else
                    export OUTPUT_ALL_FILES=""
                fi

                echo "Chunking subregion fasta in tmpdir..." > {log}
                rsync -av --progress {input.subgraph_gaf} {params.chunk_files_prefix}.subgraph.gaf 2>> {log}
                rsync -av --progress {input.subgraph_pg_vg} {params.chunk_files_prefix}.subgraph.pg.vg 2>> {log}
                rsync -av --progress {input.subgraph_pg_dist} {params.chunk_files_prefix}.subgraph.pg.dist 2>> {log}

                echo "Chunking subregion fasta in tmpdir..." >> {log}
                seqkit faidx --region-file <(cut -f1 {params.chunk_files_prefix}.subgraph.gaf) {config[TMPDIR]}/{wildcards.sample_id}.fasta > {params.chunk_files_prefix}.subregion.fasta 2>> {log}

                echo "generation anchor dictionary with subgraph..." >> {log}
                vg-anchors --config {input.vg_anchors_config} build --graph {params.chunk_files_prefix}.subgraph.pg.vg --index {params.chunk_files_prefix}.subgraph.pg.dist \
                    --output-prefix {params.anchors_files_prefix} >> {log} 2>&1

                chunk_id_dir="results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}"
                
                if [ -f {params.anchors_files_prefix}.pkl ]; then
                    echo "get anchors from gaf with subgraph..." >> {log}
                    $(which vg-anchors) --config {input.vg_anchors_config} get-anchors \
                        --dictionary {params.anchors_files_prefix}.pkl \
                        --threads {params.processes} \
                        --graph {params.chunk_files_prefix}.subgraph.pg.vg \
                        --alignment {params.chunk_files_prefix}.subgraph.gaf \
                        --fasta {params.chunk_files_prefix}.subregion.fasta \
                        --output {params.anchors_files_prefix}.anchors.json >> {log} 2>&1
                    mkdir -p $chunk_id_dir/anchors
                else
                    echo "No anchors file found, no anchors will be generated..." >> {log}
                fi
                
                echo "Copying outputs to results directory..." >> {log}
                mkdir -p $chunk_id_dir/shasta
                rsync -av --progress {params.chunk_files_prefix}.subregion.fasta {output.chunked_fasta} 2>> {log}

                touch {output.anchors}

                if [ -f {params.anchors_files_prefix}.anchors.json.extended.jsonl ]; then
                    if [ -z "${{OUTPUT_ALL_FILES}}" ]; then
                        rsync -av --progress {params.anchors_files_prefix}.anchors.json.extended.jsonl {output.anchors} 2>> {log}
                        rsync -av --progress {params.anchors_files_prefix}.anchors.json.reliable_snarls.tsv {output.reliable} 2>> {log}
                    else
                        for f in {params.anchors_files_prefix}.anchors.json.*; do
                            suffix="${{f##*.anchors.json.}}"
                            rsync -av --progress "$f" "$chunk_id_dir/anchors/subgraph.anchors.json.$suffix"
                        done 2>> {log}
                        rsync -av --progress {params.anchors_files_prefix}.pkl $chunk_id_dir/anchors/subgraph.pkl 2>> {log}
                        rsync -av --progress {params.anchors_files_prefix}.forward_dict.csv $chunk_id_dir/anchors/subgraph.forward_dict.csv 2>> {log}
                        rsync -av --progress {params.anchors_files_prefix}.reverse_dict.csv $chunk_id_dir/anchors/subgraph.reverse_dict.csv 2>> {log}
                        rsync -av --progress {params.anchors_files_prefix}.sizes.tsv $chunk_id_dir/anchors/subgraph.sizes.tsv 2>> {log}
                    fi
                else
                    echo "No anchors file found, so skipping copying to results directory..." >> {log}
                fi
                
                echo "Cleaning up tmpdir (query and anchors files)..." >> {log}
                rm -rf {params.chunk_files_prefix}* {params.anchors_files_prefix}* 2>> {log}

                if [ -z "${{OUTPUT_ALL_FILES}}" ]; then
                    echo "Cleaning up query results..." >> {log}
                    rm -rf $chunk_id_dir/query/subgraph.* 2>> {log}
                fi
                """
        
        if config.get("RUN_DEBUGGING"):

            rule get_reliable_snarl_stats_for_chunk:
                output:
                    reliable_snarl_stats_dir=directory("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/reliable_snarl_stats"),
                    snarl_compatibility_fractions="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/reliable_snarl_stats/snarl_compatibility_fractions.tsv"
                input:
                    scripts_dir="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts",
                    anchors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl",
                benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/get_reliable_snarl_stats_for_chunk.benchmark.txt"
                log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/get_reliable_snarl_stats_for_chunk.log"
                resources:
                    mem_mb=1500,
                    disk_mb=1500,
                    slurm_partition="medium"
                shell:
                    """
                    #------- Generate reliable snarl stats --------#
                    output_dir=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/reliable_snarl_stats
                    reliable_snarls_tsv=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/anchors/subgraph.anchors.json.reliable_snarls.tsv
                    snarl_compatibility_json=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/anchors/subgraph.anchors.json.snarl_compatibility.jsonl
                    snarl_coverage_json=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/anchors/subgraph.anchors.json.snarl_coverage.jsonl
                    snarl_allelic_coverage_json=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/anchors/subgraph.anchors.json.snarl_allelic_coverage.jsonl
                    snarl_allelic_coverage_extended_json=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/anchors/subgraph.anchors.json.snarl_allelic_coverage_extended.jsonl
                    snarl_variant_type_json=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/anchors/subgraph.anchors.json.snarl_variant_type.jsonl
                    snarl_positions_tsv=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/anchors/subgraph.sizes.tsv

                    Rscript {input.scripts_dir}/reliable_snarl_stats_test.R $reliable_snarls_tsv $snarl_compatibility_json $snarl_coverage_json $snarl_allelic_coverage_json $snarl_allelic_coverage_extended_json $snarl_variant_type_json $snarl_positions_tsv $output_dir >> {log} 2>&1
                    """
            

        # if not config.get("USE_SHASTA2"):
            
            # rule get_anchors_from_gaf_with_subgraph:
            #     output:
            #         anchors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl",
            #         params_log="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/params_run.log",
            #         **({} if not config.get("RUN_DEBUGGING") else {"read_processed_tsv": "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.reads_processed.tsv"})
            #     input:
            #         vg_anchors_config=config["VG_ANCHORS"]["conf"],
            #         anchors_dictionary="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.pkl",
            #         chunked_gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.gaf",
            #         subgraph_pg_vg="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.pg.vg",
            #         chunked_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/{sample_id}.subregion.fasta"
            #     params:
            #         processes=8
            #     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/get_anchors_from_gaf_with_subgraph.benchmark.txt"
            #     log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/get_anchors_from_gaf_with_subgraph.log"
            #     group: "query"
            #     resources:
            #         mem_mb=80000,
            #         disk_mb=0,
            #         slurm_partition="long"
            #     shell:
            #         """
            #         $(which vg-anchors) --config {input.vg_anchors_config} get-anchors \
            #             --dictionary {input.anchors_dictionary} \
            #             --threads {params.processes} \
            #             --graph {input.subgraph_pg_vg} \
            #             --alignment {input.chunked_gaf} \
            #             --fasta {input.chunked_fasta} \
            #             --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/anchors/subgraph.anchors.json > {log} 2>&1
            #        """

    
    else:
        rule generate_anchors_dictionary_with_full_graph_and_gbz_query:
            output:
                anchors_dictionary="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.pkl"
            input:
                vg_anchors_config=config["VG_ANCHORS"]["conf"],
                subgraph_pg_dist="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.pg.dist",
                sampled_pg_vg="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg",
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/generate_anchors_dictionary_with_full_graph_and_gbz_query.benchmark.txt"
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/generate_anchors_dictionary_with_full_graph_and_gbz_query.log"
            # resources:
            #     mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=1000),
            #     runtime=100*60,
            #     slurm_partition=choose_partition(100)
            shell:
                """
                echo "Generating anchors dictionary with full graph and GBZ query..."
                vg-anchors --config {input.vg_anchors_config} build --graph {input.sampled_pg_vg} --index {input.subgraph_pg_dist} \
                    --output-prefix results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/anchors/subgraph > {log} 2>&1
                """

        rule get_anchors_from_gaf_with_full_graph_and_gbz_query:
            output:
                anchors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl",
                params_log="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/params_run.log",
                **({} if not config.get("RUN_DEBUGGING") else {"read_processed_tsv": "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.reads_processed.tsv"})
            input:
                vg_anchors_config=config["VG_ANCHORS"]["conf"],
                anchors_dictionary="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.pkl",
                chunked_gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.gaf",
                sampled_pg_vg="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg",
                chunked_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/{sample_id}.subregion.fasta"
            params:
                processes=32
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/get_anchors_from_gaf_with_full_graph_and_gbz_query.benchmark.txt"
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/get_anchors_from_gaf_with_full_graph_and_gbz_query.log"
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
                    --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/anchors/subgraph.anchors.json > {log} 2>&1
                """

else:
    rule sort_index_gaf:
        output:
            sorted_gaf = "results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.sorted.gaf.gz",
            gaf_index = "results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.sorted.gaf.gz.tbi"
        input:
            combined_gaf="results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.gaf"
        threads: 64
        shell:
            """
            vg gamsort -t {threads} -p -G {input.combined_gaf} | bgzip -c > {output.sorted_gaf}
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
            vg chunk -a {input.sorted_gaf} -F -g -x {input.sampled_gbz} -p {params.region} -S {input.snarls} --trace -t {threads} -b {params.prefix} > {output.subgraph_vg}
            mv {params.prefix}{params.region_underscore}.gaf {output.chunked_gaf}
            vg convert -p {output.subgraph_vg} > {output.subgraph_pg_vg}
            vg convert -f {output.subgraph_pg_vg} > {output.subgraph_pg_gfa}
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
            vg convert --gaf-to-gam {output.chunked_gaf_uniq} {input.sampled_gbz} > {output.chunked_gam}
            vg annotate -x {input.sampled_gbz} -a {output.chunked_gam} -p -P -t {threads} > {output.annotated_gam}
            vg view -a {output.annotated_gam} -j | python {input.script} --gaf {output.chunked_gaf_uniq} --output {output.annotated_gaf}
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
            vg index {input.subgraph_pg_vg} --threads {threads} --dist-name {output.subgraph_pg_dist}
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

# Gate rule: This ensures all anchors are completed before Shasta jobs can start
# rule gate_all_anchors_complete:
#     output:
#         gate_flag="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gates/all_anchors_complete.txt"
#     input:
#         all_anchors=lambda wildcards: expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl", 
#                                                k=wildcards.k, ds=wildcards.ds, 
#                                                sample_id=wildcards.sample_id, region_id=wildcards.region_id, 
#                                                chunk_id=CHUNKS)
#     resources:
#         mem_mb=100000,
#         disk_mb=100000,
#         slurm_partition="medium"
#     shell:
#         """
#         mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/gates
#         echo "All anchors completed at $(date)" > {output.gate_flag}
#         """

rule gate_all_queries_complete:
    output:
        all_queries_done="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gates/all_queries_done.txt"
    input:
        all_queries=lambda wildcards: expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/done-query.txt", 
                                               k=wildcards.k, ds=wildcards.ds, 
                                               sample_id=wildcards.sample_id, region_id=wildcards.region_id, 
                                               chunk_id=CHUNKS)
    resources:
        mem_mb=10,
        slurm_partition="short"
    shell:
        """
        mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/gates
        echo "All queries completed at $(date)" > {output.all_queries_done}
        """

#### reliability stats
rule get_all_chunks_reliability_stats:
    output:
        all_chunks_reliability_stats=get_output_file_name_for_reliability_stats()
    input:
        scripts_dir="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts",
        all_anchors=lambda wildcards: expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl",
                                            k=wildcards.k, ds=wildcards.ds,
                                            sample_id=wildcards.sample_id, region_id=wildcards.region_id,
                                            chunk_id=CHUNKS)
    params:
        results_dir="results_hs/hs-{k}{ds}/{sample_id}/{region_id}"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/get_all_chunks_reliability_stats.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/get_all_chunks_reliability_stats.log"
    resources:
        mem_mb=10000,
        cores=1,
        slurm_partition="medium"
    shell:
        """
        Rscript {input.scripts_dir}/reliability_scripts/get_reliability_counts_per_chunk.R {params.results_dir} {output.all_chunks_reliability_stats}
        """


# rule gate_all_anchors_complete:
#     output:
#         all_anchors_done="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gates/all_anchors_done.txt"
#     input:
#         all_anchors=lambda wildcards: expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl", 
#                                                k=wildcards.k, ds=wildcards.ds, 
#                                                sample_id=wildcards.sample_id, region_id=wildcards.region_id, 
#                                                chunk_id=CHUNKS)
#     resources:
#         mem_mb=10,
#         slurm_partition="short"
#     shell:
#         """
#         mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/gates
#         echo "All anchors completed at $(date)" > {output.all_anchors_done}
#         """

if config.get("ASSEMBLE_CHUNKS") and config.get("ASSEMBLE_ENTIRE_CHROMOSOME"):
    rule create_combined_anchors_jsons:
        output:
            combined_jsons_created="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gates/combined_jsons_created.txt"
        input:
            all_anchors=lambda wildcards: expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl", 
                                                k=wildcards.k, ds=wildcards.ds, 
                                                sample_id=wildcards.sample_id, region_id=wildcards.region_id, 
                                                chunk_id=CHUNKS)
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/create_combined_anchors_jsons.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/create_combined_anchors_jsons.benchmark.txt"
        params:
            processes=8,
            tsv_file=config["CHUNK_POINT_FINDING"]["tsv"]
        resources:
            mem_mb=35000,
            cores=1,
            slurm_partition="medium"
        shell:
            """
            mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined

            # combines anchors for chunks of a chromosome
            python /private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/assembler/combined_jsons.py \
                -t {params.tsv_file} \
                -b results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id} \
                -o results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined \
                -j {params.processes} > {log} 2>&1

            mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/gates
            echo "Combined JSONs created at $(date)" > {output.combined_jsons_created}
            """

    rule run_shasta_assembly_per_chromosome:
        output: 
            shasta_assembly_of_chromosome="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/shasta/ShastaRun_{p_k_c}/Assembly.fasta"
        input:
            shasta=config["SHASTA"]["bin"],
            shasta_conf=config["SHASTA"]["conf"],
            fasta="results/reads/{sample_id}.fasta",
            combined_jsons_created="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gates/combined_jsons_created.txt"
        params:
            combined_anchors_dir=lambda wildcards: f"results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined"
        threads: 64
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/run_shasta_assembly_per_chromosome_{p_k_c}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/run_shasta_assembly_per_chromosome_{p_k_c}.log"
        resources:
            mem_mb=900000,
            cores=64,
            slurm_partition="medium"
        shell:
            """
            echo "Running Shasta assembly for chromosome {wildcards.chromosome} with p_k_c {wildcards.p_k_c}"
            echo "Combined anchors JSON: {params.combined_anchors_dir}/{wildcards.chromosome}_combined.json"
            
            mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}/shasta
            
            ## make a copy of the combined anchors JSON for Shasta
            rsync -av --progress {params.combined_anchors_dir}/{wildcards.chromosome}_combined.json results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}/shasta/anchors.json
            rm -rf results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}/shasta/ShastaRun_{wildcards.p_k_c}
            
            {input.shasta} --input {input.fasta} --assemblyDirectory results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}/shasta/ShastaRun_{wildcards.p_k_c} \
                --config {input.shasta_conf} --threads {threads} --anchors results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}/shasta/anchors.json > {log} 2>&1
            """

    rule extract_mat_pat_hg002_reference:
        output:
            mat_hg002_reference="results_hs/references/hg002_MAT.fa",
            pat_hg002_reference="results_hs/references/hg002_PAT.fa"
        input:
            hg002_reference=config["HG002v1_1_ref"]
        shell:
            """
            seqtk subseq {input.hg002_reference} <(grep ">" {input.hg002_reference} | grep MATERNAL | sed 's/>//') > {output.mat_hg002_reference}
            samtools faidx {output.mat_hg002_reference} -o {output.mat_hg002_reference}.fai

            seqtk subseq {input.hg002_reference} <(grep ">" {input.hg002_reference} | grep PATERNAL | sed 's/>//') > {output.pat_hg002_reference}
            samtools faidx {output.pat_hg002_reference} -o {output.pat_hg002_reference}.fai
            """

    rule align_chromosome_assembly_to_chunked_reference:
        output:
            mat_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_MAT_minimap_{asm_preset}.paf",
            mat_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_MAT_minimap_{asm_preset}.csv",
            pat_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_PAT_minimap_{asm_preset}.paf",
            pat_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_PAT_minimap_{asm_preset}.csv",
            both_to_both_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf",
            both_to_both_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv"
        input:
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            mat_hg002_reference="results_hs/references/hg002_MAT.fa",
            pat_hg002_reference="results_hs/references/hg002_PAT.fa",
            hg002_reference=config["HG002v1_1_ref"],
            shasta_assembly_of_chromosome="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/shasta/ShastaRun_{p_k_c}/Assembly.fasta"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/align_chromosome_assembly_to_chunked_reference_{asm_preset}_{p_k_c}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/align_chromosome_assembly_to_chunked_reference_{asm_preset}_{p_k_c}.log"
        # container: "docker://mkolmogo/card_minimap2:2.23"
        threads: 8
        resources:
            mem_mb=25000,
            disk_mb=25000,
            cores=8,
            slurm_partition="medium"
        shell:
            """
            minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs --secondary=no {input.mat_hg002_reference} {input.shasta_assembly_of_chromosome} > {output.mat_paf}
            {input.analyzePaf_bin} \
                --input {output.mat_paf} \
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}/assembly_alignment/{wildcards.p_k_c}/{wildcards.sample_id}_{wildcards.region_id}_ZOOMED_shasta_to_hg002_MAT_minimap_{wildcards.asm_preset} \
                --pixelsPerMb 30 --minAlignmentQuality 1 --minAlignmentLength 1 > {log} 2>&1
            

            minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs --secondary=no {input.pat_hg002_reference} {input.shasta_assembly_of_chromosome} > {output.pat_paf}
            {input.analyzePaf_bin} \
                --input {output.pat_paf} \
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}/assembly_alignment/{wildcards.p_k_c}/{wildcards.sample_id}_{wildcards.region_id}_ZOOMED_shasta_to_hg002_PAT_minimap_{wildcards.asm_preset} \
                --pixelsPerMb 30 --minAlignmentQuality 1 --minAlignmentLength 1 > {log} 2>&1


            minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs --secondary=no {input.hg002_reference} {input.shasta_assembly_of_chromosome} > {output.both_to_both_paf}
            {input.analyzePaf_bin} \
                --input {output.both_to_both_paf} \
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}/assembly_alignment/{wildcards.p_k_c}/{wildcards.sample_id}_{wildcards.region_id}_ZOOMED_shasta_to_hg002_minimap_{wildcards.asm_preset} \
                --pixelsPerMb 30 --minAlignmentQuality 0 --minAlignmentLength 1 > {log} 2>&1
            """

    rule generate_anchor_stats_quick:
        output:
            anchor_stats_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stats/{chromosome}_{p_k_c}_anchor_stats_quick.tsv",
            anchor_types_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stats/{chromosome}_{p_k_c}_anchor_types.tsv"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/get_anchor_stats_quick.py",
            combined_jsons_created="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gates/combined_jsons_created.txt",
            shasta_assembly_of_chromosome="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/shasta/ShastaRun_{p_k_c}/Assembly.fasta"
        params:
            anchors=lambda wildcards: f"results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}_combined.json",
            shasta_anchor_usage_stats=lambda wildcards: f"results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}/shasta/ShastaRun_{wildcards.p_k_c}/AnchorsFromJson.csv"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stats/{chromosome}_{p_k_c}_anchor_stats_quick.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stats/{chromosome}_{p_k_c}_anchor_stats_quick.log"
        resources:
            mem_mb=10000,
            cores=1,
            slurm_partition="medium"
        shell:
            """
            python {input.script} -j {params.anchors} -c {params.shasta_anchor_usage_stats} -t {output.anchor_types_tsv} -o {output.anchor_stats_tsv} > {log} 2>&1
            """
            
    rule combine_chromosome_gfas_into_one_gfa:
        output:
            gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_assembly_{p_k_c}.gfa"
        input:
            chromosome_gfas=lambda wildcards: expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/shasta/ShastaRun_{p_k_c}/Assembly.gfa", 
                                          k=wildcards.k, ds=wildcards.ds, sample_id=wildcards.sample_id, region_id=wildcards.region_id, p_k_c=wildcards.p_k_c, chromosome=CHROMOSOMES)
        params:
            chromosome_gfas_noSequence=lambda wildcards: expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/shasta/ShastaRun_{p_k_c}/Assembly-NoSequence.gfa", 
                                          k=wildcards.k, ds=wildcards.ds, sample_id=wildcards.sample_id, region_id=wildcards.region_id, p_k_c=wildcards.p_k_c, chromosome=CHROMOSOMES)
        shell:
            """
            echo "Combining chromosome GFA files into one GFA file..."
            cat {input.chromosome_gfas} > {output.gfa}

            echo "Combining chromosome GFA noSequence files into one GFA file..."
            cat {params.chromosome_gfas_noSequence} > {output.gfa_noSequence}
            """

#### FOR CHUNKS #####
if config.get("ASSEMBLE_CHUNKS") and not config.get("ASSEMBLE_ENTIRE_CHROMOSOME"):

    rule run_shasta_assembly:
        output: touch("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta")
        input:
            shasta=config["SHASTA"]["bin"],
            shasta_conf=config["SHASTA"]["conf"],
            chunked_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/{sample_id}.subregion.fasta",
            anchors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl",
            gate="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gates/all_queries_done.txt"
        threads: 16
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/run_shasta_assembly_{p_k_c}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/run_shasta_assembly_{p_k_c}.log"
        resources:
            # shasta_slots=1,
            mem_mb=12000,
            cores=16,
            slurm_partition="medium"
        shell:
            """
            set -x

            # if anchors.json is empty, then exit the rule without error
            if [ ! -s {input.anchors} ]; then
                echo "Anchors file is empty, exiting..." > {log}
            else
                ## make a copy of the anchors.json for Shasta
                rsync -av --progress {input.anchors} results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/shasta/anchors.json
                rm -rf results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/shasta/ShastaRun_{wildcards.p_k_c}

                {input.shasta} --input {input.chunked_fasta} --assemblyDirectory results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/shasta/ShastaRun_{wildcards.p_k_c} \
                    --config {input.shasta_conf} --threads {threads} --anchors results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/shasta/anchors.json > {log} 2>&1
            fi
            """

    rule align_assembly_to_chunked_reference:
        output:
            paf=touch("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf"),
            csv=touch("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv")
        input:
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            hg002_reference_chunked="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/hg002.chunked.fasta" if config.get("RUN_REGIONAL_MODE") else config["HG002v1_1_ref"],
            subregion_shasta_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/align_assembly_to_reference_{asm_preset}_{p_k_c}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/align_assembly_to_reference_{asm_preset}_{p_k_c}.log"
        priority: -10
        container: "docker://mkolmogo/card_minimap2:2.23"
        threads: 2
        resources:
            mem_mb=25000,
            disk_mb=25000,
            cores=2,
            slurm_partition="short"
        shell:
            """
            # if subregion_shasta_assembly is empty, then exit the rule without error
            if [ ! -s {input.subregion_shasta_assembly} ]; then
                echo "Chunk's Shasta assembly is empty, skipping alignment..." > {log}
            else
                minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference_chunked} {input.subregion_shasta_assembly} > {output.paf}
                {input.analyzePaf_bin} \
                    --input {output.paf} \
                        --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/assembly_alignment/{wildcards.p_k_c}/{wildcards.sample_id}_{wildcards.region_id}_ZOOMED_shasta_to_hg002_minimap_{wildcards.asm_preset} \
                        --pixelsPerMb 100 --minAlignmentQuality 1 --minAlignmentLength 0 > {log} 2>&1
            fi
            """

    rule align_assembly_to_chunked_reference_get_bam_bai:
        output:
            bam="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.bam",
            bai="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.bai"
        input:
            hg002_reference_chunked="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/hg002.chunked.fasta" if config.get("RUN_REGIONAL_MODE") else config["HG002v1_1_ref"],
            subregion_shasta_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/align_assembly_to_reference_get_bam_bai_{asm_preset}_{p_k_c}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/align_assembly_to_reference_get_bam_bai_{asm_preset}_{p_k_c}.log"
        priority: -10
        threads: 2
        resources:
            mem_mb=25000,
            disk_mb=25000,
            cores=2,
            slurm_partition="short"
        shell:
            """
            # if subregion_shasta_assembly is empty, then exit the rule without error
            if [ ! -s {input.subregion_shasta_assembly} ]; then
                echo "Chunk's Shasta assembly is empty, skipping alignment..." > {log}
                touch {output.bam} {output.bai}
            else
                minimap2 -t {threads} -I 20G -ax {wildcards.asm_preset} -K 1M --eqx --cs {input.hg002_reference_chunked} {input.subregion_shasta_assembly} | \\
                    samtools view -bS - | \\
                    samtools sort -@ {threads} -o {output.bam} && \\
                samtools index {output.bam} {output.bai}
            fi
            """


    rule report_inconsistent_reads_in_assembly:
        output:
            inconsistent_reads_summary_tsv=touch("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_stats/{p_k_c}/inconsistent_reads_summary.tsv")
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/analysis_scripts/report_assembly_strand_mixup_stats.py",
            shasta_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta"
        params:
            journeys_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Journeys.csv",
            read_id_mapping="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/OrientedReadsByComponent.csv"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/report_inconsistent_reads_in_assembly_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/report_inconsistent_reads_in_assembly_{p_k_c}.benchmark.txt"
        resources:
            mem_mb=5000,
            cores=1,
            slurm_partition="medium"
        shell:
            """
            # if shasta_assembly is empty, then exit the rule without error
            if [ ! -s {input.shasta_assembly} ]; then
                echo "Chunk's Shasta assembly is empty, skipping inconsistent reads report..." > {log}
            else
                echo "finding inconsistent reads in assembly (with journeys into both + and - anchors) for assembly {wildcards.p_k_c}..." > {log}
                python {input.script} {params.journeys_csv} {params.read_id_mapping} -o {output.inconsistent_reads_summary_tsv} >> {log} 2>&1
            fi
            """

########## NOT FOR CHUNKS OR CHROMOSOME MODE ##########
# Only define this rule when RUN_REGIONAL_MODE is True and CHUNKS is not provided
# (CHROMOSOMES mode is handled separately)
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
            region=config['region']['chromosome'] + ":" + config['region']['start'] + "-" + config['region']['end']
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/get_extended_anchor_stats.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/get_extended_anchor_stats.log"
        resources:
            mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=400),
            slurm_partition="medium"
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


if config.get("RUN_DEBUGGING") and config.get("RUN_REGIONAL_MODE"):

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
            python {input.script_dir}/map_snarls_bandage.py $snarl_dict {input.snarl_compatibility} {output.nodes_info_tsv} -o {output.snarls_ bandage_csv}
            """


if config.get("RUN_REGIONAL_MODE"):
    # rule align_assembly_to_chunked_reference:
    # 	output:
    # 		paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf",
    # 		csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv"
    # 	input:
    # 		analyzePaf_bin=config["ANALYSEPAF"]["bin"],
    # 		hg002_reference_chunked="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/hg002.chunked.fasta" if config.get("RUN_REGIONAL_MODE") else config["HG002v1_1_ref"],
    # 		subregion_shasta_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun/Assembly.fasta"
    # 	params:
    # 		asm_preset=config["MINIMAP"]["asmPreset"]
    # 	benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/align_assembly_to_reference_{asm_preset}.benchmark.txt"
    # 	log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/align_assembly_to_reference_{asm_preset}.log"
    # 	container: "docker://mkolmogo/card_minimap2:2.23"
    # 	threads: 8
    # 	resources:
    # 		mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=400),
    # 		runtime=10*60,
    # 		slurm_partition=choose_partition(10)
    # 	shell:
    # 		"""
    # 		minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference_chunked} {input.subregion_shasta_assembly} > {output.paf}
    # 		{input.analyzePaf_bin} \
    # 			--input {output.paf} \
    # 			--output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/assembly_alignment/{wildcards.sample_id}_{wildcards.region_id}_ZOOMED_shasta_to_hg002_minimap_{wildcards.asm_preset} \
    # 			--pixelsPerMb 100 --minAlignmentQuality 1 --minAlignmentLength 0 > {log} 2>&1
    # 		"""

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


######## Get hifiasm assembly alignments per chromosome ########

# rule extract_hifiasm_chromosome_assembly:
#     output:
#         hifiasm_chromosome_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/hifiasm_assembly/{sample_id}.{chromosome}.{asm_preset}.hifiasm.chromosome.fasta"
#     input:
#         script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/extract_subregion_contigs.py",
#         bam="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_hifiasm_to_hg002_minimap_{asm_preset}.bam",
#         bai="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_hifiasm_to_hg002_minimap_{asm_preset}.bam.bai",
#         hifiasm_fasta="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.fasta",
#     params:
#         hg002_ref_index=config["HG002v1_1_ref_index"],
#         asm_preset=config["MINIMAP"]["asmPreset"]
#     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/extract_hifiasm_chromosome_assembly_{asm_preset}.benchmark.txt"
#     log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/extract_hifiasm_chromosome_assembly_{asm_preset}.log"
#     resources:
#         mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=100),
#         cores=1
#         slurm_partition="medium"
#     shell:
#         """
#         echo "Extracting hifiasm chromosome assembly for chromosome {wildcards.chromosome} from full hifiasm assembly"
#         python3 {input.script} {input.bam} {wildcards.chromosome} {input.hifiasm_fasta} {output.hifiasm_chromosome_assembly} {params.hg002_ref_index} > {log} 2>&1
#         """

if config.get("RUN_HIFIASM"):
    rule extract_r_utg_hifiasm_chromosome_assembly:
        output:
            r_utg_hifiasm_chromosome_assembly="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/{sample_id}.{asm_preset}.hifiasm.r_utg.chromosome.fasta"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/extract_subregion_contigs.py",
            bam="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_r_utg_to_hg002_minimap_{asm_preset}.bam",
            bai="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_r_utg_to_hg002_minimap_{asm_preset}.bam.bai",
            hifiasm_r_utg_fasta="results_hs/hs-{k}{ds}/{sample_id}/hifiasm/{sample_id}.bp.r_utg.fasta",
        params:
            hg002_ref_index=config["HG002v1_1_ref_index"],
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/hifiasm_chromosomes/{chromosome}/extract_r_utg_hifiasm_chromosome_assembly_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/hifiasm_chromosomes/{chromosome}/extract_r_utg_hifiasm_chromosome_assembly_{asm_preset}.log"
        resources:
            mem_mb=30000,
            disk_mb=30000,
            cores=1,
            slurm_partition="medium"
        shell:
            """
            echo "Extracting r_utg hifiasm chromosome assembly for chromosome {wildcards.chromosome} from full hifiasm assembly"
            python3 {input.script} {input.bam} {wildcards.chromosome} {input.hifiasm_r_utg_fasta} {output.r_utg_hifiasm_chromosome_assembly} {params.hg002_ref_index} > {log} 2>&1
            """

    rule extract_r_utg_hifiasm_chromosome_assembly_gfa:
        output:
            r_utg_hifiasm_chromosome_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/{sample_id}.{asm_preset}.hifiasm.r_utg.chromosome.gfa"
        input:
            r_utg_hifiasm_chromosome_assembly="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/{sample_id}.{asm_preset}.hifiasm.r_utg.chromosome.fasta",
            hifiasm_r_utg_gfa="results_hs/hs-{k}{ds}/{sample_id}/hifiasm/{sample_id}.bp.r_utg.gfa"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/hifiasm_chromosomes/{chromosome}/extract_r_utg_hifiasm_chromosome_assembly_gfa_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/hifiasm_chromosomes/{chromosome}/extract_r_utg_hifiasm_chromosome_assembly_gfa_{asm_preset}.log"
        resources:
            mem_mb=30000,
            disk_mb=30000,
            cores=1,
            slurm_partition="medium"
        shell:
            """
            echo "Extract contig names from chromosome-specific FASTA"
            grep '^>' {input.r_utg_hifiasm_chromosome_assembly} | sed 's/^>//' | awk '{{print $1}}' > hifiasm_{wildcards.chromosome}_contig_ids.txt

            echo "Extract segments (S lines) from GFA"
            grep -F -f hifiasm_{wildcards.chromosome}_contig_ids.txt {input.hifiasm_r_utg_gfa} | grep '^S' > {output.r_utg_hifiasm_chromosome_assembly_gfa}

            echo "Extract links (L lines) from GFA"
            awk '
            NR==FNR {{ ids[$1]=1; next }}
            /^L/ {{
                if (ids[$2] && ids[$4]) print
            }}
            ' hifiasm_{wildcards.chromosome}_contig_ids.txt {input.hifiasm_r_utg_gfa} >> {output.r_utg_hifiasm_chromosome_assembly_gfa}

            """

    rule align_r_utg_hifiasm_chromosome_assembly_to_hg002_reference:
        output:
            mat_paf="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.paf",
            mat_csv="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.csv",
            pat_paf="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.paf",
            pat_csv="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.csv",
            both_to_both_paf="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.paf",
            both_to_both_csv="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.csv"
        input:
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            mat_hg002_reference="results_hs/references/hg002_MAT.fa",
            pat_hg002_reference="results_hs/references/hg002_PAT.fa",
            hg002_reference=config["HG002v1_1_ref"],
            r_utg_hifiasm_chromosome_assembly="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/{sample_id}.{asm_preset}.hifiasm.r_utg.chromosome.fasta"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/hifiasm_chromosomes/{chromosome}/align_r_utg_hifiasm_chromosome_assembly_to_hg002_reference_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/hifiasm_chromosomes/{chromosome}/align_r_utg_hifiasm_chromosome_assembly_to_hg002_reference_{asm_preset}.log"
        threads: 16
        resources:
            mem_mb=30000,
            disk_mb=30000,
            cores=16,
            slurm_partition="medium"
        shell:
            """
            minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs --secondary=no {input.mat_hg002_reference} {input.r_utg_hifiasm_chromosome_assembly} > {output.mat_paf}
            {input.analyzePaf_bin} \
                --input {output.mat_paf} \
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/hifiasm_chromosomes/{wildcards.chromosome}/assembly_alignment/{wildcards.sample_id}_{wildcards.chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{wildcards.asm_preset} \
                --pixelsPerMb 30 --minAlignmentQuality 1 --minAlignmentLength 1 > {log} 2>&1
            

            minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs --secondary=no {input.pat_hg002_reference} {input.r_utg_hifiasm_chromosome_assembly} > {output.pat_paf}
            {input.analyzePaf_bin} \
                --input {output.pat_paf} \
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/hifiasm_chromosomes/{wildcards.chromosome}/assembly_alignment/{wildcards.sample_id}_{wildcards.chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{wildcards.asm_preset} \
                --pixelsPerMb 30 --minAlignmentQuality 1 --minAlignmentLength 1 >> {log} 2>&1


            minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs --secondary=no {input.hg002_reference} {input.r_utg_hifiasm_chromosome_assembly} > {output.both_to_both_paf}
            {input.analyzePaf_bin} \
                --input {output.both_to_both_paf} \
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/hifiasm_chromosomes/{wildcards.chromosome}/assembly_alignment/{wildcards.sample_id}_{wildcards.chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{wildcards.asm_preset} \
                --pixelsPerMb 30 --minAlignmentQuality 0 --minAlignmentLength 1 >> {log} 2>&1
            
            """

    rule recreate_hifiasm_r_utg_pafs_with_quality_aware_tiling:
        output:
            ovlp_resolved_mat_paf="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.ovlp_resolved.paf",
            ovlp_resolved_mat_csv="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.ovlp_resolved.csv",
            ovlp_resolved_pat_paf="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.ovlp_resolved.paf",
            ovlp_resolved_pat_csv="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.ovlp_resolved.csv",
            ovlp_resolved_both_to_both_paf="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.ovlp_resolved.paf",
            ovlp_resolved_both_to_both_csv="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.ovlp_resolved.csv"
        input:
            script = "/private/groups/migalab/shnegi/vg_anchors_project/PGA_accuracy_experiments/analysis_scripts/hifiasm_ovlp_resolver.py",
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            mat_paf="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.paf",
            pat_paf="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.paf",
            both_to_both_paf="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.paf"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/hifiasm_chromosomes/{chromosome}/recreate_hifiasm_r_utg_pafs_with_quality_aware_tiling_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/hifiasm_chromosomes/{chromosome}/recreate_hifiasm_r_utg_pafs_with_quality_aware_tiling_{asm_preset}.log"
        resources:
            mem_mb=5000,
            disk_mb=5000,
            cores=1,
            slurm_partition="medium"
        shell:
            """
            python {input.script} {input.mat_paf} > {output.ovlp_resolved_mat_paf}
            {input.analyzePaf_bin} \
                --input {output.ovlp_resolved_mat_paf} \
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/hifiasm_chromosomes/{wildcards.chromosome}/assembly_alignment/{wildcards.sample_id}_{wildcards.chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{wildcards.asm_preset}.ovlp_resolved \
                --pixelsPerMb 30 --minAlignmentQuality 1 --minAlignmentLength 1 > {log} 2>&1
            

            python {input.script} {input.pat_paf} > {output.ovlp_resolved_pat_paf}
            {input.analyzePaf_bin} \
                --input {output.ovlp_resolved_pat_paf} \
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/hifiasm_chromosomes/{wildcards.chromosome}/assembly_alignment/{wildcards.sample_id}_{wildcards.chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{wildcards.asm_preset}.ovlp_resolved \
                --pixelsPerMb 30 --minAlignmentQuality 1 --minAlignmentLength 1 >> {log} 2>&1


            python {input.script} {input.both_to_both_paf} > {output.ovlp_resolved_both_to_both_paf}
            {input.analyzePaf_bin} \
                --input {output.ovlp_resolved_both_to_both_paf} \
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/hifiasm_chromosomes/{wildcards.chromosome}/assembly_alignment/{wildcards.sample_id}_{wildcards.chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{wildcards.asm_preset}.ovlp_resolved \
                --pixelsPerMb 30 --minAlignmentQuality 0 --minAlignmentLength 1 >> {log} 2>&1
            
            """



#-------Using shasta alignment coordinates to hg002, chunk hg002 reference for hifiasm-------#
if config.get("RUN_REGIONAL_MODE"):
    rule chunk_hg002_reference_for_hifiasm_using_shasta_alignment_coordinates:
        output:
            hg002_reference_chunked_for_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.fasta",
            coords_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.coords.tsv"
        input:
            hg002_reference=config["HG002v1_1_ref"],
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/chunk_hg002_reference_for_hifiasm_using_shasta_alignments.py",
            shasta_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv",
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/chunk_hg002_reference_for_hifiasm_using_shasta_alignment_coordinates_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/chunk_hg002_reference_for_hifiasm_using_shasta_alignment_coordinates_{asm_preset}.log"
        resources:
            mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=100),
            runtime=10*60,
            slurm_partition=choose_partition(10)
        shell:
            """
            python3 {input.script} {input.shasta_csv} {input.hg002_reference} \
                results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/hifiasm_assembly \
                hg002.chunked.{wildcards.asm_preset} > {log} 2>&1
            """


    rule extract_hifiasm_subregion_assembly:
        output:
            hifiasm_subregion_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.subregion.fasta"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/extract_subregion_contigs.py",
            bam="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_hifiasm_to_hg002_minimap_{asm_preset}.bam",
            bai="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_hifiasm_to_hg002_minimap_{asm_preset}.bam.bai",
            coords_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.coords.tsv",
            hifiasm_fasta="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.fasta"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/extract_hifiasm_subregion_assembly_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/extract_hifiasm_subregion_assembly_{asm_preset}.log"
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
            paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/{sample_id}_{region_id}_hifiasm_subregion_to_hg002_minimap_{asm_preset}.paf",
            csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/{sample_id}_{region_id}_hifiasm_subregion_to_hg002_minimap_{asm_preset}.csv"
        input:
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            hg002_reference_chunked_for_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.fasta",
            hifiasm_subregion_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.subregion.fasta"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/align_hifiasm_subregion_assembly_to_chunked_hg002_reference_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/align_hifiasm_subregion_assembly_to_chunked_hg002_reference_{asm_preset}.log"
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
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/hifiasm_assembly/{wildcards.sample_id}_{wildcards.region_id}_hifiasm_subregion_to_hg002_minimap_{wildcards.asm_preset} \
                --pixelsPerMb 1000 --minAlignmentQuality 0 > {log} 2>&1
            """


    #------ Align r_utg hifiasm assembly to chunked hg002 reference for hifiasm assembly -------#
    rule extract_r_utg_hifiasm_subregion_assembly:
        output:
            r_utg_hifiasm_subregion_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.r_utg.subregion.fasta"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/extract_subregion_contigs.py",
            bam="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_r_utg_to_hg002_minimap_{asm_preset}.bam",
            bai="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_r_utg_to_hg002_minimap_{asm_preset}.bam.bai",
            coords_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.coords.tsv",
            hifiasm_r_utg_fasta="results_hs/hs-{k}{ds}/{sample_id}/hifiasm/{sample_id}.bp.r_utg.fasta"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/extract_r_utg_hifiasm_subregion_assembly_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/extract_r_utg_hifiasm_subregion_assembly_{asm_preset}.log"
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
            paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}.paf",
            csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}.csv"
        input:
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            hg002_reference_chunked_for_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.fasta",
            r_utg_hifiasm_subregion_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.r_utg.subregion.fasta"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/align_r_utg_hifiasm_subregion_assembly_to_chunked_hg002_reference_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/align_r_utg_hifiasm_subregion_assembly_to_chunked_hg002_reference_{asm_preset}.log"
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
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/hifiasm_assembly/{wildcards.sample_id}_{wildcards.region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{wildcards.asm_preset} \
                --pixelsPerMb 100 --minAlignmentQuality 1 > {log} 2>&1
            """

    rule run_displayPafAlignments_for_r_utg_hifiasm_subregion_assembly:
        output:
            filtered_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}.filtered.paf",
            csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_alignment/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}_displayPaf.csv",
        input:
            displayPaf_bin=config["DISPLAYPAF"]["bin"],
            hg002_reference_chunked_for_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.fasta",
            r_utg_hifiasm_subregion_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.r_utg.subregion.fasta",
            paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}.paf",
            csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}.csv",
            py_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/filter_paf_to_csv_alignments.py"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"],
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/run_displayPafAlignments_for_r_utg_hifiasm_subregion_assembly_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/run_displayPafAlignments_for_r_utg_hifiasm_subregion_assembly_{asm_preset}.log"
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
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/hifiasm_alignment/{wildcards.sample_id}_{wildcards.region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{wildcards.asm_preset}_displayPaf \
                --minAlignmentQuality 1 --minAlignmentLength 0 > {log} 2>&1		
            """

    #------ Align shasta assembly to hifiasm assembly --------#
    rule shasta_to_hifiasm_alignment:
        output:
            shasta_to_hifiasm_alignment_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta_to_hifiasm_alignment/{sample_id}_{region_id}_shasta_to_hifiasm_minimap_{asm_preset}.paf",
            shasta_to_hifiasm_alignment_bam="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta_to_hifiasm_alignment/{sample_id}_{region_id}_shasta_to_hifiasm_minimap_{asm_preset}.bam",
            shasta_to_hifiasm_alignment_bai="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta_to_hifiasm_alignment/{sample_id}_{region_id}_shasta_to_hifiasm_minimap_{asm_preset}.bam.bai",
        input:
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            # the subregion assembly from the final hifiasm assembly
            # hifiasm_subregion_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.subregion.fasta",
            # the subregion assembly from the r_utg hifiasm assembly
            hifiasm_subregion_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.r_utg.subregion.fasta",
            shasta_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun/Assembly.fasta",
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/shasta_to_hifiasm_alignment_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/shasta_to_hifiasm_alignment_{asm_preset}.log"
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
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/hifiasm_to_shasta_alignment/{wildcards.sample_id}_{wildcards.region_id}_hifiasm_to_shasta_minimap_{wildcards.asm_preset} \
                --pixelsPerMb 5000 --minAlignmentQuality 0 > {log} 2>&1
            """

    rule generate_alignment_plot_for_shasta_to_hifiasm_alignment:
        output:
            alignment_plots_pdf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta_to_hifiasm_alignment/{sample_id}_{region_id}_shasta_to_hifiasm_{asm_preset}_alignment_plots.pdf"
        input:
            r_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/generate_alignment_diagonal_plot.R",
            shasta_to_hifiasm_alignment_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta_to_hifiasm_alignment/{sample_id}_{region_id}_shasta_to_hifiasm_minimap_{asm_preset}.paf"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/generate_alignment_plot_for_shasta_to_hifiasm_alignment_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/{chunk_id}/generate_alignment_plot_for_shasta_to_hifiasm_alignment_{asm_preset}.log"
        resources:
            mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=100),
            runtime=60*60,
            slurm_partition=choose_partition(60)
        shell:
            """
            # Create output directory
            mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/shasta_to_hifiasm_alignment
            
            # Generate alignment diagonal plots
            Rscript {input.r_script} \
                {input.shasta_to_hifiasm_alignment_paf} \
                results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/shasta_to_hifiasm_alignment \
                {wildcards.sample_id}_{wildcards.region_id}_shasta_to_hifiasm_{wildcards.asm_preset} > {log} 2>&1
            """

rule generate_run_summary:
    output:
        pga_log="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/pga_run.log"
    input:
        params_log="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/params_run.log",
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

