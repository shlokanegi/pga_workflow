# --------- PGA workflow: query, anchor generation, assembly --------- #
# Uses CHUNK_DFS and CHUNKS_PER_SAMPLE loaded per-sample in the Snakefile.

wildcard_constraints:
    chunk_id=r"[0-9]+",
    chromosome=r"chr[0-9XYM]+",
    p_k_c=r"p[0-9.]+_k[0-9]+_c[0-9]+"

def get_chain_bounds_for_chunk(wildcards):
    """Look up chain bounds from the per-sample chunk dataframe."""
    df = CHUNK_DFS[wildcards.sample_id]
    chunk_id = int(wildcards.chunk_id)
    start_node = df.loc[chunk_id, 'start_node']
    end_node = df.loc[chunk_id, 'end_node']
    start_orient = df.loc[chunk_id, 'start_orientation']
    end_orient = df.loc[chunk_id, 'end_orientation']
    return f"{start_node}{start_orient}:{end_node}{end_orient}"

def get_chunk_tsv_path_for_sample(wildcards):
    """Return the resolved chunk points TSV path for a given sample."""
    return get_output_file_name_for_chunking_tsv().format(
        sample_id=wildcards.sample_id, k=wildcards.k, ds=wildcards.ds)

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

P_K_C = get_suffix_for_shastarun(shasta_conf=config["SHASTA"]["conf"])
CHROMOSOMES = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
CHROMOSOMES_TO_STITCH = [c for c in CHROMOSOMES if c not in SKIP_CHROMOSOMES_PGA]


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
        runtime=10,
        slurm_partition="short"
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
        runtime=10,
        slurm_partition="short"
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
        subgraph_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.gfa",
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
        runtime=30,
        slurm_partition="short"
    shell:
        """
        set -exo pipefail

        echo "Querying the given interval to get the reads and subgraph..." > {log}

        if [ -f {params.chunk_files_prefix}.subgraph.gaf ] &&  [ -f {params.chunk_files_prefix}.subgraph.gfa ] &&[ -f {params.chunk_files_prefix}.subgraph.pg.vg ] && [ -f {params.chunk_files_prefix}.subgraph.pg.dist ]; then
            echo "Subgraph files already exist, skipping query..." >> {log}
            rsync -av --progress {params.chunk_files_prefix}.subgraph.gaf {output.subgraph_gaf} 2>> {log}
            rsync -av --progress {params.chunk_files_prefix}.subgraph.gfa {output.subgraph_gfa} 2>> {log}
            rsync -av --progress {params.chunk_files_prefix}.subgraph.pg.vg {output.subgraph_pg_vg} 2>> {log}
            rsync -av --progress {params.chunk_files_prefix}.subgraph.pg.dist {output.subgraph_pg_dist} 2>> {log}
            touch {output.flag_for_query_done}
            exit 0
        fi

        query --context 0 --snarls --between {params.chain_bounds} \
            --gaf-base {params.db_prefix}-alignments-combined.processed.sorted.gaf.db \
            --gaf-output {params.chunk_files_prefix}.subgraph.gaf {params.db_prefix}-sampled.gbz.db > {params.chunk_files_prefix}.subgraph.gfa 2>> {log}
        
        vg convert -g {params.chunk_files_prefix}.subgraph.gfa -p > {params.chunk_files_prefix}.subgraph.pg.vg 2>> {log}
        
        vg index {params.chunk_files_prefix}.subgraph.pg.vg --threads {threads} --dist-name {params.chunk_files_prefix}.subgraph.pg.dist 2>> {log}

        echo "Copying outputs to results directory..." >> {log}
        mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/{wildcards.chunk_id}/query
        rsync -av --progress {params.chunk_files_prefix}.subgraph.gaf {output.subgraph_gaf} 2>> {log}
        rsync -av --progress {params.chunk_files_prefix}.subgraph.gfa {output.subgraph_gfa} 2>> {log}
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
        runtime=60,
        slurm_partition="short"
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
        touch {output.reliable}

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
            rm -rf $chunk_id_dir/query/subgraph.pg.* 2>> {log}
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


# Gate rule: This ensures all anchors are completed before Shasta jobs can start
# rule gate_all_anchors_complete:
#     output:
#         gate_flag="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gates/all_anchors_complete.txt"
#     input:
#         all_anchors=lambda wildcards: expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl", 
#                                                k=wildcards.k, ds=wildcards.ds, 
#                                                sample_id=wildcards.sample_id, region_id=wildcards.region_id, 
#                                                chunk_id=CHUNKS_PER_SAMPLE[wildcards.sample_id])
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
                                               chunk_id=CHUNKS_PER_SAMPLE[wildcards.sample_id])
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
        slurm_partition="short"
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
#                                                chunk_id=CHUNKS_PER_SAMPLE[wildcards.sample_id])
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
                                                chunk_id=CHUNKS_PER_SAMPLE[wildcards.sample_id])
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/create_combined_anchors_jsons.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/create_combined_anchors_jsons.benchmark.txt"
        params:
            processes=8,
            tsv_file=get_chunk_tsv_path_for_sample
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
    resources:
        mem_mb=100,
        cores=1,
        slurm_partition="short"
    shell:
        """
        python3 {input.script} --params-log {input.params_log} --shasta-conf {input.shasta_conf} --output-log {output.pga_log} --run-mode {params.run_mode} --region-id {params.region_id} --asm-preset {params.asm_preset} \
            --read-type {params.read_type} --run-gbz-query {params.run_gbz_query} --use-full-graph {params.use_full_graph} --run-debugging {params.run_debugging}
        """

