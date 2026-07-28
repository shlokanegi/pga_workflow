# --------- PGA workflow for chunking --------- #

import pandas as pd


rule construct_snarl_tree_map:
    output:
        snarl_tree_map="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.snarl_tree_map.json"
    input:
        graph="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg",
        dist="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.dist"
    params:
        construct_snarl_tree_map=config["CHUNK_POINT_FINDING"]["construct_snarl_tree_map_bin"]
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/construct_snarl_tree_map.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/construct_snarl_tree_map.log"
    threads: 2
    resources:
        mem_mb=10000,
        runtime=10,
        cores=2,
        slurm_partition="short"
    shell:
        """
        export LD_LIBRARY_PATH=/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/libbdsg/build/lib.linux-x86_64-cpython-310:$LD_LIBRARY_PATH
        {params.construct_snarl_tree_map} -g {input.graph} -i {input.dist} -o {output.snarl_tree_map} > {log} 2>&1
        """


rule hap_informative_leaf_snarls_stats_tsv:
    output:
        hap_informative_leaf_snarls_tsv="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.hap_counts.tsv"
    input:
        graph="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg",
        dist="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.dist"
    params:
        output_prefix="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/hap_informative_leaf_snarls_stats_tsv.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/hap_informative_leaf_snarls_stats_tsv.log"
    threads: 2
    resources:
        mem_mb=10000,
        cores=2,
        runtime=60,
        slurm_partition="short"
    shell:
        """
        vg-anchors chunker-build --graph {input.graph} --index {input.dist} --output-prefix {params.output_prefix} > {log} 2>&1
        """


# rule define_coarse_censat_regions:
#     pass
#     # python3 process_censat_regions.py --merge-threshold 5000000 --special-chromosomes chrY

# rule generate_blacklist_centromere_and_whitelist_nodes:
#     pass
# #     python3 extract_blacklist_nodes.py \
# #   --threads 20 --gbz-db /data/tmp/PAW70337-16-sampled.gbz.db \
# #   --input-bed /data/tmp/censat_merged_regions_5000kb_threshold.bed \
# #   --output-dir /data/tmp/blacklist_nodes_5000kb \
# #   --output-blacklist /data/tmp/blacklist_nodes_5000kb/all_blacklist_nodes.bin \
# #   --output-whitelist /data/tmp/blacklist_nodes_5000kb/all_whitelist_nodes.bin \
# #   --whitelist-chromosomes chrY

# NOTE: This will apply blacklisting while choosing hap-dense windows for chunking
checkpoint run_chunk_point_finding:
    output:
        window_stats_tsv="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.window_stats.tsv",
        chunk_points_tsv=get_output_file_name_for_chunking_tsv()
    input:
        graph="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg",
        dist="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.dist",
        snarl_tree_map="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.snarl_tree_map.json",
        hap_tsv="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.hap_counts.tsv"
    params:
        chunk_point_finding_bin=config["CHUNK_POINT_FINDING"]["chunk_point_finding_bin"],
        blacklist_nodes_bin=config["CHUNK_POINT_FINDING"]["blacklist_bin"],
        whitelist_nodes_bin=config["CHUNK_POINT_FINDING"]["whitelist_bin"],
        whitelist_chr=config["CHUNK_POINT_FINDING"]["whitelist_chr"],
        chunking_params=config["CHUNK_POINT_FINDING"]["chunking_params"]
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/chunk_points_finding.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/chunk_points_finding.log"
    threads: 64
    resources:
        mem_mb=80000,
        cores=32,
        runtime=64,
        slurm_partition="short"
    shell:
        """
        export LD_LIBRARY_PATH=/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/libbdsg/build/lib.linux-x86_64-cpython-310:$LD_LIBRARY_PATH
        {params.chunk_point_finding_bin} \
            -g {input.graph} -i {input.dist} -j {input.snarl_tree_map} -H {input.hap_tsv} \
            -W {output.window_stats_tsv} -C {params.blacklist_nodes_bin} -L {params.whitelist_nodes_bin} -l {params.whitelist_chr} \
            -c {output.chunk_points_tsv} {params.chunking_params} \
            -n {threads} > {log} 2>&1
        
        # remove rows where path_name starts with recombination#
        awk -F'\t' 'NR==1 || $9 !~ /^recombination#/' {output.chunk_points_tsv} > tmp && mv tmp {output.chunk_points_tsv}
        """

