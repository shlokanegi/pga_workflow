# --------- PGA workflow with raw reads --------- #

# At the top is pga.smk
def get_chain_bounds_for_overlapping_region_between_adjacent_chunks(wildcards):
    """Get the chain bounds for the overlapping region between adjacent chunks."""
    current_chromosome = wildcards.chromosome
    chunk_id = int(wildcards.chunk_id)
    next_chunk_id = int(wildcards.next_chunk_id)
    
    end_node_of_chunk = chunk_df.loc[chunk_id, 'end_node']
    orient=chunk_df.loc[chunk_id, 'start_orientation']
    start_node_of_next_chunk = chunk_df.loc[next_chunk_id, 'start_node']

    return f"{start_node_of_next_chunk}:0:{orient}-{end_node_of_chunk}:0:{orient}"


# Create a dictionary of chunks per chromosome {chromosome: [chunk1, chunk2, ...]}
chunks_per_chromosome = {}
for index, row in chunk_df.iterrows():
    # row number is the chunk id
    chunk_id = index
    # get the chromosome from path_name
    chromosome = row['path_name'].split("#")[2]
    if chromosome not in chunks_per_chromosome:
        chunks_per_chromosome[chromosome] = []
    chunks_per_chromosome[chromosome].append(chunk_id)

# Create chromosome-wise "chunk pairs" to stitch {chromosome: [(chunk1, chunk2), (chunk2, chunk3), ...]}
chunk_pairs_per_chromosome = {}
for chromosome in CHROMOSOMES_TO_STITCH:    # Skip chromosomes for stitching. Will generate a chromosome-scale assembly once after merging all 
    for chunk_id in chunks_per_chromosome[chromosome]:
        if chunk_id + 1 in chunks_per_chromosome[chromosome]:
            if chromosome not in chunk_pairs_per_chromosome:
                chunk_pairs_per_chromosome[chromosome] = []
            chunk_pairs_per_chromosome[chromosome].append((chunk_id, chunk_id + 1))


def get_chunk_pair_stitched_gfas(wildcards):
    """Get the stitched GFA files for all chunk pairs in the current chromosome."""
    current_chromosome = wildcards.chromosome
    chunk_pairs_in_current_chromosome = chunk_pairs_per_chromosome[current_chromosome]
    stitched_gfas_in_current_chromosome = []

    for chunk_id, next_chunk_id in chunk_pairs_in_current_chromosome:
        stitched_gfa = f"results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{current_chromosome}/stitched/{wildcards.p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.gfa"
        stitched_gfas_in_current_chromosome.append(stitched_gfa)
    
    return stitched_gfas_in_current_chromosome

### RULES ###
if config.get("ASSEMBLE_CHUNKS") and config.get("STITCH_CHUNKS_PER_CHROMOSOME"):
    rule stage_min_and_gbz_files_to_disk:
        output:
            flag_for_done="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/done-staging-min-gbz.txt"
        input:
            sampled_gbz="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz",
            minimizer_index="results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.withzip.min"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/stage_min_and_gbz_files_to_disk.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/stage_min_and_gbz_files_to_disk.benchmark.txt"
        resources:
            mem_mb=2000,
            disk_mb=5000,
            slurm_partition="short"
        shell:
            """
            set -x

            echo "Staging graph and minimizer index to scratch..." > {log}
            rsync -av --progress {input.sampled_gbz} {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-sampled.gbz
            rsync -av --progress {input.minimizer_index} {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-sampled.longread.withzip.min

            if [ $? -eq 0 ]; then
                touch {output.flag_for_done}
            else
                echo "Error in staging graph and minimizer index" >> {log}
                exit 1
            fi
            """

    rule extract_graph_unique_minimizers_for_ovlp_region:
        output:
            graph_minimizers="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{chunk_id}_{next_chunk_id}_graph_unique_minimizers_for_ovlp_region.tsv"
        input:
            minimizer_finding_bin="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/bin/minimizer_inspector",
            staging_flag="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/done-staging-min-gbz.txt"
        params:
            sampled_gbz=lambda wildcards: config['TMPDIR'] + f"/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-sampled.gbz",
            sampled_min=lambda wildcards: config['TMPDIR'] + f"/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-sampled.longread.withzip.min",
            next_chunk_id=lambda wildcards: int(wildcards.chunk_id) + 1,
            ovlp_region_bounds=lambda wildcards: get_chain_bounds_for_overlapping_region_between_adjacent_chunks(wildcards)
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{chunk_id}_{next_chunk_id}_graph_unique_minimizers_for_ovlp_region.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{chunk_id}_{next_chunk_id}_graph_unique_minimizers_for_ovlp_region.benchmark.txt"
        resources:
            mem_mb=30000,
            disk_mb=30000,
            cores=2,
            slurm_partition="short"
        shell:
            """
            # Use the same libhandlegraph.so that vg-anchors uses (has all required symbols)
            export LD_LIBRARY_PATH=/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/libbdsg/build/lib.linux-x86_64-cpython-310:$LD_LIBRARY_PATH
            {input.minimizer_finding_bin} --min {params.sampled_min} --gbz {params.sampled_gbz} --node-walk {params.ovlp_region_bounds} --output {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-{wildcards.region_id}-{wildcards.chunk_id}_{wildcards.next_chunk_id}_graph_unique_minimizers_for_ovlp_region.tsv > {log} 2>&1

            rsync -av {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-{wildcards.region_id}-{wildcards.chunk_id}_{wildcards.next_chunk_id}_graph_unique_minimizers_for_ovlp_region.tsv {output.graph_minimizers}
            """

    # rule extract_graph_unique_minimizers_for_ovlp_region:
    #     output:
    #         graph_minimizers="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{chunk_id}_{next_chunk_id}_graph_unique_minimizers_for_ovlp_region.tsv"
    #     input:
    #         minimizer_finding_bin="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/bin/minimizer_inspector",
    #         sampled_gbz = "results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz"
    #     params:
    #         next_chunk_id = lambda wildcards: int(wildcards.chunk_id) + 1,
    #         sampled_min = lambda wildcards, input: input.sampled_gbz.replace(".gbz", ".longread.withzip.min"),
    #         ovlp_region_bounds = lambda wildcards: get_chain_bounds_for_overlapping_region_between_adjacent_chunks(wildcards)
    #     log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{chunk_id}_{next_chunk_id}_graph_unique_minimizers_for_ovlp_region.log"
    #     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{chunk_id}_{next_chunk_id}_graph_unique_minimizers_for_ovlp_region.benchmark.txt"
    #     resources:
    #         mem_mb=30000,
    #         cores=1,
    #         slurm_partition="short"
    #     shell:
    #         """
    #         # Use the same libhandlegraph.so that vg-anchors uses (has all required symbols)
    #         export LD_LIBRARY_PATH=/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/libbdsg/build/lib.linux-x86_64-cpython-310:$LD_LIBRARY_PATH
    #         {input.minimizer_finding_bin} --min {params.sampled_min} --gbz {input.sampled_gbz} --node-walk {params.ovlp_region_bounds} --output {output.graph_minimizers} > {log} 2>&1
    #         """

    rule find_assembly_contigs_with_ovlp_minimizers:
        output:
            assembly_contigs_minimizers="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_contigs_minimizers_{chunk_id}.tsv",
            assembly_contigs_minimizers_next="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_contigs_minimizers_{next_chunk_id}.tsv"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/minimizer_contig_mapper.py",
            graph_minimizers="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{chunk_id}_{next_chunk_id}_graph_unique_minimizers_for_ovlp_region.tsv",
            current_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta",
            next_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{next_chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta"
        params:
            next_chunk_id = lambda w: int(w.chunk_id) + 1,
            current_gfa = lambda wildcards, input: input.current_chunk_assembly.replace(".fasta", ".gfa"),
            next_gfa = lambda wildcards, input: input.next_chunk_assembly.replace(".fasta", ".gfa"),
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_find_assembly_contigs_with_ovlp_minimizers.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_find_assembly_contigs_with_ovlp_minimizers.benchmark.txt"
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        shell:
            """
            ## First chunk
            python {input.script} \
                --walk-tsv {input.graph_minimizers} \
                --gfa {params.current_gfa} \
                --output {output.assembly_contigs_minimizers} > {log} 2>&1
            
            ## Next chunk
            python {input.script} \
                --walk-tsv {input.graph_minimizers} \
                --gfa {params.next_gfa} \
                --output {output.assembly_contigs_minimizers_next} >> {log} 2>&1
            """


    # rule find_candidate_paths_for_stitching:
    #     output:
    #         current_chunk_candidate_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{chunk_id}.fasta",
    #         next_chunk_candidate_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{next_chunk_id}.fasta",
    #         current_chunk_meta_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{chunk_id}.meta.tsv",
    #         next_chunk_meta_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{next_chunk_id}.meta.tsv",
    #         current_chunk_stats_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{chunk_id}.stats.tsv",
    #         next_chunk_stats_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{next_chunk_id}.stats.tsv",
    #     input:
    #         script_bin="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/contig_filter_extract",
    #         # script_R="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/visualise_hits_dist.R",
    #         assembly_contigs_minimizers="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_contigs_minimizers_{chunk_id}.tsv",
    #         assembly_contigs_minimizers_next="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_contigs_minimizers_{next_chunk_id}.tsv",
    #         current_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta",
    #         next_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{next_chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta"
    #     params:
    #         next_chunk_id = lambda w: int(w.chunk_id) + 1,
    #         current_gfa = lambda wildcards, input: input.current_chunk_assembly.replace(".fasta", ".gfa"),
    #         next_gfa = lambda wildcards, input: input.next_chunk_assembly.replace(".fasta", ".gfa"),
    #     log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_find_candidate_paths_for_stitching.log"
    #     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_find_candidate_paths_for_stitching.benchmark.txt"
    #     resources:
    #         mem_mb=10,
    #         cores=1,
    #         slurm_partition="short"
    #     shell:
    #         """
    #         ## First chunk
    #         echo "Running first chunk: {wildcards.chunk_id}"
    #         {input.script_bin} --chunk-id {wildcards.chunk_id} --contig-tsv {input.assembly_contigs_minimizers} --gfa {params.current_gfa} \
    #             --fasta-output {output.current_chunk_candidate_fasta} --metadata-output {output.current_chunk_meta_tsv} \
    #             --percentile 0 --keep-full-threshold 0 --contig-type target --stats-output {output.current_chunk_stats_tsv} > {log} 2>&1
            
    #         echo ""
    #         echo "================================================"
    #         echo ""

    #         ## Next chunk
    #         echo "Running next chunk: {wildcards.next_chunk_id}"
    #         {input.script_bin} --chunk-id {wildcards.next_chunk_id} --contig-tsv {input.assembly_contigs_minimizers_next} --gfa {params.next_gfa} \
    #             --fasta-output {output.next_chunk_candidate_fasta} --metadata-output {output.next_chunk_meta_tsv} \
    #             --percentile 0 --keep-full-threshold 0 --contig-type query --stats-output {output.next_chunk_stats_tsv} >> {log} 2>&1
            
    #         """

    rule find_candidate_paths_for_stitching:
        output:
            current_chunk_candidate_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.seqs_{chunk_id}.fasta",
            next_chunk_candidate_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.seqs_{next_chunk_id}.fasta",
            current_chunk_candidate_contigs_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.candidate_contigs_{chunk_id}.tsv",
            next_chunk_candidate_contigs_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.candidate_contigs_{next_chunk_id}.tsv"
        input:
            script_bin="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/contig_filter_extract",
            # script_R="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/visualise_hits_dist.R",
            assembly_contigs_minimizers="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_contigs_minimizers_{chunk_id}.tsv",
            assembly_contigs_minimizers_next="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_contigs_minimizers_{next_chunk_id}.tsv",
            current_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta",
            next_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{next_chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta"
        params:
            next_chunk_id = lambda w: int(w.chunk_id) + 1,
            current_gfa = lambda wildcards, input: input.current_chunk_assembly.replace(".fasta", ".gfa"),
            next_gfa = lambda wildcards, input: input.next_chunk_assembly.replace(".fasta", ".gfa"),
            prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_find_candidate_paths_for_stitching.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_find_candidate_paths_for_stitching.benchmark.txt"
        resources:
            mem_mb=10,
            cores=1,
            slurm_partition="short"
        shell:
            """
            {input.script_bin} --chunk-ids {wildcards.chunk_id}_{wildcards.next_chunk_id} --target-tsv {input.assembly_contigs_minimizers} --query-tsv {input.assembly_contigs_minimizers_next} \
                --target-gfa {params.current_gfa} --query-gfa {params.next_gfa} --max-target-path-length 50000 --output-prefix {params.prefix}  > {log} 2>&1            
            """


    rule align_next_chunk_to_current_chunk:
        output:
            paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_chunk_overlaps.paf"
        input:
            current_chunk_candidate_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.seqs_{chunk_id}.fasta",
            next_chunk_candidate_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.seqs_{next_chunk_id}.fasta",
        params:
            next_chunk_id = lambda w: int(w.chunk_id) + 1,
            prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_align_next_chunk_to_current_chunk.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_align_next_chunk_to_current_chunk.benchmark.txt"
        threads: 2  # Use single thread for deterministic output
        resources:
            mem_mb=1000,
            cores=2,
            slurm_partition="short"
        shell:
            """
            # Using -t 1 ensures deterministic alignment output
            minimap2 -t {threads} -x asm5 -c {input.current_chunk_candidate_fasta} {input.next_chunk_candidate_fasta} > {output.paf}
            """

    rule generate_stitched_gfa:
        output:
            filtered_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_chunk_overlaps.filtered.paf",
            stitched_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.gfa",
            stats_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.stats.tsv",
            report="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.report.txt"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/find_paths_in_overlap.py",
            # plotting_script="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/plot_overlap_igv_style.py",
            overlap_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_chunk_overlaps.paf",
            current_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta",
            next_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{next_chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta",
            current_chunk_candidate_contigs_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.candidate_contigs_{chunk_id}.tsv",
            next_chunk_candidate_contigs_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.candidate_contigs_{next_chunk_id}.tsv"
        params:
            next_chunk_id = lambda w: int(w.chunk_id) + 1,
            current_gfa = lambda wildcards, input: input.current_chunk_assembly.replace(".fasta", ".gfa"),
            next_gfa = lambda wildcards, input: input.next_chunk_assembly.replace(".fasta", ".gfa"),
            prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_generate_stitched_gfa.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_generate_stitched_gfa.benchmark.txt"
        resources:
            mem_mb=10,
            cores=1,
            slurm_partition="short"
        shell:
            """
            python {input.script} --paf {input.overlap_paf} -g0 {params.current_gfa} -g1 {params.next_gfa} -c {wildcards.chunk_id}_{params.next_chunk_id} \
                -o {output.filtered_paf} -s {output.stitched_gfa} -t {output.stats_tsv} -c0 {input.current_chunk_candidate_contigs_tsv} -c1 {input.next_chunk_candidate_contigs_tsv} \
                --report {output.report} > {log} 2>&1
            """

    rule postprocess_stitched_assembly:
        output:
            stitched_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.fasta"
        input:
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            stitched_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.gfa"
        params:
            hg002_reference=config.get("HG002v1_1_ref"),
            next_chunk_id = lambda w: int(w.chunk_id) + 1,
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_postprocess_stitched_assembly.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_postprocess_stitched_assembly.benchmark.txt"
        threads: 1
        resources:
            mem_mb=20000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            # convert GFA to FASTA
            eval "$(micromamba shell hook --shell bash)"
            micromamba activate /private/home/kkyriaki/micromamba/envs/gfatools
            gfatools gfa2fa {input.stitched_gfa} > {output.stitched_assembly}
            
            # Minimap
            source /opt/miniconda/etc/profile.d/conda.sh
            conda activate base
            minimap2 -t {threads} -I 20G -cx asm10 -K 1M --eqx --cs {params.hg002_reference} {output.stitched_assembly} > {output.stitched_assembly}.paf
            
            # AnalyzePaf
            {input.analyzePaf_bin} \
                --input {output.stitched_assembly}.paf \
                --output {output.stitched_assembly}_analysepaf \
                --pixelsPerMb 100 --minAlignmentQuality 1 --minAlignmentLength 0

            # BAM for IGV
            minimap2 -t {threads} -I 20G -ax asm10 -K 1M --eqx --cs {params.hg002_reference} {output.stitched_assembly} | \\
                samtools view -bS - | samtools sort -@ {threads} -o {output.stitched_assembly}.bam && \\
                samtools index {output.stitched_assembly}.bam {output.stitched_assembly}.bai
            """

    # # As soon as all chunk pairs of a chromosome are stitched, gate the stitching
    # rule gate_stitching_completed_for_chromosome:
    #     output:
    #         gate_stitching_completed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/gates/stitching_completed.txt"
    #     input:
    #         stitched_gfas=expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.gfa", chromosome=wildcards.chromosome, p_k_c=P_K_C, chunk_id=CHUNKS, next_chunk_id=CHUNKS)
    #     resources:
    #         mem_mb=20000,
    #         cores=1,
    #         slurm_partition="short"
    #     shell:
    #         """
    #         mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}/gates
    #         echo "Stitching completed for chromosome {wildcards.chromosome} at $(date)" > {output.gate_stitching_completed}
    #         """

    rule combine_stitched_gfas_per_chromosome:
        output:
            merged_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/merged/{p_k_c}/{chromosome}_merged.gfa"
        input:
            stitched_gfas=lambda wildcards: get_chunk_pair_stitched_gfas(wildcards),
            script="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/create_combined_gfas.py"
        # params:
            # stitched_gfas=lambda wildcards: get_chunk_pair_stitched_gfas(wildcards)
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/merged/combine_stitched_gfas_per_chromosome_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/merged/combine_stitched_gfas_per_chromosome_{p_k_c}.benchmark.txt"
        resources:
            mem_mb=300,
            cores=1,
            slurm_partition="short"
        shell:
            """
            ## COMBINED STITCHED GFAS PER CHROMOSOME
            python {input.script} \
                -i {input.stitched_gfas} \
                -o results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}/merged/{wildcards.p_k_c} -p {wildcards.chromosome} > {log} 2>&1

            """

    rule postprocess_combined_assembly:
        output:
            merged_assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/merged/{p_k_c}/{chromosome}_merged.fasta"
        input:
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            merged_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/merged/{p_k_c}/{chromosome}_merged.gfa"
        params:
            hg002_reference=config["HG002v1_1_ref"]
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/merged/postprocess_combined_assembly_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/merged/postprocess_combined_assembly_{p_k_c}.benchmark.txt"
        threads: 4
        resources:
            mem_mb=20000,
            cores=4,
            slurm_partition="short"
        shell:
            """
            ## POSTPROCESS COMBINED ASSEMBLY
                ## convert GFA to FASTA
            eval "$(micromamba shell hook --shell bash)"
            micromamba activate /private/home/kkyriaki/micromamba/envs/gfatools
            gfatools gfa2fa {input.merged_assembly_gfa} > {output.merged_assembly_fasta}
            
                ## Minimap
            source /opt/miniconda/etc/profile.d/conda.sh
            conda activate base
            minimap2 -t {threads} -I 20G -cx asm10 -K 1M --eqx --cs {params.hg002_reference} {output.merged_assembly_fasta} > {output.merged_assembly_fasta}.paf
            
                ## AnalyzePaf
            {input.analyzePaf_bin} \
                --input {output.merged_assembly_fasta}.paf \
                --output {output.merged_assembly_fasta}_analysepaf \
                --pixelsPerMb 100 --minAlignmentQuality 1 --minAlignmentLength 0

                ## BAM for IGV
            minimap2 -t {threads} -I 20G -ax asm10 -K 1M --eqx --cs {params.hg002_reference} {output.merged_assembly_fasta} | \\
                samtools view -bS - | samtools sort -@ {threads} -o {output.merged_assembly_fasta}.bam && \\
                samtools index {output.merged_assembly_fasta}.bam {output.merged_assembly_fasta}.bai

            """

    rule align_chromosome_assembly_to_reference_for_accuracy_assessment:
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
            merged_shasta_assembly_of_chromosome="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/merged/{p_k_c}/{chromosome}_merged.fasta"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/align_chromosome_assembly_to_reference_for_accuracy_assessment_{asm_preset}_{p_k_c}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/align_chromosome_assembly_to_reference_for_accuracy_assessment_{asm_preset}_{p_k_c}.log"
        threads: 4
        resources:
            mem_mb=10000,
            disk_mb=10000,
            cores=4,
            slurm_partition="medium"
        shell:
            """
            minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs --secondary=no {input.mat_hg002_reference} {input.merged_shasta_assembly_of_chromosome} > {output.mat_paf}
            {input.analyzePaf_bin} \
                --input {output.mat_paf} \
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}/assembly_alignment/{wildcards.p_k_c}/{wildcards.sample_id}_{wildcards.region_id}_ZOOMED_shasta_to_hg002_MAT_minimap_{wildcards.asm_preset} \
                --pixelsPerMb 30 --minAlignmentQuality 1 --minAlignmentLength 1 > {log} 2>&1
            

            minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs --secondary=no {input.pat_hg002_reference} {input.merged_shasta_assembly_of_chromosome} > {output.pat_paf}
            {input.analyzePaf_bin} \
                --input {output.pat_paf} \
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}/assembly_alignment/{wildcards.p_k_c}/{wildcards.sample_id}_{wildcards.region_id}_ZOOMED_shasta_to_hg002_PAT_minimap_{wildcards.asm_preset} \
                --pixelsPerMb 30 --minAlignmentQuality 1 --minAlignmentLength 1 > {log} 2>&1


            minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs --secondary=no {input.hg002_reference} {input.merged_shasta_assembly_of_chromosome} > {output.both_to_both_paf}
            {input.analyzePaf_bin} \
                --input {output.both_to_both_paf} \
                --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{wildcards.chromosome}/assembly_alignment/{wildcards.p_k_c}/{wildcards.sample_id}_{wildcards.region_id}_ZOOMED_shasta_to_hg002_minimap_{wildcards.asm_preset} \
                --pixelsPerMb 30 --minAlignmentQuality 0 --minAlignmentLength 1 > {log} 2>&1
            """

    rule combine_chromosome_merged_gfas_into_one_gfa:
        output:
            combined_merged_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.gfa"
        input:
            merged_assembly_gfas=lambda wildcards: expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/merged/{p_k_c}/{chromosome}_merged.gfa", 
                                          k=wildcards.k, ds=wildcards.ds, sample_id=wildcards.sample_id, region_id=wildcards.region_id, p_k_c=wildcards.p_k_c, chromosome=CHROMOSOMES_TO_STITCH)
        resources:
            mem_mb=10000,
            cores=1,
            slurm_partition="medium"
        shell:
            """
            echo "Combining chromosome merged GFA files into one GFA file..."
            cat {input.merged_assembly_gfas} > {output.combined_merged_assembly_gfa}
            """

    rule generate_whole_genome_assembly_noSequence_gfa:
        output:
            whole_genome_assembly_noSequence_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.noSequence.gfa"
        input:
            combined_merged_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.gfa"
        params:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/scripts/gfa_to_noSequence.py"
        resources:
            mem_mb=10,
            cores=1,
            slurm_partition="short"
        shell:
            """
            python {params.script} {input.combined_merged_assembly_gfa} {output.whole_genome_assembly_noSequence_gfa}
            """

    rule postprocess_whole_genome_assembly:
        output:
            combined_merged_assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta"
        input:
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            combined_merged_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.gfa"
        params:
            hg002_reference=config["HG002v1_1_ref"]
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/postprocess_whole_genome_assembly_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/postprocess_whole_genome_assembly_{p_k_c}.benchmark.txt"
        threads: 64
        resources:
            mem_mb=50000,
            cores=64,
            slurm_partition="medium"
        shell:
            """
            ## convert GFA to FASTA
            eval "$(micromamba shell hook --shell bash)"
            micromamba activate /private/home/kkyriaki/micromamba/envs/gfatools
            gfatools gfa2fa {input.combined_merged_assembly_gfa} > {output.combined_merged_assembly_fasta}
            
            ## Minimap
            source /opt/miniconda/etc/profile.d/conda.sh
            conda activate base
            minimap2 -t {threads} -I 20G -cx asm10 -K 1M --eqx --cs {params.hg002_reference} {output.combined_merged_assembly_fasta} > {output.combined_merged_assembly_fasta}.paf

            ## AnalyzePaf
            {input.analyzePaf_bin} \
                --input {output.combined_merged_assembly_fasta}.paf \
                --output {output.combined_merged_assembly_fasta}_analysepaf \
                --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0
            """
    
    rule postprocess_whole_genome_assembly_get_bam_bai:
        output:
            combined_merged_assembly_bam="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta.bam",
            combined_merged_assembly_bai="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta.bai"
        input:
            combined_merged_assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta"
        params:
            hg002_reference=config["HG002v1_1_ref"]
        threads: 64
        resources:
            mem_mb=10000,
            cores=64,
            slurm_partition="medium"
        shell:
            """
            echo "Postprocessing whole genome assembly and getting BAM and BAI files..."
            minimap2 -t {threads} -I 20G -ax asm10 -K 1M --eqx --cs {params.hg002_reference} {input.combined_merged_assembly_fasta} | \\
                samtools view -bS - | samtools sort -@ {threads} -o {output.combined_merged_assembly_bam} && \\
                samtools index {output.combined_merged_assembly_bam} {output.combined_merged_assembly_bai}
            """

    # AUTOSOMES #
    rule combine_autosome_merged_gfas_into_one_gfa:
        output:
            combined_autosome_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_autosome_assembly_{p_k_c}.gfa"
        input:
            merged_assembly_gfas=lambda wildcards: expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/merged/{p_k_c}/{chromosome}_merged.gfa", 
                                        k=wildcards.k, ds=wildcards.ds, sample_id=wildcards.sample_id, region_id=wildcards.region_id, p_k_c=wildcards.p_k_c, chromosome=AUTOSOMES)
        resources:
            mem_mb=10000,
            cores=1,
            slurm_partition="medium"
        shell:
            """
            echo "Combining chromosome merged GFA files into one GFA file..."
            cat {input.merged_assembly_gfas} > {output.combined_autosome_assembly_gfa}
            """

    rule generate_autosome_assembly_noSequence_gfa:
        output:
            autosome_assembly_noSequence_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_autosome_assembly_{p_k_c}.noSequence.gfa"
        input:
            combined_autosome_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_autosome_assembly_{p_k_c}.gfa"
        params:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/scripts/gfa_to_noSequence.py"
        resources:
            mem_mb=10,
            cores=1,
            slurm_partition="short"
        shell:
            """
            python {params.script} {input.combined_autosome_assembly_gfa} {output.autosome_assembly_noSequence_gfa}
            """

    rule postprocess_autosome_assembly:
        output:
            combined_autosome_assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_autosome_assembly_{p_k_c}.fasta"
        input:
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            combined_autosome_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_autosome_assembly_{p_k_c}.gfa"
        params:
            hg002_reference=config["HG002v1_1_ref"]
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/postprocess_autosome_assembly_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/postprocess_autosome_assembly_{p_k_c}.benchmark.txt"
        threads: 64
        resources:
            mem_mb=50000,
            cores=64,
            slurm_partition="medium"
        shell:
            """
            ## convert GFA to FASTA
            eval "$(micromamba shell hook --shell bash)"
            micromamba activate /private/home/kkyriaki/micromamba/envs/gfatools
            gfatools gfa2fa {input.combined_autosome_assembly_gfa} > {output.combined_autosome_assembly_fasta}
            
            ## Minimap
            source /opt/miniconda/etc/profile.d/conda.sh
            conda activate base
            minimap2 -t {threads} -I 20G -cx asm10 -K 1M --eqx --cs {params.hg002_reference} {output.combined_autosome_assembly_fasta} > {output.combined_autosome_assembly_fasta}.paf

            ## AnalyzePaf
            {input.analyzePaf_bin} \
                --input {output.combined_autosome_assembly_fasta}.paf \
                --output {output.combined_autosome_assembly_fasta}_analysepaf \
                --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0

            ## BAM for IGV
            minimap2 -t {threads} -I 20G -ax asm10 -K 1M --eqx --cs {params.hg002_reference} {output.combined_autosome_assembly_fasta} | \\
                samtools view -bS - | samtools sort -@ {threads} -o {output.combined_autosome_assembly_fasta}.bam && \\
                samtools index {output.combined_autosome_assembly_fasta}.bam {output.combined_autosome_assembly_fasta}.bai
            """

    rule get_whole_genome_assembly_analysepaf_stats:
        output:
            combined_merged_assembly_paf_analysepaf_stats="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta_analysepaf_stats.tsv"
        input:
            combined_merged_assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/get_whole_genome_assembly_analysepaf_stats_{p_k_c}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/get_whole_genome_assembly_analysepaf_stats_{p_k_c}.log"
        resources:
            mem_mb=10000,
            cores=1,
            slurm_partition="medium"
        shell:
            """
            # analysePaf
            /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf \
                --input {input.combined_merged_assembly_fasta}.paf \
                --output {input.combined_merged_assembly_fasta}_analysepaf \
                --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0
            """

    rule get_whole_genome_assembly_coverage_stats:
        output:
            assembly_stats="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}_assembly_stats.tsv",
            assembly_stats_both_strands="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}_assembly_stats_both_strands.tsv",
            per_chrom_stats="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}_per_chrom.tsv",
            per_chrom_stats_both_strands="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}_per_chrom_both_strands.tsv",
            contig_details="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}_contig_details.tsv",
            contig_details_both_strands="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}_contig_details_both_strands.tsv",
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/calculate_alignment_n50s_new.py",
            combined_merged_assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta",
            reference_fai=config["HG002v1_1_ref_index"],
            censat_bed=config["HG002v1_1_censat_bed"],
        params:
            uncovered_bed_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}_uncovered",
            uncovered_bed_prefix_both_strands="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}_uncovered_both_strands",
            exclude_chroms="chrX,chrY,chrM",
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/get_whole_genome_assembly_coverage_stats_{p_k_c}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/get_whole_genome_assembly_coverage_stats_{p_k_c}.log"
        resources:
            mem_mb=1000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            python {input.script} \
                {input.combined_merged_assembly_fasta}.paf \
                -o {output.assembly_stats} \
                --reference-fai {input.reference_fai} \
                --censat-bed {input.censat_bed} \
                --exclude-chroms {params.exclude_chroms} \
                --per-chrom-stats {output.per_chrom_stats} \
                --uncovered-bed {params.uncovered_bed_prefix} \
                --contig-details {output.contig_details} \
                2> {log}
            
            python {input.script} \
                {input.combined_merged_assembly_fasta}.paf \
                -o {output.assembly_stats_both_strands} \
                --reference-fai {input.reference_fai} \
                --censat-bed {input.censat_bed} \
                --exclude-chroms {params.exclude_chroms} \
                --per-chrom-stats {output.per_chrom_stats_both_strands} \
                --uncovered-bed {params.uncovered_bed_prefix_both_strands} \
                --contig-details {output.contig_details_both_strands} \
                --both-strands \
                2>> {log}
            """


    ### REMOVE CENSAT ALIGNED CONTIGS FROM WHOLE GENOME ASSEMBLY ###
    if config.get("REMOVE_CENSAT_ALIGNED_CONTIGS", False):

        rule remove_censat_aligned_contigs_from_gfa:
            output:
                combined_merged_assembly_noCensatContigs_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.gfa",
                removed_contigs_list="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/removed_contigs_list_{p_k_c}.txt"
            input:
                generate_noCensatContigs_gfa="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/remove_censat_aligned_contigs_from_gfa.py",
                combined_merged_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.gfa",
                combined_merged_assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta",
                hg002_censat_bed=config["HG002v1_1_censat_bed"]
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/remove_censat_aligned_contigs_from_gfa_{p_k_c}.log"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/remove_censat_aligned_contigs_from_gfa_{p_k_c}.benchmark.txt"
            resources:
                mem_mb=10000,
                cores=1,
                slurm_partition="medium"
            shell:
                """
                ## Remove Censat aligned contigs from GFA
                python {input.generate_noCensatContigs_gfa} \
                    --bed {input.hg002_censat_bed} \
                    --paf {input.combined_merged_assembly_fasta}.paf \
                    --gfa {input.combined_merged_assembly_gfa} \
                    --out-gfa {output.combined_merged_assembly_noCensatContigs_gfa} \
                    --out-removed {output.removed_contigs_list} > {log} 2>&1
                """

        rule postprocess_whole_genome_assembly_noCensatContigs:
            output:
                combined_merged_assembly_noCensatContigs_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta"
            input:
                analyzePaf_bin=config["ANALYSEPAF"]["bin"],
                combined_merged_assembly_noCensatContigs_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.gfa"
            params:
                hg002_reference=config["HG002v1_1_ref"]
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/postprocess_whole_genome_assembly_noCensatContigs_{p_k_c}.log"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/postprocess_whole_genome_assembly_noCensatContigs_{p_k_c}.benchmark.txt"
            threads: 64
            resources:
                mem_mb=50000,
                cores=64,
                slurm_partition="medium"
            shell:
                """
                ## convert GFA to FASTA
                eval "$(micromamba shell hook --shell bash)"
                micromamba activate /private/home/kkyriaki/micromamba/envs/gfatools
                gfatools gfa2fa {input.combined_merged_assembly_noCensatContigs_gfa} > {output.combined_merged_assembly_noCensatContigs_fasta}
                
                ## Minimap
                source /opt/miniconda/etc/profile.d/conda.sh
                conda activate base
                minimap2 -t {threads} -I 20G -cx asm10 -K 1M --eqx --cs {params.hg002_reference} {output.combined_merged_assembly_noCensatContigs_fasta} > {output.combined_merged_assembly_noCensatContigs_fasta}.paf

                ## AnalyzePaf
                {input.analyzePaf_bin} \
                    --input {output.combined_merged_assembly_noCensatContigs_fasta}.paf \
                    --output {output.combined_merged_assembly_noCensatContigs_fasta}_analysepaf \
                    --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0
                """
        

        rule postprocess_whole_genome_assembly_noCensatContigs_get_bam_bai:
            output:
                combined_merged_assembly_noCensatContigs_bam="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta.bam",
                combined_merged_assembly_noCensatContigs_bai="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta.bai"
            input:
                combined_merged_assembly_noCensatContigs_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta"
            params:
                hg002_reference=config["HG002v1_1_ref"]
            threads: 64
            resources:
                mem_mb=10000,
                cores=64,
                slurm_partition="medium"
            shell:
                """
                echo "Postprocessing whole genome assembly no Censat aligned contigs and getting BAM and BAI files..."
                
                minimap2 -t {threads} -I 20G -ax asm10 -K 1M --eqx --cs {params.hg002_reference} {input.combined_merged_assembly_noCensatContigs_fasta} | \\
                    samtools view -bS - | samtools sort -@ {threads} -o {output.combined_merged_assembly_noCensatContigs_bam} && \\
                    samtools index {output.combined_merged_assembly_noCensatContigs_bam} {output.combined_merged_assembly_noCensatContigs_bai}
                """
        
        
        rule get_whole_genome_assembly_analysepaf_stats_noCensatContigs:
            output:
                combined_merged_assembly_noCensatContigs_paf_analysepaf_stats="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta_analysepaf_stats.tsv"
            input:
                combined_merged_assembly_noCensatContigs_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/get_whole_genome_assembly_analysepaf_stats_noCensatContigs_{p_k_c}.benchmark.txt"
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/get_whole_genome_assembly_analysepaf_stats_noCensatContigs_{p_k_c}.log"
            resources:
                mem_mb=10000,
                cores=1,
                slurm_partition="medium"
            shell:
                """
                # analysePaf
                /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf \
                    --input {input.combined_merged_assembly_noCensatContigs_fasta}.paf \
                    --output {input.combined_merged_assembly_noCensatContigs_fasta}_analysepaf \
                    --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0
                """

        rule get_whole_genome_assembly_pafAnalyzer_stats_noCensatContigs:
            output:
                combined_merged_assembly_noCensatContigs_paf_pafAnalyzer_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta_pafAnalyzer.csv",
                combined_merged_assembly_noCensatContigs_paf_pafAnalyzer_html="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta_pafAnalyzer.html",
                combined_merged_assembly_noCensatContigs_paf_pafAnalyzer_rejected="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta_pafAnalyzer_rejected.csv"
            input:
                pafAnalyzer_bin="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/pafAnalyzer/build/pafAnalyzer",
                combined_merged_assembly_noCensatContigs_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/get_whole_genome_assembly_pafAnalyzer_stats_noCensatContigs_{p_k_c}.benchmark.txt"
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/get_whole_genome_assembly_pafAnalyzer_stats_noCensatContigs_{p_k_c}.log"
            resources:
                mem_mb=100,
                cores=1,
                slurm_partition="medium"
            shell:
                """
                {input.pafAnalyzer_bin} \
                    -i {input.combined_merged_assembly_noCensatContigs_fasta}.paf \
                    -o {input.combined_merged_assembly_noCensatContigs_fasta}_pafAnalyzer \
                    --pixelsPerMb 10
                """
        
        rule plot_whole_genome_assembly_pafAnalyzer_plots_noCensatContigs:
            output:
                combined_merged_assembly_noCensatContigs_paf_pafAnalyzer_qplots="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta_pafAnalyzer_qplots.pdf"
            input:
                script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/assemblyQ_plots.R",
                combined_merged_assembly_noCensatContigs_paf_pafAnalyzer_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta_pafAnalyzer.csv"
            resources:
                mem_mb=10,
                cores=1,
                slurm_partition="short"
            shell:
                """
                Rscript {input.script} -i {input.combined_merged_assembly_noCensatContigs_paf_pafAnalyzer_csv} -o {output.combined_merged_assembly_noCensatContigs_paf_pafAnalyzer_qplots}
                """

    ## WITHOUT REMOVING CENSAT ALIGNED CONTIGS ###
    else:

        rule get_whole_genome_assembly_pafAnalyzer_stats:
            output:
                combined_merged_assembly_paf_pafAnalyzer_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta_pafAnalyzer.csv",
                combined_merged_assembly_paf_pafAnalyzer_html="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta_pafAnalyzer.html",
                combined_merged_assembly_paf_pafAnalyzer_rejected="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta_pafAnalyzer_rejected.csv"
            input:
                pafAnalyzer_bin="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/pafAnalyzer/build/pafAnalyzer",
                combined_merged_assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/get_whole_genome_assembly_pafAnalyzer_stats_{p_k_c}.benchmark.txt"
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/get_whole_genome_assembly_pafAnalyzer_stats_{p_k_c}.log"
            resources:
                mem_mb=100,
                cores=1,
                slurm_partition="medium"
            shell:
                """
                {input.pafAnalyzer_bin} \
                    -i {input.combined_merged_assembly_fasta}.paf \
                    -o {input.combined_merged_assembly_fasta}_pafAnalyzer \
                    --pixelsPerMb 10
                """
        
        rule plot_whole_genome_assembly_pafAnalyzer_plots:
            output:
                combined_merged_assembly_paf_pafAnalyzer_qplots="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta_pafAnalyzer_qplots.pdf"
            input:
                script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/assemblyQ_plots.R",
                combined_merged_assembly_paf_pafAnalyzer_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta_pafAnalyzer.csv"
            resources:
                mem_mb=10,
                cores=1,
                slurm_partition="short"
            shell:
                """
                Rscript {input.script} -i {input.combined_merged_assembly_paf_pafAnalyzer_csv} -o {output.combined_merged_assembly_paf_pafAnalyzer_qplots}
                """

if GENERATE_PSEUDOHAPLOTYPES:
    rule generate_pseudohaplotypes:
        output:
            pseudo_hap1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap1.fasta",
            pseudo_hap2_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap2.fasta",
            pseudo_pseudohaplotypes_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_pseudohaplotypes.tsv",
            pseudo_ploidy_assignments_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_ploidy_assignments.tsv"
        input:
            combined_merged_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.gfa"
        params:
            script="/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/assembler/pseudohaps.py",
            output_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo",
            chunk_points_tsv=config['CHUNK_POINT_FINDING']['tsv']
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/generate_pseudohaplotypes_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/generate_pseudohaplotypes_{p_k_c}.benchmark.txt"
        resources:
            mem_mb=10000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            python {params.script} {input.combined_merged_assembly_gfa} -c {params.chunk_points_tsv} -o {params.output_prefix} > {log} 2>&1
            """
