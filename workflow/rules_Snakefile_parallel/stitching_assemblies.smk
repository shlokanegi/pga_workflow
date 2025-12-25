# --------- PGA workflow with raw reads --------- #

# At the top is pga.smk
def get_chain_bounds_for_overlapping_region_between_adjacent_chunks(wildcards):
    current_chromosome = wildcards.chromosome
    chunk_id = int(wildcards.chunk_id)
    next_chunk_id = int(wildcards.next_chunk_id)
    
    end_node_of_chunk = chunk_df.loc[chunk_id, 'end_node']
    orient=chunk_df.loc[chunk_id, 'start_orientation']
    start_node_of_next_chunk = chunk_df.loc[next_chunk_id, 'start_node']

    return f"{start_node_of_next_chunk}:0:{orient}-{end_node_of_chunk}:0:{orient}"

# Create a dictionary of chunks per chromosome {chromosome: [chunk1, chunk2, ...]}
chunks_per_chromosome = {}
for chromosome in CHROMOSOMES:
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
for chromosome in CHROMOSOMES:
    for chunk_id in chunks_per_chromosome[chromosome]:
        if chunk_id + 1 in chunks_per_chromosome[chromosome]:
            if chromosome not in chunk_pairs_per_chromosome:
                chunk_pairs_per_chromosome[chromosome] = []
            chunk_pairs_per_chromosome[chromosome].append((chunk_id, chunk_id + 1))

CHUNK_PAIRS_TO_STITCH = [
    pairs
    for pairs_list in chunk_pairs_per_chromosome.values() 
    for pairs in pairs_list
]


if config.get("ASSEMBLE_CHUNKS") and config.get("STITCH_CHUNKS_PER_CHROMOSOME"):        
    rule extract_graph_unique_minimizers_for_ovlp_region:
        output:
            graph_minimizers="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{chunk_id}_{next_chunk_id}_graph_unique_minimizers_for_ovlp_region.tsv"
        input:
            minimizer_finding_bin="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/bin/minimizer_inspector",
            sampled_gbz = "results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz"
        params:
            next_chunk_id = lambda wildcards: int(wildcards.chunk_id) + 1,
            sampled_min = lambda wildcards, input: input.sampled_gbz.replace(".gbz", ".longread.withzip.min"),
            ovlp_region_bounds = lambda wildcards: get_chain_bounds_for_overlapping_region_between_adjacent_chunks(wildcards)
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{chunk_id}_{next_chunk_id}_graph_unique_minimizers_for_ovlp_region.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{chunk_id}_{next_chunk_id}_graph_unique_minimizers_for_ovlp_region.benchmark.txt"
        resources:
            mem_mb=40000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            export LD_LIBRARY_PATH=/private/home/shnegi/local/lib:$LD_LIBRARY_PATH
            {input.minimizer_finding_bin} --min {params.sampled_min} --gbz {input.sampled_gbz} --node-walk {params.ovlp_region_bounds} --output {output.graph_minimizers} > {log} 2>&1
            """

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


    rule find_candidate_paths_for_stitching:
        output:
            current_chunk_candidate_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{chunk_id}.fasta",
            next_chunk_candidate_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{next_chunk_id}.fasta",
            current_chunk_meta_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{chunk_id}.meta.tsv",
            next_chunk_meta_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{next_chunk_id}.meta.tsv",
        input:
            script_bin="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/contig_filter_extract",
            script_R="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/visualise_hits_dist.R",
            assembly_contigs_minimizers="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_contigs_minimizers_{chunk_id}.tsv",
            assembly_contigs_minimizers_next="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_contigs_minimizers_{next_chunk_id}.tsv",
            current_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta",
            next_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{next_chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta"
        params:
            next_chunk_id = lambda w: int(w.chunk_id) + 1,
            current_gfa = lambda wildcards, input: input.current_chunk_assembly.replace(".fasta", ".gfa"),
            next_gfa = lambda wildcards, input: input.next_chunk_assembly.replace(".fasta", ".gfa"),
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_find_candidate_paths_for_stitching.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_find_candidate_paths_for_stitching.benchmark.txt"
        resources:
            mem_mb=50,
            cores=1,
            slurm_partition="short"
        shell:
            """
            ## First chunk
            echo "Running first chunk: {wildcards.chunk_id}"
            {input.script_bin} --chunk-id {wildcards.chunk_id} --contig-tsv {input.assembly_contigs_minimizers} --gfa {params.current_gfa} \
                --fasta-output {output.current_chunk_candidate_fasta} --metadata-output {output.current_chunk_meta_tsv} \
                --iqr 3 --keep-full-threshold 0 > {log} 2>&1
            
            echo ""
            echo "================================================"
            echo ""

            ## Next chunk
            echo "Running next chunk: {wildcards.next_chunk_id}"
            {input.script_bin} --chunk-id {wildcards.next_chunk_id} --contig-tsv {input.assembly_contigs_minimizers_next} --gfa {params.next_gfa} \
                --fasta-output {output.next_chunk_candidate_fasta} --metadata-output {output.next_chunk_meta_tsv} \
                --iqr 3 --keep-full-threshold 0 >> {log} 2>&1
            
            """

    rule align_next_chunk_to_current_chunk:
        output:
            paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_chunk_overlaps.paf"
        input:
            current_chunk_candidate_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{chunk_id}.fasta",
            next_chunk_candidate_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{next_chunk_id}.fasta",
        params:
            next_chunk_id = lambda w: int(w.chunk_id) + 1,
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_align_next_chunk_to_current_chunk.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_align_next_chunk_to_current_chunk.benchmark.txt"
        threads: 2
        resources:
            mem_mb=200,
            cores=2,
            slurm_partition="short"
        shell:
            """
            minimap2 -t {threads} -x asm10 -c {input.current_chunk_candidate_fasta} {input.next_chunk_candidate_fasta} > {output.paf}
            """

    rule generate_stitched_gfa:
        output:
            filtered_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_chunk_overlaps.filtered.paf",
            stitched_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.gfa",
            # plot_filtered_paths="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_filtered_paths_overlap_plot.png"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/find_paths_in_overlap.py",
            plotting_script="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/plot_overlap_igv_style.py",
            overlap_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_chunk_overlaps.paf",
            current_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta",
            next_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{next_chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta",
        params:
            next_chunk_id = lambda w: int(w.chunk_id) + 1,
            current_gfa = lambda wildcards, input: input.current_chunk_assembly.replace(".fasta", ".gfa"),
            next_gfa = lambda wildcards, input: input.next_chunk_assembly.replace(".fasta", ".gfa"),
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_generate_stitched_gfa.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_generate_stitched_gfa.benchmark.txt"
        resources:
            mem_mb=10,
            cores=1,
            slurm_partition="short"
        shell:
            """
            python {input.script} \
                --paf {input.overlap_paf} \
                -g0 {params.current_gfa} \
                -g1 {params.next_gfa} \
                -c {wildcards.chunk_id}_{params.next_chunk_id} \
                -o {output.filtered_paf} \
                -s {output.stitched_gfa} > {log} 2>&1
            """

            # python {input.plotting_script} {output.filtered_paf} --chunk0-gfa {params.stitched_gfa} --output {output.plot_filtered_paths} >> {log} 2>&1

    # rule align_next_chunk_to_current_chunk:
    #     output:
    #         paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_chunk_overlaps.paf",
    #         tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_overlap_boundary.tsv",
    #         plot="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_overlap_plot.png"
    #     input:
    #         script="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/find_overlap_boundary.py",
    #         plotting_script="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/plot_overlap_igv_style.py",
    #         current_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta",
    #         current_chunk_candidate_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_contigs_{chunk_id}.fasta",
    #         next_chunk_candidate_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_contigs_{next_chunk_id}.fasta"
    #     params:
    #         next_chunk_id = lambda w: int(w.chunk_id) + 1,
    #         current_gfa = lambda wildcards, input: input.current_chunk_assembly.replace(".fasta", ".gfa")
    #     log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_align_next_chunk_to_current_chunk.log"
    #     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_align_next_chunk_to_current_chunk.benchmark.txt"
    #     threads: 2
    #     resources:
    #         mem_mb=200,
    #         cores=2,
    #         slurm_partition="short"
    #     shell:
    #         """
    #         # Align next chunk to current chunk
    #         minimap2 -t {threads} -x asm10 -c {input.current_chunk_candidate_fasta} {input.next_chunk_candidate_fasta} > {output.paf}

    #         # Compute overlap boundary TSV
    #         python {input.script} {output.paf} --keep-primary-only --output {output.tsv} > {log} 2>&1

    #         # Visualize overlap
    #         python {input.plotting_script} {output.paf} --chunk0-gfa {params.current_gfa} --output {output.plot} >> {log} 2>&1
    #         """

    # rule perform_stitching:
    #     output:
    #         stitched_def_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitch_definition.json",
    #         stitched_summary_txt="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitch_summary.txt",
    #         stitched_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.gfa"
    #     input:
    #         compute_stitch_script="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/compute_stitch.py",
    #         perform_stitching_script="/private/groups/migalab/shnegi/vg_anchors_project/gbwtgraph/scripts/stitch_gfas.py",
    #         overlap_boundary="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_overlap_boundary.tsv",
    #         current_chunk_candidate_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_contigs_{chunk_id}.fasta",
    #         next_chunk_candidate_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_contigs_{next_chunk_id}.fasta",
    #         current_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta",
    #         next_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{next_chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta",
    #         paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_chunk_overlaps.paf",
    #     params:
    #         next_chunk_id = lambda w: int(w.chunk_id) + 1,
    #         current_gfa = lambda wildcards, input: input.current_chunk_assembly.replace(".fasta", ".gfa"),
    #         next_gfa = lambda wildcards, input: input.next_chunk_assembly.replace(".fasta", ".gfa"),
    #     log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_perform_stitching.log"
    #     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_perform_stitching.benchmark.txt"
    #     resources:
    #         mem_mb=10,
    #         cores=1,
    #         slurm_partition="short"
    #     shell:
    #         """
    #         # Compute stitching
    #         python {input.compute_stitch_script} \
    #             --overlap-tsv {input.overlap_boundary} \
    #             --chunk0-fasta {input.current_chunk_candidate_fasta} \
    #             --chunk1-fasta {input.next_chunk_candidate_fasta} \
    #             --paf {input.paf} \
    #             --output {output.stitched_def_json} \
    #             --summary {output.stitched_summary_txt} > {log} 2>&1

    #         # Perform stitching
    #         python {input.perform_stitching_script} \
    #             --stitch {output.stitched_def_json} \
    #             --chunk0-gfa {params.current_gfa} \
    #             --chunk1-gfa {params.next_gfa} \
    #             --output {output.stitched_gfa} >> {log} 2>&1
    #         """


    rule postprocess_stitched_assembly:
        output:
            stitched_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.fasta"
        input:
            stitched_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.gfa"
        params:
            hg002_reference="/private/groups/migalab/kkyriaki/references/unziped/hg002v1.0.1.fasta",
            next_chunk_id = lambda w: int(w.chunk_id) + 1,
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_postprocess_stitched_assembly.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_postprocess_stitched_assembly.benchmark.txt"
        threads: 4
        resources:
            mem_mb=20000,
            cores=4,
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
            /private/groups/migalab/shnegi/vg_anchors_project/analyzePaf \
                --input {output.stitched_assembly}.paf \
                --output {output.stitched_assembly}_analysepaf \
                --pixelsPerMb 100 --minAlignmentQuality 1 --minAlignmentLength 0

            # BAM for IGV
            minimap2 -t {threads} -I 20G -ax asm10 -K 1M --eqx --cs {params.hg002_reference} {output.stitched_assembly} | \\
                samtools view -bS - | samtools sort -@ {threads} -o {output.stitched_assembly}.bam && \\
                samtools index {output.stitched_assembly}.bam {output.stitched_assembly}.bai
            """
