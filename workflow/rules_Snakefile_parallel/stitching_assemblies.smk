# --------- PGA workflow with raw reads --------- #

# Per-sample chunk metadata now lives in helpers.smk
# (chunks_per_chromosome_for / chunk_pairs_per_chromosome_for / etc.).
# These helpers are called from input/params functions which receive
# `wildcards` and therefore can be resolved per-sample, lazily, after the
# `run_chunk_point_finding` checkpoint has run for that sample.


def get_chain_bounds_for_overlapping_region_between_adjacent_chunks(wildcards):
    """Get the chain bounds for the overlapping region between adjacent chunks."""
    chunk_id = int(wildcards.chunk_id)
    next_chunk_id = int(wildcards.next_chunk_id)
    df = get_chunk_df_for_sample(wildcards.sample_id, wildcards.k, wildcards.ds)

    end_node_of_chunk = df.loc[chunk_id, "end_node"]
    orient = df.loc[chunk_id, "start_orientation"]
    start_node_of_next_chunk = df.loc[next_chunk_id, "start_node"]

    return f"{start_node_of_next_chunk}:0:{orient}-{end_node_of_chunk}:0:{orient}"


def _chunk_pairs_for_chromosome(wildcards):
    """Return the list of (chunk_id, next_chunk_id) pairs for this sample on
    the wildcard's chromosome (skip-chr filtered)."""
    # Force the chunking checkpoint to run for this sample first.
    checkpoints.run_chunk_point_finding.get(
        sample_id=wildcards.sample_id, k=wildcards.k, ds=wildcards.ds
    )
    pairs = chunk_pairs_per_chromosome_for(
        wildcards.sample_id, wildcards.k, wildcards.ds
    )
    return pairs.get(wildcards.chromosome, [])


def get_chunk_pair_stitched_gfas(wildcards):
    """Get the stitched GFA files for all chunk pairs in the current chromosome."""
    current_chromosome = wildcards.chromosome
    chunk_pairs_in_current_chromosome = _chunk_pairs_for_chromosome(wildcards)
    stitched_gfas_in_current_chromosome = []

    for chunk_id, next_chunk_id in chunk_pairs_in_current_chromosome:
        stitched_gfa = (
            f"results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/"
            f"{wildcards.region_id}/combined/{current_chromosome}/stitched/"
            f"{wildcards.p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.gfa"
        )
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

    # NEW anchor-based stitching: replaces extract_graph_unique_minimizers_for_ovlp_region,
    # find_assembly_contigs_with_ovlp_minimizers, find_candidate_paths_for_stitching,
    # align_next_chunk_to_current_chunk, and generate_stitched_gfa (all commented out above).
    rule anchor_stitch_chunk_pair:
        output:
            stitched_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.gfa",
            stitch_stats="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.anchor_stats.tsv"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/tailor/scripts/anchor_stitch.py",
            current_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta",
            next_chunk_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{next_chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta"
        params:
            next_chunk_id=lambda w: int(w.chunk_id) + 1,
            current_shasta_dir=lambda w: f"results_hs/hs-{w.k}{w.ds}/{w.sample_id}/{w.region_id}/{w.chunk_id}/shasta/ShastaRun_{w.p_k_c}",
            next_shasta_dir=lambda w: f"results_hs/hs-{w.k}{w.ds}/{w.sample_id}/{w.region_id}/{w.next_chunk_id}/shasta/ShastaRun_{w.p_k_c}",
            # Drop candidate contig pairs sharing fewer walks than this (filters incidental
            # single-anchor bubble-entry pairs that produce spurious stitched contigs).
            min_pair_shared=config.get("ANCHOR_STITCH", {}).get("min_pair_shared", 3),
            # Drop non-stitched contigs whose fraction of shared-walk anchors >= this.
            # These sit almost entirely in the overlap region and would otherwise be
            # passed through as redundant copies of the stitched contigs.
            min_lonely_shared_frac=config.get("ANCHOR_STITCH", {}).get("min_lonely_shared_frac", 0.5)
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_anchor_stitch.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_anchor_stitch.benchmark.txt"
        resources:
            mem_mb=4000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            python {input.script} \
                --chunk {wildcards.chunk_id}={params.current_shasta_dir} \
                --chunk {wildcards.next_chunk_id}={params.next_shasta_dir} \
                --min-pair-shared {params.min_pair_shared} \
                --min-lonely-shared-frac {params.min_lonely_shared_frac} \
                --stitch-gfa {output.stitched_gfa} \
                --stitch-stats {output.stitch_stats} > {log} 2>&1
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
            mem_mb=100000,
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

    ################################################################################
    # Clip censats from PGA assembly PAF
    ################################################################################
    rule clip_censats_from_pga_assembly_paf:
        output:
            censat_clipped_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta.paf_censat_clipped.paf"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/clip_censats_from_paf.py",
            pga_assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta",
            censat_bed=config["HG002v1_1_censat_bed"]
        params:
            skip_chroms=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if SKIP_CHROMOSOMES else ""
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/clip_censats_from_pga_assembly_paf_{p_k_c}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/clip_censats_from_pga_assembly_paf_{p_k_c}.log"
        resources:
            mem_mb=1000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            python {input.script} {input.pga_assembly_fasta}.paf {input.censat_bed} -o {output.censat_clipped_paf} {params.skip_chroms} > {log} 2>&1
            """
        
    if config.get("RUN_SV_DEBUGGING"):
        rule get_svs_from_pga_assembly_paf_against_hg002:
            output:
                svs_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta.paf_censat_clipped.svs.all.tsv"
            input:
                script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/call_svs_from_paf.py",
                censat_clipped_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta.paf_censat_clipped.paf"
            resources:
                mem_mb=1000,
                cores=1,
                slurm_partition="short"
            shell:
                """
                outdir=$(dirname {output.svs_tsv})
                prefix="$outdir/$(basename {input.censat_clipped_paf} .paf)"

                python {input.script} {input.censat_clipped_paf} -o "$prefix" --min-size 1 --ref-name hg002v1.1
                """

        rule get_svs_from_pga_assembly_paf_against_hg002_unfiltered:
            output:
                svs_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.svs.all.tsv"
            input:
                script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/call_svs_from_paf_w_censat_removal.py",
                whole_genome_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta"
            resources:
                mem_mb=1000,
                cores=1,
                slurm_partition="short"
            shell:
                """
                outdir=$(dirname {output.svs_tsv})
                prefix="$outdir/$(basename {input.whole_genome_assembly} .fasta)"

                python {input.script} {input.whole_genome_assembly}.paf -o "$prefix" --min-size 1 --ref-name hg002v1.1 \
                    --chunks-tsv /private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/snarl_tree_builder_cpp/chunk_points_t80k_m35k_d50_D75_noCENT5000kb_v1000_test_skip10.tsv \
                    --censat-bed /private/groups/migalab/shnegi/vg_anchors_project/references/hg002v1.1.cenSatv2.0.bed --censat-flank 0
                """

    rule get_censat_clipped_pga_assembly_analysepaf_stats:
        output:
            censat_clipped_pga_assembly_paf_analysepaf_stats="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta.paf_censat_clipped.paf_analysepaf_stats.tsv"
        input:
            censat_clipped_pga_assembly_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta.paf_censat_clipped.paf"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/get_censat_clipped_pga_assembly_analysepaf_stats_{p_k_c}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/get_censat_clipped_pga_assembly_analysepaf_stats_{p_k_c}.log"
        resources:
            mem_mb=1000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            # analysePaf
            /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf \
                --input {input.censat_clipped_pga_assembly_paf} \
                --output {input.censat_clipped_pga_assembly_paf}_analysepaf \
                --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0
            """

    ################################################################################
    # Get coverage stats for PGA assembly
    ################################################################################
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

if GENERATE_PSEUDOHAPLOTYPES:
    # rule generate_pseudohaplotypes:
    #     output:
    #         pseudo_hap1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap1.fasta",
    #         pseudo_hap2_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap2.fasta",
    #         pseudo_pseudohaplotypes_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_pseudohaplotypes.tsv",
    #         pseudo_ploidy_assignments_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_ploidy_assignments.tsv"
    #     input:
    #         combined_merged_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.gfa"
    #     params:
    #         script="/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/assembler/pseudohaps_updated.py",
    #         output_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo",
    #         chunk_points_tsv=lambda wc: get_output_file_name_for_chunking_tsv().format(
    #             sample_id=wc.sample_id, k=wc.k, ds=wc.ds
    #         )
    #     log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/generate_pseudohaplotypes_{p_k_c}.log"
    #     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/generate_pseudohaplotypes_{p_k_c}.benchmark.txt"
    #     resources:
    #         mem_mb=10000,
    #         cores=1,
    #         slurm_partition="short"
    #     shell:
    #         """
    #         python {params.script} {input.combined_merged_assembly_gfa} -c {params.chunk_points_tsv} -o {params.output_prefix} > {log} 2>&1
    #         """

    # Step 1: compute anchor/snarl sibling relationships (the expensive half;
    # loads Shasta anchor data per chunk). Produces the sibling TSV consumed by
    # the build step below.
    rule generate_pseudohaplotype_siblings:
        output:
            pseudo_sibling_contigs_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_sibling_contigs.tsv"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/assembler/pseudohaps_siblings.py",
            combined_merged_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.gfa"
        params:
            output_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo",
            chunk_points_tsv=lambda wc: get_output_file_name_for_chunking_tsv().format(
                sample_id=wc.sample_id, k=wc.k, ds=wc.ds
            ),
            pipeline_config="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/config_ontR10_60x.yaml",
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/generate_pseudohaplotype_siblings_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/generate_pseudohaplotype_siblings_{p_k_c}.benchmark.txt"
        resources:
            mem_mb=10000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            python {input.script} {input.combined_merged_assembly_gfa} \
                -c {params.chunk_points_tsv} \
                -o {params.output_prefix} \
                --config {params.pipeline_config} \
                > {log} 2>&1
            """

    # Step 2: build hap1/hap2 from the GFA + precomputed sibling TSV. Does not
    # touch the Shasta anchor data, so it is cheap to re-run on its own.
    rule generate_pseudohaplotypes:
        output:
            pseudo_hap1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap1.fasta",
            pseudo_hap2_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap2.fasta",
            pseudo_pseudohaplotypes_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_pseudohaplotypes.tsv",
            pseudo_ploidy_assignments_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_ploidy_assignments.tsv",
            pseudo_hap1_contigs_bandage_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap1_contigs.bandage.csv",
            pseudo_hap2_contigs_bandage_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap2_contigs.bandage.csv",
            pseudo_alt_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_alt.fasta",
            pseudo_alt_contigs_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_alt_contigs.tsv"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/assembler/pseudohaps_build.py",
            combined_merged_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.gfa",
            pseudo_sibling_contigs_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_sibling_contigs.tsv"
        params:
            output_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo",
            chunk_points_tsv=lambda wc: get_output_file_name_for_chunking_tsv().format(
                sample_id=wc.sample_id, k=wc.k, ds=wc.ds
            ),
            pipeline_config="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/config_ontR10_60x.yaml",
            alt_flank_bp=config.get("PSEUDOHAP", {}).get("alt_flank_bp", 50),
            alt_min_len=config.get("PSEUDOHAP", {}).get("alt_min_len", 0),
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/generate_pseudohaplotypes_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/generate_pseudohaplotypes_{p_k_c}.benchmark.txt"
        resources:
            mem_mb=10000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            python {input.script} {input.combined_merged_assembly_gfa} \
                -c {params.chunk_points_tsv} \
                -o {params.output_prefix} \
                -s {input.pseudo_sibling_contigs_tsv} \
                --config {params.pipeline_config} \
                --alt-flank-bp {params.alt_flank_bp} \
                --alt-min-len {params.alt_min_len} \
                > {log} 2>&1
            """
