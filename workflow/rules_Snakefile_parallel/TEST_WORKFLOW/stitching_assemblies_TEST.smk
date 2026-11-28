# --------- Stitching assemblies workflow --------- #
# Uses CHUNK_DFS and CHUNKS_PER_SAMPLE loaded per-sample in the Snakefile.

def get_chain_bounds_for_overlapping_region_between_adjacent_chunks(wildcards):
    """Get the chain bounds for the overlapping region between adjacent chunks."""
    df = CHUNK_DFS[wildcards.sample_id]
    chunk_id = int(wildcards.chunk_id)
    next_chunk_id = int(wildcards.next_chunk_id)

    end_node_of_chunk = df.loc[chunk_id, 'end_node']
    orient = df.loc[chunk_id, 'start_orientation']
    start_node_of_next_chunk = df.loc[next_chunk_id, 'start_node']

    return f"{start_node_of_next_chunk}:0:{orient}-{end_node_of_chunk}:0:{orient}"


# Build per-sample chunk-to-chromosome mappings and chunk pairs for stitching
_chunks_per_chromosome = {}       # sample_id -> {chromosome: [chunk_ids]}
_chunk_pairs_per_chromosome = {}  # sample_id -> {chromosome: [(chunk_id, next_chunk_id)]}

for _sid in SAMPLE_IDS:
    _chunks_per_chromosome[_sid] = {}
    for index, row in CHUNK_DFS[_sid].iterrows():
        chromosome = row['path_name'].split("#")[2]
        if chromosome not in _chunks_per_chromosome[_sid]:
            _chunks_per_chromosome[_sid][chromosome] = []
        _chunks_per_chromosome[_sid][chromosome].append(index)

    _chunk_pairs_per_chromosome[_sid] = {}
    for chromosome in CHROMOSOMES_TO_STITCH:
        if chromosome not in _chunks_per_chromosome[_sid]:
            continue
        for chunk_id in _chunks_per_chromosome[_sid][chromosome]:
            if chunk_id + 1 in _chunks_per_chromosome[_sid][chromosome]:
                if chromosome not in _chunk_pairs_per_chromosome[_sid]:
                    _chunk_pairs_per_chromosome[_sid][chromosome] = []
                _chunk_pairs_per_chromosome[_sid][chromosome].append((chunk_id, chunk_id + 1))


def get_chunk_pair_stitched_gfas(wildcards):
    """Get the stitched GFA files for all chunk pairs in the current chromosome."""
    sid = wildcards.sample_id
    current_chromosome = wildcards.chromosome
    chunk_pairs = _chunk_pairs_per_chromosome[sid].get(current_chromosome, [])
    stitched_gfas = []

    for chunk_id, next_chunk_id in chunk_pairs:
        stitched_gfa = f"results_hs/hs-{wildcards.k}{wildcards.ds}/{sid}/{wildcards.region_id}/combined/{current_chromosome}/stitched/{wildcards.p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.gfa"
        stitched_gfas.append(stitched_gfa)

    return stitched_gfas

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

            tmp_out={config[TMPDIR]}/{wildcards.sample_id}-{wildcards.k}{wildcards.ds}-{wildcards.region_id}-{wildcards.chunk_id}_{wildcards.next_chunk_id}_graph_unique_minimizers_for_ovlp_region.tsv

            # Allow non-fatal failure: produce empty TSV so downstream rules can fall back to concat mode
            set +e
            {input.minimizer_finding_bin} --min {params.sampled_min} --gbz {params.sampled_gbz} --node-walk {params.ovlp_region_bounds} --output "$tmp_out" > {log} 2>&1
            rc=$?
            set -e

            if [ $rc -ne 0 ] || [ ! -s "$tmp_out" ]; then
                echo "WARNING: minimizer_inspector failed (rc=$rc) or produced empty output; emitting empty graph_minimizers." >> {log}
                : > {output.graph_minimizers}
            else
                rsync -av "$tmp_out" {output.graph_minimizers} >> {log} 2>&1
            fi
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
            # If upstream graph_minimizers is empty, emit empty contig minimizers
            if [ ! -s {input.graph_minimizers} ]; then
                echo "WARNING: graph_minimizers empty; emitting empty contig minimizers." > {log}
                : > {output.assembly_contigs_minimizers}
                : > {output.assembly_contigs_minimizers_next}
                exit 0
            fi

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
            # contig_filter_extract binary exits 1 on empty TSVs and produces no output,
            # so guard at shell level: empty contig minimizers -> empty candidate path outputs.
            if [ ! -s {input.assembly_contigs_minimizers} ] || [ ! -s {input.assembly_contigs_minimizers_next} ]; then
                echo "WARNING: contig minimizers empty; emitting empty candidate path outputs." > {log}
                : > {output.current_chunk_candidate_fasta}
                : > {output.next_chunk_candidate_fasta}
                : > {output.current_chunk_candidate_contigs_tsv}
                : > {output.next_chunk_candidate_contigs_tsv}
                exit 0
            fi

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
            # If either input FASTA is empty, skip minimap2 and produce empty PAF
            if [ ! -s {input.current_chunk_candidate_fasta} ] || [ ! -s {input.next_chunk_candidate_fasta} ]; then
                echo "One or both candidate FASTA files are empty, creating empty PAF" > {log}
                touch {output.paf}
            else
                minimap2 -t {threads} -x asm5 -c {input.current_chunk_candidate_fasta} {input.next_chunk_candidate_fasta} > {output.paf} 2> {log}
            fi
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

    # rule postprocess_combined_assembly:
    #     output:
    #         merged_assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/merged/{p_k_c}/{chromosome}_merged.fasta"
    #     input:
    #         merged_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/merged/{p_k_c}/{chromosome}_merged.gfa"
    #     log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/merged/postprocess_combined_assembly_{p_k_c}.log"
    #     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/merged/postprocess_combined_assembly_{p_k_c}.benchmark.txt"
    #     threads: 4
    #     resources:
    #         mem_mb=20000,
    #         cores=4,
    #         slurm_partition="short"
    #     shell:
    #         """
    #         ## convert GFA to FASTA
    #         eval "$(micromamba shell hook --shell bash)"
    #         micromamba activate /private/home/kkyriaki/micromamba/envs/gfatools
    #         gfatools gfa2fa {input.merged_assembly_gfa} > {output.merged_assembly_fasta}
    #         """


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
            combined_merged_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.gfa"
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
            """

    def _get_all_stitching_reports(wildcards):
        """Collect all stitching report files for a sample."""
        sid = wildcards.sample_id
        reports = []
        for chrom, pairs in _chunk_pairs_per_chromosome[sid].items():
            for chunk_id, next_chunk_id in pairs:
                reports.append(
                    f"results_hs/hs-{wildcards.k}{wildcards.ds}/{sid}/{wildcards.region_id}"
                    f"/combined/{chrom}/stitched/{wildcards.p_k_c}"
                    f"/{chunk_id}_{next_chunk_id}_stitched_assembly.report.txt"
                )
        return reports

    rule summarize_stitching_reports:
        output:
            summary="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/stitching_summary_{p_k_c}.tsv"
        input:
            reports=_get_all_stitching_reports
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/summarize_stitching_reports_{p_k_c}.log"
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        run:
            from collections import Counter

            results = []
            counts = Counter()
            for report_path in input.reports:
                # Extract chromosome and chunk pair from path
                # .../combined/{chrom}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.report.txt
                parts = report_path.split("/")
                chrom = parts[-4]  # chromosome
                pair_name = parts[-1].replace("_stitched_assembly.report.txt", "")

                with open(report_path) as f:
                    status = f.read().strip()
                counts[status] += 1
                results.append((chrom, pair_name, status))

            # Write per-pair details
            with open(output.summary, 'w') as out:
                out.write("chromosome\tchunk_pair\tstatus\n")
                for chrom, pair_name, status in sorted(results):
                    out.write(f"{chrom}\t{pair_name}\t{status}\n")
                out.write(f"\n# Summary: total={len(results)}, " +
                          ", ".join(f"{k}={v}" for k, v in sorted(counts.items())) + "\n")

            # Log summary
            with open(log[0], 'w') as logf:
                logf.write(f"Stitching summary for {wildcards.sample_id}:\n")
                logf.write(f"  Total chunk pairs: {len(results)}\n")
                for status, count in sorted(counts.items()):
                    logf.write(f"  {status}: {count} ({100*count/len(results):.1f}%)\n")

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
            script="/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/assembler/pseudohaps_common.py",
            output_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo",
            chunk_points_tsv=get_chunk_tsv_path_for_sample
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
