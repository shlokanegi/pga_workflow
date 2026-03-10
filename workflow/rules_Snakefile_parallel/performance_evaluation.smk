# ------- Performance Evaluation ------- #

rule plot_benchmark_stats:
    output:
        benchmark_stats_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/performance/benchmark_stats.tsv",
        performance_evaluation_directory=directory("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/performance")
    input:
        benchmark_directory=directory("benchmarks/{sample_id}/hs-{k}{ds}/{region_id}")
    params:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/performance_evaluation_scripts/benchmark_plotter.R"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/performance/plot_benchmark_stats.log"
    resources:
        mem_mb=100,
        cores=1,
        slurm_partition="short"
    shell:
        """
        Rscript {params.script} {input.benchmark_directory} {output.performance_evaluation_directory} {output.benchmark_stats_tsv} > {log} 2>&1
        """


def get_chunk_pair_stitching_stats_files(wildcards):
    """Get all stitched assembly stats files for chunk pairs."""
    files = []
    for chromosome in CHROMOSOMES_TO_STITCH:
        for chunk_id, next_chunk_id in chunk_pairs_per_chromosome.get(chromosome, []):
            files.append(f"results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/combined/{chromosome}/stitched/{wildcards.p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.stats.tsv")
    return files
rule chunk_pair_stitching_stats:
    output:
        stitched_assembly_stats_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/performance/chunk_pair_stitching_stats.tsv"
    input:
        get_chunk_pair_stitching_stats_files
    params:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/performance_evaluation_scripts/chunk_pair_stitching_stats.py"
    shell:
        """
        gawk -F'\t' '
            FNR == 1 {{ next }}   # skip header of each file
            {{
            files[$1][FILENAME] = 1
            }}
            END {{
            for (v in files) {{
                printf "%s\t", v
                first = 1
                for (f in files[v]) {{
                if (!first) printf ","
                printf "%s", f
                first = 0
                }}
                printf "\\n"
            }}
            }}
        ' {input} > {output.stitched_assembly_stats_tsv}
        """

