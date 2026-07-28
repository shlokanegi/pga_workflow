# -------- Read downsampling for coverage titration experiments -------- #
# Random read subsampling targeting a specified coverage level.
# Uses seqkit sample with fraction = target_coverage / source_coverage.
#
# Usage:
#   - Source FASTQ coverage is computed from the .fai (total bp / GENOME_SIZE).
#   - For each target coverage in DOWNSAMPLE_COVERAGES, produces a downsampled
#     FASTQ at results_hs/hs-{k}/{sample_id}/downsampled/{sample_id}_cov{cov}x_seed{seed}.fastq
#   - Random seed parameterized for replicate runs (default seed = 42).
#
# Config:
#   GENOME_SIZE_BP: total diploid genome size in bp (e.g. 6200000000 for human)
#   ONT_R10_READS: per-sample source FASTQ paths (see helpers.smk)
#   DOWNSAMPLE_COVERAGES: list of target coverages (e.g. [5, 10, 15, 20])
#   DOWNSAMPLE_SEEDS: list of random seeds (default [42])

if config.get("RUN_DOWNSAMPLE_READS"):
    rule downsample_reads_to_coverage:
        output:
            downsampled_fastq="results_hs/hs-{k}/{sample_id}/downsampled/{sample_id}_cov{cov}x_seed{seed}.fastq",
            stats_tsv="results_hs/hs-{k}/{sample_id}/downsampled/{sample_id}_cov{cov}x_seed{seed}.stats.tsv"
        input:
            ont_r10_sequence=get_ont_r10_fastq,
            ont_r10_fai=get_ont_r10_fai
        params:
            target_cov=lambda wc: int(wc.cov),
            seed=lambda wc: int(wc.seed),
            genome_size=config.get("GENOME_SIZE_BP", 6200000000)
        log: "logs/{sample_id}/hs-{k}/downsample_reads_cov{cov}x_seed{seed}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}/downsample_reads_cov{cov}x_seed{seed}.benchmark.txt"
        threads: 8
        resources:
            mem_mb=8000,
            runtime=7200,
            slurm_partition="medium"
        shell:
            r"""
            set -euo pipefail

            # Compute source coverage from .fai
            source_bp=$(awk '{{sum+=$2}} END {{print sum}}' {input.ont_r10_fai})
            source_cov=$(echo "scale=6; $source_bp / {params.genome_size}" | bc)
            target_bp=$(echo "scale=0; {params.target_cov} * {params.genome_size}" | bc)
            fraction=$(echo "scale=6; {params.target_cov} / $source_cov" | bc)

            {{
                echo "Source bases: $source_bp"
                echo "Source coverage: ${{source_cov}}x"
                echo "Target coverage: {params.target_cov}x"
                echo "Target bases: $target_bp"
                echo "Sampling fraction: $fraction"
                echo "Random seed: {params.seed}"
            }} > {log} 2>&1

            # Guard: if target >= source, just copy
            if [[ $(echo "$fraction >= 1.0" | bc) -eq 1 ]]; then
                echo "Target coverage >= source; copying input." >> {log}
                cp {input.ont_r10_sequence} {output.downsampled_fastq} 2>> {log}
            else
                seqkit sample -p $fraction -s {params.seed} -j {threads} \
                    {input.ont_r10_sequence} \
                    -o {output.downsampled_fastq} 2>> {log}
            fi

            # Verify output exists and is non-empty
            if [[ ! -s {output.downsampled_fastq} ]]; then
                echo "ERROR: output FASTQ is empty or missing" >> {log}
                exit 1
            fi

            # Compute actual stats with seqkit stats (parallel, fast)
            stats_line=$(seqkit stats -j {threads} -T {output.downsampled_fastq} | tail -1)
            actual_reads=$(echo "$stats_line" | cut -f4 | tr -d ',')
            actual_bp=$(echo "$stats_line" | cut -f5 | tr -d ',')
            actual_cov=$(echo "scale=4; $actual_bp / {params.genome_size}" | bc)

            # Write stats
            {{
                printf "metric\tvalue\n"
                printf "source_bases\t%s\n" "$source_bp"
                printf "source_coverage\t%s\n" "$source_cov"
                printf "target_coverage\t%s\n" "{params.target_cov}"
                printf "sampling_fraction\t%s\n" "$fraction"
                printf "random_seed\t%s\n" "{params.seed}"
                printf "actual_bases\t%s\n" "$actual_bp"
                printf "actual_coverage\t%s\n" "$actual_cov"
                printf "actual_reads\t%s\n" "$actual_reads"
            }} > {output.stats_tsv}

            cat {output.stats_tsv} >> {log}
            """
