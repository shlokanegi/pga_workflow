if config.get("RUN_SHASTA0"):
    rule run_shasta0_denovo_assembly:
        output:
            assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/shasta0/ShastaRun/Assembly.fasta"
        input:
            sample_fasta="results/reads/{sample_id}.fasta"
        threads: 128
        resources:
            mem_mb=500000, # 500GB
            disk_mb=500000,
            cores=128,
            slurm_partition="long"
        container: "docker://meredith705/shasta@sha256:f0b2350446e5772232bbd027ad3f27414d20fd5b26d4a57ca73281593b1e21a2"
        log: "logs/{sample_id}/hs-{k}{ds}/run_shasta0_denovo_assembly.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/run_shasta0_denovo_assembly.benchmark.txt"
        shell:
            """
            exec > {log} 2>&1
            set -eoux pipefail

            shasta_assembly_directory=$(dirname {output.assembly_fasta})
            if [ -d $shasta_assembly_directory ]; then
                rm -rf $shasta_assembly_directory
            fi
            mkdir -p $shasta_assembly_directory
            
            shasta --input {input.sample_fasta} --config /opt/shasta_config/Nanopore-R10-Fast-Nov2022.conf --assemblyDirectory $shasta_assembly_directory --threads {threads} --memoryMode filesystem --memoryBacking 4K
            """
