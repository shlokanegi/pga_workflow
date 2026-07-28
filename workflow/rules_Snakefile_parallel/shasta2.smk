if config.get("RUN_SHASTA2"):
    rule run_shasta2_denovo_assembly:
        output: 
            assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/shasta2/ShastaRun_{shasta2_params}/Assembly.fasta"
        input:
            shasta2_conf=config["SHASTA2"]["conf"],
            sample_fasta="results/reads/{ }.fasta"
        params:
            # Binary is in params (not input) so rebuilding shasta2 does
            # NOT trigger reruns of previously-successful chunks.
            shasta2=config["SHASTA2"]["bin"],
            shasta2_params=construct_shasta2_params_str_from_config()
        threads: 128
        resources:
            mem_mb=1000000, # 1000GB
            cores=128,
            slurm_partition="long"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/run_shasta2_denovo_assembly_{shasta2_params}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/run_shasta2_denovo_assembly_{shasta2_params}.log"
        shell:
            """
            exec > {log} 2>&1
            set -eoux pipefail

            assemblyDirectory=$(dirname {output.assembly_fasta})

            # if the assembly directory exists, remove it and make a new one
            if [ -d $assemblyDirectory ]; then
                rm -rf $assemblyDirectory
            fi

            {params.shasta2} --input {input.sample_fasta} --config {input.shasta2_conf} --threads {threads} --output $assemblyDirectory
            """

    rule align_shasta2_denovo_assembly_to_reference:
        output:
            paf="results_hs/hs-{k}{ds}/{sample_id}/shasta2/assembly_alignment_{shasta2_params}/{sample_id}_to_hg002_minimap_asm10.paf"
        input:
            shasta2_assembly="results_hs/hs-{k}{ds}/{sample_id}/shasta2/ShastaRun_{shasta2_params}/Assembly.fasta",
            hg002_reference=config["HG002v1_1_ref"],
        params:
            shasta2_params=construct_shasta2_params_str_from_config()
        threads: 64
        resources:
            mem_mb=100000, # 100GB
            cores=64,
            slurm_partition="medium"
        log: "logs/{sample_id}/hs-{k}{ds}/align_shasta2_denovo_assembly_to_reference_{shasta2_params}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/align_shasta2_denovo_assembly_to_reference_{shasta2_params}.benchmark.txt"
        shell:
            """
            exec > {log} 2>&1
            set -eoux pipefail

            minimap2 -t {threads} -I 20G -cx asm10 -K 0M --eqx --cs {input.hg002_reference} {input.shasta2_assembly} > {output.paf}
            """
    
    rule align_shasta2_denovo_assembly_to_reference_analysepaf:
        output:
            csv="results_hs/hs-{k}{ds}/{sample_id}/shasta2/assembly_alignment_{shasta2_params}/{sample_id}_to_hg002_minimap_asm10.csv"
        input:
            paf="results_hs/hs-{k}{ds}/{sample_id}/shasta2/assembly_alignment_{shasta2_params}/{sample_id}_to_hg002_minimap_asm10.paf"
        params:
            shasta2_params=construct_shasta2_params_str_from_config()
        threads: 64
        resources:
            mem_mb=100000, # 100GB
            cores=64,
            slurm_partition="medium"
        log: "logs/{sample_id}/hs-{k}{ds}/align_shasta2_denovo_assembly_to_reference_analysepaf_{shasta2_params}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/align_shasta2_denovo_assembly_to_reference_analysepaf_{shasta2_params}.benchmark.txt"
        shell:
            """
            exec > {log} 2>&1
            set -eoux pipefail

            /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf \
                --input {input.paf} \
                --output {output.csv} \
                --pixelsPerMb 10 \
                --minAlignmentQuality 1 \
                --minAlignmentLength 0
            """
    
    rule align_shasta2_denovo_assembly_to_reference_get_bam_bai:
        output:
            bam="results_hs/hs-{k}{ds}/{sample_id}/shasta2/assembly_alignment_{shasta2_params}/{sample_id}_to_hg002_minimap_asm10.bam",
            bai="results_hs/hs-{k}{ds}/{sample_id}/shasta2/assembly_alignment_{shasta2_params}/{sample_id}_to_hg002_minimap_asm10.bam.bai"
        input:
            paf="results_hs/hs-{k}{ds}/{sample_id}/shasta2/assembly_alignment_{shasta2_params}/{sample_id}_to_hg002_minimap_asm10.paf"
        params:
            shasta2_params=construct_shasta2_params_str_from_config()
        threads: 64
        resources:
            mem_mb=100000, # 100GB
            cores=64,
            slurm_partition="medium"
        log: "logs/{sample_id}/hs-{k}{ds}/align_shasta2_denovo_assembly_to_reference_get_bam_bai_{shasta2_params}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/align_shasta2_denovo_assembly_to_reference_get_bam_bai_{shasta2_params}.benchmark.txt"
        shell:
            """
            exec > {log} 2>&1
            set -eoux pipefail

            minimap2 -t {threads} -I 20G -ax asm10 -K 0M --eqx --cs {input.hg002_reference} {input.shasta2_assembly} | \\
                samtools view -bS - | \\
                samtools sort -@ {threads} -o {output.bam} && \\
                samtools index {output.bam} {output.bai}
            """
    
