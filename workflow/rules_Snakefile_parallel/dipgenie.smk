## Helper functions
def split_diploid_fasta(input_fasta, hap1_path, hap2_path):
    """
    Split a DipGenie diploid FASTA into two pseudo-haplotype files.
    Odd-numbered sequences go to hap1, even to hap2.
    """
    n = 0
    with open(input_fasta) as infile, \
         open(hap1_path, "w") as hap1, \
         open(hap2_path, "w") as hap2:
        for line in infile:
            if line.startswith(">"):
                n += 1
            if n % 2 == 1:
                hap1.write(line)
            else:
                hap2.write(line)


## Workflow rules
if config.get("RUN_REGIONAL_MODE") and config.get("RUN_DIPGENIE"):

    ################################################################################
    # Step 1: Download HG002 Illumina reads from S3 (one-time, whole-genome)
    ################################################################################
    rule download_illumina_reads:
        output:
            r1="/private/groups/migalab/shnegi/vg_anchors_project/Illumina_HG002/{sample_id}/{sample_id}.novaseq.pcr-free.30x.R1.fastq.gz",
            r2="/private/groups/migalab/shnegi/vg_anchors_project/Illumina_HG002/{sample_id}/{sample_id}.novaseq.pcr-free.30x.R2.fastq.gz"
        params:
            r1_url=lambda wc: config["ILLUMINA_READS"][wc.sample_id]["R1"],
            r2_url=lambda wc: config["ILLUMINA_READS"][wc.sample_id]["R2"]
        log: "logs/{sample_id}/download_illumina_reads.log"
        benchmark: "benchmarks/{sample_id}/download_illumina_reads.benchmark.txt"
        resources:
            mem_mb=4000,
            slurm_partition="long"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            mkdir -p $(dirname {output.r1})
            aws s3 cp --no-sign-request {params.r1_url} {output.r1}
            aws s3 cp --no-sign-request {params.r2_url} {output.r2}
            """

    ###################################################################################
    # Step 2: Align Illumina reads to CHM13 reference with minimap2 (short-read mode)
    ###################################################################################
    rule align_illumina_to_chm13:
        output:
            bam="/private/groups/migalab/shnegi/vg_anchors_project/Illumina_HG002/{sample_id}/{sample_id}.illumina_to_chm13.sorted.bam",
            bai="/private/groups/migalab/shnegi/vg_anchors_project/Illumina_HG002/{sample_id}/{sample_id}.illumina_to_chm13.sorted.bam.bai"
        input:
            r1="/private/groups/migalab/shnegi/vg_anchors_project/Illumina_HG002/{sample_id}/{sample_id}.novaseq.pcr-free.30x.R1.fastq.gz",
            r2="/private/groups/migalab/shnegi/vg_anchors_project/Illumina_HG002/{sample_id}/{sample_id}.novaseq.pcr-free.30x.R2.fastq.gz",
            ref=config["chm13_ref"]
        log: "logs/{sample_id}/align_illumina_to_chm13.log"
        benchmark: "benchmarks/{sample_id}/align_illumina_to_chm13.benchmark.txt"
        threads: 32
        resources:
            mem_mb=64000,
            cores=32,
            slurm_partition="long"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            minimap2 -ax sr -t {threads} {input.ref} {input.r1} {input.r2} \
                | samtools sort -@ 8 -m 2G -o {output.bam}
            samtools index -@ 4 {output.bam}
            """

    ################################################################################
    # Step 3: Extract regional Illumina reads from BAM → interleaved FASTQ.gz
    ################################################################################
    rule extract_regional_illumina_reads:
        output:
            regional_fastq="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_illumina_subregion.fastq.gz"
        input:
            bam="/private/groups/migalab/shnegi/vg_anchors_project/Illumina_HG002/{sample_id}/{sample_id}.illumina_to_chm13.sorted.bam",
            bai="/private/groups/migalab/shnegi/vg_anchors_project/Illumina_HG002/{sample_id}/{sample_id}.illumina_to_chm13.sorted.bam.bai"
        params:
            region=config['region']['chromosome'] + ":" + config['region']['start'] + "-" + config['region']['end']
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/extract_regional_illumina_reads.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/extract_regional_illumina_reads.benchmark.txt"
        threads: 32
        resources:
            mem_mb=8000,
            cores=32,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            # Extract reads mapping to the region (include mates with -f 1)
            # Use -F 256 to exclude secondary alignments
            samtools view -@ {threads} -b -F 256 {input.bam} {params.region} \
                | samtools sort -@ {threads} -n -o /dev/stdout \
                | samtools fastq -@ {threads} -0 /dev/null - \
                | gzip -c > {output.regional_fastq}

            echo "Extracted reads for region {params.region}"
            echo "Read count: $(zcat {output.regional_fastq} | awk 'NR%4==1' | wc -l)"
            """


    ######################################################################################
    # Step 4: Extract subgraph GFA from the full v2 graph (not the hap-sampled graph)
    ######################################################################################
    # rule generate_indexes_for_full_v2_graph:
    #     output:
    #         distance_index="results_hs/graph/hprcv2/hprc-v2.0-mc-chm13-eval.dist",
    #         minimizer_index="results_hs/graph/hprcv2/hprc-v2.0-mc-chm13-eval.longread.withzip.min",
    #         zipcodes="results_hs/graph/hprcv2/hprc-v2.0-mc-chm13-eval.longread.zipcodes"
    #     input:
    #         gbz=config["graph_base"] + ".gbz"
    #     benchmark: "benchmarks/hprcv2/generate_indexes_for_full_v2_graph.benchmark.txt"
    #     log: "logs/hprcv2/generate_indexes_for_full_v2_graph.log"
    #     threads: 64
    #     resources:
    #         mem_mb=105000,
    #         cores=64,
    #         slurm_partition="long"
    #     shell:
    #         """
    #         vg autoindex -G {input.gbz} -t {threads} -p results_hs/graph/hprcv2/hprc-v2.0-mc-chm13-eval -w lr-giraffe > {log} 2>&1
    #         """
    
    rule extract_top_level_chains_from_full_v2_graph:
        output:
            chains="results_hs/graph/hprcv2/hprc-v2.0-mc-chm13-eval.chains"
        input:
            gbz=config["graph_base"] + ".gbz",
            distance_index="results_hs/graph/hprcv2/hprc-v2.0-mc-chm13-eval.dist"
        benchmark: "benchmarks/hprcv2/extract_top_level_chains_from_full_v2_graph.benchmark.txt"
        log: "logs/hprcv2/extract_top_level_chains_from_full_v2_graph.log"
        resources:
            mem_mb=13000,
            cores=1,
            slurm_partition="long"
        shell:
            """
            {VG_BIN} chains -p -o {output.chains} {input.gbz} {input.distance_index} > {log} 2>&1
            """
    
    rule generate_gbz_db_from_full_v2_graph:
        output:
            gbz_db="results_hs/graph/hprcv2/gbz_db/hprc-v2.0-mc-chm13-eval.gbz.db"
        input:
            gbz=config["graph_base"] + ".gbz",
            chains="results_hs/graph/hprcv2/hprc-v2.0-mc-chm13-eval.chains"
        benchmark: "benchmarks/hprcv2/generate_gbz_db_from_full_v2_graph.benchmark.txt"
        log: "logs/hprcv2/generate_gbz_db_from_full_v2_graph.log"
        resources:
            mem_mb=7000,
            cores=1,
            slurm_partition="long"
        shell:
            """
            gbz2db --chains {input.chains} --output {output.gbz_db} {input.gbz} 2> {log}
            """
    
    rule query_full_v2_gbz_db_for_dipgenie:
        output:
            subgraph_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv2/subgraph.gfa"
        input:
            gbz_db="results_hs/graph/hprcv2/gbz_db/hprc-v2.0-mc-chm13-eval.gbz.db"
        params:
            contig=config['region']['chromosome'],
            interval=config['region']['start'] + ".." + config['region']['end'],
            tmp_prefix=lambda wildcards: config['TMPDIR'] + f"/hprc-v2.0-mc-chm13-eval-{wildcards.region_id}-query"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv2/query_full_v2_gbz_db_for_dipgenie.benchmark.txt"
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv2/query_full_v2_gbz_db_for_dipgenie.log"
        threads: 16
        resources:
            mem_mb=15000,
            disk_mb=15000,
            cores=16,
            slurm_partition="short"
        shell:
            """
            set -exo pipefail

            echo "Staging databases to tmpdir..." > {log}
            rsync -av --progress {input.gbz_db} {config[TMPDIR]}/hprc-v2.0-mc-chm13-eval.gbz.db 2>> {log}

            echo "Querying the given interval to get the reads and subgraph..." >> {log}
            query --sample CHM13 --contig {params.contig} --context 0 --snarls --interval {params.interval} \
                {config[TMPDIR]}/hprc-v2.0-mc-chm13-eval.gbz.db > {params.tmp_prefix}.subgraph.gfa 2>> {log}

            echo "Copying outputs to results directory..." >> {log}
            mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/dipgenie/hprcv2
            rsync -av --progress {params.tmp_prefix}.subgraph.gfa {output.subgraph_gfa} 2>> {log}
            gzip -c {output.subgraph_gfa} > {output.subgraph_gfa}.gz
            """
    
    rule run_dipgenie_with_v2_subgraph:
        output:
            hap_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv2/{sample_id}_{region_id}_dipgenie_haplotype.fasta"
        input:
            v2_subgraph_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv2/subgraph.gfa",
            regional_fastq="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_illumina_subregion.fastq.gz"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/hprcv2/run_dipgenie_with_v2_subgraph.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/hprcv2/run_dipgenie_with_v2_subgraph.benchmark.txt"
        threads: 128
        resources:
            mem_mb=500000,
            cores=128,
            slurm_partition="long"
        shell:
            """
            DipGenie -t {threads} -p 2 -R 18 -g {input.v2_subgraph_gfa}.gz -r {input.regional_fastq} -o {output.hap_fasta} > {log} 2>&1
            """

    rule align_dipgenie_assembly_with_v2_subgraph_to_chunked_reference:
        output:
            paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv2/{sample_id}_{region_id}_dipgenie_assembly_with_v2_subgraph_to_chunked_reference_minimap_{asm_preset}.paf"
        input:
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            dipgenie_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv2/{sample_id}_{region_id}_dipgenie_haplotype.fasta",
            hg002_reference_chunked="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/hg002.chunked.fasta"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/hprcv2/align_dipgenie_assembly_with_v2_subgraph_to_chunked_reference_minimap_{asm_preset}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/hprcv2/align_dipgenie_assembly_with_v2_subgraph_to_chunked_reference_minimap_{asm_preset}.benchmark.txt"
        threads: 32
        resources:
            mem_mb=10000,
            cores=32,
            slurm_partition="long"
        shell:
            """
            minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference_chunked} {input.dipgenie_assembly} > {output.paf}
            {input.analyzePaf_bin} \
            --input {output.paf} \
            --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/dipgenie/hprcv2/{wildcards.sample_id}_{wildcards.region_id}_dipgenie_assembly_with_v2_subgraph_to_chunked_reference_minimap_{wildcards.asm_preset}.paf \
            --pixelsPerMb 100 --minAlignmentQuality 0 --minAlignmentLength 0 > {log} 2>&1
            """

    ######################################################################################
    # Step 5: Extract subgraph GFA from the full v1.1 graph (not the hap-sampled graph)
    ######################################################################################
    rule generate_indexes_for_full_v1_graph:
        output:
            distance_index="results_hs/graph/hprcv1/hprc-v1.1-mc-chm13.dist"
        input:
            gbz=config["v1_graph_base"] + ".gbz"
        benchmark: "benchmarks/hprcv1/generate_indexes_for_full_v1_graph.benchmark.txt"
        log: "logs/hprcv1/generate_indexes_for_full_v1_graph.log"
        threads: 64
        resources:
            mem_mb=105000,
            cores=64,
            slurm_partition="long"
        shell:
            """
            {VG_BIN} autoindex -G {input.gbz} -t {threads} -p results_hs/graph/hprcv1/hprc-v1.1-mc-chm13 -w lr-giraffe > {log} 2>&1
            """
    
    rule extract_top_level_chains_from_full_v1_graph:
        output:
            chains="results_hs/graph/hprcv1/hprc-v1.1-mc-chm13.chains"
        input:
            gbz=config["v1_graph_base"] + ".gbz",
            distance_index="results_hs/graph/hprcv1/hprc-v1.1-mc-chm13.dist"
        benchmark: "benchmarks/hprcv1/extract_top_level_chains_from_full_v1_graph.benchmark.txt"
        log: "logs/hprcv1/extract_top_level_chains_from_full_v1_graph.log"
        resources:
            mem_mb=13000,
            cores=1,
            slurm_partition="long"
        shell:
            """
            {VG_BIN} chains -p -o {output.chains} {input.gbz} {input.distance_index} > {log} 2>&1
            """
    
    rule generate_gbz_db_from_full_v1_graph:
        output:
            gbz_db="results_hs/graph/hprcv1/gbz_db/hprc-v1.1-mc-chm13.gbz.db"
        input:
            gbz=config["v1_graph_base"] + ".gbz",
            chains="results_hs/graph/hprcv1/hprc-v1.1-mc-chm13.chains"
        benchmark: "benchmarks/hprcv1/generate_gbz_db_from_full_v1_graph.benchmark.txt"
        log: "logs/hprcv1/generate_gbz_db_from_full_v1_graph.log"
        resources:
            mem_mb=7000,
            cores=1,
            slurm_partition="long"
        shell:
            """
            gbz2db --chains {input.chains} --output {output.gbz_db} {input.gbz} 2> {log}
            """
    
    rule query_full_v1_gbz_db_for_dipgenie:
        output:
            subgraph_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv1/subgraph.gfa"
        input:
            gbz_db="results_hs/graph/hprcv1/gbz_db/hprc-v1.1-mc-chm13.gbz.db"
        params:
            contig=config['region']['chromosome'],
            interval=config['region']['start'] + ".." + config['region']['end'],
            tmp_prefix=lambda wildcards: config['TMPDIR'] + f"/hprc-v1.1-mc-chm13-{wildcards.region_id}-query"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv1/query_full_v1_gbz_db_for_dipgenie.benchmark.txt"
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv1/query_full_v1_gbz_db_for_dipgenie.log"
        threads: 16
        resources:
            mem_mb=15000,
            disk_mb=15000,
            cores=16,
            slurm_partition="short"
        shell:
            """
            set -exo pipefail

            echo "Staging databases to tmpdir..." > {log}
            rsync -av --progress {input.gbz_db} {config[TMPDIR]}/hprc-v1.1-mc-chm13.gbz.db 2>> {log}

            echo "Querying the given interval to get the reads and subgraph..." >> {log}
            query --sample CHM13 --contig {params.contig} --context 0 --snarls --interval {params.interval} \
                {config[TMPDIR]}/hprc-v1.1-mc-chm13.gbz.db > {params.tmp_prefix}.subgraph.gfa 2>> {log}

            echo "Copying outputs to results directory..." >> {log}
            mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/dipgenie/hprcv1
            rsync -av --progress {params.tmp_prefix}.subgraph.gfa {output.subgraph_gfa} 2>> {log}
            gzip -c {output.subgraph_gfa} > {output.subgraph_gfa}.gz
            """
    
    rule run_dipgenie_with_v1_subgraph:
        output:
            hap_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv1/{sample_id}_{region_id}_dipgenie_haplotype.fasta"
        input:
            v1_subgraph_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv1/subgraph.gfa",
            regional_fastq="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_illumina_subregion.fastq.gz"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/hprcv1/run_dipgenie_with_v1_subgraph.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/hprcv1/run_dipgenie_with_v1_subgraph.benchmark.txt"
        threads: 64
        resources:
            mem_mb=500000,
            cores=64,
            slurm_partition="long"
        shell:
            """
            DipGenie -t {threads} -p 2 -R 18 -g {input.v1_subgraph_gfa}.gz -r {input.regional_fastq} -o {output.hap_fasta} > {log} 2>&1
            """

    rule align_dipgenie_assembly_with_v1_subgraph_to_chunked_reference:
        output:
            paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv1/{sample_id}_{region_id}_dipgenie_assembly_with_v1_subgraph_to_chunked_reference_minimap_{asm_preset}.paf"
        input:
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            dipgenie_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv1/{sample_id}_{region_id}_dipgenie_haplotype.fasta",
            hg002_reference_chunked="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/hg002.chunked.fasta"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/hprcv1/align_dipgenie_assembly_with_v1_subgraph_to_chunked_reference_minimap_{asm_preset}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/hprcv1/align_dipgenie_assembly_with_v1_subgraph_to_chunked_reference_minimap_{asm_preset}.benchmark.txt"
        threads: 32
        resources:
            mem_mb=10000,
            cores=32,
            slurm_partition="long"
        shell:
            """
            minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference_chunked} {input.dipgenie_assembly} > {output.paf}
            {input.analyzePaf_bin} \
            --input {output.paf} \
            --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/dipgenie/hprcv1/{wildcards.sample_id}_{wildcards.region_id}_dipgenie_assembly_with_v1_subgraph_to_chunked_reference_minimap_{wildcards.asm_preset}.paf \
            --pixelsPerMb 100 --minAlignmentQuality 0 --minAlignmentLength 0 > {log} 2>&1
            """


    ################################################################################
    # Step 6: Use haplotype-sampled subgraph for running DipGenie
    ################################################################################
    rule gzip_subgraph_gfa:
        output:
            gfa_gz="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/subgraph.gfa.gz"
        input:
            gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.gfa"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/gzip_subgraph_gfa.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/gzip_subgraph_gfa.benchmark.txt"
        threads: 1
        resources:
            mem_mb=1000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            gzip -c {input.gfa} > {output.gfa_gz}
            """

    rule run_dipgenie:
        output:
            hap_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_dipgenie_haplotype.fasta"
        input:
            gfa_gz="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/subgraph.gfa.gz",
            regional_fastq="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_illumina_subregion.fastq.gz"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/run_dipgenie.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/run_dipgenie.benchmark.txt"
        threads: 32
        resources:
            mem_mb=10000,
            cores=32,
            slurm_partition="long"
        shell:
            """
            DipGenie -t {threads} -p 2 -R 18 -g {input.gfa_gz} -r {input.regional_fastq} -o {output.hap_fasta} > {log} 2>&1
            """

    rule align_dipgenie_assembly_to_chunked_reference:
        output:
            paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_dipgenie_assembly_to_chunked_reference_minimap_{asm_preset}.paf"
        input:
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            dipgenie_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_dipgenie_haplotype.fasta",
            hg002_reference_chunked="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/hg002.chunked.fasta"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/align_dipgenie_assembly_to_chunked_reference_minimap_{asm_preset}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/align_dipgenie_assembly_to_chunked_reference_minimap_{asm_preset}.benchmark.txt"
        threads: 32
        resources:
            mem_mb=10000,
            cores=32,
            slurm_partition="long"
        shell:
            """
            minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference_chunked} {input.dipgenie_assembly} > {output.paf}
            {input.analyzePaf_bin} \
            --input {output.paf} \
            --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/dipgenie/{wildcards.sample_id}_{wildcards.region_id}_dipgenie_assembly_to_chunked_reference_minimap_{wildcards.asm_preset}.paf \
            --pixelsPerMb 100 --minAlignmentQuality 0 --minAlignmentLength 0 > {log} 2>&1
            """
    
    
    rule run_accuracy_evaluations:
        output:
            switch_errors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_dipgenie_alignment_{asm_preset}_switch_errors.txt",
            alignment_plot="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_dipgenie_alignment_{asm_preset}_alignment_plots.png"
        input:
            switch_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/scripts/compute_switch_errors.py",
            alignment_plot_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/scripts/plot_dipgenie_alignment.py",
            paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_dipgenie_assembly_to_chunked_reference_minimap_{asm_preset}.paf"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"],
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/run_accuracy_evaluations_{asm_preset}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/run_accuracy_evaluations_{asm_preset}.benchmark.txt"
        shell:
            """
            echo "Calculate switch errors..." > {log}
            python3 {input.switch_script} {input.paf} > {output.switch_errors}

            echo "Generate dipGenie alignment plot..." >> {log}
            python3 {input.alignment_plot_script} {input.paf} {output.alignment_plot}
            """
    
    
    if config.get("RUN_DIPCALL"):
        rule run_dipcall_with_dipgenie_assembly:
            output:
                pseudo_hap1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_dipgenie_haplotype.pseudo_hap1.fasta",
                pseudo_hap2_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_dipgenie_haplotype.pseudo_hap2.fasta",
                dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/dipgenie/dipgenie.dip.vcf.gz",
            input:
                reference_path=get_reference_path(),
                dipcall_kit_path="/private/groups/migalab/shnegi/apps/dipcall.kit",
                dipgenie_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_dipgenie_haplotype.fasta"
            params:
                reference=get_reference_name(),
                chromosome=config['region']['chromosome'],
                region_start=config['region']['start'],
                region_end=config['region']['end'],
                out_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/dipgenie/dipgenie"
            threads: 32
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/run_dipcall_with_dipgenie_assembly.log"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/dipgenie/run_dipcall_with_dipgenie_assembly.benchmark.txt"
            resources:
                mem_mb=10000,
                cores=32,
                slurm_partition="medium"
            run:
                split_diploid_fasta(input.dipgenie_assembly, output.pseudo_hap1_fasta, output.pseudo_hap2_fasta)
                shell("""
                exec > {log} 2>&1
                set -euo pipefail

                echo "Running Dipcall on pseudo-hap1 and pseudo-hap2 assemblies..."
                if [[ {params.reference} == "CHM13" ]]; then
                    {input.dipcall_kit_path}/run-dipcall {params.out_prefix} {input.reference_path} {output.pseudo_hap1_fasta} {output.pseudo_hap2_fasta} > {params.out_prefix}.mak
                    make -j{threads} -f {params.out_prefix}.mak
                elif [[ {params.reference} == "GRCh38" ]]; then
                    {input.dipcall_kit_path}/run-dipcall -x {input.dipcall_kit_path}/hs38.PAR.bed {params.out_prefix} {input.reference_path} {output.pseudo_hap1_fasta} {output.pseudo_hap2_fasta} > {params.out_prefix}.mak
                    make -j{threads} -f {params.out_prefix}.mak
                else
                    echo "Reference genome not supported currently"
                    exit 1
                fi

                echo "Filtering dipcall VCF to < 50bp"
                bcftools norm -m -any -Ou {output.dipcall_vcf} | bcftools view -i 'TYPE="snp" || (TYPE="indel" && abs(strlen(REF)-strlen(ALT))<50)' -Oz -o {output.dipcall_vcf}.lt50.vcf.gz
                bcftools index -t {output.dipcall_vcf}.lt50.vcf.gz
                """)

    if config.get("RUN_HAPDIFF"):
        rule run_hapdiff_with_dipgenie_assembly:
            output:
                hapdiff_unphased_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff/dipgenie/hapdiff_unphased.vcf.gz"
            input:
                reference_path=get_reference_path(),
                pseudo_hap1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_dipgenie_haplotype.pseudo_hap1.fasta",
                pseudo_hap2_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_dipgenie_haplotype.pseudo_hap2.fasta"
            params:
                hapdiff_output_dir="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff/dipgenie"
            threads: 8
            container: "docker://mkolmogo/hapdiff:0.9"
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/hapdiff/dipgenie/hapdiff_unphased.log"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/hapdiff/dipgenie/hapdiff_unphased.benchmark.txt"
            resources:
                mem_mb=10000,
                cores=8,
                slurm_partition="medium"
            shell:
                """
                hapdiff.py --reference {input.reference_path} --pat {input.pseudo_hap1_fasta} --mat {input.pseudo_hap2_fasta} --out-dir {params.hapdiff_output_dir} -t {threads} > {log} 2>&1
                """

