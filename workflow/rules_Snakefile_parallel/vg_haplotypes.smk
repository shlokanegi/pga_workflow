## Helper functions
def gfa_walks_to_fasta(gfa_path, hap1_path, hap2_path):
    """
    Extract the two diploid-sampled haplotype walks from a subgraph GFA
    and write them as FASTA files. Skips the reference walk (CHM13).
    """
    import re

    # Load segment sequences
    segments = {}
    walks = []  # list of (sample, hap_id, contig, start, end, walk_str)

    with open(gfa_path) as f:
        for line in f:
            if line.startswith("S\t"):
                parts = line.rstrip("\n").split("\t")
                segments[parts[1]] = parts[2]
            elif line.startswith("W\t"):
                parts = line.rstrip("\n").split("\t")
                sample, hap_id, contig = parts[1], parts[2], parts[3]
                start, end, walk_str = parts[4], parts[5], parts[6]
                if sample != "CHM13":
                    walks.append((sample, hap_id, contig, start, end, walk_str))

    if len(walks) < 2:
        raise ValueError(f"Expected >=2 sampled walks, found {len(walks)} in {gfa_path}")

    # Use first two sampled walks as hap1 and hap2
    revcomp_table = str.maketrans("ACGTacgt", "TGCAtgca")

    for i, (out_path, label) in enumerate([(hap1_path, "hap1"), (hap2_path, "hap2")]):
        sample, hap_id, contig, start, end, walk_str = walks[i]
        # Parse walk: >node1>node2 or <node1>node2 (< = reverse complement)
        steps = re.findall(r'([><])(\d+)', walk_str)
        seq_parts = []
        for orient, node_id in steps:
            seg = segments[node_id]
            if orient == "<":
                seg = seg[::-1].translate(revcomp_table)
            seq_parts.append(seg)
        seq = "".join(seq_parts)

        with open(out_path, "w") as fout:
            fout.write(f">{label}_sample-{sample}_hap-{hap_id}_{contig}:{start}-{end}\n")
            # Write 80-char lines
            for j in range(0, len(seq), 80):
                fout.write(seq[j:j+80] + "\n")



## Workflow rules
if config.get("RUN_REGIONAL_MODE") and config.get("RUN_VG_HAPLOTYPES"):
    rule haplotype_sample_graph_hs2_diploid_sampling:
        output:
            sampled_gbz = "results_hs/graph/{sample_id}/{sample_id}-2-diploid-sampled.gbz"
        input:
            kff = "results/reads/{sample_id}.kff",
            graph_gbz = config["graph_base"] + ".gbz",
            graph_hapl = config["graph_base"] + ".hapl"
        benchmark: "benchmarks/{sample_id}/hs-2-diploid-sampled.benchmark.txt"
        log: "logs/{sample_id}/hs-2-diploid-sampled.log"
        threads: 8
        resources:
            mem_mb=90000,
            disk_mb=90000,
            slurm_partition="long"
        shell:
            """
            {VG_BIN} haplotypes -v 2 -t {threads} --include-reference --set-reference CHM13 --diploid-sampling \
                -i {input.graph_hapl} -k {input.kff} -g {output.sampled_gbz} {input.graph_gbz} > {log} 2>&1
            """

    ######################################################################################
    # Step 2: Prepare hs-2 diploid sampled graph for subgraph extraction
    ######################################################################################
    rule generate_indexes_for_hs2_diploid_sampled_graph:
        output:
            distance_index="results_hs/graph/{sample_id}/{sample_id}-2-diploid-sampled.dist"
        input:
            gbz="results_hs/graph/{sample_id}/{sample_id}-2-diploid-sampled.gbz"
        benchmark: "benchmarks/{sample_id}/hs-2-diploid-sampled/generate_indexes_for_hs2_diploid_sampled_graph.benchmark.txt"
        log: "logs/{sample_id}/hs-2-diploid-sampled/generate_indexes_for_hs2_diploid_sampled_graph.log"
        threads: 64
        resources:
            mem_mb=105000,
            cores=64,
            slurm_partition="long"
        shell:
            """
            {VG_BIN} autoindex -G {input.gbz} -t {threads} -p results_hs/graph/{wildcards.sample_id}/{wildcards.sample_id}-2-diploid-sampled -w lr-giraffe > {log} 2>&1
            """
    
    rule extract_top_level_chains_from_hs2_diploid_sampled_graph:
        output:
            chains="results_hs/graph/{sample_id}/{sample_id}-2-diploid-sampled.chains"
        input:
            gbz="results_hs/graph/{sample_id}/{sample_id}-2-diploid-sampled.gbz",
            distance_index="results_hs/graph/{sample_id}/{sample_id}-2-diploid-sampled.dist"
        benchmark: "benchmarks/{sample_id}/hs-2-diploid-sampled/extract_top_level_chains_from_hs2_diploid_sampled_graph.benchmark.txt"
        log: "logs/{sample_id}/hs-2-diploid-sampled/extract_top_level_chains_from_hs2_diploid_sampled_graph.log"
        resources:
            mem_mb=13000,
            cores=1,
            slurm_partition="long"
        shell:
            """
            {VG_BIN} chains -p -o {output.chains} {input.gbz} {input.distance_index} > {log} 2>&1
            """
    
    rule generate_gbz_db_from_hs2_diploid_sampled_graph:
        output:
            gbz_db="results_hs/graph/{sample_id}/{sample_id}-2-diploid-sampled.gbz.db"
        input:
            gbz="results_hs/graph/{sample_id}/{sample_id}-2-diploid-sampled.gbz",
            chains="results_hs/graph/{sample_id}/{sample_id}-2-diploid-sampled.chains"
        benchmark: "benchmarks/{sample_id}/hs-2-diploid-sampled/generate_gbz_db_from_hs2_diploid_sampled_graph.benchmark.txt"
        log: "logs/{sample_id}/hs-2-diploid-sampled/generate_gbz_db_from_hs2_diploid_sampled_graph.log"
        resources:
            mem_mb=7000,
            cores=1,
            slurm_partition="long"
        shell:
            """
            gbz2db --chains {input.chains} --output {output.gbz_db} {input.gbz} 2> {log}
            """
    
    rule query_hs2_diploid_sampled_gbz_db:
        output:
            subgraph_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/subgraph.gfa"
        input:
            gbz_db="results_hs/graph/{sample_id}/{sample_id}-2-diploid-sampled.gbz.db"
        params:
            contig=config['region']['chromosome'],
            interval=config['region']['start'] + ".." + config['region']['end'],
            tmp_prefix=lambda wildcards: config['TMPDIR'] + f"/{wildcards.sample_id}-2-diploid-sampled-{wildcards.region_id}-query"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/hs-2-diploid-sampled/query_hs2_diploid_sampled_gbz_db.benchmark.txt"
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/hs-2-diploid-sampled/query_hs2_diploid_sampled_gbz_db.log"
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
            rsync -av --progress {input.gbz_db} {config[TMPDIR]}/{wildcards.sample_id}-2-diploid-sampled.gbz.db 2>> {log}

            echo "Querying the given interval to get the reads and subgraph..." >> {log}
            query --sample CHM13 --contig {params.contig} --context 0 --snarls --interval {params.interval} \
                {config[TMPDIR]}/{wildcards.sample_id}-2-diploid-sampled.gbz.db > {params.tmp_prefix}.subgraph.gfa 2>> {log}

            echo "Copying outputs to results directory..." >> {log}
            mkdir -p results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/vg_haplotypes
            rsync -av --progress {params.tmp_prefix}.subgraph.gfa {output.subgraph_gfa} 2>> {log}
            gzip -c {output.subgraph_gfa} > {output.subgraph_gfa}.gz
            """
    
    rule generate_diploid_assembly_from_subgraph:
        output:
            hap1_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/hap1.fasta",
            hap2_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/hap2.fasta",
            vg_haplotypes_assemblies="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/vg_haplotypes.fasta"
        input:
            subgraph_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/subgraph.gfa"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/vg_haplotypes/generate_diploid_assembly_from_subgraph.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/vg_haplotypes/generate_diploid_assembly_from_subgraph.log"
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        run:
            gfa_walks_to_fasta(input.subgraph_gfa, output.hap1_assembly, output.hap2_assembly)
            shell("cat {output.hap1_assembly} {output.hap2_assembly} > {output.vg_haplotypes_assemblies}")


    rule align_vg_haplotypes_assemblies_to_chunked_reference:
        output:
            paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/{sample_id}_{region_id}_vg_haplotypes_assembly_to_chunked_reference_minimap_{asm_preset}.paf"
        input:
            analyzePaf_bin=config["ANALYSEPAF"]["bin"],
            vg_haplotypes_assemblies="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/vg_haplotypes.fasta",
            hg002_reference_chunked="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/hg002.chunked.fasta"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/vg_haplotypes/align_vg_haplotypes_assemblies_to_chunked_reference_minimap_{asm_preset}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/vg_haplotypes/align_vg_haplotypes_assemblies_to_chunked_reference_minimap_{asm_preset}.benchmark.txt"
        threads: 32
        resources:
            mem_mb=10000,
            cores=32,
            slurm_partition="long"
        shell:
            """
            minimap2 -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference_chunked} {input.vg_haplotypes_assemblies} > {output.paf}
            {input.analyzePaf_bin} \
            --input {output.paf} \
            --output results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/vg_haplotypes/{wildcards.sample_id}_{wildcards.region_id}_vg_haplotypes_assembly_to_chunked_reference_minimap_{wildcards.asm_preset}.paf \
            --pixelsPerMb 100 --minAlignmentQuality 0 --minAlignmentLength 0 > {log} 2>&1
            """
    
    rule run_accuracy_evaluations_for_vg_haplotypes_assemblies:
        output:
            switch_errors="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/{sample_id}_{region_id}_vg_haplotypes_{asm_preset}_switch_errors.txt",
            alignment_plot="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/{sample_id}_{region_id}_vg_haplotypes_{asm_preset}_alignment_plots.png"
        input:
            switch_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/scripts/compute_switch_errors.py",
            alignment_plot_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/scripts/plot_dipgenie_alignment.py",
            paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/{sample_id}_{region_id}_vg_haplotypes_assembly_to_chunked_reference_minimap_{asm_preset}.paf"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        shell:
            """
            echo "Calculate switch errors..."
            python3 {input.switch_script} {input.paf} > {output.switch_errors}

            echo "Generate alignment plot..."
            python3 {input.alignment_plot_script} {input.paf} {output.alignment_plot}
            """
    
    if config.get("RUN_DIPCALL"):
        rule run_dipcall_with_vg_haplotypes_assemblies:
            output:
                dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/vg_haplotypes/vg_haplotypes.dip.vcf.gz",
            input:
                reference_path=get_reference_path(),
                dipcall_kit_path="/private/groups/migalab/shnegi/apps/dipcall.kit",
                hap1_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/hap1.fasta",
                hap2_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/hap2.fasta"
            params:
                reference=get_reference_name(),
                chromosome=config['region']['chromosome'],
                region_start=config['region']['start'],
                region_end=config['region']['end'],
                out_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/vg_haplotypes/vg_haplotypes"
            threads: 32
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/vg_haplotypes/run_dipcall_with_vg_haplotypes_assemblies.log"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/vg_haplotypes/run_dipcall_with_vg_haplotypes_assemblies.benchmark.txt"
            resources:
                mem_mb=10000,
                cores=32,
                slurm_partition="medium"
            shell:
                """
                exec > {log} 2>&1
                set -euo pipefail

                echo "Running Dipcall on pseudo-hap1 and pseudo-hap2 assemblies..."
                if [[ {params.reference} == "CHM13" ]]; then
                    {input.dipcall_kit_path}/run-dipcall {params.out_prefix} {input.reference_path} {input.hap1_assembly} {input.hap2_assembly} > {params.out_prefix}.mak
                    make -j{threads} -f {params.out_prefix}.mak
                elif [[ {params.reference} == "GRCh38" ]]; then
                    {input.dipcall_kit_path}/run-dipcall -x {input.dipcall_kit_path}/hs38.PAR.bed {params.out_prefix} {input.reference_path} {input.hap1_assembly} {input.hap2_assembly} > {params.out_prefix}.mak
                    make -j{threads} -f {params.out_prefix}.mak
                else
                    echo "Reference genome not supported currently"
                    exit 1
                fi

                echo "Filtering dipcall VCF to < 50bp"
                bcftools norm -m -any -Ou {output.dipcall_vcf} | bcftools view -i 'TYPE="snp" || (TYPE="indel" && abs(strlen(REF)-strlen(ALT))<50)' -Oz -o {output.dipcall_vcf}.lt50.vcf.gz
                bcftools index -t {output.dipcall_vcf}.lt50.vcf.gz
                """


    if config.get("RUN_HAPDIFF"):
        rule run_hapdiff_with_vg_haplotypes_assemblies:
            output:
                hapdiff_unphased_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff/vg_haplotypes/hapdiff_unphased.vcf.gz"
            input:
                reference_path=get_reference_path(),
                hap1_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/hap1.fasta",
                hap2_assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/hap2.fasta"
            params:
                hapdiff_output_dir="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff/vg_haplotypes"
            threads: 8
            container: "docker://mkolmogo/hapdiff:0.9"
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/hapdiff/vg_haplotypes/hapdiff_unphased.log"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/hapdiff/vg_haplotypes/hapdiff_unphased.benchmark.txt"
            resources:
                mem_mb=10000,
                cores=8,
                slurm_partition="medium"
            shell:
                """
                hapdiff.py --reference {input.reference_path} --pat {input.hap1_assembly} --mat {input.hap2_assembly} --out-dir {params.hapdiff_output_dir} -t {threads} > {log} 2>&1
                """

