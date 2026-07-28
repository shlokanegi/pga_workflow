if config["RUN_GFASE"]:
    rule prepare_hic_alignments:
        output:
            hic_to_asm_bam="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/combined_merged_assembly_hic_to_assembly.sorted_by_read.bam"
        input:
            shasta_assembly_diploid_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta",
            hic_reads_r1=config["HIC_DATA"]["R1"],
            hic_reads_r2=config["HIC_DATA"]["R2"]
        threads: 128
        resources:
            mem_mb=100000,
            cores=128,
            slurm_partition="long"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/gfase/prepare_hic_alignments_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/gfase/prepare_hic_alignments_{p_k_c}.benchmark.txt"
        shell:
            """
            # This builds the BWA FM-index files
            bwa index {input.shasta_assembly_diploid_fasta}

            # This aligns paired-end Hi-C reads to the phased assembly.
            bwa mem -t {threads} -5 -S -P {input.shasta_assembly_diploid_fasta} {input.hic_reads_r1} {input.hic_reads_r2} | samtools sort -n -@ {threads} - -o {output.hic_to_asm_bam}
            """
    
    rule run_gfase:
        output:
            gfase_phase0="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/phase_0.fasta",
            gfase_phase1="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/phase_1.fasta",
            unphased="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/unphased.fasta"
        input:
            hic_to_asm_bam="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/combined_merged_assembly_hic_to_assembly.sorted_by_read.bam",
            shasta_assembly_diploid_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.gfa"
        params:
            gfase_bin="/private/groups/migalab/shnegi/apps/GFAse/build/phase_contacts_with_monte_carlo",
            gfase_output_dir="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output"
        threads: 64
        resources:
            mem_mb=200000,
            cores=64,
            slurm_partition="long"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/gfase/run_gfase_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/gfase/run_gfase_{p_k_c}.benchmark.txt"
        shell:
            """
            rm -rf {params.gfase_output_dir}
            rm -f {input.shasta_assembly_diploid_gfa}i
            {params.gfase_bin} -i {input.hic_to_asm_bam} -g {input.shasta_assembly_diploid_gfa} -o {params.gfase_output_dir} -m 1 --use_homology -t {threads} > {log} 2>&1
            """

    rule extract_assembly_from_gfase:
        output:
            assembly_fasta0="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/{p_k_c}_asm0.fasta",
            assembly_fasta1="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/{p_k_c}_asm1.fasta",
            assembly_all="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/{p_k_c}_asm_all.fasta"
        input:
            gfase_phase0="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/phase_0.fasta",
            gfase_phase1="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/phase_1.fasta",
            unphased="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/unphased.fasta"
        resources:
            mem_mb=10000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            echo "Concatenating phase 0 and unphased to assembly 0"
            cat {input.gfase_phase0} > {output.assembly_fasta0}
            cat {input.unphased} >> {output.assembly_fasta0}

            echo "Concatenating phase 1 and unphased to assembly 1"
            cat {input.gfase_phase1} > {output.assembly_fasta1}
            cat {input.unphased} >> {output.assembly_fasta1}

            echo "combine phase0, phase1 and unphased to assembly all"
            cat {input.gfase_phase0} {input.gfase_phase1} {input.unphased} > {output.assembly_all}
            """

    # rule generate_haplotypes_from_gfase_assembly:
    #     # "*_asm0" contains phase 0 assigned contigs and unphased contigs. "*_asm1" contains phase 1 assigned contigs and unphased contigs.
    #     # This rule generates 2 haplotypes (hopefully haplotype-resolved) from these assignments.
    #     output:
    #         pseudo_hap1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/pseudohaps/{p_k_c}_pga_gfase_hap1.fasta",
    #         pseudo_hap2_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/pseudohaps/{p_k_c}_pga_gfase_hap2.fasta"
    #     input:
    #         pseudohaps_gfase_script="/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/assembler/pseudohaps_gfase.py",
    #         phase0_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/phase_0.fasta",
    #         phase1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/phase_1.fasta",
    #         unphased_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/unphased.fasta"
    #     params:
    #         output_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/pseudohaps/{p_k_c}_pga_gfase"
    #     log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/gfase/generate_haplotypes_from_gfase_assembly_{p_k_c}.log"
    #     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/gfase/generate_haplotypes_from_gfase_assembly_{p_k_c}.benchmark.txt"
    #     shell:
    #         """
    #         set -euxo pipefail
            
    #         gfase_outdir=$(dirname {input.phase0_fasta})
    #         unzipped_gfa="$gfase_outdir"/unzipped.gfa
            
    #         python {input.pseudohaps_gfase_script} "$unzipped_gfa" \
    #             --phase0 "{input.phase0_fasta}" --phase1 "{input.phase1_fasta}" --unphased "{input.unphased_fasta}" \
    #             -o {params.output_prefix} > {log} 2>&1
    #         """

    # rule align_gfase_assembly_to_reference:
    #     output:
    #         asm0_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm0_to_hg002_minimap_asm10.paf",
    #         asm1_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm1_to_hg002_minimap_asm10.paf"
    #     input:
    #         hg002_reference=config["HG002v101_ref"],
    #         assembly_fasta0="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/{p_k_c}_asm0.fasta",
    #         assembly_fasta1="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/{p_k_c}_asm1.fasta",
    #     threads: 128
    #     resources:
    #         mem_mb=100000,
    #         cores=128,
    #         slurm_partition="long"
    #     log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/gfase/align_gfase_assembly_to_reference_{p_k_c}.log"
    #     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/gfase/align_gfase_assembly_to_reference_{p_k_c}.benchmark.txt"
    #     shell:
    #         """
    #         echo "Aligning assembly 0 to reference"
    #         ## Minimap
    #         source /opt/miniconda/etc/profile.d/conda.sh
    #         conda activate base
    #         minimap2 -t {threads} -I 20G -cx asm10 -K 1M --eqx --cs {input.hg002_reference} {input.assembly_fasta0} > {output.asm0_paf}

    #         ## AnalyzePaf
    #         /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf \
    #             --input {output.asm0_paf} \
    #             --output {output.asm0_paf}_analysepaf \
    #             --pixelsPerMb 100 --minAlignmentQuality 1 --minAlignmentLength 0

    #         # ## BAM for IGV
    #         # minimap2 -t {threads} -I 20G -ax asm10 -K 1M --eqx --cs {input.hg002_reference} {input.assembly_fasta0} | \\
    #         #     samtools view -bS - | samtools sort -@ {threads} -o {input.assembly_fasta0}.bam && \\
    #         #     samtools index {input.assembly_fasta0}.bam {input.assembly_fasta0}.bai


    #         echo "Aligning assembly 1 to reference"
    #         ## Minimap
    #         source /opt/miniconda/etc/profile.d/conda.sh
    #         conda activate base
    #         minimap2 -t {threads} -I 20G -cx asm10 -K 1M --eqx --cs {input.hg002_reference} {input.assembly_fasta1} > {output.asm1_paf}

    #         ## AnalyzePaf
    #         /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf \
    #             --input {output.asm1_paf} \
    #             --output {output.asm1_paf}_analysepaf \
    #             --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0

    #         # ## BAM for IGV
    #         # minimap2 -t {threads} -I 20G -ax asm10 -K 1M --eqx --cs {input.hg002_reference} {input.assembly_fasta1} | \\
    #         #     samtools view -bS - | samtools sort -@ {threads} -o {input.assembly_fasta1}.bam && \\
    #         #     samtools index {input.assembly_fasta1}.bam {input.assembly_fasta1}.bai
    #         """


    rule align_gfase_ALL_assembly_to_reference:
        output:
            asm_all_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.paf"
        input:
            hg002_reference=config["HG002v1_1_ref"],
            assembly_fasta_all="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/{p_k_c}_asm_all.fasta",
        threads: 128
        resources:
            mem_mb=100000,
            cores=128,
            slurm_partition="long"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/gfase/align_gfase_ALL_assembly_to_reference_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/gfase/align_gfase_ALL_assembly_to_reference_{p_k_c}.benchmark.txt"
        shell:
            """
            echo "Aligning assembly all to reference"
            ## Minimap
            source /opt/miniconda/etc/profile.d/conda.sh
            conda activate base
            minimap2 -t {threads} -I 20G -cx asm10 -K 1M --eqx --cs {input.hg002_reference} {input.assembly_fasta_all} > {output.asm_all_paf}

            ## AnalyzePaf
            /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf \
                --input {output.asm_all_paf} \
                --output {output.asm_all_paf}_analysepaf \
                --pixelsPerMb 100 --minAlignmentQuality 1 --minAlignmentLength 0
            """

    # rule call_svs_with_hapdiff_with_gfase_assemblies_against_hg002_reference:
    #     output:
    #         sv_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/hapdiff_hg002/hapdiff_phased.vcf.gz"
    #     input:
    #         gfase_asm0_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/{p_k_c}_asm0.fasta",
    #         gfase_asm1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/{p_k_c}_asm1.fasta"
    #     params:
    #         hg002_reference=config["HG002v1_1_ref"],
    #         hapdiff_output_dir="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/hapdiff_hg002"
    #     threads: 64
    #     container: "docker://mkolmogo/hapdiff:0.9"
    #     log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/gfase/call_svs_with_hapdiff_with_gfase_assemblies_against_hg002_reference_{p_k_c}.log"
    #     benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/gfase/call_svs_with_hapdiff_with_gfase_assemblies_against_hg002_reference_{p_k_c}.benchmark.txt"
    #     resources:
    #         mem_mb=32000,
    #         cores=64,
    #         slurm_partition="medium"
    #     shell:
    #         """
    #         hapdiff.py --reference {params.hg002_reference} --pat {input.gfase_asm0_fasta} --mat {input.gfase_asm1_fasta} --out-dir {params.hapdiff_output_dir} -t {threads} > {log} 2>&1
    #         """

    ################################################################################
    # Clip censat from GFASSE assembly PAF
    ################################################################################
    rule clip_censats_from_gfase_assembly_paf:
        output:
            censat_clipped_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.paf_censat_clipped.paf"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/clip_censats_from_paf.py",
            asm_all_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.paf",
            censat_bed=config["HG002v1_1_censat_bed"],
        params:
            skip_chroms=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if SKIP_CHROMOSOMES else ""
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/gfase/clip_censats_from_gfase_assembly_paf_{p_k_c}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/gfase/clip_censats_from_gfase_assembly_paf_{p_k_c}.log"
        resources:
            mem_mb=1000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            python {input.script} {input.asm_all_paf} {input.censat_bed} -o {output.censat_clipped_paf} {params.skip_chroms} > {log} 2>&1
            """
    
    if config.get("RUN_SV_DEBUGGING"):
        rule get_svs_from_gfase_assembly_paf_against_hg002:
            output:
                svs_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.paf_censat_clipped.svs.all.tsv"
            input:
                script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/call_svs_from_paf.py",
                censat_clipped_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.paf_censat_clipped.paf"
            resources:
                mem_mb=1000,
                cores=1,
                slurm_partition="short"
            shell:
                """
                outdir=$(dirname {output.svs_tsv})
                prefix="$outdir/$(basename {input.censat_clipped_paf} .paf)"

                python {input.script} {input.censat_clipped_paf} -o "$prefix" --min-size 50 --ref-name hg002v1.1
                """


    rule align_censat_clipped_gfase_assembly_to_reference_stats_with_analysePaf:
        output:
            censat_clipped_paf_analysepaf_stats="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.paf_censat_clipped.paf_analysepaf_stats.tsv"
        input:
            censat_clipped_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.paf_censat_clipped.paf"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/gfase/align_censat_clipped_gfase_assembly_to_reference_stats_with_analysePaf_{p_k_c}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/gfase/align_censat_clipped_gfase_assembly_to_reference_stats_with_analysePaf_{p_k_c}.log"
        resources:
            mem_mb=10000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            # analysePaf
            /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf \
                --input {input.censat_clipped_paf} \
                --output {input.censat_clipped_paf}_analysepaf \
                --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0
            """

    rule align_gfase_ALL_assembly_to_reference_get_bam_bai:
        output:
            bam="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.bam",
            bai="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.bam.bai"
        input:
            hg002_reference=config["HG002v1_1_ref"],
            assembly_fasta_all="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/{p_k_c}_asm_all.fasta"
        threads: 128

        resources:
            mem_mb=100000,
            cores=128,
            slurm_partition="long"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/gfase/align_gfase_ALL_assembly_to_reference_get_bam_bai_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/gfase/align_gfase_ALL_assembly_to_reference_get_bam_bai_{p_k_c}.benchmark.txt"
        shell:
            """
            echo "Getting BAM and BAI for assembly all alignment to reference"
            ## Minimap
            source /opt/miniconda/etc/profile.d/conda.sh
            conda activate base
            minimap2 -t {threads} -I 20G -ax asm10 -K 1M --eqx --cs {input.hg002_reference} {input.assembly_fasta_all} | \\
                samtools view -bS - | samtools sort -@ {threads} -o {output.bam} && \\
                samtools index {output.bam} {output.bai}
            """

    ################################################################################
    # Get coverage stats for GFASSE assembly
    ################################################################################
    rule get_whole_genome_assembly_coverage_stats_for_gfase_assembly:
        output:
            assembly_stats="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/coverage_stats/{p_k_c}_asm_all_to_hg002_minimap_asm10_assembly_stats.tsv",
            assembly_stats_both_strands="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/coverage_stats/{p_k_c}_asm_all_to_hg002_minimap_asm10_assembly_stats_both_strands.tsv",
            per_chrom_stats="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/coverage_stats/{p_k_c}_asm_all_to_hg002_minimap_asm10_per_chrom.tsv",
            per_chrom_stats_both_strands="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/coverage_stats/{p_k_c}_asm_all_to_hg002_minimap_asm10_per_chrom_both_strands.tsv",
            contig_details="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/coverage_stats/{p_k_c}_asm_all_to_hg002_minimap_asm10_contig_details.tsv",
            contig_details_both_strands="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/coverage_stats/{p_k_c}_asm_all_to_hg002_minimap_asm10_contig_details_both_strands.tsv",
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/calculate_alignment_n50s_new.py",
            gfase_alignment_paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.paf",
            reference_fai=config["HG002v1_1_ref_index"],
            censat_bed=config["HG002v1_1_censat_bed"],
        params:
            uncovered_bed_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/coverage_stats/{p_k_c}_asm_all_to_hg002_minimap_asm10_uncovered",
            uncovered_bed_prefix_both_strands="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/coverage_stats/{p_k_c}_asm_all_to_hg002_minimap_asm10_uncovered_both_strands",
            exclude_chroms="chrX,chrY,chrM",
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/gfase/get_whole_genome_assembly_coverage_stats_for_gfase_assembly_{p_k_c}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/gfase/get_whole_genome_assembly_coverage_stats_for_gfase_assembly_{p_k_c}.log"
        resources:
            mem_mb=1000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            python {input.script} \
                {input.gfase_alignment_paf} \
                -o {output.assembly_stats} \
                --reference-fai {input.reference_fai} \
                --censat-bed {input.censat_bed} \
                --exclude-chroms {params.exclude_chroms} \
                --per-chrom-stats {output.per_chrom_stats} \
                --uncovered-bed {params.uncovered_bed_prefix} \
                --contig-details {output.contig_details} \
                2> {log}
            
            python {input.script} \
                {input.gfase_alignment_paf} \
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

    rule get_n50_stats_for_gfase_assembly:
        output:
            n50_stats_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_asm_n50_stats.tsv"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/calculate_ng50s_gfase.py",
            hg002_reference_index=config["HG002v1_1_ref_index"],
            gfase_phase0="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/phase_0.fasta",
            gfase_phase1="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/phase_1.fasta",
            unphased="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/unphased.fasta"
        params:
            skip_chromosomes=",".join(SKIP_CHROMOSOMES)
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/gfase/get_n50_stats_for_gfase_assembly_{p_k_c}.log"
        shell:
            """
            python {input.script} --phase0 {input.gfase_phase0} --phase1 {input.gfase_phase1} --unphased {input.unphased} \
                --fai {input.hg002_reference_index} --skip_chromosomes {params.skip_chromosomes} -o {output.n50_stats_tsv} 2> {log}
            """
