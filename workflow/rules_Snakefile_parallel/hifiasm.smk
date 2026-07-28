# -------- hifiasm rules -------- #
rule run_hifiasm:
    output:
        hp1_gfa="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap1.p_ctg.gfa",
        hp2_gfa="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap2.p_ctg.gfa",
        ec_fq="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.ec.fq"
    input:
        ont_r10_sequence=get_ont_r10_fastq
    benchmark: "benchmarks/{sample_id}/hs-{k}/run_hifiasm.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/run_hifiasm.log"
    threads: 64
    resources:
        mem_mb=255000,
        runtime=54000,
        slurm_partition=choose_partition(900)
    shell:
        """
        eval "$(micromamba shell hook --shell bash)"
        # Run hifiasm
        micromamba activate /private/home/kkyriaki/micromamba/envs/hifiasm_v0.25.0
        hifiasm --ont -t {threads} -o results_hs/hs-{wildcards.k}/{wildcards.sample_id}/hifiasm/{wildcards.sample_id} --write-ec {input.ont_r10_sequence} > {log} 2>&1
        """

rule convert_ec_fq_to_fasta:
	output:
		fasta="results_hs/hs-{k}/reads/{sample_id}.ec.fasta"
	input:
		ec_fq="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.ec.fq"
	resources:
		mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=1000),
		runtime=100*60,
		slurm_partition=choose_partition(100)
	shell:
		"""
		# Convert FASTQ to FASTA
		cat {input.ec_fq} | awk '{{if(NR%4==1) {{printf(">%s\\n",substr($0,2));}} else if(NR%4==2) print;}}' > {output.fasta}
		"""

rule convert_gfa_to_fasta:
    output:
        hp1_fasta="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap1.p_ctg.fasta",
        hp2_fasta="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap2.p_ctg.fasta"
    input:
        hp1_gfa="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap1.p_ctg.gfa",
        hp2_gfa="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap2.p_ctg.gfa"
    benchmark: "benchmarks/{sample_id}/hs-{k}/convert_gfa_to_fasta.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/convert_gfa_to_fasta.log"
    resources:
        mem_mb=8500,
        runtime=2*60,
        slurm_partition=choose_partition(2)
    shell:
        """
        eval "$(micromamba shell hook --shell bash)"
        # Convert gfa to fasta
        micromamba activate /private/home/kkyriaki/micromamba/envs/gfatools
        gfatools gfa2fa {input.hp1_gfa} > {output.hp1_fasta}
        gfatools gfa2fa {input.hp2_gfa} > {output.hp2_fasta}
        """

rule combine_hifiasm_hap1_and_hap2_fastas:
    output:
        hifiasm_assembly="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.fasta"
    input:
        hap1_fasta="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap1.p_ctg.fasta",
        hap2_fasta="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap2.p_ctg.fasta"
    resources:
        mem_mb=lambda wildcards, input, attempt: get_mem_mb(input, buffer_factor=1.2, min_mb=1000),
        runtime=5*60,
        slurm_partition=choose_partition(5)
    shell:
        """
        cat {input.hap1_fasta} {input.hap2_fasta} > {output.hifiasm_assembly}
        """

rule align_hifiasm_assembly_to_reference:
    output:
        bam="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}_hifiasm_to_hg002_minimap_{asm_preset}.bam",
        bai="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}_hifiasm_to_hg002_minimap_{asm_preset}.bam.bai"
    input:
        hg002_reference=config["HG002v1_1_ref"],
        hifiasm_assembly="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.fasta"
    params:
        asm_preset=config["MINIMAP"]["asmPreset"]
    benchmark: "benchmarks/{sample_id}/hs-{k}/align_hifiasm_assembly_to_reference_{asm_preset}.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/align_hifiasm_assembly_to_reference_{asm_preset}.log"
    threads: 64
    resources:
        mem_mb=54000,
        runtime=450*60,
        slurm_partition=choose_partition(450)
    shell:
        """
        minimap2 -t {threads} -I 20G -ax {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference} {input.hifiasm_assembly} | \
            samtools sort -@ {threads} -o {output.bam} -
        samtools index {output.bam}
        """

rule align_pseudohaplotype_hifiasm_assembly_to_reference:
    output:
        both_haps_paf="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps.paf",
        both_haps_bam="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps.bam"
    input:
        hg002_reference=config["HG002v1_1_ref"],
        hifiasm_assembly="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.fasta"
    benchmark: "benchmarks/{sample_id}/hs-{k}/align_pseudohaplotype_hifiasm_assembly_to_reference.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/align_pseudohaplotype_hifiasm_assembly_to_reference.log"
    threads: 64
    resources:
        mem_mb=54000,
        cores=64,
        slurm_partition="long"
    shell:
        """
        echo "Aligning both haplotypes of hifiasm assembly to reference to generate PAF"
        minimap2 -t {threads} -I 20G -cx asm10 -K 1M --eqx --cs {input.hg002_reference} {input.hifiasm_assembly} > {output.both_haps_paf}

        echo "Aligning both haplotypes of hifiasm assembly to reference to generate BAM"
        minimap2 -t {threads} -I 20G -ax asm10 -K 1M --eqx --cs {input.hg002_reference} {input.hifiasm_assembly} | \
            samtools sort -@ {threads} -o {output.both_haps_bam} -
        samtools index {output.both_haps_bam}
        """

rule get_pseudohaplotype_hifiasm_assembly_coverage_stats:
    output:
        assembly_stats="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps_assembly_stats.tsv",
        assembly_stats_both_strands="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps_assembly_stats_both_strands.tsv",
        per_chrom_stats="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps_per_chrom.tsv",
        per_chrom_stats_both_strands="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps_per_chrom_both_strands.tsv",
        contig_details="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps_contig_details.tsv",
        contig_details_both_strands="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps_contig_details_both_strands.tsv"
    input:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/calculate_alignment_n50s_new.py",
        both_haps_paf="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps.paf",
        reference_fai=config["HG002v1_1_ref_index"],
        censat_bed=config["HG002v1_1_censat_bed"],
    params:
        uncovered_bed_prefix="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps_uncovered",
        uncovered_bed_prefix_both_strands="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps_uncovered_both_strands",
        exclude_chroms="chrX,chrY,chrM",
    benchmark: "benchmarks/{sample_id}/hs-{k}/get_pseudohaplotype_hifiasm_assembly_coverage_stats.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/get_pseudohaplotype_hifiasm_assembly_coverage_stats.log"
    resources:
        mem_mb=1000,
        cores=1,
        slurm_partition="short"
    shell:
        """
        python {input.script} \
            {input.both_haps_paf} \
            -o {output.assembly_stats} \
            --reference-fai {input.reference_fai} \
            --censat-bed {input.censat_bed} \
            --exclude-chroms {params.exclude_chroms} \
            --per-chrom-stats {output.per_chrom_stats} \
            --uncovered-bed {params.uncovered_bed_prefix} \
            --contig-details {output.contig_details} \
            2> {log}

        python {input.script} \
            {input.both_haps_paf} \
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


#-------- hifiasm r_utg assembly rules --------#
rule convert_r_utg_gfa_to_fasta:
    output:
        r_utg_fasta="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.r_utg.fasta"
    benchmark: "benchmarks/{sample_id}/hs-{k}/convert_r_utg_gfa_to_fasta.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/convert_r_utg_gfa_to_fasta.log"
    resources:
        mem_mb=8500,
        runtime=2*60,
        slurm_partition=choose_partition(2)
    shell:
        """
        eval "$(micromamba shell hook --shell bash)"
        # Convert gfa to fasta
        micromamba activate /private/home/kkyriaki/micromamba/envs/gfatools
        R_UTG_GFA=results_hs/hs-{wildcards.k}/{wildcards.sample_id}/hifiasm/{wildcards.sample_id}.bp.r_utg.gfa
        gfatools gfa2fa $R_UTG_GFA > {output.r_utg_fasta}
        """

rule align_r_utg_hifiasm_assembly_to_reference:
    output:
        r_utg_fasta_paf="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf",
        bam="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}_r_utg_to_hg002_minimap_asm10.bam",
        bai="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}_r_utg_to_hg002_minimap_asm10.bam.bai"
    input:
        hg002_reference=config["HG002v1_1_ref"],
        r_utg_fasta="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.r_utg.fasta"
    benchmark: "benchmarks/{sample_id}/hs-{k}/align_r_utg_hifiasm_assembly_to_reference.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/align_r_utg_hifiasm_assembly_to_reference.log"
    threads: 128
    resources:
        mem_mb=100000,
        cores=128,
        slurm_partition="long"
    shell:
        """
        # minimap
        minimap2 -t {threads} -I 20G -cx asm10 -K 1M --eqx --cs {input.hg002_reference} {input.r_utg_fasta} > {output.r_utg_fasta_paf}

        # Minimap
        minimap2 -t {threads} -I 20G -ax asm10 -K 1M --eqx --cs {input.hg002_reference} {input.r_utg_fasta} | \
            samtools sort -@ {threads} -o {output.bam} -
        samtools index {output.bam}
        """


rule align_r_utg_hifiasm_assembly_to_reference_stats_with_analysePaf:
    output:
        r_utg_paf_analysepaf_stats="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf_analysepaf_stats.tsv"
    input:
        hg002_reference=config["HG002v1_1_ref"],
        r_utg_fasta_paf="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf",
    benchmark: "benchmarks/{sample_id}/hs-{k}/align_r_utg_hifiasm_assembly_to_reference_stats_with_analysePaf.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/align_r_utg_hifiasm_assembly_to_reference_stats_with_analysePaf.log"
    resources:
        mem_mb=10000,
        cores=1,
        slurm_partition="short"
    shell:
        """
        # analysePaf
        /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf \
            --input {input.r_utg_fasta_paf} \
            --output {input.r_utg_fasta_paf}_analysepaf \
            --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0
        """

################################################################################
# Clip censats from hifiasm assembly PAF
################################################################################
rule clip_censats_from_r_utg_hifiasm_assembly_paf:
    output:
        censat_clipped_paf="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf_censat_clipped.paf"
    input:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/clip_censats_from_paf.py",
        paf="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf",
        censat_bed=config["HG002v1_1_censat_bed"]
    params:
        skip_chroms=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if SKIP_CHROMOSOMES else ""
    benchmark: "benchmarks/{sample_id}/hs-{k}/clip_censats_from_r_utg_hifiasm_assembly_paf.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/clip_censats_from_r_utg_hifiasm_assembly_paf.log"
    resources:
        mem_mb=1000,
        cores=1,
        slurm_partition="short"
    shell:
        """
        python {input.script} {input.paf} {input.censat_bed} -o {output.censat_clipped_paf} {params.skip_chroms} > {log} 2>&1
        """

rule align_censat_clipped_r_utg_hifiasm_assembly_to_reference_stats_with_analysePaf:
    output:
        censat_clipped_paf_analysepaf_stats="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf_censat_clipped.paf_analysepaf_stats.tsv"
    input:
        censat_clipped_paf="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf_censat_clipped.paf"
    benchmark: "benchmarks/{sample_id}/hs-{k}/align_censat_clipped_r_utg_hifiasm_assembly_to_reference_stats_with_analysePaf.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/align_censat_clipped_r_utg_hifiasm_assembly_to_reference_stats_with_analysePaf.log"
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

################################################################################
# SV calls from the censat-clipped r_utg hifiasm assembly PAF (mirrors the PGA
# rule `get_svs_from_pga_assembly_paf_against_hg002` in stitching_assemblies.smk).
# Gated on RUN_SV_DEBUGGING for parity with the PGA side.
################################################################################
if config.get("RUN_SV_DEBUGGING"):
    rule get_svs_from_r_utg_hifiasm_assembly_paf_against_hg002:
        output:
            svs_tsv="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf_censat_clipped.svs.all.tsv"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/call_svs_from_paf.py",
            censat_clipped_paf="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf_censat_clipped.paf"
        benchmark: "benchmarks/{sample_id}/hs-{k}/get_svs_from_r_utg_hifiasm_assembly_paf_against_hg002.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}/get_svs_from_r_utg_hifiasm_assembly_paf_against_hg002.log"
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

################################################################################
# Get coverage stats for r_utg hifiasm assembly
################################################################################
rule get_r_utg_hifiasm_assembly_coverage_stats:
    output:
        assembly_stats="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg_assembly_stats.tsv",
        assembly_stats_both_strands="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg_assembly_stats_both_strands.tsv",
        per_chrom_stats="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg_per_chrom.tsv",
        per_chrom_stats_both_strands="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg_per_chrom_both_strands.tsv",
        contig_details="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg_contig_details.tsv",
        contig_details_both_strands="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg_contig_details_both_strands.tsv",
    input:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/calculate_alignment_n50s_new.py",
        r_utg_hifiasm_assembly_paf="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf",
        reference_fai=config["HG002v1_1_ref_index"],
        censat_bed=config["HG002v1_1_censat_bed"],
    params:
        uncovered_bed_prefix="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg_uncovered",
        uncovered_bed_prefix_both_strands="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg_uncovered_both_strands",
        exclude_chroms="chrX,chrY,chrM",
    benchmark: "benchmarks/{sample_id}/hs-{k}/get_r_utg_hifiasm_assembly_coverage_stats.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/get_r_utg_hifiasm_assembly_coverage_stats.log"
    resources:
        mem_mb=1000,
        cores=1,
        slurm_partition="short"
    shell:
        """
        python {input.script} \
            {input.r_utg_hifiasm_assembly_paf} \
            -o {output.assembly_stats} \
            --reference-fai {input.reference_fai} \
            --censat-bed {input.censat_bed} \
            --exclude-chroms {params.exclude_chroms} \
            --per-chrom-stats {output.per_chrom_stats} \
            --uncovered-bed {params.uncovered_bed_prefix} \
            --contig-details {output.contig_details} \
            2> {log}

        python {input.script} \
            {input.r_utg_hifiasm_assembly_paf} \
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

###################################################
########## Hifiasm with HiC mode #################
###################################################
rule run_hifiasm_with_hic_reads:
    # it took >16hrs to run on 256 cores
    output:
        hic_asm_hap1_p_ctg_gfa="results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap1.p_ctg.gfa",
        hic_asm_hap2_p_ctg_gfa="results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap2.p_ctg.gfa",
    input:
        hc1_fq=config["HIC_DATA"]["R1"],
        hc2_fq=config["HIC_DATA"]["R2"],
        ont_r10_sequence=get_ont_r10_fastq
    params:
        # hifiasm auto-appends ".hic.hap{1,2}.p_ctg.gfa" to this prefix — do
        # NOT include ".hic" here or output filenames get doubled (".hic.hic.").
        hic_asm_name="results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm"
    benchmark: "benchmarks/{sample_id}/hs-{k}/run_hifiasm_with_hic_reads.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/run_hifiasm_with_hic_reads.log"
    threads: 256
    resources:
        mem_mb=1024000,
        cores=256,
        slurm_partition="long"
    shell:
        """
        eval "$(micromamba shell hook --shell bash)"
        # Run hifiasm
        micromamba activate /private/home/kkyriaki/micromamba/envs/hifiasm_v0.25.0
        hifiasm -o {params.hic_asm_name} -t {threads} --h1 {input.hc1_fq} --h2 {input.hc2_fq} {input.ont_r10_sequence}
        """

rule convert_hifiasm_with_hic_reads_gfa_to_fasta:
    output:
        hic_asm_hap1_p_ctg_fasta="results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap1.p_ctg.fasta",
        hic_asm_hap2_p_ctg_fasta="results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap2.p_ctg.fasta"
    input:
        hic_asm_hap1_p_ctg_gfa="results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap1.p_ctg.gfa",
        hic_asm_hap2_p_ctg_gfa="results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap2.p_ctg.gfa"
    resources:
        mem_mb=8500,
        runtime=2*60,
        slurm_partition=choose_partition(2)
    shell:
        """
        eval "$(micromamba shell hook --shell bash)"
        # Convert gfa to fasta
        micromamba activate /private/home/kkyriaki/micromamba/envs/gfatools
        gfatools gfa2fa {input.hic_asm_hap1_p_ctg_gfa} > {output.hic_asm_hap1_p_ctg_fasta}
        gfatools gfa2fa {input.hic_asm_hap2_p_ctg_gfa} > {output.hic_asm_hap2_p_ctg_fasta}
        """

rule combine_hifiasm_with_hic_reads_hap1_and_hap2_fastas:
    output:
        hifiasm_assembly="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}.hic_assembly.asm.hic.fasta"
    input:
        hic_asm_hap1_p_ctg_fasta="results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap1.p_ctg.fasta",
        hic_asm_hap2_p_ctg_fasta="results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap2.p_ctg.fasta"
    resources:
        mem_mb=100,
        cores=1,
        slurm_partition="short"
    shell:
        """
        cat {input.hic_asm_hap1_p_ctg_fasta} {input.hic_asm_hap2_p_ctg_fasta} > {output.hifiasm_assembly}
        """

rule align_hifiasm_with_hic_reads_assembly_to_reference:
    output:
        paf="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10.paf",
    input:
        hg002_reference=config["HG002v1_1_ref"],
        hifiasm_assembly="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}.hic_assembly.asm.hic.fasta"
    benchmark: "benchmarks/{sample_id}/hs-{k}/align_hifiasm_with_hic_reads_assembly_to_reference.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/align_hifiasm_with_hic_reads_assembly_to_reference.log"
    threads: 64
    resources:
        mem_mb=54000,
        cores=64,
        slurm_partition="long"
    shell:
        """
        minimap2 -t {threads} -I 20G -cx asm10 -K 1M --eqx --cs {input.hg002_reference} {input.hifiasm_assembly} > {output.paf} 2> {log}
        """

rule align_hifiasm_with_hic_reads_assembly_to_reference_stats_with_analysePaf:
    output:
        hifiasm_paf_analysepaf_stats="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10.paf_analysepaf_stats.tsv"
    input:
        hifiasm_hic_paf="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10.paf",
    benchmark: "benchmarks/{sample_id}/hs-{k}/align_hifiasm_with_hic_reads_assembly_to_reference_stats_with_analysePaf.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/align_hifiasm_with_hic_reads_assembly_to_reference_stats_with_analysePaf.log"
    resources:
        mem_mb=10000,
        cores=1,
        slurm_partition="short"
    shell:
        """
        # analysePaf
        /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf \
            --input {input.hifiasm_hic_paf} \
            --output {input.hifiasm_hic_paf}_analysepaf \
            --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0
        """


################################################################################
# Clip censats from hifiasm with HiC reads assembly PAF
################################################################################
rule clip_censats_from_hifiasm_with_hic_reads_assembly_paf:
    output:
        censat_clipped_paf="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10.paf_censat_clipped.paf"
    input:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/clip_censats_from_paf.py",
        paf="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10.paf",
        censat_bed=config["HG002v1_1_censat_bed"],
    params:
        skip_chroms=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if SKIP_CHROMOSOMES else ""
    benchmark: "benchmarks/{sample_id}/hs-{k}/clip_censats_from_hifiasm_with_hic_reads_assembly_paf.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/clip_censats_from_hifiasm_with_hic_reads_assembly_paf.log"
    resources:
        mem_mb=1000,
        cores=1,
        slurm_partition="short"
    shell:
        """
        python {input.script} {input.paf} {input.censat_bed} -o {output.censat_clipped_paf} {params.skip_chroms} > {log} 2>&1
        """

rule align_censat_clipped_hifiasm_with_hic_reads_assembly_to_reference_stats_with_analysePaf:
    output:
        censat_clipped_paf_analysepaf_stats="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10.paf_censat_clipped.paf_analysepaf_stats.tsv"
    input:
        censat_clipped_paf="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10.paf_censat_clipped.paf"
    benchmark: "benchmarks/{sample_id}/hs-{k}/align_censat_clipped_hifiasm_with_hic_reads_assembly_to_reference_stats_with_analysePaf.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/align_censat_clipped_hifiasm_with_hic_reads_assembly_to_reference_stats_with_analysePaf.log"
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

rule align_hifiasm_with_hic_reads_assembly_to_reference_get_bam_bai:
    output:
        bam="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10.bam",
        bai="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10.bam.bai"
    input:
        hg002_reference=config["HG002v1_1_ref"],
        hifiasm_assembly="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}.hic_assembly.asm.hic.fasta"
    benchmark: "benchmarks/{sample_id}/hs-{k}/align_hifiasm_with_hic_reads_assembly_to_reference_get_bam_bai.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/align_hifiasm_with_hic_reads_assembly_to_reference_get_bam_bai.log"
    threads: 64
    resources:
        mem_mb=54000,
        cores=64,
        slurm_partition="long"
    shell:
        """
        minimap2 -t {threads} -I 20G -ax asm10 -K 1M --eqx --cs {input.hg002_reference} {input.hifiasm_assembly} | \
            samtools sort -@ {threads} -o {output.bam} -
        samtools index {output.bam}
        """



################################################################################
# Get coverage stats for hifiasm with HiC reads assembly
################################################################################
rule get_hifiasm_with_hic_reads_assembly_coverage_stats:
    output:
        assembly_stats="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10_assembly_stats.tsv",
        assembly_stats_both_strands="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10_assembly_stats_both_strands.tsv",
        per_chrom_stats="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10_per_chrom.tsv",
        per_chrom_stats_both_strands="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10_per_chrom_both_strands.tsv",
        contig_details="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10_contig_details.tsv",
        contig_details_both_strands="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10_contig_details_both_strands.tsv",
    input:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/calculate_alignment_n50s_new.py",
        hifiasm_assembly_paf="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10.paf",
        reference_fai=config["HG002v1_1_ref_index"],
        censat_bed=config["HG002v1_1_censat_bed"],
    params:
        uncovered_bed_prefix="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10_uncovered",
        uncovered_bed_prefix_both_strands="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10_uncovered_both_strands",
        exclude_chroms="chrX,chrY,chrM",
    benchmark: "benchmarks/{sample_id}/hs-{k}/get_hifiasm_with_hic_reads_assembly_coverage_stats.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}/get_hifiasm_with_hic_reads_assembly_coverage_stats.log"
    resources:
        mem_mb=10000,
        cores=1,
        slurm_partition="medium"
    shell:
        """
        python {input.script} \
            {input.hifiasm_assembly_paf} \
            -o {output.assembly_stats} \
            --reference-fai {input.reference_fai} \
            --censat-bed {input.censat_bed} \
            --exclude-chroms {params.exclude_chroms} \
            --per-chrom-stats {output.per_chrom_stats} \
            --uncovered-bed {params.uncovered_bed_prefix} \
            --contig-details {output.contig_details} \
            2> {log}

        python {input.script} \
            {input.hifiasm_assembly_paf} \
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


if config.get("RUN_HAPDIFF") and config.get("RUN_HIFIASM"):
    rule run_hapdiff_with_hifiasm_assembly:
        output:
            hapdiff_phased_vcf="results_hs/hs-{k}/{sample_id}/hifiasm_SVs/hapdiff_{reference}{trf_wc}/hapdiff_phased.vcf.gz"
        input:
            reference_path=get_reference_path(),
            # trf_bed=get_reference_trf_bed_for_hapdiff(get_reference_name()),
            hap1_fasta="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap1.p_ctg.fasta",
            hap2_fasta="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap2.p_ctg.fasta"
        params:
            reference=get_reference_name(),
            trf_string=lambda wc: (f"--tandem-repeats {get_reference_trf_bed_for_hapdiff(wc.reference)}" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            hapdiff_output_dir="results_hs/hs-{k}/{sample_id}/hifiasm_SVs/hapdiff_{reference}{trf_wc}"
        threads: 64
        container: "docker://mkolmogo/hapdiff:0.9"
        log: "logs/{sample_id}/hs-{k}/hapdiff_with_hifiasm_assembly_{reference}{trf_wc}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}/hapdiff_with_hifiasm_assembly_{reference}{trf_wc}.benchmark.txt"
        resources:
            mem_mb=32000,
            cores=64,
            slurm_partition="medium"
        shell:
            """
            hapdiff.py --reference {input.reference_path} {params.trf_string} --pat {input.hap1_fasta} --mat {input.hap2_fasta} --out-dir {params.hapdiff_output_dir} -t {threads} > {log} 2>&1
            """

    rule get_hapdiff_vcf_stats_with_hifiasm_assembly:
        output:
            vcf_stats="results_hs/hs-{k}/{sample_id}/hifiasm_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_all_svs.tsv",
            filtered_hifiasm_vcf="results_hs/hs-{k}/{sample_id}/hifiasm_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_PASS.vcf"
        input:
            reference_path=get_reference_path(),
            sv_vcf_stats_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/sv_vcf_stats.py",
            hapdiff_phased_vcf="results_hs/hs-{k}/{sample_id}/hifiasm_SVs/hapdiff_{reference}{trf_wc}/hapdiff_phased.vcf.gz"
        params:
            reference=get_reference_name(),
            censat_bed=f"--censat-bed {config[get_reference_name()]['CENSAT_BED']}" if get_reference_name() == "CHM13" else "",
            censat_flank=f"--censat-flank {int(config.get('CENSAT_FLANK', 0))}" if int(config.get('CENSAT_FLANK', 0)) > 0 else "",
            skip_chrs=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if len(SKIP_CHROMOSOMES) > 0 else "",
            min_sv_len="--min-sv-len 0",
            disable_genotype_filter="--disable-genotype-filter",
            out_prefix="results_hs/hs-{k}/{sample_id}/hifiasm_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm"
        log: "logs/{sample_id}/hs-{k}/get_hapdiff_vcf_stats_with_hifiasm_assembly_{reference}{trf_wc}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}/get_hapdiff_vcf_stats_with_hifiasm_assembly_{reference}{trf_wc}.benchmark.txt"
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        shell:
            """
            hapdiff_out_dir=$(dirname {input.hapdiff_phased_vcf})
            hapdiff_unphased_vcf="$hapdiff_out_dir/hapdiff_unphased.vcf.gz"

            echo "Running SV VCF stats script..."
            {input.sv_vcf_stats_script} "$hapdiff_unphased_vcf" --out-prefix {params.out_prefix} {params.censat_bed} {params.censat_flank} {params.skip_chrs} {params.min_sv_len} {params.disable_genotype_filter} > {log} 2>&1

            echo "BGZipping and indexing filtered hapdiff VCF..."
            bgzip -c {output.filtered_hifiasm_vcf} > {output.filtered_hifiasm_vcf}.gz
            tabix -p vcf {output.filtered_hifiasm_vcf}.gz
            """

if config.get("RUN_DIPCALL") and config.get("RUN_HIFIASM"):
    rule run_dipcall_with_hifiasm_assembly:
            ## Dipcall currently requires a PAR regions BED file for Male samples.
            ## Dipcall uses the PAR BED file to distinguish what it needs to treat as Diploid region and what needs to be Haploid in sex-chromsomes.
            ## In females (XX), it doesn't need a BED file since X is diploid
            ## In males (XY), only the PAR regions will be treated as diploid
            ## NOTE: I could find the CHM13 PAR coodinates, but leaving it for now. Will remove variants called in chrY later before benchmarking
        output:
            dipcall_vcf="results_hs/hs-{k}/{sample_id}/hifiasm_SMVs/dipcall_{reference}/dipcall_hifiasm.dip.vcf.gz"
        input:
            reference_path=get_reference_path(),
            dipcall_kit_path="/private/groups/migalab/shnegi/apps/dipcall.kit",
            hap1_fasta="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap1.p_ctg.fasta",
            hap2_fasta="results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap2.p_ctg.fasta"
        params:
            reference=get_reference_name(),
            out_prefix="results_hs/hs-{k}/{sample_id}/hifiasm_SMVs/dipcall_{reference}/dipcall_hifiasm"
        threads: 64
        log: "logs/{sample_id}/hs-{k}/dipcall_with_hifiasm_assembly_{reference}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}/dipcall_with_hifiasm_assembly_{reference}.benchmark.txt"
        resources:
            mem_mb=32000,
            cores=64,
            slurm_partition="medium"
        shell:
            """
            # For CHM13, using the female command. For GRCh38, using the male command

            if [[ {params.reference} == "CHM13" ]]; then
                {input.dipcall_kit_path}/run-dipcall {params.out_prefix} {input.reference_path} {input.hap1_fasta} {input.hap2_fasta} > {params.out_prefix}.mak
                make -j{threads} -f {params.out_prefix}.mak
            
            elif [[ {params.reference} == "GRCh38" ]]; then
                {input.dipcall_kit_path}/run-dipcall -x {input.dipcall_kit_path}/hs38.PAR.bed {params.out_prefix} {input.reference_path} {input.hap1_fasta} {input.hap2_fasta} > {params.out_prefix}.mak
                make -j{threads} -f {params.out_prefix}.mak
            
            else
                echo "Reference genome not supported currently"
                exit 1
            fi
            """

    rule get_dipcall_vcf_stats_with_hifiasm_assembly:
        output:
            vcf_stats="results_hs/hs-{k}/{sample_id}/hifiasm_SMVs/dipcall_{reference}/dipcall_hifiasm.norm_all_smallvars.tsv",
            filtered_dipcall_vcf="results_hs/hs-{k}/{sample_id}/hifiasm_SMVs/dipcall_{reference}/dipcall_hifiasm.norm_PASS.vcf"
        input:
            dipcall_vcf_stats_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/dipcall_smvar_stats.py",
            dipcall_vcf="results_hs/hs-{k}/{sample_id}/hifiasm_SMVs/dipcall_{reference}/dipcall_hifiasm.dip.vcf.gz"
        params:
            reference=get_reference_name(),
            reference_path=get_reference_path(),
            skip_chrs=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if len(SKIP_CHROMOSOMES) > 0 else "",
            bp_threshold=50,
            out_prefix="results_hs/hs-{k}/{sample_id}/hifiasm_SMVs/dipcall_{reference}/dipcall_hifiasm"
        threads: 8
        log: "logs/{sample_id}/hs-{k}/get_dipcall_vcf_stats_with_hifiasm_assembly_{reference}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}/get_dipcall_vcf_stats_with_hifiasm_assembly_{reference}.benchmark.txt"
        resources:
            mem_mb=100,
            cores=8,
            slurm_partition="short"
        shell:
            """
            ### normalise VCF
            bcftools norm -f {params.reference_path} -m -any --check-ref x --threads {threads} -Ou {input.dipcall_vcf} | bcftools sort -Oz -o {params.out_prefix}.norm.vcf.gz
            tabix -p vcf {params.out_prefix}.norm.vcf.gz

            ### get the stats ###
            {input.dipcall_vcf_stats_script} {params.out_prefix}.norm.vcf.gz --out-prefix {params.out_prefix}.norm --bp-threshold {params.bp_threshold} {params.skip_chrs} > {log} 2>&1

            bgzip -c {output.filtered_dipcall_vcf} > {output.filtered_dipcall_vcf}.gz
            tabix -p vcf {output.filtered_dipcall_vcf}.gz
            """



#### HIFIASM with Hi-C reads rules ####
if config.get("RUN_HAPDIFF") and config.get("RUN_HIFIASM_WITH_HIC_READS"):
    rule run_hapdiff_with_hifiasm_assembly_with_hic_reads:
        output:
            hapdiff_phased_vcf="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SVs/hapdiff_{reference}{trf_wc}/hapdiff_phased.vcf.gz"
        input:
            reference_path=get_reference_path(),
            # trf_bed=get_reference_trf_bed_for_hapdiff(get_reference_name()),
            hap1_fasta="results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap1.p_ctg.fasta",
            hap2_fasta="results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap2.p_ctg.fasta"
        params:
            reference=get_reference_name(),
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            trf_string=lambda wc: (f"--tandem-repeats {get_reference_trf_bed_for_hapdiff(wc.reference)}" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            hapdiff_output_dir="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SVs/hapdiff_{reference}{trf_wc}"
        threads: 64
        container: "docker://mkolmogo/hapdiff:0.9"
        log: "logs/{sample_id}/hs-{k}/hapdiff_with_hifiasm_assembly_with_hic_reads_{reference}{trf_wc}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}/hapdiff_with_hifiasm_assembly_with_hic_reads_{reference}{trf_wc}.benchmark.txt"
        resources:
            mem_mb=32000,
            cores=64,
            slurm_partition="medium"
        shell:
            """
            hapdiff.py --reference {input.reference_path} {params.trf_string} --pat {input.hap1_fasta} --mat {input.hap2_fasta} --out-dir {params.hapdiff_output_dir} -t {threads} > {log} 2>&1
            """

    rule get_hapdiff_vcf_stats_with_hifiasm_assembly_with_hic_reads:
        output:
            vcf_stats="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_hic_all_svs.tsv",
            filtered_hifiasm_hic_vcf="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_hic_PASS.vcf"
        input:
            reference_path=get_reference_path(),
            sv_vcf_stats_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/sv_vcf_stats.py",
            hapdiff_phased_vcf="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SVs/hapdiff_{reference}{trf_wc}/hapdiff_phased.vcf.gz"
        params:
            reference=get_reference_name(),
            censat_bed=f"--censat-bed {config[get_reference_name()]['CENSAT_BED']}" if get_reference_name() == "CHM13" else "",
            censat_flank=f"--censat-flank {int(config.get('CENSAT_FLANK', 0))}" if int(config.get('CENSAT_FLANK', 0)) > 0 else "",
            skip_chrs=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if len(SKIP_CHROMOSOMES) > 0 else "",
            min_sv_len="--min-sv-len 0",
            disable_genotype_filter="--disable-genotype-filter",
            out_prefix="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_hic"
        log: "logs/{sample_id}/hs-{k}/get_hapdiff_vcf_stats_with_hifiasm_assembly_with_hic_reads_{reference}{trf_wc}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}/get_hapdiff_vcf_stats_with_hifiasm_assembly_with_hic_reads_{reference}{trf_wc}.benchmark.txt"
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        shell:
            """
            hapdiff_out_dir=$(dirname {input.hapdiff_phased_vcf})
            hapdiff_unphased_vcf="$hapdiff_out_dir/hapdiff_unphased.vcf.gz"

            echo "Running SV VCF stats script..."
            {input.sv_vcf_stats_script} "$hapdiff_unphased_vcf" --out-prefix {params.out_prefix} {params.censat_bed} {params.censat_flank} {params.skip_chrs} {params.min_sv_len} {params.disable_genotype_filter} > {log} 2>&1

            echo "BGZipping and indexing filtered hapdiff VCF..."
            bgzip -c {output.filtered_hifiasm_hic_vcf} > {output.filtered_hifiasm_hic_vcf}.gz
            tabix -p vcf {output.filtered_hifiasm_hic_vcf}.gz
            """


if config.get("RUN_DIPCALL") and config.get("RUN_HIFIASM_WITH_HIC_READS"):
    rule run_dipcall_with_hifiasm_assembly_with_hic_reads:
        output:
            dipcall_vcf="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SMVs/dipcall_{reference}/dipcall_hifiasm_hic.dip.vcf.gz"
        input:
            reference_path=get_reference_path(),
            dipcall_kit_path="/private/groups/migalab/shnegi/apps/dipcall.kit",
            hap1_fasta="results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap1.p_ctg.fasta",
            hap2_fasta="results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap2.p_ctg.fasta"
        params:
            reference=get_reference_name(),
            out_prefix="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SMVs/dipcall_{reference}/dipcall_hifiasm_hic"
        threads: 64
        log: "logs/{sample_id}/hs-{k}/dipcall_with_hifiasm_assembly_with_hic_reads_{reference}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}/dipcall_with_hifiasm_assembly_with_hic_reads_{reference}.benchmark.txt"
        resources:
            mem_mb=32000,
            cores=64,
            slurm_partition="medium"
        shell:
            """
            # For CHM13, using the female command. For GRCh38, using the male command

            if [[ {params.reference} == "CHM13" ]]; then
                {input.dipcall_kit_path}/run-dipcall {params.out_prefix} {input.reference_path} {input.hap1_fasta} {input.hap2_fasta} > {params.out_prefix}.mak
                make -j{threads} -f {params.out_prefix}.mak
            
            elif [[ {params.reference} == "GRCh38" ]]; then
                {input.dipcall_kit_path}/run-dipcall -x {input.dipcall_kit_path}/hs38.PAR.bed {params.out_prefix} {input.reference_path} {input.hap1_fasta} {input.hap2_fasta} > {params.out_prefix}.mak
                make -j{threads} -f {params.out_prefix}.mak
            
            else
                echo "Reference genome not supported currently"
                exit 1
            fi
            """
        
    rule get_dipcall_vcf_stats_with_hifiasm_assembly_with_hic_reads:
        output:
            vcf_stats="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SMVs/dipcall_{reference}/dipcall_hifiasm_hic.norm_all_smallvars.tsv",
            filtered_dipcall_vcf="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SMVs/dipcall_{reference}/dipcall_hifiasm_hic.norm_PASS.vcf"
        input:
            dipcall_vcf_stats_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/dipcall_smvar_stats.py",
            dipcall_vcf="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SMVs/dipcall_{reference}/dipcall_hifiasm_hic.dip.vcf.gz"
        params:
            reference=get_reference_name(),
            reference_path=get_reference_path(),
            skip_chrs=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if len(SKIP_CHROMOSOMES) > 0 else "",
            bp_threshold=50,
            out_prefix="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SMVs/dipcall_{reference}/dipcall_hifiasm_hic"
        threads: 8
        log: "logs/{sample_id}/hs-{k}/get_dipcall_vcf_stats_with_hifiasm_assembly_with_hic_reads_{reference}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}/get_dipcall_vcf_stats_with_hifiasm_assembly_with_hic_reads_{reference}.benchmark.txt"
        resources:
            mem_mb=100,
            cores=8,
            slurm_partition="short"
        shell:
            """
            ### normalise VCF
            bcftools norm -f {params.reference_path} -m -any --check-ref x --threads {threads} -Ou {input.dipcall_vcf} | bcftools sort -Oz -o {params.out_prefix}.norm.vcf.gz
            tabix -p vcf {params.out_prefix}.norm.vcf.gz

            ### get the stats ###
            {input.dipcall_vcf_stats_script} {params.out_prefix}.norm.vcf.gz --out-prefix {params.out_prefix}.norm --bp-threshold {params.bp_threshold} {params.skip_chrs} > {log} 2>&1

            bgzip -c {output.filtered_dipcall_vcf} > {output.filtered_dipcall_vcf}.gz
            tabix -p vcf {output.filtered_dipcall_vcf}.gz
            """

