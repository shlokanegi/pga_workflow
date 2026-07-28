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
            
            shasta --input {input.sample_fasta} --config /opt/shasta_config/Nanopore-R10-Fast-Nov2022.conf --assemblyDirectory $shasta_assembly_directory --threads {threads}
            """

    rule align_reads_to_shasta0_assembly_with_minimap2:
        output:
            reads_to_shasta0_assembly_bam="results_hs/hs-{k}{ds}/{sample_id}/shasta0/ShastaRun/reads_to_shasta0_assembly.bam"
        input:
            ont_r10_sequence=get_ont_r10_fastq,
            assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/shasta0/ShastaRun/Assembly.fasta"
        threads: 128
        log: "logs/{sample_id}/hs-{k}{ds}/align_reads_to_shasta0_assembly_with_minimap2.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/align_reads_to_shasta0_assembly_with_minimap2.benchmark.txt"
        resources:
            mem_mb=100000, # 100GB
            cores=128,
            slurm_partition="long"
        shell:
            """
            exec > {log} 2>&1
            set -eoux pipefail

            samtools fastq -TMm,Ml,MM,ML {input.ont_r10_sequence} | \
                minimap2 -ax map-ont {input.assembly_fasta} - -k 17 -y -K 5G -t {threads} | samtools sort -@32 -m 50G > {output.reads_to_shasta0_assembly_bam}
            
            samtools index -@ {threads} {output.reads_to_shasta0_assembly_bam}
            """

    rule run_hapdup_with_shasta0_assembly:
        output:
            hapdupDual1="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_dual_1.fasta",
            hapdupDual2="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_dual_2.fasta",
            hapdupPhased1="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_phased_1.fasta",
            hapdupPhased2="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_phased_2.fasta",
            hapdupPhaseBed1="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/phased_blocks_hp1.bed",
            hapdupPhaseBed2="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/phased_blocks_hp2.bed",
        input:
            reads_to_shasta0_assembly_bam="results_hs/hs-{k}{ds}/{sample_id}/shasta0/ShastaRun/reads_to_shasta0_assembly.bam",
            assembly_fasta="results_hs/hs-{k}{ds}/{sample_id}/shasta0/ShastaRun/Assembly.fasta"
        threads: 128
        container: "docker://mkolmogo/hapdup:0.12"
        log: "logs/{sample_id}/hs-{k}{ds}/run_hapdup_with_shasta0_assembly.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/run_hapdup_with_shasta0_assembly.benchmark.txt"
        resources:
            mem_mb=100000, # 100GB
            cores=128,
            slurm_partition="long"
        shell:
            """
            exec > {log} 2>&1
            set -eoux pipefail
            
            #Workaround for Python multiprocessing, fixes "AF_UNIX path too long"
            export TMPDIR="/tmp"

            output_dir=$(dirname {output.hapdupDual1})

            flye-samtools index -@ 10 {input.reads_to_shasta0_assembly_bam}
            hapdup --assembly {input.assembly_fasta} --bam {input.reads_to_shasta0_assembly_bam} --out-dir $output_dir -t {threads} --rtype ont --use-unphased
            """

    
    rule combine_hapdup_haplotypes:
        output:
            hapdup_dual_assembly="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_dual_assembly.fasta",
            hapdup_phased_assembly="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_phased_assembly.fasta",
        input:
            hapdupDual1="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_dual_1.fasta",
            hapdupDual2="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_dual_2.fasta",
            hapdupPhased1="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_phased_1.fasta",
            hapdupPhased2="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_phased_2.fasta",
        shell:
            """
            echo "Combining hapdup dual assemblies (prefixing contig names with hap1_/hap2_)"
            sed 's/^>/>hap1_/' {input.hapdupDual1} > {output.hapdup_dual_assembly}
            sed 's/^>/>hap2_/' {input.hapdupDual2} >> {output.hapdup_dual_assembly}

            echo "Combining hapdup phased assemblies (prefixing contig names with hap1_/hap2_)"
            sed 's/^>/>hap1_/' {input.hapdupPhased1} > {output.hapdup_phased_assembly}
            sed 's/^>/>hap2_/' {input.hapdupPhased2} >> {output.hapdup_phased_assembly}
            """

    rule align_shasta_hapdup_phased_assembly_to_reference:
        output:
            paf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/assembly_alignment/hapdup_phased_assembly_to_hg002.paf"
        input:
            shasta_hapdup_phased_assembly="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_phased_assembly.fasta",
            hg002_reference=config["HG002v1_1_ref"],
        threads: 64
        resources:
            mem_mb=100000, # 100GB
            cores=64,
            slurm_partition="long"
        log: "logs/{sample_id}/hs-{k}{ds}/align_shasta_hapdup_phased_assembly_to_reference.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/align_shasta_hapdup_phased_assembly_to_reference.benchmark.txt"
        shell:
            """
            minimap2 -t {threads} -I 20G -cx asm10 -K 0M --eqx --cs {input.hg002_reference} {input.shasta_hapdup_phased_assembly} > {output.paf}
            """
    rule align_shasta_hapdup_phased_assembly_to_reference_analysepaf:
        output:
            stats="results_hs/hs-{k}{ds}/{sample_id}/shasta0/assembly_alignment/hapdup_phased_assembly_to_hg002.paf_analysepaf_stats.tsv"
        input:
            paf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/assembly_alignment/hapdup_phased_assembly_to_hg002.paf"
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        log: "logs/{sample_id}/hs-{k}{ds}/align_shasta_hapdup_phased_assembly_to_reference_analysepaf.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/align_shasta_hapdup_phased_assembly_to_reference_analysepaf.benchmark.txt"
        shell:
            """
            /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf \
                --input {input.paf} \
                --output {input.paf}_analysepaf \
                --pixelsPerMb 10 \
                --minAlignmentQuality 1 \
                --minAlignmentLength 0
            """
    rule clip_censat_aligned_contigs_from_hapdup_phased_assembly_paf:
        output:
            censat_clipped_paf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/assembly_alignment/hapdup_phased_assembly_to_hg002.paf_censat_clipped.paf"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/clip_censats_from_paf.py",
            censat_bed=config["HG002v1_1_censat_bed"],
            paf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/assembly_alignment/hapdup_phased_assembly_to_hg002.paf"
        params:
            skip_chroms=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if SKIP_CHROMOSOMES else ""
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        log: "logs/{sample_id}/hs-{k}{ds}/clip_censat_aligned_contigs_from_hapdup_phased_assembly_paf.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/clip_censat_aligned_contigs_from_hapdup_phased_assembly_paf.benchmark.txt"
        shell:
            """
            python {input.script} {input.paf} {input.censat_bed} -o {output.censat_clipped_paf} {params.skip_chroms} > {log} 2>&1
            """
    rule get_censat_clipped_hapdup_phased_assembly_paf_analysepaf_stats:
        output:
            stats="results_hs/hs-{k}{ds}/{sample_id}/shasta0/assembly_alignment/hapdup_phased_assembly_to_hg002.paf_censat_clipped.paf_analysepaf_stats.tsv"
        input:
            censat_clipped_paf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/assembly_alignment/hapdup_phased_assembly_to_hg002.paf_censat_clipped.paf"
        shell:
            """
            /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf \
                --input {input.censat_clipped_paf} \
                --output {input.censat_clipped_paf}_analysepaf \
                --pixelsPerMb 10 \
                --minAlignmentQuality 1 \
                --minAlignmentLength 0
            """
    
    rule align_shasta_hapdup_dual_assembly_to_reference:
        output:
            paf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/assembly_alignment/hapdup_dual_assembly_to_hg002.paf"
        input:
            shasta_hapdup_dual_assembly="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_dual_assembly.fasta",
            hg002_reference=config["HG002v1_1_ref"],
        threads: 64
        resources:
            mem_mb=100000, # 100GB
            cores=64,
            slurm_partition="long"
        log: "logs/{sample_id}/hs-{k}{ds}/align_shasta_hapdup_dual_assembly_to_reference.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/align_shasta_hapdup_dual_assembly_to_reference.benchmark.txt"
        shell:
            """
            minimap2 -t {threads} -I 20G -cx asm10 -K 0M --eqx --cs {input.hg002_reference} {input.shasta_hapdup_dual_assembly} > {output.paf}
            """
    rule align_shasta_hapdup_dual_assembly_to_reference_analysepaf:
        output:
            stats="results_hs/hs-{k}{ds}/{sample_id}/shasta0/assembly_alignment/hapdup_dual_assembly_to_hg002.paf_analysepaf_stats.tsv"
        input:
            paf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/assembly_alignment/hapdup_dual_assembly_to_hg002.paf"
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        log: "logs/{sample_id}/hs-{k}{ds}/align_shasta_hapdup_dual_assembly_to_reference_analysepaf.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/align_shasta_hapdup_dual_assembly_to_reference_analysepaf.benchmark.txt"
        shell:
            """
            /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf \
                --input {input.paf} \
                --output {input.paf}_analysepaf \
                --pixelsPerMb 10 \
                --minAlignmentQuality 1 \
                --minAlignmentLength 0
            """
    rule clip_censat_aligned_contigs_from_hapdup_dual_assembly_paf:
        output:
            censat_clipped_paf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/assembly_alignment/hapdup_dual_assembly_to_hg002.paf_censat_clipped.paf"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/clip_censats_from_paf.py",
            censat_bed=config["HG002v1_1_censat_bed"],
            paf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/assembly_alignment/hapdup_dual_assembly_to_hg002.paf"
        params:
            skip_chroms=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if SKIP_CHROMOSOMES else ""
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        log: "logs/{sample_id}/hs-{k}{ds}/clip_censat_aligned_contigs_from_hapdup_dual_assembly_paf.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/clip_censat_aligned_contigs_from_hapdup_dual_assembly_paf.benchmark.txt"
        shell:
            """
            python {input.script} {input.paf} {input.censat_bed} -o {output.censat_clipped_paf} {params.skip_chroms} > {log} 2>&1
            """
    rule get_censat_clipped_hapdup_dual_assembly_paf_analysepaf_stats:
        output:
            stats="results_hs/hs-{k}{ds}/{sample_id}/shasta0/assembly_alignment/hapdup_dual_assembly_to_hg002.paf_censat_clipped.paf_analysepaf_stats.tsv"
        input:
            censat_clipped_paf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/assembly_alignment/hapdup_dual_assembly_to_hg002.paf_censat_clipped.paf"
        shell:
            """
            /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf \
                --input {input.censat_clipped_paf} \
                --output {input.censat_clipped_paf}_analysepaf \
                --pixelsPerMb 10 \
                --minAlignmentQuality 1 \
                --minAlignmentLength 0
            """


if config.get("RUN_SHASTA0") and config.get("RUN_HAPDIFF"):
    rule run_hapdiff_with_shasta0_hapdup_phased_assembly:
        output:
            hapdiff_phased_vcf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_phased.vcf.gz"
        input:
            reference_path=get_reference_path(),
            # trf_bed=get_reference_trf_bed_for_hapdiff(get_reference_name()),
            hapdupPhased1="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_phased_1.fasta",
            hapdupPhased2="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_phased_2.fasta",
        params:
            reference=get_reference_name(),
            trf_string=lambda wc: (f"--tandem-repeats {get_reference_trf_bed_for_hapdiff(wc.reference)}" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            hapdiff_output_dir="results_hs/hs-{k}{ds}/{sample_id}/shasta0/structural_variants/hapdiff_{reference}{trf_wc}"
        threads: 64
        container: "docker://mkolmogo/hapdiff:0.9"
        log: "logs/{sample_id}/hs-{k}{ds}/shasta0/run_hapdiff_{reference}{trf_wc}_with_shasta0_hapdup_phased_assembly.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/shasta0/run_hapdiff_{reference}{trf_wc}_with_shasta0_hapdup_phased_assembly.benchmark.txt"
        resources:
            mem_mb=32000,
            cores=64,
            slurm_partition="medium"
        shell:
            """
            shasta0_dir=results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/shasta0/hapdup
            sed 's/^>/>hap1_/' {input.hapdupPhased1} > $shasta0_dir/hapdup_phased_1_Hap1.fasta
            sed 's/^>/>hap2_/' {input.hapdupPhased2} > $shasta0_dir/hapdup_phased_2_Hap2.fasta

            hapdiff.py --reference {input.reference_path} {params.trf_string} --pat $shasta0_dir/hapdup_phased_1_Hap1.fasta --mat $shasta0_dir/hapdup_phased_2_Hap2.fasta --out-dir {params.hapdiff_output_dir} -t {threads} > {log} 2>&1
            """

    rule get_hapdiff_vcf_stats_for_hapdup_phased_assembly:
        output:
            vcf_stats="results_hs/hs-{k}{ds}/{sample_id}/shasta0/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_PGA_all_svs.tsv",
            filtered_hapdup_vcf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_PGA_PASS.vcf"
        input:
            reference_path=get_reference_path(),
            sv_vcf_stats_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/sv_vcf_stats.py",
            hapdiff_phased_vcf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_phased.vcf.gz"
        params:
            reference=get_reference_name(),
            censat_bed=f"--censat-bed {config[get_reference_name()]['CENSAT_BED']}" if get_reference_name() == "CHM13" else "",
            censat_flank=f"--censat-flank {int(config.get('CENSAT_FLANK', 0))}" if int(config.get('CENSAT_FLANK', 0)) > 0 else "",
            skip_chrs=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if len(SKIP_CHROMOSOMES) > 0 else "",
            min_sv_len="--min-sv-len 0",
            disable_genotype_filter="--disable-genotype-filter",
            out_prefix="results_hs/hs-{k}{ds}/{sample_id}/shasta0/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_PGA"
        log: "logs/{sample_id}/hs-{k}{ds}/shasta0/get_hapdiff_vcf_stats_for_hapdup_phased_assembly_{reference}{trf_wc}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/shasta0/get_hapdiff_vcf_stats_for_hapdup_phased_assembly_{reference}{trf_wc}.benchmark.txt"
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
            
            echo "BGZipping and indexing filtered PGA VCF..."
            bgzip -c {output.filtered_hapdup_vcf} > {output.filtered_hapdup_vcf}.gz
            tabix -p vcf {output.filtered_hapdup_vcf}.gz
            """

if config.get("RUN_SHASTA0") and config.get("RUN_DIPCALL"):
    rule run_dipcall_with_shasta0_hapdup_phased_assembly:
            ## Dipcall currently requires a PAR regions BED file for Male samples.
            ## Dipcall uses the PAR BED file to distinguish what it needs to treat as Diploid region and what needs to be Haploid in sex-chromsomes.
            ## In females (XX), it doesn't need a BED file since X is diploid
            ## In males (XY), only the PAR regions will be treated as diploid
            ## NOTE: I could find the CHM13 PAR coodinates, but leaving it for now. Will remove variants called in chrY later before benchmarking
        output:
            dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/small_variants/dipcall_{reference}/dipcall_shasta0_hapdup.dip.vcf.gz"
        input:
            reference_path=get_reference_path(),
            dipcall_kit_path="/private/groups/migalab/shnegi/apps/dipcall.kit",
            hapdupPhased1="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_phased_1.fasta",
            hapdupPhased2="results_hs/hs-{k}{ds}/{sample_id}/shasta0/hapdup/hapdup_phased_2.fasta",
        params:
            reference=get_reference_name(),
            out_prefix="results_hs/hs-{k}{ds}/{sample_id}/shasta0/small_variants/dipcall_{reference}/dipcall_shasta0_hapdup"
        threads: 64
        log: "logs/{sample_id}/hs-{k}{ds}/shasta0/run_dipcall_with_shasta0_hapdup_assembly_{reference}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/shasta0/run_dipcall_with_shasta0_hapdup_assembly_{reference}.benchmark.txt"
        resources:
            mem_mb=32000,
            cores=64,
            slurm_partition="medium"
        shell:
            """
            # For CHM13, using the female command. For GRCh38, using the male command

            if [[ {params.reference} == "CHM13" ]]; then
                {input.dipcall_kit_path}/run-dipcall {params.out_prefix} {input.reference_path} {input.hapdupPhased1} {input.hapdupPhased2} > {params.out_prefix}.mak
                make -j{threads} -f {params.out_prefix}.mak
            
            elif [[ {params.reference} == "GRCh38" ]]; then
                {input.dipcall_kit_path}/run-dipcall -x {input.dipcall_kit_path}/hs38.PAR.bed {params.out_prefix} {input.reference_path} {input.hapdupPhased1} {input.hapdupPhased2} > {params.out_prefix}.mak
                make -j{threads} -f {params.out_prefix}.mak
            
            else
                echo "Reference genome not supported currently"
                exit 1
            fi
            """

    rule get_dipcall_vcf_stats_with_shasta0_hapdup_assembly:
        output:
            vcf_stats="results_hs/hs-{k}{ds}/{sample_id}/shasta0/small_variants/dipcall_{reference}/dipcall_shasta0_hapdup.norm_all_smallvars.tsv",
            filtered_dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/small_variants/dipcall_{reference}/dipcall_shasta0_hapdup.norm_PASS.vcf"
        input:
            dipcall_vcf_stats_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/dipcall_smvar_stats.py",
            dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/small_variants/dipcall_{reference}/dipcall_shasta0_hapdup.dip.vcf.gz"
        params:
            reference=get_reference_name(),
            reference_path=get_reference_path(),
            skip_chrs=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if len(SKIP_CHROMOSOMES) > 0 else "",
            bp_threshold=50,
            out_prefix="results_hs/hs-{k}{ds}/{sample_id}/shasta0/small_variants/dipcall_{reference}/dipcall_shasta0_hapdup"
        threads: 8
        log: "logs/{sample_id}/hs-{k}{ds}/shasta0/get_dipcall_vcf_stats_with_shasta0_hapdup_assembly_{reference}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/shasta0/get_dipcall_vcf_stats_with_shasta0_hapdup_assembly_{reference}.benchmark.txt"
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

