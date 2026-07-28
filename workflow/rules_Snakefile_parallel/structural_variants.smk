if config.get("RUN_HAPDIFF"):
    rule run_hapdiff:
        output:
            hapdiff_phased_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}/hapdiff_phased.vcf.gz"
        input:
            reference_path=get_reference_path(),
            pseudo_hap1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap1.fasta",
            pseudo_hap2_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap2.fasta"
        params:
            reference=get_reference_name(),
            trf_string=lambda wc: (f"--tandem-repeats {get_reference_trf_bed_for_hapdiff(wc.reference)}" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            hapdiff_output_dir="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}"
        threads: 64
        container: "docker://mkolmogo/hapdiff:0.9"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_{p_k_c}.benchmark.txt"
        resources:
            mem_mb=32000,
            cores=64,
            slurm_partition="medium"
        shell:
            """
            hapdiff.py --reference {input.reference_path} {params.trf_string} --pat {input.pseudo_hap1_fasta} --mat {input.pseudo_hap2_fasta} --out-dir {params.hapdiff_output_dir} -t {threads} > {log} 2>&1
            """

    rule get_hapdiff_vcf_stats:
        output:
            vcf_stats="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}/hapdiff_PGA_all_svs.tsv",
            filtered_pga_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}/hapdiff_PGA_PASS.vcf"
        input:
            reference_path=get_reference_path(),
            sv_vcf_stats_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/sv_vcf_stats.py",
            hapdiff_phased_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}/hapdiff_phased.vcf.gz"
        params:
            reference=get_reference_name(),
            censat_bed=f"--censat-bed {config[get_reference_name()]['CENSAT_BED']}" if get_reference_name() == "CHM13" else "",
            censat_flank=f"--censat-flank {int(config.get('CENSAT_FLANK', 0))}" if int(config.get('CENSAT_FLANK', 0)) > 0 else "",
            skip_chrs=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if len(SKIP_CHROMOSOMES) > 0 else "",
            min_sv_len="--min-sv-len 0",
            disable_genotype_filter="--disable-genotype-filter",
            out_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}/hapdiff_PGA"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_{p_k_c}_get_vcf_stats.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_{p_k_c}_get_vcf_stats.benchmark.txt"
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
            bgzip -c {output.filtered_pga_vcf} > {output.filtered_pga_vcf}.gz
            tabix -p vcf {output.filtered_pga_vcf}.gz
            """

    if config.get("RUN_GFASE"):
        rule run_hapdiff_with_gfase_assemblies:
            output:
                hapdiff_phased_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}_gfase/hapdiff_phased.vcf.gz"
            input:
                reference_path=get_reference_path(),
                gfase_asm0_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/{p_k_c}_asm0.fasta",
                gfase_asm1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/{p_k_c}_asm1.fasta"
                # pseudo_hap1_gfase_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/pseudohaps/{p_k_c}_pga_gfase_hap1.fasta",
                # pseudo_hap2_gfase_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/pseudohaps/{p_k_c}_pga_gfase_hap2.fasta"
            params:
                reference=get_reference_name(),
                trf_string=lambda wc: (f"--tandem-repeats {get_reference_trf_bed_for_hapdiff(wc.reference)}" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
                trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
                hapdiff_output_dir="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}_gfase"
            threads: 64
            container: "docker://mkolmogo/hapdiff:0.9"
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_{p_k_c}_gfase.log"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_{p_k_c}_gfase.benchmark.txt"
            resources:
                mem_mb=32000,
                cores=64,
                slurm_partition="medium"
            shell:
                """
                exec > {log} 2>&1
                set -oeux pipefail

                hapdiff.py --reference {input.reference_path} {params.trf_string} --pat {input.gfase_asm0_fasta} --mat {input.gfase_asm1_fasta} --out-dir {params.hapdiff_output_dir} -t {threads} > {log} 2>&1
                """

        rule get_hapdiff_vcf_stats_with_gfase_assemblies:
            output:
                vcf_stats="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}_gfase/hapdiff_PGA_gfase_all_svs.tsv",
                filtered_pga_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}_gfase/hapdiff_PGA_gfase_PASS.vcf"
            input:
                reference_path=get_reference_path(),
                sv_vcf_stats_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/sv_vcf_stats.py",
                hapdiff_phased_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}_gfase/hapdiff_phased.vcf.gz"
            params:
                reference=get_reference_name(),
                censat_bed=f"--censat-bed {config[get_reference_name()]['CENSAT_BED']}" if get_reference_name() == "CHM13" else "",
                censat_flank=f"--censat-flank {int(config.get('CENSAT_FLANK', 0))}" if int(config.get('CENSAT_FLANK', 0)) > 0 else "",
                skip_chrs=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if len(SKIP_CHROMOSOMES) > 0 else "",
                min_sv_len="--min-sv-len 0",
                disable_genotype_filter="--disable-genotype-filter",
                out_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}_gfase/hapdiff_PGA_gfase"
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_{p_k_c}_gfase_get_vcf_stats.log"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_{p_k_c}_gfase_get_vcf_stats.benchmark.txt"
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
                bgzip -c {output.filtered_pga_vcf} > {output.filtered_pga_vcf}.gz
                tabix -p vcf {output.filtered_pga_vcf}.gz
                """

if config.get("RUN_SNIFFLES"):
    rule run_sniffles:
        output:
            sniffles_vcf="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles.sniffles.vcf"
        input:
            alignment_bam="results_hs/alignment_{reference}/{sample_id}/{sample_id}_to_{reference}_minimap.bam"
        params:
            reference=get_reference_name(),
            trf_string=lambda wc: (f"--tandem-repeats {get_reference_trf_bed_for_hapdiff(wc.reference)}" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            out_prefix="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles"
        log: "logs/{sample_id}/hs-{k}{ds}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles.benchmark.txt"
        container: "docker://meredith705/card_sniffles:2.2"
        resources:
            mem_mb=10000,
            cores=32,
            slurm_partition="long"
        threads: 32
        shell:
            """
            sniffles -i {input.alignment_bam} -v {params.out_prefix}.sniffles.vcf -t {threads} {params.trf_string} > {log} 2>&1
            """
    
    rule get_sniffles_vcf_stats:
        output:
            vcf_stats="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles_all_svs.tsv",
            filtered_sniffles_vcf="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles_PASS.vcf"
        input:
            reference_path=get_reference_path(),
            sv_vcf_stats_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/sv_vcf_stats.py",
            sniffles_vcf="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles.sniffles.vcf"
        params:
            reference=get_reference_name(),
            censat_bed=f"--censat-bed {config[get_reference_name()]['CENSAT_BED']}" if get_reference_name() == "CHM13" else "",
            censat_flank=f"--censat-flank {int(config.get('CENSAT_FLANK', 0))}" if int(config.get('CENSAT_FLANK', 0)) > 0 else "",
            skip_chrs=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if len(SKIP_CHROMOSOMES) > 0 else "",
            out_prefix="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles"
        log: "logs/{sample_id}/hs-{k}{ds}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles_get_vcf_stats.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles_get_vcf_stats.benchmark.txt"
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        shell:
            """
            sniffles_out_dir=$(dirname {input.sniffles_vcf})

            echo "Running SV VCF stats script..."
            {input.sv_vcf_stats_script} {input.sniffles_vcf} --out-prefix {params.out_prefix} {params.censat_bed} {params.censat_flank} {params.skip_chrs} > {log} 2>&1

            echo "BGZipping and indexing filtered sniffles VCF..."
            bgzip -c {output.filtered_sniffles_vcf} > {output.filtered_sniffles_vcf}.gz
            tabix -p vcf {output.filtered_sniffles_vcf}.gz
            """

if config.get("RUN_CUTESV"):
    rule run_cutesv:
        output:
            cutesv_vcf="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/cuteSV/cuteSV_{reference}/cuteSV.vcf"
        input:
            alignment_bam="results_hs/alignment_{reference}/{sample_id}/{sample_id}_to_{reference}_minimap.bam"
        params:
            reference_path=get_reference_path(),
            reference=get_reference_name(),
            recommended_args="--max_cluster_bias_INS 100 --diff_ratio_merging_INS 0.3 --max_cluster_bias_DEL 100 --diff_ratio_merging_DEL 0.3"
        log: "logs/{sample_id}/hs-{k}{ds}/SV_callers/cuteSV/cuteSV_{reference}/cuteSV.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/SV_callers/cuteSV/cuteSV_{reference}/cuteSV.benchmark.txt"
        resources:
            mem_mb=10000,
            cores=32,
            slurm_partition="medium"
        threads: 32
        shell:
            """
            cuteSV_out_dir=$(dirname {output.cutesv_vcf})
            rm -rf $cuteSV_out_dir
            mkdir -p $cuteSV_out_dir

            cuteSV {input.alignment_bam} {params.reference_path} {output.cutesv_vcf} $cuteSV_out_dir -t {threads} --sample HG002 --genotype {params.recommended_args} > {log} 2>&1
            """
        
    rule get_cutesv_vcf_stats:
        output:
            vcf_stats="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/cuteSV/cuteSV_{reference}/cuteSV_all_svs.tsv",
            filtered_cuteSV_vcf="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/cuteSV/cuteSV_{reference}/cuteSV_PASS.vcf"
        input:
            reference_path=get_reference_path(),
            sv_vcf_stats_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/sv_vcf_stats.py",
            cuteSV_vcf="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/cuteSV/cuteSV_{reference}/cuteSV.vcf"
        params:
            reference=get_reference_name(),
            censat_bed=f"--censat-bed {config[get_reference_name()]['CENSAT_BED']}" if get_reference_name() == "CHM13" else "",
            censat_flank=f"--censat-flank {int(config.get('CENSAT_FLANK', 0))}" if int(config.get('CENSAT_FLANK', 0)) > 0 else "",
            skip_chrs=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if len(SKIP_CHROMOSOMES) > 0 else "",
            out_prefix="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/cuteSV/cuteSV_{reference}/cuteSV"
        log: "logs/{sample_id}/hs-{k}{ds}/SV_callers/cuteSV/cuteSV_{reference}/cuteSV_get_vcf_stats.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/SV_callers/cuteSV/cuteSV_{reference}/cuteSV_get_vcf_stats.benchmark.txt"
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        shell:
            """
            cuteSV_out_dir=$(dirname {input.cuteSV_vcf})

            echo "Running SV VCF stats script..."
            {input.sv_vcf_stats_script} {input.cuteSV_vcf} --out-prefix {params.out_prefix} {params.censat_bed} {params.censat_flank} {params.skip_chrs} > {log} 2>&1

            echo "BGZipping and indexing filtered cuteSV VCF..."
            bgzip -c {output.filtered_cuteSV_vcf} > {output.filtered_cuteSV_vcf}.gz
            tabix -p vcf {output.filtered_cuteSV_vcf}.gz
            """
