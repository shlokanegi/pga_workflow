if config.get("RUN_DIPCALL"):
    rule run_dipcall:
            ## Dipcall currently requires a PAR regions BED file for Male samples.
            ## Dipcall uses the PAR BED file to distinguish what it needs to treat as Diploid region and what needs to be Haploid in sex-chromsomes.
            ## In females (XX), it doesn't need a BED file since X is diploid
            ## In males (XY), only the PAR regions will be treated as diploid
            ## NOTE: I could find the CHM13 PAR coodinates, but leaving it for now. Will remove variants called in chrY later before benchmarking
        output:
            dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}/dipcall_PGA.dip.vcf.gz"
        input:
            reference_path=get_reference_path(),
            dipcall_kit_path="/private/groups/migalab/shnegi/apps/dipcall.kit",
            pseudo_hap1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap1.fasta",
            pseudo_hap2_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap2.fasta"
        params:
            reference=get_reference_name(),
            out_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}/dipcall_PGA"
        threads: 64
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/small_variants/dipcall_{reference}/dipcall_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/small_variants/dipcall_{reference}/dipcall_{p_k_c}.benchmark.txt"
        resources:
            mem_mb=32000,
            cores=64,
            slurm_partition="medium"
        shell:
            """
            # For CHM13, using the female command. For GRCh38, using the male command

            if [[ {params.reference} == "CHM13" ]]; then
                {input.dipcall_kit_path}/run-dipcall {params.out_prefix} {input.reference_path} {input.pseudo_hap1_fasta} {input.pseudo_hap2_fasta} > {params.out_prefix}.mak
                make -j{threads} -f {params.out_prefix}.mak
            
            elif [[ {params.reference} == "GRCh38" ]]; then
                {input.dipcall_kit_path}/run-dipcall -x {input.dipcall_kit_path}/hs38.PAR.bed {params.out_prefix} {input.reference_path} {input.pseudo_hap1_fasta} {input.pseudo_hap2_fasta} > {params.out_prefix}.mak
                make -j{threads} -f {params.out_prefix}.mak
            
            else
                echo "Reference genome not supported currently"
                exit 1
            fi
            """
    
    rule get_dipcall_vcf_stats:
        output:
            vcf_stats="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}/dipcall_PGA.norm_all_smallvars.tsv",
            filtered_dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}/dipcall_PGA.norm_PASS.vcf"
        input:
            dipcall_vcf_stats_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/dipcall_smvar_stats.py",
            dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}/dipcall_PGA.dip.vcf.gz"
        params:
            reference_path=get_reference_path(),
            reference=get_reference_name(),
            skip_chrs=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if len(SKIP_CHROMOSOMES) > 0 else "",
            bp_threshold=50,
            out_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}/dipcall_PGA"
        threads: 8
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/small_variants/dipcall_{reference}/get_dipcall_vcf_stats_{p_k_c}.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/small_variants/dipcall_{reference}/get_dipcall_vcf_stats_{p_k_c}.benchmark.txt"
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

    if config.get("RUN_GFASE"):
        rule run_dipcall_with_gfase_assemblies:
            output:
                dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}_gfase/dipcall_PGA_gfase.dip.vcf.gz"
            input:
                reference_path=get_reference_path(),
                dipcall_kit_path="/private/groups/migalab/shnegi/apps/dipcall.kit",
                gfase_asm0_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/{p_k_c}_asm0.fasta",
                gfase_asm1_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/{p_k_c}_asm1.fasta"
            params:
                reference=get_reference_name(),
                out_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}_gfase/dipcall_PGA_gfase"
            threads: 64
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/small_variants/dipcall_{reference}/run_dipcall_with_gfase_assemblies_{p_k_c}.log"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/small_variants/dipcall_{reference}/run_dipcall_with_gfase_assemblies_{p_k_c}.benchmark.txt"
            resources:
                mem_mb=32000,
                cores=64,
                slurm_partition="medium"
            shell:
                """
                {input.dipcall_kit_path}/run-dipcall {params.out_prefix} {input.reference_path} {input.gfase_asm0_fasta} {input.gfase_asm1_fasta} > {params.out_prefix}.mak
                make -j{threads} -f {params.out_prefix}.mak
                """

        rule get_dipcall_vcf_stats_with_gfase_assemblies:
            output:
                vcf_stats="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}_gfase/dipcall_PGA_gfase.norm_all_smallvars.tsv",
                filtered_dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}_gfase/dipcall_PGA_gfase.norm_PASS.vcf"
            input:
                dipcall_vcf_stats_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/dipcall_smvar_stats.py",
                dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}_gfase/dipcall_PGA_gfase.dip.vcf.gz"
            params:
                reference=get_reference_name(),
                reference_path=get_reference_path(),
                skip_chrs=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if len(SKIP_CHROMOSOMES) > 0 else "",
                bp_threshold=50,
                out_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}_gfase/dipcall_PGA_gfase"
            threads: 8
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/small_variants/dipcall_{reference}/dipcall_{p_k_c}_gfase_get_vcf_stats.log"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/small_variants/dipcall_{reference}/dipcall_{p_k_c}_gfase_get_vcf_stats.benchmark.txt"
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
