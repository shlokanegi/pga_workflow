if config.get("RUN_SVEVAL"):

    rule benchmark_hapdiff_svs_using_sveval_for_hifiasm_assemblies:
        output:
            # hifiasm_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/sveval_out-prcurve.tsv",
            # hifiasm_noEC_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_noEC_vs_truth/sveval_out-prcurve.tsv",
            # hifiasm_hic_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_hic_vs_truth/sveval_out-prcurve.tsv"
            hifiasm_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/sveval_out-evalResults.tsv",
            hifiasm_noEC_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_noEC_vs_truth/sveval_out-evalResults.tsv",
            hifiasm_hic_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_hic_vs_truth/sveval_out-evalResults.tsv"
        input:
            sveval_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/sveval/svevalOl.R",
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
            reference_path=get_reference_path(),
            filtered_hapdiff_sv_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_SVs/hapdiff_{reference}/hapdiff_hifiasm_PASS.vcf",
            filtered_hapdiff_sv_hifiasm_noEC="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_SVs_noEC/hapdiff_{reference}/hapdiff_hifiasm_noEC_PASS.vcf",
            filtered_hapdiff_sv_hifiasm_hic="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_HiC_SVs/hapdiff_{reference}/hapdiff_hifiasm_hic_PASS.vcf"
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_label(variant_class="sv"),
            include_truth_bed=lambda wc: (f"--region {get_truth_set_bed(reference=get_reference_name(), variant_class='sv')}" if get_truth_set_bed(reference=get_reference_name(), variant_class='sv') else ""),
            simprep=config[get_reference_name()]['SIMPREP_BED'],
            eval_method=lambda wc: (f"geno" if config["SVEVAL"]["eval"] == "geno" else "call")
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/sveval_{eval_method}/benchmark_hapdiff_svs_using_sveval_for_hifiasm_assemblies_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/sveval_{eval_method}/benchmark_hapdiff_svs_using_sveval_for_hifiasm_assemblies_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
        threads: 32
        resources:
            mem_mb=100,
            cores=32,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            echo "Hifiasm vs. Truth"
            hifiasm_vs_truth_dir=$(dirname {output.hifiasm_vs_truth_prcurve_tsv})
            rm -rf "$hifiasm_vs_truth_dir"
            mkdir -p "$hifiasm_vs_truth_dir"
            Rscript {input.sveval_script} --truth {input.truth_set_path} --calls {input.filtered_hapdiff_sv_hifiasm}.gz {params.include_truth_bed} --simprep {params.simprep} --eval {params.eval_method} --output "$hifiasm_vs_truth_dir"/sveval_out

            echo "Hifiasm_noEC vs. Truth"
            hifiasm_noEC_vs_truth_dir=$(dirname {output.hifiasm_noEC_vs_truth_prcurve_tsv})
            rm -rf "$hifiasm_noEC_vs_truth_dir"
            mkdir -p "$hifiasm_noEC_vs_truth_dir"
            Rscript {input.sveval_script} --truth {input.truth_set_path} --calls {input.filtered_hapdiff_sv_hifiasm_noEC}.gz {params.include_truth_bed} --simprep {params.simprep} --eval {params.eval_method} --output "$hifiasm_noEC_vs_truth_dir"/sveval_out

            echo "Hifiasm_hic vs. Truth"
            hifiasm_hic_vs_truth_dir=$(dirname {output.hifiasm_hic_vs_truth_prcurve_tsv})
            rm -rf "$hifiasm_hic_vs_truth_dir"
            mkdir -p "$hifiasm_hic_vs_truth_dir"
            Rscript {input.sveval_script} --truth {input.truth_set_path} --calls {input.filtered_hapdiff_sv_hifiasm_hic}.gz {params.include_truth_bed} --simprep {params.simprep} --eval {params.eval_method} --output "$hifiasm_hic_vs_truth_dir"/sveval_out
            
            # echo "Hifiasm vs. Truth"
            # hifiasm_vs_truth_dir=$(dirname {output.hifiasm_vs_truth_prcurve_tsv})
            # rm -rf "$hifiasm_vs_truth_dir"
            # mkdir -p "$hifiasm_vs_truth_dir"
            # Rscript -e  "sveval::wrapper('sveval')" -calls {input.filtered_hapdiff_sv_hifiasm}.gz -truth {input.truth_set_path} -sample HG002 {params.eval_method} {params.include_truth_bed} -simprep {params.simprep} -output "$hifiasm_vs_truth_dir"/sveval_out
            
            # echo "Hifiasm_noEC vs. Truth"
            # hifiasm_noEC_vs_truth_dir=$(dirname {output.hifiasm_noEC_vs_truth_prcurve_tsv})
            # rm -rf "$hifiasm_noEC_vs_truth_dir"
            # mkdir -p "$hifiasm_noEC_vs_truth_dir"
            # Rscript -e  "sveval::wrapper('sveval')" -calls {input.filtered_hapdiff_sv_hifiasm_noEC}.gz -truth {input.truth_set_path} -sample HG002 {params.eval_method} {params.include_truth_bed} -simprep {params.simprep} -output "$hifiasm_noEC_vs_truth_dir"/sveval_out
            
            # echo "Hifiasm_hic vs. Truth"
            # hifiasm_hic_vs_truth_dir=$(dirname {output.hifiasm_hic_vs_truth_prcurve_tsv})
            # rm -rf "$hifiasm_hic_vs_truth_dir"
            # mkdir -p "$hifiasm_hic_vs_truth_dir"
            # Rscript -e  "sveval::wrapper('sveval')" -calls {input.filtered_hapdiff_sv_hifiasm_hic}.gz -truth {input.truth_set_path} -sample HG002 {params.eval_method} {params.include_truth_bed} -simprep {params.simprep} -output "$hifiasm_hic_vs_truth_dir"/sveval_out
            """

    rule benchmark_hapdiff_svs_using_sveval_for_pga:
        output:
            # pga_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/sveval_out-prcurve.tsv"
            pga_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/sveval_out-evalResults.tsv"
        input:
            sveval_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/sveval/svevalOl.R",
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
            reference_path=get_reference_path(),
            filtered_hapdiff_sv_pga="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}/{p_k_c}/hapdiff_PGA_PASS.vcf"
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_label(variant_class="sv"),
            include_truth_bed=lambda wc: (f"--region {get_truth_set_bed(reference=get_reference_name(), variant_class='sv')}" if get_truth_set_bed(reference=get_reference_name(), variant_class='sv') else ""),
            simprep=config[get_reference_name()]['SIMPREP_BED'],
            eval_method=lambda wc: (f"geno" if config["SVEVAL"]["eval"] == "geno" else "call")
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/benchmark_hapdiff_svs_using_sveval_for_pga_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/benchmark_hapdiff_svs_using_sveval_for_pga_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
        threads: 32
        resources:
            mem_mb=100,
            cores=32,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            echo "PGA vs. Truth"
            pga_vs_truth_dir=$(dirname {output.pga_vs_truth_prcurve_tsv})
            rm -rf "$pga_vs_truth_dir"
            mkdir -p "$pga_vs_truth_dir"
            Rscript {input.sveval_script} --truth {input.truth_set_path} --calls {input.filtered_hapdiff_sv_pga}.gz {params.include_truth_bed} --simprep {params.simprep} --eval {params.eval_method} --output "$pga_vs_truth_dir"/sveval_out

            # echo "PGA vs. Truth"
            # pga_vs_truth_dir=$(dirname {output.pga_vs_truth_prcurve_tsv})
            # rm -rf "$pga_vs_truth_dir"
            # mkdir -p "$pga_vs_truth_dir"
            # Rscript -e  "sveval::wrapper('sveval')" -calls {input.filtered_hapdiff_sv_pga}.gz -truth {input.truth_set_path} -sample HG002 {params.eval_method} {params.include_truth_bed} -simprep {params.simprep} -output "$pga_vs_truth_dir"/sveval_out
            """
    
    if config.get("RUN_GFASE"):
        rule benchmark_hapdiff_svs_using_sveval_for_gfase:
            output:
                pga_gfase_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/sveval_out-evalResults.tsv"
                # pga_gfase_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/sveval_out-prcurve.tsv"
            input:
                sveval_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/sveval/svevalOl.R",
                truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
                reference_path=get_reference_path(),
                filtered_hapdiff_sv_pga_gfase="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}/{p_k_c}_gfase/hapdiff_PGA_gfase_PASS.vcf"
            params:
                reference=get_reference_name(),
                truth_set_name=get_truth_set_label(variant_class="sv"),
                include_truth_bed=lambda wc: (f"--region {get_truth_set_bed(reference=get_reference_name(), variant_class='sv')}" if get_truth_set_bed(reference=get_reference_name(), variant_class='sv') else ""),
                simprep=config[get_reference_name()]['SIMPREP_BED'],
                eval_method=lambda wc: (f"geno" if config["SVEVAL"]["eval"] == "geno" else "call")
            log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/benchmark_hapdiff_svs_using_sveval_for_gfase_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
            benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/benchmark_hapdiff_svs_using_sveval_for_gfase_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
            threads: 32
            resources:
                mem_mb=100,
                cores=32,
                slurm_partition="short"
            shell:
                """
                exec > {log} 2>&1
                set -euo pipefail

                echo "PGA_GFASE vs. Truth"
                pga_gfase_vs_truth_dir=$(dirname {output.pga_gfase_vs_truth_prcurve_tsv})
                rm -rf "$pga_gfase_vs_truth_dir"
                mkdir -p "$pga_gfase_vs_truth_dir"
                Rscript {input.sveval_script} --truth {input.truth_set_path} --calls {input.filtered_hapdiff_sv_pga_gfase}.gz {params.include_truth_bed} --simprep {params.simprep} --eval {params.eval_method} --output "$pga_gfase_vs_truth_dir"/sveval_out
                
                # echo "PGA_GFASE vs. Truth"
                # pga_gfase_vs_truth_dir=$(dirname {output.pga_gfase_vs_truth_prcurve_tsv})
                # rm -rf "$pga_gfase_vs_truth_dir"
                # mkdir -p "$pga_gfase_vs_truth_dir"
                # Rscript -e  "sveval::wrapper('sveval')" -calls {input.filtered_hapdiff_sv_pga_gfase}.gz -truth {input.truth_set_path} -sample HG002 {params.eval_method} {params.include_truth_bed} -simprep {params.simprep} -output "$pga_gfase_vs_truth_dir"/sveval_out
                """

    
if config.get("RUN_SNIFFLES"):
    rule benchmark_sniffles_svs_using_sveval:
        output:
            # sniffles_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/sveval_out-prcurve.tsv"
            sniffles_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/sveval_out-evalResults.tsv"
        input:
            sveval_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/sveval/svevalOl.R",
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
            reference_path=get_reference_path(),
            filtered_sniffles_vcf="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/sniffles/sniffles_{reference}/sniffles_PASS.vcf"
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_label(variant_class="sv"),
            include_truth_bed=lambda wc: (f"--region {get_truth_set_bed(reference=get_reference_name(), variant_class='sv')}" if get_truth_set_bed(reference=get_reference_name(), variant_class='sv') else ""),
            simprep=config[get_reference_name()]['SIMPREP_BED'],
            eval_method=lambda wc: (f"geno" if config["SVEVAL"]["eval"] == "geno" else "call")
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/sveval_{eval_method}/benchmark_sniffles_svs_using_sveval_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/sveval_{eval_method}/benchmark_sniffles_svs_using_sveval_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
        threads: 32
        resources:
            mem_mb=100,
            cores=32,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            echo "Sniffles vs. Truth"
            sniffles_vs_truth_dir=$(dirname {output.sniffles_vs_truth_prcurve_tsv})
            rm -rf "$sniffles_vs_truth_dir"
            mkdir -p "$sniffles_vs_truth_dir"
            Rscript {input.sveval_script} --truth {input.truth_set_path} --calls {input.filtered_sniffles_vcf}.gz {params.include_truth_bed} --simprep {params.simprep} --eval {params.eval_method} --output "$sniffles_vs_truth_dir"/sveval_out

            # echo "Sniffles vs. Truth"
            # sniffles_vs_truth_dir=$(dirname {output.sniffles_vs_truth_prcurve_tsv})
            # rm -rf "$sniffles_vs_truth_dir"
            # mkdir -p "$sniffles_vs_truth_dir"
            # Rscript -e  "sveval::wrapper('sveval')" -calls {input.filtered_sniffles_vcf}.gz -truth {input.truth_set_path} -sample HG002 {params.eval_method} {params.include_truth_bed} -simprep {params.simprep} -output "$sniffles_vs_truth_dir"/sveval_out
            """

if config.get("RUN_CUTESV"):
    rule benchmark_cutesv_svs_using_sveval:
        output:
            # cutesv_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/cutesv_vs_truth/sveval_out-prcurve.tsv"
            cutesv_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/cutesv_vs_truth/sveval_out-evalResults.tsv"
        input:
            sveval_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/sveval/svevalOl.R",
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
            reference_path=get_reference_path(),
            filtered_cutesv_vcf="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/cuteSV/cuteSV_{reference}/cuteSV_PASS.vcf"
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_label(variant_class="sv"),
            include_truth_bed=lambda wc: (f"--region {get_truth_set_bed(reference=get_reference_name(), variant_class='sv')}" if get_truth_set_bed(reference=get_reference_name(), variant_class='sv') else ""),
            simprep=config[get_reference_name()]['SIMPREP_BED'],
            eval_method=lambda wc: (f"geno" if config["SVEVAL"]["eval"] == "geno" else "call")
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/sveval_{eval_method}/benchmark_cutesv_svs_using_sveval_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/sveval_{eval_method}/benchmark_cutesv_svs_using_sveval_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
        threads: 32
        resources:
            mem_mb=100,
            cores=32,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            echo "CuteSV vs. Truth"
            cutesv_vs_truth_dir=$(dirname {output.cutesv_vs_truth_prcurve_tsv})
            rm -rf "$cutesv_vs_truth_dir"
            mkdir -p "$cutesv_vs_truth_dir"
            Rscript {input.sveval_script} --truth {input.truth_set_path} --calls {input.filtered_cutesv_vcf}.gz {params.include_truth_bed} --simprep {params.simprep} --eval {params.eval_method} --output "$cutesv_vs_truth_dir"/sveval_out


            # echo "CuteSV vs. Truth"
            # cutesv_vs_truth_dir=$(dirname {output.cutesv_vs_truth_prcurve_tsv})
            # rm -rf "$cutesv_vs_truth_dir"
            # mkdir -p "$cutesv_vs_truth_dir"
            # Rscript -e  "sveval::wrapper('sveval')" -calls {input.filtered_cutesv_vcf}.gz -truth {input.truth_set_path} -sample HG002 {params.eval_method} {params.include_truth_bed} -simprep {params.simprep} -output "$cutesv_vs_truth_dir"/sveval_out
            """

if config.get("RUN_BENCHMARKING") and config.get("RUN_HAPDIFF") and config.get("RUN_SNIFFLES") and config.get("RUN_CUTESV"):
    rule plot_sveval_bench_results:
        output:
            plot="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/sveval_results.png"
        input:
            plot_sveval_comparison_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/plot_sveval_comparison_with_svevalOl.py",
            hifiasm_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/sveval_out-evalResults.tsv",
            hifiasm_noEC_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_noEC_vs_truth/sveval_out-evalResults.tsv",
            hifiasm_hic_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_hic_vs_truth/sveval_out-evalResults.tsv",
            pga_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/sveval_out-evalResults.tsv",
            pga_gfase_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/sveval_out-evalResults.tsv",
            sniffles_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/sveval_out-evalResults.tsv",
            cutesv_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/cutesv_vs_truth/sveval_out-evalResults.tsv"
            # plot_sveval_comparison_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/plot_sveval_comparison.py",
            # hifiasm_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/sveval_out-prcurve.tsv",
            # hifiasm_noEC_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_noEC_vs_truth/sveval_out-prcurve.tsv",
            # hifiasm_hic_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_hic_vs_truth/sveval_out-prcurve.tsv",
            # pga_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/sveval_out-prcurve.tsv",
            # pga_gfase_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/sveval_out-prcurve.tsv",
            # sniffles_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/sveval_out-prcurve.tsv",
            # cutesv_vs_truth_prcurve_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/cutesv_vs_truth/sveval_out-prcurve.tsv"
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_label(variant_class="sv"),
            eval_method=lambda wc: (f"geno" if config["SVEVAL"]["eval"] == "geno" else "call")
        resources:
            mem_mb=10,
            cores=1,
            slurm_partition="short"
        shell:
            """
            set -euo pipefail

            echo "Plotting Sveval benchmark results"
            python {input.plot_sveval_comparison_script} --inputs \
                {input.pga_vs_truth_prcurve_tsv},"Hapdiff (PGA)" \
                {input.hifiasm_noEC_vs_truth_prcurve_tsv},"Hapdiff (Hifiasm_noEC)" \
                {input.hifiasm_vs_truth_prcurve_tsv},"Hapdiff (Hifiasm)" \
                {input.hifiasm_hic_vs_truth_prcurve_tsv},"Hapdiff (Hifiasm_HiC)" \
                {input.pga_gfase_vs_truth_prcurve_tsv},"Hapdiff (PGA_gfase)" \
                {input.sniffles_vs_truth_prcurve_tsv},"Sniffles" \
                {input.cutesv_vs_truth_prcurve_tsv},"CuteSV" \
                --output {output.plot} \
                --title "Sveval: SV concordance: R_{params.reference}_T_{params.truth_set_name} benchmark\n sveval method: {params.eval_method}"
            """
