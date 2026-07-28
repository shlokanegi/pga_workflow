if config.get("RUN_BENCHMARKING") and config.get("RUN_REGIONAL_MODE") and config.get("RUN_DIPGENIE") and config.get("RUN_VG_HAPLOTYPES"):
    
    rule generate_benchmark_bed:
        output:
            benchmark_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{sample_id}_{region_id}_benchmark.bed",
            callable_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{sample_id}_{region_id}_callable.bed"
        input:
            reference_path=get_reference_path(),
            truth_set_bed=get_truth_set_bed(reference=get_reference_name(), variant_class='smallvars'),
            dipgenie_dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/dipgenie/dipgenie.dip.vcf.gz",
            pga_regional_dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/pga_regional/pga.dip.vcf.gz",
            vg_haplotypes_dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/vg_haplotypes/vg_haplotypes.dip.vcf.gz"
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_name(variant_class="smallvars"),
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking/generate_benchmark_bed.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking/generate_benchmark_bed.benchmark.txt"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            echo "Generating benchmark BED by intersecting truth set with dipcall BEDs..."

            # Extract the two dipcall BEDs
            dipgenie_dipcall_bed=$(dirname {input.dipgenie_dipcall_vcf})/dipgenie.dip.bed
            pga_regional_dipcall_bed=$(dirname {input.pga_regional_dipcall_vcf})/pga.dip.bed
            vg_haplotypes_dipcall_bed=$(dirname {input.vg_haplotypes_dipcall_vcf})/vg_haplotypes.dip.bed

            # Get intersection of both tools' callable regions (regions BOTH can call)
            bedtools intersect -a "$dipgenie_dipcall_bed" -b "$pga_regional_dipcall_bed" > /data/tmp/intermediate.bed
            bedtools intersect -a /data/tmp/intermediate.bed -b "$vg_haplotypes_dipcall_bed" > {output.callable_bed}
            rm /data/tmp/intermediate.bed

            # Intersect truth set with the intersection of callable regions
            bedtools intersect -a {input.truth_set_bed} -b {output.callable_bed} > {output.benchmark_bed}

            echo "Benchmark BED contains $(wc -l < {output.benchmark_bed}) regions"
            echo "Callable BED contains $(wc -l < {output.callable_bed}) regions"

            echo "Benchmark BED generation completed"
            """


    rule generate_nohompol_benchmark_bed:
        output:
            benchmark_nohompol_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{sample_id}_{region_id}_benchmark.nohompol.bed"
        input:
            benchmark_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{sample_id}_{region_id}_benchmark.bed"
        params:
            strat_dir="/private/groups/migalab/shnegi/vg_anchors_project/references/genome-stratifications/v3.6/CHM13@all/LowComplexity"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking/generate_nohompol_benchmark_bed.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking/generate_nohompol_benchmark_bed.benchmark.txt"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            echo "Generating non-homopolymer benchmark BED..."

            # Merge all homopolymer stratification files
            zcat {params.strat_dir}/CHM13_SimpleRepeat_homopolymer_4to6_slop5.bed.gz \
                 {params.strat_dir}/CHM13_SimpleRepeat_homopolymer_7to11_slop5.bed.gz \
                 {params.strat_dir}/CHM13_SimpleRepeat_homopolymer_ge12_slop5.bed.gz | \
            sort -k1,1 -k2,2n | bedtools merge -i stdin > /data/tmp/all_homopolymers.bed

            # Subtract all homopolymer regions from benchmark BED
            bedtools subtract -a {input.benchmark_bed} -b /data/tmp/all_homopolymers.bed > {output.benchmark_nohompol_bed}
            rm /data/tmp/all_homopolymers.bed

            echo "Non-homopolymer benchmark BED contains $(wc -l < {output.benchmark_nohompol_bed}) regions"
            echo "Non-homopolymer benchmark BED generation completed"
            """


    rule benchmark_small_variants:
        output:
            dipgenie_vs_truth_bed_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/dipgenie_vs_truth_bed/dipgenie_vs_truth_bed.summary.csv",
            pga_vs_truth_bed_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/pga_vs_truth_bed/pga_vs_truth_bed.summary.csv",
            vg_haplotypes_vs_truth_bed_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/vg_haplotypes_vs_truth_bed/vg_haplotypes_vs_truth_bed.summary.csv",
            dipgenie_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/dipgenie_vs_truth/dipgenie_vs_truth.summary.csv",
            pga_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/pga_vs_truth/pga_vs_truth.summary.csv",
            vg_haplotypes_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/vg_haplotypes_vs_truth/vg_haplotypes_vs_truth.summary.csv"
        input:
            benchmark_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{sample_id}_{region_id}_benchmark.bed",
            callable_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{sample_id}_{region_id}_callable.bed",
            dipgenie_dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/dipgenie/dipgenie.dip.vcf.gz",
            pga_regional_dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/pga_regional/pga.dip.vcf.gz",
            vg_haplotypes_dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/vg_haplotypes/vg_haplotypes.dip.vcf.gz",
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="smallvars"),
            reference_path=get_reference_path()
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_name(variant_class="smallvars"),
            truth_set_bed=get_truth_set_bed(reference=get_reference_name(), variant_class='smallvars'),
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking/benchmark_variants.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking/benchmark_variants.benchmark.txt"
        resources:
            mem_mb=10000,
            cores=2,
            slurm_partition="medium"
        container: "docker://jmcdani20/hap.py:v0.3.12"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            export HGREF={input.reference_path}

            echo "========== Benchmarking Dipgenie (high-confidence BED) =========="
            dipgenie_vs_truth_bed_dir=$(dirname {output.dipgenie_vs_truth_bed_smv_concordance_csv})
            rm -rf "$dipgenie_vs_truth_bed_dir"
            mkdir -p "$dipgenie_vs_truth_bed_dir"            
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} -f {input.benchmark_bed} -o "$dipgenie_vs_truth_bed_dir"/dipgenie_vs_truth_bed {input.truth_set_path} {input.dipgenie_dipcall_vcf}.lt50.vcf.gz
            echo "====================== Benchmarking Dipgenie ======================"
            dipgenie_vs_truth_dir=$(dirname {output.dipgenie_vs_truth_smv_concordance_csv})
            rm -rf "$dipgenie_vs_truth_dir"
            mkdir -p "$dipgenie_vs_truth_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} -f {input.callable_bed} -o "$dipgenie_vs_truth_dir"/dipgenie_vs_truth {input.truth_set_path} {input.dipgenie_dipcall_vcf}.lt50.vcf.gz


            echo "====================== Benchmarking PGA Regional (high-confidence BED) ======================"
            pga_vs_truth_bed_dir=$(dirname {output.pga_vs_truth_bed_smv_concordance_csv})
            rm -rf "$pga_vs_truth_bed_dir"
            mkdir -p "$pga_vs_truth_bed_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} -f {input.benchmark_bed} -o "$pga_vs_truth_bed_dir"/pga_vs_truth_bed {input.truth_set_path} {input.pga_regional_dipcall_vcf}.lt50.vcf.gz
            echo "====================== Benchmarking PGA Regional ======================"
            pga_vs_truth_dir=$(dirname {output.pga_vs_truth_smv_concordance_csv})
            rm -rf "$pga_vs_truth_dir"
            mkdir -p "$pga_vs_truth_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} -f {input.callable_bed} -o "$pga_vs_truth_dir"/pga_vs_truth {input.truth_set_path} {input.pga_regional_dipcall_vcf}.lt50.vcf.gz
            
            
            echo "====================== Benchmarking VG Haplotypes (high-confidence BED) ======================"
            vg_haplotypes_vs_truth_bed_dir=$(dirname {output.vg_haplotypes_vs_truth_bed_smv_concordance_csv})
            rm -rf "$vg_haplotypes_vs_truth_bed_dir"
            mkdir -p "$vg_haplotypes_vs_truth_bed_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} -f {input.benchmark_bed} -o "$vg_haplotypes_vs_truth_bed_dir"/vg_haplotypes_vs_truth_bed {input.truth_set_path} {input.vg_haplotypes_dipcall_vcf}.lt50.vcf.gz
            echo "====================== Benchmarking VG Haplotypes ======================"
            vg_haplotypes_vs_truth_dir=$(dirname {output.vg_haplotypes_vs_truth_smv_concordance_csv})
            rm -rf "$vg_haplotypes_vs_truth_dir"
            mkdir -p "$vg_haplotypes_vs_truth_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} -f {input.callable_bed} -o "$vg_haplotypes_vs_truth_dir"/vg_haplotypes_vs_truth {input.truth_set_path} {input.vg_haplotypes_dipcall_vcf}.lt50.vcf.gz
            """


    rule benchmark_small_variants_nohompol:
        output:
            dipgenie_vs_truth_bed_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/dipgenie_vs_truth_bed_nohompol/dipgenie_vs_truth_bed.summary.csv",
            pga_vs_truth_bed_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/pga_vs_truth_bed_nohompol/pga_vs_truth_bed.summary.csv",
            vg_haplotypes_vs_truth_bed_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/vg_haplotypes_vs_truth_bed_nohompol/vg_haplotypes_vs_truth_bed.summary.csv",
            dipgenie_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/dipgenie_vs_truth_nohompol/dipgenie_vs_truth.summary.csv",
            pga_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/pga_vs_truth_nohompol/pga_vs_truth.summary.csv",
            vg_haplotypes_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/vg_haplotypes_vs_truth_nohompol/vg_haplotypes_vs_truth.summary.csv"
        input:
            benchmark_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{sample_id}_{region_id}_benchmark.nohompol.bed",
            callable_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{sample_id}_{region_id}_callable.bed",
            dipgenie_dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/dipgenie/dipgenie.dip.vcf.gz",
            pga_regional_dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/pga_regional/pga.dip.vcf.gz",
            vg_haplotypes_dipcall_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/vg_haplotypes/vg_haplotypes.dip.vcf.gz",
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="smallvars"),
            reference_path=get_reference_path()
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_name(variant_class="smallvars"),
            truth_set_bed=get_truth_set_bed(reference=get_reference_name(), variant_class='smallvars'),
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking/benchmark_variants_nohompol.log"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking/benchmark_variants_nohompol.benchmark.txt"
        resources:
            mem_mb=10000,
            cores=2,
            slurm_partition="medium"
        container: "docker://jmcdani20/hap.py:v0.3.12"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            export HGREF={input.reference_path}

            echo "========== Benchmarking Dipgenie (non-homopolymer regions, high-confidence BED) =========="
            dipgenie_vs_truth_bed_dir=$(dirname {output.dipgenie_vs_truth_bed_smv_concordance_csv})
            rm -rf "$dipgenie_vs_truth_bed_dir"
            mkdir -p "$dipgenie_vs_truth_bed_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} -f {input.benchmark_bed} -o "$dipgenie_vs_truth_bed_dir"/dipgenie_vs_truth_bed {input.truth_set_path} {input.dipgenie_dipcall_vcf}.lt50.vcf.gz
            echo "====================== Benchmarking Dipgenie (non-homopolymer regions) ======================"
            dipgenie_vs_truth_dir=$(dirname {output.dipgenie_vs_truth_smv_concordance_csv})
            rm -rf "$dipgenie_vs_truth_dir"
            mkdir -p "$dipgenie_vs_truth_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} -f {input.callable_bed} -o "$dipgenie_vs_truth_dir"/dipgenie_vs_truth {input.truth_set_path} {input.dipgenie_dipcall_vcf}.lt50.vcf.gz


            echo "====================== Benchmarking PGA Regional (non-homopolymer regions, high-confidence BED) ======================"
            pga_vs_truth_bed_dir=$(dirname {output.pga_vs_truth_bed_smv_concordance_csv})
            rm -rf "$pga_vs_truth_bed_dir"
            mkdir -p "$pga_vs_truth_bed_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} -f {input.benchmark_bed} -o "$pga_vs_truth_bed_dir"/pga_vs_truth_bed {input.truth_set_path} {input.pga_regional_dipcall_vcf}.lt50.vcf.gz
            echo "====================== Benchmarking PGA Regional (non-homopolymer regions) ======================"
            pga_vs_truth_dir=$(dirname {output.pga_vs_truth_smv_concordance_csv})
            rm -rf "$pga_vs_truth_dir"
            mkdir -p "$pga_vs_truth_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} -f {input.callable_bed} -o "$pga_vs_truth_dir"/pga_vs_truth {input.truth_set_path} {input.pga_regional_dipcall_vcf}.lt50.vcf.gz


            echo "====================== Benchmarking VG Haplotypes (non-homopolymer regions, high-confidence BED) ======================"
            vg_haplotypes_vs_truth_bed_dir=$(dirname {output.vg_haplotypes_vs_truth_bed_smv_concordance_csv})
            rm -rf "$vg_haplotypes_vs_truth_bed_dir"
            mkdir -p "$vg_haplotypes_vs_truth_bed_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} -f {input.benchmark_bed} -o "$vg_haplotypes_vs_truth_bed_dir"/vg_haplotypes_vs_truth_bed {input.truth_set_path} {input.vg_haplotypes_dipcall_vcf}.lt50.vcf.gz
            echo "====================== Benchmarking VG Haplotypes (non-homopolymer regions) ======================"
            vg_haplotypes_vs_truth_dir=$(dirname {output.vg_haplotypes_vs_truth_smv_concordance_csv})
            rm -rf "$vg_haplotypes_vs_truth_dir"
            mkdir -p "$vg_haplotypes_vs_truth_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} -f {input.callable_bed} -o "$vg_haplotypes_vs_truth_dir"/vg_haplotypes_vs_truth {input.truth_set_path} {input.vg_haplotypes_dipcall_vcf}.lt50.vcf.gz
            """


    rule plot_happy_benchmarking_results:
        output:
            plot="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/benchmarking_metrics.png"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/scripts/plot_benchmarking.R",
            homopolymer_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/scripts/plot_homopolymer_stratification.R",
            dipgenie_vs_truth_bed_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/dipgenie_vs_truth_bed/dipgenie_vs_truth_bed.summary.csv",
            pga_vs_truth_bed_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/pga_vs_truth_bed/pga_vs_truth_bed.summary.csv",
            vg_haplotypes_vs_truth_bed_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/vg_haplotypes_vs_truth_bed/vg_haplotypes_vs_truth_bed.summary.csv",
        shell:
            """
            dipgenie_vs_truth_bed_dir=$(dirname {input.dipgenie_vs_truth_bed_smv_concordance_csv})
            pga_vs_truth_bed_dir=$(dirname {input.pga_vs_truth_bed_smv_concordance_csv})
            vg_haplotypes_vs_truth_bed_dir=$(dirname {input.vg_haplotypes_vs_truth_bed_smv_concordance_csv})
            output_dir=$(dirname {output.plot})

            Rscript {input.script} \
                --input $dipgenie_vs_truth_bed_dir dipgenie \
                --input $pga_vs_truth_bed_dir pga_regional \
                --input $vg_haplotypes_vs_truth_bed_dir vg_haplotypes \
                -o $output_dir

            # Plot homopolymer stratification
            Rscript {input.homopolymer_script} \
                --strat-dir /private/groups/migalab/shnegi/vg_anchors_project/references/genome-stratifications/v3.6/CHM13@all/LowComplexity \
                --input $dipgenie_vs_truth_bed_dir dipgenie \
                --input $pga_vs_truth_bed_dir pga_regional \
                --input $vg_haplotypes_vs_truth_bed_dir vg_haplotypes \
                -o $output_dir
            """


    rule plot_happy_benchmarking_results_nohompol:
        output:
            plot="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/benchmarking_metrics_nohompol.png"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/scripts/plot_benchmarking.R",
            dipgenie_vs_truth_bed_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/dipgenie_vs_truth_bed_nohompol/dipgenie_vs_truth_bed.summary.csv",
            pga_vs_truth_bed_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/pga_vs_truth_bed_nohompol/pga_vs_truth_bed.summary.csv",
            vg_haplotypes_vs_truth_bed_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/vg_haplotypes_vs_truth_bed_nohompol/vg_haplotypes_vs_truth_bed.summary.csv",
        shell:
            """
            dipgenie_vs_truth_bed_dir=$(dirname {input.dipgenie_vs_truth_bed_smv_concordance_csv})
            pga_vs_truth_bed_dir=$(dirname {input.pga_vs_truth_bed_smv_concordance_csv})
            vg_haplotypes_vs_truth_bed_dir=$(dirname {input.vg_haplotypes_vs_truth_bed_smv_concordance_csv})
            output_dir=$(dirname {output.plot})

            Rscript {input.script} \
                --input $dipgenie_vs_truth_bed_dir dipgenie \
                --input $pga_vs_truth_bed_dir pga_regional \
                --input $vg_haplotypes_vs_truth_bed_dir vg_haplotypes \
                -o $output_dir/nohompol_metrics

            # Rename output to match expected filename
            mv $output_dir/nohompol_metrics/benchmarking_metrics.png {output.plot}
            """


    if config.get("RUN_HAPDIFF"):

        rule benchmark_structural_variants:
            output:
                dipgenie_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/benchmarking/dipgenie_vs_truth/summary.json",
                dipgenie_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/benchmarking/dipgenie_vs_truth/refine.variant_summary.json",
                pga_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/benchmarking/pga_vs_truth/summary.json",
                pga_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/benchmarking/pga_vs_truth/refine.variant_summary.json",
                vg_haplotypes_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/benchmarking/vg_haplotypes_vs_truth/summary.json",
                vg_haplotypes_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/benchmarking/vg_haplotypes_vs_truth/refine.variant_summary.json"
            input:
                benchmark_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{sample_id}_{region_id}_benchmark.bed",
                truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
                reference_path=get_reference_path(),
                dipgenie_hapdiff_sv_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff/dipgenie/hapdiff_unphased.vcf.gz",
                pga_regional_hapdiff_sv_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff/pga_regional/hapdiff_unphased.vcf.gz",
                vg_haplotypes_hapdiff_sv_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff/vg_haplotypes/hapdiff_unphased.vcf.gz"
            params:
                reference=get_reference_name(),
                bench_extraArgs=config["TRUVARI_PARAMS"]["BENCH"],
                refine_extraArgs=config["TRUVARI_PARAMS"]["REFINE"],
                truth_set_name=get_truth_set_name(variant_class="sv"),
            log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/benchmarking/benchmark_structural_variants.log"
            benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/structural_variants/benchmarking/benchmark_structural_variants.benchmark.txt"
            threads: 16
            resources:
                mem_mb=100,
                cores=16,
                slurm_partition="short"
            shell:
                """
                exec > {log} 2>&1
                set -euo pipefail

                echo "Filtering hapdiff VCF to >= 50bp"
                bcftools norm -m -any -Ou {input.dipgenie_hapdiff_sv_vcf} | bcftools view -i 'abs(strlen(ALT)-strlen(REF))>=50' -Oz -o {input.dipgenie_hapdiff_sv_vcf}.gte50.vcf.gz
                bcftools index -t {input.dipgenie_hapdiff_sv_vcf}.gte50.vcf.gz
                bcftools norm -m -any -Ou {input.pga_regional_hapdiff_sv_vcf} | bcftools view -i 'abs(strlen(ALT)-strlen(REF))>=50' -Oz -o {input.pga_regional_hapdiff_sv_vcf}.gte50.vcf.gz
                bcftools index -t {input.pga_regional_hapdiff_sv_vcf}.gte50.vcf.gz
                bcftools norm -m -any -Ou {input.vg_haplotypes_hapdiff_sv_vcf} | bcftools view -i 'abs(strlen(ALT)-strlen(REF))>=50' -Oz -o {input.vg_haplotypes_hapdiff_sv_vcf}.gte50.vcf.gz
                bcftools index -t {input.vg_haplotypes_hapdiff_sv_vcf}.gte50.vcf.gz
                
                
                echo "Dipgenie vs. Truth"
                dipgenie_vs_truth_dir=$(dirname {output.dipgenie_vs_truth_sv_concordance_json})
                rm -rf "$dipgenie_vs_truth_dir"
                truvari bench -b {input.truth_set_path} -c {input.dipgenie_hapdiff_sv_vcf}.gte50.vcf.gz -f {input.reference_path} --includebed {input.benchmark_bed} -o "$dipgenie_vs_truth_dir" --passonly {params.bench_extraArgs}
                truvari refine "$dipgenie_vs_truth_dir" {params.refine_extraArgs} --threads {threads} || true
                [ -f "$dipgenie_vs_truth_dir"/refine.variant_summary.json ] || echo '{{}}'> "$dipgenie_vs_truth_dir"/refine.variant_summary.json

                echo "PGA vs. Truth"
                pga_vs_truth_dir=$(dirname {output.pga_vs_truth_sv_concordance_json})
                rm -rf "$pga_vs_truth_dir"
                truvari bench -b {input.truth_set_path} -c {input.pga_regional_hapdiff_sv_vcf}.gte50.vcf.gz -f {input.reference_path} --includebed {input.benchmark_bed} -o "$pga_vs_truth_dir" --passonly {params.bench_extraArgs}
                truvari refine "$pga_vs_truth_dir" {params.refine_extraArgs} --threads {threads} || true
                [ -f "$pga_vs_truth_dir"/refine.variant_summary.json ] || echo '{{}}'> "$pga_vs_truth_dir"/refine.variant_summary.json

                echo "VG Haplotypes vs. Truth"
                vg_haplotypes_vs_truth_dir=$(dirname {output.vg_haplotypes_vs_truth_sv_concordance_json})
                rm -rf "$vg_haplotypes_vs_truth_dir"
                truvari bench -b {input.truth_set_path} -c {input.vg_haplotypes_hapdiff_sv_vcf}.gte50.vcf.gz -f {input.reference_path} --includebed {input.benchmark_bed} -o "$vg_haplotypes_vs_truth_dir" --passonly {params.bench_extraArgs}
                truvari refine "$vg_haplotypes_vs_truth_dir" {params.refine_extraArgs} --threads {threads} || true
                [ -f "$vg_haplotypes_vs_truth_dir"/refine.variant_summary.json ] || echo '{{}}'> "$vg_haplotypes_vs_truth_dir"/refine.variant_summary.json
                """
        
        rule plot_truvari_benchmarking_results:
            output:
                plot="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/benchmarking/truvari/bench_results.png"
            input:
                plot_truvari_comparison_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/plot_truvari_comparison.py",
                pga_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/benchmarking/pga_vs_truth/summary.json",
                dipgenie_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/benchmarking/dipgenie_vs_truth/summary.json",
                vg_haplotypes_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/benchmarking/vg_haplotypes_vs_truth/summary.json",
            params:
                reference=get_reference_name(),
                truth_set_name=get_truth_set_name(variant_class="sv"),
            resources:
                mem_mb=10,
                cores=1,
                slurm_partition="short"
            shell:
                """
                set -euo pipefail

                echo "Plotting Truvari benchmark results"
                python {input.plot_truvari_comparison_script} --inputs \
                    {input.pga_vs_truth_sv_concordance_json},"PGA (Regional)" \
                    {input.dipgenie_vs_truth_sv_concordance_json},"Dipgenie" \
                    {input.vg_haplotypes_vs_truth_sv_concordance_json},"VG Haplotypes" \
                    --output {output.plot} \
                    --title "Truvari bench: SV concordance: R_{params.reference}_T_{params.truth_set_name} benchmark"
                """





