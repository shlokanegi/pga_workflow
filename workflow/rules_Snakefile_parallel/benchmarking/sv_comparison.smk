if config.get("REFERENCE") == "CHM13":
    rule subset_giab_hg002_chm13_benchmark_svs:
        output:
            subset_giab_hg002_chm13_benchmark_svs=get_truth_set_path(reference="CHM13", variant_class="sv")
        input:
            censat_region_bed=config["CHM13"]['CENSAT_BED'],
            truth_set_path=config["CHM13"][get_truth_set_name(variant_class="sv")]["VCF"]
        params:
            skip_chrs=SKIP_CHROMOSOMES
        log: "logs/subset_giab_hg002_chm13_benchmark_svs.log"
        benchmark: "benchmarks/subset_giab_hg002_chm13_benchmark_svs.benchmark.txt"
        resources:
            mem_mb=10,
            cores=1,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euxo pipefail

            outdir=$(dirname {output.subset_giab_hg002_chm13_benchmark_svs})
            intermediate_vcf="$outdir/intermediate.vcf.gz"

            #### Build CHROM exclusion expression
            if [[ -n "{params.skip_chrs}" ]]; then
                chrom_expr=$(printf ' && CHROM!="%s"' $(echo "{params.skip_chrs}" | tr ',' ' '))
            else
                chrom_expr=""
            fi

            #### Check if SVLEN is in the header
            if bcftools view -h {input.truth_set_path} | grep -q "##INFO=.*ID=SVLEN"; then
                echo "SVLEN found in header, using SVLEN-based filter"
                filter_expr='abs(INFO/SVLEN)>=50 && (GT="het" || GT="hom")'"$chrom_expr"
            else
                echo "SVLEN not found in header, using REF/ALT length filter"
                filter_expr='abs(strlen(ALT)-strlen(REF))>=50 && (GT="het" || GT="hom")'"$chrom_expr"
            fi
            echo "Filter expression: $filter_expr"

            bcftools view -i "$filter_expr" -Oz -o "$intermediate_vcf" {input.truth_set_path}
            tabix -p vcf "$intermediate_vcf"

            #### Remove cenSat-overlapping variants (any overlap)
            bedtools intersect -v -header -a "$intermediate_vcf" -b {input.censat_region_bed} | bgzip > {output.subset_giab_hg002_chm13_benchmark_svs}
            tabix -p vcf {output.subset_giab_hg002_chm13_benchmark_svs}

            #### Remove intermediate file
            rm -f "$intermediate_vcf" "$intermediate_vcf.tbi"

            echo "Total variants in input: $(bcftools view -H {input.truth_set_path} | wc -l)"
            echo "Total variants in output: $(bcftools view -H {output.subset_giab_hg002_chm13_benchmark_svs} | wc -l)"
            """

if config.get("REFERENCE") == "GRCh38":
    rule subset_giab_hg002_grch38_benchmark_svs:
        output:
            subset_giab_hg002_grch38_benchmark_svs=get_truth_set_path(reference="GRCh38", variant_class="sv")
        input:
            truth_set_path=config["GRCh38"][get_truth_set_name(variant_class="sv")]["VCF"]
        params:
            skip_chrs=SKIP_CHROMOSOMES
        log: "logs/subset_giab_hg002_grch38_benchmark_svs.log"
        benchmark: "benchmarks/subset_giab_hg002_grch38_benchmark_svs.benchmark.txt"
        resources:
            mem_mb=10,
            cores=1,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euxo pipefail

            #### Build CHROM exclusion expression
            if [[ -n "{params.skip_chrs}" ]]; then
                chrom_expr=$(printf ' && CHROM!="%s"' $(echo "{params.skip_chrs}" | tr ',' ' '))
            else
                chrom_expr=""
            fi

            #### Check if SVLEN is in the header
            if bcftools view -h {input.truth_set_path} | grep -q "##INFO=.*ID=SVLEN"; then
                echo "SVLEN found in header, using SVLEN-based filter"
                filter_expr='abs(INFO/SVLEN)>=50 && (GT="het" || GT="hom")'"$chrom_expr"
            else
                echo "SVLEN not found in header, using REF/ALT length filter"
                filter_expr='abs(strlen(ALT)-strlen(REF))>=50 && (GT="het" || GT="hom")'"$chrom_expr"
            fi
            echo "Filter expression: $filter_expr"

            bcftools view -i "$filter_expr" -Oz -o {output.subset_giab_hg002_grch38_benchmark_svs} {input.truth_set_path}
            tabix -p vcf {output.subset_giab_hg002_grch38_benchmark_svs}

            echo "Total variants in input: $(bcftools view -H {input.truth_set_path} | wc -l)"
            echo "Total variants in output: $(bcftools view -H {output.subset_giab_hg002_grch38_benchmark_svs} | wc -l)"
            """

if config.get("REFERENCE") == "GRCh37":
    rule subset_giab_hg002_grch37_benchmark_svs:
        output:
            subset_giab_hg002_grch37_benchmark_svs=get_truth_set_path(reference="GRCh37", variant_class="sv")
        input:
            truth_set_path=config["GRCh37"][get_truth_set_name(variant_class="sv")]["VCF"]
        params:
            skip_chrs=SKIP_CHROMOSOMES
        log: "logs/subset_giab_hg002_grch37_benchmark_svs.log"
        benchmark: "benchmarks/subset_giab_hg002_grch37_benchmark_svs.benchmark.txt"
        resources:
            mem_mb=10,
            cores=1,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euxo pipefail

            #### Build CHROM exclusion expression
            if [[ -n "{params.skip_chrs}" ]]; then
                # Build expression without leading &&
                chrom_expr=$(echo "{params.skip_chrs}" | tr ',' ' ' | xargs -n1 | awk '{{printf "CHROM!=\\"%s\\" && ", $1}}' | sed 's/ && $//')
            else
                chrom_expr=""
            fi

            # If we have a filter, use it; otherwise skip filtering
            if [[ -n "$chrom_expr" ]]; then
                bcftools view -i "$chrom_expr" -Oz -o {output.subset_giab_hg002_grch37_benchmark_svs} {input.truth_set_path}
            else
                # No filtering needed, just copy
                cp {input.truth_set_path} {output.subset_giab_hg002_grch37_benchmark_svs}
            fi
            tabix -p vcf {output.subset_giab_hg002_grch37_benchmark_svs}

            echo "Total variants in input: $(bcftools view -H {input.truth_set_path} | wc -l)"
            echo "Total variants in output: $(bcftools view -H {output.subset_giab_hg002_grch37_benchmark_svs} | wc -l)"
            """

if config.get("RUN_HAPDIFF"):
    rule hapdiff_sv_comparison_plot:
        output:
            plot="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/{reference}{trf_wc}_benchmark_hapdiff_sv_comparison.png"
        input:
            sv_comparison_plot_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/plot_sv_comparison.py",
            hapdiff_sv_stats_pga="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}/hapdiff_PGA_all_svs.tsv",
            hapdiff_sv_stats_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_all_svs.tsv",
            hapdiff_sv_stats_hifiasm_noEC="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_SVs_noEC/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_noEC_all_svs.tsv",
            hapdiff_sv_stats_hifiasm_hic="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_HiC_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_hic_all_svs.tsv"
        params:
            reference=get_reference_name(),
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            hapdiff_sv_stats_pga_gfase=lambda wc: f"results_hs/hs-{wc.k}{wc.ds}/{wc.sample_id}/{wc.region_id}/structural_variants/hapdiff_{wc.reference}{wc.trf_wc}/{wc.p_k_c}_gfase/hapdiff_PGA_gfase_all_svs.tsv" if config.get("RUN_GFASE") else ""
        resources:
            mem_mb=10,
            cores=1,
            slurm_partition="short"
        shell:
            """
            if [[ -n "{params.hapdiff_sv_stats_pga_gfase}" ]]; then
                {input.sv_comparison_plot_script} --inputs {input.hapdiff_sv_stats_pga},PGA {input.hapdiff_sv_stats_hifiasm},Hifiasm {input.hapdiff_sv_stats_hifiasm_noEC},Hifiasm_noEC {input.hapdiff_sv_stats_hifiasm_hic},Hifiasm_HiC {params.hapdiff_sv_stats_pga_gfase},PGA_gfase --out {output.plot}
            else
                {input.sv_comparison_plot_script} --inputs {input.hapdiff_sv_stats_pga},PGA {input.hapdiff_sv_stats_hifiasm},Hifiasm {input.hapdiff_sv_stats_hifiasm_noEC},Hifiasm_noEC {input.hapdiff_sv_stats_hifiasm_hic},Hifiasm_HiC --out {output.plot}
            fi
            """    
    

    rule benchmark_hapdiff_svs_using_truvari_for_hifiasm_assemblies:
        output:
            hifiasm_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/summary.json",
            hifiasm_noEC_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_noEC_vs_truth/summary.json",
            hifiasm_hic_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_hic_vs_truth/summary.json",
            hifiasm_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/refine.variant_summary.json",
            hifiasm_noEC_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_noEC_vs_truth/refine.variant_summary.json",
            hifiasm_hic_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_hic_vs_truth/refine.variant_summary.json"
        input:
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
            reference_path=get_reference_path(),
            filtered_hapdiff_sv_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_PASS.vcf",
            filtered_hapdiff_sv_hifiasm_noEC="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_SVs_noEC/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_noEC_PASS.vcf",
            filtered_hapdiff_sv_hifiasm_hic="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_HiC_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_hic_PASS.vcf"
        params:
            reference=get_reference_name(),
            bench_extraArgs="-r 2000 -C 5000 --pick single -t --dup-to-ins --no-ref a",
            regine_extraArgs="--align wfa --coords R --use-original-vcfs",
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            truth_set_name=get_truth_set_name(variant_class="sv"),
            include_truth_bed=lambda wc: (f"--includebed {get_truth_set_bed(reference=get_reference_name(), variant_class='sv')}" if get_truth_set_bed(reference=get_reference_name(), variant_class='sv') else "")
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/benchmark_hapdiff_svs_using_truvari_for_hifiasm_assemblies_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/benchmark_hapdiff_svs_using_truvari_for_hifiasm_assemblies_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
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
            hifiasm_vs_truth_dir=$(dirname {output.hifiasm_vs_truth_sv_concordance_json})
            rm -rf "$hifiasm_vs_truth_dir"
            truvari bench -b {input.truth_set_path} -c {input.filtered_hapdiff_sv_hifiasm}.gz -f {input.reference_path} {params.include_truth_bed} -o "$hifiasm_vs_truth_dir" --passonly {params.bench_extraArgs}
            truvari refine "$hifiasm_vs_truth_dir" {params.regine_extraArgs} --threads {threads}
            
            echo "Hifiasm_noEC vs. Truth"
            hifiasm_noEC_vs_truth_dir=$(dirname {output.hifiasm_noEC_vs_truth_sv_concordance_json})
            rm -rf "$hifiasm_noEC_vs_truth_dir"
            truvari bench -b {input.truth_set_path} -c {input.filtered_hapdiff_sv_hifiasm_noEC}.gz -f {input.reference_path} {params.include_truth_bed} -o "$hifiasm_noEC_vs_truth_dir" --passonly {params.bench_extraArgs}
            truvari refine "$hifiasm_noEC_vs_truth_dir" {params.regine_extraArgs} --threads {threads}
            
            echo "Hifiasm_hic vs. Truth"
            hifiasm_hic_vs_truth_dir=$(dirname {output.hifiasm_hic_vs_truth_sv_concordance_json})
            rm -rf "$hifiasm_hic_vs_truth_dir"
            truvari bench -b {input.truth_set_path} -c {input.filtered_hapdiff_sv_hifiasm_hic}.gz -f {input.reference_path} {params.include_truth_bed} -o "$hifiasm_hic_vs_truth_dir" --passonly {params.bench_extraArgs}
            truvari refine "$hifiasm_hic_vs_truth_dir" {params.regine_extraArgs} --threads {threads}
            """


    rule benchmark_hapdiff_svs_using_truvari_for_pga:
        output:
            pga_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/summary.json",
            pga_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/refine.variant_summary.json"
        input:
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
            reference_path=get_reference_path(),
            filtered_hapdiff_sv_pga="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}/hapdiff_PGA_PASS.vcf"
        params:
            reference=get_reference_name(),
            bench_extraArgs="-r 2000 -C 5000 --pick single -t --dup-to-ins --no-ref a",
            refine_extraArgs="--align wfa --coords R --use-original-vcfs",
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            truth_set_name=get_truth_set_name(variant_class="sv"),
            include_truth_bed=lambda wc: (f"--includebed {get_truth_set_bed(reference=get_reference_name(), variant_class='sv')}" if get_truth_set_bed(reference=get_reference_name(), variant_class='sv') else "")
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/benchmark_hapdiff_svs_using_truvari_for_pga_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/benchmark_hapdiff_svs_using_truvari_for_pga_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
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
            pga_vs_truth_dir=$(dirname {output.pga_vs_truth_sv_concordance_json})
            rm -rf "$pga_vs_truth_dir"
            truvari bench -b {input.truth_set_path} -c {input.filtered_hapdiff_sv_pga}.gz -f {input.reference_path} {params.include_truth_bed} -o "$pga_vs_truth_dir" --passonly {params.bench_extraArgs}
            truvari refine "$pga_vs_truth_dir" {params.refine_extraArgs} --threads {threads}
            """

    
    rule plot_truvari_bench_results_without_gfase:
        output:
            plot="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/bench_results_without_gfase.png"
        input:
            plot_truvari_comparison_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/plot_truvari_comparison.py",
            pga_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/summary.json",
            hifiasm_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/summary.json",
            hifiasm_noEC_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_noEC_vs_truth/summary.json",
            hifiasm_hic_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_hic_vs_truth/summary.json"
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_name(variant_class="sv"),
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else "")
        resources:
            mem_mb=10,
            cores=1,
            slurm_partition="short"
        shell:
            """
            set -euo pipefail

            echo "Plotting Truvari benchmark results"
            python {input.plot_truvari_comparison_script} --inputs \
                {input.pga_vs_truth_sv_concordance_json},"Hapdiff (PGA)" \
                {input.hifiasm_noEC_vs_truth_sv_concordance_json},"Hapdiff (Hifiasm_noEC)" \
                {input.hifiasm_vs_truth_sv_concordance_json},"Hapdiff (Hifiasm)" \
                {input.hifiasm_hic_vs_truth_sv_concordance_json},"Hapdiff (Hifiasm_HiC)" \
                --output {output.plot} \
                --title "Truvari bench: SV concordance: R_{params.reference}_T_{params.truth_set_name} benchmark"
            """


    if config.get("RUN_GFASE"):
        rule benchmark_hapdiff_svs_using_truvari_for_pga_gfase:
            output:
                pga_gfase_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/summary.json",
                pga_gfase_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/refine.variant_summary.json"
            input:
                truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
                reference_path=get_reference_path(),
                filtered_hapdiff_sv_pga_gfase="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}_gfase/hapdiff_PGA_gfase_PASS.vcf"
            params:
                reference=get_reference_name(),
                bench_extraArgs="-r 2000 -C 5000 --pick single -t --dup-to-ins --no-ref a",
                refine_extraArgs="--align wfa --coords R --use-original-vcfs",
                trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
                truth_set_name=get_truth_set_name(variant_class="sv"),
                include_truth_bed=lambda wc: (f"--includebed {get_truth_set_bed(reference=get_reference_name(), variant_class='sv')}" if get_truth_set_bed(reference=get_reference_name(), variant_class='sv') else "")
            log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/benchmark_hapdiff_svs_using_truvari_for_pga_gfase_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
            benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/benchmark_hapdiff_svs_using_truvari_for_pga_gfase_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
            threads: 32
            resources:
                mem_mb=100,
                cores=32,
                slurm_partition="short"
            shell:
                """
                exec > {log} 2>&1
                set -euo pipefail

                echo "PGA_gfase vs. Truth"
                parent_dir=$(dirname $(dirname {output.pga_gfase_vs_truth_sv_concordance_json}))
                pga_gfase_vs_truth_dir="$parent_dir/pga_gfase_vs_truth"
                rm -rf "$pga_gfase_vs_truth_dir"
                truvari bench -b {input.truth_set_path} -c {input.filtered_hapdiff_sv_pga_gfase}.gz -f {input.reference_path} {params.include_truth_bed} -o "$pga_gfase_vs_truth_dir" --passonly {params.bench_extraArgs}
                truvari refine "$pga_gfase_vs_truth_dir" {params.refine_extraArgs} --threads {threads}
                """

if config.get("RUN_SNIFFLES"):
    rule benchmark_sniffles_svs_using_truvari:
        output:
            sniffles_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/summary.json",
            sniffles_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/refine.variant_summary.json"
        input:
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
            reference_path=get_reference_path(),
            filtered_sniffles_vcf="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles_PASS.vcf"
        params:
            reference=get_reference_name(),
            bench_extraArgs="-r 2000 -C 5000 --pick single -t --dup-to-ins --no-ref a",
            refine_extraArgs="--align wfa --coords R --use-original-vcfs",
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            truth_set_name=get_truth_set_name(variant_class="sv"),
            include_truth_bed=lambda wc: (f"--includebed {get_truth_set_bed(reference=get_reference_name(), variant_class='sv')}" if get_truth_set_bed(reference=get_reference_name(), variant_class='sv') else "")
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/benchmark_sniffles_svs_using_truvari_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/benchmark_sniffles_svs_using_truvari_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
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
            sniffles_vs_truth_dir=$(dirname {output.sniffles_vs_truth_sv_concordance_json})
            rm -rf "$sniffles_vs_truth_dir"
            truvari bench -b {input.truth_set_path} -c {input.filtered_sniffles_vcf}.gz -f {input.reference_path} {params.include_truth_bed} -o "$sniffles_vs_truth_dir" --passonly {params.bench_extraArgs}
            truvari refine "$sniffles_vs_truth_dir" {params.refine_extraArgs} --threads {threads}
            """


if config.get("RUN_CUTESV"):
    rule benchmark_cutesv_svs_using_truvari:
        ## no TRF option in CuteSV ##
        output:
            cutesv_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/truvari/R_{reference}_T_{truth_set_name}{bed_suffix}/cutesv_vs_truth/summary.json",
            cutesv_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/truvari/R_{reference}_T_{truth_set_name}{bed_suffix}/cutesv_vs_truth/refine.variant_summary.json"
        input:
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
            reference_path=get_reference_path(),
            filtered_cutesv_vcf="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/cuteSV/cuteSV_{reference}/cuteSV_PASS.vcf"
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_name(variant_class="sv"),
            bench_extraArgs="-r 2000 -C 5000 --pick single -t --dup-to-ins --no-ref a",
            refine_extraArgs="--align wfa --coords R --use-original-vcfs",
            include_truth_bed=lambda wc: (f"--includebed {get_truth_set_bed(reference=get_reference_name(), variant_class='sv')}" if get_truth_set_bed(reference=get_reference_name(), variant_class='sv') else "")
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/truvari/benchmark_cutesv_svs_using_truvari_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/truvari/benchmark_cutesv_svs_using_truvari_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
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
            cutesv_vs_truth_dir=$(dirname {output.cutesv_vs_truth_sv_concordance_json})
            rm -rf "$cutesv_vs_truth_dir"
            truvari bench -b {input.truth_set_path} -c {input.filtered_cutesv_vcf}.gz -f {input.reference_path} {params.include_truth_bed} -o "$cutesv_vs_truth_dir" --passonly {params.bench_extraArgs}
            truvari refine "$cutesv_vs_truth_dir" {params.refine_extraArgs} --threads {threads}
            """


if config.get("RUN_BENCHMARKING") and config.get("RUN_SNIFFLES") and config.get("RUN_GFASE") and config.get("RUN_HAPDIFF") and config.get("RUN_CUTESV"):
    rule plot_truvari_bench_results:
        output:
            plot="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/bench_results.png"
        input:
            plot_truvari_comparison_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/plot_truvari_comparison.py",
            pga_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/summary.json",
            hifiasm_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/summary.json",
            hifiasm_noEC_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_noEC_vs_truth/summary.json",
            hifiasm_hic_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_hic_vs_truth/summary.json",
            pga_gfase_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/summary.json",
            sniffles_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/summary.json",
            cutesv_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/truvari/R_{reference}_T_{truth_set_name}{bed_suffix}/cutesv_vs_truth/summary.json"
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_name(variant_class="sv"),
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else "")
        resources:
            mem_mb=10,
            cores=1,
            slurm_partition="short"
        shell:
            """
            set -euo pipefail

            echo "Plotting Truvari benchmark results"
            python {input.plot_truvari_comparison_script} --inputs \
                {input.pga_vs_truth_sv_concordance_json},"Hapdiff (PGA)" \
                {input.hifiasm_noEC_vs_truth_sv_concordance_json},"Hapdiff (Hifiasm_noEC)" \
                {input.hifiasm_vs_truth_sv_concordance_json},"Hapdiff (Hifiasm)" \
                {input.hifiasm_hic_vs_truth_sv_concordance_json},"Hapdiff (Hifiasm_HiC)" \
                {input.pga_gfase_vs_truth_sv_concordance_json},"Hapdiff (PGA_gfase)" \
                {input.sniffles_vs_truth_sv_concordance_json},"Sniffles" \
                {input.cutesv_vs_truth_sv_concordance_json},"CuteSV" \
                --output {output.plot} \
                --title "Truvari bench: SV concordance: R_{params.reference}_T_{params.truth_set_name} benchmark"
            """

    rule plot_truvari_bench_with_refine_results:
        output:
            plot="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/bench_with_refine_results.png"
        input:
            plot_truvari_with_refine_comparison_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/plot_truvari_with_refine_comparison.py",
            pga_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/summary.json",
            hifiasm_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/summary.json",
            hifiasm_noEC_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_noEC_vs_truth/summary.json",
            hifiasm_hic_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_hic_vs_truth/summary.json",
            pga_gfase_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/summary.json",
            sniffles_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/summary.json",
            cutesv_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/truvari/R_{reference}_T_{truth_set_name}{bed_suffix}/cutesv_vs_truth/summary.json",
            pga_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/refine.variant_summary.json",
            hifiasm_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/refine.variant_summary.json",
            hifiasm_noEC_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_noEC_vs_truth/refine.variant_summary.json",
            hifiasm_hic_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_hic_vs_truth/refine.variant_summary.json",
            pga_gfase_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/refine.variant_summary.json",
            sniffles_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/refine.variant_summary.json",
            cutesv_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/truvari/R_{reference}_T_{truth_set_name}{bed_suffix}/cutesv_vs_truth/refine.variant_summary.json"
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_name(variant_class="sv"),
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else "")
        resources:
            mem_mb=10,
            cores=1,
            slurm_partition="short"
        shell:
            """
            set -euo pipefail

            echo "Plotting Truvari benchmark results"
            python {input.plot_truvari_with_refine_comparison_script} --inputs \
                {input.pga_vs_truth_refined_json},{input.pga_vs_truth_sv_concordance_json},"Hapdiff (PGA)" \
                {input.hifiasm_noEC_vs_truth_refined_json},{input.hifiasm_noEC_vs_truth_sv_concordance_json},"Hapdiff (Hifiasm_noEC)" \
                {input.hifiasm_vs_truth_refined_json},{input.hifiasm_vs_truth_sv_concordance_json},"Hapdiff (Hifiasm)" \
                {input.hifiasm_hic_vs_truth_refined_json},{input.hifiasm_hic_vs_truth_sv_concordance_json},"Hapdiff (Hifiasm_HiC)" \
                {input.pga_gfase_vs_truth_refined_json},{input.pga_gfase_vs_truth_sv_concordance_json},"Hapdiff (PGA_gfase)" \
                {input.sniffles_vs_truth_refined_json},{input.sniffles_vs_truth_sv_concordance_json},"Sniffles" \
                {input.cutesv_vs_truth_refined_json},{input.cutesv_vs_truth_sv_concordance_json},"CuteSV" \
                --output {output.plot} \
                --title "Truvari bench & refine: SV concordance: R_{params.reference}_T_{params.truth_set_name} benchmark"
            """


    # rule benchmark_hapdiff_svs_using_truvari_with_refine:
    #     output:
    #         pga_vs_truth_sv_concordance_json_after_refine="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/summary_refine.json",
    #     input:
    #         truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
    #         reference_path=get_reference_path(),
    #         pga_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/summary.json",
    #         hifiasm_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/summary.json",
    #         hifiasm_noEC_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_noEC_vs_truth/summary.json"
    #     params:
    #         reference=get_reference_name(),
    #         truth_set_name=get_truth_set_name(variant_class="sv"),
    #     log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/benchmark_hapdiff_svs_using_truvari_with_refine_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
    #     benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/benchmark_hapdiff_svs_using_truvari_with_refine_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
    #     resources:
    #         mem_mb=100,
    #         cores=1,
    #         slurm_partition="short"
    #     shell:
    #         """
    #         set -euo pipefail

    #         echo "Refine PGA vs. Truth bench results" > {log} 2>&1
    #         pga_vs_truth_dir=$(dirname {input.pga_vs_truth_sv_concordance_json})
    #         truvari refine --use-original-vcfs --align mafft --reference {input.reference_path} $"pga_vs_truth_dir"/candidate.refine.bed $"pga_vs_truth_dir" > {log} 2>&1
            
    #         echo "Refine Hifiasm vs. Truth bench results" >> {log} 2>&1
    #         hifiasm_vs_truth_dir=$(dirname {input.hifiasm_vs_truth_sv_concordance_json})
    #         truvari refine --use-original-vcfs --align mafft --reference {input.reference_path} $"hifiasm_vs_truth_dir"/candidate.refine.bed $"hifiasm_vs_truth_dir" >> {log} 2>&1
            
    #         echo "Refine Hifiasm_noEC vs. Truth bench results" >> {log} 2>&1
    #         hifiasm_noEC_vs_truth_dir=$(dirname {input.hifiasm_noEC_vs_truth_sv_concordance_json})
    #         truvari refine --use-original-vcfs --align mafft --reference {input.reference_path} $"hifiasm_noEC_vs_truth_dir"/candidate.refine.bed $"hifiasm_noEC_vs_truth_dir" >> {log} 2>&1
    #         """
