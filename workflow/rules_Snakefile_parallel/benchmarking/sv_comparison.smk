def get_censat_flank():
    """Get censat flank size from config, default 0."""
    return int(config.get("CENSAT_FLANK", 0))

def slop_censat_bed(censat_bed, flank, chrom_sizes, output_bed):
    """
    Add flank bases to censat BED coordinates using bedtools slop.
    If flank is 0, just copy the original BED (skipping track header).
    Returns the path to the output BED.
    """
    import subprocess
    if flank > 0:
        cmd = f"grep -v '^track' {censat_bed} | bedtools slop -i - -g {chrom_sizes} -b {flank} | bedtools merge -i - > {output_bed}"
    else:
        cmd = f"grep -v '^track' {censat_bed} > {output_bed}"
    subprocess.run(cmd, shell=True, check=True)
    return output_bed


_region_beds_cfg = (
    config.get("BENCHMARK_REGION_BEDS", None)
    if config.get("BENCHMARK_REGION_BEDS", None) is not None
    else config.get("BENCHMARK_REGION_BED", "")
)
if isinstance(_region_beds_cfg, (list, tuple)):
    BENCHMARK_REGION_BEDS = [x for x in _region_beds_cfg if x]
elif _region_beds_cfg:
    BENCHMARK_REGION_BEDS = [_region_beds_cfg]
else:
    BENCHMARK_REGION_BEDS = []
# Optional suffix to keep custom-bed results in a separate directory:
# R_<ref>_T_<truth><BENCHMARK_REGION_SUFFIX>_bed
BENCHMARK_REGION_SUFFIX = globals().get("BENCHMARK_REGION_SUFFIX", "")
CUSTOM_REGION_UNION_BED = (
    f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/benchmarking/custom_includebed/"
    f"region_union{BENCHMARK_REGION_SUFFIX}.bed"
)
CUSTOM_INCLUDEBED_SV = (
    f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/benchmarking/custom_includebed/"
    f"sv_truthbed_x_regionbed_T_{get_truth_set_label(variant_class='sv')}{BENCHMARK_REGION_SUFFIX}.bed"
)

def benchmark_includebed_sv(wc):
    """Return [] if no includebed should be used; otherwise [bed_path]."""
    truth_bed = get_truth_set_bed(reference=get_reference_name(), variant_class="sv")
    region_beds = BENCHMARK_REGION_BEDS

    if truth_bed and region_beds:
        return [CUSTOM_INCLUDEBED_SV.format(k=wc.k, ds=wc.ds, sample_id=wc.sample_id, region_id=wc.region_id)]
    if truth_bed:
        return [truth_bed]
    if region_beds:
        # No truth BED: use the union of region BEDs directly
        return [CUSTOM_REGION_UNION_BED.format(k=wc.k, ds=wc.ds, sample_id=wc.sample_id, region_id=wc.region_id)]
    return []


def benchmark_includebed_arg_sv(wc):
    """Return a shell-ready includebed argument with a concrete file path."""
    includebed = benchmark_includebed_sv(wc)
    return f"--includebed {includebed[0]}" if includebed else ""


if get_truth_set_bed(reference=get_reference_name(), variant_class="sv") and BENCHMARK_REGION_BEDS:
    rule make_custom_includebed_for_sv_benchmarking:
        """
        Build a custom includebed for benchmarking:
          union(region BEDs) -> (truth BED ∩ unionBED)
        """
        input:
            truth_bed=lambda wc: get_truth_set_bed(reference=get_reference_name(), variant_class="sv"),
            region_beds=lambda wc: BENCHMARK_REGION_BEDS
        output:
            bed=CUSTOM_INCLUDEBED_SV
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/make_custom_includebed_for_sv_benchmarking.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/make_custom_includebed_for_sv_benchmarking.benchmark.txt"
        resources:
            mem_mb=50,
            cores=1,
            slurm_partition="short"
        shell:
            r"""
            exec > {log} 2>&1
            set -euo pipefail

            mkdir -p "$(dirname {output.bed})"

            union_bed="{output.bed}.region_union.tmp.bed"

            # Union region BEDs (supports .bed and .bed.gz), then sort+merge.
            for f in {input.region_beds}; do
              if [[ "$f" == *.gz ]]; then
                zcat "$f"
              else
                cat "$f"
              fi
            done \
              | sort -k1,1 -k2,2n \
              | bedtools merge -i - > "$union_bed"

            # Intersect with truth BED, then sort+merge to keep includebed compact.
            bedtools intersect -a {input.truth_bed} -b "$union_bed" \
              | sort -k1,1 -k2,2n \
              | bedtools merge -i - > {output.bed}

            echo "Wrote custom includebed: {output.bed}"
            """

if (not get_truth_set_bed(reference=get_reference_name(), variant_class="sv")) and BENCHMARK_REGION_BEDS:
    rule make_union_bed_for_sv_benchmarking_regions_only:
        """Build a union BED when only region BEDs are provided (no truth BED)."""
        input:
            region_beds=lambda wc: BENCHMARK_REGION_BEDS
        output:
            bed=CUSTOM_REGION_UNION_BED
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/make_union_bed_for_sv_benchmarking_regions_only.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/make_union_bed_for_sv_benchmarking_regions_only.benchmark.txt"
        resources:
            mem_mb=50,
            cores=1,
            slurm_partition="short"
        shell:
            r"""
            exec > {log} 2>&1
            set -euo pipefail

            mkdir -p "$(dirname {output.bed})"

            for f in {input.region_beds}; do
              if [[ "$f" == *.gz ]]; then
                zcat "$f"
              else
                cat "$f"
              fi
            done \
              | sort -k1,1 -k2,2n \
              | bedtools merge -i - > {output.bed}

            echo "Wrote union region BED: {output.bed}"
            """


if config.get("REFERENCE") == "CHM13":
    rule subset_giab_hg002_chm13_benchmark_svs:
        output:
            subset_giab_hg002_chm13_benchmark_svs=get_truth_set_path(reference="CHM13", variant_class="sv")
        input:
            censat_region_bed=config["CHM13"]['CENSAT_BED'],
            chrom_sizes=config["CHM13"].get("CHROM_SIZES", ""),
            truth_set_path=config["CHM13"][get_truth_set_name(variant_class="sv")]["VCF"]
        params:
            skip_chrs=SKIP_CHROMOSOMES,
            censat_flank=get_censat_flank()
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
            censat_flanked="$outdir/censat_flanked.bed"

            #### Add flanks to censat BED if CENSAT_FLANK > 0
            if [[ {params.censat_flank} -gt 0 ]]; then
                echo "Adding {params.censat_flank}bp flanks to censat BED"
                grep -v '^track' {input.censat_region_bed} \
                    | bedtools slop -i - -g {input.chrom_sizes} -b {params.censat_flank} \
                    | bedtools merge -i - > "$censat_flanked"
            else
                grep -v '^track' {input.censat_region_bed} > "$censat_flanked"
            fi

            #### Build CHROM exclusion expression
            if [[ -n "{params.skip_chrs}" ]]; then
                chrom_expr=$(printf ' && CHROM!="%s"' $(echo "{params.skip_chrs}" | tr ',' ' '))
            else
                chrom_expr=""
            fi

            #### Keep all truth SVs except excluded chromosomes
            filter_expr='1=1'"$chrom_expr"

            bcftools view -i "$filter_expr" -Oz -o "$intermediate_vcf" {input.truth_set_path}
            tabix -p vcf "$intermediate_vcf"

            #### Remove cenSat-overlapping variants (using flanked BED)
            bedtools intersect -v -header -a "$intermediate_vcf" -b "$censat_flanked" | bgzip > {output.subset_giab_hg002_chm13_benchmark_svs}
            tabix -p vcf {output.subset_giab_hg002_chm13_benchmark_svs}

            #### Remove intermediate files
            rm -f "$intermediate_vcf" "$intermediate_vcf.tbi" "$censat_flanked"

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

            #### Keep all truth SVs except excluded chromosomes
            filter_expr='1=1'"$chrom_expr"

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
            hapdiff_sv_stats_hifiasm_hic="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_HiC_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_hic_all_svs.tsv",
            hapdiff_sv_stats_shasta0_hapdup="results_hs/hs-{k}{ds}/{sample_id}/shasta0/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_PGA_all_svs.tsv"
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
                {input.sv_comparison_plot_script} --inputs {input.hapdiff_sv_stats_pga},PGA {input.hapdiff_sv_stats_hifiasm},Hifiasm {input.hapdiff_sv_stats_shasta0_hapdup},Shasta0_HapDup {params.hapdiff_sv_stats_pga_gfase},PGA_gfase --out {output.plot}
            else
                {input.sv_comparison_plot_script} --inputs {input.hapdiff_sv_stats_pga},PGA {input.hapdiff_sv_stats_hifiasm},Hifiasm {input.hapdiff_sv_stats_hifiasm_noEC},Hifiasm_noEC {input.hapdiff_sv_stats_hifiasm_hic},Hifiasm_HiC {input.hapdiff_sv_stats_shasta0_hapdup},Shasta0_HapDup --out {output.plot}
            fi
            """    

# {input.sv_comparison_plot_script} --inputs {input.hapdiff_sv_stats_pga},PGA {input.hapdiff_sv_stats_hifiasm},Hifiasm {input.hapdiff_sv_stats_hifiasm_noEC},Hifiasm_noEC {input.hapdiff_sv_stats_hifiasm_hic},Hifiasm_HiC {input.hapdiff_sv_stats_shasta0_hapdup},Shasta0_HapDup {params.hapdiff_sv_stats_pga_gfase},PGA_gfase --out {output.plot}
   

    rule benchmark_hapdiff_svs_using_truvari_for_hifiasm_assemblies:
        output:
            hifiasm_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/hifiasm_vs_truth/summary.json",
            hifiasm_noEC_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/hifiasm_noEC_vs_truth/summary.json",
            hifiasm_hic_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/hifiasm_hic_vs_truth/summary.json",
            hifiasm_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/hifiasm_vs_truth/refine.variant_summary.json",
            hifiasm_noEC_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/hifiasm_noEC_vs_truth/refine.variant_summary.json",
            hifiasm_hic_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/hifiasm_hic_vs_truth/refine.variant_summary.json"
        input:
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
            reference_path=get_reference_path(),
            filtered_hapdiff_sv_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_PASS.vcf",
            filtered_hapdiff_sv_hifiasm_noEC="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_SVs_noEC/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_noEC_PASS.vcf",
            filtered_hapdiff_sv_hifiasm_hic="results_hs/hs-{k}{ds}/{sample_id}/hifiasm_HiC_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_hic_PASS.vcf",
            benchmark_includebed=benchmark_includebed_sv
        params:
            reference=get_reference_name(),
            bench_extraArgs=config["TRUVARI_PARAMS"]["BENCH"],
            regine_extraArgs=config["TRUVARI_PARAMS"]["REFINE"],
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            truth_set_name=get_truth_set_label(variant_class="sv"),
            region_suffix=BENCHMARK_REGION_SUFFIX,
            include_bed_arg=benchmark_includebed_arg_sv
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/benchmark_hapdiff_svs_using_truvari_for_hifiasm_assemblies_R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/benchmark_hapdiff_svs_using_truvari_for_hifiasm_assemblies_R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}.benchmark.txt"
        threads: 4
        resources:
            mem_mb=100,
            cores=4,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            echo "Hifiasm vs. Truth"
            hifiasm_vs_truth_dir=$(dirname {output.hifiasm_vs_truth_sv_concordance_json})
            rm -rf "$hifiasm_vs_truth_dir"
            truvari bench -b {input.truth_set_path} -c {input.filtered_hapdiff_sv_hifiasm}.gz -f {input.reference_path} {params.include_bed_arg} -o "$hifiasm_vs_truth_dir" --passonly {params.bench_extraArgs}
            truvari refine "$hifiasm_vs_truth_dir" {params.regine_extraArgs} --threads {threads}
            
            echo "Hifiasm_noEC vs. Truth"
            hifiasm_noEC_vs_truth_dir=$(dirname {output.hifiasm_noEC_vs_truth_sv_concordance_json})
            rm -rf "$hifiasm_noEC_vs_truth_dir"
            truvari bench -b {input.truth_set_path} -c {input.filtered_hapdiff_sv_hifiasm_noEC}.gz -f {input.reference_path} {params.include_bed_arg} -o "$hifiasm_noEC_vs_truth_dir" --passonly {params.bench_extraArgs}
            truvari refine "$hifiasm_noEC_vs_truth_dir" {params.regine_extraArgs} --threads {threads}
            
            echo "Hifiasm_hic vs. Truth"
            hifiasm_hic_vs_truth_dir=$(dirname {output.hifiasm_hic_vs_truth_sv_concordance_json})
            rm -rf "$hifiasm_hic_vs_truth_dir"
            truvari bench -b {input.truth_set_path} -c {input.filtered_hapdiff_sv_hifiasm_hic}.gz -f {input.reference_path} {params.include_bed_arg} -o "$hifiasm_hic_vs_truth_dir" --passonly {params.bench_extraArgs}
            truvari refine "$hifiasm_hic_vs_truth_dir" {params.regine_extraArgs} --threads {threads}
            """


    rule benchmark_hapdiff_svs_using_truvari_for_pga:
        output:
            pga_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/pga_vs_truth/summary.json",
            pga_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/pga_vs_truth/refine.variant_summary.json"
        input:
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
            reference_path=get_reference_path(),
            filtered_hapdiff_sv_pga="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}/hapdiff_PGA_PASS.vcf",
            benchmark_includebed=benchmark_includebed_sv
        params:
            reference=get_reference_name(),
            bench_extraArgs=config["TRUVARI_PARAMS"]["BENCH"],
            refine_extraArgs=config["TRUVARI_PARAMS"]["REFINE"],
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            truth_set_name=get_truth_set_label(variant_class="sv"),
            region_suffix=BENCHMARK_REGION_SUFFIX,
            include_bed_arg=benchmark_includebed_arg_sv
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/benchmark_hapdiff_svs_using_truvari_for_pga_R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/benchmark_hapdiff_svs_using_truvari_for_pga_R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}.benchmark.txt"
        threads: 4
        resources:
            mem_mb=100,
            cores=4,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            echo "PGA vs. Truth"
            pga_vs_truth_dir=$(dirname {output.pga_vs_truth_sv_concordance_json})
            rm -rf "$pga_vs_truth_dir"
            truvari bench -b {input.truth_set_path} -c {input.filtered_hapdiff_sv_pga}.gz -f {input.reference_path} {params.include_bed_arg} -o "$pga_vs_truth_dir" --passonly {params.bench_extraArgs}
            truvari refine "$pga_vs_truth_dir" {params.refine_extraArgs} --threads {threads}
            """

    
    if config.get("RUN_SNIFFLES") and config.get("RUN_SHASTA0"):
        rule plot_truvari_bench_results_without_gfase:
            output:
                plot="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/bench_results_without_gfase.png"
            input:
                plot_truvari_comparison_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/plot_truvari_comparison.py",
                pga_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/pga_vs_truth/summary.json",
                hifiasm_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/hifiasm_vs_truth/summary.json",
                hifiasm_noEC_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/hifiasm_noEC_vs_truth/summary.json",
                hifiasm_hic_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/hifiasm_hic_vs_truth/summary.json",
                sniffles_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/sniffles_vs_truth/summary.json",
                shasta0_hapdup_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/shasta0_hapdup/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/shasta0_hapdup_vs_truth/summary.json"
            params:
                reference=get_reference_name(),
                truth_set_name=get_truth_set_label(variant_class="sv"),
                region_suffix=BENCHMARK_REGION_SUFFIX,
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
                    {input.shasta0_hapdup_vs_truth_sv_concordance_json},"Hapdiff (Shasta0_HapDup)" \
                    {input.sniffles_vs_truth_sv_concordance_json},"Sniffles" \
                    --output {output.plot} \
                    --title "Truvari bench: SV concordance: R_{params.reference}_T_{params.truth_set_name} benchmark"
                """

        rule plot_truvari_bench_with_refine_results_without_gfase:
            output:
                plot="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/bench_with_refine_results_without_gfase.png"
            input:
                plot_truvari_with_refine_comparison_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/plot_truvari_with_refine_comparison.py",
                pga_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/summary.json",
                hifiasm_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/summary.json",
                hifiasm_noEC_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_noEC_vs_truth/summary.json",
                hifiasm_hic_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_hic_vs_truth/summary.json",
                sniffles_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/summary.json",
                shasta0_hapdup_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/shasta0_hapdup/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/shasta0_hapdup_vs_truth/summary.json",
                pga_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/refine.variant_summary.json",
                hifiasm_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/refine.variant_summary.json",
                hifiasm_noEC_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_noEC_vs_truth/refine.variant_summary.json",
                hifiasm_hic_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_hic_vs_truth/refine.variant_summary.json",
                sniffles_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/refine.variant_summary.json",
                shasta0_hapdup_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/shasta0_hapdup/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/shasta0_hapdup_vs_truth/refine.variant_summary.json"
            params:
                reference=get_reference_name(),
                truth_set_name=get_truth_set_label(variant_class="sv"),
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
                    {input.sniffles_vs_truth_refined_json},{input.sniffles_vs_truth_sv_concordance_json},"Sniffles" \
                    {input.shasta0_hapdup_vs_truth_refined_json},{input.shasta0_hapdup_vs_truth_sv_concordance_json},"Hapdiff (Shasta0_HapDup)" \
                    --output {output.plot} \
                    --title "Truvari bench & refine: SV concordance: R_{params.reference}_T_{params.truth_set_name} benchmark"
                """


    if config.get("RUN_GFASE"):
        rule benchmark_hapdiff_svs_using_truvari_for_pga_gfase:
            output:
                pga_gfase_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/summary.json",
                pga_gfase_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/refine.variant_summary.json"
            input:
                truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
                reference_path=get_reference_path(),
                filtered_hapdiff_sv_pga_gfase="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}_gfase/hapdiff_PGA_gfase_PASS.vcf",
                benchmark_includebed=benchmark_includebed_sv
            params:
                reference=get_reference_name(),
                bench_extraArgs=config["TRUVARI_PARAMS"]["BENCH"],
                refine_extraArgs=config["TRUVARI_PARAMS"]["REFINE"],
                trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
                truth_set_name=get_truth_set_label(variant_class="sv"),
                include_bed_arg=benchmark_includebed_arg_sv
            log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/benchmark_hapdiff_svs_using_truvari_for_pga_gfase_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
            benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/benchmark_hapdiff_svs_using_truvari_for_pga_gfase_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
            threads: 4
            resources:
                mem_mb=100,
                cores=4,
                slurm_partition="short"
            shell:
                """
                exec > {log} 2>&1
                set -euo pipefail

                echo "PGA_gfase vs. Truth"
                parent_dir=$(dirname $(dirname {output.pga_gfase_vs_truth_sv_concordance_json}))
                pga_gfase_vs_truth_dir="$parent_dir/pga_gfase_vs_truth"
                rm -rf "$pga_gfase_vs_truth_dir"
                truvari bench -b {input.truth_set_path} -c {input.filtered_hapdiff_sv_pga_gfase}.gz -f {input.reference_path} {params.include_bed_arg} -o "$pga_gfase_vs_truth_dir" --passonly {params.bench_extraArgs}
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
            filtered_sniffles_vcf="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles_PASS.vcf",
            benchmark_includebed=benchmark_includebed_sv
        params:
            reference=get_reference_name(),
            bench_extraArgs=config["TRUVARI_PARAMS"]["BENCH"],
            refine_extraArgs=config["TRUVARI_PARAMS"]["REFINE"],
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            truth_set_name=get_truth_set_label(variant_class="sv"),
            include_bed_arg=benchmark_includebed_arg_sv
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/benchmark_sniffles_svs_using_truvari_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/benchmark_sniffles_svs_using_truvari_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
        threads: 4
        resources:
            mem_mb=100,
            cores=4,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            echo "Sniffles vs. Truth"
            sniffles_vs_truth_dir=$(dirname {output.sniffles_vs_truth_sv_concordance_json})
            rm -rf "$sniffles_vs_truth_dir"
            truvari bench -b {input.truth_set_path} -c {input.filtered_sniffles_vcf}.gz -f {input.reference_path} {params.include_bed_arg} -o "$sniffles_vs_truth_dir" --passonly {params.bench_extraArgs}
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
            filtered_cutesv_vcf="results_hs/hs-{k}{ds}/{sample_id}/SV_callers/cuteSV/cuteSV_{reference}/cuteSV_PASS.vcf",
            benchmark_includebed=benchmark_includebed_sv
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_label(variant_class="sv"),
            bench_extraArgs=config["TRUVARI_PARAMS"]["BENCH"],
            refine_extraArgs=config["TRUVARI_PARAMS"]["REFINE"],
            include_bed_arg=benchmark_includebed_arg_sv
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/truvari/benchmark_cutesv_svs_using_truvari_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/truvari/benchmark_cutesv_svs_using_truvari_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
        threads: 4
        resources:
            mem_mb=100,
            cores=4,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            echo "CuteSV vs. Truth"
            cutesv_vs_truth_dir=$(dirname {output.cutesv_vs_truth_sv_concordance_json})
            rm -rf "$cutesv_vs_truth_dir"
            truvari bench -b {input.truth_set_path} -c {input.filtered_cutesv_vcf}.gz -f {input.reference_path} {params.include_bed_arg} -o "$cutesv_vs_truth_dir" --passonly {params.bench_extraArgs}
            truvari refine "$cutesv_vs_truth_dir" {params.refine_extraArgs} --threads {threads}
            """

if config.get("RUN_SHASTA0"):
    rule benchmark_hapdiff_svs_using_truvari_for_shasta0_phased_assembly:
        output:
            shasta0_hapdup_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/shasta0_hapdup/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/shasta0_hapdup_vs_truth/summary.json",
            shasta0_hapdup_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/shasta0_hapdup/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/shasta0_hapdup_vs_truth/refine.variant_summary.json"
        input:
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
            reference_path=get_reference_path(),
            filtered_hapdup_vcf="results_hs/hs-{k}{ds}/{sample_id}/shasta0/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_PGA_PASS.vcf",
            benchmark_includebed=benchmark_includebed_sv
        params:
            reference=get_reference_name(),
            bench_extraArgs=config["TRUVARI_PARAMS"]["BENCH"],
            refine_extraArgs=config["TRUVARI_PARAMS"]["REFINE"],
            trf_wc=lambda wc: (f"_trf" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
            truth_set_name=get_truth_set_label(variant_class="sv"),
            include_bed_arg=benchmark_includebed_arg_sv
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/shasta0_hapdup/truvari{trf_wc}/benchmark_hapdiff_svs_using_truvari_for_shasta0_phased_assembly_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/shasta0_hapdup/truvari{trf_wc}/benchmark_hapdiff_svs_using_truvari_for_shasta0_phased_assembly_R_{reference}_T_{truth_set_name}{bed_suffix}.benchmark.txt"
        threads: 4
        resources:
            mem_mb=100,
            cores=4,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            echo "Hapdiff (Shasta0_HapDup) vs. Truth"
            shasta0_hapdup_vs_truth_dir=$(dirname {output.shasta0_hapdup_vs_truth_sv_concordance_json})
            rm -rf "$shasta0_hapdup_vs_truth_dir"
            truvari bench -b {input.truth_set_path} -c {input.filtered_hapdup_vcf}.gz -f {input.reference_path} {params.include_bed_arg} -o "$shasta0_hapdup_vs_truth_dir" --passonly {params.bench_extraArgs}
            truvari refine "$shasta0_hapdup_vs_truth_dir" {params.refine_extraArgs} --threads {threads}
            """

if config.get("RUN_BENCHMARKING") and config.get("RUN_SNIFFLES") and config.get("RUN_GFASE") and config.get("RUN_HAPDIFF") and config.get("RUN_CUTESV") and config.get("RUN_SHASTA0"):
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
            cutesv_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/truvari/R_{reference}_T_{truth_set_name}{bed_suffix}/cutesv_vs_truth/summary.json",
            shasta0_hapdup_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/shasta0_hapdup/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/shasta0_hapdup_vs_truth/summary.json"
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_label(variant_class="sv"),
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
                {input.shasta0_hapdup_vs_truth_sv_concordance_json},"Hapdiff (Shasta0_HapDup)" \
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
            shasta0_hapdup_vs_truth_sv_concordance_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/shasta0_hapdup/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/shasta0_hapdup_vs_truth/summary.json",
            pga_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/refine.variant_summary.json",
            hifiasm_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/refine.variant_summary.json",
            hifiasm_noEC_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_noEC_vs_truth/refine.variant_summary.json",
            hifiasm_hic_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_hic_vs_truth/refine.variant_summary.json",
            pga_gfase_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/refine.variant_summary.json",
            sniffles_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/refine.variant_summary.json",
            cutesv_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/truvari/R_{reference}_T_{truth_set_name}{bed_suffix}/cutesv_vs_truth/refine.variant_summary.json",
            shasta0_hapdup_vs_truth_refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/shasta0_hapdup/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/shasta0_hapdup_vs_truth/refine.variant_summary.json"
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_label(variant_class="sv"),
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
                {input.shasta0_hapdup_vs_truth_refined_json},{input.shasta0_hapdup_vs_truth_sv_concordance_json},"Hapdiff (Shasta0_HapDup)" \
                --output {output.plot} \
                --title "Truvari bench & refine: SV concordance: R_{params.reference}_T_{params.truth_set_name} benchmark"
            """


    ################################################################################
    # Truvari FN/FP diff rules: compare PGA or PGA_gfase FN/FPs against
    # shasta_hapdup and hifiasm TPs to find assembler-specific misses
    ################################################################################
    if config.get("RUN_GFASE"):
        rule truvari_diff_pga_gfase_fn_fp_vs_others:
            """
            For each {category} in [fn, fp]:
              - Intersect pga_gfase {category} with shasta_hapdup tp-base/tp-comp
              - Intersect pga_gfase {category} with hifiasm tp-base/tp-comp
            FN uses tp-base (truth side), FP uses tp-comp (comp side).
            """
            output:
                fn_vs_shasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_gfase_FN_but_shasta_hapdup_TP.vcf.gz",
                fn_vs_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_gfase_FN_but_hifiasm_TP.vcf.gz",
                fp_vs_shasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_gfase_FP_but_shasta_hapdup_TP.vcf.gz",
                fp_vs_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_gfase_FP_but_hifiasm_TP.vcf.gz",
                fn_vs_shasta_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_gfase_FN_but_shasta_hapdup_TP.tsv",
                fn_vs_hifiasm_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_gfase_FN_but_hifiasm_TP.tsv",
                fp_vs_shasta_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_gfase_FP_but_shasta_hapdup_TP.tsv",
                fp_vs_hifiasm_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_gfase_FP_but_hifiasm_TP.tsv",
                summary_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_gfase_diff_summary.tsv"
            input:
                pga_gfase_fn="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/fn.vcf.gz",
                pga_gfase_fp="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/fp.vcf.gz",
                shasta_tp_base="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/shasta0_hapdup/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/shasta0_hapdup_vs_truth/tp-base.vcf.gz",
                shasta_tp_comp="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/shasta0_hapdup/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/shasta0_hapdup_vs_truth/tp-comp.vcf.gz",
                hifiasm_tp_base="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/tp-base.vcf.gz",
                hifiasm_tp_comp="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/tp-comp.vcf.gz"
            log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/truvari_diff_pga_gfase_fn_fp_vs_others_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
            resources:
                mem_mb=4000,
                cores=1,
                slurm_partition="short"
            shell:
                """
                exec > {log} 2>&1
                set -euo pipefail

                # FN in pga_gfase but TP in shasta_hapdup (truth-side)
                bcftools isec -n=2 -w1 {input.pga_gfase_fn} {input.shasta_tp_base} -Oz -o {output.fn_vs_shasta}
                bcftools index -t {output.fn_vs_shasta}

                # FN in pga_gfase but TP in hifiasm (truth-side)
                bcftools isec -n=2 -w1 {input.pga_gfase_fn} {input.hifiasm_tp_base} -Oz -o {output.fn_vs_hifiasm}
                bcftools index -t {output.fn_vs_hifiasm}

                # FP in pga_gfase but TP in shasta_hapdup (comp-side)
                bcftools isec -n=2 -w1 {input.pga_gfase_fp} {input.shasta_tp_comp} -Oz -o {output.fp_vs_shasta}
                bcftools index -t {output.fp_vs_shasta}

                # FP in pga_gfase but TP in hifiasm (comp-side)
                bcftools isec -n=2 -w1 {input.pga_gfase_fp} {input.hifiasm_tp_comp} -Oz -o {output.fp_vs_hifiasm}
                bcftools index -t {output.fp_vs_hifiasm}

                # Generate TSVs for each diff VCF
                for vcf in {output.fn_vs_shasta} {output.fn_vs_hifiasm} {output.fp_vs_shasta} {output.fp_vs_hifiasm}; do
                    tsv="${{vcf%.vcf.gz}}.tsv"
                    echo -e "CHROM\\tPOS\\tID\\tREF_LEN\\tALT_LEN\\tSVTYPE\\tSVLEN" > "$tsv"
                    bcftools query -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%INFO/SVTYPE\\t%INFO/SVLEN\\n' "$vcf" | \\
                        awk -F'\\t' '{{OFS="\\t"; print $1, $2, $3, length($4), length($5), $6, $7}}' >> "$tsv"
                done

                # Summary TSV
                echo -e "comparison\\tcount" > {output.summary_tsv}
                echo -e "pga_gfase_FN_but_shasta_hapdup_TP\\t$(bcftools view -H {output.fn_vs_shasta} | wc -l)" >> {output.summary_tsv}
                echo -e "pga_gfase_FN_but_hifiasm_TP\\t$(bcftools view -H {output.fn_vs_hifiasm} | wc -l)" >> {output.summary_tsv}
                echo -e "pga_gfase_FP_but_shasta_hapdup_TP\\t$(bcftools view -H {output.fp_vs_shasta} | wc -l)" >> {output.summary_tsv}
                echo -e "pga_gfase_FP_but_hifiasm_TP\\t$(bcftools view -H {output.fp_vs_hifiasm} | wc -l)" >> {output.summary_tsv}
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
    #         truth_set_name=get_truth_set_label(variant_class="sv"),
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

################################################################################
# Truvari FN/FP diff for PGA (without gfase) vs shasta_hapdup and hifiasm
# Only when RUN_GFASE is False
################################################################################
if config.get("RUN_BENCHMARKING") and config.get("RUN_HAPDIFF") and config.get("RUN_SHASTA0") and not config.get("RUN_GFASE"):
    rule truvari_diff_pga_fn_fp_vs_others:
        """
        Compare PGA FN/FP against shasta_hapdup and hifiasm TPs.
        FN uses tp-base (truth side), FP uses tp-comp (comp side).
        """
        output:
            fn_vs_shasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_FN_but_shasta_hapdup_TP.vcf.gz",
            fn_vs_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_FN_but_hifiasm_TP.vcf.gz",
            fp_vs_shasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_FP_but_shasta_hapdup_TP.vcf.gz",
            fp_vs_hifiasm="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_FP_but_hifiasm_TP.vcf.gz",
            fn_vs_shasta_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_FN_but_shasta_hapdup_TP.tsv",
            fn_vs_hifiasm_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_FN_but_hifiasm_TP.tsv",
            fp_vs_shasta_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_FP_but_shasta_hapdup_TP.tsv",
            fp_vs_hifiasm_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_FP_but_hifiasm_TP.tsv",
            summary_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_diff_summary.tsv"
        input:
            pga_fn="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/fn.vcf.gz",
            pga_fp="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/fp.vcf.gz",
            shasta_tp_base="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/shasta0_hapdup/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/shasta0_hapdup_vs_truth/tp-base.vcf.gz",
            shasta_tp_comp="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/shasta0_hapdup/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/shasta0_hapdup_vs_truth/tp-comp.vcf.gz",
            hifiasm_tp_base="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/tp-base.vcf.gz",
            hifiasm_tp_comp="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/hifiasm/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/hifiasm_vs_truth/tp-comp.vcf.gz"
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/truvari_diff_pga_fn_fp_vs_others_R_{reference}_T_{truth_set_name}{bed_suffix}.log"
        resources:
            mem_mb=4000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euo pipefail

            # FN in pga but TP in shasta_hapdup (truth-side)
            bcftools isec -n=2 -w1 {input.pga_fn} {input.shasta_tp_base} -Oz -o {output.fn_vs_shasta}
            bcftools index -t {output.fn_vs_shasta}

            # FN in pga but TP in hifiasm (truth-side)
            bcftools isec -n=2 -w1 {input.pga_fn} {input.hifiasm_tp_base} -Oz -o {output.fn_vs_hifiasm}
            bcftools index -t {output.fn_vs_hifiasm}

            # FP in pga but TP in shasta_hapdup (comp-side)
            bcftools isec -n=2 -w1 {input.pga_fp} {input.shasta_tp_comp} -Oz -o {output.fp_vs_shasta}
            bcftools index -t {output.fp_vs_shasta}

            # FP in pga but TP in hifiasm (comp-side)
            bcftools isec -n=2 -w1 {input.pga_fp} {input.hifiasm_tp_comp} -Oz -o {output.fp_vs_hifiasm}
            bcftools index -t {output.fp_vs_hifiasm}

            # Generate TSVs for each diff VCF
            for vcf in {output.fn_vs_shasta} {output.fn_vs_hifiasm} {output.fp_vs_shasta} {output.fp_vs_hifiasm}; do
                tsv="${{vcf%.vcf.gz}}.tsv"
                echo -e "CHROM\\tPOS\\tID\\tREF_LEN\\tALT_LEN\\tSVTYPE\\tSVLEN" > "$tsv"
                bcftools query -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%INFO/SVTYPE\\t%INFO/SVLEN\\n' "$vcf" | \\
                    awk -F'\\t' '{{OFS="\\t"; print $1, $2, $3, length($4), length($5), $6, $7}}' >> "$tsv"
            done

            # Summary TSV
            echo -e "comparison\\tcount" > {output.summary_tsv}
            echo -e "pga_FN_but_shasta_hapdup_TP\\t$(bcftools view -H {output.fn_vs_shasta} | wc -l)" >> {output.summary_tsv}
            echo -e "pga_FN_but_hifiasm_TP\\t$(bcftools view -H {output.fn_vs_hifiasm} | wc -l)" >> {output.summary_tsv}
            echo -e "pga_FP_but_shasta_hapdup_TP\\t$(bcftools view -H {output.fp_vs_shasta} | wc -l)" >> {output.summary_tsv}
            echo -e "pga_FP_but_hifiasm_TP\\t$(bcftools view -H {output.fp_vs_hifiasm} | wc -l)" >> {output.summary_tsv}
            """
