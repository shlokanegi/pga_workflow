if config.get("REFERENCE") == "CHM13":
    rule subset_giab_hg002_chm13_benchmark_smallvars:
        output:
            subset_giab_hg002_chm13_benchmark_smallvars=get_truth_set_path(reference="CHM13", variant_class="smallvars")
        input:
            censat_region_bed=config["CHM13"]['CENSAT_BED'],
            chrom_sizes=config["CHM13"].get("CHROM_SIZES", ""),
            truth_set_path=config["CHM13"][get_truth_set_name(variant_class="smallvars")]["VCF"],
            reference_path=config["CHM13"]["FASTA"]
        params:
            skip_chrs=SKIP_CHROMOSOMES,
            censat_flank=get_censat_flank()
        log: "logs/subset_giab_hg002_chm13_benchmark_smallvars.log"
        benchmark: "benchmarks/subset_giab_hg002_chm13_benchmark_smallvars.benchmark.txt"
        resources:
            mem_mb=10,
            cores=1,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euxo pipefail

            outdir=$(dirname {output.subset_giab_hg002_chm13_benchmark_smallvars})
            intermediate_vcf="$outdir/intermediate.smv.vcf.gz"
            censat_flanked="$outdir/censat_flanked.smv.bed"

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

            #### Filter: variants < 50bp in length and exclude skip chromosomes
            filter_expr='abs(strlen(ALT)-strlen(REF))<50 && (GT="het" || GT="hom")'"$chrom_expr"
            bcftools view -i "$filter_expr" -Oz -o "$intermediate_vcf" {input.truth_set_path}
            tabix -p vcf "$intermediate_vcf"

            #### Normalise: split multi-allelic sites to biallelic
            normed_vcf="$outdir/intermediate.smv.norm.vcf.gz"
            bcftools norm -f {input.reference_path} -m -any --check-ref x -Oz -o "$normed_vcf" "$intermediate_vcf"
            tabix -p vcf "$normed_vcf"

            #### Remove cenSat-overlapping variants (using flanked BED)
            bedtools intersect -v -header -a "$normed_vcf" -b "$censat_flanked" | bgzip > {output.subset_giab_hg002_chm13_benchmark_smallvars}
            tabix -p vcf {output.subset_giab_hg002_chm13_benchmark_smallvars}

            #### Remove intermediate files
            rm -f "$intermediate_vcf" "$intermediate_vcf.tbi" "$normed_vcf" "$normed_vcf.tbi" "$censat_flanked"

            echo "Total variants in input: $(bcftools view -H {input.truth_set_path} | wc -l)"
            echo "Total variants in output: $(bcftools view -H {output.subset_giab_hg002_chm13_benchmark_smallvars} | wc -l)"
            """

if config.get("REFERENCE") == "GRCh38":
    rule subset_giab_hg002_grch38_benchmark_smallvars:
        output:
            subset_giab_hg002_grch38_benchmark_smallvars=get_truth_set_path(reference="GRCh38", variant_class="smallvars")
        input:
            truth_set_path=config["GRCh38"][get_truth_set_name(variant_class="smallvars")]["VCF"],
            reference_path=config["GRCh38"]["FASTA"]
        params:
            skip_chrs=SKIP_CHROMOSOMES
        log: "logs/subset_giab_hg002_grch38_benchmark_smallvars.log"
        benchmark: "benchmarks/subset_giab_hg002_grch38_benchmark_smallvars.benchmark.txt"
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

            #### Filter: variants < 50bp in length and exclude skip chromosomes
            outdir=$(dirname {output.subset_giab_hg002_grch38_benchmark_smallvars})
            intermediate_vcf="$outdir/intermediate.smv.vcf.gz"

            filter_expr='abs(strlen(ALT)-strlen(REF))<50 && (GT="het" || GT="hom")'"$chrom_expr"
            bcftools view -i "$filter_expr" -Oz -o "$intermediate_vcf" {input.truth_set_path}
            tabix -p vcf "$intermediate_vcf"

            #### Normalise: split multi-allelic sites to biallelic
            bcftools norm -f {input.reference_path} -m -any --check-ref x -Oz -o {output.subset_giab_hg002_grch38_benchmark_smallvars} "$intermediate_vcf"
            tabix -p vcf {output.subset_giab_hg002_grch38_benchmark_smallvars}

            #### Remove intermediate file
            rm -f "$intermediate_vcf" "$intermediate_vcf.tbi"

            echo "Total variants in input: $(bcftools view -H {input.truth_set_path} | wc -l)"
            echo "Total variants in output: $(bcftools view -H {output.subset_giab_hg002_grch38_benchmark_smallvars} | wc -l)"
            """


if config.get("RUN_DIPCALL"):
    rule generate_highconf_bed_for_happy:
        ### Dipcall outputs a BED file which reperesents the high-confidence regions.
        ### And we have the BED files from GIAB
        ### very_high_confidence.bed is the BED file with intersection of all dipcall BED files and GIAB BED regions
        ### For CHM13: censat regions are subtracted since PGA assemblies cannot assemble centromeric satellites
        output:
            very_high_confidence_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/very_high_confidence.bed"
        input:
            filtered_dipcall_smvar_pga="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}/dipcall_PGA.norm_PASS.vcf",
            filtered_dipcall_smvar_hifiasm="results_hs/hs-{k}/{sample_id}/hifiasm_SMVs/dipcall_{reference}/dipcall_hifiasm.norm_PASS.vcf",
            filtered_dipcall_smvar_hifiasm_noEC="results_hs/hs-{k}/{sample_id}/hifiasm_SMVs_noEC/dipcall_{reference}/dipcall_hifiasm_noEC.norm_PASS.vcf",
            filtered_dipcall_smvar_hifiasm_hic="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SMVs/dipcall_{reference}/dipcall_hifiasm_hic.norm_PASS.vcf",
            filtered_dipcall_smvar_pga_gfase="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}_gfase/dipcall_PGA_gfase.norm_PASS.vcf",
            filtered_dipcall_smvar_shasta0_hapdup="results_hs/hs-{k}{ds}/{sample_id}/shasta0/small_variants/dipcall_{reference}/dipcall_shasta0_hapdup.norm_PASS.vcf",
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_label(variant_class="smallvars"),
            truth_set_bed=get_truth_set_bed(reference=get_reference_name(), variant_class='smallvars'),
            censat_bed=config[get_reference_name()]['CENSAT_BED'] if get_reference_name() == "CHM13" else ""
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/generate_highconf_bed_for_happy_R{reference}_T_{truth_set_name}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/generate_highconf_bed_for_happy_R{reference}_T_{truth_set_name}.benchmark.txt"
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euxo pipefail

            # Define input variables clearly
            pga_bed="$(dirname {input.filtered_dipcall_smvar_pga})/dipcall_PGA.dip.bed"
            hifi_bed="$(dirname {input.filtered_dipcall_smvar_hifiasm})/dipcall_hifiasm.dip.bed"
            hifi_noEC_bed="$(dirname {input.filtered_dipcall_smvar_hifiasm_noEC})/dipcall_hifiasm_noEC.dip.bed"
            hifi_hic_bed="$(dirname {input.filtered_dipcall_smvar_hifiasm_hic})/dipcall_hifiasm_hic.dip.bed"
            pga_gfase_bed="$(dirname {input.filtered_dipcall_smvar_pga_gfase})/dipcall_PGA_gfase.dip.bed"
            shasta0_hapdup_bed="$(dirname {input.filtered_dipcall_smvar_shasta0_hapdup})/dipcall_shasta0_hapdup.dip.bed"
            truth_bed="{params.truth_set_bed}"

            # Create a localized temp directory for this job
            # We use the output directory to ensure we have write permissions
            temp_dir=$(mktemp -d -p "$(dirname {output.very_high_confidence_bed})")
            
            # Ensure the temp dir is deleted even if the script fails
            trap 'rm -rf "$temp_dir"' EXIT

            echo "Sorting all BED files into temp dir"
            # We explicit filenames to avoid bash variable expansion headaches
            sort -k1,1 -k2,2n "$pga_bed" > "$temp_dir/pga.sorted.bed"
            sort -k1,1 -k2,2n "$hifi_bed" > "$temp_dir/hifi.sorted.bed"
            sort -k1,1 -k2,2n "$hifi_noEC_bed" > "$temp_dir/hifi_noEC.sorted.bed"
            sort -k1,1 -k2,2n "$hifi_hic_bed" > "$temp_dir/hifi_hic.sorted.bed"
            sort -k1,1 -k2,2n "$pga_gfase_bed" > "$temp_dir/pga_gfase.sorted.bed"
            sort -k1,1 -k2,2n "$shasta0_hapdup_bed" > "$temp_dir/shasta0_hapdup.sorted.bed"
            sort -k1,1 -k2,2n "$truth_bed" > "$temp_dir/truth.sorted.bed"

            echo "Intersection of all dipcall BED files"
            # Intersect the sorted files from the temp dir
            bedtools intersect -a "$temp_dir/pga.sorted.bed" -b "$temp_dir/hifi.sorted.bed" \
            | bedtools intersect -a - -b "$temp_dir/hifi_noEC.sorted.bed" \
            | bedtools intersect -a - -b "$temp_dir/hifi_hic.sorted.bed" \
            | bedtools intersect -a - -b "$temp_dir/pga_gfase.sorted.bed" \
            | bedtools intersect -a - -b "$temp_dir/shasta0_hapdup.sorted.bed" \
            > "$temp_dir/intersection_all_asms.bed"

            echo "Intersecting dipcall BED files with GIAB BED"
            bedtools intersect -a "$temp_dir/intersection_all_asms.bed" -b "$temp_dir/truth.sorted.bed" \
            > "$temp_dir/vhc_pre_censat.bed"

            # Subtract censat regions for CHM13 (PGA assemblies cannot assemble centromeric satellites)
            if [[ -n "{params.censat_bed}" ]]; then
                echo "Subtracting censat regions from VHC BED"
                bedtools subtract -a "$temp_dir/vhc_pre_censat.bed" -b {params.censat_bed} \
                > {output.very_high_confidence_bed}
            else
                mv "$temp_dir/vhc_pre_censat.bed" {output.very_high_confidence_bed}
            fi
            """

    rule benchmark_dipcall_smallvars_using_happy:
        output:
            pga_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/pga_vs_truth/pga_vs_truth.summary.csv",
            hifiasm_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/hifiasm_vs_truth/hifiasm_vs_truth.summary.csv",
            hifiasm_noEC_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/hifiasm_noEC_vs_truth/hifiasm_noEC_vs_truth.summary.csv"
        input:
            # happy_bin="/private/groups/migalab/shnegi/apps/hap.py-build/bin/hap.py",
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="smallvars"),
            reference_path=get_reference_path(),
            filtered_dipcall_smvar_pga="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}/dipcall_PGA.norm_PASS.vcf",
            filtered_dipcall_smvar_hifiasm="results_hs/hs-{k}/{sample_id}/hifiasm_SMVs/dipcall_{reference}/dipcall_hifiasm.norm_PASS.vcf",
            filtered_dipcall_smvar_hifiasm_noEC="results_hs/hs-{k}/{sample_id}/hifiasm_SMVs_noEC/dipcall_{reference}/dipcall_hifiasm_noEC.norm_PASS.vcf",
            very_high_confidence_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/very_high_confidence.bed"
        params:
            reference=get_reference_name(),
            reference_giab_stratification_dir=get_reference_giab_stratification_dir(),
            truth_set_name=get_truth_set_label(variant_class="smallvars"),
            include_truth_bed=lambda wc: f"-f results_hs/hs-{wc.k}{wc.ds}/{wc.sample_id}/{wc.region_id}/benchmarking/{wc.p_k_c}/happy/R_{wc.reference}_T_{wc.truth_set_name}/very_high_confidence.bed"
            # include_truth_bed=lambda wc: (f"-f {get_truth_set_bed(reference=get_reference_name(), variant_class='smallvars')}" if get_truth_set_bed(reference=get_reference_name(), variant_class='smallvars') else "")
        container: "docker://jmcdani20/hap.py:v0.3.12"
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/benchmark_dipcall_smallvars_using_happy_R_{reference}_T_{truth_set_name}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/benchmark_dipcall_smallvars_using_happy_R_{reference}_T_{truth_set_name}.benchmark.txt"
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euxo pipefail

            export HGREF={input.reference_path}

            echo "PGA vs. Truth" > {log} 2>&1
            pga_vs_truth_dir=$(dirname {output.pga_vs_truth_smv_concordance_csv})
            rm -rf "$pga_vs_truth_dir"
            mkdir -p "$pga_vs_truth_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} {params.include_truth_bed} \
                -o "$pga_vs_truth_dir"/pga_vs_truth \
                {input.truth_set_path} {input.filtered_dipcall_smvar_pga}.gz
            
            echo "Hifiasm vs. Truth" >> {log} 2>&1
            hifiasm_vs_truth_dir=$(dirname {output.hifiasm_vs_truth_smv_concordance_csv})
            rm -rf "$hifiasm_vs_truth_dir"
            mkdir -p "$hifiasm_vs_truth_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} {params.include_truth_bed} \
                -o "$hifiasm_vs_truth_dir"/hifiasm_vs_truth \
                {input.truth_set_path} {input.filtered_dipcall_smvar_hifiasm}.gz
            
            echo "Hifiasm_noEC vs. Truth" >> {log} 2>&1
            hifiasm_noEC_vs_truth_dir=$(dirname {output.hifiasm_noEC_vs_truth_smv_concordance_csv})
            rm -rf "$hifiasm_noEC_vs_truth_dir"
            mkdir -p "$hifiasm_noEC_vs_truth_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} {params.include_truth_bed} \
                -o "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth \
                {input.truth_set_path} {input.filtered_dipcall_smvar_hifiasm_noEC}.gz
            """

# --stratification {params.reference_giab_stratification_dir}/{params.reference}-all-stratifications.tsv \
# --stratification {params.reference_giab_stratification_dir}/{params.reference}-all-stratifications.tsv \
# --stratification {params.reference_giab_stratification_dir}/{params.reference}-all-stratifications.tsv \

    rule benchmark_hifiasm_hic_dipcall_smallvars_using_happy:
        output:
            hifiasm_hic_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/hifiasm_hic_vs_truth/hifiasm_hic_vs_truth.summary.csv"
        input:
            filtered_dipcall_smvar_hifiasm_hic="results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SMVs/dipcall_{reference}/dipcall_hifiasm_hic.norm_PASS.vcf",
            truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="smallvars"),
            very_high_confidence_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/very_high_confidence.bed",
            reference_path=get_reference_path()
        params:
            reference=get_reference_name(),
            reference_giab_stratification_dir=get_reference_giab_stratification_dir(),
            truth_set_name=get_truth_set_label(variant_class="smallvars"),
            include_truth_bed=lambda wc: f"-f results_hs/hs-{wc.k}{wc.ds}/{wc.sample_id}/{wc.region_id}/benchmarking/{wc.p_k_c}/happy/R_{wc.reference}_T_{wc.truth_set_name}/very_high_confidence.bed"
            # include_truth_bed=lambda wc: (f"-f {get_truth_set_bed(reference=get_reference_name(), variant_class='smallvars')}" if get_truth_set_bed(reference=get_reference_name(), variant_class='smallvars') else "")
        container: "docker://jmcdani20/hap.py:v0.3.12"
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/benchmark_dipcall_hifiasm_hic_smallvars_using_happy_R_{reference}_T_{truth_set_name}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/benchmark_dipcall_hifiasm_hic_smallvars_using_happy_R_{reference}_T_{truth_set_name}.benchmark.txt"
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euxo pipefail

            echo "Hifiasm_HIC vs. Truth" >> {log} 2>&1
            hifiasm_hic_vs_truth_dir=$(dirname {output.hifiasm_hic_vs_truth_smv_concordance_csv})
            rm -rf "$hifiasm_hic_vs_truth_dir"
            mkdir -p "$hifiasm_hic_vs_truth_dir"
            /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} {params.include_truth_bed} \
                -o "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth \
                {input.truth_set_path} {input.filtered_dipcall_smvar_hifiasm_hic}.gz
            """
    
    if config.get("RUN_GFASE"):
        rule benchmark_pga_gfase_dipcall_smallvars_using_happy:
            output:
                pga_gfase_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/pga_gfase_vs_truth/pga_gfase_vs_truth.summary.csv"
            input:
                filtered_dipcall_smvar_pga_gfase="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}_gfase/dipcall_PGA_gfase.norm_PASS.vcf",
                truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="smallvars"),
                very_high_confidence_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/very_high_confidence.bed",
                reference_path=get_reference_path()
            params:
                reference=get_reference_name(),
                reference_giab_stratification_dir=get_reference_giab_stratification_dir(),
                truth_set_name=get_truth_set_label(variant_class="smallvars"),
                include_truth_bed=lambda wc: f"-f results_hs/hs-{wc.k}{wc.ds}/{wc.sample_id}/{wc.region_id}/benchmarking/{wc.p_k_c}/happy/R_{wc.reference}_T_{wc.truth_set_name}/very_high_confidence.bed"
                # include_truth_bed=lambda wc: (f"-f {get_truth_set_bed(reference=get_reference_name(), variant_class='smallvars')}" if get_truth_set_bed(reference=get_reference_name(), variant_class='smallvars') else "")
            container: "docker://jmcdani20/hap.py:v0.3.12"
            log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/benchmark_dipcall_pga_gfase_smallvars_using_happy_R_{reference}_T_{truth_set_name}.log"
            benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/benchmark_dipcall_pga_gfase_smallvars_using_happy_R_{reference}_T_{truth_set_name}.benchmark.txt"
            resources:
                mem_mb=100,
                cores=1,
                slurm_partition="short"
            shell:
                """
                exec > {log} 2>&1
                set -euxo pipefail

                echo "PGA_GFASE vs. Truth" >> {log} 2>&1
                pga_gfase_vs_truth_dir=$(dirname {output.pga_gfase_vs_truth_smv_concordance_csv})
                rm -rf "$pga_gfase_vs_truth_dir"
                mkdir -p "$pga_gfase_vs_truth_dir"
                /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} {params.include_truth_bed} \
                    -o "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth \
                    {input.truth_set_path} {input.filtered_dipcall_smvar_pga_gfase}.gz
                """
    
    if config.get("RUN_SHASTA0"):
        rule benchmark_shasta0_hapdup_dipcall_smallvars_using_happy:
            output:
                shasta0_hapdup_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/shasta0_hapdup_vs_truth/shasta0_hapdup_vs_truth.summary.csv"
            input:
                filtered_dipcall_smvar_shasta0_hapdup="results_hs/hs-{k}{ds}/{sample_id}/shasta0/small_variants/dipcall_{reference}/dipcall_shasta0_hapdup.norm_PASS.vcf",
                truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="smallvars"),
                very_high_confidence_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/very_high_confidence.bed",
                reference_path=get_reference_path()
            params:
                reference=get_reference_name(),
                reference_giab_stratification_dir=get_reference_giab_stratification_dir(),
                truth_set_name=get_truth_set_label(variant_class="smallvars"),
                include_truth_bed=lambda wc: f"-f results_hs/hs-{wc.k}{wc.ds}/{wc.sample_id}/{wc.region_id}/benchmarking/{wc.p_k_c}/happy/R_{wc.reference}_T_{wc.truth_set_name}/very_high_confidence.bed"
                # include_truth_bed=lambda wc: (f"-f {get_truth_set_bed(reference=get_reference_name(), variant_class='smallvars')}" if get_truth_set_bed(reference=get_reference_name(), variant_class='smallvars') else "")
            container: "docker://jmcdani20/hap.py:v0.3.12"
            log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/benchmark_dipcall_shasta0_hapdup_smallvars_using_happy_R_{reference}_T_{truth_set_name}.log"
            benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/benchmark_dipcall_shasta0_hapdup_smallvars_using_happy_R_{reference}_T_{truth_set_name}.benchmark.txt"
            resources:
                mem_mb=100,
                cores=1,
                slurm_partition="short"
            shell:
                """
                exec > {log} 2>&1
                set -euxo pipefail

                echo "Shasta0_HAPDUP vs. Truth" >> {log} 2>&1
                shasta0_hapdup_vs_truth_dir=$(dirname {output.shasta0_hapdup_vs_truth_smv_concordance_csv})
                rm -rf "$shasta0_hapdup_vs_truth_dir"
                mkdir -p "$shasta0_hapdup_vs_truth_dir"
                /opt/hap.py/bin/hap.py --engine vcfeval --pass-only -r {input.reference_path} {params.include_truth_bed} \
                    -o "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth \
                    {input.truth_set_path} {input.filtered_dipcall_smvar_shasta0_hapdup}.gz
                """
    
    rule extract_happy_fp_fn_variants:
        output:
            pga_vs_truth_fp_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/pga_vs_truth/pga_vs_truth.FP.vcf.gz",
            hifiasm_vs_truth_fp_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/hifiasm_vs_truth/hifiasm_vs_truth.FP.vcf.gz",
            hifiasm_noEC_vs_truth_fp_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/hifiasm_noEC_vs_truth/hifiasm_noEC_vs_truth.FP.vcf.gz",
        input:
            pga_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/pga_vs_truth/pga_vs_truth.summary.csv",
            hifiasm_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/hifiasm_vs_truth/hifiasm_vs_truth.summary.csv",
            hifiasm_noEC_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/hifiasm_noEC_vs_truth/hifiasm_noEC_vs_truth.summary.csv"
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_label(variant_class="smallvars")
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/extract_happy_fp_fn_variants_R_{reference}_T_{truth_set_name}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/extract_happy_fp_fn_variants_R_{reference}_T_{truth_set_name}.benchmark.txt"
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euxo pipefail

            echo "====================== PGA vs. Truth ======================"
            pga_vs_truth_dir=$(dirname {input.pga_vs_truth_smv_concordance_csv})
            annotated_vcf="$pga_vs_truth_dir"/pga_vs_truth.vcf.gz

            # Extract FP variants from PGA vs. Truth VCF + index
            bcftools view -s QUERY $annotated_vcf | bcftools filter -i 'FORMAT/BD="FP"' -Oz -o "$pga_vs_truth_dir"/pga_vs_truth.FP.vcf.gz
            tabix -p vcf "$pga_vs_truth_dir"/pga_vs_truth.FP.vcf.gz
            # FP SNP + index + TSV
            bcftools filter -i 'FORMAT/BVT="SNP"' "$pga_vs_truth_dir"/pga_vs_truth.FP.vcf.gz -Oz -o "$pga_vs_truth_dir"/pga_vs_truth.FP.SNP.vcf.gz
            tabix -p vcf "$pga_vs_truth_dir"/pga_vs_truth.FP.SNP.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$pga_vs_truth_dir"/pga_vs_truth.FP.SNP.vcf.gz -o "$pga_vs_truth_dir"/pga_vs_truth.FP.SNP.tsv
            # FP INDEL + index + TSV
            bcftools filter -i 'FORMAT/BVT="INDEL"' "$pga_vs_truth_dir"/pga_vs_truth.FP.vcf.gz -Oz -o "$pga_vs_truth_dir"/pga_vs_truth.FP.INDEL.vcf.gz
            tabix -p vcf "$pga_vs_truth_dir"/pga_vs_truth.FP.INDEL.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$pga_vs_truth_dir"/pga_vs_truth.FP.INDEL.vcf.gz -o "$pga_vs_truth_dir"/pga_vs_truth.FP.INDEL.tsv
            # Output FP variants to TSV (all)
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$pga_vs_truth_dir"/pga_vs_truth.FP.vcf.gz -o "$pga_vs_truth_dir"/pga_vs_truth.FP.tsv

            # Extract FN variants from PGA vs. Truth VCF + index
            bcftools view -s TRUTH $annotated_vcf | bcftools filter -i 'FORMAT/BD="FN"' -Oz -o "$pga_vs_truth_dir"/pga_vs_truth.FN.vcf.gz
            tabix -p vcf "$pga_vs_truth_dir"/pga_vs_truth.FN.vcf.gz
            # FN SNP + index + TSV
            bcftools filter -i 'FORMAT/BVT="SNP"' "$pga_vs_truth_dir"/pga_vs_truth.FN.vcf.gz -Oz -o "$pga_vs_truth_dir"/pga_vs_truth.FN.SNP.vcf.gz
            tabix -p vcf "$pga_vs_truth_dir"/pga_vs_truth.FN.SNP.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$pga_vs_truth_dir"/pga_vs_truth.FN.SNP.vcf.gz -o "$pga_vs_truth_dir"/pga_vs_truth.FN.SNP.tsv
            # FN INDEL + index + TSV
            bcftools filter -i 'FORMAT/BVT="INDEL"' "$pga_vs_truth_dir"/pga_vs_truth.FN.vcf.gz -Oz -o "$pga_vs_truth_dir"/pga_vs_truth.FN.INDEL.vcf.gz
            tabix -p vcf "$pga_vs_truth_dir"/pga_vs_truth.FN.INDEL.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$pga_vs_truth_dir"/pga_vs_truth.FN.INDEL.vcf.gz -o "$pga_vs_truth_dir"/pga_vs_truth.FN.INDEL.tsv
            # Output FN variants to TSV (all)
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$pga_vs_truth_dir"/pga_vs_truth.FN.vcf.gz -o "$pga_vs_truth_dir"/pga_vs_truth.FN.tsv
            
            
            echo "====================== Hifiasm vs. Truth ======================"
            hifiasm_vs_truth_dir=$(dirname {input.hifiasm_vs_truth_smv_concordance_csv})
            annotated_vcf="$hifiasm_vs_truth_dir"/hifiasm_vs_truth.vcf.gz

            # Extract FP variants from Hifiasm vs. Truth VCF + index
            bcftools view -s QUERY $annotated_vcf | bcftools filter -i 'FORMAT/BD="FP"' -Oz -o "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FP.vcf.gz
            tabix -p vcf "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FP.vcf.gz
            # FP SNP + index + TSV
            bcftools filter -i 'FORMAT/BVT="SNP"' "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FP.vcf.gz -Oz -o "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FP.SNP.vcf.gz
            tabix -p vcf "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FP.SNP.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FP.SNP.vcf.gz -o "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FP.SNP.tsv
            # FP INDEL + index + TSV
            bcftools filter -i 'FORMAT/BVT="INDEL"' "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FP.vcf.gz -Oz -o "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FP.INDEL.vcf.gz
            tabix -p vcf "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FP.INDEL.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FP.INDEL.vcf.gz -o "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FP.INDEL.tsv
            # Output FP variants to TSV (all)
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FP.vcf.gz -o "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FP.tsv

            # Extract FN variants from Hifiasm vs. Truth VCF + index
            bcftools view -s TRUTH $annotated_vcf | bcftools filter -i 'FORMAT/BD="FN"' -Oz -o "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FN.vcf.gz
            tabix -p vcf "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FN.vcf.gz
            # FN SNP + index + TSV
            bcftools filter -i 'FORMAT/BVT="SNP"' "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FN.vcf.gz -Oz -o "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FN.SNP.vcf.gz
            tabix -p vcf "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FN.SNP.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FN.SNP.vcf.gz -o "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FN.SNP.tsv
            # FN INDEL + index + TSV
            bcftools filter -i 'FORMAT/BVT="INDEL"' "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FN.vcf.gz -Oz -o "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FN.INDEL.vcf.gz
            tabix -p vcf "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FN.INDEL.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FN.INDEL.vcf.gz -o "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FN.INDEL.tsv
            # Output FN variants to TSV (all)
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FN.vcf.gz -o "$hifiasm_vs_truth_dir"/hifiasm_vs_truth.FN.tsv
            

            echo "====================== Hifiasm_noEC vs. Truth ======================"
            hifiasm_noEC_vs_truth_dir=$(dirname {input.hifiasm_noEC_vs_truth_smv_concordance_csv})
            annotated_vcf="$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.vcf.gz

            # Extract FP variants from Hifiasm_noEC vs. Truth VCF + index
            bcftools view -s QUERY $annotated_vcf | bcftools filter -i 'FORMAT/BD="FP"' -Oz -o "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FP.vcf.gz
            tabix -p vcf "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FP.vcf.gz
            # FP SNP + index + TSV
            bcftools filter -i 'FORMAT/BVT="SNP"' "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FP.vcf.gz -Oz -o "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FP.SNP.vcf.gz
            tabix -p vcf "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FP.SNP.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FP.SNP.vcf.gz -o "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FP.SNP.tsv
            # FP INDEL + index + TSV
            bcftools filter -i 'FORMAT/BVT="INDEL"' "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FP.vcf.gz -Oz -o "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FP.INDEL.vcf.gz
            tabix -p vcf "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FP.INDEL.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FP.INDEL.vcf.gz -o "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FP.INDEL.tsv
            # Output FP variants to TSV (all)
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FP.vcf.gz -o "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FP.tsv

            # Extract FN variants from Hifiasm_noEC vs. Truth VCF + index
            bcftools view -s TRUTH $annotated_vcf | bcftools filter -i 'FORMAT/BD="FN"' -Oz -o "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FN.vcf.gz
            tabix -p vcf "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FN.vcf.gz
            # FN SNP + index + TSV
            bcftools filter -i 'FORMAT/BVT="SNP"' "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FN.vcf.gz -Oz -o "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FN.SNP.vcf.gz
            tabix -p vcf "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FN.SNP.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FN.SNP.vcf.gz -o "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FN.SNP.tsv
            # FN INDEL + index + TSV
            bcftools filter -i 'FORMAT/BVT="INDEL"' "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FN.vcf.gz -Oz -o "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FN.INDEL.vcf.gz
            tabix -p vcf "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FN.INDEL.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FN.INDEL.vcf.gz -o "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FN.INDEL.tsv
            # Output FN variants to TSV (all)
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FN.vcf.gz -o "$hifiasm_noEC_vs_truth_dir"/hifiasm_noEC_vs_truth.FN.tsv
            """

    rule extract_happy_fp_fn_variants_hifiasm_hic:
        output:
            hifiasm_hic_vs_truth_fp_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/hifiasm_hic_vs_truth/hifiasm_hic_vs_truth.FP.vcf.gz",
        input:
            hifiasm_hic_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/hifiasm_hic_vs_truth/hifiasm_hic_vs_truth.summary.csv"
        params:
            reference=get_reference_name(),
            truth_set_name=get_truth_set_label(variant_class="smallvars")
        log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/extract_happy_fp_fn_variants_hifiasm_hic_R_{reference}_T_{truth_set_name}.log"
        benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/extract_happy_fp_fn_variants_hifiasm_hic_R_{reference}_T_{truth_set_name}.benchmark.txt"
        resources:
            mem_mb=100,
            cores=1,
            slurm_partition="short"
        shell:
            """
            exec > {log} 2>&1
            set -euxo pipefail

            echo "====================== Hifiasm_HiC vs. Truth ======================"
            hifiasm_hic_vs_truth_dir=$(dirname {input.hifiasm_hic_vs_truth_smv_concordance_csv})
            annotated_vcf="$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.vcf.gz

            # Extract FP variants + index
            bcftools view -s QUERY $annotated_vcf | bcftools filter -i 'FORMAT/BD="FP"' -Oz -o "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FP.vcf.gz
            tabix -p vcf "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FP.vcf.gz
            # FP SNP + index + TSV
            bcftools filter -i 'FORMAT/BVT="SNP"' "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FP.vcf.gz -Oz -o "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FP.SNP.vcf.gz
            tabix -p vcf "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FP.SNP.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FP.SNP.vcf.gz -o "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FP.SNP.tsv
            # FP INDEL + index + TSV
            bcftools filter -i 'FORMAT/BVT="INDEL"' "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FP.vcf.gz -Oz -o "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FP.INDEL.vcf.gz
            tabix -p vcf "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FP.INDEL.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FP.INDEL.vcf.gz -o "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FP.INDEL.tsv
            # Output FP variants to TSV (all)
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FP.vcf.gz -o "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FP.tsv

            # Extract FN variants + index
            bcftools view -s TRUTH $annotated_vcf | bcftools filter -i 'FORMAT/BD="FN"' -Oz -o "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FN.vcf.gz
            tabix -p vcf "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FN.vcf.gz
            # FN SNP + index + TSV
            bcftools filter -i 'FORMAT/BVT="SNP"' "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FN.vcf.gz -Oz -o "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FN.SNP.vcf.gz
            tabix -p vcf "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FN.SNP.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FN.SNP.vcf.gz -o "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FN.SNP.tsv
            # FN INDEL + index + TSV
            bcftools filter -i 'FORMAT/BVT="INDEL"' "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FN.vcf.gz -Oz -o "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FN.INDEL.vcf.gz
            tabix -p vcf "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FN.INDEL.vcf.gz
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FN.INDEL.vcf.gz -o "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FN.INDEL.tsv
            # Output FN variants to TSV (all)
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FN.vcf.gz -o "$hifiasm_hic_vs_truth_dir"/hifiasm_hic_vs_truth.FN.tsv
            """

    if config.get("RUN_GFASE"):
        rule extract_happy_fp_fn_variants_pga_gfase:
            output:
                pga_gfase_vs_truth_fp_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/pga_gfase_vs_truth/pga_gfase_vs_truth.FP.vcf.gz",
            input:
                pga_gfase_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/pga_gfase_vs_truth/pga_gfase_vs_truth.summary.csv"
            params:
                reference=get_reference_name(),
                truth_set_name=get_truth_set_label(variant_class="smallvars")
            log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/extract_happy_fp_fn_variants_pga_gfase_R_{reference}_T_{truth_set_name}.log"
            benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/extract_happy_fp_fn_variants_pga_gfase_R_{reference}_T_{truth_set_name}.benchmark.txt"
            resources:
                mem_mb=100,
                cores=1,
                slurm_partition="short"
            shell:
                """
                exec > {log} 2>&1
                set -euxo pipefail

                echo "====================== PGA_gfase vs. Truth ======================"
                pga_gfase_vs_truth_dir=$(dirname {input.pga_gfase_vs_truth_smv_concordance_csv})
                annotated_vcf="$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.vcf.gz

                # Extract FP variants + index
                bcftools view -s QUERY $annotated_vcf | bcftools filter -i 'FORMAT/BD="FP"' -Oz -o "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FP.vcf.gz
                tabix -p vcf "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FP.vcf.gz
                # FP SNP + index + TSV
                bcftools filter -i 'FORMAT/BVT="SNP"' "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FP.vcf.gz -Oz -o "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FP.SNP.vcf.gz
                tabix -p vcf "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FP.SNP.vcf.gz
                bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FP.SNP.vcf.gz -o "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FP.SNP.tsv
                # FP INDEL + index + TSV
                bcftools filter -i 'FORMAT/BVT="INDEL"' "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FP.vcf.gz -Oz -o "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FP.INDEL.vcf.gz
                tabix -p vcf "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FP.INDEL.vcf.gz
                bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FP.INDEL.vcf.gz -o "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FP.INDEL.tsv
                # Output FP variants to TSV (all)
                bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FP.vcf.gz -o "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FP.tsv

                # Extract FN variants + index
                bcftools view -s TRUTH $annotated_vcf | bcftools filter -i 'FORMAT/BD="FN"' -Oz -o "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FN.vcf.gz
                tabix -p vcf "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FN.vcf.gz
                # FN SNP + index + TSV
                bcftools filter -i 'FORMAT/BVT="SNP"' "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FN.vcf.gz -Oz -o "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FN.SNP.vcf.gz
                tabix -p vcf "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FN.SNP.vcf.gz
                bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FN.SNP.vcf.gz -o "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FN.SNP.tsv
                # FN INDEL + index + TSV
                bcftools filter -i 'FORMAT/BVT="INDEL"' "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FN.vcf.gz -Oz -o "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FN.INDEL.vcf.gz
                tabix -p vcf "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FN.INDEL.vcf.gz
                bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FN.INDEL.vcf.gz -o "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FN.INDEL.tsv
                # Output FN variants to TSV (all)
                bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FN.vcf.gz -o "$pga_gfase_vs_truth_dir"/pga_gfase_vs_truth.FN.tsv
                """

    if config.get("RUN_SHASTA0"):
        rule extract_happy_fp_fn_variants_shasta0_hapdup:
            output:
                shasta0_hapdup_vs_truth_fp_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/shasta0_hapdup_vs_truth/shasta0_hapdup_vs_truth.FP.vcf.gz",
            input:
                shasta0_hapdup_vs_truth_smv_concordance_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/shasta0_hapdup_vs_truth/shasta0_hapdup_vs_truth.summary.csv"
            params:
                reference=get_reference_name(),
                truth_set_name=get_truth_set_label(variant_class="smallvars")
            log: "logs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/extract_happy_fp_fn_variants_shasta0_hapdup_R_{reference}_T_{truth_set_name}.log"
            benchmark: "benchmarks/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/extract_happy_fp_fn_variants_shasta0_hapdup_R_{reference}_T_{truth_set_name}.benchmark.txt"
            resources:
                mem_mb=100,
                cores=1,
                slurm_partition="short"
            shell:
                """
                exec > {log} 2>&1
                set -euxo pipefail

                echo "====================== Shasta0_HAPDUP vs. Truth ======================"
                shasta0_hapdup_vs_truth_dir=$(dirname {input.shasta0_hapdup_vs_truth_smv_concordance_csv})
                annotated_vcf="$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.vcf.gz

                # Extract FP variants + index
                bcftools view -s QUERY $annotated_vcf | bcftools filter -i 'FORMAT/BD="FP"' -Oz -o "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FP.vcf.gz
                tabix -p vcf "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FP.vcf.gz
                # FP SNP + index + TSV
                bcftools filter -i 'FORMAT/BVT="SNP"' "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FP.vcf.gz -Oz -o "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FP.SNP.vcf.gz
                tabix -p vcf "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FP.SNP.vcf.gz
                bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FP.SNP.vcf.gz -o "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FP.SNP.tsv
                # FP INDEL + index + TSV
                bcftools filter -i 'FORMAT/BVT="INDEL"' "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FP.vcf.gz -Oz -o "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FP.INDEL.vcf.gz
                tabix -p vcf "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FP.INDEL.vcf.gz
                bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FP.INDEL.vcf.gz -o "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FP.INDEL.tsv
                # Output FP variants to TSV (all)
                bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FP.vcf.gz -o "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FP.tsv

                # Extract FN variants + index
                bcftools view -s TRUTH $annotated_vcf | bcftools filter -i 'FORMAT/BD="FN"' -Oz -o "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FN.vcf.gz
                tabix -p vcf "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FN.vcf.gz
                # FN SNP + index + TSV
                bcftools filter -i 'FORMAT/BVT="SNP"' "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FN.vcf.gz -Oz -o "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FN.SNP.vcf.gz
                tabix -p vcf "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FN.SNP.vcf.gz
                bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FN.SNP.vcf.gz -o "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FN.SNP.tsv
                # FN INDEL + index + TSV
                bcftools filter -i 'FORMAT/BVT="INDEL"' "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FN.vcf.gz -Oz -o "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FN.INDEL.vcf.gz
                tabix -p vcf "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FN.INDEL.vcf.gz
                bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FN.INDEL.vcf.gz -o "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FN.INDEL.tsv
                # Output FN variants to TSV (all)
                bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/BS\t[%GT\t]\t[%QQ\t]\t[%BD\t]\t[%BK\t]\t[%BI\t]\t[%BVT\t]\t[%BLT\t]\n' -H "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FN.vcf.gz -o "$shasta0_hapdup_vs_truth_dir"/shasta0_hapdup_vs_truth.FN.tsv
                """
