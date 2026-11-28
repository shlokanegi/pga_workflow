# ---------------------------------------------------------------------------------------
# Per-chromosome SV benchmarking for the combine-per-chromosome shasta2 assemblies.
#
# For each chromosome we benchmark FOUR methods against the (whole-genome) SV truth set,
# restricted to that chromosome via a per-chromosome includebed:
#   - shasta2_external : the PGA per-chrom assembly (combine-per-chrom, external anchors)
#   - shasta2_default  : the shasta2-default per-chrom assembly
#   - hifiasm          : the existing WHOLE-GENOME hifiasm hapdiff SV calls (re-benched per chr)
#   - sniffles         : the existing WHOLE-GENOME sniffles SV calls          (re-benched per chr)
#
# The two shasta2 assemblies are a single mixed-haplotype FASTA per chromosome, so we first
# split each into hap1/hap2 (split_shasta2_haps_by_paf.py, using the assembly->HG002 diploid
# alignment PAF), run hapdiff to get an SV VCF, filter to PASS, then truvari bench+refine with
# the per-chromosome includebed. hifiasm/sniffles are already whole-genome VCFs, so "per-chrom"
# for them is just truvari with the per-chromosome includebed against their existing PASS VCFs.
#
# Gated (in Snakefile) by RUN_PERCHROM_SV_BENCHMARKING + COMBINE_ANCHORS_PER_CHROMOSOME +
# RUN_HAPDIFF (hapdiff + truth-set infra). The sniffles method additionally needs RUN_SNIFFLES.
# ---------------------------------------------------------------------------------------

import re as _re

# --- naming: same suffixes as the per-chrom assembly module (self-contained) ------------
_PC_ANCHOR_LENGTH       = get_anchor_length_from_vg_anchors_conf(anchors_conf=config["VG_ANCHORS"]["conf"])
_PC_MIN_ANCHOR_COVERAGE = config["RUN_SHASTA2_PER_CHUNK"]["min_anchor_coverage"]
_PC_PSUF                = shasta2_external_suffix(config)
PC_EXT                  = f"shasta2_external_a{_PC_ANCHOR_LENGTH}_mac{_PC_MIN_ANCHOR_COVERAGE}{_PC_PSUF}"
PC_DEXT                 = shasta2_default_dir(config)   # assembly dir; method label stays "shasta2_default"
# Params-only tag (PC_EXT without the "shasta2_external_" prefix) used to make the comparison
# PLOT filenames params-specific, so each mac/edge/extra_args set keeps its own plot.
PC_EXT_TAG              = f"a{_PC_ANCHOR_LENGTH}_mac{_PC_MIN_ANCHOR_COVERAGE}{_PC_PSUF}"

# --- reference / truth / benchmarking constants -----------------------------------------
_PC_REF_NAME    = get_reference_name()
_PC_TRF_BED     = get_reference_trf_bed_for_hapdiff(_PC_REF_NAME)
_PC_TRUTH_VCF   = get_truth_set_path(reference=_PC_REF_NAME, variant_class="sv")
_PC_TRUTH_BED   = get_truth_set_bed(reference=_PC_REF_NAME, variant_class="sv")
_PC_REF_FASTA   = get_reference_path()
_PC_REF_FAI     = config[_PC_REF_NAME].get("CHROM_SIZES", f"{_PC_REF_FASTA}.fai")
_PC_ASM_PRESET  = config["MINIMAP"]["asmPreset"]
_PC_REGION_SUFFIX = globals().get("BENCHMARK_REGION_SUFFIX", "")
_PC_BED_SUFFIX    = globals().get("BED_SUFFIX", "")

# which methods to benchmark: the two shasta2 flavors always; the baselines only if the config
# that BUILDS their whole-genome VCF is on -- otherwise there is no rule to produce the baseline
# (e.g. with TRF_BED set, the required hifiasm PASS VCF is hapdiff_<ref>_trf/..., which only
# get_hapdiff_vcf_stats_with_hifiasm_assembly can make, and that is gated by RUN_HIFIASM). Gating
# here keeps a missing baseline from turning into a hard MissingInputException.
# The EXTERNAL method's identifier IS its params-encoded assembly-dir name (PC_EXT), so its
# benchmark output lands in a params-specific dir ("<PC_EXT>_vs_truth") -- change mac / edge /
# other extra_args and you get a NEW dir instead of overwriting the previous param set. The
# default + baselines don't depend on those params, so they keep plain identifiers and their
# benchmark dirs stay shared across param sets (no redundant re-run).
PC_EXT_METHOD = PC_EXT
PC_METHODS = [PC_EXT_METHOD, "shasta2_default"]
if config.get("RUN_HIFIASM"):
    PC_METHODS.append("hifiasm")
if config.get("RUN_SNIFFLES"):
    PC_METHODS.append("sniffles")
if config.get("RUN_SHASTA0"):                     # shasta0 + hapdup whole-genome baseline
    PC_METHODS.append("shasta0_hapdup")

# method identifier -> the combined/{chromosome}/<flavor>/ assembly dir it reads its comp VCF from
PC_METHOD_TO_FLAVOR = {PC_EXT_METHOD: PC_EXT, "shasta2_default": PC_DEXT}

# Display labels for the per-chromosome comparison plot (space-free -> no shell quoting needed;
# must match the keys in plot_perchrom_sv_comparison.py's LABEL_COLOR_MAP).
PC_METHOD_LABEL = {
    PC_EXT_METHOD:      "Shasta2_external",
    "shasta2_default":  "Shasta2_default",
    "hifiasm":          "Hifiasm",
    "sniffles":         "Sniffles",
    "shasta0_hapdup":   "Shasta0_HapDup",
}

# Method PAIRS whose FN/FP sets we contrast (A vs B). Key "<A>__vs__<B>" -> (A, B). External uses
# PC_EXT so its diff dirs are params-specific too. Kept only if both methods are benchmarked.
PC_DIFF_PAIRS = {
    f"shasta2_default__vs__{PC_EXT_METHOD}": ("shasta2_default", PC_EXT_METHOD),
    f"{PC_EXT_METHOD}__vs__hifiasm":         (PC_EXT_METHOD, "hifiasm"),
    "shasta2_default__vs__hifiasm":          ("shasta2_default", "hifiasm"),
}
PC_DIFF_PAIRS = {k: v for k, v in PC_DIFF_PAIRS.items()
                 if v[0] in PC_METHODS and v[1] in PC_METHODS}

# Note on R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}: these tail wildcards have
# no delimiter, so Snakemake may split e.g. "GIAB_v5q_SVS_bed" as truth_set_name="GIAB_v5q_SVS_be"
# / region_suffix="d". That mis-split is cosmetic -- the path reconstructs identically and the
# rules only use reference/trf_wc/chromosome semantically -- so it is left as-is (constraining
# region_suffix to the empty string breaks rule matching entirely).
wildcard_constraints:
    chromosome=r"chr[0-9XYM]+",
    method="|".join(_re.escape(m) for m in dict.fromkeys([PC_EXT_METHOD, "shasta2_default", PC_DEXT, "hifiasm", "sniffles", "shasta0_hapdup"])),
    flavor=f"{_re.escape(PC_EXT)}|{_re.escape(PC_DEXT)}",
    trf_wc=r"_trf|",
    bed_suffix=r"_bed|",
    pair=("|".join(_re.escape(k) for k in PC_DIFF_PAIRS.keys()) if PC_DIFF_PAIRS else r"__none__")


# =======================================================================================
# A. shasta2 flavors: split into hap1/hap2 -> hapdiff -> PASS.vcf  (keyed by {flavor})
# =======================================================================================

# --- A1. split the mixed per-chrom assembly into hap1/hap2 --------------------------------
# Two flavors, two methods:
#   * EXTERNAL (PGA) -- reference-free: group contigs that assemble the two alleles of the same
#     graph snarls ("siblings"). Uses the assembly's anchor->snarl mapping, which only the
#     external assembly has (AnchorsFromJson.csv + the per-chunk extended sizes TSVs). This
#     GUARANTEES two contigs of one locus land in different haps (2-colouring), fixing the
#     mapq method's failure on segdups/low-divergence het regions.
#   * DEFAULT -- the default shasta2 assembly builds its own internal anchors with no snarl
#     mapping, so the snarl method cannot apply; it keeps the reference-alignment mapq method.

# per-chunk extended sizes TSVs (Anchor_path -> snarl_id) for this chromosome's chunks
def _pc_chunk_sizes_tsvs(wc):
    checkpoints.run_chunk_point_finding.get(sample_id=wc.sample_id, k=wc.k, ds=wc.ds)
    chunks = chunks_per_chromosome_for(wc.sample_id, wc.k, wc.ds).get(wc.chromosome, [])
    return [f"results_hs/hs-{wc.k}{wc.ds}/{wc.sample_id}/{wc.region_id}/{c}/anchors/"
            f"subgraph.anchors.json.subgraph.sizes.extended.tsv" for c in chunks]


rule split_haps_external_per_chromosome:
    wildcard_constraints:
        flavor=_re.escape(PC_EXT)
    output:
        hap1="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/haps/hap1.fasta",
        hap2="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/haps/hap2.fasta",
        assignments="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/haps/hap_assignments.tsv"
    input:
        script="workflow/scripts/split_shasta2_haps_by_snarls.py",
        common="workflow/scripts/hap_split_paf_common.py",
        assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/ShastaRun/Assembly-Final.fasta",
        assembly_details="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/ShastaRun/AssemblyDetails-Final.csv",
        anchors_from_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/AnchorsFromJson.csv",
        chunk_sizes=_pc_chunk_sizes_tsvs,
        paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{{flavor}}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{_PC_ASM_PRESET}.paf"
    params:
        min_shared=config.get("PERCHROM_HAP_MIN_SHARED_SNARLS", 3),
        mutual_best=config.get("PERCHROM_HAP_MUTUAL_BEST_MIN_SHARED", 1),
        min_matches=config.get("PERCHROM_PAF_MIN_MATCHES", 1000),
        min_overlap_frac=config.get("PERCHROM_PAF_MIN_OVERLAP_FRAC", 0.5),
        secondary_min_frac=config.get("PERCHROM_PAF_SECONDARY_MIN_FRAC", 0.5),
        mapq_diff=config.get("PERCHROM_PAF_MAPQ_DIFF", 10)
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/{flavor}/split_haps.log"
    resources:
        mem_mb=16000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        if [ ! -s {input.assembly} ]; then
            echo "Empty per-chrom assembly; writing empty hap FASTAs." > {log}
            : > {output.hap1}; : > {output.hap2}
            printf 'contig\tlength\tn_snarl_keys\tn_read_keys\tbest_partner\tbest_shared\tcomponent_id\tcomponent_size\tmat_matches\tpat_matches\tmat_mapq\tpat_mapq\tassignment\treason\n' > {output.assignments}
        else
            python3 {input.script} \
                --assembly {input.assembly} \
                --assembly-details {input.assembly_details} \
                --anchors-from-json {input.anchors_from_json} \
                --chunk-sizes-tsvs {input.chunk_sizes} \
                --chromosome {wildcards.chromosome} \
                --min-shared {params.min_shared} \
                --mutual-best-min-shared {params.mutual_best} \
                --paf {input.paf} \
                --min-matches {params.min_matches} \
                --min-overlap-frac {params.min_overlap_frac} \
                --secondary-min-frac {params.secondary_min_frac} \
                --mapq-diff {params.mapq_diff} \
                --out-dir "$(dirname {output.hap1})" > {log} 2>&1
        fi
        """


rule split_haps_default_per_chromosome:
    wildcard_constraints:
        flavor=_re.escape(PC_DEXT)
    output:
        hap1="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/haps/hap1.fasta",
        hap2="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/haps/hap2.fasta",
        assignments="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/haps/hap_assignments.tsv"
    input:
        script="workflow/scripts/split_shasta2_default_haps_by_paf.py",
        common="workflow/scripts/hap_split_paf_common.py",
        assembly="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/ShastaRun/Assembly-Final.fasta",
        paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{{flavor}}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{_PC_ASM_PRESET}.paf"
    params:
        min_matches=config.get("PERCHROM_PAF_MIN_MATCHES", 1000),
        min_overlap_frac=config.get("PERCHROM_PAF_MIN_OVERLAP_FRAC", 0.5),
        secondary_min_frac=config.get("PERCHROM_PAF_SECONDARY_MIN_FRAC", 0.5),
        mapq_diff=config.get("PERCHROM_PAF_MAPQ_DIFF", 10)
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/{flavor}/split_haps.log"
    resources:
        mem_mb=8000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        if [ ! -s {input.assembly} ]; then
            echo "Empty per-chrom assembly; writing empty hap FASTAs." > {log}
            : > {output.hap1}; : > {output.hap2}
            printf 'contig\tlength\tmat_matches\tpat_matches\tmat_mapq\tpat_mapq\tcomponent_id\tcomponent_size\tassignment\treason\n' > {output.assignments}
        else
            python3 {input.script} \
                --assembly {input.assembly} --paf {input.paf} \
                --chromosome {wildcards.chromosome} \
                --min-matches {params.min_matches} \
                --min-overlap-frac {params.min_overlap_frac} \
                --secondary-min-frac {params.secondary_min_frac} \
                --mapq-diff {params.mapq_diff} \
                --out-dir "$(dirname {output.hap1})" > {log} 2>&1
        fi
        """


# --- A2. hapdiff on the two per-chrom haplotypes ---------------------------------------
rule run_hapdiff_per_chromosome:
    output:
        hapdiff_phased_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_phased.vcf.gz"
    input:
        reference_path=get_reference_path(),
        hap1="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/haps/hap1.fasta",
        hap2="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/haps/hap2.fasta"
    params:
        trf_string=lambda wc: (f"--tandem-repeats {get_reference_trf_bed_for_hapdiff(wc.reference)}" if get_reference_trf_bed_for_hapdiff(wc.reference) else ""),
        hapdiff_output_dir="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/structural_variants/hapdiff_{reference}{trf_wc}"
    threads: 32
    container: "docker://mkolmogo/hapdiff:0.9"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/{flavor}/hapdiff_{reference}{trf_wc}.log"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/{flavor}/hapdiff_{reference}{trf_wc}.benchmark.txt"
    resources:
        mem_mb=32000,
        cores=32,
        slurm_partition="medium"
    shell:
        r"""
        if [ ! -s {input.hap1} ] || [ ! -s {input.hap2} ]; then
            echo "Empty haplotype FASTA(s); writing header-only hapdiff VCFs." > {log}
            for v in {params.hapdiff_output_dir}/hapdiff_phased.vcf.gz {params.hapdiff_output_dir}/hapdiff_unphased.vcf.gz; do
                mkdir -p "$(dirname "$v")"
                printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n' | bgzip > "$v"
                tabix -p vcf "$v"
            done
        else
            hapdiff.py --reference {input.reference_path} {params.trf_string} \
                --pat {input.hap1} --mat {input.hap2} \
                --out-dir {params.hapdiff_output_dir} -t {threads} > {log} 2>&1
        fi
        """


# --- A3. filter hapdiff VCF to PASS + SV stats (mirrors get_hapdiff_vcf_stats) ----------
rule get_hapdiff_vcf_stats_per_chromosome:
    output:
        vcf_stats="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_PGA_all_svs.tsv",
        filtered_pga_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_PGA_PASS.vcf"
    input:
        reference_path=get_reference_path(),
        sv_vcf_stats_script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/vcf_stats/sv_vcf_stats.py",
        hapdiff_phased_vcf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_phased.vcf.gz"
    params:
        censat_bed=f"--censat-bed {config[get_reference_name()]['CENSAT_BED']}" if get_reference_name() == "CHM13" else "",
        censat_flank=f"--censat-flank {int(config.get('CENSAT_FLANK', 0))}" if int(config.get('CENSAT_FLANK', 0)) > 0 else "",
        skip_chrs=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if len(SKIP_CHROMOSOMES) > 0 else "",
        min_sv_len="--min-sv-len 0",
        disable_genotype_filter="--disable-genotype-filter",
        out_prefix="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/{flavor}/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_PGA"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/{flavor}/hapdiff_{reference}{trf_wc}_get_vcf_stats.log"
    resources:
        mem_mb=2000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        hapdiff_out_dir=$(dirname {input.hapdiff_phased_vcf})
        hapdiff_unphased_vcf="$hapdiff_out_dir/hapdiff_unphased.vcf.gz"

        {input.sv_vcf_stats_script} "$hapdiff_unphased_vcf" --out-prefix {params.out_prefix} \
            {params.censat_bed} {params.censat_flank} {params.skip_chrs} \
            {params.min_sv_len} {params.disable_genotype_filter} > {log} 2>&1

        bgzip -f -c {output.filtered_pga_vcf} > {output.filtered_pga_vcf}.gz
        tabix -f -p vcf {output.filtered_pga_vcf}.gz
        """


# =======================================================================================
# B. per-chromosome includebed: restrict truth evaluation to ONE chromosome
# =======================================================================================
rule make_per_chrom_sv_includebed:
    output:
        bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/{chromosome}/includebed/sv_includebed.bed"
    input:
        # truth confidence BED if configured, else the reference .fai (whole-chromosome fallback)
        src=(_PC_TRUTH_BED if _PC_TRUTH_BED else _PC_REF_FAI)
    params:
        has_truth_bed=bool(_PC_TRUTH_BED)
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking_per_chrom/{chromosome}/make_includebed.log"
    resources:
        mem_mb=1000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        exec > {log} 2>&1
        set -euo pipefail
        mkdir -p "$(dirname {output.bed})"
        if [ "{params.has_truth_bed}" = "True" ]; then
            # keep only this chromosome's truth-confident intervals
            awk -F'\t' -v c="{wildcards.chromosome}" '$1==c' {input.src} \
                | sort -k1,1 -k2,2n | bedtools merge -i - > {output.bed}
        else
            # no truth BED: use the whole chromosome from the .fai (col1=name, col2=length)
            awk -F'\t' -v c="{wildcards.chromosome}" '$1==c {{print $1"\t0\t"$2}}' {input.src} > {output.bed}
        fi
        echo "per-chrom includebed rows: $(wc -l < {output.bed})"
        """


# =======================================================================================
# C. truvari bench + refine per method, restricted to the chromosome  (keyed by {method})
# =======================================================================================
def perchrom_comp_pass_vcf(wc):
    """Return the PASS VCF (uncompressed path; shell appends .gz) for a method+chromosome.

    The shasta2 flavors' per-chrom comp VCFs are ds-dependent (they come from the PGA per-chrom
    assemblies, which depend on diploid_sampling). The three whole-genome baselines (hifiasm,
    sniffles, shasta0+hapdup) are ds-INDEPENDENT competitor methods built once under hs-{k} (no
    ds) -- referencing them via the ds-suffixed tree would ask for a path no rule can produce
    (hifiasm) or wastefully rebuild them under hs-{k}ds (sniffles/shasta0). So baselines use a
    ds-independent base."""
    base = f"results_hs/hs-{wc.k}{wc.ds}/{wc.sample_id}"
    base_wg = f"results_hs/hs-{wc.k}/{wc.sample_id}"     # ds-independent (shared whole-genome baselines)
    if wc.method in PC_METHOD_TO_FLAVOR:
        flavor = PC_METHOD_TO_FLAVOR[wc.method]
        return (f"{base}/{wc.region_id}/combined/{wc.chromosome}/{flavor}/structural_variants/"
                f"hapdiff_{wc.reference}{wc.trf_wc}/hapdiff_PGA_PASS.vcf")
    if wc.method == "hifiasm":
        return f"{base_wg}/hifiasm_SVs/hapdiff_{wc.reference}{wc.trf_wc}/hapdiff_hifiasm_PASS.vcf"
    if wc.method == "sniffles":
        return f"{base_wg}/SV_callers/sniffles/sniffles_{wc.reference}{wc.trf_wc}/sniffles_PASS.vcf"
    if wc.method == "shasta0_hapdup":
        return f"{base_wg}/shasta0/structural_variants/hapdiff_{wc.reference}{wc.trf_wc}/hapdiff_PGA_PASS.vcf"
    raise ValueError(f"unknown method {wc.method}")


rule benchmark_sv_per_chromosome:
    output:
        summary_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/{method}_vs_truth/summary.json",
        refined_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/{method}_vs_truth/refine.variant_summary.json"
    input:
        truth_set_path=get_truth_set_path(reference=get_reference_name(), variant_class="sv"),
        reference_path=get_reference_path(),
        comp_vcf=perchrom_comp_pass_vcf,
        includebed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/{chromosome}/includebed/sv_includebed.bed"
    params:
        bench_extraArgs=config["TRUVARI_PARAMS"]["BENCH"],
        refine_extraArgs=config["TRUVARI_PARAMS"]["REFINE"]
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/{method}_vs_truth_R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}.log"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/{method}_vs_truth_R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}.benchmark.txt"
    threads: 4
    resources:
        mem_mb=4000,
        cores=4,
        slurm_partition="short"
    shell:
        r"""
        exec > {log} 2>&1
        set -euo pipefail

        out_dir=$(dirname {output.summary_json})
        rm -rf "$out_dir"

        if [ ! -s {input.comp_vcf}.gz ] || [ ! -s {input.includebed} ]; then
            echo "Empty comp VCF or empty per-chrom includebed; writing stub summaries."
            mkdir -p "$out_dir"
            echo '{{"TP-base":0,"TP-comp":0,"FP":0,"FN":0,"precision":0,"recall":0,"f1":0}}' > {output.summary_json}
            echo '{{"TP-base":0,"TP-comp":0,"FP":0,"FN":0,"precision":0,"recall":0,"f1":0}}' > {output.refined_json}
        else
            truvari bench -b {input.truth_set_path} -c {input.comp_vcf}.gz -f {input.reference_path} \
                --includebed {input.includebed} -o "$out_dir" --passonly {params.bench_extraArgs}
            truvari refine "$out_dir" {params.refine_extraArgs} --threads {threads}
        fi
        """


# =======================================================================================
# D. aggregate all per-chromosome / per-method summaries into one TSV
# =======================================================================================
def _perchrom_summary_jsons(wc):
    checkpoints.run_chunk_point_finding.get(sample_id=wc.sample_id, k=wc.k, ds=wc.ds)
    chroms = list(chunks_per_chromosome_for(wc.sample_id, wc.k, wc.ds).keys())
    trf_wc = "_trf" if _PC_TRF_BED else ""
    truth_label = get_truth_set_label(variant_class="sv")
    return [
        (f"results_hs/hs-{wc.k}{wc.ds}/{wc.sample_id}/{wc.region_id}/benchmarking_per_chrom/{chrom}/"
         f"truvari{trf_wc}/R_{_PC_REF_NAME}_T_{truth_label}{_PC_REGION_SUFFIX}{_PC_BED_SUFFIX}/"
         f"{method}_vs_truth/summary.json")
        for chrom in chroms for method in PC_METHODS
    ]


rule aggregate_per_chrom_sv_benchmark:
    output:
        tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/per_chrom_sv_summary.tsv"
    input:
        script="workflow/scripts/aggregate_truvari_perchrom.py",
        summaries=_perchrom_summary_jsons
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking_per_chrom/aggregate_per_chrom_sv_benchmark.log"
    resources:
        mem_mb=2000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        python3 {input.script} --out {output.tsv} {input.summaries} > {log} 2>&1
        """


# --- E. per-CHROMOSOME bar plot (F1 / Recall / Precision / GT accuracy) inside the chrom dir --
# One figure per chromosome comparing the methods, same "bench & refine" layout as the
# whole-genome comparison. Recall/Precision/F1/TP come from each method's truvari REFINE json;
# GT accuracy from its bench SUMMARY json.
def _perchrom_plot_base(wc):
    return (f"results_hs/hs-{wc.k}{wc.ds}/{wc.sample_id}/{wc.region_id}/benchmarking_per_chrom/"
            f"{wc.chromosome}/truvari{wc.trf_wc}/"
            f"R_{wc.reference}_T_{wc.truth_set_name}{wc.region_suffix}{wc.bed_suffix}")


def _perchrom_plot_jsons(wc):
    base = _perchrom_plot_base(wc)
    files = []
    for m in PC_METHODS:
        files.append(f"{base}/{m}_vs_truth/summary.json")
        files.append(f"{base}/{m}_vs_truth/refine.variant_summary.json")
    return files


def _perchrom_plot_inputs_arg(wc):
    base = _perchrom_plot_base(wc)
    # each entry: refine.json,summary.json,Label  (labels are space-free -> no quoting)
    parts = [f"{base}/{m}_vs_truth/refine.variant_summary.json,"
             f"{base}/{m}_vs_truth/summary.json,{PC_METHOD_LABEL[m]}" for m in PC_METHODS]
    return "--inputs " + " ".join(parts)


rule plot_sv_bench_refine_per_chromosome:
    output:
        png=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/benchmarking_per_chrom/{{chromosome}}/truvari{{trf_wc}}/R_{{reference}}_T_{{truth_set_name}}{{region_suffix}}{{bed_suffix}}/bench_with_refine_results_{PC_EXT_TAG}.png"
    input:
        script="workflow/scripts/vcf_stats/plot_perchrom_sv_comparison.py",
        jsons=_perchrom_plot_jsons
    params:
        inputs_arg=_perchrom_plot_inputs_arg
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/plot_bench_refine_R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}.log"
    resources:
        mem_mb=4000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        python3 {input.script} {params.inputs_arg} --output {output.png} \
            --title "Per-chromosome SV concordance (bench & refine): {wildcards.sample_id} {wildcards.chromosome}" > {log} 2>&1
        """


# =======================================================================================
# E2. per-chromosome FN/FP set diffs between a pair of methods (bcftools isec).
#     For each pair A vs B: partition the truth FNs into {both, A-only, B-only} and the comp
#     FPs into {both, A-only, B-only}. FN sets are truth subsets -> exact match is correct; FP
#     sets are each assembly's own calls -> exact CHROM/POS/REF/ALT match (meaningful for the
#     two shasta2 flavors from the same reads, looser vs hifiasm).
# =======================================================================================
def _diff_pair_bench_deps(wc):
    """Depend on both methods' refine json (guarantees each truvari run finished, so the
    sibling fn.vcf.gz / fp.vcf.gz exist)."""
    a, b = PC_DIFF_PAIRS[wc.pair]
    base = _perchrom_plot_base(wc)
    return [f"{base}/{a}_vs_truth/refine.variant_summary.json",
            f"{base}/{b}_vs_truth/refine.variant_summary.json"]


rule diff_fn_fp_per_chromosome:
    output:
        summary="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/diffs/{pair}/diff_summary.tsv",
        fn_both="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/diffs/{pair}/fn.both.vcf.gz",
        fn_a="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/diffs/{pair}/fn.first_only.vcf.gz",
        fn_b="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/diffs/{pair}/fn.second_only.vcf.gz",
        fp_both="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/diffs/{pair}/fp.both.vcf.gz",
        fp_a="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/diffs/{pair}/fp.first_only.vcf.gz",
        fp_b="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/diffs/{pair}/fp.second_only.vcf.gz"
    input:
        bench_deps=_diff_pair_bench_deps
    params:
        first=lambda wc: PC_DIFF_PAIRS[wc.pair][0],
        second=lambda wc: PC_DIFF_PAIRS[wc.pair][1],
        a_fn=lambda wc: f"{_perchrom_plot_base(wc)}/{PC_DIFF_PAIRS[wc.pair][0]}_vs_truth/fn.vcf.gz",
        a_fp=lambda wc: f"{_perchrom_plot_base(wc)}/{PC_DIFF_PAIRS[wc.pair][0]}_vs_truth/fp.vcf.gz",
        b_fn=lambda wc: f"{_perchrom_plot_base(wc)}/{PC_DIFF_PAIRS[wc.pair][1]}_vs_truth/fn.vcf.gz",
        b_fp=lambda wc: f"{_perchrom_plot_base(wc)}/{PC_DIFF_PAIRS[wc.pair][1]}_vs_truth/fp.vcf.gz"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/diff_fn_fp_{pair}_R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}.log"
    resources:
        mem_mb=4000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        exec > {log} 2>&1
        set -euo pipefail

        outdir=$(dirname {output.summary})
        mkdir -p "$outdir"
        tmp="$outdir/.isec_tmp"

        empty_vcf () {{   # $1 = output.vcf.gz
            printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' | bgzip > "$1"
            tabix -f -p vcf "$1"
        }}

        # isec A B -> both(A-repr) / A-only / B-only ; $1=A $2=B $3=both $4=Aonly $5=Bonly
        run_isec () {{
            rm -rf "$tmp"; mkdir -p "$tmp"
            if [ ! -s "$1" ] || [ ! -s "$2" ]; then
                echo "one side missing/empty ($1 | $2); emitting empty diff VCFs"
                empty_vcf "$3"; empty_vcf "$4"; empty_vcf "$5"; return 0
            fi
            [ -s "$1.tbi" ] || tabix -f -p vcf "$1"
            [ -s "$2.tbi" ] || tabix -f -p vcf "$2"
            bcftools isec "$1" "$2" -p "$tmp" -Oz
            cp "$tmp/0002.vcf.gz" "$3"   # shared (A representation)
            cp "$tmp/0000.vcf.gz" "$4"   # private to A
            cp "$tmp/0001.vcf.gz" "$5"   # private to B
            for o in "$3" "$4" "$5"; do tabix -f -p vcf "$o"; done
        }}

        run_isec "{params.a_fn}" "{params.b_fn}" "{output.fn_both}" "{output.fn_a}" "{output.fn_b}"
        run_isec "{params.a_fp}" "{params.b_fp}" "{output.fp_both}" "{output.fp_a}" "{output.fp_b}"
        rm -rf "$tmp"

        n () {{ bcftools view -H "$1" 2>/dev/null | wc -l; }}
        {{
            printf 'category\tcount\tfirst_method\tsecond_method\n'
            printf 'fn_both\t%s\t%s\t%s\n'        "$(n {output.fn_both})" "{params.first}" "{params.second}"
            printf 'fn_%s_only\t%s\t%s\t%s\n'     "{params.first}"  "$(n {output.fn_a})" "{params.first}" "{params.second}"
            printf 'fn_%s_only\t%s\t%s\t%s\n'     "{params.second}" "$(n {output.fn_b})" "{params.first}" "{params.second}"
            printf 'fp_both\t%s\t%s\t%s\n'        "$(n {output.fp_both})" "{params.first}" "{params.second}"
            printf 'fp_%s_only\t%s\t%s\t%s\n'     "{params.first}"  "$(n {output.fp_a})" "{params.first}" "{params.second}"
            printf 'fp_%s_only\t%s\t%s\t%s\n'     "{params.second}" "$(n {output.fp_b})" "{params.first}" "{params.second}"
        }} > {output.summary}
        """


# =======================================================================================
# F. COMBINED-across-chromosomes result (no truvari rerun): sum raw TP/FP/FN per method over
#    the selected chromosomes, recompute precision/recall/F1, TP-weighted GT concordance.
# =======================================================================================
def _all_perchrom_bench_jsons(wc):
    """Every selected chromosome's per-method truvari refine + summary jsons (the raw numbers)."""
    checkpoints.run_chunk_point_finding.get(sample_id=wc.sample_id, k=wc.k, ds=wc.ds)
    chroms = list(chunks_per_chromosome_for(wc.sample_id, wc.k, wc.ds).keys())
    trf_wc = "_trf" if _PC_TRF_BED else ""
    truth_label = get_truth_set_label(variant_class="sv")
    files = []
    for chrom in chroms:
        base = (f"results_hs/hs-{wc.k}{wc.ds}/{wc.sample_id}/{wc.region_id}/benchmarking_per_chrom/"
                f"{chrom}/truvari{trf_wc}/R_{_PC_REF_NAME}_T_{truth_label}{_PC_REGION_SUFFIX}{_PC_BED_SUFFIX}")
        for m in PC_METHODS:
            files.append(f"{base}/{m}_vs_truth/refine.variant_summary.json")
            files.append(f"{base}/{m}_vs_truth/summary.json")
    return files


rule combine_perchrom_sv_benchmark:
    output:
        tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/combined_chroms/combined_sv_summary.tsv",
        refines=expand("results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/benchmarking_per_chrom/combined_chroms/{method}_vs_truth/refine.variant_summary.json", method=PC_METHODS),
        summaries=expand("results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/benchmarking_per_chrom/combined_chroms/{method}_vs_truth/summary.json", method=PC_METHODS)
    input:
        script="workflow/scripts/combine_perchrom_sv_benchmark.py",
        jsons=_all_perchrom_bench_jsons
    params:
        out_dir="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/combined_chroms",
        methods=" ".join(PC_METHODS)
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking_per_chrom/combine_perchrom_sv_benchmark.log"
    resources:
        mem_mb=2000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        python3 {input.script} --inputs {input.jsons} --methods {params.methods} \
            --out-dir {params.out_dir} --out-tsv {output.tsv} > {log} 2>&1
        """


def _combined_plot_inputs_arg(wc):
    base = (f"results_hs/hs-{wc.k}{wc.ds}/{wc.sample_id}/{wc.region_id}/"
            f"benchmarking_per_chrom/combined_chroms")
    parts = [f"{base}/{m}_vs_truth/refine.variant_summary.json,"
             f"{base}/{m}_vs_truth/summary.json,{PC_METHOD_LABEL[m]}" for m in PC_METHODS]
    return "--inputs " + " ".join(parts)


rule plot_combined_sv_benchmark:
    output:
        png=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/benchmarking_per_chrom/combined_chroms/bench_with_refine_results_{PC_EXT_TAG}.png"
    input:
        script="workflow/scripts/vcf_stats/plot_perchrom_sv_comparison.py",
        refines=expand("results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/benchmarking_per_chrom/combined_chroms/{method}_vs_truth/refine.variant_summary.json", method=PC_METHODS),
        summaries=expand("results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/benchmarking_per_chrom/combined_chroms/{method}_vs_truth/summary.json", method=PC_METHODS)
    params:
        inputs_arg=_combined_plot_inputs_arg
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/benchmarking_per_chrom/plot_combined_sv_benchmark.log"
    resources:
        mem_mb=4000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        python3 {input.script} {params.inputs_arg} --output {output.png} \
            --title "Combined SV concordance (bench & refine): {wildcards.sample_id}" > {log} 2>&1
        """
