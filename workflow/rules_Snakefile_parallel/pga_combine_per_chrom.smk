# ---------------------------------------------------------------------------------------
# Per-chromosome COMBINED shasta2-external assembly.
#
# After per-chunk anchor generation (anchor_generation_with_subgraph in pga.smk), this
# module combines every chunk of a chromosome into ONE anchor set + read set, converts to
# the shasta2 external-anchors binary, runs a single shasta2 assembly for the whole
# chromosome, and runs the full external downstream QC off it.
#
# Gated by config COMBINE_ANCHORS_PER_CHROMOSOME (+ RUN_SHASTA2_PER_CHUNK external mode).
# Chunk -> chromosome mapping comes from helpers.chunks_per_chromosome_for(). Mirrors the
# per-chunk external rules in pga.smk but keyed by {chromosome} under combined/{chromosome}/.
# ---------------------------------------------------------------------------------------

wildcard_constraints:
    chromosome=r"chr[0-9XYM]+"

# Same naming/tooling as the per-chunk external block in pga.smk.
ANCHOR_LENGTH       = get_anchor_length_from_vg_anchors_conf(anchors_conf=config["VG_ANCHORS"]["conf"])
MIN_ANCHOR_COVERAGE = config["RUN_SHASTA2_PER_CHUNK"]["min_anchor_coverage"]
EXTRA_ARGS          = str(config["RUN_SHASTA2_PER_CHUNK"].get("extra_args", "") or "").strip()
# Optional shasta2 intermediate assembly stage (e.g. "E"). When set, the per-chromosome external
# assembly (which is run with --write-intermediate-assembly-stages --keep-binary-data) is
# materialised at this stage via Assemble.py, then given the same QC chain as the FINAL assembly.
INTERMEDIATE_ASSEMBLY_STAGE = str(config["RUN_SHASTA2_PER_CHUNK"].get("intermediate_assembly_stage", "") or "").strip()
PSUF                = shasta2_external_suffix(config)
EXT                 = f"shasta2_external_a{ANCHOR_LENGTH}_mac{MIN_ANCHOR_COVERAGE}{PSUF}"
# DEFAULT (shasta2's own marker anchors, no external/PGA anchors). No anchor-length/mac
# suffix -- matches the per-chunk default layout (shasta2_default/ in pga.smk).
DEXT                = shasta2_default_dir(config)   # "shasta2_default" + default_extra_args suffix
DEFAULT_EXTRA_ARGS  = str(config["RUN_SHASTA2_PER_CHUNK"].get("default_extra_args", "") or "").strip()
# The COMBINED anchor JSON is mac-filtered (--min-coverage), so it lives in a MAC-tagged dir --
# otherwise a single shared file would be rewritten on every mac change and cascade the whole
# convert -> assembly chain. mac0 and mac10 combined-anchor JSONs now coexist (like the convert /
# assembly dirs). The reads FASTA and the snarl-sizes TSV stay shared (genuinely mac-independent).
MAC_ANCHORS_DIR     = f"anchors_mac{MIN_ANCHOR_COVERAGE}"
SHASTA2_ANALYZEPAF_BIN = "workflow/scripts/qc_scripts/analysePaf/build/analyzePaf"
SHASTA2_CONTAINER   = config["SHASTA2"].get("container", "docker://quay.io/shnegi/test-shasta2:latest")
# One minimap2 for every alignment rule here (same as pga.smk's per-chunk rules), so the PAF the
# QC/QV metrics read and the BAM you view are produced by the SAME binary/version. Points at
# config MINIMAP.bin (2.31); previously the align rules used a card_minimap2:2.23 container while
# the bam rules used bare `minimap2` on PATH (2.24), which disagreed on primary/secondary + mapq.
MINIMAP2_BIN        = config.get("MINIMAP", {}).get("bin", "minimap2")

_HG002_REF = ("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/hg002.chunked.fasta"
              if config.get("RUN_REGIONAL_MODE") else config["HG002v1_1_ref"])


# --- per-chromosome chunk aggregators (checkpoint-aware) -------------------------------
def _chunks_for_chromosome(wildcards):
    checkpoints.run_chunk_point_finding.get(
        sample_id=wildcards.sample_id, k=wildcards.k, ds=wildcards.ds)
    return chunks_per_chromosome_for(
        wildcards.sample_id, wildcards.k, wildcards.ds).get(wildcards.chromosome, [])


def combined_chunk_anchor_jsonls(wildcards):
    return expand(
        "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl",
        k=wildcards.k, ds=wildcards.ds, sample_id=wildcards.sample_id,
        region_id=wildcards.region_id, chunk_id=_chunks_for_chromosome(wildcards))


def combined_chunk_sizes_tsvs(wildcards):
    return expand(
        "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.subgraph.sizes.extended.tsv",
        k=wildcards.k, ds=wildcards.ds, sample_id=wildcards.sample_id,
        region_id=wildcards.region_id, chunk_id=_chunks_for_chromosome(wildcards))


def combined_chunk_subregion_fastas(wildcards):
    return expand(
        "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/{sample_id}.subregion.fasta",
        k=wildcards.k, ds=wildcards.ds, sample_id=wildcards.sample_id,
        region_id=wildcards.region_id, chunk_id=_chunks_for_chromosome(wildcards))


# --- 1. combine anchors (merge identical paths + overlap dedup by coverage) ------------
rule combine_anchors_per_chromosome:
    output:
        combined=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{MAC_ANCHORS_DIR}/subgraph.anchors.json.extended.jsonl",
        report=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{MAC_ANCHORS_DIR}/combine_report.tsv"
    input:
        script="workflow/scripts/merge_chunk_anchors_per_chrom.py",
        jsonls=combined_chunk_anchor_jsonls,
        # Combined reads FASTA supplies read lengths for the forward-position projection used
        # by the strand-aware dedup (strand-1 position = readlen - start).
        reads_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/shasta/{sample_id}.subregion.fasta"
    params:
        min_coverage=MIN_ANCHOR_COVERAGE
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/combine_anchors_per_chromosome.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/combine_anchors_per_chromosome.log"
    resources:
        mem_mb=60000,
        cores=1,
        slurm_partition="medium"
    shell:
        """
        mkdir -p "$(dirname {output.combined})"
        python3 {input.script} --in {input.jsonls} --out {output.combined} \
            --reads-fasta {input.reads_fasta} \
            --min-coverage {params.min_coverage} --report {output.report} > {log} 2>&1
        """


# --- 2. combine the anchor-path -> snarl_id sizes TSVs (for anchors_to_hg002_ref) ------
rule combine_anchor_sizes_per_chromosome:
    output:
        sizes="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/anchors/subgraph.anchors.json.subgraph.sizes.extended.tsv"
    input:
        tsvs=combined_chunk_sizes_tsvs
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/combine_anchor_sizes_per_chromosome.log"
    resources:
        mem_mb=8000,
        cores=1,
        slurm_partition="short"
    shell:
        # keep one header (Anchor_path is column 5), dedup data rows by Anchor_path
        r"""
        mkdir -p "$(dirname {output.sizes})"
        awk -F'\t' 'FNR==1{{if(!h){{print;h=1}};next}} !seen[$5]++' {input.tsvs} > {output.sizes} 2> {log}
        """


# --- 3. combine the read sets (union of chunk subregion.fastas, dedup by name) ----------
rule combine_reads_per_chromosome:
    output:
        fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/shasta/{sample_id}.subregion.fasta"
    input:
        fastas=combined_chunk_subregion_fastas
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/combine_reads_per_chromosome.log"
    resources:
        mem_mb=16000,
        cores=1,
        slurm_partition="short"
    shell:
        """
        mkdir -p "$(dirname {output.fasta})"
        cat {input.fastas} | seqkit rmdup -n -o {output.fasta} 2> {log}
        """


# --- 4. convert combined anchors JSON -> shasta2 external-anchors binary ----------------
rule anchor_generation_for_shasta2_per_chromosome:
    output:
        pga_anchors_for_shasta2=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/anchors_a{ANCHOR_LENGTH}_mac{MIN_ANCHOR_COVERAGE}_shasta2/pga_anchors_for_shasta2-Names.data"
    input:
        pga_anchors=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{MAC_ANCHORS_DIR}/subgraph.anchors.json.extended.jsonl",
        reads_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/shasta/{sample_id}.subregion.fasta"
    params:
        output_prefix=lambda wc: f"results_hs/hs-{wc.k}{wc.ds}/{wc.sample_id}/{wc.region_id}/combined/{wc.chromosome}/anchors_a{ANCHOR_LENGTH}_mac{MIN_ANCHOR_COVERAGE}_shasta2/pga_anchors_for_shasta2"
    container: SHASTA2_CONTAINER
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/anchor_generation_for_shasta2.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/anchor_generation_for_shasta2.log"
    resources:
        cores=1,
        mem_mb=40000,
        disk_mb=20000,
        slurm_partition="short"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {output.pga_anchors_for_shasta2})"
        python3 /workspace/test_shasta2.py convert \
          --anchors-json {input.pga_anchors} \
          --reads-fasta {input.reads_fasta} \
          --output-name {params.output_prefix} \
          >> {log} 2>&1
        test -s "{output.pga_anchors_for_shasta2}"
        """


# --- 5. AnchorsFromJson.csv (anchor id -> path) for anchors_to_hg002_ref ----------------
rule generate_anchors_from_json_csv_per_chromosome:
    output:
        csv=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/AnchorsFromJson.csv"
    input:
        jsonl=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{MAC_ANCHORS_DIR}/subgraph.anchors.json.extended.jsonl"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/generate_anchors_from_json_csv.log"
    resources:
        cores=1, mem_mb=8000, disk_mb=4000, slurm_partition="short"
    run:
        import json, os
        os.makedirs(os.path.dirname(output.csv), exist_ok=True)
        with open(input.jsonl) as fin:
            data = json.load(fin)
        n = 0
        with open(output.csv, "w") as fout:
            for i, rec in enumerate(data):
                anchor_path = rec[0] if isinstance(rec, (list, tuple)) else rec
                fout.write(f"{anchor_path},{i}+,{i}-\n")
                n += 1
        with open(log[0], "w") as flog:
            flog.write(f"wrote {n} anchor rows to {output.csv}\n")


# --- 6. shasta2 external assembly of the combined per-chromosome anchors ----------------
rule run_shasta2_assembly_external_per_chromosome:
    output:
        assembly=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-Final.fasta"),
        assembly_details=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/AssemblyDetails-Final.csv")
    input:
        shasta2_conf=shasta2_external_conf(config),
        external_anchors=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/anchors_a{ANCHOR_LENGTH}_mac{MIN_ANCHOR_COVERAGE}_shasta2/pga_anchors_for_shasta2-Names.data",
        chunked_fasta="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/shasta/{sample_id}.subregion.fasta"
    params:
        shasta2=config["SHASTA2"]["bin"],
        min_read_length=config["RUN_SHASTA2_PER_CHUNK"]["min_read_length"],
        anchor_length=ANCHOR_LENGTH,
        min_anchor_coverage=MIN_ANCHOR_COVERAGE,
        external_anchors_prefix=lambda wildcards, input: str(input.external_anchors).removesuffix("-Names.data"),
        extra_args=EXTRA_ARGS
    threads: 16
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/run_shasta2_assembly_external.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/run_shasta2_assembly_external.log"
    resources:
        mem_mb=400000,
        cores=16,
        slurm_partition="medium"
    shell:
        r"""
        set -uo pipefail
        asm_dir=$(dirname {output.assembly})
        rm -rf "$asm_dir"

        # Run Shasta2 on the compute node's LOCAL disk (mmap on ceph -> SIGBUS); copy back after.
        scratch_base="${{TMPDIR:-/data/tmp}}"
        local_run="$scratch_base/shasta2_ext_comb_{wildcards.sample_id}_{wildcards.region_id}_{wildcards.chromosome}_k{wildcards.k}{wildcards.ds}_a{params.anchor_length}_mac{params.min_anchor_coverage}_${{SLURM_JOB_ID:-$$}}"
        rm -rf "$local_run"
        trap 'rm -rf "$local_run"' EXIT
        mkdir -p "$local_run"

        status=0
        {params.shasta2} --input {input.chunked_fasta} --config {input.shasta2_conf} --threads {threads} \
        --external-anchors-name {params.external_anchors_prefix} \
        --k 0 --min-read-length {params.min_read_length} --write-assembly-details \
        {params.extra_args} \
        --memory-mode filesystem --memory-backing disk --keep-binary-data --write-intermediate-assembly-stages=1 \
        --output "$local_run/ShastaRun" > {log} 2>&1 || status=$?

        if [ -d "$local_run/ShastaRun" ]; then
            mkdir -p "$asm_dir"
            cp -a "$local_run/ShastaRun/." "$asm_dir/"
        fi

        ext_dir=$(dirname "$asm_dir")
        mkdir -p "$ext_dir"
        printf '%s\n' "{params.extra_args}" > "$ext_dir/params.txt"

        exit $status
        """


# --- 6b. simple N50 / size stats over the per-chromosome FINAL assembly GFA -------------
rule compute_shasta2_external_n50_per_chromosome:
    output:
        n50=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-Final.n50.tsv"
    input:
        script="workflow/scripts/gfa_n50.py",
        assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-Final.fasta"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/compute_shasta2_external_n50.log"
    resources:
        mem_mb=4000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        gfa="$(dirname {input.assembly})/Assembly-Final.gfa"
        if [ -s "$gfa" ]; then
            python3 {input.script} --gfa "$gfa" --out {output.n50} > {log} 2>&1
        else
            echo "No/empty Assembly-Final.gfa; writing zero N50." > {log}
            printf 'metric\tvalue\nnum_segments\t0\ntotal_bp\t0\nn50\t0\nl50\t0\nlargest_segment_bp\t0\n' > {output.n50}
        fi
        """


# --- 6c. COMBINED N50 over ALL selected chromosomes' FINAL GFAs (one N50 for the set) ---
# N50 is not additive across chromosomes, so we POOL every selected chromosome's GFA segments
# and compute a single N50 over the combined set. "Selected" = whatever survives
# CHROMOSOME_FILTER / SKIP_CHROMOSOMES / CHUNKS_FILTER (via chunks_per_chromosome_for).
def _selected_chromosomes_for(wildcards):
    checkpoints.run_chunk_point_finding.get(
        sample_id=wildcards.sample_id, k=wildcards.k, ds=wildcards.ds)
    return list(chunks_per_chromosome_for(
        wildcards.sample_id, wildcards.k, wildcards.ds).keys())


def all_selected_chrom_external_assemblies(wildcards):
    return [f"results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/"
            f"combined/{chrom}/{EXT}/ShastaRun/Assembly-Final.fasta"
            for chrom in _selected_chromosomes_for(wildcards)]


def all_selected_chrom_default_assemblies(wildcards):
    return [f"results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/"
            f"combined/{chrom}/{DEXT}/ShastaRun/Assembly-Final.fasta"
            for chrom in _selected_chromosomes_for(wildcards)]


rule compute_shasta2_external_n50_all_chroms:
    output:
        n50=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{EXT}.all_selected_chroms.n50.tsv"
    input:
        script="workflow/scripts/gfa_n50.py",
        assemblies=all_selected_chrom_external_assemblies
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/compute_shasta2_external_n50_all_chroms.log"
    resources:
        mem_mb=8000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        exec > {log} 2>&1
        gfas=""
        for asm in {input.assemblies}; do
            g="$(dirname "$asm")/Assembly-Final.gfa"
            if [ -s "$g" ]; then gfas="$gfas $g"; fi
        done
        if [ -n "$gfas" ]; then
            python3 {input.script} --gfa $gfas --out {output.n50}
        else
            echo "No non-empty GFAs across selected chromosomes; writing zero N50."
            printf 'metric\tvalue\nnum_gfas\t0\nnum_segments\t0\ntotal_bp\t0\nn50\t0\nl50\t0\nlargest_segment_bp\t0\n' > {output.n50}
        fi
        """


rule compute_shasta2_default_n50_all_chroms:
    output:
        n50=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{DEXT}.all_selected_chroms.n50.tsv"
    input:
        script="workflow/scripts/gfa_n50.py",
        assemblies=all_selected_chrom_default_assemblies
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/compute_shasta2_default_n50_all_chroms.log"
    resources:
        mem_mb=8000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        exec > {log} 2>&1
        gfas=""
        for asm in {input.assemblies}; do
            g="$(dirname "$asm")/Assembly-Final.gfa"
            if [ -s "$g" ]; then gfas="$gfas $g"; fi
        done
        if [ -n "$gfas" ]; then
            python3 {input.script} --gfa $gfas --out {output.n50}
        else
            echo "No non-empty GFAs across selected chromosomes; writing zero N50."
            printf 'metric\tvalue\nnum_gfas\t0\nnum_segments\t0\ntotal_bp\t0\nn50\t0\nl50\t0\nlargest_segment_bp\t0\n' > {output.n50}
        fi
        """


# --- 7. align the per-chromosome assembly to HG002 (minimap2 + analyzePaf) --------------
rule align_shasta2_assembly_external_per_chromosome:
    output:
        paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf",
        csv=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.csv",
        stats_tsv=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}_stats.tsv"
    input:
        analyzePaf_bin=SHASTA2_ANALYZEPAF_BIN,
        hg002_reference=_HG002_REF,
        assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-Final.fasta"
    params:
        asm_preset=config["MINIMAP"]["asmPreset"]
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/align_external_{asm_preset}.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/align_external_{asm_preset}.log"
    priority: -10
    threads: 4
    resources:
        mem_mb=60000,
        disk_mb=60000,
        cores=4,
        slurm_partition="short"
    shell:
        r"""
        rm -f {output.paf} {output.csv} {output.stats_tsv}
        if [ ! -s {input.assembly} ]; then
            echo "Combined assembly is empty, skipping alignment..." > {log}
            touch {output.paf} {output.csv} {output.stats_tsv}
        else
            {MINIMAP2_BIN} -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference} {input.assembly} > {output.paf}
            out_prefix="{output.paf}"; out_prefix="${{out_prefix%.paf}}"
            {input.analyzePaf_bin} --input {output.paf} --output "${{out_prefix}}" \
                --pixelsPerMb 100 --minAlignmentQuality 1 --minAlignmentLength 0 > {log} 2>&1
        fi
        """


# --- 7b. clip censat regions from the per-chromosome PAF + analyzePaf on the clipped PAF -
# Mirrors clip_censats_from_shasta2_external_paf / get_censat_clipped_..._analysepaf_stats
# in pga.smk, keyed by {chromosome}.
rule clip_censats_from_shasta2_external_paf_per_chromosome:
    output:
        censat_clipped_paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf"
    input:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/clip_censats_from_paf.py",
        shasta2_external_paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf",
        censat_bed=config["HG002v1_1_censat_bed"]
    params:
        skip_chroms=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if SKIP_CHROMOSOMES else ""
    benchmark: f"benchmarks/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/clip_censats_from_shasta2_external_paf_{EXT}_{{asm_preset}}.benchmark.txt"
    log: f"logs/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/clip_censats_from_shasta2_external_paf_{EXT}_{{asm_preset}}.log"
    resources:
        mem_mb=1000,
        cores=1,
        slurm_partition="short"
    shell:
        """
        # Empty PAF -> pass through an empty clipped PAF (parity with empty-assembly handling upstream).
        if [ ! -s {input.shasta2_external_paf} ]; then
            echo "PAF is empty, writing empty censat-clipped PAF..." > {log}
            touch {output.censat_clipped_paf}
        else
            python {input.script} {input.shasta2_external_paf} {input.censat_bed} -o {output.censat_clipped_paf} {params.skip_chroms} > {log} 2>&1
        fi
        """


rule get_censat_clipped_shasta2_external_paf_analysepaf_stats_per_chromosome:
    output:
        censat_clipped_shasta2_external_paf_analysepaf_stats=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf_analysepaf_stats.tsv"
    input:
        analyzePaf_bin=SHASTA2_ANALYZEPAF_BIN,
        censat_clipped_shasta2_external_paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf"
    benchmark: f"benchmarks/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/get_censat_clipped_shasta2_external_paf_analysepaf_stats_{EXT}_{{asm_preset}}.benchmark.txt"
    log: f"logs/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/get_censat_clipped_shasta2_external_paf_analysepaf_stats_{EXT}_{{asm_preset}}.log"
    resources:
        mem_mb=1000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        # analysePaf on the censat-clipped PAF. Empty PAF -> emit an empty stats TSV.
        if [ ! -s {input.censat_clipped_shasta2_external_paf} ]; then
            echo "Censat-clipped PAF is empty, writing empty analysePaf stats..." > {log}
            touch {output.censat_clipped_shasta2_external_paf_analysepaf_stats}
        else
            {input.analyzePaf_bin} \
                --input {input.censat_clipped_shasta2_external_paf} \
                --output {input.censat_clipped_shasta2_external_paf}_analysepaf \
                --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0 > {log} 2>&1
        fi
        """


# --- 8. lassen on the per-chromosome alignment -----------------------------------------
rule run_lassen_per_chromosome:
    output:
        summary_csv=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/lassen_{{asm_preset}}/Summary.csv"),
        summary_html=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/lassen_{{asm_preset}}/Summary.html"),
        details_csv=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/lassen_{{asm_preset}}/Details.csv")
    input:
        lassen_bin=config["LASSEN"]["bin"],
        paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf",
        reference=_HG002_REF,
        assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-Final.fasta"
    params:
        outdir=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/lassen_{{asm_preset}}"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/run_lassen_{asm_preset}.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/run_lassen_{asm_preset}.log"
    priority: -10
    threads: 1
    resources:
        mem_mb=16000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        if [ ! -s {input.paf} ] || [ ! -s {input.assembly} ]; then
            echo "PAF or assembly is empty, skipping lassen..." > {log}
        else
            rm -rf {params.outdir}
            mkdir -p $(dirname {params.outdir})
            {input.lassen_bin} \
                --assembly {input.assembly} \
                --reference {input.reference} \
                --paf {input.paf} \
                --output {params.outdir} > {log} 2>&1
        fi
        """


# =======================================================================================
# Homopolymer polishing of the per-chromosome COMBINED external assembly + its HG002 eval
# chain. Built only when config RUN_SHASTA2_PER_CHUNK.assembly_polishing is on (the include of
# this file already requires COMBINE_ANCHORS_PER_CHROMOSOME). Mirrors the per-chunk polish
# chain in pga.smk (polish -> align/analysePaf -> lassen -> censat clip -> analysePaf), keyed
# by {chromosome} under combined/{chromosome}/, writing to a separate _hppolished alignment
# dir so unpolished outputs are untouched and the two are directly comparable.
#
# The polisher needs ONE GFA (S node seqs + W haplotype walks) covering the whole chromosome.
# No combined GFA exists, so P0 first merges the member chunks' query/subgraph.gfa.
# =======================================================================================
if config["RUN_SHASTA2_PER_CHUNK"].get("assembly_polishing"):

    def combined_chunk_subgraph_gfas(wildcards):
        return expand(
            "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/query/subgraph.gfa",
            k=wildcards.k, ds=wildcards.ds, sample_id=wildcards.sample_id,
            region_id=wildcards.region_id, chunk_id=_chunks_for_chromosome(wildcards))

    # --- P0. merge member chunks' subgraph GFAs -> one per-chromosome GFA (S + W) ---------
    rule merge_subgraph_gfa_per_chromosome:
        """Union the member chunks' query/subgraph.gfa for the homopolymer polisher.

        Keeps ONLY S (node sequences) and W (haplotype walks) -- the only line types the
        polisher reads. S lines are deduped by node id (node ids are globally consistent across
        chunks, same shared pangenome). Each chunk's W lines are re-tagged with a per-chunk
        token in the SampleId field (col 2): the polisher keys walks by
        SampleId#HapIndex#SeqId#SeqStart and every chunk reuses 'unknown'/HapIndex 1..N, so
        without the tag later chunks' walks would OVERWRITE earlier ones in its dict. Key content
        is otherwise irrelevant here because the polish rule passes no --anchor-sizes-tsv, so the
        script tries every walk (shared = set(walks)). A haplotype spanning a chunk overlap thus
        contributes one walk per chunk (mild panel-depth inflation at boundaries; accepted).
        """
        output:
            gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/query/subgraph.gfa"
        input:
            gfas=combined_chunk_subgraph_gfas
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/merge_subgraph_gfa_per_chromosome.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/merge_subgraph_gfa_per_chromosome.log"
        threads: 8
        resources:
            mem_mb=32000,
            disk_mb=200000,
            cores=8,
            slurm_partition="medium"
        shell:
            r"""
            set -uo pipefail
            mkdir -p "$(dirname {output.gfa})"
            tmp=$(mktemp -d -p "${{TMPDIR:-/data/tmp}}")
            trap 'rm -rf "$tmp"' EXIT
            # One pass over every member chunk's GFA: keep S verbatim, re-tag each W line's
            # SampleId (col 2) with a per-file token so walk-dict keys stay unique across chunks.
            # OFS='\t' so the rebuilt W line stays tab-delimited. </dev/null guards the (unused)
            # empty-input case so awk never blocks on stdin.
            awk -F'\t' -v OFS='\t' -v s="$tmp/S" -v w="$tmp/W" '
                FNR==1 {{ fi++ }}
                $1=="S" {{ print > s; next }}
                $1=="W" {{ $2=$2"_c"fi; print > w; next }}
            ' {input.gfas} < /dev/null 2> {log}
            {{
                printf 'H\tVN:Z:1.0\n'
                if [ -s "$tmp/S" ]; then LC_ALL=C sort -u -S 4G --parallel={threads} -T "$tmp" "$tmp/S"; fi
                if [ -s "$tmp/W" ]; then cat "$tmp/W"; fi
            }} > {output.gfa} 2>> {log}
            """

    # --- P1. polish homopolymer runs on the combined per-chromosome assembly --------------
    rule polish_shasta2_external_assembly_homopolymers_per_chromosome:
        """Rewrite homopolymer run lengths in the combined assembly using the pangenome."""
        output:
            polished_fasta=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-Final-hppolished.fasta",
            edits_tsv=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-Final-hppolished.edits.tsv"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/polish_homopolymers_from_pangenome.py",
            assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-Final.fasta",
            assembly_details=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/AssemblyDetails-Final.csv",
            anchors_from_json=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/AnchorsFromJson.csv",
            subgraph_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/query/subgraph.gfa"
        params:
            min_hp_run=config["RUN_SHASTA2_PER_CHUNK"].get("polish_min_hp_run", 6),
            min_haps=config["RUN_SHASTA2_PER_CHUNK"].get("polish_min_haps", 3),
            agree_frac=config["RUN_SHASTA2_PER_CHUNK"].get("polish_agree_frac", 0.8),
            max_delta=config["RUN_SHASTA2_PER_CHUNK"].get("polish_max_delta", 5),
            mode=config["RUN_SHASTA2_PER_CHUNK"].get("polish_mode", "window")
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/polish_homopolymers.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/polish_homopolymers.log"
        priority: -10
        threads: 16
        resources:
            # Combined chromosome carries every member chunk's haplotype walks in memory, so this
            # is larger than the per-chunk polish (16G). Tune from the benchmark max_rss.
            mem_mb=96000,
            cores=16,
            slurm_partition="medium"
        shell:
            """
            set -uo pipefail
            if [ ! -s {input.assembly} ]; then
                echo "Combined assembly is empty, nothing to polish." > {log}
                : > {output.polished_fasta}
                : > {output.edits_tsv}
            else
                python3 {input.script} \
                    --assembly-details {input.assembly_details} \
                    --assembly-fasta {input.assembly} \
                    --anchors-from-json {input.anchors_from_json} \
                    --gfa {input.subgraph_gfa} \
                    --out-fasta {output.polished_fasta} \
                    --report {output.edits_tsv} \
                    --threads {threads} \
                    --mode {params.mode} \
                    --min-hp-run {params.min_hp_run} \
                    --min-haps {params.min_haps} \
                    --agree-frac {params.agree_frac} \
                    --max-delta {params.max_delta} > {log} 2>&1
            fi
            """

    # --- P2. align polished combined assembly -> HG002 + analyzePaf ----------------------
    rule align_polished_shasta2_assembly_external_per_chromosome:
        output:
            paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_hppolished/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf",
            csv=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_hppolished/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.csv",
            stats_tsv=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_hppolished/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}_stats.tsv"
        input:
            analyzePaf_bin=SHASTA2_ANALYZEPAF_BIN,
            hg002_reference=_HG002_REF,
            assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-Final-hppolished.fasta"
        params:
            asm_preset=config["MINIMAP"]["asmPreset"]
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/align_polished_external_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/align_polished_external_{asm_preset}.log"
        priority: -10
        threads: 4
        resources:
            mem_mb=60000,
            disk_mb=60000,
            cores=4,
            slurm_partition="short"
        shell:
            r"""
            rm -f {output.paf} {output.csv} {output.stats_tsv}
            if [ ! -s {input.assembly} ]; then
                echo "Polished combined assembly is empty, skipping alignment..." > {log}
                touch {output.paf} {output.csv} {output.stats_tsv}
            else
                {MINIMAP2_BIN} -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference} {input.assembly} > {output.paf}
                out_prefix="{output.paf}"; out_prefix="${{out_prefix%.paf}}"
                {input.analyzePaf_bin} --input {output.paf} --output "${{out_prefix}}" \
                    --pixelsPerMb 100 --minAlignmentQuality 1 --minAlignmentLength 0 > {log} 2>&1
            fi
            """

    # --- P3. clip censat regions from the polished per-chromosome PAF --------------------
    rule clip_censats_from_polished_shasta2_external_paf_per_chromosome:
        output:
            censat_clipped_paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_hppolished/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf"
        input:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/clip_censats_from_paf.py",
            shasta2_external_paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_hppolished/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf",
            censat_bed=config["HG002v1_1_censat_bed"]
        params:
            skip_chroms=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if SKIP_CHROMOSOMES else ""
        benchmark: f"benchmarks/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/clip_censats_from_polished_shasta2_external_paf_{EXT}_{{asm_preset}}.benchmark.txt"
        log: f"logs/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/clip_censats_from_polished_shasta2_external_paf_{EXT}_{{asm_preset}}.log"
        resources:
            mem_mb=1000,
            cores=1,
            slurm_partition="short"
        shell:
            """
            if [ ! -s {input.shasta2_external_paf} ]; then
                echo "PAF is empty, writing empty censat-clipped PAF..." > {log}
                touch {output.censat_clipped_paf}
            else
                python {input.script} {input.shasta2_external_paf} {input.censat_bed} -o {output.censat_clipped_paf} {params.skip_chroms} > {log} 2>&1
            fi
            """

    # --- P4. analyzePaf on the polished censat-clipped per-chromosome PAF ----------------
    rule get_censat_clipped_polished_shasta2_external_paf_analysepaf_stats_per_chromosome:
        output:
            censat_clipped_shasta2_external_paf_analysepaf_stats=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_hppolished/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf_analysepaf_stats.tsv"
        input:
            analyzePaf_bin=SHASTA2_ANALYZEPAF_BIN,
            censat_clipped_shasta2_external_paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_hppolished/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf"
        benchmark: f"benchmarks/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/get_censat_clipped_polished_shasta2_external_paf_analysepaf_stats_{EXT}_{{asm_preset}}.benchmark.txt"
        log: f"logs/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/get_censat_clipped_polished_shasta2_external_paf_analysepaf_stats_{EXT}_{{asm_preset}}.log"
        resources:
            mem_mb=1000,
            cores=1,
            slurm_partition="short"
        shell:
            r"""
            if [ ! -s {input.censat_clipped_shasta2_external_paf} ]; then
                echo "Censat-clipped PAF is empty, writing empty analysePaf stats..." > {log}
                touch {output.censat_clipped_shasta2_external_paf_analysepaf_stats}
            else
                {input.analyzePaf_bin} \
                    --input {input.censat_clipped_shasta2_external_paf} \
                    --output {input.censat_clipped_shasta2_external_paf}_analysepaf \
                    --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0 > {log} 2>&1
            fi
            """

    # --- P5. lassen on the polished per-chromosome alignment -----------------------------
    rule run_lassen_polished_per_chromosome:
        output:
            summary_csv=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_hppolished/lassen_{{asm_preset}}/Summary.csv"),
            summary_html=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_hppolished/lassen_{{asm_preset}}/Summary.html"),
            details_csv=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_hppolished/lassen_{{asm_preset}}/Details.csv")
        input:
            lassen_bin=config["LASSEN"]["bin"],
            paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_hppolished/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf",
            reference=_HG002_REF,
            assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-Final-hppolished.fasta"
        params:
            outdir=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_hppolished/lassen_{{asm_preset}}"
        benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/run_lassen_polished_{asm_preset}.benchmark.txt"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/run_lassen_polished_{asm_preset}.log"
        priority: -10
        threads: 1
        resources:
            mem_mb=16000,
            cores=1,
            slurm_partition="short"
        shell:
            r"""
            if [ ! -s {input.paf} ] || [ ! -s {input.assembly} ]; then
                echo "PAF or polished assembly is empty, skipping lassen..." > {log}
            else
                rm -rf {params.outdir}
                mkdir -p $(dirname {params.outdir})
                {input.lassen_bin} \
                    --assembly {input.assembly} \
                    --reference {input.reference} \
                    --paf {input.paf} \
                    --output {params.outdir} > {log} 2>&1
            fi
            """


# --- 9. project combined anchors onto HG002 coordinates (BED/TSV, with snarl_id) --------
rule anchors_to_hg002_ref_per_chromosome:
    output:
        tsv=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/anchor_annotations/all_anchors_{{asm_preset}}.tsv",
        bed=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/anchor_annotations/all_anchors_{{asm_preset}}.bed",
        sorted_bed=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/anchor_annotations/all_anchors_{{asm_preset}}.sorted.bed"
    input:
        script="workflow/scripts/anchors_to_ref_bed_for_shasta2.py",
        assembly_details=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/AssemblyDetails-Final.csv",
        paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf",
        anchors_from_json=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/AnchorsFromJson.csv",
        anchor_snarl_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/anchors/subgraph.anchors.json.subgraph.sizes.extended.tsv"
    params:
        anchor_length=max(1, ANCHOR_LENGTH)
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/anchors_to_hg002_ref_{asm_preset}.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/anchors_to_hg002_ref_{asm_preset}.log"
    priority: -10
    threads: 1
    resources:
        mem_mb=8000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        if [ ! -s {input.assembly_details} ] || [ ! -s {input.paf} ]; then
            echo "AssemblyDetails-Final.csv or PAF is empty, skipping anchor projection..." > {log}
            : > {output.tsv}
            : > {output.bed}
            : > {output.sorted_bed}
        else
            afj_arg=""
            if [ -s {input.anchors_from_json} ]; then
                afj_arg="--anchors-from-json {input.anchors_from_json}"
            fi
            snarl_arg=""
            if [ -s {input.anchor_snarl_tsv} ]; then
                snarl_arg="--anchor-snarl-tsv {input.anchor_snarl_tsv}"
            fi
            python3 {input.script} \
                --assembly-details {input.assembly_details} \
                --paf {input.paf} \
                --anchor-length {params.anchor_length} \
                --chunk-id {wildcards.chromosome} \
                $afj_arg $snarl_arg \
                --out-tsv {output.tsv} \
                --out-bed {output.bed} > {log} 2>&1

            head -1 {output.bed} > {output.sorted_bed}
            tail -n +2 {output.bed} | sort -k1,1 -k2,2n >> {output.sorted_bed}
        fi
        """


# --- 10. sorted/indexed BAM of the per-chromosome alignment -----------------------------
rule align_shasta2_assembly_external_get_bam_bai_per_chromosome:
    output:
        bam=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.bam",
        bai=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.bai"
    input:
        hg002_reference=_HG002_REF,
        assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-Final.fasta"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/align_external_get_bam_bai_{asm_preset}.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/align_external_get_bam_bai_{asm_preset}.log"
    priority: -10
    threads: 4
    resources:
        mem_mb=40000,
        disk_mb=40000,
        cores=4,
        slurm_partition="short"
    shell:
        r"""
        if [ ! -s {input.assembly} ]; then
            echo "Combined assembly is empty, skipping alignment..." > {log}
            touch {output.bam} {output.bai}
        else
            {MINIMAP2_BIN} -t {threads} -I 20G -ax {wildcards.asm_preset} -K 1M --eqx --cs {input.hg002_reference} {input.assembly} | \
                samtools view -bS - | \
                samtools sort -@ {threads} -o {output.bam} && \
            samtools index {output.bam} {output.bai}
        fi
        """


# =======================================================================================
# Per-chromosome INTERMEDIATE-STAGE external assembly + QC (optional).
#
# Active only when RUN_SHASTA2_PER_CHUNK.intermediate_assembly_stage is set (e.g. "E") AND the
# stage target is requested from final_targets/raw.smk. The per-chrom external ShastaRun was
# assembled with --write-intermediate-assembly-stages --keep-binary-data (and the whole run dir
# is copied back), so Assemble.py can materialise Assembly-{STAGE}-Assembled.fasta; we then give
# it the same QC chain as the FINAL assembly, under {EXT}_assembly_alignment_{STAGE}/.
# =======================================================================================
rule generate_shasta2_intermediate_assembly_stage_per_chromosome:
    output:
        stage_fasta=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-{INTERMEDIATE_ASSEMBLY_STAGE}-Assembled.fasta"
    input:
        shasta_final=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-Final.fasta"
    params:
        stage=INTERMEDIATE_ASSEMBLY_STAGE,
        shasta_run_dir=lambda wildcards, input: os.path.dirname(input.shasta_final)
    container: SHASTA2_CONTAINER
    benchmark: f"benchmarks/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/generate_shasta2_intermediate_assembly_stage_{INTERMEDIATE_ASSEMBLY_STAGE}.benchmark.txt"
    log: f"logs/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/generate_shasta2_intermediate_assembly_stage_{INTERMEDIATE_ASSEMBLY_STAGE}.log"
    resources:
        mem_mb=32000,
        disk_mb=32000,
        cores=2,
        slurm_partition="medium"
    shell:
        r"""
        set -euo pipefail
        if [ ! -s {input.shasta_final} ]; then
            echo "Combined per-chrom assembly is empty; skipping intermediate stage." > {log}
            : > {output.stage_fasta}
            exit 0
        fi
        if [ -s {params.shasta_run_dir}/Assembly-{params.stage}-Assembled.fasta ]; then
            echo "Assembly-{params.stage}-Assembled.fasta already exists; skipping Assemble.py." > {log}
        else
            ( cd {params.shasta_run_dir} && python3 /workspace/Assemble.py {params.stage} ) > {log} 2>&1
        fi
        test -s {params.shasta_run_dir}/Assembly-{params.stage}-Assembled.fasta
        """


rule align_shasta2_intermediate_assembly_external_per_chromosome:
    output:
        paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf",
        csv=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.csv",
        stats_tsv=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}_stats.tsv"
    input:
        analyzePaf_bin=SHASTA2_ANALYZEPAF_BIN,
        hg002_reference=_HG002_REF,
        assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-{INTERMEDIATE_ASSEMBLY_STAGE}-Assembled.fasta"
    params:
        asm_preset=config["MINIMAP"]["asmPreset"]
    benchmark: f"benchmarks/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/align_external_intermediate_{INTERMEDIATE_ASSEMBLY_STAGE}_{{asm_preset}}.benchmark.txt"
    log: f"logs/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/align_external_intermediate_{INTERMEDIATE_ASSEMBLY_STAGE}_{{asm_preset}}.log"
    priority: -10
    threads: 4
    resources:
        mem_mb=60000,
        disk_mb=60000,
        cores=4,
        slurm_partition="short"
    shell:
        r"""
        rm -f {output.paf} {output.csv} {output.stats_tsv}
        if [ ! -s {input.assembly} ]; then
            echo "Intermediate-stage assembly is empty, skipping alignment..." > {log}
            touch {output.paf} {output.csv} {output.stats_tsv}
        else
            {MINIMAP2_BIN} -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference} {input.assembly} > {output.paf}
            out_prefix="{output.paf}"; out_prefix="${{out_prefix%.paf}}"
            {input.analyzePaf_bin} --input {output.paf} --output "${{out_prefix}}" \
                --pixelsPerMb 100 --minAlignmentQuality 1 --minAlignmentLength 0 > {log} 2>&1
        fi
        """


rule align_shasta2_intermediate_assembly_external_get_bam_bai_per_chromosome:
    output:
        bam=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.bam",
        bai=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.bai"
    input:
        hg002_reference=_HG002_REF,
        assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-{INTERMEDIATE_ASSEMBLY_STAGE}-Assembled.fasta"
    benchmark: f"benchmarks/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/align_external_intermediate_{INTERMEDIATE_ASSEMBLY_STAGE}_get_bam_bai_{{asm_preset}}.benchmark.txt"
    log: f"logs/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/align_external_intermediate_{INTERMEDIATE_ASSEMBLY_STAGE}_get_bam_bai_{{asm_preset}}.log"
    priority: -10
    threads: 4
    resources:
        mem_mb=40000,
        disk_mb=40000,
        cores=4,
        slurm_partition="short"
    shell:
        r"""
        if [ ! -s {input.assembly} ]; then
            echo "Intermediate-stage assembly is empty, skipping alignment..." > {log}
            touch {output.bam} {output.bai}
        else
            {MINIMAP2_BIN} -t {threads} -I 20G -ax {wildcards.asm_preset} -K 1M --eqx --cs {input.hg002_reference} {input.assembly} | \
                samtools view -bS - | \
                samtools sort -@ {threads} -o {output.bam} && \
            samtools index {output.bam} {output.bai}
        fi
        """


rule clip_censats_from_shasta2_intermediate_external_paf_per_chromosome:
    output:
        censat_clipped_paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf"
    input:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/clip_censats_from_paf.py",
        shasta2_external_paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf",
        censat_bed=config["HG002v1_1_censat_bed"]
    params:
        skip_chroms=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if SKIP_CHROMOSOMES else ""
    benchmark: f"benchmarks/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/clip_censats_shasta2_intermediate_external_{INTERMEDIATE_ASSEMBLY_STAGE}_{{asm_preset}}.benchmark.txt"
    log: f"logs/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/clip_censats_shasta2_intermediate_external_{INTERMEDIATE_ASSEMBLY_STAGE}_{{asm_preset}}.log"
    resources:
        mem_mb=1000,
        cores=1,
        slurm_partition="short"
    shell:
        """
        if [ ! -s {input.shasta2_external_paf} ]; then
            echo "PAF is empty, writing empty censat-clipped PAF..." > {log}
            touch {output.censat_clipped_paf}
        else
            python {input.script} {input.shasta2_external_paf} {input.censat_bed} -o {output.censat_clipped_paf} {params.skip_chroms} > {log} 2>&1
        fi
        """


rule get_censat_clipped_shasta2_intermediate_external_paf_analysepaf_stats_per_chromosome:
    output:
        stats=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf_analysepaf_stats.tsv"
    input:
        analyzePaf_bin=SHASTA2_ANALYZEPAF_BIN,
        censat_clipped_paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf"
    benchmark: f"benchmarks/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/get_censat_clipped_shasta2_intermediate_external_analysepaf_stats_{INTERMEDIATE_ASSEMBLY_STAGE}_{{asm_preset}}.benchmark.txt"
    log: f"logs/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/get_censat_clipped_shasta2_intermediate_external_analysepaf_stats_{INTERMEDIATE_ASSEMBLY_STAGE}_{{asm_preset}}.log"
    resources:
        mem_mb=1000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        if [ ! -s {input.censat_clipped_paf} ]; then
            echo "Censat-clipped PAF is empty, writing empty analysePaf stats..." > {log}
            touch {output.stats}
        else
            {input.analyzePaf_bin} \
                --input {input.censat_clipped_paf} \
                --output {input.censat_clipped_paf}_analysepaf \
                --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0 > {log} 2>&1
        fi
        """


rule run_lassen_intermediate_per_chromosome:
    output:
        summary_csv=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/lassen_{{asm_preset}}/Summary.csv"),
        summary_html=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/lassen_{{asm_preset}}/Summary.html"),
        details_csv=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/lassen_{{asm_preset}}/Details.csv")
    input:
        lassen_bin=config["LASSEN"]["bin"],
        paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf",
        reference=_HG002_REF,
        assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-{INTERMEDIATE_ASSEMBLY_STAGE}-Assembled.fasta"
    params:
        outdir=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/lassen_{{asm_preset}}"
    benchmark: f"benchmarks/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/run_lassen_intermediate_{INTERMEDIATE_ASSEMBLY_STAGE}_{{asm_preset}}.benchmark.txt"
    log: f"logs/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/run_lassen_intermediate_{INTERMEDIATE_ASSEMBLY_STAGE}_{{asm_preset}}.log"
    priority: -10
    threads: 1
    resources:
        mem_mb=16000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        if [ ! -s {input.paf} ] || [ ! -s {input.assembly} ]; then
            echo "PAF or assembly is empty, skipping lassen..." > {log}
        else
            rm -rf {params.outdir}
            mkdir -p $(dirname {params.outdir})
            {input.lassen_bin} \
                --assembly {input.assembly} \
                --reference {input.reference} \
                --paf {input.paf} \
                --output {params.outdir} > {log} 2>&1
        fi
        """


rule compute_shasta2_intermediate_external_n50_per_chromosome:
    output:
        n50=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-{INTERMEDIATE_ASSEMBLY_STAGE}-Assembled.n50.tsv"
    input:
        script="workflow/scripts/gfa_n50.py",
        assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{EXT}/ShastaRun/Assembly-{INTERMEDIATE_ASSEMBLY_STAGE}-Assembled.fasta"
    params:
        stage=INTERMEDIATE_ASSEMBLY_STAGE
    log: f"logs/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/compute_shasta2_intermediate_external_n50_{INTERMEDIATE_ASSEMBLY_STAGE}.log"
    resources:
        mem_mb=4000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        gfa="$(dirname {input.assembly})/Assembly-{params.stage}-Assembled.gfa"
        if [ -s "$gfa" ]; then
            python3 {input.script} --gfa "$gfa" --out {output.n50} > {log} 2>&1
        else
            echo "No/empty stage GFA; writing zero N50." > {log}
            printf 'metric\tvalue\nnum_segments\t0\ntotal_bp\t0\nn50\t0\nl50\t0\nlargest_segment_bp\t0\n' > {output.n50}
        fi
        """


# =======================================================================================
# Per-chromosome COMBINED shasta2-DEFAULT assembly.
#
# Same idea as the external path above, but shasta2 assembles the combined per-chromosome
# reads DIRECTLY using its own marker anchors -- there is NO anchor combine/convert step
# (default mode does not use the vg_anchors external anchors at all). Only combine_reads
# (above) is shared. Gated (in final_targets/raw.smk) by anchor_type == "default".
# Layout: combined/{chromosome}/shasta2_default/... (DEXT), mirroring the per-chunk default
# rules in pga.smk but keyed by {chromosome}.
# =======================================================================================

# --- D0. the HG002-aligned reads of one chromosome, made once ----------------------------
# Used when SHASTA2.default_reads is "hg002_aligned" (2026-10-20, the user's rule: shasta2-default assembles the
# HG002-aligned reads; the vg-anchors assemblies keep the graph reads). One FASTA per sample and chromosome in
# results/reads/, shared by every region and shasta2 build, so all default runs assemble the same reads.
rule hg002_aligned_reads_per_chromosome:
    output:
        fasta="results/reads/{sample_id}/hg002_aligned/{chromosome}.fasta",
        fai="results/reads/{sample_id}/hg002_aligned/{chromosome}.fasta.fai",
        source="results/reads/{sample_id}/hg002_aligned/{chromosome}.source.txt"
    input:
        fastq=hg002_aligned_reads_fastq
    log: "logs/{sample_id}/hg002_aligned_reads/{chromosome}.log"
    benchmark: "benchmarks/{sample_id}/hg002_aligned_reads/{chromosome}.benchmark.txt"
    resources:
        mem_mb=4000,
        runtime=120,
        slurm_partition="long"
    shell:
        r"""
        set -euo pipefail
        # FASTQ -> FASTA, keeping each read's name (the header's first word) and its sequence
        awk 'NR % 4 == 1 {{ split(substr($0, 2), h, /[ \t]/); print ">" h[1] }} NR % 4 == 2 {{ print }}' \
            '{input.fastq}' > {output.fasta}.partial 2> {log}
        mv {output.fasta}.partial {output.fasta}
        samtools faidx {output.fasta} 2>> {log}
        printf 'source\t%s\nreads\t%s\nbases\t%s\nmade\t%s\n' '{input.fastq}' "$(wc -l < {output.fai})" \
            "$(awk '{{s += $2}} END {{print s}}' {output.fai})" "$(date -Is)" > {output.source}
        """


# --- D1. run shasta2 in DEFAULT mode on the combined per-chromosome reads ---------------
rule run_shasta2_assembly_default_per_chromosome:
    output:
        assembly=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}/ShastaRun/Assembly-Final.fasta"),
        assembly_details=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}/ShastaRun/AssemblyDetails-Final.csv")
    input:
        shasta2_conf=config["SHASTA2"]["conf"],
        # SHASTA2.default_reads: hg002_aligned -> results/reads/<sample>/hg002_aligned/<chr>.fasta (rule
        # hg002_aligned_reads_per_chromosome), else the region's graph reads (see shasta2_default_reads)
        chunked_fasta=shasta2_default_reads
    params:
        shasta2=config["SHASTA2"]["bin"],
        # see shasta2_default_min_read_length_arg: none at default_min_read_length "conf"
        min_read_length_arg=shasta2_default_min_read_length_arg(config),
        extra_args=DEFAULT_EXTRA_ARGS
    threads: 16
    # per-variant names: shasta2_default and each default_extra_args variant keep their own log
    benchmark: f"benchmarks/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/run_shasta2_assembly_{DEXT}.benchmark.txt"
    log: f"logs/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/run_shasta2_assembly_{DEXT}.log"
    resources:
        mem_mb=400000,
        cores=16,
        slurm_partition="medium"
    shell:
        r"""
        set -uo pipefail
        asm_dir=$(dirname {output.assembly})
        rm -rf "$asm_dir"

        # Run Shasta2 on the compute node's LOCAL disk (mmap on ceph -> SIGBUS); copy back after.
        scratch_base="${{TMPDIR:-/data/tmp}}"
        local_run="$scratch_base/shasta2_def_comb_{wildcards.sample_id}_{wildcards.region_id}_{wildcards.chromosome}_k{wildcards.k}{wildcards.ds}_${{SLURM_JOB_ID:-$$}}"
        rm -rf "$local_run"
        trap 'rm -rf "$local_run"' EXIT
        mkdir -p "$local_run"

        status=0
        {params.shasta2} --input {input.chunked_fasta} --config {input.shasta2_conf} --threads {threads} \
        {params.min_read_length_arg} --write-assembly-details \
        {params.extra_args} \
        --memory-mode filesystem --memory-backing disk --keep-binary-data --write-intermediate-assembly-stages=1 \
        --output "$local_run/ShastaRun" > {log} 2>&1 || status=$?

        if [ -d "$local_run/ShastaRun" ]; then
            mkdir -p "$asm_dir"
            cp -a "$local_run/ShastaRun/." "$asm_dir/"
        fi

        def_dir=$(dirname "$asm_dir")
        mkdir -p "$def_dir"
        printf '%s\n' "{params.extra_args}" > "$def_dir/params.txt"

        exit $status
        """


# --- D1b. simple N50 / size stats over the per-chromosome DEFAULT assembly GFA ----------
rule compute_shasta2_default_n50_per_chromosome:
    output:
        n50=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}/ShastaRun/Assembly-Final.n50.tsv"
    input:
        script="workflow/scripts/gfa_n50.py",
        assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}/ShastaRun/Assembly-Final.fasta"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/compute_shasta2_default_n50.log"
    resources:
        mem_mb=4000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        gfa="$(dirname {input.assembly})/Assembly-Final.gfa"
        if [ -s "$gfa" ]; then
            python3 {input.script} --gfa "$gfa" --out {output.n50} > {log} 2>&1
        else
            echo "No/empty Assembly-Final.gfa; writing zero N50." > {log}
            printf 'metric\tvalue\nnum_segments\t0\ntotal_bp\t0\nn50\t0\nl50\t0\nlargest_segment_bp\t0\n' > {output.n50}
        fi
        """


# --- D2. align the per-chromosome DEFAULT assembly to HG002 (minimap2 + analyzePaf) -----
rule align_shasta2_assembly_default_per_chromosome:
    output:
        paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf",
        csv=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.csv",
        stats_tsv=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}_stats.tsv"
    input:
        analyzePaf_bin=SHASTA2_ANALYZEPAF_BIN,
        hg002_reference=_HG002_REF,
        assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}/ShastaRun/Assembly-Final.fasta"
    params:
        asm_preset=config["MINIMAP"]["asmPreset"]
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/align_default_{asm_preset}.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/align_default_{asm_preset}.log"
    priority: -10
    threads: 4
    resources:
        mem_mb=60000,
        disk_mb=60000,
        cores=4,
        slurm_partition="short"
    shell:
        r"""
        rm -f {output.paf} {output.csv} {output.stats_tsv}
        if [ ! -s {input.assembly} ]; then
            echo "Combined assembly is empty, skipping alignment..." > {log}
            touch {output.paf} {output.csv} {output.stats_tsv}
        else
            {MINIMAP2_BIN} -t {threads} -I 20G -cx {params.asm_preset} -K 1M --eqx --cs {input.hg002_reference} {input.assembly} > {output.paf}
            out_prefix="{output.paf}"; out_prefix="${{out_prefix%.paf}}"
            {input.analyzePaf_bin} --input {output.paf} --output "${{out_prefix}}" \
                --pixelsPerMb 100 --minAlignmentQuality 1 --minAlignmentLength 0 > {log} 2>&1
        fi
        """


# --- D2b. clip censat regions from the per-chromosome DEFAULT PAF + analyzePaf on it -----
rule clip_censats_from_shasta2_default_paf_per_chromosome:
    output:
        censat_clipped_paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf"
    input:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/clip_censats_from_paf.py",
        shasta2_default_paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf",
        censat_bed=config["HG002v1_1_censat_bed"]
    params:
        skip_chroms=f"--skip-chrs {','.join(SKIP_CHROMOSOMES)}" if SKIP_CHROMOSOMES else ""
    benchmark: f"benchmarks/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/clip_censats_from_shasta2_default_paf_{DEXT}_{{asm_preset}}.benchmark.txt"
    log: f"logs/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/clip_censats_from_shasta2_default_paf_{DEXT}_{{asm_preset}}.log"
    resources:
        mem_mb=1000,
        cores=1,
        slurm_partition="short"
    shell:
        """
        if [ ! -s {input.shasta2_default_paf} ]; then
            echo "PAF is empty, writing empty censat-clipped PAF..." > {log}
            touch {output.censat_clipped_paf}
        else
            python {input.script} {input.shasta2_default_paf} {input.censat_bed} -o {output.censat_clipped_paf} {params.skip_chroms} > {log} 2>&1
        fi
        """


rule get_censat_clipped_shasta2_default_paf_analysepaf_stats_per_chromosome:
    output:
        censat_clipped_shasta2_default_paf_analysepaf_stats=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf_analysepaf_stats.tsv"
    input:
        analyzePaf_bin=SHASTA2_ANALYZEPAF_BIN,
        censat_clipped_shasta2_default_paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf"
    benchmark: f"benchmarks/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/get_censat_clipped_shasta2_default_paf_analysepaf_stats_{DEXT}_{{asm_preset}}.benchmark.txt"
    log: f"logs/{{sample_id}}/hs-{{k}}{{ds}}/{{region_id}}/combined/{{chromosome}}/get_censat_clipped_shasta2_default_paf_analysepaf_stats_{DEXT}_{{asm_preset}}.log"
    resources:
        mem_mb=1000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        if [ ! -s {input.censat_clipped_shasta2_default_paf} ]; then
            echo "Censat-clipped PAF is empty, writing empty analysePaf stats..." > {log}
            touch {output.censat_clipped_shasta2_default_paf_analysepaf_stats}
        else
            {input.analyzePaf_bin} \
                --input {input.censat_clipped_shasta2_default_paf} \
                --output {input.censat_clipped_shasta2_default_paf}_analysepaf \
                --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0 > {log} 2>&1
        fi
        """


# --- D3. lassen on the per-chromosome DEFAULT alignment ---------------------------------
rule run_lassen_default_per_chromosome:
    output:
        summary_csv=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}_assembly_alignment/lassen_{{asm_preset}}/Summary.csv"),
        summary_html=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}_assembly_alignment/lassen_{{asm_preset}}/Summary.html"),
        details_csv=touch(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}_assembly_alignment/lassen_{{asm_preset}}/Details.csv")
    input:
        lassen_bin=config["LASSEN"]["bin"],
        paf=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf",
        reference=_HG002_REF,
        assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}/ShastaRun/Assembly-Final.fasta"
    params:
        outdir=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}_assembly_alignment/lassen_{{asm_preset}}"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/run_lassen_default_{asm_preset}.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/run_lassen_default_{asm_preset}.log"
    priority: -10
    threads: 1
    resources:
        mem_mb=16000,
        cores=1,
        slurm_partition="short"
    shell:
        r"""
        if [ ! -s {input.paf} ] || [ ! -s {input.assembly} ]; then
            echo "PAF or assembly is empty, skipping lassen..." > {log}
        else
            rm -rf {params.outdir}
            mkdir -p $(dirname {params.outdir})
            {input.lassen_bin} \
                --assembly {input.assembly} \
                --reference {input.reference} \
                --paf {input.paf} \
                --output {params.outdir} > {log} 2>&1
        fi
        """


# --- D4. sorted/indexed BAM of the per-chromosome DEFAULT alignment ---------------------
rule align_shasta2_assembly_default_get_bam_bai_per_chromosome:
    output:
        bam=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.bam",
        bai=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.bai"
    input:
        hg002_reference=_HG002_REF,
        assembly=f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{DEXT}/ShastaRun/Assembly-Final.fasta"
    benchmark: "benchmarks/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/align_default_get_bam_bai_{asm_preset}.benchmark.txt"
    log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/combined/{chromosome}/align_default_get_bam_bai_{asm_preset}.log"
    priority: -10
    threads: 4
    resources:
        mem_mb=40000,
        disk_mb=40000,
        cores=4,
        slurm_partition="short"
    shell:
        r"""
        if [ ! -s {input.assembly} ]; then
            echo "Combined assembly is empty, skipping alignment..." > {log}
            touch {output.bam} {output.bai}
        else
            {MINIMAP2_BIN} -t {threads} -I 20G -ax {wildcards.asm_preset} -K 1M --eqx --cs {input.hg002_reference} {input.assembly} | \
                samtools view -bS - | \
                samtools sort -@ {threads} -o {output.bam} && \
            samtools index {output.bam} {output.bai}
        fi
        """
