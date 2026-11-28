def get_final_targets(wildcards=None):
    outputs = []
    outputs.extend(expand("results_hs/alignment_hg002v1_1/{sample_id}/{sample_id}_to_HG002_minimap.bam", sample_id=SAMPLE_IDS))

    # Calculate trf_wc once
    reference_name = config.get("REFERENCE", "")
    trf_bed_defined = get_reference_trf_bed_for_hapdiff(reference_name) if reference_name else False
    trf_wc = "_trf" if trf_bed_defined and trf_bed_defined else ""
    bed_suffix = BED_SUFFIX
    anchor_length = get_anchor_length_from_vg_anchors_conf(anchors_conf=config["VG_ANCHORS"]["conf"])
    min_anchor_coverage = config["RUN_SHASTA2_PER_CHUNK"]["min_anchor_coverage"]
    # Suffix for the shasta2-external output dir (from RUN_SHASTA2_PER_CHUNK.extra_args).
    # MUST match the rules in pga.smk, which use the same helper.
    _SHASTA2_SUF = shasta2_external_suffix(config)

    # outputs.extend(expand("results/reads/{sample_id}.fasta", sample_id=SAMPLE_IDS))
    outputs.extend(expand("results_hs/alignment_{reference}/{sample_id}/{sample_id}_to_{reference}_minimap.bam", sample_id=SAMPLE_IDS, reference=reference_name))
    if config.get("RUN_SNIFFLES"):
        # sniffles is a ds-independent whole-genome baseline (read-based, no haplotype-sampled graph)
        # -> keep it under hs-{k} (no ds), like hifiasm, so diploid_sampling runs reuse the one copy.
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles.sniffles.vcf", sample_id=SAMPLE_IDS, k=K, reference=reference_name, trf_wc=trf_wc))
    if config.get("RUN_CUTESV"):
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/SV_callers/cuteSV/cuteSV_{reference}/cuteSV.vcf", sample_id=SAMPLE_IDS, k=K, ds=ds, reference=reference_name))

    if config.get("RUN_REGIONAL_MODE"):
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/hg002.chunked.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
    
    # #--- hifiasm full assembly
    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm/{sample_id}.bp.hap1.p_ctg.gfa", sample_id=SAMPLE_IDS, k=K, ds=ds))
    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm/{sample_id}.bp.hap2.p_ctg.gfa", sample_id=SAMPLE_IDS, k=K, ds=ds))
    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm/{sample_id}.bp.hap1.p_ctg.fasta", sample_id=SAMPLE_IDS, k=K, ds=ds))
    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm/{sample_id}.bp.hap2.p_ctg.fasta", sample_id=SAMPLE_IDS, k=K, ds=ds))
    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.fasta", sample_id=SAMPLE_IDS, k=K, ds=ds))
    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_hifiasm_to_hg002_minimap_{asm_preset}.bam", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds))
    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_hifiasm_to_hg002_minimap_{asm_preset}.bam.bai", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds))
    
    # #--- hifiasm r_utg assembly ----#
    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm/{sample_id}.bp.r_utg.fasta", sample_id=SAMPLE_IDS, k=K, ds=ds))
    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_r_utg_to_hg002_minimap_{asm_preset}.bam", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds))
    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_alignment/{sample_id}_r_utg_to_hg002_minimap_{asm_preset}.bam.bai", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds))

    #--- kff file for haplotype sampling
    outputs.extend(expand("results/reads/{sample_id}.kff", sample_id=SAMPLE_IDS))

    # haplotype sampled graph, indexes, aligned reads with LRS, snarls, and converted to pg.vg
    outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.dist", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg", sample_id=SAMPLE_IDS, k=K, ds=ds))
    # outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.snarls", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.withzip.min", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.zipcodes", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/{sample_id}.gaf.zst", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.gaf", sample_id=SAMPLE_IDS, k=K, ds=ds))
    # # surjected outputs
    # outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/{sample_id}.surjected_to_chm13.sorted.bam", sample_id=SAMPLE_IDS, k=K, ds=ds))
    # outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.surjected_to_chm13.sorted.bam", sample_id=SAMPLE_IDS, k=K, ds=ds))

    #------ chunking outputs ---------#
    outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.snarl_tree_map.json", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.hap_counts.tsv", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.window_stats.tsv", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand(get_output_file_name_for_chunking_tsv(), sample_id=SAMPLE_IDS, k=K, ds=ds))


    # ----- NON-chunk targets (hifiasm, shasta) -----
    # These don't depend on the run_chunk_point_finding checkpoint and are
    # listed FIRST so the dry-run can preview them. The chunk-dependent
    # blocks below call `checkpoints.run_chunk_point_finding.get(...)`; in
    # dry-run that call short-circuits get_final_targets, so anything below
    # the first checkpoint hit is unreachable.
    if config.get("RUN_HIFIASM"):
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap1.p_ctg.gfa", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap2.p_ctg.gfa", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap1.p_ctg.fasta", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap2.p_ctg.fasta", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.fasta", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps.paf", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps_assembly_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.r_utg.fasta", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}_r_utg_to_hg002_minimap_asm10.bam", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}_r_utg_to_hg002_minimap_asm10.bam.bai", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf_censat_clipped.paf", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf_censat_clipped.paf_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg_assembly_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        # SV calls from censat-clipped r_utg PAF (parity with PGA's `*.fasta.paf_censat_clipped.svs.all.tsv`).
        if config.get("RUN_SV_DEBUGGING"):
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf_censat_clipped.svs.all.tsv", sample_id=SAMPLE_IDS, k=K))
        if config.get("RUN_HAPDIFF"):
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_SVs/hapdiff_{reference}{trf_wc}/hapdiff_phased.vcf.gz", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE"), trf_wc=trf_wc))
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_all_svs.tsv", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE"), trf_wc=trf_wc))
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_PASS.vcf", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE"), trf_wc=trf_wc))
        if config.get("RUN_DIPCALL"):
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_SMVs/dipcall_{reference}/dipcall_hifiasm.dip.vcf.gz", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE")))
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_SMVs/dipcall_{reference}/dipcall_hifiasm.norm_PASS.vcf", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE")))

    if config.get("RUN_HIFIASM_WITHOUT_EC"):
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_noEC/{sample_id}.bp.hap1.p_ctg.gfa", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_noEC/{sample_id}.bp.hap2.p_ctg.gfa", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_noEC/{sample_id}.bp.hap1.p_ctg.fasta", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_noEC/{sample_id}.bp.hap2.p_ctg.fasta", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.hifiasm.fasta", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.hifiasm.both_haps.paf", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.hifiasm.both_haps_assembly_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_noEC/{sample_id}.bp.r_utg.fasta", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.bp.r_utg.fasta.paf", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}_r_utg_to_hg002_minimap_asm10.bam", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}_r_utg_to_hg002_minimap_asm10.bam.bai", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.bp.r_utg.fasta.paf_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.bp.r_utg.fasta.paf_censat_clipped.paf", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.bp.r_utg.fasta.paf_censat_clipped.paf_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.bp.r_utg_assembly_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        if config.get("RUN_HAPDIFF"):
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_SVs_noEC/hapdiff_{reference}{trf_wc}/hapdiff_phased.vcf.gz", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE"), trf_wc=trf_wc))
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_SVs_noEC/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_noEC_all_svs.tsv", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE"), trf_wc=trf_wc))
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_SVs_noEC/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_noEC_PASS.vcf", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE"), trf_wc=trf_wc))
        if config.get("RUN_DIPCALL"):
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_SMVs_noEC/dipcall_{reference}/dipcall_hifiasm_noEC.dip.vcf.gz", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE")))
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_SMVs_noEC/dipcall_{reference}/dipcall_hifiasm_noEC.norm_PASS.vcf", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE")))

    if config.get("RUN_HIFIASM_WITH_HIC_READS"):
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap1.p_ctg.gfa", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap2.p_ctg.gfa", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap1.p_ctg.fasta", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_HiC/{sample_id}.hic_assembly.asm.hic.hap2.p_ctg.fasta", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10.paf_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10.paf_censat_clipped.paf", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10.paf_censat_clipped.paf_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10_assembly_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_HiC_alignment/{sample_id}_hifiasm_to_hg002_minimap_asm10.bam", sample_id=SAMPLE_IDS, k=K))
        if config.get("RUN_HAPDIFF"):
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SVs/hapdiff_{reference}{trf_wc}/hapdiff_phased.vcf.gz", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE"), trf_wc=trf_wc))
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_hic_all_svs.tsv", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE"), trf_wc=trf_wc))
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SVs/hapdiff_{reference}{trf_wc}/hapdiff_hifiasm_hic_PASS.vcf", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE"), trf_wc=trf_wc))
        if config.get("RUN_DIPCALL"):
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SMVs/dipcall_{reference}/dipcall_hifiasm_hic.dip.vcf.gz", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE")))
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_HiC_SMVs/dipcall_{reference}/dipcall_hifiasm_hic.norm_PASS.vcf", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE")))

    if config.get("RUN_SHASTA2"):
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/shasta2/ShastaRun_{shasta2_params}/Assembly.fasta", sample_id=SAMPLE_IDS, k=K, ds=ds, shasta2_params=construct_shasta2_params_str_from_config()))

    if config.get("RUN_SHASTA0"):
        # shasta0 + hapdup is a ds-independent whole-genome baseline (de-novo from raw reads, no
        # haplotype-sampled graph) -> keep it under hs-{k} (no ds), like hifiasm, so diploid_sampling
        # runs reuse the single copy instead of re-running the whole assembly under hs-{k}ds.
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/ShastaRun/Assembly.fasta", sample_id=SAMPLE_IDS, k=K))
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/ShastaRun/reads_to_shasta0_assembly.bam", sample_id=SAMPLE_IDS, k=K))
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/hapdup/hapdup_phased_1.fasta", sample_id=SAMPLE_IDS, k=K))
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/hapdup/hapdup_phased_2.fasta", sample_id=SAMPLE_IDS, k=K))
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/hapdup/hapdup_dual_assembly.fasta", sample_id=SAMPLE_IDS, k=K))
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/hapdup/hapdup_phased_assembly.fasta", sample_id=SAMPLE_IDS, k=K))
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/assembly_alignment/hapdup_phased_assembly_to_hg002.paf", sample_id=SAMPLE_IDS, k=K))
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/assembly_alignment/hapdup_phased_assembly_to_hg002.paf_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K))
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/assembly_alignment/hapdup_dual_assembly_to_hg002.paf", sample_id=SAMPLE_IDS, k=K))
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/assembly_alignment/hapdup_dual_assembly_to_hg002.paf_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K))
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/assembly_alignment/hapdup_dual_assembly_to_hg002.paf_censat_clipped.paf_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K))
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/assembly_alignment/hapdup_phased_assembly_to_hg002.paf_censat_clipped.paf_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K))
        if config.get("RUN_HAPDIFF"):
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_phased.vcf.gz", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE"), trf_wc=trf_wc))
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_PGA_all_svs.tsv", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE"), trf_wc=trf_wc))
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/structural_variants/hapdiff_{reference}{trf_wc}/hapdiff_PGA_PASS.vcf", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE"), trf_wc=trf_wc))
        if config.get("RUN_DIPCALL"):
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/small_variants/dipcall_{reference}/dipcall_shasta0_hapdup.dip.vcf.gz", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE")))
            outputs.extend(expand("results_hs/hs-{k}/{sample_id}/shasta0/small_variants/dipcall_{reference}/dipcall_shasta0_hapdup.norm_PASS.vcf", sample_id=SAMPLE_IDS, k=K, reference=config.get("REFERENCE")))


    # chunking reads and generating subgraph
    if config.get("RUN_GBZ_QUERY"):
        # GBZ DB outputs
        outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.chains", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/graph/{sample_id}/gbz_db/{sample_id}-{k}{ds}-sampled.gbz.db", sample_id=SAMPLE_IDS, k=K, ds=ds))
        # GAF DB outputs
        outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gbwt", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gaf.gz", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gaf.db", sample_id=SAMPLE_IDS, k=K, ds=ds))
        
        if not config.get("RUN_REGIONAL_MODE"):
            # Assemble chunks (per-sample chunk lists from the run_chunk_point_finding checkpoint)
            if config.get("ASSEMBLE_CHUNKS"):
                for _sid in SAMPLE_IDS:
                    checkpoints.run_chunk_point_finding.get(sample_id=_sid, k=K, ds=ds)
                    _chunks = chunks_for(_sid, K, ds)
                    if not _chunks:
                        continue
                    # if config.get("RUN_DEBUGGING"):
                        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.reads_processed.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chunk_id=_chunks))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chunk_id=_chunks))

                    # # Anchors for shasta2
                    # When COMBINE_ANCHORS_PER_CHROMOSOME is on, the shasta2-binary anchors
                    # (-Names.data) are built once per CHROMOSOME from the combined JSON, not
                    # per chunk -- so skip the per-chunk convert here.
                    if (config["RUN_SHASTA2_PER_CHUNK"]["turn_on"]
                            and config["RUN_SHASTA2_PER_CHUNK"]["anchor_type"] == "external"
                            and not config.get("COMBINE_ANCHORS_PER_CHROMOSOME")):
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/anchors_{anchor_length}_mac{min_anchor_coverage}_shasta2/pga_anchors_for_shasta2-Names.data", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chunk_id=_chunks))

                    # Reliability stats across all chunks (per-sample, not per-chunk-id)
                    outputs.extend(expand(get_output_file_name_for_reliability_stats(), sample_id=_sid, k=K, region_id=REGION_ID, ds=ds))
                    # Assemble entire chromosome by combining anchors from assembled chunks
                    if config.get("ASSEMBLE_ENTIRE_CHROMOSOME") and CHROMOSOMES:
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gates/combined_jsons_created.txt", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds))
        
        # REGIONAL MODE outputs
        else:
            # query outputs
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.gaf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.pg.vg", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/query/subgraph.pg.dist", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            
            # anchor generation (with gbz query subgraph or full graph. Depend on config.get("USE_FULL_GRAPH"))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.pkl", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.extended.jsonl", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/params_run.log", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))              
            if config.get("RUN_DEBUGGING"):
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.reads_processed.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
    
    else:
        # vg chunk outputs
        outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.sorted.gaf.gz", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.pg.vg", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.pg.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.gaf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        #--- annotate with refpos ---#
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.gam", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.refpos.gam", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.refpos.gaf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
       
       # Anchor generation with vg chunk index and full graph
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/chunk/subgraph.pg.dist", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.pkl", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.extended.jsonl", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        if config.get("RUN_DEBUGGING"):
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/subgraph.anchors.json.reads_processed.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/params_run.log", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
    
    if not config.get("RUN_REGIONAL_MODE") and config.get("ASSEMBLE_CHUNKS"):
        # When COMBINE_ANCHORS_PER_CHROMOSOME is on, we DON'T assemble each chunk
        # individually -- per-chunk work stops after anchor generation
        # (subgraph.anchors.json.extended.jsonl, requested above). The shasta2
        # assembly + alignment + QC all run per CHROMOSOME on the combined anchors
        # (see the COMBINE_ANCHORS_PER_CHROMOSOME target block below), so skip this
        # entire per-chunk assembly block in that mode.
        if not config.get("ASSEMBLE_ENTIRE_CHROMOSOME") and not config.get("COMBINE_ANCHORS_PER_CHROMOSOME"):
            # Per-sample chunks; the checkpoint produces each sample's TSV.
            for _sid in SAMPLE_IDS:
                checkpoints.run_chunk_point_finding.get(sample_id=_sid, k=K, ds=ds)
                _chunks = chunks_for(_sid, K, ds)
                if not _chunks:
                    continue
                ## Shasta2 assembly (DEFAULT)
                if config["RUN_SHASTA2_PER_CHUNK"]["turn_on"] and config["RUN_SHASTA2_PER_CHUNK"]["anchor_type"] == "default":
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta2_default/ShastaRun/Assembly-Final.fasta", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chunk_id=_chunks))
                    # Shasta2 assembly alignment (with default anchors)
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta2_default_assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta2_default_assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    # analyzePaf stats TSV (Metric/Statistic/Value/Q_value rows)
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta2_default_assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    # Shasta2 assembly alignment bam and bai (with default anchors)
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta2_default_assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.bam", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta2_default_assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.bai", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    # anchors-to-HG002 BED/TSV (from AssemblyDetails-Final.csv; no snarl mapping for default)
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta2_default/anchor_annotations/all_anchors_{asm_preset}.sorted.bed", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    # lassen output (Summary.csv as marker)
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta2_default_assembly_alignment/lassen_{asm_preset}/Summary.csv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))

                ## Shasta2 assembly (PGA ANCHORS)
                elif config["RUN_SHASTA2_PER_CHUNK"]["turn_on"] and config["RUN_SHASTA2_PER_CHUNK"]["anchor_type"] == "external":
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}/ShastaRun/Assembly-Final.fasta", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chunk_id=_chunks))
                    # N50 / size stats of the final assembly GFA
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}/ShastaRun/Assembly-Final.n50.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chunk_id=_chunks))
                    # Shasta2 assembly alignment (with PGA anchors)
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.csv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    # analyzePaf stats TSV (all alignments)
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    # Shasta2 assembly alignment bam and bai (with PGA anchors)
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.bam", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.bai", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    # lassen output (Summary.csv as marker)
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment/lassen_{{asm_preset}}/Summary.csv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    # anchors-to-HG002 BED/TSV (AnchorsFromJson.csv is pulled in as a transitive dep)
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}/anchor_annotations/all_anchors_{{asm_preset}}.sorted.bed", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    # censat clipped PAF and analysePaf stats
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf_analysepaf_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    # Homopolymer-polished assembly, put through the SAME evaluation chain so the
                    # accuracy metrics are directly comparable to the unpolished ones above.
                    if config["RUN_SHASTA2_PER_CHUNK"].get("assembly_polishing"):
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}/ShastaRun/Assembly-Final-hppolished.fasta", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chunk_id=_chunks))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}/ShastaRun/Assembly-Final-hppolished.edits.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chunk_id=_chunks))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment_hppolished/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment_hppolished/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment_hppolished/lassen_{{asm_preset}}/Summary.csv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment_hppolished/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment_hppolished/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf_analysepaf_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                    if config["RUN_SHASTA2_PER_CHUNK"]["intermediate_assembly_stage"]:
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.csv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.bam", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.bai", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                        # censat clipped PAF and analysePaf stats
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/{{sample_id}}_{{region_id}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf_analysepaf_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                        # lassen output on the intermediate-stage assembly (Summary.csv as marker)
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/{{chunk_id}}/shasta2_external_a{anchor_length}_mac{min_anchor_coverage}{_SHASTA2_SUF}_assembly_alignment_{INTERMEDIATE_ASSEMBLY_STAGE}/lassen_{{asm_preset}}/Summary.csv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks))
                
                else:
                    if not config["RUN_SHASTA2_PER_CHUNK"]["turn_on"]:
                        # shasta assembly
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/{sample_id}.subregion.fasta", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chunk_id=_chunks))
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chunk_id=_chunks, p_k_c=P_K_C))
                        # assembly alignment
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks, p_k_c=P_K_C))
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks, p_k_c=P_K_C))
                        # assembly alignment bam and bai
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.bam", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks, p_k_c=P_K_C))
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.bai", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks, p_k_c=P_K_C))
                        # # lassen output (Summary.csv as marker)
                        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/lassen_{asm_preset}/Summary.csv", sample_id=_sid, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=_chunks, p_k_c=P_K_C))
                        # # inconsistent reads summary
                        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_stats/{p_k_c}/inconsistent_reads_summary.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chunk_id=_chunks, p_k_c=P_K_C))
                        # # anchor stats
                        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/extended_anchor_reads_info.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chunk_id=_chunks))
                        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/extended_anchor_stats", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chunk_id=_chunks))
                
            
        # if config.get("RUN_DEBUGGING"):
            # # reliable snarl stats
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/reliable_snarl_stats", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
        
        # Per-chromosome COMBINED shasta2-external assembly + full external downstream
        if (config.get("COMBINE_ANCHORS_PER_CHROMOSOME")
                and config.get("RUN_SHASTA2_PER_CHUNK", {}).get("turn_on")
                and "external" in get_shasta2_anchor_types()):
            _CEXT = (f"shasta2_external_a{get_anchor_length_from_vg_anchors_conf(config['VG_ANCHORS']['conf'])}"
                     f"_mac{config['RUN_SHASTA2_PER_CHUNK']['min_anchor_coverage']}{shasta2_external_suffix(config)}")
            for _sid in SAMPLE_IDS:
                checkpoints.run_chunk_point_finding.get(sample_id=_sid, k=K, ds=ds)
                for chrom in chunks_per_chromosome_for(_sid, K, ds).keys():
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}/ShastaRun/Assembly-Final.fasta", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom))
                    # N50 / size stats of the final assembly GFA
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}/ShastaRun/Assembly-Final.n50.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom))
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.bam", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}_assembly_alignment/lassen_{{asm_preset}}/Summary.csv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}/anchor_annotations/all_anchors_{{asm_preset}}.sorted.bed", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                    # censat-clipped PAF + analysePaf stats (parity with per-chunk external QC)
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf_analysepaf_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                    # Homopolymer-polished combined assembly + the SAME HG002 eval chain, under
                    # {_CEXT}_assembly_alignment_hppolished/ (parity with the per-chunk polish targets).
                    if config.get("RUN_SHASTA2_PER_CHUNK", {}).get("assembly_polishing"):
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}/ShastaRun/Assembly-Final-hppolished.fasta", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}/ShastaRun/Assembly-Final-hppolished.edits.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}_assembly_alignment_hppolished/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}_assembly_alignment_hppolished/lassen_{{asm_preset}}/Summary.csv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}_assembly_alignment_hppolished/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf_analysepaf_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                    # Optional INTERMEDIATE-STAGE (e.g. "E") assembly + the same QC chain, under
                    # {_CEXT}_assembly_alignment_{stage}/ (only when a stage is configured).
                    if config.get("RUN_SHASTA2_PER_CHUNK", {}).get("intermediate_assembly_stage"):
                        _stg = INTERMEDIATE_ASSEMBLY_STAGE
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}/ShastaRun/Assembly-{_stg}-Assembled.fasta", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}/ShastaRun/Assembly-{_stg}-Assembled.n50.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}_assembly_alignment_{_stg}/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}_assembly_alignment_{_stg}/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.bam", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}_assembly_alignment_{_stg}/lassen_{{asm_preset}}/Summary.csv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}_assembly_alignment_{_stg}/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                        outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CEXT}_assembly_alignment_{_stg}/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf_analysepaf_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                # COMBINED N50 pooled over ALL selected chromosomes' external GFAs (one per sample)
                outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{_CEXT}.all_selected_chroms.n50.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds))

        # Per-chromosome COMBINED shasta2-DEFAULT assembly + downstream. No anchor
        # combine/convert (default uses shasta2's own marker anchors); only the combined
        # per-chromosome reads are assembled. Gated by anchor_type including "default".
        if (config.get("COMBINE_ANCHORS_PER_CHROMOSOME")
                and config.get("RUN_SHASTA2_PER_CHUNK", {}).get("turn_on")
                and "default" in get_shasta2_anchor_types()):
            _CDEF = shasta2_default_dir(config)
            for _sid in SAMPLE_IDS:
                checkpoints.run_chunk_point_finding.get(sample_id=_sid, k=K, ds=ds)
                for chrom in chunks_per_chromosome_for(_sid, K, ds).keys():
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CDEF}/ShastaRun/Assembly-Final.fasta", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom))
                    # N50 / size stats of the final assembly GFA
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CDEF}/ShastaRun/Assembly-Final.n50.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom))
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CDEF}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CDEF}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.bam", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CDEF}_assembly_alignment/lassen_{{asm_preset}}/Summary.csv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                    # censat-clipped PAF + analysePaf stats (parity with the external QC)
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CDEF}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                    outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{{chromosome}}/{_CDEF}_assembly_alignment/{{sample_id}}_{{region_id}}_{{chromosome}}_ZOOMED_shasta_to_hg002_minimap_{{asm_preset}}.paf_censat_clipped.paf_analysepaf_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, asm_preset=ASM_PRESET))
                # COMBINED N50 pooled over ALL selected chromosomes' default GFAs (one per sample)
                outputs.extend(expand(f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/combined/{_CDEF}.all_selected_chroms.n50.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds))

        # Per-chromosome SV benchmarking: shasta2_external + shasta2_default (PGA per-chrom
        # assemblies, split hap1/hap2 -> hapdiff) vs hifiasm + sniffles (whole-genome VCFs
        # re-benched per chromosome), all restricted to each chromosome via a per-chrom includebed.
        if (config.get("RUN_PERCHROM_SV_BENCHMARKING")
                and config.get("COMBINE_ANCHORS_PER_CHROMOSOME")
                and config.get("RUN_HAPDIFF")
                and config.get("WHICH_TRUTH_SET_FOR_SVS")):
            # Gate baselines on the config that BUILDS their whole-genome VCF (must match
            # PC_METHODS in pga_sv_benchmark_per_chrom.smk): hifiasm needs RUN_HIFIASM (its
            # hapdiff PASS VCF producer is gated on it), sniffles needs RUN_SNIFFLES. Otherwise
            # rule all would request targets no rule can produce (MissingInputException).
            # The external method identifier is its params-encoded assembly-dir name (matches
            # PC_EXT / PC_EXT_METHOD in pga_sv_benchmark_per_chrom.smk) so each mac/edge/extra_args
            # param set gets its own benchmark dir instead of overwriting.
            _pc_ext = (f"shasta2_external_a{get_anchor_length_from_vg_anchors_conf(config['VG_ANCHORS']['conf'])}"
                       f"_mac{config['RUN_SHASTA2_PER_CHUNK']['min_anchor_coverage']}{shasta2_external_suffix(config)}")
            # params-only tag (drops the "shasta2_external_" prefix) for the params-specific plots
            _pc_ext_tag = _pc_ext[len("shasta2_external_"):]
            _pc_methods = [_pc_ext, "shasta2_default"]
            if config.get("RUN_HIFIASM"):
                _pc_methods.append("hifiasm")
            if config.get("RUN_SNIFFLES"):
                _pc_methods.append("sniffles")
            if config.get("RUN_SHASTA0"):
                _pc_methods.append("shasta0_hapdup")
            for _sid in SAMPLE_IDS:
                checkpoints.run_chunk_point_finding.get(sample_id=_sid, k=K, ds=ds)
                _pc_chroms = list(chunks_per_chromosome_for(_sid, K, ds).keys())
                for chrom in _pc_chroms:
                    for _m in _pc_methods:
                        outputs.extend(expand(
                            "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/{method}_vs_truth/summary.json",
                            sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, method=_m,
                            reference=reference_name, trf_wc=trf_wc, truth_set_name=get_truth_set_label(variant_class="sv"),
                            region_suffix=BENCHMARK_REGION_SUFFIX, bed_suffix=bed_suffix))
                    # per-CHROMOSOME comparison bar plot (F1/Recall/Precision/GT accuracy), params-tagged
                    outputs.extend(expand(
                        f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/benchmarking_per_chrom/{{chromosome}}/truvari{{trf_wc}}/R_{{reference}}_T_{{truth_set_name}}{{region_suffix}}{{bed_suffix}}/bench_with_refine_results_{_pc_ext_tag}.png",
                        sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom,
                        reference=reference_name, trf_wc=trf_wc, truth_set_name=get_truth_set_label(variant_class="sv"),
                        region_suffix=BENCHMARK_REGION_SUFFIX, bed_suffix=bed_suffix))
                    # FN/FP set diffs between method pairs (def-vs-ext, ext-vs-hifiasm, def-vs-hifiasm)
                    _pc_pairs = [("shasta2_default", _pc_ext), (_pc_ext, "hifiasm"), ("shasta2_default", "hifiasm")]
                    for _a, _b in _pc_pairs:
                        if _a in _pc_methods and _b in _pc_methods:
                            outputs.extend(expand(
                                "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/{chromosome}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/diffs/{pair}/diff_summary.tsv",
                                sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, pair=f"{_a}__vs__{_b}",
                                reference=reference_name, trf_wc=trf_wc, truth_set_name=get_truth_set_label(variant_class="sv"),
                                region_suffix=BENCHMARK_REGION_SUFFIX, bed_suffix=bed_suffix))
                # per-sample aggregate table across all chromosomes + methods (numbers only, no combined plot)
                outputs.extend(expand(
                    "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/per_chrom_sv_summary.tsv",
                    sample_id=_sid, k=K, region_id=REGION_ID, ds=ds))
                # COMBINED-across-chromosomes result (only meaningful with >1 chromosome):
                # sum raw TP/FP/FN per method, recompute metrics, plus the combined bar plot.
                if len(_pc_chroms) > 1:
                    outputs.extend(expand(
                        "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking_per_chrom/combined_chroms/combined_sv_summary.tsv",
                        sample_id=_sid, k=K, region_id=REGION_ID, ds=ds))
                    outputs.extend(expand(
                        f"results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/benchmarking_per_chrom/combined_chroms/bench_with_refine_results_{_pc_ext_tag}.png",
                        sample_id=_sid, k=K, region_id=REGION_ID, ds=ds))

        # Stiching outputs (per-sample chunk pairs from the checkpoint)
        if config.get("STITCH_CHUNKS_PER_CHROMOSOME") and CHROMOSOMES_TO_STITCH:
          for _sid in SAMPLE_IDS:
            checkpoints.run_chunk_point_finding.get(sample_id=_sid, k=K, ds=ds)
            for chrom, chunk_pairs in chunk_pairs_per_chromosome_for(_sid, K, ds).items():
                for chunk_id, next_chunk_id in chunk_pairs:
                    # OLD minimizer-based stitching intermediate outputs (rules commented out in stitching_assemblies.smk):
                    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{chunk_id}_{next_chunk_id}_graph_unique_minimizers_for_ovlp_region.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id))
                    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_contigs_minimizers_{chunk_id}.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_contigs_minimizers_{next_chunk_id}.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))

                    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.seqs_{chunk_id}.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.seqs_{next_chunk_id}.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.candidate_contigs_{chunk_id}.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.candidate_contigs_{next_chunk_id}.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))

                    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_chunk_overlaps.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))

                    # NEW anchor-based stitching outputs:
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.gfa", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.anchor_stats.tsv", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))

                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.fasta", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))

                ## Combined stitched assembly per chromosome
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/merged/{p_k_c}/{chromosome}_merged.gfa", sample_id=_sid, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, p_k_c=P_K_C))
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/merged/{p_k_c}/{chromosome}_merged.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, p_k_c=P_K_C))
                # ## Assembly alignment to reference for accuracy assessment
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_MAT_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=chrom, p_k_c=P_K_C))
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_PAT_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=chrom, p_k_c=P_K_C))
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=chrom, p_k_c=P_K_C))

            # Always generate the base whole genome assembly GFA (needed as intermediate for noCensatContigs)
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.noSequence.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            # bam_bai
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta.bam", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            # analysePaf stats
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            # clipped censat PAF and analysePaf stats
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta.paf_censat_clipped.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta.paf_censat_clipped.paf_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            if config.get("RUN_SV_DEBUGGING"):
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta.paf_censat_clipped.svs.all.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.svs.all.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            # coverage stats
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}_assembly_stats.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            # # Combined autosome assembly
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_autosome_assembly_{p_k_c}.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_autosome_assembly_{p_k_c}.noSequence.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_autosome_assembly_{p_k_c}.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            
            #### AFTER REMOVING CENSAT ALIGNED CONTIGS ###
            if config.get("REMOVE_CENSAT_ALIGNED_CONTIGS"):
                # Combined whole genome assembly after removing Censat aligned contigs
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                # bam_bai
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta.bam", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                # analysePaf stats
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))

            if RUN_BENCHMARKING and not config.get("RUN_SVEVAL"):
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/benchmark_q_plots.pdf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                if config.get("RUN_HAPDIFF") and config.get("REFERENCE"):
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/{reference}{trf_wc}_benchmark_hapdiff_sv_comparison.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc))
                    if config.get("WHICH_TRUTH_SET_FOR_SVS"):
                        # If a custom benchmarking region BED is provided, the workflow will generate
                        # an intersection includebed: (truth_benchmark_bed ∩ BENCHMARK_REGION_BED).
                        if config.get("BENCHMARK_REGION_BED") and get_truth_set_bed(reference=get_reference_name(), variant_class="sv"):
                            outputs.extend(expand(
                                "results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/custom_includebed/sv_truthbed_x_regionbed_T_{truth_set_name}.bed",
                                sample_id=SAMPLE_IDS,
                                k=K,
                                region_id=REGION_ID,
                                ds=ds,
                                truth_set_name=get_truth_set_label(variant_class="sv") + BENCHMARK_REGION_SUFFIX,
                            ))
                        ## Truvari bench stats
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/pga_vs_truth/summary.json", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc, truth_set_name=get_truth_set_label(variant_class="sv"), region_suffix=BENCHMARK_REGION_SUFFIX, bed_suffix=bed_suffix))
                        if config.get("RUN_GFASE"):
                            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/pga_gfase_vs_truth/summary.json", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc, truth_set_name=get_truth_set_label(variant_class="sv"), region_suffix=BENCHMARK_REGION_SUFFIX, bed_suffix=bed_suffix))
                            if config.get("RUN_SNIFFLES"):
                                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/sniffles_vs_truth/summary.json", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, reference=reference_name, trf_wc=trf_wc, truth_set_name=get_truth_set_label(variant_class="sv"), region_suffix=BENCHMARK_REGION_SUFFIX, bed_suffix=bed_suffix))
                                if config.get("RUN_CUTESV"):
                                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/truvari/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/cutesv_vs_truth/summary.json", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="sv"), region_suffix=BENCHMARK_REGION_SUFFIX, bed_suffix=bed_suffix))
                                    ##### BENCH RESULTS WITH ALL SV CALLS #####
                                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/bench_results.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc, truth_set_name=get_truth_set_label(variant_class="sv"), region_suffix=BENCHMARK_REGION_SUFFIX, bed_suffix=bed_suffix))
                                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/bench_with_refine_results.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc, truth_set_name=get_truth_set_label(variant_class="sv"), region_suffix=BENCHMARK_REGION_SUFFIX, bed_suffix=bed_suffix))

                        ## Truvari bench results plots (without gfase)
                        else:
                            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/bench_results_without_gfase.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc, truth_set_name=get_truth_set_label(variant_class="sv"), region_suffix=BENCHMARK_REGION_SUFFIX, bed_suffix=bed_suffix))
                            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{region_suffix}{bed_suffix}/bench_with_refine_results_without_gfase.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc, truth_set_name=get_truth_set_label(variant_class="sv"), region_suffix=BENCHMARK_REGION_SUFFIX, bed_suffix=bed_suffix))

                        # ## Truvari FN/FP diffs vs other assemblers
                        # if config.get("RUN_SHASTA0"):
                        #     if config.get("RUN_GFASE"):
                        #         outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_gfase_diff_summary.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc, truth_set_name=get_truth_set_label(variant_class="sv"), bed_suffix=bed_suffix))
                        #     else:
                        #         outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/diffs/pga_diff_summary.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc, truth_set_name=get_truth_set_label(variant_class="sv"), bed_suffix=bed_suffix))

                        # ## Truvari bench results after refine
                        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari/R_{reference}_T_{truth_set_name}/pga_vs_truth/summary_refine.json", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=config.get("REFERENCE"), truth_set_name=get_truth_set_label(variant_class="sv")))
                    
                if config.get("RUN_DIPCALL") and config.get("REFERENCE") and config.get("WHICH_TRUTH_SET_FOR_SMALL_VARS"):
                    # hap.py results
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/very_high_confidence.bed", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="smallvars")))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/pga_vs_truth/pga_vs_truth.summary.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="smallvars")))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/hifiasm_hic_vs_truth/hifiasm_hic_vs_truth.summary.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="smallvars")))
                    if config.get("RUN_GFASE"):
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/pga_gfase_vs_truth/pga_gfase_vs_truth.summary.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="smallvars")))
                    if config.get("RUN_SHASTA0"):
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/shasta0_hapdup_vs_truth/shasta0_hapdup_vs_truth.summary.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="smallvars")))
                    
                    # Extract FP and FN variants
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/pga_vs_truth/pga_vs_truth.FP.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="smallvars")))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/hifiasm_hic_vs_truth/hifiasm_hic_vs_truth.FP.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="smallvars")))
                    if config.get("RUN_GFASE"):
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/pga_gfase_vs_truth/pga_gfase_vs_truth.FP.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="smallvars")))
                    if config.get("RUN_SHASTA0"):
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/shasta0_hapdup_vs_truth/shasta0_hapdup_vs_truth.FP.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="smallvars")))

            if RUN_BENCHMARKING and config.get("RUN_SVEVAL"):
                if config.get("RUN_HAPDIFF") and config.get("REFERENCE"):
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/sveval_out-evalResults.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="sv"), eval_method=config.get("SVEVAL")["eval"], bed_suffix=bed_suffix))
                    if config.get("RUN_GFASE"):
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/sveval_out-evalResults.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="sv"), eval_method=config.get("SVEVAL")["eval"], bed_suffix=bed_suffix))
                        if config.get("RUN_SNIFFLES"):
                            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/sveval_out-evalResults.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="sv"), eval_method=config.get("SVEVAL")["eval"], bed_suffix=bed_suffix))
                            if config.get("RUN_CUTESV"):
                                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/cutesv_vs_truth/sveval_out-evalResults.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="sv"), eval_method=config.get("SVEVAL")["eval"], bed_suffix=bed_suffix))
                                ##### SVEVAL RESULTS WITH ALL SV CALLS #####
                                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/sveval_results.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=get_truth_set_label(variant_class="sv"), eval_method=config.get("SVEVAL")["eval"], bed_suffix=bed_suffix))


            # Combined autosome assembly
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_autosome_assembly_{p_k_c}.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))

            if config.get("GENERATE_PSEUDOHAPLOTYPES"):
                ## Pseudohaplotypes
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap1.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap2.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                # Call SVs using PGA pseudohaplotypes
                if config.get("RUN_HAPDIFF") and config.get("REFERENCE"):
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}/hapdiff_phased.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}/hapdiff_PGA_all_svs.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}/hapdiff_PGA_PASS.vcf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc))
                # Call small variants using PGA pseudohaplotypes
                if config.get("RUN_DIPCALL") and config.get("REFERENCE"):
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}/dipcall_PGA.dip.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}/dipcall_PGA.norm_PASS.vcf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name))

                ## QC outputs
                if config.get("RUN_QC_WF"):
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/QC/{p_k_c}/assembly_stats.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/QC/{p_k_c}/n50_stats.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))

            if config.get("RUN_GFASE"):
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/combined_merged_assembly_hic_to_assembly.sorted_by_read.bam", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/phase_0.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/phase_1.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_output/unphased.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))                
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/{p_k_c}_asm_all.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                # clipped censat PAF and analysePaf stats
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.paf_censat_clipped.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.paf_censat_clipped.paf_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                # # alignment BAM and BAI
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.bam", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                if config.get("RUN_SV_DEBUGGING"):
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.paf_censat_clipped.svs.all.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                
                # assembly coverage stats
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/coverage_stats/{p_k_c}_asm_all_to_hg002_minimap_asm10_assembly_stats.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                # some n50 stats
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/gfase_asm_n50_stats.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))

                # ## Pseudohaplotypes
                # if config.get("GENERATE_PSEUDOHAPLOTYPES"):
                #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/pseudohaps/{p_k_c}_pga_gfase_hap1.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/pseudohaps/{p_k_c}_pga_gfase_hap2.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                
                # Call SVs using GFASE assemblies
                if config.get("RUN_HAPDIFF") and config.get("REFERENCE"):
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}_gfase/hapdiff_phased.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}_gfase/hapdiff_PGA_gfase_all_svs.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}_gfase/hapdiff_PGA_gfase_PASS.vcf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc))
                if config.get("RUN_DIPCALL") and config.get("REFERENCE"):
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}_gfase/dipcall_PGA_gfase.dip.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall_{reference}/{p_k_c}_gfase/dipcall_PGA_gfase.norm_PASS.vcf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name))

        ######################################################################
        # ---- Investigation outputs (anchor annotations + tubemap chunks) ----
        ######################################################################
        if config.get("RUN_INVESTIGATIONS"):
            # # Anchor BED on HG002 and CHM13
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.sorted.bed", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.CHM13.sorted.bed", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))

            # sequenceTubeMap chunks for investigation regions
            if config.get("INVESTIGATION_REGIONS"):
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/investigations/tubemap/sv_investigation_regions.bed", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))



        # Shasta assembly per chromosome
        if config.get("ASSEMBLE_ENTIRE_CHROMOSOME") and CHROMOSOMES:
            # chromosome shasta assembly
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/shasta/ShastaRun_{p_k_c}/Assembly.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            # # chromosome assembly alignment
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_MAT_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_MAT_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_PAT_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_PAT_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            # # Anchor stats quick
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stats/{chromosome}_{p_k_c}_anchor_stats_quick.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stats/{chromosome}_{p_k_c}_anchor_types.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
        
            # Combined shasta assembly per chromosome to a whole genome assembly GFA
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_assembly_{p_k_c}.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))

        # # Hifiasm assembly per chromosome
        # if config.get("RUN_HIFIASM") and CHROMOSOMES:
        #     # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
            
        #     # r_utg hifiasm chromosome assembly
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/{sample_id}.{asm_preset}.hifiasm.r_utg.chromosome.fasta", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # r_utg hifiasm chromosome assembly GFA
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/{sample_id}.{asm_preset}.hifiasm.r_utg.chromosome.gfa", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))

        #     # overlap resolved outputs
        #     # MAT
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.ovlp_resolved.paf", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.ovlp_resolved.csv", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # PAT
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.ovlp_resolved.paf", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.ovlp_resolved.csv", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # both to both
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.ovlp_resolved.paf", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.ovlp_resolved.csv", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))

        # # Hifiasm assembly per chromosome
        # if config.get("RUN_HIFIASM_WITHOUT_EC") and CHROMOSOMES:
        #     # TODO: Write the rules for this!!!!
        #     # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
            
        #     # r_utg hifiasm chromosome assembly
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes_noEC/{chromosome}/{sample_id}.{asm_preset}.hifiasm.r_utg.chromosome.fasta", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # r_utg hifiasm chromosome assembly GFA
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes_noEC/{chromosome}/{sample_id}.{asm_preset}.hifiasm.r_utg.chromosome.gfa", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))

        #     # overlap resolved outputs
        #     # MAT
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes_noEC/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.ovlp_resolved.paf", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes_noEC/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.ovlp_resolved.csv", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # PAT
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes_noEC/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.ovlp_resolved.paf", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes_noEC/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.ovlp_resolved.csv", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     # both to both
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes_noEC/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.ovlp_resolved.paf", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/hifiasm_chromosomes_noEC/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.ovlp_resolved.csv", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))


    else:
        if config.get("RUN_REGIONAL_MODE"):
            # shasta assembly
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/{sample_id}.subregion.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/ShastaRun/Assembly.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))        
            # anchor stats (only in regional mode)
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/extended_anchor_reads_info.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/extended_anchor_stats", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            # assembly alignment
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
            #--- displayPaf
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}_displayPaf.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        
        # if config.get("RUN_DEBUGGING"):
        #     # reliable snarl stats
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/reliable_snarl_stats", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        #     #--- debugging files
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/debugging/{region_id}_nodes_info.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/debugging/{region_id}_read_traversals.zip", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/debugging/{region_id}_snarls.bandage.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        

        # #--- hifiasm
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.coords.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        
        # # #---- hifiasm hap1 and hap2 assemblies ----#
        # # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.subregion.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        # # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_hifiasm_subregion_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        # # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_hifiasm_subregion_to_hg002_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        
        # #--- hifiasm r_utg assembly ----#
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.r_utg.subregion.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds)) 
        # # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_alignment/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}_displayPaf.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        
        # #--- shasta to hifiasm alignment
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta_to_hifiasm_alignment/{sample_id}_{region_id}_shasta_to_hifiasm_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        # # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta_to_hifiasm_alignment/{sample_id}_{region_id}_shasta_to_hifiasm_{asm_preset}_alignment_plots.pdf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))

        # #---- workflow runlog ----#
        # if config.get("RUN_REGIONAL_MODE"):
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/pga_run.log", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))

    # (HIFIASM / HIFIASM_WITHOUT_EC / HIFIASM_WITH_HIC_READS / SHASTA2 / SHASTA0
    # blocks were moved above the RUN_GBZ_QUERY chunking section so they are
    # collected before any checkpoint short-circuits get_final_targets.)

    return outputs
