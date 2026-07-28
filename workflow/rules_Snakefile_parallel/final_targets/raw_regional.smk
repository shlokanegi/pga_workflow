def get_final_targets(wildcards):
    outputs = []
    # outputs.extend(expand("results/reads/{sample_id}.fasta", sample_id=SAMPLE_IDS))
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
    outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.snarls", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.withzip.min", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.zipcodes", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/{sample_id}.gaf.zst", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.gaf", sample_id=SAMPLE_IDS, k=K, ds=ds))
    
    # chunking reads and generatingsubgraph
    if config.get("RUN_GBZ_QUERY"):
        # GBZ DB outputs
        outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.chains", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/graph/{sample_id}/gbz_db/{sample_id}-{k}{ds}-sampled.gbz.db", sample_id=SAMPLE_IDS, k=K, ds=ds))
        # GAF DB outputs
        outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gbwt", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gaf.gz", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gaf.db", sample_id=SAMPLE_IDS, k=K, ds=ds))
        
        if not config.get("RUN_REGIONAL_MODE"):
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
    
        
    if config.get("RUN_REGIONAL_MODE"):
        # # shasta assembly
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/{sample_id}.subregion.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/ShastaRun/Assembly.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        
        # # anchor stats
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/extended_anchor_reads_info.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/extended_anchor_stats", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        
        # if config.get("RUN_DEBUGGING"):
        #     # reliable snarl stats
        #     outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/reliable_snarl_stats", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            # #--- debugging files
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/debugging/{region_id}_nodes_info.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/debugging/{region_id}_read_traversals.zip", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/debugging/{region_id}_snarls.bandage.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        
        # #--- displayPaf
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}_displayPaf.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        
        # # assembly alignment
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        # # bam_bai
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.bam", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))

        if config.get("GENERATE_PSEUDOHAPLOTYPES"):
            # assembly evaluation
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/pseudohaps/{sample_id}_{region_id}_pga_regional_assembly_{asm_preset}_switch_errors.txt", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        # small variants dipcall outputs
        if config.get("RUN_DIPCALL"):
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/pga_regional/pga.dip.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        if config.get("RUN_HAPDIFF"):
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff/pga_regional/hapdiff_unphased.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        
    if config.get("RUN_REGIONAL_MODE") and config.get("RUN_HIFIASM"):
        # #--- hifiasm
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/hg002.chunked.{asm_preset}.for_hifiasm.coords.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        
        # # #---- hifiasm hap1 and hap2 assemblies ----#
        # # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.subregion.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        # # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_hifiasm_subregion_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        # # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_hifiasm_subregion_to_hg002_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        
        #--- hifiasm r_utg assembly ----#
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}.{asm_preset}.hifiasm.r_utg.subregion.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_assembly/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds)) 
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/hifiasm_alignment/{sample_id}_{region_id}_r_utg_hifiasm_subregion_to_hg002_minimap_{asm_preset}_displayPaf.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        
        # #--- shasta to hifiasm alignment
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta_to_hifiasm_alignment/{sample_id}_{region_id}_shasta_to_hifiasm_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        # # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta_to_hifiasm_alignment/{sample_id}_{region_id}_shasta_to_hifiasm_{asm_preset}_alignment_plots.pdf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))

    #---- workflow runlog ----#
    if config.get("RUN_REGIONAL_MODE"):
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/pga_run.log", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))


    #### Digenie
    if config.get("RUN_REGIONAL_MODE") and config.get("RUN_DIPGENIE"):
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_illumina_subregion.fastq.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        if config["DIPGENIE"]["graph"] == "hs":
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/subgraph.gfa.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_dipgenie_haplotype.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_dipgenie_assembly_to_chunked_reference_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/{sample_id}_{region_id}_dipgenie_alignment_{asm_preset}_switch_errors.txt", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
            if config.get("RUN_DIPCALL"):
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/dipgenie/dipgenie.dip.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            if config.get("RUN_HAPDIFF"):
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff/dipgenie/hapdiff_unphased.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))

        elif config["DIPGENIE"]["graph"] == "v2":
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv2/subgraph.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv2/{sample_id}_{region_id}_dipgenie_haplotype.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv2/{sample_id}_{region_id}_dipgenie_assembly_with_v2_subgraph_to_chunked_reference_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        
        elif config["DIPGENIE"]["graph"] == "v1":
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv1/subgraph.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv1/{sample_id}_{region_id}_dipgenie_haplotype.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/dipgenie/hprcv1/{sample_id}_{region_id}_dipgenie_assembly_with_v1_subgraph_to_chunked_reference_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))


    if config.get("RUN_REGIONAL_MODE") and config.get("RUN_VG_HAPLOTYPES"):
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/subgraph.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/vg_haplotypes/{sample_id}_{region_id}_vg_haplotypes_{asm_preset}_switch_errors.txt", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        if config.get("RUN_DIPCALL"):
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/dipcall/vg_haplotypes/vg_haplotypes.dip.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        if config.get("RUN_HAPDIFF"):
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff/vg_haplotypes/hapdiff_unphased.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
    
    ## Benchmarking
    if config.get("RUN_BENCHMARKING") and config.get("RUN_REGIONAL_MODE") and config.get("RUN_DIPGENIE") and config.get("RUN_VG_HAPLOTYPES"):
        # benchmark BED
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{sample_id}_{region_id}_benchmark.bed", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{sample_id}_{region_id}_callable.bed", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        # non-homopolymer benchmark BED
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{sample_id}_{region_id}_benchmark.nohompol.bed", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        if config.get("RUN_DIPCALL"):
            # hap.py results
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/dipgenie_vs_truth/dipgenie_vs_truth.summary.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/pga_vs_truth/pga_vs_truth.summary.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/vg_haplotypes_vs_truth/vg_haplotypes_vs_truth.summary.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            # non-homopolymer hap.py results
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/dipgenie_vs_truth_nohompol/dipgenie_vs_truth.summary.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/pga_vs_truth_nohompol/pga_vs_truth.summary.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/vg_haplotypes_vs_truth_nohompol/vg_haplotypes_vs_truth.summary.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            # benchmarking metrics plot
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/benchmarking_metrics.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            # non-homopolymer benchmarking metrics plot
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/small_variants/benchmarking/benchmarking_metrics_nohompol.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        if config.get("RUN_HAPDIFF"):
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/benchmarking/truvari/bench_results.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
    return outputs
