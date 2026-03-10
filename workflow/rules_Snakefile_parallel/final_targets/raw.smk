def get_final_targets(wildcards=None):
    outputs = []
    outputs.extend(expand("results_hs/alignment_hg002v1_1/{sample_id}/{sample_id}_to_HG002_minimap.bam", sample_id=SAMPLE_IDS))

    # Calculate trf_wc once
    reference_name = config.get("REFERENCE", "")
    trf_bed_defined = get_reference_trf_bed_for_hapdiff(reference_name) if reference_name else False
    trf_wc = "_trf" if trf_bed_defined and trf_bed_defined else ""
    bed_suffix = BED_SUFFIX
    
    # outputs.extend(expand("results/reads/{sample_id}.fasta", sample_id=SAMPLE_IDS))
    outputs.extend(expand("results_hs/alignment_{reference}/{sample_id}/{sample_id}_to_{reference}_minimap.bam", sample_id=SAMPLE_IDS, reference=reference_name))
    if config.get("RUN_SNIFFLES"):
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles.sniffles.vcf", sample_id=SAMPLE_IDS, k=K, ds=ds, reference=reference_name, trf_wc=trf_wc))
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
    outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.snarls", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.withzip.min", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.zipcodes", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/{sample_id}.gaf.zst", sample_id=SAMPLE_IDS, k=K, ds=ds))
    outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.gaf", sample_id=SAMPLE_IDS, k=K, ds=ds))
    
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
            # Assemble chunks
            if config.get("ASSEMBLE_CHUNKS") and CHUNKS:
                # if config.get("RUN_DEBUGGING"):
                    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.reads_processed.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
                # Reliability stats across all chunks
                outputs.extend(expand(get_output_file_name_for_reliability_stats(), sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
                # Assemble entire chromosome by combining anchors from assembled chunks
                if config.get("ASSEMBLE_ENTIRE_CHROMOSOME") and CHROMOSOMES:
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gates/combined_jsons_created.txt", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        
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
    
    if not config.get("RUN_REGIONAL_MODE") and config.get("ASSEMBLE_CHUNKS") and CHUNKS:
        if not config.get("ASSEMBLE_ENTIRE_CHROMOSOME"):
            # shasta assembly
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/{sample_id}.subregion.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS, p_k_c=P_K_C))
            # # assembly alignment
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=CHUNKS, p_k_c=P_K_C))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=CHUNKS, p_k_c=P_K_C))
            # # assembly alignment bam and bai
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.bam", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=CHUNKS, p_k_c=P_K_C))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.bai", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=CHUNKS, p_k_c=P_K_C))
            # # inconsistent reads summary
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_stats/{p_k_c}/inconsistent_reads_summary.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS, p_k_c=P_K_C))
            # # anchor stats
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/extended_anchor_reads_info.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/extended_anchor_stats", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
            
        # if config.get("RUN_DEBUGGING"):
            # # reliable snarl stats
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/reliable_snarl_stats", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
        
        # Stiching outputs
        if config.get("STITCH_CHUNKS_PER_CHROMOSOME") and CHROMOSOMES_TO_STITCH:
            for chrom, chunk_pairs in chunk_pairs_per_chromosome.items():
                for chunk_id, next_chunk_id in chunk_pairs:
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{chunk_id}_{next_chunk_id}_graph_unique_minimizers_for_ovlp_region.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_contigs_minimizers_{chunk_id}.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_contigs_minimizers_{next_chunk_id}.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.seqs_{chunk_id}.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.seqs_{next_chunk_id}.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.candidate_contigs_{chunk_id}.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths.candidate_contigs_{next_chunk_id}.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_chunk_overlaps.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))

                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))

                    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))

                ## Combined stitched assembly per chromosome
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/merged/{p_k_c}/{chromosome}_merged.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, p_k_c=P_K_C))
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/merged/{p_k_c}/{chromosome}_merged.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, p_k_c=P_K_C))
                # ## Assembly alignment to reference for accuracy assessment
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_MAT_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=chrom, p_k_c=P_K_C))
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_PAT_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=chrom, p_k_c=P_K_C))
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=chrom, p_k_c=P_K_C))

            # Always generate the base whole genome assembly GFA (needed as intermediate for noCensatContigs)
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.noSequence.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            # # bam_bai
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta.bam", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            # analysePaf stats
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            # coverage stats
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}_assembly_stats.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            # # Combined autosome assembly
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_autosome_assembly_{p_k_c}.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_autosome_assembly_{p_k_c}.noSequence.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_autosome_assembly_{p_k_c}.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            
            #### WITHOUT REMOVING CENSAT ALIGNED CONTIGS ###
            # if not config.get("REMOVE_CENSAT_ALIGNED_CONTIGS"):                
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta_pafAnalyzer.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                # # pafAnalyzer qplots
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta_pafAnalyzer_qplots.pdf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
            
            #### AFTER REMOVING CENSAT ALIGNED CONTIGS ###
            if config.get("REMOVE_CENSAT_ALIGNED_CONTIGS"):
                # Combined whole genome assembly after removing Censat aligned contigs
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                # # bam_bai
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta.bam", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                # analysePaf stats
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                # # pafAnalyzer stats
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta_pafAnalyzer.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                # # pafAnalyzer qplots
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta_pafAnalyzer_qplots.pdf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))


            if RUN_BENCHMARKING and not config.get("RUN_SVEVAL"):
                # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/benchmark_q_plots.pdf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
                if config.get("RUN_HAPDIFF") and config.get("REFERENCE"):
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/{reference}{trf_wc}_benchmark_hapdiff_sv_comparison.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc))
                    if config.get("WHICH_TRUTH_SET_FOR_SVS"):
                        ## Truvari bench stats
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/summary.json", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SVS"), bed_suffix=bed_suffix))
                        if config.get("RUN_GFASE"):
                            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/summary.json", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SVS"), bed_suffix=bed_suffix))
                            if config.get("RUN_SNIFFLES"):
                                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/summary.json", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, reference=reference_name, trf_wc=trf_wc, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SVS"), bed_suffix=bed_suffix))
                                if config.get("RUN_CUTESV"):
                                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/truvari/R_{reference}_T_{truth_set_name}{bed_suffix}/cutesv_vs_truth/summary.json", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, reference=reference_name, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SVS"), bed_suffix=bed_suffix))
                                    ##### BENCH RESULTS WITH ALL SV CALLS #####
                                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/bench_results.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SVS"), bed_suffix=bed_suffix))
                                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/bench_with_refine_results.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SVS"), bed_suffix=bed_suffix))

                        ## Truvari bench results plots
                        else:
                            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari{trf_wc}/R_{reference}_T_{truth_set_name}{bed_suffix}/bench_results_without_gfase.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, trf_wc=trf_wc, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SVS"), bed_suffix=bed_suffix))

                        # ## Truvari bench results after refine
                        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/truvari/R_{reference}_T_{truth_set_name}/pga_vs_truth/summary_refine.json", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=config.get("REFERENCE"), truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SVS")))
                    
                if config.get("RUN_DIPCALL") and config.get("REFERENCE") and config.get("WHICH_TRUTH_SET_FOR_SMALL_VARS"):
                    # hap.py results
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/very_high_confidence.bed", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SMALL_VARS")))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/pga_vs_truth/pga_vs_truth.summary.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SMALL_VARS")))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/hifiasm_hic_vs_truth/hifiasm_hic_vs_truth.summary.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SMALL_VARS")))
                    if config.get("RUN_GFASE"):
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/pga_gfase_vs_truth/pga_gfase_vs_truth.summary.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SMALL_VARS")))
                    
                    # Extract FP and FN variants
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/happy/R_{reference}_T_{truth_set_name}/pga_vs_truth/pga_vs_truth.FP.vcf.gz", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SMALL_VARS")))


            if RUN_BENCHMARKING and config.get("RUN_SVEVAL"):
                if config.get("RUN_HAPDIFF") and config.get("REFERENCE"):
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_vs_truth/sveval_out-evalResults.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SVS"), eval_method=config.get("SVEVAL")["eval"], bed_suffix=bed_suffix))
                    if config.get("RUN_GFASE"):
                        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/pga_gfase_vs_truth/sveval_out-evalResults.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SVS"), eval_method=config.get("SVEVAL")["eval"], bed_suffix=bed_suffix))
                        if config.get("RUN_SNIFFLES"):
                            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/sniffles/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/sniffles_vs_truth/sveval_out-evalResults.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, reference=reference_name, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SVS"), eval_method=config.get("SVEVAL")["eval"], bed_suffix=bed_suffix))
                            if config.get("RUN_CUTESV"):
                                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/cuteSV/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/cutesv_vs_truth/sveval_out-evalResults.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, reference=reference_name, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SVS"), eval_method=config.get("SVEVAL")["eval"], bed_suffix=bed_suffix))
                                ##### SVEVAL RESULTS WITH ALL SV CALLS #####
                                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/sveval_{eval_method}/R_{reference}_T_{truth_set_name}{bed_suffix}/sveval_results.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C, reference=reference_name, truth_set_name=config.get("WHICH_TRUTH_SET_FOR_SVS"), eval_method=config.get("SVEVAL")["eval"], bed_suffix=bed_suffix))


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
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/gfase/{p_k_c}/asm_alignment/{p_k_c}_asm_all_to_hg002_minimap_asm10.bam", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, p_k_c=P_K_C))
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
            # #--- displayPaf
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}_displayPaf.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        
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

    if config.get("RUN_HIFIASM"):
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap1.p_ctg.gfa", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap2.p_ctg.gfa", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap1.p_ctg.fasta", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.hap2.p_ctg.fasta", sample_id=SAMPLE_IDS, k=K)),
        # This is both pseudohaplotypes combined
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.fasta", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps.paf", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.hifiasm.both_haps_assembly_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        # This is both pseudohaplotypes combined aligned to the reference (NOT VERY USEFUL IN GENERAL)
        # outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}_hifiasm_to_hg002_minimap_{asm_preset}.bam", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET)),
        # outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}_hifiasm_to_hg002_minimap_{asm_preset}.bam.bai", sample_id=SAMPLE_IDS, k=K, asm_preset=ASM_PRESET)),
        
        # Convert r_utg gfa to fasta
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm/{sample_id}.bp.r_utg.fasta", sample_id=SAMPLE_IDS, k=K)),
        # Align r_utg fasta to the reference
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}_r_utg_to_hg002_minimap_asm10.bam", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}_r_utg_to_hg002_minimap_asm10.bam.bai", sample_id=SAMPLE_IDS, k=K)),
        # Stats for the r_utg paf analysed with analysePaf
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        # Assembly coverage stats
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg_assembly_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        # outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf_pafAnalyzer.csv", sample_id=SAMPLE_IDS, k=K)),
        # Generate Structural Variants VCF using HapDiff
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
        # This is both pseudohaplotypes combined
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.hifiasm.fasta", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.hifiasm.both_haps.paf", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.hifiasm.both_haps_assembly_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        # Convert r_utg gfa to fasta
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_noEC/{sample_id}.bp.r_utg.fasta", sample_id=SAMPLE_IDS, k=K)),
        # Align r_utg fasta to the reference
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.bp.r_utg.fasta.paf", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}_r_utg_to_hg002_minimap_asm10.bam", sample_id=SAMPLE_IDS, k=K)),
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}_r_utg_to_hg002_minimap_asm10.bam.bai", sample_id=SAMPLE_IDS, k=K)),
        # Stats for the r_utg paf analysed with analysePaf
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.bp.r_utg.fasta.paf_analysepaf_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        # Assembly coverage stats
        outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.bp.r_utg_assembly_stats.tsv", sample_id=SAMPLE_IDS, k=K)),
        # outputs.extend(expand("results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.bp.r_utg.fasta.paf_pafAnalyzer.csv", sample_id=SAMPLE_IDS, k=K)),
        # Generate Structural Variants VCF using HapDiff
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
        # Assembly coverage stats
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
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/shasta0/ShastaRun/Assembly.fasta", sample_id=SAMPLE_IDS, k=K, ds=ds))
    
    
    return outputs
