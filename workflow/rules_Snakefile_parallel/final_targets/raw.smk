def get_final_targets(wildcards=None):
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
            # Assemble chunks
            if config.get("ASSEMBLE_CHUNKS") and CHUNKS:
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
                    # Stitch assembled chunks
                    if config.get("STITCH_CHUNKS_PER_CHROMOSOME") and CHROMOSOMES:
                        # Stitch shasta assemblies of chunks for each chromosome
                        pass
                        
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
        # shasta assembly
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/{sample_id}.subregion.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS, p_k_c=P_K_C))
        # assembly alignment
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=CHUNKS, p_k_c=P_K_C))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=CHUNKS, p_k_c=P_K_C))
        # assembly alignment bam and bai
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.bam", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=CHUNKS, p_k_c=P_K_C))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.bai", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chunk_id=CHUNKS, p_k_c=P_K_C))
        # inconsistent reads summary
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/assembly_stats/{p_k_c}/inconsistent_reads_summary.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS, p_k_c=P_K_C))
        # # anchor stats
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/extended_anchor_reads_info.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/extended_anchor_stats", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
        
        if config.get("RUN_DEBUGGING"):
            # reliable snarl stats
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/reliable_snarl_stats", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
            #--- debugging files
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/debugging/{region_id}_nodes_info.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/debugging/{region_id}_read_traversals.zip", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/debugging/{region_id}_snarls.bandage.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chunk_id=CHUNKS))
        
        # Stiching outputs
        if config.get("STITCH_CHUNKS_PER_CHROMOSOME") and CHROMOSOMES:
            for chrom, chunk_pairs in chunk_pairs_per_chromosome.items():
                for chunk_id, next_chunk_id in chunk_pairs:
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{chunk_id}_{next_chunk_id}_graph_unique_minimizers_for_ovlp_region.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_contigs_minimizers_{chunk_id}.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_contigs_minimizers_{next_chunk_id}.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{chunk_id}.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{next_chunk_id}.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{chunk_id}.meta.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_candidate_paths_{next_chunk_id}.meta.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    
                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_chunk_overlaps.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))
                    # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_filtered_paths_overlap_plot.png", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))

                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.gfa", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))

                    outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stitched/{p_k_c}/{chunk_id}_{next_chunk_id}_stitched_assembly.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=chrom, chunk_id=chunk_id, next_chunk_id=next_chunk_id, p_k_c=P_K_C))

        # Shasta assembly per chromosome
        if config.get("ASSEMBLE_ENTIRE_CHROMOSOME") and CHROMOSOMES:
            # chromosome shasta assembly
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/shasta/ShastaRun_{p_k_c}/Assembly.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            # chromosome assembly alignment
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_MAT_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_MAT_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_PAT_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_PAT_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{p_k_c}/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            # Anchor stats quick
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stats/{chromosome}_{p_k_c}_anchor_stats_quick.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/stats/{chromosome}_{p_k_c}_anchor_types.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds, chromosome=CHROMOSOMES, p_k_c=P_K_C))
        
        # Hifiasm assembly per chromosome
        if config.get("RUN_HIFIASM") and CHROMOSOMES:
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
            # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
            # overlap resolved outputs
            # MAT
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/hifiasm_assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.ovlp_resolved.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/hifiasm_assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_MAT_minimap_{asm_preset}.ovlp_resolved.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
            # PAT
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/hifiasm_assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.ovlp_resolved.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/hifiasm_assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_PAT_minimap_{asm_preset}.ovlp_resolved.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
            # both to both
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/hifiasm_assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.ovlp_resolved.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/{chromosome}/hifiasm_assembly_alignment/{sample_id}_{chromosome}_r_utg_hifiasm_chromosome_to_hg002_minimap_{asm_preset}.ovlp_resolved.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds, chromosome=CHROMOSOMES))

    
    else:
        # shasta assembly
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/{sample_id}.subregion.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/shasta/ShastaRun/Assembly.fasta", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        
        # anchor stats (only in regional mode)
        if config.get("RUN_REGIONAL_MODE"):
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/anchors/extended_anchor_reads_info.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/extended_anchor_stats", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        
        if config.get("RUN_DEBUGGING"):
            # reliable snarl stats
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/reliable_snarl_stats", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            #--- debugging files
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/debugging/{region_id}_nodes_info.tsv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/debugging/{region_id}_read_traversals.zip", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/debugging/{region_id}_snarls.bandage.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, ds=ds))
        
        # #--- displayPaf
        # outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}_displayPaf.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        
        # assembly alignment
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.paf", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/assembly_alignment/{sample_id}_{region_id}_ZOOMED_shasta_to_hg002_minimap_{asm_preset}.csv", sample_id=SAMPLE_IDS, k=K, region_id=REGION_ID, asm_preset=ASM_PRESET, ds=ds))
        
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

    return outputs
