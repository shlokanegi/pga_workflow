def get_final_targets(wildcards=None):
    outputs = []
    TRF_WC = "_trf" if config.get("TRF_BED") else ""
    REFERENCE = config.get("REFERENCE", "")

    if config.get("GET_PERSONALIZED_PANGENOME_ALIGNMENTS", False):
        # FASTA + index (needed for assembly downstream)
        outputs.extend(expand("results/reads/{sample_id}.fasta", sample_id=SAMPLE_IDS))
        outputs.extend(expand("results/reads/{sample_id}.fasta.fai", sample_id=SAMPLE_IDS))

        # Kmer counts for haplotype sampling
        outputs.extend(expand("results/reads/{sample_id}.kff", sample_id=SAMPLE_IDS))

        # Haplotype-sampled graph + indexes
        outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.gbz", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.dist", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.withzip.min", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.longread.zipcodes", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.pg.vg", sample_id=SAMPLE_IDS, k=K, ds=ds))
        # outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.snarls", sample_id=SAMPLE_IDS, k=K, ds=ds))

        # Chains + GBZ DB (extract_top_level_chains, generate_gbz_db)
        outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.chains", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/graph/{sample_id}/gbz_db/{sample_id}-{k}{ds}-sampled.gbz.db", sample_id=SAMPLE_IDS, k=K, ds=ds))

        # vg giraffe alignment
        outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/{sample_id}.gaf.zst", sample_id=SAMPLE_IDS, k=K, ds=ds))

        # Parsed/filtered GAF
        outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/alignments-combined.processed.gaf", sample_id=SAMPLE_IDS, k=K, ds=ds))

        # GAF sort + GBWT + GAF DB (generate_gaf_db)
        outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gbwt", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gaf.gz", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gaf.db", sample_id=SAMPLE_IDS, k=K, ds=ds))

    if config.get("GET_CHUNKING_FILES", False):
        # Chunking files (once per graph)
        outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.snarl_tree_map.json", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand("results_hs/graph/{sample_id}/{sample_id}-{k}{ds}-sampled.hap_counts.tsv", sample_id=SAMPLE_IDS, k=K, ds=ds))
        outputs.extend(expand(get_output_file_name_for_chunking_tsv(), sample_id=SAMPLE_IDS, k=K, ds=ds))

    if config.get("RUN_PGA", False):
        # PGA outputs (per-sample chunk lists)
        for sid in SAMPLE_IDS:
            for chunk_id in CHUNKS_PER_SAMPLE[sid]:
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/anchors/subgraph.anchors.json.extended.jsonl", sample_id=sid, k=K, ds=ds, region_id=REGION_ID, chunk_id=chunk_id))
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/{sample_id}.subregion.fasta", sample_id=sid, k=K, ds=ds, region_id=REGION_ID, chunk_id=chunk_id))
                outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/{chunk_id}/shasta/ShastaRun_{p_k_c}/Assembly.fasta", sample_id=sid, k=K, ds=ds, region_id=REGION_ID, chunk_id=chunk_id, p_k_c=P_K_C))

        # Stitching outputs
        if config.get("ASSEMBLE_CHUNKS") and config.get("STITCH_CHUNKS_PER_CHROMOSOME"):
            # Whole-genome merged assembly
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta", sample_id=SAMPLE_IDS, k=K, ds=ds, region_id=REGION_ID, p_k_c=P_K_C))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.noSequence.gfa", sample_id=SAMPLE_IDS, k=K, ds=ds, region_id=REGION_ID, p_k_c=P_K_C))
            # Stitching summary
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/stitching_summary_{p_k_c}.tsv", sample_id=SAMPLE_IDS, k=K, ds=ds, region_id=REGION_ID, p_k_c=P_K_C))

        if GENERATE_PSEUDOHAPLOTYPES:
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap1.fasta", sample_id=SAMPLE_IDS, k=K, ds=ds, region_id=REGION_ID, p_k_c=P_K_C))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_hap2.fasta", sample_id=SAMPLE_IDS, k=K, ds=ds, region_id=REGION_ID, p_k_c=P_K_C))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/QC/{p_k_c}/assembly_stats.tsv", sample_id=SAMPLE_IDS, k=K, ds=ds, region_id=REGION_ID, p_k_c=P_K_C))

        if config.get("RUN_HAPDIFF"):
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}/hapdiff_phased.vcf.gz", sample_id=SAMPLE_IDS, k=K, ds=ds, region_id=REGION_ID, p_k_c=P_K_C, reference=REFERENCE, trf_wc=TRF_WC))
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/{region_id}/structural_variants/hapdiff_{reference}{trf_wc}/{p_k_c}/hapdiff_PGA_all_svs.tsv", sample_id=SAMPLE_IDS, k=K, ds=ds, region_id=REGION_ID, p_k_c=P_K_C, reference=REFERENCE, trf_wc=TRF_WC))
        if config.get("RUN_SNIFFLES"):
            outputs.extend(expand("results_hs/hs-{k}{ds}/{sample_id}/SV_callers/sniffles/sniffles_{reference}{trf_wc}/sniffles.sniffles.vcf", sample_id=SAMPLE_IDS, k=K, ds=ds, region_id=REGION_ID, p_k_c=P_K_C, reference=REFERENCE, trf_wc=TRF_WC))
    
    return outputs
