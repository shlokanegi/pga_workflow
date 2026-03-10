rule benchmark_q_plots:
    output:
        q_plots_pdf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/benchmarking/{p_k_c}/benchmark_q_plots.pdf"
    input:
        script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/assemblyQ_plots.R",
        pga_pafAnalyzer_csv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.fasta_pafAnalyzer.csv",
        hifiasm_without_ec_pafAnalyzer_csv="results_hs/hs-{k}/{sample_id}/hifiasm_alignment_noEC/{sample_id}.bp.r_utg.fasta.paf_pafAnalyzer.csv",
        hifiasm_ec_pafAnalyzer_csv="results_hs/hs-{k}/{sample_id}/hifiasm_alignment/{sample_id}.bp.r_utg.fasta.paf_pafAnalyzer.csv"
    resources:
        mem_mb=10,
        cores=1,
        slurm_partition="short"
    shell:
        """
        Rscript {input.script} -i {input.pga_pafAnalyzer_csv},{input.hifiasm_without_ec_pafAnalyzer_csv},{input.hifiasm_ec_pafAnalyzer_csv} \
            --labels "pga_{wildcards.p_k_c},hifiasm_noEC,hifiasm_EC" -o {output.q_plots_pdf}
        """
