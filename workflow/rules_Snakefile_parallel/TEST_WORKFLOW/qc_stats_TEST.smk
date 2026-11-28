if config.get("RUN_PGA") and config.get("GENERATE_PSEUDOHAPLOTYPES"):
    rule pga_assembly_stats_general:
        ## These are some general stats related to the constructed PGA assembly
        # 1. N50 of P0, P1, P2, .. and Pn contigs.
        # 2. Plot and stats with number of assembled chains per chromosome. This gives us an idea about the fragmentedness of each chromosome.
        # 3. For each chromosome, plot the approx length of each assembled chain - This is hap1 + hap2's lengths. 
            # Note: this will repeat the haploid contigs and will miss the contigs which were not chosen for the pseudo-haplotype assignment.
        output:
            assembly_stats_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/QC/{p_k_c}/assembly_stats.tsv",
            plot_chains="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/QC/{p_k_c}/chains_per_chromosome.png",
            plot_lengths="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/QC/{p_k_c}/chain_lengths_per_chromosome.png"
        input:
            combined_merged_assembly_gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.gfa",
            pseudo_pseudohaplotypes_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_pseudohaplotypes.tsv",
            pseudo_ploidy_assignments_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_ploidy_assignments.tsv"
        params:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/pga_assembly_stats_general.py"
        log: "logs/{sample_id}/hs-{k}{ds}/{region_id}/QC/{p_k_c}/pga_assembly_stats_general.log"
        resources:
            mem_mb=10000,
            slurm_partition="short"
        shell:
            """
            python {params.script} -i {input.pseudo_pseudohaplotypes_tsv} -p {input.pseudo_ploidy_assignments_tsv} \
                -o {output.assembly_stats_tsv} \
                --plot_chains {output.plot_chains} \
                --plot_lengths {output.plot_lengths}
            """

