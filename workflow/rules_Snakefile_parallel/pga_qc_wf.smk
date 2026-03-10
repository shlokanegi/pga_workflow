if GENERATE_PSEUDOHAPLOTYPES:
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


    rule get_n50_stats_for_pseudohap_assigned_contigs:
        ## NOT sure if this is what we need. This will only use the contigs which are assigned to either pseudo-haplotype 1 or 2.
        output:
            n50_stats_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/QC/{p_k_c}/n50_stats.tsv",
            plot1="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/QC/{p_k_c}/n50_stats_whole_genome_ngx.png",
            plot2="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/QC/{p_k_c}/n50_stats_phased_contigs_ngx.png"
        input:
            HG002v1_1_ref_index=config["HG002v1_1_ref_index"],
            pseudo_ploidy_assignments_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_{p_k_c}.pseudo_ploidy_assignments.tsv"
        params:
            script="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/workflow/scripts/qc_scripts/calculate_ng50s_pga_pseudohaps.py",
            skip_chromosomes=",".join(SKIP_CHROMOSOMES) # This will subtract the chromosome's length from the reference genome length for the NGx plots.
        shell:
            """
            python {params.script} -i {input.pseudo_ploidy_assignments_tsv} -o {output.n50_stats_tsv} --fai {input.HG002v1_1_ref_index} \
                --plot1 {output.plot1} --plot2 {output.plot2} --skip_chromosomes {params.skip_chromosomes}
            """


