# Rules for mapping PGA assembly anchors to HG002 reference coordinates
# and lifting over to alternative references (CHM13, GRCh38)


rule anchors_to_hg002_ref:
    """Map anchors from all chunks to HG002 diploid reference coordinates using PAF."""
    input:
        paf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/combined_merged_assembly_noCensatContigs_{p_k_c}.fasta.paf",
        script="workflow/scripts/anchors_to_ref_bed.py",
    output:
        tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.tsv",
        bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.bed",
    params:
        run_dir="results_hs/hs-{k}{ds}/{sample_id}/{region_id}",
        shasta_param=lambda wildcards: f"ShastaRun_{wildcards.p_k_c}",
    log:
        "logs/{sample_id}/hs-{k}{ds}/{region_id}/anchors_to_hg002_ref_{p_k_c}.log",
    shell:
        """
        python3 {input.script} \
            --run-dir {params.run_dir} \
            --paf {input.paf} \
            --shasta-param {params.shasta_param} \
            --out-tsv {output.tsv} \
            --out-bed {output.bed} 2> {log}
        """


rule sort_anchor_bed_hg002:
    """Sort the HG002 anchor BED for IGV loading."""
    input:
        bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.bed",
    output:
        sorted_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.sorted.bed",
    shell:
        """
        head -1 {input.bed} > {output.sorted_bed}
        tail -n +2 {input.bed} | sort -k1,1 -k2,2n >> {output.sorted_bed}
        """


rule liftover_anchors_to_chm13:
    """Liftover anchor BED from HG002 diploid to CHM13 coordinates."""
    input:
        bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.sorted.bed",
        chain=config["CHM13"]["LIFTOVER_CHAIN"],
    output:
        bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.CHM13.bed",
        unmapped="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.CHM13.unmapped.bed",
    params:
        liftover=config.get("LIFTOVER_BIN", "/private/groups/migalab/shnegi/apps/liftOver"),
    log:
        "logs/{sample_id}/hs-{k}{ds}/{region_id}/liftover_anchors_chm13_{p_k_c}.log",
    shell:
        """
        # Strip track header for liftOver
        tail -n +2 {input.bed} > {input.bed}.noheader.tmp

        {params.liftover} \
            {input.bed}.noheader.tmp \
            {input.chain} \
            {output.bed} \
            {output.unmapped} 2> {log}

        rm -f {input.bed}.noheader.tmp
        """


rule sort_anchor_bed_chm13:
    """Sort the CHM13 anchor BED and add track header for IGV."""
    input:
        bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.CHM13.bed",
    output:
        sorted_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.CHM13.sorted.bed",
    shell:
        """
        echo 'track name="PGA_anchors_CHM13" itemRgb="On"' > {output.sorted_bed}
        sort -k1,1 -k2,2n {input.bed} >> {output.sorted_bed}
        """


rule liftover_anchors_to_grch38:
    """Liftover anchor BED from HG002 diploid to GRCh38 coordinates."""
    input:
        bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.sorted.bed",
        chain=config["GRCh38"]["LIFTOVER_CHAIN"],
    output:
        bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.GRCh38.bed",
        unmapped="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.GRCh38.unmapped.bed",
    params:
        liftover=config.get("LIFTOVER_BIN", "/private/groups/migalab/shnegi/apps/liftOver"),
    log:
        "logs/{sample_id}/hs-{k}{ds}/{region_id}/liftover_anchors_grch38_{p_k_c}.log",
    shell:
        """
        tail -n +2 {input.bed} > {input.bed}.noheader.tmp

        {params.liftover} \
            {input.bed}.noheader.tmp \
            {input.chain} \
            {output.bed} \
            {output.unmapped} 2> {log}

        rm -f {input.bed}.noheader.tmp
        """


rule sort_anchor_bed_grch38:
    """Sort the GRCh38 anchor BED and add track header for IGV."""
    input:
        bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.GRCh38.bed",
    output:
        sorted_bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/combined/anchor_annotations/all_anchors_{p_k_c}.GRCh38.sorted.bed",
    shell:
        """
        echo 'track name="PGA_anchors_GRCh38" itemRgb="On"' > {output.sorted_bed}
        sort -k1,1 -k2,2n {input.bed} >> {output.sorted_bed}
        """
