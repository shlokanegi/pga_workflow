# Rules for preparing sequenceTubeMap visualisation chunks from pangenome graph regions.
#
# Given a list of CHM13 coordinates in config["INVESTIGATION_REGIONS"], this workflow:
#   1. Extracts the subgraph and read alignments (GAF) from the GBZ/GAF databases using `query`
#   2. Strips the non-GFA header line from the query output
#   3. Converts the GFA to a PackedGraph .vg (required by sequenceTubeMap)
#   4. Converts GAF to GAM using the clean GFA
#   5. Assembles the chunk directory structure expected by sequenceTubeMap
#   6. Produces a BED file that can be added to the sequenceTubeMap config
#
# Config example:
#   RUN_INVESTIGATIONS: true
#   INVESTIGATION_REGIONS:
#     - name: "FN_TR_fragmentation_chr1_405549"
#       contig: "chr1"
#       start: 405549
#       end: 407243
#     - name: "FN_investigation_chr1_70523698"
#       contig: "chr1"
#       start: 70523698
#       end: 70527276


rule tubemap_query_region:
    """Extract subgraph and read alignments for a specific genomic region
    using the gbz query tool. Produces GFA + GAF for downstream conversion."""
    output:
        gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/investigations/tubemap/{region_name}/region.gfa",
        gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/investigations/tubemap/{region_name}/region.gaf",
    input:
        gbz_db="results_hs/graph/{sample_id}/gbz_db/{sample_id}-{k}{ds}-sampled.gbz.db",
        gaf_db="results_hs/alignment/hs-{k}{ds}/{sample_id}/gaf_db/alignments-combined.processed.sorted.gaf.db",
    params:
        contig=lambda wildcards: [r for r in config["INVESTIGATION_REGIONS"] if r["name"] == wildcards.region_name][0]["contig"],
        interval=lambda wildcards: "{start}..{end}".format(**[r for r in config["INVESTIGATION_REGIONS"] if r["name"] == wildcards.region_name][0]),
        tmp_prefix=lambda wildcards: config['TMPDIR'] + f"/{wildcards.sample_id}-{wildcards.region_name}-tubemap",
    log:
        "logs/{sample_id}/hs-{k}{ds}/{region_id}/tubemap_query_{region_name}.log",
    resources:
        mem_mb=15000,
        disk_mb=15000,
        slurm_partition="short",
    shell:
        """
        set -exo pipefail

        echo "Staging databases to tmpdir..." > {log}
        rsync -av --progress {input.gbz_db} {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.region_name}-sampled.gbz.db 2>> {log}
        rsync -av --progress {input.gaf_db} {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.region_name}-gaf.db 2>> {log}

        echo "Querying region {params.contig}:{params.interval}..." >> {log}
        query --sample CHM13 --contig {params.contig} --context 0 --snarls --interval {params.interval} \
            --gaf-base {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.region_name}-gaf.db \
            --gaf-output {params.tmp_prefix}.gaf \
            {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.region_name}-sampled.gbz.db > {params.tmp_prefix}.gfa 2>> {log}

        echo "Copying outputs..." >> {log}
        mkdir -p $(dirname {output.gfa})
        rsync -av {params.tmp_prefix}.gfa {output.gfa} 2>> {log}
        rsync -av {params.tmp_prefix}.gaf {output.gaf} 2>> {log}

        echo "Cleaning up tmpdir..." >> {log}
        rm -f {params.tmp_prefix}.* {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.region_name}-sampled.gbz.db {config[TMPDIR]}/{wildcards.sample_id}-{wildcards.region_name}-gaf.db 2>> {log}
        """


rule tubemap_prepare_chunk:
    """Convert query outputs into a sequenceTubeMap chunk directory.
    Steps: strip GFA header comment -> convert GFA to PackedGraph .vg -> convert GAF to GAM -> assemble chunk dir."""
    output:
        chunk_vg="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/investigations/tubemap/{region_name}/chunk/chunk.vg",
        regions_tsv="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/investigations/tubemap/{region_name}/chunk/regions.tsv",
        tracks_json="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/investigations/tubemap/{region_name}/chunk/tracks.json",
    input:
        gfa="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/investigations/tubemap/{region_name}/region.gfa",
        gaf="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/investigations/tubemap/{region_name}/region.gaf",
        tubemap_config=config.get("TUBEMAP_CONFIG", "/private/groups/migalab/shnegi/sequenceTubeMap/src/config.json"),
    params:
        contig=lambda wildcards: [r for r in config["INVESTIGATION_REGIONS"] if r["name"] == wildcards.region_name][0]["contig"],
        start=lambda wildcards: [r for r in config["INVESTIGATION_REGIONS"] if r["name"] == wildcards.region_name][0]["start"],
        end=lambda wildcards: [r for r in config["INVESTIGATION_REGIONS"] if r["name"] == wildcards.region_name][0]["end"],
        chunk_dir=lambda wildcards, output: os.path.dirname(output.chunk_vg),
        # Path relative to sequenceTubeMap dataPath for tracks.json
        datapath=config.get("TUBEMAP_DATAPATH", "/private/groups/migalab/shnegi/vg_anchors_project"),
    log:
        "logs/{sample_id}/hs-{k}{ds}/{region_id}/tubemap_prepare_{region_name}.log",
    shell:
        """
        set -exo pipefail
        CHUNK_DIR={params.chunk_dir}
        CONTIG={params.contig}
        START={params.start}
        END={params.end}

        echo "Preparing tube map chunk for $CONTIG:$START-$END..." > {log}

        # 1. Strip non-GFA header line (query outputs a comment as first line)
        tail -n +2 {input.gfa} > $CHUNK_DIR/clean.gfa 2>> {log}

        # 2. Convert GFA to PackedGraph .vg
        {VG_BIN} convert -g $CHUNK_DIR/clean.gfa -p > {output.chunk_vg} 2>> {log}

        # 3. Convert GAF to GAM
        GAM_NAME="chunk_0_${{CONTIG}}_${{START}}_${{END}}.gam"
        {VG_BIN} convert --gaf-to-gam {input.gaf} $CHUNK_DIR/clean.gfa > $CHUNK_DIR/$GAM_NAME 2>> {log}

        # 4. Create regions.tsv
        printf "$CONTIG\\t$START\\t$END\\t$GAM_NAME\\tchunk_0_${{CONTIG}}_${{START}}_${{END}}.annotate.txt\\n" > {output.regions_tsv}

        # 5. Create empty annotate file
        touch $CHUNK_DIR/chunk_0_${{CONTIG}}_${{START}}_${{END}}.annotate.txt

        # 6. Create tracks.json with correct relative paths
        CHUNK_REL=$(realpath --relative-to="{params.datapath}" "$CHUNK_DIR")
        python3 -c "
import json
config = json.load(open('{input.tubemap_config}'))
tracks = [
    {{'trackFile': '$CHUNK_REL/chunk.vg', 'trackType': 'graph', 'trackColorSettings': config['defaultGraphColorPalette']}},
    {{'trackFile': '$CHUNK_REL/$GAM_NAME', 'trackType': 'read', 'trackColorSettings': config['defaultReadColorPalette']}}
]
json.dump(tracks, open('{output.tracks_json}', 'w'), indent=2)
" 2>> {log}

        # 7. Create chunk_contents.txt
        ls $CHUNK_DIR/ > $CHUNK_DIR/chunk_contents.txt

        # 8. Clean up temp GFA
        rm -f $CHUNK_DIR/clean.gfa

        echo "Done." >> {log}
        """


rule tubemap_generate_bed:
    """Generate a BED file indexing all investigation region chunks for sequenceTubeMap.
    This BED can be referenced in the sequenceTubeMap config as a bedFile data source."""
    output:
        bed="results_hs/hs-{k}{ds}/{sample_id}/{region_id}/investigations/tubemap/sv_investigation_regions.bed",
    input:
        chunks=expand(
            "results_hs/hs-{{k}}{{ds}}/{{sample_id}}/{{region_id}}/investigations/tubemap/{region_name}/chunk/regions.tsv",
            region_name=[r["name"] for r in config.get("INVESTIGATION_REGIONS", [])],
        ),
    params:
        regions=config.get("INVESTIGATION_REGIONS", []),
        datapath=config.get("TUBEMAP_DATAPATH", "/private/groups/migalab/shnegi/vg_anchors_project"),
    run:
        with open(output.bed, 'w') as f:
            for region in params.regions:
                chunk_dir = f"results_hs/hs-{wildcards.k}{wildcards.ds}/{wildcards.sample_id}/{wildcards.region_id}/investigations/tubemap/{region['name']}/chunk"
                chunk_rel = os.path.relpath(chunk_dir, params.datapath) if os.path.isabs(params.datapath) else chunk_dir
                f.write(f"{region['contig']}\t{region['start']}\t{region['end']}\t{region['name']}\t{chunk_rel}\n")
