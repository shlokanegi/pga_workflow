#!/bin/bash
# =============================================================================
# Snarl-genotype-accuracy evaluation framework for HG002 (sample E821).
#
# AIM: genotype HG002 on the LEAF SNARLS of the pangenome graph and check which
# ground-truth (MAT-vs-PAT) variants are represented by a snarl in the graph.
#
# Steps (mirrors the design brief):
#   1. Ground-truth variants           -> already built: hg002_MATvsPAT.variants.tsv
#                                         (minimap2 -cx asm5 --cs MAT PAT | cs-parser)
#   3. Split each haplotype assembly    -> <=100kb segments with HOMOZYGOUS boundaries
#      (fresh MAT/PAT split from hg002v1.1.fasta; the truth set is in v1.1 coords)
#   4. Whole-genome leaf-snarl dict     -> `vg-anchors build` on the FULL sampled graph
#   5. Align assembly SEGMENTS to graph -> vg giraffe --parameter-preset r10 -> GAF
#   6. Traverse GAF + place variants    -> per-hap association TSVs
#
# Style follows workflow/scripts/qc_scripts/realign_assembly_minimap2p31.sh:
#   set -uo pipefail (not -e), positional args, hardcoded tool paths, SLURM cpus,
#   [$(date)] echo logging, `[ -s ]` guards, mkdir -p, idempotent skips.
#
# Usage:  run_snarl_genotype_eval.sh [OUT_DIR] [CHROM_CSV]
#   OUT_DIR   : output root (default results_hs/snarl_genotype_eval/E821)
#   CHROM_CSV : autosome base names to restrict, e.g. "chr1,chr20" (default: chr1..chr22)
#
# Launch:  sbatch --job-name=snarl_gt_eval --partition=medium --cpus-per-task=32 \
#                 --mem=200G --output=pga_slurm_logs/%x_%j.out \
#                 workflow/scripts/qc_scripts/snarl_genotype_eval/run_snarl_genotype_eval.sh
# =============================================================================
set -uo pipefail

BASE="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly"
# NOTE: do NOT derive this from ${BASH_SOURCE[0]} -- sbatch copies the submitted script to a
# spool dir, so BASH_SOURCE would point there (where the sibling .py helpers do not exist).
SCRIPT_DIR="$BASE/workflow/scripts/qc_scripts/snarl_genotype_eval"
cd "$BASE"

# ---- args --------------------------------------------------------------------
OUT_DIR="${1:-results_hs/snarl_genotype_eval/E821}"
CHROM_CSV="${2:-chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22}"
# CHUNK MODE: pass an existing chunk's subgraph.sizes.tsv as arg 3 to SKIP the (slow)
# whole-genome build and scope the eval to that chunk. The chunk covers a sub-region of one
# chromosome, so set CHROM_CSV to that chunk's chromosome. Node ids in the chunk dict match the
# full giraffe graph, so segments are still aligned to the full gbz and only chunk snarls match.
#   e.g. run_snarl_genotype_eval.sh <out> chr1 \
#        results_hs/hs-16/E821/testing_CURRENT/1/anchors/subgraph.sizes.tsv
CHUNK_SIZES="${3:-}"
T="${SLURM_CPUS_PER_TASK:-16}"
MAX_SEG_LEN="${MAX_SEG_LEN:-100000}"
MIN_MAPQ="${MIN_MAPQ:-5}"

# ---- constants / tool paths (hardcoded, with version comments) ---------------
SAMPLE="E821"
K="16"
GRAPH_DIR="$BASE/results_hs/graph/${SAMPLE}"
GBZ="$GRAPH_DIR/${SAMPLE}-${K}-sampled.gbz"
DIST="$GRAPH_DIR/${SAMPLE}-${K}-sampled.dist"
MINIMIZER="$GRAPH_DIR/${SAMPLE}-${K}-sampled.longread.withzip.min"
ZIPCODES="$GRAPH_DIR/${SAMPLE}-${K}-sampled.longread.zipcodes"
PGVG="$GRAPH_DIR/${SAMPLE}-${K}-sampled.pg.vg"

TRUTH="$BASE/results_hs/hg002_truth_variants/hg002_MATvsPAT.variants.tsv"
DIPLOID_REF="/private/groups/migalab/kkyriaki/references/unziped/hg002v1.1.fasta"   # truth is in v1.1 coords

VG="/private/groups/migalab/shnegi/vg_anchors_project/vg_recomb"                    # vg 1.74.1
VGANCHORS_CONF="$BASE/vg_anchors_config_shasta2.ini"
# The working vg-anchors is the ~/.local/bin script (shebang /opt/miniconda/bin/python,
# which has Bio/click/bdsg). The graph-methods console script is broken (entry-point) and
# lacks biopython -- do NOT use it. This is exactly what the pipeline's bare `vg-anchors` resolves to.
VGANCHORS="/private/home/shnegi/.local/bin/vg-anchors"
LIBBDSG="/private/groups/migalab/shnegi/vg_anchors_project/vg_anchors/libbdsg/build/lib.linux-x86_64-cpython-310"
export LD_LIBRARY_PATH="${LIBBDSG}:${LD_LIBRARY_PATH:-}"

SEG_PY="$SCRIPT_DIR/segment_assembly_homozygous.py"
PLACE_PY="$SCRIPT_DIR/place_variants_in_snarls.py"

log() { echo "[$(date +%H:%M:%S)] $*"; }

# ---- input validation --------------------------------------------------------
for f in "$GBZ" "$DIST" "$MINIMIZER" "$ZIPCODES" "$PGVG" "$TRUTH" "$DIPLOID_REF" \
         "$VG" "$VGANCHORS_CONF" "$SEG_PY" "$PLACE_PY"; do
    if [ ! -s "$f" ]; then echo "ERROR: missing/empty required input: $f" >&2; exit 1; fi
done
[ -x "$VGANCHORS" ] || { echo "ERROR: vg-anchors not executable: $VGANCHORS" >&2; exit 1; }

mkdir -p "$OUT_DIR"/{assemblies,segments,gaf,snarl_dict,results}
log "OUT_DIR=$OUT_DIR  threads=$T  max_seg=$MAX_SEG_LEN  chroms=$CHROM_CSV"
log "graph=$GBZ"
log "$VG version: $($VG version 2>&1 | head -1)"

# =============================================================================
# STEP 4 (run early; independent of assemblies): whole-genome leaf-snarl dict
#   vg-anchors build --graph <pg.vg> --index <dist> --output-prefix <prefix>
#   -> <prefix>.forward_dict.csv  <prefix>.sizes.tsv  <prefix>.pkl  <prefix>.bandage.csv
# =============================================================================
if [ -n "$CHUNK_SIZES" ]; then
    # ---- CHUNK MODE: reuse an existing chunk dictionary, skip the whole-genome build --------
    [ -s "$CHUNK_SIZES" ] || { echo "ERROR: chunk sizes.tsv not found: $CHUNK_SIZES" >&2; exit 1; }
    WG_SIZES="$CHUNK_SIZES"
    log "STEP4 CHUNK MODE: using existing chunk dict $WG_SIZES ($(wc -l < "$WG_SIZES") rows) -- no build"
else
    # ---- whole-genome build on the FULL graph (slow; needs a long time limit) ---------------
    WG_PREFIX="$OUT_DIR/snarl_dict/${SAMPLE}-${K}-sampled.wholegenome"
    WG_SIZES="${WG_PREFIX}.sizes.tsv"
    if [ -s "$WG_SIZES" ]; then
        log "STEP4 skip: whole-genome snarl dict exists ($WG_SIZES)"
    else
        log "STEP4 building whole-genome anchor/snarl dictionary on FULL graph ..."
        "$VGANCHORS" --config "$VGANCHORS_CONF" build \
            --graph "$PGVG" --index "$DIST" --output-prefix "$WG_PREFIX" \
            > "$OUT_DIR/snarl_dict/build.log" 2>&1 \
            || { echo "ERROR: vg-anchors build failed (see $OUT_DIR/snarl_dict/build.log)" >&2; exit 1; }
        [ -s "$WG_SIZES" ] || { echo "ERROR: build produced no $WG_SIZES" >&2; exit 1; }
        log "STEP4 done: $(wc -l < "$WG_SIZES") anchor rows in $WG_SIZES"
    fi
fi

# =============================================================================
# per-haplotype (Step 3): split assembly -> <=100kb homozygous-boundary segment FASTA
# =============================================================================
build_hap () {
    local HAP="$1"                      # MAT | PAT
    local SUFFIX; local CHROMS_HAP
    if [ "$HAP" = "MAT" ]; then SUFFIX="MATERNAL"; else SUFFIX="PATERNAL"; fi
    # build the per-hap contig list from CHROM_CSV (chrN -> chrN_MATERNAL/PATERNAL)
    CHROMS_HAP=$(echo "$CHROM_CSV" | tr ',' '\n' | sed "s/$/_${SUFFIX}/" | paste -sd, -)

    local HAP_FA="$OUT_DIR/assemblies/hg002v1.1_${HAP}.fa"
    local REGIONS="$OUT_DIR/segments/${HAP}.regions.txt"
    local SEG_BED="$OUT_DIR/segments/${HAP}.segments.bed"
    local SEG_FA="$OUT_DIR/segments/${HAP}.segments.fa"

    # ---- STEP 3a: fresh per-hap FASTA from the v1.1 diploid ref -------------
    if [ -s "$HAP_FA" ] && [ -s "${HAP_FA}.fai" ]; then
        log "STEP3 skip ($HAP): $HAP_FA exists"
    else
        log "STEP3 ($HAP) extracting ${SUFFIX} contigs from $DIPLOID_REF ..."
        samtools faidx "$DIPLOID_REF" $(echo "$CHROMS_HAP" | tr ',' ' ') > "$HAP_FA" \
            || { echo "ERROR: samtools faidx split failed ($HAP)" >&2; return 1; }
        samtools faidx "$HAP_FA"
    fi

    # ---- STEP 3b: segment at homozygous boundaries -------------------------
    if [ -s "$REGIONS" ]; then
        log "STEP3 skip ($HAP): segments exist ($REGIONS)"
    else
        log "STEP3 ($HAP) segmenting into <=${MAX_SEG_LEN}bp homozygous-boundary windows ..."
        python3 "$SEG_PY" --variants "$TRUTH" --fai "${HAP_FA}.fai" --hap "$HAP" \
            --max-len "$MAX_SEG_LEN" --chroms "$CHROMS_HAP" \
            --out-regions "$REGIONS" --out-bed "$SEG_BED" \
            || { echo "ERROR: segmentation failed ($HAP)" >&2; return 1; }
    fi

    # ---- STEP 3c: extract segment FASTA (names = contig:from-to) ------------
    if [ -s "$SEG_FA" ]; then
        log "STEP3 skip ($HAP): segment FASTA exists ($SEG_FA)"
    else
        log "STEP3 ($HAP) extracting $(wc -l < "$REGIONS") segment sequences ..."
        samtools faidx "$HAP_FA" -r "$REGIONS" -o "$SEG_FA" \
            || { echo "ERROR: segment FASTA extraction failed ($HAP)" >&2; return 1; }
    fi
}

build_hap MAT || exit 1
build_hap PAT || exit 1

# =============================================================================
# STEP 5: ONE giraffe run over ALL segments (MAT + PAT together).
#   Segment names encode the haplotype (chrN_MATERNAL:.. vs chrN_PATERNAL:..) and the
#   placement step keys everything by contig, so a single alignment is sufficient and
#   avoids loading the (large) giraffe indexes twice.
# =============================================================================
ALL_FA="$OUT_DIR/segments/ALL.segments.fa"
GAF="$OUT_DIR/gaf/ALL.segments.gaf"
if [ -s "$GAF" ]; then
    log "STEP5 skip: combined GAF exists ($GAF)"
else
    cat "$OUT_DIR/segments/MAT.segments.fa" "$OUT_DIR/segments/PAT.segments.fa" > "$ALL_FA"
    log "STEP5 vg giraffe --parameter-preset r10 over $(grep -c '^>' "$ALL_FA") segments (MAT+PAT) ..."
    "$VG" giraffe -t "$T" --parameter-preset r10 -f "$ALL_FA" \
        -Z "$GBZ" -d "$DIST" -m "$MINIMIZER" -z "$ZIPCODES" \
        --output-format gaf > "$GAF" 2> "$OUT_DIR/gaf/giraffe.log" \
        || { echo "ERROR: giraffe failed; see $OUT_DIR/gaf/giraffe.log" >&2; exit 1; }
    [ -s "$GAF" ] || { echo "ERROR: giraffe produced empty GAF" >&2; exit 1; }
    log "STEP5 done: $(wc -l < "$GAF") GAF records"
fi

# =============================================================================
# node lengths for every node in the GAF paths + the snarl walks
#   (needed by the coordinate walk in place_variants_in_snarls.py)
# =============================================================================
NEEDED="$OUT_DIR/gaf/needed_nodes.txt"
NODE_LEN="$OUT_DIR/gaf/node_lengths.tsv"
if [ -s "$NODE_LEN" ]; then
    log "node lengths skip: $NODE_LEN exists"
else
    log "collecting node ids from GAF paths + snarl dict ..."
    { grep -v '^@' "$GAF" | cut -f6
      cut -f5 "$WG_SIZES" | tail -n +2
    } | grep -oE '[0-9]+' | sort -u > "$NEEDED"
    log "extracting lengths for $(wc -l < "$NEEDED") nodes from $PGVG ..."
    "$VG" convert -f "$PGVG" 2>/dev/null \
        | awk -v F="$NEEDED" 'BEGIN{while((getline n < F)>0) keep[n]=1}
             $1=="S" && ($2 in keep){print $2"\t"length($3)}' > "$NODE_LEN" \
        || { echo "ERROR: node-length extraction failed" >&2; exit 1; }
    [ -s "$NODE_LEN" ] || { echo "ERROR: no node lengths extracted" >&2; exit 1; }
    log "node lengths: $(wc -l < "$NODE_LEN")"
fi

# =============================================================================
# STEP 6: traverse snarls per segment + place truth variants, per haplotype
# =============================================================================
for HAP in MAT PAT; do
    OUTP="$OUT_DIR/results/${HAP}"
    if [ -s "${OUTP}.associated.tsv" ]; then
        log "STEP6 skip ($HAP): ${OUTP}.associated.tsv exists"
        continue
    fi
    log "STEP6 ($HAP) placing variants into leaf snarls (from combined GAF) ..."
    python3 "$PLACE_PY" \
        --sizes "$WG_SIZES" --node-lengths "$NODE_LEN" \
        --gaf "$GAF" --variants "$TRUTH" \
        --hap "$HAP" --min-mapq "$MIN_MAPQ" --out-prefix "$OUTP" \
        || { echo "ERROR: placement failed ($HAP)" >&2; exit 1; }
done

# =============================================================================
# combined summary
# =============================================================================
COMBINED="$OUT_DIR/results/summary_ALL.tsv"
{ head -1 "$OUT_DIR/results/MAT.summary.tsv"
  tail -n +2 "$OUT_DIR/results/MAT.summary.tsv"
  tail -n +2 "$OUT_DIR/results/PAT.summary.tsv"
} > "$COMBINED" 2>/dev/null || true

log "DONE. Key outputs:"
log "  whole-genome snarl dict : $WG_SIZES"
log "  per-hap associated       : $OUT_DIR/results/{MAT,PAT}.associated.tsv"
log "  per-hap unassociated     : $OUT_DIR/results/{MAT,PAT}.unassociated.tsv"
log "  per-hap snarl traversals : $OUT_DIR/results/{MAT,PAT}.snarls_traversed.tsv"
log "  summary                  : $COMBINED"
[ -s "$COMBINED" ] && { echo "----- summary -----"; cat "$COMBINED"; }
