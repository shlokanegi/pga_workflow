#!/bin/bash
# =============================================================================
# WHOLE-GENOME (autosomes) snarl-genotype representation for HG002 (sample E821),
# built from the EXISTING per-chunk anchor dictionaries under a region_id dir.
#
# The per-chunk `subgraph.sizes.tsv` files are reused (NO slow whole-genome build). They are
# MERGED into one snarl dictionary, deduplicated by global boundary-node identity (overlapping
# chunks re-emit the same snarls; snarl_id is per-chunk so we key on graph node ids, which are
# global). All autosome MAT/PAT assembly segments are aligned to the full graph in ONE giraffe
# run, variants are placed once per hap, and the two views are collapsed into ONE file:
#
#     <OUT_DIR>/results/variant_snarl_representation.tsv
#       = every autosome truth variant + represented_by_snarl (yes/no) + which hap/snarl(s)
#
# chrX/chrY are excluded (no chunks for them, and the truth set is autosome-only).
#
# Usage:  run_snarl_genotype_eval_wholegenome.sh [OUT_DIR] [REGION_ID_DIR]
# Launch: sbatch --job-name=snarl_gt_wg --partition=long --time=24:00:00 \
#                --cpus-per-task=32 --mem=350G --output=pga_slurm_logs/%x_%j.out \
#                workflow/scripts/qc_scripts/snarl_genotype_eval/run_snarl_genotype_eval_wholegenome.sh
# =============================================================================
set -uo pipefail

BASE="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly"
SCRIPT_DIR="$BASE/workflow/scripts/qc_scripts/snarl_genotype_eval"   # NOT from BASH_SOURCE (sbatch copies script)
cd "$BASE"

OUT_DIR="${1:-results_hs/snarl_genotype_eval/E821_wholegenome}"
REGION_DIR="${2:-results_hs/hs-16/E821/chrom_level_SS_shasta2_6de269a}"
CHROM_CSV="chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22"
T="${SLURM_CPUS_PER_TASK:-16}"
MAX_SEG_LEN="${MAX_SEG_LEN:-100000}"
MIN_MAPQ="${MIN_MAPQ:-5}"

SAMPLE="E821"; K="16"
GRAPH_DIR="$BASE/results_hs/graph/${SAMPLE}"
GBZ="$GRAPH_DIR/${SAMPLE}-${K}-sampled.gbz"
DIST="$GRAPH_DIR/${SAMPLE}-${K}-sampled.dist"
MINIMIZER="$GRAPH_DIR/${SAMPLE}-${K}-sampled.longread.withzip.min"
ZIPCODES="$GRAPH_DIR/${SAMPLE}-${K}-sampled.longread.zipcodes"
PGVG="$GRAPH_DIR/${SAMPLE}-${K}-sampled.pg.vg"
TRUTH="$BASE/results_hs/hg002_truth_variants/hg002_MATvsPAT.variants.tsv"
DIPLOID_REF="/private/groups/migalab/kkyriaki/references/unziped/hg002v1.1.fasta"
VG="/private/groups/migalab/shnegi/vg_anchors_project/vg_recomb"
SEG_PY="$SCRIPT_DIR/segment_assembly_homozygous.py"
PLACE_PY="$SCRIPT_DIR/place_variants_in_snarls.py"
COMBINE_PY="$SCRIPT_DIR/combine_variant_representation.py"

log() { echo "[$(date +%H:%M:%S)] $*"; }

# gather all per-chunk sizes.tsv
mapfile -t SIZES_FILES < <(ls "$REGION_DIR"/*/anchors/subgraph.sizes.tsv 2>/dev/null)
[ "${#SIZES_FILES[@]}" -gt 0 ] || { echo "ERROR: no subgraph.sizes.tsv under $REGION_DIR" >&2; exit 1; }

for f in "$GBZ" "$DIST" "$MINIMIZER" "$ZIPCODES" "$PGVG" "$TRUTH" "$DIPLOID_REF" \
         "$VG" "$SEG_PY" "$PLACE_PY" "$COMBINE_PY"; do
    [ -s "$f" ] || { echo "ERROR: missing required input: $f" >&2; exit 1; }
done

mkdir -p "$OUT_DIR"/{assemblies,segments,gaf,results}
log "OUT_DIR=$OUT_DIR  chunks=${#SIZES_FILES[@]}  threads=$T"
log "$VG version: $($VG version 2>&1 | head -1)"

# --- STEP 3: split + segment each haplotype (all autosomes) ------------------
build_hap () {
    local HAP="$1"; local SUFFIX CHROMS_HAP
    [ "$HAP" = "MAT" ] && SUFFIX="MATERNAL" || SUFFIX="PATERNAL"
    CHROMS_HAP=$(echo "$CHROM_CSV" | tr ',' '\n' | sed "s/$/_${SUFFIX}/" | paste -sd, -)
    local HAP_FA="$OUT_DIR/assemblies/hg002v1.1_${HAP}.fa"
    local REGIONS="$OUT_DIR/segments/${HAP}.regions.txt"
    local SEG_BED="$OUT_DIR/segments/${HAP}.segments.bed"
    local SEG_FA="$OUT_DIR/segments/${HAP}.segments.fa"
    if [ ! -s "${HAP_FA}.fai" ]; then
        log "STEP3 ($HAP) extracting ${SUFFIX} contigs ..."
        samtools faidx "$DIPLOID_REF" $(echo "$CHROMS_HAP" | tr ',' ' ') > "$HAP_FA" || return 1
        samtools faidx "$HAP_FA"
    fi
    if [ ! -s "$REGIONS" ]; then
        log "STEP3 ($HAP) segmenting (<=${MAX_SEG_LEN}bp homozygous-boundary) ..."
        python3 "$SEG_PY" --variants "$TRUTH" --fai "${HAP_FA}.fai" --hap "$HAP" \
            --max-len "$MAX_SEG_LEN" --chroms "$CHROMS_HAP" \
            --out-regions "$REGIONS" --out-bed "$SEG_BED" || return 1
    fi
    if [ ! -s "$SEG_FA" ]; then
        log "STEP3 ($HAP) extracting $(wc -l < "$REGIONS") segment sequences ..."
        samtools faidx "$HAP_FA" -r "$REGIONS" -o "$SEG_FA" || return 1
    fi
}
build_hap MAT || exit 1
build_hap PAT || exit 1

# --- STEP 5: ONE giraffe run over all autosome segments (MAT+PAT) ------------
ALL_FA="$OUT_DIR/segments/ALL.segments.fa"
GAF="$OUT_DIR/gaf/ALL.segments.gaf"
if [ ! -s "$GAF" ]; then
    cat "$OUT_DIR/segments/MAT.segments.fa" "$OUT_DIR/segments/PAT.segments.fa" > "$ALL_FA"
    log "STEP5 vg giraffe --parameter-preset r10 over $(grep -c '^>' "$ALL_FA") segments ..."
    "$VG" giraffe -t "$T" --parameter-preset r10 -f "$ALL_FA" \
        -Z "$GBZ" -d "$DIST" -m "$MINIMIZER" -z "$ZIPCODES" \
        --output-format gaf > "$GAF" 2> "$OUT_DIR/gaf/giraffe.log" \
        || { echo "ERROR: giraffe failed; see $OUT_DIR/gaf/giraffe.log" >&2; exit 1; }
    [ -s "$GAF" ] || { echo "ERROR: giraffe produced empty GAF" >&2; exit 1; }
    log "STEP5 done: $(grep -vc '^@' "$GAF") GAF records"
else
    log "STEP5 skip: $GAF exists"
fi

# --- node lengths for all nodes in the GAF paths + all chunk snarl walks -----
NODE_LEN="$OUT_DIR/gaf/node_lengths.tsv"
if [ ! -s "$NODE_LEN" ]; then
    NEEDED="$OUT_DIR/gaf/needed_nodes.txt"
    log "collecting node ids (GAF + ${#SIZES_FILES[@]} chunk dicts) ..."
    { grep -v '^@' "$GAF" | cut -f6; cut -f5 "${SIZES_FILES[@]}"; } \
        | grep -oE '[0-9]+' | sort -u --parallel="$T" -S 20G > "$NEEDED"
    log "extracting lengths for $(wc -l < "$NEEDED") nodes from $PGVG ..."
    "$VG" convert -f "$PGVG" 2>/dev/null \
        | awk -v F="$NEEDED" 'BEGIN{while((getline n < F)>0) keep[n]=1}
             $1=="S" && ($2 in keep){print $2"\t"length($3)}' > "$NODE_LEN" \
        || { echo "ERROR: node-length extraction failed" >&2; exit 1; }
    [ -s "$NODE_LEN" ] || { echo "ERROR: no node lengths extracted" >&2; exit 1; }
    log "node lengths: $(wc -l < "$NODE_LEN")"
else
    log "node lengths skip: $NODE_LEN exists"
fi

# --- STEP 6: place variants per hap using the MERGED (deduped) snarl dict ----
for HAP in MAT PAT; do
    OUTP="$OUT_DIR/results/${HAP}"
    # Resume marker is .summary.tsv, which place_variants_in_snarls.py writes LAST -- never
    # .associated.tsv, which it streams as it goes. A killed worker (this step has been OOM-killed
    # by node contention: 350G requested, another job holding 1.85T of the node's 2T) leaves a large
    # non-empty .associated.tsv that a `-s` check would happily skip, silently shipping a truncated
    # hap into the combine step. Require the marker, and clear any partial before rebuilding.
    if [ ! -s "${OUTP}.summary.tsv" ]; then
        if [ -e "${OUTP}.associated.tsv" ]; then
            log "STEP6 ($HAP) discarding partial outputs from an incomplete previous run ..."
            rm -f "${OUTP}.associated.tsv" "${OUTP}.unassociated.tsv" "${OUTP}.outofchunk.tsv" \
                  "${OUTP}.snarls_traversed.tsv"
        fi
        log "STEP6 ($HAP) placing variants (merged dict of ${#SIZES_FILES[@]} chunks) ..."
        python3 "$PLACE_PY" --sizes "${SIZES_FILES[@]}" --node-lengths "$NODE_LEN" \
            --gaf "$GAF" --variants "$TRUTH" --hap "$HAP" --min-mapq "$MIN_MAPQ" \
            --out-prefix "$OUTP"
        rc=$?
        # Report the REAL status. A bare `|| exit 1` flattened everything to 1, which made an
        # OOM kill (137, and silent -- no traceback) indistinguishable from a python error.
        if [ "$rc" -ne 0 ]; then
            if [ "$rc" -ge 128 ]; then
                echo "ERROR: STEP6 ($HAP) killed by signal $((rc - 128))$([ "$rc" = 137 ] && \
                    echo ' (SIGKILL -- almost certainly OOM; check node contention with' \
                         '`scontrol show node <node>` and pin to an idle one)')" >&2
            else
                echo "ERROR: STEP6 ($HAP) exited $rc" >&2
            fi
            exit "$rc"
        fi
    else
        log "STEP6 skip ($HAP): ${OUTP}.summary.tsv exists (complete)"
    fi
done

# --- collapse to ONE per-variant representation file ------------------------
COMBINED="$OUT_DIR/results/variant_snarl_representation.precensat.tsv"
log "combining MAT+PAT into one per-variant file ..."
# The outofchunk files are what make `assessable` meaningful: without them every variant the
# alignment never covered would be scored as a graph miss rather than as un-checkable.
python3 "$COMBINE_PY" --truth "$TRUTH" \
    --mat-associated "$OUT_DIR/results/MAT.associated.tsv" \
    --pat-associated "$OUT_DIR/results/PAT.associated.tsv" \
    --mat-outofchunk "$OUT_DIR/results/MAT.outofchunk.tsv" \
    --pat-outofchunk "$OUT_DIR/results/PAT.outofchunk.tsv" \
    --autosomes-only --out "$COMBINED" || exit 1

# --- flag censat variants + write non-censat summary ------------------------
CENSAT_PY="$SCRIPT_DIR/add_censat_flag.py"
CEN="/private/groups/migalab/shnegi/vg_anchors_project/references/hg002v1.1.cenSatv2.0.bed"
FINAL="$OUT_DIR/results/variant_snarl_representation.tsv"
SUMMARY="$OUT_DIR/results/summary_noncensat.tsv"
log "flagging censat variants + writing non-censat summary ..."
python3 "$CENSAT_PY" --in-tsv "$COMBINED" --censat-bed "$CEN" \
    --out-tsv "$FINAL" --summary "$SUMMARY" || exit 1
rm -f "$COMBINED"

log "DONE. Single deliverable:"
log "  $FINAL"
log "  summary: $SUMMARY"
echo "----- summary_noncensat.tsv -----"
cat "$SUMMARY"
