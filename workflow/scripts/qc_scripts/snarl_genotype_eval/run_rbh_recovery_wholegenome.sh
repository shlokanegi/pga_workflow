#!/bin/bash
# =============================================================================
# Whole-genome RBH (read-based-het) recovery: of the truth variants that fall in NO leaf snarl
# (`represented_by_snarl=no`, the sample-specific set), how many are recovered by read-based-het
# detection -- i.e. an RBH consensus placement lands near the variant on the same haplotype.
#
# Phase 1 (PARALLEL across all 94 chunks): per chunk, extract its own local node lengths and run
#          place_rbh_sites.py (consensus graph node per RBH allele, from its supporting reads).
# Phase 2: concatenate all chunk RBH tables.
# Phase 3: project every consensus node onto the MAT/PAT assembly (reusing the already-computed
#          ALL.segments.gaf from the wholegenome snarl run -- no new giraffe run needed).
# Phase 4: join onto the existing variant_snarl_representation.tsv -> recovered_by_rbh flag +
#          a recovery summary restricted to non-censat no_snarl variants.
#
# Phases 1 is the only step safe/worth parallelizing -- chunks are fully independent (own local
# node-length dict, own subgraph.gaf); phases 2-4 are single fast passes (~seconds to ~1 outer
# node-length load) and splitting them would only add merge complexity for no wall-clock benefit.
#
# Usage: run_rbh_recovery_wholegenome.sh [REGION_DIR] [WG_OUT_DIR] [WINDOW_BP]
# Launch: sbatch --job-name=rbh_recovery --partition=gpu --gres=gpu:1 --time=12:00:00 \
#                --cpus-per-task=64 --mem=250G --output=pga_slurm_logs/%x_%j.out \
#                workflow/scripts/qc_scripts/snarl_genotype_eval/run_rbh_recovery_wholegenome.sh
# =============================================================================
set -uo pipefail

BASE="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly"
SCRIPT_DIR="$BASE/workflow/scripts/qc_scripts/snarl_genotype_eval"
cd "$BASE"

REGION_DIR="${1:-results_hs/hs-16/E821/chrom_level_SS_shasta2_fe6cba1}"
WG="${2:-results_hs/snarl_genotype_eval/E821_wholegenome}"
WINDOW="${3:-100}"
T="${SLURM_CPUS_PER_TASK:-16}"

OUT_DIR="$WG/rbh"
mkdir -p "$OUT_DIR/logs" "$OUT_DIR/nodelens"

log() { echo "[$(date +%H:%M:%S)] $*"; }

# --- input validation --------------------------------------------------------
for f in "$WG/gaf/ALL.segments.gaf" "$WG/gaf/node_lengths.tsv" "$WG/results/variant_snarl_representation.tsv"; do
    [ -s "$f" ] || { echo "ERROR: missing required input (run the snarl representation pipeline first): $f" >&2; exit 1; }
done

mapfile -t CHUNKS < <(ls "$REGION_DIR" | grep -E '^[0-9]+$' | sort -n)
[ "${#CHUNKS[@]}" -gt 0 ] || { echo "ERROR: no numbered chunk dirs under $REGION_DIR" >&2; exit 1; }
log "REGION_DIR=$REGION_DIR  chunks=${#CHUNKS[@]}  parallelism=$T  window=${WINDOW}bp"

# =============================================================================
# PHASE 1 (parallel): per-chunk RBH placement, BOTH reliability stages
# =============================================================================
N_PRE=$(ls "$OUT_DIR"/pre/*.rbh.tsv 2>/dev/null | wc -l)
N_POST=$(ls "$OUT_DIR"/post/*.rbh.tsv 2>/dev/null | wc -l)
if [ "$N_PRE" -ge "${#CHUNKS[@]}" ] && [ "$N_POST" -ge "${#CHUNKS[@]}" ]; then
    log "PHASE1 skip: pre+post chunk RBH tables already present"
else
    log "PHASE1 per-chunk RBH placement (pre+post) across ${#CHUNKS[@]} chunks, $T parallel workers ..."
    printf "%s\n" "${CHUNKS[@]}" | xargs -P "$T" -I{} \
        bash "$SCRIPT_DIR/run_rbh_chunk.sh" "$REGION_DIR" {} "$OUT_DIR"
    N_PRE=$(ls "$OUT_DIR"/pre/*.rbh.tsv 2>/dev/null | wc -l)
    N_POST=$(ls "$OUT_DIR"/post/*.rbh.tsv 2>/dev/null | wc -l)
    log "PHASE1 done: pre=$N_PRE post=$N_POST of ${#CHUNKS[@]} chunks"
    [ "$N_PRE" -gt 0 ] || { echo "ERROR: no pre-stage chunk RBH tables produced" >&2; exit 1; }
fi

# =============================================================================
# PHASE 3: project consensus nodes onto the MAT/PAT assembly, per stage
# =============================================================================
for STAGE in pre post; do
    ASM="$OUT_DIR/rbh_assembly_placements.${STAGE}.tsv"
    if [ -s "$ASM" ]; then
        log "PHASE3 skip ($STAGE): $ASM exists"
        continue
    fi
    mapfile -t CHUNK_TABLES < <(ls "$OUT_DIR/$STAGE"/*.rbh.tsv 2>/dev/null)
    [ "${#CHUNK_TABLES[@]}" -gt 0 ] || { echo "ERROR: no $STAGE chunk tables" >&2; exit 1; }
    log "PHASE3 ($STAGE) projecting ${#CHUNK_TABLES[@]} chunk tables onto assembly segments ..."
    python3 "$SCRIPT_DIR/place_rbh_on_assembly.py" \
        --rbh-tables "${CHUNK_TABLES[@]}" \
        --segments-gaf "$WG/gaf/ALL.segments.gaf" \
        --node-lengths "$WG/gaf/node_lengths.tsv" \
        --out "$ASM" || exit 1
    log "PHASE3 ($STAGE) done: $(($(wc -l < "$ASM") - 1)) assembly placements"
done
ASM_PLACEMENTS="$OUT_DIR/rbh_assembly_placements.post.tsv"   # post = the pipeline's actual output

# =============================================================================
# PHASE 4: join onto the final deliverable
# =============================================================================
FINAL_IN="$WG/results/variant_snarl_representation.tsv"
FINAL_OUT="$WG/results/variant_snarl_representation.rbh.tsv"
SUMMARY="$WG/results/summary_rbh_recovery.tsv"
log "PHASE4 flagging recovered_by_rbh on the deliverable (window=${WINDOW}bp) ..."
python3 "$SCRIPT_DIR/add_rbh_recovery_flag.py" \
    --in-tsv "$FINAL_IN" --rbh-assembly-placements "$ASM_PLACEMENTS" \
    --window "$WINDOW" --out-tsv "$FINAL_OUT" --summary "$SUMMARY" || exit 1
mv -f "$FINAL_OUT" "$FINAL_IN"

log "DONE (recovery). Deliverable updated in place: $FINAL_IN"
log "Recovery summary: $SUMMARY"
echo "----- summary_rbh_recovery.tsv -----"
cat "$SUMMARY"

# =============================================================================
# PHASE 5: HET-call precision/recall
# =============================================================================
# SNP: the unified benchmark -- graph_only vs graph_plus_rbh, ONE shared truth population (see
# evaluate_het_calls_unified.py's own docstring for why the old split-denominator scorer below
# is not comparable across methods). This also writes the per-chromosome breakdown and the
# per-call false-het dump used for manual investigation of isolated false calls.
SNP_PR="$WG/results/benchmark_SNP_unified.tsv"
log "PHASE5 evaluating unified SNP precision/recall (graph_only vs graph_plus_rbh) ..."
python3 "$SCRIPT_DIR/evaluate_het_calls_unified.py" \
    --region-dir "$REGION_DIR" \
    --representation-tsv "$FINAL_IN" \
    --snarls-traversed "$WG/results/MAT.snarls_traversed.tsv" "$WG/results/PAT.snarls_traversed.tsv" \
    --rbh-placements-pre  "$OUT_DIR/rbh_assembly_placements.pre.tsv" \
    --rbh-placements-post "$OUT_DIR/rbh_assembly_placements.post.tsv" \
    --type SNP --window "$WINDOW" \
    --out "$SNP_PR" \
    --out-by-chrom "$WG/results/benchmark_SNP_by_chrom.tsv" \
    --dump-false-hets "$WG/results/false_hets_SNP.tsv" || exit 1
echo "----- benchmark_SNP_unified.tsv -----"
cat "$SNP_PR"

# INDEL: no unified scorer yet (reference-relative DEL/INS truth + RBH's rougher fit to exact
# breakpoints need their own treatment -- see the notebook's caveats). Keep the legacy
# split-denominator scorer for indels only, clearly named so it is never confused with the SNP
# numbers above.
INDEL_PR="$WG/results/precision_recall_INDEL_legacy.tsv"
log "PHASE5 evaluating legacy INDEL precision/recall (soft numbers; read with caution) ..."
python3 "$SCRIPT_DIR/evaluate_het_calls.py" \
    --region-dir "$REGION_DIR" \
    --representation-tsv "$FINAL_IN" \
    --snarls-traversed "$WG/results/MAT.snarls_traversed.tsv" "$WG/results/PAT.snarls_traversed.tsv" \
    --rbh-placements-pre  "$OUT_DIR/rbh_assembly_placements.pre.tsv" \
    --rbh-placements-post "$OUT_DIR/rbh_assembly_placements.post.tsv" \
    --types INDEL --window "$WINDOW" --out "$INDEL_PR" || exit 1
echo "----- precision_recall_INDEL_legacy.tsv -----"
cat "$INDEL_PR"

log "ALL DONE."
