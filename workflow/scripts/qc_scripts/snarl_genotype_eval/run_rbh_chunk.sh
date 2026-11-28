#!/bin/bash
# Per-chunk RBH placement worker (the parallel unit for run_rbh_recovery_wholegenome.sh).
# Extracts this chunk's OWN node lengths (fast: local subgraph.pg.vg, ~885k nodes, ~6s) instead of
# the 93M whole-genome dict, then runs place_rbh_sites.py for BOTH reliability stages:
#   pre  -> subgraph.anchors.json.pre_reliable_anchor_reads.jsonl  (all candidate RBH alleles)
#   post -> subgraph.anchors.json.extended.jsonl                   (survivors of reliability filtering)
# Running both keeps the RBH side stage-consistent with the graph-snarl side, so the pre->post
# delta measures exactly what reliability filtering costs.
# Idempotent per stage: skips a stage whose previous attempt actually finished.
#
# Usage: run_rbh_chunk.sh <region_dir> <chunk_id> <out_dir>
set -uo pipefail

REGION_DIR="$1"; CHUNK="$2"; OUT_DIR="$3"
BASE="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly"
SCRIPT_DIR="$BASE/workflow/scripts/qc_scripts/snarl_genotype_eval"
VG="/private/groups/migalab/shnegi/vg_anchors_project/vg_recomb"

CDIR="$REGION_DIR/$CHUNK"
GAF="$CDIR/query/subgraph.gaf"
PGVG="$CDIR/query/subgraph.pg.vg"
PRE="$CDIR/anchors/subgraph.anchors.json.pre_reliable_anchor_reads.jsonl"
POST="$CDIR/anchors/subgraph.anchors.json.extended.jsonl"
[ -s "$GAF" ] && [ -s "$PGVG" ] || { echo "SKIP chunk $CHUNK: missing gaf/pg.vg" >&2; exit 0; }

NL="$OUT_DIR/nodelens/${CHUNK}.nodelens.tsv"
mkdir -p "$OUT_DIR/nodelens" "$OUT_DIR/logs"
if [ ! -s "$NL" ]; then
    "$VG" convert -f "$PGVG" 2>/dev/null | awk '$1=="S"{print $2"\t"length($3)}' > "$NL"
fi

run_stage () {
    local STAGE="$1"; local ANCHORS="$2"
    local OUT="$OUT_DIR/${STAGE}/${CHUNK}.rbh.tsv"
    local LOGF="$OUT_DIR/logs/${CHUNK}.${STAGE}.log"
    mkdir -p "$OUT_DIR/${STAGE}"
    [ -s "$ANCHORS" ] || { echo "SKIP chunk $CHUNK stage $STAGE: missing $ANCHORS" >&2; return 0; }
    # Only skip if the previous attempt actually FINISHED -- a killed process (e.g. OOM under
    # concurrent load) can leave a non-empty but partial $OUT that "-s" alone would trust.
    if [ -s "$OUT" ] && grep -q "placed=.*no_consensus=.*unplaceable=" "$LOGF" 2>/dev/null; then
        return 0
    fi
    rm -f "$OUT"
    python3 "$SCRIPT_DIR/place_rbh_sites.py" \
        --extended-jsonl "$ANCHORS" --chunk-gaf "$GAF" --node-lengths "$NL" \
        --chunk-id "$CHUNK" --out "$OUT" 2> "$LOGF"
}

run_stage pre  "$PRE"
run_stage post "$POST"
