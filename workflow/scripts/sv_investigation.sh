#!/usr/bin/env bash
#
# SV-in-depth investigation: from a TSV of SV errors and a region run dir, build
# per-chunk anchor BEDs, attach flanking anchors A/B to each SV row, and plot
# dropped Shasta anchors between A and B.
#
# Usage:
#   sv_investigation.sh <sv_errors.tsv> <region_dir> [paf_basename]
#
# Defaults:
#   paf_basename = combined_merged_assembly_p0.25_k16_c10.fasta.paf
#
# Inputs:
#   sv_errors.tsv : TSV with columns including contig, contig_start, contig_end
#                   (e.g. workflow/scripts/notebooks/p1_errors.tsv).
#                   Chunk ID is the prefix of contig before '#'.
#   region_dir    : Region directory containing per-chunk subdirs and combined/.
#
# Outputs (all under region_dir/combined/anchor_annotations/):
#   chunk<ID>.tsv, chunk<ID>.bed   : per-chunk anchor projections (skipped if present)
#   sv_with_flanking_anchors.tsv   : input SVs annotated with anchors A and B
#   dropped_anchor_plots/*.png     : one plot per SV that had dropped anchors

set -euo pipefail

if [[ $# -lt 2 ]]; then
    echo "Usage: $0 <sv_errors.tsv> <region_dir> [paf_basename]" >&2
    exit 1
fi

SV_TSV="$1"
RUN_DIR="${2%/}"
PAF_BASENAME="${3:-combined_merged_assembly_p0.25_k16_c10.fasta.paf}"

PAF="$RUN_DIR/combined/$PAF_BASENAME"
OUT_DIR="$RUN_DIR/combined/anchor_annotations"
PLOTS_DIR="$OUT_DIR/dropped_anchor_plots"
SV_OUT_TSV="$OUT_DIR/sv_with_flanking_anchors.tsv"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ANCHORS_PY="$SCRIPT_DIR/anchors_to_ref_bed.py"
HELPER_PY="$SCRIPT_DIR/sv_anchor_analysis.py"

for f in "$SV_TSV" "$PAF" "$ANCHORS_PY" "$HELPER_PY"; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: required file not found: $f" >&2
        exit 1
    fi
done

mkdir -p "$OUT_DIR" "$PLOTS_DIR"

# Step 1: unique chunk IDs from the contig column. The contig column is field 6
# and the chunk ID is the prefix before '#'.
mapfile -t CHUNK_IDS < <(
    awk -F'\t' 'NR>1 && $6 ~ /#/ {split($6,a,"#"); print a[1]}' "$SV_TSV" \
        | sort -un
)

if [[ ${#CHUNK_IDS[@]} -eq 0 ]]; then
    echo "ERROR: no chunk IDs parsed from $SV_TSV (column 6 = contig)" >&2
    exit 1
fi

echo "Found ${#CHUNK_IDS[@]} unique chunk(s): ${CHUNK_IDS[*]}"

# Step 2: generate anchors-to-ref BED/TSV per chunk (skip if both already exist).
for chunk_id in "${CHUNK_IDS[@]}"; do
    out_tsv="$OUT_DIR/chunk${chunk_id}.tsv"
    out_bed="$OUT_DIR/chunk${chunk_id}.bed"
    if [[ -s "$out_tsv" && -s "$out_bed" ]]; then
        echo "[chunk $chunk_id] already generated, skipping"
        continue
    fi
    echo "[chunk $chunk_id] running anchors_to_ref_bed.py..."
    python "$ANCHORS_PY" \
        --run-dir "$RUN_DIR" \
        --paf "$PAF" \
        --chunks "$chunk_id" \
        --out-tsv "$out_tsv" \
        --out-bed "$out_bed" \
        --primary-only
done

# Steps 3 + 3.1: SV -> flanking anchors A,B, plus dropped-anchor plots.
echo "Annotating SVs with flanking anchors and generating drop plots..."
python "$HELPER_PY" \
    --sv-tsv "$SV_TSV" \
    --run-dir "$RUN_DIR" \
    --anchor-dir "$OUT_DIR" \
    --out-tsv "$SV_OUT_TSV" \
    --plots-dir "$PLOTS_DIR"

echo
echo "Done."
echo "  Per-chunk anchor TSV/BED: $OUT_DIR/chunk<ID>.tsv|.bed"
echo "  Annotated SV TSV:         $SV_OUT_TSV"
echo "  Dropped-anchor plots:     $PLOTS_DIR/"
