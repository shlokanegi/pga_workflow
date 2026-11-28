#!/bin/bash
# Re-run the per-chromosome assembly -> HG002 alignment + full QC chain for an ALREADY-EXISTING
# assembly FASTA, using minimap2 2.31 (config MINIMAP.bin), WITHOUT touching the assembly itself.
# Mirrors the align / get_bam_bai / clip_censats / analysePaf / lassen rules in
# pga_combine_per_chrom.smk. Use to refresh stale (minimap2 2.23/2.24) alignments in place.
#
# Usage: realign_assembly_minimap2p31.sh <assembly.fasta> <align_out_dir> <chrom>
set -uo pipefail

ASM="$1"; ALN_DIR="$2"; CHROM="$3"
SAMPLE="E821"
REGION="chrom_level_SS_shasta2_62f55d89"
PRESET="asm10"
T="${SLURM_CPUS_PER_TASK:-4}"

BASE="/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly"
MM="/private/home/shnegi/local/bin/minimap2"                                   # 2.31
AP="$BASE/workflow/scripts/qc_scripts/analysePaf/build/analyzePaf"
CLIP="$BASE/workflow/scripts/qc_scripts/clip_censats_from_paf.py"
CEN="/private/groups/migalab/shnegi/vg_anchors_project/references/hg002v1.1.cenSatv2.0.bed"
LAS="/private/groups/migalab/shnegi/apps/lassenBuild/lassen"
REF="/private/groups/migalab/kkyriaki/references/unziped/hg002v1.1.fasta"

if [ ! -s "$ASM" ]; then echo "SKIP: empty/missing assembly $ASM"; exit 0; fi
mkdir -p "$ALN_DIR"
PAF="$ALN_DIR/${SAMPLE}_${REGION}_${CHROM}_ZOOMED_shasta_to_hg002_minimap_${PRESET}.paf"
PREFIX="${PAF%.paf}"
BAM="${PREFIX}.bam"; BAI="${PREFIX}.bai"
CLIPPED="${PAF}_censat_clipped.paf"
LASDIR="$ALN_DIR/lassen_${PRESET}"

echo "[$(date +%H:%M:%S)] $CHROM  $ASM  ->  $ALN_DIR   (minimap2 $($MM --version))"

# 1) PAF (-cx) + 2) analyzePaf (.csv + _stats.tsv)
"$MM" -t "$T" -I 20G -cx "$PRESET" -K 1M --eqx --cs "$REF" "$ASM" > "$PAF" || { echo "minimap2 -cx FAILED"; exit 1; }
"$AP" --input "$PAF" --output "$PREFIX" --pixelsPerMb 100 --minAlignmentQuality 1 --minAlignmentLength 0

# 3) sorted BAM + index (-ax)
"$MM" -t "$T" -I 20G -ax "$PRESET" -K 1M --eqx --cs "$REF" "$ASM" \
    | samtools view -bS - | samtools sort -@ "$T" -o "$BAM" && samtools index "$BAM" "$BAI"

# 4) censat-clipped PAF + 5) analyzePaf on the clipped PAF
python3 "$CLIP" "$PAF" "$CEN" -o "$CLIPPED" --skip-chrs chrX,chrY,chrM
if [ -s "$CLIPPED" ]; then
    "$AP" --input "$CLIPPED" --output "${CLIPPED}_analysepaf" --pixelsPerMb 10 --minAlignmentQuality 1 --minAlignmentLength 0
fi

# 6) lassen (requires --output NOT to pre-exist)
rm -rf "$LASDIR"
"$LAS" --assembly "$ASM" --reference "$REF" --paf "$PAF" --output "$LASDIR" || echo "lassen returned non-zero (continuing)"

echo "[$(date +%H:%M:%S)] DONE: $CHROM  ->  $ALN_DIR"
