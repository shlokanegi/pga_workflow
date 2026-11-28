#!/bin/bash
# Assembly -> HG002v1.1 evaluation chain, parameterised for the workflow.
#
# Same binaries and flags as pga_combine_per_chrom.smk / the per-run run_alignment_chain.sh this
# project already uses, but takes explicit paths instead of inferring them from a run-dir
# convention -- the workflow puts the assembly and its alignment in different trees.
#
#   1) minimap2 -cx <preset> --eqx --cs   -> .paf
#   2) analyzePaf                          -> .csv .html _stats.tsv
#   3) minimap2 -ax + samtools sort/index  -> .bam .bai
#   4) clip_censats_from_paf.py            -> .paf_censat_clipped.paf
#   5) analyzePaf on the clipped PAF       -> ..._analysepaf.{csv,html,_stats.tsv}
#   6) lassen                              -> lassen_<preset>/
#
# Usage: alignment_chain.sh <assembly.fasta> <out_dir> <out_paf> <threads>
#
# KEEP_TARGETS=<regex> (optional, e.g. '^chr20_(MATERNAL|PATERNAL)$'): the assembly is still aligned
# to the whole diploid reference, so sequence from other chromosomes is not forced onto the target,
# but only alignments to reference sequences matching the regex are kept, in the PAF and the BAM, and
# so in everything computed from them (analyzePaf, the censat-clipped PAF, lassen). The unfiltered PAF
# is kept as <out_paf minus .paf>.all_targets.paf. Unset, every alignment is kept, as before.
set -uo pipefail

ASM="${1:?assembly fasta required}"
ALN_DIR="${2:?output dir required}"
PAF="${3:?output paf path required}"
T="${4:-8}"

# Tools and reference come from the environment; the workflow sets them from config.yaml.
MM="${PGA_MINIMAP2:?set PGA_MINIMAP2 (config.yaml: minimap2)}"
AP="${PGA_ANALYZE_PAF:?set PGA_ANALYZE_PAF (config.yaml: analyze_paf)}"
CLIP="${PGA_CLIP_CENSAT:?set PGA_CLIP_CENSAT (config.yaml: scripts.clip_censat)}"
CEN="${PGA_CENSAT_BED:?set PGA_CENSAT_BED (config.yaml: censat_bed)}"
LAS="${PGA_LASSEN:?set PGA_LASSEN (config.yaml: lassen)}"
REF="${PGA_REFERENCE:?set PGA_REFERENCE (config.yaml: reference)}"
PRESET=asm10

[ -s "$ASM" ] || { echo "FATAL: missing/empty assembly $ASM" >&2; exit 1; }
mkdir -p "$ALN_DIR"

PREFIX="${PAF%.paf}"
CLIPPED="${PAF}_censat_clipped.paf"
LASDIR="$ALN_DIR/lassen_${PRESET}"

echo "[$(date +%T)] $ASM -> $ALN_DIR  (minimap2 $($MM --version), $T threads)"

"$MM" -t "$T" -I 20G -cx "$PRESET" -K 1M --eqx --cs "$REF" "$ASM" > "$PAF" \
    || { echo "FATAL: minimap2 -cx" >&2; exit 1; }
if [ -n "${KEEP_TARGETS:-}" ]; then
    mv "$PAF" "${PREFIX}.all_targets.paf"
    awk -F'\t' -v re="$KEEP_TARGETS" '$6 ~ re' "${PREFIX}.all_targets.paf" > "$PAF"
    echo "[$(date +%T)] kept $(wc -l < "$PAF") of $(wc -l < "${PREFIX}.all_targets.paf") PAF rows, those on $KEEP_TARGETS"
fi
echo "[$(date +%T)] PAF rows: $(wc -l < "$PAF")"
"$AP" --input "$PAF" --output "$PREFIX" --pixelsPerMb 100 --minAlignmentQuality 1 --minAlignmentLength 0

# With KEEP_TARGETS, only the header and the records aligned to a matching reference sequence go on.
keep_sam() {
    if [ -n "${KEEP_TARGETS:-}" ]; then awk -F'\t' -v re="$KEEP_TARGETS" '/^@/ || $3 ~ re'; else cat; fi
}
"$MM" -t "$T" -I 20G -ax "$PRESET" -K 1M --eqx --cs "$REF" "$ASM" \
  | keep_sam | samtools view -bS - | samtools sort -@ "$T" -o "${PREFIX}.bam" && samtools index "${PREFIX}.bam" "${PREFIX}.bai"

python3 "$CLIP" "$PAF" "$CEN" -o "$CLIPPED" --skip-chrs chrX,chrY,chrM
if [ -s "$CLIPPED" ]; then
    "$AP" --input "$CLIPPED" --output "${CLIPPED}_analysepaf" --pixelsPerMb 10 \
        --minAlignmentQuality 1 --minAlignmentLength 0
else
    echo "WARN: clipped PAF empty"; touch "${CLIPPED}_analysepaf_stats.tsv"
fi

rm -rf "$LASDIR"          # lassen requires its --output not to pre-exist
"$LAS" --assembly "$ASM" --reference "$REF" --paf "$PAF" --output "$LASDIR" \
    || echo "WARN: lassen returned non-zero"

echo "[$(date +%T)] DONE $ALN_DIR"
