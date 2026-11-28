#!/bin/bash
# Homopolymer-polish a shasta2 external-anchor assembly and align the polished result, as a
# standard companion step to any individual assembly run (per user instruction: every individual
# assembly run gets a polished version + its own alignment, not just ad hoc ones).
#
# Mirrors pga_combine_per_chrom.smk's polish_shasta2_external_assembly_homopolymers_per_chromosome
# + align_polished_shasta2_assembly_external_per_chromosome rules exactly (same script, same
# default params), run standalone against one already-finished shasta2_external_* run dir.
#
# Usage:
#   run_hppolish_and_align.sh <run_dir> <region_label> <anchors_json> [subgraph_gfa]
#
#   <run_dir>       shasta2_external_* dir holding ShastaRun/{Assembly-Final.fasta,
#                   AssemblyDetails-Final.csv}. Its own AnchorsFromJson.csv is used/created here.
#   <region_label>  passed through to run_alignment_chain.sh for output filenames
#   <anchors_json>  the *.jsonl this run's anchors were converted from (needed only to (re)build
#                   AnchorsFromJson.csv if it is missing -- see anchors_to_ref_bed's convention:
#                   name,i+,i- per JSON array index)
#   [subgraph_gfa]  defaults to the fcad599 chr20 query graph (the pangenome region every
#                   v7adcff51f/vNEW/vNEW-strict run in this project draws its reads/graph from).
#                   Override for a different sample/chromosome.
#
# Requires run_alignment_chain.sh to exist as a SIBLING of <run_dir>'s parent (i.e.
# dirname(run_dir)/run_alignment_chain.sh) -- the convention every vg-call-testing-* combined/
# chr20 dir already follows.
set -uo pipefail

RUN_DIR="${1:?usage: run_hppolish_and_align.sh <run_dir> <region_label> <anchors_json> [subgraph_gfa]}"
REGION="${2:?region_label required}"
ANCHORS_JSON="${3:?anchors_json required: the .jsonl this runs anchors came from}"
SUBGRAPH_GFA="${4:-/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/results_hs/hs-16/E821/chrom_level_SS_shasta2_fcad599/combined/chr20/query/subgraph.gfa}"

BASE=/private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly
POLISH=$BASE/workflow/scripts/polish_homopolymers_from_pangenome.py
CHAIN="$(dirname "$RUN_DIR")/run_alignment_chain.sh"

ASM_RAW="$RUN_DIR/ShastaRun/Assembly-Final.fasta"
DETAILS="$RUN_DIR/ShastaRun/AssemblyDetails-Final.csv"
AFJ="$RUN_DIR/AnchorsFromJson.csv"
ASM_POL="$RUN_DIR/ShastaRun/Assembly-Final-hppolished.fasta"
EDITS="$RUN_DIR/ShastaRun/Assembly-Final-hppolished.edits.tsv"

[ -s "$ASM_RAW" ] || { echo "FATAL: missing/empty $ASM_RAW"; exit 1; }
[ -s "$DETAILS" ] || { echo "FATAL: missing/empty $DETAILS"; exit 1; }
[ -x "$CHAIN" ] || { echo "FATAL: $CHAIN not found/executable"; exit 1; }
[ -s "$SUBGRAPH_GFA" ] || { echo "FATAL: missing/empty $SUBGRAPH_GFA"; exit 1; }

if [ -s "$AFJ" ]; then
    echo "[$(date +%T)] reusing existing $AFJ"
else
    echo "[$(date +%T)] generating $AFJ from $ANCHORS_JSON"
    [ -s "$ANCHORS_JSON" ] || { echo "FATAL: missing/empty $ANCHORS_JSON"; exit 1; }
    python3 - "$ANCHORS_JSON" "$AFJ" <<'PY'
import json, sys, os
src, dst = sys.argv[1], sys.argv[2]
os.makedirs(os.path.dirname(dst), exist_ok=True)
with open(src) as fin:
    data = json.load(fin)
n = 0
with open(dst, "w") as fout:
    for i, rec in enumerate(data):
        name = rec[0] if isinstance(rec, (list, tuple)) else rec
        fout.write(f"{name},{i}+,{i}-\n")
        n += 1
print(f"wrote {n} rows to {dst}")
PY
fi

echo "[$(date +%T)] polishing homopolymers -> $ASM_POL"
python3 "$POLISH" \
    --assembly-details "$DETAILS" \
    --assembly-fasta "$ASM_RAW" \
    --anchors-from-json "$AFJ" \
    --gfa "$SUBGRAPH_GFA" \
    --out-fasta "$ASM_POL" \
    --report "$EDITS" \
    --threads "${SLURM_CPUS_PER_TASK:-16}" \
    --mode window --min-hp-run 6 --min-haps 3 --agree-frac 0.8 --max-delta 5
status=$?
if [ $status -ne 0 ] || [ ! -s "$ASM_POL" ]; then
    echo "FATAL: polishing failed or produced no output ($ASM_POL)" >&2
    exit 1
fi

echo "[$(date +%T)] aligning polished assembly"
"$CHAIN" "$RUN_DIR" "$REGION" "$ASM_POL" "_hppolished"
