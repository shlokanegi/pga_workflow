#!/bin/bash
#SBATCH --job-name=chrom_components
#SBATCH --partition=gpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=01:30:00
#SBATCH --output=logs/chrom_components_%j.out
# Each chromosome's node-ID ranges from the graph's connected components (scripts/chrom_component_ranges.py), for a
# vgcall_dir's graph, compared with its CHM13-span blocks (db/chrom_node_ranges.tsv) and with
# split_anchors_by_chrom.py's rule. 2026-10-20: chr1's reads by alignment missed 25 reads its anchors name, all on
# nodes past chr1's CHM13 span that the span blocks give to no chromosome.
#   GRAPH=<sampled graph .gbz> VG=<vg binary> sbatch scripts/chrom_components_job.sh [vgcall_dir]
#   (from the workflow folder; vgcall_dir default results/vgcall_oct9_pgrealign_E821)
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
VGDIR=${1:-results/vgcall_oct9_pgrealign_E821}
GRAPH=${GRAPH:?set GRAPH to the sampled graph (.gbz) the vgcall_dir was called on}
VG=${VG:?set VG to a vg binary}
OUT=$VGDIR/db/chrom_component_ranges.tsv
T=$(mktemp -d "${TMPDIR:-/tmp}/chrom_components_XXXXXX") || exit 1
cleanup() { rm -f "$T/nodes.txt" "$T/edges.txt" "$T/ref.gaf"; rmdir "$T" 2>/dev/null; }
trap cleanup EXIT
PY=/usr/bin/python3
$PY -c "import numpy, scipy" 2>/dev/null || PY=python3
$PY -c "import numpy, scipy; print('python', numpy.__version__, scipy.__version__)" || { echo "no numpy/scipy"; exit 1; }
echo "[$(date +%T)] $(hostname): graph $GRAPH"
$VG convert -t "${SLURM_CPUS_PER_TASK:-8}" -f -H "$GRAPH" \
    | awk -F'\t' -v n="$T/nodes.txt" -v e="$T/edges.txt" '$1=="S"{print $2 > n} $1=="L"{print $2 "\t" $4 > e}' || exit 1
echo "[$(date +%T)] nodes $(wc -l < "$T/nodes.txt"), edges $(wc -l < "$T/edges.txt")"
$VG paths -x "$GRAPH" -S CHM13 -A > "$T/ref.gaf" || exit 1
echo "[$(date +%T)] reference paths $(wc -l < "$T/ref.gaf")"
$PY scripts/chrom_component_ranges.py --nodes "$T/nodes.txt" --edges "$T/edges.txt" --ref-gaf "$T/ref.gaf" \
    --ranges "$VGDIR/db/chrom_node_ranges.tsv" --out "$OUT.partial" && mv "$OUT.partial" "$OUT"
status=$?
echo "[$(date +%T)] exit $status; $OUT"
exit $status
