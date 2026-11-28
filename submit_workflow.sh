#!/bin/bash
# Controller job: runs Snakemake, which submits every rule as its own SLURM job (partition, threads, memory
# and time from the rule's `resources:`) and waits for them to finish.
#
#   mkdir -p logs/slurm_controller                          # once: SLURM opens the log before the script runs
#   sbatch submit_workflow.sh [overlay.yaml ...]            # from the workflow folder
#   bash submit_workflow.sh --check [overlay.yaml ...]      # dry run only; submits nothing
#
# config.yaml is read first and the overlays are layered on it in the order given, e.g.
#   sbatch submit_workflow.sh configs/my_run.overlay.yaml
# TARGETS="<file> ..." builds only those files (default: rule all), e.g. the whole-genome vg call (pins fixed) alone:
#   TARGETS=results/vgcall/<set>/wholegenome/anchors.tsv sbatch submit_workflow.sh configs/my_run.overlay.yaml
#
# The controller needs little CPU or memory, but it must stay alive until the last job ends (a whole-genome run
# takes several hours), so queue it on a partition that allows multi-day jobs; `sbatch -p <partition>` overrides
# the line below. The rules' own partitions come from the config (compute_mode, partitions).
#
# Submit from the workflow folder: SLURM resolves the relative --output path below against the folder sbatch was
# run from, and the script finds the workflow through SLURM_SUBMIT_DIR (under sbatch, $0 is a copy in SLURM's
# spool directory).
#SBATCH --job-name=pga-wf
#SBATCH --partition=long
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/slurm_controller/%x_%j.out
set -uo pipefail

WF_DIR=${SLURM_SUBMIT_DIR:-$(pwd)}
cd "$WF_DIR" || { echo "FATAL: cannot cd to $WF_DIR" >&2; exit 1; }
[ -s config.yaml ] || { echo "FATAL: no config.yaml in $WF_DIR (copy config.template.yaml to config.yaml)" >&2; exit 1; }
mkdir -p logs/slurm logs/slurm_controller

CHECK=0
OVERLAYS=()
for a in "$@"; do
    case "$a" in
        --check) CHECK=1 ;;
        *) [ -s "$a" ] || { echo "FATAL: overlay $a not found" >&2; exit 1; }
           OVERLAYS+=("$a") ;;
    esac
done
# --configfile takes every argument after it, so it goes last on each command line below, after the targets.
CFG=(--configfile config.yaml "${OVERLAYS[@]}")
# --rerun-triggers mtime: a job reruns only when an input is newer than its outputs. Snakemake's default also reruns a
# job whose command or parameters changed since it ran, so an edit to the workflow would redo finished vg calls and
# assemblies; to redo a step on purpose, delete its outputs.
TRIG=(--rerun-triggers mtime)
read -r -a TGT <<< "${TARGETS:-}"

# run_name for the log banner: the last file that sets it wins, as in Snakemake.
RUN_NAME=
for f in config.yaml "${OVERLAYS[@]}"; do
    v=$(grep -E '^run_name:' "$f" | tail -1 | sed -E 's/^run_name:[[:space:]]*"?([^"#[:space:]]*)"?.*/\1/')
    [ -n "$v" ] && RUN_NAME=$v
done
echo "[$(date +%T)] PGA workflow controller starting, run_name=${RUN_NAME:-?}, overlays: ${OVERLAYS[*]:-none}," \
     "targets: ${TGT[*]:-rule all}"
echo "[$(date +%T)] snakemake $(snakemake --version)"

dry=logs/slurm_controller/dryrun_${SLURM_JOB_ID:-manual_$$}.log
# --rerun-incomplete as in the real run: a job killed mid-write leaves outputs marked incomplete, which the real
# run redoes but a plain dry run refuses.
if ! snakemake "${TGT[@]}" --dry-run --rerun-incomplete "${TRIG[@]}" "${CFG[@]}" > "$dry" 2>&1; then
    echo "FATAL: dry run failed, see $dry" >&2
    tail -40 "$dry" >&2
    exit 1
fi
# Snakemake prints the job-stats table twice (plan and summary); take the last.
njobs=$(grep -E '^total' "$dry" | tail -1 | awk '{print $2}')
echo "[$(date +%T)] dry run OK: ${njobs:-0} jobs planned (log $dry)"
if [ "$CHECK" = 1 ]; then
    echo "[$(date +%T)] --check: stopping before submission"
    exit 0
fi

# --keep-going: one configuration failing (e.g. too few anchors left to assemble) does not stop the others.
# --rerun-incomplete: outputs of a job killed mid-write are redone instead of trusted.
# --latency-wait 60: a network filesystem can show a job's output some time after the job ends.
snakemake "${TGT[@]}" \
    --keep-going \
    --rerun-incomplete \
    -j 20 \
    --cluster 'sbatch -p {resources.slurm_partition} -c {threads} --mem {resources.mem_mb} -t {resources.runtime} -o logs/slurm/%x_%j.out -J pga_{rule}' \
    --latency-wait 60 \
    "${TRIG[@]}" \
    "${CFG[@]}"
status=$?
echo "[$(date +%T)] snakemake exited $status"
exit $status
