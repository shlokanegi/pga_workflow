#!/bin/bash
# Controller job: runs Snakemake, which submits every step as its own SLURM job (partition, threads, memory and time
# from the rule) and waits for them to finish.
#
#   mkdir -p logs/slurm_controller                      # once: SLURM opens the log before the script runs
#   sbatch submit_workflow.sh [overlay.yaml ...]        # from the workflow folder
#   bash submit_workflow.sh --check [overlay.yaml ...]  # dry run only: lists the jobs, submits nothing
#
# config.yaml is read first; overlays are layered on it in the order given (mappings merged key by key, lists
# replaced), so a file holding only a `calls:` list runs those calls on the config's reads and graph.
# TARGETS="..." runs only those targets instead of the assemblies:
#   TARGETS=graph sbatch submit_workflow.sh                 # the panel graph and its haplotype index
#   TARGETS=alignments sbatch submit_workflow.sh            # everything up to the sorted alignments
#   TARGETS="all benchmark" sbatch submit_workflow.sh       # the assemblies, and each call's benchmark
#
# The controller needs little CPU or memory but must outlive the last job (a run from scratch takes about 9 h, plus
# time in the queue), so queue it where long jobs are allowed; `sbatch -p <partition>` overrides the line below.
# Submit from the workflow folder: SLURM resolves the --output path against the folder sbatch was run from.
# Cancelling the controller (scancel) also cancels the jobs it submitted.
#SBATCH --job-name=pga
#SBATCH --partition=long
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/slurm_controller/%x_%j.out
set -uo pipefail

# The workflow folder: this script's own when it is run from there (also inside an srun or salloc allocation), else
# the folder sbatch was run from (sbatch runs a copy of the script in another folder).
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
if [ -e "$here/Snakefile" ]; then cd "$here"; else cd "${SLURM_SUBMIT_DIR:-$PWD}" || exit 1; fi
[ -e Snakefile ] || { echo "FATAL: no Snakefile in $PWD; submit from the workflow folder" >&2; exit 1; }
[ -s config.yaml ] || { echo "FATAL: no config.yaml here (copy config.template.yaml to config.yaml)" >&2; exit 1; }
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
read -r -d '' -a TGT <<< "${TARGETS:-}"    # split on spaces and newlines
# --rerun-triggers and --configfile take every argument after them, so the targets come first on each command line.
# --rerun-triggers mtime: a step reruns only when one of its inputs is newer than its output. Snakemake's default
#   also reruns a step whose command changed, so an edit to the workflow would redo steps of many hours. Changed
#   settings are caught by the workflow's settings records instead (docs/DETAILS.md).
# --rerun-incomplete: the outputs of a job killed mid-write are made again instead of trusted.
COMMON=(--rerun-triggers mtime --rerun-incomplete --configfile config.yaml "${OVERLAYS[@]}")

echo "[$(date +%T)] snakemake $(snakemake --version); overlays: ${OVERLAYS[*]:-none}; targets: ${TGT[*]:-all}"
dry=logs/slurm_controller/dryrun_${SLURM_JOB_ID:-manual_$$}.log
# --cores: a dry run caps every step at its cores (1 by default), so give it enough to show each step's threads.
if ! snakemake "${TGT[@]}" --dry-run --cores 1024 "${COMMON[@]}" > "$dry" 2>&1; then
    echo "FATAL: dry run failed, see $dry" >&2
    tail -30 "$dry" >&2
    exit 1
fi
# The job table: from its header to the first blank line after it.
awk '/^job +count/ {on = 1} on && NF == 0 {exit} on' "$dry"
echo "[$(date +%T)] dry run OK (full log: $dry)"
[ "$CHECK" = 1 ] && exit 0

# --cluster-status: each job's state from SLURM, so a job SLURM kills fails its step instead of being waited for;
#   --cluster-cancel: how Snakemake cancels its jobs. Both need the job id, which sbatch --parsable prints.
# --latency-wait 60: a network filesystem can show a job's output some time after the job ends.
#
# scancel (or the time limit) sends the controller SIGTERM, and SLURM kills it 120 s later. On SIGTERM Snakemake only
# waits for its running jobs, which would then outlive it; on SIGINT it cancels them. So Snakemake runs in the
# background and the trap passes it a SIGINT. set -m: without job control, a background process ignores SIGINT.
set -m
snakemake "${TGT[@]}" \
    --keep-going \
    -j 20 \
    --cluster 'sbatch --parsable -p {resources.slurm_partition} -c {threads} --mem {resources.mem_mb} -t {resources.runtime} -o logs/slurm/%x_%j.out -J pga_{rule}' \
    --cluster-status scripts/slurm_status.sh \
    --cluster-cancel scancel \
    --max-status-checks-per-second 0.2 \
    --latency-wait 60 \
    "${COMMON[@]}" &
pid=$!
trap 'echo "[$(date +%T)] stopping: cancelling the jobs"; kill -INT "$pid" 2>/dev/null' TERM INT
wait "$pid"
status=$?
# A signal ends the first wait early: wait for Snakemake to cancel its jobs and exit.
while kill -0 "$pid" 2>/dev/null; do wait "$pid"; status=$?; done
echo "[$(date +%T)] snakemake exited $status"
exit $status
