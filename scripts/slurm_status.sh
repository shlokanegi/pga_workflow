#!/bin/bash
# The state of a SLURM job for Snakemake's --cluster-status: success, running or failed. Without it, Snakemake learns
# that a job ended only from a file the job itself writes, so it would wait forever for a job SLURM killed (time
# limit, memory, node failure).
#
#   slurm_status.sh <job id>
state=$(sacct -j "$1" -X -n -P -o State 2>/dev/null | head -1)
case "${state%% *}" in
    COMPLETED) echo success ;;
    # Not in sacct yet (just submitted), waiting, or running.
    ""|PENDING|CONFIGURING|RUNNING|COMPLETING|REQUEUED|RESIZING|SUSPENDED) echo running ;;
    *) echo failed ;;
esac
