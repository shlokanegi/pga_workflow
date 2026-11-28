#!/bin/bash
#SBATCH --job-name=snakemake_workflow
#SBATCH --nodelist=phoenix-23
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --mem=1000000M
#SBATCH --partition=long
#SBATCH --output=logs/wgtest_50/snakemake_wrapper_%j.out

# This wrapper script reserves 128 cores and 1TB memory on phoenix-16
# WITHOUT --exclusive, so it can start immediately when phoenix-16 has >=128 cores 
# and >=1TB available (doesn't need to wait for idle node).
# Once running, this allocation is yours - SLURM guarantees you have those resources.
# Other users can use remaining resources on the node, but your 128 cores/1TB are reserved.
# Snakemake then runs inside this allocation in local mode, managing all jobs
# as processes within this reservation (no additional SLURM submissions needed).

# Ensure log directory exists
mkdir -p logs/wgtest_50

# Change to the workflow directory
cd /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly

echo "Starting Snakemake workflow in reserved allocation at $(date)"
echo "Reserved resources: 128 cores, 1000000 MB (1TB) memory"
echo "Node: $(hostname)"
echo "Allocated CPUs: $SLURM_CPUS_PER_TASK"
echo "Allocated Memory: $SLURM_MEM_PER_NODE MB"

# Run Snakemake with local execution (jobs run as processes within this allocation)
# Use --cores 128 to match the allocated resources
# Use --resources to set the memory limit (Snakemake will track memory usage)
# Note: 'cores' is not a resource - it's handled by --cores flag. Only custom resources go in --resources.
# Do NOT use --profile since we want local execution, not cluster submission
snakemake \
    --cores 128 \
    --resources mem_mb=1000000 \
    --snakefile workflow/Snakefile \
    --configfile config_ontR10.yaml \
    --latency-wait 10 \
    --keep-going \
    --rerun-incomplete \
    --keep-incomplete \
    --printshellcmds \
    --use-singularity \
    --singularity-args "-B /private/groups/,/data,/private/groups/migalab/shnegi/vg_anchors_project/test_shasta2/shasta2.so:/workspace/shasta2.so,/private/groups/migalab/shnegi/vg_anchors_project/test_shasta2/Assemble.py:/workspace/Assemble.py,/private/groups/migalab/shnegi/vg_anchors_project/test_shasta2/libtheseus.so:/workspace/libtheseus.so"

exit_code=$?
echo "Snakemake workflow completed at $(date) with exit code $exit_code"
exit $exit_code
