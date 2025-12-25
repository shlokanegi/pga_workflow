#!/usr/bin/env python
import sys
import os
from snakemake.utils import read_job_properties
from os import getenv

# --- SCRIPT ---
# The last argument is the jobscript file
jobscript = sys.argv[-1]
job_properties = read_job_properties(jobscript)

# --- PYTHON EXECUTABLE FIX for group jobs ---
# Get the python executable from the environment where snakemake was launched
python_executable = sys.executable
with open(jobscript, "r") as f:
    original_content = f.read()
# Replace the hardcoded python3 in the group job script with the correct one
modified_content = original_content.replace(
    "/usr/bin/python3 -m snakemake", f"{python_executable} -m snakemake"
)
with open(jobscript, "w") as f:
    f.write(modified_content)


# --- DEFAULTS (for jobs that don't specify resources) ---
defaults = {
    "cpus": 1,
    "mem_mb": 10, # Default to 1 GB
    "runtime": 3600, # Default to 10 minutes
    "partition": "short" # Default to the 'short' partition
}

# # Optional per-group defaults (used if no group-specific environment variable is set)
# # Keys are uppercased group names (hyphens become underscores)
# GROUP_DEFAULTS = {
#     "QUERY": {"cpus": 10, "mem_mb": 100000},         # 8 CPUs, 64 GB
#     "ANCHORS": {"cpus": 10, "mem_mb": 1000000},    # 48 CPUs, 400 GB
#     "SHASTA": {"cpus": 245, "mem_mb": 1700000},    # 200 CPUs, 1400 GB
# }

# --- PARSE RESOURCES ---
# Get threads from job properties (this comes from the rule's threads: directive)
# Snakemake tracks thread usage in the resource pool
threads = job_properties.get("threads", 1)
resources = job_properties.get("resources", {})
# Get memory from resources (this comes from the rule's resources: mem_mb: directive)
# Snakemake tracks memory usage in the resource pool
mem_mb = resources.get("mem_mb", defaults["mem_mb"])
partition = resources.get("slurm_partition", defaults["partition"])
nodelist = resources.get("slurm_nodelist", None)

# # For grouped jobs, request a configurable slice of the node instead of the entire node
# # Use environment variables to tune without editing the script.
# # Defaults aim for single-node testing with room for backfilling.
# is_group_job = 'groupid' in job_properties  # Properly detect if this is a group job
# if is_group_job:
#     # threads = 200
#     # mem_mb = 1400000
#     # Per-group overrides via environment (e.g., SMK_GROUP_CPUS_QUERY, SMK_GROUP_MEM_MB_ANCHORS)
#     group_name = str(job_properties.get('groupid', '')).upper().replace('-', '_')
#     _gd = GROUP_DEFAULTS.get(group_name, {})
#     # Precedence: group-specific env > per-group defaults dict > global env > hard default
#     group_cpus = int(getenv(f"SMK_GROUP_CPUS_{group_name}", str(_gd.get("cpus", getenv("SMK_GROUP_CPUS", "64")))))
#     group_mem_mb = int(getenv(f"SMK_GROUP_MEM_MB_{group_name}", str(_gd.get("mem_mb", getenv("SMK_GROUP_MEM_MB", "512000")))))
#     threads = group_cpus
#     mem_mb = group_mem_mb

# --- JOB NAME (handle regular vs. group jobs) ---
job_name = job_properties.get('rule', '')
if not job_name:
    job_name = job_properties.get('groupid', 'smk_group_job')

# --- SBATCH COMMAND CONSTRUCTION ---
# Each job requests its specific CPU and memory requirements
# Snakemake handles the resource pool limits - we just submit with what the job needs
cmd = (
    f"sbatch "
    f"--cpus-per-task={threads} "
    f"--mem={mem_mb}M "
    # f"--time={time_str} " # Commented out to use the cluster's default time limit
    f"--partition={partition} " # Use partition from resources or defaults
)

# Add node-specific flags if a nodelist is provided
# Without --exclusive, jobs can start on a partially-used node (no need to wait for idle node)
# Snakemake's resource pools (128 cores, 1TB memory) ensure we don't exceed the reserved amount
# Note: Other users may use unused resources on the node, but Snakemake tracks and limits
# our usage to exactly 128 cores and 1TB memory total across all our jobs
if nodelist:
    # Request the specific node (preferred) but allow sharing with other users
    # This allows jobs to start even if the node is partially used by others
    # Snakemake manages our resource pool limits to ensure we don't exceed our reservation
    cmd += f"--nodelist={nodelist} "

output_log = f"logs/wgtest_50/slurm-%j-{job_name}.out"
# Ensure the log directory exists
log_dir = os.path.dirname(output_log.replace("%j", "temp"))
os.makedirs(log_dir, exist_ok=True)

cmd += (
    f"--job-name=smk-{job_name} "
    f"--output={output_log} "
    f"{jobscript}"
)

# --- SUBMIT ---
try:
    os.system(cmd)
except Exception as e:
    print(f"Error submitting job: {e}")
    sys.exit(1)
