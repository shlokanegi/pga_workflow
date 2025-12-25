#!/usr/bin/env python3
"""
Parses a directory of Snakemake Slurm output files (.out) and generates
an interactive HTML Gantt chart showing the execution timeline of all rules.

Handles rules with and without chunk_ids.

Example Usage:
python plot_gantt.py /path/to/your/logs timeline.html

python scripts/plot_gantt.py \
    /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/logs/wgtest_50 workflow_stats/wgtest_50_timeline.html

OR

python scripts/plot_gantt.py \
    workflow_stats/ workflow_stats/wgtest_30_timeline.html \
    --snakemake-log /private/groups/migalab/shnegi/vg_anchors_project/test_lr_giraffe_assembly/.snakemake/log/2025-11-05T085205.119761.snakemake.log

"""
import os
import re
import argparse
import pandas as pd
import plotly.express as px
from datetime import datetime

# Regex patterns to find info in the log files
# [Fri Oct 31 07:45:18 2025] or [Mon Nov  3 16:11:41 2025] (note: Python pads single-digit days with a space)
TIMESTAMP_RE = re.compile(r"\[(\w{3} \w{3}\s+\d{1,2} \d{2}:\d{2}:\d{2} \d{4})\]")
# rule query_gbz_gaf_db_using_between:
RULE_RE = re.compile(r"rule ([\w_]+):")
# wildcards: k=16, ds=, sample_id=PAW70337, region_id=wgtest_new_3, chunk_id=44
CHUNK_ID_RE = re.compile(r"chunk_id=(\d+)")
JOBID_RE = re.compile(r"jobid:\s*(\d+)")
FINISHED_JOB_RE = re.compile(r"Finished job\s+(\d+)\.")

def parse_slurm_log(filepath):
    """
    Parses a single Slurm .out file to find the rule name, chunk ID (if present),
    and start/end timestamps.
    """
    rule_name = None
    chunk_id = None  # Make chunk_id optional
    start_time_str = None
    end_time_str = None

    try:
        with open(filepath, 'r') as f:
            for line in f:
                # Find first timestamp (start time)
                if not start_time_str:
                    match = TIMESTAMP_RE.search(line)
                    if match:
                        start_time_str = match.group(1)
                
                # Find rule name
                if not rule_name:
                    match = RULE_RE.search(line)
                    if match:
                        rule_name = match.group(1)
                
                # Find chunk ID (if it exists)
                if not chunk_id: # Only search if not already found
                    match = CHUNK_ID_RE.search(line)
                    if match:
                        chunk_id = match.group(1)
                
                # Find last timestamp (end time)
                # This will keep updating until the end of the file
                match = TIMESTAMP_RE.search(line)
                if match:
                    end_time_str = match.group(1)
        
        # --- MODIFIED CHECK ---
        # Check if we found the *essential* info. chunk_id is optional.
        if not all([rule_name, start_time_str, end_time_str]):
            if os.path.getsize(filepath) < 100: # Skip empty/minimal logs
                 print(f"Skipping empty or minimal log: {filepath}")
                 return None
            print(f"Skipping {filepath}: Missing essential data (Rule: {rule_name}, Start: {start_time_str}, End: {end_time_str})")
            return None

        # Convert timestamps to datetime objects
        time_format = "%a %b %d %H:%M:%S %Y"
        start_time = datetime.strptime(start_time_str, time_format)
        end_time = datetime.strptime(end_time_str, time_format)
        
        # Calculate runtime
        runtime = end_time - start_time
        
        # --- MODIFIED TASK LABEL ---
        # Create a display label based on whether chunk_id was found
        if chunk_id:
            task_label = f"{rule_name}_{chunk_id}"
            chunk_id_display = chunk_id
        else:
            task_label = rule_name
            chunk_id_display = "N/A" # For the hover data

        return {
            "Task": task_label,
            "Start": start_time,
            "Finish": end_time,
            "Rule": rule_name, # This is the raw rule name, for coloring
            "chunk_id": chunk_id_display, # Use "N/A" for clarity in hover
            "runtime_sec": runtime.total_seconds(),
            "runtime_str": str(runtime)
        }

    except FileNotFoundError:
        print(f"Error: File not found {filepath}")
        return None
    except Exception as e:
        print(f"Error parsing {filepath}: {e}")
        return None

def parse_snakemake_log(filepath):
    """
    Parses a consolidated Snakemake log to extract job start/end times per rule.
    Matches entries like:
      [TIMESTAMP]
      rule NAME:
      ...
      jobid: N
      wildcards: ... chunk_id=K ...
      ...
      [TIMESTAMP]
      Finished job N.
    """
    results = []
    active_by_id = {}
    active_stack_by_key = {}  # key: (rule, chunk_id or None) -> list[dict]
    last_timestamp_str = None

    def finalize_job(job, end_time_str):
        try:
            time_format = "%a %b %d %H:%M:%S %Y"
            start_time = datetime.strptime(job["start_time_str"], time_format)
            end_time = datetime.strptime(end_time_str, time_format)
            runtime = end_time - start_time
            chunk_id = job.get("chunk_id")
            rule_name = job["rule"]
            if chunk_id:
                task_label = f"{rule_name}_{chunk_id}"
                chunk_id_display = chunk_id
            else:
                task_label = rule_name
                chunk_id_display = "N/A"
            results.append({
                "Task": task_label,
                "Start": start_time,
                "Finish": end_time,
                "Rule": rule_name,
                "chunk_id": chunk_id_display,
                "runtime_sec": runtime.total_seconds(),
                "runtime_str": str(runtime)
            })
        except Exception as e:
            print(f"Skipping job due to parse error: {e}")

    try:
        with open(filepath, "r") as f:
            for raw_line in f:
                line = raw_line.rstrip("\n")

                ts_match = TIMESTAMP_RE.search(line)
                if ts_match:
                    last_timestamp_str = ts_match.group(1)

                rule_match = RULE_RE.search(line)
                if rule_match and last_timestamp_str:
                    rule_name = rule_match.group(1)
                    job = {
                        "rule": rule_name,
                        "start_time_str": last_timestamp_str,
                        "jobid": None,
                        "chunk_id": None,
                    }
                    # Push to stack by (rule, chunk_id=None) for now
                    key = (rule_name, None)
                    active_stack_by_key.setdefault(key, []).append(job)

                jobid_match = JOBID_RE.search(line)
                if jobid_match:
                    jobid = jobid_match.group(1)
                    # Assign to the most recent job without jobid
                    # Prefer the last started job across all stacks
                    candidate = None
                    # Search stacks from most recent entries
                    for stack in active_stack_by_key.values():
                        if stack and stack[-1].get("jobid") is None:
                            candidate = stack[-1]
                    if candidate is not None:
                        candidate["jobid"] = jobid
                        active_by_id[jobid] = candidate

                if "wildcards:" in line:
                    chunk_match = CHUNK_ID_RE.search(line)
                    if chunk_match:
                        cid = chunk_match.group(1)
                        # Assign to the most recent job lacking chunk_id
                        candidate = None
                        for stack in active_stack_by_key.values():
                            if stack and stack[-1].get("chunk_id") is None:
                                candidate = stack[-1]
                        if candidate is not None:
                            # Update stack key if needed
                            old_key = (candidate["rule"], None)
                            candidate["chunk_id"] = cid
                            new_key = (candidate["rule"], cid)
                            # Move job between stacks to reflect key change
                            if old_key in active_stack_by_key and active_stack_by_key[old_key]:
                                try:
                                    active_stack_by_key[old_key].remove(candidate)
                                    if not active_stack_by_key[old_key]:
                                        active_stack_by_key.pop(old_key, None)
                                except ValueError:
                                    pass
                            active_stack_by_key.setdefault(new_key, []).append(candidate)

                finished_match = FINISHED_JOB_RE.search(line)
                if finished_match and last_timestamp_str:
                    finished_id = finished_match.group(1)
                    job = active_by_id.pop(finished_id, None)
                    if job is None:
                        # Fallback: if jobid missing, try to close the most recent job
                        # Use any non-empty stack's last job
                        candidate = None
                        for stack in active_stack_by_key.values():
                            if stack:
                                candidate = stack[-1]
                        job = candidate
                    if job is not None:
                        finalize_job(job, last_timestamp_str)
                        # Remove from stack where it resides
                        key = (job["rule"], job.get("chunk_id"))
                        if key in active_stack_by_key and job in active_stack_by_key[key]:
                            active_stack_by_key[key].remove(job)
                            if not active_stack_by_key[key]:
                                active_stack_by_key.pop(key, None)

        return results
    except FileNotFoundError:
        print(f"Error: File not found {filepath}")
        return []
    except Exception as e:
        print(f"Error parsing snakemake log {filepath}: {e}")
        return []

def main():
    parser = argparse.ArgumentParser(
        description="Create an HTML Gantt chart from Snakemake Slurm logs."
    )
    parser.add_argument(
        "log_directory", 
        type=str, 
        help="Directory containing the Slurm .out files."
    )
    parser.add_argument(
        "output_html", 
        type=str, 
        help="Name of the output HTML file (e.g., timeline.html)."
    )
    parser.add_argument(
        "--snakemake-log",
        dest="snakemake_log",
        type=str,
        default=None,
        help="Path to a single consolidated Snakemake log file. If provided, this will be used instead of per-rule slurm logs."
    )
    args = parser.parse_args()

    job_data = []

    if args.snakemake_log:
        print(f"Parsing Snakemake log: {args.snakemake_log}")
        job_data = parse_snakemake_log(args.snakemake_log)
    else:
        # Walk through the directory and find all slurm .out files
        for root, _, files in os.walk(args.log_directory):
            for file in files:
                if file.startswith("slurm-") and file.endswith(".out"):
                    filepath = os.path.join(root, file)
                    data = parse_slurm_log(filepath)
                    if data:
                        job_data.append(data)

    if not job_data:
        print("No valid job data found. Exiting.")
        return

    # Convert to DataFrame for easier plotting
    df = pd.DataFrame(job_data)
    
    # Sort by Start time to order the bars.
    df = df.sort_values(by="Start", ascending=True)
    
    # Calculate total workflow runtime (from earliest start to latest end)
    earliest_start = df["Start"].min()
    latest_end = df["Finish"].max()
    total_runtime = latest_end - earliest_start
    total_runtime_seconds = total_runtime.total_seconds()
    
    # Format total runtime in a human-readable way
    hours = int(total_runtime_seconds // 3600)
    minutes = int((total_runtime_seconds % 3600) // 60)
    seconds = int(total_runtime_seconds % 60)
    
    if hours > 0:
        total_runtime_str = f"{hours}h {minutes}m {seconds}s"
    elif minutes > 0:
        total_runtime_str = f"{minutes}m {seconds}s"
    else:
        total_runtime_str = f"{seconds}s"
    
    print(f"Successfully parsed {len(df)} job logs.")
    print(f"Total workflow runtime: {total_runtime_str} ({total_runtime})")
    print("Generating interactive Gantt chart...")

    # Create title with total runtime (Plotly supports HTML in titles)
    title_text = f"Snakemake Job Execution Timeline<br><span style='font-size: 14px; color: #666;'>Total Runtime: {total_runtime_str}</span>"
    
    # Create the interactive Gantt chart using Plotly Express
    fig = px.timeline(
        df,
        x_start="Start",
        x_end="Finish",
        y="Task", # The Y-axis now has the combined "rule_chunk" or "rule"
        color="Rule", # This colors the bars by rule name
        title=title_text,
        hover_data=["chunk_id", "runtime_str"] # Data to show on hover
    )

    # Update axis labels
    fig.update_layout(
        xaxis_title="Execution Timeline (wall-clock)",
        yaxis_title="Job", # Y-axis now shows rule or rule_chunk
        font=dict(
            family="Arial, sans-serif",
            size=12
        )
    )
    
    # Make the Y-axis labels static and respect the sorted order
    fig.update_yaxes(autorange="reversed")

    # Save the plot to an HTML file
    fig.write_html(args.output_html)
    print(f"Successfully created plot: {args.output_html}")

if __name__ == "__main__":
    main()
