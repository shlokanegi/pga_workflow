#!/usr/bin/env python3
"""A step's settings record: the settings it ran with (JSON, the first argument), and where and when it ran.

    settings_record.py '<settings as JSON>' > settings.json

Before each run the workflow compares the settings in every record with the config; `run` is left out of that.
"""
import json
import os
import socket
import sys
import time


def cpu_model():
    with open("/proc/cpuinfo") as f:
        for line in f:
            if line.startswith("model name"):
                return " ".join(line.split(":", 1)[1].split())
    return ""


record = json.loads(sys.argv[1])
record["run"] = {"node": socket.gethostname().split(".")[0], "cpu": cpu_model(),
                 "slurm_job": os.environ.get("SLURM_JOB_ID", ""), "finished": time.strftime("%Y-%m-%d %H:%M:%S")}
print(json.dumps(record, indent=2))
