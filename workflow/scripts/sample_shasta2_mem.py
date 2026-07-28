#!/usr/bin/env python3
"""Sidecar memory sampler for shasta2 processes.

Polls every N seconds for every process named `shasta2` on this host (configurable),
appends one line per sample-per-process to a TSV. Run it in the background BEFORE
launching snakemake and kill it after the run completes; plot afterwards with
`plot_shasta2_mem.py`.

Each row carries the process's stable identity (pid + unix-start-time) so runs
that re-use PIDs don't get smushed into one curve. The cmdline is also captured
so the plotter can extract the chunk id.

Usage:
  python sample_shasta2_mem.py OUT.tsv [--interval 5] [--proc-name shasta2]

To use during a snakemake run:
  python workflow/scripts/sample_shasta2_mem.py /tmp/shasta2_mem.tsv --interval 5 &
  SAMPLER=$!
  snakemake --profile workflow/slurm_profile --snakefile workflow/Snakefile ...
  kill $SAMPLER
  python workflow/scripts/plot_shasta2_mem.py /tmp/shasta2_mem.tsv --out shasta2_mem.png
"""
import argparse, os, subprocess, sys, time


def list_pids(proc_name):
    try:
        r = subprocess.run(["pgrep", "-x", proc_name], capture_output=True, text=True)
        return [int(p) for p in r.stdout.split()]
    except Exception:
        return []


def read_proc_stats(pid):
    """Return (rss_kb, vsz_kb, name, cmd, start_unix) or None if process gone."""
    try:
        with open(f"/proc/{pid}/status") as f:
            rss = vsz = name = None
            for line in f:
                if line.startswith("VmRSS:"):
                    rss = int(line.split()[1])      # kB
                elif line.startswith("VmSize:"):
                    vsz = int(line.split()[1])      # kB
                elif line.startswith("Name:"):
                    name = line.split()[1]
        if rss is None or vsz is None:
            return None
        with open(f"/proc/{pid}/cmdline", "rb") as f:
            cmd = f.read().replace(b"\0", b" ").decode("utf-8", errors="ignore").strip()
        with open(f"/proc/{pid}/stat") as f:
            stat_fields = f.read().split()
        # field 22 (index 21) = starttime in clock ticks since boot
        start_jif = int(stat_fields[21])
        hz = os.sysconf(os.sysconf_names["SC_CLK_TCK"])
        # boot time (seconds since unix epoch) from /proc/uptime + current time
        with open("/proc/uptime") as f:
            uptime_sec = float(f.read().split()[0])
        boot_unix = time.time() - uptime_sec
        start_unix = boot_unix + (start_jif / hz)
        return rss, vsz, name, cmd[:1000], start_unix
    except (FileNotFoundError, ProcessLookupError, ValueError, IndexError):
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("output_tsv", help="Where to write the sample TSV (appended to if exists).")
    ap.add_argument("--interval", type=float, default=5.0,
                    help="Seconds between samples (default 5).")
    ap.add_argument("--proc-name", default="shasta2",
                    help="Process name to track (default 'shasta2').")
    args = ap.parse_args()

    append_mode = os.path.exists(args.output_tsv) and os.path.getsize(args.output_tsv) > 0
    f = open(args.output_tsv, "a" if append_mode else "w")
    if not append_mode:
        f.write("timestamp\tpid\tname\trss_kb\tvsz_kb\tstart_unix\tcmd\n")
        f.flush()

    print(f"sampling {args.proc_name!r} processes every {args.interval}s -> {args.output_tsv}",
          file=sys.stderr, flush=True)

    try:
        while True:
            now = int(time.time())
            for pid in list_pids(args.proc_name):
                s = read_proc_stats(pid)
                if s is None:
                    continue
                rss, vsz, name, cmd, start_unix = s
                f.write(f"{now}\t{pid}\t{name}\t{rss}\t{vsz}\t{start_unix:.3f}\t{cmd}\n")
            f.flush()
            time.sleep(args.interval)
    except KeyboardInterrupt:
        print("\nsampler interrupted", file=sys.stderr)
    finally:
        f.close()


if __name__ == "__main__":
    main()
