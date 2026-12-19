#!/usr/bin/env python3
"""Summarize the memory and time each process used, from Nextflow trace files.

    python3 scripts/summarize_resources.py results/pipeline_info

Give it trace files, or folders that have trace-*.txt files. A task that's in
several traces because of -resume is counted once. Needs only Python 3.6+.

The requested memory comes from the mem_* labels in modules/, because the
trace's memory column is empty on Voltron. Run this from the same version of the
pipeline as the run, or the requests could be wrong.
"""

import argparse
import csv
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SIZES = {"B": 1, "KB": 1024, "MB": 1024**2, "GB": 1024**3, "TB": 1024**4}
SECONDS = {"d": 86400, "h": 3600, "m": 60, "s": 1, "ms": 0.001}
KILLED = {"137", "138", "139", "140"}  # the exit codes conf/resources.config retries

# peak_rss misses these processes' short spikes, so never suggest less memory.
# gwaslab can use about 200 GB for a moment.
HAS_SPIKES = {"MUNGE_SUMSTATS"}

COLUMNS = ["process", "tasks", "killed", "other_failed", "measured", "request_gb", "p50_gb",
           "p95_gb", "max_gb", "suggest_gb", "p50_min", "p95_min", "max_min", "p50_read_gb"]


def parse_size(text):
    """Bytes, from '1.5 GB' or a plain number (trace.raw). None if there's no value."""
    match = re.fullmatch(r"([\d.]+)\s*([KMGT]?B)?", (text or "").strip())
    return float(match.group(1)) * SIZES[match.group(2) or "B"] if match else None


def parse_time(text):
    """Seconds, from '1h 2m 3s' or plain milliseconds (trace.raw). None if there's no value."""
    text = (text or "").strip()
    if re.fullmatch(r"\d+", text):
        return int(text) / 1000
    if not re.fullmatch(r"([\d.]+(ms|[dhms])\s*)+", text):
        return None
    return sum(float(n) * SECONDS[unit] for n, unit in re.findall(r"([\d.]+)(ms|[dhms])", text))


def percentile(values, p):
    """Nearest rank, so this is always a real value. With fewer than 20 values,
    the 95th percentile is the maximum."""
    return sorted(values)[max(math.ceil(p / 100 * len(values)), 1) - 1] if values else None


def read_requests(repo):
    """GB requested on the first attempt, by process name, including names from
    'include { A as B }'."""
    requests = {}
    for path in sorted(Path(repo, "modules").glob("*.nf")):
        for block in re.split(r"^process\s+", path.read_text(), flags=re.M)[1:]:
            label = re.search(r"^\s*label\s+'mem_(\d+)'", block, flags=re.M)
            if label:
                requests[re.match(r"\w+", block).group()] = int(label.group(1))
    for name, alias in re.findall(r"include\s*{\s*(\w+)\s+as\s+(\w+)", Path(repo, "main.nf").read_text()):
        if name in requests:
            requests[alias] = requests[name]
    return requests


def find_traces(paths):
    traces = []
    for path in map(Path, paths):
        found = sorted(path.glob("trace-*.txt")) if path.is_dir() else [path]
        if not found or not all(f.is_file() for f in found):
            sys.exit("ERROR: no trace files found: {}".format(path))
        traces += found
    return traces


def read_tasks(paths):
    """Every finished attempt, once. Each attempt has its own hash, and a cached
    task keeps the hash and values of the run that made it."""
    tasks = {}
    for path in paths:
        with open(path, newline="") as f:
            rows = csv.DictReader(f, delimiter="\t")
            missing = {"hash", "process", "status", "exit", "realtime", "peak_rss", "rchar"} - set(rows.fieldnames or [])
            if missing:
                sys.exit("ERROR: {} has no {} column".format(path, ", ".join(sorted(missing))))
            for row in rows:
                if row["status"] in ("COMPLETED", "CACHED", "FAILED"):
                    tasks[row["hash"]] = row
    return list(tasks.values())


def suggest(process, request, p95, headroom):
    """The p95 plus headroom, rounded up to a multiple of 4 GB."""
    if p95 is None:
        return None
    gb = max(math.ceil(p95 * (1 + headroom) / 4) * 4, 4)
    if process in HAS_SPIKES and request is not None:
        return max(gb, request)
    return gb


def summarize(tasks, requests, headroom=0.25):
    by_process = defaultdict(list)
    for task in tasks:
        by_process[task["process"].split(":")[-1]].append(task)

    rows = []
    for process, attempts in sorted(by_process.items()):
        done = [t for t in attempts if t["status"] != "FAILED"]
        failed = [t for t in attempts if t["status"] == "FAILED"]
        killed = [t for t in failed if t["exit"] in KILLED]
        # Only finished tasks: a killed one didn't get to its real peak or time
        gb = [b / SIZES["GB"] for b in (parse_size(t["peak_rss"]) for t in done) if b is not None]
        read = [b / SIZES["GB"] for b in (parse_size(t["rchar"]) for t in done) if b is not None]
        minutes = [s / 60 for s in (parse_time(t["realtime"]) for t in done) if s is not None]
        request = requests.get(process)
        p95 = percentile(gb, 95)
        values = [process, len(done), len(killed), len(failed) - len(killed), len(gb), request,
                  percentile(gb, 50), p95, max(gb, default=None), suggest(process, request, p95, headroom),
                  percentile(minutes, 50), percentile(minutes, 95), max(minutes, default=None),
                  percentile(read, 50)]
        rows.append(dict(zip(COLUMNS, values)))
    return rows


def show(value):
    if value is None:
        return "-"
    return "{:.2f}".format(value) if isinstance(value, float) else str(value)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("traces", nargs="+", help="trace files, or folders that have them")
    parser.add_argument("--headroom", type=float, default=0.25,
                        help="extra memory to suggest above the 95th percentile (default: 0.25, for 25%%)")
    parser.add_argument("--tsv", help="also save the table to this file")
    args = parser.parse_args()

    tasks = read_tasks(find_traces(args.traces))
    if not tasks:
        sys.exit("ERROR: the trace files have no finished tasks")
    table = [COLUMNS] + [[show(row[c]) for c in COLUMNS] for row in summarize(tasks, read_requests(REPO), args.headroom)]

    widths = [max(map(len, column)) for column in zip(*table)]
    for row in table:
        print("  ".join([row[0].ljust(widths[0])] + [v.rjust(w) for v, w in zip(row[1:], widths[1:])]))
    print("\nsuggest_gb is a starting point, not a safe limit: peak_rss can miss short spikes, and can\n"
          "count shared memory more than once. Suggestions for {} never go below the\n"
          "current request. See \"Run reports\" in the README.".format(", ".join(sorted(HAS_SPIKES))))
    if args.tsv:
        with open(args.tsv, "w", newline="") as f:
            csv.writer(f, delimiter="\t", lineterminator="\n").writerows(table)


if __name__ == "__main__":
    main()
