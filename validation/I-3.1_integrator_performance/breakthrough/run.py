#!/usr/bin/env python3
"""Run the full-breakthrough benchmark and record the wall and CPU time of every simulation.

    python run.py                 # run every simulation in manifest.csv, 8 at a time, each timed three times
    python run.py --jobs 4        # fewer concurrent runs, for less contention in the timings (the paper batches)
    python run.py --match methods # only directories containing this substring
    python run.py --match a b     # only directories containing any of the substrings
    python run.py --binary PATH   # another Ruptura binary, e.g. a frozen copy while build/ruptura is rebuilt
    python run.py --repeats 1     # time every run once (default 3)

Wall times, CPU times (user + system of the run, from /usr/bin/time), and return codes go to results.csv:
elapsed_seconds and cpu_seconds are the medians over the repeats, elapsed_all and cpu_all every value.  Each run
writes run.log in its directory (that of the last repeat).  Rows of simulations that are not rerun are kept.
"""

from __future__ import annotations

import argparse
import csv
import statistics
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SIMULATION_DIR = ROOT / "simulations"
MANIFEST_PATH = ROOT / "manifest.csv"
RESULTS_PATH = ROOT / "results.csv"
RUPTURA_BINARY = ROOT.parents[2] / "build" / "ruptura"
FIELDS = ("directory", "return_code", "elapsed_seconds", "elapsed_all", "cpu_seconds", "cpu_all")


def run_simulation(row: dict, binary: Path, repeats: int) -> dict:
    directory = SIMULATION_DIR / row["directory"]
    elapsed = []
    cpu = []
    for _ in range(repeats):
        started = time.perf_counter()
        with (directory / "run.log").open("w", encoding="utf-8") as log:
            completed = subprocess.run(["/usr/bin/time", "-p", str(binary)], cwd=directory, stdout=log,
                                       stderr=subprocess.STDOUT)
        elapsed.append(time.perf_counter() - started)
        cpu.append(0.0)
        for line in (directory / "run.log").read_text(encoding="utf-8").splitlines():
            words = line.split()
            if len(words) == 2 and words[0] in ("user", "sys"):
                cpu[-1] += float(words[1])
        if completed.returncode != 0:
            break
    return {
        "directory": row["directory"],
        "return_code": completed.returncode,
        "elapsed_seconds": f"{statistics.median(elapsed):.6f}",
        "elapsed_all": " ".join(f"{seconds:.6f}" for seconds in elapsed),
        "cpu_seconds": f"{statistics.median(cpu):.2f}",
        "cpu_all": " ".join(f"{seconds:.2f}" for seconds in cpu),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--match", nargs="+", help="run only directories containing any of these substrings")
    parser.add_argument("--binary", type=Path, default=RUPTURA_BINARY, help="Ruptura binary (default: build/ruptura)")
    parser.add_argument("--repeats", type=int, default=3, help="time every simulation this many times (default 3)")
    arguments = parser.parse_args()
    if arguments.repeats < 1:
        raise SystemExit("--repeats must be at least 1")
    if not arguments.binary.is_file():
        raise SystemExit(f"Ruptura binary not found at {arguments.binary}")

    with MANIFEST_PATH.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    selected = [row for row in rows if not arguments.match or any(match in row["directory"] for match in arguments.match)]
    if not selected:
        raise SystemExit("no matching simulations; run generate.py first")
    # Longest runs first, so that the pool does not end with one long run on its own.
    selected.sort(key=lambda row: float(row["time_step"]))

    preserved = []
    if RESULTS_PATH.is_file():
        chosen = {row["directory"] for row in selected}
        with RESULTS_PATH.open(newline="", encoding="utf-8") as stream:
            preserved = [row for row in csv.DictReader(stream) if row["directory"] not in chosen]

    results = []
    with ThreadPoolExecutor(max_workers=arguments.jobs) as executor:
        futures = [executor.submit(run_simulation, row, arguments.binary, arguments.repeats) for row in selected]
        for count, future in enumerate(as_completed(futures), start=1):
            result = future.result()
            results.append(result)
            status = "ok" if result["return_code"] == 0 else f"FAILED ({result['return_code']})"
            print(f"[{count}/{len(selected)}] {status} {float(result['elapsed_seconds']):8.1f} s  {result['directory']}",
                  flush=True)

    with RESULTS_PATH.open("w", newline="", encoding="utf-8") as stream:
        # restval: rows kept from a batch without CPU time get empty CPU columns.
        writer = csv.DictWriter(stream, fieldnames=FIELDS, restval="")
        writer.writeheader()
        writer.writerows(preserved)
        writer.writerows(results)
    failures = sum(int(result["return_code"]) != 0 for result in results)
    print(f"\n{len(results) - failures}/{len(results)} simulations completed")


if __name__ == "__main__":
    main()
