"""Benchmark runner for the quadratic sieve.

Runs the quadratic sieve (`factorize -m qs`) on each number in numbers.txt,
checks the factors, and appends one row per run to results.csv.

Rows up to the "final" label were measured with the original single-crate
quadraticSieve binary; later rows use the factorize CLI of the workspace.

Usage (from the repository root, after `cargo build --release`):
    python bench/run_bench.py --label baseline
    python bench/run_bench.py --label u8-sieve --min-digits 40 --max-digits 70 --runs 3
    python bench/run_bench.py --label fb20k "--args=--fb=20000" --out sweep.csv

The parser relies on these lines in the output of `factorize -v` (stdout and
stderr); keep them stable:
    "Sieving took <Duration>"
    "Gaussian took <Duration>"
    "Generated <N> smooth numbers"
    "Factors: <a>, <b>"
"""
import argparse
import csv
import datetime
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
EXE = os.path.join(ROOT, "target", "release",
                   "factorize.exe" if os.name == "nt" else "factorize")

UNITS = {"ns": 1e-9, "µs": 1e-6, "us": 1e-6, "ms": 1e-3, "s": 1.0}


def parse_duration(text):
    """Parse Rust's Debug format for Duration, e.g. '1.23s', '45.6ms'."""
    m = re.match(r"([0-9.]+)\s*(ns|µs|us|ms|s)", text.strip())
    return float(m.group(1)) * UNITS[m.group(2)] if m else None


def load_numbers():
    rows = []
    with open(os.path.join(HERE, "numbers.txt")) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                d, n, p, q = line.split()
                rows.append((int(d), int(n), int(p), int(q)))
    return rows


def run_one(n, timeout, extra_args):
    start = time.perf_counter()
    try:
        proc = subprocess.run([EXE, "-m", "qs", "-v", "-q", *extra_args, str(n)], capture_output=True, text=True,
                              encoding="utf-8", errors="replace", timeout=timeout)
    except subprocess.TimeoutExpired:
        return {"status": "timeout", "total_s": time.perf_counter() - start}
    total = time.perf_counter() - start
    out = proc.stdout + proc.stderr

    res = {"total_s": total, "sieve_s": None, "linalg_s": None, "relations": None}
    if m := re.search(r"Sieving took (\S+)", out):
        res["sieve_s"] = parse_duration(m.group(1))
    if m := re.search(r"Gaussian took (\S+)", out):
        res["linalg_s"] = parse_duration(m.group(1))
    if m := re.search(r"Generated (\d+) smooth numbers", out):
        res["relations"] = int(m.group(1))

    m = re.search(r"Factors: (\d+), (\d+)", out)
    if proc.returncode != 0:
        res["status"] = f"crash({proc.returncode})"
        res["error"] = proc.stderr.strip().splitlines()[-1:] if proc.stderr else ""
    elif m and int(m.group(1)) * int(m.group(2)) == n and int(m.group(1)) not in (1, n):
        res["status"] = "ok"
    else:
        res["status"] = "fail"
    return res


def fmt(x):
    return "" if x is None else f"{x:.3f}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", required=True, help="name of the code version being measured")
    ap.add_argument("--min-digits", type=int, default=0)
    ap.add_argument("--max-digits", type=int, default=999)
    ap.add_argument("--runs", type=int, default=1)
    ap.add_argument("--timeout", type=float, default=3600, help="seconds per run")
    ap.add_argument("--exe", help="binary to run (default: target/release)")
    ap.add_argument("--args", default="", help="extra flags for the program, e.g. \"--fb=20000 --lp=32\"")
    ap.add_argument("--out", default="results.csv", help="CSV file in bench/ to append to")
    args = ap.parse_args()

    global EXE
    if args.exe:
        EXE = os.path.abspath(args.exe)

    if not os.path.exists(EXE):
        sys.exit(f"Binary not found: {EXE}\nRun `cargo build --release` first.")

    out_path = os.path.join(HERE, args.out)
    new_file = not os.path.exists(out_path)
    with open(out_path, "a", newline="") as f:
        w = csv.writer(f)
        if new_file:
            w.writerow(["date", "label", "digits", "run", "status",
                        "total_s", "sieve_s", "linalg_s", "relations"])
        for d, n, _p, _q in load_numbers():
            if not (args.min_digits <= d <= args.max_digits):
                continue
            for run in range(1, args.runs + 1):
                r = run_one(n, args.timeout, args.args.split())
                print(f"{args.label:>12} | {d} digits | run {run} | {r['status']:>8} | "
                      f"total {fmt(r['total_s'])}s | sieve {fmt(r.get('sieve_s'))}s | "
                      f"linalg {fmt(r.get('linalg_s'))}s | relations {r.get('relations')}"
                      + (f" | {r['error']}" if r.get("error") else ""), flush=True)
                w.writerow([datetime.datetime.now().isoformat(timespec="seconds"), args.label,
                            d, run, r["status"], fmt(r["total_s"]), fmt(r.get("sieve_s")),
                            fmt(r.get("linalg_s")), r.get("relations") or ""])
                f.flush()


if __name__ == "__main__":
    main()
