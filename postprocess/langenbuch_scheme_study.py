#!/usr/bin/env python3
"""Compare time schemes on a transient from the `.out` files FEMFFUSION writes.

Each `.out` of a transient ends with a `Time vector` and a `Total Power vector`
block. This script takes several such files, one per (scheme, dt), interpolates
the power at a set of report times, and prints the error of every run against a
reference run (by default the finest step of the same scheme), the observed
convergence order, and the wall time read from the `Wall Time` block.

Usage:
    langenbuch_scheme_study.py --ref-times 10 20 30 40 50 60 \
        --run implicit-exponential 0.2 ie_0.2.out \
        --run implicit-exponential 0.1 ie_0.1.out ... \
        --run backward-euler 0.2 be_0.2.out ...
    Optionally --reference <file.out> to use one run as the reference for all.
"""
import argparse
import math
import sys

import numpy as np


def read_block(filename, headline):
    """Return the numbers of the line that follows `headline` in a .out file."""
    with open(filename) as f:
        lines = f.readlines()
    for i, line in enumerate(lines):
        if line.strip() == headline:
            return np.array([float(x) for x in lines[i + 1].split()])
    raise KeyError(f"{headline!r} not found in {filename}")


def power_at(filename, times):
    t = read_block(filename, "Time vector")
    p = read_block(filename, "Total Power vector")
    return np.interp(times, t, p)


def wall_time(filename):
    try:
        return read_block(filename, "Wall Time")[-1]
    except KeyError:
        return math.nan


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", nargs=3, action="append", metavar=("SCHEME", "DT", "OUT"),
                    required=True, help="one transient: scheme name, time step, .out file")
    ap.add_argument("--ref-times", nargs="+", type=float, default=[10, 20, 30, 40, 50, 60])
    ap.add_argument("--reference", help=".out used as reference for every run "
                    "(default: finest dt of each scheme)")
    args = ap.parse_args()

    runs = {}
    for scheme, dt, out in args.run:
        runs.setdefault(scheme, []).append((float(dt), out))
    for scheme in runs:
        runs[scheme].sort(reverse=True)  # coarse to fine

    times = np.array(args.ref_times)
    print(f"report times: {' '.join(f'{t:g}' for t in times)} s\n")

    for scheme, cases in runs.items():
        ref_file = args.reference or cases[-1][1]
        p_ref = power_at(ref_file, times)
        print(f"== {scheme}   (reference: {ref_file})")
        print(f"{'dt':>8s} {'max rel err':>12s} {'err at t_end':>13s} {'order':>7s} {'wall [s]':>9s}")
        prev = None
        for dt, out in cases:
            p = power_at(out, times)
            err = np.abs(p - p_ref) / np.abs(p_ref)
            order = ""
            if prev is not None and prev[1] > 0 and err.max() > 0:
                order = f"{math.log(prev[1] / err.max()) / math.log(prev[0] / dt):7.2f}"
            print(f"{dt:8g} {err.max():12.3e} {err[-1]:13.3e} {order:>7s} {wall_time(out):9.1f}")
            prev = (dt, err.max())
        print()

    if len(runs) == 2:
        (s1, c1), (s2, c2) = runs.items()
        common = sorted(set(dt for dt, _ in c1) & set(dt for dt, _ in c2))
        if common:
            print(f"== {s1} versus {s2} at the same dt (max relative power difference)")
            f1 = dict(c1)
            f2 = dict(c2)
            for dt in common:
                d = np.abs(power_at(f1[dt], times) - power_at(f2[dt], times)) / np.abs(power_at(f1[dt], times))
                print(f"{dt:8g} {d.max():12.3e}")


if __name__ == "__main__":
    sys.exit(main())
