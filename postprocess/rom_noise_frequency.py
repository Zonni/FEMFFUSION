#!/usr/bin/env python3
"""Tables and figures of a ROM_Noise run, read from the `.out` file.

A `ROM_Noise = true` run appends a `----- ROM NOISE OVER FREQUENCY -----`
section to its `.out`: the test frequencies, and for every snapshot-frequency
rule the basis size and the mean and max relative L2 error for each number of
snapshot frequencies K, the error against frequency at `ROM_Noise_K_Show`, and
the singular values at the largest K. This script prints the error table and
writes three figures next to the `.out` (or into --outdir):

    <stem>_error_vs_K.png      mean and max relative error against K, per rule
    <stem>_error_vs_f.png      max relative error against frequency at K_show
    <stem>_singular_values.png normalised singular values at the largest K

Usage:
    rom_noise_frequency.py morereactors/2D_C5G7_noise/NN1.1/c5g7_ref0_FE1_DIFF_ROM.out
"""
import argparse
import os
import re

import numpy as np


def read_blocks(filename):
    """Map every `Headline:` line ending in a colon to the numbers on the next line."""
    with open(filename) as f:
        lines = f.readlines()
    start = next(i for i, l in enumerate(lines) if "ROM NOISE OVER FREQUENCY" in l)
    blocks, scalars = {}, {}
    for i in range(start, len(lines)):
        line = lines[i].strip()
        if line.endswith(":") and i + 1 < len(lines):
            try:
                blocks[line[:-1]] = np.array([float(x) for x in lines[i + 1].split()])
            except ValueError:
                pass
        elif ": " in line:
            key, _, value = line.partition(": ")
            scalars[key] = value
    return blocks, scalars


def rules_in(blocks):
    return [m.group(1) for k in blocks for m in [re.fullmatch(r"ROM dim \((\w+)\)", k)] if m]


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("out_file")
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args()

    blocks, scalars = read_blocks(args.out_file)
    rules = rules_in(blocks)
    k_list = blocks["K list"].astype(int)
    freqs = blocks["Test frequencies (Hz)"]

    print(f"DoFs {scalars.get('DoFs')}, {len(freqs)} test frequencies, "
          f"FOM tolerance {scalars.get('KSP_Noise_Tolerance')}")
    header = f"{'K':>3} " + " ".join(f"{r + ' mean':>14} {r + ' max':>14} {'r':>4}" for r in rules)
    print(header)
    for j, k in enumerate(k_list):
        row = f"{k:>3} "
        for r in rules:
            row += (f"{blocks[f'Mean Rel Error ({r})'][j]:>14.3e} "
                    f"{blocks[f'Max Rel Error ({r})'][j]:>14.3e} "
                    f"{int(blocks[f'ROM dim ({r})'][j]):>4} ")
        print(row)

    fom_f = float(scalars["FOM time per frequency, all source directions (s)"])
    for r in rules:
        rom_f = blocks[f"ROM online time per frequency ({r}) (s)"][-1]
        print(f"{r}: ROM online {rom_f:.3e} s per frequency at K = {k_list[-1]}, "
              f"FOM {fom_f:.3e} s, speed-up {fom_f / rom_f:.0f}x")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    outdir = args.outdir or os.path.dirname(os.path.abspath(args.out_file))
    stem = os.path.join(outdir, os.path.splitext(os.path.basename(args.out_file))[0])

    fig, ax = plt.subplots(figsize=(6, 4))
    for r in rules:
        line, = ax.semilogy(k_list, blocks[f"Mean Rel Error ({r})"], "o-", label=f"{r} mean")
        ax.semilogy(k_list, blocks[f"Max Rel Error ({r})"], "s--", color=line.get_color(),
                    label=f"{r} max")
    ax.set_xlabel("Snapshot frequencies K")
    ax.set_ylabel("Relative L2 error")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(stem + "_error_vs_K.png", dpi=150)

    fig, ax = plt.subplots(figsize=(6, 4))
    for r in rules:
        key = next((k for k in blocks if k.startswith(f"Max Rel Error vs f ({r},")), None)
        if key is None:
            continue
        ax.loglog(freqs, blocks[key], "-", label=key.replace("Max Rel Error vs f ", ""))
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("Max relative L2 error over source groups")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(stem + "_error_vs_f.png", dpi=150)

    fig, ax = plt.subplots(figsize=(6, 4))
    for r in rules:
        key = next((k for k in blocks if k.startswith(f"Singular values ({r},")), None)
        if key is None:
            continue
        sv = blocks[key]
        ax.semilogy(np.arange(1, len(sv) + 1), sv / sv[0], ".-", label=key.replace("Singular values ", ""))
    ax.set_xlabel("Index")
    ax.set_ylabel("sigma / sigma_1")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(stem + "_singular_values.png", dpi=150)
    print("Figures written to", stem + "_*.png")


if __name__ == "__main__":
    main()
