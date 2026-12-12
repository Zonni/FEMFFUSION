#!/usr/bin/env python3
"""Tables and figures of the three BIBLIS noise ROM studies, from their `.out` files.

`ROM_Noise_Parameter` = frequency, location or joint each append one section to
their `.out`:

    ----- ROM NOISE OVER FREQUENCY -----                 (frequency)
    ----- ROM NOISE OVER LOCATION -----                  (location)
    ----- ROM NOISE OVER LOCATION AND FREQUENCY -----    (joint)

This script prints the tables in the shape of the MATLAB BIBLIS noise studies
(ROM/POD_FDM_BIBLIS_NOISE in the MATLAB code), with the time of one full-order
solve against one reduced query, and writes these figures into --outdir
(default: the folder of the first .out given), named after --prefix
(default biblis_rom):

    biblis_rom_frequency_error_vs_K.png  mean and max error against K, per rule
    biblis_rom_location_error_vs_K.png   untrained-assembly errors against K, per rule
    biblis_rom_location_map.png          error per assembly on the core map, per rule
    biblis_rom_joint_error_vs_f.png      mean error across the band, per K and rule
    biblis_rom_singular_values.png       normalised singular values of each study

Every study is optional. Errors are relative L2 norms of the scalar-flux noise.

Usage:
    rom_noise_biblis.py --frequency morereactors/2D_biblis_noise_rom/biblis_FE3_ROM_frequency.out \\
                        --location  morereactors/2D_biblis_noise_rom/biblis_FE3_ROM_location.out \\
                        --joint     morereactors/2D_biblis_noise_rom/biblis_FE3_ROM_joint.out
"""
import argparse
import os
import re

import numpy as np

SECTIONS = {"frequency": "ROM NOISE OVER FREQUENCY -----",
            "location": "ROM NOISE OVER LOCATION -----",
            "joint": "ROM NOISE OVER LOCATION AND FREQUENCY -----"}
RULE_ORDER = ["log", "chebyshev", "greedy"]


def read_section(filename, study):
    """Map every `Headline:` line to the numbers on the next line, and every
    `key: value` line to its value, from the last section of this study."""
    with open(filename) as f:
        lines = f.readlines()
    starts = [i for i, l in enumerate(lines) if l.strip().endswith(SECTIONS[study])]
    if not starts:
        raise SystemExit(f"{filename}: no '{SECTIONS[study]}' section")
    blocks, scalars = {}, {}
    for i in range(starts[-1], len(lines)):
        line = lines[i].strip()
        if line.startswith("-----") and i > starts[-1]:
            break
        if line.endswith(":") and i + 1 < len(lines):
            try:
                blocks[line[:-1]] = np.array([float(x) for x in lines[i + 1].split()])
            except ValueError:
                pass
        elif ": " in line:
            key, _, value = line.partition(": ")
            scalars[key] = value
    return blocks, scalars


def header(scalars, what):
    print(f"\n=== {what} ===")
    print(f"DoFs {scalars.get('DoFs')}, KSP_Noise_Tolerance "
          f"{scalars.get('KSP_Noise_Tolerance', '').split()[0]}, "
          f"singular value cutoff {scalars.get('Singular value cutoff')}")


def frequency_table(blocks, scalars):
    header(scalars, "Frequency")
    rules = [m.group(1) for k in blocks for m in [re.fullmatch(r"ROM dim \((\w+)\)", k)] if m]
    rules.sort(key=lambda r: RULE_ORDER.index(r) if r in RULE_ORDER else len(RULE_ORDER))
    k_list = blocks["K list"].astype(int)
    print(f"{'K':>3} " + " ".join(f"{r + ' mean':>15} {r + ' max':>15}" for r in rules)
          + f" {'r':>4}")
    for j, k in enumerate(k_list):
        row = f"{k:>3} " + " ".join(f"{blocks[f'Mean Rel Error ({r})'][j]:>15.2e} "
                                    f"{blocks[f'Max Rel Error ({r})'][j]:>15.2e}" for r in rules)
        print(row + f" {int(blocks[f'ROM dim ({rules[-1]})'][j]):>4}")
    fom = float(scalars["FOM time per solve (s)"])
    for r in rules:
        rom = blocks[f"ROM time per query ({r}) (s)"][-1]
        print(f"{r}: FOM {fom:.3e} s per solve, ROM {rom:.3e} s per query at "
              f"K = {k_list[-1]}, ratio {fom / rom:.0f}")
    return rules, k_list


def rules_of(blocks):
    """Sampling rules present, from the `ROM dim (rule)` blocks."""
    return [m.group(1) for k in blocks for m in [re.fullmatch(r"ROM dim \((\w+)\)", k)] if m]


def location_table(blocks, scalars):
    header(scalars, f"Location, {scalars.get('Frequency (Hz)')} Hz, "
                    f"{scalars.get('N_Locations')} assemblies")
    fom = float(scalars["FOM time per solve (s)"])
    k_list = blocks["K list"].astype(int)
    cols = ["ROM dim", "Mean Rel Error", "Max Rel Error",
            "Mean Rel Error, untrained locations", "Max Rel Error, untrained locations",
            "Mean Rel Error of the best approximation in span(V)",
            "Max Rel Error at training locations", "ROM time per query"]
    names = ["r", "mean", "max", "untr mean", "untr max", "best mean",
             "max trained", "ROM query s"]
    for rule in rules_of(blocks):
        print(f"-- {rule}")
        print(f"{'K':>5} " + " ".join(f"{n:>11}" for n in names) + f" {'FOM/ROM':>8}")
        for j, k in enumerate(k_list):
            vals = [blocks[f"{c} ({rule})" + (" (s)" if c.startswith("ROM time") else "")][j]
                    for c in cols]
            print(f"{k:>5} {int(vals[0]):>11} " + " ".join(f"{v:>11.2e}" for v in vals[1:])
                  + f" {fom / vals[-1]:>8.0f}")
    print(f"FOM {fom:.3e} s per solve, {scalars.get('FOM outer iterations per solve')}"
          f" outer iterations")


def joint_table(blocks, scalars):
    header(scalars, f"Joint, {scalars.get('N_Locations')} assemblies x "
                    f"{scalars.get('N_Test')} test frequencies, "
                    f"{scalars.get('N_Train_Frequencies')} training frequencies")
    fom = float(scalars["FOM time per solve (s)"])
    k_list = blocks["K list"].astype(int)
    cols = ["ROM dim", "Mean Rel Error", "Max Rel Error",
            "Mean Rel Error, trained locations", "Mean Rel Error, untrained locations",
            "Mean Rel Error, training frequencies", "Mean Rel Error, other frequencies",
            "Max Rel Error at training points", "ROM time per query",
            "ROM offline time"]
    names = ["r", "mean", "max", "tr loc", "untr loc", "tr f", "other f",
             "max at tr", "ROM query s", "offline s"]
    for rule in rules_of(blocks):
        print(f"-- {rule}")
        print(f"{'K':>5} " + " ".join(f"{n:>11}" for n in names) + f" {'FOM/ROM':>8}")
        for j, k in enumerate(k_list):
            vals = [blocks[f"{c} ({rule})" + (" (s)" if c.startswith("ROM ") and c != "ROM dim" else "")][j]
                    for c in cols]
            print(f"{k:>5} {int(vals[0]):>11} " + " ".join(f"{v:>11.2e}" for v in vals[1:])
                  + f" {fom / vals[-2]:>8.1f}")
    print(f"FOM {fom:.3e} s per solve, {scalars.get('FOM outer iterations per solve')}"
          f" outer iterations, {scalars.get('FOM solves')} solves")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--frequency")
    parser.add_argument("--location")
    parser.add_argument("--joint")
    parser.add_argument("--outdir", default=None)
    parser.add_argument("--prefix", default="biblis_rom",
                        help="start of every figure name, e.g. c5g7_rom")
    args = parser.parse_args()
    given = [f for f in (args.frequency, args.location, args.joint) if f]
    if not given:
        raise SystemExit("Give at least one of --frequency, --location, --joint")
    outdir = args.outdir or os.path.dirname(os.path.abspath(given[0]))

    data = {}
    if args.frequency:
        data["frequency"] = read_section(args.frequency, "frequency")
        rules, k_freq = frequency_table(*data["frequency"])
    if args.location:
        data["location"] = read_section(args.location, "location")
        location_table(*data["location"])
    if args.joint:
        data["joint"] = read_section(args.joint, "joint")
        joint_table(*data["joint"])

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def save(fig, name):
        path = os.path.join(outdir, name)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)
        print(f"wrote {path}")

    if "frequency" in data:
        b, _ = data["frequency"]
        fig, ax = plt.subplots(figsize=(5.5, 4))
        for r in rules:
            line, = ax.semilogy(k_freq, b[f"Mean Rel Error ({r})"], "o-", label=f"{r}, mean")
            ax.semilogy(k_freq, b[f"Max Rel Error ({r})"], "o--", color=line.get_color(),
                        label=f"{r}, max")
        ax.set_xlabel("snapshot frequencies K")
        ax.set_ylabel("relative L2 error")
        ax.set_title("BIBLIS, frequency")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=7)
        save(fig, args.prefix + "_frequency_error_vs_K.png")

    if "location" in data:
        b, _ = data["location"]
        k = b["K list"]
        rules_l = rules_of(b)
        part = k < k.max()  # all assemblies trained is exact: off a log axis
        fig, ax = plt.subplots(figsize=(5.5, 4))
        for rule in rules_l:
            line, = ax.loglog(k[part], b[f"Mean Rel Error, untrained locations ({rule})"][part],
                              "o-", label=f"{rule}, mean untrained")
            ax.loglog(k[part], b[f"Max Rel Error, untrained locations ({rule})"][part], "o--",
                      color=line.get_color(), label=f"{rule}, max untrained")
            ax.loglog(k[part], b[f"Mean Rel Error of the best approximation in span(V) ({rule})"][part],
                      ":", color=line.get_color(), label=f"{rule}, best approximation")
        ax.set_xlabel("training assemblies K")
        ax.set_ylabel("relative L2 error")
        ax.set_title("BIBLIS, location")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=7)
        save(fig, args.prefix + "_location_error_vs_K.png")

        rows = b["Location rows"].astype(int)
        cols = b["Location cols"].astype(int)
        k_map = int(min(k, key=lambda x: abs(x - 64)))
        fig, axes = plt.subplots(1, len(rules_l), figsize=(4.8 * len(rules_l), 4.3),
                                 squeeze=False)
        logs = [np.log10(b[f"Rel Error per location ({r}, K={k_map})"]) for r in rules_l]
        vmin, vmax = min(l.min() for l in logs), max(l.max() for l in logs)
        for ax, rule, lg in zip(axes[0], rules_l, logs):
            grid = np.full((rows.max(), cols.max()), np.nan)
            grid[rows - 1, cols - 1] = lg
            im = ax.imshow(grid, origin="lower", cmap="viridis", vmin=vmin, vmax=vmax)
            tr = b[f"Training locations ({rule}, K={k_map})"].astype(int) - 1
            ax.plot(cols[tr] - 1, rows[tr] - 1, "w.", markersize=4)
            ax.set_title(f"{rule}, K = {k_map} (dots: trained)")
            ax.set_xticks([])
            ax.set_yticks([])
        fig.colorbar(im, ax=axes[0].tolist(), label="log10 relative L2 error")
        fig.savefig(os.path.join(outdir, args.prefix + "_location_map.png"), dpi=150)
        plt.close(fig)
        print(f"wrote {os.path.join(outdir, args.prefix + '_location_map.png')}")

    if "joint" in data:
        b, _ = data["joint"]
        f = b["Test frequencies (Hz)"]
        rules_j = rules_of(b)
        fig, axes = plt.subplots(1, len(rules_j), figsize=(5 * len(rules_j), 4), sharey=True,
                                 squeeze=False)
        for ax, rule in zip(axes[0], rules_j):
            for kk in b["K list"].astype(int):
                ax.loglog(f, b[f"Mean Rel Error vs f ({rule}, K={kk})"], label=f"K={kk}")
            for ft in b["Training frequencies (Hz)"]:
                ax.axvline(ft, color="0.8", lw=0.8, zorder=0)
            ax.set_xlabel("frequency (Hz)")
            ax.set_title(f"location and frequency, {rule} (grey: training f)", fontsize=9)
            ax.grid(True, which="both", alpha=0.3)
            ax.legend(fontsize=7)
        axes[0][0].set_ylabel("mean relative L2 error over the assemblies")
        save(fig, args.prefix + "_joint_error_vs_f.png")

    fig, ax = plt.subplots(figsize=(5.5, 4))
    for study, (b, _) in data.items():
        for key in [k for k in b if k.startswith("Singular values")][:1]:
            s = b[key]
            ax.semilogy(np.arange(1, len(s) + 1), s / s[0],
                        label=f"{study}, {key.split('(', 1)[1][:-1]}")
    ax.set_xlabel("index")
    ax.set_ylabel("singular value / largest")
    ax.set_title("BIBLIS noise snapshots")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7)
    save(fig, args.prefix + "_singular_values.png")


if __name__ == "__main__":
    main()
