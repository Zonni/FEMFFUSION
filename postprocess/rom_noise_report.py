#!/usr/bin/env python3
"""Figures and LaTeX tables of the C5G7 NN1.1 noise ROM report from the `.out` files.

Every `ROM_Noise = true` run appends a `----- ROM NOISE OVER FREQUENCY -----`
section to its `.out` (see postprocess/rom_noise_frequency.py for its layout).
This script reads one such file per case, and writes into the report folder:

    figures/error_vs_K.png        mean and max error against K, one panel per case
    figures/error_vs_f.png        max error across the band at K_show, one panel per case
    figures/singular_values.png   normalised singular values at the largest K
    figures/snapshot_freqs.png    the snapshot frequencies each rule chose at the largest K
    tables.tex                    \\newcommand macros and one error table per case

Usage:
    rom_noise_report.py --outdir doc/reports/rb_noise_c5g7 \\
        --case ref0diff "Diffusion, FE1" morereactors/2D_C5G7_noise/NN1.1/c5g7_ref0_FE1_DIFF_ROM.out \\
        --case ref1diff "Diffusion, FE2" morereactors/2D_C5G7_noise/NN1.1/c5g7_ref1_FE2_DIFF_ROM.out \\
        --case ref1sp3  "SP3, FE2"       morereactors/2D_C5G7_noise/NN1.1/c5g7_ref1_FE2_DSP3_ROM.out

A case whose rules are split over several runs takes them comma-separated:

        --case ref1diff "Diffusion, FE2" <chebyshev+greedy .out>,<log .out>
"""
import argparse
import os
import re

import numpy as np

RULE_STYLE = {"log": ("tab:blue", "o"), "chebyshev": ("tab:orange", "s"),
              "greedy": ("tab:green", "^")}


RULE_ORDER = ["log", "chebyshev", "greedy"]


def read_case(filenames):
    """Read one case, whose rules may be spread over several .out files.

    A run writes only the rules it was asked for, so a rule added later lives in
    its own .out. The files must agree on the K list and the test frequencies;
    the scalars (timings, tolerances) come from the first.
    """
    merged, scalars = {}, {}
    for i, filename in enumerate(filenames.split(",")):
        blocks, sc = read_out(filename)
        if i == 0:
            scalars = sc
        else:
            for key in ("K list", "Test frequencies (Hz)"):
                if not np.array_equal(blocks[key], merged[key]):
                    raise SystemExit(f"{filename}: {key} differs from the first file")
        merged.update(blocks)
    rules = [m.group(1) for k in merged
             for m in [re.fullmatch(r"ROM dim \((\w+)\)", k)] if m]
    rules.sort(key=lambda r: RULE_ORDER.index(r) if r in RULE_ORDER else len(RULE_ORDER))
    return {"blocks": merged, "scalars": scalars, "rules": rules,
            "K": merged["K list"].astype(int), "freqs": merged["Test frequencies (Hz)"]}


def read_out(filename):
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


def find(blocks, prefix):
    return next((k for k in blocks if k.startswith(prefix)), None)


def sci(x, digits=2):
    """siunitx number for a table cell."""
    return f"\\num{{{x:.{digits}e}}}"


def macro_name(tag, what):
    # LaTeX command names take letters only
    tag = re.sub(r"[^A-Za-z]", "", tag.replace("0", "zero").replace("1", "one")
                 .replace("2", "two").replace("3", "three"))
    return "\\" + tag + what


def write_tables(cases, path):
    out = []
    for tag, label, c in cases:
        b, s = c["blocks"], c["scalars"]
        fom_f = float(s["FOM time per frequency, all source directions (s)"])
        fom_solve = float(s["FOM time per solve (s)"])
        out.append(f"% ---- {label} ({tag})")
        out.append(f"\\newcommand{{{macro_name(tag, 'dofs')}}}{{\\num{{{int(s['DoFs'])}}}}}")
        out.append(f"\\newcommand{{{macro_name(tag, 'ntest')}}}{{{int(s['N_Test'])}}}")
        out.append(f"\\newcommand{{{macro_name(tag, 'tol')}}}{{\\num{{{float(s['KSP_Noise_Tolerance'].split()[0]):.0e}}}}}")
        out.append(f"\\newcommand{{{macro_name(tag, 'fomsolve')}}}{{\\SI{{{fom_solve:.3g}}}{{\\second}}}}")
        out.append(f"\\newcommand{{{macro_name(tag, 'fomits')}}}{{{float(s['FOM outer iterations per solve']):.0f}}}")
        out.append(f"\\newcommand{{{macro_name(tag, 'fomfreq')}}}{{\\SI{{{fom_f:.3g}}}{{\\second}}}}")
        out.append(f"\\newcommand{{{macro_name(tag, 'fomsolves')}}}{{{int(s['FOM solves'])}}}")
        out.append(f"\\newcommand{{{macro_name(tag, 'walltime')}}}{{\\SI{{{float(s['ROM Noise Wall Time (s)']) / 3600:.1f}}}{{\\hour}}}}")
        out.append(f"\\newcommand{{{macro_name(tag, 'affine')}}}{{\\num{{{float(s['Affine check (rel. Frobenius)']):.1e}}}}}")
        rom_times = [b[f"ROM online time per frequency ({r}) (s)"][-1] for r in c["rules"]]
        rom_t = max(rom_times)
        out.append(f"\\newcommand{{{macro_name(tag, 'romfreq')}}}{{\\SI{{{rom_t:.1e}}}{{\\second}}}}")
        out.append(f"\\newcommand{{{macro_name(tag, 'speedup')}}}{{\\num{{{fom_f / rom_t:.1e}}}}}")
        snap = max(b[f"Max Rel Error at snapshot frequencies ({r})"].max() for r in c["rules"])
        out.append(f"\\newcommand{{{macro_name(tag, 'snaperr')}}}{{\\num{{{snap:.1e}}}}}")

        # Error table
        rules = c["rules"]
        cols = " ".join(["cc"] * len(rules))
        out.append(f"\\newcommand{{{macro_name(tag, 'table')}}}{{%")
        out.append(f"\\begin{{tabular}}{{@{{}}c {cols} c@{{}}}}")
        out.append("\\toprule")
        head = " & ".join(f"\\multicolumn{{2}}{{c}}{{{r}}}" for r in rules)
        out.append(f" & {head} & \\\\")
        out.append("".join(f"\\cmidrule(lr){{{2 + 2 * i}-{3 + 2 * i}}}" for i in range(len(rules))))
        out.append("$K$ & " + " & ".join(["mean & max"] * len(rules)) + " & $r$\\\\")
        out.append("\\midrule")
        for j, k in enumerate(c["K"]):
            cells = []
            dims = []
            for r in rules:
                cells.append(sci(b[f"Mean Rel Error ({r})"][j]))
                cells.append(sci(b[f"Max Rel Error ({r})"][j]))
                dims.append(int(b[f"ROM dim ({r})"][j]))
            dim = str(dims[0]) if min(dims) == max(dims) else f"{min(dims)}--{max(dims)}"
            out.append(f"{k} & " + " & ".join(cells) + f" & {dim}\\\\")
        out.append("\\bottomrule")
        out.append("\\end{tabular}}")
        out.append("")
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def figures(cases, figdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n = len(cases)

    fig, axes = plt.subplots(1, n, figsize=(4.2 * n, 3.6), sharey=True, squeeze=False)
    for ax, (tag, label, c) in zip(axes[0], cases):
        for r in c["rules"]:
            col, mk = RULE_STYLE.get(r, ("k", "x"))
            ax.semilogy(c["K"], c["blocks"][f"Mean Rel Error ({r})"], mk + "-", color=col,
                        label=f"{r} mean")
            ax.semilogy(c["K"], c["blocks"][f"Max Rel Error ({r})"], mk + "--", color=col,
                        mfc="none", label=f"{r} max")
        tol = float(c["scalars"]["KSP_Noise_Tolerance"].split()[0])
        ax.axhline(tol, color="grey", lw=0.8, ls=":")
        ax.set_title(label)
        ax.set_xlabel("snapshot frequencies $K$")
        ax.grid(True, which="both", alpha=0.3)
    axes[0][0].set_ylabel("relative $L_2$ error")
    axes[0][-1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "error_vs_K.png"), dpi=170)

    fig, axes = plt.subplots(1, n, figsize=(4.2 * n, 3.6), sharey=True, squeeze=False)
    for ax, (tag, label, c) in zip(axes[0], cases):
        for r in c["rules"]:
            key = find(c["blocks"], f"Max Rel Error vs f ({r},")
            if key is None:
                continue
            col, _ = RULE_STYLE.get(r, ("k", "x"))
            kshow = re.search(r"K=(\d+)", key).group(1)
            ax.loglog(c["freqs"], c["blocks"][key], ".-", color=col, label=r)
        ax.set_title(f"{label}, $K={kshow}$")
        ax.set_xlabel("frequency [Hz]")
        ax.grid(True, which="both", alpha=0.3)
    axes[0][0].set_ylabel("max relative $L_2$ error over groups")
    axes[0][-1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "error_vs_f.png"), dpi=170)

    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    styles = ["-", "--", ":"]
    for i, (tag, label, c) in enumerate(cases):
        key = find(c["blocks"], "Singular values (chebyshev,") or find(c["blocks"], "Singular values (")
        sv = c["blocks"][key][::2]  # one of each i*u pair
        ax.semilogy(np.arange(1, len(sv) + 1), sv / sv[0], styles[i % 3], label=label)
    ax.set_xlabel("mode (one per complex direction)")
    ax.set_ylabel(r"$\sigma_j/\sigma_1$")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "singular_values.png"), dpi=170)

    fig, axes = plt.subplots(1, n, figsize=(4.2 * n, 2.6), sharey=True, squeeze=False)
    for ax, (tag, label, c) in zip(axes[0], cases):
        for i, r in enumerate(c["rules"]):
            key = find(c["blocks"], f"Snapshot frequencies ({r},")
            col, mk = RULE_STYLE.get(r, ("k", "x"))
            f = c["blocks"][key]
            ax.semilogx(f, np.full_like(f, i), mk, color=col)
        ax.set_yticks(range(len(c["rules"])))
        ax.set_yticklabels(c["rules"])
        ax.set_ylim(-0.5, len(c["rules"]) - 0.5)
        ax.set_title(label)
        ax.set_xlabel("frequency [Hz]")
        ax.grid(True, which="both", axis="x", alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "snapshot_freqs.png"), dpi=170)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--case", nargs=3, action="append", metavar=("TAG", "LABEL", "OUT"),
                        required=True,
                        help="OUT may be a comma-separated list of .out files, one per "
                             "group of sampling rules")
    args = parser.parse_args()

    cases = [(tag, label, read_case(out)) for tag, label, out in args.case]
    figdir = os.path.join(args.outdir, "figures")
    os.makedirs(figdir, exist_ok=True)
    write_tables(cases, os.path.join(args.outdir, "tables.tex"))
    figures(cases, figdir)
    print("wrote", os.path.join(args.outdir, "tables.tex"), "and figures in", figdir)


if __name__ == "__main__":
    main()
