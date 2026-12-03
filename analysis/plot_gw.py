"""
plot_gw.py — gravitational waveform h_+ D vs t (SPEC Sec. 14).

Plots A_plus = h_+ D (code units; right-hand axis gives the SAME quantity in km,
exact unit relabel x 1.4766250) and A_cross vs t in ms, from diag.csv.
Marks t_rad (radiation-reaction shutoff) and the time of the last accretion.

CLI: python analysis/plot_gw.py --run runs/B30 [--out gw.png] [--dpi 150]
"""

from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reader  # noqa: E402

C_PLUS = "#4269d0"   # categorical hue 1 (identity fixed: A_plus)
C_CROSS = "#efb118"  # categorical hue 2 (identity fixed: A_cross)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--dpi", type=int, default=150)
    args = ap.parse_args(argv)

    rundir = args.run
    info = reader.read_run_info(rundir)
    name = reader.run_name(rundir, info)
    diag = reader.read_diag(rundir)
    acc = reader.read_accretion(rundir)

    t_ms = reader.t_code_to_ms(diag.col("t"))
    a_plus = diag.col("A_plus", "aplus")
    a_cross = diag.col("A_cross", "across")

    t_rad = reader.run_trad(rundir, info)
    t_last_acc = float(acc.col("t").max()) if acc.nrows else None

    fig, axes = plt.subplots(2, 1, figsize=(8.5, 6.2), sharex=True)
    for ax, sig, lab, col in ((axes[0], a_plus, r"$h_+ D$", C_PLUS),
                              (axes[1], a_cross, r"$h_\times D$", C_CROSS)):
        ax.plot(t_ms, sig, color=col, lw=1.4, label=lab + " (code units)")
        ax.axhline(0.0, color="0.85", lw=0.8, zorder=0)
        if t_rad is not None:
            ax.axvline(t_rad * reader.T0_MS, color="0.45", lw=1.0, ls="--",
                       label=r"$t_{\rm rad}$")
        if t_last_acc is not None:
            ax.axvline(t_last_acc * reader.T0_MS, color="0.15", lw=1.0,
                       ls=":", label="last accretion")
        ax.set_ylabel(lab + "  [code units]")
        sec = ax.secondary_yaxis(
            "right", functions=(lambda v: v * reader.L0_KM,
                                lambda v: v / reader.L0_KM))
        sec.set_ylabel(lab + "  [km]")
        ax.legend(loc="upper left", fontsize=9, frameon=False)
        ax.grid(True, color="0.92", lw=0.6)
        ax.set_axisbelow(True)
    axes[1].set_xlabel("t  [ms]")
    axes[0].set_title(f"{name} — quadrupole waveform (observer on +z at "
                      f"distance D)", fontsize=11)

    out = args.out or os.path.join(rundir, "gw.png")
    fig.tight_layout()
    fig.savefig(out, dpi=max(args.dpi, 150))
    plt.close(fig)
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
