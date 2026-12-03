"""
plot_accretion.py — M_BH(t), M_fluid(t), N_alive(t), separation(t) (SPEC Sec. 14).

All panels vs t in ms, from diag.csv. Marks t_rad and the last accretion.

CLI: python analysis/plot_accretion.py --run runs/B30 [--out acc.png]
"""

from __future__ import annotations

import argparse
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reader  # noqa: E402

HUE = "#4269d0"  # single measure per panel -> one sequential/primary hue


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
    panels = [
        ("M_BH", diag.col("M_BH", "mbh"), r"$M_{\rm BH}$  [$M_\odot$]"),
        ("M_fluid", diag.col("M_fluid", "mfluid"),
         r"$M_{\rm fluid}$  [$M_\odot$]"),
        ("N_alive", diag.col("N_alive", "nalive"), r"$N_{\rm alive}$"),
        ("sep", diag.col("sep", "separation"), "separation  [km]"),
    ]
    t_rad = reader.run_trad(rundir, info)
    t_last = float(acc.col("t").max()) if acc.nrows else None

    fig, axes = plt.subplots(2, 2, figsize=(9.5, 6.5), sharex=True)
    for ax, (key, ycol, lab) in zip(axes.ravel(), panels):
        y = ycol * reader.L0_KM if key == "sep" else ycol
        ax.plot(t_ms, y, color=HUE, lw=1.5)
        if t_rad is not None:
            ax.axvline(t_rad * reader.T0_MS, color="0.45", lw=1.0, ls="--",
                       label=r"$t_{\rm rad}$")
        if t_last is not None:
            ax.axvline(t_last * reader.T0_MS, color="0.15", lw=1.0, ls=":",
                       label="last accretion")
        ax.set_ylabel(lab)
        ax.grid(True, color="0.92", lw=0.6)
        ax.set_axisbelow(True)
    for ax in axes[1]:
        ax.set_xlabel("t  [ms]")
    axes[0][0].legend(loc="best", fontsize=9, frameon=False)
    fig.suptitle(f"{name} — accretion history", fontsize=11)

    out = args.out or os.path.join(rundir, "accretion.png")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out, dpi=max(args.dpi, 150))
    plt.close(fig)
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
