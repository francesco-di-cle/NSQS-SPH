"""
plot_frames.py — Fig.-1-style panel figure (SPEC Sec. 14).

Kernel-interpolated z=0 mid-plane density rho(x, y, 0) = sum_j m_j W(|r-r_j|, h_j)
on a grid (each particle's OWN h, cubic spline kernel), logarithmic contours every
0.25 dex, BOLD contour at rho0, 5 thin contours below rho0 (factors of 1.78),
axes in km, per-panel time in ms, filled black disk of radius r_acc at the BH.

CLI:
  python analysis/plot_frames.py --run runs/B30 --times 0.05,0.2,0.4 [ms]
  python analysis/plot_frames.py --run runs/B30 --auto 6
"""

from __future__ import annotations

import argparse
import math
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reader  # noqa: E402

LOG178 = math.log10(1.78)  # ~0.2504 dex, the "factor 1.78" thin-contour step


# ---------------------------------------------------------------------------
def midplane_density(snap, xg, yg):
    """SPH spatial density on the z=0 plane over grid (xg, yg), code units.

    Per-particle bounded subgrid accumulation: vectorized numpy work inside a
    Python loop over contributing particles only. Handles 17k x 512^2 in ~1 s.
    """
    ny, nx = yg.size, xg.size
    rho = np.zeros((ny, nx))
    if snap.N == 0:
        return rho
    x, y, z, m, h = snap.x, snap.y, snap.z, snap.m, snap.h
    sel = np.abs(z) < 2.0 * h           # kernel reaches the z=0 plane
    if not np.any(sel):
        return rho
    x, y, z, m, h = (a[sel] for a in (x, y, z, m, h))
    # in-plane support radius of each particle
    rs = np.sqrt(np.maximum((2.0 * h) ** 2 - z * z, 0.0))
    i0 = np.searchsorted(xg, x - rs, side="left")
    i1 = np.searchsorted(xg, x + rs, side="right")
    j0 = np.searchsorted(yg, y - rs, side="left")
    j1 = np.searchsorted(yg, y + rs, side="right")
    pref = m / (math.pi * h**3)
    z2 = z * z
    for k in range(x.size):
        a, b, c, d = i0[k], i1[k], j0[k], j1[k]
        if a >= b or c >= d:
            continue
        du2 = (xg[a:b] - x[k]) ** 2
        dv2 = (yg[c:d] - y[k]) ** 2
        u = np.sqrt(du2[None, :] + dv2[:, None] + z2[k]) / h[k]
        # cubic spline f(u), support 2
        w = np.where(u <= 1.0, 1.0 - 1.5 * u * u + 0.75 * u * u * u,
                     np.where(u < 2.0, 0.25 * (2.0 - u) ** 3, 0.0))
        rho[c:d, a:b] += pref[k] * w
    return rho


def pick_snapshots(rundir, times_ms=None, auto=None):
    entries = reader.snapshot_times(rundir)
    if not entries:
        raise SystemExit(f"no snap_*.bin found in {rundir}")
    tcodes = np.array([t for _, t in entries])
    if times_ms is not None:
        idx = [int(np.argmin(np.abs(tcodes * reader.T0_MS - tm)))
               for tm in times_ms]
    else:
        n = max(1, int(auto or 6))
        idx = sorted(set(np.round(
            np.linspace(0, len(entries) - 1, min(n, len(entries)))
        ).astype(int)))
    return [entries[i] for i in idx]


def contour_levels(rho0, vmax):
    """(thin_below, bold, above) contour levels in log10 space."""
    l0 = math.log10(rho0)
    thin = [l0 - k * LOG178 for k in range(5, 0, -1)]     # 5 below rho0
    above = []
    if vmax > rho0:
        kmax = int(math.floor((math.log10(vmax) - l0) / 0.25))
        above = [l0 + 0.25 * k for k in range(1, kmax + 1)]
    return thin, l0, above


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True, help="run directory (runs/B30)")
    ap.add_argument("--times", default=None,
                    help="comma-separated panel times in ms")
    ap.add_argument("--auto", type=int, default=None,
                    help="pick N snapshots evenly incl. first/last")
    ap.add_argument("--grid", type=int, default=512, help="grid resolution")
    ap.add_argument("--rho0", type=float, default=None,
                    help="override rho0 (code units) for the bold contour")
    ap.add_argument("--out", default=None, help="output PNG path")
    ap.add_argument("--dpi", type=int, default=150)
    args = ap.parse_args(argv)

    rundir = args.run
    info = reader.read_run_info(rundir)
    name = reader.run_name(rundir, info)
    racc_mult = reader.run_racc_mult(rundir, info)
    rho0 = args.rho0 if args.rho0 is not None else reader.run_rho0(rundir, info)
    if rho0 is None:
        raise SystemExit("cannot infer rho0 for this run; pass --rho0 (code)")

    times_ms = ([float(s) for s in args.times.split(",")]
                if args.times else None)
    if times_ms is None and args.auto is None:
        args.auto = 6
    chosen = pick_snapshots(rundir, times_ms, args.auto)
    snaps = [reader.read_snapshot(p) for p, _ in chosen]

    # common extent (code units) over all panels: particles + BH disk
    lo = np.array([np.inf, np.inf])
    hi = np.array([-np.inf, -np.inf])
    for s in snaps:
        r_acc = racc_mult * s.r_g
        lo = np.minimum(lo, s.bh_pos[:2] - 1.5 * r_acc)
        hi = np.maximum(hi, s.bh_pos[:2] + 1.5 * r_acc)
        if s.N:
            lo = np.minimum(lo, [s.x.min(), s.y.min()])
            hi = np.maximum(hi, [s.x.max(), s.y.max()])
    span = float(np.max(hi - lo)) * 1.08
    cen = 0.5 * (hi + lo)
    xg = np.linspace(cen[0] - span / 2, cen[0] + span / 2, args.grid)
    yg = np.linspace(cen[1] - span / 2, cen[1] + span / 2, args.grid)
    ext_km = [xg[0] * reader.L0_KM, xg[-1] * reader.L0_KM,
              yg[0] * reader.L0_KM, yg[-1] * reader.L0_KM]

    n = len(snaps)
    ncols = min(3, n)
    nrows = (n + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(4.2 * ncols, 4.2 * nrows),
                             squeeze=False, sharex=True, sharey=True)
    fig.suptitle(f"{name} — mid-plane density (z = 0), contours every 0.25 dex;"
                 f" bold = rho0", fontsize=11)

    xkm = xg * reader.L0_KM
    ykm = yg * reader.L0_KM
    for k, snap in enumerate(snaps):
        ax = axes[k // ncols][k % ncols]
        rho = midplane_density(snap, xg, yg)
        vmax = float(rho.max()) if rho.size else 0.0
        with np.errstate(divide="ignore"):
            lg = np.log10(np.maximum(rho, 1e-300))
        thin, bold, above = contour_levels(rho0, max(vmax, rho0 * 1.001))
        vmin_lg = lg.max() if vmax > 0 else -np.inf

        def draw(levels, lw):
            lv = [l for l in levels
                  if vmax > 0 and 10.0 ** l <= vmax and l < vmin_lg]
            if lv:
                ax.contour(xkm, ykm, lg, levels=sorted(lv), colors="black",
                           linewidths=lw, linestyles="solid")

        draw(thin, 0.4)
        draw([bold], 1.8)
        draw(above, 0.8)

        r_acc_km = racc_mult * snap.r_g * reader.L0_KM
        ax.add_patch(plt.Circle(
            (snap.bh_pos[0] * reader.L0_KM, snap.bh_pos[1] * reader.L0_KM),
            r_acc_km, facecolor="black", edgecolor="none", zorder=5))
        ax.set_xlim(ext_km[0], ext_km[1])
        ax.set_ylim(ext_km[2], ext_km[3])
        ax.set_aspect("equal")
        ax.text(0.03, 0.97, f"t = {snap.t_ms:.3f} ms",
                transform=ax.transAxes, ha="left", va="top", fontsize=10)
        ax.tick_params(direction="in", top=True, right=True)
        if k // ncols == nrows - 1:
            ax.set_xlabel("x [km]")
        if k % ncols == 0:
            ax.set_ylabel("y [km]")
    for k in range(n, nrows * ncols):
        axes[k // ncols][k % ncols].set_axis_off()

    out = args.out or os.path.join(rundir, "frames.png")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out, dpi=max(args.dpi, 150))
    plt.close(fig)
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
