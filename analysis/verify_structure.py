"""
verify_structure.py — validate a relaxed SPH star against the ODE model
(SPEC Sec. 10.4 / Sec. 14). Emits JSON to stdout and saves a comparison plot.

Given a star file (snapshot v2 format) and build/star_params.json:
- SPH-binned rho(r) (the snapshot's own SPH densities, mass-weighted radial
  bins about the center of mass) vs the ODE profile;
- rho_c error (quadratic-in-r^2 fit of the inner profile, intercept at r=0);
- R error (outermost crossing of the binned profile with rho0, since the
  surface is a sharp rho -> rho0 boundary).

Per SPEC Sec. 3: validate against R_km_computed (9.407/12.543/15.679 km),
NOT the nominal Table-1 radii.

CLI: python analysis/verify_structure.py --star build/star_B.bin
     [--params build/star_params.json] [--preset A|B|C] [--out plot.png]
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reader  # noqa: E402

HUE = "#4269d0"


def binned_profile(r, rho, m, nbins=48):
    """Mass-weighted mean SPH rho in radial bins; returns (r_mid, rho_mean)."""
    edges = np.linspace(0.0, r.max() * 1.0001, nbins + 1)
    idx = np.digitize(r, edges) - 1
    wsum = np.bincount(idx, weights=m, minlength=nbins)[:nbins]
    rsum = np.bincount(idx, weights=m * rho, minlength=nbins)[:nbins]
    ok = wsum > 0
    mid = 0.5 * (edges[:-1] + edges[1:])
    return mid[ok], rsum[ok] / wsum[ok]


def estimate_rho_c(r, rho, m, r_scale):
    """Intercept of a mass-weighted quadratic fit rho(r) = a + b r^2 over the
    inner 0.4 r_scale (low-noise central density estimate)."""
    sel = r < 0.4 * r_scale
    if np.count_nonzero(sel) < 8:
        sel = r < np.percentile(r, 20.0)
    A = np.stack([np.ones(np.count_nonzero(sel)), r[sel] ** 2], axis=1)
    w = np.sqrt(m[sel])
    coef, *_ = np.linalg.lstsq(A * w[:, None], rho[sel] * w, rcond=None)
    return float(coef[0])


def estimate_radius(r_mid, rho_mean, rho0, r_max):
    """Radius where the binned profile reaches rho0.

    If bins below rho0 exist beyond the last bin above it (disturbed star),
    interpolate the outermost downward crossing. For a clean sharp-surface
    star every populated bin sits at/above rho0, so extrapolate the outer
    profile trend down to rho0 (clipped to [last bin, r_max])."""
    above = rho_mean >= rho0
    if not np.any(above):
        return float(r_max)
    i = int(np.max(np.nonzero(above)[0]))
    if i + 1 < r_mid.size:                      # crossing exists in the data
        r1, r2 = r_mid[i], r_mid[i + 1]
        d1, d2 = rho_mean[i] - rho0, rho_mean[i + 1] - rho0
        if d1 != d2:
            return float(r1 + (r2 - r1) * d1 / (d1 - d2))
        return float(r1)
    if i >= 1:                                  # extrapolate last two bins
        r1, r2 = r_mid[i - 1], r_mid[i]
        d1, d2 = rho_mean[i - 1] - rho0, rho_mean[i] - rho0
        if d1 > d2 >= 0.0:
            r_est = r2 + (r2 - r1) * d2 / (d1 - d2)
            return float(np.clip(r_est, r2, r_max))
    return float(r_max)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--star", required=True, help="star file (snapshot v2)")
    ap.add_argument("--params", default=None,
                    help="build/star_params.json (default: <repo>/build/)")
    ap.add_argument("--preset", default=None, choices=["A", "B", "C"],
                    help="star preset; inferred from total mass if omitted")
    ap.add_argument("--out", default=None, help="plot PNG path")
    ap.add_argument("--dpi", type=int, default=150)
    args = ap.parse_args(argv)

    params_path = args.params or os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "build", "star_params.json")
    with open(params_path, "r") as f:
        params = json.load(f)

    snap = reader.read_snapshot(args.star)
    if snap.N == 0:
        raise SystemExit("star file has no particles")
    m_tot = float(snap.m.sum())

    preset = args.preset
    if preset is None:
        preset = min(params["stars"],
                     key=lambda k: abs(params["stars"][k]["M_msun"] - m_tot))
    star = params["stars"][preset]
    rho0 = float(star["rho0_code"])
    rho_c_ode = float(star["rho_c_code"])
    r_ode = float(star["R_code_computed"])
    xi = np.array(star["profile"]["xi"])
    th = np.array(star["profile"]["rho_over_rho0"])

    # particle radii about the (mass-weighted) center of mass
    com = np.array([np.average(snap.x, weights=snap.m),
                    np.average(snap.y, weights=snap.m),
                    np.average(snap.z, weights=snap.m)])
    r = np.sqrt((snap.x - com[0]) ** 2 + (snap.y - com[1]) ** 2
                + (snap.z - com[2]) ** 2)

    r_mid, rho_mean = binned_profile(r, snap.rho, snap.m)
    rho_c_sph = estimate_rho_c(r, snap.rho, snap.m, r_ode)
    r_sph = estimate_radius(r_mid, rho_mean, rho0, r.max())

    # interior profile deviation (r < 0.9 R, away from surface-bin noise)
    ode_at = np.interp(r_mid / r_ode, xi, th) * rho0
    inner = r_mid < 0.9 * r_ode
    max_dev = (float(np.max(np.abs(rho_mean[inner] - ode_at[inner])
                            / ode_at[inner])) if np.any(inner) else None)

    rho_c_err = 100.0 * (rho_c_sph - rho_c_ode) / rho_c_ode
    r_err = 100.0 * (r_sph - r_ode) / r_ode

    # ---- plot ---------------------------------------------------------------
    out = args.out or (os.path.splitext(args.star)[0] + "_structure.png")
    fig, ax = plt.subplots(figsize=(7.5, 5.2))
    ax.plot(xi * r_ode * reader.L0_KM, th * rho0, color="0.15", lw=1.6,
            label="ODE model (SPEC Sec. 3)")
    ax.plot(r_mid * reader.L0_KM, rho_mean, "o", ms=4.5, mfc=HUE,
            mec="white", mew=0.6, label="SPH binned (particle rho)")
    ax.axhline(rho0, color="0.6", lw=0.9, ls="--")
    ax.text(0.02 * r_ode * reader.L0_KM, rho0 * 1.03,
            r"$\rho_0$", fontsize=10, color="0.4")
    ax.axvline(r_ode * reader.L0_KM, color="0.6", lw=0.9, ls=":")
    ax.set_xlabel("r  [km]")
    ax.set_ylabel(r"$\rho$  [code units]")
    ax.set_title(f"star {preset}: SPH vs ODE profile  "
                 f"(rho_c err {rho_c_err:+.2f}%, R err {r_err:+.2f}%)",
                 fontsize=11)
    ax.legend(frameon=False, fontsize=9)
    ax.grid(True, color="0.92", lw=0.6)
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(out, dpi=max(args.dpi, 150))
    plt.close(fig)

    result = {
        "star_file": os.path.abspath(args.star),
        "preset": preset,
        "N": int(snap.N),
        "M_total_msun": m_tot,
        "M_target_msun": star["M_msun"],
        "rho0_code": rho0,
        "rho_c_sph": rho_c_sph,
        "rho_c_ode": rho_c_ode,
        "rho_c_err_pct": rho_c_err,
        "R_sph_code": r_sph,
        "R_sph_km": r_sph * reader.L0_KM,
        "R_ode_code": r_ode,
        "R_ode_km": r_ode * reader.L0_KM,
        "R_err_pct": r_err,
        "max_interior_profile_dev_frac": max_dev,
        "plot": os.path.abspath(out),
    }
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
