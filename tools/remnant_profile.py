#!/usr/bin/env python3
"""Azimuthally averaged density profile of a merger remnant, and R_peak.

WHY THIS EXISTS.  Problem A in docs/OPEN_MERGER_PROBLEMS.md is carried by four
numbers -- the ring radius R_peak, the central-to-peak density ratio, the bar
axis contrast, and the particle count in the innermost bin -- and until
2026-08-07 NONE of them had an instrument in the repository.  They existed only
as prose in .md files, which violates the project's own rule (HANDOFF Sec. 6:
"Numbers in prose must trace to one of these [tests/report_*.json]").  Worse,
two different values of R_peak for the same run (6.68 km and 6.79 km) were in
circulation with nothing saying which superseded which.

This script settles that by MEASURING, and by reporting the binning next to the
answer -- because the last retraction on this problem happened when a 2-code-unit
bin quantised the ring radius to "7.4 km identical in three runs".

WHAT IT DOES.  Reads the final snapshot of a run directory, builds an
azimuthally averaged equatorial density profile in bins of fixed width, and
locates the maximum two ways:

  * argmax over bins        -- the raw, bin-quantised answer
  * parabolic refinement    -- a 3-point fit through the peak bin and its two
                              neighbours, which recovers sub-bin position

Both are reported.  If they disagree by more than one bin width the profile is
too noisy to locate a peak and the script says so rather than picking one.

The particle count of every bin is reported alongside the density, so nobody
again defends a 0.59 km profile by quoting the population of a 3.38 km bin.

USAGE
    python tools/remnant_profile.py runs/MYRUN --report report_remnant_profile.json
    python tools/remnant_profile.py runs/MYRUN --bin-km 0.59 --slab 1.0

Bin width defaults to 0.59 km (the binning Problem A's corrected table uses).
"""

import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis"))
import reader  # noqa: E402

KM_PER_CODE = 1.4766


def profile(snap, bin_km, slab_code, rmax_km):
    """Azimuthally averaged rho(R) in the equatorial slab |z| < slab_code."""
    r_cyl = np.sqrt(snap.x ** 2 + snap.y ** 2) * KM_PER_CODE
    in_slab = np.abs(snap.z) < slab_code
    rho = snap.rho

    nbin = int(np.ceil(rmax_km / bin_km))
    edges = np.arange(nbin + 1) * bin_km
    centres = 0.5 * (edges[:-1] + edges[1:])

    idx = np.digitize(r_cyl[in_slab], edges) - 1
    rr = rho[in_slab]

    dens = np.full(nbin, np.nan)
    count = np.zeros(nbin, dtype=int)
    for b in range(nbin):
        sel = idx == b
        count[b] = int(sel.sum())
        if count[b] > 0:
            dens[b] = float(rr[sel].mean())
    return centres, dens, count


def parabolic_peak(centres, dens):
    """Sub-bin peak position from a 3-point parabola. Returns (R, ok, reason)."""
    good = np.isfinite(dens)
    if good.sum() < 3:
        return float("nan"), False, "fewer than 3 populated bins"
    i = int(np.nanargmax(dens))
    if i == 0 or i == len(dens) - 1 or not (good[i - 1] and good[i + 1]):
        return float(centres[i]), False, "peak is at an edge bin; no refinement possible"
    y0, y1, y2 = dens[i - 1], dens[i], dens[i + 1]
    denom = y0 - 2.0 * y1 + y2
    if denom == 0.0:
        return float(centres[i]), False, "degenerate parabola"
    # offset in units of the bin width, in (-0.5, +0.5) for a real interior max
    delta = 0.5 * (y0 - y2) / denom
    if abs(delta) > 1.0:
        return float(centres[i]), False, "refinement moved more than one bin; profile too noisy"
    dr = centres[1] - centres[0]
    return float(centres[i] + delta * dr), True, ""


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rundir")
    ap.add_argument("--bin-km", type=float, default=0.59,
                    help="radial bin width in km (default 0.59). QUOTE THIS beside any radius.")
    ap.add_argument("--slab", type=float, default=1.0,
                    help="equatorial slab half-thickness |z| in CODE units (default 1.0)")
    ap.add_argument("--rmax-km", type=float, default=25.0, help="outer radius of the profile")
    ap.add_argument("--snapshot", default=None, help="explicit snapshot path (default: last)")
    ap.add_argument("--report", default=None, help="write a JSON receipt here")
    args = ap.parse_args()

    path = args.snapshot or reader.find_snapshots(args.rundir)[-1]
    snap = reader.read_snapshot(path)

    centres, dens, count = profile(snap, args.bin_km, args.slab, args.rmax_km)
    r_para, refined, why = parabolic_peak(centres, dens)

    good = np.isfinite(dens)
    i_arg = int(np.nanargmax(dens))
    rho_peak = float(dens[i_arg])
    rho_centre = float(dens[good][0])
    r_centre = float(centres[good][0])

    dr = centres[1] - centres[0]
    consistent = refined and abs(r_para - centres[i_arg]) <= dr

    out = {
        "run": os.path.basename(os.path.abspath(args.rundir)),
        "snapshot": os.path.basename(path),
        "t_code": float(snap.t),
        "t_ms": float(snap.t) * reader.T0_MS,
        "N_particles": int(snap.N),
        "binning": {
            "bin_width_km": args.bin_km,
            "slab_half_thickness_code": args.slab,
            "rmax_km": args.rmax_km,
            "note": "QUOTE bin_width_km beside any radius from this file. A 2-code-unit "
                    "bin previously quantised this radius to a spurious 7.4 km in three runs.",
        },
        "R_peak_km_argmax": float(centres[i_arg]),
        "R_peak_km_parabolic": r_para,
        "R_peak_refinement_ok": bool(refined),
        "R_peak_refinement_note": why,
        "R_peak_methods_agree_within_one_bin": bool(consistent),
        "rho_peak_code": rho_peak,
        "rho_centre_code": rho_centre,
        "r_centre_bin_km": r_centre,
        "rho_centre_over_rho_peak": (rho_centre / rho_peak) if rho_peak else float("nan"),
        "N_in_innermost_populated_bin": int(count[good][0]),
        "N_inside_R_peak": int(count[: i_arg + 1].sum()),
        "profile": [
            {"R_km": float(c), "rho_code": (float(d) if np.isfinite(d) else None), "N": int(n)}
            for c, d, n in zip(centres, dens, count)
        ],
        "reading": "rho_centre_over_rho_peak < 1 means an OFF-CENTRE density maximum. Check "
                   "N_in_innermost_populated_bin before quoting rho_centre to three figures: "
                   "if it is a handful of particles the ratio is an average over that handful, "
                   "not a measurement of the central density.",
    }

    print("run                 : %s  (%s, t = %.3f ms)" % (out["run"], out["snapshot"], out["t_ms"]))
    print("binning             : %.2f km bins, |z| < %.2f code" % (args.bin_km, args.slab))
    print("R_peak (argmax)     : %.2f km" % out["R_peak_km_argmax"])
    if refined:
        print("R_peak (parabolic)  : %.2f km" % r_para)
    else:
        print("R_peak (parabolic)  : NOT REFINED -- %s" % why)
    print("rho_centre/rho_peak : %.3f   (innermost populated bin holds %d particles)"
          % (out["rho_centre_over_rho_peak"], out["N_in_innermost_populated_bin"]))
    if out["N_in_innermost_populated_bin"] < 20:
        print("  WARNING: that ratio is an average over %d particles. Do not quote it to three figures."
              % out["N_in_innermost_populated_bin"])

    if args.report:
        with open(args.report, "w") as fh:
            json.dump(out, fh, indent=2)
        print("wrote %s" % args.report)


if __name__ == "__main__":
    main()
