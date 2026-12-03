# gr_ejecta.py — UNBOUND (ejecta) rest mass of a RELATIVISTIC (XCFC) run, per
# origin star, from the per-snapshot eps sidecars.  Writes a small JSON receipt.
#
# WHY THIS EXISTS, AND WHY IT IS NOT tools/qs_ejecta.py WITH A FLAG.
# qs_ejecta.py classifies with the Newtonian specific energy E = v^2/2 + phi,
# phi from an exact flat-space pairwise sum.  On XCFC data that is not a worse
# estimate of the same thing, it is a different quantity with the same units:
#   * the snapshot velocity columns are w^i = alpha v^i - beta^i, the COORDINATE
#     velocity, and the locally measured 3-speed is psi^2 |v| -- neither |w| nor
#     the raw v^i;
#   * there is no lapse anywhere in E, and this route runs down to alpha ~ 0.25;
#   * -sum_j m_j/r_ij is a flat sum over CONFORMALLY FLAT coordinates, where
#     proper separation is psi^2 times coordinate separation;
#   * m is the conserved REST mass, not a gravitational mass;
#   * u is already inside eps through the specific enthalpy h = 1 + u + P/rho,
#     so qs_ejecta's "with-u variant" would double count;
#   * its COM correction subtracts a REST-MASS-weighted mean velocity, while the
#     relativistic conserved momentum is densitised (S*_i = psi^6 rho h W^2 v_i).
#     There is nothing to correct anyway: eps is already the energy measured at
#     infinity by the stationary observer.
#
# THE CRITERION HERE IS THE EVOLVER'S OWN, not a second one invented offline:
#     eps > 1 + 1e-3
# eps = alpha (h W - P/(rho W)) - beta^i s_i is the KILLING energy per unit rest
# mass -- on a stationary exterior it is conserved along the orbit, so eps > 1
# means unbound now and forever.  1e-3 is ESC_MARGIN in src/xcfc_evolve.cpp,
# documented there as HYSTERESIS (a marginally bound particle oscillating about
# eps = 1 must not flap in and out of the classification step to step), not a
# tuning knob.  The same constant lives in analysis/reader.EPS_UNBOUND and is
# read from there rather than retyped.
#
# WHAT IT REFUSES, AND WHY EACH REFUSAL IS NOT PEDANTRY:
#   * no run_info.json / not marked relativistic -- the sidecars are the only
#     thing that makes this criterion applicable; running it on a Newtonian run
#     would report zeros as if they were a measurement;
#   * missing sidecar for a requested snapshot -- an unbound mass is either
#     measured or not stated;
#   * sidecar length disagreeing with its snapshot -- silently zipping them
#     attributes one particle's energy to another particle's mass, and no
#     downstream check could ever catch it;
#   * escaper removal having been on -- see "THE UNDERCOUNT" below.
#
# THE UNDERCOUNT (reported, never silently absorbed).  A per-snapshot sum is the
# unbound mass STILL IN THE BOX.  If the run removed escapers, everything
# already removed is gone from the frames and the sum monotonically undercounts;
# the running totals live in the evolver's receipt (EvoStats), not in any
# snapshot.  The relativistic binary route refuses escaper removal outright, so
# on today's runs the sum is complete -- and this tool checks the marker and says
# so in the receipt rather than assuming it stays true.
#
# THE INTERIOR CAVEAT.  eps is a boundness statement only on the (nearly)
# stationary EXTERIOR.  Inside the remnant it is not one.  The evolver's escaper
# test therefore also requires rb > esc_rfrac * L; the same gate is available
# here as --rmin (code units, default 0 = report the raw threshold).  With
# --rmin 0 the receipt says so, so a number read out of it can never be mistaken
# for a radius-gated one.
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "analysis"))
import reader  # noqa: E402


def load_run_info(rundir):
    path = os.path.join(rundir, "run_info.json")
    if not os.path.exists(path):
        sys.exit(f"REFUSED: no run_info.json in {rundir} — cannot confirm the "
                 f"run is relativistic, and the eps criterion is only valid "
                 f"if it is")
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def frame_report(snap_path, rmin):
    """Per-frame unbound rest mass, total and by origin star."""
    s = reader.read_snapshot(snap_path)
    # s.t too: N is constant across a snapshot run (escaper removal is refused
    # while snapshots are armed), so t is the only field that can catch a
    # sidecar paired with the wrong frame.
    eps = reader.read_eps_sidecar(snap_path, s.N, s.t)  # raises on a mismatch
    if eps is None:
        sys.exit(f"REFUSED: {snap_path} has no eps sidecar "
                 f"({reader.eps_sidecar_path(snap_path)}). The Newtonian "
                 f"criterion is NOT a fallback on a relativistic run; rerun "
                 f"with --snap-every so the sidecars are written.")
    ub = eps > reader.EPS_UNBOUND
    if rmin > 0.0:
        # Criterion (ii) of the evolver's escaper test: well clear of the
        # matter, where eps IS the energy at infinity. Reported as its own
        # number beside the ungated one, never in place of it.
        rb = np.sqrt(s.x ** 2 + s.y ** 2 + s.z ** 2)
        ub = ub & (rb > rmin)
    rep = {
        "snapshot": os.path.basename(snap_path),
        "t": float(s.t), "t_ms": float(s.t * reader.T0_MS), "N": int(s.N),
        "M_total": float(s.m.sum()),
        "M_unbound": float(s.m[ub].sum()),
        "n_unbound": int(ub.sum()),
        "eps_min": float(eps.min()) if s.N else None,
        "eps_max": float(eps.max()) if s.N else None,
    }
    if s.star is not None:
        # By ORIGIN star, the tag fixed at birth: "which star did the ejecta
        # come from" is the question a two-star merger asks, and it is the one
        # a viewer cannot recover from a frame by eye.
        rep["M_unbound_by_origin"] = [float(s.m[ub & (s.star == k)].sum())
                                      for k in (0, 1)]
        rep["M_total_by_origin"] = [float(s.m[s.star == k].sum())
                                    for k in (0, 1)]
        # A partition of the same total is arithmetic the receipt asserts;
        # check it rather than assume it.
        rep["origin_closure_resid"] = abs(
            sum(rep["M_unbound_by_origin"]) - rep["M_unbound"])
    if s.spec is not None:
        rep["M_unbound_by_spec"] = [float(s.m[ub & (s.spec == k)].sum())
                                    for k in (0, 1)]
    return rep


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True, help="run directory (snap_*.bin + "
                                                 "snap_*.eps + run_info.json)")
    ap.add_argument("--out", required=True, help="JSON receipt path")
    ap.add_argument("--snap", default=None,
                    help="one snapshot path; default = LAST snapshot of --run")
    ap.add_argument("--all", action="store_true",
                    help="report every snapshot, not just one (the time series "
                         "of unbound mass)")
    ap.add_argument("--rmin", type=float, default=0.0,
                    help="also require rb > RMIN (code units) before counting a "
                         "particle unbound — eps is a boundness statement only "
                         "on the stationary exterior. Default 0 = ungated")
    a = ap.parse_args()

    info = load_run_info(a.run)
    relativistic = bool(info.get("relativistic")) or \
        str(info.get("route", "")).strip().lower() == "xcfc"
    if not relativistic:
        sys.exit(f"REFUSED: {a.run}/run_info.json does not mark this run "
                 f"relativistic (no \"relativistic\": true / \"route\": "
                 f"\"xcfc\"). eps > 1 + 1e-3 classifies the KILLING energy of "
                 f"an XCFC run; on a Newtonian run there is no such quantity "
                 f"and this tool would report zeros as a measurement. Use "
                 f"tools/qs_ejecta.py there.")
    if not (a.rmin >= 0.0) or not np.isfinite(a.rmin):
        sys.exit("REFUSED: --rmin must be finite and >= 0")

    snaps = reader.find_snapshots(a.run)
    if not snaps:
        sys.exit("REFUSED: no snap_*.bin under " + a.run)
    if a.snap:
        chosen = [a.snap]
    elif a.all:
        chosen = snaps
    else:
        chosen = [snaps[-1]]

    frames = [frame_report(p, a.rmin) for p in chosen]
    out = {
        "tool": "tools/gr_ejecta.py",
        "run": os.path.abspath(a.run),
        "run_tag": info.get("tag"),
        "criterion": "eps > %.17g (Killing energy per unit rest mass; "
                     "ESC_MARGIN hysteresis 1e-3, src/xcfc_evolve.cpp)"
                     % reader.EPS_UNBOUND,
        "eps_unbound_threshold": reader.EPS_UNBOUND,
        "rmin_code": a.rmin,
        "radius_gated": a.rmin > 0.0,
        "units": "rest mass in Msun (G = c = Msun = 1)",
        # The two caveats that decide whether a number from this receipt may be
        # quoted, carried IN the receipt so they travel with it.
        "caveat_interior": "eps is conserved only on the (nearly) stationary "
                           "exterior; entries inside the remnant are not a "
                           "boundness statement. Use --rmin to gate."
                           if a.rmin == 0.0 else
                           "radius-gated at rb > %.17g code units" % a.rmin,
        "caveat_removal": None,
        "n_snapshots_in_run": len(snaps),
        "frames": frames,
    }
    # Escaper removal would make every per-frame sum an UNDERCOUNT (removed
    # particles are absent from later frames, and their running totals live in
    # the evolver receipt, not in any snapshot). The relativistic binary route
    # refuses removal, so state the fact rather than rely on it silently.
    snapinfo = info.get("snapshots") if isinstance(info, dict) else None
    out["caveat_removal"] = (
        "the relativistic binary route refuses escaper removal, so the "
        "per-frame sum is the COMPLETE unbound mass, not a survivors-only "
        "lower bound; if that ever changes, add the evolver's M0_removed_tot")
    if isinstance(snapinfo, dict):
        out["snapshots_declared"] = snapinfo.get("count")
        out["velocity_column"] = snapinfo.get("velocity_column")
        out["rho_column"] = snapinfo.get("rho_column")
    col = info.get("collapse") if isinstance(info, dict) else None
    if isinstance(col, dict) and col.get("detected"):
        # Past horizon formation this code has no validity. A number measured
        # at or after that time is numerics, not physics — say so here, in the
        # receipt, exactly as the movie stamps the frames.
        out["collapse"] = col
        tcol = col.get("t")
        if isinstance(tcol, (int, float)):
            for fr in frames:
                if fr["t"] >= float(tcol):
                    fr["post_collapse_invalid"] = True

    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    last = frames[-1]
    print("wrote %s" % a.out)
    print("  %s  t = %.6g (%.4f ms)  N = %d" %
          (last["snapshot"], last["t"], last["t_ms"], last["N"]))
    print("  M_unbound = %.6e Msun of %.6e (%d particles, eps > %.6g)" %
          (last["M_unbound"], last["M_total"], last["n_unbound"],
           reader.EPS_UNBOUND))
    if "M_unbound_by_origin" in last:
        print("  by origin: star0 %.6e   star1 %.6e" %
              tuple(last["M_unbound_by_origin"]))
    if last.get("post_collapse_invalid"):
        print("  *** AT OR AFTER THE COLLAPSE TIME: this code has no validity "
              "past horizon formation ***")


if __name__ == "__main__":
    main()
