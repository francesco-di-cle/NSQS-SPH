#!/usr/bin/env python3
"""Analyse the per-ignition CSV written by `sph_newtonian binary --burn-diag`.

WHAT THE COLUMNS MEAN (see burn_step in src/main.cpp).  Every unconverted particle
carries bgap = the remaining distance the front must travel to reach it.  Each step it
is (a) CLAMPED down to the effective distance to the nearest converted neighbour in the
kernel and (b) ADVANCED by v_burn*dt.  It ignites at bgap <= 0.  So the gap can be
closed two ways and this script separates them:

  countdown share  = v_burn * elapsed / r_first_src
  clamp    share   = 1 - that

where r_first_src is the gap the particle was first given (the first step a converted
neighbour was ever inside its kernel) and elapsed is the time from then to ignition.
chi (in the CSV) is the countdown share; 1/chi is the delivered/prescribed speed for
that particle.  chi = 1 means --burn-speed set the pace.  chi << 1 means the front was
handed to the particle by material MOVING, not by the front propagating.
"""
import sys, csv, math
import numpy as np

def load(path):
    rows = list(csv.DictReader(open(path)))
    if not rows: return None
    d = {}
    for k in rows[0]:
        if k == "channel": d[k] = np.array([r[k] for r in rows])
        else: d[k] = np.array([float(r[k]) for r in rows])
    return d

def pct(a, q):
    return float(np.percentile(a, q)) if len(a) else float("nan")

def main(paths):
    out = []
    for p, vkms in paths:
        d = load(p)
        if d is None:
            out.append({"file": p, "n": 0}); continue
        n = len(d["t_ignite"])
        chi = d["chi"]
        ok = (chi > 0) & np.isfinite(chi)
        ch = d["channel"]
        # global energy-of-closure split: how much of ALL the gap distance ever closed
        # was closed by the countdown, and how much by the clamp re-anchoring?
        v = d["v_burn_dt"] / np.where(d["elapsed"] > 0, 1.0, 1.0)  # placeholder
        vburn = vkms * 1.0e5 / 2.99792458e10
        cdown = np.minimum(vburn * d["elapsed"], d["r_first_src"])
        tot = d["r_first_src"]
        # split by ignition order: the first 10% of ignitions are the contact layer
        # (their gap was handed to them across the inspiral gap), the rest are interior.
        order = np.argsort(d["t_ignite"])
        k = max(1, n // 10)
        first, rest = order[:k], order[k:]
        rec = {
            "file": p, "burn_speed_kms": vkms, "n_ignitions": n,
            "frac_countdown": float(np.mean(ch == "countdown")),
            "frac_arrival_geom": float(np.mean(ch == "arrival_geom")),
            "frac_arrival_credit": float(np.mean(ch == "arrival_credit")),
            "chi_mean": float(np.mean(chi[ok])) if ok.any() else None,
            "chi_median": pct(chi[ok], 50), "chi_p10": pct(chi[ok], 10),
            "chi_p90": pct(chi[ok], 90),
            "v_eff_over_v_median": (1.0 / pct(chi[ok], 50)) if ok.any() and pct(chi[ok], 50) > 0 else None,
            "countdown_share_of_total_closure": float(cdown.sum() / tot.sum()),
            "chi_median_first10pct": pct(chi[first][chi[first] > 0], 50),
            "chi_median_rest": pct(chi[rest][chi[rest] > 0], 50),
            "n_clamp_over_n_src_median": pct(d["n_clamp_steps"] / np.maximum(d["n_src_steps"], 1), 50),
            "r_first_src_median": pct(d["r_first_src"], 50),
            "h_median": pct(d["h"], 50),
            "t_first_src_median": pct(d["t_first_src"], 50),
            "t_ignite_median": pct(d["t_ignite"], 50),
            "v_approach_median_c": pct(d["v_approach"], 50),
            "v_approach_p90_c": pct(np.abs(d["v_approach"]), 90),
        }
        out.append(rec)
    import json
    print(json.dumps(out, indent=1))

if __name__ == "__main__":
    args = sys.argv[1:]
    pairs = [(args[i], float(args[i + 1])) for i in range(0, len(args), 2)]
    main(pairs)
