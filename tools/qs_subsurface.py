# qs_subsurface.py — how much of a strange star has fallen below its own
# surface density, where the shipped EOS truncates the pressure to zero.
#
# WHY THIS EXISTS.  A self-bound (MIT-bag-family) EOS has P < 0 below the
# surface density rho_s: decompressed quark matter is under TENSION and is
# pulled back.  src/main.cpp truncates that branch —
#     P()      main.cpp:151 (kind 0), :154 (kind 3)   -> returns 0
#     cs()     main.cpp:161, :167                     -> returns 0
#     ucold()  main.cpp:183                           -> returns 0
# — so below rho_s the code's quark matter is PRESSURELESS DUST held only by
# gravity.  It is self-bound at t = 0 (sharp surface) but NOT dynamically:
# a tidally stretched lump has nothing to pull it back.
#
# This tool measures the consequence, per snapshot:
#   f_sub   = quark rest-mass fraction with rho <= rho_s
#   rho_min = the minimum quark density, in units of rho_s
# The nuclear species is reported against the SAME threshold purely as a
# CONTROL: its EOS has pressure at all densities, so a large fraction there is
# normal and harmless.  Do not read the two columns as comparable physics.
#
# Usage:  python tools/qs_subsurface.py --run runs/MYRUN \
#             --star runs/qs_135.bin --quark-spec 0
import argparse
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "analysis"))
import reader  # noqa: E402


def surface_rho_from_profile(star_bin):
    """rho_s in code units = the outermost point of the star's own equilibrium
    profile, which by construction sits at the EOS surface."""
    path = star_bin + ".profile.csv"
    with open(path) as f:
        rows = [r for r in csv.DictReader(f)]
    return float(rows[-1]["rho_code"]), float(rows[0]["rho_code"]), path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    ap.add_argument("--star", required=True,
                    help="the QUARK star .bin whose profile defines rho_s")
    ap.add_argument("--quark-spec", type=int, default=0,
                    help="spec tag of the quark species; tags follow the SLOT "
                         "(--star0 -> 0, --star1 -> 1), see main.cpp:1593")
    ap.add_argument("--stride", type=int, default=12)
    ap.add_argument("--out", default="tests/report_qs_subsurface.json")
    a = ap.parse_args()

    rho_s, rho_c, prof = surface_rho_from_profile(a.star)
    snaps = reader.find_snapshots(a.run)
    idx = sorted(set(list(range(0, len(snaps), a.stride)) + [len(snaps) - 1]))

    ts = []
    for i in idx:
        s = reader.read_snapshot(snaps[i])
        q = (s.spec == a.quark_spec)
        n = ~q
        mq, mn = float(s.m[q].sum()), float(s.m[n].sum())
        ts.append({
            "t": float(s.t), "t_ms": float(s.t_ms),
            "f_sub_quark": float(s.m[q][s.rho[q] <= rho_s].sum() / mq),
            "f_sub_other_CONTROL": float(s.m[n][s.rho[n] <= rho_s].sum() / mn),
            "rho_min_quark_over_rho_s": float(s.rho[q].min() / rho_s),
        })

    rep = {
        "_generated_by": "tools/qs_subsurface.py",
        "_what": "fraction of strange-star mass that has fallen below the EOS "
                 "surface density, where the shipped code truncates P, cs and "
                 "u_cold to zero (main.cpp:151,154,161,167,183)",
        "run": a.run,
        "star_file": a.star,
        "quark_spec_tag": a.quark_spec,
        "rho_surface_code": rho_s,
        "rho_centre_code": rho_c,
        "central_to_surface_contrast": rho_c / rho_s,
        "rho_s_provenance": "outermost point of " + prof,
        "n_snapshots_total": len(snaps),
        "series": ts,
        "summary": {
            "f_sub_quark_t0": ts[0]["f_sub_quark"],
            "f_sub_quark_final": ts[-1]["f_sub_quark"],
            "rho_min_over_rho_s_final": ts[-1]["rho_min_quark_over_rho_s"],
            "t_ms_final": ts[-1]["t_ms"],
        },
        "reading": "f_sub_quark at t=0 is the initial-data check: zero means "
                   "the star builder is clean and everything after it is "
                   "DYNAMICS, not an initial-condition artefact. The other "
                   "species' column is a control only — its EOS has pressure "
                   "at every density, so a large value there is normal.",
        "consequence": "quark-matter ejecta from a run with a large f_sub is "
                       "not physical: that material stopped being self-bound "
                       "the moment it crossed rho_s. See docs/fix_strange_eos.md.",
    }
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w") as f:
        json.dump(rep, f, indent=1)
    print("wrote", a.out)
    print("rho_s = %.6e  (contrast centre/surface %.3f)"
          % (rho_s, rho_c / rho_s))
    print("%8s %8s %10s %10s" % ("t", "t_ms", "f_sub_qs", "rmin/rho_s"))
    for r in ts:
        print("%8.1f %8.2f %10.4f %10.3e"
              % (r["t"], r["t_ms"], r["f_sub_quark"],
                 r["rho_min_quark_over_rho_s"]))


if __name__ == "__main__":
    main()
