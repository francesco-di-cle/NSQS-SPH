# qs_ejecta.py — per-species UNBOUND (ejecta) mass and the quark sub-surface
# DEPTH DISTRIBUTION, for the fix_strange_eos.md Sec. 5 acceptance tests.
#
# WHY THIS EXISTS.  Acceptance test 2 ("ejecta flips species") needs unbound
# mass PER SPECIES, which diag.csv does not carry; test 1's f_sub alone proved
# too blunt on the first cohesive run (53% "sub-surface" says nothing about
# HOW FAR below rho_s the mass sits — a tension layer at 0.5-1.0 rho_s is
# physical, deep decompression is not).  This tool measures both, from one
# snapshot, with the same reader the movie tools use.
#
# Boundness: Newtonian specific energy E = v^2/2 + phi (+ u in the reported
# variant), phi from the EXACT pairwise sum (G = 1 code units, no softening —
# at snapshot level the classification is insensitive to the softening the
# force loop needs).  Velocities are taken in the system COM frame of the
# SNAPSHOT (subtract mass-weighted mean v) so a net drift cannot fake ejecta.
# E > 0 -> unbound.  Both variants are reported; the WITHOUT-u one is quoted
# by the acceptance test (u contains clamp-heated internal energy whose
# ejection credit is arguable; the difference is reported so the reader can
# judge).
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "analysis"))
import reader  # noqa: E402
from qs_subsurface import surface_rho_from_profile  # noqa: E402

DEPTH_BINS = ((1.0, np.inf), (0.5, 1.0), (0.1, 0.5), (0.0, 0.1))


def pair_potential(x, y, z, m):
    """phi_i = -sum_j m_j / r_ij, exact O(N^2); fine to ~2e4 particles."""
    p = np.stack([x, y, z], axis=1)
    phi = np.zeros(len(m))
    # block the outer loop to cap memory at ~N*B doubles
    B = 512
    for i0 in range(0, len(m), B):
        d = p[i0:i0 + B, None, :] - p[None, :, :]
        r = np.sqrt((d * d).sum(axis=2))
        np.fill_diagonal(r[:, i0:i0 + B], np.inf)
        phi[i0:i0 + B] = -(m[None, :] / r).sum(axis=1)
    return phi


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    ap.add_argument("--star", required=True,
                    help="the QUARK star .bin whose profile defines rho_s")
    ap.add_argument("--quark-spec", type=int, default=0)
    ap.add_argument("--snap", default=None,
                    help="snapshot path; default = last snapshot of --run")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    rho_s, _, prof = surface_rho_from_profile(a.star)
    snaps = reader.find_snapshots(a.run)
    if not snaps:
        sys.exit("REFUSED: no snapshots under " + a.run)
    snap = a.snap or snaps[-1]
    s = reader.read_snapshot(snap)
    if s.spec is None:
        sys.exit("REFUSED: snapshot carries no species tags — cannot "
                 "attribute ejecta per species: " + snap)

    m = s.m
    # COM-frame velocities: a net momentum drift must not read as ejecta
    vx = s.vx - np.average(s.vx, weights=m)
    vy = s.vy - np.average(s.vy, weights=m)
    vz = s.vz - np.average(s.vz, weights=m)
    phi = pair_potential(s.x, s.y, s.z, m)
    ke = 0.5 * (vx * vx + vy * vy + vz * vz)
    E = ke + phi
    Eu = E + (s.u if s.u is not None else 0.0)

    rep = {"_generated_by": "tools/qs_ejecta.py", "run": a.run, "snap": snap,
           "t": float(s.t), "t_ms": float(s.t_ms),
           "star_file": a.star, "quark_spec_tag": a.quark_spec,
           "rho_surface_code": rho_s, "rho_s_provenance": prof,
           "boundness": "E = v^2/2 + phi (COM frame, exact pair phi, G=1); "
                        "variant adds u", "species": {}}
    for tag in sorted(set(int(t) for t in np.unique(s.spec))):
        q = (s.spec == tag)
        mt = float(m[q].sum())
        sub = {}
        if tag == a.quark_spec:
            r = s.rho[q] / rho_s
            for lo, hi in DEPTH_BINS:
                key = ("rho_ge_%g" % lo) if hi == np.inf else \
                      ("rho_%g_to_%g" % (lo, hi))
                sub[key] = float(m[q][(r >= lo) & (r < hi)].sum() / mt)
        rep["species"][str(tag)] = {
            "is_quark": tag == a.quark_spec,
            "M_total": mt,
            "M_unbound": float(m[q][E[q] > 0].sum()),
            "f_unbound": float(m[q][E[q] > 0].sum() / mt),
            "M_unbound_with_u": float(m[q][Eu[q] > 0].sum()),
            "f_unbound_with_u": float(m[q][Eu[q] > 0].sum() / mt),
            "depth_distribution_of_total": sub or None,
        }
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w") as f:
        json.dump(rep, f, indent=1)
    print("wrote", a.out)
    for tag, r in rep["species"].items():
        print("spec %s %s: M=%.5f  unbound %.3e (%.4f%%)  with-u %.3e (%.4f%%)"
              % (tag, "QUARK " if r["is_quark"] else "other ",
                 r["M_total"], r["M_unbound"], 100 * r["f_unbound"],
                 r["M_unbound_with_u"], 100 * r["f_unbound_with_u"]))
        if r["depth_distribution_of_total"]:
            print("        depth:", {k: round(v, 4) for k, v in
                                     r["depth_distribution_of_total"].items()})


if __name__ == "__main__":
    main()
