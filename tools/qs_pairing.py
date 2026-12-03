# qs_pairing.py — SPH tensile-instability (particle pairing) diagnostic.
#
# WHY THIS EXISTS.  A self-bound EOS has P < 0 below its surface density: the
# pressure term becomes ATTRACTIVE and neighbouring particles collapse onto
# each other (Monaghan 2000).  That is the price of restoring cohesion, and
# `--qm-astress` is the countermeasure — so acceptance test 4 of
# docs/fix_strange_eos.md Sec. 5 ("no pairing") needs a number, not an eyeball.
#
# WHAT IT MEASURES, per snapshot, for ONE species:
#   min(d/h)   nearest-neighbour separation in units of the particle's own
#              smoothing length.  A healthy SPH lattice sits near d/h ~ 0.8-1.2
#              (the kernel's own resolution scale); pairs at d/h < 0.3 are
#              overlapping and no longer independent degrees of freedom.
#   f(d/h<X)   fraction of the species' particles that close.
# The nearest-neighbour search is exact O(N^2) in blocks: at a few 10^3
# particles that is a second, and an exact answer beats a binned approximation
# for a diagnostic whose whole job is to find the extreme tail.
#
# READING.  Compare arms, never a single number: pairing is a RELATIVE
# statement about one EOS/flag choice against another on the same setup.
# Usage:
#   python tools/qs_pairing.py --run runs/MYRUN --spec 0 \
#          --out report_qs_pairing.json
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "analysis"))
import reader  # noqa: E402

CLOSE_FRACTIONS = (0.3, 0.5, 0.8)


def nearest_neighbour_over_h(x, y, z, h, block=512):
    """min_j |r_i - r_j| / h_i for every i, exact, blocked to cap memory."""
    p = np.stack([x, y, z], axis=1)
    out = np.full(len(p), np.inf)
    for i0 in range(0, len(p), block):
        i1 = min(i0 + block, len(p))
        d = np.sqrt(((p[i0:i1, None, :] - p[None, :, :]) ** 2).sum(axis=2))
        d[np.arange(i1 - i0), np.arange(i0, i1)] = np.inf   # self
        out[i0:i1] = d.min(axis=1)
    return out / h


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    ap.add_argument("--spec", type=int, default=0,
                    help="species tag to analyse; tags follow the SLOT "
                         "(--star0 -> 0, --star1 -> 1), see main.cpp:1593")
    ap.add_argument("--snap", default=None,
                    help="snapshot path; default = last snapshot of --run")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    snaps = reader.find_snapshots(a.run)
    if not snaps:
        sys.exit("REFUSED: no snapshots under " + a.run)
    snap = a.snap or snaps[-1]
    s = reader.read_snapshot(snap)
    if s.spec is None:
        sys.exit("REFUSED: snapshot carries no species tags, so a per-species "
                 "pairing statement cannot be made: " + snap)
    q = (s.spec == a.spec)
    n = int(q.sum())
    if n < 2:
        sys.exit("REFUSED: species %d has %d particle(s) in %s"
                 % (a.spec, n, snap))

    r = nearest_neighbour_over_h(s.x[q], s.y[q], s.z[q], s.h[q])
    rep = {
        "_generated_by": "tools/qs_pairing.py",
        "_what": "nearest-neighbour separation in units of the smoothing "
                 "length, for one species: the SPH tensile-instability "
                 "(particle pairing) signature. docs/fix_strange_eos.md Sec. 5 "
                 "acceptance test 4.",
        "run": a.run, "snap": snap, "t": float(s.t), "t_ms": float(s.t_ms),
        "spec": a.spec, "n_particles": n,
        "d_over_h_min": float(r.min()),
        "d_over_h_p01": float(np.percentile(r, 1)),
        "d_over_h_median": float(np.median(r)),
        "close_fractions": {("f_lt_%g" % f): float((r < f).mean())
                            for f in CLOSE_FRACTIONS},
        "rho_max": float(s.rho[q].max()),
        "reading": "healthy SPH sits near d/h ~ 0.8-1.2; d/h < 0.3 means "
                   "overlapping pairs. Compare ARMS (cohesion on/off, "
                   "artificial stress on/off) — a single number in isolation "
                   "says little.",
    }
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as f:
        json.dump(rep, f, indent=1)
    print("wrote", a.out)
    print("spec %d  N=%d  t=%.3f ms" % (a.spec, n, s.t_ms))
    print("  min(d/h)   = %.4f" % rep["d_over_h_min"])
    print("  1%% (d/h)   = %.4f" % rep["d_over_h_p01"])
    print("  median     = %.4f" % rep["d_over_h_median"])
    for k, v in rep["close_fractions"].items():
        print("  %-10s = %.5f" % (k, v))


if __name__ == "__main__":
    main()
