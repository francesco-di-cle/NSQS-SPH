#!/usr/bin/env python3
"""Measure the tidal Love number k2 (and Lambda) of EACH star of a binary,
from simulation snapshots alone, during the pre-contact inspiral.

WHY THIS EXISTS.  Nothing in this repository measures the tidal response of the
stars it evolves.  The star artifacts carry M, R and the compactness; the runs
carry a GW phase; but the quantity that connects the two -- how much quadrupole
the companion's tidal field actually induces in each star -- has never been
extracted from the dynamics.  This file extracts it, read-only, from snapshots.

It makes NO reference to any analytic/TOV k2.  That comparison belongs
elsewhere; mixing the two in one file makes the measurement unfalsifiable.

===========================================================================
1.  THE PROJECTION, DERIVED (not asserted)
===========================================================================
Definition (G = c = 1, the project's convention):

    Q_ij = -(2/3) k2 R^5 E_ij                                          (D1)

with E_ij the external tidal field (E_ij = d_i d_j Phi_ext, traceless) and
Q_ij the induced traceless mass quadrupole.  A measured Q is NOT proportional
to E -- it has a lag angle and a residual -- so k2 must be defined as the
LEAST-SQUARES projection of the measured Q onto the field direction:

    minimise  || Q + (2/3) k2 R^5 E ||_F^2  over k2
    =>  Q:E + (2/3) k2 R^5 (E:E) = 0
    =>  k2 = -3 (Q:E) / ( 2 R^5 (E:E) )                                (D2)

with A:B = A_ij B_ij.  (D2) is what the code evaluates, as a Frobenius
contraction of full 3x3 tensors -- no component is privileged.

A POINT-MASS COMPANION of gravitational mass M_c at separation d along the
unit vector n gives

    E_ij = (M_c/d^3) (delta_ij - 3 n_i n_j)                            (D3)

(check: n = xhat gives E_xx = -2 M_c/d^3, E_yy = E_zz = +M_c/d^3, traceless,
which is the field this project's task statement specifies).  Then
E:E = 6 (M_c/d^3)^2 and, because Q is traceless, Q:E = -3 (M_c/d^3) Q_nn with
Q_nn = n_i Q_ij n_j, so (D2) collapses EXACTLY to

    k2 = (3/4) Q_nn d^3 / (M_c R^5)                                    (D4)

THIS COLLAPSE IS A RESULT, NOT A SHORTCUT, AND IT IS REPORTED AS ONE: E is
built from only two tensor structures (delta_ij and n_i n_j) and Q is
traceless, so the full-tensor projection carries exactly the same information
as the single component Q_nn.  The other components of Q therefore CANNOT
improve k2; they can only tell you how badly the model (D1) fails.  That is
what the residual and the lag angle below are for, and it is why quoting k2
without them is dishonest for this data.

    Q_res = Q + (2/3) k2 R^5 E ,   residual_frac = ||Q_res||_F / ||Q||_F
    cos_align = (Q:E) / (||Q||_F ||E||_F)      (= -1 for a perfect response)
    lag angle  = angle between the major in-plane principal axis of Q and n,
                 wrapped to (-90, +90] degrees.  Zero in the adiabatic limit.

THE R CONVENTION MATTERS AT THE FIFTH POWER -- so the R-FREE NUMBER IS THE
HEADLINE.  Combining (D4) with Lambda = (2/3) k2 (R/M)^5 (M = the star's OWN
gravitational mass) the radius cancels identically:

    Lambda = (1/2) Q_nn d^3 / (M_c M^5)                                (D5)

Lambda is therefore quoted first and without a radius caveat.  k2 is quoted
TWICE, once per admissible radius convention, because they differ by
(R_areal/Rbar)^5 ~ 2.8 on these stars and there is no way to hide that:

  * R_areal  -- the areal (Schwarzschild) radius of the ISOLATED TOV star at
    the same central density, from the .xstar.json sidecar.  This is the
    convention in which the analytic k2/Lambda literature is written, and it
    is the DEFAULT here.  It is NOT a coordinate radius of this simulation.
  * Rbar -- the isotropic/conformal coordinate radius from the same sidecar.
    This is the radius that the particle coordinates in the snapshots actually
    use (XCFC is conformally flat), so it is the self-consistent one for a
    quadrupole built from those coordinates.

===========================================================================
2.  WHAT THE MEASURED Q ACTUALLY IS (four systematics, all named)
===========================================================================
(a) REST-MASS WEIGHT.  Q is summed with the particle rest masses m_a, whose
    total is the BARYON rest mass M0 (verified against the artifact sidecar as
    a fail-closed identity check), not the gravitational mass.  The Newtonian
    quadrupole wants an energy density.  A sensitivity variant re-weights by
    m_a (1 + u_a) when the snapshot carries u (v3+), and the fractional change
    is reported as `weight_systematic`.  Neither weight includes the psi^6
    conformal volume factor or the Lorentz factor W: snapshots store neither.
(b) COORDINATE POSITIONS.  y_i are conformally-flat coordinate positions.  A
    quadrupole built from them is not the asymptotic (ADM) mass quadrupole.
(c) POINT-MASS TIDAL FIELD.  (D3) is the leading term of an expansion in R/d.
    These launches start at d/(R_A+R_B) ~ 1.3-1.4, i.e. R/d ~ 0.4, so the
    neglected terms are of relative order (R/d)^2 ~ 0.15.  d/(R_A+R_B) is
    printed beside every row; treat 15% as the floor of the systematic error.
(d) SPIN.  A spinning star is oblate about the orbital axis, and that oblate
    quadrupole leaks into Q_nn.  The measured spin Omega_s = J_z/I_zz about
    the star's own centre gives the effective centrifugal field
        E^rot_ij = Omega_s^2 diag(-1/3, -1/3, +2/3)   (zhat = orbital axis)
    whose magnitude relative to the tidal one is
        spin_ratio = Omega_s^2 d^3 / (3 M_c).
    A `k2_spin_corrected` variant projects onto E_tid + E^rot.  spin_ratio is
    printed; > 0.10 raises SPIN_CONTAMINATED.

===========================================================================
3.  THE LOUD CAVEAT: k2 IS AN ADIABATIC (STATIC) RESPONSE COEFFICIENT
===========================================================================
(D1) is the STATIC response of a star to a SLOWLY-varying tidal field.  These
runs are fast, eccentric, few-orbit captures started from a SUPERPOSITION of
two spherical TOV stars, i.e. the tidal field is switched on discontinuously
at t = 0.  Three independent adiabaticity numbers are therefore computed and
ALL of them appear in the JSON:

  A_orb = 2 omega_orb / omega_f   -- the l = m = 2 forcing frequency (twice the
      orbital angular velocity, measured as d/dt of the separation-vector
      azimuth) over the star's quadrupole-mode frequency.
  A_rad = |d ln d / dt| / omega_f -- the radial plunge rate over the same,
      which is what actually kills adiabaticity in an eccentric capture.
  |lag| -- the measured misalignment of the bulge from the separation axis.
      It is EXACTLY zero in the adiabatic limit, so it is the most direct,
      least model-dependent non-adiabaticity signal available.

omega_f is taken from the MEASURED ringing of k2(t) in the window when at
least two zero crossings of the detrended series exist (`ring_source =
measured`); otherwise from the proxy sqrt(M/R^3) (`ring_source = proxy`).
The proxy UNDERESTIMATES a real f-mode frequency by ~1.2-2x, so it
OVERESTIMATES A_orb and A_rad: the proxy route errs towards declaring
NON_ADIABATIC, which is the fail-closed direction.

PRE-REGISTERED VERDICT RULE (fixed before running on any data):
    ADIABATIC       max(A_orb, A_rad) < 0.10  AND  max|lag| < 15 deg
    MARGINAL        max(A_orb, A_rad) < 0.30  AND  max|lag| < 15 deg
    NON_ADIABATIC   otherwise
The verdict string is in the JSON as `adiabaticity.verdict`, and the top-level
`label` carries it.  A tool that could only ever print NON_ADIABATIC would be
decoration, so the selftest contains BOTH a slow-orbit arm that must come out
ADIABATIC and a fast-orbit arm that must come out NON_ADIABATIC.

===========================================================================
4.  NOISE FLOOR (measured from the data, with a known-zero calibration)
===========================================================================
Q is a finite sum over N ~ 1000 particles, so it has a discreteness floor.
Treating the particles as an independent sample of the density field, the
bootstrap standard deviation of Q_nn = sum_a g_a, g_a = m_a[(n.p_a)^2 - r_a^2/3],
has the closed form

    sigma_boot = sqrt( N * ( <g^2> - <g>^2 ) )                          (D6)

(the resampling estimator's exact variance; verified against 2000 explicit
resamples to 0.2% on the first snapshot of a merger test).  It is evaluated per star per
snapshot -- no RNG, so the floor is reproducible.

IT IS CONSERVATIVE, AND THE DATA SAYS BY HOW MUCH.  The FIRST snapshot of a
`binary_superpose_hold` run is two spherical TOV stars, so its true Q is zero
BY CONSTRUCTION: a known-zero calibration point shipped inside the data.
MEASURED on the first snapshot of a merger test: |Q_nn| = 0.047 against sigma_boot = 0.287, i.e.
the SPH glass is sub-Poisson and the floor is ~6x conservative.  Both numbers
are in the JSON (`noise.reference_zero_*`), and if the reference point were
ever ABOVE its own floor the tool refuses the whole run -- that would mean the
initial data is not spherical and the floor is not a floor.

A snapshot is NOT_EVALUABLE when |Q_nn| <= snr_min * sigma_boot, default
snr_min = 3.0.

===========================================================================
5.  FAIL-CLOSED REFUSALS (each prints the discriminant it measured)
===========================================================================
  * no star tags (nstar < 2) -> refuse: there is no second star to be tidal.
  * sum of a tag's rest masses disagrees with the artifact's M0_baryon by
    more than 1e-3 relative -> refuse: the tag->artifact mapping is wrong and
    every M_c, R and M below would be wrong with it.
  * INITIAL TRANSIENT.  The superposition switches the tide on as a step, so
    the star rings at its quadrupole mode with an amplitude equal to the full
    static response and NO plateau exists until several dynamical times have
    passed.  Default tmin = t_first + 3.0 * max_star sqrt(R_areal^3/M) (the
    factor is --transient-dyn); --tmin overrides it.  Either way the tool
    prints how many snapshots were excluded and over what time span.
  * CONTACT.  Three independent detectors, the EARLIEST wins, all printed:
      (i)  d < contact_factor * (Rbar_A + Rbar_B), default factor 1.0;
      (ii) d < r95_A + r95_B, the measured 95%-rest-mass radii;
      (iii) cross-contamination > 1%: the fraction of a star's tagged rest
           mass that is closer to the OTHER star's centre than to its own.
  * |Q_nn| below the noise floor (Sec. 4) -> that snapshot is NOT_EVALUABLE.
  * unbound rest-mass fraction (eps sidecar, eps > 1 + 1e-3) above 2% in a
    tag group -> that snapshot is excluded; a tidal tail is not the star.
  * fewer than --min-snapshots (default 8) evaluable snapshots in the window
    -> refuse the run, exit 2.  No single number is ever emitted without a
    PLATEAU verdict (Sec. 6).

===========================================================================
6.  PLATEAU (why a single number is usually refused)
===========================================================================
k2(t) is reported as a TABLE.  A single window number is emitted only when

    rel_scatter = std/|mean| < 0.15
    AND |trend x span| / |mean| < 0.30
    AND the window spans at least one oscillation period -- the MEASURED ring
        period when the ringing rises above the propagated noise floor,
        otherwise the f-mode proxy period 2 pi sqrt(R_areal^3/M), with which
        one was used printed beside the verdict.

The third clause is the one that usually bites: the superposed initial datum
excites the quadrupole mode at full amplitude, so a window shorter than one
mode period cannot average the ringing away, however flat it happens to look.
Otherwise `k2_plateau` is null and the verdict is NO_PLATEAU with the failing
discriminant.  "NON_ADIABATIC, no reliable plateau" is a legitimate
and expected result for eccentric captures and the tool says it in those words.

===========================================================================
USAGE
    python tools/tidal_love_measure.py --run runs/MYRUN \
        [--tmin 55] [--report out.json]
    python tools/tidal_love_measure.py --selftest

Importable entry points for a driver:
    star_metadata(rundir)                -> per-tag star artifact metadata
    measure_snapshot(pset, meta)         -> one snapshot's full measurement
    analyze_run(rundir, **opts)          -> the whole windowed result dict
    project_k2(Q, E, R)                  -> the bare projection (D2)
    Refusal                              -> the fail-closed exception
"""

import argparse
import glob
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis"))
import reader  # noqa: E402

KM_PER_CODE = reader.L0_KM
T0_MS = reader.T0_MS

# ---- pre-registered constants (Sec. 3-6 of the docstring) ------------------
SNR_MIN = 3.0                # |Q_nn| must exceed this many sigma_boot
TRANSIENT_DYN = 3.0          # default tmin = t0 + this many dynamical times
CONTACT_FACTOR = 1.0         # d < factor * (Rbar_A + Rbar_B) is contact
CROSS_MAX = 0.01             # max tolerated cross-contaminated mass fraction
UNBOUND_MAX = 0.02           # max tolerated unbound rest-mass fraction
MIN_SNAPSHOTS = 8            # fewer evaluable snapshots -> refuse
LAG_MAX_DEG = 15.0           # |lag| above this forbids an ADIABATIC verdict
ADIAB_STRICT = 0.10          # max(A_orb, A_rad) below this -> ADIABATIC
ADIAB_MARGINAL = 0.30        # ... below this -> MARGINAL
SPIN_RATIO_MAX = 0.10        # spin/tidal field ratio above this -> flagged
PLATEAU_SCATTER = 0.15       # rel. std allowed for a plateau
PLATEAU_TREND = 0.30         # |trend*span/mean| allowed for a plateau
MASS_IDENTITY_TOL = 1.0e-3   # tag rest mass vs artifact M0_baryon


class Refusal(Exception):
    """Fail-closed: raised instead of returning a guess."""


# ---------------------------------------------------------------------------
# Minimal particle-set container, so the selftest feeds synthetic data through
# EXACTLY the code path the real snapshots use.
# ---------------------------------------------------------------------------
class PSet:
    __slots__ = ("t", "x", "y", "z", "vx", "vy", "vz", "m", "u", "star", "eps")

    def __init__(self, t, x, y, z, vx, vy, vz, m, star, u=None, eps=None):
        self.t = float(t)
        self.x, self.y, self.z = (np.asarray(a, float) for a in (x, y, z))
        self.vx, self.vy, self.vz = (np.asarray(a, float) for a in (vx, vy, vz))
        self.m = np.asarray(m, float)
        self.star = np.asarray(star)
        self.u = None if u is None else np.asarray(u, float)
        self.eps = None if eps is None else np.asarray(eps, float)


def pset_from_snapshot(s, eps=None):
    if s.star is None or s.nstar < 2:
        raise Refusal("%s carries no star tags (nstar = %s); a tidal "
                      "measurement needs two tagged bodies"
                      % (os.path.basename(s.path), s.nstar))
    return PSet(s.t, s.x, s.y, s.z, s.vx, s.vy, s.vz, s.m, s.star,
                u=s.u, eps=eps)


# ---------------------------------------------------------------------------
# Star metadata: tag -> artifact sidecar
# ---------------------------------------------------------------------------
def load_receipt(rundir):
    """The run's receipt JSON ({rundir}/{basename}.json), or {} if absent."""
    base = os.path.basename(os.path.normpath(rundir))
    path = os.path.join(rundir, base + ".json")
    if not os.path.exists(path):
        cands = [p for p in glob.glob(os.path.join(rundir, "*.json"))
                 if os.path.basename(p) not in ("run_info.json",
                                                "thermodynamics.json")]
        if len(cands) == 1:
            path = cands[0]
        else:
            return {}
    try:
        with open(path, "r") as fh:
            return json.load(fh)
    except (ValueError, OSError):
        return {}


def _read_star_sidecar(artifact, repo_root):
    """M_grav, M0_baryon, R_areal, Rbar from an .xstar.json sidecar."""
    cand = artifact if os.path.isabs(artifact) else os.path.join(repo_root, artifact)
    cand = cand.replace("\\", "/")
    side = cand + ".json"
    if not os.path.exists(side):
        raise Refusal("star artifact sidecar %s not found; the tidal "
                      "measurement needs M_grav and R from it and will not "
                      "guess them" % side)
    with open(side, "r") as fh:
        js = json.load(fh)
    need = ("M_grav", "M0_baryon", "R_areal", "Rbar")
    miss = [k for k in need if not isinstance(js.get(k), (int, float))]
    if miss:
        raise Refusal("%s is missing %s" % (side, ", ".join(miss)))
    return {"artifact": artifact, "sidecar": side,
            "M_grav": float(js["M_grav"]), "M0_baryon": float(js["M0_baryon"]),
            "R_areal": float(js["R_areal"]), "Rbar": float(js["Rbar"]),
            "eos": js.get("cold_eos", "?"), "rhoc": js.get("rhoc")}


def star_metadata(rundir, star_a=None, star_b=None):
    """{tag: metadata} for tags 0 (= binary star A) and 1 (= binary star B).

    The mapping tag 0 -> `binary_star_A_artifact` is the run receipt's own; it
    is VERIFIED downstream against the summed rest mass of each tag group
    (Sec. 5), which is the only check that can catch a swap.
    """
    repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    rec = load_receipt(rundir)
    a = star_a or rec.get("binary_star_A_artifact")
    b = star_b or rec.get("binary_star_B_artifact")
    if not a or not b:
        raise Refusal("run receipt in %s names no binary_star_A/B_artifact; "
                      "pass --star-a / --star-b explicitly (the companion "
                      "gravitational mass and the radius come from them)"
                      % rundir)
    meta = {0: _read_star_sidecar(a, repo_root), 1: _read_star_sidecar(b, repo_root)}
    for tag, lab in ((0, "A"), (1, "B")):
        meta[tag]["label"] = lab
        m = meta[tag]
        m["t_dyn_areal"] = math.sqrt(m["R_areal"] ** 3 / m["M_grav"])
        m["t_dyn_bar"] = math.sqrt(m["Rbar"] ** 3 / m["M_grav"])
        m["omega_dyn_areal"] = 1.0 / m["t_dyn_areal"]
        m["omega_dyn_bar"] = 1.0 / m["t_dyn_bar"]
    return meta


# ---------------------------------------------------------------------------
# The physics kernels
# ---------------------------------------------------------------------------
def quadrupole(P, w):
    """Traceless Q_ij = sum_a w_a (y_i y_j - r^2 delta_ij / 3).

    P is (3, N) positions RELATIVE to the star's own centre; w is (N,).
    """
    Q = np.einsum("a,ia,ja->ij", w, P, P)
    return Q - np.eye(3) * (np.trace(Q) / 3.0)


def tidal_field(n, M_c, d):
    """E_ij = (M_c/d^3)(delta_ij - 3 n_i n_j), eq. (D3).  Traceless by
    construction; n must be a unit vector."""
    n = np.asarray(n, float)
    return (M_c / d ** 3) * (np.eye(3) - 3.0 * np.outer(n, n))


def centrifugal_field(omega_spin, axis=(0.0, 0.0, 1.0)):
    """Traceless part of d_i d_j of the centrifugal potential
    -(1/2) Omega^2 rho_perp^2 about `axis`:  Omega^2 (khat khat - delta/3) * ...

    In the axis frame this is Omega^2 diag(-1/3, -1/3, +2/3)."""
    k = np.asarray(axis, float)
    k = k / np.linalg.norm(k)
    return omega_spin ** 2 * (np.outer(k, k) - np.eye(3) / 3.0)


def project_k2(Q, E, R):
    """The least-squares projection (D2), evaluated as a full Frobenius
    contraction of 3x3 tensors -- no component is privileged.

    Returns dict(k2, residual_frac, cos_align, QddE, EddE).
    """
    Q = np.asarray(Q, float)
    E = np.asarray(E, float)
    EE = float(np.tensordot(E, E))
    if not np.isfinite(EE) or EE <= 0.0:
        raise Refusal("tidal field has zero norm; k2 is undefined")
    QE = float(np.tensordot(Q, E))
    k2 = -3.0 * QE / (2.0 * R ** 5 * EE)
    res = Q + (2.0 / 3.0) * k2 * R ** 5 * E
    nQ = float(np.sqrt(np.tensordot(Q, Q)))
    return {"k2": k2,
            "residual_frac": float(np.sqrt(np.tensordot(res, res)) / nQ) if nQ > 0 else float("nan"),
            "cos_align": QE / (nQ * math.sqrt(EE)) if nQ > 0 else float("nan"),
            "QddE": QE, "EddE": EE}


def qnn_noise_floor(P, w, n):
    """sigma of Q_nn from particle discreteness, eq. (D6).

    Closed-form bootstrap standard deviation of S = sum_a g_a with
    g_a = w_a[(n.y_a)^2 - r_a^2/3]:  Var(S*) = N * Var_emp(g).  Deterministic
    (no RNG).  Conservative: it assumes Poisson sampling, while an SPH glass
    is sub-Poisson -- the size of that conservatism is calibrated against the
    spherical initial snapshot (Sec. 4).
    """
    g = w * (np.einsum("i,ia->a", n, P) ** 2 - np.sum(P * P, axis=0) / 3.0)
    N = g.size
    if N < 2:
        return float("inf")
    return float(math.sqrt(N * max(0.0, float(np.mean(g * g) - np.mean(g) ** 2))))


def inplane_lag_deg(Q, n, axis=2):
    """Signed angle (deg, wrapped to (-90, 90]) from n to the MAJOR principal
    axis of Q restricted to the plane perpendicular to `axis`.  Zero in the
    adiabatic limit; the sign is (principal axis azimuth - n azimuth)."""
    idx = [i for i in range(3) if i != axis]
    Q2 = Q[np.ix_(idx, idx)]
    ev, evec = np.linalg.eigh(Q2)
    v = evec[:, int(np.argmax(ev))]
    ang = math.degrees(math.atan2(v[1], v[0])
                       - math.atan2(n[idx[1]], n[idx[0]]))
    return (ang + 90.0) % 180.0 - 90.0


# ---------------------------------------------------------------------------
# Per-snapshot measurement
# ---------------------------------------------------------------------------
def measure_snapshot(ps, meta, contact_factor=CONTACT_FACTOR):
    """Everything measurable at one instant, for both stars.

    Raises Refusal only for structural problems (a tag missing entirely, a
    rest-mass identity violation).  Physical exclusions (contact, noise floor,
    unbound mass) are returned as flags so the caller can report what it
    dropped rather than dying on the first bad frame.
    """
    tags = {}
    for tag in (0, 1):
        sel = ps.star == tag
        if not np.any(sel):
            raise Refusal("t = %.3f: star tag %d has no particles" % (ps.t, tag))
        tags[tag] = sel

    # -- rest-mass identity: the ONLY check that can catch a tag<->artifact swap
    for tag in (0, 1):
        msum = float(ps.m[tags[tag]].sum())
        m0 = meta[tag]["M0_baryon"]
        rel = abs(msum - m0) / m0
        if rel > MASS_IDENTITY_TOL:
            raise Refusal("t = %.3f: tag %d carries rest mass %.9g but "
                          "artifact %s has M0_baryon %.9g (%.2e relative). "
                          "The tag->artifact mapping is wrong; every M_c, R "
                          "and M below would be wrong with it."
                          % (ps.t, tag, msum, meta[tag]["artifact"], m0, rel))

    cen, r95, spin = {}, {}, {}
    for tag in (0, 1):
        sel = tags[tag]
        w = ps.m[sel]
        c = np.array([np.average(ps.x[sel], weights=w),
                      np.average(ps.y[sel], weights=w),
                      np.average(ps.z[sel], weights=w)])
        cen[tag] = c
        P = np.stack([ps.x[sel] - c[0], ps.y[sel] - c[1], ps.z[sel] - c[2]])
        r = np.sqrt(np.sum(P * P, axis=0))
        order = np.argsort(r)
        cm = np.cumsum(w[order])
        r95[tag] = float(r[order][min(np.searchsorted(cm, 0.95 * cm[-1]),
                                      r.size - 1)])
        vc = np.array([np.average(ps.vx[sel], weights=w),
                       np.average(ps.vy[sel], weights=w)])
        xp, yp = P[0], P[1]
        jz = float(np.sum(w * (xp * (ps.vy[sel] - vc[1])
                               - yp * (ps.vx[sel] - vc[0]))))
        izz = float(np.sum(w * (xp * xp + yp * yp)))
        spin[tag] = jz / izz if izz > 0 else float("nan")

    dvec = cen[1] - cen[0]
    d = float(np.linalg.norm(dvec))
    if not (d > 0.0):
        raise Refusal("t = %.3f: the two star centres coincide" % ps.t)
    n = dvec / d

    # -- contact detectors (all three evaluated, earliest wins downstream) ---
    sum_bar = meta[0]["Rbar"] + meta[1]["Rbar"]
    sum_areal = meta[0]["R_areal"] + meta[1]["R_areal"]
    contact_bar = d < contact_factor * sum_bar
    contact_r95 = d < (r95[0] + r95[1])

    out = {"t": ps.t, "d": d, "n": n.tolist(),
           "phi_orb": float(math.atan2(dvec[1], dvec[0])),
           "n_z": float(n[2]),
           "d_over_sum_Rbar": d / sum_bar,
           "d_over_sum_Rareal": d / sum_areal,
           "contact_Rbar": bool(contact_bar),
           "contact_r95": bool(contact_r95),
           "stars": {}}

    for tag in (0, 1):
        other = 1 - tag
        sel = tags[tag]
        w = ps.m[sel]
        c = cen[tag]
        P = np.stack([ps.x[sel] - c[0], ps.y[sel] - c[1], ps.z[sel] - c[2]])
        Q = quadrupole(P, w)

        M_c = meta[other]["M_grav"]
        M_self = meta[tag]["M_grav"]
        E = tidal_field(n, M_c, d)

        pr_areal = project_k2(Q, E, meta[tag]["R_areal"])
        pr_bar = project_k2(Q, E, meta[tag]["Rbar"])
        Qnn = float(n @ Q @ n)
        sigma = qnn_noise_floor(P, w, n)
        snr = abs(Qnn) / sigma if sigma > 0 else float("inf")

        # R-free deformability, eq. (D5)
        lam = 0.5 * Qnn * d ** 3 / (M_c * M_self ** 5)

        # sensitivity: energy-like weight m(1+u)
        k2_u = None
        if ps.u is not None:
            wu = w * (1.0 + ps.u[sel])
            k2_u = project_k2(quadrupole(P, wu), E, meta[tag]["R_areal"])["k2"]

        # sensitivity: include the centrifugal field of the measured spin
        Erot = centrifugal_field(spin[tag])
        Etot = E + Erot
        k2_spin = project_k2(Q, Etot, meta[tag]["R_areal"])["k2"]
        spin_ratio = spin[tag] ** 2 * d ** 3 / (3.0 * M_c)

        # cross-contamination: mass closer to the companion's centre than ours
        rs = np.sqrt(np.sum(P * P, axis=0))
        ro = np.sqrt((ps.x[sel] - cen[other][0]) ** 2
                     + (ps.y[sel] - cen[other][1]) ** 2
                     + (ps.z[sel] - cen[other][2]) ** 2)
        cross = float(np.sum(w[ro < rs]) / np.sum(w))

        unbound = None
        if ps.eps is not None:
            unbound = float(np.sum(w[ps.eps[sel] > reader.EPS_UNBOUND])
                            / np.sum(w))

        # noise propagated into the reported quantities (same linear map)
        sig_k2_areal = 0.75 * sigma * d ** 3 / (M_c * meta[tag]["R_areal"] ** 5)
        sig_lam = 0.5 * sigma * d ** 3 / (M_c * M_self ** 5)

        out["stars"][tag] = {
            "label": meta[tag]["label"],
            "Q": Q.tolist(), "Q_nn": Qnn,
            "sigma_Qnn": sigma, "snr": snr,
            "sigma_k2_areal": sig_k2_areal, "sigma_Lambda": sig_lam,
            "k2_areal": pr_areal["k2"], "k2_bar": pr_bar["k2"],
            "Lambda": float(lam),
            "residual_frac": pr_areal["residual_frac"],
            "cos_align": pr_areal["cos_align"],
            "lag_deg": inplane_lag_deg(Q, n),
            "k2_energy_weight": k2_u,
            "k2_spin_corrected": k2_spin,
            "omega_spin": spin[tag], "spin_ratio": spin_ratio,
            "r95": r95[tag], "cross_frac": cross,
            "unbound_frac": unbound,
            "M_companion": M_c, "M_self": M_self,
            "R_areal": meta[tag]["R_areal"], "Rbar": meta[tag]["Rbar"],
        }
    return out


# ---------------------------------------------------------------------------
# Series helpers
# ---------------------------------------------------------------------------
def _ring_period(t, y, sigma):
    """(period, n_zero_crossings, rms_residual) of the oscillation in y(t)
    about a quadratic detrend.

    period is None when fewer than 2 crossings exist -- the window is then not
    known to span a full cycle, which is itself the answer -- OR when the
    residual RMS does not exceed the propagated measurement noise `sigma`.
    Without that second guard a perfectly constant series would have its
    ROUNDOFF sign flips counted as a ringing and produce a nonsense omega_f,
    which the adiabaticity ratio divides by."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    if t.size < 6:
        return None, 0, float("nan")
    coef = np.polyfit(t - t.mean(), y, 2)
    r = y - np.polyval(coef, t - t.mean())
    rms = float(np.sqrt(np.mean(r * r)))
    s = np.sign(r)
    nz = int(np.sum(s[:-1] * s[1:] < 0))
    if nz < 2 or not (rms > sigma):
        return None, nz, rms
    return float(2.0 * (t[-1] - t[0]) / nz), nz, rms


def _trend(t, y):
    """(slope, span) of a least-squares line."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    tm = t.mean()
    sxx = float(np.sum((t - tm) ** 2))
    if sxx <= 0:
        return 0.0, 0.0
    return float(np.sum((t - tm) * (y - y.mean())) / sxx), float(t[-1] - t[0])


def plateau_verdict(t, k2, period, period_source):
    """Sec. 6.  Returns a dict; `k2_plateau` is None unless PLATEAU.

    `period` is the timescale the window must cover for its mean to be a
    cycle average: the MEASURED ring period when the ringing rises above the
    propagated noise, otherwise the f-mode proxy period 2 pi sqrt(R^3/M).
    `period_source` names which, and the name is carried into the reasons."""
    t = np.asarray(t, float)
    k2 = np.asarray(k2, float)
    mean = float(np.mean(k2))
    std = float(np.std(k2, ddof=1)) if k2.size > 1 else float("inf")
    rel = std / abs(mean) if mean != 0 else float("inf")
    slope, span = _trend(t, k2)
    trend_frac = abs(slope * span / mean) if mean != 0 else float("inf")
    covers = span / period if period and period > 0 else None
    reasons = []
    ok = True
    if rel >= PLATEAU_SCATTER:
        ok = False
        reasons.append("relative scatter %.3f >= %.2f" % (rel, PLATEAU_SCATTER))
    if trend_frac >= PLATEAU_TREND:
        ok = False
        reasons.append("|trend x span| / |mean| = %.3f >= %.2f"
                       % (trend_frac, PLATEAU_TREND))
    if covers is None:
        ok = False
        reasons.append("no oscillation timescale could be formed, so it is "
                       "unknown whether the window mean is a cycle average")
    elif covers < 1.0:
        ok = False
        reasons.append("the window spans only %.2f x the %s (%.1f code units) "
                       "so its mean is NOT a cycle average of the "
                       "superposition-excited ringing"
                       % (covers, period_source, period))
    return {"verdict": "PLATEAU" if ok else "NO_PLATEAU",
            "mean": mean, "std": std, "rel_scatter": rel,
            "min": float(np.min(k2)), "max": float(np.max(k2)),
            "trend_per_unit_t": slope, "trend_frac_over_window": trend_frac,
            "period_used": period, "period_source": period_source,
            "window_over_period": covers,
            "k2_plateau": mean if ok else None,
            "reasons": reasons,
            "rule": ("PLATEAU iff rel_scatter < %.2f and trend_frac < %.2f and "
                     "the window spans at least one oscillation period "
                     "(measured ring if it rises above the noise, else the "
                     "f-mode proxy period 2 pi sqrt(R^3/M))"
                     % (PLATEAU_SCATTER, PLATEAU_TREND))}


def adiabaticity(A_orb, A_rad, lag_deg):
    """Sec. 3's pre-registered verdict rule."""
    worst = max(A_orb, A_rad)
    lag = abs(lag_deg)
    if worst < ADIAB_STRICT and lag < LAG_MAX_DEG:
        v = "ADIABATIC"
    elif worst < ADIAB_MARGINAL and lag < LAG_MAX_DEG:
        v = "MARGINAL"
    else:
        v = "NON_ADIABATIC"
    return v


# ---------------------------------------------------------------------------
# Whole-run analysis
# ---------------------------------------------------------------------------
def analyze_run(rundir, tmin=None, tmax=None, stride=1, star_a=None,
                star_b=None, contact_factor=CONTACT_FACTOR,
                transient_dyn=TRANSIENT_DYN, snr_min=SNR_MIN,
                min_snapshots=MIN_SNAPSHOTS, psets=None, meta=None):
    """Measure k2(t) / Lambda(t) for both stars over the pre-contact window.

    `psets` / `meta` let a driver (and the selftest) inject synthetic data
    through the identical code path.
    """
    if meta is None:
        meta = star_metadata(rundir, star_a, star_b)

    # ---- pre-registered default tmin (Sec. 5) -----------------------------
    t_dyn = max(meta[0]["t_dyn_areal"], meta[1]["t_dyn_areal"])

    if psets is None:
        paths = reader.find_snapshots(rundir)
        if not paths:
            raise Refusal("no snapshots found in %s" % rundir)
        times = [reader.read_snapshot_header(p)["t"] for p in paths]
        t_first = float(times[0])
        auto_tmin = t_first + transient_dyn * t_dyn
        use_tmin = float(tmin) if tmin is not None else auto_tmin
        raw = []
        streak = 0
        for p, tt in list(zip(paths, times))[::max(1, stride)]:
            if tmax is not None and tt > tmax:
                break
            s = reader.read_snapshot(p)
            try:
                eps = reader.read_eps_sidecar(p, n=s.N, t=s.t)
            except ValueError as exc:
                raise Refusal("eps sidecar refused pairing: %s" % exc)
            raw.append(pset_from_snapshot(s, eps=eps))
            # stop reading well past contact: nothing beyond is usable
            mm = measure_snapshot(raw[-1], meta, contact_factor)
            streak = streak + 1 if (mm["contact_Rbar"] or mm["contact_r95"]) else 0
            if streak >= 3 and tt > use_tmin:
                break
        t_first = float(raw[0].t)
    else:
        raw = list(psets)
        t_first = float(raw[0].t)
        auto_tmin = t_first + transient_dyn * t_dyn
        use_tmin = float(tmin) if tmin is not None else auto_tmin

    meas = [measure_snapshot(ps, meta, contact_factor) for ps in raw]
    if not meas:
        raise Refusal("no snapshots to measure in %s" % rundir)

    # ---- known-zero calibration on the FIRST snapshot ---------------------
    ref = meas[0]
    ref_cal = {}
    for tag in (0, 1):
        st = ref["stars"][tag]
        ref_cal[meta[tag]["label"]] = {
            "t": ref["t"], "Q_nn": st["Q_nn"], "sigma_Qnn": st["sigma_Qnn"],
            "snr": st["snr"], "k2_areal_equivalent": st["k2_areal"],
            "conservatism_factor": (st["sigma_Qnn"] / abs(st["Q_nn"])
                                    if st["Q_nn"] else float("inf")),
        }
        if st["snr"] > snr_min:
            raise Refusal(
                "the first snapshot (t = %.3f) is supposed to be a "
                "SUPERPOSITION of two spherical stars, i.e. a known zero, but "
                "star %s has |Q_nn| = %.4g at %.1f sigma (> %.1f). Either the "
                "initial data is not spherical or the noise floor is not a "
                "floor; refusing to calibrate on it."
                % (ref["t"], meta[tag]["label"], st["Q_nn"], st["snr"], snr_min))

    # ---- orbital kinematics over the whole loaded series -------------------
    t_all = np.array([m["t"] for m in meas])
    d_all = np.array([m["d"] for m in meas])
    phi = np.unwrap(np.array([m["phi_orb"] for m in meas]))
    if t_all.size >= 2:
        om_orb = np.abs(np.gradient(phi, t_all))
        dlnd = np.abs(np.gradient(d_all, t_all) / d_all)
    else:
        om_orb = np.full(t_all.size, np.nan)
        dlnd = np.full(t_all.size, np.nan)
    for i, m in enumerate(meas):
        m["omega_orb"] = float(om_orb[i])
        m["dlnd_dt"] = float(dlnd[i])

    # ---- window selection, with an audit trail of every exclusion ---------
    excl = {"transient": [], "contact_Rbar": [], "contact_r95": [],
            "cross": [], "unbound": [], "noise_floor": [], "tmax": [],
            "out_of_plane": []}
    keep = []
    for m in meas:
        why = None
        if m["t"] < use_tmin:
            why = "transient"
        elif tmax is not None and m["t"] > tmax:
            why = "tmax"
        elif abs(m["n_z"]) > 0.05:
            why = "out_of_plane"
        elif m["contact_Rbar"]:
            why = "contact_Rbar"
        elif m["contact_r95"]:
            why = "contact_r95"
        elif max(m["stars"][0]["cross_frac"], m["stars"][1]["cross_frac"]) > CROSS_MAX:
            why = "cross"
        elif any(m["stars"][tg]["unbound_frac"] is not None
                 and m["stars"][tg]["unbound_frac"] > UNBOUND_MAX for tg in (0, 1)):
            why = "unbound"
        if why is None:
            keep.append(m)
        else:
            excl[why].append(m["t"])

    if len(keep) < min_snapshots:
        raise Refusal(
            "only %d evaluable snapshots in the window (need %d). "
            "Excluded: %s. tmin used = %.3f (%s), contact_factor = %.2f."
            % (len(keep), min_snapshots,
               "; ".join("%s %d (t %.1f..%.1f)" % (k, len(v), v[0], v[-1])
                         for k, v in excl.items() if v) or "nothing",
               use_tmin, "caller --tmin" if tmin is not None
               else "auto = t_first + %.1f x t_dyn" % transient_dyn,
               contact_factor))

    tk_geom = np.array([m["t"] for m in keep])

    # ---- per-star window statistics ---------------------------------------
    # The noise floor is applied PER STAR: one star being unmeasurable (a
    # near-spherical companion) must not delete the other star's window.
    per_star = {}
    keep_star = {}
    for tag in (0, 1):
        lab = meta[tag]["label"]
        kept = [m for m in keep if m["stars"][tag]["snr"] > snr_min]
        keep_star[lab] = kept
        excl["noise_floor"].extend(m["t"] for m in keep
                                   if m["stars"][tag]["snr"] <= snr_min)
        if len(kept) < min_snapshots:
            per_star[lab] = {
                "tag": tag, "status": "NOT_EVALUABLE",
                "artifact": meta[tag]["artifact"], "eos": meta[tag]["eos"],
                "reason": ("only %d of %d geometrically-usable snapshots have "
                           "|Q_nn| above %.1f x the discreteness floor "
                           "(eq. D6); %d are required"
                           % (len(kept), len(keep), snr_min, min_snapshots)),
                "label": "NOT_EVALUABLE (below noise floor)",
                "flags": [], "series": [],
            }
            continue
        tk = np.array([m["t"] for m in kept])
        k2 = np.array([m["stars"][tag]["k2_areal"] for m in kept])
        k2b = np.array([m["stars"][tag]["k2_bar"] for m in kept])
        lam = np.array([m["stars"][tag]["Lambda"] for m in kept])
        lag = np.array([m["stars"][tag]["lag_deg"] for m in kept])
        res = np.array([m["stars"][tag]["residual_frac"] for m in kept])
        snr = np.array([m["stars"][tag]["snr"] for m in kept])
        spinr = np.array([m["stars"][tag]["spin_ratio"] for m in kept])
        k2s = np.array([m["stars"][tag]["k2_spin_corrected"] for m in kept])
        k2u = [m["stars"][tag]["k2_energy_weight"] for m in kept]

        sig_k2 = np.array([m["stars"][tag]["sigma_k2_areal"] for m in kept])
        ring, nz, ring_rms = _ring_period(tk, k2, float(np.mean(sig_k2)))
        om_f_proxy = meta[tag]["omega_dyn_areal"]
        if ring is not None:
            period, psrc = ring, "measured ring period"
        else:
            period = 2.0 * math.pi / om_f_proxy
            psrc = ("f-mode PROXY period 2 pi sqrt(R_areal^3/M) (the ringing "
                    "did not rise above the conservative noise floor: %d zero "
                    "crossings, residual rms %.4g vs mean noise %.4g)"
                    % (nz, ring_rms, float(np.mean(sig_k2))))
        pl = plateau_verdict(tk, k2, period, psrc)
        plb = plateau_verdict(tk, k2b, period, psrc)
        pll = plateau_verdict(tk, lam, period, psrc)

        if ring is not None:
            om_f = 2.0 * math.pi / ring
            src = ("measured (ring period %.2f code units, %d zero crossings, "
                   "residual rms %.4g vs mean noise %.4g)"
                   % (ring, nz, ring_rms, float(np.mean(sig_k2))))
        else:
            om_f = om_f_proxy
            src = ("proxy sqrt(M/R_areal^3) = %.5f (no significant ring: %d "
                   "zero crossings, residual rms %.4g vs mean noise %.4g). A "
                   "real f-mode is ~1.2-2x higher than this proxy, so "
                   "A_orb/A_rad below are OVERestimates"
                   % (om_f_proxy, nz, ring_rms, float(np.mean(sig_k2))))
        A_orb = float(np.max(2.0 * np.array([m["omega_orb"] for m in kept]) / om_f))
        A_rad = float(np.max(np.array([m["dlnd_dt"] for m in kept]) / om_f))
        verdict = adiabaticity(A_orb, A_rad, float(np.max(np.abs(lag))))

        flags = []
        if float(np.max(np.abs(spinr))) > SPIN_RATIO_MAX:
            flags.append("SPIN_CONTAMINATED(max spin/tidal field ratio %.3f > %.2f)"
                         % (float(np.max(np.abs(spinr))), SPIN_RATIO_MAX))
        if float(np.max(np.abs(lag))) > LAG_MAX_DEG:
            flags.append("MISALIGNED(max |lag| %.1f deg > %.0f; the bulge does "
                         "not track the separation axis, so Q is not a static "
                         "response)" % (float(np.max(np.abs(lag))), LAG_MAX_DEG))
        if float(np.min(snr)) < 10.0:
            flags.append("LOW_SNR(min |Q_nn|/sigma = %.1f)" % float(np.min(snr)))
        wsys = None
        if all(v is not None for v in k2u):
            k2u = np.array(k2u, float)
            wsys = float(np.mean(np.abs(k2u - k2) / np.abs(k2)))

        per_star[lab] = {
            "tag": tag, "status": "EVALUABLE",
            "n_snapshots": int(tk.size),
            "t_start": float(tk[0]), "t_end": float(tk[-1]),
            "artifact": meta[tag]["artifact"], "eos": meta[tag]["eos"],
            "M_grav": meta[tag]["M_grav"], "M0_baryon": meta[tag]["M0_baryon"],
            "R_areal": meta[tag]["R_areal"], "Rbar": meta[tag]["Rbar"],
            "M_over_R_areal": meta[tag]["M_grav"] / meta[tag]["R_areal"],
            "companion_M_grav": meta[1 - tag]["M_grav"],
            "k2_areal": pl, "k2_bar": plb, "Lambda": pll,
            "k2_bar_over_k2_areal": (meta[tag]["R_areal"] / meta[tag]["Rbar"]) ** 5,
            "adiabaticity": {
                "A_orb_max": A_orb, "A_rad_max": A_rad,
                "omega_f_used": om_f, "omega_f_source": src,
                "omega_f_proxy_areal": om_f_proxy,
                "omega_f_proxy_bar": meta[tag]["omega_dyn_bar"],
                "max_abs_lag_deg": float(np.max(np.abs(lag))),
                "mean_lag_deg": float(np.mean(lag)),
                "verdict": verdict,
                "rule": ("ADIABATIC iff max(A_orb, A_rad) < %.2f and "
                         "max|lag| < %.0f deg; MARGINAL iff < %.2f and "
                         "< %.0f deg; else NON_ADIABATIC"
                         % (ADIAB_STRICT, LAG_MAX_DEG, ADIAB_MARGINAL, LAG_MAX_DEG)),
            },
            "systematics": {
                "mean_residual_frac": float(np.mean(res)),
                "max_residual_frac": float(np.max(res)),
                "mean_spin_ratio": float(np.mean(spinr)),
                "max_spin_ratio": float(np.max(np.abs(spinr))),
                "k2_spin_corrected_mean": float(np.mean(k2s)),
                "energy_weight_systematic": wsys,
                "finite_size_R_over_d_sq_max": float(np.max(
                    (meta[tag]["R_areal"] / np.array([m["d"] for m in kept])) ** 2)),
                "min_snr": float(np.min(snr)),
            },
            "flags": flags,
            "label": "%s / %s" % (verdict, pl["verdict"]),
        }

    if all(st.get("status") == "NOT_EVALUABLE" for st in per_star.values()):
        raise Refusal(
            "neither star has a measurable induced quadrupole in the window "
            "t = [%.3f, %.3f] (%d geometrically-usable snapshots): %s"
            % (tk_geom[0], tk_geom[-1], len(keep),
               "; ".join("%s -- %s" % (k, v["reason"]) for k, v in per_star.items())))

    return {
        "run": os.path.basename(os.path.normpath(rundir)),
        "meta": meta,
        "meas": meas, "keep": keep, "t_keep": tk_geom,
        "keep_star": keep_star,
        "tmin_used": use_tmin, "tmin_source": ("caller --tmin" if tmin is not None
                                               else "auto = t_first + %.1f x t_dyn (%.3f)"
                                               % (transient_dyn, auto_tmin)),
        "tmax": tmax, "t_first": t_first, "t_dyn_max": t_dyn,
        "excluded": excl, "reference_calibration": ref_cal,
        "per_star": per_star, "snr_min": snr_min,
        "contact_factor": contact_factor, "stride": stride,
    }


# ---------------------------------------------------------------------------
# Printing / JSON
# ---------------------------------------------------------------------------
def print_result(res):
    meta = res["meta"]
    print("run            : %s" % res["run"])
    for tag in (0, 1):
        m = meta[tag]
        print("star %s         : %s  (%s)  M_grav %.6f  M0 %.6f  "
              "R_areal %.4f (%.3f km)  Rbar %.4f  M/R %.4f"
              % (m["label"], os.path.basename(m["artifact"]), m["eos"],
                 m["M_grav"], m["M0_baryon"], m["R_areal"],
                 m["R_areal"] * KM_PER_CODE, m["Rbar"],
                 m["M_grav"] / m["R_areal"]))
    print("tmin           : %.3f  (%s); t_dyn_max = %.3f code units"
          % (res["tmin_used"], res["tmin_source"], res["t_dyn_max"]))
    print("excluded       : %s"
          % ("; ".join("%s %d snapshots (t %.1f..%.1f)"
                       % (k, len(v), min(v), max(v))
                       for k, v in res["excluded"].items() if v) or "nothing"))
    tk = res["t_keep"]
    print("geometric window: t = [%.3f, %.3f], %d snapshots, mean cadence "
          "%.3f code units (%.4f ms), stride %d  (the noise floor is then "
          "applied PER STAR)"
          % (tk[0], tk[-1], tk.size,
             float(np.mean(np.diff(tk))) if tk.size > 1 else float("nan"),
             float(np.mean(np.diff(tk))) * T0_MS if tk.size > 1 else float("nan"),
             res["stride"]))
    print("noise floor    : closed-form bootstrap sigma of Q_nn, eq. (D6); a "
          "snapshot needs |Q_nn| > %.1f sigma" % res["snr_min"])
    for lab, c in res["reference_calibration"].items():
        print("  known-zero calibration, star %s at t = %.3f (superposed "
              "SPHERICAL stars): |Q_nn| = %.4g, sigma = %.4g, %.2f sigma "
              "(k2-equivalent %.5f); floor is %.1fx conservative"
              % (lab, c["t"], c["Q_nn"], c["sigma_Qnn"], c["snr"],
                 c["k2_areal_equivalent"], c["conservatism_factor"]))
    print()

    for lab in sorted(res["per_star"]):
        st = res["per_star"][lab]
        tag = st["tag"]
        print("=== star %s (%s, %s) ===" % (lab, os.path.basename(st["artifact"]), st["eos"]))
        if st.get("status") == "NOT_EVALUABLE":
            print("  NOT_EVALUABLE: %s" % st["reason"])
            print()
            continue
        print("  window       : t = [%.3f, %.3f], %d snapshots above the floor"
              % (st["t_start"], st["t_end"], st["n_snapshots"]))
        print("  %8s %8s %7s %9s %6s %8s %9s %9s %9s %8s"
              % ("t", "d", "d/sumR", "Q_nn", "SNR", "lag[deg]",
                 "k2(areal)", "k2(Rbar)", "Lambda", "resid"))
        for m in res["keep_star"][lab]:
            s = m["stars"][tag]
            print("  %8.2f %8.3f %7.3f %9.4f %6.1f %8.2f %9.5f %9.5f %9.1f %8.3f"
                  % (m["t"], m["d"], m["d_over_sum_Rbar"], s["Q_nn"], s["snr"],
                     s["lag_deg"], s["k2_areal"], s["k2_bar"], s["Lambda"],
                     s["residual_frac"]))
        ad = st["adiabaticity"]
        print("  adiabaticity : A_orb = 2 omega_orb / omega_f = %.3f (max), "
              "A_rad = |dlnd/dt| / omega_f = %.3f (max), max|lag| = %.1f deg"
              % (ad["A_orb_max"], ad["A_rad_max"], ad["max_abs_lag_deg"]))
        print("                 omega_f = %.5f, source: %s"
              % (ad["omega_f_used"], ad["omega_f_source"]))
        print("                 %s   [%s]" % (ad["verdict"], ad["rule"]))
        for key, conv in (("k2_areal", "R = R_areal = %.4f" % st["R_areal"]),
                          ("k2_bar", "R = Rbar = %.4f" % st["Rbar"]),
                          ("Lambda", "R-FREE (eq. D5)")):
            p = st[key]
            head = ("%.5f" % p["k2_plateau"]) if p["k2_plateau"] is not None \
                else "REFUSED (no plateau)"
            print("  %-9s (%s): window mean %.5g, std %.3g (%.1f%%), range "
                  "[%.5g, %.5g], trend %.1f%% over the window, window/period "
                  "%.2f -> %s ; single number: %s"
                  % (key, conv, p["mean"], p["std"], 100 * p["rel_scatter"],
                     p["min"], p["max"], 100 * p["trend_frac_over_window"],
                     p["window_over_period"] if p["window_over_period"] else float("nan"),
                     p["verdict"], head))
            for r in p["reasons"]:
                print("      NO_PLATEAU because: %s" % r)
        sy = st["systematics"]
        print("  systematics  : mean residual %.3f, max spin/tidal ratio %.3f, "
              "(R/d)^2 max %.3f, min SNR %.1f, k2(Rbar)/k2(areal) = %.2f"
              % (sy["mean_residual_frac"], sy["max_spin_ratio"],
                 sy["finite_size_R_over_d_sq_max"], sy["min_snr"],
                 st["k2_bar_over_k2_areal"]))
        if sy["energy_weight_systematic"] is not None:
            print("                 energy-weight m(1+u) shifts k2 by %.1f%% "
                  "on average" % (100 * sy["energy_weight_systematic"]))
        print("                 spin-corrected k2(areal) mean = %.5f "
              "(vs %.5f uncorrected)"
              % (sy["k2_spin_corrected_mean"], st["k2_areal"]["mean"]))
        for f in st["flags"]:
            print("  FLAG         : %s" % f)
        print("  LABEL        : %s" % st["label"])
        print()


def result_json(res):
    out = {
        "tool": "tools/tidal_love_measure.py",
        "run": res["run"],
        "definition": "Q_ij = -(2/3) k2 R^5 E_ij ; k2 = -3 (Q:E) / (2 R^5 (E:E))"
                      " (least-squares projection, eq. D2). With a point-mass "
                      "companion this is identically k2 = (3/4) Q_nn d^3 / "
                      "(M_c R^5) because E spans only {delta, n n} and Q is "
                      "traceless -- the other components of Q enter ONLY "
                      "through residual_frac and lag_deg.",
        "Lambda_definition": "Lambda = (2/3) k2 (R/M)^5 = (1/2) Q_nn d^3 / "
                             "(M_c M^5); the radius cancels, so Lambda is "
                             "free of the R convention and is the headline.",
        "R_conventions": {
            "k2_areal": "R = R_areal from the .xstar.json sidecar (isolated "
                        "TOV areal radius; the literature convention). NOT a "
                        "coordinate radius of this simulation.",
            "k2_bar": "R = Rbar, the isotropic/conformal coordinate radius, "
                      "which is the radius the snapshot coordinates use.",
        },
        "quadrupole_weight": "particle REST masses m_a (sum = M0_baryon, "
                             "verified against the artifact sidecar); NOT an "
                             "energy density, NOT psi^6-weighted. See "
                             "systematics.energy_weight_systematic.",
        "window": {
            "tmin_used": res["tmin_used"], "tmin_source": res["tmin_source"],
            "tmax": res["tmax"], "t_first": res["t_first"],
            "t_dyn_max_code": res["t_dyn_max"],
            "n_snapshots_geometric": int(res["t_keep"].size),
            "t_start": float(res["t_keep"][0]), "t_end": float(res["t_keep"][-1]),
            "stride": res["stride"], "contact_factor": res["contact_factor"],
            "snr_min": res["snr_min"],
        },
        "excluded": {k: {"n": len(v), "t_first": v[0], "t_last": v[-1]}
                     for k, v in res["excluded"].items() if v},
        "noise": {
            "estimator": "closed-form bootstrap sigma of Q_nn, eq. (D6): "
                         "sqrt(N Var_emp(g)), g_a = m_a[(n.y_a)^2 - r_a^2/3]. "
                         "Deterministic; Poisson-conservative for an SPH glass.",
            "reference_zero_calibration": res["reference_calibration"],
        },
        "stars": {},
    }
    for lab, st in res["per_star"].items():
        tag = st["tag"]
        if st.get("status") == "NOT_EVALUABLE":
            out["stars"][lab] = dict(st)
            continue
        series = [{
            "t": m["t"], "d": m["d"],
            "d_over_sum_Rbar": m["d_over_sum_Rbar"],
            "d_over_sum_Rareal": m["d_over_sum_Rareal"],
            "omega_orb": m["omega_orb"], "dlnd_dt": m["dlnd_dt"],
            "Q_nn": m["stars"][tag]["Q_nn"],
            "sigma_Qnn": m["stars"][tag]["sigma_Qnn"],
            "snr": m["stars"][tag]["snr"],
            "k2_areal": m["stars"][tag]["k2_areal"],
            "k2_bar": m["stars"][tag]["k2_bar"],
            "Lambda": m["stars"][tag]["Lambda"],
            "lag_deg": m["stars"][tag]["lag_deg"],
            "residual_frac": m["stars"][tag]["residual_frac"],
            "spin_ratio": m["stars"][tag]["spin_ratio"],
            "omega_spin": m["stars"][tag]["omega_spin"],
            "cross_frac": m["stars"][tag]["cross_frac"],
            "unbound_frac": m["stars"][tag]["unbound_frac"],
        } for m in res["keep_star"][lab]]
        d = dict(st)
        d["series"] = series
        out["stars"][lab] = d
    out["label"] = " ; ".join("%s: %s" % (lab, res["per_star"][lab]["label"])
                              for lab in sorted(res["per_star"]))
    return out


# ---------------------------------------------------------------------------
# Selftest
# ---------------------------------------------------------------------------
def _report(name, ok, detail):
    print("[%s] %s -- %s" % ("PASS" if ok else "FAIL", name, detail))
    return bool(ok)


def _whitened_ball(n, R, M, seed):
    """A uniform ball of n equal-mass particles whose second-moment tensor is
    EXACTLY (R^2/5) I -- so any subsequent linear map has an analytically
    known quadrupole, and the selftest tolerance is roundoff, not sampling."""
    rng = np.random.default_rng(seed)
    u = rng.random(n)
    r = R * u ** (1.0 / 3.0)
    ct = 2 * rng.random(n) - 1
    st = np.sqrt(1 - ct * ct)
    ph = 2 * np.pi * rng.random(n)
    P = np.stack([r * st * np.cos(ph), r * st * np.sin(ph), r * ct])
    w = np.full(n, M / n)
    P = P - (P * w).sum(axis=1, keepdims=True) / M          # exact centring
    S = np.einsum("a,ia,ja->ij", w, P, P) / M
    ev, evec = np.linalg.eigh(S)
    P = math.sqrt(R * R / 5.0) * (evec @ np.diag(ev ** -0.5) @ evec.T) @ P
    return P, w


def _ellipsoid(n, R, M, a, b, c, seed, rot=None):
    """Whitened ball mapped to semi-axes (a, b, c), optionally rotated.
    Analytic second moments: sum w y_i y_j = (M/5) diag(a^2, b^2, c^2)."""
    P, w = _whitened_ball(n, R, M, seed)
    P = np.diag([a / R, b / R, c / R]) @ P
    if rot is not None:
        P = rot @ P
    return P, w


def _rotz(deg):
    t = math.radians(deg)
    return np.array([[math.cos(t), -math.sin(t), 0.0],
                     [math.sin(t), math.cos(t), 0.0],
                     [0.0, 0.0, 1.0]])


def _synthetic_pset(t, PA, wA, cA, PB, wB, cB, vA=(0, 0, 0), vB=(0, 0, 0)):
    x = np.concatenate([PA[0] + cA[0], PB[0] + cB[0]])
    y = np.concatenate([PA[1] + cA[1], PB[1] + cB[1]])
    z = np.concatenate([PA[2] + cA[2], PB[2] + cB[2]])
    vx = np.concatenate([np.full(wA.size, vA[0]), np.full(wB.size, vB[0])])
    vy = np.concatenate([np.full(wA.size, vA[1]), np.full(wB.size, vB[1])])
    vz = np.concatenate([np.full(wA.size, vA[2]), np.full(wB.size, vB[2])])
    m = np.concatenate([wA, wB])
    star = np.concatenate([np.zeros(wA.size, np.uint8), np.ones(wB.size, np.uint8)])
    return PSet(t, x, y, z, vx, vy, vz, m, star)


def _fake_meta(M_grav, M0, R_areal, Rbar):
    meta = {}
    for tag, lab in ((0, "A"), (1, "B")):
        meta[tag] = {"artifact": "synthetic_%s" % lab, "sidecar": "-",
                     "M_grav": M_grav, "M0_baryon": M0, "R_areal": R_areal,
                     "Rbar": Rbar, "eos": "synthetic", "rhoc": None,
                     "label": lab}
        meta[tag]["t_dyn_areal"] = math.sqrt(R_areal ** 3 / M_grav)
        meta[tag]["t_dyn_bar"] = math.sqrt(Rbar ** 3 / M_grav)
        meta[tag]["omega_dyn_areal"] = 1.0 / meta[tag]["t_dyn_areal"]
        meta[tag]["omega_dyn_bar"] = 1.0 / meta[tag]["t_dyn_bar"]
    return meta


def selftest():
    print("tidal_love_measure selftest -- tolerances are pre-registered in the "
          "module docstring; exit 0 only if every arm passes")
    ok_all = True
    N, R, M, Mg = 4000, 6.0, 1.6, 1.35
    Rbar = 5.0
    meta = _fake_meta(Mg, M, R, Rbar)

    # ---- arm 0: the projection is frame-covariant -------------------------
    rng = np.random.default_rng(5)
    Qr = rng.normal(size=(3, 3))
    Qr = 0.5 * (Qr + Qr.T)
    Qr -= np.eye(3) * np.trace(Qr) / 3
    nvec = rng.normal(size=3)
    nvec /= np.linalg.norm(nvec)
    Er = tidal_field(nvec, 1.3, 11.0)
    k_lab = project_k2(Qr, Er, R)["k2"]
    Arot, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    if np.linalg.det(Arot) < 0:
        Arot[:, 0] *= -1
    k_rot = project_k2(Arot @ Qr @ Arot.T, Arot @ Er @ Arot.T, R)["k2"]
    ok_all &= _report("projection is rotation-covariant",
                      abs(k_rot - k_lab) < 1e-12 * max(1.0, abs(k_lab)),
                      "k2 lab %.12g vs randomly-rotated frame %.12g "
                      "(|diff| %.2e)" % (k_lab, k_rot, abs(k_rot - k_lab)))

    # ---- arm A: analytically known ellipsoid, known k2 ---------------------
    # Truth by an INDEPENDENT route: analytic ellipsoid moments + the
    # single-component relation Q_nn = -(2/3) k2 R^5 E_nn, E_nn = -2 M_c/d^3.
    # The tool instead sums over particles and contracts full tensors.
    d, a, b = 40.0, 6.6, 5.7
    Q_true_nn = (M / 5.0) * (2.0 / 3.0) * (a * a - b * b)   # along the a-axis
    k2_true = 0.75 * Q_true_nn * d ** 3 / (Mg * R ** 5)
    lam_true = 0.5 * Q_true_nn * d ** 3 / (Mg * Mg ** 5)
    for azim in (0.0, 37.0):
        rot = _rotz(azim)
        nhat = rot @ np.array([1.0, 0.0, 0.0])
        PA, wA = _ellipsoid(N, R, M, a, b, b, seed=11, rot=rot)
        PB, wB = _whitened_ball(N, R, M, seed=12)
        ps = _synthetic_pset(0.0, PA, wA, np.zeros(3), PB, wB, d * nhat)
        mm = measure_snapshot(ps, meta)
        st = mm["stars"][0]
        e1 = abs(st["k2_areal"] / k2_true - 1.0)
        e2 = abs(st["Lambda"] / lam_true - 1.0)
        ok_all &= _report("known ellipsoid at azimuth %.0f deg: k2 and Lambda "
                          "recovered to 1e-9" % azim,
                          e1 < 1e-9 and e2 < 1e-9 and abs(st["lag_deg"]) < 1e-6,
                          "k2 %.10f vs truth %.10f (rel %.2e); Lambda %.4f vs "
                          "%.4f (rel %.2e); lag %.2e deg; residual_frac %.2e"
                          % (st["k2_areal"], k2_true, e1, st["Lambda"],
                             lam_true, e2, st["lag_deg"], st["residual_frac"]))

    # ---- arm B: CONTROL -- a spherical star must be NOT_EVALUABLE ----------
    PA, wA = _whitened_ball(N, R, M, seed=21)
    rngb = np.random.default_rng(99)
    # a plain (unwhitened) uniform ball: exactly spherical in truth, with the
    # honest discreteness scatter of a real particle realisation
    u = rngb.random(N)
    r = R * u ** (1.0 / 3.0)
    ct = 2 * rngb.random(N) - 1
    stt = np.sqrt(1 - ct * ct)
    ph = 2 * np.pi * rngb.random(N)
    PS = np.stack([r * stt * np.cos(ph), r * stt * np.sin(ph), r * ct])
    wS = np.full(N, M / N)
    PS = PS - (PS * wS).sum(axis=1, keepdims=True) / M
    PB, wB = _whitened_ball(N, R, M, seed=22)
    ps = _synthetic_pset(0.0, PS, wS, np.zeros(3), PB, wB, np.array([d, 0, 0]))
    mm = measure_snapshot(ps, meta)
    st = mm["stars"][0]
    ok_all &= _report("spherical control: |Q_nn| is BELOW the noise floor "
                      "(NOT_EVALUABLE, not a number)",
                      st["snr"] <= SNR_MIN,
                      "|Q_nn| = %.4g, sigma = %.4g, SNR = %.2f (must be "
                      "<= %.1f); the k2 it would have printed is %.5f"
                      % (abs(st["Q_nn"]), st["sigma_Qnn"], st["snr"], SNR_MIN,
                         st["k2_areal"]))
    # and the window machinery must REFUSE a run made of such snapshots
    frames = [_synthetic_pset(tt, PS, wS, np.zeros(3), PB, wB,
                              np.array([d, 0, 0])) for tt in np.arange(0, 240, 12.0)]
    try:
        analyze_run("synthetic_sphere", psets=frames, meta=meta, tmin=0.0)
        refused, why = False, "no Refusal raised"
    except Refusal as exc:
        refused, why = True, str(exc)[:150]
    ok_all &= _report("spherical control: analyze_run REFUSES the whole run",
                      refused and "measurable induced quadrupole" in why, why)

    # ---- arm C: CONTROL THAT MUST BE DETECTED -- rotated deformation -------
    # A bulge at 45 deg to the separation axis. The projection MUST notice:
    # Q_nn(theta) / Q_nn(0) = (3 cos^2 theta - 1) / 2 = 0.25 at 45 deg, so a
    # tool that reported the projected number without flagging the
    # misalignment would publish a k2 four times too small as if it were fine.
    theta = 45.0
    PA, wA = _ellipsoid(N, R, M, a, b, b, seed=31, rot=_rotz(theta))
    PB, wB = _whitened_ball(N, R, M, seed=32)
    ps = _synthetic_pset(0.0, PA, wA, np.zeros(3), PB, wB, np.array([d, 0, 0]))
    mm = measure_snapshot(ps, meta)
    st = mm["stars"][0]
    ratio = st["k2_areal"] / k2_true
    expect = (3.0 * math.cos(math.radians(theta)) ** 2 - 1.0) / 2.0
    detected = (abs(abs(st["lag_deg"]) - theta) < 1e-6
                and st["residual_frac"] > 0.5
                and abs(ratio - expect) < 1e-9)
    ok_all &= _report("rotated-bulge control: the projection DETECTS the "
                      "misalignment", detected,
                      "lag = %.6f deg (truth %.1f), k2/k2_true = %.6f "
                      "(analytic (3cos^2-1)/2 = %.6f), residual_frac = %.3f "
                      "(> 0.5 required), cos_align = %.3f (would be -1 if "
                      "aligned)"
                      % (st["lag_deg"], theta, ratio, expect,
                         st["residual_frac"], st["cos_align"]))

    # ---- arm D: time series with a KNOWN constant k2 ----------------------
    # A slowly shrinking, slowly rotating orbit; at each time the star is the
    # exact ellipsoid whose Q equals -(2/3) k2_true R^5 E(t). Recovery must be
    # exact and the verdict must be ADIABATIC + PLATEAU.
    def series(k2_want, d0, d1, om, nfr, tspan, seed0, spherical_first=True):
        """Frames in which star A is EXACTLY the ellipsoid whose quadrupole
        satisfies (D1) with the given constant k2, while the orbit rotates at
        `om` and shrinks from d0 to d1.  The first frame is spherical, as a
        real `binary_superpose_hold` initial datum is, unless told otherwise."""
        frames = []
        ts = np.linspace(0.0, tspan, nfr)
        for i, tt in enumerate(ts):
            dd = d0 + (d1 - d0) * (tt / tspan)
            ang = math.degrees(om * tt)
            rot = _rotz(ang)
            nh = rot @ np.array([1.0, 0.0, 0.0])
            PBx, wBx = _whitened_ball(N, R, M, seed=900 + i)
            if i == 0 and spherical_first:
                PAx, wAx = _whitened_ball(N, R, M, seed=seed0)
            else:
                # want Q_nn = (4/3) k2 R^5 M_c/dd^3 = (M/5)(2/3)(a^2-b^2)
                target = (4.0 / 3.0) * k2_want * R ** 5 * Mg / dd ** 3
                diff = target * 15.0 / (2.0 * M)          # a^2 - b^2
                bb = math.sqrt(R * R - diff / 3.0)
                aa = math.sqrt(bb * bb + diff)
                PAx, wAx = _ellipsoid(N, R, M, aa, bb, bb, seed=seed0 + i, rot=rot)
            frames.append(_synthetic_pset(tt, PAx, wAx, np.zeros(3),
                                          PBx, wBx, dd * nh))
        return frames

    K2_SYNTH = 2.0            # chosen so |Q_nn| sits ~20 sigma above the floor
    om_slow = 0.09 * meta[0]["omega_dyn_areal"] / 2.0     # A_orb ~ 0.09
    fr = series(K2_SYNTH, 20.0, 19.0, om_slow, 25, 600.0, 300)
    r_slow = analyze_run("synthetic_slow", psets=fr, meta=meta, tmin=0.0,
                         min_snapshots=8)
    stA = r_slow["per_star"]["A"]
    e = abs(stA["k2_areal"]["mean"] / K2_SYNTH - 1.0)
    ok_all &= _report("known-k2 time series: k2 recovered and a PLATEAU is "
                      "declared", e < 1e-9 and stA["k2_areal"]["verdict"] == "PLATEAU",
                      "mean k2 %.10f vs truth %.2f (rel %.2e), scatter %.2e, "
                      "verdict %s, single number %s"
                      % (stA["k2_areal"]["mean"], K2_SYNTH, e,
                         stA["k2_areal"]["rel_scatter"],
                         stA["k2_areal"]["verdict"],
                         stA["k2_areal"]["k2_plateau"]))

    # ---- arm E: the adiabaticity label must be able to say BOTH things -----
    ok_all &= _report("slow orbit is labelled ADIABATIC",
                      stA["adiabaticity"]["verdict"] == "ADIABATIC",
                      "A_orb %.3f, A_rad %.3f, max|lag| %.2f deg -> %s"
                      % (stA["adiabaticity"]["A_orb_max"],
                         stA["adiabaticity"]["A_rad_max"],
                         stA["adiabaticity"]["max_abs_lag_deg"],
                         stA["adiabaticity"]["verdict"]))
    om_fast = 1.2 * meta[0]["omega_dyn_areal"] / 2.0
    fr = series(K2_SYNTH, 20.0, 19.0, om_fast, 25, 120.0, 500)
    r_fast = analyze_run("synthetic_fast", psets=fr, meta=meta, tmin=0.0,
                         min_snapshots=8)
    stF = r_fast["per_star"]["A"]
    ok_all &= _report("fast orbit is labelled NON_ADIABATIC",
                      stF["adiabaticity"]["verdict"] == "NON_ADIABATIC",
                      "A_orb %.3f, A_rad %.3f -> %s (the label is therefore "
                      "not decoration: it moves with the data)"
                      % (stF["adiabaticity"]["A_orb_max"],
                         stF["adiabaticity"]["A_rad_max"],
                         stF["adiabaticity"]["verdict"]))

    # ---- arm F: contact refusal -------------------------------------------
    # Frame 0 spherical (so the known-zero calibration passes and CONTACT is
    # unambiguously the discriminant that fires).
    dc = 0.9 * (Rbar + Rbar)
    frames = []
    for i, tt in enumerate(np.arange(0.0, 240.0, 12.0)):
        if i == 0:
            PAx, wAx = _whitened_ball(N, R, M, seed=600)
        else:
            PAx, wAx = _ellipsoid(N, R, M, a, b, b, seed=600 + i)
        PBx, wBx = _whitened_ball(N, R, M, seed=700 + i)
        frames.append(_synthetic_pset(tt, PAx, wAx, np.zeros(3), PBx, wBx,
                                      np.array([dc, 0.0, 0.0])))
    try:
        analyze_run("synthetic_contact", psets=frames, meta=meta, tmin=0.0)
        refused, why = False, "no Refusal raised"
    except Refusal as exc:
        refused, why = True, str(exc)[:170]
    ok_all &= _report("stars in contact (d = 0.9 x sum Rbar): REFUSES, and "
                      "CONTACT is the discriminant that fires",
                      refused and "contact_Rbar" in why, why)

    # ---- arm G: too few snapshots -----------------------------------------
    fr = series(K2_SYNTH, 20.0, 19.5, om_slow, 6, 100.0, 800)
    try:
        analyze_run("synthetic_short", psets=fr, meta=meta, tmin=0.0)
        refused, why = False, "no Refusal raised"
    except Refusal as exc:
        refused, why = True, str(exc)[:170]
    ok_all &= _report("6-snapshot window (min is %d): REFUSES" % MIN_SNAPSHOTS,
                      refused and "evaluable snapshots" in why, why)

    # ---- arm H: rest-mass identity catches a tag<->artifact swap ----------
    bad = _fake_meta(Mg, M * 1.05, R, Rbar)
    PAx, wAx = _ellipsoid(N, R, M, a, b, b, seed=41)
    PBx, wBx = _whitened_ball(N, R, M, seed=42)
    ps = _synthetic_pset(0.0, PAx, wAx, np.zeros(3), PBx, wBx,
                         np.array([d, 0, 0]))
    try:
        measure_snapshot(ps, bad)
        refused, why = False, "no Refusal raised"
    except Refusal as exc:
        refused, why = True, str(exc)[:130]
    ok_all &= _report("wrong star artifact (M0 off by 5%): REFUSES",
                      refused, why)

    # ---- arm I: the known-zero calibration is itself falsifiable -----------
    # The floor is calibrated on the first snapshot BECAUSE a superposed
    # binary starts spherical. Feed a run whose first snapshot is already
    # deformed and the calibration must refuse rather than adopt a floor it
    # cannot justify. (Arm D above is the same series WITH a spherical first
    # frame and it is accepted, so this arm discriminates.)
    fr = series(K2_SYNTH, 20.0, 19.0, om_slow, 25, 600.0, 300,
                spherical_first=False)
    try:
        analyze_run("synthetic_nonzero_ref", psets=fr, meta=meta, tmin=0.0,
                    min_snapshots=8)
        refused, why = False, "no Refusal raised"
    except Refusal as exc:
        refused, why = True, str(exc)[:170]
    ok_all &= _report("deformed first snapshot: the known-zero calibration "
                      "REFUSES", refused, why)

    print("selftest: %s" % ("ALL PASS" if ok_all else "FAILURES PRESENT"))
    return 0 if ok_all else 1


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", default=None, help="run directory")
    ap.add_argument("--tmin", type=float, default=None,
                    help="window start (code time). Default: t_first + %.1f x "
                         "sqrt(R_areal^3/M), which excludes the "
                         "superposition/equilibrium-rescale transient. "
                         "Whatever is used, the exclusions are printed."
                         % TRANSIENT_DYN)
    ap.add_argument("--tmax", type=float, default=None, help="window end (code time)")
    ap.add_argument("--stride", type=int, default=1, help="use every k-th snapshot")
    ap.add_argument("--star-a", default=None,
                    help="override the star-tag-0 artifact path")
    ap.add_argument("--star-b", default=None,
                    help="override the star-tag-1 artifact path")
    ap.add_argument("--contact-factor", type=float, default=CONTACT_FACTOR,
                    help="contact means d < factor x (Rbar_A + Rbar_B) "
                         "(default %.2f); two measured detectors (r95 touching, "
                         "cross-contamination above %.3f) run alongside"
                         % (CONTACT_FACTOR, CROSS_MAX))
    ap.add_argument("--transient-dyn", type=float, default=TRANSIENT_DYN,
                    help="default tmin = t_first + this many dynamical times")
    ap.add_argument("--snr-min", type=float, default=SNR_MIN,
                    help="a snapshot needs |Q_nn| > this x sigma_boot (default %.1f)"
                         % SNR_MIN)
    ap.add_argument("--min-snapshots", type=int, default=MIN_SNAPSHOTS,
                    help="refuse a window with fewer evaluable snapshots "
                         "(default %d)" % MIN_SNAPSHOTS)
    ap.add_argument("--report", default=None, help="write the JSON receipt here")
    ap.add_argument("--selftest", action="store_true",
                    help="run the synthetic-truth arms and exit (0 only if all pass)")
    args = ap.parse_args()

    if args.selftest:
        sys.exit(selftest())
    if not args.run:
        ap.error("--run is required unless --selftest")

    try:
        res = analyze_run(args.run, tmin=args.tmin, tmax=args.tmax,
                          stride=args.stride, star_a=args.star_a,
                          star_b=args.star_b,
                          contact_factor=args.contact_factor,
                          transient_dyn=args.transient_dyn,
                          snr_min=args.snr_min,
                          min_snapshots=args.min_snapshots)
    except Refusal as exc:
        print("REFUSED: %s" % exc)
        if args.report:
            with open(args.report, "w") as fh:
                json.dump({"tool": "tools/tidal_love_measure.py",
                           "run": os.path.basename(os.path.normpath(args.run)),
                           "status": "NOT_EVALUABLE", "refused": str(exc)},
                          fh, indent=2)
            print("wrote %s (refusal receipt)" % args.report)
        sys.exit(2)

    print_result(res)
    if args.report:
        with open(args.report, "w") as fh:
            json.dump(result_json(res), fh, indent=2, default=float)
        print("wrote %s" % args.report)
    sys.exit(0)


if __name__ == "__main__":
    main()
