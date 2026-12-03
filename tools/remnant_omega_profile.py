#!/usr/bin/env python3
"""Omega(r) rotation profile of a merger remnant, and the J-redistribution rate.

WHY THIS EXISTS.  OPEN_PROBLEMS.md (the bt25 feasibility entry) closes with:

    "A further confound: the uncalibrated AV implies a shear-viscous timescale
    of 7-67 ms, which overlaps the GW timescale, and there is no Omega(r)
    diagnostic to separate redistribution-driven from radiation-driven
    collapse."

Until this file existed, nothing in the repository could say whether the
remnant rotates rigidly or differentially, how fast angular momentum moves
BETWEEN radii (as opposed to how fast the booked sink removes it globally), or
whether the AV's effective viscosity is a spectator or a co-driver of the
spin-down.  This script measures all three, from snapshots alone, read-only.

WHAT THE VELOCITY COLUMNS ARE (verified in code, not prose).  XCFC v4
snapshots write wk.wx/wy/wz into the vx/vy/vz slots
(src/xcfc_evolve.cpp:12375-12378), and w is the coordinate transport velocity
w^i = alpha v^i - beta^i, i.e. dx/dt (src/xcfc_evolve.hpp:797).  Therefore:

  * Omega_a = (x' w_y - y' w_x) / r_perp'^2   (primes: COM-centred position
    AND velocity) is the honest coordinate-frame angular velocity dphi/dt of
    particle a.  This is exactly the variable a rotation profile wants.
  * Jz_w = sum m (x' w_y - y' w_x) is a KINEMATIC proxy, NOT the booked
    angular momentum J = sum m (x s_y - y s_x) that diag.csv and the receipts
    carry (s_i is the relativistic specific momentum; w and s differ by
    alpha/(h W psi^4)-scale metric factors that snapshots do not store).
    MEASURED on a quark-star merger test: Jz_w / J_booked drifts from 0.79 at t=0 to
    0.35-0.52 post-merger.  Consequently every ABSOLUTE rate below is quoted
    in its own currency ("w-based" vs "booked"), and the load-bearing
    comparisons are SHAPE comparisons within the w currency only.

THE NULL PROFILE THE SINK PRESCRIBES (verified in code).  The diagnostic
brake applies delta_s_a = -alpha_b (zhat x y'_a) with
alpha_b = jdot dt / I_zz (src/xcfc_evolve.cpp:22570-22625).  That is a
spatially UNIFORM Omega decrement: delta_Omega = -alpha_b/dt at every radius,
and the per-bin share of the removed Jz is exactly I_bin / I_tot about the
COM.  So the null hypothesis "the sink is the only thing moving J" predicts

    d/dt Jz_enc(<r)  =  (d/dt Jz_tot) * I_enc(<r) / I_tot        (NULL)

in ANY currency that is a smooth rescaling of s.  The measured deviation

    F_res(r) = (d/dt Jz_tot) * I_enc/I_tot - d/dt Jz_enc(<r)     (w-based)

is the outward J flux through the cylinder r carried by everything that is
NOT the uniform-decrement sink: AV shear transport, pressure/gravity torques,
and radial ADVECTION of J through the fixed-r edge as the remnant contracts.
For the bt25 fade run the reaction operator is a_i = -(2/5) R_ij x_j, which
is close to but not exactly an I-share sink; deviations there mean
"transport OR non-uniform reaction profile" and the output says so.

EFFECTIVE VISCOSITY -- THE FORMULA AND ITS ASSUMPTIONS.  For an axisymmetric
body rotating with Omega(r), the viscous torque transmitted outward across
the cylinder of radius r is (Navier-Stokes r-phi stress, vertically
integrated; standard thin-disc form generalised with dM/dr = 2 pi r Sigma):

    G(r) = -nu * r^2 * (dM/dr) * (dOmega/dr)

Setting G(r) = F_res(r) and solving:

    nu_eff(r) = -F_res(r) / [ r^2 (dM/dr) (dOmega/dr) ]

ASSUMPTIONS, all of which make this an ORDER-OF-MAGNITUDE SCALE and never a
precision number: (1) axisymmetry; (2) ALL of the residual flux is
attributed to shear viscosity, although in fixed-r (Eulerian) bins F_res
also contains advection through the edge -- therefore the same formula is
ALSO evaluated on Lagrangian mass shells (advection cannot cross a mass
coordinate, so the shell F_res is pure torque), and that nu_LAGRANGIAN is
the honest headline number while the Eulerian nu_eff brackets it from the
advection-contaminated side; (3) dOmega/dr and dM/dr come from binned
profiles at the quoted bin width; (4) w-currency throughout.  nu_eff > 0
means down-gradient (viscous-like) transport; nu_eff < 0 means up-gradient,
which no viscosity produces, and is reported as such.  If the shear or the
flux at an edge is below its printed noise floor the edge is NOT_EVALUABLE,
and if fewer than 3 body edges are evaluable the whole nu_eff is
NOT_EVALUABLE rather than a number.

NOISE FLOORS (defined here, printed beside every use).  Post-merger per-bin
time series are neither white nor linear: remnant oscillations correlate
consecutive snapshots, and the secular trend is curved over any window long
enough to beat the oscillations.  The error model therefore separates the
three: the linear-fit SLOPE is reported as the honest WINDOW-AVERAGED rate
(curvature is physics, not noise -- which is why the window is quoted beside
every rate); the NOISE scale sigma and its lag-1 autocorrelation rho1
(clipped to [0, 0.95]) are measured from residuals about a QUADRATIC detrend
of the same series, so smooth curvature does not masquerade as noise while
oscillation correlation still inflates the errors:
  * flux floor:   |F_res| > 2 * sigma_F, with sigma_F combined from slope
                  standard errors sigma/sqrt(Sxx) * sqrt((1+rho1)/(1-rho1))
                  of the enclosed and total series;
  * shear floor:  |Omega_{k+1} - Omega_k| > 2 * sqrt(sem_k^2 + sem_{k+1}^2),
                  where sem = sigma / sqrt(n_eff) is the standard error of
                  the window-mean bin Omega and n_eff = n (1-rho1)/(1+rho1)
                  the effective number of independent snapshots (floor 4).

PRE-REGISTERED EXPECTATIONS (HANDOFF Sec. 3: write them down first).
  * Selftest rigid rotor: per-bin Omega within 0.5% of truth, rigid-fit
    residual < 2% with the injected 0.05% velocity noise.
  * Selftest differential rotor Omega0/(1+(r/r0)^2): per-bin within 2%.
  * Selftest wrong-axis control: the rigid-fit residual MUST exceed 30% of
    Omega0 -- the instrument must be able to fail, or it is decoration.
  * Selftest known-redistribution: nu_eff recovered within 35% at body edges.
  * Selftest uniform-sink null: every edge below the flux floor, overall
    nu_eff NOT_EVALUABLE, per-edge measured share = I-share within 1%.
  * Real braked runs: if the AV estimate in OPEN_PROBLEMS.md (shear timescale
    7-67 ms at r ~ r_half) is right, nu_eff should land in roughly
    9e-4..9e-3 code units (r_half^2 / t_visc with r_half ~ 3.5).  Outside
    1e-4..1e-1 would be a surprise worth reporting loudly.

REFUSALS (fail-closed, all printed with the measured discriminant):
  * pre-merger snapshots: the star-tag COM separation exceeds
    sep_factor * r_half (two separated stars).  MEASURED on a quark-star merger test:
    sep/r_half = 1.39 at t=150 falling through 1.0 at t ~ 185, and 0.5-0.8
    throughout the t >= 195 windows, so the default factor 1.0 separates the
    phases cleanly.  --post-merger-tmin overrides the detector (the caller
    attests), and the detector's opinion is still printed.
  * windows with fewer than 4 snapshots;
  * bins with fewer than --min-count particles are excluded from every fit
    (still listed, with their counts);
  * runs whose snapshots carry no star tags AND no --post-merger-tmin.

USAGE
    python tools/remnant_omega_profile.py runs/MYRUN --tmin 195 \
        --report report_omega.json
    python tools/remnant_omega_profile.py runs/MYRUN --tmin 195 --tmax 300
    python tools/remnant_omega_profile.py --selftest

Bin width defaults to 0.5 code units (~0.74 km).  QUOTE IT beside any number
taken from this file, and quote the window beside any rate.
"""

import argparse
import csv
import glob
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis"))
import reader  # noqa: E402

KM_PER_CODE = reader.L0_KM
T0_S = reader.T0_S
T0_MS = reader.T0_MS
CM2_S_PER_CODE = (reader.L0_CM ** 2) / T0_S     # nu: code -> cm^2/s

MASS_FRACTIONS = (0.25, 0.50, 0.75, 0.90)       # Lagrangian shell edges


# ---------------------------------------------------------------------------
# Minimal particle-set container (so the selftest can feed synthetic data
# through EXACTLY the code path the real snapshots use)
# ---------------------------------------------------------------------------
class PSet:
    __slots__ = ("t", "x", "y", "z", "vx", "vy", "m", "star")

    def __init__(self, t, x, y, z, vx, vy, m, star=None):
        self.t = float(t)
        self.x, self.y, self.z = x, y, z
        self.vx, self.vy = vx, vy
        self.m = m
        self.star = star


def pset_from_snapshot(s):
    return PSet(s.t, s.x, s.y, s.z, s.vx, s.vy, s.m,
                s.star if (s.star is not None and s.nstar >= 2) else None)


# ---------------------------------------------------------------------------
# Tolerant diag.csv reader (analysis/reader.read_diag dies on the XCFC status
# STRING columns, so only the named numeric columns are pulled here)
# ---------------------------------------------------------------------------
def diag_series(rundir, names=("t", "J", "dJ_rr_cum")):
    path = os.path.join(rundir, "diag.csv")
    if not os.path.exists(path):
        return None
    out = {k: [] for k in names}
    with open(path, newline="") as fh:
        table = csv.DictReader(fh)
        for row in table:
            try:
                vals = [float(row[k]) for k in names]
            except (ValueError, KeyError, TypeError):
                continue
            if not all(math.isfinite(v) for v in vals):
                continue
            for k, v in zip(names, vals):
                out[k].append(v)
    if not out[names[0]]:
        return None
    return {k: np.asarray(v) for k, v in out.items()}


def load_receipt(rundir):
    """The run's receipt JSON ({rundir}/{basename}.json), or {} if absent."""
    base = os.path.basename(os.path.normpath(rundir))
    path = os.path.join(rundir, base + ".json")
    if not os.path.exists(path):
        cands = [p for p in glob.glob(os.path.join(rundir, "*.json"))
                 if os.path.basename(p) not in ("run_info.json", "thermodynamics.json")]
        if len(cands) == 1:
            path = cands[0]
        else:
            return {}
    try:
        with open(path, "r") as fh:
            return json.load(fh)
    except (ValueError, OSError):
        return {}


# ---------------------------------------------------------------------------
# Least squares in time, with an honest standard error
# ---------------------------------------------------------------------------
def _rho1(resid):
    """Lag-1 autocorrelation, clipped to [0, 0.95].  Negative correlation is
    clipped to 0 so it can only make floors STRICTER."""
    r = np.asarray(resid, float)
    if r.size < 8:
        return 0.95          # too short to estimate: assume the worst
    v = float(np.dot(r, r))
    if v <= 0.0:
        return 0.0
    return float(min(0.95, max(0.0, np.dot(r[:-1], r[1:]) / v)))


def _quad_noise(t, y):
    """(sigma, rho1) of the residuals about a QUADRATIC detrend.  The
    quadratic absorbs smooth secular curvature (which is physics), so sigma
    measures point scatter + oscillation, and rho1 the latter's correlation.
    Falls back to linear-detrend residuals when n < 6."""
    n = t.size
    if n >= 6:
        coef = np.polyfit(t - t.mean(), y, 2)
        resid = y - np.polyval(coef, t - t.mean())
        dof = n - 3
    else:
        coef = np.polyfit(t - t.mean(), y, 1)
        resid = y - np.polyval(coef, t - t.mean())
        dof = max(n - 2, 1)
    sigma = math.sqrt(float(np.sum(resid ** 2)) / dof)
    return sigma, _rho1(resid)


def linfit(t, y):
    """(slope, stderr, n).  slope is the least-squares WINDOW-AVERAGED rate.
    stderr uses the quadratic-detrend noise scale (curvature is signal, not
    noise) inflated by the AR(1) factor sqrt((1+rho1)/(1-rho1)) because
    post-merger series are oscillation-correlated, not white; inf when n < 3
    or the fit is degenerate."""
    good = np.isfinite(y)
    t, y = np.asarray(t, float)[good], np.asarray(y, float)[good]
    n = t.size
    if n < 2:
        return float("nan"), float("inf"), int(n)
    tm = t.mean()
    sxx = float(np.sum((t - tm) ** 2))
    if sxx <= 0.0:
        return float("nan"), float("inf"), int(n)
    slope = float(np.sum((t - tm) * (y - y.mean())) / sxx)
    if n < 3:
        return slope, float("inf"), int(n)
    sigma, p1 = _quad_noise(t, y)
    se = (sigma / math.sqrt(sxx)) * math.sqrt((1.0 + p1) / (1.0 - p1))
    return slope, se, int(n)


# ---------------------------------------------------------------------------
# Per-snapshot measurement
# ---------------------------------------------------------------------------
def merger_state(ps):
    """(sep_AB, r_half, sep_over_rhalf) from star tags, or None without tags."""
    m = ps.m
    comx, comy = np.average(ps.x, weights=m), np.average(ps.y, weights=m)
    rp = np.hypot(ps.x - comx, ps.y - comy)
    order = np.argsort(rp)
    cm = np.cumsum(m[order])
    r_half = float(rp[order][np.searchsorted(cm, 0.5 * cm[-1])])
    if ps.star is None:
        return None, r_half, None
    A, B = ps.star == 0, ps.star == 1
    if not (A.any() and B.any()):
        return None, r_half, None
    sep = math.hypot(np.average(ps.x[A], weights=m[A]) - np.average(ps.x[B], weights=m[B]),
                     np.average(ps.y[A], weights=m[A]) - np.average(ps.y[B], weights=m[B]))
    return float(sep), r_half, float(sep / r_half) if r_half > 0 else float("inf")


def measure(ps, bin_width, rmax, min_count):
    """All per-snapshot quantities.  Bins are FIXED width in COM-centred
    cylindrical radius; totals (Jz_tot, I_tot) run over ALL particles because
    the brake's own alpha_b = jdot dt / I_zz does (src/xcfc_evolve.cpp:22597).
    """
    m = ps.m
    M_tot = float(m.sum())
    comx, comy = np.average(ps.x, weights=m), np.average(ps.y, weights=m)
    vcomx, vcomy = np.average(ps.vx, weights=m), np.average(ps.vy, weights=m)
    xp, yp = ps.x - comx, ps.y - comy
    vxp, vyp = ps.vx - vcomx, ps.vy - vcomy
    rp2 = xp ** 2 + yp ** 2
    rp = np.sqrt(rp2)
    jz = xp * vyp - yp * vxp                    # specific (w-based), COM frame
    with np.errstate(divide="ignore", invalid="ignore"):
        omega = np.where(rp2 > 1.0e-12, jz / rp2, np.nan)

    Jz_tot = float(np.sum(m * jz))
    I_tot = float(np.sum(m * rp2))
    Om_rigid = Jz_tot / I_tot if I_tot > 0 else float("nan")
    w_in = np.isfinite(omega)
    resid2 = float(np.sum((m * rp2)[w_in] * (omega[w_in] - Om_rigid) ** 2))
    rigid_resid = math.sqrt(resid2 / I_tot) if I_tot > 0 else float("nan")

    nbin = int(np.ceil(rmax / bin_width))
    edges = np.arange(nbin + 1) * bin_width
    idx = np.floor(rp / bin_width).astype(int)
    inside = idx < nbin

    count = np.zeros(nbin, dtype=int)
    M_bin = np.zeros(nbin)
    Om_bin = np.full(nbin, np.nan)
    sem_bin = np.full(nbin, np.nan)
    for b in range(nbin):
        sel = inside & (idx == b) & np.isfinite(omega)
        count[b] = int(sel.sum())
        if count[b] == 0:
            continue
        wts = m[sel]
        M_bin[b] = float(wts.sum())
        ob = float(np.average(omega[sel], weights=wts))
        Om_bin[b] = ob
        var = float(np.average((omega[sel] - ob) ** 2, weights=wts))
        sem_bin[b] = math.sqrt(var / count[b])

    # enclosed quantities at bin EDGES 1..nbin (edge k means r < edges[k])
    order = np.argsort(rp)
    rs, ms = rp[order], m[order]
    cJ = np.cumsum((m * jz)[order])
    cI = np.cumsum((m * rp2)[order])
    cM = np.cumsum(ms)
    pos = np.searchsorted(rs, edges[1:], side="right")
    Jz_enc = np.where(pos > 0, cJ[np.maximum(pos - 1, 0)], 0.0)
    I_enc = np.where(pos > 0, cI[np.maximum(pos - 1, 0)], 0.0)
    M_enc = np.where(pos > 0, cM[np.maximum(pos - 1, 0)], 0.0)

    # Lagrangian mass shells (advection cannot cross a mass coordinate)
    lagr = {}
    for q in MASS_FRACTIONS:
        k = int(np.searchsorted(cM, q * M_tot))
        k = min(k, len(rs) - 1)
        lagr[q] = {"r_q": float(rs[k]), "Jz_enc": float(cJ[k]), "I_enc": float(cI[k])}

    sep, r_half, sep_ratio = merger_state(ps)
    return {
        "t": ps.t, "M_tot": M_tot, "Jz_tot": Jz_tot, "I_tot": I_tot,
        "Om_rigid": Om_rigid, "rigid_resid": rigid_resid,
        "com": (float(comx), float(comy)), "vcom": (float(vcomx), float(vcomy)),
        "edges": edges, "count": count, "M_bin": M_bin,
        "Om_bin": Om_bin, "sem_bin": sem_bin,
        "Jz_enc": Jz_enc, "I_enc": I_enc, "M_enc": M_enc,
        "lagr": lagr, "sep_AB": sep, "r_half": r_half, "sep_ratio": sep_ratio,
        "mass_frac_beyond_rmax": float(1.0 - (M_enc[-1] / M_tot)) if M_tot > 0 else float("nan"),
        "min_count": min_count,
    }


# ---------------------------------------------------------------------------
# Window analysis
# ---------------------------------------------------------------------------
class Refusal(Exception):
    pass


def analyze_window(psets, bin_width, rmax, min_count,
                   post_merger_tmin=None, sep_factor=1.0):
    """The windowed analysis.  Raises Refusal (fail-closed) rather than
    returning a half-answer."""
    if len(psets) < 4:
        raise Refusal("window holds %d snapshots; at least 4 are required for "
                      "a rate with a standard error" % len(psets))

    meas = [measure(ps, bin_width, rmax, min_count) for ps in psets]
    t = np.array([mm["t"] for mm in meas])

    # -- pre-merger refusal --------------------------------------------------
    detector_notes = []
    for mm in meas:
        if mm["sep_ratio"] is None:
            if post_merger_tmin is None:
                raise Refusal("snapshots carry no star tags, so the two-star "
                              "detector cannot run; pass --post-merger-tmin "
                              "to attest the window is post-merger")
            continue
        if mm["sep_ratio"] > sep_factor:
            msg = ("t=%.3f: star-tag COM separation %.3f > %.2f x r_half %.3f "
                   "(two separated stars)" % (mm["t"], mm["sep_AB"],
                                              sep_factor, mm["r_half"]))
            if post_merger_tmin is not None and mm["t"] >= post_merger_tmin:
                detector_notes.append("OVERRIDDEN by --post-merger-tmin: " + msg)
            else:
                raise Refusal("pre-merger snapshot in window -- " + msg +
                              ". Narrow the window (--tmin) or, if you are "
                              "sure, pass --post-merger-tmin")

    nbin = len(meas[0]["count"])
    edges = meas[0]["edges"]
    n_snap = len(meas)

    # -- per-bin Omega(t) fits ----------------------------------------------
    Om_t = np.array([mm["Om_bin"] for mm in meas])          # (n_snap, nbin)
    cnt_t = np.array([mm["count"] for mm in meas])
    populated = (cnt_t >= min_count)
    pop_frac = populated.mean(axis=0)
    Om_masked = np.where(populated, Om_t, np.nan)

    bin_ok = np.zeros(nbin, dtype=bool)
    dOm_dt = np.full(nbin, np.nan)
    dOm_se = np.full(nbin, np.nan)
    Om_mean = np.full(nbin, np.nan)
    Om_rms = np.full(nbin, np.nan)                          # scatter about fit
    Om_sem = np.full(nbin, np.nan)          # AR(1)-corrected error of the mean
    for b in range(nbin):
        yb = Om_masked[:, b]
        good = np.isfinite(yb)
        if good.sum() >= max(4, int(0.6 * n_snap)):
            s, se, n = linfit(t, yb)
            dOm_dt[b], dOm_se[b] = s, se
            Om_mean[b] = float(np.nanmean(yb))
            sigma, p1 = _quad_noise(t[good], yb[good])
            Om_rms[b] = sigma
            n_eff = max(4.0, good.sum() * (1.0 - p1) / (1.0 + p1))
            Om_sem[b] = sigma / math.sqrt(n_eff)
            bin_ok[b] = True

    # -- totals and enclosed slopes -----------------------------------------
    Jtot_t = np.array([mm["Jz_tot"] for mm in meas])
    slope_tot, se_tot, _ = linfit(t, Jtot_t)
    Jenc_t = np.array([mm["Jz_enc"] for mm in meas])        # (n_snap, nbin)
    Ienc_t = np.array([mm["I_enc"] for mm in meas])
    Itot_t = np.array([mm["I_tot"] for mm in meas])
    share = (Ienc_t / Itot_t[:, None]).mean(axis=0)         # window-mean I share

    slope_enc = np.full(nbin, np.nan)
    se_enc = np.full(nbin, np.nan)
    for k in range(nbin):
        slope_enc[k], se_enc[k], _ = linfit(t, Jenc_t[:, k])

    # F_res at each edge, w-currency (see module docstring)
    F_res = slope_tot * share - slope_enc
    sigma_F = np.sqrt(se_enc ** 2 + (share * se_tot) ** 2)

    # -- nu_eff at interior edges -------------------------------------------
    M_bin_mean = np.array([mm["M_bin"] for mm in meas]).mean(axis=0)
    r_half_mean = float(np.mean([mm["r_half"] for mm in meas]))
    nu = np.full(nbin, np.nan)          # nu[k] lives at edge radius edges[k+1]
    edge_status = [""] * nbin
    for k in range(nbin - 1):           # edge between bin k and bin k+1
        r_edge = edges[k + 1]
        if not (bin_ok[k] and bin_ok[k + 1]):
            edge_status[k] = "NOT_EVALUABLE(bin_underpopulated)"
            continue
        dOm_dr = (Om_mean[k + 1] - Om_mean[k]) / bin_width
        shear_floor = 2.0 * math.sqrt(Om_sem[k] ** 2 + Om_sem[k + 1] ** 2) / bin_width
        if abs(dOm_dr) <= shear_floor:
            edge_status[k] = "NOT_EVALUABLE(shear_below_floor)"
            continue
        if not np.isfinite(F_res[k]) or abs(F_res[k]) <= 2.0 * sigma_F[k]:
            edge_status[k] = "NOT_EVALUABLE(flux_below_floor)"
            continue
        dM_dr = 0.5 * (M_bin_mean[k] + M_bin_mean[k + 1]) / bin_width
        if dM_dr <= 0:
            edge_status[k] = "NOT_EVALUABLE(no_mass)"
            continue
        nu[k] = -F_res[k] / (r_edge ** 2 * dM_dr * dOm_dr)
        edge_status[k] = "ok"

    body = [k for k in range(nbin - 1)
            if 0.5 * r_half_mean <= edges[k + 1] <= 2.0 * r_half_mean]
    body_eval = [k for k in body if edge_status[k] == "ok"]
    if len(body_eval) >= 3:
        vals = nu[body_eval]
        nu_summary = {
            "status": "EVALUABLE",
            "median_code": float(np.median(vals)),
            "min_code": float(np.min(vals)), "max_code": float(np.max(vals)),
            "n_edges": len(body_eval),
            "median_cm2_s": float(np.median(vals)) * CM2_S_PER_CODE,
        }
    else:
        nu_summary = {"status": "NOT_EVALUABLE",
                      "n_edges": len(body_eval),
                      "reason": "fewer than 3 body edges pass both noise floors "
                                "(body = edges with r in [0.5, 2.0] x r_half)"}

    # -- Lagrangian mass shells (advection-free cross-check) ----------------
    # Advection cannot cross a mass coordinate, so F_res here is pure torque
    # (viscous + pressure/gravity).  nu_lagr converts it with the SAME
    # formula, using dM/dr and dOmega/dr of the binned profile at the shell's
    # window-mean radius: this is the advection-clean viscosity scale and the
    # honest headline number; the Eulerian nu_eff above brackets it from the
    # advection-contaminated side.
    lagr = {}
    nu_lagr_vals = []
    for q in MASS_FRACTIONS:
        Jq = np.array([mm["lagr"][q]["Jz_enc"] for mm in meas])
        Iq_share = np.mean([mm["lagr"][q]["I_enc"] / mm["I_tot"] for mm in meas])
        s, se, _ = linfit(t, Jq)
        rq = float(np.mean([mm["lagr"][q]["r_q"] for mm in meas]))
        F = slope_tot * Iq_share - s
        sF = math.sqrt(se ** 2 + (Iq_share * se_tot) ** 2)
        nu_q, status_q = float("nan"), ""
        b = int(rq / bin_width)
        if not (1 <= b < nbin - 1 and bin_ok[b - 1] and bin_ok[b + 1] and bin_ok[b]):
            status_q = "NOT_EVALUABLE(bin_underpopulated)"
        else:
            dOm_dr = (Om_mean[b + 1] - Om_mean[b - 1]) / (2.0 * bin_width)
            shear_floor = 2.0 * math.sqrt(Om_sem[b + 1] ** 2 + Om_sem[b - 1] ** 2) / (2.0 * bin_width)
            if abs(dOm_dr) <= shear_floor:
                status_q = "NOT_EVALUABLE(shear_below_floor)"
            elif abs(F) <= 2.0 * sF:
                status_q = "NOT_EVALUABLE(flux_below_floor)"
            else:
                dM_dr = M_bin_mean[b] / bin_width
                if dM_dr <= 0:
                    status_q = "NOT_EVALUABLE(no_mass)"
                else:
                    nu_q = -F / (rq ** 2 * dM_dr * dOm_dr)
                    status_q = "ok"
                    nu_lagr_vals.append(nu_q)
        lagr[q] = {"r_q_mean": rq, "slope": s, "se": se,
                   "null_slope": slope_tot * Iq_share, "I_share": float(Iq_share),
                   "F_res": F, "sigma_F": sF,
                   "nu_lagr": nu_q, "status": status_q}
    if len(nu_lagr_vals) >= 2:
        nu_lagr_summary = {"status": "EVALUABLE",
                           "median_code": float(np.median(nu_lagr_vals)),
                           "min_code": float(np.min(nu_lagr_vals)),
                           "max_code": float(np.max(nu_lagr_vals)),
                           "n_shells": len(nu_lagr_vals),
                           "median_cm2_s": float(np.median(nu_lagr_vals)) * CM2_S_PER_CODE}
    else:
        nu_lagr_summary = {"status": "NOT_EVALUABLE", "n_shells": len(nu_lagr_vals),
                           "reason": "fewer than 2 mass shells pass both noise floors"}

    return {
        "meas": meas, "t": t, "edges": edges, "n_snap": n_snap,
        "cadence_mean": float(np.diff(t).mean()) if n_snap > 1 else float("nan"),
        "bin_width": bin_width, "rmax": rmax, "min_count": min_count,
        "bin_ok": bin_ok, "pop_frac": pop_frac,
        "dOm_dt": dOm_dt, "dOm_se": dOm_se, "Om_mean": Om_mean, "Om_rms": Om_rms,
        "Om_sem": Om_sem,
        "slope_tot": slope_tot, "se_tot": se_tot,
        "slope_enc": slope_enc, "se_enc": se_enc, "share": share,
        "F_res": F_res, "sigma_F": sigma_F,
        "nu": nu, "edge_status": edge_status, "nu_summary": nu_summary,
        "nu_lagr_summary": nu_lagr_summary,
        "r_half_mean": r_half_mean, "lagr": lagr,
        "detector_notes": detector_notes,
    }


def rigidity_verdict(Om_rigid, rigid_resid):
    """Printed rule: DIFFERENTIAL if the inertia-weighted RMS deviation from
    the best rigid Omega exceeds 15% of it; RIGID below 5%; else INTERMEDIATE."""
    if not np.isfinite(Om_rigid) or Om_rigid == 0:
        return "UNDEFINED"
    rel = abs(rigid_resid / Om_rigid)
    if rel < 0.05:
        return "RIGID"
    if rel > 0.15:
        return "DIFFERENTIAL"
    return "INTERMEDIATE"


# ---------------------------------------------------------------------------
# Report printing / JSON
# ---------------------------------------------------------------------------
def omega_khz(om_code):
    return om_code / (2.0 * math.pi * T0_S) / 1.0e3


def print_profile(mm, label, min_count):
    v = rigidity_verdict(mm["Om_rigid"], mm["rigid_resid"])
    print("  profile at t = %.3f (%s):" % (mm["t"], label))
    print("    Omega_rigid = %.5f code (%.3f kHz);  inertia-weighted rms dev "
          "= %.5f (%.1f%% of rigid)  ->  %s"
          % (mm["Om_rigid"], omega_khz(mm["Om_rigid"]), mm["rigid_resid"],
             100.0 * abs(mm["rigid_resid"] / mm["Om_rigid"]) if mm["Om_rigid"] else float("nan"), v))
    print("    (verdict rule: RIGID < 5%%, DIFFERENTIAL > 15%% of Omega_rigid)")
    print("    %8s %8s %6s %10s %8s %10s %9s" %
          ("r_c[code]", "r_c[km]", "N", "Omega", "f[kHz]", "sem", "M_bin"))
    edges = mm["edges"]
    for b in range(len(mm["count"])):
        if mm["count"][b] == 0:
            continue
        rc = 0.5 * (edges[b] + edges[b + 1])
        flag = "" if mm["count"][b] >= min_count else "  (< min-count %d: excluded from fits)" % min_count
        print("    %8.2f %8.2f %6d %10.5f %8.3f %10.5f %9.5f%s"
              % (rc, rc * KM_PER_CODE, mm["count"][b], mm["Om_bin"][b],
                 omega_khz(mm["Om_bin"][b]), mm["sem_bin"][b], mm["M_bin"][b], flag))


def run_analysis(args):
    rundir = args.rundir
    paths = reader.find_snapshots(rundir)
    if not paths:
        raise Refusal("no snapshots found in %s" % rundir)
    times = np.array([reader.read_snapshot_header(p)["t"] for p in paths])
    tmin = args.tmin if args.tmin is not None else float(times[0])
    tmax = args.tmax if args.tmax is not None else float(times[-1])
    sel = [i for i in range(len(paths)) if tmin <= times[i] <= tmax]
    sel = sel[::max(1, args.stride)]
    if not sel:
        raise Refusal("no snapshots in window [%g, %g]" % (tmin, tmax))

    psets = [pset_from_snapshot(reader.read_snapshot(paths[i])) for i in sel]
    res = analyze_window(psets, args.bin, args.rmax, args.min_count,
                         post_merger_tmin=args.post_merger_tmin,
                         sep_factor=args.sep_factor)
    meas, t = res["meas"], res["t"]
    run = os.path.basename(os.path.normpath(rundir))

    print("run       : %s" % run)
    print("window    : t = [%.3f, %.3f]  (%d snapshots, mean cadence %.3f code "
          "units = %.4f ms; stride %d)"
          % (t[0], t[-1], res["n_snap"], res["cadence_mean"],
             res["cadence_mean"] * T0_MS, args.stride))
    print("binning   : %.2f code units (%.2f km) fixed-width cylindrical bins, "
          "rmax %.1f, min-count %d" % (args.bin, args.bin * KM_PER_CODE,
                                       args.rmax, args.min_count))
    print("currency  : snapshot velocities are w = alpha v - beta "
          "(coordinate transport velocity, src/xcfc_evolve.cpp:12375); all "
          "w-based numbers are NOT the booked s-based J")
    for note in res["detector_notes"]:
        print("WARNING   : %s" % note)
    mm0, mmH, mm1 = meas[0], meas[len(meas) // 2], meas[-1]
    print("merger    : sep_AB/r_half = %.3f at window start, %.3f at end "
          "(merged means <= %.2f)" % (mm0["sep_ratio"] if mm0["sep_ratio"] is not None else float("nan"),
                                      mm1["sep_ratio"] if mm1["sep_ratio"] is not None else float("nan"),
                                      args.sep_factor))
    print("mass off-profile: %.2f%% of the mass sits beyond rmax at window end "
          "(it still counts in the totals)" % (100 * mm1["mass_frac_beyond_rmax"]))
    print()
    for mm, lab in ((mm0, "window start"), (mmH, "window middle"), (mm1, "window end")):
        print_profile(mm, lab, args.min_count)
        print()

    # per-bin dOmega/dt
    print("  per-bin dOmega/dt over the window (least squares over %d snapshots, "
          "%.1f code units):" % (res["n_snap"], t[-1] - t[0]))
    print("    %9s %12s %12s %8s" % ("r_c[code]", "dOm/dt", "+-se", "pop%"))
    edges = res["edges"]
    for b in range(len(edges) - 1):
        if not res["bin_ok"][b]:
            continue
        rc = 0.5 * (edges[b] + edges[b + 1])
        print("    %9.2f %12.3e %12.3e %7.0f%%"
              % (rc, res["dOm_dt"][b], res["dOm_se"][b], 100 * res["pop_frac"][b]))

    # sink bookkeeping comparison
    dg = diag_series(rundir)
    receipt = load_receipt(rundir)
    booked = {}
    if dg is not None:
        J0 = float(np.interp(t[0], dg["t"], dg["J"]))
        J1 = float(np.interp(t[-1], dg["t"], dg["J"]))
        S0 = float(np.interp(t[0], dg["t"], dg["dJ_rr_cum"]))
        S1 = float(np.interp(t[-1], dg["t"], dg["dJ_rr_cum"]))
        booked = {"J_start": J0, "J_end": J1,
                  "dJ_dt_booked": (J1 - J0) / (t[-1] - t[0]),
                  "sink_dJz_window": S1 - S0,
                  "sink_rate_booked": (S1 - S0) / (t[-1] - t[0])}
    jw0 = meas[0]["Jz_tot"]
    print()
    print("  J bookkeeping over the window (TWO CURRENCIES -- do not mix):")
    print("    measured  d(Jz_w)/dt  = %+.4e  (w-based, all particles)  "
          "+- %.1e" % (res["slope_tot"], res["se_tot"]))
    if booked:
        print("    booked    dJ/dt       = %+.4e  (s-based, diag.csv J)" % booked["dJ_dt_booked"])
        print("    booked    sink rate   = %+.4e  (s-based, diag.csv dJ_rr_cum)" % booked["sink_rate_booked"])
        print("    Jz_w/J_booked at window start = %.3f  <- the metric-factor "
              "scale separating the currencies" % (jw0 / booked["J_start"]))
    if receipt.get("hold_diag_brake_jdot"):
        print("    receipt prescribed jdot = %.5g from t >= %s "
              "(hold_diag_brake_jdot; sink is COM-centred uniform-Omega-"
              "decrement, share exactly I_enc/I_tot)"
              % (receipt["hold_diag_brake_jdot"], receipt.get("hold_diag_brake_start")))
    if receipt.get("hold_rr_bt"):
        print("    receipt: bt25 radiation reaction (hold_rr_bt), committed "
              "dJz = %s over the run; its spatial profile is only "
              "APPROXIMATELY an I-share, so shape deviations below mean "
              "'transport OR non-uniform reaction'"
              % receipt.get("hold_rr_bt_committed_dJz"))

    # the KEY table: measured per-edge share vs the sink's null share
    print()
    print("  d(enclosed Jz_w)/dt at bin edges vs the NULL (sink removes J with "
          "share I_enc/I_tot):")
    print("    %8s %12s %12s %12s %12s %10s  %s" %
          ("r_edge", "slope_enc", "null_slope", "F_res", "2*sigma_F", "nu_eff", "edge status"))
    for k in range(len(edges) - 1):
        r_edge = edges[k + 1]
        if res["share"][k] <= 0 or not np.isfinite(res["slope_enc"][k]):
            continue
        nu_s = ("%10.3e" % res["nu"][k]) if np.isfinite(res["nu"][k]) else "%10s" % "--"
        print("    %8.2f %12.4e %12.4e %+12.4e %12.4e %s  %s"
              % (r_edge, res["slope_enc"][k], res["slope_tot"] * res["share"][k],
                 res["F_res"][k], 2 * res["sigma_F"][k], nu_s, res["edge_status"][k]))

    print()
    print("  Lagrangian mass-shell cross-check (advection cannot cross a mass "
          "coordinate; F_res here is pure torque):")
    print("    %6s %8s %12s %12s %12s %12s %10s  %s" %
          ("q", "r_q", "slope", "null_slope", "F_res", "2*sigma_F", "nu_lagr", "status"))
    for q in MASS_FRACTIONS:
        L = res["lagr"][q]
        nu_s = ("%10.3e" % L["nu_lagr"]) if np.isfinite(L["nu_lagr"]) else "%10s" % "--"
        print("    %6.2f %8.2f %12.4e %12.4e %+12.4e %12.4e %s  %s"
              % (q, L["r_q_mean"], L["slope"], L["null_slope"], L["F_res"],
                 2 * L["sigma_F"], nu_s, L["status"]))

    ns = res["nu_summary"]
    nl = res["nu_lagr_summary"]
    print()
    if ns["status"] == "EVALUABLE":
        med = ns["median_code"]
        tv = res["r_half_mean"] ** 2 / abs(med) if med else float("inf")
        print("  nu_eff EULERIAN (ORDER OF MAGNITUDE, window [%.1f, %.1f], bin "
              "%.2f): median %.2e code units (%.2e cm^2/s) over %d evaluable "
              "body edges, range [%.2e, %.2e]; advection-contaminated -- an "
              "UPPER-bound-flavoured scale"
              % (t[0], t[-1], args.bin, med, ns["median_cm2_s"], ns["n_edges"],
                 ns["min_code"], ns["max_code"]))
        print("    implied t_visc ~ r_half^2/nu = %.0f code units = %.2f ms "
              "(r_half = %.2f)" % (tv, tv * T0_MS, res["r_half_mean"]))
    else:
        print("  nu_eff EULERIAN: NOT_EVALUABLE -- %s" % ns["reason"])
    if nl["status"] == "EVALUABLE":
        med = nl["median_code"]
        tv = res["r_half_mean"] ** 2 / abs(med) if med else float("inf")
        print("  nu_eff LAGRANGIAN (torque-only; the honest headline): median "
              "%.2e code units (%.2e cm^2/s) over %d evaluable mass shells, "
              "range [%.2e, %.2e]; implied t_visc ~ r_half^2/nu = %.0f code "
              "units = %.2f ms.  CAVEATS: w-currency; ORDER OF MAGNITUDE; "
              "negative = up-gradient (not viscosity)."
              % (med, nl["median_cm2_s"], nl["n_shells"], nl["min_code"],
                 nl["max_code"], tv, tv * T0_MS))
    else:
        print("  nu_eff LAGRANGIAN: NOT_EVALUABLE -- %s"
              % nl.get("reason", "fewer than 2 mass shells pass both noise floors"))

    # ---- JSON report ------------------------------------------------------
    if args.report:
        out = {
            "run": run,
            "window": {"tmin": float(t[0]), "tmax": float(t[-1]),
                       "n_snapshots": res["n_snap"], "stride": args.stride,
                       "mean_cadence_code": res["cadence_mean"],
                       "mean_cadence_ms": res["cadence_mean"] * T0_MS},
            "binning": {"bin_width_code": args.bin,
                        "bin_width_km": args.bin * KM_PER_CODE,
                        "rmax_code": args.rmax, "min_count": args.min_count,
                        "note": "QUOTE bin_width and the window beside any "
                                "number from this file."},
            "velocity_semantics": "snapshot vx,vy,vz are w = alpha v - beta "
                                  "(coordinate transport velocity, "
                                  "src/xcfc_evolve.cpp:12375-12378); Omega is "
                                  "coordinate dphi/dt; Jz_w is a kinematic "
                                  "proxy, NOT the booked s-based J",
            "merger_detector": {"sep_factor": args.sep_factor,
                                "sep_ratio_start": mm0["sep_ratio"],
                                "sep_ratio_end": mm1["sep_ratio"],
                                "overridden": bool(res["detector_notes"])},
            "profiles": [
                {"t": mm["t"], "Omega_rigid_code": mm["Om_rigid"],
                 "Omega_rigid_kHz": omega_khz(mm["Om_rigid"]),
                 "rigid_resid_code": mm["rigid_resid"],
                 "rigid_resid_rel": abs(mm["rigid_resid"] / mm["Om_rigid"]) if mm["Om_rigid"] else None,
                 "verdict": rigidity_verdict(mm["Om_rigid"], mm["rigid_resid"]),
                 "verdict_rule": "RIGID <5%, DIFFERENTIAL >15% inertia-weighted rms/Omega_rigid",
                 "r_half": mm["r_half"], "sep_ratio": mm["sep_ratio"],
                 "bins": [{"r_center_code": float(0.5 * (edges[b] + edges[b + 1])),
                           "N": int(mm["count"][b]),
                           "Omega_code": None if not np.isfinite(mm["Om_bin"][b]) else float(mm["Om_bin"][b]),
                           "Omega_sem": None if not np.isfinite(mm["sem_bin"][b]) else float(mm["sem_bin"][b]),
                           "M_bin": float(mm["M_bin"][b]),
                           "Jz_enc_at_outer_edge": float(mm["Jz_enc"][b]),
                           "I_enc_at_outer_edge": float(mm["I_enc"][b])}
                          for b in range(len(edges) - 1) if mm["count"][b] > 0]}
                for mm in (mm0, mmH, mm1)],
            "window_rates": {
                "dJz_w_dt_total": res["slope_tot"], "dJz_w_dt_total_se": res["se_tot"],
                "per_bin_dOmega_dt": [
                    {"r_center_code": float(0.5 * (edges[b] + edges[b + 1])),
                     "dOmega_dt": float(res["dOm_dt"][b]), "se": float(res["dOm_se"][b]),
                     "populated_fraction": float(res["pop_frac"][b])}
                    for b in range(len(edges) - 1) if res["bin_ok"][b]],
                "per_edge": [
                    {"r_edge_code": float(edges[k + 1]),
                     "slope_Jz_enc": float(res["slope_enc"][k]),
                     "se": float(res["se_enc"][k]),
                     "null_slope_I_share": float(res["slope_tot"] * res["share"][k]),
                     "I_share": float(res["share"][k]),
                     "F_res": float(res["F_res"][k]),
                     "sigma_F": float(res["sigma_F"][k]),
                     "nu_eff_code": None if not np.isfinite(res["nu"][k]) else float(res["nu"][k]),
                     "status": res["edge_status"][k]}
                    for k in range(len(edges) - 1) if np.isfinite(res["slope_enc"][k])],
                "lagrangian_shells": {
                    str(q): {k: (None if isinstance(v, float) and not np.isfinite(v) else v)
                             for k, v in res["lagr"][q].items()}
                    for q in MASS_FRACTIONS},
            },
            "sink_bookkeeping": {
                "booked": booked,
                "Jz_w_over_J_booked_at_window_start": (jw0 / booked["J_start"]) if booked else None,
                "receipt_hold_diag_brake_jdot": receipt.get("hold_diag_brake_jdot"),
                "receipt_hold_diag_brake_dJz": receipt.get("hold_diag_brake_dJz"),
                "receipt_hold_rr_bt": receipt.get("hold_rr_bt"),
                "receipt_hold_rr_bt_committed_dJz": receipt.get("hold_rr_bt_committed_dJz"),
                "currency_warning": "booked numbers are s-based, measured "
                                    "slopes are w-based; compare SHAPES, not "
                                    "magnitudes, across currencies",
            },
            "nu_eff": ns,
            "nu_eff_lagrangian": nl,
            "nu_eff_formula": "nu = -F_res / (r^2 dM/dr dOmega/dr); F_res = "
                              "slope_tot*I_share - slope_enc; ORDER OF "
                              "MAGNITUDE ONLY (see module docstring for the "
                              "four assumptions). The Lagrangian variant uses "
                              "mass-shell F_res (advection-free) at the "
                              "shell's window-mean radius.",
            "reading": "If F_res is consistent with 0 at every edge (within "
                       "2 sigma_F), the sink's uniform-Omega-decrement "
                       "profile accounts for the whole J redistribution and "
                       "there is NO measurable AV transport on top. "
                       "Nonzero F_res at fixed r but ~0 across mass shells "
                       "means advection (contraction), not viscosity.",
        }
        with open(args.report, "w") as fh:
            json.dump(out, fh, indent=2)
        print("\nwrote %s" % args.report)
    return 0


# ---------------------------------------------------------------------------
# Selftest
# ---------------------------------------------------------------------------
def _sphere(n, R, seed):
    rng = np.random.default_rng(seed)
    # uniform ball
    u = rng.random(n)
    r = R * u ** (1.0 / 3.0)
    costh = 2 * rng.random(n) - 1
    sinth = np.sqrt(1 - costh ** 2)
    phi = 2 * np.pi * rng.random(n)
    x = r * sinth * np.cos(phi)
    y = r * sinth * np.sin(phi)
    z = r * costh
    m = np.full(n, 1.0 / n)
    return x, y, z, m, rng


def _report(name, ok, detail):
    print("[%s] %s -- %s" % ("PASS" if ok else "FAIL", name, detail))
    return ok


def selftest():
    print("remnant_omega_profile selftest (pre-registered tolerances are in "
          "the module docstring)")
    all_ok = True
    N, R = 6000, 6.0
    BIN, RMAX, MINC = 0.5, 8.0, 15

    # ---- arm A: rigid rotor (+ COM drift + 0.05% velocity noise) ----------
    Om0 = 0.08
    x, y, z, m, rng = _sphere(N, R, seed=11)
    noise = 5.0e-4 * Om0 * R
    vx = -Om0 * y + 0.020 + rng.normal(0, noise, N)
    vy = x * Om0 + (-0.010) + rng.normal(0, noise, N)
    ps = PSet(0.0, x, y, z, vx, vy, m)
    mm = measure(ps, BIN, RMAX, MINC)
    ok_bins = [b for b in range(len(mm["count"])) if mm["count"][b] >= 50]
    err = max(abs(mm["Om_bin"][b] / Om0 - 1.0) for b in ok_bins)
    rr = abs(mm["rigid_resid"] / mm["Om_rigid"])
    all_ok &= _report("rigid rotor: per-bin Omega within 0.5%", err < 0.005,
                      "max |Omega_bin/Omega0 - 1| = %.2e over %d bins with "
                      ">=50 particles (bin %.2f)" % (err, len(ok_bins), BIN))
    all_ok &= _report("rigid rotor: rigid-fit residual ~ 0", rr < 0.02,
                      "inertia-weighted rms/Omega_rigid = %.2e (verdict %s)"
                      % (rr, rigidity_verdict(mm["Om_rigid"], mm["rigid_resid"])))

    # ---- arm B: differential rotor Om0/(1+(r/r0)^2) -----------------------
    Om0, r0 = 0.10, 2.5
    x, y, z, m, rng = _sphere(N, R, seed=23)
    rp = np.hypot(x, y)
    om_true = Om0 / (1.0 + (rp / r0) ** 2)
    noise = 5.0e-4 * Om0 * R
    vx = -om_true * y + rng.normal(0, noise, N)
    vy = om_true * x + rng.normal(0, noise, N)
    ps = PSet(0.0, x, y, z, vx, vy, m)
    mm = measure(ps, BIN, RMAX, MINC)
    errs = []
    for b in range(len(mm["count"])):
        if mm["count"][b] < 50:
            continue
        sel = (np.floor(rp / BIN).astype(int) == b)
        truth = float(np.average(om_true[sel], weights=m[sel]))
        errs.append(abs(mm["Om_bin"][b] / truth - 1.0))
    all_ok &= _report("differential rotor: per-bin Omega within 2%",
                      max(errs) < 0.02,
                      "max error %.2e over %d populated bins" % (max(errs), len(errs)))

    # ---- arm C: CONTROL THAT MUST FAIL (wrong rotation axis) --------------
    Om0 = 0.08
    x, y, z, m, rng = _sphere(N, R, seed=37)
    vx = np.zeros(N)            # rotation about the X axis: v = Om0 xhat x r
    vy = -Om0 * z
    ps = PSet(0.0, x, y, z, vx, vy, m)
    mm = measure(ps, BIN, RMAX, MINC)
    rr_abs = abs(mm["rigid_resid"]) / Om0
    detected = rr_abs > 0.30
    all_ok &= _report("wrong-axis control: misuse IS detected", detected,
                      "z-axis rigid-fit residual = %.2f x Omega0 (threshold "
                      "0.30) -- the instrument can fail, so its passes mean "
                      "something" % rr_abs)

    # ---- arm D: known redistribution, recover nu_eff ----------------------
    # Positions frozen; Omega(r,t) = A(t) + B(t) g(r), g = 1/(1+(r/r0)^2),
    # B(t) = B0 (1 - t/T) and A(t) chosen so total Jz_w is constant: a pure
    # redistribution with zero sink and an analytically known edge flux.
    Om0, r0, T = 0.10, 2.5, 80.0
    B0, A0 = Om0, 0.02
    x, y, z, m, rng = _sphere(N, R, seed=53)
    rp2 = x ** 2 + y ** 2
    g = 1.0 / (1.0 + rp2 / r0 ** 2)
    I_tot = float(np.sum(m * rp2))
    K = float(np.sum(m * rp2 * g))
    frames = []
    tgrid = np.linspace(0.0, 8.0, 9)
    for tt in tgrid:
        B = B0 * (1.0 - tt / T)
        A = A0 + B0 * (tt / T) * (K / I_tot)
        om = A + B * g
        frames.append(PSet(tt, x, y, z, -om * y, om * x, m))
    res = analyze_window(frames, BIN, RMAX, MINC, post_merger_tmin=-1.0)
    # analytic truth at each edge, via exact particle sums
    order = np.argsort(np.sqrt(rp2))
    rs = np.sqrt(rp2)[order]
    cI = np.cumsum((m * rp2)[order])
    cK = np.cumsum((m * rp2 * g)[order])
    Bbar = B0 * (1.0 - tgrid.mean() / T)
    edges = res["edges"]
    ratios = []
    for k in range(len(edges) - 2):
        if res["edge_status"][k] != "ok":
            continue
        r_edge = edges[k + 1]
        if not (1.5 <= r_edge <= 4.5):
            continue
        p = np.searchsorted(rs, r_edge, side="right") - 1
        F_true = (B0 / T) * (cK[p] - (K / I_tot) * cI[p])
        dM_dr = 0.5 * (res["meas"][0]["M_bin"][k] + res["meas"][0]["M_bin"][k + 1]) / BIN
        gp = -2.0 * (r_edge / r0 ** 2) / (1.0 + (r_edge / r0) ** 2) ** 2
        nu_true = -F_true / (r_edge ** 2 * dM_dr * Bbar * gp)
        if nu_true > 0 and np.isfinite(res["nu"][k]):
            ratios.append(res["nu"][k] / nu_true)
    ok = (len(ratios) >= 3 and all(abs(r - 1.0) < 0.35 for r in ratios))
    all_ok &= _report("known redistribution: nu_eff within 35%", ok,
                      "%d evaluable body edges, nu/nu_true in [%.2f, %.2f]"
                      % (len(ratios), min(ratios) if ratios else float("nan"),
                         max(ratios) if ratios else float("nan")))
    nl = res["nu_lagr_summary"]
    ok = nl["status"] == "EVALUABLE" and nl["median_code"] > 0
    all_ok &= _report("known redistribution: Lagrangian nu evaluable, "
                      "down-gradient", ok,
                      "status %s, median %s (positions are frozen here, so "
                      "mass shells see the same pure-torque flux)"
                      % (nl["status"], ("%.3e" % nl["median_code"])
                         if nl["status"] == "EVALUABLE" else "--"))

    # ---- arm E: uniform-Omega-decrement sink (the brake's null) -----------
    # Every particle loses the same delta Omega per unit time: the per-edge
    # share must equal I_enc/I_tot and F_res must sit BELOW the flux floor,
    # so nu_eff must come out NOT_EVALUABLE.  This certifies the fail-closed
    # path AND the null-shape bookkeeping at once.
    jdot = 0.002
    frames = []
    noise = 1.0e-5
    for tt in tgrid:
        om = (A0 + B0 * g) - (jdot / I_tot) * tt
        vxn = -om * y + rng.normal(0, noise, N)
        vyn = om * x + rng.normal(0, noise, N)
        frames.append(PSet(tt, x, y, z, vxn, vyn, m))
    res = analyze_window(frames, BIN, RMAX, MINC, post_merger_tmin=-1.0)
    share_errs = []
    for k in range(len(edges) - 2):
        if res["share"][k] < 0.05 or res["share"][k] > 0.95:
            continue
        measured_share = res["slope_enc"][k] / res["slope_tot"]
        share_errs.append(abs(measured_share - res["share"][k]))
    ok_share = max(share_errs) < 0.01 if share_errs else False
    all_ok &= _report("uniform sink: per-edge share = I_enc/I_tot within 1%",
                      ok_share, "max |share deviation| = %.2e over %d edges"
                      % (max(share_errs) if share_errs else float("nan"), len(share_errs)))
    ne = res["nu_summary"]["status"] == "NOT_EVALUABLE"
    n_flux_ok = sum(1 for s in res["edge_status"] if s == "ok")
    all_ok &= _report("uniform sink: nu_eff refuses (NOT_EVALUABLE)", ne,
                      "nu_summary status = %s, %d edges passed the floors "
                      "(0 expected: there is no transport to measure)"
                      % (res["nu_summary"]["status"], n_flux_ok))
    ne_l = res["nu_lagr_summary"]["status"] == "NOT_EVALUABLE"
    all_ok &= _report("uniform sink: Lagrangian nu also refuses", ne_l,
                      "nu_lagr_summary status = %s (no torque flux exists to "
                      "measure)" % res["nu_lagr_summary"]["status"])

    # ---- arm F: pre-merger refusal ----------------------------------------
    x1, y1, z1, m1, _ = _sphere(1000, 2.0, seed=71)
    x2, y2, z2, m2, _ = _sphere(1000, 2.0, seed=72)
    xx = np.concatenate([x1 - 8.0, x2 + 8.0])
    yy = np.concatenate([y1, y2])
    zz = np.concatenate([z1, z2])
    mm2 = np.concatenate([m1, m2]) / 2.0
    star = np.concatenate([np.zeros(1000, dtype=np.uint8), np.ones(1000, dtype=np.uint8)])
    vv = np.zeros(2000)
    frames = [PSet(tt, xx, yy, zz, vv, vv, mm2, star) for tt in tgrid[:5]]
    try:
        analyze_window(frames, BIN, 12.0, MINC)
        refused, why = False, "no refusal raised"
    except Refusal as exc:
        refused, why = True, str(exc)[:90]
    all_ok &= _report("two separated stars: analysis REFUSES", refused, why)

    # ---- arm G: short window refusal --------------------------------------
    try:
        analyze_window(frames[:3], BIN, 12.0, MINC)
        refused, why = False, "no refusal raised"
    except Refusal as exc:
        refused, why = True, str(exc)[:90]
    all_ok &= _report("3-snapshot window: analysis REFUSES", refused, why)

    print("selftest: %s" % ("ALL PASS" if all_ok else "FAILURES PRESENT"))
    return 0 if all_ok else 1


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rundir", nargs="?", default=None)
    ap.add_argument("--tmin", type=float, default=None, help="window start (code time)")
    ap.add_argument("--tmax", type=float, default=None, help="window end (code time)")
    ap.add_argument("--bin", type=float, default=0.5,
                    help="cylindrical-radius bin width in CODE units (default "
                         "0.5 = %.2f km). QUOTE THIS beside any number." % (0.5 * KM_PER_CODE))
    ap.add_argument("--rmax", type=float, default=10.0,
                    help="outer radius of the binned profile (code units; "
                         "totals still include ALL particles)")
    ap.add_argument("--min-count", type=int, default=15,
                    help="bins with fewer particles are excluded from fits (default 15)")
    ap.add_argument("--stride", type=int, default=1,
                    help="use every k-th snapshot in the window")
    ap.add_argument("--post-merger-tmin", type=float, default=None,
                    help="caller attests t >= this is post-merger; overrides "
                         "the two-star detector (which still prints its opinion)")
    ap.add_argument("--sep-factor", type=float, default=1.0,
                    help="merged means star-tag COM separation <= this factor "
                         "x half-mass radius (default 1.0; measured 1.39 pre- "
                         "vs 0.5-0.9 post-merger in a quark-star merger test)")
    ap.add_argument("--report", default=None, help="write a JSON receipt here")
    ap.add_argument("--selftest", action="store_true",
                    help="run the synthetic-truth arms and exit (0 only if all pass)")
    args = ap.parse_args()

    if args.selftest:
        sys.exit(selftest())
    if not args.rundir:
        ap.error("rundir is required unless --selftest")
    try:
        sys.exit(run_analysis(args))
    except Refusal as exc:
        print("REFUSED: %s" % exc)
        if args.report:
            with open(args.report, "w") as fh:
                json.dump({"run": os.path.basename(os.path.normpath(args.rundir)),
                           "refused": str(exc)}, fh, indent=2)
            print("wrote %s (refusal receipt)" % args.report)
        sys.exit(2)


if __name__ == "__main__":
    main()
