#!/usr/bin/env python3
"""Tidal Love number: ONE entry point, analytic vs measured, with the gap shown.

WHY THIS EXISTS
---------------
Two independent instruments already live in this repository and neither of them
knows about the other:

  * ``tools/tidal_love_tov.py``      -- k2 and Lambda from the EOS and rho_c, by
                                       re-integrating TOV + the Hinderer l=2
                                       equation, WITH the Damour-Nagar /
                                       Postnikov surface energy-density jump that
                                       self-bound quark stars require.
  * ``tools/tidal_love_measure.py``  -- k2 and Lambda measured from the induced
                                       quadrupole of an evolved SPH binary.

The scientifically interesting number is neither of them alone: it is the RATIO.
"Does the star we are actually evolving still have the deformability the initial
data said it had?" is a question about the simulation, not about either tool.
This file asks it, and -- the whole point -- it is built so that the answer is
allowed to be "no".

HANDOFF Sec. 3 binds this file:
  * every check below has a stated way to FAIL, and the selftest carries five
    controls that MUST be detected (a wrong analytic star, the wrong radius
    convention, a suppressed surface-jump correction, a perturbed stellar
    identity, and a correct-k2-but-non-adiabatic window that must NOT be
    allowed to claim agreement);
  * every number is printed beside the window / bin / assumption that produced
    it;
  * the driver REFUSES (exit 2) rather than guessing;
  * a disagreement is a RESULT and is printed in a banner, never swallowed.

IT IMPORTS THE TWO MODULES AND DUPLICATES NONE OF THEIR PHYSICS.  No TOV
integration, no quadrupole, no Love-number algebra is re-implemented here.  The
only formulas written in this file are (a) the comparison itself and (b) the
INVERSE construction of a synthetic truth in the selftest, which must be
independent of the tools for the test to mean anything.

WHAT IS COMPARED, EXACTLY
-------------------------
Convention matching is the first thing that can go wrong, so it is pinned:

    analytic  k2_a       from tools/tidal_love_tov.py, defined with the AREAL
                         radius R of its own TOV integration.
    measured  k2_areal   from tools/tidal_love_measure.py, defined with
                         R_areal taken from the star's .xstar.json sidecar.

Those two radii are the same quantity, so ``k2_areal`` is the convention-matched
partner and it is the ONLY measured k2 the verdict uses.  The same tool also
reports ``k2_bar`` (isotropic/conformal coordinate radius); comparing that to
k2_a would be wrong by ``(R_areal/Rbar)^5`` ~ 2.8, and selftest arm R proves the
driver detects exactly that mistake.

    ratio_k2     = k2_measured_window_mean / k2_analytic
    ratio_Lambda = Lambda_measured_window_mean / Lambda_analytic

Lambda is radius-convention free on both sides, so ``ratio_Lambda`` must equal
``ratio_k2`` to within 5 x the stellar-identity residual (below).  That equality
is itself a gate: if it trips, one of the two sides has silently changed
convention.  This is a check that can fail.

STELLAR IDENTITY (a refusal, not a warning)
-------------------------------------------
Before any ratio is formed, the driver verifies that the star the analytic side
integrated IS the star the measurement used:

    |M_tov / M_grav(sidecar) - 1| <= IDENTITY_M_TOL   (1e-3)
    |R_tov / R_areal(sidecar) - 1| <= IDENTITY_R_TOL  (1e-3)

The artifact path itself comes from the run receipt's ``binary_star_A_artifact``
/ ``_B_``; the driver never guesses which stars a run used.  If the receipt names
none, it refuses.

THE AGREEMENT BAND (pre-registered, built only from the measurement's own
printed systematics -- no free knob is tuned to make anything agree)
-------------------------------------------------------------------
    s_stat  = relative scatter of k2 over the usable window (std/mean)
    s_fs    = max (R_areal/d)^2 over the window -- the relative order of the
              terms the point-mass tidal field neglects
    s_ew    = the m(1+u) energy-weight sensitivity reported by the measurement
    s_num   = the analytic k2 step-refinement spread (its own error bar)
    f_lag   = (3 cos^2 lag_max - 1)/2, the EXACT suppression a rigid bulge
              misaligned by lag_max suffers under the projection onto E
              (certified to 1e-9 by tidal_love_measure's 45-degree control arm)

    band    = max(AGREE_FLOOR, s_stat + s_fs + s_ew + s_num)
    admitted interval for the analytic k2:
        [ k2_m * (1 - band) ,  k2_m * (1/f_lag) * (1 + band) ]

The upper side alone carries 1/f_lag because the misalignment can only SUPPRESS
the measured response, never inflate it -- it is a one-sided systematic and it
is applied one-sidedly.  If ``lag_max >= 54.7356 deg`` then ``3cos^2-1 <= 0``:
the projection has lost its sensitivity entirely and the driver refuses
(NOT_EVALUABLE_MISALIGNED) instead of dividing by ~0.

PER-STAR VERDICT (pre-registered ladder)
----------------------------------------
  NOT_EVALUABLE_MEASUREMENT   the measurement itself produced no number
  NOT_EVALUABLE_MISALIGNED    lag_max >= 54.74 deg; the projection is blind
  NOT_EVALUABLE_NONADIABATIC  a number exists but the window is NON_ADIABATIC or
                              NO_PLATEAU -- k2 is a STATIC response coefficient,
                              so this window cannot support a k2 claim at all.
                              A secondary, clearly-subordinate consistency label
                              (CONSISTENT_WITHIN_SYSTEMATICS /
                              INCONSISTENT_EVEN_WITH_SYSTEMATICS) is still
                              printed, because "we cannot measure k2 here, and
                              also the numbers are a factor 7 apart" and "we
                              cannot measure k2 here, but the numbers overlap"
                              are different scientific statements.
  AGREE_WITHIN_<X>PCT         adiabatic + plateau, and k2_a inside the band
  DISAGREE_BY_FACTOR_<f>      adiabatic + plateau, and k2_a outside the band

THE SURFACE-JUMP DISCRIMINANT (the one thing this comparison CAN settle on a
non-adiabatic run)
------------------------------------------------------------------------------
For a self-bound star the analytic tool reports k2 both with and without the
surface energy-density jump, and they differ by a factor ~7.  A factor-7
question survives a +-50% systematic band even when a 20% question does not.  So
the driver forms

    ln_dev_jump   = |ln(k2_m / k2_a_with_jump)|
    ln_dev_nojump = |ln(k2_m / k2_a_without_jump)|

and pre-registers: SUPPORTS_JUMP if ln_dev_jump < ln_dev_nojump - ln(2),
SUPPORTS_NO_JUMP if the reverse, else INCONCLUSIVE.  NOT_APPLICABLE when the
jump term did not fire (hadronic stars, where the two routes are identical).
This is falsifiable in both directions: had the measured quadrupole come out at
k2 ~ 0.03 it would have read SUPPORTS_NO_JUMP and the analytic tool would have
been in trouble.

EXIT CODES
----------
  0  ran; the verdict (including DISAGREE) is printed.  A disagreement is a
     result, not a crash -- pass --fail-on-disagree if a caller wants it to be
     one.
  1  a pre-registered GATE failed: stellar identity, the ratio_Lambda ==
     ratio_k2 consistency, the analytic step-convergence or profile
     cross-validation, or (in --selftest) any arm of either sub-tool.
  2  NOT_EVALUABLE / refusal.

USAGE
    python tools/tidal_love.py --star stars/MYSTAR.xstar
    python tools/tidal_love.py --run runs/MYRUN \
                               --report report_tidal_love.json
    python tools/tidal_love.py --selftest
"""

import argparse
import glob
import json
import math
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import tidal_love_tov as tov            # noqa: E402
import tidal_love_measure as meas       # noqa: E402


# ==========================================================================
# PRE-REGISTERED CONSTANTS.  Changing one changes a published verdict; each is
# quoted next to every number it gates.
# ==========================================================================

IDENTITY_M_TOL = 1.0e-3   # |M_tov/M_sidecar - 1| above this -> REFUSE
IDENTITY_R_TOL = 1.0e-3   # |R_tov/R_areal_sidecar - 1| above this -> REFUSE
AGREE_FLOOR = 0.05        # the band never shrinks below +-5%, however clean
LAMBDA_K2_SLACK = 5.0     # ratio_Lambda/ratio_k2 - 1 allowed = SLACK*(dM+dR)+1e-9
LAG_BLIND_DEG = math.degrees(math.acos(math.sqrt(1.0 / 3.0)))   # 54.7356...
JUMP_DECISIVE_LN = math.log(2.0)   # one route must be 2x closer in log space

VERDICT_RANK = {
    "AGREE": 0,
    "NOT_EVALUABLE_NONADIABATIC": 1,
    "NOT_EVALUABLE_MISALIGNED": 2,
    "NOT_EVALUABLE_MEASUREMENT": 3,
    "DISAGREE": 4,
}


class Refusal(Exception):
    """NOT_EVALUABLE: the driver will not guess.  -> exit 2."""


class Failure(Exception):
    """A pre-registered gate was exceeded.  -> exit 1."""


# ==========================================================================
# 1.  RESOLVING WHICH STARS A RUN USED  (read-only, from the run receipt)
# ==========================================================================

def resolve_artifacts(rundir, star_a=None, star_b=None):
    """{tag: metadata} for the run's two stars, via the measure module's own
    receipt reader -- so the driver and the measurement can never disagree
    about which artifact is star A.

    Raises Refusal if the receipt names no artifacts and none were passed.
    """
    try:
        return meas.star_metadata(rundir, star_a, star_b)
    except meas.Refusal as exc:
        raise Refusal(str(exc))


def artifact_abspath(artifact):
    p = artifact if os.path.isabs(artifact) else os.path.join(_ROOT, artifact)
    return p.replace("\\", "/")


def resolution_context(rundir):
    """N per star and whether a resolution LADDER exists in runs/ for this pair.

    A resolution claim needs two runs of the same launch at different N.  This
    driver cannot run simulations, so the honest output is either "a sibling
    exists, here it is" or NOT_EVALUABLE -- never a guess about convergence.
    """
    rec = meas.load_receipt(rundir)
    a = rec.get("binary_star_A_artifact")
    b = rec.get("binary_star_B_artifact")
    out = {
        "run": os.path.basename(os.path.normpath(rundir)),
        "N_realized_A": rec.get("N_realized_A"),
        "N_realized_B": rec.get("N_realized_B"),
        "N_total": rec.get("N_total"),
        "nngb": rec.get("nngb"),
        "star_A_artifact": a, "star_B_artifact": b,
    }
    siblings = []
    if a and b:
        runs_root = os.path.join(_ROOT, "runs")
        for d in sorted(glob.glob(os.path.join(runs_root, "*"))):
            if not os.path.isdir(d):
                continue
            if os.path.normpath(d) == os.path.normpath(os.path.join(_ROOT, rundir)) \
               or os.path.basename(d) == out["run"]:
                continue
            try:
                r2 = meas.load_receipt(d)
            except Exception:
                continue
            if not r2:
                continue
            if r2.get("binary_star_A_artifact") == a and \
               r2.get("binary_star_B_artifact") == b:
                siblings.append({"run": os.path.basename(d),
                                 "N_total": r2.get("N_total"),
                                 "nngb": r2.get("nngb")})
    ladder = [s for s in siblings
              if s.get("N_total") not in (None, out["N_total"])]
    out["same_pair_runs"] = siblings
    out["ladder_runs"] = ladder
    out["ladder_status"] = "AVAILABLE" if ladder else "NOT_EVALUABLE"
    out["ladder_note"] = (
        "runs/ contains %d other run(s) built from the same two artifacts, of "
        "which %d differ in N_total; a resolution ladder for the tidal response "
        "would need one of those measured too. This driver does not run "
        "simulations, so no convergence claim is made here."
        % (len(siblings), len(ladder)))
    return out


# ==========================================================================
# 2.  THE ANALYTIC SIDE  (delegated; cached because a pair can reuse one star)
# ==========================================================================

_ANALYTIC_CACHE = {}


def analytic_for_artifact(artifact, dr_div=tov.DEFAULT_DR_DIV,
                          rho_floor_frac=tov.DEFAULT_RHO_FLOOR_FRAC,
                          allow_no_profile=False):
    """tools/tidal_love_tov.k2_from_star on the artifact named by the receipt."""
    path = artifact_abspath(artifact)
    key = (path, dr_div, rho_floor_frac, allow_no_profile)
    if key in _ANALYTIC_CACHE:
        return _ANALYTIC_CACHE[key]
    try:
        out = tov.k2_from_star(path, dr_div=dr_div,
                               rho_floor_frac=rho_floor_frac,
                               allow_no_profile=allow_no_profile)
    except tov.Refusal as exc:
        raise Refusal("analytic side refused for %s: %s" % (artifact, exc))
    except tov.Failure as exc:
        raise Failure("analytic side FAILED for %s: %s" % (artifact, exc))
    out["artifact"] = artifact
    _ANALYTIC_CACHE[key] = out
    return out


def analytic_gates(ana):
    """The analytic side's own pre-registered gates, restated here so a driver
    run cannot quietly publish a number the sub-tool had already condemned."""
    g = []
    it = ana.get("integration", {})
    if it.get("step_converged") is False:
        g.append("analytic k2 is NOT step-converged (spread %.2e > %.0e) for %s"
                 % (it.get("k2_step_spread_rel", float("nan")),
                    it.get("k2_step_spread_tolerance", float("nan")),
                    ana.get("star")))
    pc = ana.get("profile_crosscheck", {})
    if pc.get("status") == "FAIL":
        g.append("analytic profile cross-validation FAILED for %s (%s)"
                 % (ana.get("star"), "; ".join(pc.get("failures", []))))
    ec = ana.get("eos_crosscheck", {})
    if ec.get("pass") is False:
        g.append("analytic EOS reconstruction disagrees with the sidecar for %s"
                 % ana.get("star"))
    return g


# ==========================================================================
# 3.  STELLAR IDENTITY -- are the two sides even talking about the same star?
# ==========================================================================

def verify_identity(ana, ms):
    """Compare the analytic TOV's own M, R against the sidecar M_grav, R_areal
    that the MEASUREMENT used for M_c and for the k2_areal radius.

    Returns the residuals.  Raises Refusal when either exceeds its tolerance:
    without this, a stale sidecar or a coarse integration would be silently
    absorbed into the ratio and reported as physics.
    """
    dM = abs(ana["M"] / ms["M_grav"] - 1.0)
    dR = abs(ana["R"] / ms["R_areal"] - 1.0)
    same_artifact = (os.path.basename(str(ana.get("artifact", ""))) ==
                     os.path.basename(str(ms.get("artifact", ""))))
    res = {"M_tov": ana["M"], "M_sidecar": ms["M_grav"], "M_rel_dev": dM,
           "R_tov": ana["R"], "R_sidecar_areal": ms["R_areal"], "R_rel_dev": dR,
           "tolerances": {"M": IDENTITY_M_TOL, "R": IDENTITY_R_TOL},
           "artifact_analytic": ana.get("artifact"),
           "artifact_measured": ms.get("artifact"),
           "same_artifact": bool(same_artifact),
           "status": "PASS"}
    bad = []
    if dM > IDENTITY_M_TOL:
        bad.append("M %.3e > %.0e" % (dM, IDENTITY_M_TOL))
    if dR > IDENTITY_R_TOL:
        bad.append("R %.3e > %.0e" % (dR, IDENTITY_R_TOL))
    if not same_artifact:
        bad.append("artifact names differ (%s vs %s)"
                   % (ana.get("artifact"), ms.get("artifact")))
    if bad:
        res["status"] = "FAIL"
        res["failures"] = bad
        raise Refusal(
            "stellar identity: the analytic star and the measured star are not "
            "the same object -- %s. Every ratio below would be meaningless, so "
            "none is formed." % "; ".join(bad))
    return res


# ==========================================================================
# 4.  THE COMPARISON KERNEL
# ==========================================================================

def systematic_band(ana, ms, agree_floor=AGREE_FLOOR):
    """The pre-registered agreement band, assembled ONLY from numbers the two
    sub-tools already print.  Nothing here is fitted."""
    pl = ms["k2_areal"]
    sysd = ms["systematics"]
    ad = ms["adiabaticity"]

    s_stat = float(abs(pl["rel_scatter"]))
    s_fs = float(sysd["finite_size_R_over_d_sq_max"])
    s_ew = float(sysd.get("energy_weight_systematic") or 0.0)
    s_num = float(ana["integration"].get("k2_step_spread_rel") or 0.0)
    lag = float(ad["max_abs_lag_deg"])

    band = max(agree_floor, s_stat + s_fs + s_ew + s_num)
    blind = abs(lag) >= LAG_BLIND_DEG
    f_lag = (3.0 * math.cos(math.radians(lag)) ** 2 - 1.0) / 2.0
    return {
        "s_stat_window_scatter": s_stat,
        "s_finite_size_R_over_d_sq": s_fs,
        "s_energy_weight": s_ew,
        "s_analytic_step_spread": s_num,
        "agree_floor": agree_floor,
        "band_symmetric": band,
        "lag_max_deg": lag,
        "lag_suppression_f": f_lag,
        "lag_blind_threshold_deg": LAG_BLIND_DEG,
        "lag_blind": bool(blind),
        "formula": ("band = max(%.2f, s_stat + s_fs + s_ew + s_num); the "
                    "analytic k2 is admitted in [k2_m*(1-band), "
                    "k2_m*(1/f_lag)*(1+band)] with f_lag = (3cos^2(lag_max)-1)/2"
                    % agree_floor),
    }


def compare_star(ana, ms, agree_floor=AGREE_FLOOR):
    """Head-to-head for one star.

    `ana` is a tools/tidal_love_tov.k2_from_star() dict.
    `ms`  is one entry of tools/tidal_love_measure.analyze_run()['per_star'].

    Returns a dict.  Raises Refusal only when no ratio can be formed at all.
    """
    if ms.get("status") != "EVALUABLE":
        return {"verdict": "NOT_EVALUABLE_MEASUREMENT",
                "verdict_reason": ms.get("reason", "the measurement produced "
                                                   "no evaluable window"),
                "consistency": "NOT_EVALUABLE",
                "measured_status": ms.get("status"),
                "analytic": _ana_summary(ana)}

    identity = verify_identity(ana, ms)
    band = systematic_band(ana, ms, agree_floor)

    k2_m = float(ms["k2_areal"]["mean"])
    lam_m = float(ms["Lambda"]["mean"])
    k2_a = float(ana["k2"])
    lam_a = float(ana["Lambda"])
    k2_a_nj = float(ana["k2_without_surface_jump"])
    lam_a_nj = float(ana["Lambda_without_surface_jump"])

    ratio_k2 = k2_m / k2_a
    ratio_lam = lam_m / lam_a
    ratio_k2_nj = k2_m / k2_a_nj if k2_a_nj != 0 else float("inf")

    # ---- internal consistency: Lambda is R-free on BOTH sides, so the two
    # ratios must coincide to within the identity residual.  A gate, not a note.
    slack = LAMBDA_K2_SLACK * (identity["M_rel_dev"] + identity["R_rel_dev"]) + 1e-9
    lam_k2_dev = abs(ratio_lam / ratio_k2 - 1.0) if ratio_k2 != 0 else float("inf")
    lam_gate = {
        "ratio_k2": ratio_k2, "ratio_Lambda": ratio_lam,
        "rel_dev": lam_k2_dev, "allowance": slack,
        "status": "PASS" if lam_k2_dev <= slack else "FAIL",
        "meaning": ("Lambda = (2/3) k2 (R/M)^5 on both sides, so the two ratios "
                    "differ only through (R_areal M_tov)/(R_tov M_grav) raised "
                    "to the 5th power. A FAIL means one side changed convention."),
    }

    # ---- the interval test -------------------------------------------------
    if band["lag_blind"]:
        verdict, reason = "NOT_EVALUABLE_MISALIGNED", (
            "max |lag| = %.1f deg >= %.4f deg: the projection factor "
            "(3cos^2-1)/2 is <= 0, so the measured Q_nn carries no usable "
            "information about the aligned tidal response"
            % (band["lag_max_deg"], LAG_BLIND_DEG))
        lo = hi = None
        inside = None
    else:
        lo = k2_m * (1.0 - band["band_symmetric"])
        hi = k2_m * (1.0 / band["lag_suppression_f"]) * (1.0 + band["band_symmetric"])
        inside = bool(lo <= k2_a <= hi)
        adiab = ms["adiabaticity"]["verdict"]
        plat = ms["k2_areal"]["verdict"]
        if adiab != "ADIABATIC" or plat != "PLATEAU":
            verdict = "NOT_EVALUABLE_NONADIABATIC"
            reason = ("the window is %s / %s: k2 is a STATIC response "
                      "coefficient, so this window cannot support a k2 claim "
                      "however close the numbers are. %s"
                      % (adiab, plat, "; ".join(ms["k2_areal"]["reasons"])))
        elif inside:
            # Rounded UP to 0.1%, never truncated: "AGREE_WITHIN_22PCT" must
            # not be printed for a 22.9% gap.
            verdict = ("AGREE_WITHIN_%gPCT"
                       % (math.ceil(1000.0 * abs(ratio_k2 - 1.0)) / 10.0))
            reason = ("k2_analytic = %.6f lies inside the admitted interval "
                      "[%.6f, %.6f] built from the measurement's own "
                      "systematics" % (k2_a, lo, hi))
        else:
            f = ratio_k2 if ratio_k2 >= 1 else 1.0 / ratio_k2
            verdict = "DISAGREE_BY_FACTOR_%.2f" % f
            reason = ("k2_analytic = %.6f lies OUTSIDE the admitted interval "
                      "[%.6f, %.6f]; no combination of the stated systematics "
                      "closes the gap" % (k2_a, lo, hi))

    # secondary consistency label, always computed, subordinate to `verdict`
    if inside is None:
        consistency = "NOT_EVALUABLE"
    else:
        consistency = ("CONSISTENT_WITHIN_SYSTEMATICS" if inside
                       else "INCONSISTENT_EVEN_WITH_SYSTEMATICS")

    # ---- surface-jump discriminant ----------------------------------------
    if not ana.get("jump_fired"):
        jump = {"status": "NOT_APPLICABLE",
                "reason": ("the surface energy-density jump did not fire for "
                           "this star (Dy = %+.2e); the with- and without-jump "
                           "analytic k2 are identical to %.1e, so the "
                           "measurement cannot discriminate what does not differ"
                           % (ana["jump_dy"],
                              abs(k2_a_nj / k2_a - 1.0) if k2_a else float("nan")))}
    else:
        d_j = abs(math.log(ratio_k2)) if ratio_k2 > 0 else float("inf")
        d_n = abs(math.log(ratio_k2_nj)) if ratio_k2_nj > 0 else float("inf")
        if d_j < d_n - JUMP_DECISIVE_LN:
            st = "SUPPORTS_JUMP"
        elif d_n < d_j - JUMP_DECISIVE_LN:
            st = "SUPPORTS_NO_JUMP"
        else:
            st = "INCONCLUSIVE"
        jump = {"status": st,
                "k2_analytic_with_jump": k2_a,
                "k2_analytic_without_jump": k2_a_nj,
                "Lambda_analytic_without_jump": lam_a_nj,
                "jump_dy": ana["jump_dy"],
                "analytic_jump_factor": ana.get("k2_jump_effect_ratio"),
                "ratio_measured_over_with_jump": ratio_k2,
                "ratio_measured_over_without_jump": ratio_k2_nj,
                "ln_dev_with_jump": d_j, "ln_dev_without_jump": d_n,
                "decisive_margin_ln": JUMP_DECISIVE_LN,
                "rule": ("SUPPORTS_JUMP iff |ln(k2_m/k2_a)| < "
                         "|ln(k2_m/k2_a_nojump)| - ln 2 (one route at least 2x "
                         "closer in log space); reversed -> SUPPORTS_NO_JUMP; "
                         "else INCONCLUSIVE")}

    return {
        "verdict": verdict,
        "verdict_reason": reason,
        "consistency": consistency,
        "identity": identity,
        "band": band,
        "admitted_interval_k2_analytic": None if lo is None else [lo, hi],
        "analytic_inside_interval": inside,
        "analytic": _ana_summary(ana),
        "measured": _meas_summary(ms),
        "ratios": {
            "k2": ratio_k2, "k2_rel_diff": ratio_k2 - 1.0,
            "Lambda": ratio_lam, "Lambda_rel_diff": ratio_lam - 1.0,
            "k2_over_window_min": float(ms["k2_areal"]["min"]) / k2_a,
            "k2_over_window_max": float(ms["k2_areal"]["max"]) / k2_a,
            "k2_delagged": (k2_m / band["lag_suppression_f"] / k2_a
                            if not band["lag_blind"] else None),
            "k2_bar_unmatched_convention": float(ms["k2_bar"]["mean"]) / k2_a,
        },
        "lambda_k2_consistency": lam_gate,
        "surface_jump_discriminant": jump,
    }


def _ana_summary(ana):
    it = ana.get("integration", {})
    pc = ana.get("profile_crosscheck", {})
    return {
        "star": ana.get("star"), "artifact": ana.get("artifact"),
        "eos": ana.get("eos"), "rho_c": ana.get("rho_c"),
        "M": ana.get("M"), "R_code": ana.get("R"), "R_km": ana.get("R_km"),
        "C": ana.get("C"),
        "k2": ana.get("k2"), "Lambda": ana.get("Lambda"),
        "k2_without_surface_jump": ana.get("k2_without_surface_jump"),
        "Lambda_without_surface_jump": ana.get("Lambda_without_surface_jump"),
        "jump_fired": ana.get("jump_fired"), "jump_dy": ana.get("jump_dy"),
        "k2_step_spread_rel": it.get("k2_step_spread_rel"),
        "step_converged": it.get("step_converged"),
        "dr_div": it.get("dr_div"), "rho_floor_frac": it.get("rho_floor_frac"),
        "profile_crosscheck_status": pc.get("status"),
        "plausibility_notes": ana.get("plausibility_notes"),
    }


def _meas_summary(ms):
    return {
        "artifact": ms.get("artifact"), "eos": ms.get("eos"),
        "M_grav": ms.get("M_grav"), "R_areal": ms.get("R_areal"),
        "Rbar": ms.get("Rbar"),
        "n_snapshots": ms.get("n_snapshots"),
        "t_start": ms.get("t_start"), "t_end": ms.get("t_end"),
        "k2_areal": ms.get("k2_areal"), "k2_bar": ms.get("k2_bar"),
        "Lambda": ms.get("Lambda"),
        "k2_bar_over_k2_areal": ms.get("k2_bar_over_k2_areal"),
        "adiabaticity": ms.get("adiabaticity"),
        "systematics": ms.get("systematics"),
        "flags": ms.get("flags"),
    }


def overall_verdict(per_star):
    """Worst-rank label, with every star's own verdict carried in the string."""
    def rank(v):
        for k, r in VERDICT_RANK.items():
            if v.startswith(k):
                return r
        return VERDICT_RANK["DISAGREE"]
    if not per_star:
        return "NOT_EVALUABLE_MEASUREMENT (no star was evaluable)"
    worst = max(per_star.values(), key=lambda c: rank(c["verdict"]))["verdict"]
    head = worst.split("_BY_")[0].split("_WITHIN_")[0]
    detail = "; ".join("%s: %s" % (lab, per_star[lab]["verdict"])
                       for lab in sorted(per_star))
    return "%s  [%s]" % (head, detail)


# ==========================================================================
# 5.  THE FULL RUN COMPARISON
# ==========================================================================

CAVEATS_STATIC = [
    ("non-adiabatic launch",
     "these binaries start from a SUPERPOSITION of two spherical TOV stars, "
     "i.e. the tidal field is switched on as a step. The measured k2(t) is the "
     "underdamped response to that step, not a static equilibrium tide. k2 is "
     "defined only in the adiabatic limit; the A_orb / A_rad / lag numbers "
     "printed above are how far from it this run is."),
    ("R convention",
     "the analytic k2 uses the TOV AREAL radius; the snapshot coordinates are "
     "isotropic/conformal. Only k2_areal is convention-matched. Comparing the "
     "measured k2_bar to the analytic k2 would be wrong by (R_areal/Rbar)^5, "
     "printed per star. Lambda is free of the convention and is the headline."),
    ("resolution",
     "no resolution ladder for the tidal response exists: this driver cannot "
     "run simulations, and the run's N is printed so nobody assumes one was "
     "done. SPH quadrupoles at ~1e3 particles/star are sampled by ~50-neighbour "
     "kernels whose smoothing length is a sizable fraction of the star."),
    ("CFC gauge and the quadrupole weight",
     "the measured Q_ij is built from particle REST masses at conformally-flat "
     "coordinate positions -- not psi^6-weighted, not an energy density (the "
     "snapshots store neither W nor psi). The analytic Q is the Schwarzschild-"
     "areal linear-response quadrupole. No gauge transformation relates them; "
     "the m(1+u) sensitivity in the band is a lower bound on that systematic."),
    ("cold vs evolved matter",
     "the analytic k2 is an INITIAL-DATA Love number: cold, barotropic, "
     "non-rotating, unmagnetised, l=2 only. The measured star has been evolved, "
     "has a thermal history and a spin, and is being tidally driven. They are "
     "not required to be equal; the comparison measures how far apart they are."),
]


def compare_run(rundir, tmin=None, tmax=None, stride=1, star_a=None, star_b=None,
                dr_div=tov.DEFAULT_DR_DIV,
                rho_floor_frac=tov.DEFAULT_RHO_FLOOR_FRAC,
                allow_no_profile=False, agree_floor=AGREE_FLOOR,
                contact_factor=meas.CONTACT_FACTOR,
                transient_dyn=meas.TRANSIENT_DYN, snr_min=meas.SNR_MIN,
                min_snapshots=meas.MIN_SNAPSHOTS):
    """Measured (delegated) + analytic (delegated) + the comparison."""
    metas = resolve_artifacts(rundir, star_a, star_b)

    # ---- measured -------------------------------------------------------
    try:
        mres = meas.analyze_run(rundir, tmin=tmin, tmax=tmax, stride=stride,
                                star_a=star_a, star_b=star_b,
                                contact_factor=contact_factor,
                                transient_dyn=transient_dyn, snr_min=snr_min,
                                min_snapshots=min_snapshots, meta=metas)
    except meas.Refusal as exc:
        raise Refusal("measured side refused for %s: %s" % (rundir, exc))
    mjson = meas.result_json(mres)

    # ---- analytic, per star, cached by artifact -------------------------
    analytic, gates = {}, []
    for tag in (0, 1):
        lab = metas[tag]["label"]
        analytic[lab] = analytic_for_artifact(
            metas[tag]["artifact"], dr_div=dr_div,
            rho_floor_frac=rho_floor_frac, allow_no_profile=allow_no_profile)
        gates.extend(analytic_gates(analytic[lab]))

    # ---- comparison ------------------------------------------------------
    per_star, refusals = {}, {}
    for lab in sorted(mres["per_star"]):
        try:
            per_star[lab] = compare_star(analytic[lab], mres["per_star"][lab],
                                         agree_floor=agree_floor)
        except Refusal as exc:
            refusals[lab] = str(exc)
    if not per_star:
        raise Refusal("no star could be compared: %s"
                      % "; ".join("%s -- %s" % kv for kv in refusals.items()))

    for lab, c in per_star.items():
        if c.get("lambda_k2_consistency", {}).get("status") == "FAIL":
            g = c["lambda_k2_consistency"]
            gates.append("star %s: ratio_Lambda/ratio_k2 - 1 = %.3e > allowance "
                         "%.3e -- the two sides are not using the same (M, R)"
                         % (lab, g["rel_dev"], g["allowance"]))

    return {
        "run": os.path.basename(os.path.normpath(rundir)),
        "rundir": rundir,
        "measured": mjson,
        "measured_raw": mres,
        "analytic": {lab: analytic[lab] for lab in analytic},
        "comparison": per_star,
        "comparison_refusals": refusals,
        "overall_verdict": overall_verdict(per_star),
        "gate_failures": gates,
        "resolution": resolution_context(rundir),
    }


# ==========================================================================
# 6.  PRINTING -- the sub-tools print their own detail; this adds the head-to-
#     head table, the banner, and the caveats.
# ==========================================================================

def _bar(ch="="):
    print(ch * 78)


def print_run_comparison(res, verbose=True):
    if verbose:
        _bar()
        print("PART 1 -- MEASURED (delegated verbatim to "
              "tools/tidal_love_measure.py)")
        _bar()
        meas.print_result(res["measured_raw"])
        print()
        _bar()
        print("PART 2 -- ANALYTIC (delegated verbatim to "
              "tools/tidal_love_tov.py)")
        _bar()
        for lab in sorted(res["analytic"]):
            print("--- star %s ---" % lab)
            tov.print_result(res["analytic"][lab])
            print()

    _bar()
    print("PART 3 -- HEAD TO HEAD   run %s" % res["run"])
    _bar()
    print("Convention: analytic k2 (TOV areal radius) vs measured k2_areal "
          "(sidecar R_areal).")
    print("Measured column is the WINDOW MEAN with the window's own [min, max]; "
          "it is not")
    print("a plateau unless the verdict says PLATEAU.")
    print()

    hdr = ("%-4s %-30s %10s %10s %8s %10s %10s %8s"
           % ("star", "artifact / EOS", "k2_ana", "k2_meas", "ratio",
              "Lam_ana", "Lam_meas", "ratio"))
    print(hdr)
    print("-" * len(hdr))
    for lab in sorted(res["comparison"]):
        c = res["comparison"][lab]
        a = c["analytic"]
        if c["verdict"] == "NOT_EVALUABLE_MEASUREMENT":
            print("%-4s %-30s %10.5f %10s %8s %10.1f %10s %8s"
                  % (lab, (a["star"] or "?")[:30], a["k2"], "--", "--",
                     a["Lambda"], "--", "--"))
            continue
        m = c["measured"]
        r = c["ratios"]
        print("%-4s %-30s %10.5f %10.5f %8.3f %10.1f %10.1f %8.3f"
              % (lab, (a["star"] or "?")[:30], a["k2"], m["k2_areal"]["mean"],
                 r["k2"], a["Lambda"], m["Lambda"]["mean"], r["Lambda"]))
    print()

    for lab in sorted(res["comparison"]):
        c = res["comparison"][lab]
        a = c["analytic"]
        print("-" * 78)
        print("STAR %s -- %s   (%s)" % (lab, a["star"], a["eos"]))
        if c["verdict"] == "NOT_EVALUABLE_MEASUREMENT":
            print("  VERDICT: NOT_EVALUABLE_MEASUREMENT -- %s"
                  % c["verdict_reason"])
            continue
        m = c["measured"]
        r = c["ratios"]
        b = c["band"]
        idn = c["identity"]
        ad = m["adiabaticity"]
        pl = m["k2_areal"]

        print("  identity   : [%s] M_tov %.8f vs sidecar %.8f (%.2e, tol %.0e); "
              "R_tov %.8f vs %.8f (%.2e, tol %.0e)"
              % (idn["status"], idn["M_tov"], idn["M_sidecar"], idn["M_rel_dev"],
                 IDENTITY_M_TOL, idn["R_tov"], idn["R_sidecar_areal"],
                 idn["R_rel_dev"], IDENTITY_R_TOL))
        print("  analytic   : k2 = %.6f  Lambda = %.1f   [dr_div %s, "
              "rho_floor_frac %.0e, step spread %.1e, profile x-check %s]"
              % (a["k2"], a["Lambda"], a["dr_div"], a["rho_floor_frac"],
                 a["k2_step_spread_rel"] if a["k2_step_spread_rel"] is not None
                 else float("nan"), a["profile_crosscheck_status"]))
        print("  measured   : k2 = %.6f +- %.6f (%.1f%%), window [%.6f, %.6f] "
              "over t = [%.2f, %.2f], %d snapshots"
              % (pl["mean"], pl["std"], 100 * pl["rel_scatter"], pl["min"],
                 pl["max"], m["t_start"], m["t_end"], m["n_snapshots"]))
        print("               Lambda = %.1f, window [%.1f, %.1f]"
              % (m["Lambda"]["mean"], m["Lambda"]["min"], m["Lambda"]["max"]))
        print("  RATIO      : k2_meas/k2_ana = %.4f  (rel diff %+.1f%%);  "
              "window range gives [%.3f, %.3f]"
              % (r["k2"], 100 * r["k2_rel_diff"], r["k2_over_window_min"],
                 r["k2_over_window_max"]))
        print("               Lambda_meas/Lambda_ana = %.4f  (%+.1f%%)"
              % (r["Lambda"], 100 * r["Lambda_rel_diff"]))
        lg = c["lambda_k2_consistency"]
        print("               [%s] ratio_Lambda vs ratio_k2 differ by %.2e "
              "(allowance %.2e) -- they must not, since Lambda is R-free on "
              "both sides" % (lg["status"], lg["rel_dev"], lg["allowance"]))
        print("  band       : +-%.3f = max(%.2f floor, scatter %.3f + "
              "finite-size (R/d)^2 %.3f + energy-weight %.3f + analytic step "
              "%.1e)"
              % (b["band_symmetric"], b["agree_floor"], b["s_stat_window_scatter"],
                 b["s_finite_size_R_over_d_sq"], b["s_energy_weight"],
                 b["s_analytic_step_spread"]))
        print("               one-sided misalignment allowance: max|lag| = "
              "%.1f deg -> f = (3cos^2-1)/2 = %.3f, so the measurement may be "
              "low by up to 1/f = %.2f"
              % (b["lag_max_deg"], b["lag_suppression_f"],
                 1.0 / b["lag_suppression_f"] if b["lag_suppression_f"] > 0
                 else float("inf")))
        if c["admitted_interval_k2_analytic"]:
            lo, hi = c["admitted_interval_k2_analytic"]
            print("               admitted interval for k2_analytic: "
                  "[%.6f, %.6f]  -> k2_analytic = %.6f is %s"
                  % (lo, hi, a["k2"],
                     "INSIDE" if c["analytic_inside_interval"] else "OUTSIDE"))
            if r["k2_delagged"] is not None:
                print("               (diagnostic only, NOT adopted: dividing "
                      "the measurement by f gives k2_meas/f / k2_ana = %.3f)"
                      % r["k2_delagged"])
        print("  window     : %s / %s -- A_orb %.3f, A_rad %.3f, max|lag| "
              "%.1f deg, window spans %.2f x the %s"
              % (ad["verdict"], pl["verdict"], ad["A_orb_max"], ad["A_rad_max"],
                 ad["max_abs_lag_deg"],
                 pl["window_over_period"] if pl["window_over_period"] else
                 float("nan"), pl["period_source"]))
        if m["flags"]:
            print("  flags      : %s" % "; ".join(m["flags"]))
        print("  R convention: k2_bar/k2_areal = %.3f. Comparing the measured "
              "k2_bar to the analytic k2 would give %.3f instead of %.3f -- "
              "that is the convention error, not physics."
              % (m["k2_bar_over_k2_areal"], r["k2_bar_unmatched_convention"],
                 r["k2"]))

        j = c["surface_jump_discriminant"]
        print("  surface jump: %s" % j["status"])
        if j["status"] != "NOT_APPLICABLE":
            print("               with jump    k2 = %.6f -> ratio %.3f "
                  "(|ln| = %.3f)"
                  % (j["k2_analytic_with_jump"],
                     j["ratio_measured_over_with_jump"], j["ln_dev_with_jump"]))
            print("               without jump k2 = %.6f -> ratio %.3f "
                  "(|ln| = %.3f);  Dy = %+.4f, analytic factor x%.2f"
                  % (j["k2_analytic_without_jump"],
                     j["ratio_measured_over_without_jump"],
                     j["ln_dev_without_jump"], j["jump_dy"],
                     j["analytic_jump_factor"] or float("nan")))
            print("               rule: %s" % j["rule"])
        else:
            print("               %s" % j["reason"])
        print("  VERDICT    : %s" % c["verdict"])
        print("               %s" % c["verdict_reason"])
        print("               secondary (subordinate to the verdict above): %s"
              % c["consistency"])

    print()
    _bar("*")
    print("OVERALL VERDICT: %s" % res["overall_verdict"])
    _bar("*")

    disagreeing = [lab for lab, c in res["comparison"].items()
                   if c["verdict"].startswith("DISAGREE")
                   or c.get("consistency") == "INCONSISTENT_EVEN_WITH_SYSTEMATICS"]
    if disagreeing:
        print("!!! ANALYTIC AND MEASURED DO NOT OVERLAP for star(s) %s. This is "
              "a RESULT," % ", ".join(sorted(disagreeing)))
        print("!!! not an error: it says the evolved star's quadrupole response "
              "is not the")
        print("!!! linear-response coefficient of its own initial data, by more "
              "than every")
        print("!!! systematic the two tools can account for.")
        _bar("*")

    rc = res["resolution"]
    print()
    print("RESOLUTION CONTEXT: N_A = %s, N_B = %s, N_total = %s, nngb = %s"
          % (rc["N_realized_A"], rc["N_realized_B"], rc["N_total"], rc["nngb"]))
    print("  ladder: %s -- %s" % (rc["ladder_status"], rc["ladder_note"]))
    if rc["ladder_runs"]:
        for s in rc["ladder_runs"]:
            print("    same pair at different N: %s (N_total %s)"
                  % (s["run"], s["N_total"]))

    print()
    _bar("-")
    print("CAVEATS -- printed beside the numbers, not in a footnote")
    _bar("-")
    for name, text in CAVEATS_STATIC:
        print("* %s:" % name)
        for line in _wrap(text, 74):
            print("    %s" % line)
    if res["gate_failures"]:
        print()
        for g in res["gate_failures"]:
            print("GATE FAILURE: %s" % g)


def _wrap(text, width):
    words, line, out = text.split(), "", []
    for w in words:
        if len(line) + len(w) + 1 > width:
            out.append(line)
            line = w
        else:
            line = (line + " " + w) if line else w
    if line:
        out.append(line)
    return out


# ==========================================================================
# 7.  JSON REPORT
# ==========================================================================

def report_json(res):
    return {
        "tool": "tools/tidal_love.py",
        "role": ("single entry point: analytic k2/Lambda (tools/tidal_love_tov.py) "
                 "vs measured k2/Lambda (tools/tidal_love_measure.py), plus the "
                 "comparison. No physics is implemented here."),
        "run": res["run"],
        "overall_verdict": res["overall_verdict"],
        "verdict_ladder": (
            "NOT_EVALUABLE_MEASUREMENT | NOT_EVALUABLE_MISALIGNED | "
            "NOT_EVALUABLE_NONADIABATIC | AGREE_WITHIN_<X>PCT | "
            "DISAGREE_BY_FACTOR_<f>; the overall label is the worst-ranked "
            "per-star label"),
        "comparison_definition": {
            "matched_pair": "analytic k2 (TOV areal R) vs measured k2_areal "
                            "(sidecar R_areal)",
            "ratio_k2": "k2_measured_window_mean / k2_analytic",
            "ratio_Lambda": "Lambda_measured_window_mean / Lambda_analytic",
            "band": ("max(%.2f, window scatter + max (R_areal/d)^2 + "
                     "energy-weight sensitivity + analytic step spread), with a "
                     "one-sided 1/f_lag on the upper edge, f_lag = "
                     "(3cos^2(lag_max)-1)/2" % AGREE_FLOOR),
            "identity_gate": ("|M_tov/M_sidecar - 1| <= %.0e and "
                              "|R_tov/R_areal - 1| <= %.0e, else REFUSE"
                              % (IDENTITY_M_TOL, IDENTITY_R_TOL)),
            "lambda_k2_gate": ("|ratio_Lambda/ratio_k2 - 1| <= %.1f x (dM + dR) "
                               "+ 1e-9" % LAMBDA_K2_SLACK),
            "surface_jump_rule": ("SUPPORTS_JUMP iff |ln(k2_m/k2_a)| < "
                                  "|ln(k2_m/k2_a_nojump)| - ln 2"),
        },
        "comparison": res["comparison"],
        "comparison_refusals": res["comparison_refusals"],
        "gate_failures": res["gate_failures"],
        "resolution": res["resolution"],
        "caveats": [{"name": n, "text": t} for n, t in CAVEATS_STATIC],
        "measured_full": res["measured"],
        "analytic_full": {lab: {k: v for k, v in a.items()
                                if k != "_result"}
                          for lab, a in res["analytic"].items()},
        "provenance": {
            "analytic_module": "tools/tidal_love_tov.py",
            "measured_module": "tools/tidal_love_measure.py",
            "note": ("this driver imports both; it re-implements neither. The "
                     "only formulas written in tools/tidal_love.py are the "
                     "comparison itself and the independent synthetic truth "
                     "used by its selftest."),
        },
    }


# ==========================================================================
# 8.  SELFTEST
#
#     Runs BOTH sub-tools' selftests, then five end-to-end arms of its own.
#     The synthetic truth is constructed by INVERTING the definition
#     Q_nn = (4/3) k2 R^5 M_c / d^3 into ellipsoid semi-axes -- written here
#     independently of both tools, so agreement is evidence and not tautology.
# ==========================================================================

def _report(name, ok, detail):
    print("[%s] %s -- %s" % ("PASS" if ok else "FAIL", name, detail))
    return bool(ok)


def _known_k2_series(k2_want, meta, N, R_areal, d0, d1, om, nfr, tspan, seed0):
    """Frames in which star A is EXACTLY the ellipsoid whose induced quadrupole
    satisfies Q_nn = (4/3) k2 R^5 M_c/d^3, with the bulge tracking the
    separation axis (zero lag).  The first frame is spherical, as a real
    binary_superpose_hold initial datum is, so the noise floor can be
    calibrated on a known zero.

    The inversion below is written from the definition
    Q_ij = -(2/3) k2 R^5 E_ij with E_nn = -2 M_c/d^3 and the analytic ellipsoid
    moment sum w y_i y_j = (M0/5) diag(a^2,b^2,c^2); it does not call either
    tool.
    """
    M0 = meta[0]["M0_baryon"]
    Mc = meta[1]["M_grav"]
    frames = []
    ts = np.linspace(0.0, tspan, nfr)
    for i, tt in enumerate(ts):
        dd = d0 + (d1 - d0) * (tt / tspan)
        rot = meas._rotz(math.degrees(om * tt))
        nh = rot @ np.array([1.0, 0.0, 0.0])
        PB, wB = meas._whitened_ball(N, R_areal, meta[1]["M0_baryon"],
                                     seed=7000 + i)
        if i == 0:
            PA, wA = meas._whitened_ball(N, R_areal, M0, seed=seed0)
        else:
            target = (4.0 / 3.0) * k2_want * R_areal ** 5 * Mc / dd ** 3
            diff = target * 15.0 / (2.0 * M0)          # = a^2 - b^2
            bb = math.sqrt(R_areal * R_areal - diff / 3.0)
            aa = math.sqrt(bb * bb + diff)
            PA, wA = meas._ellipsoid(N, R_areal, M0, aa, bb, bb,
                                     seed=seed0 + i, rot=rot)
        frames.append(meas._synthetic_pset(tt, PA, wA, np.zeros(3),
                                           PB, wB, dd * nh))
    return frames


def _meta_from_sidecar(path_a, path_b):
    """Real sidecar numbers, so the synthetic run is the real star's geometry."""
    metas = {}
    for tag, (p, lab) in enumerate(((path_a, "A"), (path_b, "B"))):
        with open(p + ".json", "r") as fh:
            js = json.load(fh)
        rel = os.path.relpath(p, _ROOT).replace("\\", "/")
        m = {"artifact": rel, "sidecar": p + ".json",
             "M_grav": float(js["M_grav"]), "M0_baryon": float(js["M0_baryon"]),
             "R_areal": float(js["R_areal"]), "Rbar": float(js["Rbar"]),
             "eos": js.get("cold_eos", "?"), "rhoc": js.get("rhoc"),
             "label": lab}
        m["t_dyn_areal"] = math.sqrt(m["R_areal"] ** 3 / m["M_grav"])
        m["t_dyn_bar"] = math.sqrt(m["Rbar"] ** 3 / m["M_grav"])
        m["omega_dyn_areal"] = 1.0 / m["t_dyn_areal"]
        m["omega_dyn_bar"] = 1.0 / m["t_dyn_bar"]
        metas[tag] = m
    return metas


def selftest(skip_subtools=False):
    ok_all = True

    if not skip_subtools:
        _bar()
        print("SUB-TOOL SELFTEST 1/2: tools/tidal_love_tov.py")
        _bar()
        rc_tov = tov.selftest()
        ok_all &= _report("tools/tidal_love_tov.py --selftest", rc_tov == 0,
                          "exit %d" % rc_tov)
        print()
        _bar()
        print("SUB-TOOL SELFTEST 2/2: tools/tidal_love_measure.py")
        _bar()
        rc_meas = meas.selftest()
        ok_all &= _report("tools/tidal_love_measure.py --selftest", rc_meas == 0,
                          "exit %d" % rc_meas)
        print()

    _bar()
    print("DRIVER END-TO-END ARMS (tools/tidal_love.py)")
    _bar()

    qs = os.path.join(_ROOT, "stars", "QS_BD_M135_N1000_n48.xstar").replace("\\", "/")
    ns = os.path.join(_ROOT, "stars", "NS_BD_M135_N1000_n48.xstar").replace("\\", "/")
    for p in (qs, ns):
        if not os.path.exists(p + ".json"):
            print("[FAIL] driver selftest needs %s.json and it is absent" % p)
            return 1

    ana_qs = analytic_for_artifact(os.path.relpath(qs, _ROOT).replace("\\", "/"))
    ana_ns = analytic_for_artifact(os.path.relpath(ns, _ROOT).replace("\\", "/"))
    metas = _meta_from_sidecar(qs, qs)      # a QS-QS pair: identical stars

    R = metas[0]["R_areal"]
    k2_true = ana_qs["k2"]
    N = 16000
    om_dyn = metas[0]["omega_dyn_areal"]
    om_slow = 0.09 * om_dyn / 2.0           # -> A_orb ~ 0.09 < 0.10
    frames = _known_k2_series(k2_true, metas, N, R, 20.0, 19.0, om_slow,
                              25, 600.0, seed0=4100)
    mres = meas.analyze_run("synthetic_driver_slow", psets=frames, meta=metas,
                            tmin=0.0, min_snapshots=8)
    msA = mres["per_star"]["A"]

    # ---- arm 1: the whole chain recovers the analytic k2 -------------------
    cmp1 = compare_star(ana_qs, msA)
    ok = (cmp1["verdict"].startswith("AGREE")
          and abs(cmp1["ratios"]["k2"] - 1.0) < 1e-6
          and abs(cmp1["ratios"]["Lambda"] - 1.0) < 5e-4)
    ok_all &= _report(
        "end-to-end: a synthetic binary whose star A is EXACTLY the analytic "
        "k2 response is recovered and declared AGREE", ok,
        "k2_ana %.6f, k2_meas %.6f, ratio %.9f; Lambda ratio %.6f; verdict %s; "
        "band +-%.3f; window %s / %s; %d snapshots, d = 20 -> 19, "
        "d/(Rbar_A+Rbar_B) = %.2f"
        % (ana_qs["k2"], msA["k2_areal"]["mean"], cmp1["ratios"]["k2"],
           cmp1["ratios"]["Lambda"], cmp1["verdict"],
           cmp1["band"]["band_symmetric"], msA["adiabaticity"]["verdict"],
           msA["k2_areal"]["verdict"], msA["n_snapshots"],
           20.0 / (2 * metas[0]["Rbar"])))

    # ---- arm 2: CONTROL THAT MUST BE DETECTED -- the WRONG analytic star ----
    # Same measured data, but the analytic side is given the hadronic star's
    # deformability (k2 = 0.063 instead of 0.191). A driver that papered over
    # gaps would still print AGREE. Identity is kept clean on purpose (M and R
    # are overwritten with the QS sidecar's) so that ONLY the physics differs
    # and it is the BAND, not the identity gate, that has to catch it.
    ana_wrong = dict(ana_ns)
    ana_wrong["M"] = ana_qs["M"]
    ana_wrong["R"] = ana_qs["R"]
    ana_wrong["C"] = ana_qs["C"]
    ana_wrong["artifact"] = ana_qs["artifact"]
    ana_wrong["star"] = ana_qs["star"]
    ana_wrong["Lambda"] = tov.lambda_from_k2(ana_ns["k2"], ana_qs["C"])
    cmp2 = compare_star(ana_wrong, msA)
    ok = (cmp2["verdict"].startswith("DISAGREE")
          and cmp2["consistency"] == "INCONSISTENT_EVEN_WITH_SYSTEMATICS")
    ok_all &= _report(
        "CONTROL (must be detected): the analytic side pointed at a star with "
        "the WRONG deformability is called DISAGREE", ok,
        "k2_ana %.6f (hadronic) vs k2_meas %.6f -> ratio %.3f, admitted "
        "interval [%.6f, %.6f], verdict %s"
        % (ana_wrong["k2"], msA["k2_areal"]["mean"], cmp2["ratios"]["k2"],
           cmp2["admitted_interval_k2_analytic"][0],
           cmp2["admitted_interval_k2_analytic"][1], cmp2["verdict"]))

    # ---- arm 3: CONTROL THAT MUST BE DETECTED -- the WRONG radius convention -
    # Feed the measurement's k2_bar into the k2_areal slot. Nothing else
    # changes. The ratio must move by (R_areal/Rbar)^5 and the verdict must
    # flip to DISAGREE; a driver that mixed conventions would publish a k2
    # 2.8x too large and call it agreement.
    msA_bar = json.loads(json.dumps(msA, default=float))
    msA_bar["k2_areal"] = msA_bar["k2_bar"]
    cmp3 = compare_star(ana_qs, msA_bar)
    fac = msA["k2_bar_over_k2_areal"]
    ok = (cmp3["verdict"].startswith("DISAGREE")
          and abs(cmp3["ratios"]["k2"] / cmp1["ratios"]["k2"] - fac) < 1e-6)
    ok_all &= _report(
        "CONTROL (must be detected): the isotropic-radius k2_bar substituted "
        "for k2_areal is called DISAGREE", ok,
        "ratio moves %.4f -> %.4f, i.e. x%.4f, and (R_areal/Rbar)^5 = %.4f; "
        "verdict %s"
        % (cmp1["ratios"]["k2"], cmp3["ratios"]["k2"],
           cmp3["ratios"]["k2"] / cmp1["ratios"]["k2"], fac, cmp3["verdict"]))

    # ---- arm 4: CONTROL THAT MUST BE DETECTED -- broken stellar identity ----
    ana_shift = dict(ana_qs)
    ana_shift["M"] = ana_qs["M"] * 1.01
    try:
        compare_star(ana_shift, msA)
        refused, why = False, "no Refusal raised"
    except Refusal as exc:
        refused, why = True, str(exc)[:150]
    ok_all &= _report(
        "CONTROL (must be detected): a 1% mismatch between the analytic M and "
        "the sidecar M_grav REFUSES instead of forming a ratio", refused, why)

    # ---- arm 5: the surface-jump discriminant is falsifiable both ways ------
    # (a) the real QS measurement-like data prefer the jump route;
    # (b) the SAME machinery, fed a measurement calibrated to the NO-JUMP k2,
    #     must say SUPPORTS_NO_JUMP. If it could only ever say SUPPORTS_JUMP it
    #     would be decoration.
    j_a = cmp1["surface_jump_discriminant"]["status"]
    # The no-jump k2 is 7x smaller, so its quadrupole is 7x weaker: the orbit
    # must be tighter (d = 16 -> 15.8, still clear of both contact detectors)
    # and the particle count higher (60k) for |Q_nn| to clear the SAME
    # conservative noise floor. Those two numbers are quoted because they are
    # the reason this arm is evaluable at all.
    N_NJ, D_NJ = 60000, (16.0, 15.8)
    frames_nj = _known_k2_series(ana_qs["k2_without_surface_jump"], metas, N_NJ,
                                 R, D_NJ[0], D_NJ[1], om_slow, 25, 600.0,
                                 seed0=5100)
    mres_nj = meas.analyze_run("synthetic_driver_nojump", psets=frames_nj,
                               meta=metas, tmin=0.0, min_snapshots=8)
    cmp5 = compare_star(ana_qs, mres_nj["per_star"]["A"])
    j_b = cmp5["surface_jump_discriminant"]["status"]
    ok = (j_a == "SUPPORTS_JUMP" and j_b == "SUPPORTS_NO_JUMP")
    ok_all &= _report(
        "CONTROL (must be detected): the surface-jump discriminant moves with "
        "the data, both ways", ok,
        "data built at the WITH-jump k2 (%.5f) -> %s (|ln| %.3f vs %.3f); data "
        "built at the NO-jump k2 (%.5f) -> %s (|ln| %.3f vs %.3f); decisive "
        "margin ln 2 = %.3f"
        % (ana_qs["k2"], j_a, cmp1["surface_jump_discriminant"]["ln_dev_with_jump"],
           cmp1["surface_jump_discriminant"]["ln_dev_without_jump"],
           ana_qs["k2_without_surface_jump"], j_b,
           cmp5["surface_jump_discriminant"]["ln_dev_with_jump"],
           cmp5["surface_jump_discriminant"]["ln_dev_without_jump"],
           JUMP_DECISIVE_LN))

    # ---- arm 6: CONTROL THAT MUST BE DETECTED -- correct k2 but a
    #      non-adiabatic window must NOT be allowed to claim agreement --------
    om_fast = 0.6 * om_dyn
    frames_f = _known_k2_series(k2_true, metas, N, R, 20.0, 19.0, om_fast,
                                25, 600.0, seed0=6100)
    mres_f = meas.analyze_run("synthetic_driver_fast", psets=frames_f,
                              meta=metas, tmin=0.0, min_snapshots=8)
    cmp6 = compare_star(ana_qs, mres_f["per_star"]["A"])
    ok = (cmp6["verdict"] == "NOT_EVALUABLE_NONADIABATIC"
          and abs(cmp6["ratios"]["k2"] - 1.0) < 1e-6
          and cmp6["consistency"] == "CONSISTENT_WITHIN_SYSTEMATICS")
    ok_all &= _report(
        "CONTROL (must be detected): a window with the EXACTLY correct k2 but "
        "A_orb = %.2f is refused a k2 claim (NOT_EVALUABLE_NONADIABATIC), not "
        "granted AGREE" % mres_f["per_star"]["A"]["adiabaticity"]["A_orb_max"],
        ok,
        "ratio %.9f (perfect) yet verdict %s; secondary label %s; window %s / %s"
        % (cmp6["ratios"]["k2"], cmp6["verdict"], cmp6["consistency"],
           mres_f["per_star"]["A"]["adiabaticity"]["verdict"],
           mres_f["per_star"]["A"]["k2_areal"]["verdict"]))

    # ---- arm 7: the overall verdict takes the WORST star -------------------
    ov = overall_verdict({"A": cmp1, "B": cmp2})
    ok = ov.startswith("DISAGREE") and "A: AGREE" in ov
    ok_all &= _report(
        "the overall verdict reports the WORST star and still names both", ok,
        "with A = %s and B = %s the overall string is %r"
        % (cmp1["verdict"], cmp2["verdict"], ov))

    print("selftest: %s" % ("ALL PASS" if ok_all else "FAILURES PRESENT"))
    return 0 if ok_all else 1


# ==========================================================================
# 9.  CLI
# ==========================================================================

def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--star", default=None,
                    help="stars/<name>.xstar -- analytic k2/Lambda only "
                         "(delegated to tools/tidal_love_tov.py)")
    ap.add_argument("--run", default=None,
                    help="runs/<TAG> -- measured + analytic + the comparison "
                         "for BOTH stars of the binary")
    ap.add_argument("--report", default=None, help="write the JSON receipt here")
    ap.add_argument("--selftest", action="store_true",
                    help="run BOTH sub-tools' selftests and this driver's "
                         "end-to-end arms; exit 0 only if every arm passes")
    ap.add_argument("--driver-arms-only", action="store_true",
                    help="with --selftest: skip the two sub-tool selftests "
                         "(they are certified separately). NOT the certified "
                         "path -- for iteration only.")
    # analytic knobs (forwarded verbatim; every one is printed in the report)
    ap.add_argument("--dr-div", type=int, default=tov.DEFAULT_DR_DIV,
                    help="analytic RK4 steps per Newtonian length scale "
                         "(default %d)" % tov.DEFAULT_DR_DIV)
    ap.add_argument("--rho-floor-frac", type=float,
                    default=tov.DEFAULT_RHO_FLOOR_FRAC,
                    help="analytic surface floor rho/rho_c (default %.0e)"
                         % tov.DEFAULT_RHO_FLOOR_FRAC)
    ap.add_argument("--allow-no-profile", action="store_true",
                    help="let the analytic side proceed without its shipped "
                         ".profile.csv cross-validation")
    # measured knobs (forwarded verbatim)
    ap.add_argument("--tmin", type=float, default=None)
    ap.add_argument("--tmax", type=float, default=None)
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--star-a", default=None,
                    help="override the tag-0 artifact for BOTH sides")
    ap.add_argument("--star-b", default=None,
                    help="override the tag-1 artifact for BOTH sides")
    ap.add_argument("--contact-factor", type=float, default=meas.CONTACT_FACTOR)
    ap.add_argument("--transient-dyn", type=float, default=meas.TRANSIENT_DYN)
    ap.add_argument("--snr-min", type=float, default=meas.SNR_MIN)
    ap.add_argument("--min-snapshots", type=int, default=meas.MIN_SNAPSHOTS)
    # comparison knobs
    ap.add_argument("--agree-floor", type=float, default=AGREE_FLOOR,
                    help="minimum half-width of the agreement band (default "
                         "%.2f); it is a FLOOR, the measurement's own "
                         "systematics can only widen it" % AGREE_FLOOR)
    ap.add_argument("--fail-on-disagree", action="store_true",
                    help="exit 1 when any star DISAGREEs. Off by default: a "
                         "disagreement is a result, not a crash.")
    ap.add_argument("--quiet-subtools", action="store_true",
                    help="print only the head-to-head section (the sub-tools' "
                         "own reports are still written to --report)")
    args = ap.parse_args()

    if args.selftest:
        sys.exit(selftest(skip_subtools=args.driver_arms_only))
    if not args.star and not args.run:
        ap.error("one of --star, --run or --selftest is required")
    if args.star and args.run:
        ap.error("--star and --run are different questions; pass one")

    # ------------------------------------------------------------------ star
    if args.star:
        try:
            out = tov.k2_from_star(args.star, dr_div=args.dr_div,
                                   rho_floor_frac=args.rho_floor_frac,
                                   allow_no_profile=args.allow_no_profile)
        except tov.Refusal as exc:
            print("NOT_EVALUABLE / REFUSED: %s" % exc)
            _maybe_write(args.report, {"tool": "tools/tidal_love.py",
                                       "mode": "star", "star": args.star,
                                       "status": "NOT_EVALUABLE",
                                       "refused": str(exc)})
            sys.exit(2)
        except tov.Failure as exc:
            print("FAIL: %s" % exc)
            _maybe_write(args.report, {"tool": "tools/tidal_love.py",
                                       "mode": "star", "star": args.star,
                                       "status": "FAIL", "failed": str(exc)})
            sys.exit(1)
        tov.print_result(out)
        gates = analytic_gates(out)
        for g in gates:
            print("GATE FAILURE: %s" % g)
        print()
        print("NOTE: this is the INITIAL-DATA Love number of the TOV star -- "
              "cold, barotropic,")
        print("non-rotating, l = 2 only. It says nothing about whether an "
              "evolved SPH star still")
        print("has this deformability. For that, run --run <rundir>.")
        rep = {"tool": "tools/tidal_love.py", "mode": "star",
               "star": args.star, "analytic": out,
               "gate_failures": gates,
               "caveats": [{"name": n, "text": t} for n, t in CAVEATS_STATIC
                           if n in ("R convention", "cold vs evolved matter")]}
        _maybe_write(args.report, rep)
        sys.exit(1 if gates else 0)

    # ------------------------------------------------------------------- run
    try:
        res = compare_run(args.run, tmin=args.tmin, tmax=args.tmax,
                          stride=args.stride, star_a=args.star_a,
                          star_b=args.star_b, dr_div=args.dr_div,
                          rho_floor_frac=args.rho_floor_frac,
                          allow_no_profile=args.allow_no_profile,
                          agree_floor=args.agree_floor,
                          contact_factor=args.contact_factor,
                          transient_dyn=args.transient_dyn,
                          snr_min=args.snr_min,
                          min_snapshots=args.min_snapshots)
    except Refusal as exc:
        print("NOT_EVALUABLE / REFUSED: %s" % exc)
        _maybe_write(args.report, {"tool": "tools/tidal_love.py", "mode": "run",
                                   "run": os.path.basename(
                                       os.path.normpath(args.run)),
                                   "status": "NOT_EVALUABLE",
                                   "refused": str(exc)})
        sys.exit(2)
    except Failure as exc:
        print("FAIL: %s" % exc)
        _maybe_write(args.report, {"tool": "tools/tidal_love.py", "mode": "run",
                                   "run": os.path.basename(
                                       os.path.normpath(args.run)),
                                   "status": "FAIL", "failed": str(exc)})
        sys.exit(1)

    print_run_comparison(res, verbose=not args.quiet_subtools)

    rc = 0
    if res["gate_failures"]:
        rc = 1
    if args.fail_on_disagree and any(
            c["verdict"].startswith("DISAGREE")
            for c in res["comparison"].values()):
        print("\n--fail-on-disagree: a star DISAGREEs -> exit 1")
        rc = 1

    rep = report_json(res)
    rep["exit_code"] = rc
    rep["invocation"] = {
        "dr_div": args.dr_div, "rho_floor_frac": args.rho_floor_frac,
        "tmin": args.tmin, "tmax": args.tmax, "stride": args.stride,
        "contact_factor": args.contact_factor,
        "transient_dyn": args.transient_dyn, "snr_min": args.snr_min,
        "min_snapshots": args.min_snapshots, "agree_floor": args.agree_floor,
    }
    _maybe_write(args.report, rep)
    sys.exit(rc)


def _maybe_write(path, obj):
    if not path:
        return
    d = os.path.dirname(os.path.abspath(path))
    if d and not os.path.isdir(d):
        os.makedirs(d)
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=2, default=float)
    print("\nwrote %s" % path)


if __name__ == "__main__":
    main()
