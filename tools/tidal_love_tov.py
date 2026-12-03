#!/usr/bin/env python3
r"""ANALYTIC reference for the l=2 tidal Love number k2 and Lambda of the
repository's stars, from the EOS + central density ALONE.

WHY THIS EXISTS.  Nothing in this repository computes a tidal deformability.
The merger runs carry stars built by the C++ TOV solver, and any k2 quoted
beside them has so far come from outside the repository, so there is no way to
tell a units slip from a physics slip.  This file is the SECOND DERIVATION: it
re-integrates the TOV equations in pure Python from (EOS parameters, rho_c),
integrates the Hinderer tidal perturbation equation on top of them, and then
CHECKS ITSELF against the shipped stars/<name>.xstar.profile.csv that the C++
solver wrote.  Two routes, two implementations, one answer -- or a FAIL.

It reads NO snapshots and calls NO C++.  It reads only .xstar.json sidecars
(EOS parameters + rho_c), configs/*.cfg (the same parameters), and, for the
cross-validation arm, .xstar.profile.csv.

=============================================================================
THE FORMULAS IMPLEMENTED (G = c = 1 geometrised code units throughout)
=============================================================================

(1) TOV, integrated in the state (m, P, y) versus AREAL radius r.  The C++
    solver integrates (m, rho, ...) instead; using P as the state variable is
    deliberate -- it is a different route through the same physics, and it is
    the only route that also admits the incompressible limit (dP/drho = inf)
    used by the selftest.

        dm/dr = 4 pi r^2 eps
        dP/dr = -(eps + P) (m + 4 pi r^3 P) / ( r (r - 2m) )
        dnu/dr = 2 (m + 4 pi r^3 P) / ( r (r - 2m) )        [g_tt = -e^nu]

    with eps = rho (1 + u_cold(rho)) the total (gravitating) energy density and
    rho = m_b n_B the conserved baryon rest-mass density -- the SAME split the
    C++ EOS uses (src/xcfc_prim.hpp, "cold_eos_energy_definition":
    "epsilon=rho*(1+u_cold)").

(2) HINDERER TIDAL EQUATION.  The l=2 even-parity static metric perturbation
    H(r) obeys (Hinderer 2008 ApJ 677 1216 and its erratum; Damour & Nagar
    2009 PRD 80 084035; Postnikov, Prakash & Lattimer 2010 PRD 82 024016)

        H'' + H' [ 2/r + e^L (2m/r^2 + 4 pi r (P - eps)) ]
            + H  [ -6 e^L / r^2 + 4 pi e^L (5 eps + 9 P + (eps+P) deps/dP)
                   - (dnu/dr)^2 ] = 0 ,      e^L = (1 - 2m/r)^{-1}

    Written for the logarithmic derivative y(r) = r H'(r) / H(r) this is the
    Riccati equation actually integrated here (derived in-file, not copied):

        r dy/dr + y^2 + y F(r) + r^2 Q(r) = 0
        F(r)     = [ 1 - 4 pi r^2 (eps - P) ] / (1 - 2m/r)
        r^2 Q(r) = [ 4 pi r^2 (5 eps + 9 P + (eps+P)/cs2) - 6 ] / (1 - 2m/r)
                   - r^2 (dnu/dr)^2 ,        cs2 = dP/deps  (COLD, barotropic)

(3) CENTRAL SERIES (so the start is not a guess).  Substituting
    y = 2 + y2 r^2, m = (4 pi/3) eps_c r^3, P = P_c - (2 pi/3)(eps_c+P_c)
    (eps_c+3P_c) r^2 into (2) and cancelling the O(1) terms leaves

        y2 = -(4 pi / 7) [ 11 P_c + eps_c/3 + (eps_c + P_c)/cs2_c ]

    which is how y is seeded at the first radius r0 = dr.  (Setting y(r0) = 2
    instead changes k2 in the 5th digit at the default step; the series removes
    that.)

(4) SURFACE MATCHING WITH AN ENERGY-DENSITY JUMP -- MANDATORY HERE.  The
    exterior is vacuum, so a star whose eps does NOT go to zero as P -> 0
    (every self-bound quark star: the interacting-bag branch has
    eps(P=0) = eps_s > 0, "strange_eps_surface" in the sidecar) has a
    delta-function in the source of the H equation at r = R.  Integrating the
    H equation across it gives the standard matching (Damour & Nagar 2009;
    Postnikov, Prakash & Lattimer 2010):

        y(R^+) = y(R^-) - 4 pi R^3 eps_s / M ,     eps_s = eps(R^-) - 0

    k2 must be evaluated with y(R^+).  OMITTING THIS TERM IS NOT A SMALL
    ERROR: for the repository's quark stars it changes k2 by a factor of ~7
    (measured, see the table this tool prints).  The correction is applied
    ALWAYS -- for a hadronic star eps(R^-) is the atmosphere floor and the
    term is ~1e-8, i.e. correctly negligible without a special case -- and the
    magnitude, the fired/not-fired verdict, and the counterfactual k2 WITHOUT
    it are always reported.  A useful exact check: for a constant-density star
    4 pi R^3 eps_s / M == 3 identically, so y(R^+) = 2 - 3 = -1 and the
    Newtonian limit of (5) below returns k2 = 3/4 exactly -- the textbook
    incompressible answer, which is only recovered WITH the jump term.

(5) k2 FROM y(R) AND THE COMPACTNESS C = M/R (Hinderer 2008 erratum;
    Damour & Nagar 2009 eq. 23; Postnikov et al. 2010 eq. 15):

        k2 = (8 C^5 / 5) (1-2C)^2 [ 2 + 2C(y-1) - y ]  /  D ,
        D  = 2C [ 6 - 3y + 3C (5y - 8) ]
             + 4 C^3 [ 13 - 11y + C(3y-2) + 2 C^2 (1+y) ]
             + 3 (1-2C)^2 [ 2 - y + 2C(y-1) ] ln(1-2C)

    D is a difference of O(C) terms whose sum is O(C^5); in double precision it
    loses ~4 digits per decade of small C, so for C < 0.05 the whole expression
    is evaluated in `decimal` at 60 digits (pure stdlib).  The Newtonian limit
    of the same expression, used as an independent check of it, is

        k2 -> (1/2) (2 - y) / (3 + y)      as C -> 0

    and the dimensionless tidal deformability is

        Lambda = (2/3) k2 (R/M)^5 = (2/3) k2 C^{-5} .

=============================================================================
WHAT CAN FAIL (an instrument that cannot fail is decoration)
=============================================================================
Every arm below has a pre-registered tolerance and a way to trip it.

A. EOS RECONSTRUCTION vs the sidecar.  The strange-bag derived quantities
   (B [MeV/fm^3], mu_surface, n_B surface, rho_surface, eps_surface) and the
   piecewise-polytrope (segK, segG, segB) are rebuilt here from the USER-FACING
   parameters (B14, a4, m_s, gap, m_b / preset name, lambda) and compared with
   the values the C++ wrote into the sidecar.
       TOL_EOS_REL = 1e-11 relative, FAIL above.
   MEASURED on all three stars: <= 2.3e-16.  If this arm ever moves, the two
   codes are not running the same matter and every number below is void.

B. PROFILE CROSS-VALIDATION vs stars/<name>.xstar.profile.csv (requirement:
   a disagreement means one of the two integrations is wrong and must be
   surfaced).  The shipped profile is interpolated onto MY radial grid (it is
   the finer of the two) and compared over r/R in [0.05, 0.95]:
       TOL_M_REL       = 1e-4   on the total gravitational mass M
       TOL_R_REL       = 1e-4   on the areal radius R
       TOL_M_PROFILE   = 1e-3   on max |m(r)/m_ship(r) - 1|
       TOL_R_OF_RHO    = 1e-4   on max |r(rho)/r_ship(rho) - 1|
       TOL_RHO_PROFILE = 2e-3   on max |rho(r)/rho_ship(r) - 1| at matched r,
                                PLUS the measured allowance
                                max|dln rho/dln r| * |dR/R|
       TOL_DENSITY_OVERLAP = 0.5 of my window's log-density range must be shared
                                by the two profiles at all
   Exceeding any of them prints FAIL and exits 1.

   WHY THE DENSITY COMPARISON IS ASKED TWICE.  In the outer crust of a hadronic
   star |d ln rho / d ln r| reaches 100-330 (MEASURED, and printed beside the
   number).  The two codes terminate the integration by DIFFERENT conventions --
   the C++ interpolates linearly in rho over its own step, this file bisects on
   P -- leaving a radial offset dR/R ~ 1.3e-5, itself comfortably inside
   TOL_R_REL.  That offset ALONE forces |rho/rho_ship - 1| ~ 3e-3 at matched r
   even if both integrations were exact, so a flat 2e-3 gate on rho(r) would
   report a coordinate convention as a physics disagreement.  The response is
   NOT to loosen the question: it is to also ask it in the direction where it is
   well conditioned.  r(rho) -- "at which radius does each code reach this
   density" -- is the same information divided by the amplification, and it is
   gated tightly.  MEASURED r(rho) deviations across every star in stars/:
   5e-7 (quark) to 7e-6 (hadronic), all inside 1e-4.  The ill-conditioned
   rho(r) number, the amplification, and the allowance are ALL printed, so the
   raw disagreement is still on the page.
   The two gates are conditioned OPPOSITELY and that is the point: where rho
   falls steeply (hadronic crust, amplification >> 1) the r(rho) gate is the
   sharp one and the rho(r) allowance widens; where rho is nearly flat in r
   (self-bound quark surface, amplification ~ 0.8) the rho(r) gate is the sharp
   one and r(rho) is the loose one.  Between them the whole star is covered, and
   the wrong-rho_c control trips BOTH.

C. STEP CONVERGENCE.  k2 is recomputed at half the step; the two values must
   agree to TOL_K2_STEP_REL = 1e-2 relative or the integration is declared
   unconverged (FAIL).  The measured spread is REPORTED beside every k2 as its
   numerical uncertainty -- quote it.

D. PLAUSIBILITY.  k2 outside [0.01, 0.35] or Lambda outside [10, 5000] is
   printed as a loud IMPLAUSIBLE line and flagged in the JSON.  This does NOT
   change the exit code (it is a physics judgement, not a code failure), and
   the tool says so.  Literature anchors used for the judgement:
     * hadronic NS, k2 ~ 0.05-0.15 over C ~ 0.12-0.25 (Hinderer 2008;
       Hinderer, Lackey, Lang & Read 2010 PRD 81 123016, Fig. 2);
     * self-bound / SQM stars have SYSTEMATICALLY LARGER k2 at the same C,
       reaching ~0.2 (Postnikov, Prakash & Lattimer 2010 PRD 82 024016, which
       is also where the surface-jump term is spelled out);
     * Lambda(1.4 Msun) = 190 (+390/-120) from GW170817 (LVC 2018 PRL 121
       161101) -- quoted for orientation only; these stars are 1.35 Msun and
       the EOSs here are paper-comparison EOSs, not fits to that measurement.

REFUSALS (exit 2, NOT_EVALUABLE -- never a guess):
   * a sidecar that does not name a supported cold EOS, or that lacks any
     parameter needed to rebuild it (the missing keys are named);
   * rho_c at or below the self-bound surface density (no star exists);
   * a missing .profile.csv, unless --allow-no-profile is passed (fail-closed:
     silently skipping the only external check is not an option);
   * an unknown piecewise-polytrope preset (the legal names are printed).

SELFTEST ARMS (--selftest; exit 0 only if ALL pass):
   1. Newtonian incompressible: k2 -> 3/4 as C -> 0, with the error falling
      linearly in C (checked over C = 1e-2, 1e-3, 1e-4).
   2. Newtonian n=1 polytrope: k2 -> 0.2599 (literature apsidal-motion
      constant) as C -> 0, within 1%.
   3. GR incompressible at C = 0.05/0.15/0.25: the full numerical pipeline
      (TOV integrated from P_c with an incompressible EOS) versus an
      INDEPENDENT route that uses the exact analytic interior-Schwarzschild
      background -- closed-form m(r), P(r), dnu/dr, and the exactly-analytic
      jump term Dy = -3 -- with no TOV integration at all.  Also checks that
      the analytic dnu/dr agrees with 2(m+4pi r^3 P)/(r(r-2m)) pointwise.
      NOTE, stated rather than hidden: this arm compares my numerics against
      the ANALYTIC INCOMPRESSIBLE BACKGROUND of Damour & Nagar's incompressible
      case, plus the exact Newtonian endpoint 3/4.  It does NOT hard-code
      published k2(C) digits, because digits I cannot check in this environment
      would be a fake reference.
   4. CONTROL THAT MUST BE DETECTED (1): the interacting-bag star with the
      surface-jump correction DISABLED must give a k2 differing by > 50% from
      the corrected one, and the tool's own jump_fired flag must be True with
      |Dy| > 1.  If this arm ever passes silently, the correction is not
      load-bearing and the whole file is decoration.
   5. CONTROL THAT MUST BE DETECTED (2): the profile cross-validation arm, fed
      a deliberately wrong rho_c (+2%), MUST exceed its tolerances.  This
      proves arm B can fail.
   6. CONTROL THAT MUST BE DETECTED (3): rho_c below the self-bound surface
      density must REFUSE (exit-2 path), not return a number.
   7. The closed-form k2(y, C) must reduce to (1/2)(2-y)/(3+y) at C -> 0 for a
      spread of y (verifies both the formula and its decimal implementation).
   8. CONTROL THAT MUST BE DETECTED (4): the central series seed must CHANGE k2
      by > 1e-4 relative at a coarse start radius (dr_div = 4) -- proving the
      seed is load-bearing rather than dead code -- and must be invisible
      (< 1e-8) at the production step, proving the shipped number does not
      depend on which seed was chosen.
   9. CONTROL THAT MUST BE DETECTED (5): the step-convergence gate (check C)
      must TRIP (step_converged False) at dr_div = 64 on the piecewise-
      polytrope star and pass at dr_div = 2000.

USAGE
    python tools/tidal_love_tov.py --star stars/MYSTAR.xstar \
        --report report_k2.json
    python tools/tidal_love_tov.py --eos-config configs/eos_QS_B137p5_a4075.cfg \
        --rhoc 1.003e-3 --allow-no-profile
    python tools/tidal_love_tov.py --selftest

IMPORTABLE (a driver will import this):
    k2_from_star(path, ...) -> dict
    k2_from_eos(eos, rhoc, ...) -> dict
    eos_from_config(cfg_path) -> ColdEOS
    eos_from_sidecar(sidecar_dict) -> (ColdEOS, rhoc, eos_crosscheck_dict)

QUOTE BESIDE EVERY NUMBER: the step (dr_div and dr), the surface floor
(rho_floor_frac), whether the jump correction fired and its size, and the
step-refinement spread on k2.  They are all in the JSON report.
"""

import argparse
import json
import math
import os
import sys
from decimal import Decimal, getcontext

import numpy as np

PI = math.pi

# --------------------------------------------------------------------------
# UNIT SYSTEM.  Recomputed from the same CODATA/IAU constants the C++ uses
# (src/xcfc_prim.cpp "SPEC Sec. 1: recompute, do not trust rounded literals"),
# so the two codes cannot drift through a rounded conversion factor.
# --------------------------------------------------------------------------
C_CGS = 2.99792458e10
GMSUN_CGS = 1.32712440018e26
G_CGS = 6.6743e-8
MSUN_CGS = GMSUN_CGS / G_CGS
L0_CGS = GMSUN_CGS / (C_CGS * C_CGS)
RHOU_CGS = MSUN_CGS / (L0_CGS ** 3)
HBARC_MEVFM = 197.3269804
ERG_PER_MEV = 1.602176634e-6
RHO_CODE_TO_MEVFM3 = RHOU_CGS * C_CGS * C_CGS / (ERG_PER_MEV * 1.0e39)
L0_KM = L0_CGS / 1.0e5                      # 1.4766250382504016 km

# --------------------------------------------------------------------------
# PRE-REGISTERED TOLERANCES (see the docstring; changing one is a decision)
# --------------------------------------------------------------------------
TOL_EOS_REL = 1.0e-11        # rebuilt EOS constants vs the sidecar's
TOL_M_REL = 1.0e-4           # M vs the shipped star
TOL_R_REL = 1.0e-4           # R vs the shipped star
TOL_M_PROFILE = 1.0e-3       # max |m(r)/m_ship(r) - 1|, r/R in [0.05, 0.95]
TOL_R_OF_RHO = 1.0e-4        # max |r(rho)/r_ship(rho) - 1|, the WELL-CONDITIONED
                             # direction of the density comparison (see below)
TOL_RHO_PROFILE = 2.0e-3     # max |rho(r)/rho_ship(r) - 1| at matched r, PLUS the
                             # algebraically required allowance
                             # max|dln rho/dln r| * |dR/R| (a pure radial offset
                             # produces exactly that much even when both
                             # integrations are perfect)
TOL_DENSITY_OVERLAP = 0.5    # the two profiles must share at least this fraction
                             # of my window's log-density range
TOL_K2_STEP_REL = 1.0e-2     # |k2(dr) - k2(dr/2)| / k2
PROFILE_WINDOW = (0.05, 0.95)

# plausibility gates (loud flag, NOT an exit code -- see docstring D)
K2_PLAUSIBLE = (0.01, 0.35)
LAMBDA_PLAUSIBLE = (10.0, 5000.0)

DEFAULT_DR_DIV = 4000
DEFAULT_RHO_FLOOR_FRAC = 1.0e-9   # matches tov_build's default (xcfc_tov.hpp:139)


class Refusal(Exception):
    """Fail-closed: raised instead of returning a guessed number."""


class Failure(Exception):
    """A pre-registered check was exceeded.  Distinct from Refusal."""


# ==========================================================================
# EOS FAMILIES
#
# Every EOS exposes the same three things the integrator needs:
#   state_P(P)   -> (rho, eps, cs2)   with cs2 = dP/deps (cold, barotropic);
#                                     math.inf for the incompressible limit
#   P_of_rho(rho), eps_of_rho(rho)
#   rho_surface, eps_surface          the P -> 0 limits (0 for a normal EOS)
# ==========================================================================

class PiecewisePolytropeEOS(object):
    """Read, Lackey, Owen & Friedman (2009) 4-parameter piecewise polytrope,
    3 core segments on a fixed 4-segment crust.  Constructed here from the
    published (log10 p1, Gamma1, Gamma2, Gamma3) and the crust constants; the
    resulting segK/segG/segB are cross-checked against the sidecar's.

        P_cold  = K_i rho^{G_i}
        u_cold  = A_i + K_i rho^{G_i-1}/(G_i-1)     (A_i chained for continuity)
        eps     = rho (1 + u_cold)
        cs2     = (dP/drho) rho / (eps + P)          [ = dP/deps by the 1st law ]
    """

    # crust: src/xcfc_prim.cpp PP_CRUST_G / PP_CRUST_KDYN (SPEC Sec. 20)
    CRUST_G = (1.58424999, 1.28732904, 0.62223344, 1.35692395)
    CRUST_KDYN = (6.11252036792443e12, 9.54352947022931e14,
                  4.787640050002652e22, 3.593885515256112e13)
    RHO1_CGS = 5.011872336272714e14
    RHO2_CGS = 1.0e15

    # Read et al. 2009 Table III, plus the repository's own SFHoHD refit
    # (a LOCAL 4-parameter fit to SFHo+hyperons+deltas -- NOT a Read row; see
    # the provenance comment in src/xcfc_prim.cpp beside the same numbers).
    PRESETS = {
        "PAL6": (34.380, 2.227, 2.189, 2.159), "SLy": (34.384, 3.005, 2.988, 2.851),
        "AP1": (33.943, 2.442, 3.256, 2.908), "AP2": (34.126, 2.643, 3.014, 2.945),
        "AP3": (34.392, 3.166, 3.573, 3.281), "AP4": (34.269, 2.830, 3.445, 3.348),
        "FPS": (34.283, 2.985, 2.863, 2.600), "WFF1": (34.031, 2.519, 3.791, 3.660),
        "WFF2": (34.233, 2.888, 3.475, 3.517), "WFF3": (34.283, 3.329, 2.952, 2.589),
        "BBB2": (34.331, 3.418, 2.835, 2.832), "BPAL12": (34.358, 2.209, 2.201, 2.176),
        "ENG": (34.437, 3.514, 3.130, 3.168), "MPA1": (34.495, 3.446, 3.572, 2.887),
        "MS1": (34.858, 3.224, 3.033, 1.325), "MS2": (34.605, 2.447, 2.184, 1.855),
        "MS1b": (34.855, 3.456, 3.011, 1.425), "PS": (34.671, 2.216, 1.640, 2.365),
        "GS1": (34.504, 2.350, 1.267, 2.421), "GS2": (34.642, 2.519, 1.571, 2.314),
        "BGN1H1": (34.623, 3.258, 1.472, 2.464), "GNH3": (34.648, 2.664, 2.194, 2.304),
        "H1": (34.564, 2.595, 1.845, 1.897), "H2": (34.617, 2.775, 1.855, 1.858),
        "H3": (34.646, 2.787, 1.951, 1.901), "H4": (34.669, 2.909, 2.246, 2.144),
        "H5": (34.609, 2.793, 1.974, 1.915), "H6": (34.593, 2.637, 2.121, 2.064),
        "H7": (34.559, 2.621, 2.048, 2.006), "PCL2": (34.507, 2.554, 1.880, 1.977),
        "ALF1": (34.055, 2.013, 3.389, 2.033), "ALF2": (34.616, 4.070, 2.411, 1.890),
        "ALF3": (34.283, 2.883, 2.653, 1.952), "ALF4": (34.314, 3.009, 3.438, 1.803),
        "SFHoHD": (34.272, 2.413, 2.845, 2.052),
    }

    kind = "pp"

    def __init__(self, log10p1, g1, g2, g3, lam=1.0, label="pp"):
        if not (lam > 0.0):
            raise Refusal("piecewise polytrope: lambda must be positive (got %r)" % lam)
        c2 = C_CGS * C_CGS
        G = list(self.CRUST_G) + [g1, g2, g3]
        K = [lam * (self.CRUST_KDYN[i] / c2) * RHOU_CGS ** (self.CRUST_G[i] - 1.0)
             for i in range(4)] + [0.0, 0.0, 0.0]
        B = [0.0] * 6
        for j in range(3):
            B[j] = (K[j] / K[j + 1]) ** (1.0 / (G[j + 1] - G[j]))
        r1 = self.RHO1_CGS / RHOU_CGS
        r2 = self.RHO2_CGS / RHOU_CGS
        p1 = lam * (10.0 ** log10p1) / (RHOU_CGS * c2)
        K[4] = p1 / r1 ** g1
        K[5] = K[4] * r1 ** (g1 - g2)
        K[6] = K[5] * r2 ** (g2 - g3)
        B[3] = (K[3] / K[4]) ** (1.0 / (g1 - G[3]))
        B[4] = r1
        B[5] = r2
        for j in range(5):
            if not (B[j] < B[j + 1]):
                raise Refusal("piecewise polytrope: segment boundaries are not "
                              "ascending at index %d (%.6g >= %.6g)" % (j, B[j], B[j + 1]))
        A = [0.0] * 7
        for i in range(6):
            b = B[i]
            A[i + 1] = (A[i] + K[i] * b ** (G[i] - 1.0) / (G[i] - 1.0)
                        - K[i + 1] * b ** (G[i + 1] - 1.0) / (G[i + 1] - 1.0))
        self.K, self.G, self.B, self.A = K, G, B, A
        self.PB = [K[i] * B[i] ** G[i] for i in range(6)]   # boundaries in P
        self.rho_surface = 0.0
        self.eps_surface = 0.0
        self.label = label
        self.params = {"log10p1": log10p1, "Gamma1": g1, "Gamma2": g2,
                       "Gamma3": g3, "lambda": lam}

    @classmethod
    def from_preset(cls, name, lam=1.0):
        if name not in cls.PRESETS:
            raise Refusal("unknown piecewise-polytrope preset %r; known presets: %s"
                          % (name, ", ".join(sorted(cls.PRESETS))))
        return cls(*cls.PRESETS[name], lam=lam, label="pp:%s" % name)

    def _seg_rho(self, rho):
        for i in range(6):
            if rho < self.B[i]:
                return i
        return 6

    def _seg_P(self, P):
        for i in range(6):
            if P < self.PB[i]:
                return i
        return 6

    def P_of_rho(self, rho):
        if rho <= 0.0:
            return 0.0
        i = self._seg_rho(rho)
        return self.K[i] * rho ** self.G[i]

    def eps_of_rho(self, rho):
        if rho <= 0.0:
            return 0.0
        i = self._seg_rho(rho)
        return rho * (1.0 + self.A[i] + self.K[i] * rho ** (self.G[i] - 1.0)
                      / (self.G[i] - 1.0))

    def state_P(self, P):
        if P <= 0.0:
            return 0.0, 0.0, 0.0
        i = self._seg_P(P)
        rho = (P / self.K[i]) ** (1.0 / self.G[i])
        eps = rho * (1.0 + self.A[i] + self.K[i] * rho ** (self.G[i] - 1.0)
                     / (self.G[i] - 1.0))
        dPdrho = self.K[i] * self.G[i] * rho ** (self.G[i] - 1.0)
        return rho, eps, dPdrho * rho / (eps + P)

    def pressure_breaks(self):
        return tuple(self.PB)

    def describe(self):
        return ("%s (7-segment piecewise polytrope, lambda=%.6g; "
                "log10 p1=%.6g, Gamma=%.6g/%.6g/%.6g)"
                % (self.label, self.params["lambda"], self.params["log10p1"],
                   self.params["Gamma1"], self.params["Gamma2"], self.params["Gamma3"]))


class StrangeBagEOS(object):
    """Generic zero-temperature interacting-bag ('strange'/quark) matter, the
    SELF-BOUND family.  With mu the QUARK chemical potential in MeV and
    P, eps in MeV/fm^3 (src/xcfc_prim.hpp StrangeBagParameters):

        P    = (A4/3) mu^4 - A2 mu^2 - B
        eps  =  A4    mu^4 - A2 mu^2 + B
        n_B  = (4/9) A4 mu^3 - (2/3) A2 mu
        A4   = (9/(4 pi^2)) a4 / (hbar c)^3
        A2   = (3/(4 pi^2)) a2 / (hbar c)^3 ,  a2 = m_s^2 - 4 Delta^2
        B    = B14^4 / (hbar c)^3
        rho  = m_b n_B                       (conserved rest-mass density)

    THE SURFACE.  P = 0 is a quadratic in mu^2 and is solved in closed form;
    at that root eps -> eps_s > 0 while P -> 0.  THAT is the energy-density
    jump that makes the y(R) correction of docstring item (4) mandatory.
    """

    kind = "strange"

    def __init__(self, B14_MeV, a4, ms_MeV=0.0, gap_MeV=0.0, a2_MeV2=None,
                 baryon_mass_MeV=939.56542052, label="strange"):
        if not (B14_MeV > 0.0 and a4 > 0.0 and baryon_mass_MeV > 0.0):
            raise Refusal("strange bag: require B14>0, a4>0, m_b>0 (got %r, %r, %r)"
                          % (B14_MeV, a4, baryon_mass_MeV))
        if a2_MeV2 is None:
            if ms_MeV < 0.0 or gap_MeV < 0.0:
                raise Refusal("strange bag: require m_s>=0 and gap>=0")
            a2_MeV2 = ms_MeV * ms_MeV - 4.0 * gap_MeV * gap_MeV
        h3 = HBARC_MEVFM ** 3
        self.B_MeVfm3 = (B14_MeV ** 2) ** 2 / h3
        self.A4 = (9.0 / (4.0 * PI * PI)) * a4 / h3
        self.A2 = (3.0 / (4.0 * PI * PI)) * a2_MeV2 / h3
        self.mb = baryon_mass_MeV
        a = self.A4 / 3.0
        sd = math.sqrt(self.A2 * self.A2 + 4.0 * a * self.B_MeVfm3)
        xs = ((self.A2 + sd) / (2.0 * a) if self.A2 >= 0.0
              else (2.0 * self.B_MeVfm3) / (sd - self.A2))
        self.mu_surface_MeV = math.sqrt(xs)
        self.nB_surface_fm3 = self._nB_of_mu(self.mu_surface_MeV)
        eps_s_MeVfm3 = self._eps_of_mu(self.mu_surface_MeV)
        if not (self.mu_surface_MeV > 0.0 and self.nB_surface_fm3 > 0.0
                and eps_s_MeVfm3 > 0.0):
            raise Refusal("strange bag: parameters give no physical zero-pressure "
                          "surface (B14=%.6g, a4=%.6g, a2=%.6g)"
                          % (B14_MeV, a4, a2_MeV2))
        self.rho_surface = self.mb * self.nB_surface_fm3 / RHO_CODE_TO_MEVFM3
        self.eps_surface = eps_s_MeVfm3 / RHO_CODE_TO_MEVFM3
        self.label = label
        self.params = {"B14_MeV": B14_MeV, "a4": a4, "ms_MeV": ms_MeV,
                       "gap_MeV": gap_MeV, "a2_MeV2": a2_MeV2,
                       "baryon_mass_MeV": baryon_mass_MeV}

    def _nB_of_mu(self, mu):
        n = (4.0 / 9.0) * self.A4 * mu ** 3 - (2.0 / 3.0) * self.A2 * mu
        return n if n > 0.0 else 0.0

    def _eps_of_mu(self, mu):
        x = mu * mu
        return self.A4 * x * x - self.A2 * x + self.B_MeVfm3

    def _mu_of_P(self, P_code):
        """Closed-form inversion of P(mu) on the stable (large-mu) branch.
        Valid slightly below P=0 too, which is what lets the surface event be
        bracketed instead of clamped."""
        Pm = P_code * RHO_CODE_TO_MEVFM3
        a = self.A4 / 3.0
        disc = self.A2 * self.A2 + 4.0 * a * (self.B_MeVfm3 + Pm)
        if disc < 0.0:
            raise Refusal("strange bag: no real chemical potential at P=%.6g" % P_code)
        x = (self.A2 + math.sqrt(disc)) / (2.0 * a)
        return math.sqrt(max(x, 0.0))

    def state_P(self, P):
        mu = self._mu_of_P(P)
        rho = self.mb * self._nB_of_mu(mu) / RHO_CODE_TO_MEVFM3
        eps = self._eps_of_mu(mu) / RHO_CODE_TO_MEVFM3
        dPdmu = (4.0 * self.A4 / 3.0) * mu ** 3 - 2.0 * self.A2 * mu
        depsdmu = 4.0 * self.A4 * mu ** 3 - 2.0 * self.A2 * mu
        cs2 = dPdmu / depsdmu if depsdmu > 0.0 else 0.0
        return rho, eps, cs2

    def _mu_of_rho(self, rho):
        """Invert n_B(mu) = (4/9)A4 mu^3 - (2/3)A2 mu by Newton from the
        surface root upward (n_B is monotone there)."""
        nB = rho * RHO_CODE_TO_MEVFM3 / self.mb
        p = -1.5 * self.A2 / self.A4
        Rr = nB / ((4.0 / 9.0) * self.A4)
        mu = max(self.mu_surface_MeV, abs(Rr) ** (1.0 / 3.0))
        for _ in range(100):
            f = mu ** 3 + p * mu - Rr
            df = 3.0 * mu * mu + p
            if df <= 0.0:
                break
            step = f / df
            mu -= step
            if abs(step) <= 1e-15 * mu:
                break
        return mu

    def P_of_rho(self, rho):
        mu = self._mu_of_rho(rho)
        x = mu * mu
        return ((self.A4 / 3.0) * x * x - self.A2 * x - self.B_MeVfm3) / RHO_CODE_TO_MEVFM3

    def eps_of_rho(self, rho):
        return self._eps_of_mu(self._mu_of_rho(rho)) / RHO_CODE_TO_MEVFM3

    def pressure_breaks(self):
        return ()

    def describe(self):
        return ("%s (interacting bag: B^(1/4)=%.6g MeV, a4=%.6g, m_s=%.6g MeV, "
                "gap=%.6g MeV, a2=%.6g MeV^2, m_b=%.9g MeV; SELF-BOUND, "
                "eps_surface=%.6e, rho_surface=%.6e)"
                % (self.label, self.params["B14_MeV"], self.params["a4"],
                   self.params["ms_MeV"], self.params["gap_MeV"],
                   self.params["a2_MeV2"], self.params["baryon_mass_MeV"],
                   self.eps_surface, self.rho_surface))


class PolytropeEOS(object):
    """P = K rho^Gamma, eps = rho(1 + K rho^(Gamma-1)/(Gamma-1)).  Used by the
    selftest's Newtonian n=1 arm; also the C++ '--eos poly' family."""

    kind = "poly"

    def __init__(self, K, Gamma):
        if not (K > 0.0 and Gamma > 1.0):
            raise Refusal("polytrope: require K>0 and Gamma>1 (got %r, %r)" % (K, Gamma))
        self.K, self.Gamma = K, Gamma
        self.rho_surface = 0.0
        self.eps_surface = 0.0
        self.label = "poly"
        self.params = {"K": K, "Gamma": Gamma}

    def P_of_rho(self, rho):
        return self.K * rho ** self.Gamma if rho > 0.0 else 0.0

    def eps_of_rho(self, rho):
        if rho <= 0.0:
            return 0.0
        return rho * (1.0 + self.K * rho ** (self.Gamma - 1.0) / (self.Gamma - 1.0))

    def state_P(self, P):
        if P <= 0.0:
            return 0.0, 0.0, 0.0
        rho = (P / self.K) ** (1.0 / self.Gamma)
        eps = rho * (1.0 + self.K * rho ** (self.Gamma - 1.0) / (self.Gamma - 1.0))
        dPdrho = self.K * self.Gamma * rho ** (self.Gamma - 1.0)
        return rho, eps, dPdrho * rho / (eps + P)

    def pressure_breaks(self):
        return ()

    def describe(self):
        return "poly (P = %.6g rho^%.6g)" % (self.K, self.Gamma)


class IncompressibleEOS(object):
    """eps = rho = eps0 for every P >= 0 (dP/deps = infinity).  A self-bound
    EOS by construction: eps(P=0) = eps0, so its jump term is exactly
    4 pi R^3 eps0 / M = 3 -- the analytic anchor of selftest arm 1/3."""

    kind = "incompressible"

    def __init__(self, eps0):
        if not (eps0 > 0.0):
            raise Refusal("incompressible: eps0 must be positive")
        self.eps0 = eps0
        self.rho_surface = eps0
        self.eps_surface = eps0
        self.label = "incompressible"
        self.params = {"eps0": eps0}

    def P_of_rho(self, rho):
        raise Refusal("incompressible EOS has no P(rho); drive it with a central "
                      "pressure instead")

    def eps_of_rho(self, rho):
        return self.eps0

    def state_P(self, P):
        return self.eps0, self.eps0, math.inf

    def pressure_breaks(self):
        return ()

    def describe(self):
        return "incompressible (eps = %.6g everywhere)" % self.eps0


# ==========================================================================
# TOV + TIDAL INTEGRATION
# ==========================================================================

def _rk4(deriv, r, st, h):
    k1 = deriv(r, st)
    s2 = tuple(st[i] + 0.5 * h * k1[i] for i in range(3))
    k2 = deriv(r + 0.5 * h, s2)
    s3 = tuple(st[i] + 0.5 * h * k2[i] for i in range(3))
    k3 = deriv(r + 0.5 * h, s3)
    s4 = tuple(st[i] + h * k3[i] for i in range(3))
    k4 = deriv(r + h, s4)
    return tuple(st[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
                 for i in range(3))


def integrate_tov_tidal(eos, Pc, dr, rmax, P_floor=0.0, seed_y_series=True,
                        keep_profile=False):
    """RK4 on the state (m, P, y) versus areal radius.

    EVENT HANDLING.  Every pressure level that matters -- each piecewise-
    polytrope segment boundary (where cs2 is DISCONTINUOUS and RK4 would
    otherwise lose its order) and the surface P_floor -- is landed on exactly
    by bisecting the step size with full RK4 sub-steps, then the integration is
    restarted from that point.  Without this the k2 of a piecewise-polytrope
    star wobbles in its 4th digit with the step; with it the wobble is 5e-5.
    """
    rho_c, eps_c, cs2c = eos.state_P(Pc)
    r = dr
    m = (4.0 * PI / 3.0) * eps_c * r ** 3
    P = Pc - (2.0 * PI / 3.0) * (eps_c + Pc) * (eps_c + 3.0 * Pc) * r * r
    cinv_c = (eps_c + Pc) / cs2c if (math.isfinite(cs2c) and cs2c > 0.0) else 0.0
    y2 = -(4.0 * PI / 7.0) * (11.0 * Pc + eps_c / 3.0 + cinv_c)
    y = 2.0 + (y2 * r * r if seed_y_series else 0.0)

    def deriv(rr, s):
        mm, PP, yy = s
        _, eps, cs2 = eos.state_P(PP)
        den = rr * (rr - 2.0 * mm)
        if den <= 0.0:
            raise Refusal("TOV: horizon reached at r=%.6g (2m=%.6g) -- no stellar "
                          "surface" % (rr, 2.0 * mm))
        num = mm + 4.0 * PI * rr ** 3 * PP
        f = 1.0 - 2.0 * mm / rr
        nup = 2.0 * num / den
        cinv = (eps + PP) / cs2 if (math.isfinite(cs2) and cs2 > 0.0) else 0.0
        F = (1.0 - 4.0 * PI * rr * rr * (eps - PP)) / f
        r2Q = (4.0 * PI * rr * rr * (5.0 * eps + 9.0 * PP + cinv) - 6.0) / f \
            - rr * rr * nup * nup
        return (4.0 * PI * rr * rr * eps,
                -(eps + PP) * num / den,
                (-yy * yy - yy * F - r2Q) / rr)

    levels = sorted([b for b in eos.pressure_breaks() if P_floor < b < Pc],
                    reverse=True) + [P_floor]
    li = 0
    while levels[li] >= P:
        li += 1
    st = (m, P, y)
    rs = [r]
    ms = [m]
    Ps = [P]
    nsteps = 0
    while r < rmax:
        stn = _rk4(deriv, r, st, dr)
        if stn[1] <= levels[li]:
            tgt = levels[li]
            lo, hi = 0.0, dr
            for _ in range(64):
                mid = 0.5 * (lo + hi)
                if _rk4(deriv, r, st, mid)[1] > tgt:
                    lo = mid
                else:
                    hi = mid
            sS = _rk4(deriv, r, st, hi)
            rS = r + hi
            if keep_profile:
                rs.append(rS)
                ms.append(sS[0])
                Ps.append(sS[1])
            if li == len(levels) - 1:
                out = {"R": rS, "M": sS[0], "y_int": sS[2], "C": sS[0] / rS,
                       "dr": dr, "nsteps": nsteps, "rho_c": rho_c,
                       "eps_c": eps_c, "P_c": Pc, "cs2_c": cs2c}
                if keep_profile:
                    out["profile"] = (np.asarray(rs), np.asarray(ms), np.asarray(Ps))
                return out
            # restart just inside the next segment (nudge to avoid re-triggering)
            st = (sS[0], tgt * (1.0 - 1e-15), sS[2])
            r = rS
            li += 1
            continue
        st = stn
        r += dr
        nsteps += 1
        if keep_profile:
            rs.append(r)
            ms.append(st[0])
            Ps.append(st[1])
    raise Refusal("TOV: no stellar surface within r < %.6g (rho_c may be below the "
                  "EOS surface density, or the star is unbound)" % rmax)


def tov_tidal_from_rhoc(eos, rhoc, dr_div=DEFAULT_DR_DIV,
                        rho_floor_frac=DEFAULT_RHO_FLOOR_FRAC,
                        seed_y_series=True, keep_profile=False):
    """Drive the integration from a central REST-MASS density, as the C++ does.

    The surface floor mirrors tov_build (src/xcfc_tov.cpp): a self-bound EOS
    stops at its own P = 0 (finite rho_surface); an ordinary EOS stops at
    rho = rho_floor_frac * rho_c, expressed here as the equivalent pressure so
    that the event is a clean sign change of the integrated variable.
    The step dr = a/dr_div with a = sqrt((dP/drho)_c / (4 pi rho_c)) is the same
    Newtonian length scale the C++ uses -- QUOTE dr_div beside any number.
    """
    if not (rhoc > 0.0):
        raise Refusal("rho_c must be positive (got %r)" % rhoc)
    if eos.rho_surface > 0.0 and rhoc <= eos.rho_surface:
        raise Refusal("rho_c = %.6g is at or below the self-bound surface density "
                      "%.6g of %s: no star exists"
                      % (rhoc, eos.rho_surface, eos.label))
    Pc = eos.P_of_rho(rhoc)
    if not (Pc > 0.0):
        raise Refusal("rho_c = %.6g gives non-positive central pressure %.6g"
                      % (rhoc, Pc))
    _, eps_c, cs2c = eos.state_P(Pc)
    P_floor = 0.0 if eos.rho_surface > 0.0 else eos.P_of_rho(rho_floor_frac * rhoc)
    dPdrho_c = cs2c * (eps_c + Pc) / rhoc
    if not (dPdrho_c > 0.0):
        raise Refusal("(dP/drho) at the centre is %.6g; the EOS is not usable there"
                      % dPdrho_c)
    a = math.sqrt(dPdrho_c / (4.0 * PI * rhoc))
    out = integrate_tov_tidal(eos, Pc, a / dr_div, 400.0 * a, P_floor=P_floor,
                              seed_y_series=seed_y_series, keep_profile=keep_profile)
    out["dr_div"] = dr_div
    out["rho_floor_frac"] = rho_floor_frac
    out["P_floor"] = P_floor
    return out


# ==========================================================================
# k2 FROM y(R) AND C
# ==========================================================================

def k2_closed_form(y, C):
    """Hinderer(2008 erratum)/Damour-Nagar(2009)/Postnikov et al.(2010) k2.

    The denominator is a cancelling sum of O(C) terms whose total is O(C^5), so
    below C = 0.05 the whole expression is evaluated with `decimal` at 60 digits
    (relative cancellation there would otherwise be ~C^-4 * 1e-16)."""
    if not (0.0 < C < 0.5):
        raise Refusal("k2: compactness C=%.6g is outside (0, 0.5)" % C)
    if C < 0.05:
        old = getcontext().prec
        try:
            getcontext().prec = 60
            yd = Decimal(repr(y))
            Cd = Decimal(repr(C))
            one = Decimal(1)
            num = ((Decimal(8) * Cd ** 5 / Decimal(5)) * (one - 2 * Cd) ** 2
                   * (2 + 2 * Cd * (yd - 1) - yd))
            den = (2 * Cd * (6 - 3 * yd + 3 * Cd * (5 * yd - 8))
                   + 4 * Cd ** 3 * (13 - 11 * yd + Cd * (3 * yd - 2)
                                    + 2 * Cd ** 2 * (1 + yd))
                   + 3 * (one - 2 * Cd) ** 2 * (2 - yd + 2 * Cd * (yd - 1))
                   * (one - 2 * Cd).ln())
            if den == 0:
                raise Refusal("k2: denominator vanished at C=%.6g, y=%.6g" % (C, y))
            return float(num / den)
        finally:
            getcontext().prec = old
    num = (8.0 * C ** 5 / 5.0) * (1.0 - 2.0 * C) ** 2 * (2.0 + 2.0 * C * (y - 1.0) - y)
    den = (2.0 * C * (6.0 - 3.0 * y + 3.0 * C * (5.0 * y - 8.0))
           + 4.0 * C ** 3 * (13.0 - 11.0 * y + C * (3.0 * y - 2.0)
                             + 2.0 * C * C * (1.0 + y))
           + 3.0 * (1.0 - 2.0 * C) ** 2 * (2.0 - y + 2.0 * C * (y - 1.0))
           * math.log1p(-2.0 * C))
    if den == 0.0:
        raise Refusal("k2: denominator vanished at C=%.6g, y=%.6g" % (C, y))
    return num / den


def k2_newtonian_limit(y):
    """C -> 0 limit of k2_closed_form: k2 = (1/2)(2 - y)/(3 + y)."""
    if y == -3.0:
        raise Refusal("k2 Newtonian limit: y = -3 is singular")
    return 0.5 * (2.0 - y) / (3.0 + y)


def lambda_from_k2(k2, C):
    return (2.0 / 3.0) * k2 * C ** -5


def surface_jump_dy(R, M, eps_surface):
    """Damour-Nagar / Postnikov et al. matching across a surface energy-density
    discontinuity: y(R^+) = y(R^-) - 4 pi R^3 eps_s / M."""
    return -4.0 * PI * R ** 3 * eps_surface / M


# ==========================================================================
# ANALYTIC INCOMPRESSIBLE ROUTE (selftest arm 3 -- an INDEPENDENT route)
# ==========================================================================

def incompressible_analytic(C, R=10.0, n_steps=40000):
    """k2 of a constant-density star from the EXACT interior Schwarzschild
    background -- no TOV integration at all.  With eps0 = 3M/(4 pi R^3),

        m(r)     = M r^3 / R^3
        A(r)     = sqrt(1 - 2 M r^2 / R^3),   A1 = A(R) = sqrt(1 - 2C)
        P(r)     = eps0 (A - A1) / (3 A1 - A)
        alpha(r) = (3 A1 - A)/2   =>   dnu/dr = 4 M r / (R^3 A (3A1 - A))
        deps/dP  = 0                          (incompressible)
        Dy       = -4 pi R^3 eps0 / M = -3    EXACTLY, at every compactness

    Only the y Riccati equation is integrated, on this closed-form background.
    Returns (y_interior(R), y_after_jump, k2, max |dnu/dr mismatch| against
    2(m + 4 pi r^3 P)/(r(r-2m)), which must vanish if the background is right).
    """
    if not (0.0 < C < 4.0 / 9.0):
        raise Refusal("incompressible: C=%.6g outside the Buchdahl range (0, 4/9)" % C)
    M = C * R
    eps0 = 3.0 * M / (4.0 * PI * R ** 3)
    A1 = math.sqrt(1.0 - 2.0 * C)
    Pc = eps0 * (1.0 - A1) / (3.0 * A1 - 1.0)

    def bg(r):
        A = math.sqrt(1.0 - 2.0 * M * r * r / R ** 3)
        return M * r ** 3 / R ** 3, eps0 * (A - A1) / (3.0 * A1 - A), A

    def dy(r, yy):
        m, P, A = bg(r)
        den = r * (r - 2.0 * m)
        f = 1.0 - 2.0 * m / r
        nup = 4.0 * M * r / (R ** 3 * A * (3.0 * A1 - A))
        F = (1.0 - 4.0 * PI * r * r * (eps0 - P)) / f
        r2Q = (4.0 * PI * r * r * (5.0 * eps0 + 9.0 * P) - 6.0) / f - r * r * nup * nup
        return (-yy * yy - yy * F - r2Q) / r

    h = R / n_steps
    r = h
    y = 2.0 - (4.0 * PI / 7.0) * (11.0 * Pc + eps0 / 3.0) * r * r
    nu_mismatch = 0.0
    while r < R - 1e-13:
        hh = min(h, R - r)
        k1 = dy(r, y)
        k2_ = dy(r + 0.5 * hh, y + 0.5 * hh * k1)
        k3 = dy(r + 0.5 * hh, y + 0.5 * hh * k2_)
        k4 = dy(r + hh, y + hh * k3)
        y += hh / 6.0 * (k1 + 2.0 * k2_ + 2.0 * k3 + k4)
        r += hh
        m, P, A = bg(r)
        nup_a = 4.0 * M * r / (R ** 3 * A * (3.0 * A1 - A))
        nup_b = 2.0 * (m + 4.0 * PI * r ** 3 * P) / (r * (r - 2.0 * m))
        nu_mismatch = max(nu_mismatch, abs(nup_a / nup_b - 1.0))
    y_plus = y - 3.0
    return y, y_plus, k2_closed_form(y_plus, C), nu_mismatch, M, R, eps0, Pc


def incompressible_numeric(C, R=10.0, dr_div=40000):
    """The SAME star through the production pipeline: an incompressible EOS
    driven from the analytic central pressure, TOV integrated numerically."""
    M = C * R
    eps0 = 3.0 * M / (4.0 * PI * R ** 3)
    A1 = math.sqrt(1.0 - 2.0 * C)
    Pc = eps0 * (1.0 - A1) / (3.0 * A1 - 1.0)
    eos = IncompressibleEOS(eps0)
    out = integrate_tov_tidal(eos, Pc, R / dr_div, 10.0 * R, P_floor=0.0)
    dy = surface_jump_dy(out["R"], out["M"], eos.eps_surface)
    out["dy"] = dy
    out["y_R"] = out["y_int"] + dy
    out["k2"] = k2_closed_form(out["y_R"], out["C"])
    return out


# ==========================================================================
# SIDECAR / CONFIG INGESTION
# ==========================================================================

def _need(d, keys, what):
    missing = [k for k in keys if k not in d]
    if missing:
        raise Refusal("%s: the sidecar does not carry %s -- refusing to invent "
                      "EOS parameters" % (what, ", ".join(missing)))


def eos_from_sidecar(sc):
    """(eos, rhoc, crosscheck) from a parsed .xstar.json.

    `crosscheck` compares the constants THIS file derives from the user-facing
    parameters against the ones the C++ wrote into the sidecar.  It is a real
    check with a real tolerance (TOL_EOS_REL): if the two codes have drifted,
    everything downstream is void and this is where it shows.
    """
    if "cold_eos" not in sc:
        raise Refusal("sidecar has no 'cold_eos' field; cannot tell what matter "
                      "this star is made of")
    if "rhoc" not in sc:
        raise Refusal("sidecar has no 'rhoc' field")
    cold = str(sc["cold_eos"])
    rhoc = float(sc["rhoc"])
    checks = []

    if cold.startswith("strange"):
        _need(sc, ("strange_B14_MeV", "strange_a4", "strange_baryon_mass_MeV"),
              "strange EOS")
        prov = str(sc.get("strange_a2_provenance", ""))
        if prov == "derived_ms2_minus_4gap2":
            _need(sc, ("strange_ms_MeV", "strange_gap_MeV"), "strange EOS")
            eos = StrangeBagEOS(float(sc["strange_B14_MeV"]), float(sc["strange_a4"]),
                                ms_MeV=float(sc["strange_ms_MeV"]),
                                gap_MeV=float(sc["strange_gap_MeV"]),
                                baryon_mass_MeV=float(sc["strange_baryon_mass_MeV"]),
                                label=cold)
        else:
            _need(sc, ("strange_a2_effective_MeV2",), "strange EOS")
            eos = StrangeBagEOS(float(sc["strange_B14_MeV"]), float(sc["strange_a4"]),
                                a2_MeV2=float(sc["strange_a2_effective_MeV2"]),
                                baryon_mass_MeV=float(sc["strange_baryon_mass_MeV"]),
                                label=cold)
        for key, mine in (("strange_B_MeV_fm3", eos.B_MeVfm3),
                          ("strange_a2_effective_MeV2", eos.params["a2_MeV2"]),
                          ("strange_mu_surface_MeV", eos.mu_surface_MeV),
                          ("strange_nB_surface_fm3", eos.nB_surface_fm3),
                          ("strange_rho_surface", eos.rho_surface),
                          ("strange_eps_surface", eos.eps_surface)):
            if key in sc:
                checks.append((key, float(sc[key]), mine))
    elif cold.startswith("pp"):
        preset = sc.get("cold_eos_pp_preset")
        if preset is None:
            raise Refusal("piecewise-polytrope sidecar carries no "
                          "'cold_eos_pp_preset'; refusing to guess the fit")
        lam = float(sc.get("cold_eos_pp_lambda", 1.0))
        eos = PiecewisePolytropeEOS.from_preset(str(preset), lam=lam)
        for key, mine in (("cold_eos_pp_segK", eos.K),
                          ("cold_eos_pp_segG", eos.G),
                          ("cold_eos_pp_segB", eos.B)):
            if key in sc:
                ship = list(sc[key])
                if len(ship) != len(mine):
                    raise Refusal("%s: sidecar has %d entries, this build has %d"
                                  % (key, len(ship), len(mine)))
                for i, (a, b) in enumerate(zip(ship, mine)):
                    checks.append(("%s[%d]" % (key, i), float(a), float(b)))
    elif cold.startswith("poly"):
        _need(sc, ("cold_eos_poly_K", "cold_eos_poly_Gamma"), "polytrope EOS")
        eos = PolytropeEOS(float(sc["cold_eos_poly_K"]), float(sc["cold_eos_poly_Gamma"]))
    else:
        raise Refusal("cold_eos %r is not a family this tool implements "
                      "(supported: 'pp:*' piecewise polytrope, 'strange:*' "
                      "interacting bag, 'poly')" % cold)

    worst = 0.0
    worst_key = None
    rows = []
    for key, ship, mine in checks:
        scale = max(abs(ship), abs(mine), 1e-300)
        rel = abs(ship - mine) / scale
        rows.append({"key": key, "sidecar": ship, "recomputed": mine, "rel_dev": rel})
        if rel > worst:
            worst, worst_key = rel, key
    crosscheck = {"n_checked": len(rows), "max_rel_dev": worst,
                  "worst_key": worst_key, "tolerance": TOL_EOS_REL,
                  "pass": bool(rows) and worst <= TOL_EOS_REL,
                  "rows": rows}
    if not rows:
        crosscheck["pass"] = None
        crosscheck["note"] = ("sidecar carried no derived EOS constants to check "
                              "against; the EOS was rebuilt from its user-facing "
                              "parameters only")
    return eos, rhoc, crosscheck


def eos_from_config(path):
    """Build an EOS from a configs/*.cfg token file (the same file the C++ star
    build was given).  Only EOS tokens are honoured; SPH/relaxation tokens are
    ignored, and an unrecognised --eos value is a refusal, never a default."""
    if not os.path.exists(path):
        raise Refusal("EOS config not found: %s" % path)
    toks = []
    with open(path, "r") as fh:
        for line in fh:
            line = line.split("#", 1)[0].strip()
            if line:
                toks.extend(line.split())
    kind = None
    vals = {}
    i = 0
    while i < len(toks):
        t = toks[i]
        if t == "--eos" and i + 1 < len(toks):
            kind = toks[i + 1]
            i += 2
            continue
        for flag in ("--sq-b14", "--sq-a4", "--sq-ms", "--sq-gap", "--sq-mb",
                     "--pp-preset", "--poly-k", "--poly-gamma"):
            if t == flag and i + 1 < len(toks):
                vals[flag] = toks[i + 1]
                break
        i += 1
    if kind is None:
        raise Refusal("%s carries no '--eos' selector" % path)
    if kind == "strange":
        for f in ("--sq-b14", "--sq-a4", "--sq-ms", "--sq-gap"):
            if f not in vals:
                raise Refusal("%s: --eos strange needs %s" % (path, f))
        return StrangeBagEOS(float(vals["--sq-b14"]), float(vals["--sq-a4"]),
                             ms_MeV=float(vals["--sq-ms"]),
                             gap_MeV=float(vals["--sq-gap"]),
                             baryon_mass_MeV=float(vals.get("--sq-mb", 939.56542052)),
                             label="strange:%s" % os.path.basename(path))
    if kind == "pp":
        if "--pp-preset" not in vals:
            raise Refusal("%s: --eos pp needs --pp-preset" % path)
        return PiecewisePolytropeEOS.from_preset(vals["--pp-preset"])
    if kind == "poly":
        if "--poly-k" not in vals or "--poly-gamma" not in vals:
            raise Refusal("%s: --eos poly needs --poly-k and --poly-gamma; the "
                          "config does not carry them, and this tool will not "
                          "invent a polytrope" % path)
        return PolytropeEOS(float(vals["--poly-k"]), float(vals["--poly-gamma"]))
    raise Refusal("%s: --eos %r is not poly|pp|strange" % (path, kind))


# ==========================================================================
# PROFILE CROSS-VALIDATION (requirement 4)
# ==========================================================================

def crosscheck_profile(eos, result, csv_path, sc):
    """Compare THIS integration against the shipped TOV profile.

    The shipped grid is the finer of the two, so IT is interpolated onto MY
    radii (interpolating the coarse one instead would report my own
    interpolation error as physics).  rho is compared in log space because it
    spans nine decades across the crust.  Window: r/R in [0.05, 0.95] -- the
    inner cut avoids the r -> 0 series region where both curves are ~0/0, the
    outer cut avoids the surface event where the two codes use DIFFERENT
    termination conventions (the C++ interpolates linearly in rho over its own
    step; this file bisects on P).  Both cuts are stated, not hidden.
    """
    if not os.path.exists(csv_path):
        return {"status": "NOT_EVALUABLE",
                "reason": "shipped profile %s not found" % csv_path}
    d = np.genfromtxt(csv_path, delimiter=",", names=True)
    for col in ("r_areal", "m_grav", "rho"):
        if col not in (d.dtype.names or ()):
            return {"status": "NOT_EVALUABLE",
                    "reason": "profile csv lacks column %r (has %s)"
                              % (col, ", ".join(d.dtype.names or ()))}
    rr, mm, PP = result["profile"]
    rho_mine = np.array([eos.state_P(p)[0] for p in PP])
    R = result["R"]
    lo, hi = PROFILE_WINDOW
    sel = (rr > lo * R) & (rr < hi * R)
    if sel.sum() < 20:
        return {"status": "NOT_EVALUABLE",
                "reason": "fewer than 20 of my radial points fall in r/R in "
                          "[%.2f, %.2f]" % (lo, hi)}
    rs = d["r_areal"]
    m_ship = np.interp(rr[sel], rs, d["m_grav"])
    pos = d["rho"] > 0
    rho_ship = np.exp(np.interp(rr[sel], rs[pos], np.log(d["rho"][pos])))
    m_dev = float(np.max(np.abs(mm[sel] / m_ship - 1.0)))
    rho_dev = float(np.max(np.abs(rho_mine[sel] / rho_ship - 1.0)))

    M_ship = float(sc.get("M_grav", d["m_grav"][-1]))
    R_ship = float(sc.get("R_areal", rs[-1]))
    M_dev = abs(result["M"] / M_ship - 1.0)
    R_dev = abs(R / R_ship - 1.0)

    # --- the density comparison, done in BOTH directions --------------------
    # rho(r) at matched r is ILL-CONDITIONED in the outer crust of a hadronic
    # star: |d ln rho / d ln r| reaches several hundred there, so a radial
    # offset of dR/R = 1e-5 (the two codes stop the integration by different
    # conventions) shows up as a ~3e-3 density difference even when both
    # integrations are exact.  MEASURED, and the two numbers are printed side
    # by side so nothing is hidden:
    #   * amplification = max |d ln rho / d ln r| over the window
    #   * the ill-conditioned gate carries the algebraically required allowance
    #     amplification * R_rel_dev on top of TOL_RHO_PROFILE;
    #   * the WELL-CONDITIONED transpose r(rho) -- "at which radius does each
    #     code reach this density" -- is the same information divided by the
    #     amplification, and it is gated tightly at TOL_R_OF_RHO.
    lr = np.abs(np.gradient(np.log(d["rho"][pos]), np.log(rs[pos])))
    wsel = (rs[pos] > lo * R_ship) & (rs[pos] < hi * R_ship)
    amp = float(np.max(lr[wsel])) if wsel.any() else float("nan")
    rho_allow = TOL_RHO_PROFILE + (amp * R_dev if np.isfinite(amp) else 0.0)

    lo_m, hi_m = float(rho_mine[sel].min()), float(rho_mine[sel].max())
    rho_s_sorted = d["rho"][pos]
    lo_s, hi_s = float(rho_s_sorted.min()), float(rho_s_sorted.max())
    a_lo, a_hi = max(lo_m, lo_s), min(hi_m, hi_s)
    span_mine = math.log(hi_m) - math.log(lo_m)
    overlap = (math.log(a_hi) - math.log(a_lo)) / span_mine if (a_hi > a_lo and
                                                                span_mine > 0) else 0.0
    if overlap >= TOL_DENSITY_OVERLAP:
        lv = np.exp(np.linspace(math.log(a_lo), math.log(a_hi), 400))
        r_mine_of_rho = np.interp(np.log(lv), np.log(rho_mine[::-1]), rr[::-1])
        r_ship_of_rho = np.interp(np.log(lv), np.log(rho_s_sorted[::-1]), rs[pos][::-1])
        r_of_rho_dev = float(np.max(np.abs(r_mine_of_rho / r_ship_of_rho - 1.0)))
    else:
        r_of_rho_dev = float("inf")

    fails = []
    if M_dev > TOL_M_REL:
        fails.append("M rel dev %.3e > %.1e" % (M_dev, TOL_M_REL))
    if R_dev > TOL_R_REL:
        fails.append("R rel dev %.3e > %.1e" % (R_dev, TOL_R_REL))
    if m_dev > TOL_M_PROFILE:
        fails.append("m(r) rel dev %.3e > %.1e" % (m_dev, TOL_M_PROFILE))
    if overlap < TOL_DENSITY_OVERLAP:
        fails.append("the two profiles share only %.1f%% of my window's "
                     "log-density range (need %.0f%%)"
                     % (100 * overlap, 100 * TOL_DENSITY_OVERLAP))
    elif r_of_rho_dev > TOL_R_OF_RHO:
        fails.append("r(rho) rel dev %.3e > %.1e" % (r_of_rho_dev, TOL_R_OF_RHO))
    if rho_dev > rho_allow:
        fails.append("rho(r) rel dev %.3e > %.3e (= %.1e base + amplification "
                     "%.1f x R offset %.2e)"
                     % (rho_dev, rho_allow, TOL_RHO_PROFILE, amp, R_dev))
    return {"status": "PASS" if not fails else "FAIL",
            "n_points": int(sel.sum()),
            "window_r_over_R": list(PROFILE_WINDOW),
            "M_mine": result["M"], "M_shipped": M_ship, "M_rel_dev": M_dev,
            "R_mine": R, "R_shipped": R_ship, "R_rel_dev": R_dev,
            "m_profile_max_rel_dev": m_dev,
            "rho_profile_max_rel_dev": rho_dev,
            "rho_profile_allowance": rho_allow,
            "rho_log_slope_amplification": amp,
            "r_of_rho_max_rel_dev": r_of_rho_dev,
            "density_range_overlap_fraction": overlap,
            "tolerances": {"M": TOL_M_REL, "R": TOL_R_REL,
                           "m_profile": TOL_M_PROFILE,
                           "r_of_rho": TOL_R_OF_RHO,
                           "rho_profile_base": TOL_RHO_PROFILE,
                           "density_overlap": TOL_DENSITY_OVERLAP},
            "failures": fails}


# ==========================================================================
# THE HEADLINE COMPUTATION
# ==========================================================================

def _plausibility(k2, lam):
    notes = []
    if not (K2_PLAUSIBLE[0] <= k2 <= K2_PLAUSIBLE[1]):
        notes.append("k2 = %.5f is OUTSIDE the plausibility gate [%.2f, %.2f] "
                     "(hadronic NS ~0.05-0.15, Hinderer+2010; self-bound quark "
                     "stars larger, up to ~0.2, Postnikov+2010)"
                     % (k2, K2_PLAUSIBLE[0], K2_PLAUSIBLE[1]))
    if not (LAMBDA_PLAUSIBLE[0] <= lam <= LAMBDA_PLAUSIBLE[1]):
        notes.append("Lambda = %.1f is OUTSIDE the plausibility gate [%.0f, %.0f] "
                     "(GW170817 gives Lambda(1.4 Msun) = 190 +390/-120, LVC 2018)"
                     % (lam, LAMBDA_PLAUSIBLE[0], LAMBDA_PLAUSIBLE[1]))
    return notes


def k2_from_eos(eos, rhoc, dr_div=DEFAULT_DR_DIV,
                rho_floor_frac=DEFAULT_RHO_FLOOR_FRAC,
                apply_jump=True, keep_profile=False, step_check=True):
    """The full computation for one (EOS, rho_c).  Returns a dict; raises
    Refusal rather than guessing."""
    res = tov_tidal_from_rhoc(eos, rhoc, dr_div=dr_div,
                              rho_floor_frac=rho_floor_frac,
                              keep_profile=keep_profile)
    R, M, C = res["R"], res["M"], res["C"]
    eps_surf = eos.state_P(surface_floor_pressure(eos, rho_floor_frac, rhoc))[1] \
        if eos.rho_surface <= 0.0 else eos.eps_surface
    dy = surface_jump_dy(R, M, eps_surf)
    y_int = res["y_int"]
    y_R = y_int + dy if apply_jump else y_int
    k2 = k2_closed_form(y_R, C)
    k2_nojump = k2_closed_form(y_int, C)
    lam = lambda_from_k2(k2, C)

    spread = None
    k2_half = None
    if step_check:
        res2 = tov_tidal_from_rhoc(eos, rhoc, dr_div=2 * dr_div,
                                   rho_floor_frac=rho_floor_frac)
        eps2 = eos.eps_surface if eos.rho_surface > 0.0 else \
            eos.state_P(surface_floor_pressure(eos, rho_floor_frac, rhoc))[1]
        dy2 = surface_jump_dy(res2["R"], res2["M"], eps2)
        y2 = res2["y_int"] + (dy2 if apply_jump else 0.0)
        k2_half = k2_closed_form(y2, res2["C"])
        spread = abs(k2_half - k2) / abs(k2)

    out = {
        "eos": eos.describe(),
        "eos_kind": eos.kind,
        "eos_params": dict(eos.params),
        "rho_c": rhoc,
        "eps_c": res["eps_c"], "P_c": res["P_c"], "cs2_c": res["cs2_c"],
        "M": M, "R": R, "R_km": R * L0_KM, "C": C,
        "y_interior_R": y_int,
        "surface_eps": eps_surf,
        "surface_eps_over_eps_c": eps_surf / res["eps_c"],
        "jump_dy": dy,
        "jump_applied": bool(apply_jump),
        "jump_fired": bool(abs(dy) > 1.0e-3),
        "jump_fired_threshold_abs_dy": 1.0e-3,
        "y_R_used": y_R,
        "k2": k2,
        "k2_without_surface_jump": k2_nojump,
        "k2_jump_effect_ratio": (k2 / k2_nojump) if k2_nojump else None,
        "Lambda": lam,
        "Lambda_without_surface_jump": lambda_from_k2(k2_nojump, C),
        "integration": {"dr_div": dr_div, "dr": res["dr"],
                        "n_steps": res["nsteps"],
                        "rho_floor_frac": rho_floor_frac,
                        "P_floor": res["P_floor"],
                        "k2_at_half_step": k2_half,
                        "k2_step_spread_rel": spread,
                        "k2_step_spread_tolerance": TOL_K2_STEP_REL,
                        "step_converged": (None if spread is None
                                           else bool(spread <= TOL_K2_STEP_REL))},
        "plausibility_notes": _plausibility(k2, lam),
        "formula_note": ("k2 from the Hinderer/Damour-Nagar closed form in "
                         "(y(R^+), C); y(R^+) = y(R^-) - 4 pi R^3 eps_s / M; "
                         "Lambda = (2/3) k2 C^-5.  QUOTE dr_div, rho_floor_frac "
                         "and k2_step_spread_rel beside k2."),
    }
    if keep_profile:
        out["_result"] = res
    return out


def surface_floor_pressure(eos, rho_floor_frac, rhoc):
    """Pressure at the termination floor for an EOS with no self-bound surface
    (so that the 'jump' term is evaluated at exactly the radius the integration
    stopped at -- for a hadronic star this is ~1e-9 of the central density and
    the term is correctly negligible, without a special case)."""
    return eos.P_of_rho(rho_floor_frac * rhoc)


def k2_from_star(star_path, dr_div=DEFAULT_DR_DIV,
                 rho_floor_frac=DEFAULT_RHO_FLOOR_FRAC,
                 apply_jump=True, allow_no_profile=False, step_check=True):
    """THE importable entry point.  `star_path` is stars/<name>.xstar (with or
    without the extension); the sidecar <path>.json supplies the EOS and rho_c,
    and <path>.profile.csv supplies the cross-validation arm."""
    base = star_path
    if base.endswith(".json"):
        base = base[:-5]
    if base.endswith(".profile.csv"):
        base = base[:-12]
    side = base + ".json"
    prof = base + ".profile.csv"
    if not os.path.exists(side):
        raise Refusal("star sidecar not found: %s" % side)
    with open(side, "r") as fh:
        sc = json.load(fh)
    eos, rhoc, eos_check = eos_from_sidecar(sc)
    if eos_check.get("pass") is False:
        raise Failure("EOS reconstruction disagrees with the sidecar: worst key "
                      "%s at rel dev %.3e > %.1e -- this file and the C++ are not "
                      "running the same matter"
                      % (eos_check["worst_key"], eos_check["max_rel_dev"], TOL_EOS_REL))
    out = k2_from_eos(eos, rhoc, dr_div=dr_div, rho_floor_frac=rho_floor_frac,
                      apply_jump=apply_jump, keep_profile=True,
                      step_check=step_check)
    res = out.pop("_result")
    out["star"] = os.path.basename(base)
    out["star_path"] = base
    out["sidecar_M_grav"] = sc.get("M_grav")
    out["sidecar_R_areal"] = sc.get("R_areal")
    out["sidecar_compactness"] = sc.get("compactness")
    out["eos_crosscheck"] = eos_check
    out["profile_crosscheck"] = crosscheck_profile(eos, res, prof, sc)
    st = out["profile_crosscheck"]["status"]
    if st == "NOT_EVALUABLE" and not allow_no_profile:
        raise Refusal("profile cross-validation is NOT_EVALUABLE (%s). This is the "
                      "only external check on the integration; pass "
                      "--allow-no-profile to proceed without it, deliberately."
                      % out["profile_crosscheck"]["reason"])
    return out


# ==========================================================================
# PRINTING
# ==========================================================================

def print_result(out):
    print("star        : %s" % out.get("star", "(from --eos-config)"))
    print("EOS         : %s" % out["eos"])
    print("rho_c       : %.6e code  (eps_c %.6e, P_c %.6e, cs2_c %.6f)"
          % (out["rho_c"], out["eps_c"], out["P_c"], out["cs2_c"]))
    it = out["integration"]
    print("integration : dr_div %d (dr = %.4e code), %d RK4 steps, "
          "rho_floor_frac %.1e"
          % (it["dr_div"], it["dr"], it["n_steps"], it["rho_floor_frac"]))
    print("structure   : M = %.8f Msun, R = %.8f code = %.4f km, C = M/R = %.8f"
          % (out["M"], out["R"], out["R_km"], out["C"]))
    if out.get("sidecar_M_grav") is not None:
        print("              (sidecar says M = %.8f, R = %.8f, C = %.8f)"
              % (out["sidecar_M_grav"], out["sidecar_R_areal"],
                 out["sidecar_compactness"]))

    ec = out.get("eos_crosscheck")
    if ec:
        if ec.get("pass") is None:
            print("EOS check   : %s" % ec.get("note"))
        else:
            print("[%s] EOS reconstruction vs sidecar -- max rel dev %.2e over %d "
                  "derived constants (worst %s), tolerance %.0e"
                  % ("PASS" if ec["pass"] else "FAIL", ec["max_rel_dev"],
                     ec["n_checked"], ec["worst_key"], ec["tolerance"]))

    print()
    print("surface     : eps(R^-) = %.6e  (= %.4g x eps_c); exterior is vacuum, "
          "so this IS the jump" % (out["surface_eps"], out["surface_eps_over_eps_c"]))
    print("jump term   : Dy = -4 pi R^3 eps_s / M = %+.6f   -> %s"
          % (out["jump_dy"],
             "FIRED (|Dy| > %.0e)" % out["jump_fired_threshold_abs_dy"]
             if out["jump_fired"] else
             "negligible (|Dy| <= %.0e), as expected for a star whose eps -> 0 "
             "at the surface" % out["jump_fired_threshold_abs_dy"]))
    print("              y(R^-) = %.8f   ->   y(R^+) = %.8f%s"
          % (out["y_interior_R"], out["y_R_used"],
             "" if out["jump_applied"] else "   [--no-jump-correction: NOT applied]"))
    print()
    print("k2          : %.6f      (step-refinement spread %s)"
          % (out["k2"],
             "%.2e relative, tolerance %.0e -> %s"
             % (it["k2_step_spread_rel"], it["k2_step_spread_tolerance"],
                "converged" if it["step_converged"] else "NOT CONVERGED")
             if it["k2_step_spread_rel"] is not None else "not measured"))
    print("Lambda      : %.2f      [Lambda = (2/3) k2 C^-5]" % out["Lambda"])
    print("INTERNAL COMPARISON -- what the answer would have been WITHOUT the")
    print("surface-jump correction (this is the headline for self-bound stars):")
    print("              k2_nojump = %.6f, Lambda_nojump = %.2f  ->  the "
          "correction multiplies k2 by %.3f"
          % (out["k2_without_surface_jump"], out["Lambda_without_surface_jump"],
             out["k2_jump_effect_ratio"] if out["k2_jump_effect_ratio"] else float("nan")))

    pc = out.get("profile_crosscheck")
    if pc:
        print()
        if pc["status"] == "NOT_EVALUABLE":
            print("[NOT_EVALUABLE] profile cross-validation -- %s" % pc["reason"])
        else:
            print("[%s] profile cross-validation vs the shipped TOV "
                  "(r/R in [%.2f, %.2f], %d of my radial points; the shipped grid "
                  "is interpolated onto mine, rho in log space)"
                  % (pc["status"], pc["window_r_over_R"][0], pc["window_r_over_R"][1],
                     pc["n_points"]))
            print("        M   rel dev %.3e  (tol %.0e)   mine %.9f vs shipped %.9f"
                  % (pc["M_rel_dev"], pc["tolerances"]["M"], pc["M_mine"], pc["M_shipped"]))
            print("        R   rel dev %.3e  (tol %.0e)   mine %.9f vs shipped %.9f"
                  % (pc["R_rel_dev"], pc["tolerances"]["R"], pc["R_mine"], pc["R_shipped"]))
            print("        m(r)   max rel dev %.3e  (tol %.0e)"
                  % (pc["m_profile_max_rel_dev"], pc["tolerances"]["m_profile"]))
            print("        r(rho) max rel dev %.3e  (tol %.0e)  <- the density "
                  "comparison in its WELL-CONDITIONED direction; density range "
                  "overlap %.1f%%"
                  % (pc["r_of_rho_max_rel_dev"], pc["tolerances"]["r_of_rho"],
                     100 * pc["density_range_overlap_fraction"]))
            print("        rho(r) max rel dev %.3e  (tol %.3e = %.0e base + "
                  "amplification %.1f x R offset %.2e)"
                  % (pc["rho_profile_max_rel_dev"], pc["rho_profile_allowance"],
                     pc["tolerances"]["rho_profile_base"],
                     pc["rho_log_slope_amplification"], pc["R_rel_dev"]))
            print("               [max |dln rho/dln r| in the window is %.1f, so a "
                  "radial offset of dR/R alone shows up here multiplied by it]"
                  % pc["rho_log_slope_amplification"])
            for f in pc["failures"]:
                print("        FAILURE: %s" % f)

    if out["plausibility_notes"]:
        print()
        print("*** IMPLAUSIBLE *** (loud flag; does NOT change the exit code -- "
              "this is a physics judgement, not a code failure)")
        for n in out["plausibility_notes"]:
            print("    !!! %s" % n)
    else:
        print()
        print("plausibility: k2 in [%.2f, %.2f] and Lambda in [%.0f, %.0f] -- "
              "inside the literature gates (hadronic k2 ~0.05-0.15, Hinderer+2010; "
              "self-bound larger, Postnikov+2010)"
              % (K2_PLAUSIBLE[0], K2_PLAUSIBLE[1],
                 LAMBDA_PLAUSIBLE[0], LAMBDA_PLAUSIBLE[1]))


# ==========================================================================
# SELFTEST
# ==========================================================================

def _report(name, ok, detail):
    print("[%s] %s -- %s" % ("PASS" if ok else "FAIL", name, detail))
    return bool(ok)


def selftest():
    print("tidal_love_tov selftest (pre-registered tolerances live in the module "
          "docstring; every arm below has a way to fail)")
    ok_all = True

    # ---- arm 1: Newtonian incompressible -> 3/4 ---------------------------
    errs = []
    for C in (1.0e-2, 1.0e-3, 1.0e-4):
        _, _, k2, _, _, _, _, _ = incompressible_analytic(C, R=10.0, n_steps=20000)
        errs.append((C, k2, abs(k2 - 0.75)))
    lin = all(e[2] < 6.0 * e[0] for e in errs)
    ratios = [errs[i][2] / errs[i + 1][2] for i in range(len(errs) - 1)]
    decade = all(8.0 < r < 12.0 for r in ratios)
    ok_all &= _report(
        "Newtonian incompressible: k2 -> 3/4 (exact) as C -> 0", lin and decade,
        "k2 = " + ", ".join("%.6f@C=%.0e" % (e[1], e[0]) for e in errs)
        + "; |k2-3/4| < 6C for all, and falls by %s per decade of C (expect ~10)"
        % ", ".join("%.2f" % r for r in ratios))

    # ---- arm 2: Newtonian n=1 polytrope -> 0.2599 -------------------------
    # For Gamma=2 (n=1) the Newtonian compactness is C = 2 K rho_c, so K and
    # rho_c below put the star at C = 2e-4 and 2e-5.
    vals = []
    for rc in (1.0e-6, 1.0e-7):
        eos = PolytropeEOS(100.0, 2.0)
        o = k2_from_eos(eos, rc, dr_div=2000, step_check=False)
        vals.append((o["C"], o["k2"]))
    ok = all(abs(v[1] / 0.2599 - 1.0) < 0.01 for v in vals)
    ok_all &= _report(
        "Newtonian n=1 polytrope: k2 -> 0.2599 (literature) as C -> 0", ok,
        "k2 = " + ", ".join("%.6f@C=%.2e" % (v[1], v[0]) for v in vals)
        + "; tolerance 1% of 0.2599")

    # ---- arm 3: GR incompressible, two independent routes ------------------
    rows = []
    worst_k2, worst_nu = 0.0, 0.0
    for C in (0.05, 0.15, 0.25):
        ya, yp, k2a, numis, M, R, eps0, Pc = incompressible_analytic(C, R=10.0,
                                                                     n_steps=60000)
        n = incompressible_numeric(C, R=10.0, dr_div=60000)
        dk = abs(n["k2"] / k2a - 1.0)
        dMR = max(abs(n["M"] / M - 1.0), abs(n["R"] / R - 1.0))
        rows.append((C, k2a, n["k2"], dk, dMR, numis))
        worst_k2 = max(worst_k2, dk, dMR)
        worst_nu = max(worst_nu, numis)
    ok_all &= _report(
        "GR incompressible: numerical pipeline == exact interior-Schwarzschild "
        "route (jump Dy = -3 exactly)", worst_k2 < 1.0e-4,
        "max rel dev %.2e over C = 0.05/0.15/0.25 (tolerance 1e-4); k2_analytic = "
        % worst_k2 + ", ".join("%.6f@C=%.2f" % (r[1], r[0]) for r in rows))
    ok_all &= _report(
        "GR incompressible: analytic dnu/dr == 2(m+4pi r^3 P)/(r(r-2m))",
        worst_nu < 1.0e-12,
        "max pointwise rel mismatch %.2e (tolerance 1e-12) -- certifies the "
        "closed-form background itself" % worst_nu)

    # ---- arm 4: CONTROL -- the surface-jump correction must be load-bearing
    eos_q = StrangeBagEOS(137.5, 0.75, ms_MeV=100.0, gap_MeV=0.0)
    oq = k2_from_eos(eos_q, 1.003e-3, dr_div=2000, step_check=False)
    ratio = abs(oq["k2_without_surface_jump"] / oq["k2"] - 1.0)
    detected = (ratio > 0.5) and oq["jump_fired"] and abs(oq["jump_dy"]) > 1.0
    ok_all &= _report(
        "CONTROL (must be detected): bag EOS with the surface-jump correction "
        "DISABLED gives a detectably different k2", detected,
        "k2 = %.6f with the jump, %.6f without -> |1 - ratio| = %.3f (threshold "
        "0.50); jump_fired = %s with Dy = %+.4f (threshold |Dy| > 1). If this "
        "arm ever passes trivially the correction is not load-bearing."
        % (oq["k2"], oq["k2_without_surface_jump"], ratio, oq["jump_fired"],
           oq["jump_dy"]))

    # ---- arm 5: CONTROL -- the profile cross-check must be able to FAIL ----
    star = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                        "stars", "QS_BD_M135_N1000_n48.xstar")
    star = os.path.normpath(star)
    if os.path.exists(star + ".json"):
        with open(star + ".json") as fh:
            sc = json.load(fh)
        eos_s, rhoc_s, _ = eos_from_sidecar(sc)
        good = tov_tidal_from_rhoc(eos_s, rhoc_s, dr_div=2000, keep_profile=True)
        bad = tov_tidal_from_rhoc(eos_s, rhoc_s * 1.02, dr_div=2000, keep_profile=True)
        cg = crosscheck_profile(eos_s, good, star + ".profile.csv", sc)
        cb = crosscheck_profile(eos_s, bad, star + ".profile.csv", sc)
        ok = (cg["status"] == "PASS") and (cb["status"] == "FAIL")
        ok_all &= _report(
            "CONTROL (must be detected): profile cross-validation FAILS on a "
            "deliberately wrong rho_c (+2%)", ok,
            "correct rho_c -> %s (M dev %.2e, r(rho) dev %.2e, rho(r) dev %.2e); "
            "rho_c x 1.02 -> %s (M dev %.2e, r(rho) dev %.2e, rho(r) dev %.2e; "
            "tripped: %s). The arm can fail, so its passes mean something."
            % (cg["status"], cg["M_rel_dev"], cg["r_of_rho_max_rel_dev"],
               cg["rho_profile_max_rel_dev"],
               cb["status"], cb["M_rel_dev"], cb["r_of_rho_max_rel_dev"],
               cb["rho_profile_max_rel_dev"],
               "; ".join(cb["failures"]) or "nothing"))
    else:
        ok_all &= _report("CONTROL: profile cross-validation can fail", False,
                          "NOT_EVALUABLE: %s.json is missing, so the control could "
                          "not be exercised -- treated as a FAILURE, not skipped"
                          % star)

    # ---- arm 6: CONTROL -- refusal below the self-bound surface ------------
    try:
        k2_from_eos(eos_q, 0.5 * eos_q.rho_surface, dr_div=500, step_check=False)
        refused, why = False, "no Refusal raised -- a number was returned for a "\
                              "central density with no star"
    except Refusal as exc:
        refused, why = True, str(exc)[:120]
    ok_all &= _report("CONTROL (must be detected): rho_c below the self-bound "
                      "surface density REFUSES", refused, why)

    # ---- arm 7: closed-form k2 -> Newtonian limit --------------------------
    worst = 0.0
    for yy in (-1.0, -0.5, 0.0, 0.29, 1.0, 1.68, 2.0):
        a = k2_closed_form(yy, 1.0e-6)
        b = k2_newtonian_limit(yy)
        worst = max(worst, abs(a - b))
    ok_all &= _report(
        "closed-form k2(y, C) -> (1/2)(2-y)/(3+y) as C -> 0", worst < 1.0e-5,
        "max |k2(y, C=1e-6) - Newtonian form| = %.2e over y in [-1, 2] "
        "(tolerance 1e-5); also certifies the 60-digit decimal branch" % worst)

    # ---- arm 8: CONTROL -- the central series seed is load-bearing ---------
    # At a COARSE start radius r0 = dr the y = 2 + y2 r0^2 series and a bare
    # y(r0) = 2 must give DETECTABLY different k2 (otherwise the seed is dead
    # code and this arm is decoration); at the production step the difference
    # must have washed out entirely, so the shipped number does not depend on
    # which seed was chosen.
    eos_pp = PiecewisePolytropeEOS.from_preset("SFHoHD")

    def _k2_seed(eos_t, rc, dd, seed):
        a = tov_tidal_from_rhoc(eos_t, rc, dr_div=dd, seed_y_series=seed)
        eps_s = (eos_t.eps_surface if eos_t.rho_surface > 0.0
                 else eos_t.eps_of_rho(DEFAULT_RHO_FLOOR_FRAC * rc))
        return k2_closed_form(a["y_int"] + surface_jump_dy(a["R"], a["M"], eps_s),
                              a["C"])
    coarse, fine = [], []
    for eos_t, rc in ((eos_q, 1.003e-3), (eos_pp, 1.954e-3)):
        coarse.append(abs(_k2_seed(eos_t, rc, 4, True) / _k2_seed(eos_t, rc, 4, False) - 1.0))
        fine.append(abs(_k2_seed(eos_t, rc, DEFAULT_DR_DIV, True)
                        / _k2_seed(eos_t, rc, DEFAULT_DR_DIV, False) - 1.0))
    ok_all &= _report(
        "CONTROL (must be detected): the central series seed changes k2 at a "
        "coarse start radius and is invisible at the production step",
        min(coarse) > 1.0e-4 and max(fine) < 1.0e-8,
        "dr_div=4: |k2_series/k2_bare - 1| = %s (must exceed 1e-4 -- the seed is "
        "real); dr_div=%d: %s (must fall below 1e-8 -- the shipped number does "
        "not depend on the seed)"
        % (", ".join("%.2e" % c for c in coarse), DEFAULT_DR_DIV,
           ", ".join("%.2e" % f for f in fine)))

    # ---- arm 9: CONTROL -- the step-convergence gate must be able to trip --
    bad = k2_from_eos(eos_pp, 1.954e-3, dr_div=64)
    good = k2_from_eos(eos_pp, 1.954e-3, dr_div=2000)
    ok = (bad["integration"]["step_converged"] is False
          and good["integration"]["step_converged"] is True)
    ok_all &= _report(
        "CONTROL (must be detected): the k2 step-convergence gate trips on a "
        "deliberately coarse step", ok,
        "dr_div=64 -> spread %.2e, converged=%s; dr_div=2000 -> spread %.2e, "
        "converged=%s (gate %.0e). The piecewise polytrope is the hard case: its "
        "cs2 is discontinuous at every segment boundary."
        % (bad["integration"]["k2_step_spread_rel"],
           bad["integration"]["step_converged"],
           good["integration"]["k2_step_spread_rel"],
           good["integration"]["step_converged"], TOL_K2_STEP_REL))

    print("selftest: %s" % ("ALL PASS" if ok_all else "FAILURES PRESENT"))
    return 0 if ok_all else 1


# ==========================================================================
# CLI
# ==========================================================================

def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--star", default=None,
                    help="stars/<name>.xstar (its .json sidecar supplies the EOS "
                         "and rho_c; its .profile.csv supplies the cross-check)")
    ap.add_argument("--eos-config", default=None,
                    help="configs/*.cfg EOS token file (use with --rhoc)")
    ap.add_argument("--rhoc", type=float, default=None,
                    help="central REST-MASS density in code units (with --eos-config)")
    ap.add_argument("--dr-div", type=int, default=DEFAULT_DR_DIV,
                    help="RK4 steps per Newtonian length scale a = "
                         "sqrt((dP/drho)_c/(4 pi rho_c)); QUOTE IT (default %d)"
                         % DEFAULT_DR_DIV)
    ap.add_argument("--rho-floor-frac", type=float, default=DEFAULT_RHO_FLOOR_FRAC,
                    help="surface floor rho/rho_c for an EOS with no self-bound "
                         "surface (default %.0e, the C++ tov_build default)"
                         % DEFAULT_RHO_FLOOR_FRAC)
    ap.add_argument("--no-jump-correction", action="store_true",
                    help="DIAGNOSTIC: do not apply the surface energy-density "
                         "jump to y(R). Wrong for self-bound stars; provided so "
                         "the size of the error can be reproduced.")
    ap.add_argument("--allow-no-profile", action="store_true",
                    help="proceed even when the shipped .profile.csv is absent "
                         "(the cross-validation arm is then NOT_EVALUABLE)")
    ap.add_argument("--report", default=None, help="write the JSON receipt here")
    ap.add_argument("--selftest", action="store_true",
                    help="run the synthetic-truth and control arms; exit 0 only "
                         "if every arm passes")
    args = ap.parse_args()

    if args.selftest:
        sys.exit(selftest())

    try:
        if args.star:
            out = k2_from_star(args.star, dr_div=args.dr_div,
                               rho_floor_frac=args.rho_floor_frac,
                               apply_jump=not args.no_jump_correction,
                               allow_no_profile=args.allow_no_profile)
        elif args.eos_config:
            if args.rhoc is None:
                raise Refusal("--eos-config needs --rhoc (there is no default "
                              "central density to guess)")
            eos = eos_from_config(args.eos_config)
            out = k2_from_eos(eos, args.rhoc, dr_div=args.dr_div,
                              rho_floor_frac=args.rho_floor_frac,
                              apply_jump=not args.no_jump_correction)
            out["eos_config"] = args.eos_config
            out["profile_crosscheck"] = {
                "status": "NOT_EVALUABLE",
                "reason": "--eos-config mode has no shipped profile to compare "
                          "against; the cross-validation arm did not run"}
        else:
            ap.error("one of --star, --eos-config or --selftest is required")
        print_result(out)
    except Refusal as exc:
        print("NOT_EVALUABLE / REFUSED: %s" % exc)
        if args.report:
            with open(args.report, "w") as fh:
                json.dump({"refused": str(exc), "star": args.star,
                           "eos_config": args.eos_config}, fh, indent=2)
            print("wrote %s (refusal receipt)" % args.report)
        sys.exit(2)
    except Failure as exc:
        print("FAIL: %s" % exc)
        if args.report:
            with open(args.report, "w") as fh:
                json.dump({"failed": str(exc), "star": args.star}, fh, indent=2)
            print("wrote %s (failure receipt)" % args.report)
        sys.exit(1)

    rc = 0
    it = out["integration"]
    if it.get("step_converged") is False:
        print("FAIL: k2 is not step-converged (spread %.2e > %.0e)"
              % (it["k2_step_spread_rel"], TOL_K2_STEP_REL))
        rc = 1
    pc = out.get("profile_crosscheck", {})
    if pc.get("status") == "FAIL":
        print("FAIL: profile cross-validation exceeded its pre-registered "
              "tolerance -- one of the two TOV integrations is wrong")
        rc = 1
    ec = out.get("eos_crosscheck", {})
    if ec.get("pass") is False:
        print("FAIL: EOS reconstruction disagrees with the sidecar")
        rc = 1

    if args.report:
        rep = dict(out)
        rep["exit_code"] = rc
        rep["units"] = {"L0_km": L0_KM, "rho_code_to_MeV_fm3": RHO_CODE_TO_MEVFM3,
                        "note": "G = c = Msun = 1 geometrised code units"}
        rep["provenance"] = {
            "tool": "tools/tidal_love_tov.py",
            "independent_of": "src/xcfc_tov.cpp (this file re-integrates TOV in "
                              "the state (m, P, y); the C++ integrates "
                              "(m, rho, Phi, ln rbar, m0))",
            "references": [
                "Hinderer 2008 ApJ 677 1216 (+ erratum): the H equation and k2(y, C)",
                "Damour & Nagar 2009 PRD 80 084035: y matching across a surface "
                "energy-density discontinuity",
                "Postnikov, Prakash & Lattimer 2010 PRD 82 024016: y-form of the "
                "equation and the self-bound (strange star) correction",
                "Read, Lackey, Owen & Friedman 2009 PRD 79 124032: piecewise "
                "polytrope parameterisation",
            ]}
        with open(args.report, "w") as fh:
            json.dump(rep, fh, indent=2, default=float)
        print("\nwrote %s" % args.report)
    sys.exit(rc)


if __name__ == "__main__":
    main()
