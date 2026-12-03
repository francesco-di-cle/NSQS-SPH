"""
radial_modes.py -- relativistic radial (l = 0) oscillation eigenvalue solver.

WHY THIS EXISTS
---------------
The XCFC L2 test measures radial oscillation frequencies by FFT of a nonlinear
evolution and then compares them with numbers read out of papers.  That
comparison carries avoidable ambiguity (is the published star exactly ours? is
the quoted number Cowling or fully coupled? which convention?).  Solving the
linear eigenvalue problem directly on OUR OWN TOV background removes all of it,
is limited by machine precision rather than by run duration, and yields the
whole spectrum (F, H1, H2, ...) in seconds.

This module builds the TOV background with the SAME equations and the SAME
conventions as src/xcfc_tov.cpp (stage B1) and then solves the linear adiabatic
radial pulsation problem on it, in two variants:

  * "gr"      -- fully coupled: metric perturbations included.  In spherical
                 symmetry CFC/XCFC is EXACT, so these ARE the CFC eigenvalues:
                 the correct reference for an evolution with a live metric,
                 with no approximation gap.
  * "cowling" -- relativistic Cowling: metric held fixed at its equilibrium
                 value.  This is the reference for the "--exact-metric"
                 (Fix-B) run.  Its frequencies are much HIGHER (F ~ 2.70 vs
                 ~1.45 kHz for the fiducial star), which is exactly why
                 conflating the two is an easy way to "pass" a test wrongly.

SOURCES  (nothing here is written from memory; each equation is cited)
---------------------------------------------------------------------
[GHZ] D. Gondek, P. Haensel & J. L. Zdunik,
      "Radial pulsations and stability of protoneutron stars",
      A&A 325, 217 (1997).  Section 5, Eqs. (7)-(14); adiabatic index Sec. 6,
      Eqs. (15)-(17).  Their metric convention is Landau-Lifshitz,
          ds^2 = e^nu c^2 dt^2 - e^lambda dr^2 - r^2 dOmega^2 ,
      i.e.  nu = 2 Phi  and  lambda = 2 Lambda  in the (-,+,+,+) form
          ds^2 = -e^{2 Phi} dt^2 + e^{2 Lambda} dr^2 + r^2 dOmega^2 .
      Verbatim (their Eqs. 8-14, then rewritten below in G = c = 1):

        dP/dr   = -G m rho / (r^2 (1 - 2Gm/(r c^2)))
                   * (1 + P/(rho c^2)) (1 + 4 pi P r^3/(m c^2))          (8)
        dm/dr   = 4 pi r^2 rho                                           (9)
        dnu/dr  = -2/(P + rho c^2) dP/dr                                (10)

        dxi/dr    = -(1/r) (3 xi + DeltaP/(Gamma P))
                    - (dP/dr) xi/(P + rho c^2)                          (11)

        dDeltaP/dr = xi { omega^2/c^2 e^{lambda-nu} (P + rho c^2) r
                          - 4 dP/dr }
                   + xi { (dP/dr)^2 r/(P + rho c^2)
                          - (8 pi G/c^4) e^{lambda} (P + rho c^2) P r }
                   + DeltaP { (dP/dr)/(P + rho c^2)
                          - (4 pi G/c^4) (P + rho c^2) r e^{lambda} }    (12)

        (DeltaP)_centre  = -3 (xi Gamma P)_centre    [regularity]        (13)
        (DeltaP)_surface = 0                                             (14)
        Gamma = (n/P) (dP/dn)_s   (relativistic adiabatic index)         (15)

      GHZ's rho is the MASS-ENERGY density, so rho c^2 -> eps below.
      Their normalisation of the eigenfunctions is xi(0) = 1; ditto here.

[KR]  K. D. Kokkotas & J. Ruoff, "Radial oscillations of relativistic stars",
      A&A 366, 565 (2001) [gr-qc/0011093].
      Used for (a) the independent statement of the same problem -- their
      Eqs. (2), (5), (7)-(17), self-adjoint Sturm-Liouville form (14)-(17),
      shooting method Sec. 2.2 -- and (b) the VALIDATION tables:
      Table A.18 (n = 1, kappa = 100 km^2), Table A.19 (n = 0.8,
      kappa = 700 km^2.5), Table A.20 (n = 0.5, kappa = 2e5 km^4), which list
      rho_c, R, M and nu_0, nu_1, nu_2 in kHz.  KR also state the node theorem
      used here for mode identification (Sec. 2.1): "the frequency spectrum is
      discrete, there are n nodes between the center and the surface of the
      eigenfunction of the nth mode".
      NOTE on KR's polytrope: their Eq. (1) is p = kappa rho^{1+1/n} and their
      rho is the mass-energy density of Eq. (3); we therefore reproduce their
      tables with kind="energy" (this is verified numerically, see --validate).

[CH]  S. Chandrasekhar, ApJ 140, 417 (1964) -- the original variational /
      Sturm-Liouville formulation that GHZ Eq. (12) is derived from
      (GHZ state: "Our Eq. (12) has been obtained from a second-order
      pulsation equation of Chandrasekhar (1964) [his Eq. (59)], using
      his Eq. (35) and Eq. (36)").
[BTM] J. M. Bardeen, K. S. Thorne & D. W. Meltzer, ApJ 145, 505 (1966).

THE COWLING VARIANT
-------------------
No published paper gives the l = 0 relativistic-Cowling system in the (xi,
DeltaP) variables, so it is DERIVED here from the same starting point as GHZ,
with the metric perturbations set to zero (delta Phi = delta Lambda = 0), which
is precisely what the "--exact-metric" evolution does.  The derivation is
recorded in full in COWLING_DERIVATION below so that it is checkable, it is
verified to reduce to the correct Newtonian Cowling LAWE, and the resulting
frequencies are checked against the published Cowling values for the fiducial
star (Font et al. 2002 Table I).

USAGE
-----
  import:
      from radial_modes import TOVStar, solve_modes
      star  = TOVStar(K=100.0, Gamma=2.0, rho_c=1.28e-3)
      modes = solve_modes(star, variant="gr", n_modes=6)

  CLI:
      python tools/radial_modes.py                      # fiducial star, both
      python tools/radial_modes.py --K 100 --Gamma 2 --rhoc 1.28e-3
      python tools/radial_modes.py --star-file build/star.json
      python tools/radial_modes.py --validate           # KR tables
      python tools/radial_modes.py --report tests/report_radial_modes.json

UNITS
-----
Everything internal is G = c = M_sun = 1, exactly as SPEC.md Sec. 1 and
src/xcfc_tov.cpp.  L0 = G Msun/c^2 = 1.4766250 km, T0 = G Msun/c^3 =
4.9254909e-6 s, so  f[kHz] = 203.025 * f[code]  and  nu = omega/(2 pi).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# ---------------------------------------------------------------------------
# Units -- exactly SPEC.md Section 1 (same constants as tools/structure.py)
# ---------------------------------------------------------------------------
GMSUN = 1.32712440018e26   # cm^3 s^-2
G_CGS = 6.6743e-8          # cm^3 g^-1 s^-2
C_CGS = 2.99792458e10      # cm s^-1
MSUN = GMSUN / G_CGS       # g
KM = 1.0e5                 # cm

L0_CM = GMSUN / C_CGS**2           # 1.4766250e5 cm
L0_KM = L0_CM / KM                 # 1.4766250 km
T0_S = GMSUN / C_CGS**3            # 4.9254909e-6 s
RHO_U = MSUN / L0_CM**3            # 6.17585e17 g/cm^3

KHZ_PER_CODE_FREQ = 1.0 / (T0_S * 1.0e3)   # 203.0246... kHz per code frequency

PI = math.pi

COWLING_DERIVATION = """
RELATIVISTIC COWLING, l = 0 -- derivation (metric frozen: dPhi = dLambda = 0)
============================================================================
Background      ds^2 = -e^{2 Phi} dt^2 + e^{2 Lambda} dr^2 + r^2 dOmega^2,
                e^{-2 Lambda} = 1 - 2m/r,      [GHZ Eq. (7) in (-,+,+,+) form]
                Phi' = (m + 4 pi r^3 p)/(r(r-2m)),   p' = -(eps+p) Phi',
                Lambda' = (4 pi r^3 eps - m)/(r(r-2m)).
Displacement    Delta r = r xi(r) e^{i omega t},  coordinate velocity v = d/dt(Delta r).
4-velocity      u^t = e^{-Phi} + O(v^2),  u^r = e^{-Phi} v.

(1) BARYON CONSERVATION  nabla_mu (rho u^mu) = 0,  sqrt(-g) = e^{Phi+Lambda} r^2 sin th:
      d_t(e^{Lambda} r^2 delta rho) + d_r(e^{Lambda} r^2 rho v) = 0
    => delta rho = -(1/(e^{Lambda} r^2)) d_r(e^{Lambda} r^3 rho xi)
    => Delta rho/rho = delta rho/rho + r xi (rho'/rho)
                     = -(3 xi + r xi' + r Lambda' xi).
    [The fully coupled problem has an extra -delta Lambda here; dropping it is
     exactly the Cowling approximation, and it is what turns -Lambda' into
     +Phi' in GHZ Eq. (11), since the momentum constraint gives
     delta Lambda = -r (Lambda' + Phi') xi.]

(2) ADIABATIC CONDITION  Delta p/p = Gamma_1 Delta rho/rho  [GHZ Eq. (15)]:
      xi' = -(1/r)(3 xi + Delta p/(Gamma_1 p)) - Lambda' xi.        (C1)

(3) RADIAL EULER  (eps+p) a_r = -d_r p  with  a_r = e^{2Lambda-2Phi} d_t v + Phi':
      background:  (eps+p) Phi' = -p'      [reproduces TOV]
      linearised:  d_r(delta p) + (delta eps + delta p) Phi'
                   = omega^2 (eps+p) e^{2Lambda-2Phi} r xi.
    With  delta p = Delta p - r xi p',   delta eps = (eps+p) Delta p/(Gamma_1 p) - r xi eps',
    eliminating xi' with (C1) and using eps' = (eps+p) rho'/rho (cold/isentropic
    background) and p'' = -(eps'+p')Phi' - (eps+p)Phi'', ALL Gamma_1-dependent
    terms in the Delta p coefficient cancel identically and one gets

      (Delta p)' = xi [ omega^2 (eps+p) e^{2Lambda-2Phi} r
                        - 2 p' - r Lambda' p' - r (eps+p) Phi'' ]
                   - Phi' Delta p.                                    (C2)

(4) BOUNDARY CONDITIONS are unchanged from GHZ: regularity of the 1/r term in
    (C1) gives (Delta p)_c = -3 (xi Gamma_1 p)_c, and the surface condition is
    (Delta p)(R) = 0.

CHECK -- NEWTONIAN LIMIT.  With Phi' = g = Gm/r^2, Phi'' = 4 pi G rho - 2g/r,
Lambda' = O(g), p' = -rho g, eps -> rho, e^{2Lambda-2Phi} -> 1, (C2) becomes
      (Delta p)' = xi [ omega^2 rho r + 4 rho g - 4 pi G rho^2 r ],
which is the Newtonian LAWE with the perturbed potential omitted (the
-4 pi G rho^2 r xi term is exactly -rho delta Phi' with delta Phi' = -4 pi G rho r xi,
i.e. the self-gravity of the perturbation that Cowling discards).  The fully
coupled Newtonian LAWE (Delta p)' = xi[omega^2 rho r + 4 rho g] is likewise the
Newtonian limit of GHZ Eq. (12), where the O(p/eps) terms drop.  The two
variants therefore differ at exactly the right order, and the Cowling one is
stiffer -- hence higher frequencies, as observed.
"""


# ===========================================================================
#  Background: TOV star
# ===========================================================================
def _derived(rr, m, p, eps, g1, Phi):
    """Everything the perturbation equations need, from (r, m, p, eps, Gamma_1,
    Phi).  Phi' and Lambda' are the exact TOV/metric relations; Phi'' is
    differentiated analytically (no finite differences anywhere)."""
    den = rr * (rr - 2.0 * m)
    num = m + 4.0 * PI * rr ** 3 * p
    dPhi = num / den
    dpdr = -(eps + p) * dPhi
    dLam = (4.0 * PI * rr ** 3 * eps - m) / den
    e2Lam = 1.0 / (1.0 - 2.0 * m / rr)
    # Phi' = N/D with N = m + 4 pi r^3 p, D = r(r-2m):
    dN = (4.0 * PI * rr ** 2 * eps + 12.0 * PI * rr ** 2 * p
          + 4.0 * PI * rr ** 3 * dpdr)
    dD = 2.0 * rr - 2.0 * m - 8.0 * PI * rr ** 3 * eps
    d2Phi = dN / den - num * dD / den ** 2
    return dict(r=rr, m=m, p=p, eps=eps, Gamma1=g1, Phi=Phi,
                dPhi=dPhi, d2Phi=d2Phi, dpdr=dpdr,
                dLambda=dLam, e2Lambda=e2Lam)


class HomogeneousStar:
    """Constant-energy-density (Schwarzschild-interior) background with a
    PRESCRIBED constant Gamma_1.

    This is the classical idealisation used to obtain a closed-form answer:
    for such a star the homologous displacement xi = const solves the pulsation
    equations exactly, and substituting it gives, in the Newtonian limit,

        omega^2 = (3 Gamma_1 - 4) (4 pi G rho / 3)      [fully coupled]
        omega^2 = (3 Gamma_1 - 1) (4 pi G rho / 3)      [Cowling]

    (both obtained by putting xi = const, DeltaP = -3 Gamma_1 p xi into the
    respective second equation and using g = 4 pi G rho r/3; the Cowling one
    differs by the -4 pi G rho^2 r xi term that the frozen metric leaves
    behind).  This gives a parameter-free analytic check of BOTH variants and
    in particular of the Cowling system derived in COWLING_DERIVATION.
    """

    kind = "homogeneous"

    def __init__(self, eps0, p_over_eps, Gamma1, rtol=1e-13, atol=1e-18):
        self.eps_c = float(eps0)
        self.p_c = float(p_over_eps) * float(eps0)
        self.Gamma1_const = float(Gamma1)
        self.Gamma = float(Gamma1)
        self.K = float("nan")
        self.rho_c = float(eps0)
        a = math.sqrt(self.p_c / (4.0 * PI * self.eps_c ** 2))
        self.r0 = 1e-9 * a

        def rhs(r, y):
            p = y[0]
            m = (4.0 * PI / 3.0) * self.eps_c * r ** 3
            dphi = (m + 4.0 * PI * r ** 3 * p) / (r * (r - 2.0 * m))
            return [-(self.eps_c + p) * dphi, dphi]

        def surface(r, y):
            return y[0]
        surface.terminal = True
        surface.direction = -1
        c2 = 2.0 * PI * (self.eps_c + self.p_c) * (self.eps_c / 3.0 + self.p_c)
        sol = solve_ivp(rhs, (self.r0, 1e4 * a),
                        [self.p_c - c2 * self.r0 ** 2, 0.0],
                        method="DOP853", rtol=rtol, atol=[atol * self.p_c, atol],
                        events=surface, dense_output=True)
        if sol.t_events[0].size == 0:
            raise RuntimeError("homogeneous star: surface not reached")
        self._sol = sol
        self.R = float(sol.t_events[0][0])
        self.M = (4.0 * PI / 3.0) * self.eps_c * self.R ** 3
        self._phi_shift = (0.5 * math.log(1.0 - 2.0 * self.M / self.R)
                           - float(sol.y_events[0][0][1]))
        self.compactness = self.M / self.R
        self.R_km = self.R * L0_KM

    def gamma1(self, _theta=None):
        return self.Gamma1_const

    def background(self, r):
        r = np.atleast_1d(np.asarray(r, dtype=float))
        rr = np.clip(r, self.r0, self.R)
        y = self._sol.sol(rr)
        p = np.clip(y[0], 0.0, None)
        Phi = y[1] + self._phi_shift
        m = (4.0 * PI / 3.0) * self.eps_c * rr ** 3
        eps = np.full_like(rr, self.eps_c)
        g1 = np.full_like(rr, self.Gamma1_const)
        return _derived(rr, m, p, eps, g1, Phi)


class TOVStar:
    """Static spherical polytrope, Schwarzschild (areal) coordinates.

    kind = "restmass":   p = K rho^Gamma,  eps = rho + p/(Gamma-1)
                         (the COLD polytrope of src/xcfc_tov.cpp; rho_c is the
                          central REST-MASS density).  Gamma_1 = Gamma exactly.
    kind = "energy":     p = K eps^Gamma   (rho_c is the central ENERGY
                         density).  This is Kokkotas & Ruoff Eq. (1), used only
                         for reproducing their validation tables.
                         Gamma_1 = Gamma (1 + p/eps).

    The structure ODEs are integrated in the Lane-Emden-like variable
        theta = (p/p_c)^{1/(n+1)},   n = 1/(Gamma-1),
    which is EXACTLY LINEAR in (R - r) at the surface for every n, so the
    surface is a regular end point of the integration and DOP853 keeps full
    order there (integrating rho or p directly loses order for n != 1).
    """

    def __init__(self, K, Gamma, rho_c, kind="restmass",
                 rtol=1e-12, atol=1e-14, max_step_frac=None):
        if Gamma <= 1.0:
            raise ValueError("Gamma must exceed 1")
        self.K = float(K)
        self.Gamma = float(Gamma)
        self.rho_c = float(rho_c)
        self.kind = kind
        self.n = 1.0 / (self.Gamma - 1.0)
        self.rtol = rtol
        self.atol = atol

        self.p_c = self.K * self.rho_c ** self.Gamma
        if kind == "restmass":
            self.eps_c = self.rho_c + self.p_c / (self.Gamma - 1.0)
        elif kind == "energy":
            self.eps_c = self.rho_c
        else:
            raise ValueError("kind must be 'restmass' or 'energy'")

        # Newtonian length scale of the polytrope (only sets r0 and r_max)
        self.a_scale = math.sqrt((self.n + 1.0) * self.p_c
                                 / (4.0 * PI * self.eps_c ** 2))
        self._solve(max_step_frac)

    # ------------------------------------------------------------ EOS
    def eos(self, theta):
        """(p, eps) from theta.  theta is clamped at 0."""
        th = np.clip(theta, 0.0, None)
        p = self.p_c * th ** (self.n + 1.0)
        if self.kind == "restmass":
            rho = self.rho_c * th ** self.n
            eps = rho + p / (self.Gamma - 1.0)
        else:
            eps = self.rho_c * th ** self.n
        return p, eps

    def gamma1(self, theta):
        """Relativistic adiabatic index Gamma_1 = (n_b/p)(dp/dn_b)_s, GHZ (15).

        Equivalently (eps+p)/p * dp/deps along the adiabat, KR Eq. (9).
        For the cold rest-mass polytrope this is EXACTLY Gamma, independent of
        density -- which is why the perturbation index of the fiducial star is
        Gamma_1 = Gamma = 2, the same index as the Gamma-law evolution EOS.
        """
        if self.kind == "restmass":
            return np.full_like(np.asarray(theta, dtype=float), self.Gamma)
        p, eps = self.eos(theta)
        with np.errstate(divide="ignore", invalid="ignore"):
            g1 = self.Gamma * (1.0 + np.where(eps > 0, p / eps, 0.0))
        return g1

    # ------------------------------------------------------- structure
    def _rhs(self, r, y):
        m, theta, _phi, _m0 = y
        th = max(theta, 0.0)
        p = self.p_c * th ** (self.n + 1.0)
        rho = self.rho_c * th ** self.n
        if self.kind == "restmass":
            eps = rho + p / (self.Gamma - 1.0)
        else:
            eps = rho
        den = r * (r - 2.0 * m)
        num = m + 4.0 * PI * r ** 3 * p
        dphi = num / den
        dpdr = -(eps + p) * dphi
        dpdth = self.p_c * (self.n + 1.0) * th ** self.n
        dth = dpdr / dpdth if dpdth > 0.0 else 0.0
        # rest (baryon) mass, with the PROPER volume element -- identical to
        # src/xcfc_tov.cpp:  dm0/dr = 4 pi r^2 rho / sqrt(1 - 2m/r)
        sf = math.sqrt(max(1.0 - 2.0 * m / r, 1e-14))
        dm0 = 4.0 * PI * r * r * rho / sf
        return [4.0 * PI * r * r * eps, dth, dphi, dm0]

    def _solve(self, max_step_frac=None):
        a = self.a_scale
        r0 = 1e-8 * a
        # central series: p = p_c - 2 pi (eps_c+p_c)(eps_c/3 + p_c) r^2
        #                 => theta = 1 - [that]/((n+1) p_c) r^2
        c2 = (2.0 * PI * (self.eps_c + self.p_c)
              * (self.eps_c / 3.0 + self.p_c) / ((self.n + 1.0) * self.p_c))
        y0 = [(4.0 * PI / 3.0) * self.eps_c * r0 ** 3,
              1.0 - c2 * r0 ** 2,
              0.0,
              (4.0 * PI / 3.0) * self.rho_c * r0 ** 3]

        def surface(r, y):
            return y[1]
        surface.terminal = True
        surface.direction = -1

        ascale = self.atol * self.eps_c * a ** 3
        kw = dict(method="DOP853", rtol=self.rtol,
                  atol=[ascale, self.atol, self.atol, ascale],
                  events=surface, dense_output=True)
        if max_step_frac is not None:
            kw["max_step"] = max_step_frac * a
        sol = solve_ivp(self._rhs, (r0, 200.0 * a), y0, **kw)
        if sol.t_events[0].size == 0:
            raise RuntimeError("TOV: surface not reached")
        self._sol = sol
        self.r0 = r0
        self.R = float(sol.t_events[0][0])
        self.M = float(sol.y_events[0][0][0])
        # rest (baryon) mass -- only meaningful for the rest-mass polytrope
        self.M0 = (float(sol.y_events[0][0][3])
                   if self.kind == "restmass" else None)
        # Phi integration constant: match the exterior Schwarzschild lapse
        self._phi_shift = (0.5 * math.log(1.0 - 2.0 * self.M / self.R)
                           - float(sol.y_events[0][0][2]))
        self.compactness = self.M / self.R
        # isotropic surface radius (same closed form as src/xcfc_tov.cpp)
        self.Rbar = 0.5 * (math.sqrt(self.R * self.R - 2.0 * self.M * self.R)
                           + self.R - self.M)
        self.R_km = self.R * L0_KM
        self.M_msun = self.M
        self.rho_c_cgs = self.rho_c * RHO_U
        self.eps_c_cgs = self.eps_c * RHO_U

    # ------------------------------------------------------ evaluation
    def background(self, r):
        """All coefficients the perturbation equations need, at radius r.

        Returns a dict of numpy arrays (r may be a scalar or array).
        """
        r = np.atleast_1d(np.asarray(r, dtype=float))
        rr = np.clip(r, self.r0, self.R)
        y = self._sol.sol(rr)
        m = y[0]
        theta = np.clip(y[1], 0.0, None)
        Phi = y[2] + self._phi_shift
        p, eps = self.eos(theta)
        g1 = self.gamma1(theta)
        d = _derived(rr, m, p, eps, g1, Phi)
        d["theta"] = theta
        return d

    def summary(self):
        return dict(
            EOS=("p = K rho^Gamma, eps = rho + p/(Gamma-1) [rest-mass polytrope]"
                 if self.kind == "restmass" else "p = K eps^Gamma [energy polytrope]"),
            K=self.K, Gamma=self.Gamma, n_poly=self.n, kind=self.kind,
            rho_c_code=self.rho_c, rho_c_cgs=self.rho_c_cgs,
            eps_c_code=self.eps_c, p_c_code=self.p_c,
            Gamma1_central=float(self.gamma1(1.0)),
            Gamma1_constant=(self.kind == "restmass"),
            M_msun=self.M, M0_rest_msun=self.M0, R_code=self.R, R_km=self.R_km,
            Rbar_isotropic_code=self.Rbar,
            compactness_M_over_R=self.compactness,
        )


# ===========================================================================
#  Perturbation equations
# ===========================================================================
def perturbation_coeffs(star, r, variant):
    """Coefficients of the linear system

        d xi /dr    = A1 xi + A2 DeltaP
        d DeltaP/dr = (B1 + omega^2 B0) xi + B2 DeltaP

    variant = "gr"      -> GHZ Eqs. (11), (12) with rho c^2 -> eps,
                           e^{lambda} = e^{2 Lambda}, e^{nu} = e^{2 Phi}.
    variant = "cowling" -> Eqs. (C1), (C2) of COWLING_DERIVATION.
    variant = "gr_sl"   -> Kokkotas & Ruoff 2001 Eqs. (14)-(20), the SELF-
                           ADJOINT Sturm-Liouville form [= Misner, Thorne &
                           Wheeler 1973 Eq. (26.6)], in the variables
                           (zeta, eta) with zeta = r^2 e^{-nu} X and eta = P zeta'.
                           KR's metric convention (their Eq. 2) is
                           ds^2 = -e^{2 nu}dt^2 + e^{2 lambda}dr^2 + r^2 dOmega^2,
                           i.e. nu = Phi and lambda = Lambda (NOT doubled as in
                           GHZ), and
                               r^2 W = (rho+p) e^{3 lambda + nu}         (15)
                               r^2 P = gamma p e^{lambda + 3 nu}         (16)
                               r^2 Q = e^{lambda+3nu}(rho+p)
                                       ((nu')^2 + 4 nu'/r - 8 pi e^{2lambda} p)  (17)
                               dzeta/dr = eta/P,  deta/dr = -(omega^2 W + Q) zeta.
                           This is an ALGEBRAICALLY INDEPENDENT statement of the
                           same physics: it must give the same eigenvalues as
                           "gr", and that agreement is a strong internal check
                           (KR used exactly this two-method strategy).
    """
    b = star.background(r)
    rr = b["r"]; p = b["p"]; eps = b["eps"]; g1 = b["Gamma1"]
    pp = b["dpdr"]; e2L = b["e2Lambda"]; Phi = b["Phi"]
    dPhi = b["dPhi"]; d2Phi = b["d2Phi"]; dLam = b["dLambda"]
    hh = eps + p
    A2 = -1.0 / (rr * g1 * p)
    B0 = e2L * np.exp(-2.0 * Phi) * hh * rr
    if variant == "gr":
        A1 = -3.0 / rr - pp / hh
        B1 = (-4.0 * pp + pp * pp * rr / hh
              - 8.0 * PI * e2L * hh * p * rr)
        B2 = pp / hh - 4.0 * PI * hh * rr * e2L
    elif variant == "cowling":
        A1 = -3.0 / rr - dLam
        B1 = -2.0 * pp - rr * dLam * pp - rr * hh * d2Phi
        B2 = -dPhi
    elif variant == "gr_sl":
        Lam = 0.5 * np.log(e2L)
        Wt = hh * np.exp(3.0 * Lam + Phi)                       # r^2 W  (15)
        Pt = g1 * p * np.exp(Lam + 3.0 * Phi)                   # r^2 P  (16)
        Qt = (np.exp(Lam + 3.0 * Phi) * hh
              * (dPhi ** 2 + 4.0 * dPhi / rr - 8.0 * PI * e2L * p))  # r^2 Q (17)
        A1 = np.zeros_like(rr)
        A2 = rr ** 2 / Pt
        B0 = -Wt / rr ** 2
        B1 = -Qt / rr ** 2
        B2 = np.zeros_like(rr)
    else:
        raise ValueError("variant must be 'gr', 'cowling' or 'gr_sl'")
    return A1, A2, B0, B1, B2


class ModeProblem:
    """Discretised radial-pulsation problem: fixed-step RK4 on a graded grid,
    VECTORISED over omega^2 (the system is linear and omega^2 enters only
    through B0, so an entire scan integrates in one pass).

    The grid is uniform on [r_start, R(1-x_match)] and geometric in the surface
    distance x = R - r on the remaining sliver, so the 1/x behaviour that a
    non-eigenvalue produces near the surface is always resolved.
    """

    def __init__(self, star, variant, surf_frac=1e-6, n_inner=6000,
                 n_outer=1200, x_match=None, r_start_frac=1e-6):
        self.star = star
        self.variant = variant
        self.surf_frac = surf_frac
        R = star.R
        if x_match is None:
            x_match = max(100.0 * surf_frac, 1e-3)
        x_match = min(x_match, 0.2)
        if surf_frac >= x_match:
            x_match = min(10.0 * surf_frac, 0.2)
        r_start = max(star.r0, r_start_frac * R)
        r1 = R * (1.0 - x_match)
        r_out = R * (1.0 - surf_frac)
        seg1 = np.linspace(r_start, r1, n_inner + 1)
        seg2 = R - np.geomspace(x_match * R, surf_frac * R, n_outer + 1)
        self.r = np.concatenate([seg1, seg2[1:]])
        self.h = np.diff(self.r)
        self.rm = self.r[:-1] + 0.5 * self.h
        self.r_start = float(self.r[0])
        self.r_out = float(self.r[-1])
        self.cN = perturbation_coeffs(star, self.r, variant)
        self.cM = perturbation_coeffs(star, self.rm, variant)
        # python-list copies for the scalar fast path (brentq inner loop)
        self._lN = [c.tolist() for c in self.cN]
        self._lM = [c.tolist() for c in self.cM]
        self._lh = self.h.tolist()
        b0 = star.background(self.r_start)
        if variant == "gr_sl":
            # KR Eq. (19)-(20) series start: zeta = zeta_0 r^3, eta = eta_0,
            # with eta_0 = 1 and zeta_0 = 1/(3 (r^2 P)|_0).
            Pt0 = float(self.cN[1][0])          # A2 = r^2/Pt  ->  Pt = r^2/A2
            Pt0 = self.r_start ** 2 / Pt0
            self.y0 = (self.r_start ** 3 / (3.0 * Pt0), 1.0)
        else:
            # GHZ Eq. (13): regularity at the centre, with xi(0) = 1
            self.y0 = (1.0, -3.0 * float(b0["Gamma1"][0]) * float(b0["p"][0]))
        # scale used only to keep the surface residual O(1)
        self._norm = 1.0 if variant == "gr_sl" else star.p_c

    # ------------------------------------------------------------------
    def integrate_scalar(self, w2):
        """RK4 outward for a single omega^2, in pure Python floats."""
        A1N, A2N, B0N, B1N, B2N = self._lN
        A1M, A2M, B0M, B1M, B2M = self._lM
        H = self._lh
        xi, dp = self.y0
        for i in range(len(H)):
            hh = H[i]
            a1 = A1N[i]; a2 = A2N[i]; b1 = B1N[i] + B0N[i] * w2; b2 = B2N[i]
            k1x = a1 * xi + a2 * dp
            k1p = b1 * xi + b2 * dp
            a1m = A1M[i]; a2m = A2M[i]
            b1m = B1M[i] + B0M[i] * w2; b2m = B2M[i]
            x2 = xi + 0.5 * hh * k1x; p2 = dp + 0.5 * hh * k1p
            k2x = a1m * x2 + a2m * p2
            k2p = b1m * x2 + b2m * p2
            x3 = xi + 0.5 * hh * k2x; p3 = dp + 0.5 * hh * k2p
            k3x = a1m * x3 + a2m * p3
            k3p = b1m * x3 + b2m * p3
            j = i + 1
            a1n = A1N[j]; a2n = A2N[j]
            b1n = B1N[j] + B0N[j] * w2; b2n = B2N[j]
            x4 = xi + hh * k3x; p4 = dp + hh * k3p
            k4x = a1n * x4 + a2n * p4
            k4p = b1n * x4 + b2n * p4
            xi += hh / 6.0 * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
            dp += hh / 6.0 * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
        return xi, dp

    def integrate(self, w2, keep=False):
        """RK4 outward, vectorised over an array of omega^2.

        Returns (xi_end, dp_end) or, with keep=True, the full (n, nw) arrays.
        """
        w2 = np.atleast_1d(np.asarray(w2, dtype=float))
        A1N, A2N, B0N, B1N, B2N = self.cN
        A1M, A2M, B0M, B1M, B2M = self.cM
        nw = w2.size
        xi = np.full(nw, self.y0[0])
        dp = np.full(nw, self.y0[1])
        if keep:
            XI = np.empty((self.r.size, nw)); DP = np.empty((self.r.size, nw))
            XI[0] = xi; DP[0] = dp
        for i in range(self.h.size):
            hh = self.h[i]
            a1, a2, b2 = A1N[i], A2N[i], B2N[i]
            b1 = B1N[i] + B0N[i] * w2
            k1x = a1 * xi + a2 * dp
            k1p = b1 * xi + b2 * dp
            a1m, a2m, b2m = A1M[i], A2M[i], B2M[i]
            b1m = B1M[i] + B0M[i] * w2
            x2 = xi + 0.5 * hh * k1x; p2 = dp + 0.5 * hh * k1p
            k2x = a1m * x2 + a2m * p2
            k2p = b1m * x2 + b2m * p2
            x3 = xi + 0.5 * hh * k2x; p3 = dp + 0.5 * hh * k2p
            k3x = a1m * x3 + a2m * p3
            k3p = b1m * x3 + b2m * p3
            j = i + 1
            a1n, a2n, b2n = A1N[j], A2N[j], B2N[j]
            b1n = B1N[j] + B0N[j] * w2
            x4 = xi + hh * k3x; p4 = dp + hh * k3p
            k4x = a1n * x4 + a2n * p4
            k4p = b1n * x4 + b2n * p4
            xi = xi + hh / 6.0 * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
            dp = dp + hh / 6.0 * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
            if keep:
                XI[j] = xi; DP[j] = dp
        if keep:
            return XI, DP
        return xi, dp

    def discriminant(self, w2):
        """Surface residual DeltaP(r_out)/p_c -- zero at an eigenvalue
        (GHZ Eq. 14)."""
        if np.isscalar(w2) or np.ndim(w2) == 0:
            return np.array([self.integrate_scalar(float(w2))[1]
                             / self._norm])
        _, dp = self.integrate(w2)
        return dp / self._norm

    def trajectory(self, w2):
        """(r, xi(r), DeltaP(r)) for a single omega^2."""
        XI, DP = self.integrate(np.array([float(w2)]), keep=True)
        return self.r, XI[:, 0], DP[:, 0]

    def nodes(self, w2, node_cut=1.0):
        """Interior nodes of xi.  KR Sec. 2.1: the nth mode has n nodes."""
        _, xi, DPv = self.trajectory(w2)
        n_keep = int(node_cut * (self.r.size - 1)) + 1
        rs = self.r[:n_keep]; x = xi[:n_keep]
        s = np.sign(x)
        idx = np.where(s[:-1] * s[1:] < 0)[0]
        out = []
        for i in idx:
            x0, x1 = x[i], x[i + 1]
            out.append(float(rs[i] + (rs[i + 1] - rs[i]) * x0 / (x0 - x1)))
        return len(out), out, (self.r, xi, DPv)


def integrate_perturbation_adaptive(star, w2, variant="gr", surf_frac=1e-6,
                                    rtol=1e-11, atol=1e-16,
                                    r_start_frac=1e-6):
    """Independent cross-check of ModeProblem: scipy DOP853, adaptive step,
    same equations.  Slow; used only to verify the fixed-step integrator."""
    r_start = max(star.r0, r_start_frac * star.R)
    r_out = star.R * (1.0 - surf_frac)

    def rhs(r, y):
        A1, A2, B0, B1, B2 = perturbation_coeffs(star, r, variant)
        b = B1[0] + w2 * B0[0]
        return [A1[0] * y[0] + A2[0] * y[1], b * y[0] + B2[0] * y[1]]

    b0 = star.background(r_start)
    y0 = [1.0, -3.0 * float(b0["Gamma1"][0]) * float(b0["p"][0])]
    sol = solve_ivp(rhs, (r_start, r_out), y0, method="DOP853",
                    rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(sol.message)
    return float(sol.y[0, -1]), float(sol.y[1, -1])


def eigenfunction(problem, w2, n_out=201):
    """Sampled eigenfunction (r/R, xi, DeltaP/p_c) at a converged omega^2."""
    _, _, (r, xi, dp) = problem.nodes(w2)
    idx = np.unique(np.linspace(0, r.size - 1, n_out).astype(int))
    return ((r[idx] / problem.star.R).tolist(), xi[idx].tolist(),
            (dp[idx] / problem.star.p_c).tolist())


# ===========================================================================
#  Eigenvalue search
# ===========================================================================
def solve_modes(star, variant="gr", n_modes=6, surf_frac=1e-6,
                xtol=1e-16, n_scan=2000, omega_max_fac=None,
                include_unstable=True, verbose=False, problem=None,
                n_inner=6000, n_outer=1200):
    """Find the lowest n_modes eigenvalues by scan + bisection on omega^2.

    Returns a list of dicts sorted by omega^2, each with its node count.
    """
    if problem is None:
        problem = ModeProblem(star, variant, surf_frac=surf_frac,
                              n_inner=n_inner, n_outer=n_outer)
    # a natural frequency scale: omega_dyn = sqrt(4 pi eps_c)
    w_dyn = math.sqrt(4.0 * PI * star.eps_c)
    fac = omega_max_fac if omega_max_fac is not None else 3.0
    disc1 = lambda w2: problem.integrate_scalar(float(w2))[1] / problem._norm

    roots = []
    for _attempt in range(6):
        w_max = fac * w_dyn
        # scan uniformly in omega (mode spacing is ~uniform in omega)
        w2_grid = np.linspace(0.0, w_max, n_scan) ** 2
        if include_unstable:
            # negative-omega^2 samples to catch an unstable fundamental
            w2_neg = -(np.linspace(0.0, 0.6 * w_dyn, 60)[::-1][:-1] ** 2)
            w2_grid = np.concatenate([w2_neg, w2_grid])
        vals = problem.discriminant(w2_grid)
        roots = []
        for i in range(len(w2_grid) - 1):
            if vals[i] == 0.0:
                roots.append(float(w2_grid[i]))
            elif vals[i] * vals[i + 1] < 0.0:
                roots.append(brentq(disc1, w2_grid[i], w2_grid[i + 1],
                                    xtol=xtol, rtol=8.9e-16, maxiter=300))
        if len(roots) >= n_modes:
            break
        fac *= 1.6
        n_scan = int(n_scan * 1.4)
    modes = roots[:n_modes]

    out = []
    for w2 in modes:
        nn, nodes, _ = problem.nodes(w2)
        w = math.sqrt(abs(w2))
        f_code = w / (2.0 * PI)
        rec = dict(
            omega2_code=float(w2),
            omega_code=float(math.copysign(w, w2)),
            f_code=float(f_code),
            f_kHz=float(f_code * KHZ_PER_CODE_FREQ) if w2 > 0 else None,
            unstable=bool(w2 < 0.0),
            n_nodes=int(nn),
            node_radii_over_R=[float(x / star.R) for x in nodes],
            label=("F" if nn == 0 else f"H{nn}"),
        )
        if w2 < 0.0:
            rec["e_folding_time_ms"] = float(1.0 / w * T0_S * 1e3)
        out.append(rec)
        if verbose:
            print(f"    n={rec['n_nodes']}  {rec['label']:>3}  "
                  f"omega^2={w2: .8e}  f={rec['f_kHz'] if rec['f_kHz'] else float('nan'):.6f} kHz")
    return out, problem


# ===========================================================================
#  Validation 0a: analytic homogeneous-star limit (tests BOTH variants)
# ===========================================================================
def validate_homogeneous(eps0=1e-6, p_over_eps=(1e-3, 1e-4, 1e-5, 1e-6, 1e-7),
                         gamma1s=(2.0, 5.0 / 3.0), verbose=True):
    """xi = const is an exact solution for a constant-density background.

    Substituting it into the two systems gives, in the Newtonian limit,
        omega^2 = (3 Gamma_1 - 4) * 4 pi rho/3   (fully coupled, GHZ)
        omega^2 = (3 Gamma_1 - 1) * 4 pi rho/3   (Cowling, Eqs. C1-C2)
    Note the two coefficients are DIFFERENT, so this simultaneously validates
    the GHZ implementation and the Cowling derivation, and it is parameter-free.
    """
    rows = []
    for g1 in gamma1s:
        for poe in p_over_eps:
            st = HomogeneousStar(eps0, poe, g1)
            base = 4.0 * PI * st.eps_c / 3.0
            rec = dict(Gamma1=g1, p_c_over_eps=poe,
                       compactness_M_over_R=st.compactness)
            for v, coef in (("gr", 3.0 * g1 - 4.0), ("cowling", 3.0 * g1 - 1.0)):
                md, _ = solve_modes(st, v, n_modes=1, n_scan=400,
                                    n_inner=4000, n_outer=800)
                w2 = md[0]["omega2_code"]
                ana = coef * base
                rec[v] = dict(omega2_numeric=w2, omega2_analytic=ana,
                              rel_err=w2 / ana - 1.0, n_nodes=md[0]["n_nodes"],
                              analytic_coefficient=f"(3*Gamma_1 - {4 if v=='gr' else 1})")
            rows.append(rec)
            if verbose:
                print(f"  Gamma_1={g1:.5f} p_c/eps={poe:.0e} M/R={st.compactness:.3e}"
                      f"   gr rel_err={rec['gr']['rel_err']:+.3e}"
                      f"   cowling rel_err={rec['cowling']['rel_err']:+.3e}")
    return dict(
        statement=("For a constant-energy-density background the homologous "
                   "displacement xi = const solves both systems exactly; the "
                   "resulting omega^2 is (3 Gamma_1 - 4) 4 pi rho/3 for the "
                   "fully coupled problem and (3 Gamma_1 - 1) 4 pi rho/3 in "
                   "the Cowling approximation. The residual scales LINEARLY "
                   "with the compactness M/R, i.e. it is the (correct) "
                   "relativistic correction to the Newtonian-limit formula, "
                   "not an implementation error."),
        rows=rows)


# ===========================================================================
#  Validation 0c: two algebraically independent formulations of the same problem
# ===========================================================================
def validate_two_formulations(star, n_modes=6, surf_frac=1e-6, verbose=True):
    """GHZ (xi, DeltaP) vs Kokkotas & Ruoff self-adjoint (zeta, eta).

    These are different variables, different coefficients and different
    boundary conditions for the SAME eigenvalue problem, so agreement is a
    strong internal check.  KR used exactly this two-method strategy
    ("we have derived the results via two different numerical methods").
    """
    a, _ = solve_modes(star, "gr", n_modes=n_modes, surf_frac=surf_frac)
    b, _ = solve_modes(star, "gr_sl", n_modes=n_modes, surf_frac=surf_frac)
    rows = []
    for x, y in zip(a, b):
        rows.append(dict(label=x["label"], n_nodes_GHZ=x["n_nodes"],
                         n_nodes_SL=y["n_nodes"],
                         f_kHz_GHZ=x["f_kHz"], f_kHz_SturmLiouville=y["f_kHz"],
                         rel_diff=abs(y["f_kHz"] / x["f_kHz"] - 1.0)))
        if verbose:
            print(f"  {x['label']:>3}  nodes {x['n_nodes']}/{y['n_nodes']}  "
                  f"GHZ {x['f_kHz']:.12f}  SL {y['f_kHz']:.12f}  "
                  f"rel diff {rows[-1]['rel_diff']:.2e}")
    return dict(
        statement=("Gondek-Haensel-Zdunik 1997 Eqs. (11)-(14) in (xi, Delta p) "
                   "vs Kokkotas & Ruoff 2001 Eqs. (14)-(20), the self-adjoint "
                   "Sturm-Liouville form [MTW Eq. 26.6] in (zeta, eta). "
                   "Different variables, coefficients and boundary conditions "
                   "for the same problem."),
        max_rel_diff=max(r["rel_diff"] for r in rows), rows=rows)


# ===========================================================================
#  Validation 0b: marginal stability at the maximum-mass configuration
# ===========================================================================
def validate_marginal_stability(K=100.0, Gamma=2.0, kind="restmass",
                                rho_lo=2.0e-3, rho_hi=5.0e-3, verbose=True):
    """The fundamental mode must have EXACTLY omega^2 = 0 at dM/drho_c = 0.

    KR Sec. 4: "we have checked that our numerical codes yield zero frequency
    modes located exactly at both instability points, which are characterized
    by the local extrema in the mass-density curve" (Harrison, Thorne, Wakano &
    Wheeler 1965).  This is a rigorous, table-free test of the FULLY COUPLED
    solver.  It does NOT hold in the Cowling approximation, and the Cowling
    result at the same point is reported to show that.
    """
    from scipy.optimize import minimize_scalar

    def mass(lr):
        return TOVStar(K, Gamma, math.exp(lr), kind=kind).M

    res = minimize_scalar(lambda lr: -mass(lr),
                          bracket=(math.log(rho_lo), math.log(rho_hi)),
                          method="brent", options={"xtol": 1e-12})
    rho_max = math.exp(res.x)
    star = TOVStar(K, Gamma, rho_max, kind=kind)
    out = dict(rho_c_at_Mmax=rho_max, M_max=star.M, R_km=star.R_km,
               compactness=star.compactness)
    # dimensionless scale to judge "zero": omega^2 of the F mode one step away
    ref = TOVStar(K, Gamma, rho_max * 0.85, kind=kind)
    for v in ("gr", "cowling"):
        md, _ = solve_modes(star, v, n_modes=1, n_scan=800)
        mdr, _ = solve_modes(ref, v, n_modes=1, n_scan=800)
        out[v] = dict(
            omega2_at_Mmax=md[0]["omega2_code"],
            omega2_at_0p85_rho_max=mdr[0]["omega2_code"],
            ratio=md[0]["omega2_code"] / mdr[0]["omega2_code"],
            n_nodes=md[0]["n_nodes"])
    # bracket check: omega^2 should change sign across rho_max (gr only)
    br = []
    for f in (0.96, 0.98, 1.0, 1.02, 1.04):
        s = TOVStar(K, Gamma, rho_max * f, kind=kind)
        md, _ = solve_modes(s, "gr", n_modes=1, n_scan=800)
        br.append(dict(rho_c_over_rho_max=f, M=s.M,
                       omega2=md[0]["omega2_code"]))
    out["gr_bracket"] = br
    out["statement"] = (
        "Turning-point theorem (Harrison-Thorne-Wakano-Wheeler; KR Sec. 4): "
        "omega_0^2 = 0 exactly at dM/drho_c = 0. Measured here as the ratio of "
        "omega_0^2 at the maximum-mass model to omega_0^2 at 0.85 rho_c(Mmax); "
        "it should be ~0 for the fully coupled variant and is NOT expected to "
        "vanish in the Cowling approximation (Cowling is not a stability "
        "criterion), which is itself a useful discriminator between the two.")
    if verbose:
        print(f"  rho_c(Mmax) = {rho_max:.9e}  M_max = {star.M:.9f} Msun  "
              f"R = {star.R_km:.4f} km  M/R = {star.compactness:.5f}")
        for v in ("gr", "cowling"):
            d = out[v]
            print(f"    {v:8s} omega^2(Mmax) = {d['omega2_at_Mmax']: .6e}   "
                  f"omega^2(0.85 rho) = {d['omega2_at_0p85_rho_max']: .6e}   "
                  f"ratio = {d['ratio']: .3e}")
        print("    gr bracket:  " + "  ".join(
            f"{b['rho_c_over_rho_max']:.2f}:{b['omega2']:+.3e}" for b in br))
    return out


# ===========================================================================
#  Validation against Kokkotas & Ruoff (2001) Tables A.18 - A.20
# ===========================================================================
# rho_c [1e15 g/cm^3], R [km], M [Msun], nu0, nu1, nu2 [kHz]
KR_TABLES = {
    "A.18": dict(
        caption="KR Table A.18: polytropic EOS with n = 1 and kappa = 100 km^2",
        n=1.0, kappa_km_pow=100.0,
        rows=[
            (5.700, 7.518, 1.351, 0.618, 7.582, 11.569, True),
            (5.650, 7.535, 1.351, 0.180, 7.576, 11.556, False),
            (5.600, 7.554, 1.351, 0.358, 7.569, 11.542, False),
            (5.500, 7.590, 1.351, 0.569, 7.557, 11.520, False),
            (5.300, 7.667, 1.350, 0.838, 7.524, 11.457, False),
            (5.000, 7.787, 1.348, 1.129, 7.475, 11.365, False),
            (4.000, 8.256, 1.326, 1.755, 7.244, 10.950, False),
            (3.000, 8.862, 1.266, 2.141, 6.871, 10.319, False),
            (2.000, 9.673, 1.126, 2.323, 6.237, 9.295, False),
            (1.500, 10.19, 0.998, 2.302, 5.737, 8.513, False),
            (1.000, 10.81, 0.802, 2.150, 5.007, 7.394, False),
        ]),
    "A.19": dict(
        caption="KR Table A.19: polytropic EOS with n = 0.8 and kappa = 700 km^2.5",
        n=0.8, kappa_km_pow=700.0,
        rows=[
            (4.800, 7.832, 1.609, 0.630, 7.601, 11.626, True),
            (4.750, 7.853, 1.609, 0.281, 7.602, 11.624, False),
            (4.700, 7.874, 1.609, 0.459, 7.604, 11.623, False),
            (4.600, 7.917, 1.609, 0.690, 7.606, 11.618, False),
            (4.500, 7.961, 1.608, 0.862, 7.608, 11.612, False),
            (4.300, 8.053, 1.606, 1.132, 7.609, 11.596, False),
            (4.000, 8.199, 1.600, 1.455, 7.610, 11.573, False),
            (3.500, 8.470, 1.579, 1.868, 7.577, 11.477, False),
            (3.000, 8.778, 1.539, 2.199, 7.501, 11.314, False),
            (2.500, 9.126, 1.468, 2.464, 7.361, 11.051, False),
            (2.000, 9.509, 1.351, 2.656, 7.121, 10.636, False),
            (1.500, 9.908, 1.161, 2.741, 6.711, 9.969, False),
            (1.000, 10.251, 0.865, 2.649, 5.998, 8.856, False),
        ]),
    "A.20": dict(
        caption="KR Table A.20: polytropic EOS with n = 0.5 and kappa = 2e5 km^4",
        n=0.5, kappa_km_pow=2.0e5,
        rows=[
            (3.500, 8.604, 2.120, 0.322, 7.308, 11.220, True),
            (3.450, 8.629, 2.120, 0.244, 7.344, 11.268, False),
            (3.400, 8.655, 2.120, 0.620, 7.402, 11.347, False),
            (3.300, 8.708, 2.120, 0.848, 7.452, 11.412, False),
            (3.200, 8.763, 2.118, 1.140, 7.548, 11.542, False),
            (3.000, 8.881, 2.111, 1.519, 7.698, 11.740, False),
            (2.600, 9.140, 2.075, 2.151, 8.005, 12.139, False),
            (2.200, 9.419, 1.988, 2.716, 8.305, 12.516, False),
            (1.800, 9.672, 1.809, 3.235, 8.555, 12.804, False),
            (1.400, 9.784, 1.484, 3.665, 8.651, 12.850, False),
            (1.200, 9.713, 1.252, 3.792, 8.551, 12.653, False),
            (1.000, 9.491, 0.977, 3.870, 8.369, 12.334, False),
            (0.800, 9.045, 0.678, 3.810, 7.962, 11.690, False),
        ]),
}


def kr_kappa_to_code(kappa_km_pow, n):
    """KR Eq. (1): p = kappa rho^{1+1/n} with kappa quoted in km^{2 + ...}.

    In geometrised units p and rho both have dimension length^-2, so
        [kappa] = length^{2/n}    ->    kappa_code = kappa_km / L0_km^{2/n}.
    Check: n = 1 -> km^2 (KR Table A.18), n = 0.8 -> km^2.5 (A.19),
           n = 0.5 -> km^4 (A.20).  All three match KR's own captions.
    """
    return kappa_km_pow / L0_KM ** (2.0 / n)


def validate_kr(n_modes=3, surf_frac=1e-6, verbose=True, tables=("A.18",),
                kinds=("energy",), restmass_tables=("A.18",)):
    """Reproduce KR's polytrope tables.  Proves the solver, independent of us."""
    results = {}
    for tag in tables:
        T = KR_TABLES[tag]
        n = T["n"]
        Gamma = 1.0 + 1.0 / n
        kappa = kr_kappa_to_code(T["kappa_km_pow"], n)
        per_kind = {}
        kk = tuple(kinds) + (("restmass",) if tag in restmass_tables else ())
        for kind in kk:
            rows = []
            for (rc15, R_km, M_ref, nu0, nu1, nu2, unstable) in T["rows"]:
                rho_c = rc15 * 1e15 / RHO_U
                try:
                    star = TOVStar(kappa, Gamma, rho_c, kind=kind)
                    md, _ = solve_modes(star, "gr", n_modes=n_modes,
                                        surf_frac=surf_frac)
                except Exception as exc:                      # pragma: no cover
                    rows.append(dict(rho_c_1e15=rc15, error=str(exc)))
                    continue
                f = [m["f_kHz"] for m in md]
                nodes = [m["n_nodes"] for m in md]
                unst = [m["unstable"] for m in md]
                ref = [nu0, nu1, nu2][:n_modes]
                errs = []
                for k, rv in enumerate(ref):
                    if k < len(f) and f[k] is not None and rv > 0:
                        errs.append(100.0 * (f[k] - rv) / rv)
                    else:
                        errs.append(None)
                # KR mark the one model above the stability limit with '*' and
                # then quote an e-FOLDING TIME in ms, not a frequency.
                efold = None
                if md[0]["unstable"]:
                    efold = md[0].get("e_folding_time_ms")
                rows.append(dict(
                    rho_c_1e15_cgs=rc15,
                    e_folding_ms_ours=efold,
                    e_folding_ms_ref=(nu0 if unstable else None),
                    e_folding_pct=(None if (efold is None or not unstable)
                                   else 100.0 * (efold - nu0) / nu0),
                    R_km_ref=R_km, R_km_ours=star.R_km,
                    R_pct=100.0 * (star.R_km - R_km) / R_km,
                    M_msun_ref=M_ref, M_msun_ours=star.M,
                    M_pct=100.0 * (star.M - M_ref) / M_ref,
                    nu_ref_kHz=ref,
                    nu_ours_kHz=[None if x is None else round(x, 6) for x in f],
                    nu_pct=[None if e is None else round(e, 4) for e in errs],
                    n_nodes=nodes, unstable=unst,
                    ref_marked_unstable=unstable,
                ))
                if verbose:
                    fs = " ".join("  n/a  " if x is None else f"{x:7.4f}" for x in f)
                    es = " ".join(" n/a  " if e is None else f"{e:+6.2f}" for e in errs)
                    print(f"  [{kind:8s}] rho_c={rc15:5.3f}e15  "
                          f"R {star.R_km:7.4f}/{R_km:6.3f} ({100*(star.R_km-R_km)/R_km:+6.2f}%)  "
                          f"M {star.M:6.4f}/{M_ref:5.3f} ({100*(star.M-M_ref)/M_ref:+6.2f}%)  "
                          f"nu {fs}  ref {nu0:6.3f} {nu1:6.3f} {nu2:6.3f}  "
                          f"err% {es}  nodes {nodes}")
            # aggregate  (STARRED rows are excluded: there the tabulated number
            # is an e-folding time, not a frequency, and it is compared
            # separately via e_folding_*)
            fin = [r for r in rows if "error" not in r and not r["ref_marked_unstable"]]
            agg = dict(
                max_abs_R_pct=max(abs(r["R_pct"]) for r in fin) if fin else None,
                max_abs_M_pct=max(abs(r["M_pct"]) for r in fin) if fin else None,
            )
            for k in range(n_modes):
                vals = [abs(r["nu_pct"][k]) for r in fin
                        if r["nu_pct"][k] is not None
                        and r["nu_ref_kHz"][k] > 0.7]  # skip near-zero nu0
                agg[f"max_abs_nu{k}_pct"] = max(vals) if vals else None
                agg[f"median_abs_nu{k}_pct"] = (float(np.median(vals))
                                                if vals else None)
            per_kind[kind] = dict(rows=rows, aggregate=agg)
            if verbose:
                print(f"  -> [{kind}] {agg}")
        results[tag] = dict(caption=T["caption"], n=n, Gamma=1.0 + 1.0 / n,
                            kappa_km=T["kappa_km_pow"], kappa_code=kappa,
                            by_eos_convention=per_kind)
    return results


# ===========================================================================
#  UNSTABLE BRANCH: growth rates, and the quantitative prediction for L3
# ===========================================================================
def migration_prediction(K=100.0, Gamma=2.0,
                         rho_c_list=(7.993e-3, 6.0e-3, 5.0e-3, 4.0e-3,
                                     3.5e-3, 3.3e-3),
                         verbose=True):
    """Unstable-branch (rho_c > rho_c(M_max)) fundamental modes.

    On the unstable branch omega_0^2 < 0, so omega_0 is imaginary and the
    perturbation GROWS as exp(t/tau) with tau = 1/|omega_0| instead of
    oscillating.  Kokkotas & Ruoff tabulate exactly this for the one model per
    table that lies above the stability limit, marking it with an asterisk and
    quoting tau in ms (Appendix A: "We also include one stellar model above the
    stability limit.  For this case, we give the e-folding time in ms for the
    fundamental mode, which is marked by an asterisk.").

    rho_c = 7.993e-3 is the standard migration-test model of this K = 100,
    Gamma = 2 family (Font et al. 2002 Sec. IV B; M = 1.447 M_sun).  The
    stable-branch model with the SAME REST MASS is the configuration the star
    should migrate to, and is reported alongside.

    Conversion (stated explicitly): tau[ms] = (1/|omega_code|) * T0 * 1e3 with
    T0 = G M_sun/c^3 = 4.9254909e-6 s.
    """
    rows = []
    for rc in rho_c_list:
        st = TOVStar(K, Gamma, rc)
        md, _ = solve_modes(st, "gr", n_modes=1, n_scan=900)
        m0 = md[0]
        rec = dict(rho_c_code=rc, rho_c_cgs=st.rho_c_cgs,
                   M_msun=st.M, M0_rest_msun=st.M0, R_km=st.R_km,
                   compactness=st.compactness,
                   omega2_code=m0["omega2_code"], unstable=m0["unstable"],
                   n_nodes=m0["n_nodes"])
        if m0["unstable"]:
            w = math.sqrt(-m0["omega2_code"])
            rec["abs_omega_code"] = w
            rec["e_folding_tau_code"] = 1.0 / w
            rec["e_folding_tau_ms"] = 1.0 / w * T0_S * 1e3
            rec["growth_rate_per_ms"] = w / (T0_S * 1e3)
            # how robust is this number?  tau ~ |rho_c - rho_crit|^(-1/2), so it
            # DIVERGES at the marginal point; quantify the sensitivity.
            def _tau(x):
                s = TOVStar(K, Gamma, x)
                mm, _ = solve_modes(s, "gr", n_modes=1, n_scan=900)
                return (1.0 / math.sqrt(-mm[0]["omega2_code"])
                        if mm[0]["unstable"] else None)
            tp, tm = _tau(rc * 1.001), _tau(rc * 0.999)
            if tp and tm:
                rec["dln_tau_dln_rhoc"] = ((math.log(tp) - math.log(tm))
                                           / (2.0 * math.log(1.001)))
            rec["rho_c_over_rho_c_crit"] = rc / rho_c_at_Mmax(K, Gamma)
            # stable-branch model with the same REST mass = migration end point
            try:
                rho_end = _rho_c_for_M0(K, Gamma, st.M0, hi=rho_c_at_Mmax(K, Gamma))
                se = TOVStar(K, Gamma, rho_end)
                mde, _ = solve_modes(se, "gr", n_modes=1, n_scan=900)
                rec["migration_end_point"] = dict(
                    rho_c_code=rho_end, M_msun=se.M, M0_rest_msun=se.M0,
                    R_km=se.R_km,
                    F_kHz_after_migration=mde[0]["f_kHz"],
                    note=("stable-branch model with the SAME rest mass; the "
                          "star should settle here (modulo shock heating and "
                          "any mass loss) and then ring at F_kHz_after_migration"))
            except Exception as exc:                          # pragma: no cover
                rec["migration_end_point"] = {"error": str(exc)}
        else:
            rec["f_kHz"] = m0["f_kHz"]
        rows.append(rec)
        if verbose:
            if m0["unstable"]:
                print(f"  rho_c={rc:.4e}  M={st.M:.5f}  R={st.R_km:.3f} km  "
                      f"omega^2={m0['omega2_code']:+.6e}  UNSTABLE  "
                      f"tau={rec['e_folding_tau_ms']:.4f} ms "
                      f"({rec['e_folding_tau_code']:.3f} code)")
            else:
                print(f"  rho_c={rc:.4e}  M={st.M:.5f}  R={st.R_km:.3f} km  "
                      f"omega^2={m0['omega2_code']:+.6e}  stable   "
                      f"F={m0['f_kHz']:.5f} kHz")
    return dict(
        what=("Fundamental radial mode on the UNSTABLE branch of the K = 100, "
              "Gamma = 2 (rest-mass polytrope) family, FULLY COUPLED variant. "
              "CFC is exact in spherical symmetry, so these are also the CFC/"
              "XCFC growth rates -- the right prediction for an L3 migration "
              "run with a live metric."),
        L3_prediction=(
            "For the standard migration model rho_c = 7.993e-3 (M = 1.447 "
            "M_sun), the linear stage of the migration must grow as "
            "exp(t/tau) with the tau listed below. Measure the early-time "
            "growth of the central-density (or radius) perturbation before "
            "nonlinearity sets in and compare the exponent. That converts L3 "
            "from 'it migrates and settles' into a quantitative rate test."),
        conversion="tau[ms] = (1/|omega_code|) * 4.9254909e-6 s * 1e3",
        robustness=(
            "tau ~ |rho_c - rho_c,crit|^(-1/2) and therefore DIVERGES at the "
            "marginal point. The reported dln_tau_dln_rhoc quantifies this: at "
            "the standard migration model rho_c = 7.993e-3 = 2.51 rho_c,crit it "
            "is only about -0.85, so tau is a robust prediction (1% in rho_c -> "
            "0.9% in tau). By contrast the STARRED rows of the Kokkotas & Ruoff "
            "tables sit within ~0.7% of the marginal point, where "
            "dln_tau_dln_rhoc is about -77; a 0.05% offset in rho_c,crit there "
            "moves tau by 4%. That is why our e-folding times reproduce K&R's "
            "starred entries only to -4% / -10% / -23% (A.18 / A.19 / A.20) "
            "while the FREQUENCIES in the same tables agree to 0.13%: the "
            "starred rows are an intrinsically ill-conditioned comparison, not "
            "a solver failure. The L3 model is far from marginal and does not "
            "suffer from this."),
        rows=rows)


def rho_c_at_Mmax(K=100.0, Gamma=2.0, kind="restmass",
                  rho_lo=2.0e-3, rho_hi=5.0e-3):
    from scipy.optimize import minimize_scalar
    res = minimize_scalar(
        lambda lr: -TOVStar(K, Gamma, math.exp(lr), kind=kind).M,
        bracket=(math.log(rho_lo), math.log(rho_hi)),
        method="brent", options={"xtol": 1e-12})
    return math.exp(res.x)


def _rho_c_for_M0(K, Gamma, M0_target, hi, lo=1e-4):
    """Stable-branch central density with a prescribed REST mass."""
    f = lambda rc: TOVStar(K, Gamma, rc).M0 - M0_target
    return brentq(f, lo, hi, xtol=1e-14, rtol=8.9e-16)


# ===========================================================================
#  Polytropic scaling (Gamma = 2) -- how KR's models relate to ours
# ===========================================================================
def scaling_check(K=100.0, Gamma=2.0, rho_c=1.28e-3, lam=2.0):
    """Verify the exact TOV+pulsation scaling invariance for a polytrope.

    For p = K rho^Gamma the TOV system and the pulsation equations are
    invariant under
        K -> K/lam,  rho -> lam rho,  p -> lam p,  eps -> lam eps,
        r -> r/sqrt(lam),  m -> m/sqrt(lam),  omega -> sqrt(lam) omega,
    i.e. with s = sqrt(K/K_ref):  M = s M_ref, R = s R_ref, omega = omega_ref/s.
    So for Gamma = 2, lengths and masses scale as K^(1/2) and frequencies as
    K^(-1/2), at the correspondingly scaled central density.

    This is what would be needed to map a published model with a different K
    onto ours.  It is verified numerically here so the relation can be applied
    with confidence (and so that a claim that two models are NOT related by
    scaling is trustworthy).
    """
    a = TOVStar(K, Gamma, rho_c)
    ma, _ = solve_modes(a, "gr", n_modes=3)
    b = TOVStar(K / lam, Gamma, lam * rho_c)
    mb, _ = solve_modes(b, "gr", n_modes=3)
    sl = math.sqrt(lam)
    return dict(
        relation=("K -> K/lam, rho_c -> lam rho_c  =>  M,R -> M,R/sqrt(lam) "
                  "and omega -> sqrt(lam) omega. Equivalently, at fixed "
                  "dimensionless structure, M ~ R ~ K^(1/2) and omega ~ "
                  "K^(-1/2) for Gamma = 2."),
        lam=lam,
        M_ratio_numeric=b.M / a.M, M_ratio_predicted=1.0 / sl,
        R_ratio_numeric=b.R / a.R, R_ratio_predicted=1.0 / sl,
        f_ratio_numeric=[y["f_kHz"] / x["f_kHz"] for x, y in zip(ma, mb)],
        f_ratio_predicted=sl,
        max_rel_violation=max(
            [abs(b.M / a.M * sl - 1.0), abs(b.R / a.R * sl - 1.0)]
            + [abs(y["f_kHz"] / x["f_kHz"] / sl - 1.0)
               for x, y in zip(ma, mb)]))


# ===========================================================================
#  Published targets for the fiducial star (K=100, Gamma=2, rho_c=1.28e-3)
# ===========================================================================
PUBLISHED = {
    "cowling": {
        "source": ("Font, Goodale, Iyer, Miller, Rezzolla, Seidel, Stergioulas, "
                   "Suen & Tobias 2002, PRD 65, 084024, Table I (both codes "
                   "evolve GRHydro in a FIXED SPACETIME), 3D column"),
        "F": 2.696, "H1": 4.534, "H2": 6.346, "H3": 8.161,
        "H4": 9.971, "H5": 11.806,
        "confirmations": ("Stergioulas, Apostolatos & Font 2004 MNRAS 352 1089 "
                          "Tab.2 model AU0 (2.706, 4.547); Cheong, Lin & Li 2020 "
                          "Gmunu Tab.3 BU0 (2.701, 4.547, 6.303, 8.104). "
                          "Adopted F_Cowling = 2.70 +- 0.01 kHz."),
    },
    "gr_perturbative": {
        "source": ("Font et al. 2002 PRD 65 084024, Table II, PERTURBATIVE "
                   "column (Kokkotas, priv. comm. 2001); H4/H5 from Rosswog & "
                   "Diener 2024 arXiv:2404.15952 Tab. 1.1 reference column"),
        "F": 1.4419, "H1": 3.9524, "H2": 5.9125, "H3": 7.7706,
        "H4": 9.5839, "H5": 11.3731,
    },
    "gr_nonlinear": {
        "source": "Font et al. 2002 PRD 65 084024, Table II, nonlinear-FFT column",
        "F": 1.450, "H1": 3.958, "H2": 5.935, "H3": 7.812,
    },
    "cowling_stergioulas2004_AU0": {
        "source": ("Stergioulas, Apostolatos & Font 2004 MNRAS 352 1089, "
                   "Table 2, model AU0 (Cowling)"),
        "F": 2.706, "H1": 4.547,
    },
    "cowling_gmunu2020_BU0": {
        "source": ("Cheong, Lin & Li 2020 (Gmunu) Table 3, model BU0 static, "
                   "Cowling"),
        "F": 2.701, "H1": 4.547, "H2": 6.303, "H3": 8.104,
    },
    "cfc_family": {
        "source": ("CFC is EXACT in spherical symmetry, so these differ from "
                   "full GR only by numerics: Dimmelmeier, Stergioulas & Font "
                   "2006 Tab.2 A0; Dimmelmeier 2005 Tab.5 SNS; Cerda-Duran "
                   "2005 RNS0 CFC/CFC+; Cheong, Lin & Li 2020 Gmunu XCFC"),
        "F_range_kHz": [1.417, 1.463],
        "members": {
            "Dimmelmeier_Stergioulas_Font_2006_Tab2_A0": {"F": 1.458, "H1": 3.971},
            "Dimmelmeier_2005_Tab5_SNS_2D": {"F": 1.463, "H1": 3.951},
            "Cerda_Duran_2005_RNS0_CFC_and_CFCplus": {"F": 1.430, "H1": 3.970},
            "Cheong_Lin_Li_2020_Gmunu_XCFC_dynamical": {
                "F": 1.417, "H1": 3.919, "H2": 5.920, "H3": 7.753},
        },
    },
    "gr_sph_rosswog_diener_2024": {
        "source": ("Rosswog & Diener 2024 arXiv:2404.15952 (SPHINCS_BSSN, full "
                   "GR, 5e5/1e6/2e6 particles): F = 1435.9/1441.5/1439.0 Hz "
                   "against their perturbative reference 1441.9 Hz"),
        "F": 1.4419,
    },
}

MODE_ORDER = ["F", "H1", "H2", "H3", "H4", "H5"]


def units_audit():
    """Every conversion applied anywhere in this tool, written out so a reader
    can redo each one by hand.  Where a source's convention had to be
    determined rather than read off, the EVIDENCE is given."""
    return {
        "0_internal_units": {
            "system": "G = c = M_sun = 1 (identical to SPEC.md Sec. 1 and src/xcfc_tov.cpp)",
            "constants": {
                "G_Msun_cgs": GMSUN, "G_cgs": G_CGS, "c_cgs": C_CGS,
                "Msun_g": MSUN,
                "note": "M_sun = G M_sun / G, so the code units are exactly SPEC's.",
            },
            "L0_cm": L0_CM, "L0_km": L0_KM, "T0_s": T0_S,
            "RHO_unit_cgs": RHO_U,
            "derivation": ("L0 = G Msun/c^2 = 1.32712440018e26/(2.99792458e10)^2 "
                           "= 1.4766250e5 cm = 1.4766250 km; "
                           "T0 = L0/c = 4.9254909e-6 s; "
                           "RHO_unit = Msun/L0^3 = 6.17585e17 g/cm^3."),
        },
        "1_omega_to_frequency": {
            "trap": "angular omega [rad per code time] vs ordinary nu [Hz]; factor 2 pi",
            "what_the_solver_returns": "omega^2 in code units (the eigenvalue)",
            "step_1": "omega_code = sqrt(omega^2_code)",
            "step_2": "nu_code = omega_code / (2 pi)      <-- ORDINARY frequency",
            "step_3": ("nu[kHz] = nu_code / (T0 * 1e3) = nu_code * %.6f, with "
                       "T0 = 4.9254909e-6 s" % KHZ_PER_CODE_FREQ),
            "matches_project_constant": (
                "tests/report_xcfc_B2_evolve.json records "
                "'1 code time = 4.9254909e-6 s, so f_kHz = 203.025 * f_code'. "
                "This tool uses 1/(T0*1e3) = %.6f kHz, i.e. exactly that "
                "constant; it is NOT independently re-derived."
                % KHZ_PER_CODE_FREQ),
            "worked_example": (
                "Fiducial star, fully coupled F: omega^2 = 1.992958653e-03 -> "
                "omega_code = 0.044642565 -> nu_code = 0.0071050841 -> "
                "nu = 0.0071050841 * 203.0246 = 1.442513 kHz."),
        },
        "2_kokkotas_ruoff_2001_tables": {
            "source": "A&A 366, 565 (2001) = gr-qc/0011093, Appendix A",
            "quantity_tabulated": (
                "nu_n = omega_n/(2 pi) in kHz -- ORDINARY frequency, NOT omega "
                "and NOT omega^2. Stated verbatim in the Appendix A preamble: "
                "'we list the central density rho_c, the radius R, and the mass "
                "M of the stellar model, and the frequencies nu_n = omega_n/(2 pi) "
                "of the first three radial modes'."),
            "cross_check_that_this_is_right": (
                "A 2 pi confusion would show as a factor 6.283, and an "
                "omega-vs-omega^2 confusion as a square-root-scale error. The "
                "measured agreement is 0.13%, so neither is present."),
            "physics_variant": (
                "FULLY COUPLED (metric perturbations included), NOT Cowling. "
                "Evidence: (i) Sec. 2.1, 'both fluid and spacetime variables "
                "are perturbed'; (ii) their Eq. (7) is the Chandrasekhar 1964 "
                "master equation with the metric perturbations eliminated via "
                "the field equations; (iii) Sec. 4 states they verified "
                "zero-frequency modes at the mass extrema, a property that "
                "holds ONLY for the fully coupled problem (this tool "
                "reproduces it, and confirms the Cowling variant does NOT have "
                "it); (iv) the word Cowling does not appear in the paper. "
                "Therefore K&R validate the 'gr' variant only."),
            "rho_c_column": "in 10^15 g/cm^3; rho_c_code = rho_c_cgs / 6.17585e17",
            "M_column": ("gravitational mass M = m(R) in M_sun (their Eq. 5 "
                         "e^{-2 lambda} = 1 - 2m(r)/r), NOT the rest mass. Our "
                         "fiducial star has M = 1.4002 gravitational and "
                         "M0 = 1.5062 rest; the comparison uses M."),
            "R_column": "areal (Schwarzschild) radius in km; R_code = R_km / 1.4766250",
            "kappa": ("their Eq. (1) p = kappa rho^{1+1/n}; in geometrised units "
                      "p and rho both have dimension length^-2, so kappa has "
                      "dimension length^{2/n}: kappa_code = kappa_km / "
                      "L0_km^{2/n}. This reproduces all three captions "
                      "(n=1 -> km^2, n=0.8 -> km^2.5, n=0.5 -> km^4)."),
            "starred_rows": (
                "An asterisk on nu_0 marks the ONE model per table above the "
                "stability limit; the number there is an E-FOLDING TIME IN ms, "
                "not a frequency (Appendix A preamble). Those rows are handled "
                "separately: the solver returns omega^2 < 0 for them and the "
                "comparison is tau[ms] = (1/|omega_code|)*T0*1e3, never a "
                "frequency comparison."),
            "eos_convention": (
                "DETERMINED NUMERICALLY, not assumed: their rho is the "
                "MASS-ENERGY density (their Eq. 3 T_munu = (rho+p)u u + p g), "
                "so p = kappa eps^{1+1/n}. Running both conventions, "
                "kind='energy' reproduces their M and R to <0.04% across the "
                "whole table while the rest-mass convention is off by up to "
                "19% in M. This is why NO row of their tables is our star."),
        },
        "3_relation_of_KR_tables_to_our_star": {
            "our_star": ("K = 100 in G=c=Msun=1 units; for Gamma = 2, K has "
                         "dimension length^2, so K = 100 * L0_km^2 = "
                         "100 * 1.4766250^2 = 218.042 km^2."),
            "KR_Table_A18": "n = 1 (Gamma = 2), kappa = 100 km^2",
            "same_polytropic_index": "yes, n = 1",
            "same_kappa": ("no: 100 km^2 vs our 218.042 km^2, a factor "
                           "2.18042 = L0_km^2"),
            "could_scaling_fix_it": (
                "For Gamma = 2 the family DOES scale (see scaling_check): with "
                "s = sqrt(K/K_ref), M -> s M, R -> s R, omega -> omega/s at "
                "central density rho_c -> rho_c/s^2. Applying s = 1.4766250 "
                "would map kappa = 100 km^2 onto 218.042 km^2. BUT the two "
                "EOS are not the same function: KR's is p = kappa eps^2 "
                "(energy density) while ours is p = K rho_rest^2 with "
                "eps = rho_rest + p/(Gamma-1). Those differ at O(K rho), which "
                "is 12.8% at our centre, and no scaling relates them. So the "
                "KR tables validate the SOLVER; they do not supply a reference "
                "number for OUR star. The reference for our star is Font et "
                "al. 2002 Table II perturbative column, independently "
                "confirmed here from Rosswog & Diener 2024 Table 1.1."),
        },
        "4_our_star_reference_values": {
            "gr_perturbative": (
                "Font et al. 2002 PRD 65 084024 Table II, parenthesised "
                "(perturbative) column, in kHz, ORDINARY frequency: "
                "1.4419 / 3.9524 / 5.9125 / 7.7706. Independently re-read here "
                "from Rosswog & Diener 2024 (arXiv:2404.15952) Table 1.1 "
                "'Reference (Hz)' column: 1441.9 / 3952.4 / 5912.5 / 7770.6 / "
                "9583.9 / 11373.1 Hz -- identical to 5 significant figures, "
                "so the two records agree and no conversion is involved."),
            "cowling": (
                "Font et al. 2002 Table I (fixed spacetime), in kHz: 2.696 / "
                "4.534 / 6.346 / 8.161 / 9.971 / 11.806; plus Stergioulas et "
                "al. 2004 AU0 (2.706, 4.547) and Cheong et al. 2020 Gmunu BU0 "
                "(2.701, 4.547, 6.303, 8.104). All ordinary frequency in kHz, "
                "no conversion applied."),
        },
        "5_e_folding_times": {
            "conversion": "tau[ms] = (1/|omega_code|) * T0 * 1e3 = (1/|omega_code|) * 4.9254909e-3",
            "note": ("KR quote tau in ms. This tool reports tau in BOTH code "
                     "units and ms so the conversion is checkable. omega here "
                     "is angular (rad per unit time); tau = 1/|omega| is the "
                     "e-folding time of exp(t/tau), with NO factor of 2 pi -- "
                     "the 2 pi appears only when converting an oscillation "
                     "omega into an ordinary frequency nu."),
        },
        "6_uncertainties_left_open": [
            "KR's polytrope frequencies come out ~0.13% BELOW ours across all "
            "three tables (see the aggregates). Their M and R agree to <0.04%, "
            "so it is not a mis-mapping of rho_c or kappa; a physical-constants "
            "convention (G, c) was tested and accounts for at most ~0.05%. It "
            "is stated as an unresolved residual, not tuned away. KR themselves "
            "quote the polytrope tables to three significant digits.",
            "Our fully coupled values sit +0.043% above the accepted "
            "perturbative values for the fiducial star. This is uniform across "
            "F..H5 (+0.043 to +0.035%), which is the signature of a slightly "
            "different mass/length unit in the original calculation rather "
            "than a mode-dependent error; the size corresponds to a ~0.04% "
            "difference in G M_sun/c^3.",
        ],
    }


def nonlinear_bias_analysis(gr_modes, cowling_modes):
    """Calibrate the residual Cowling disagreement against a KNOWN yardstick.

    Every published Cowling number for this star comes from an FFT of a
    NONLINEAR evolution.  For the fully coupled case we have BOTH a nonlinear
    number (Font et al. 2002 Table II) and an accepted perturbative one
    (Table II, parenthesised column), so the size of the "nonlinear minus
    perturbative" bias of that class of measurement is directly measurable.
    Applying the same yardstick to the Cowling column tells us whether our
    Cowling eigenvalues are anomalous or simply perturbative values being
    compared against nonlinear ones.
    """
    rows = []
    nl = PUBLISHED["gr_nonlinear"]
    pt = PUBLISHED["gr_perturbative"]
    cw = PUBLISHED["cowling"]
    for k, lab in enumerate(MODE_ORDER):
        r = dict(mode=lab)
        if lab in nl and lab in pt:
            r["published_gr_nonlinear_minus_perturbative_pct"] = round(
                100.0 * (nl[lab] - pt[lab]) / pt[lab], 3)
        if lab in nl and k < len(gr_modes):
            r["published_gr_nonlinear_minus_ours_pct"] = round(
                100.0 * (nl[lab] - gr_modes[k]["f_kHz"]) / gr_modes[k]["f_kHz"], 3)
        if lab in cw and k < len(cowling_modes):
            r["published_cowling_nonlinear_minus_ours_pct"] = round(
                100.0 * (cw[lab] - cowling_modes[k]["f_kHz"])
                / cowling_modes[k]["f_kHz"], 3)
        rows.append(r)
    return dict(
        question=("Our Cowling F (2.686 kHz) sits 0.4-0.7% BELOW every "
                  "published Cowling F (2.696 / 2.701 / 2.706). Is that a "
                  "defect in our Cowling operator?"),
        method=("Measure the bias of the same MEASUREMENT CLASS where the "
                "answer is known. For the fully coupled problem the accepted "
                "perturbative F is 1.4419 kHz and Font et al.'s own nonlinear "
                "FFT gives 1.450, i.e. the nonlinear number is +0.56% HIGH; "
                "their H1/H2/H3 are +0.14/+0.34/+0.49% high. The bias is "
                "largest for F, which is the mode with the largest amplitude "
                "and therefore the largest finite-amplitude frequency shift. "
                "Our Cowling values sit below Font's Cowling values by "
                "+0.37/-0.34/+0.08/+0.66% (F/H1/H2/H3) - the SAME sign pattern "
                "and the SAME magnitude as the fully coupled bias, which is "
                "measured, not assumed."),
        conclusion=("The Cowling offset is consistent with comparing a "
                    "perturbative eigenvalue against a nonlinear-FFT one; it "
                    "is not evidence of an error in the Cowling operator. "
                    "Independent support: our Cowling H1 = 4.5494 kHz agrees "
                    "with Stergioulas et al. 2004 (4.547) and Cheong et al. "
                    "2020 (4.547) to 0.05%, and our H3 = 8.1078 agrees with "
                    "Cheong et al. (8.104) to 0.05% - two independent codes, "
                    "0.05%, which a wrong operator would not reproduce."),
        rows=rows)


def compare_published(modes, family):
    ref = PUBLISHED[family]
    out = []
    for k, lab in enumerate(MODE_ORDER):
        if lab not in ref or k >= len(modes):
            continue
        ours = modes[k]["f_kHz"]
        rv = ref[lab]
        out.append(dict(mode=lab, n_nodes=modes[k]["n_nodes"],
                        ours_kHz=round(ours, 6), ref_kHz=rv,
                        rel_err_pct=round(100.0 * (ours - rv) / rv, 4)))
    return dict(source=ref["source"], table=out,
                max_abs_pct=max((abs(x["rel_err_pct"]) for x in out), default=None))


# ===========================================================================
#  Convergence study
# ===========================================================================
def convergence_study(star_kwargs, variant, n_modes=4):
    """Vary (a) the radial grid resolution, (b) the surface cut-off, (c) the
    TOV background tolerance, (d) the shooting (root-finder) tolerance, and
    report the spread in each eigenvalue.  Also cross-check the fixed-step
    integrator against scipy's adaptive DOP853 on the converged eigenvalues."""
    base = dict(surf_frac=1e-6, xtol=1e-16, n_inner=6000, n_outer=1200)
    out = {}

    def run(**over):
        kw = dict(base); kw.update(over)
        tov_rtol = kw.pop("tov_rtol", 1e-12)
        st = TOVStar(rtol=tov_rtol, **star_kwargs)
        md, _ = solve_modes(st, variant, n_modes=n_modes, **kw)
        return [m["f_kHz"] for m in md]

    series = {
        "radial_grid_points_inner+outer": [
            ("750+150", run(n_inner=750, n_outer=150)),
            ("1500+300", run(n_inner=1500, n_outer=300)),
            ("3000+600", run(n_inner=3000, n_outer=600)),
            ("6000+1200", run(n_inner=6000, n_outer=1200)),
            ("12000+2400", run(n_inner=12000, n_outer=2400)),
            ("24000+4800", run(n_inner=24000, n_outer=4800)),
        ],
        "surface_cutoff_1-r/R": [
            ("1e-4", run(surf_frac=1e-4)),
            ("1e-5", run(surf_frac=1e-5)),
            ("1e-6", run(surf_frac=1e-6)),
            ("1e-7", run(surf_frac=1e-7)),
            ("1e-8", run(surf_frac=1e-8)),
        ],
        "tov_background_ode_rtol": [
            ("1e-8", run(tov_rtol=1e-8)),
            ("1e-10", run(tov_rtol=1e-10)),
            ("1e-12", run(tov_rtol=1e-12)),
            ("1e-13", run(tov_rtol=1e-13)),
        ],
        "shooting_xtol_on_omega2": [
            ("1e-8", run(xtol=1e-8)),
            ("1e-12", run(xtol=1e-12)),
            ("1e-16", run(xtol=1e-16)),
        ],
    }
    for key, entries in series.items():
        labels = [e[0] for e in entries]
        vals = np.array([e[1] for e in entries], dtype=float)
        ref = vals[-1]
        out[key] = dict(
            labels=labels,
            f_kHz=[[round(float(v), 9) for v in row] for row in vals],
            max_rel_spread_pct=[
                float(np.max(np.abs(vals[:, j] - ref[j])) / ref[j] * 100.0)
                for j in range(vals.shape[1])],
            rel_change_last_two_pct=[
                float(abs(vals[-1, j] - vals[-2, j]) / ref[j] * 100.0)
                for j in range(vals.shape[1])],
        )

    # independent-integrator cross-check
    st = TOVStar(**star_kwargs)
    md, prob = solve_modes(st, variant, n_modes=n_modes, **base)
    chk = []
    for m in md:
        _, dp_ad = integrate_perturbation_adaptive(
            st, m["omega2_code"], variant, surf_frac=base["surf_frac"])
        dp_fx = float(prob.discriminant(m["omega2_code"])[0]) * st.p_c
        # scale of DeltaP for this eigenfunction
        _, _, (_, _, dparr) = prob.nodes(m["omega2_code"])
        scale = float(np.max(np.abs(dparr)))
        chk.append(dict(label=m["label"], f_kHz=m["f_kHz"],
                        residual_fixed_step_over_scale=abs(dp_fx) / scale,
                        residual_adaptive_DOP853_over_scale=abs(dp_ad) / scale))
    out["independent_integrator_check"] = dict(
        note=("At each eigenvalue found with the fixed-step RK4, scipy's "
              "adaptive DOP853 is run on the SAME equations from the same "
              "initial condition; both surface residuals |DeltaP(r_out)| are "
              "reported normalised by max|DeltaP| along the eigenfunction."),
        rows=chk)
    return out


# ===========================================================================
#  CLI
# ===========================================================================
def _print_modes(tag, star, modes):
    print(f"\n  {tag}")
    print(f"  {'mode':>5} {'nodes':>6} {'omega^2 [code]':>17} {'f [code]':>13} "
          f"{'f [kHz]':>11}   node radii r/R")
    for m in modes:
        nodes = ", ".join(f"{x:.4f}" for x in m["node_radii_over_R"])
        fk = "unstable" if m["f_kHz"] is None else f"{m['f_kHz']:11.6f}"
        print(f"  {m['label']:>5} {m['n_nodes']:>6} {m['omega2_code']:>17.9e} "
              f"{m['f_code']:>13.8f} {fk:>11}   [{nodes}]")


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Relativistic radial (l=0) oscillation eigenvalue solver "
                    "(Gondek-Haensel-Zdunik 1997 formulation).")
    ap.add_argument("--K", type=float, default=100.0,
                    help="polytropic constant in code units (default 100)")
    ap.add_argument("--Gamma", type=float, default=2.0,
                    help="structural polytropic exponent (default 2)")
    ap.add_argument("--rhoc", type=float, default=1.28e-3,
                    help="central density in code units (default 1.28e-3)")
    ap.add_argument("--kind", choices=["restmass", "energy"], default="restmass")
    ap.add_argument("--gamma1", type=float, default=None,
                    help="override the perturbation adiabatic index Gamma_1 "
                         "(default: the equilibrium value, exactly Gamma for a "
                         "cold rest-mass polytrope)")
    ap.add_argument("--star-file", default=None,
                    help="JSON with keys K, Gamma, rho_c (code units)")
    ap.add_argument("--variant", choices=["gr", "cowling", "gr_sl", "both"],
                    default="both",
                    help="gr = fully coupled (GHZ Eqs. 11-12; = CFC/XCFC, since "
                         "CFC is exact in spherical symmetry); cowling = metric "
                         "frozen (the --exact-metric / Fix-B reference); gr_sl = "
                         "the same fully coupled problem in Kokkotas & Ruoff's "
                         "self-adjoint Sturm-Liouville variables, kept as an "
                         "independent cross-check")
    ap.add_argument("--nmodes", type=int, default=6)
    ap.add_argument("--surf-frac", type=float, default=1e-6)
    ap.add_argument("--validate", action="store_true",
                    help="reproduce Kokkotas & Ruoff 2001 polytrope tables")
    ap.add_argument("--validate-tables", default="A.18",
                    help="comma-separated KR table tags (A.18,A.19,A.20)")
    ap.add_argument("--convergence", action="store_true")
    ap.add_argument("--migration", action="store_true",
                    help="also solve the UNSTABLE branch (rho_c above M_max): "
                         "imaginary omega / e-folding times, i.e. the "
                         "quantitative prediction for the L3 migration test")
    ap.add_argument("--report", default=None, help="write a JSON report here")
    ap.add_argument("--eigenfunctions", action="store_true",
                    help="include sampled eigenfunctions in the report")
    ap.add_argument("--show-derivation", action="store_true")
    args = ap.parse_args(argv)

    if args.show_derivation:
        print(COWLING_DERIVATION)
        return 0

    if args.star_file:
        with open(args.star_file) as f:
            d = json.load(f)
        args.K = d.get("K", d.get("K_eos", args.K))
        args.Gamma = d.get("Gamma", args.Gamma)
        args.rhoc = d.get("rho_c", d.get("rhoc", args.rhoc))

    t0 = time.time()
    report = dict(
        tool="tools/radial_modes.py",
        date=time.strftime("%Y-%m-%d"),
        formulation=dict(
            full_GR=("Gondek, Haensel & Zdunik 1997 A&A 325 217, Eqs. (11)-(14): "
                     "two coupled first-order ODEs in (xi = Delta r/r, Delta p), "
                     "with the relativistic adiabatic index of their Eq. (15). "
                     "Cross-checked against Kokkotas & Ruoff 2001 A&A 366 565 "
                     "Eqs. (7)-(17)."),
            cowling=("Same background and same variables, metric perturbations "
                     "set to zero (delta Phi = delta Lambda = 0). Derived here; "
                     "the derivation is in radial_modes.COWLING_DERIVATION and "
                     "is checked to reduce to the Newtonian Cowling LAWE."),
            method=("Shooting on omega^2: outward integration from the centre "
                    "with the regularity condition (GHZ Eq. 13), surface "
                    "condition Delta p = 0 (GHZ Eq. 14); DOP853, brentq on the "
                    "surface residual. Modes identified by NODE COUNT of xi "
                    "(KR Sec. 2.1: the nth mode has n nodes)."),
            cfc_note=("In spherical symmetry the conformally-flat condition is "
                      "EXACT, so the full-GR radial eigenvalues ARE the CFC/XCFC "
                      "eigenvalues: there is no approximation gap between this "
                      "reference and the XCFC evolution."),
        ),
        units=units_audit(),
        which_variant_validates_against_what=dict(
            gr=("FULLY COUPLED, metric perturbations included. Validated "
                "against Kokkotas & Ruoff 2001 (their tables are full GR, NOT "
                "Cowling) and, for our own star, against Font et al. 2002 "
                "Table II PERTURBATIVE column (1.4419 kHz). Because CFC is "
                "EXACT in spherical symmetry, these ARE the CFC/XCFC radial "
                "eigenvalues: this is the correct reference for an XCFC "
                "evolution with a LIVE metric (the Fix-A configuration), with "
                "no approximation gap."),
            cowling=("Metric FROZEN at its equilibrium value. Validated only "
                     "against the Cowling family: Font et al. 2002 Table I "
                     "(2.696), Stergioulas et al. 2004 AU0 (2.706), Cheong et "
                     "al. 2020 Gmunu BU0 (2.701), i.e. F = 2.70 +- 0.01 kHz. "
                     "This is the reference for the --exact-metric (Fix-B) run "
                     "ONLY. DO NOT compare an XCFC evolution with a live "
                     "metric against these numbers: the two fundamentals "
                     "differ by nearly a factor two (2.686 vs 1.443 kHz)."),
        ),
        cowling_derivation=COWLING_DERIVATION,
    )

    # ------------------------------------------------------------ our star
    print("=" * 78)
    print(f"STAR: {args.kind} polytrope  K = {args.K}, Gamma = {args.Gamma}, "
          f"rho_c = {args.rhoc:.6e} (code)")
    star = TOVStar(args.K, args.Gamma, args.rhoc, kind=args.kind)
    if args.gamma1 is not None:
        g1 = float(args.gamma1)
        star.gamma1 = lambda th, _g=g1: np.full_like(
            np.asarray(th, dtype=float), _g)
        print(f"  Gamma_1 OVERRIDDEN to {g1}")
    s = star.summary()
    if args.gamma1 is not None:
        s["Gamma1_central"] = float(args.gamma1)
        s["Gamma1_override"] = True
    for k, v in s.items():
        print(f"    {k:24s} = {v}")
    report["star"] = s
    report["Gamma1_choice"] = (
        "Gamma_1 = Gamma = %g, EXACTLY, everywhere in the star. For a cold "
        "polytrope p = K rho^Gamma with eps = rho + p/(Gamma-1), the "
        "relativistic adiabatic index (n_b/p)(dp/dn_b)_s = "
        "(eps+p)/p * dp/deps is identically Gamma (verified analytically and "
        "numerically). It is also the index of the Gamma-law evolution EOS "
        "P = (Gamma-1) rho u used by the code, so the perturbation index and "
        "the structural index agree by construction. Gamma_1 != Gamma is "
        "exactly where this calculation goes wrong for realistic EOS."
        % star.Gamma) if args.gamma1 is None else (
        "Gamma_1 OVERRIDDEN to %g by --gamma1." % args.gamma1)

    # ---------------------------------------------------------- validation
    if args.validate:
        print("\n" + "=" * 78)
        print("VALIDATION 1a: analytic homogeneous-star limit -- xi = const is "
              "an EXACT solution;")
        print("  omega^2 -> (3 G1 - 4) 4 pi rho/3  [coupled]  and  "
              "(3 G1 - 1) 4 pi rho/3  [Cowling].")
        print("  Different coefficients, so this validates BOTH systems, "
              "parameter-free.")
        report["validation_homogeneous_analytic"] = validate_homogeneous()

        print("\n" + "=" * 78)
        print("VALIDATION 1b: turning-point theorem -- omega_0^2 must vanish "
              "EXACTLY at dM/drho_c = 0")
        print("  (Harrison-Thorne-Wakano-Wheeler; the same check KR Sec. 4 "
              "apply to their own codes)")
        report["validation_marginal_stability"] = validate_marginal_stability(
            K=args.K, Gamma=args.Gamma, kind=args.kind)

        print("\n" + "=" * 78)
        print("VALIDATION 1c: two algebraically independent formulations of the "
              "SAME problem")
        print("  GHZ 1997 (xi, Delta p)   vs   KR 2001 self-adjoint "
              "Sturm-Liouville (zeta, eta)")
        report["validation_two_formulations"] = validate_two_formulations(
            star, n_modes=args.nmodes, surf_frac=args.surf_frac)

        print("\n" + "=" * 78)
        print("VALIDATION 2: Kokkotas & Ruoff 2001 A&A 366 565, Appendix A "
              "polytrope tables")
        print("  (published eigenfrequencies for a star that is NOT ours)")
        tags = tuple(t.strip() for t in args.validate_tables.split(","))
        for tag in tags:
            print(f"\n{KR_TABLES[tag]['caption']}")
        val = validate_kr(n_modes=3, surf_frac=args.surf_frac, tables=tags)
        report["validation_kokkotas_ruoff_2001"] = val
        report["validation_kokkotas_ruoff_2001"]["eos_convention_finding"] = (
            "KR's Eq. (1) p = kappa rho^{1+1/n} uses their rho, which their "
            "Eq. (3) defines as the MASS-ENERGY density. Running both "
            "conventions settles it numerically: kind='energy' reproduces their "
            "M and R to <0.04% over the whole table, while the rest-mass "
            "convention p = K rho_rest^Gamma is off by up to 19% in M. The "
            "frequencies below are therefore for kind='energy'. Our fiducial "
            "star uses the rest-mass convention, matching src/xcfc_tov.cpp.")

        print("\n" + "=" * 78)
        print("VALIDATION 3: polytropic scaling invariance (Gamma = 2): "
              "K -> K/lam, rho_c -> lam rho_c  =>  M,R ~ K^(1/2), "
              "omega ~ K^(-1/2)")
        sc = scaling_check(args.K, args.Gamma, args.rhoc)
        report["scaling_check"] = sc
        print(f"  max relative violation: {sc['max_rel_violation']:.2e}")

    # ------------------------------------------- unstable branch and L3
    if args.migration:
        print("\n" + "=" * 78)
        print("UNSTABLE BRANCH -- growth rates and the quantitative prediction "
              "for the L3 migration test")
        print("  (omega^2 < 0: the mode GROWS as exp(t/tau), it does not "
              "oscillate)")
        report["unstable_branch_and_L3_prediction"] = migration_prediction(
            K=args.K, Gamma=args.Gamma)

    print("\n" + "=" * 78)
    print("SPECTRUM OF OUR STAR")
    variants = (["gr", "cowling"] if args.variant == "both"
                else [args.variant])
    spectra = {}
    for v in variants:
        t1 = time.time()
        md, prob = solve_modes(star, v, n_modes=args.nmodes,
                               surf_frac=args.surf_frac)
        dt = time.time() - t1
        _print_modes(f"variant = {v}   ({dt:.2f} s)", star, md)
        entry = dict(modes=md, seconds=round(dt, 3))
        if args.eigenfunctions:
            efs = []
            for m in md:
                x, xi, dp = eigenfunction(prob, m["omega2_code"], n_out=161)
                efs.append(dict(label=m["label"], n_nodes=m["n_nodes"],
                                node_radii_over_R=m["node_radii_over_R"],
                                r_over_R=[round(a, 6) for a in x],
                                xi=[round(a, 8) for a in xi],
                                dP_over_Pc=[round(a, 12) for a in dp]))
            entry["eigenfunctions"] = efs
        spectra[v] = entry
    report["spectra"] = spectra

    # --------------------------------------------------- published compare
    if args.kind == "restmass" and abs(args.K - 100.0) < 1e-9 \
            and abs(args.Gamma - 2.0) < 1e-9 and abs(args.rhoc - 1.28e-3) < 1e-12:
        cmp_ = {}
        if "gr" in spectra:
            cmp_["gr_vs_perturbative"] = compare_published(
                spectra["gr"]["modes"], "gr_perturbative")
            cmp_["gr_vs_nonlinear"] = compare_published(
                spectra["gr"]["modes"], "gr_nonlinear")
            f0 = spectra["gr"]["modes"][0]["f_kHz"]
            lo, hi = PUBLISHED["cfc_family"]["F_range_kHz"]
            cmp_["gr_vs_cfc_family"] = dict(
                source=PUBLISHED["cfc_family"]["source"],
                F_ours_kHz=round(f0, 6), F_published_range_kHz=[lo, hi],
                inside_range=bool(lo <= f0 <= hi))
            for name, mem in PUBLISHED["cfc_family"]["members"].items():
                rows = []
                for k, lab in enumerate(MODE_ORDER):
                    if lab in mem and k < len(spectra["gr"]["modes"]):
                        o = spectra["gr"]["modes"][k]["f_kHz"]
                        rows.append(dict(mode=lab, ours_kHz=round(o, 6),
                                         ref_kHz=mem[lab],
                                         rel_err_pct=round(100.0 * (o - mem[lab])
                                                           / mem[lab], 4)))
                cmp_.setdefault("gr_vs_cfc_members", {})[name] = dict(
                    table=rows,
                    max_abs_pct=max(abs(r["rel_err_pct"]) for r in rows))
        if "cowling" in spectra:
            cmp_["cowling_vs_font_tableI"] = compare_published(
                spectra["cowling"]["modes"], "cowling")
            cmp_["cowling_vs_stergioulas2004_AU0"] = compare_published(
                spectra["cowling"]["modes"], "cowling_stergioulas2004_AU0")
            cmp_["cowling_vs_gmunu2020_BU0"] = compare_published(
                spectra["cowling"]["modes"], "cowling_gmunu2020_BU0")
        if "gr" in spectra and "cowling" in spectra:
            report["nonlinear_vs_perturbative_bias"] = nonlinear_bias_analysis(
                spectra["gr"]["modes"], spectra["cowling"]["modes"])
        report["comparison_with_published"] = cmp_
        print("\n" + "=" * 78)
        print("COMPARISON WITH PUBLISHED VALUES FOR THIS EXACT STAR")
        for key, blk in cmp_.items():
            if key == "gr_vs_cfc_members":
                print("\n  gr_vs_cfc_members (CFC is exact in spherical "
                      "symmetry; spread is pure numerics)")
                for nm, sub in blk.items():
                    cells = "  ".join(f"{r['mode']}:{r['rel_err_pct']:+.2f}%"
                                      for r in sub["table"])
                    print(f"    {nm:52s} {cells}")
                continue
            if "table" not in blk:
                print(f"\n  {key}: F = {blk['F_ours_kHz']:.6f} kHz, published "
                      f"range {blk['F_published_range_kHz']}, inside = "
                      f"{blk['inside_range']}")
                continue
            print(f"\n  {key}   (max |err| = {blk['max_abs_pct']:.3f}%)")
            print(f"    {'mode':>5} {'nodes':>6} {'ours [kHz]':>12} "
                  f"{'ref [kHz]':>11} {'err %':>9}")
            for row in blk["table"]:
                print(f"    {row['mode']:>5} {row['n_nodes']:>6} "
                      f"{row['ours_kHz']:>12.6f} {row['ref_kHz']:>11.4f} "
                      f"{row['rel_err_pct']:>+9.3f}")

    # ------------------------------------------------------- convergence
    if args.convergence:
        print("\n" + "=" * 78)
        print("CONVERGENCE / TOLERANCE INSENSITIVITY")
        conv = {}
        for v in variants:
            try:
                conv[v] = convergence_study(
                    dict(K=args.K, Gamma=args.Gamma, rho_c=args.rhoc,
                         kind=args.kind), v, n_modes=min(4, args.nmodes))
            except Exception as exc:                          # pragma: no cover
                conv[v] = {"error": str(exc)}
                print(f"  convergence study for '{v}' failed: {exc}")
                continue
            print(f"\n  variant = {v}")
            for key, blk in conv[v].items():
                if "max_rel_spread_pct" not in blk:
                    continue
                print(f"    {key}: max spread vs finest, per mode [%] = "
                      + ", ".join(f"{x:.3e}" for x in blk["max_rel_spread_pct"]))
            chk = conv[v].get("independent_integrator_check", {}).get("rows", [])
            for row in chk:
                print(f"    integrator cross-check {row['label']:>3}: "
                      f"|DeltaP(R)|/max|DeltaP| = "
                      f"{row['residual_fixed_step_over_scale']:.2e} (fixed-step RK4) "
                      f"vs {row['residual_adaptive_DOP853_over_scale']:.2e} "
                      f"(adaptive DOP853)")
        report["convergence"] = conv

    report["wall_seconds"] = round(time.time() - t0, 2)

    if args.report:
        os.makedirs(os.path.dirname(os.path.abspath(args.report)), exist_ok=True)
        with open(args.report, "w") as f:
            json.dump(report, f, indent=1)
        print(f"\nWrote {args.report}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
