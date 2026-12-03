"""
temperature.py — effective temperature diagnostic for the thermal track
(SPEC Sec. 17). Converts the evolved thermal specific energy u_th (c^2 units)
into an effective temperature in MeV, per material.

Materials
---------
1. Hadronic / polytrope matter ('poly'): ideal nonrelativistic nucleon gas,
   consistent with the hybrid Gamma-law itself:
       P_th = (Gamma_th - 1) rho u_th  ==  n k_B T   (n = rho / m_n)
   =>  k_B T = (Gamma_th - 1) u_th m_n c^2,
       T_MeV = (Gamma_th - 1) * u_th * 938.918        [u_th in c^2 units]
   with m_n c^2 = 938.918 MeV (mean of proton 938.272 and neutron 939.565).

2. Quark matter ('quark'): degenerate 3-flavor massless quarks at mu >> T,
   eps_th = a_q T^2 (thermal energy density quadratic in T, the degenerate-
   fermion analogue of the linear specific heat of metals).

Derivation of a_q
-----------------
Free-quark-gas grand potential per species (massless, degeneracy g, including
antiparticles; see e.g. Farhi & Jaffe 1984, Phys.Rev.D 30, 2379, eq. for
Omega_i; Alcock, Farhi & Olinto 1986, ApJ 310, 261; natural units
hbar = c = k_B = 1):

    Omega/V = -(g / 24 pi^2) (mu^4 + 2 pi^2 mu^2 T^2 + 7 pi^4 T^4 / 15)

From P = -Omega/V:
    n   = dP/dmu = (g / 6 pi^2) (mu^3 + pi^2 mu T^2)
    s   = dP/dT  = (g / 6) mu^2 T + O(T^3)
    eps = -P + T s + mu n = (g / 8 pi^2) mu^4 + (g / 4) mu^2 T^2 + O(T^4)

Heating in SPH happens at (essentially) fixed baryon density, so eliminate mu
at fixed n:  mu^3 + pi^2 mu T^2 = mu_0^3  =>  mu ~= mu_0 (1 - pi^2 T^2 / 3 mu_0^2),
mu^4 ~= mu_0^4 - (4/3) pi^2 mu_0^2 T^2.  Substituting,

    eps(n, T) = (g / 8 pi^2) mu_0^4 + [ -(g/6) + (g/4) ] mu_0^2 T^2
              = eps(n, 0) + (g / 12) mu_0^2 T^2.

So per species eps_th = (g/12) mu^2 T^2; equivalently c_V = (g/6) mu^2 T,
which matches the standard degenerate-relativistic-fermion result
c_V = (pi^2/3) N(0) T with density of states N(0) = g mu^2 / (2 pi^2)
(e.g. Iwamoto 1982; Haensel, Potekhin & Yakovlev, "Neutron Stars 1", ch. 2).

For 3 flavors (u, d, s massless, common quark chemical potential mu_q) with
g = 2 spin x 3 color = 6 per flavor:

    eps_th = 3 * (6/12) mu_q^2 T^2  =  (3/2) mu_q^2 T^2
    =>  a_q = (3/2) mu_q^2 / (hbar c)^3        [MeV fm^-3 MeV^-2 here]

mu_q from the density: the code's quark EOS P = (rho - rho0) c^2 / 3 is the
MIT bag model with total energy density eps = rho c^2 and bag constant
B = rho0 c^2 / 4 (so that P = (eps - 4B)/3). The quark kinetic part is

    eps_q = rho c^2 - B = (rho - rho0/4) c^2
    eps_q = 3 * (g / 8 pi^2) mu_q^4 = (9 / 4 pi^2) mu_q^4 / (hbar c)^3
    =>  mu_q = [ (4 pi^2 / 9) eps_q (hbar c)^3 ]^(1/4)

Numbers: at rho = 5e14 g/cc (rho0 = 4.116e14, star B): eps = 280.5 MeV/fm^3,
B = 57.7 MeV/fm^3, mu_q = 294 MeV, a_q = 0.0169 MeV fm^-3 MeV^-2; T = 10 MeV
corresponds to u_th = eps_th / (rho c^2) ~ 6.0e-3 c^2.

The unit test (--selftest) verifies the (g/12) mu^2 T^2 coefficient against a
direct numerical evaluation of the exact Fermi-Dirac integrals at fixed n, and
the round-trip T -> u_th -> T at the numbers above.

Caveat: the hybrid Gamma-law EOS is approximate by construction; label plots
"effective T" (SPEC Sec. 17). Stripped 'droplet' particles with rho < rho0 are
assigned mu_q at the surface density rho0 (bulk quark matter decompresses to
~rho0, not below), and all of their u counts as thermal (u_cold = 0 there).

CLI
---
  python analysis/temperature.py --selftest
  python analysis/temperature.py <rundir | snapshot.bin> [--gammath 1.75]
        [--material quark|poly] [--rho0 <code>] [--K <code>] [--gamma 3]
        [--per-snap]
"""
from __future__ import annotations

import argparse
import dataclasses
import glob
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reader  # noqa: E402

# ---------------------------------------------------------------------------
# Constants (SPEC Sec. 1 fixed constants + CODATA conversions)
# ---------------------------------------------------------------------------
HBARC_MEV_FM = 197.3269804          # hbar c [MeV fm]
MN_MEV = 938.918                    # mean nucleon rest energy [MeV]
ERG_PER_MEV = 1.602176634e-6
C_CGS = reader.C_CGS
# rho [g/cc] * c^2  ->  energy density [MeV/fm^3]
EPS_MEV_FM3_PER_GCC = C_CGS**2 / ERG_PER_MEV * 1.0e-39  # = 5.60959e-13


# ---------------------------------------------------------------------------
# Quark matter: mu_q, a_q, T(u_th)
# ---------------------------------------------------------------------------
def mu_quark_MeV(rho_cgs, rho0_cgs):
    """T=0 quark chemical potential [MeV] from mass density [g/cc].

    eps_q = (rho - rho0/4) c^2; droplet particles (rho < rho0) are clamped to
    the surface density rho0 (see module docstring).
    """
    rho = np.maximum(np.asarray(rho_cgs, dtype=float), rho0_cgs)
    eps_q = (rho - 0.25 * rho0_cgs) * EPS_MEV_FM3_PER_GCC   # MeV/fm^3
    return ((4.0 * np.pi**2 / 9.0) * eps_q * HBARC_MEV_FM**3) ** 0.25


def a_q_MeV_fm3(rho_cgs, rho0_cgs):
    """a_q [MeV fm^-3 MeV^-2] with eps_th = a_q T^2 (3-flavor massless quarks,
    mu >> T): a_q = (3/2) mu_q^2 / (hbar c)^3."""
    mu = mu_quark_MeV(rho_cgs, rho0_cgs)
    return 1.5 * mu**2 / HBARC_MEV_FM**3


def T_quark_MeV(u_th, rho_cgs, rho0_cgs):
    """Effective T [MeV] for quark matter: T = sqrt(eps_th / a_q),
    eps_th = rho c^2 u_th (u_th in c^2 units, rho in g/cc)."""
    u_th = np.maximum(np.asarray(u_th, dtype=float), 0.0)
    eps_th = np.asarray(rho_cgs, dtype=float) * u_th * EPS_MEV_FM3_PER_GCC
    return np.sqrt(eps_th / a_q_MeV_fm3(rho_cgs, rho0_cgs))


def T_nucleon_MeV(u_th, gamma_th=1.75):
    """Effective T [MeV] for hadronic/polytrope matter (ideal nucleon gas,
    Gamma-law-consistent): T = (Gamma_th - 1) u_th m_n c^2."""
    return (gamma_th - 1.0) * np.maximum(np.asarray(u_th, dtype=float), 0.0) * MN_MEV


# ---------------------------------------------------------------------------
# u_cold (code units) — must match the C++ (SPEC Sec. 17)
# ---------------------------------------------------------------------------
def u_cold_code(rho_code, eos):
    """u_cold(rho) in c^2 units. eos: the star sidecar json dict, with 'eos' one of
    'quark' | 'poly' | 'pp' plus the parameters that kind needs.

    The 'pp' branch (piecewise polytrope, SPEC Sec. 20) reads the DERIVED segment
    table pp_K/pp_G/pp_A/pp_B straight out of the sidecar, where it is written at
    %.17g, instead of rebuilding it from the four free parameters. That is
    deliberate: re-deriving it here would duplicate pp_build's boundary-crossing
    solve and its u_cold constant chaining, and any drift between the two copies
    would silently corrupt u_th = max(0, u - u_cold) with no visible error.

    NOTE: before this branch existed, a 'pp' sidecar fell through to the polytrope
    formula and picked up eos.K = 0 / eos.gamma = 3 (unused defaults for kind 2),
    giving u_cold == 0. That made u_th = u, i.e. the ENTIRE internal energy counted
    as thermal, overestimating T by a large factor without any error message.
    """
    rho = np.asarray(rho_code, dtype=float)
    kind = eos.get("eos", "quark")
    if kind == "quark":
        rho0 = float(eos["rho0"])
        with np.errstate(divide="ignore", invalid="ignore"):
            uc = (np.log(rho / rho0) + rho0 / rho - 1.0) / 3.0
        return np.where(rho > rho0, uc, 0.0)
    if kind == "qm":
        # Interacting quark matter (ROADMAP kind 3, Alford grand potential).
        # rho is the ENERGY density here, as for "quark". u_cold has no elementary
        # closed form when a2 != 0, so integrate P/eps^2 numerically in mu on the
        # same construction the C++ tabulates — the two must agree, and the check
        # is the u-clamp count of a run (a mismatch shows up there immediately).
        HBARC = 197.3269804
        B14 = float(eos["qm_B14"]); a4 = float(eos["qm_a4"])
        gap = float(eos["qm_gap"]); ms = float(eos["qm_ms"])
        h3 = HBARC ** 3
        B = B14 ** 4 / h3
        A4 = (9.0 / (4.0 * np.pi ** 2)) * a4 / h3
        A2 = (3.0 / (4.0 * np.pi ** 2)) * (ms * ms - 4.0 * gap * gap) / h3
        RHO_TO_MEV = reader.RHO_U_CGS * reader.C_CGS ** 2 / (1.602176634e-6 * 1e39)
        # surface: P = 0
        lo, hi = 1.0, 1200.0
        for _ in range(200):
            m = 0.5 * (lo + hi)
            if (A4 / 3.0) * m ** 4 - A2 * m * m - B < 0:
                lo = m
            else:
                hi = m
        mus = 0.5 * (lo + hi)
        # Same grid (AL_NU) and same rule (Simpson per sub-interval) as the C++
        # tabulation, so the two agree to their shared interpolation error rather
        # than to the much larger gap a different quadrature rule would open.
        def _integ(m):
            x = m * m
            P = (A4 / 3.0) * x * x - A2 * x - B
            eps = A4 * x * x - A2 * x + B
            dedm = 4.0 * A4 * x * m - 2.0 * A2 * m
            return np.where(eps > 0, P / np.maximum(eps, 1e-300) ** 2 * dedm, 0.0)
        mug = np.linspace(mus, 1200.0, 4096)
        d = np.diff(mug)
        f = _integ(mug)
        fm = _integ(0.5 * (mug[1:] + mug[:-1]))
        ug = np.concatenate([[0.0], np.cumsum((f[:-1] + 4.0 * fm + f[1:]) * d / 6.0)])
        epsm = rho * RHO_TO_MEV
        disc = A2 * A2 + 4.0 * A4 * (epsm - B)
        x = np.where(disc > 0, (A2 + np.sqrt(np.maximum(disc, 0.0))) / (2.0 * A4), 0.0)
        mu = np.sqrt(np.maximum(x, 0.0))
        return np.where(mu > mus, np.interp(mu, mug, ug), 0.0)
    if kind == "pp":
        n = int(eos.get("pp_nseg", 7))
        try:
            K = np.array([float(eos["pp_K%d" % i]) for i in range(n)])
            G = np.array([float(eos["pp_G%d" % i]) for i in range(n)])
            A = np.array([float(eos["pp_A%d" % i]) for i in range(n)])
            B = np.array([float(eos["pp_B%d" % i]) for i in range(n - 1)])
        except KeyError as e:
            raise SystemExit(
                "piecewise-polytrope sidecar is missing %s: it predates the derived "
                "segment table. Rebuild the star with a current binary. Refusing to "
                "guess, because falling back would treat the whole internal energy as "
                "thermal and overestimate T." % e)
        # Segment per particle. side='right' reproduces EOS::pp_seg exactly: a value
        # sitting on a boundary belongs to the UPPER segment.
        i = np.searchsorted(B, rho, side="right")
        with np.errstate(divide="ignore", invalid="ignore"):
            uc = A[i] + K[i] * rho ** (G[i] - 1.0) / (G[i] - 1.0)
        return np.where(rho > 0.0, uc, 0.0)
    K, g = float(eos["K"]), float(eos["gamma"])
    return K * rho ** (g - 1.0) / (g - 1.0)


def u_thermal(snap, eos):
    """u_th = max(0, u - u_cold(rho)) per particle (code/c^2 units)."""
    if snap.u is None:
        raise ValueError(f"{snap.path}: v{snap.version} snapshot has no u "
                         "(thermal track writes v3)")
    return np.maximum(snap.u - u_cold_code(snap.rho, eos), 0.0)


def snapshot_Teff(snap, eos, gamma_th=1.75):
    """Per-particle effective T [MeV] for a v3 snapshot."""
    uth = u_thermal(snap, eos)
    kind = eos.get("eos", "quark")
    if kind == "quark":
        rho_cgs = snap.rho * reader.RHO_U_CGS
        rho0_cgs = float(eos["rho0"]) * reader.RHO_U_CGS
        return T_quark_MeV(uth, rho_cgs, rho0_cgs)
    if kind == "qm":
        # Quark matter: the degenerate-quark-gas relation, NOT the nucleon one.
        # Falling through to T_nucleon_MeV would silently apply hadronic physics
        # to quark matter. mu_q comes from the same inversion as u_cold above; the
        # effective bag is 4B, so rho0_equiv = 4B in energy-density units.
        HBARC = 197.3269804
        B14 = float(eos["qm_B14"])
        B = B14 ** 4 / HBARC ** 3
        RHO_TO_MEV = reader.RHO_U_CGS * reader.C_CGS ** 2 / (1.602176634e-6 * 1e39)
        rho_cgs = snap.rho * reader.RHO_U_CGS
        rho0_cgs = (4.0 * B / RHO_TO_MEV) * reader.RHO_U_CGS
        return T_quark_MeV(uth, rho_cgs, rho0_cgs)
    return T_nucleon_MeV(uth, gamma_th)


# ---------------------------------------------------------------------------
# EOS / gamma_th discovery from run outputs
# ---------------------------------------------------------------------------
def qm_surface_rho_code(eos):
    """Surface (P=0) energy density of a kind-3 star, in code density units.

    This is the kind-3 analogue of the sidecar's rho0, which is written as 0 for
    kind 3 and must not be used as a contour level. mu_surface is already in the
    sidecar (the C++ solved for it), so this only evaluates eps(mu_s).
    """
    HBARC = 197.3269804
    h3 = HBARC ** 3
    B = float(eos["qm_B14"]) ** 4 / h3
    A4 = (9.0 / (4.0 * np.pi ** 2)) * float(eos["qm_a4"]) / h3
    A2 = (3.0 / (4.0 * np.pi ** 2)) * (float(eos["qm_ms"]) ** 2
                                       - 4.0 * float(eos["qm_gap"]) ** 2) / h3
    x = float(eos["qm_mu_surface"]) ** 2
    eps_s = A4 * x * x - A2 * x + B                       # MeV/fm^3
    rho_to_mev = reader.RHO_U_CGS * reader.C_CGS ** 2 / (1.602176634e-6 * 1e39)
    return eps_s / rho_to_mev


def _sidecar(rundir, sf):
    """Load the star-file sidecar json, searching the usual relative locations."""
    if not sf:
        return None
    for c in (sf + ".json",
              os.path.join(rundir, "..", "..", sf + ".json"),
              os.path.join(rundir, "..", sf + ".json")):
        if os.path.exists(c):
            with open(c) as f:
                return json.load(f)
    return None


def load_run_eos_pair(rundir):
    """([eos, ...], [gamma_th, ...]) — one entry per species, in `spec` order.

    Merge runs have a single species and give one-element lists. Binary runs
    name their stars star0/star1 rather than star_file, and a mixed-EOS pair
    genuinely needs both dicts: one cannot describe the other's material, and
    silently reusing star0's EOS for star1 would report a quark temperature
    law for nucleon particles. Callers that only ever see one species can keep
    using load_run_eos.

    A MISSING star1 SIDECAR IS AN ERROR, NOT A FALLBACK (review 2026-07-27).
    Aliasing star0 in its place used to be silent, and it corrupted every
    downstream number without leaving a trace: on a mixed NS-QS pair it prices
    the quark star's particles with the nucleon EOS, which moves E_chem by ~9%,
    EA_bar by ~10% and manufactures an ~8% nb_gap -- i.e. it fabricates exactly
    the error bar the baryon ledger exists to measure (SPEC Sec. 25.4). It is
    reachable by moving a run directory or rebuilding a star, so it must be
    loud. Aliasing survives only where it is provably harmless: when the run
    used the SAME star file twice, or when run_info names no star1 at all.
    """
    info = reader.read_run_info(rundir)
    gth0 = float(reader.get_param(info, "gamma_th", "gammath", default=1.75))
    if info.get("mode") == "binary" or info.get("star0"):
        gth1 = float(reader.get_param(info, "gamma_th_b", "gammath_b",
                                      default=gth0))
        s0name, s1name = info.get("star0"), info.get("star1")
        e0 = _sidecar(rundir, s0name)
        e1 = _sidecar(rundir, s1name)
        if e0 is None:
            raise SystemExit(
                f"cannot determine EOS for {rundir}: star0 sidecar not found "
                f"({info.get('star0')}.json). Keep the star .bin.json next to "
                "the .bin it was built from.")
        if e1 is None and s1name and s1name != s0name:
            raise SystemExit(
                f"cannot determine EOS for {rundir}: star1 sidecar not found "
                f"({s1name}.json), and star1 is a DIFFERENT file from star0 "
                f"({s0name}). Falling back to star0's EOS would price star1's "
                "particles with the wrong material -- a silent ~10% error in "
                "every temperature and every baryon number (SPEC Sec. 25.4). "
                "Restore the star .bin.json next to the .bin it was built "
                "from, or pass the material explicitly.")
        # A same-EOS pair still returns two entries; that costs nothing and
        # keeps the dispatch below independent of how the run was set up.
        return [e0, e1 if e1 is not None else e0], [gth0, gth1]
    e = _sidecar(rundir, info.get("star_file"))
    if e is not None:
        return [e], [gth0]
    rho0 = reader.run_rho0(rundir, info)
    if rho0 is not None:
        return [{"eos": "quark", "rho0": rho0}], [gth0]
    raise SystemExit(f"cannot determine EOS for {rundir} "
                     "(no star sidecar json; pass --material/--rho0)")


def snapshot_Teff_multi(snap, eoslist, gthlist):
    """Per-particle T [MeV], dispatching on the v4 `spec` byte when present.

    With one species, or on a pre-v4 snapshot that carries no `spec`, this is
    exactly snapshot_Teff on the first EOS.
    """
    spec = getattr(snap, "spec", None)
    if len(eoslist) == 1 or spec is None:
        return snapshot_Teff(snap, eoslist[0], gthlist[0])
    T = np.zeros(snap.N, dtype=float)
    for k, (e, g) in enumerate(zip(eoslist, gthlist)):
        m = (spec == k)
        if not m.any():
            continue
        # Slice the snapshot down to one species: the per-particle laws are
        # elementwise, so a shallow view with the masked arrays is enough.
        sub = dataclasses.replace(
            snap, N=int(m.sum()), rho=snap.rho[m], u=snap.u[m], m=snap.m[m])
        T[m] = snapshot_Teff(sub, e, g)
    return T


def load_run_eos(rundir):
    """(eos dict, gamma_th) from run_info.json + the star-file sidecar.

    For a binary run this is star0's EOS; use load_run_eos_pair when the two
    stars may differ.
    """
    info = reader.read_run_info(rundir)
    gamma_th = float(reader.get_param(info, "gamma_th", "gammath",
                                      default=1.75))
    e = _sidecar(rundir, info.get("star_file") or info.get("star0"))
    if e is not None:
        return e, gamma_th
    # fallback: preset rho0 by run letter (quark)
    rho0 = reader.run_rho0(rundir, info)
    if rho0 is not None:
        return {"eos": "quark", "rho0": rho0}, gamma_th
    raise SystemExit(f"cannot determine EOS for {rundir} "
                     "(no star sidecar json; pass --material/--rho0)")


# ---------------------------------------------------------------------------
# Self-test of the a_q derivation (exact Fermi-Dirac integrals)
# ---------------------------------------------------------------------------
def _selftest(verbose=True):
    from scipy.integrate import quad
    from scipy.optimize import brentq

    g = 6.0            # 2 spin x 3 color, one flavor
    mu0, T = 300.0, 3.0  # MeV; T/mu = 0.01

    def n_of(mu, T):   # number density (units MeV^3, factor (hbar c)^-3 dropped)
        f = lambda p: p * p * (1.0 / (np.exp((p - mu) / T) + 1.0)
                               - 1.0 / (np.exp(np.minimum((p + mu) / T, 700.0)) + 1.0))
        hi = mu + 50.0 * T
        val = quad(f, 0.0, hi, points=[mu], limit=200)[0]
        return g / (2.0 * np.pi**2) * val

    def eps_of(mu, T):  # energy density (MeV^4)
        f = lambda p: p**3 * (1.0 / (np.exp((p - mu) / T) + 1.0)
                              + 1.0 / (np.exp(np.minimum((p + mu) / T, 700.0)) + 1.0))
        hi = mu + 50.0 * T
        val = quad(f, 0.0, hi, points=[mu], limit=200)[0]
        return g / (2.0 * np.pi**2) * val

    n0 = g * mu0**3 / (6.0 * np.pi**2)           # exact T=0
    eps0 = g * mu0**4 / (8.0 * np.pi**2)
    # chemical potential at T holding n fixed
    mu_T = brentq(lambda m: n_of(m, T) - n0, 0.9 * mu0, 1.1 * mu0, xtol=1e-10)
    eps_th_exact = eps_of(mu_T, T) - eps0
    eps_th_model = (g / 12.0) * mu0**2 * T**2
    rel = abs(eps_th_exact - eps_th_model) / eps_th_exact
    ok1 = rel < 0.01
    if verbose:
        print(f"[selftest 1] coefficient (g/12) mu^2 T^2 vs exact FD integrals "
              f"(g=6, mu={mu0:g} MeV, T={T:g} MeV):")
        print(f"             exact eps_th = {eps_th_exact:.6g} MeV^4, "
              f"model = {eps_th_model:.6g} MeV^4, rel.diff = {rel:.2e} "
              f"-> {'PASS' if ok1 else 'FAIL'} (<1%)")

    # round trip at the prompt's reference point
    rho, rho0 = 5.0e14, 4.116e14  # g/cc (star B rho0)
    T_target = 10.0
    aq = a_q_MeV_fm3(rho, rho0)
    u_th = aq * T_target**2 / (rho * EPS_MEV_FM3_PER_GCC)
    T_back = float(T_quark_MeV(u_th, rho, rho0))
    ok2 = abs(T_back - T_target) < 1e-10
    mu = float(mu_quark_MeV(rho, rho0))
    if verbose:
        print(f"[selftest 2] round trip at rho=5e14 g/cc (rho0=4.116e14): "
              f"mu_q = {mu:.4g} MeV, a_q = {aq:.6g} MeV/fm^3/MeV^2")
        print(f"             T=10 MeV <-> u_th = {u_th:.6g} c^2; "
              f"T(u_th) = {T_back:.12g} MeV -> {'PASS' if ok2 else 'FAIL'}")

    # nucleon linearity
    ok3 = abs(float(T_nucleon_MeV(0.01, 1.75)) - 0.75 * 0.01 * MN_MEV) < 1e-12
    if verbose:
        print(f"[selftest 3] nucleon: T(u_th=0.01, G=1.75) = "
              f"{float(T_nucleon_MeV(0.01, 1.75)):.6g} MeV "
              f"(= 0.75*0.01*938.918) -> {'PASS' if ok3 else 'FAIL'}")
    return ok1 and ok2 and ok3


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description="effective T from u_th (SPEC Sec. 17)")
    ap.add_argument("target", nargs="?", help="run directory or v3 snapshot")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--gammath", type=float, default=None)
    ap.add_argument("--material", choices=["quark", "poly"], default=None)
    ap.add_argument("--rho0", type=float, default=None, help="code units")
    ap.add_argument("--K", type=float, default=None, help="code units")
    ap.add_argument("--gamma", type=float, default=3.0)
    ap.add_argument("--per-snap", action="store_true",
                    help="print one line per snapshot (run dirs)")
    args = ap.parse_args(argv)

    if args.selftest:
        return 0 if _selftest() else 1
    if not args.target:
        ap.error("need a run directory / snapshot (or --selftest)")

    if os.path.isdir(args.target):
        paths = reader.find_snapshots(args.target)
        if not paths:
            raise SystemExit(f"no snapshots in {args.target}")
        eos, gamma_th = load_run_eos(args.target)
    else:
        paths = [args.target]
        eos, gamma_th = None, 1.75
        rundir = os.path.dirname(os.path.abspath(args.target))
        try:
            eos, gamma_th = load_run_eos(rundir)
        except SystemExit:
            pass
    if args.material:
        # --material cannot express a piecewise polytrope: it needs the whole
        # 7-segment table, which only the star sidecar carries. Refuse rather than
        # silently overriding a correctly-loaded pp EOS with a 2-parameter one.
        if eos is not None and eos.get("eos") == "pp":
            raise SystemExit(
                "--material %s would override the piecewise-polytrope EOS loaded from "
                "the star sidecar, and cannot represent it (7 segments). Drop "
                "--material." % args.material)
        eos = {"eos": args.material, "rho0": args.rho0,
               "K": args.K, "gamma": args.gamma}
    if args.gammath is not None:
        gamma_th = args.gammath
    if eos is None:
        raise SystemExit("EOS unknown: pass --material (+ --rho0 | --K --gamma), or point "
                         "at a run whose star sidecar json is reachable (required for "
                         "--eos pp stars, whose segment table cannot be given on the "
                         "command line)")

    # Bulk matter = rho >= rho0 (SPEC Sec. 17, revised reporting): the
    # all-particle peak can sit on a sub-rho0 droplet where the clamped-mu
    # convention governs it, so the bulk peak is reported alongside.
    rho0_code = None
    if eos.get("eos", "quark") == "quark" and eos.get("rho0") is not None:
        rho0_code = float(eos["rho0"])
    best = None       # (T, t, path, i_particle, snap) over ALL particles
    best_bulk = None  # same, restricted to rho >= rho0
    for p in paths:
        s = reader.read_snapshot(p)
        if s.N == 0:
            if args.per_snap:
                print(f"{os.path.basename(p)}  t={s.t:8.3f}  N=0")
            continue
        T = snapshot_Teff(s, eos, gamma_th)
        uth = u_thermal(s, eos)
        i = int(np.argmax(T))
        ib = None
        if rho0_code is not None:
            bulk = np.flatnonzero(s.rho >= rho0_code)
            if bulk.size:
                ib = int(bulk[np.argmax(T[bulk])])
        if args.per_snap:
            tb = f"  bulk max T={T[ib]:8.4f} MeV" if ib is not None else ""
            print(f"{os.path.basename(p)}  t={s.t:8.3f}  N={s.N:6d}  "
                  f"max u_th={uth.max():.4e}  max T={T[i]:8.4f} MeV  "
                  f"mean T={T.mean():7.4f} MeV{tb}")
        if best is None or T[i] > best[0]:
            best = (float(T[i]), s.t, p, i, s)
        if ib is not None and (best_bulk is None or T[ib] > best_bulk[0]):
            best_bulk = (float(T[ib]), s.t, p, ib, s)
    if best is None:
        raise SystemExit("no particles in any snapshot")

    def report(tag, pk):
        T, t, p, i, s = pk
        sx = s.x[i] - s.bh_pos[0]
        sy = s.y[i] - s.bh_pos[1]
        sz = s.z[i] - s.bh_pos[2]
        sbh = math.sqrt(sx * sx + sy * sy + sz * sz)
        print(f"{tag} peak effective T = {T:.4f} MeV at t = {t:.3f} code "
              f"({t * reader.T0_MS:.4f} ms), snapshot {os.path.basename(p)}")
        # Binary runs have no black hole, so r_g = 2 M_BH = 0 and the "in r_g"
        # form is meaningless -- clamping the divisor turned it into a 300-digit
        # number rather than omitting it. Report the radius from the origin instead.
        if s.r_g > 0:
            where = f"r_BH = {sbh:.3f} code = {sbh / s.r_g:.3f} r_g"
        else:
            where = f"r = {sbh:.3f} code = {sbh * reader.L0_KM:.3f} km from origin"
        print(f"  particle id {int(s.id[i])}: {where}, rho = "
              f"{s.rho[i] * reader.RHO_U_CGS:.4g} g/cc, "
              f"u = {s.u[i]:.4e} c^2")

    report("all-particle", best)
    if rho0_code is not None:
        if best_bulk is not None:
            report("bulk-matter (rho >= rho0)", best_bulk)
        else:
            print("bulk-matter (rho >= rho0) peak: no particle at rho >= rho0 "
                  "in any snapshot")
    return 0


if __name__ == "__main__":
    sys.exit(main())
