"""
structure.py — Stellar-structure verification for the SPH reproduction of
Kluzniak & Lee 2002 (black hole - quark star merger), per SPEC.md Sections 1-3, 9.

1. Solves Newtonian hydrostatic equilibrium
       dm/dr = 4 pi r^2 rho,   dP/dr = -G m rho / r^2
   with the quark EOS P = c^2 (rho - rho0)/3 (CGS).
2. For each Table-1 star (A, B, C), shoots on central density rho_c so the model
   mass equals the target M; reports resulting surface radius R (rho -> rho0)
   and its % error vs the paper value.
3. Reports theta_c = rho_c/rho0 per star (linear EOS => scaling family: should be
   nearly identical across A/B/C).
4. Independently recomputes SPEC.md Section 1 unit conversions and Section 9
   table entries (r_i, rho0 code, t_rad, t_f with T0 = G Msun / c^3); flags any
   disagreement > 0.1%.
5. Writes build/star_params.json with cgs+code values and a dimensionless
   profile table (xi = r/R, rho/rho0 at ~200 points) per star.

Run:  python tools/structure.py
"""

import json
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# ----------------------------------------------------------------------------
# Physical constants (CGS) — exactly SPEC.md Section 1 (fixed for EVERY tool)
# ----------------------------------------------------------------------------
GMSUN = 1.32712440018e26  # cm^3 s^-2
G = 6.6743e-8             # cm^3 g^-1 s^-2
c = 2.99792458e10         # cm s^-1
MSUN = GMSUN / G          # g  (= 1.988413e33)
KM = 1.0e5                # cm

K_EOS = c * c / 3.0      # P = K_EOS * (rho - rho0)

# Code units, G = c = Msun = 1, derived self-consistently from the constants above
L0 = GMSUN / c**2            # cm   (== G*MSUN/c^2)
T0 = GMSUN / c**3            # s    (== L0/c)
RHO_U = MSUN / L0**3         # g cm^-3

# ----------------------------------------------------------------------------
# Table 1 stars
# ----------------------------------------------------------------------------
STARS = {
    "A": dict(rho0=7.318e14, M_msun=1.5, R_km=9.0),
    "B": dict(rho0=4.116e14, M_msun=2.0, R_km=12.0),
    "C": dict(rho0=2.634e14, M_msun=2.5, R_km=15.0),
}

# Table 1 runs: (star, q, r_i/R, t_rad [1e-4 s], t_f [1e-4 s])  -- from bhssII.tex
RUNS = {
    "A50": ("A", 0.50, 3.5, 2.276, 4.049),
    "A30": ("A", 0.30, 5.0, 3.457, 5.311),
    "B50": ("B", 0.50, 3.5, 3.038, 5.407),
    "B30": ("B", 0.30, 5.0, 4.613, 7.088),
    "C50": ("C", 0.50, 3.5, 3.800, 6.755),
    "C30": ("C", 0.30, 5.0, 5.770, 8.863),
}

# ----------------------------------------------------------------------------
# SPEC.md numbers to verify (Sections 1 and 9)
# ----------------------------------------------------------------------------
SPEC_SEC1 = {
    "L0_cm": 1.4766250e5,
    "T0_s": 4.9254909e-6,
    "RHO_U": 6.17585e17,
    "rho0_code_A": 1.18494e-3,
    "rho0_code_B": 6.66467e-4,
    "rho0_code_C": 4.26500e-4,
    "R_code_9km": 6.09497,
    "R_code_12km": 8.12663,
    "R_code_15km": 10.15829,
}

# run -> (r_i_code, rho0_code, t_rad_code, t_f_code) as printed in SPEC Section 9
SPEC_SEC9 = {
    "A50": (21.3324, 1.18494e-3, 46.208, 82.204),
    "A30": (30.4749, 1.18494e-3, 70.186, 107.826),
    "B50": (28.4432, 6.66467e-4, 61.679, 109.776),
    "B30": (40.6332, 6.66467e-4, 93.655, 143.905),
    "C50": (35.5540, 4.26500e-4, 77.150, 137.143),
    "C30": (50.7915, 4.26500e-4, 117.146, 179.941),
}

FLAG_PCT = 0.1  # flag threshold, per task


# ----------------------------------------------------------------------------
# Hydrostatic structure: integrate outward in rho (P = K(rho - rho0) => dP = K drho)
# ----------------------------------------------------------------------------
def integrate_star(rho0, rho_c, r_max=1.0e7):
    """Integrate structure ODEs from center; returns (R_cm, M_g, sol)."""

    def rhs(r, y):
        m, rho = y
        drho = -G * m * rho / (K_EOS * r * r)
        dm = 4.0 * np.pi * r * r * rho
        return [dm, drho]

    def surface(r, y):
        return y[1] - rho0

    surface.terminal = True
    surface.direction = -1

    # Series start at small r0: m = (4pi/3) rho_c r0^3,
    # rho = rho_c - (2 pi G rho_c^2 / (3 K)) r0^2
    r0 = 1.0  # cm; star radius ~1e6 cm, series error O((r0/R)^4) negligible
    m0 = 4.0 * np.pi / 3.0 * rho_c * r0**3
    rho_start = rho_c - 2.0 * np.pi * G * rho_c**2 / (3.0 * K_EOS) * r0**2

    sol = solve_ivp(
        rhs, (r0, r_max), [m0, rho_start],
        method="DOP853", rtol=1e-11, atol=[1e18, 1.0],
        events=surface, dense_output=True,
    )
    if sol.t_events[0].size == 0:
        raise RuntimeError(f"No surface found (rho_c={rho_c:.4e}, rho0={rho0:.4e})")
    R = sol.t_events[0][0]
    M = sol.y_events[0][0][0]
    return R, M, sol


def solve_star(rho0, M_target_g):
    """Shoot on rho_c so that the model mass equals M_target_g."""

    def mass_err(log_theta):
        rho_c = rho0 * np.exp(log_theta)
        _, M, _ = integrate_star(rho0, rho_c)
        return M - M_target_g

    lo, hi = np.log(1.01), np.log(200.0)
    # ensure bracket
    if mass_err(lo) > 0:
        raise RuntimeError("M(rho_c) already exceeds target at theta_c=1.01")
    log_theta = brentq(mass_err, lo, hi, xtol=1e-13, rtol=1e-13)
    rho_c = rho0 * np.exp(log_theta)
    R, M, sol = integrate_star(rho0, rho_c)
    return rho_c, R, M, sol


def dimensionless_profile(sol, R, rho0, n=201):
    """Return (xi, rho/rho0) on n points, xi = r/R in [0, 1]."""
    xi = np.linspace(0.0, 1.0, n)
    r = np.clip(xi * R, sol.t[0], R)
    rho = sol.sol(r)[1] / rho0
    rho[0] = sol.y[1][0] / rho0          # center value (series start ~ rho_c)
    rho[-1] = 1.0                        # exact surface definition
    return xi, rho


# ----------------------------------------------------------------------------
# TOV (general-relativistic) structure with the same linear EOS — used only to
# diagnose the origin of the Table-1 radii (rho = total energy density / c^2)
# ----------------------------------------------------------------------------
def integrate_tov(rho0, rho_c):
    P_c = (rho_c - rho0) * c * c / 3.0

    def rhs(r, y):
        m, P = y
        rho = rho0 + 3.0 * P / (c * c)
        dP = (-G * (rho + P / (c * c)) * (m + 4.0 * np.pi * r**3 * P / (c * c))
              / (r * (r - 2.0 * G * m / (c * c))))
        return [4.0 * np.pi * r * r * rho, dP]

    def surface(r, y):
        return y[1]

    surface.terminal = True
    surface.direction = -1
    r0 = 1.0
    sol = solve_ivp(rhs, (r0, 1.0e7), [4.0 * np.pi / 3.0 * rho_c * r0**3, P_c],
                    method="DOP853", rtol=1e-10, atol=[1e18, 1e25],
                    events=surface)
    return sol.t_events[0][0], sol.y_events[0][0][0]


def tov_max_mass(rho0):
    from scipy.optimize import minimize_scalar
    res = minimize_scalar(
        lambda lt: -integrate_tov(rho0, rho0 * np.exp(lt))[1],
        bounds=(np.log(2.0), np.log(30.0)), method="bounded",
        options={"xatol": 1e-8},
    )
    theta_max = np.exp(res.x)
    R, M = integrate_tov(rho0, theta_max * rho0)
    return theta_max, R, M


# ----------------------------------------------------------------------------
# Verification bookkeeping
# ----------------------------------------------------------------------------
checks = []  # (label, spec_value, computed, pct_err, flagged)


def check(label, spec_value, computed):
    pct = 100.0 * abs(computed - spec_value) / abs(spec_value)
    checks.append((label, spec_value, computed, pct, pct > FLAG_PCT))


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    build_dir = os.path.join(root, "build")
    os.makedirs(build_dir, exist_ok=True)

    print("=" * 78)
    print("Units (SPEC Sec. 1: GM_sun=1.32712440018e26, G=6.6743e-8, "
          "c=2.99792458e10,\n       Msun=GM_sun/G=%.6e):" % MSUN)
    print(f"  L0  = G Msun/c^2 = {L0:.6e} cm = {L0/KM:.6f} km")
    print(f"  T0  = G Msun/c^3 = {T0:.6e} s")
    print(f"  RHO_U = Msun/L0^3 = {RHO_U:.6e} g/cm^3")

    # --- Section 1 checks -----------------------------------------------------
    check("Sec1 L0 [cm]", SPEC_SEC1["L0_cm"], L0)
    check("Sec1 T0 [s]", SPEC_SEC1["T0_s"], T0)
    check("Sec1 RHO_U [g/cc]", SPEC_SEC1["RHO_U"], RHO_U)
    for s, key in (("A", "rho0_code_A"), ("B", "rho0_code_B"), ("C", "rho0_code_C")):
        check(f"Sec1 rho0_code_{s}", SPEC_SEC1[key], STARS[s]["rho0"] / RHO_U)
    for rkm, key in ((9, "R_code_9km"), (12, "R_code_12km"), (15, "R_code_15km")):
        check(f"Sec1 R_code({rkm} km)", SPEC_SEC1[key], rkm * KM / L0)

    # --- Section 9 checks -----------------------------------------------------
    for run, (star, q, ri_over_R, trad_1e4s, tf_1e4s) in RUNS.items():
        spec_ri, spec_rho0c, spec_trad, spec_tf = SPEC_SEC9[run]
        R_code = STARS[star]["R_km"] * KM / L0
        check(f"Sec9 {run} r_i", spec_ri, ri_over_R * R_code)
        check(f"Sec9 {run} rho0_code", spec_rho0c, STARS[star]["rho0"] / RHO_U)
        check(f"Sec9 {run} t_rad", spec_trad, trad_1e4s * 1.0e-4 / T0)
        check(f"Sec9 {run} t_f", spec_tf, tf_1e4s * 1.0e-4 / T0)

    # --- Structure solves -----------------------------------------------------
    print("=" * 78)
    print("Hydrostatic models (shoot on rho_c to match M; R is then a prediction):")
    print(f"{'star':>4} {'rho0[g/cc]':>12} {'rho_c[g/cc]':>13} {'theta_c':>9} "
          f"{'M[Msun]':>8} {'R_targ[km]':>10} {'R_comp[km]':>10} {'R_err%':>8} "
          f"{'rhobar/rho0':>11}")

    results = {}
    profiles = {}
    for name, p in STARS.items():
        rho_c, R_cm, M_g, sol = solve_star(p["rho0"], p["M_msun"] * MSUN)
        R_km = R_cm / KM
        theta_c = rho_c / p["rho0"]
        err_pct = 100.0 * (R_km - p["R_km"]) / p["R_km"]
        rhobar = 3.0 * M_g / (4.0 * np.pi * R_cm**3) / p["rho0"]
        xi, th = dimensionless_profile(sol, R_cm, p["rho0"])
        results[name] = dict(rho_c=rho_c, R_km=R_km, M_g=M_g, theta_c=theta_c,
                             err_pct=err_pct, rhobar=rhobar)
        profiles[name] = (xi, th)
        print(f"{name:>4} {p['rho0']:>12.4e} {rho_c:>13.6e} {theta_c:>9.6f} "
              f"{M_g/MSUN:>8.4f} {p['R_km']:>10.2f} {R_km:>10.4f} {err_pct:>8.4f} "
              f"{rhobar:>11.5f}")

    thetas = [results[s]["theta_c"] for s in STARS]
    theta_spread = (max(thetas) - min(thetas)) / np.mean(thetas)
    print(f"\ntheta_c spread across A/B/C: {100*theta_spread:.4f}% "
          f"(scaling family holds if ~0)")

    # profile collapse check (dimensionless profiles should be identical)
    xiA, thA = profiles["A"]
    max_prof_dev = max(
        float(np.max(np.abs(profiles[s][1] - thA))) for s in ("B", "C")
    )
    print(f"max |rho/rho0 profile difference| B,C vs A on common xi grid: "
          f"{max_prof_dev:.2e}")

    # --- Radius-discrepancy investigation ------------------------------------
    print("=" * 78)
    print("RADIUS DISCREPANCY INVESTIGATION (R comes out ~4.5% above Table 1):")
    print("Paper (rho0, M, R) triples are one exact scaled family "
          "(invariants below),")
    print("but NOT the Newtonian linear-EOS family:")
    for s, p in STARS.items():
        inv_m = p["M_msun"] * np.sqrt(p["rho0"] / 1e14)
        inv_r = p["R_km"] * np.sqrt(p["rho0"] / 1e14)
        rb = 3 * p["M_msun"] * MSUN / (4 * np.pi * (p["R_km"] * KM) ** 3) / p["rho0"]
        print(f"  {s}: M*sqrt(rho0_14)={inv_m:.4f}  R*sqrt(rho0_14)={inv_r:.4f} km"
              f"  rhobar/rho0={rb:.4f}  R_km=6*M/Msun={6*p['M_msun']:.1f}")
    print(f"  Newtonian model at matched M gives rhobar/rho0 = "
          f"{results['A']['rhobar']:.5f} (not 1.3351)\n"
          f"  -> Table-1 radii are NOMINAL: R km = 6 M/Msun exactly, i.e. "
          f"constant\n     compactness GM/(R c^2) = L0/6km = {L0/(6.0*KM):.4f} "
          f"for all three stars")
    print("  TOV (relativistic) check with the same EOS -- paper I states the "
          "masses are\n  the TOV maximum mass for each rho0 "
          "(Witten 1984 M_max ~ rho0^-1/2):")
    for s, p in STARS.items():
        th_m, R_m, M_m = tov_max_mass(p["rho0"])
        print(f"  {s}: TOV M_max = {M_m/MSUN:.4f} Msun (Table: {p['M_msun']}; "
              f"{100*(M_m/MSUN-p['M_msun'])/p['M_msun']:+.2f}%), "
              f"R(M_max) = {R_m/KM:.3f} km, theta_c = {th_m:.3f}")
    print("  => Table-1 masses = TOV M_max(rho0) (<0.1%); Table-1 radii match "
          "NEITHER the\n     TOV radius (~8.2/10.9/13.7 km) NOR the Newtonian "
          "radius (9.41/12.54/15.68 km).\n"
          "     They are round-number labels R = 6M. The Newtonian SPH star "
          "(paper I builds\n     it by damped relaxation of equal-mass "
          "particles, i.e. it settles to the\n     Newtonian equilibrium "
          "computed here) necessarily has R = 1.0452 * R_table,\n"
          "     theta_c = 1.4886 ('less than 3 rho0', paper I Sec. 9; TOV "
          "would be ~4.8-5).\n"
          "     CONCLUSION: match M (and rho0); accept R_eq = +4.52% vs the "
          "nominal R.\n"
          "     SPEC Sec. 3 documents exactly this (theta_c = 1.4886, "
          "rhobar/rho0 = 1.169,\n     R = 9.407/12.543/15.679 km): validate "
          "the relaxed SPH star against these\n     values, not against the "
          "nominal 9/12/15 km.")

    # --- Print check table ----------------------------------------------------
    print("=" * 78)
    print(f"SPEC number verification (flag threshold {FLAG_PCT}%):")
    print(f"{'quantity':<24} {'SPEC':>14} {'recomputed':>14} {'%dev':>9}  flag")
    n_flagged = 0
    worst = ("", 0.0)
    for label, sv, cv, pct, flagged in checks:
        mark = "  <-- FLAG" if flagged else ""
        if flagged:
            n_flagged += 1
        if pct > worst[1]:
            worst = (label, pct)
        print(f"{label:<24} {sv:>14.6e} {cv:>14.6e} {pct:>9.4f}{mark}")
    print(f"\n{n_flagged} of {len(checks)} SPEC numbers deviate by more "
          f"than {FLAG_PCT}%. Worst: {worst[0]} at {worst[1]:.4f}%.")
    print("Note: constants are exactly SPEC Sec. 1 (GM_sun fixed, "
          "Msun = GM_sun/G), so the\ncode units above are self-consistent "
          "with SPEC's L0/T0 by construction.")

    # --- JSON output ----------------------------------------------------------
    out = {
        "constants_cgs": {"GMsun": GMSUN, "G": G, "c": c, "Msun": MSUN},
        "code_units": {"L0_cm": L0, "T0_s": T0, "RHO_unit_cgs": RHO_U,
                       "note": ("Exactly SPEC.md Section 1: GM_sun = "
                                "1.32712440018e26 fixed, Msun = GM_sun/G; "
                                "L0 = GM_sun/c^2, T0 = L0/c.")},
        "eos": {"form": "P = c^2 (rho - rho0)/3 for rho > rho0, else 0",
                "K_cgs": K_EOS},
        "radius_note": (
            "Table-1 radii (9/12/15 km) are nominal labels: R km = 6 M/Msun "
            "(constant compactness). Masses equal the TOV maximum mass for "
            "each rho0 (paper I, Sec. 6; verified here to <0.1%). The "
            "Newtonian hydrostatic star with this EOS matched to M has "
            "R = 1.0452 * R_nominal and theta_c = 1.4886; that is the "
            "equilibrium the SPH star must relax to. Use R_km_computed, not "
            "R_km_target, when validating the relaxed SPH star."),
        "stars": {},
    }
    for name, p in STARS.items():
        r = results[name]
        xi, th = profiles[name]
        out["stars"][name] = {
            "rho0_cgs": p["rho0"],
            "rho0_code": p["rho0"] / RHO_U,
            "rho_c_cgs": r["rho_c"],
            "rho_c_code": r["rho_c"] / RHO_U,
            "M_msun": p["M_msun"],
            "R_km_target": p["R_km"],
            "R_km_computed": r["R_km"],
            "R_code_computed": r["R_km"] * KM / L0,
            "R_err_pct": r["err_pct"],
            "theta_c": r["theta_c"],
            "rhobar_over_rho0": r["rhobar"],
            "profile": {
                "xi": [round(float(x), 10) for x in xi],
                "rho_over_rho0": [round(float(t), 10) for t in th],
            },
        }
    path = os.path.join(build_dir, "star_params.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    print(f"\nWrote {path}")

    # Verdict: the solver is consistent if theta_c is shared across the family
    # and the three R errors are mutually identical (same dimensionless model).
    r_errs = [results[s]["err_pct"] for s in STARS]
    ok = (theta_spread < 1e-3
          and (max(r_errs) - min(r_errs)) < 0.05
          and n_flagged == 0)
    print(f"\nOVERALL: {'OK' if ok else 'PROBLEM'} "
          f"(R offset vs nominal Table-1 radii: {np.mean(r_errs):+.3f}%, "
          f"understood -- see investigation above)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
