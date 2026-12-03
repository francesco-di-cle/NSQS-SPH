"""
ejecta.py — mass budget of what does NOT fall into the black hole, split into
BOUND DISC and UNBOUND EJECTA (the two are disjoint here, unlike verify_run.py's
`disc_mass`, which is all surviving fluid outside r_acc and therefore CONTAINS
the unbound part; cf. REPORT.md Sec. 6d).

Partition of the surviving fluid (disjoint, sums to M_surviving):
    ejecta     : E_i > 0                       (unbound, whatever its radius)
    disc_bound : E_i <= 0 and s_i >  r_acc     (bound disc / tail)
    infall     : E_i <= 0 and s_i <= r_acc     (about to be absorbed; ~0 normally)

Unbound criterion, in the run's ACTUAL pseudo-potential (PW or KL):
    geodesic  (default, identical to verify_run.py):  E = 0.5|v|^2 + Phi_bh + Phi_self
    enthalpy  (thermal runs only):                    E + u
`enthalpy` is still a LOWER bound on the true Bernoulli criterion, which would add
P/rho on top; the spread between the two is the criterion systematic and is often
larger than the resolution error, so both are always reported.

BARYON NUMBER (SPEC Sec. 25, ROADMAP #7b/#13)
    Every mass here is also quoted in BARYONS, because baryon number is what
    survives to make r-process material and, unlike sum(m_i), it is not
    currency-mixed across species: sum(m_i) adds nuclear particles priced in
    rest mass to quark particles priced in energy. The two ledgers are reported
    side by side (`M_sph` and `N_B` / `M_B_mn`), never one alone, and the
    provenance of the invariant (`NB_source`) travels with them — a derived,
    drift-prone fallback is always labelled as such. See analysis/baryons.py.
    Skip it with --no-baryons.

Two health checks are printed because the final-snapshot number alone is not
trustworthy on its own:
  - QUANTIZATION: the ejecta is an integer number of equal-mass particles, so its
    resolution is m_particle and its counting error ~1/sqrt(n_ejecta);
  - PLATEAU: unbound mass keeps creeping up while the bound tail is still being
    accreted (the inner tail's self-gravity is what held the marginal particles).
    A run stopped before that saturates reports an ejecta that is too low.

CLI:
    python analysis/ejecta.py --run runs/MYRUN
    python analysis/ejecta.py --run runs/MYRUN --json
    python analysis/ejecta.py --run runs/NS30 --history 8      # denser plateau scan
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reader  # noqa: E402
import baryons  # noqa: E402  (the baryon ledger, SPEC Sec. 25)
from verify_run import self_potential  # noqa: E402  (same criterion, by construction)

MSUN_G = reader.MSUN_G


def jf(v):
    """JSON-safe float."""
    if v is None:
        return None
    v = float(v)
    return v if math.isfinite(v) else None


def budget(snap, pot_name, r_acc, led=None):
    """Mass budget of one snapshot. Returns a dict (all masses in Msun).

    With `led` (an analysis/baryons.BaryonLedger) every partition also carries
    its BARYON content: `N_B_*` (a count) beside `M_*` (an SPH parcel-weight
    sum). The two are reported together and never interchanged — for a mixed
    NS-QS run they are not proportional, which is the whole point.
    """
    out = {
        "t_code": float(snap.t), "t_ms": float(snap.t * reader.T0_MS),
        "N": int(snap.N), "M_BH": float(snap.M_BH),
        "M_surviving": 0.0, "N_B_surviving": None,
        "geodesic": {"M_ejecta": 0.0, "n_ejecta": 0, "M_disc_bound": 0.0,
                     "n_disc_bound": 0, "M_infall": 0.0, "n_infall": 0,
                     "v_inf_mean_c": None, "v_inf_max_c": None,
                     "E_kin_inf": 0.0,
                     # present even when there is nothing left, so consumers can
                     # index them unconditionally (a fully accreted merge run
                     # ends with N = 0 and used to KeyError here)
                     "N_B_ejecta": 0.0 if led is not None else None,
                     "N_B_disc_bound": 0.0 if led is not None else None,
                     "N_B_infall": 0.0 if led is not None else None},
        "enthalpy": None,
    }
    if snap.N == 0:
        out["N_B_surviving"] = 0.0 if led is not None else None
        out["M_B_mn_surviving"] = 0.0 if led is not None else None
        return out

    s = snap.s_bh()
    e = (0.5 * (snap.vx ** 2 + snap.vy ** 2 + snap.vz ** 2)
         + reader.pseudo_potential(pot_name)(s, snap.M_BH)
         + self_potential(snap.x, snap.y, snap.z, snap.m))
    out["M_surviving"] = float(snap.m.sum())

    # baryon weight per particle (code mass), and the count it corresponds to
    mB = k_nb = None
    if led is not None:
        mB = np.nan_to_num(led.mB_for(snap), nan=0.0)
        k_nb = baryons.MEV_PER_CODE_MASS / led.mN
        out["N_B_surviving"] = float(mB.sum()) * k_nb
        out["M_B_mn_surviving"] = float(mB.sum())

    def nb(mask):
        return float(mB[mask].sum()) * k_nb if mB is not None else None

    def nb_gap(mask):
        """The SUBSET's own nb_gap, not the run's.

        nb_gap is declared the error bar on every baryon number, and it is not
        uniform across the fluid: the ejecta of an NS-QS merger is almost
        entirely CONVERTED material, whose gap is the conversion step (+0.18 on
        the shipped example) rather than the global mix (+0.079). Quoting
        N_B_ejecta beside the global figure understates its own error bar by
        ~30%, so each partition carries its own (review 2026-07-27).
        """
        if led is None or not np.any(mask):
            return None
        r = baryons.report(snap, led, mask=mask, want_thermal=False)
        return r.get("nb_gap")

    def split(energy, tag):
        ub = energy > 0.0
        far = s > r_acc
        d = {
            "M_ejecta": float(snap.m[ub].sum()), "n_ejecta": int(ub.sum()),
            "M_disc_bound": float(snap.m[~ub & far].sum()),
            "n_disc_bound": int((~ub & far).sum()),
            "M_infall": float(snap.m[~ub & ~far].sum()),
            "n_infall": int((~ub & ~far).sum()),
            "v_inf_mean_c": None, "v_inf_max_c": None, "E_kin_inf": 0.0,
            # ROADMAP #13: the ejecta budget quoted in what actually survives
            # to make r-process material.
            "N_B_ejecta": nb(ub), "N_B_disc_bound": nb(~ub & far),
            "N_B_infall": nb(~ub & ~far),
            # each partition's OWN error bar, per SPEC Sec. 25.4
            "nb_gap_ejecta": nb_gap(ub),
            "nb_gap_disc_bound": nb_gap(~ub & far),
            "nb_gap_infall": nb_gap(~ub & ~far),
            "nb_gap_note": "nb_gap of THIS partition, not of the run: the "
                           "ejecta is compositionally biased (mostly converted "
                           "material on a burning run), so the global figure "
                           "understates its error bar",
        }
        if np.any(ub):
            # velocity at infinity of the unbound set: 0.5 v_inf^2 = E
            vinf = np.sqrt(2.0 * energy[ub])
            mu = snap.m[ub]
            d["v_inf_mean_c"] = float((mu * vinf).sum() / mu.sum())
            d["v_inf_max_c"] = float(vinf.max())
            d["E_kin_inf"] = float((mu * energy[ub]).sum())
            if mB is not None and mB[ub].sum() > 0:
                # baryon-weighted, because it is baryons that are being launched
                d["v_inf_mean_baryon_weighted_c"] = float(
                    (mB[ub] * vinf).sum() / mB[ub].sum())
        out[tag] = d

    split(e, "geodesic")
    if snap.u is not None:
        split(e + snap.u, "enthalpy")

    # per-origin-star breakdown (v4 binary snapshots only)
    if snap.star is not None and snap.nstar > 1:
        ub = e > 0.0
        out["ejecta_by_star"] = {
            int(k): jf(snap.m[ub & (snap.star == k)].sum())
            for k in np.unique(snap.star)
        }
        if mB is not None:
            out["ejecta_N_B_by_star"] = {
                int(k): jf(nb(ub & (snap.star == k)))
                for k in np.unique(snap.star)}

    # per-MATERIAL breakdown of the ejecta: the mutable `spec` tag, so this is
    # what conversion changes, and it is the split that must be quoted in
    # baryons rather than in mass (the two species price mass differently).
    if snap.spec is not None:
        ub = e > 0.0
        out["ejecta_by_material"] = {
            int(k): jf(snap.m[ub & (snap.spec == k)].sum())
            for k in np.unique(snap.spec)}
        if mB is not None:
            out["ejecta_N_B_by_material"] = {
                int(k): jf(nb(ub & (snap.spec == k)))
                for k in np.unique(snap.spec)}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True, help="run directory, e.g. runs/MYRUN")
    ap.add_argument("--history", type=int, default=4,
                    help="snapshots sampled over the run's last half for the "
                         "plateau check (0 disables; default 4)")
    ap.add_argument("--json", action="store_true", help="emit JSON instead of a table")
    ap.add_argument("--indent", type=int, default=2)
    ap.add_argument("--no-baryons", action="store_true",
                    help="skip the baryon ledger (SPEC Sec. 25) and report only "
                         "the SPH parcel-weight sum. Off by default because "
                         "sum(m_i) alone is currency-mixed across species")
    args = ap.parse_args(argv)

    rundir = args.run
    info = reader.read_run_info(rundir)
    name = reader.run_name(rundir, info)
    pot = str(reader.get_param(info, "pot", "potential", default="pw"))
    racc_mult = reader.run_racc_mult(rundir, info)
    diag = reader.read_diag(rundir)
    snaps = reader.find_snapshots(rundir)
    if not snaps:
        raise SystemExit(f"no snapshots in {rundir}")

    fin = reader.read_snapshot(snaps[-1])
    r_acc = racc_mult * fin.r_g

    m_fluid0 = float(diag.col("M_fluid", "mfluid")[0])
    # A `sph_newtonian binary` run has no black hole at all, so diag.csv has no M_BH column
    # (SPEC Sec. 23.1). Before this, that raised a KeyError and the tool was
    # simply unusable on the very runs whose ejecta is quoted in baryons
    # (ROADMAP #13). Treat the hole as absent rather than missing: M_BH = 0,
    # r_acc = 0, and the accretion rows below are all zero by construction.
    has_bh = (bool(fin.flags & 1) if fin.version >= 4
              else diag.has("M_BH", "mbh"))
    m_bh0 = float(diag.col("M_BH", "mbh", default=0.0)[0]) if has_bh else 0.0
    n0 = int(round(float(diag.col("N_alive", "nalive")[0])))
    m_part = m_fluid0 / n0 if n0 else float("nan")

    # The baryon ledger. Loading it warns (on stderr) whenever the invariant had
    # to be derived rather than read, so a drift-prone number can never be
    # mistaken for the stored one.
    led = None
    if not args.no_baryons:
        try:
            led = baryons.load(rundir, info)
        except SystemExit as exc:            # no star sidecar: mass-only, said so
            print(f"note: baryon ledger unavailable ({exc}); reporting the SPH "
                  f"parcel-weight sum only, which is currency-mixed across "
                  f"species if this run has two.", file=sys.stderr)

    b = budget(fin, pot, r_acc, led)
    m_acc = float(fin.M_BH) - m_bh0

    # --- plateau check ------------------------------------------------------
    hist = []
    if args.history > 0 and len(snaps) > 1:
        lo = len(snaps) // 2
        idx = np.unique(np.linspace(lo, len(snaps) - 1, args.history).astype(int))
        for i in idx:
            sn = reader.read_snapshot(snaps[int(i)])
            hb = budget(sn, pot, r_acc, led)
            hist.append({"t_code": hb["t_code"], "t_ms": hb["t_ms"], "N": hb["N"],
                         "M_surviving": hb["M_surviving"],
                         "M_ejecta": hb["geodesic"]["M_ejecta"],
                         "n_ejecta": hb["geodesic"]["n_ejecta"],
                         "M_disc_bound": hb["geodesic"]["M_disc_bound"],
                         "N_B_ejecta": hb["geodesic"]["N_B_ejecta"]})

    g = b["geodesic"]
    n_ej = g["n_ejecta"]
    plateau = None
    if len(hist) >= 2 and hist[-1]["M_ejecta"] > 0:
        span = hist[-1]["t_code"] - hist[0]["t_code"]
        growth = (hist[-1]["M_ejecta"] - hist[0]["M_ejecta"]) / hist[-1]["M_ejecta"]
        plateau = {"t_span_code": jf(span), "rel_growth_over_span": jf(growth),
                   "converged_pct5": bool(abs(growth) < 0.05)}

    out = {
        "run": name,
        "rundir": os.path.abspath(rundir),
        "potential": pot,
        "racc_mult_rg": jf(racc_mult),
        "r_acc_code": jf(r_acc),
        "criterion_note": "geodesic = verify_run.py; enthalpy = lower bound on Bernoulli",
        "M_fluid_initial": jf(m_fluid0),
        "N_initial": n0,
        "m_particle": jf(m_part),
        "M_accreted": jf(m_acc),
        "accretion_completeness": jf(m_acc / m_fluid0 if m_fluid0 else None),
        "final": b,
        "quantization": {
            "m_particle": jf(m_part),
            "n_ejecta": n_ej,
            "mass_resolution_pct_of_ejecta": jf(100.0 * m_part / g["M_ejecta"])
            if g["M_ejecta"] > 0 else None,
            "counting_error_pct": jf(100.0 / math.sqrt(n_ej)) if n_ej else None,
        },
        "plateau": plateau,
        "history": hist,
    }

    if led is not None:
        rep = baryons.report(fin, led)
        out["baryons"] = {
            "NB_source": rep["NB_source"],
            "NB_provenance_note": rep["NB_provenance_note"],
            "NB_derived_and_drift_prone": rep["NB_derived_and_drift_prone"],
            "NB_warnings": led.warnings,
            "mN_MeV": rep["mN_MeV"],
            "N_B_surviving": rep["N_B"],
            "M_B_mn_surviving": rep["M_B_mn"],
            "M_sph_surviving": rep["M_sph"],
            "M_sph_note": rep["M_sph_note"],
            "M_B_mn_note": rep["M_B_mn_note"],
            "N_B_ejecta": g["N_B_ejecta"],
            "N_B_disc_bound": g["N_B_disc_bound"],
            "N_B_by_spec": rep["N_B_by_spec"],
            "f_B_conv": rep["f_B_conv"],
            "f_M_conv": rep["f_M_conv"],
            "f_note": rep["f_note"],
            "EA_bar_MeV": rep["EA_bar_MeV"],
            "E_chem": rep["E_chem"],
            "nb_gap": rep["nb_gap"],
            "nb_gap_note": rep["nb_gap_note"],
        }
        out["gravitational_mass"] = baryons.gravitational_mass_block(info)

    if args.json:
        print(json.dumps(out, indent=args.indent))
        return 0

    # --- human-readable -----------------------------------------------------
    # Two ledgers, side by side, always: M_sph (the SPH parcel-weight sum) and
    # N_B (the baryon count). They are NOT proportional on a mixed run.
    wide = led is not None

    def row(label, m, n=None, nB=None):
        pct = 100.0 * m / m_fluid0 if m_fluid0 else 0.0
        cnt = f"{n:8d}" if n is not None else " " * 8
        bar = ""
        if wide:
            bar = (f" {nB:11.4e}" if nB is not None else " " * 12)
        print(f"  {label:<22s} {m:12.6f} {m * MSUN_G:11.3e} {pct:7.3f}%"
              f"{bar} {cnt}")

    print(f"run {name}   [{os.path.abspath(rundir)}]")
    print(f"potential {pot}   r_acc = {racc_mult} r_g = {r_acc:.3f} code   "
          f"t_final = {b['t_code']:.1f} code = {b['t_ms']:.4f} ms")
    print(f"N_initial {n0}   m_particle = {m_part:.4e} Msun")
    if wide:
        print(f"baryon invariant: {led.source} (m_n = {led.mN:.4f} MeV)"
              + ("   *** DERIVED FROM AN EVOLVED STATE: DRIFT-PRONE ***"
                 if led.drift_prone else ""))
    print()
    hdr = f"  {'component':<22s} {'M_sph [Msun]':>12s} {'g':>11s} {'% star':>8s}"
    if wide:
        hdr += f" {'N_B':>11s}"
    print(hdr + f" {'N':>8s}")
    print("  " + "-" * (64 + (12 if wide else 0)))
    row("accreted by BH", m_acc)
    row("surviving fluid", b["M_surviving"], b["N"], b["N_B_surviving"])
    print("  " + "-" * (64 + (12 if wide else 0)))
    row("  bound disc/tail", g["M_disc_bound"], g["n_disc_bound"],
        g["N_B_disc_bound"])
    row("  EJECTA (unbound)", g["M_ejecta"], g["n_ejecta"], g["N_B_ejecta"])
    if g["n_infall"]:
        row("  inside r_acc", g["M_infall"], g["n_infall"], g["N_B_infall"])
    print("  " + "-" * (64 + (12 if wide else 0)))
    if wide:
        print("  M_sph = sum(m_i): rest mass for pp/poly, an energy-equivalent "
              "parcel weight for\n  quark/qm -- NOT additive across species and "
              "NOT a gravitational mass. N_B is the\n  conserved quantity and is "
              "what survives to make r-process material (ROADMAP #13).")
    if g["v_inf_mean_c"] is not None:
        print(f"  ejecta v_inf: mean {g['v_inf_mean_c']:.4f} c   "
              f"max {g['v_inf_max_c']:.4f} c   E_kin(inf) {g['E_kin_inf']:.4e} code")

    if b["enthalpy"] is not None:
        h = b["enthalpy"]
        f = h["M_ejecta"] / g["M_ejecta"] if g["M_ejecta"] > 0 else float("inf")
        print(f"\n  criterion systematic (thermal run):")
        print(f"    geodesic  {g['M_ejecta']:.6f} Msun ({g['n_ejecta']} part.)"
              f"   disc {g['M_disc_bound']:.6f}")
        print(f"    +internal {h['M_ejecta']:.6f} Msun ({h['n_ejecta']} part.)"
              f"   disc {h['M_disc_bound']:.6f}"
              + (f"   -> x{f:.2f}" if math.isfinite(f) else ""))
        print("    (the latter is still a LOWER bound on full Bernoulli: P/rho not added)")

    if led is not None:
        rep = out["baryons"]
        print(f"\n  BARYON LEDGER (SPEC Sec. 25)")
        print(f"    surviving  N_B = {rep['N_B_surviving']:.6e} baryons  "
              f"(M_B_mn = {rep['M_B_mn_surviving']:.5f} Msun, "
              f"M_sph = {rep['M_sph_surviving']:.5f} Msun)")
        if rep["N_B_ejecta"] is not None:
            fb = (rep["N_B_ejecta"] / rep["N_B_surviving"]
                  if rep["N_B_surviving"] else 0.0)
            fm = (g["M_ejecta"] / b["M_surviving"]) if b["M_surviving"] else 0.0
            gej = g.get("nb_gap_ejecta")
            print(f"    EJECTA     N_B = {rep['N_B_ejecta']:.6e} baryons  "
                  f"({100 * fb:.3f}% of surviving baryons, vs "
                  f"{100 * fm:.3f}% by M_sph)"
                  + (f"   [its OWN nb_gap {100 * gej:+.2f}%]"
                     if gej is not None else ""))
        if b.get("ejecta_N_B_by_material"):
            names = {i: m.name for i, m in enumerate(led.mats)}
            bits = ["%s %.4e" % (names.get(k, "tag %d" % k), v)
                    for k, v in sorted(b["ejecta_N_B_by_material"].items())
                    if v is not None]
            print(f"    ejecta by material (baryons): " + "   ".join(bits))
        if rep["f_B_conv"] is not None:
            print(f"    converted  f_B = {rep['f_B_conv']:.4f}   vs   "
                  f"f_M = {rep['f_M_conv']:.4f}   ({rep['f_note']})")
        if rep["EA_bar_MeV"] is not None:
            print(f"    E/A of the surviving fluid = {rep['EA_bar_MeV']:.2f} MeV "
                  f"(cold, baryon-averaged);  E_chem = {rep['E_chem']:.5f} "
                  f"Msun c^2")
        if rep["nb_gap"] is not None:
            print(f"    nb_gap = {100 * rep['nb_gap']:+.2f}% over the whole "
                  f"fluid -- the gap between the EOS's own n_B(rho_i)V_i and "
                  f"the invariant. On a burning run it is a STEP injected at "
                  f"conversion (SPEC Sec. 24.1), not compression.")
            print(f"    This ledger does NOT show that the code conserves "
                  f"baryon number: sum N_B,i is\n    constant because it is a "
                  f"CONSTANT ARRAY, not because the hydrodynamics respects it.")
        gm = out["gravitational_mass"]
        # The two sinks, kept apart. "No energy leaves" was false: the GW
        # radiation-reaction drag is modelled and removes orbital energy.
        print(f"    gravitational mass (SPEC Sec. 25.6): NOT unchanged. The "
              f"modelled GW radiation-reaction")
        if gm["gw_drag_energy_removed_Msun"] is not None:
            print(f"    drag removed "
                  f"{gm['gw_drag_energy_removed_Msun']:.6g} Msun c^2, so "
                  f"M_grav fell by that much. What is NOT\n    modelled is "
                  f"neutrino escape (neutrino_losses_modelled: 0).")
        else:
            print(f"    drag work is not recorded in this run's run_info "
                  f"(pre-dates the key), which is NOT\n    the same as zero. "
                  f"What is NOT modelled is neutrino escape.")
        if gm["M_grav_deficit_if_all_release_radiated_Msun"] is not None:
            print(f"    counterfactual: it would lose a FURTHER "
                  f"{gm['M_grav_deficit_if_all_release_radiated_Msun']:.5f} Msun "
                  f"if the ENTIRE retained\n    release escaped as neutrinos -- "
                  f"a STRICT UPPER BOUND, twice over.")

    if n_ej:
        print(f"\n  quantization: {n_ej} particles -> mass resolution "
              f"{100.0 * m_part / g['M_ejecta']:.2f}% of the ejecta, "
              f"counting error ~{100.0 / math.sqrt(n_ej):.1f}%")
    else:
        # covers both a surviving-but-fully-bound remnant and total accretion
        # (N_final = 0): either way the ejecta is only bounded from above, and
        # the bound tightens as 1/N -- that is the honest result, not "zero".
        print(f"\n  quantization: ZERO unbound particles -> ejecta only bounded, "
              f"M_ej < m_particle = {m_part:.3e} Msun (tightens as 1/N)")

    if hist:
        print(f"\n  plateau check (last half of the run):")
        print(f"    {'t_code':>9s} {'t_ms':>8s} {'N':>7s} {'M_surv':>10s} "
              f"{'M_ejecta':>10s} {'n_ej':>6s} {'M_disc':>10s}")
        for hrow in hist:
            print(f"    {hrow['t_code']:9.1f} {hrow['t_ms']:8.4f} {hrow['N']:7d} "
                  f"{hrow['M_surviving']:10.6f} {hrow['M_ejecta']:10.6f} "
                  f"{hrow['n_ejecta']:6d} {hrow['M_disc_bound']:10.6f}")
        if plateau:
            v = "CONVERGED" if plateau["converged_pct5"] else "NOT CONVERGED"
            print(f"    ejecta growth over the last {plateau['t_span_code']:.0f} "
                  f"code units: {100 * plateau['rel_growth_over_span']:+.1f}%  "
                  f"-> {v} (5% threshold)")
            if not plateau["converged_pct5"]:
                print("    the run stopped before the ejecta saturated: this number "
                      "is a LOWER bound.\n    Rerun with a larger --tmax before "
                      "comparing across resolutions.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
