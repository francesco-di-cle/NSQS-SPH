"""
verify_run.py — machine-readable verdict per run (SPEC Sec. 14). Emits JSON.

Reports:
- accretion completeness: fraction of initial fluid mass inside the BH at end;
- time of last accretion (code and ms);
- disc mass: fluid with s > r_acc in the final snapshot;
- unbound mass: E_i = 0.5|v_i|^2 + Phi_pseudo(s_i) + Phi_self,i > 0, with
  Phi_pseudo the run's ACTUAL pseudo-potential (PW or KL, not -M/s) and
  Phi_self,i the direct-sum fluid potential (-sum_j m_j/r_ij, O(N^2), per the
  Sec.-5 diagnostic convention);
- GW shutoff sharpness: max|A_plus| in the 0.05 ms AFTER the last accretion
  divided by max|A_plus| in the 0.1 ms BEFORE it (small ratio = sharp shutoff);
- the BARYON LEDGER (SPEC Sec. 25): N_B beside M_sph, the converted baryon
  fraction beside the converted mass fraction, the baryon-averaged E/A and the
  chemical reservoir E_chem, plus `nb_gap` and `NB_source`. Both ledgers are
  emitted together and neither is emitted alone: sum(m_i) is currency-mixed
  across species (rest mass for pp/poly, energy-equivalent for quark/qm) and is
  conserved by construction, so on its own it cannot report on the conversion.
  With a black hole present the conserved quantity is N_B(alive) + N_B(accreted),
  not N_B(alive): the hole eats particles and the ledger books their invariant
  into the diag column `N_B_acc`. Both are emitted, plus the closure error;
  reporting the surviving sum alone showed a correct B30 run as a 51% breach.
  Also emitted: `gravitational_mass`, which keeps the TWO SINKS APART. The GW
  radiation-reaction drag is MODELLED and does remove energy, so M_grav falls in
  this code by `gw_drag_energy_removed_Msun`; what is absent is the NEUTRINO
  channel, reported only as an explicit counterfactual. Suppress with
  --no-baryons.

CLI: python analysis/verify_run.py --run runs/B30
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


def self_potential(x, y, z, m, chunk=512):
    """Phi_self,i = -sum_{j != i} m_j / r_ij (direct sum, chunked O(N^2))."""
    n = m.size
    phi = np.zeros(n)
    for a in range(0, n, chunk):
        b = min(a + chunk, n)
        r2 = (x[a:b, None] - x[None, :]) ** 2
        r2 += (y[a:b, None] - y[None, :]) ** 2
        r2 += (z[a:b, None] - z[None, :]) ** 2
        r = np.sqrt(r2)
        r[np.arange(a, b) - a, np.arange(a, b)] = np.inf  # exclude self
        phi[a:b] = -(m[None, :] / r).sum(axis=1)
    return phi


def jf(v):
    """JSON-safe float."""
    if v is None:
        return None
    v = float(v)
    return v if math.isfinite(v) else None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True)
    ap.add_argument("--indent", type=int, default=2)
    ap.add_argument("--no-baryons", action="store_true",
                    help="omit the baryon ledger (SPEC Sec. 25) and report only "
                         "the SPH parcel-weight sum")
    args = ap.parse_args(argv)
    rundir = args.run

    info = reader.read_run_info(rundir)
    name = reader.run_name(rundir, info)
    diag = reader.read_diag(rundir)
    acc = reader.read_accretion(rundir)
    pot_name = str(reader.get_param(info, "pot", "potential", default="pw"))
    racc_mult = reader.run_racc_mult(rundir, info)
    t_f = reader.run_tf(rundir, info)

    snaps = reader.find_snapshots(rundir)
    if not snaps:
        raise SystemExit(f"no snapshots in {rundir}")
    fin = reader.read_snapshot(snaps[-1])

    # --- initial state (first diag row) ------------------------------------
    # A `sph_newtonian binary` run has no black hole, so diag.csv carries no M_BH column
    # (SPEC Sec. 23.1) and this used to raise a KeyError, making the tool
    # unusable on exactly the runs the baryon ledger below is for. Treat the
    # hole as ABSENT (M_BH = 0, no accretion) rather than as missing data.
    has_bh_diag = diag.has("M_BH", "mbh")
    m_bh0 = float(diag.col("M_BH", "mbh")[0]) if has_bh_diag else 0.0
    m_fluid0 = float(diag.col("M_fluid", "mfluid")[0])
    m_bh_end = float(diag.col("M_BH", "mbh")[-1]) if has_bh_diag else 0.0
    n_alive_end = int(round(float(diag.col("N_alive", "nalive")[-1])))
    t_end = float(diag.col("t")[-1])

    completeness = (m_bh_end - m_bh0) / m_fluid0 if m_fluid0 > 0 else None

    # --- last accretion -----------------------------------------------------
    t_last = float(acc.col("t").max()) if acc.nrows else None
    accreted_mass = float(acc.col("m").sum()) if acc.nrows else 0.0

    # --- final snapshot: disc mass, unbound mass ----------------------------
    r_acc = racc_mult * fin.r_g
    disc_mass = 0.0
    unbound_mass = 0.0
    n_unbound = 0
    surviving_mass = float(fin.m.sum()) if fin.N else 0.0
    if fin.N:
        s = fin.s_bh()
        disc_mass = float(fin.m[s > r_acc].sum())
        phi_bh = reader.pseudo_potential(pot_name)(s, fin.M_BH)
        phi_self = self_potential(fin.x, fin.y, fin.z, fin.m)
        v2 = fin.vx**2 + fin.vy**2 + fin.vz**2
        e = 0.5 * v2 + phi_bh + phi_self
        ub = e > 0.0
        unbound_mass = float(fin.m[ub].sum())
        n_unbound = int(np.count_nonzero(ub))

    # --- GW shutoff sharpness ----------------------------------------------
    shutoff = {"ratio": None, "max_before": None, "max_after": None,
               "window_before_ms": 0.1, "window_after_ms": 0.05}
    if t_last is not None:
        t_ms = reader.t_code_to_ms(diag.col("t"))
        a_plus = np.abs(diag.col("A_plus", "aplus"))
        tl_ms = t_last * reader.T0_MS
        before = (t_ms >= tl_ms - 0.1) & (t_ms <= tl_ms)
        after = (t_ms > tl_ms) & (t_ms <= tl_ms + 0.05)
        mb = float(a_plus[before].max()) if np.any(before) else None
        ma = float(a_plus[after].max()) if np.any(after) else None
        shutoff["max_before"] = jf(mb)
        shutoff["max_after"] = jf(ma)
        if mb and ma is not None and mb > 0:
            shutoff["ratio"] = jf(ma / mb)

    # --- verdict against SPEC Sec. 15 (where computable) --------------------
    checks = {
        "a_completeness_ge_0.999": (completeness is not None
                                    and completeness >= 0.999),
        "b_zero_survivors": (fin.N == 0 and n_alive_end == 0),
        "d_shutoff_drop_gt_10x": (shutoff["ratio"] is not None
                                  and shutoff["ratio"] < 0.1),
    }
    if t_f is not None and t_last is not None:
        checks["c_complete_before_1.2_tf"] = bool(t_last < 1.2 * t_f)

    out = {
        "run": name,
        "rundir": os.path.abspath(rundir),
        "potential": pot_name,
        "racc_mult_rg": jf(racc_mult),
        "t_end_code": jf(t_end),
        "t_end_ms": jf(t_end * reader.T0_MS),
        "M_BH_initial": jf(m_bh0),
        "M_BH_final": jf(m_bh_end),
        "M_fluid_initial": jf(m_fluid0),
        "accretion_completeness": jf(completeness),
        "accreted_mass_csv": jf(accreted_mass),
        "n_accretion_events": int(acc.nrows),
        "t_last_accretion_code": jf(t_last),
        "t_last_accretion_ms": jf(t_last * reader.T0_MS
                                  if t_last is not None else None),
        "final_snapshot": os.path.basename(fin.path),
        "final_N_alive": int(fin.N),
        "surviving_mass": jf(surviving_mass),
        "disc_mass": jf(disc_mass),
        "unbound_mass": jf(unbound_mass),
        "n_unbound": n_unbound,
        "gw_shutoff": shutoff,
        "checks": checks,
    }

    # --- the baryon ledger (SPEC Sec. 25) -----------------------------------
    # Appended LAST so every pre-existing key keeps its position and value; a
    # consumer that ignores the new keys sees an unchanged document.
    if not args.no_baryons:
        try:
            import baryons                              # noqa: E402
            led = baryons.load(rundir, info)
        except SystemExit as exc:
            out["baryons"] = {
                "available": False,
                "reason": str(exc),
                "note": "without it only sum(m_i) is reported, which is "
                        "currency-mixed across species on a mixed pair"}
        else:
            rep = baryons.report(fin, led)
            snaps0 = reader.read_snapshot(snaps[0])
            rep0 = baryons.report(snaps0, led)
            out["baryons"] = {
                "available": True,
                "NB_source": rep["NB_source"],
                "NB_provenance_note": rep["NB_provenance_note"],
                "NB_derived_and_drift_prone": rep["NB_derived_and_drift_prone"],
                "NB_warnings": led.warnings,
                "mN_MeV": rep["mN_MeV"],
                # the two ledgers, side by side and never one alone
                "N_B_final": jf(rep["N_B"]),
                "N_B_initial": jf(rep0["N_B"]),
                # ALIVE-only. It legitimately falls when a BH accretes, so it
                # is explicitly named and is NOT the conservation test.
                "N_B_alive_relative_change": jf(
                    (rep["N_B"] - rep0["N_B"]) / rep0["N_B"]
                    if rep0["N_B"] else None),
                "N_B_absent_from_fluid":
                    jf(rep.get("N_B_absent_from_fluid")),
                # already a COUNT in diag.csv, not a code mass
                "N_B_accreted_from_diag_baryons":
                    jf(baryons._diag_N_B_acc(rundir)),
                "N_B_alive_plus_absent":
                    jf(rep.get("N_B_alive_plus_absent")),
                # THE conservation number: alive + absent against t = 0.
                "N_B_closure_relative_error": jf(
                    ((rep.get("N_B_alive_plus_absent") or rep["N_B"])
                     - rep0["N_B"]) / rep0["N_B"] if rep0["N_B"] else None),
                "N_B_conservation_note":
                    "N_B_closure_relative_error is the conservation test; "
                    "N_B_alive_relative_change is NOT, because a black hole "
                    "removes live particles and the ledger books their "
                    "baryons into N_B_acc rather than deleting them",
                "M_B_mn_final": jf(rep["M_B_mn"]),
                "M_sph_final": jf(rep["M_sph"]),
                "M_sph_note": rep["M_sph_note"],
                "M_B_mn_note": rep["M_B_mn_note"],
                # SPEC Sec. 25.7 -- the absolute-scale (TOV) correction. For a
                # pure rest-mass-kind run M_B_mn IS M_sph by an identity, so
                # the pair is one number twice; THIS is the quantity that
                # exceeds the mass sum, and it is a property of the modelled
                # relativistic star, not of the fluid the code evolves.
                "M_B_mn_equals_M_sph_identically": bool(
                    rep["M_sph"] > 0
                    and abs(rep["M_B_mn"] / rep["M_sph"] - 1.0) < 1e-12),
                "N_B_tov_object": jf(rep.get("N_B_tov_object")),
                "M_B_tov_object": jf(rep.get("M_B_tov_object")),
                "NB_tov_scale_effective": jf(rep.get("NB_tov_scale_effective")),
                "N_B_tov_note": rep.get("N_B_tov_note"),
                "N_B_by_spec": {str(k): jf(v)
                                for k, v in rep["N_B_by_spec"].items()},
                "M_sph_by_spec": {str(k): jf(v)
                                  for k, v in rep["M_sph_by_spec"].items()},
                # conversion, in both currencies
                "N_B_conv": jf(rep["N_B_conv"]),
                "f_B_conv": jf(rep["f_B_conv"]),
                "f_M_conv": jf(rep["f_M_conv"]),
                "f_note": rep["f_note"],
                # what actually moves
                "EA_bar_MeV_initial": jf(rep0["EA_bar_MeV"]),
                "EA_bar_MeV_final": jf(rep["EA_bar_MeV"]),
                "EA_bar_note": rep["EA_bar_note"],
                # the fall, split: conversion vs PdV at frozen species
                "EA_bar_frozen_species_MeV_final":
                    jf(rep.get("EA_bar_frozen_species_MeV")),
                "EA_fall_from_conversion_MeV": jf(
                    (rep["EA_bar_frozen_species_MeV"] - rep["EA_bar_MeV"])
                    if rep.get("EA_bar_frozen_species_MeV") is not None
                    and rep.get("EA_bar_MeV") is not None else None),
                "EA_fall_from_state_change_MeV": jf(
                    (rep0["EA_bar_MeV"] - rep["EA_bar_frozen_species_MeV"])
                    if rep.get("EA_bar_frozen_species_MeV") is not None
                    and rep0.get("EA_bar_MeV") is not None else None),
                "EA_fall_note": rep.get("EA_bar_frozen_species_note"),
                "E_th_per_baryon_MeV_final": jf(rep["E_th_per_baryon_MeV"]),
                "energy_split": {k: (jf(v) if isinstance(v, (int, float))
                                     else v)
                                 for k, v in baryons.energy_split(
                                     rep0, rep, info, led).items()},
                # the honesty column
                "nb_gap": jf(rep["nb_gap"]),
                "nb_gap_max_abs": jf(rep["nb_gap_max_abs"]),
                "nb_gap_note": rep["nb_gap_note"],
                "NB_sub_surface_particles": rep["NB_sub_surface_particles"],
                "NB_sub_surface_massfrac": jf(rep["NB_sub_surface_massfrac"]),
            }
            out["gravitational_mass"] = baryons.gravitational_mass_block(info)
            # T25-b as a CHECK, not a printout. In binary mode N never changes,
            # so the sum over the frozen array must be BITWISE constant. With BH
            # accretion the ALIVE sum falls by design, and what must close is
            # alive + accreted -- which is now checked too, at the 1e-12 the
            # C++ CHECK uses, rather than being skipped as it was before.
            has_bh = bool(fin.flags & 1) if fin.version >= 4 else m_bh0 > 0
            if rep0["N_B"] > 0:
                if not has_bh:
                    d = abs(rep["N_B"] - rep0["N_B"]) / rep0["N_B"]
                    out["checks"]["e_N_B_constant_1e-13"] = bool(d <= 1e-13)
                else:
                    tot = rep.get("N_B_alive_plus_absent")
                    if tot is not None:
                        d = abs(tot - rep0["N_B"]) / rep0["N_B"]
                        out["checks"]["e_N_B_closure_with_accretion_1e-12"] = \
                            bool(d <= 1e-12)

    print(json.dumps(out, indent=args.indent))
    return 0


if __name__ == "__main__":
    sys.exit(main())
