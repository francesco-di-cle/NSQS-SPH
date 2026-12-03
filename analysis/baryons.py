"""
baryons.py — the BARYON LEDGER (ROADMAP #7b upgrade, SPEC Sec. 25), for every
analysis tool that reports a mass budget.

WHY THIS EXISTS
---------------
Strange-matter burning is a strong/weak process (d <-> s): BARYON NUMBER is
exactly conserved and the ENERGY PER BARYON falls (~940 MeV nuclear -> 796.74
MeV for the shipped ABPR quark star). What the tools report today is sum(m_i),
and `burn_step` never writes S.m — so that sum is a constant array sum,
conserved BY CONSTRUCTION, and says nothing at all about the process modelled.

WHAT m_i MEANS, PER EOS KIND (this is the root of the issue)
------------------------------------------------------------
SPH never stores rho: rho_i = sum_j m_j W_ij is rebuilt every force pass, so
m_i is by definition the weight whose kernel sum reconstructs whatever field
that EOS's `rho` argument denotes.

    sidecar "eos"   rho denotes        m_i is                  N_B,i from m_i
    pp / poly       REST-MASS density  rest mass = m_N N_B,i   m_i/m_N  EXACT
    quark / qm      ENERGY density     eps V/c^2 AT THE        m_i c^2 / (E/A)(rho)
                                       CONSTRUCTION STATE      density-DEPENDENT

So for pp/poly, sum(m_i) already IS an exact baryon ledger up to the constant
m_N, at every density, forever. For the quark kinds m_i is neither a rest mass
nor a reliable energy — it is fixed while eps*V is not, because compression does
PdV work. On the shipped preset-B bag parameters a fixed m_i corresponds to
13.7% fewer baryons at 1.4e15 g/cc than at the surface (E/A 829.20 -> 961.02).
The honest description there is: a conserved Lagrangian parcel weight with no
invariant physical name.

Consequently sum(m_i) on a MIXED run is not a physical quantity: it adds nuclear
particles priced in rest mass to quark particles priced in energy, and the
exchange rate is E/A — precisely what conversion changes. Two stars of equal SPH
mass do NOT hold equal baryon numbers: at 1.4 Msun each the ABPR quark star
holds 939.565/796.745 = 1.179x the baryons of the pp star.

THE INVARIANT
-------------
    N_B,i = n_B(rho_i) * V_i,   V_i = m_i / rho_i,   set ONCE, never recomputed.

V_i = m_i/rho_i is the right volume in BOTH conventions, and the reason is the
SPH partition of unity (sum_j (m_j/rho_j) W_ij = 1 identically), not the
interpretation of rho. Stored here as a baryon MASS in code units,

    mB_i = N_B,i * m_n     [Msun]

so it is O(1e-4) beside m_i and directly comparable. Counts follow from

    MEV_PER_CODE_MASS = RHO_TO_MEV * 1e39 * L0_cm^3 = 1.1154161351872925e60
                        MeV per Msun     (1.4 Msun of nucleons = 1.662026e57 baryons)

PROVENANCE, AND THE FALLBACK (this module is the READER, not the setter)
------------------------------------------------------------------------
The invariant belongs to star construction, where the star is cold and n_B(rho)
carries no u_th ambiguity. src/main.cpp sets it there and carries it in the
snapshot itself (v5 = v4 + m_n in the header + mB[N] at the end), so this module
looks for it in two places only:

  1. the per-particle `mB` array in the snapshot (v5). The run's own NB_source
     string is then reported verbatim from run_info.json -- "star_file",
     "derived_at_load" or "derived_at_load_from_evolved_state" -- so the C++
     provenance is not overwritten by a second guess here.
  2. DERIVED from the run's first snapshot, then FROZEN, for every pre-ledger
     run: NB_source "derived_at_load" (header t == 0) or
     "derived_at_load_from_evolved_state" (header t > 0).

Case 2 is graded because the two cases are not equally bad. From a t == 0 star
the only discrepancy against construction is h re-adaptation between star mode's
last density pass and the run's first; d ln(E/A)/d ln rho ~ 0.12 for the bag
EOS, so 1% in rho moves N_B by 0.12%, and for pp/poly it is EXACTLY ZERO.
From an evolved snapshot the fallback eats the full documented ~14% compression
drift, and every baryon figure in that run is drift-prone. Both warn; the second
warns loudly. Neither is ever silent, and the value is FROZEN either way —
recomputing per snapshot would reintroduce exactly the drift the invariant
exists to delete.

WHAT THE LEDGER CAN AND CANNOT CLAIM
------------------------------------
CAN: sum N_B,i is exactly constant; the exact baryon split between species,
hence a converted-BARYON fraction that is not currency-mixed (f_B = 0.459 vs
f_M = 0.500 for a fully converted 1.4+1.4 NS-QS pair); the baryon-weighted
release; and the magnitude — full conversion of a 1.4 Msun NS at ~155 MeV/baryon
is 0.23 Msun c^2 = 4.1e53 erg, 16.5% of its rest energy.

CANNOT — and this must be said in these words: **it does NOT show that the code
conserves baryon number.** sum N_B,i is constant BECAUSE IT IS A CONSTANT ARRAY,
not because the hydrodynamics respects it. The fluid the dynamics evolves has
EOS baryon density n_B(rho_i), whose volume integral drifts by up to ~14% under
compression for the quark kinds, and immediately after a flip the invariant and
n_B(rho_i)V_i disagree by 1-15% because m and rho did not change but the EOS
did. That gap is REPORTED as `nb_gap`, never hidden; publishing baryon numbers
without it would repeat the original error one level up. Only ROADMAP #8 (XCFC,
D = rho_rest W as a primary variable) removes it.

GRAVITATIONAL MASS: TWO SINKS, ONE MODELLED (SPEC Sec. 25.6). There are no
NEUTRINO losses anywhere in this code, so the conversion release itself stays in
the system -- it is not a sink, it moves energy from the chemical ledger into u.
But energy DOES leave: the GW radiation-reaction drag (`rad_enabled`, diag column
`rad_on`) removes orbital energy until it switches off at contact, and merge mode
additionally moves mass-energy into the black hole. M_grav therefore falls in
this code, by `gw_drag_energy_removed_Msun`, and it is reported as such. The
neutrino channel is reported as an explicit counterfactual, always adjacent to
the fact that it is one: `M_grav_deficit_if_all_release_radiated_Msun` = E_burn,
a STRICT UPPER BOUND twice over (the neutrino escape fraction is below 1, and
SPEC 24.8 already records the retained release as an upper bound).

THE THING THAT ACTUALLY MOVES
-----------------------------
If both ledgers are constant array sums, the RATIO of their sums is constant too
and reports nothing — two flat lines that look like a bug. What moves is the
SPLIT of energy at fixed baryon number:

    E_chem = sum_i N_B,i (E/A)^0_spec(i)   FALLS, stepwise, only at conversions
    E_burn                                 the DEPOSIT, sum m_i (u_new - u_old)
    E_int  = sum_i m_i u_i                 catches it

with total energy conserved throughout. One caveat that must not be glossed:
E_int is NOT "E_burn plus a constant" in a merger, because it also moves through
shock heating and PdV work, so only E_burn is attributable to the conversion —
`energy_split()` reports E_chem, E_burn and E_int separately and prints their
residual rather than pretending they balance. The residual itself is expected
and explained: E_chem is booked at the ZERO-PRESSURE Delta(E/A) (142.82
MeV/baryon for the shipped pair) while the code deposits the LOCAL,
matching-condition Delta(E/A) (~154 MeV/baryon mean for `--burn-match p`) and
additionally rebases the particle onto the product's cold curve.

Plus EA_bar_MeV, the baryon-averaged cold energy per baryon of the surviving
fluid, which is the single number that falls as the front runs.

CLI (a self-contained report for one run):
    python analysis/baryons.py --run runs/NSQS_vis
    python analysis/baryons.py --run runs/NSQS_vis --json
    python analysis/baryons.py --selftest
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
import temperature  # noqa: E402

# ---------------------------------------------------------------------------
# Constants — mirrored from src/main.cpp, not re-derived
# ---------------------------------------------------------------------------
HBARC_MEVFM = 197.3269804                 # MeV fm
MN_MEV_DEFAULT = 939.56542052             # main.cpp MN_MEV_DEFAULT (the neutron)
# code density unit -> MeV/fm^3 as an ENERGY density (main.cpp AL_RHO_TO_MEV)
RHO_TO_MEV = reader.RHO_U_CGS * reader.C_CGS ** 2 / (1.602176634e-6 * 1.0e39)
# 1 code mass unit (Msun) expressed in MeV. Cross-checked two ways in --selftest.
MEV_PER_CODE_MASS = RHO_TO_MEV * 1.0e39 * reader.L0_CM ** 3   # 1.1154161351872925e60

# Names the SPEC forbids, kept here so a reviewer can grep for them:
#   M_baryon (invites subtraction from M_sph), M_grav (undefined in this code),
#   "baryon mass conservation" (the code conserves an array, not baryons).


# ---------------------------------------------------------------------------
# Per-material EOS helpers (Python mirrors of EOS::nB_fm3 / EoverA_MeV)
# ---------------------------------------------------------------------------
def _qm_coeffs(eos):
    """(A4, A2, B) in MeV/fm^3 per MeV^n, from the four published parameters."""
    h3 = HBARC_MEVFM ** 3
    B = float(eos["qm_B14"]) ** 4 / h3
    A4 = (9.0 / (4.0 * math.pi ** 2)) * float(eos["qm_a4"]) / h3
    A2 = (3.0 / (4.0 * math.pi ** 2)) * (float(eos["qm_ms"]) ** 2
                                         - 4.0 * float(eos["qm_gap"]) ** 2) / h3
    return A4, A2, B


def _A4_free():
    """A4 of the FREE massless 3-flavour gas (main.cpp EOS::qm_A4_free)."""
    return (9.0 / (4.0 * math.pi ** 2)) / HBARC_MEVFM ** 3


class Material:
    """One species' EOS, wrapped so callers never branch on `eos` by hand.

    Built from a star sidecar dict (the same dicts temperature.load_run_eos_pair
    returns). Every method takes/returns CODE units except where a name says MeV.
    """

    def __init__(self, eos, mN=MN_MEV_DEFAULT):
        self.eos = dict(eos or {})
        self.kind = str(self.eos.get("eos", "quark"))
        self.mN = float(mN)
        self._ea0 = None                      # memoised zero-pressure E/A
        self.is_quark = self.kind in ("quark", "qm")
        if self.kind == "qm":
            self._A4, self._A2, self._B = _qm_coeffs(self.eos)
            if "qm_mu_surface" not in self.eos:
                # older sidecars did not record it: bisect P(mu) = 0 exactly as
                # qm_build does, rather than refusing
                lo, hi = 1.0, 1200.0
                for _ in range(200):
                    mid = 0.5 * (lo + hi)
                    x = mid * mid
                    if (self._A4 / 3.0) * x * x - self._A2 * x - self._B < 0.0:
                        lo = mid
                    else:
                        hi = mid
                self.eos["qm_mu_surface"] = 0.5 * (lo + hi)
            self._rho_s = float(temperature.qm_surface_rho_code(self.eos))
        elif self.kind == "quark":
            self._rho_s = float(self.eos.get("rho0") or 0.0)
        else:
            self._rho_s = 0.0

    # -- names -------------------------------------------------------------
    @property
    def name(self):
        return {"pp": "nuclear matter", "poly": "polytropic matter",
                "quark": "quark matter", "qm": "quark matter"}.get(
                    self.kind, self.kind)

    def surface_rho_code(self):
        """Density at which P = 0. Zero for the gravitationally bound kinds."""
        return self._rho_s

    # -- baryon density ----------------------------------------------------
    def nB_fm3(self, rho_code):
        """n_B [fm^-3]; 0 at and below the surface, exactly as EOS::nB_fm3."""
        rho = np.asarray(rho_code, dtype=float)
        if self.kind == "quark":
            r0 = self._rho_s
            if not (r0 > 0.0):
                return np.zeros_like(rho)
            A4f = _A4_free()
            epsq = (rho - 0.25 * r0) * RHO_TO_MEV
            mu = np.where(epsq > 0.0, np.maximum(epsq, 0.0) / A4f, 0.0) ** 0.25
            n = (4.0 / 9.0) * A4f * mu ** 3
            return np.where(rho > r0, n, 0.0)
        if self.kind == "qm":
            x = self._mu2(rho * RHO_TO_MEV)
            mu = np.sqrt(np.maximum(x, 0.0))
            n = (4.0 / 9.0) * self._A4 * x * mu - (2.0 / 3.0) * self._A2 * mu
            return np.where((rho > self._rho_s) & (n > 0.0), n, 0.0)
        # rest-mass convention: rho = m_B n_B, by the definition of the convention
        return np.maximum(rho, 0.0) * RHO_TO_MEV / self.mN

    def _mu2(self, eps_mev):
        disc = self._A2 ** 2 + 4.0 * self._A4 * (eps_mev - self._B)
        return np.where(disc > 0.0,
                        (self._A2 + np.sqrt(np.maximum(disc, 0.0)))
                        / (2.0 * self._A4), 0.0)

    # -- energy per baryon -------------------------------------------------
    def EoverA_MeV(self, rho_code):
        """COLD energy per baryon [MeV] at density rho.

        Quark kinds: eps/n_B, with eps = rho c^2 the code variable itself.
        Rest-mass kinds: m_N (1 + u_cold(rho)) — rest mass plus the cold
        compression energy the EOS integrates. This is EXACTLY the `EA_n` that
        src/main.cpp's burn_step computes for the consumed side, so the release
        this module predicts and the one the code deposits are the same object.
        """
        rho = np.asarray(rho_code, dtype=float)
        if not self.is_quark:
            return self.mN * (1.0 + temperature.u_cold_code(rho, self.eos))
        out = self._ea_raw(rho)
        bad = ~(out > 0.0)
        # at/below the surface the EOS gives n_B = 0; the physical limit there is
        # the zero-pressure value (see mB_derived). Guarded, because the RHS is
        # evaluated even for an empty mask and would recurse.
        if np.any(bad):
            out[bad] = self.EoverA_zeroP_MeV()
        return out

    def _ea_raw(self, rho):
        """eps/n_B with NO surface fallback: 0 where the EOS gives n_B = 0."""
        n = self.nB_fm3(rho)
        out = np.zeros(np.shape(rho), dtype=float)
        ok = n > 0.0
        out[ok] = np.asarray(rho, dtype=float)[ok] * RHO_TO_MEV / n[ok]
        return out

    def EoverA_zeroP_MeV(self):
        """E/A at P = 0 — the Witten criterion value, and the per-species
        constant E_chem is booked against."""
        if not self.is_quark:
            return self.mN
        if getattr(self, "_ea0", None) is not None:
            return self._ea0
        if self.kind == "qm" and "qm_EoverA_MeV" in self.eos:
            # the C++ already solved it and wrote it to the sidecar; use its
            # number rather than a second copy of the inversion
            self._ea0 = float(self.eos["qm_EoverA_MeV"])
            return self._ea0
        s = self._rho_s
        if not (s > 0.0):
            self._ea0 = self.mN
            return self._ea0
        v = float(self._ea_raw(np.array([s * (1.0 + 1e-7)]))[0])
        self._ea0 = v if v > 0.0 else self.mN
        return self._ea0

    # -- the invariant, derived ---------------------------------------------
    def mB_derived(self, m_code, rho_code):
        """Baryon weight mB = N_B m_n [Msun] from (m, rho). Returns
        (mB, n_sub_surface, mass_sub_surface).

        pp/poly: mB == m exactly, at any density, for all time — the identity
        the whole design rests on (validated at 1e-15 by --selftest).

        quark/qm: mB = m c^2 m_n / (E/A)(rho), which is algebraically identical
        to n_B(rho) * (m/rho) * m_n but is written this way because it is the
        form that stays finite. Particles at or below the surface would enter
        the ledger with n_B = 0 and their baryons would silently VANISH; a
        relaxed SPH quark star really does have such particles, so they take the
        zero-pressure limit, which is the correct limit for matter at P = 0,
        and are counted.
        """
        m = np.asarray(m_code, dtype=float)
        rho = np.asarray(rho_code, dtype=float)
        if not self.is_quark:
            return m.copy(), 0, 0.0
        sub = rho <= self._rho_s
        ea = np.where(sub, self.EoverA_zeroP_MeV(), 1.0)
        live = ~sub
        if np.any(live):
            n = self.nB_fm3(rho[live])
            bad = ~(n > 0.0)
            ea_live = np.empty(n.shape)
            ea_live[~bad] = rho[live][~bad] * RHO_TO_MEV / n[~bad]
            ea_live[bad] = self.EoverA_zeroP_MeV()
            ea[live] = ea_live
        return (m * self.mN / ea, int(sub.sum()), float(m[sub].sum()))


def materials_for_run(rundir, mN=MN_MEV_DEFAULT):
    """[Material] in `spec` tag order, from the star sidecars."""
    eoslist, _ = temperature.load_run_eos_pair(rundir)
    return [Material(e, mN) for e in eoslist]


def tov_scales_for_run(rundir):
    """[NB_tov_scale] per star, from the sidecars; None where not recorded.

    SPEC Sec. 25.7. `--tov-match` matches sum(m_i) to the TOV GRAVITATIONAL
    mass, so the Newtonian star this code evolves holds fewer baryons than the
    star it imitates -- by the gravitational binding energy, measured 10.4% for
    the shipped SLy 1.4 and 13.3% for the ABPR 1.4. The factor is written into
    the star sidecar by `star --baryons` and is an ABSOLUTE-SCALE correction
    only: it is applied to nothing, and no ratio moves.
    """
    try:
        eoslist, _ = temperature.load_run_eos_pair(rundir)
    except SystemExit:
        return []
    out = []
    for e in eoslist:
        s = e.get("NB_tov_scale") if isinstance(e, dict) else None
        out.append(float(s) if s else None)
    return out


# ---------------------------------------------------------------------------
# The ledger
# ---------------------------------------------------------------------------
class BaryonLedger:
    """The frozen per-particle invariant for one run, keyed by particle id.

    `mB` is a baryon MASS in code units (N_B * m_n). It is set once and never
    recomputed — that is the entire point of the item, so this class has no
    method that updates it.
    """

    def __init__(self, ids, mB, spec0, mats, source, mN=MN_MEV_DEFAULT,
                 warnings=(), sub_surface=(0, 0.0), t_ref=0.0,
                 burn_to=1, burn_from=0, tov_scales=()):
        # SPEC Sec. 25.7, one per ORIGIN star (snap.star), not per material:
        # the correction belongs to the star's TOV solve, and it does not
        # change when a particle converts.
        self.tov_scales = list(tov_scales)
        self.mats = list(mats)
        self.mN = float(mN)
        self.source = source
        self.warnings = list(warnings)
        self.sub_surface_n, self.sub_surface_mass = sub_surface
        self.t_ref = float(t_ref)
        self.burn_to, self.burn_from = int(burn_to), int(burn_from)
        ids = np.asarray(ids, dtype=np.int64)
        self._lo = int(ids.min()) if ids.size else 0
        span = (int(ids.max()) - self._lo + 1) if ids.size else 0
        self._mB = np.full(span, np.nan)
        self._spec0 = np.full(span, 255, dtype=np.uint8)
        self._mB[ids - self._lo] = np.asarray(mB, dtype=float)
        if spec0 is not None:
            self._spec0[ids - self._lo] = np.asarray(spec0, dtype=np.uint8)
        self.N0 = int(ids.size)
        self.mB_total0 = float(np.nansum(mB))

    # -- lookups -----------------------------------------------------------
    def _index(self, ids):
        idx = np.asarray(ids, dtype=np.int64) - self._lo
        ok = (idx >= 0) & (idx < self._mB.size)
        return idx, ok

    def mB_for(self, snap):
        """mB aligned with snap.id; NaN for ids the ledger has never seen."""
        idx, ok = self._index(snap.id)
        out = np.full(snap.N, np.nan)
        out[ok] = self._mB[idx[ok]]
        return out

    def spec0_for(self, snap):
        """The t=0 material tag aligned with snap.id (255 = unknown)."""
        idx, ok = self._index(snap.id)
        out = np.full(snap.N, 255, dtype=np.uint8)
        out[ok] = self._spec0[idx[ok]]
        return out

    @property
    def derived(self):
        return self.source.startswith("derived")

    @property
    def drift_prone(self):
        """True when the invariant was recovered from an EVOLVED state, so every
        baryon figure in the run carries the documented ~14% compression drift."""
        return self.source == "derived_at_load_from_evolved_state"

    def provenance_note(self):
        return {
            "star_file": "set at STAR CONSTRUCTION (cold, so n_B(rho) carries no "
                         "u_th ambiguity) and carried in the v5 snapshot",
            "star_construction": "set at STAR CONSTRUCTION and read from the "
                                 "star file itself",
            "derived_at_load": "DERIVED from a t = 0 state and frozen, because no "
                               "invariant was stored at construction. Exact for "
                               "pp/poly; for quark kinds it differs from "
                               "construction only by h re-adaptation "
                               "(d ln(E/A)/d ln rho ~ 0.12, so 1% in rho moves "
                               "N_B by 0.12%)",
            "derived_at_load_from_evolved_state":
                "DERIVED from an EVOLVED, compressed state and frozen, because no "
                "invariant was stored: every baryon figure here is drift-prone at "
                "the documented ~14% level for quark matter",
        }.get(self.source, self.source)


def _derive(snap, mats, mN):
    """(mB, n_sub_surface, mass_sub_surface, n_unknown_tag) for one snapshot.

    `n_unknown_tag` is returned rather than swallowed: a `spec` byte outside the
    sidecar list gets priced in SPH MASS, which is the right answer only for the
    rest-mass kinds and is silently ~15% wrong for the quark kinds. The caller
    turns a non-zero count into a warning (review 2026-07-27).
    """
    mB = np.zeros(snap.N)
    nsub, msub = 0, 0.0
    spec = snap.spec if snap.spec is not None else np.zeros(snap.N, dtype=np.uint8)
    for k, mat in enumerate(mats):
        sel = spec == k
        if not np.any(sel):
            continue
        b, ns, ms = mat.mB_derived(snap.m[sel], snap.rho[sel])
        mB[sel] = b
        nsub += ns
        msub += ms
    unknown = ~np.isin(spec, np.arange(len(mats)))
    n_unknown = int(unknown.sum())
    if n_unknown:                           # tag outside the sidecar list
        mB[unknown] = snap.m[unknown]
    return mB, nsub, msub, n_unknown


def load(rundir, info=None, mats=None, mN=None, quiet=False):
    """Build the run's BaryonLedger, warning (never silently) on the fallback.

    Reads only the run's FIRST snapshot; the invariant is constant, so one file
    at t = 0 describes the array for the whole run and analysis joins on `id`.
    """
    info = reader.read_run_info(rundir) if info is None else info
    burn_to = int(reader.get_param(info, "burn_to_spec", default=1) or 0)
    burn_from = int(reader.get_param(info, "burn_from_spec", default=0) or 0)

    snaps = reader.find_snapshots(rundir)
    if not snaps:
        raise SystemExit(f"no snapshots in {rundir}")
    s0 = reader.read_snapshot(snaps[0])
    spec0 = s0.spec if s0.spec is not None else np.zeros(s0.N, dtype=np.uint8)
    warn = []

    # m_n, in order of authority: the caller, the v5 snapshot's own header (the
    # value mB is actually expressed in), run_info, then the default. Reading it
    # off the file matters: --burn-mN moves it, and using the wrong one would
    # rescale every baryon COUNT while leaving mB untouched.
    if mN is None:
        mN = s0.mB_mn if s0.mB_mn else float(reader.get_param(
            info, "mN_MeV", "burn_mN_MeV", default=MN_MEV_DEFAULT))
    if mats is None:
        mats = materials_for_run(rundir, mN)

    # 1. carried by the snapshot itself (v5, SPEC Sec. 25). The run's own
    #    NB_source is reported verbatim rather than re-guessed here: the C++ knows
    #    whether it read the star file or had to derive at load, and overwriting
    #    that with "read from a snapshot" would launder a drift-prone value.
    mB = getattr(s0, "mB", None)
    if mB is not None and np.all(np.isfinite(mB)) and np.all(mB > 0.0):
        src = str(reader.get_param(info, "NB_source", default="") or "star_file")
        if src not in ("star_file", "star_construction", "derived_at_load",
                       "derived_at_load_from_evolved_state"):
            src = "star_file"
        led = BaryonLedger(s0.id, mB, spec0, mats, src, mN, warn,
                           (0, 0.0), s0.t, burn_to, burn_from,
                           tov_scales_for_run(rundir))
        if led.drift_prone:
            warn.append(
                "the run itself recorded NB_source = "
                "derived_at_load_from_evolved_state: the invariant was derived "
                "from a COMPRESSED state, so every baryon number here is "
                "drift-prone at the documented ~14% level for quark matter.")
            if not quiet:
                print(f"[baryons] WARNING: {warn[-1]}", file=sys.stderr)
        return led

    # 2. derive and FREEZE — graded warning
    mB, nsub, msub, n_unknown = _derive(s0, mats, mN)
    evolved = s0.t > 0.0
    source = ("derived_at_load_from_evolved_state" if evolved
              else "derived_at_load")
    # Distinguish "no array" from "array present but rejected". The old message
    # said "this run's snapshots are v5, so they carry no mB array; v5 does",
    # which is nonsense on a v5 file whose invariant failed validation.
    if getattr(s0, "mB", None) is not None:
        warn.append(
            "this run's first snapshot IS v5 and DOES carry an mB array, but "
            "the array was REJECTED as invalid (entries that are not finite "
            "and >= 0). The invariant below was derived from rho instead, and "
            "the file should be treated as corrupt.")
    if n_unknown:
        warn.append(
            f"{n_unknown} particles carry a `spec` tag outside the run's "
            f"material list, so no EOS describes them: they were priced in SPH "
            f"MASS (mB = m), which is exact only for the rest-mass kinds and "
            f"is wrong by the binding energy (~15%) for quark matter. Check "
            f"that both star sidecars are present.")
    if evolved:
        warn.append(
            f"NO STORED BARYON INVARIANT and the first snapshot is EVOLVED "
            f"(t = {s0.t:.4g} code): N_B was DERIVED from a compressed state and "
            f"frozen there. Every baryon number below is DRIFT-PRONE at the "
            f"documented ~14% level for quark matter. Re-run with --baryons on a "
            f"current binary (which writes a v5 snapshot carrying the invariant "
            f"from star construction) before quoting these.")
    else:
        warn.append(
            f"no USABLE stored baryon invariant ("
            + (f"this run's snapshots are v{s0.version}, so they carry no mB "
               f"array; v5 does"
               if getattr(s0, "mB", None) is None
               else f"the v{s0.version} mB array was rejected as invalid")
            + f"): N_B was DERIVED from the "
            f"run's first snapshot at "
            f"t = {s0.t:g} and frozen. Exact for pp/poly; for quark matter it "
            f"differs from the construction value only by h re-adaptation "
            f"(d ln(E/A)/d ln rho ~ 0.12, so 1% in rho moves N_B by 0.12%).")
    if nsub:
        warn.append(
            f"{nsub} particles ({100.0 * msub / max(float(s0.m.sum()), 1e-300):.2f}% "
            f"of the SPH mass) sit at or below the quark surface, where the EOS "
            f"gives n_B = 0; they took the zero-pressure E/A floor instead of "
            f"vanishing from the ledger.")
    if not quiet:
        for w in warn:
            print(f"[baryons] WARNING: {w}", file=sys.stderr)
    return BaryonLedger(s0.id, mB, spec0, mats, source, mN, warn, (nsub, msub),
                        s0.t, burn_to, burn_from, tov_scales_for_run(rundir))


# ---------------------------------------------------------------------------
# Per-snapshot report
# ---------------------------------------------------------------------------
def _cold_EA(snap, led, spec_override=None):
    """Per-particle cold E/A [MeV], dispatched on the CURRENT material tag.

    Dispatch is on the MUTABLE `spec`, not on the origin star: after a flip the
    particle's energy per baryon is the PRODUCT's, which is the whole point.
    `spec_override` (the t=0 tags) gives the frozen-species counterfactual that
    separates conversion from PdV.
    """
    tags = snap.spec if spec_override is None else spec_override
    if len(led.mats) == 1 or tags is None:
        return led.mats[0].EoverA_MeV(snap.rho)
    out = np.full(snap.N, np.nan)
    for k, mat in enumerate(led.mats):
        sel = tags == k
        if np.any(sel):
            out[sel] = mat.EoverA_MeV(snap.rho[sel])
    return out


def _derived_mB(snap, led):
    """n_B(rho_i) V_i m_n — what the DYNAMICS' EOS thinks the baryon content is."""
    spec = snap.spec if snap.spec is not None else np.zeros(snap.N, dtype=np.uint8)
    out = np.zeros(snap.N)
    for k, mat in enumerate(led.mats):
        sel = spec == k
        if np.any(sel):
            out[sel] = mat.mB_derived(snap.m[sel], snap.rho[sel])[0]
    return out


def report(snap, led, mask=None, want_thermal=True):
    """The full ledger for one snapshot (optionally one subset of it).

    Every key is named per SPEC Sec. 25.4: nothing is called "mass" without
    saying which mass, and nothing is called "gravitational".
    """
    if mask is None:
        mask = np.ones(snap.N, dtype=bool)
    mask = np.asarray(mask, dtype=bool)
    mB = led.mB_for(snap)
    spec = snap.spec if snap.spec is not None else np.zeros(snap.N, dtype=np.uint8)
    spec0 = led.spec0_for(snap)

    sel = mask & np.isfinite(mB)
    n_orphan = int((mask & ~np.isfinite(mB)).sum())
    mB_sel = mB[sel]
    m_sel = snap.m[sel]
    mB_tot = float(mB_sel.sum())
    m_tot = float(m_sel.sum())

    out = {
        "NB_source": led.source,
        "NB_provenance_note": led.provenance_note(),
        "NB_derived_and_drift_prone": bool(led.drift_prone),
        "mN_MeV": led.mN,
        "n_orphan_ids": n_orphan,
        # --- the two ledgers, side by side ---------------------------------
        "N_B": mB_tot * MEV_PER_CODE_MASS / led.mN,
        "M_B_mn": mB_tot,        # = N_B * m_n; a RELABELLING of the count
        "M_sph": m_tot,          # = sum m_i; NOT additive across species
        "M_sph_note": "sum(m_i): rest mass for pp/poly, an energy-equivalent "
                      "parcel weight for quark/qm, therefore NOT additive across "
                      "species and NOT a gravitational mass",
        "M_B_mn_note": "N_B expressed in mass units via m_n. A relabelling of the "
                       "count, not an independently conserved mass: M_B_mn - M_sph "
                       "is binding energy, not error",
    }

    # --- baryons that are no longer in the fluid ---------------------------
    # A merge run's black hole EATS particles, and the ledger books their
    # invariant into N_B_acc rather than deleting it (src/main.cpp, accrete()).
    # Reporting only the surviving sum therefore shows a huge apparent "drift"
    # -- 51% on a B30 run -- and reads as a violation of the conservation law
    # this module exists to state. What closes is ALIVE + ABSENT, so both are
    # emitted here and neither is emitted alone (SPEC Sec. 25.4).
    if mask.all():
        absent = max(led.mB_total0 - mB_tot, 0.0)
        out["N_B_absent_from_fluid"] = absent * MEV_PER_CODE_MASS / led.mN
        out["N_B_initial_total"] = led.mB_total0 * MEV_PER_CODE_MASS / led.mN
        out["N_B_alive_plus_absent"] = ((mB_tot + absent)
                                        * MEV_PER_CODE_MASS / led.mN)
        out["N_B_absent_note"] = (
            "baryons carried out of the fluid by particles that no longer "
            "exist -- in merge mode, absorbed by the black hole (diag column "
            "N_B_acc). N_B alone is NOT the conserved quantity when a hole is "
            "present; N_B + N_B_absent_from_fluid is")

    # --- SPEC Sec. 25.7: the absolute-scale (TOV) correction ---------------
    # N_B above counts the baryons of the NEWTONIAN fluid this code evolves.
    # With --tov-match that fluid's mass sum was matched to the TOV
    # GRAVITATIONAL mass, so it holds fewer baryons than the star it imitates,
    # by the gravitational binding energy. The correction is per ORIGIN STAR
    # and is reported, never applied: applying it would break the release
    # identity (the deposit is set by the fluid's own m/m_n) and would give the
    # extra baryons no inertia, since binding energy does not gravitate in
    # Newtonian gravity. M_B > M_grav is an ADM statement -- ROADMAP #8.
    scales = [s for s in led.tov_scales if s]
    out["NB_tov_scales_by_star"] = list(led.tov_scales)
    if scales:
        star = getattr(snap, "star", None)
        sc = np.ones(snap.N)
        if star is not None and len(led.tov_scales) > 1:
            for k, s in enumerate(led.tov_scales):
                if s:
                    sc[star == k] = float(s)
        else:
            sc[:] = float(scales[0])
        out["N_B_tov_object"] = (float((mB[sel] * sc[sel]).sum())
                                 * MEV_PER_CODE_MASS / led.mN)
        out["M_B_tov_object"] = float((mB[sel] * sc[sel]).sum())
        out["NB_tov_scale_effective"] = (out["N_B_tov_object"] / out["N_B"]
                                         if out["N_B"] > 0 else None)
        out["N_B_tov_note"] = (
            "the baryon count of the RELATIVISTIC star this Newtonian model "
            "imitates. --tov-match matches sum(m_i) to the TOV GRAVITATIONAL "
            "mass, so N_B undercounts it by the gravitational binding energy "
            "(10.4% for the shipped SLy 1.4, 13.3% for the ABPR 1.4). REPORTED, "
            "NEVER APPLIED: the invariant stays consistent with the fluid the "
            "code evolves, and no ratio depends on this factor")
    else:
        out["N_B_tov_object"] = out["M_B_tov_object"] = None
        out["NB_tov_scale_effective"] = None
        out["N_B_tov_note"] = (
            "not available: the star sidecars carry no NB_tov_scale, so this "
            "run's stars were either not --tov-match'ed or were built before "
            "`star --baryons` recorded the factor. N_B is then the Newtonian "
            "fluid's own count and, for a TOV-matched star, a ~10% LOWER BOUND "
            "on the modelled object's")

    # --- per-species split ------------------------------------------------
    by_spec_NB, by_spec_M = {}, {}
    for k in range(max(len(led.mats), int(spec.max()) + 1 if snap.N else 1)):
        s = sel & (spec == k)
        if not np.any(s):
            continue
        by_spec_NB[int(k)] = float(mB[s].sum()) * MEV_PER_CODE_MASS / led.mN
        by_spec_M[int(k)] = float(snap.m[s].sum())
    out["N_B_by_spec"] = by_spec_NB
    out["M_sph_by_spec"] = by_spec_M

    # --- conversion: what actually FLIPPED since t = 0 ---------------------
    conv = sel & (spec != spec0) & (spec0 != 255)
    out["N_B_conv"] = float(mB[conv].sum()) * MEV_PER_CODE_MASS / led.mN
    out["M_conv"] = float(snap.m[conv].sum())
    out["n_conv"] = int(conv.sum())
    out["f_B_conv"] = (out["N_B_conv"] / out["N_B"]) if out["N_B"] > 0 else None
    out["f_M_conv"] = (out["M_conv"] / m_tot) if m_tot > 0 else None
    out["f_note"] = ("f_M is currency-mixed across species (it adds rest masses "
                     "to energy-equivalents); f_B is not. They differ by design")

    # --- the thing that actually moves ------------------------------------
    ea0 = np.array([m.EoverA_zeroP_MeV() for m in led.mats] or [led.mN])
    ea0_i = ea0[np.clip(spec, 0, ea0.size - 1)]
    out["E_chem"] = float((mB[sel] * ea0_i[sel]).sum()) / led.mN
    out["E_chem_note"] = ("sum_i N_B,i (E/A)^0_spec(i), the zero-pressure "
                          "rest/chemical reservoir [Msun c^2]. Changes ONLY when "
                          "a particle converts. THIS is the ledger that falls")
    eacold = _cold_EA(snap, led)
    good = sel & np.isfinite(eacold)
    out["EA_bar_MeV"] = (float((mB[good] * eacold[good]).sum() / mB[good].sum())
                         if np.any(good) and mB[good].sum() > 0 else None)
    out["EA_bar_note"] = ("baryon-averaged COLD energy per baryon of the "
                          "surviving fluid; the thermal addition is reported "
                          "separately so the fall and the rise cannot cancel "
                          "inside one number. Its FALL over a run is NOT all "
                          "release -- see EA_bar_frozen_species_MeV")
    # The cold-E/A fall has two components and only one of them is the
    # conversion. Re-evaluating at the CURRENT rho with each particle's t = 0
    # species isolates the PdV/state-change part of the expanding remnant,
    # which is not a release: measured at ~15% of the total fall on the shipped
    # NS-QS example, so reading the whole fall as conversion over-states it.
    eafr = _cold_EA(snap, led, spec_override=spec0)
    goodf = sel & np.isfinite(eafr)
    out["EA_bar_frozen_species_MeV"] = (
        float((mB[goodf] * eafr[goodf]).sum() / mB[goodf].sum())
        if np.any(goodf) and mB[goodf].sum() > 0 else None)
    out["EA_bar_frozen_species_note"] = (
        "EA_bar recomputed at the CURRENT rho with each particle's t=0 "
        "species. EA_bar_frozen - EA_bar is the CONVERSION-attributable part "
        "of the fall; EA_bar(0) - EA_bar_frozen is pure state change (PdV)")
    for k in by_spec_NB:
        g = good & (spec == k)
        if np.any(g) and mB[g].sum() > 0:
            out.setdefault("EA_bar_by_spec_MeV", {})[int(k)] = \
                float((mB[g] * eacold[g]).sum() / mB[g].sum())

    # thermal energy per baryon (the ledger that catches the release)
    out["E_th"] = out["E_th_per_baryon_MeV"] = None
    if want_thermal and snap.u is not None:
        uth = np.zeros(snap.N)
        for k, mat in enumerate(led.mats):
            s = spec == k
            if np.any(s):
                uth[s] = np.maximum(
                    snap.u[s] - temperature.u_cold_code(snap.rho[s], mat.eos), 0.0)
        out["E_th"] = float((snap.m[sel] * uth[sel]).sum())
        if mB_tot > 0:
            # E_th [Msun c^2] * MEV_PER_CODE_MASS / N_B, and N_B = mB_tot *
            # MEV_PER_CODE_MASS / m_n, so the conversion factor cancels exactly.
            out["E_th_per_baryon_MeV"] = float(out["E_th"] * led.mN / mB_tot)
        out["E_int"] = float((snap.m[sel] * snap.u[sel]).sum())

    # --- the honesty column ------------------------------------------------
    mBd = _derived_mB(snap, led)
    dsel = sel & (mBd > 0)
    if np.any(dsel) and mB[dsel].sum() > 0:
        out["nb_gap"] = float(mBd[dsel].sum() / mB[dsel].sum() - 1.0)
        with np.errstate(invalid="ignore", divide="ignore"):
            per = mBd[dsel] / mB[dsel] - 1.0
        out["nb_gap_max_abs"] = float(np.abs(per).max())
    else:
        out["nb_gap"] = out["nb_gap_max_abs"] = None
    out["nb_gap_note"] = (
        "sum n_B(rho_i)V_i / sum N_B,i - 1: the gap between what the dynamics' "
        "EOS thinks the baryon content is and what the invariant says. EXACTLY "
        "0 for pp/poly. On a BURNING run it is dominated by a STEP injected at "
        "conversion -- the density-convention reinterpretation of SPEC Sec. "
        "24.1, since m and rho do not change at the flip but the EOS does -- "
        "and NOT by compression: measured on the shipped NS-QS example, "
        "converted material contributes ~98.6% of the gap and compression of "
        "never-converted quark matter ~1.4%. Compression alone is the separate, "
        "here-small term (a quark-on-quark run with 15.7% converted ends at "
        "nb_gap = +0.001), and it is the one that reaches the O(10-15%) quoted "
        "as an EOS-level statement over rho0 -> 1.4e15 g/cc. No choice of "
        "invariant removes either term; only ROADMAP #8 does. The ledger does "
        "NOT show that the code conserves baryon number -- sum N_B,i is "
        "constant because it is a constant array. Quote this with every "
        "baryon number, and quote the SUBSET's own gap with a subset's count")
    out["NB_sub_surface_particles"] = led.sub_surface_n
    out["NB_sub_surface_massfrac"] = (led.sub_surface_mass / m_tot
                                      if m_tot > 0 else None)
    return out


def energy_split(rep0, rep_t, info, led=None):
    """The triple that is the physical result: flat baryons, falling chemical
    energy, rising thermal energy — plus the residual, printed rather than hidden.

    E_chem falls by exactly sum_conv N_B,i Delta(E/A)^0, i.e. the ZERO-PRESSURE
    difference (939.565 -> 796.74 for the shipped pair, 142.82 MeV/baryon). The
    code's deposit E_burn uses the LOCAL, matching-condition-dependent
    Delta(E/A) (~154 MeV/baryon mean for `--burn-match p`) and additionally
    rebases the particle onto the product's cold curve. The two are therefore
    NOT equal and the difference is accounted for here.

    E_int is quoted but is NOT "E_burn plus a constant": in a merger it also
    moves through shock heating and PdV work, so only the deposit is attributable
    to burning. That is why the residual is reported against E_burn, which src/
    main.cpp accumulates as sum m_i (u_new - u_old) at the flips themselves.
    """
    d_chem = rep_t["E_chem"] - rep0["E_chem"]
    e_burn = reader.get_param(info, "E_burn", "eburn", default=None)
    e_burn = float(e_burn) if e_burn is not None else None
    n_conv = rep_t["N_B_conv"]
    out = {
        "E_chem_initial": rep0["E_chem"],
        "E_chem_now": rep_t["E_chem"],
        "dE_chem": d_chem,
        "dE_chem_per_converted_baryon_MeV":
            (-d_chem * MEV_PER_CODE_MASS / n_conv) if n_conv > 0 else None,
        "E_burn_deposited": e_burn,
        "E_int_now": rep_t.get("E_int"),
        "dE_int": ((rep_t.get("E_int") - rep0.get("E_int"))
                   if rep_t.get("E_int") is not None
                   and rep0.get("E_int") is not None else None),
        "residual_dE_chem_plus_E_burn":
            (d_chem + e_burn) if e_burn is not None else None,
        "residual_note":
            "E_chem uses the ZERO-PRESSURE Delta(E/A); the deposit uses the "
            "local matching-condition Delta(E/A) plus a rebasing onto the "
            "product's cold curve (SPEC 24.3 measures that term at -0.00985 "
            "at 2k). A non-zero residual here is that difference, not an error",
        "E_int_note":
            "E_int also moves through shock heating and PdV work in a merger; "
            "only E_burn is attributable to the conversion",
    }
    # dE_chem is NOT a chemical change when a black hole is present: it falls
    # because particles LEFT, not because anything converted. Saying so is the
    # difference between a diagnostic and a 1 Msun c^2 fiction on a run in
    # which nothing burned.
    n_acc = reader.get_param(info, "n_accretion_events", "N_accreted",
                             default=None)
    absent = rep_t.get("N_B_absent_from_fluid") or 0.0
    if absent > 0 or (n_acc not in (None, 0, "0")):
        out["dE_chem_includes_accreted_baryons"] = 1
        out["dE_chem_note"] = (
            "this run has a black hole: dE_chem falls mostly because particles "
            "were ABSORBED, not because they converted. Compare it against "
            "N_B_absent_from_fluid before reading any of it as chemistry. On a "
            "run with N_B_conv = 0 the whole of dE_chem is accretion.")
    else:
        out["dE_chem_includes_accreted_baryons"] = 0
    # baryon-weighted mean release. For a rest-mass consumed side m_i/m_N = N_B,i
    # EXACTLY, so the mass-weighted mean the code records IS the baryon-weighted
    # one; it differs only for the quark-on-quark case (ROADMAP #7b0).
    dea = reader.get_param(info, "burn_dEA_mean_MeV", default=None)
    consumed_rest_mass = True
    if led is not None:
        k = led.burn_from
        if 0 <= k < len(led.mats):
            consumed_rest_mass = not led.mats[k].is_quark
    out["dEA_mean_baryon_MeV"] = (float(dea) if dea is not None
                                  and consumed_rest_mass else None)
    out["dEA_mean_mass_weighted_MeV"] = float(dea) if dea is not None else None
    out["dEA_mean_note"] = (
        "identical to the mass-weighted mean because the consumed side is a "
        "rest-mass kind (m_i/m_N = N_B,i exactly)" if consumed_rest_mass else
        "NOT available: the consumed side is a quark kind, where the local mass "
        "per baryon carries the compression drift, so the code's mass-weighted "
        "burn_dEA_mean_MeV is not the baryon-weighted mean (ROADMAP #7b0)")
    return out


def cross_check_diag(rundir, snap, rep, tol=2e-3):
    """Compare this module's numbers against src/main.cpp's own diag.csv columns.

    When a run is made with --baryons the C++ writes N_B, N_B_acc, EA_bar_MeV,
    E_chem, nb_gap and EA_th_MeV as the last diag columns (SPEC Sec. 25.4). They
    are computed from the SAME invariant but by an INDEPENDENT implementation of
    n_B and E/A, so agreeing to round-off is a real two-sided check on both. It
    is skipped silently on pre-ledger runs, which have no such columns.

    The comparison is at the diag row nearest the snapshot's time; diag is
    written far more often than snapshots, so the residual time offset is the
    dominant term for the state-dependent entries (EA_bar, nb_gap) and is
    reported so a mismatch cannot be blamed on the wrong thing.
    """
    try:
        diag = reader.read_diag(rundir)
    except (OSError, ValueError):
        return None
    if not diag.has("N_B") or diag.nrows == 0:
        return None
    t = diag.col("t")
    i = int(np.argmin(np.abs(t - snap.t)))
    out = {"diag_row": i, "diag_t": float(t[i]), "snap_t": float(snap.t),
           "dt": float(t[i] - snap.t), "fields": {}, "worst_rel": 0.0}
    # Per-field tolerances. EA_th is the one field that does NOT test this
    # module: it is u - u_cold, and temperature.u_cold_code integrates the cold
    # curve by Python quadrature while the C++ reads the AL_NU table -- a
    # documented pre-existing difference (temperature.py's header). Because
    # u_th is a small difference of two close numbers it amplifies: measured
    # 4.5e-4 on a cool state and 6.6e-3 on a 22 MeV/baryon one. Giving it its
    # own, NAMED tolerance is honest; raising the global one to hide it is not.
    pairs = [("N_B", "N_B", rep["N_B"], 1e-10),
             ("EA_bar_MeV", "EA_bar_MeV", rep.get("EA_bar_MeV"), tol),
             ("E_chem", "E_chem", rep["E_chem"], tol),
             ("nb_gap", "nb_gap", rep.get("nb_gap"), tol),
             ("EA_th_MeV", "EA_th_MeV", rep.get("E_th_per_baryon_MeV"), 2e-2)]
    for name, col, mine, ftol in pairs:
        if mine is None or not diag.has(col):
            continue
        theirs = float(diag.col(col)[i])
        den = max(abs(theirs), 1e-30)
        rel = abs(mine - theirs) / den
        out["fields"][name] = {"python": float(mine), "cpp": theirs,
                               "rel": float(rel), "tol": ftol,
                               "ok": bool(rel <= ftol)}
        out["worst_rel"] = max(out["worst_rel"], float(rel))
    out["agree"] = all(f["ok"] for f in out["fields"].values())
    out["tolerance_note"] = (
        "EA_th_MeV carries its own 2e-2 tolerance: it is u - u_cold, and the "
        "Python cold curve is a quadrature where the C++ uses a table "
        "(temperature.py header). Every other field is held to 2e-3 or better")
    return out


def _diag_N_B_acc(rundir):
    """Final N_B_acc from diag.csv as a baryon COUNT (the C++ writes a count,
    not a code mass), or None when the run books no accretion.

    Merge mode appends `N_B_acc` (SPEC Sec. 25.4) precisely so that the baryons
    the black hole ate stay on the books. Ignoring the column -- which this
    module used to do -- turns correct bookkeeping into a reported 51% breach.
    """
    try:
        diag = reader.read_diag(rundir)
    except (OSError, ValueError):
        return None
    if not diag.has("N_B_acc") or diag.nrows == 0:
        return None
    return float(diag.col("N_B_acc")[-1])


def gravitational_mass_block(info):
    """The two sinks, kept apart: one modelled, one not (SPEC Sec. 25.6).

    The earlier version of this block asserted "no neutrino losses SO no energy
    leaves the system", which is a non-sequitur: the GW radiation-reaction drag
    (`rad_enabled`, diag column `rad_on`) removes orbital energy on essentially
    every binary and merge run, and merge mode additionally moves mass-energy
    into the black hole. So M_grav DOES fall in this code, by a mechanism the
    code models explicitly. What is absent is the NEUTRINO channel.
    """
    e_burn = reader.get_param(info, "E_burn", "eburn", default=None)
    e_gw = reader.get_param(info, "gw_drag_energy_removed_Msun", default=None)
    rad_on = reader.get_param(info, "rad_enabled", default=None)
    return {
        "neutrino_losses_modelled": 0,
        "M_grav_change_from_neutrinos_in_this_code": 0.0,
        # MODELLED sink. None on runs written before this key existed -- which is
        # not the same as zero, and is not reported as zero.
        "gw_drag_energy_removed_Msun":
            (float(e_gw) if e_gw is not None else None),
        "gw_drag_enabled": (int(rad_on) if rad_on is not None else None),
        "M_grav_change_in_this_code":
            (-float(e_gw) if e_gw is not None else None),
        "M_grav_note":
            "the GW radiation-reaction drag IS an energy sink and it is modelled: "
            "it removes orbital energy until it switches off at contact, so M_grav "
            "does fall in this code by gw_drag_energy_removed_Msun (plus, in merge "
            "mode, whatever the BH accretes). What is NOT modelled is neutrino "
            "escape. The conversion release is not a sink at all -- it moves energy "
            "from the chemical ledger into u, inside the system",
        "M_grav_deficit_if_all_release_radiated_Msun":
            (float(e_burn) if e_burn is not None else None),
        "M_grav_deficit_note":
            "COUNTERFACTUAL: what M_grav would lose if the ENTIRE retained "
            "release escaped as neutrinos. A STRICT UPPER BOUND twice over -- "
            "the real escape fraction is below 1, and SPEC 24.8 records the "
            "retained release as itself an upper bound",
    }


# ---------------------------------------------------------------------------
# Shared overlay text, so the two movie tools cannot drift apart
# ---------------------------------------------------------------------------
def overlay_lines(rep, mat_names=None, compact=False):
    """The caption block both movie tools draw. One implementation, two callers.

    Shows the two ledgers TOGETHER and the quantities that actually move:
    N_B (flat) beside M_sph (flat), then E/A and E_chem (falling), then the two
    converted fractions (which must differ).
    """
    lines = []
    nb = rep["N_B"]
    lines.append("N$_B$ = %.4e  (M$_{B,m_n}$ %.3f M$_\\odot$)   %s"
                 % (nb, rep["M_B_mn"],
                    "" if not rep["NB_derived_and_drift_prone"] else "DRIFT-PRONE"))
    # If every species is a rest-mass kind, M_B_mn IS M_sph by the algebraic
    # identity N_B = m/m_n -- one number wearing two labels. Say so, rather
    # than letting the pair read as an independent comparison that "agrees".
    same = (rep["M_sph"] > 0
            and abs(rep["M_B_mn"] / rep["M_sph"] - 1.0) < 1e-12)
    lines.append("M$_{sph}$ = %.3f M$_\\odot$  (parcel weight, not a grav. mass)%s"
                 % (rep["M_sph"],
                    "  = M$_{B,m_n}$ identically" if same else ""))
    if same:
        lines.append("  (rest-mass EOS: N$_B$ = m/m$_n$ exactly, so these are ONE"
                     " number)")
    # SPEC Sec. 25.7: what the modelled RELATIVISTIC star holds. This is the
    # number that exceeds M_sph by the binding energy; the code's own N_B
    # cannot, because Newtonian binding energy does not gravitate.
    if rep.get("M_B_tov_object") is not None:
        lines.append("TOV object: M$_B$ = %.3f M$_\\odot$ (N$_B$ = %.4e), "
                     "+%.1f%% grav. binding"
                     % (rep["M_B_tov_object"], rep["N_B_tov_object"],
                        100.0 * (rep["NB_tov_scale_effective"] - 1.0)))
    if rep.get("EA_bar_MeV") is not None:
        s = "E/A = %.1f MeV  (cold, baryon-avg)" % rep["EA_bar_MeV"]
        if rep.get("E_th_per_baryon_MeV") is not None:
            s += "  + %.1f thermal" % rep["E_th_per_baryon_MeV"]
        lines.append(s)
    lines.append("E$_{chem}$ = %.4f M$_\\odot$c$^2$  (falls as it burns)"
                 % rep["E_chem"])
    if rep.get("f_B_conv") is not None and rep["n_conv"]:
        lines.append("converted:  f$_B$ = %.3f   vs   f$_M$ = %.3f"
                     % (rep["f_B_conv"], rep["f_M_conv"]))
    if not compact and rep.get("nb_gap") is not None:
        lines.append("n$_B$ gap (EOS vs invariant) %+.1f%%   src %s"
                     % (100.0 * rep["nb_gap"], rep["NB_source"]))
    return lines


# ---------------------------------------------------------------------------
# Star-construction cross-check: SPH particle sum vs the ODE profile integral
# ---------------------------------------------------------------------------
def ode_baryon_total(profile_csv, mat):
    """4 pi int n_B(rho(r)) r^2 dr from a star's profile.csv, as mB [Msun].

    The gap against the particle sum is the SPH surface deficit (SPEC Sec. 20:
    -11% to -23% in R, core unaffected) expressed in baryons, and it is the
    honest resolution error bar on every absolute baryon number quoted.
    """
    d = np.loadtxt(profile_csv, delimiter=",", skiprows=1, ndmin=2)
    r, rho = d[:, 0], d[:, 1]
    nB = mat.nB_fm3(rho)                     # fm^-3
    # n_B V m_n in code mass: n_B [fm^-3] * dV [code] * L0_cm^3 * 1e39 * m_n / MEV..
    integrand = 4.0 * math.pi * r ** 2 * nB
    trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
    nb_code_vol = float(trap(integrand, r))  # fm^-3 * code volume
    return nb_code_vol * reader.L0_CM ** 3 * 1.0e39 * mat.mN / MEV_PER_CODE_MASS


# ---------------------------------------------------------------------------
# Self-test — the falsifiable criteria of SPEC Sec. 25.5 that need no run
# ---------------------------------------------------------------------------
def _selftest(verbose=True):
    ok = True

    # T25 units: MEV_PER_CODE_MASS two ways
    a = MEV_PER_CODE_MASS
    b = reader.MSUN_G * reader.C_CGS ** 2 / 1.602176634e-6
    r = abs(a - b) / b
    p = r < 1e-12
    ok &= p
    if verbose:
        print(f"[t1] MEV_PER_CODE_MASS = {a:.17g}")
        print(f"     vs M_sun c^2 / MeV = {b:.17g}  rel {r:.2e} -> "
              f"{'PASS' if p else 'FAIL'} (<1e-12)")
        print(f"     1.4 Msun of nucleons = {1.4 * a / MN_MEV_DEFAULT:.6e} baryons")

    # T25-c: the rest-mass identity, mB == m exactly for pp/poly
    pp = Material({"eos": "poly", "K": 100.0, "gamma": 2.0})
    m = np.array([1e-4, 3e-4, 7e-4])
    rho = np.array([1e-4, 1e-3, 2e-3])
    mB, _, _ = pp.mB_derived(m, rho)
    err = float(np.abs(mB / m - 1.0).max())
    p = err <= 1e-15
    ok &= p
    if verbose:
        print(f"[t2] T25-c rest-mass identity N_B m_n == m: max rel err {err:.1e} "
              f"-> {'PASS' if p else 'FAIL'} (<=1e-15)")

    # T25-d: the drift the invariant removes. Preset-B bag: rho0 = 4.116e14 g/cc
    q = Material({"eos": "quark", "rho0": 4.116e14 / reader.RHO_U_CGS})
    r0 = 4.116e14 / reader.RHO_U_CGS
    ea = [float(q.EoverA_MeV(np.array([x / reader.RHO_U_CGS]))[0])
          for x in (4.116e14 * (1 + 1e-9), 1.0e15, 1.4e15)]
    nb = [float(q.nB_fm3(np.array([x / reader.RHO_U_CGS]))[0])
          for x in (4.116e14 * (1 + 1e-9), 1.0e15, 1.4e15)]
    drift = ea[0] / ea[2] - 1.0
    p = (abs(ea[0] - 829.196) < 0.05 and abs(ea[1] - 905.115) < 0.05
         and abs(ea[2] - 961.020) < 0.05 and abs(drift + 0.137) < 0.002)
    ok &= p
    if verbose:
        print(f"[t3] T25-d preset-B bag E/A: {ea[0]:.3f} (rho0) / {ea[1]:.3f} "
              f"(1e15) / {ea[2]:.3f} (1.4e15) MeV")
        print(f"     n_B: {nb[0]:.4f} / {nb[1]:.4f} / {nb[2]:.4f} fm^-3; a fixed "
              f"m_i is {100 * drift:+.1f}% in baryons at 1.4e15 -> "
              f"{'PASS' if p else 'FAIL'} (expect 829.196/905.115/961.020, -13.7%)")

    # T25-e: the release identity, on the SPEC 24.3 worked example
    e_rel = 1.4 * 154.36 / MN_MEV_DEFAULT
    p = abs(e_rel - 0.23000) < 5e-5
    ok &= p
    if verbose:
        print(f"[t4] T25-e release identity: 1.4 Msun fully converted at 154.36 "
              f"MeV/baryon -> {e_rel:.6f} code vs SPEC 24.3's 0.23000 -> "
              f"{'PASS' if p else 'FAIL'}")
        print(f"     corollary E_release/M_NS = {100 * 154.36 / MN_MEV_DEFAULT:.2f}% "
              f"(expect 16.43%)")

    # T25-f: the two fractions must differ
    for tag, ea_q in (("ABPR qm", 796.74), ("kind-0 preset B", 829.20)):
        f_b = 1.4 / (1.4 + 1.4 * MN_MEV_DEFAULT / ea_q)
        exp = 0.459 if ea_q < 800 else 0.469
        pp_ = abs(f_b - exp) < 0.002
        ok &= pp_
        if verbose:
            print(f"[t5] T25-f {tag}: f_M = 0.500, f_B = {f_b:.3f} (expect "
                  f"{exp}) -> {'PASS' if pp_ else 'FAIL'}")

    # zero-pressure E/A of the shipped ABPR star, against its own sidecar value
    qm = Material({"eos": "qm", "qm_B14": 136.60715196652336, "qm_a4": 0.7,
                   "qm_gap": 80.0, "qm_ms": 100.0})
    ea_s = float(qm.EoverA_MeV(
        np.array([qm.surface_rho_code() * (1 + 1e-7)]))[0])
    p = abs(ea_s - 796.7446854) < 0.01
    ok &= p
    if verbose:
        print(f"[t6] ABPR surface E/A = {ea_s:.6f} MeV vs the star sidecar's "
              f"796.7446854 -> {'PASS' if p else 'FAIL'}")
    return ok


# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", help="run directory, e.g. runs/NSQS_vis")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--indent", type=int, default=2)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--history", type=int, default=6,
                    help="snapshots sampled across the run for the ledger trace")
    args = ap.parse_args(argv)

    if args.selftest:
        return 0 if _selftest() else 1
    if not args.run:
        ap.error("need --run (or --selftest)")

    rundir = args.run
    info = reader.read_run_info(rundir)
    led = load(rundir, info)
    snaps = reader.find_snapshots(rundir)
    first = report(reader.read_snapshot(snaps[0]), led)
    fin = reader.read_snapshot(snaps[-1])
    last = report(fin, led)

    idx = np.unique(np.linspace(0, len(snaps) - 1,
                                max(2, args.history)).astype(int))
    trace = []
    for i in idx:
        s = reader.read_snapshot(snaps[int(i)])
        r = report(s, led)
        trace.append({"t_code": float(s.t), "t_ms": float(s.t_ms),
                      "N_B": r["N_B"], "M_sph": r["M_sph"],
                      "N_B_absent_from_fluid": r.get("N_B_absent_from_fluid"),
                      "N_B_closing": r.get("N_B_alive_plus_absent"),
                      "E_chem": r["E_chem"], "E_int": r.get("E_int"),
                      "EA_bar_MeV": r["EA_bar_MeV"],
                      "EA_bar_frozen_species_MeV":
                          r.get("EA_bar_frozen_species_MeV"),
                      "f_B_conv": r["f_B_conv"], "f_M_conv": r["f_M_conv"],
                      "nb_gap": r["nb_gap"]})

    out = {"run": reader.run_name(rundir, info),
           "rundir": os.path.abspath(rundir),
           "NB_warnings": led.warnings,
           "initial": first, "final": last, "trace": trace,
           "energy_split": energy_split(first, last, info, led),
           "cpp_cross_check": cross_check_diag(rundir, fin, last),
           "gravitational_mass": gravitational_mass_block(info)}
    # conservation, as a CHECK rather than a printout (T25-b).
    # ALIVE-ONLY is not the conserved quantity when a black hole is present:
    # a B30 merge ends with 51% of its baryons inside the hole, and quoting the
    # surviving sum alone reported that as a conservation violation. What closes
    # is alive + absent, so both are computed and the closure is what is judged.
    dn = [t["N_B"] for t in trace]
    out["NB_alive_relative_drift_over_run"] = (
        (max(dn) - min(dn)) / max(dn) if dn and max(dn) > 0 else None)
    dnc = [t["N_B_closing"] for t in trace if t["N_B_closing"] is not None]
    out["NB_closure_relative_drift_over_run"] = (
        (max(dnc) - min(dnc)) / max(dnc) if dnc and max(dnc) > 0 else None)
    out["N_B_absent_from_fluid_final"] = last.get("N_B_absent_from_fluid")
    out["N_B_accreted_from_diag"] = _diag_N_B_acc(rundir)
    out["NB_conservation_note"] = (
        "NB_alive_* is the sum over LIVE particles and legitimately falls when "
        "a black hole accretes; NB_closure_* adds the baryons the ledger booked "
        "out of the fluid (diag column N_B_acc) and is the quantity that must "
        "be constant. On a binary run the two are identical, since nothing "
        "leaves.")
    # Retained under its old name so consumers written against it keep working,
    # but it now carries the closing sum rather than the alive-only one.
    out["NB_relative_drift_over_run"] = (
        out["NB_closure_relative_drift_over_run"]
        if out["NB_closure_relative_drift_over_run"] is not None
        else out["NB_alive_relative_drift_over_run"])

    if args.json:
        print(json.dumps(out, indent=args.indent, default=float))
        return 0

    print(f"run {out['run']}   [{out['rundir']}]")
    print(f"baryon invariant: {led.source} -- {led.provenance_note()}")
    print(f"m_n = {led.mN:.6f} MeV;  1 Msun = {MEV_PER_CODE_MASS:.6e} MeV")
    if last.get("N_B_tov_object") is not None:
        print(f"TOV absolute-scale correction (SPEC Sec. 25.7): the modelled "
              f"relativistic star holds\n  N_B = {last['N_B_tov_object']:.6e} "
              f"(M_B = {last['M_B_tov_object']:.5f} Msun), "
              f"{100.0 * (last['NB_tov_scale_effective'] - 1.0):+.2f}% more "
              f"than the Newtonian fluid's\n  own count below. Reported, never "
              f"applied; no ratio depends on it.")
    if (last["M_sph"] > 0
            and abs(last["M_B_mn"] / last["M_sph"] - 1.0) < 1e-12):
        print("NOTE: every species here is a REST-MASS kind, so M_B_mn == "
              "M_sph is an algebraic\n  identity (N_B = m/m_n), not an "
              "agreement between two independent ledgers.")
    print()
    print(f"  {'t [ms]':>8s} {'N_B':>12s} {'M_sph':>9s} {'E_chem':>9s} "
          f"{'E_int':>9s} {'E/A cold':>9s} {'f_B':>6s} {'f_M':>6s} {'nb_gap':>8s}")
    print("  " + "-" * 88)
    for t in trace:
        print("  %8.4f %12.6e %9.5f %9.5f %9.5f %9.2f %6s %6s %7s"
              % (t["t_ms"], t["N_B"], t["M_sph"], t["E_chem"],
                 t["E_int"] if t["E_int"] is not None else float("nan"),
                 t["EA_bar_MeV"] if t["EA_bar_MeV"] else float("nan"),
                 "%.3f" % t["f_B_conv"] if t["f_B_conv"] is not None else "-",
                 "%.3f" % t["f_M_conv"] if t["f_M_conv"] is not None else "-",
                 "%+.2f%%" % (100 * t["nb_gap"]) if t["nb_gap"] is not None
                 else "-"))
    print("  " + "-" * 88)
    absent = last.get("N_B_absent_from_fluid") or 0.0
    if absent > 0:
        acc = out["N_B_accreted_from_diag"]
        print(f"  N_B(alive) = {last['N_B']:.6e}  +  N_B(absent from the "
              f"fluid, absorbed by the BH) = {absent:.6e}")
        if acc is not None:
            print(f"    the run's own diag column N_B_acc ends at "
                  f"{acc:.6e} baryons "
                  f"(booked by accrete(), SPEC Sec. 25.4)")
        print(f"  N_B closure (alive + absent) drift over the run: "
              f"{out['NB_closure_relative_drift_over_run']:.2e} -- THIS is the "
              f"conserved quantity. The alive-only sum falls by "
              f"{100.0 * absent / max(last['N_B'] + absent, 1e-300):.1f}% and "
              f"that is accretion, not a violation.")
    else:
        print(f"  N_B drift over the run: "
              f"{out['NB_relative_drift_over_run']:.2e} "
              f"(it is a sum over a CONSTANT ARRAY: this tests the join on "
              f"`id`, NOT the hydrodynamics)")
    sp = out["energy_split"]
    print(f"  E_chem {first['E_chem']:.5f} -> {last['E_chem']:.5f} "
          f"({sp['dE_chem']:+.5f} Msun c^2)   "
          f"E/A {first['EA_bar_MeV']:.2f} -> {last['EA_bar_MeV']:.2f} MeV")
    # The E/A fall is NOT all conversion: the expanding remnant does PdV work
    # on the cold curve too. Freezing the species at their t=0 values isolates
    # it, so the headline fall cannot be over-read as release.
    eaf = last.get("EA_bar_frozen_species_MeV")
    if eaf is not None and first["EA_bar_MeV"] is not None:
        fall = first["EA_bar_MeV"] - last["EA_bar_MeV"]
        conv_part = eaf - last["EA_bar_MeV"]
        pdv_part = first["EA_bar_MeV"] - eaf
        print(f"    of the {fall:.3f} MeV/baryon fall, {conv_part:.3f} is "
              f"CONVERSION and {pdv_part:.3f} "
              f"({100.0 * pdv_part / fall if fall else 0.0:.1f}%) is the "
              f"state change at frozen species -- PdV, not release")
    if sp["dE_chem_per_converted_baryon_MeV"] is not None:
        print(f"    = {sp['dE_chem_per_converted_baryon_MeV']:.2f} MeV per "
              f"converted baryon (zero-pressure Delta(E/A))")
    if sp["E_burn_deposited"] is not None:
        print(f"  E_burn deposited into u: {sp['E_burn_deposited']:.5f}   "
              f"residual (dE_chem + E_burn) {sp['residual_dE_chem_plus_E_burn']:+.5f}")
        print(f"    {sp['residual_note']}")
    if sp["dEA_mean_baryon_MeV"] is not None:
        print(f"  dEA_mean_baryon_MeV = {sp['dEA_mean_baryon_MeV']:.3f} "
              f"({sp['dEA_mean_note']})")
    g = gravitational_mass_block(info)
    # Two sinks, kept apart. The GW radiation-reaction drag is MODELLED and it
    # really does remove energy, so "M_grav does not change here" is false on
    # essentially every run; only the NEUTRINO channel is absent.
    print(f"\n  gravitational mass, the two sinks kept apart "
          f"(SPEC Sec. 25.6):")
    if g["gw_drag_energy_removed_Msun"] is not None:
        print(f"    MODELLED: the GW radiation-reaction drag removed "
              f"{g['gw_drag_energy_removed_Msun']:.6g} Msun c^2 of orbital "
              f"energy, so M_grav FELL by that much "
              f"(M_grav_change_in_this_code = "
              f"{g['M_grav_change_in_this_code']:+.6g}). The conversion "
              f"release is NOT a sink: it moves energy from the chemical "
              f"ledger into u, inside the system.")
    else:
        print(f"    MODELLED: this run predates the "
              f"gw_drag_energy_removed_Msun key, so the drag work is unknown "
              f"-- which is not the same as zero. Do not read it as zero.")
    print(f"    NOT MODELLED: neutrino losses "
          f"(neutrino_losses_modelled: 0, "
          f"M_grav_change_from_neutrinos_in_this_code: 0).")
    if g["M_grav_deficit_if_all_release_radiated_Msun"] is not None:
        print(f"    counterfactual: M_grav would fall by a FURTHER "
              f"{g['M_grav_deficit_if_all_release_radiated_Msun']:.5f} Msun "
              f"if the entire retained release escaped as neutrinos "
              f"(STRICT UPPER BOUND, twice over)")
    cc = out["cpp_cross_check"]
    if cc:
        print(f"\n  cross-check against src/main.cpp's own diag columns "
              f"(row {cc['diag_row']}, dt = {cc['dt']:+.4g} code):")
        for k, v in cc["fields"].items():
            print(f"    {k:<12s} python {v['python']:.8g}   C++ {v['cpp']:.8g}"
                  f"   rel {v['rel']:.2e} (tol {v['tol']:.0e}"
                  f"{'' if v['ok'] else ' FAIL'})")
        print(f"    -> {'AGREE' if cc['agree'] else 'DISAGREE'} "
              f"(worst {cc['worst_rel']:.2e})")

    print(f"\n  nb_gap (EOS-derived vs invariant): "
          f"{100 * last['nb_gap']:+.2f}% mean, "
          f"{100 * last['nb_gap_max_abs']:.2f}% worst particle.")
    print("  The ledger does NOT show that the code conserves baryon number.")
    for w in led.warnings:
        print(f"\n  WARNING: {w}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
