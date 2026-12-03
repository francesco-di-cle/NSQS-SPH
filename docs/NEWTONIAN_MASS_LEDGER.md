# The Newtonian mass ledger — three currencies, one variable

> **NEWTONIAN ENGINE document** (`sph_newtonian.exe`). For the relativistic XCFC engine see `docs/EXAMPLES_XCFC.md` and `docs/CONFIG_MANUAL.md`.

Status document, written 2026-07-29 from an audit of `src/main.cpp` and
SPEC.md Secs. 17, 20b, 21, 22, 24, 25. Every claim below carries an anchor;
line anchors (`:NNNN`) refer to `src/main.cpp` as shipped in this repository.
The four defects of Sec. 3 are fixed in that source (see "Section 3 fixes" at
the end).

## 1. The problem, stated once

Nature distinguishes three quantities the Newtonian code cannot: the baryon
number N_B (always conserved), the rest mass M0 = N_B m_B, and the
gravitational mass E/c^2 (which includes binding and thermal energy). The code
has ONE per-particle `m` serving gravity source, inertia, rest mass and
gravitational mass simultaneously. NS->QS burning is precisely a process that
separates the three, so any Newtonian treatment of it is a bookkeeping
compromise. This document records what the compromise is, what already guards
it, what is genuinely broken, and what can only ever be an error bar.

## 2. What is already disciplined (better than folklore says)

The "tricks" are documented conventions with hard guards, not hacks:

- **`m` is never written during evolution.** Exhaustive write audit: star build
  (`main.cpp:3746`), snapshot load (`:3169`), `compact()` copy-through on
  particle removal (`:2915,2933`). No burn path, no rescale. Fixed per particle
  for its lifetime by construction.
- **The baryon invariant is a SEPARATE array** `mB` (SPEC Sec. 25;
  `main.cpp:1674-1676`), frozen once at construction, with runtime CHECKs that
  evolution cannot move it: `burn_step` exact equality (`:2640-2648`),
  accretion closure at 1e-12 (`:3004-3012`).
- **The vacuousness of sum-over-constant-array is self-declared**: stdout says
  "a check on the bookkeeping, not on the hydrodynamics" (`:6031-6033`) and
  run_info writes `ledger_shows_hydro_conserves_baryons: 0`. The honest moving
  instrument is `nb_gap` = EOS-derived baryon content vs the frozen invariant.
- **Conversion bookkeeping** (`burn_step`, `:2527-2582`): m untouched; the
  release q = Delta(E/A) enters u only, rebased on the product's cold curve at
  the same rho; endothermic conversions are refused rather than laundered
  through the u>=0 clamp (`:2564-2571`).
- **A real two-path cross-check exists**: E_release (mB-weighted ledger
  currency) vs E_burn (m-weighted deposit currency) must differ by exactly the
  cold-curve rebasing sum — verified to five digits (T25-e; `:3930-3931`).
- **The star-matching convention is explicit** (SPEC 20b.1): `--tov-match`
  pins (M_grav, R_TOV) — the compactness pair the merger observables track —
  and accepts that sum(m_i) = M_grav therefore under-counts baryons by the
  binding fraction. Both masses are written to the sidecar; the correction is
  "reported, applied to nothing" for three documented reasons (SPEC Sec. 25.7).

## 3. Defects fixable on the Newtonian side (all four fixed)

These were bugs/gaps, not structural limits. The list states each defect as it
was found; the fix for each is described in "Section 3 fixes" at the end of
this document.

1. **E_selfgrav sign inconsistency** between merge (`-0.5 m phi`, `:4427`) and
   binary (`+0.5 m phi`, `:5728`) modes — SPEC 24.10. Energy closure formed
   from the binary-mode `E_selfgrav` column is meaningless (the fix is a new
   appended column, preserving byte regressions; the old column is unchanged).
2. **Unsoftened potential in the diagnostic** vs spline-softened force
   (`:2211` vs `:2208-2210`; SPEC Sec. 17): contaminates every closure
   baseline formed from `E_selfgrav` (single rows spike to 0.12 on close
   passes).
3. **No in-run energy-closure CHECK exists.** The closure ledger is
   `R(t) = Delta[E_kin + E_int + E_grav_soft (+E_BHpot)] - E_burn - E_uclamp
   + E_rad + E_acc_removed`, closing against the run's own no-burning baseline
   (the rule adopted in SPEC Sec. 24.9). The pieces that were missing were a
   softened E_grav column, E_rad as a per-step column (it was run_info-only),
   and the unbooked accretion legs (only m*u was receipted, at `:2966`; kinetic
   and binding energy of accreted particles were not recorded). The fixes add
   those columns; the code still does not evaluate `R(t)` as an in-run CHECK,
   so closure is formed from the diag.csv columns after the run.
4. **Run-end m/mB bitwise audit vs t=0 by particle id** — turns "conserved by
   construction" into "audited that nothing wrote it".

## 4. Structural limits — error-budget entries, never fixes

Measured magnitudes, to be quoted as systematic error bars on any Newtonian
result:

| limit | magnitude | anchor |
|---|---|---|
| Baryon undercount at fixed M_grav | +10.45% (SLy 1.4) / +13.32% (ABPR 1.4) | SPEC 25.7, `NB_tov_scale` |
| Mixed-currency gravitating density, NS-QS runs | 5-12% at merger densities — "the same order as the differences between EOS such a run would be trying to measure"; mass-ratio-dependent results are **qualitative** | SPEC Sec. 21 |
| Released energy does not gravitate | E_burn up to ~16% of rest energy with zero effect on gravity; counterfactual upper bound recorded | `M_grav_deficit_if_all_release_radiated_Msun`, SPEC 25.6 |
| rho reinterpretation at conversion | 1-7% in converted material's energy density/pressure; ~98% of nb_gap | SPEC Sec. 24.1, `:6088-6094` |
| Neutrino losses unmodelled; GW drag prescribed | retained release/temperatures/ejecta are upper bounds | `:5958-5966`, SPEC 25.6 |

## 5. Verdict

For NS-QS **burning** science the Newtonian frame is structurally out of its
depth: the quantities burning changes (which density gravitates, M_grav vs
M_B, energy that gravitates) are exactly the ones it conflates, and SPEC
itself already brands mixed-species mass-ratio results as qualitative. The
resolution is not more Newtonian bookkeeping — it is the relativistic XCFC
engine, where rest mass and energy are separate variables, the energy is what
sources gravity, and the rest-mass deposit diagnostic
(`M0_dep_grid_rel_err_*`) measures conservation non-vacuously.

What does not depend on the gravity model: the SPH front machinery of SPEC
Sec. 24 (`burnprobe` on the shipped `burn_step`, the v_adv labelling rule,
the ignition statistics) — that work is gravity-agnostic.

Disposition: the Newtonian engine is not used for new burning science. Sec. 4
is the error-budget table for every Newtonian result. In the XCFC engine,
burning is the opt-in `--combustion` route, which is not certified (see
`docs/NOT_CERTIFIED.md`).

## Section 3 fixes — applied 2026-07-29

All four Sec. 3 items are implemented in `src/main.cpp`. Everything is
diagnostic: no force, timestep, deposit or snapshot byte depends on any of it.

1. **E_grav_soft** (fix #1). `psisoft(u)` (`:794`) is the exact antiderivative
   of the force softening `msoft` (d/du[-psisoft] = msoft/u^2, continuous at
   u = 1 and 2, = 1/u outside 2h; verified numerically to 1.3e-9 against a
   finite difference of msoft). Per-particle `phisoft` is accumulated in the
   SAME O(N^2) gravity loop as `phis` (`:2212-2216`); the appended column is
   E_grav_soft = -0.5 sum m_i phisoft_i — NEGATIVE binding in BOTH modes (the
   merge convention), which supersedes the SPEC 24.10 sign split for closure
   work. The old `E_selfgrav` columns are untouched, defect and all.
   `tov_monopole` only edits accelerations, so phisoft is the pure
   spline-softened Newtonian pair energy in every configuration.
2. **E_rad per-step column** (fix #2) in both modes (accumulators unchanged,
   merge `:4617`, binary `:5682`); final value equals
   `gw_drag_energy_removed_Msun` exactly (verified in the tests below).
3. **Accretion receipts** (fix #3, merge `accrete()` `:2976-2977`): `Ekin_acc`
   (0.5 m v^2, exact at removal) and `Egrav_acc` (0.5 m phis_i, a FIRST-ORDER
   receipt: phis is one force pass stale, the surviving partners' pair halves
   are not deducted, and particles absorbed by the t=0 setup call book 0
   because phis is not yet computed — same documented caveat as
   E_int_accreted). run_info keys `E_kin_accreted`,
   `E_grav_binding_accreted`.
4. **Run-end m/mB bitwise audit** (fix #4, `audit_m_mB_bitwise` `:3030`;
   baselines captured after ledger freeze at `:4591`/`:5655`): every surviving
   particle matched by id (compact() preserves ids), m and mB compared by
   memcmp against their t=0 bit copies; verdict on stdout, run_info key
   `m_mB_bitwise_audit_pass`, and a hard CHECK (issued after the receipts are
   on disk) on failure.

**Appended diag.csv columns, exact order (LAST, after every pre-existing
group including the conditional thermal/visc/burning/nbal groups):**
merge: `E_grav_soft,E_rad,E_kin_acc,E_grav_acc`; binary: `E_grav_soft,E_rad`.

**Byte status (measured against a reference executable built from the pre-fix
source, identical commands, `--threads 1`, the T7b-a method of SPEC
Sec. 24.9):** three configs — merge B30 `--cold --sep-mult 0.6 --tmax 30`
(231 steps, 1733 accretion events), QS-QS binary (two copies of a 1.4 M_sun
ABPR quark star, 991 particles each) `--ri-frac 1.35 --tmax 30`, NS-QS
`--no-burning --cond 1` same geometry. ALL snapshots (32+17+17) and
accretion.csv BYTE-IDENTICAL; every PRE-EXISTING diag.csv column
byte-identical field-by-field in every row.
Because the new columns are UNCONDITIONAL, whole-file diag.csv byte identity
against a pre-fix binary is broken by the header tail and the trailing fields
only — a whole-file diag.csv comparison against a pre-fix reference (the
T7b-a diag legs) therefore fails; the snapshot and accretion.csv comparisons
are unaffected.

**Numbers from these three tests:** E_grav_soft/E_selfgrav sign check —
merge: -0.2306 vs -0.2318 at t=0 (|ratio| 0.995; softening removes ~0.5% of
the unsoftened binding at N~2k); binary: -0.37298 vs +0.37554 (the 24.10
sign split, now bypassed; |ratio| 0.993). E_rad monotone non-decreasing,
final = run_info value in both modes. Audit: PASS in all three tests (288,
1982, 1988 survivors matched).

Not exercised in these tests: the audit on a run with actual
conversion events (burn_step's own exact-equality CHECK at `:2640-2648`
still covers mB there) and on a `--baryons` merge; nothing in either
path writes m or mB.
