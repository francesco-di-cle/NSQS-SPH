# Running a relativistic merger — every option, and which choices are physics

> **RELATIVISTIC (XCFC) ENGINE document** — despite the generic name. The Newtonian manual is `docs/MANUAL_NEWTONIAN.md`.

The `README.md` gives quick starts for both engines. This file documents the
**relativistic XCFC routes** (`xcfc_evolve_eqrescale.exe merge`, legacy
`--binary-superpose`, and the reusable
`--binary-from-stars` workflow), which produce the merger runs.

Canonical raw/effective/config defaults and the distinct implementation,
test, full-run, and certification states are in
[`STATUS_MATRIX.md`](STATUS_MATRIX.md). Historical route descriptions below
remain useful only when explicitly labeled as route seeds or archive recipes.

For the reusable two-stage workflow (`--build-star`, `--inspect-star`, and
`--binary-from-stars STAR_A STAR_B`), including asymmetric same-EOS binaries,
use [`XCFC_TWO_STAGE.md`](XCFC_TWO_STAGE.md). The legacy inline commands below
remain supported.

The two-stage workflow also carries a generic self-bound strange EOS and
per-particle material tags. QS-QS and mixed NS-QS initial data/evolution are
implemented as an experimental route; this is not a long-duration ejecta
or remnant-outcome certification. Combustion is available only through its
explicit fail-closed endpoint split.

For the independent `--gw-extract` and `--gw-reaction` selectors, `gw.csv`,
the offline flux analyzer, interrupted-run limits, and the quantitative E/J
certification ladder, use
[`GW_RADIATION_CERTIFICATION.md`](GW_RADIATION_CERTIFICATION.md). The current
full-matter extractor and schema-5 `bt25` full-matter reaction are implemented,
and an operational run has carried both through merger and post-contact
evolution. A systematic waveform/reaction validation and a physical
ADM+GW+Schott certificate do not exist.

**Read Sec. 3 before choosing a time integrator.** A positive-duration binary
hold resolves to the production material route: implicit kick2 with eight
passes, Courant `0.0625`, exact metric work off, and endpoint ADM replay on.
That route is not an exact conservation proof. The explicit
`constrained-midpoint` profile is the current pre-contact conservation oracle;
it uses a fixed `dt` and deliberately refuses merger physics.

---

## 1. The command line

When this command line was first documented, an init-only invocation
reproduced the initial data of an earlier full run on **22 of 22**
keys to full printed precision. That check predates the causal Eulerian launch
convention that every binary now uses.

```
xcfc_evolve_eqrescale.exe --binary-superpose --vector-sector --eos-cold \
  --metric-inner 1 --rhoc 0.0008 --sep 24 --bin-vfac 0.8 \
  --bin-c1-all --bin-av --bin-merger --tmax 500 \
  --field-dump <dir>/fields.bin --tag <TAG> --outdir <dir>
```

Create `<dir>` before running the command and use a fresh directory for each
arm.

`--binary-superpose` **must come first**: it sets a block of defaults that later
flags override.

### 1.1 Refusals — these are not optional
| flag | why |
|---|---|
| `--vector-sector` | the shift sector; a binary without it is not a binary |
| `--eos-cold` | the cold EOS path |
| `--metric-inner 1` | one inner metric pass |
| `--tmax > 0` | `0` = initial data only |
| `--field-dump <path>` | mandatory on this route |

The executable sets `--vector-sector` and `--eos-cold` itself on every binary
route and `--metric-inner` defaults to 1, so typing them is harmless but not
needed. `--tmax` and `--field-dump` must be given (`merge` derives both).

`--bin-av` and `--bin-c1-*` are **refused** when `--tmax 0`, so an init-only
probe must omit them.

### 1.2 What `--binary-superpose` seeds before hold-default resolution

The selector seeds `n = 96`, `Lbox = 60`, `N = 8000/star`,
`rhoc = 1.347132777e-3`, `k = 1`
(metric every step), `consistent_grad = true`, `diag_every = 1`,
`print_every = 1`, `av_on = false`, `init_drift_max_iter = 64`, and Courant
`0.125`. Those are not the final values for a positive-duration binary hold:
the compiled resolver subsequently selects AV, Courant `0.0625`, implicit
kick2 with eight passes, the material route, and endpoint replay unless an
explicit compatible override wins. Receipts record the effective result.

`--legacy-kdk` selects the archived explicit KDK map. The resolver leaves
endpoint replay off for it (receipt `hold_default_endpoint_adm_replay =
yielded_to_legacy_kdk`), but the other compiled hold defaults (enhanced AV,
merger guards, escaper removal, passive extraction, Courant `0.0625`) still
apply unless they are switched off, so a bare `--legacy-kdk` command line is
not the archived operator. Reproduction of results obtained with the archived
operator is not verified on the current executable; do not claim it.

For controlled A/B work, use the order-independent
`--kdk-profile legacy|source|force|both|synchronized|conservative|projected|generalized|constrained-midpoint`
selector.
`source`, `force`, `both`, and `synchronized` reproduce diagnostic/A-B arms;
do not treat them as conservation methods. `projected` adds the explicitly
experimental, one-sided endpoint momentum projection. It is not RATTLE and its
near-zero `sum m w dot delta_s` is only zero linear work, not exact finite
energy conservation. `generalized` and `constrained-midpoint` are experimental
temporal discriminators. The latter requires `--cm-fixed-dt`, leaves `Jz` raw,
and is the only profile described here as a same-state conservation oracle.
It certifies the cold binary ID within 1024 ULPs and seeds `Cold,sigma=0` once;
`--cm-exact-sign-seed` is the last-bit-sign negative control. The default-off
`--cm-assignment-transpose` is a spatial A/B that changes the discrete
equilibrium and is not recommended for production or merger trajectories.

---

## 2. The star

| flag | default | meaning |
|---|---|---|
| `--rhoc <rho>` | 1.347132777e-3 | central density. **This is the only stellar parameter.** |
| `--N <n>` | 8000 (route default) | target particles per star |
| `--relax <n>` | 1000 | relaxation steps into the code's discrete equilibrium |
| `--eos poly\|pp\|strange` | `poly` = K 100, Γ 2, Γ_th 2 | cold EOS used to build this star artifact |
| `--pp-preset <name>` | — | piecewise-polytrope preset when `--eos pp` |
| `--sq-b14`, `--sq-a4`, `--sq-ms`, `--sq-gap` | 135, 0.7, 100, 80 MeV | generic strange-EOS inputs; `--sq-a2` selects an explicit effective quadratic coefficient |

### 2.1 What each route cannot choose — read this before planning a study
- **Mass ratio on the legacy inline route.** `--binary-superpose` builds one
  star and copies it, so `Mtot = 2*star.M` and q = 1. The current
  `--binary-from-stars A B` route instead supports unequal same-EOS stars with
  independently chosen `rhoc`, target N, and realized M, M0, Rbar, and N.
- **Two materials on the legacy inline route.** `--binary-superpose` still
  builds one EOS and copies one star. The artifact route instead admits a
  poly/PP artifact plus a StrangeBag artifact, preserves immutable species
  tags, and dispatches recovery/thermodynamics per particle. It requires the
  same baryon reference mass in both EOSs and one shared XCFC field solve.
- **Independent radii and particle counts on `--binary-superpose`.** They are
  supported by `--binary-from-stars`; both artifacts must use the same
  neighbour target (`--nngb`).
- **Spin** — stars are built static then boosted. (Defensible: binary
  components are irrotational. Still a restriction.)
- **Inclination** — orbital plane pinned to xy, separation along x.
- **Radial velocity** — see Sec. 4.

Unequal same-EOS and mixed-EOS binaries are built by
`--build-star` followed by `--binary-from-stars`; see
[`XCFC_TWO_STAGE.md`](XCFC_TWO_STAGE.md). The mixed route is an early
production envelope: one shared metric solve per step, radiation reaction
experimental and off by default, and no claim about converged contact/ejecta.
There is no radial launch degree of freedom and no eccentricity reduction
(Sec. 4.2).

### 2.2 Legacy reuse of a relaxed star: `--idcache`
The route rebuilds and re-relaxes its star on **every**
run (~100 s). `--idcache <path>` loads a previously saved realization instead:

```
--idcache <dir>/relaxed_star_N8000.bin
```

The path above is a placeholder. The single-star route writes such a file
when its `--idcache` path does not exist yet.

It is **fail-closed**: an unreadable or malformed file is refused, and so is a
particle-count mismatch against the realization — deliberately, so a mistyped
`--N` cannot silently re-relax and overwrite the canonical artifact. The
receipt records `idcache_used`.

Two things it does **not** do. It stores only the particle realization
(positions, masses, smoothing lengths) — no EOS, no grid, no
metadata — so nothing checks that the cache was relaxed against the grid you are
now running. And it holds **one** star, which this route then copies, so it
cannot give you two different stars. `--bu-star` (the XNS import path) is
refused alongside it.

For new work, prefer the checksummed, self-describing `XCFSTAR1` workflow in
[`XCFC_TWO_STAGE.md`](XCFC_TWO_STAGE.md). `--idcache` remains a legacy
equal-copy regression aid and is not accepted by `--binary-from-stars`.

**Worth using anyway:** initial data is not bit-reproducible across thread
counts — two runs at different `--threads` differ by ~1.6e-14 from OpenMP
reduction ordering (Sec. 6). Loading fixed
bytes takes the star out of the list of things that vary between arms of an A/B.

---

## 3. `--courant` IS A PHYSICS CHOICE

There are two different choices:

- Ordinary positive-duration binary holds use the production material route,
  implicit kick2 with eight passes, and an adaptive Courant step whose compiled
  value is `0.0625`. It is the production default, not an exact conservation
  reference.
- Pre-contact conservation controls explicitly use `--kdk-profile
  constrained-midpoint --cm-fixed-dt <dt>`. `tmax` must be an integer multiple
  of that fixed step, and the step must remain below the natural CFL/force limit
  checked at both endpoints. The profile fails closed otherwise.

In a matched `n=48`, `t=6` control test, ordinary KDK has raw `J` drift
`-0.496%`/orbit and authoritative endpoint ADM drift `-0.284%`/orbit. Fixed
midpoint at `dt=0.25` gives raw endpoint `J` `-0.116%`/orbit and live volume ADM
`-0.01644%`/orbit, with the thermal reservoir fixed at roundoff. The midpoint
`dt=0.5/0.25/0.125` values are nearly unchanged, so reducing `dt` alone has
reached a spatial floor. Over `t=20`, raw `J` is still secular at
`-1.242%`/orbit even though its exact Noether identity closes to `2.1e-14`.
Do not report the short endpoint cancellation as exact or bounded `J`.

### 3.1 Archived KDK Courant scan

The table and one-signed scaling discussion below describe `--legacy-kdk` and
are retained to reproduce the discovery of the time-level bug. They are not
current integrator guidance. The former roundoff-level `J` ladder used the
experimental endpoint projection and is not a physical conservation result.

The archived explicit map manufactures angular momentum — one-signed, every
step — and the size of that artifact is **set by the timestep**. Measured on
three test runs spanning 8× in dt at identical physics:

| `--courant` | artifact torque | **GW / artifact** | **inspiral-rate error** | wall to t=500 |
|---:|---:|---:|---:|---:|
| **0.25** (archived default) | 2.67e-4 | **0.41** | **242%** — unusable | 3.1 h |
| **0.0625** | 3.29e-5 | **3.4** | **30%** — qualitative | 5.2 h |
| **0.03125** | 7.42e-6 | **~5** (see below) | **~20%** | 10.1 h |

> **Note on the 0.03125 row.** A ratio of **14.9** and an error of **7%** for
> this row are unsound as a figure of merit: at courant 0.03125 the
> cumulative dJ/J0 **passes through zero inside the window** — it rises to
> +7.596e-5 at t = 15.56, crosses zero at t = 40.85, and ends at −9.845e-5. A
> ratio whose denominator vanishes mid-window is not a measure of anything.
> Evaluated at the pre-crossing peak the equivalent torque is 2.206e-5, giving
> **~5.0 and ~20%**. The first two rows reproduce (0.405 / 3.29 measured).
> Also note the wall times are ~9% optimistic: the 0.0625 scan run
> extrapolates to 5.66 h and the step rate of a full merger at the same
> Courant number to ~5.7 h, against the 5.2 h quoted.

At the archived explicit default the numerical torque is **2.4× larger than the
gravitational-wave torque it is meant to model.** Any inspiral run at
`--courant 0.25` is dominated by the artifact.

**Sign matters:** the artifact *creates* angular momentum while radiation
reaction removes it, so it opposes inspiral rather than driving it.

**The scaling is measured, not assumed:** dJ ∝ dtᵖ with **p = 0.994, 1.010,
1.054** at t = 2, 4, 6 — the ∝dt law, confirmed across three arms. Below
courant ≈ 0.06 the drift additionally stops being one-signed and begins to
oscillate about zero rather than accumulate (positive/negative step counts:
508/0 at 0.25, 718/57 at 0.0625, 504/1045 at 0.03125), so the gain is *better*
than linear.

**Current guidance**

- Use the unprojected `conservative` KDK only where AV, RR, contact, or merger
  capability is required, and carry its conservation error as an uncertainty.
- Use constrained midpoint for AV/RR-off pre-contact controls, with matched
  `dt`, grid spacing, box size, and particle realization. Judge the full raw
  `J(t)` envelope and authoritative live volume ADM, not a signed endpoint.
- A `--legacy-kdk` reproduction of earlier results with the current
  executable is not verified (Sec. 1.2).

`--courant` scales only the signal-speed criterion; `cfl_force` (0.25) and
`dt_max` (1.0) have no CLI flag, and `RelaxParams::courant` is hardcoded 0.20,
so **`--courant` does not touch the initial data.** Verify per run that
`hold_dt_mean` scales as expected — clipping can only bite at the *large*-
courant end.

---

## 4. The orbit

| flag | default | meaning |
|---|---|---|
| `--sep <D>` | 45 | initial separation. Stars at exactly ±D/2. |
| `--bin-vfac <f>` | 1.0 | tangential speed as a fraction of `0.5*sqrt(Mtot/D)` |

### 4.0 Choosing sep and vfac together (the launch-window rule)

The per-star launch speed is

    w  =  vfac * 0.5 * sqrt(M_tot / sep)        (Newtonian estimate)

and the binary initial-data fixed point has a WINDOW: it must iterate
metric <-> sources at that orbit without any particle crossing the
causality/W cap or the atmosphere floor. The rules that keep every
validated launch inside it:

1. **sep ≈ 2.4–2.5 × R per star, i.e. ≈ 1.25 × (R_A + R_B)**, in AREAL
   radii — 18.5 for two R = 7.41 stars (the NS_BD_M135 pair). The per-star
   form is the one the 18.5 anchor was derived from; as a sum-multiple the
   same 18.5 is 1.25 × (R_A+R_B) for that pair but 1.09 × for the puffier
   QS Mg1p2+Mg1p4 pair, so treat the geometric multiple as a floor and
   rule 2 as the binding constraint. `--inspect-star` prints the areal
   radius in code units and km — use that number, not Rbar.

   Do NOT trust `merge`'s auto `1.3 * (Rbar_A + Rbar_B)`
   (the `merge` geometry defaults in `src/xcfc_main.cpp`) for compact pairs. **Rbar is the ISOTROPIC
   surface radius, not a mass-weighted mean**: it undershoots the areal
   radius by `R/Rbar = (1 + M/(2 Rbar))^2`, a factor that GROWS with
   compactness — measured 1.176 at M/R = 0.144 (QS_ABPR_Mg1p2) rising to
   1.238 at M/R = 0.182 (NS_BD_M135). A fixed 1.3 coefficient therefore
   buys progressively less real separation the more compact the pair: it
   derives 18.63 for the QS Mg1p2+Mg1p4 pair (fine — that IS the validated
   18.5) but only 15.57 for the NS_BD_M135 pair, where v_circ = 0.42 c
   breaks rule 2.
2. **relative circular speed sqrt(M_tot/sep) ≲ 0.4 c**, so the per-star
   launch target stays ≲ 0.15–0.2 c and the ID iteration converges with
   margin.
3. **vfac 0.6** = the validated eccentric capture. High-J launches must sit
   just under the MEASURED circular fraction — and that fraction is
   **PAIR-DEPENDENT**: ~0.78 for the QS pair at sep 18.5, but **~0.68 for
   the compact NS_BD pair at the same separation** (measured by
   Kepler-inverting an actual excursion: vfac 0.72 there was 1.057x
   circular, so t=0 was the perihelion and the pair climbed 18.5 -> 23.4).
   Never reuse another pair's vfac guidance. The driver
   measures the pair's static circular speed at t=0 with the CERTIFIED
   group conversion a = F/M_grav (`binary_f_circ_fiducial`; the older
   Jacobian-converted `binary_f_circ_measured` is kept as a deprecated
   diagnostic), maps it to the orbital value through the empirically banded
   dynamics factor 1.19-1.37x (`binary_launch_fiducial_calibration` states
   the anchors), and WARNS AT LAUNCH when the launch is likely
   super-circular — in an interactive session it asks
   `Continue with this launch anyway? [y/N]` and a decline aborts with a
   full receipt before any evolution time is spent; detached runs never
   block and receipt `binary_launch_warning_acknowledged=false`. Verified
   discrimination: fires on the tested NS-NS 0.72 excursion, silent on the
   NS-NS 0.60 capture and the validated QS-QS 0.6 launch. A failed
   measurement receipts its reason (`binary_f_circ_invalid_reason`) and
   the raw acceleration numbers, never a silent false. explain_run
   back-solves the TRUE over-circularity from any evolved window; that
   remains the authority.

A pure piecewise-polytrope pair (NS-NS) launches through the same causal
Eulerian convention as every other pair (receipt key
`binary_launch_velocity_convention`). The fixed-point divergence of the older
constant-coordinate-velocity launch does not apply to it.

### 4.1 `--bin-vfac 1.0` is NOT circular — it is 15% too fast
The formula is the **Newtonian** circular speed. The measured gravitational
acceleration is only `k = |a| r²/M = 0.754 / 0.731 / 0.708` of Newtonian at
D = 24. The **actual** circular value is √k:

| configuration | f_circ = √k | overspeed at f = 1.0 | eccentricity at f = 0.8 |
|---|---:|---:|---:|
| M = 2.280 | **0.868** | 15.2% | 0.151 |
| M = 2.539 | **0.855** | 17.0% | 0.125 |
| M = 2.849 | **0.841** | 18.9% | 0.096 |

- `--bin-vfac 1.0` sends the pair onto a **wide eccentric excursion.**
  An early test merger did exactly this (sep 20 → 59 over 0.9 P_orb). The source
  blames tidal overlap; the real cause is the wrong formula.
  > **Note:** `--bin-vfac 1.0` does **not unbind the pair.** The pair stays
  > bound throughout:
  > `0.5 v_rel² − M/r` = −0.0713 at t = 0 and −0.0197 at t = 300 (−0.0109 →
  > −0.0097 using the measured effective mass kM). Escape would need
  > f > √2·√k ≈ **1.23**, not 1.15.
- **For a quasi-circular start at D = 24, use `--bin-vfac 0.87`.**
- k → 1 as D grows, so the correction shrinks at wide separation.
- **A launch at f = 0.8 and D = 24** (the three configurations of the table)
  is therefore an **eccentric encounter, e ≈ 0.10–0.15**, not a
  quasi-circular inspiral. Published BNS comparisons target e < 1e-3.
  `--bin-vfac 0.6 --sep 20` at `rhoc` = 1.347132777e-3 is **not** in this
  family: it is a near-radial plunge.
  > **Caveat on those e values:** they are computed as `e = 1 − f²/k`, a
  > **Keplerian** formula, applied to the orbit this very section proves is not
  > Keplerian. The qualitative statement (eccentric, not quasi-circular) holds;
  > the three digits do not.

### 4.2 The launch is tangential-only
ṙ = 0 at t = 0, so **the orbit always starts at an apsis** and eccentricity is
slaved to f. There is no radial degree of freedom, so **eccentricity reduction
is impossible** (the standard procedure iterates on both components).

---

## 5. Numerics and shock capture

| flag | default | notes |
|---|---|---|
| `--n <cells>` | 96 | grid cells per side; domain is [−L, +L] so cell = 2L/n |
| `--Lbox <L>` | 60 | grid **half**-width |
| `--k <n>` | 1 | metric solve cadence. **Keep 1.** |
| `--bin-av` | on for a hold (`--tmax > 0`) | artificial viscosity; the hold default also arms the Balsara limiter and the time-dependent α. `--no-bin-av` switches it off. Needed at contact. |
| `--bin-av-alpha/-beta` | 1.0 / 2.0 | constant AV coefficients; giving either selects the constant-coefficient arm instead of the time-dependent α |
| `--bin-c1-all` | on for a hold | C1 Catmull–Rom α/ψ gradients. Cut a spurious torque 54.6× on an isolated star |
| `--bin-c1-consistent` | on for a hold | repairs the value/gradient mismatch. Moves dJ by 1.5% — not the cause of the drift |
| `--bin-rot-deg <deg>` | 0 | rotates the orbital plane vs the grid axes. A symmetry of the continuum problem; use it to expose grid-locking |
| `--threads <n>` | all | OpenMP team |
| `--snap-dir`, `--snap-every` | off (`merge` loads `--snap-every 8` from `configs/merger.cfg`) | omit for speed; the J ledger is in the receipt regardless |

**Metric-grid refinement does not fix the J drift.** Refining 64 → 96 → 128
leaves the per-step manufacture at 4.35 → 5.03 → 5.18e-5 — it converges to a
**nonzero** limit. Only dt reduction helps.
> **Caveat:** this ladder is not "at fixed dt", and it is not by itself "the
> signature of a time-integration error". The
> ladder holds the **particle count fixed at 1979/star** at every n, so it
> refines the metric grid and not the SPH discretisation; and dt was not fixed
> either (`hold_dt_mean` = 0.5 / 0.5 / 0.51724, `hold_steps` 30/30/29). The
> dt-scaling evidence in Sec. 3 stands on its own; this ladder does not exclude
> a spatial contribution. Read the defect as **dt-controlled**, which is what
> the receipts support.

`--bin-av` uses **material-primary evolution on every pair class**: canonical
energy is derived from a persistent, positive-definite cold/thermal invariant
rather than integrated, and the exact pair heat `H_AV = G_AV - w.F_AV`
advances that invariant in both accepted half-kicks. The second kick iterates
momentum and entropy together. This adds particle-local work and scalar roots,
not a second XCFC solve.

Why `eps` is derived rather than integrated: recovered as the difference of two
nearly equal large numbers, `u` can go negative on a handful of low-density
particles during a post-merger bounce. `PRIM_U_CLAMPED` is in `reject_mask`,
so a 3000-step run then aborts on one particle with
`metric_source_refresh_recovery_failed`. Derived from a positive-definite
invariant, that failure mode cannot arise.

Two consequences visible in every receipt:

- the classic per-step `eps_budget` column reads **NOT_EVALUABLE** — there is
  no integrated energy equation for a budget to close against. The energy
  instrument is `thermodynamics_material_sigma_tail_energy_closure_pass`;
- `--no-exact-metric-work` is required (CONFIG_MANUAL.md sets out why it is
  also the better choice: the quantity exact metric work makes accurate does
  not exist once `eps` is derived rather than integrated).

**Both enhanced-AV switches run on every pair class** — the Balsara shear
limiter and the Morris–Monaghan time-dependent α. Neither is EOS-dependent:
the limiter is `|div v|/(|div v|+|curl v|+floor)`, pure kinematics with no EOS
term, and the α advance takes no `HybridEOS` argument. All EOS dependence in
this engine lives upstream in primitive recovery; `compute_forces` branches on
no species.

Without the limiter, AV acts in pure *shear* flow where there is no shock to
capture — and a tidally deformed star in a close binary is exactly such a flow
— which is the leading suspect for the tidal spin-up seen in an early
radiation-reaction test.

Measured on an NS-NS pair run to contact, three arms differing only in the AV
operator: spurious pre-contact heating **2.69e-2** (constant α/β), **1.41e-2**
(Balsara), **5.90e-3** (Balsara + time-dependent α) — monotonic and in the
expected direction. The enhanced arm also ends with J drift 0.256% against
0.455%, and a thermal fraction of 23.6% against 30.8%. The receipt names the
operator that actually ran in `hold_av_scheme`
(`constant_alpha_beta`, `balsara_limited_constant_alpha_beta`,
`balsara_limited_time_dependent_alpha`, …), so A/B arms are distinguishable
from the receipt alone.

One number to watch with the time-dependent α: the staged per-particle
coefficient enters the implicit kick2 fixed point through the eps residual, so
the coefficient being solved for sits inside the loop solving for it.
`hold_implicit_kick2_resid_max` answers whether Picard converged.

Combustion keeps each particle's baryon weight fixed. In the adiabatic event
(`--burn-radiated-fraction 0`, the default), canonical `s_i` and `epsilon` are
unchanged while the EOS tag changes, so the gained binding appears
automatically as thermal excess above the lower strange cold curve. Do not add
the binding Q-value again. With `--burn-radiated-fraction F > 0` that fraction
of the cold-isobar affinity is emitted promptly and isotropically in the
product fluid frame: a covariant four-force decrements the converted
particle's `(s_i, epsilon)`, the exact opposite E/P/J is booked in the
radiation ledger, and the matter's canonical energy — hence the gravitational
mass sourced by the metric — decreases while baryon mass stays bit-fixed.
This is a prompt-loss stand-in; there is no neutrino transport. The front
auto-substeps in time when its CFL or the one-event-per-edge rule demands it
(`combustion_event_substeps_taken_max` in the receipt; budget 256/step), which
is also what carries fractional-event radiation. `--burn-rho-min > 0` is
mandatory: it is the ignition floor standing in for the neutron-drip/Coulomb
barrier physics, which the XCFC EOS artifacts cannot derive on their own.
Every conversion event is appended to `burn_ignitions.csv` (exact event time,
position, fuel state, locally prescribed speed); `tools/xcfc_burnfront.py`
turns that into a delivered-vs-prescribed front-speed verdict — quote
prescribed speeds only together with that measured ratio.
Combustion and AV compose: the event-time entropy split
(`--combustion-av-split`) re-bases each converted particle's half-step
material base onto the product EOS at the endpoint density, exactly in `u`,
and it arms itself whenever `--combustion` is on and artificial viscosity is
not explicitly switched off. `--no-combustion-av-split`
restores the older AV-free envelope. The compiled escaper-removal default
yields to combustion. `--combustion-escaper-removal`, together with an
explicit `--remove-escapers`, composes the two; it is in the source, off by
default, and has not yet been tested in a full run. Without it, ejecta
reaching the metric-grid edge stop the run on `mass_left_grid`; size `--Lbox`
accordingly.

---

## 6. What is correct, and what is unverified

**Exact by construction**
- **Baryon number / rest mass.** Σmₐ is *bit-identical* across a whole run
  (2.4097723731676957 at t = 0, 260, 500). Particles carry fixed baryon mass.
  The route admits escaper removal (`--remove-escapers`,
  armed by the compiled positive-duration hold resolver, not by an active
  physics token in `configs/merger.cfg`): removed particles leave with their rest
  mass booked in `hold_escaper_M0_removed/outflow`, and the M0 identity is
  checked to 1e-12 at every sample (`hold_escaper_M0_ledger_pass`), so the
  total is conserved by ledger rather than by construction on a removal
  run. Better than grid-based GR codes.
- **Binding energy.** M₀ (baryonic) and M (gravitational) are distinct:
  1.204886 vs 1.139957 per star, a **5.39%** binding energy. The gravitational
  mass is **not additive** — the remnant is lighter than the sum, automatically,
  with no hand-kept budget. This is what the Newtonian engine could not do, and
  it is why the TOV maximum is a real threshold here.
- Because M₀ conservation is exact *by construction*, it **is not a test of the
  solver**. It would hold just as exactly if the solver were wrong.

**Measured and good**
- Constraint residuals converge to ~1e-10; the deposit is renormalised so each
  particle lays down exactly mₐ (`M0_dep_grid_rel_err` = −1.3e-5 measures the
  stencil, not lost baryons).
- The run is **deterministic**: an exact repeat on a different binary with 12
  threads against 6 reproduced J to **4.3e-14** over 502 steps.

**Known wrong or unverified — do not quote without these**
- **The archived KDK manufactured angular momentum** one-signed. The
  ordinary conservative KDK reduces some stale-stage errors but does not
  conserve planar particle `Jz`. Constrained midpoint leaves `Jz` raw and
  proves through its finite Noether identity that the remaining secular drift
  is a semidiscrete particle/grid torque. The normalized deposit is not first-
  moment preserving, its gather is not the variational transpose, and the
  Cartesian mesh has no continuous rotational symmetry. Sec. 3.
- **M_ADM endpoint replay exists on merger receipts, but accepted-pair coverage
  remains conditional.** Endpoint scoring exists for a QS-QS test merger that
  reached the merged regime. A burning run can select the replay too; one
  burning test merger did, but its final `mass_left_grid` stop blocked the
  closing pair. Do not turn stage ADM rows or a blocked replay into conservation
  evidence. Production-material runs emit an isolated exact-material endpoint replay, but
  the evolution itself still mixes the constraint and final-kick time levels.
  Constrained-midpoint runs instead close the live initial and final states
  with strict full-C1 sampling and all five sources, and their
  Hamiltonian-constraint volume mass is the quantity to score. Ordinary KDK live-grid closing
  values remain stage diagnostics and are never substituted for a failed
  endpoint replay.
  > The values of an older receipt (`−9.86e-3` per orbit six-axis,
  > `−2.33e-3` spherical) are not endpoint conservation measurements. The
  > six-axis signal is smaller than its measured orientation alias, and both
  > read the last half-step constraint field. Current receipts phase-label all
  > estimators; do not read an endpoint verdict from them. Boundary-complete
  > guard stops retain the full ledger; mid-step recovery/implicit failures are
  > deliberately not salvaged because their state is mixed-time.
- **The eps budget residual is not uniformly machine-zero.** In test mergers
  of the three configurations of Sec. 4.1 it was −1.3385e-17 (M = 2.280) and
  −8.954e-17 (M = 2.539), but **+2.7808e-6 (M = 2.849)** — eleven
  orders larger, unexplained. Do not treat a small value there as a pass.
- **No apparent-horizon finder, no excision** — no validity past BH formation.
- **No propagating gravitational radiation in the metric:** XCFC is
  conformally flat, so a binary does not inspiral on its own — any inspiral
  must come from an explicitly added reaction force. `--gw-extract cfc-quad`
  writes a passive full-matter slow-motion quadrupole stream (no
  back-reaction). `--gw-reaction legacy-bulk25` is the pre-contact
  two-centroid drag and cannot react a remnant. `--gw-reaction bt25` is the
  full-matter leading-quadrupole 2.5PN operator (experimental, off by default): exact discrete
  rest-mass `Q/Qdot`, long degree-5 `Qdd`, short degree-2 band-limited `Q3`,
  bounded joint work/torque closure, and an all-particle transactional impulse.
  It has no contact cutoff, and in a schema-5 `t=192` eccentric-capture
  test merger it remained ready and applying in the remnant. This is not an
  exact-`Q5` implementation, an analytic Schott/ADM balance, a quasi-circular
  validation, or a certification. See
  [`GW_RADIATION_CERTIFICATION.md`](GW_RADIATION_CERTIFICATION.md).

---

## 7. Reading the output

- `<TAG>.json` — the receipt. `hold_ts_J` (angular-momentum ledger),
  `hold_ts_diag_t`, `hold_ts_sep`, `hold_ts_xA/yA/xB/yB` (centroids),
  `hold_dJ_rel_end`, `hold_dt_mean`, and the floor ledgers
  `dEps_repair_run` / `eps_budget_residual_over_M0` / `repairs_max`, which must
  stay at roundoff.
- `fields.bin` — `xcfc_field_dump` v1: one ASCII-JSON header line then float64
  LE, fields ψ, α, βx, βy, βz, `idx = (i*n+j)*n+k`. Written at t_end only.
- `gw.csv` — present with `--gw-extract cfc-quad`: raw fixed-origin CFC source
  `M,D_i,Q_ij`, explicit constraint phase/age, endpoint J, and cumulative
  applied-RR controls at every accepted step. Analyze it with
  `python tools/xcfc_gw_flux.py <run>/gw.csv`; do not interpret
  `dEps_rr_cum` as ADM/Bondi energy.
- `gw_rr_bt.csv` — present with `--gw-reaction bt25`: one schema-5 row per
  accepted endpoint with rest-mass `Q/Qdot`, derivative/window/startup gates,
  activation, joint work/torque and force-cap telemetry, transactional material
  work, and applied ledgers. Older Q5/Schott-shaped columns are compatibility
  fields, not physical balance terms.
- `snap_NNNN.bin` — SPHQ v4. **The velocity columns are wⁱ = αvⁱ − βⁱ, the
  coordinate velocity — NOT the Eulerian vⁱ.** They differ by a large factor and
  can differ in *sign* near the remnant. `rho` is the recovered rest-mass
  density, not D*.

**Analysis tools:** `tools/xcfc_gw_flux.py`,
`tools/remnant_profile.py`; movies via `analysis/make_movie_views2.py`.

---

## 8. Recipes

```bash
# Create parent/output directories before launching either complete command.
mkdir -p out out/cm

# initial data only — validates a configuration in ~3 min, no evolution
xcfc_evolve_eqrescale.exe --binary-superpose --vector-sector --eos-cold \
  --metric-inner 1 --rhoc 0.0008 --sep 24 --bin-vfac 0.8 --tmax 0 \
  --field-dump out/fields.bin --tag ID --outdir out

# archived command line of an eccentric merger (e~0.15; known-bad KDK).
# On the current executable the compiled hold defaults
# (Sec. 1.2) also apply unless switched off, so this is not verified to
# reproduce earlier results.
... --rhoc 0.0008 --sep 24 --bin-vfac 0.8 --bin-c1-all --bin-av \
    --legacy-kdk --courant 0.25 --tmax 500

# effective production hold (implicit kick2 8, material route, Courant 0.0625;
# not an exact conservation proof)
... --rhoc 0.0008 --sep 24 --bin-vfac 0.87 --bin-c1-all --bin-av \
    --bin-merger --tmax 500

# quasi-circular with passive full-matter extraction and the explicitly named
# legacy pre-contact reaction under ordinary KDK
... --rhoc 0.0008 --sep 24 --bin-vfac 0.87 --bin-c1-all --bin-av \
    --gw-extract cfc-quad --gw-reaction legacy-bulk25 \
    --bin-merger --tmax 500
# matched control: identical final time/options, reaction explicitly off
... --rhoc 0.0008 --sep 24 --bin-vfac 0.87 --bin-c1-all --bin-av \
    --gw-extract cfc-quad --gw-reaction off --bin-merger --tmax 500

# KDK convergence arms: add --courant 0.25 or --courant 0.0625 to BOTH commands

# pre-contact conservation oracle: no AV, reaction, conductivity, or removal
# (the compiled hold defaults arm AV and escaper removal, which this profile
# refuses, so both are switched off explicitly)
# tmax must be an integer multiple of cm-fixed-dt
xcfc_evolve_eqrescale.exe --binary-superpose --vector-sector --eos-cold \
  --metric-inner 1 --rhoc 0.0008 --sep 24 --bin-vfac 0.87 \
  --kdk-profile constrained-midpoint --cm-fixed-dt 0.25 --tmax 6 \
  --no-bin-av --no-remove-escapers \
  --gw-extract cfc-quad --gw-reaction off \
  --field-dump out/cm_fields.bin --tag CM --outdir out/cm

# On the validated n=48/n=64 controls, --threads 3 was faster than 6 or 12.
# Run independent convergence arms as separate 3-thread processes; remeasure
# before extrapolating that choice to substantially larger grids.

# midpoint time-step controls at identical grid, particles, box, and tmax
... --kdk-profile constrained-midpoint --cm-fixed-dt 0.5   --tmax 6
... --kdk-profile constrained-midpoint --cm-fixed-dt 0.25  --tmax 6
... --kdk-profile constrained-midpoint --cm-fixed-dt 0.125 --tmax 6

# default-off gather-only spatial discriminator; it failed the J/core gate
... --kdk-profile constrained-midpoint --cm-assignment-transpose \
    --cm-fixed-dt 0.25 --tmax 6

# archived legacy radiation-reaction command line (legacy error estimates
# apply; not verified to reproduce earlier results on the current executable)
... --bin-av --bin-rr --legacy-kdk --courant 0.0625 --tmax 500

# grid-locking probe: an exact continuum symmetry
... --bin-rot-deg 22.5
```
