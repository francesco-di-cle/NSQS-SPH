# XCFC: the manual with exhaustive examples

The relativistic sibling of `EXAMPLES_NEWTONIAN.md`. This file contains both
current recipes and explicitly historical examples. Canonical defaults
and certification status are in [`STATUS_MATRIX.md`](STATUS_MATRIX.md).

## One executable

You need exactly **one** XCFC executable for everything below (build stars,
inspect them, run mergers, self-test): the current one is
`xcfc_evolve_eqrescale.exe`. Build it with:

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File build_xcfc.ps1
```

Source layout: `src/*.cpp|hpp` are the production sources (the
driver is `src/xcfc_main.cpp`); `src/tests/` holds the focused test
harnesses, rebuilt only when needed by `build_xcfc_tests.ps1`.

(`sph_newtonian.exe` is the separate Newtonian engine. The test harnesses built by
`build_xcfc_tests.ps1` are not needed to use the code.)

Never use `-ffast-math`. The production self-test builds physical initial
data and calls the evolution, so it is not an instant check. It does not
create its output directory; make it first:

```powershell
New-Item -ItemType Directory -Force runs\t0_check | Out-Null
.\xcfc_evolve_eqrescale.exe --selftest --outdir runs\t0_check --threads 6
# must print: T0 self-checks: 0 failure(s)
```

## The two commands (Newtonian-fashion)

```text
star  OUT.xstar  --config configs/eos_*.cfg  --rhoc R --N N --n NGRID
merge A.xstar B.xstar  [overrides]
```

`merge` auto-loads `configs/merger.cfg` (the output cadence; the physics
defaults are compiled into the executable and are identical for every pair
class: equilibrium import, Balsara + time-dependent AV, entropy/material
energy route, C1 sampling, implicit kick, collapse detector, escaper removal,
passive gravitational-wave extraction; no radiation reaction), derives
`--sep` (1.3x the sum of stellar radii) and `--Lbox` from the loaded stars,
names the run `runs/MERGE_<A>__<B>/`, and defaults `--tmax 180 --bin-vfac 0.6`.
Every derived value yields to an explicit flag; the receipt records the raw
command, the config path + FNV-1a-64 hash, and the full expansion.

Editable configs:

| file | what |
|---|---|
| `configs/merger.cfg` | output cadence of every `merge` run, plus a commented record of the compiled physics defaults and their off switches — **every run, every pair class** (NS-NS, NS-QS, QS-QS) |
| `configs/merger_legacy_av.cfg` | control arm: constant alpha=1/beta=2 AV (the "A" arm of the AV A/B) |
| `configs/merger_legacy_import.cfg` | control arm: pre-fix frozen-geometry import |
| `configs/id_check.cfg` | `--tmax 0` initial-data checks (hold flags refused there) |
| `configs/eos_NS.cfg` | GENERIC neutron star — edit the one `--pp-preset` line (any name from `--list-eos`) |
| `configs/eos_QS.cfg` | GENERIC quark star — edit the four `--sq-*` lines |
| `configs/eos_NS_SFHoHD.cfg`, `eos_QS_B135_a4075.cfg`, `eos_ABPR_B135.cfg`, `eos_QS_B137p5_a4075.cfg` | provenance-PINNED benchmark sets: leave alone, cite by name |

## Example 1 — build a star

```powershell
.\xcfc_evolve_eqrescale.exe star stars\QS_ABPR135_M135_N1010_n48.xstar `
  --config configs\eos_QS_B135_a4075.cfg --rhoc 9.32e-4 --N 1010 --n 48
.\xcfc_evolve_eqrescale.exe --inspect-star stars\QS_ABPR135_M135_N1010_n48.xstar
```

~2-3 min at N~1000 (1000 relax steps). The artifact carries the relaxed
particle realization, the EOS, and a checksum; `--binary-from-stars` refuses
anything inconsistent.

**Which EOS exist:** `.\xcfc_evolve_eqrescale.exe --list-eos` prints every
built-in piecewise-polytrope preset (the Read et al. table + this project's
SFHoHD refit) and the strange-bag parameter set with its usage, anchors and
the B14-rescale warning. The maintained parameter files are
`configs/eos_*.cfg`; `--inspect-star X.xstar` shows what a built artifact
actually carries.

**Finding `--rhoc` for a target mass:** TOV mass depends only on rhoc and
the EOS, so bisect with throwaway seconds-scale builds:

```powershell
.\xcfc_evolve_eqrescale.exe star probe.xstar --config configs\eos_NS_SFHoHD.cfg `
  --rhoc 1.5e-3 --N 300 --n 32 --relax 0
# read M_grav from probe.xstar.json, adjust rhoc, repeat (3-5 probes suffice)
```

The `star` route never overwrites an existing output: give each probe a new
file name (`probe2.xstar`, ...) or delete `probe.xstar`, `probe.xstar.json`
and `probe.xstar.profile.csv` before the next build.

Verified sequence anchors, M = 1.35 exactly:
quark `configs/eos_QS_B135_a4075.cfg` at `--rhoc 9.32e-4` (R 11.6 km);
NS `configs/eos_NS_SFHoHD.cfg` at `--rhoc 1.954e-3` (R 10.95 km).

**Build the stars first.** Every `stars\*.xstar` named in the examples
below is an input you build with `star` (the route creates the
`stars\` directory). Where an example does not show the build, use these
parameters, all with `--n 48`:

| star file | `--config` | `--rhoc` | `--N` | M |
|---|---|---|---|---|
| `QS_ABPR_Mg1p2_N1200_n48.xstar` | `configs\eos_ABPR_B135.cfg` | `7.0086539229175719e-4` | 1200 | 1.2 |
| `QS_ABPR_Mg1p4_N1418_n48.xstar` | `configs\eos_ABPR_B135.cfg` | `7.407314414e-4` | 1418 | 1.4 |
| `NS_BD_M135.xstar` | `configs\eos_NS_SFHoHD.cfg` | `1.954e-3` | 2000 | 1.35 |
| `NS_BD_M135_N1000_n48.xstar` | `configs\eos_NS_SFHoHD.cfg` | `1.954e-3` | 1000 | 1.35 |
| `QS_BD_M135_N1000_n48.xstar` | `configs\eos_QS_B137p5_a4075.cfg` | `1.003e-3` | 1000 | 1.35 |
| `NS_test_SFHO11.xstar` | `configs\eos_NS_SFHoHD.cfg` | `1.5e-3` | 1010 | 1.104 |

`--N` is a lattice target, not a guaranteed particle count, and the same
target need not realize the same count on every build: in the tests quoted
below the `Mg1p2` and `Mg1p4` stars realized 1201 and 1441 particles from the
targets 1200 and 1418, while
[`STATUS_MATRIX.md`](STATUS_MATRIX.md) records 1195 for
`--count-lattice --N 1200` on this source. Read `N_realized` from the star
receipt (`<star>.xstar.json`); the particle counts quoted in the examples are
those of the tests, and yours may differ.

The `NS_test_SFHO11` star of the Example 2c test carried `Gamma_th = 2`; add
`--pp-gamma-th 2` to match it (the default is 1.75). The builder grid of that
star was not recorded; `--n 48` is the value every other star here uses.

## Example 2 — QS-QS merger

```powershell
# stars: build QS_ABPR_Mg1p2_N1200_n48.xstar + Mg1p4 sibling first (Example 1 table)
.\xcfc_evolve_eqrescale.exe merge stars\QS_ABPR_Mg1p2_N1200_n48.xstar `
  stars\QS_ABPR_Mg1p4_N1418_n48.xstar --n 64 --Lbox 40 --sep 18.5 `
  --tmax 180 --tag QSQS_T180
```

Measured cost: ~25 min (N=2642, n=64). The numbers quoted in this list were
measured in a test of this command at that resolution. Receipt
oracles to read afterward (all in `runs/<TAG>/<TAG>.json`):

- `binary_eq_rescale_*`: the equilibrium import (mean defect -> ~1e-5,
  tensile mass fraction before/after — 62% -> 7% on this pair);
- `hold_dJ_rel_end` / `hold_dJ_rel_max_abs`: angular momentum (0.28% here);
- `M_adm_falloff_rel_drift`: ADM mass (-0.21% here);
- `thermodynamics_material_sigma_tail_energy_closure_pass`: energy booking.
  The classic `eps_budget` column reads NOT_EVALUABLE **on every route** BY
  DESIGN — `eps` is derived from a material invariant rather than integrated,
  so there is no budget to close; sigma-tail closure is the instrument;
- `binary_init_P_total_norm`: net launch momentum residual (reported, never
  projected away).

## Example 2b — NS-NS merger (pure hadronic pair)

(Every binary uses the causal Eulerian launch; on this pair the initial data
converge to Rg ~ 5e-10 in ~29 iterations.)

A pure NS-NS pair uses `configs/merger.cfg` and the compiled defaults exactly
like every other pair class — same AV switches, same energy route, same
guards. There is no NS-NS config and no NS-NS special case.

```powershell
.\xcfc_evolve_eqrescale.exe merge stars\NS_BD_M135.xstar stars\NS_BD_M135.xstar `
  --config configs\merger.cfg `
  --n 64 --sep 18.5 --bin-vfac 0.60 --tmax 300 --tag NSNS_M135
```

Scored on this pair to contact, three arms differing only in the AV operator:
spurious pre-contact heating **2.69e-2** (constant α/β) / **1.41e-2**
(Balsara) / **5.90e-3** (Balsara + time-dependent α), monotonic and in the
expected direction; the enhanced arm ends with J drift 0.256% against 0.455%
and a thermal fraction of 23.6% against 30.8%. Watch
`hold_implicit_kick2_resid_max`: the staged per-particle α enters the implicit
kick2 fixed point through the eps residual, so the coefficient being solved
for sits inside the loop solving for it.

`configs/merger_legacy_av.cfg` is the constant-AV control arm — the natural
"A" arm for that A/B.

The receipt names the operator that actually ran in `hold_av_scheme`
(`constant_alpha_beta`, `balsara_limited_constant_alpha_beta`,
`balsara_limited_time_dependent_alpha`, …), so two A/B arms are
distinguishable from the receipt alone.

**vfac is PAIR-DEPENDENT — measured on this exact pair:** the
circular fraction here is f_circ(18.5) ~ 0.68, NOT the QS pair's 0.78. A
launch at vfac 0.72 is 1.057x circular: the launch point becomes the
PERIHELION and the pair climbs outward (measured: 18.5 -> apoapsis 23.4
over t=366; explain_run diagnoses this shape and
back-solves the pair's f_circ from it). vfac 0.60 gives e ~ 0.22,
perihelion ~ 11.7 < contact ~ 14.8: merger on first approach, t ~ 150.
The high-J ceiling for THIS pair is ~ 0.66. The driver measures the
circular speed at t=0 and WARNS at launch when the target is at or above
it (`binary_launch_over_circular_ratio` in the receipt).

What this runs: the ordinary (non-cohesive) KDK route with the production
correction set — implicit second kick (8 passes), C1 metric sampling,
equilibrium import, merger guards, collapse detector at alpha 0.25, Courant
0.0625 — i.e. every compiled default of the binary hold that exists on this
route (listed as comments in `configs/merger.cfg`). Notes:

- The Balsara limiter is aimed squarely at the documented tidal spin-up
  suspect (MANUAL_MERGER.md Sec. 5): constant AV alone dissipates in pure
  orbital shear, where there is no shock to capture.
- `eps_budget` reads NOT_EVALUABLE here as everywhere else — the energy
  instrument is `thermodynamics_material_sigma_tail_energy_closure_pass`.
- With no radiation reaction every percent of `hold_dJ_rel_end` is numerical;
  a long high-J window (vfac 0.73, tmax 400) accumulates more secular drift
  than the validated t=180 tests — if the receipt comes back above the 1%
  tier, halve `--courant` to 0.03125 (doubles wall time).
- N/n pairing guidance is in the README ("Choosing N and n"): the
  NS_BD_M135 artifacts carry ~1979/star, for which n=64 is the working-tier
  grid at Lbox 40.

## Example 2c — gravitational waves: with and without

Two independent selectors. **Extraction** is passive and safe; **reaction**
changes the trajectory. The schema-5 `bt25` reaction is operational
through post-merger, but it is off by default and remains an experimental,
band-limited closure, not a certified inspiral model.

### Passive extraction (works — use this)

```powershell
.\xcfc_evolve_eqrescale.exe merge stars\NS_BD_M135.xstar stars\NS_BD_M135.xstar `
  --gw-extract cfc-quad `
  --n 64 --sep 18.5 --bin-vfac 0.60 --tmax 300 --tag NSNS_GWX
python tools\xcfc_gw_flux.py runs\NSNS_GWX\gw.csv
```

`--gw-extract cfc-quad` adds `gw.csv` (the raw fixed-origin CFC source
`M, D_i, Q_ij`, constraint phase and age, endpoint J, at every accepted step)
and changes nothing about the trajectory — there is no back-reaction, so this
arm IS its own control. `tools/xcfc_gw_flux.py` turns it into fluxes and the
strain `r*h_+`, `r*h_x`. Do not read `dEps_rr_cum` as ADM or Bondi energy.

Passive extraction is a compiled default on the binary
hold, so the `--gw-extract cfc-quad` above is redundant but legal (the
default does not count as the once-only specification); the reaction flags
are not defaulted and adding them on the command line is a genuine override.

### Radiation reaction (operational experiment — quote the limits)

```powershell
# this route does not create its output directory
New-Item -ItemType Directory -Force runs\gw_bt25 | Out-Null
.\xcfc_evolve_eqrescale.exe --binary-from-stars stars\NS_test_SFHO11.xstar `
  stars\NS_test_SFHO11.xstar --config configs\merger.cfg `
  --gw-extract cfc-quad --gw-reaction bt25 --no-remove-escapers --n 64 --Lbox 40 `
  --sep 18.5 --bin-vfac 0.60 --tmax 192 `
  --snap-dir runs\gw_bt25 `
  --field-dump runs\gw_bt25\fields.bin `
  --tag GW_BT25 --outdir runs\gw_bt25 --threads 16
python tools\xcfc_gw_flux.py runs\gw_bt25\gw.csv
```

The reaction flag can also be written in `configs/merger.cfg`, whose tokens
apply to every `merge` run. The full-matter
operator uses exact baryon-COM `Q` and `Qdot` from fixed particle rest masses,
a long causal degree-5 `Qdot` fit for `Qdd`, and a separate short causal
degree-2 fit for band-limited `Q3`. A bounded, rotation-covariant STF closure
keeps the requested torque and work within explicit 5% and 20% unmatched-flux
budgets and enforces an exact rest-mass RMS force cap; it is not exact
pointwise flux matching. Its startup, cadence, holdout, passband and transaction gates
are recorded under derivative-evidence schema 5; it continues across contact
instead of reverting to the old two-centroid `legacy-bulk25` behavior.

In a test of this command (about 1000 particles per star, `--n 64`) the run
ended normally at `t=192`, with passive extraction extending into post-merger
and 1886 committed reaction impulses, with no refusal after readiness. Use
`tools/xcfc_gw_flux.py` on the run's `gw.csv`; keep its passive-extraction
flux ledger independent from the applied-reaction material ledger.

The limits are part of the result:

- `--bin-vfac 0.60` is a deliberately sub-circular eccentric capture. This
  demonstrates a merger and remnant with live reaction, not a quasi-circular
  waveform, accurate circularization, or a certified inspiral;
- schema 5 is an empirically gated band-limited/quasi-monochromatic model. It
  does **not** calculate exact `Q^(5)`, and sampled endpoint gates cannot
  universally exclude out-of-band aliases;
- the ordinary-KDK GW rows are stage-controlled (`source_consistent=0`), and
  there is no analytic ADM/Schott map. `J_status`, `ADM_status`, and
  certification therefore remain NOT_EVALUABLE/false; `dEps_rr_cum` is an
  actual material-energy transaction, not ADM or Bondi energy;
- quantitative inspiral claims need matched reaction-off/on,
  near-circular, timestep, particle, grid and derivative-window controls.

The receipt records `hold_rr_bt_source_certificate` and
`gw_reaction_bt25_derivative_evidence_schema`; quote both with a result.
The gates and ledger comparisons are described in
[`GW_RADIATION_CERTIFICATION.md`](GW_RADIATION_CERTIFICATION.md).

## Example 3 — NS-QS merger (mixed EOS)

```powershell
# both stars at M = 1.35, built with --N 1010 each
# QS star: skip this command if the file already exists from Example 1
# (the star route refuses to overwrite an existing output)
.\xcfc_evolve_eqrescale.exe star stars\QS_ABPR135_M135_N1010_n48.xstar `
  --config configs\eos_QS_B135_a4075.cfg --rhoc 9.32e-4 --N 1010 --n 48
.\xcfc_evolve_eqrescale.exe star stars\NS_SFHoHD_M135_N1010_n48.xstar `
  --config configs\eos_NS_SFHoHD.cfg --rhoc 1.954e-3 --N 1010 --n 48

.\xcfc_evolve_eqrescale.exe merge stars\QS_ABPR135_M135_N1010_n48.xstar `
  stars\NS_SFHoHD_M135_N1010_n48.xstar --n 64 --tmax 250 `
  --tag NSQS_T250
```

Estimated cost ~40 min. The route auto-detects the mixed pair (species
tags, per-particle EOS dispatch, one shared metric solve), the equilibrium
import converges per star on both species, and combustion stays OFF
(this example intentionally leaves combustion off; when combustion is selected,
the default event-time split composes it with AV). EOS fidelity notes: the quark star uses the PUBLISHED ABPR
parameters — never the Newtonian's internally rescaled B14=140.31, which
in this convention produces the wrong star; SFHoHD is the identical fit,
crust scale lambda=1.0 vs the Newtonian 0.507.

## Combustion (hadronic -> quark burning): Examples 3b-3f

What burning IS here: when the front reaches a fuel particle, its EOS tag
flips while (m, x, D*, s_i, epsilon) stay bit-fixed, and the primitives are
re-recovered with the product EOS — an exactly conservative transaction.
The lower quark cold curve then appears as thermal excess ONCE (do not add
a Q-value again). Baryon number cannot change, by construction. The front
is a countdown over rest-frame gaps at a prescribed local speed, advanced
in proper time, auto-substepped when its CFL or the one-event-per-edge rule
demands it. Physics gates per event: cold common-pressure Gibbs affinity
must be exothermic; the ignition floor `--burn-rho-min` stands in for the
neutron-drip/Coulomb-barrier physics; product admissibility (subcold /
pressure / causality / pressure-jump) is fail-closed per particle.

Combustion goes through `merge` like everything else: the event-time
entropy split composes it with the AV bundle and arms itself automatically,
so the compiled binary-hold defaults supply the route and the integrator.
Example 3g is the current canonical form. Examples 3b-3f below predate that
and are kept because they are the hand-assembled raw-route arms the
benchmarks were measured on; read them as controls, not as the way to start
a new burning run.

### Example 3b — historical adiabatic control

```powershell
# this route does not create its output directory
New-Item -ItemType Directory -Force runs\BURN | Out-Null
.\xcfc_evolve_eqrescale.exe --binary-from-stars `
  stars\QS_ABPR135_M135_N1010_n48.xstar stars\NS_SFHoHD_M135_N1010_n48.xstar `
  --n 64 --Lbox 40 --sep 18.5 --bin-vfac 0.6 --tmax 180 --courant 0.0625 `
  --k 1 --metric-inner 1 --kdk-profile synchronized `
  --vector-sector --eos-cold --bin-eq-rescale `
  --bin-c1-all --bin-c1-consistent --bin-merger --bin-collapse-alpha 0.25 `
  --diag-every 1 --adm-every 10 --print-every 20 `
  --field-dump runs\BURN\fields.bin `
  --combustion --burn-v 0.03 --burn-rho-min 6.13e-7 `
  --burn-max-pressure-jump 10 --tag BURN --outdir runs\BURN
```

This historical hand-assembled command predates the compiled-default
resolver. It intentionally omitted AV and used the synchronized profile. Those
choices are not the contents of `merger.cfg`, which has active cadence tokens
only, and this is not the current burning recipe. On the current executable
the compiled binary-hold defaults also apply to this command: AV and the
event-time split arm with `--combustion` unless `--no-bin-av` is added.

Flag-by-flag, the combustion-specific part:

| flag | meaning |
|---|---|
| `--combustion` | arm the front; direction is derived from the EOS kinds (non-strange -> strange), so swapping the star-artifact labels is an admitted control |
| `--burn-v 0.03` | constant front speed, fraction of c in the UNBURNED fluid rest frame (0.03 ~ 9000 km/s) |
| `--burn-rho-min 6.13e-7` | REQUIRED ignition floor > 0, code units; 6.13e-7 = neutron drip 3.784e11 g/cc |
| `--burn-max-pressure-jump 10` | REQUIRED admissibility cap on the event's relative pressure jump |
| `--burn-front-cfl C` | optional, default 0.5: max fraction of an edge the front may cross per sub-piece |
| `--burn-max-substeps N` | optional, default 256: front event-substep budget per hydro step |

No conversion counts or stop reason are quoted for this command; the one
measured number kept for it is the delivered front speed in Example 3e. It is
not a control for the command of Example 3g.

### Example 3c — prompt radiation (not yet tested in a full run)

Add one flag to Example 3b:

```powershell
  --burn-radiated-fraction 0.5
```

The flag selects an implemented prompt-loss transaction, but **no full run
has used `F > 0`**, so no benchmark number or ADM difference is quoted for
it. Two runs that differ only in `F` do not share the same conversion events:
a nonzero draw can change
event admissibility, after which the fluid and front histories diverge.

Nonzero `F` is an uncalibrated sensitivity knob that has not yet been tested
in a full run. An A/B on it
must use identical input bytes and common options, compare
the event histories rather than assume equality, and require source-closed
endpoint replay plus complete ledgers. See Example 3h.

### Example 3d — detonation-proxy speed law and the substep machinery

Instead of a constant speed, the front can follow the local state:

```powershell
  --combustion --burn-cs-frac 0.5 --burn-cs-rho-power 0 --burn-cs-cap 0.3 `
  --burn-rho-min 6.13e-7 --burn-max-pressure-jump 10
```

v = 0.5 x c_s(rho,u) x (rho/1)^0, capped at 0.3 c, evaluated on the UNBURNED
fuel state. This is deliberately named a PROXY — a reproducible state law,
not a weak-interaction calculation (the receipt records
`combustion_speed_law_is_weak_rate_calculation = false`). Near-sound-speed
fronts can exceed the per-step front CFL; the front then auto-refines the
step into equal sub-pieces (the module recommends the count, the driver
retries) up to `--burn-max-substeps`. Receipts:
`combustion_event_substeps_taken_max` (how deep it actually went),
`combustion_recommended_substeps_max` (worst demand, rescaled to the hydro
step). Exceeding the budget stops the run honestly: pieces already
committed ARE in the ledger, the particle snapshot, and the ignition CSV
(`combustion_events_pending_uncommitted` in the receipt counts them), and
the fix is a bigger `--burn-max-substeps` or a smaller `--courant`.

### Example 3e — reading a burning run (do this before quoting anything)

```powershell
python tools\xcfc_burnfront.py runs\BURN --json-out runs\BURN\burnfront_verdict.json
python tools\explain_run.py runs\BURN
```

`xcfc_burnfront.py` reads `burn_ignitions.csv` (one row per conversion:
exact event time, position, fuel state, psi/alpha/W, locally prescribed
speed) and estimates the DELIVERED front speed by chain pairing; it reports
coordinate and proper-length/local-time speeds and the delivered/prescribed
ratio. `explain_run.py` folds that verdict into its plain-language
report; if `burnfront_verdict.json` is missing it computes and stores it
itself.

Why this is not optional: the countdown rule re-anchors gaps downward as
matter moves (a running minimum over velocity fluctuations), so the front
advances at prescribed PLUS an advection speed — the v_adv bias measured
extensively on the Newtonian line and inherited here by construction.
Measured in a test of the Example 3b command (about 1000 particles per star,
prescribed 0.03 c): delivered ~ 0.15 c
coordinate, ratio ~ 5 — the delivered speed is the contact-interface
dynamics, not the flame speed, at this resolution. Quote prescribed speeds
ONLY together with the measured ratio.

Receipt oracle table for any burning run (`runs/<TAG>/<TAG>.json`):

| key | must be |
|---|---|
| `combustion_total_M0_change` | 0 (bit-exact baryon conservation) |
| `combustion_event_energy_closure` (+ px/py/pz/jx/jy/jz) | identically 0 (matter + radiation per event) |
| `combustion_unconverted_canonical_bit_identity` | true (events touch only converted particles) |
| `combustion_adiabatic_event_canonical_bit_identity` | true; key is OMITTED on radiating runs by design |
| `combustion_events_hydro_commit_pass` | true (every event inside an accepted step) |
| `combustion_events_rejected` | informational: fail-closed per-particle refusals (sub-surface fuel at the interface, pressure-jump gate), retried each step — not errors |
| `combustion_prompt_radiated_comoving`, `combustion_radiation_energy`, `combustion_matter_delta_canonical_energy` | the radiation leg; matter delta is the gravitational-mass change |
| `combustion_first/last_ignition_t` | the burning window |
| `combustion_ignition_csv_ok` | true (else the run's front speed cannot be certified) |

### Example 3f — refusals and stop reasons you will actually meet

Everything here fails CLOSED with a named reason; none of these corrupt
state.

| message / stop_reason | meaning | fix |
|---|---|---|
| `--combustion requires an explicit --burn-rho-min > 0 ...` | ignition floor missing | add it (drip: 6.13e-7) |
| `--combustion requires exactly one front-speed selector` | none or both of `--burn-v` / `--burn-cs-frac` | pick one |
| `--combustion requires an explicit finite --burn-max-pressure-jump` | admissibility cap missing | add it |
| `combustion with artificial viscosity ...` | an explicitly disabled or missing event-time split | on a binary hold the split defaults on with combustion; explicitly add `--combustion-av-split` for a pinned recipe, or use `--no-bin-av` for the AV-free envelope |
| `combustion_av_split_requires_combustion_and_material_av` | `--combustion-av-split` with only one partner | it is the composition switch: arm both `--combustion` and `--bin-av` |
| `combustion_av_split_rebase_failed` | at a conversion, a particle's re-based material coordinate landed below the product cold branch (Subcold) or its base was malformed | report it with `combustion_av_split_*` from the receipt; do not weaken the check — a Subcold product means the event released less than the cold-curve difference |
| `--kdk-profile cannot be mixed ...` | a named profile beside individual KDK flags | drop one of them |
| `--combustion requires refreshed metric sources ...` | an integrator without refreshed sources (`--legacy-kdk`, or a source-free `--kdk-profile`) | use the production default (nothing to add) or `--kdk-profile synchronized`. The gate requires refreshed sources + `--k 1 --metric-inner 1`, not the profile name, so the production integrator (8 Picard passes) is admitted |
| `combustion_requires_cohesive_endpoint_staging` | an envelope flag broke the cohesive endpoint route (e.g. `--cond`, eps-centered flags) | remove it |
| `binary_rho_core_20pct` | star breathing (no `--bin-eq-rescale`) or contact with guards armed (no `--bin-merger`) | Example 3b envelope |
| `binary_rho_core_catastrophe` | a per-star core density left [0.01, 10] x its t=0 value with merger guards armed. It can be the tracker itself, for example when a core+envelope geometry on a merged mixed pair empties a centroid-centered averaging radius: in tests on a QS-QS pair and on a mixed pair the reading fell to zero in one step | check the receipt/snapshots before calling it physics; the effective hold resolver arms `--bin-core-guard-merged-maxrho` (not an active `merger.cfg` token), and receipts say which variable was used |
| `combustion_front_step_failed` | front CFL/event demand exceeded `--burn-max-substeps`; committed pieces are consistently in ledger + snapshot + CSV | raise the budget or lower `--courant` |
| `combustion_radiation_ledger_mismatch` | the applied radiative decrements disagreed with the module's ledger booking (a booking bug, not physics) | report it; do not trust the run |
| `cohesive_tensile_requires_cohesive_eos` | `--cohesive-tensile` on an EOS with P >= 0 everywhere — the stabiliser would be a silent no-op | remove the flag, or use a self-bound EOS |
| `cohesive_tensile_requires_material_staging` | `--cohesive-tensile` on an evolution route without the pair-potential ledger (whole-operator/constrained-midpoint mutants, or a staging conjunct broken by another flag) — the force would act unaccounted | run the ordinary synchronized route, or drop the flag |
| `cohesive_tensile_potential_budget_invalid` | the artificial-stress potential budget is not finite and positive (API misuse; the CLI never produces this) | fix the caller |
| `cohesive_tensile_potential_budget_exceeded` | the artificial-stress potential ledger E_AS exceeded 1e-2 of the total rest mass (10x the measured production peak) — the stabiliser was storing macroscopic energy, which is a numerics defect, not physics. Checked at the first force evaluation and at every accepted endpoint | inspect the `hold_cohesive_tensile_potential_*` scalars in the failure receipt (a mid-step stop writes no `hold_ts_*` series); do not weaken the budget to make the run pass |
| `cohesive_tensile_ledger_nonfinite` | the potential or work ledger produced a non-finite value | report it; do not trust the run |
| `collapse_imminent` | the lapse threshold tripped: an instrumented runaway-contraction endpoint, not a horizon and not by itself a consequence of combustion or prompt radiation | compare an exact accepted twin before making any causal statement; current evidence does not establish that burning or prompt loss prevents, hastens, or delays collapse |
| `remove_escapers_conflicts_rr_bt` / `--remove-escapers conflicts with --gw-reaction bt25 ...` | removal and the bt25 reaction were both armed without the v2 composition switch (the reaction certifies a fixed particle set) | add `--gw-reaction-requal-on-removal` (unit-certified, not yet tested in a full run), or disarm one partner |
| `rr_bt_requal_requires_rr_bt_and_removal` / `rr_bt_requal_requires_binary_hold` | `--gw-reaction-requal-on-removal` without both partners, or outside the binary hold | it is the composition switch: arm `--gw-reaction bt25` and `--remove-escapers` on a merger |
| `rr_bt_particle_set_changed` | the particle set changed under a live reaction anchor without a v2 notification — the flag-off fixed-set contract holding mid-run; no stale impulse was applied | a removal/reaction composition without the switch; see above |
| `rr_bt_requal_derivative_wait_exceeded` / `rr_bt_requal_startup_qualification_exceeded` | after a removal the reaction re-entered the startup contract on the survivor set and did not re-qualify inside startup's bounds (fade disabled) | arm `--gw-reaction-fade` (the bounds then open a fade episode and the run continues), or accept the stop as the operator refusing to radiate uncertified |
| `rr_bt_requal_notify_refused` / `escaper_seam_arrays_misaligned` | a removal seam transaction-order or array-alignment defect; state and ledgers untouched | report it; do not trust the run past the last applied step |

### Example 3g — burning WITH shock capture (the event-time entropy split)

Without the event-time entropy split, combustion and artificial viscosity
are mutually exclusive. The split (`--combustion-av-split`) composes them
and arms itself
whenever `--combustion` is on. The command below uses the SAME pair and
orbit as Example 3b:

```powershell
.\xcfc_evolve_eqrescale.exe merge `
  stars\QS_ABPR135_M135_N1010_n48.xstar stars\NS_SFHoHD_M135_N1010_n48.xstar `
  --n 64 --Lbox 40 --sep 18.5 --bin-vfac 0.6 --tmax 180 `
  --combustion --combustion-av-split `
  --burn-v 0.03 --burn-rho-min 6.13e-7 --burn-max-pressure-jump 10 `
  --tag BURN_AV --threads 16
```

(`--combustion-av-split` is armed by DEFAULT whenever `--combustion` is on,
so the flag above is redundant — kept because it is the command that was
actually tested. `--no-combustion-av-split` gives the AV-free envelope.)

Note what is NOT in that command. The binary hold compiles in its own physics
(route, C1 sampling, implicit kick2 with 8 Picard passes, merger guards,
courant 0.0625, passive GW extraction, and the AV bundle itself), so a
burning run does not need the hand-assembled envelope of Example 3b —
`merge` is enough. One default YIELDS to `--combustion` and says so in
the receipt (`hold_default_*`): escaper removal, whose ignition record is
keyed by particle index, which a compaction remaps. The endpoint ADM replay
is species-aware end to end and a burning run
selects it, but it is only as good as the run's ending: in a burning test
merger that stopped on `mass_left_grid`, that stop blocked the replay.

The source also has a separate explicit composition switch,
`--combustion-escaper-removal`: given together with an explicit
`--remove-escapers`, it puts the burn front's per-particle arrays into the
removal compaction. It is OFF by default and has not yet been tested in a
full run.
The removal default yields to `--combustion` either way; without the switch
an explicit `--remove-escapers` beside `--combustion` is refused.

**Because removal yields, the box is your only ejecta budget.** A burning
test merger with about 1000 particles per star ended this way at t = 697 of
a requested 1000: matter reached the metric grid edge and the run stopped on
`mass_left_grid`, with the remnant
nowhere near collapse (alpha_min 0.508 against a 0.25 threshold). Size
`--Lbox` for the ejecta you expect, and keep dx fixed when you do (n = 96 at
L = 60 has the same dx as n = 64 at L = 40).

What a test of this command measured, and why it is not a deflagration, is
in "Example 3g, continued" after Example 3h.

### Example 3h — prompt-radiation sensitivity template (not yet tested in a full run)

Every burning test so far used `F = 0`; this code has no neutrino
transport. The following is a **template, not an executed benchmark**
(build the two stars from the Example 1 table first):

```powershell
.\xcfc_evolve_eqrescale.exe merge `
  stars\QS_BD_M135_N1000_n48.xstar stars\NS_BD_M135_N1000_n48.xstar `
  --n 96 --Lbox 60 --bin-vfac 0.73 --tmax 1000 `
  --combustion --burn-v 0.03 --burn-rho-min 6.13e-7 `
  --burn-max-pressure-jump 10 --burn-radiated-fraction 0.5 `
  --tag BURN_RAD_F050 --threads 6
```

Pair it with the same input bytes and common options at `F = 0`,
but do **not** assume identical conversion events: prompt loss can change
event admissibility and the subsequent state. Compare event histories first,
then the source-closed ADM and radiation ledgers if both receipts are accepted.
No such pair has been run.

`F` is a bracket, not a measurement — see `docs/CONFIG_MANUAL.md` Sec. 1
(combustion) for how to choose it, and `docs/NOT_CERTIFIED.md` item 8d for
what is not certified.

### Example 3g, continued — what a test of this command measured

`--burn-v 0.03` is the PRESCRIBED speed. In a test of the Example 3g command
(about 1000 particles per star, `--n 64`) it did essentially
nothing. **Measured: this
command does not deliver a deflagration.** The countdown that paces the front
(`remaining_rest_distance`, src/xcfc_combustion.cpp:909-945) advances by
`v * alpha * dt / W` per step — over the whole ignition window
(t = 133.75..174.64, sum dt = 40.91, median alpha/W = 0.33) that is 0.40 code
units of rest travel = **0.48 particle spacings**, against a measured gap of
**2.08–2.63 spacings** at first kernel entry. A purely countdown-paced front
would have produced **zero** conversions here. All 27 happened because the
ratchet at :919-923 re-anchors `rem` to the current geometric gap whenever
that gap is smaller: the gaps were closed by MATERIAL MOTION, not by the
front. Per-particle countdown share chi = 0.04..0.52 (median 0.36; 0.81 even
under the most generous lapse), i.e. not one of the 27 was paced by 0.03c.
The delivered-speed estimator's median 0.186 c and ratio 6.2 are therefore
measuring advection, not burning.

**So this test is a mixing statistic of the QS/NS contact interface with a burn
label attached — it is not a measurement of a deflagration**, and no burning
speed may be quoted from it. To actually pace the front you need either a
much longer post-contact window (one particle layer at 0.03c costs ~0.4 ms of
coordinate time here, several times the whole run) or a faster speed law
(the `--burn-cs-frac` proxy of Example 3d).

WHAT THE SPLIT DOES, in one paragraph. On the entropy/material route the
thermal state is an invariant `sigma` read against the particle's OWN
species EOS. A conversion changes only the species byte, so after the event
the same number would be read against a different cold curve and a different
`Gamma_th`. The AV-off route escapes this by making the endpoint event the
authoritative material base for the WHOLE vector — which under AV would also
overwrite every UNCONVERTED particle's half-step base with the full-dt
predictor and double-count the first half-kick's heat. With the switch, only
the converted particles are re-based, onto the product EOS at the endpoint
density, exactly in specific internal energy. That density is the one the
whole kick2 fixed point uses, so the re-basing is exact rather than
approximate. The binding release is neither erased nor injected: it appears
because the product cold curve lies lower, so the same `u` maps to a larger
thermal coordinate.

What to read afterwards (`python tools\run_report.py runs\BURN_AV`):

The two `hold_default_*` values below are the values written by an earlier
executable; they are not the current resolver policy.

| key | meaning |
|---|---|
| `combustion_av_event_time_split` | the switch was armed |
| `combustion_av_split_events` / `_rebased_particles` | how often the split fired and on how many particles |
| `combustion_av_split_sigma_ratio_max` | largest product/reactant thermal-coordinate ratio; **> 1 is the binding release appearing as heat, by design** |
| `hold_default_bin_av` | earlier executable: `default_on`; the current resolver conditionally arms the split and keeps AV on |
| `hold_default_endpoint_adm_replay` | earlier executable: `yielded_to_combustion_refuses_endpoint_adm_replay`; current positive-duration holds keep replay on with combustion |

**A burning run gets its endpoint ADM pair.** The
replay is clone-only and species-aware, and runs on
the material-staging route combustion already requires. The combustion
census — which can declare the
run blown up via `combustion_baryon_mass_changed` or
`combustion_species_ledger_mismatch` — decides before the final replay, so
an inconsistent ledger cannot publish a converged ADM score. A burning run
made with an earlier executable has no endpoint pair; the readers' automatic
caveat fires on exactly that case (`combustion_selected` and no replay). The split itself is unit-certified only
(T0 arm `t0cav_*`: internal energy preserved to 0 relative error, the
re-based coordinate matching the closed-form prediction to one ulp, the
endothermic direction and every malformed base refused); the live
composition has been tested in full runs, but its conversion counts are not
calibrated front measurements (see [`STATUS_MATRIX.md`](STATUS_MATRIX.md)).

Refusals you may meet on explicit override arms:
`combustion with artificial viscosity ...` (the split is absent/off),
`combustion_av_split_requires_combustion_and_material_av`
(the switch without one of its partners), and
`combustion_av_split_rebase_failed` (a converted particle's re-based
coordinate landed below the product cold branch — report it with the
`combustion_av_split_*` receipts; do not weaken the check).

## Example 4 — movie

```powershell
python analysis\make_movie_views2.py --run runs\NSQS_T250 `
  --out runs\NSQS_T250\nsqs_xcfc_proj.mp4 `
  --mode proj --grid 240 --dpi 96 --fps 18 --every 1 --hold 18 `
  --span 30 --wide-span 58 --ejecta-rmin 25 --no-baryons --jobs 3
```

~5 min; checks per-frame mass closure and refuses on residual > 1e-10.
`--single VIEW[:ZOOM]` renders one panel instead of the 2x2 grid on the same
scales; the full flag reference and worked examples live in
[MANUAL_MOVIES.md](MANUAL_MOVIES.md).

## Example 5 — A/B experiment arms

One physics variable per step, via configs: `ARM_ON` against `ARM_AV` isolates
the AV coefficients (time-dependent against constant), `ARM_AV` against
`ARM_OFF` isolates the equilibrium import. The two control configs also switch
off two diagnostics, the endpoint ADM replay and the passive GW extraction:

```powershell
# treatment (best physics) vs constant-AV control vs pre-fix import control
.\xcfc_evolve_eqrescale.exe merge A.xstar B.xstar --tmax 40 --tag ARM_ON
.\xcfc_evolve_eqrescale.exe merge A.xstar B.xstar --tmax 40 --tag ARM_AV `
  --config configs\merger_legacy_av.cfg
.\xcfc_evolve_eqrescale.exe merge A.xstar B.xstar --tmax 40 --tag ARM_OFF `
  --config configs\merger_legacy_import.cfg
```

## Example 6 — initial-data-only check (before any long run)

```powershell
# this route does not create its output directory
New-Item -ItemType Directory -Force runs\id_check | Out-Null
.\xcfc_evolve_eqrescale.exe --binary-from-stars A.xstar B.xstar `
  --config configs\id_check.cfg --n 64 --Lbox 40 --sep 18.5 --bin-vfac 0.6 `
  --tmax 0 --field-dump runs\id_check\fields.bin --tag ID_CHECK `
  --outdir runs\id_check
```

Read `binary_eq_rescale_*`, `binary_sep_t0`, `binary_init_P_total_norm`,
`binary_f_circ_measured` (a diagnostic lower bound — trajectory fits remain
the authority for launch speed).

## Benchmarks

The reference configurations this code is scored against are the NS-QS
1.35+1.35 and 1.2+1.2 pairs of arXiv:1908.02501 and the cross-engine QS-QS
check. Certification status is in
[`STATUS_MATRIX.md`](STATUS_MATRIX.md) and
[`NOT_CERTIFIED.md`](NOT_CERTIFIED.md).

## Orbit guidance

The launch-window rule (sep and vfac together) is MANUAL_MERGER.md Sec. 4.0:
per-star launch speed w = vfac * 0.5 * sqrt(M_tot/sep); keep
**sep ≈ 2.4–2.5 × R per star** (AREAL radius — ≈ 1.25 × (R_A+R_B); use the
`R_areal` line `--inspect-star` prints) and **sqrt(M_tot/sep) ≲ 0.4 c**.
A `merge` command without `--sep` (Example 3, for instance) launches at the
auto-derived `1.3*(Rbar_A+Rbar_B)`. Check that value against the second rule
for compact stars: Rbar is the ISOTROPIC radius, smaller than R by
(1+M/(2Rbar))², so the NS_BD_M135 pair derives 15.57, where v_circ = 0.42 c.
Pass `--sep` when the derived value is too small for your pair; the receipt
records the launch separation in `binary_sep_t0` and whether it was derived
in `binary_sep_derived`.

`--bin-vfac 0.6` (default) is a deliberate eccentric capture — with no
radiation reaction (see Example 2c) a circular binary would never merge. Consequences: single pericenter
compression, bounce, slow remnant assembly, few tidal arms. For a
high-J merger with tidal arms use `--bin-vfac 0.72-0.75` (just under the
QS pair's measured circular fraction ~0.78 at sep 18.5; the receipt's
`binary_f_circ_measured` is the honest per-pair reference) with a longer
`--tmax`. Quote the eccentricity; never call these quasi-circular inspirals.

## Threads

Default = ALL available cores (the executable only pins OpenMP when
--threads N is given; configs carry no thread count). On the 6-core/12-
thread machine of the cost table below the heavy metric solves are
memory-bandwidth bound and --threads 6 was measured fastest for production
holds; pass it explicitly if you want that behavior.

## Costs measured on the i7-10710U (6 workers)

| config | wall |
|---|---|
| star build, N~1000-1400, relax 1000 | 2-3 min |
| merge N=2642, n=64, tmax=180 | ~25-35 min |
| merge N=8896, n=96, tmax=540 | ~10.5 h |
| views2 movie, ~220 frames | ~5 min |

## Reading a run (works on EVERY run directory)

Two commands cover everything after any run, whatever way it ended:

```powershell
# THE unified report: identity, how it ended (instrument endpoint vs
# failure, in words), physics armed, conservation, merger outcome, ejecta
# with the quark/hadronic species split, GW extraction + reaction/brake
# ledgers, Omega(r) rotation & viscosity, tidal k2/Lambda (analytic +
# measured), and a plain-language summary.  Every number carries its
# provenance tag and its window/bin.  Heavy sub-tools auto-skip on huge
# runs and print the exact command to run them; --full forces everything,
# --fast skips them, --report r.json / --out r.txt persist it.
python tools\run_report.py runs\<TAG>

# the movie (quark BLUE, nuclear AMBER on mixed pairs; collapse stamp)
python analysis\make_movie_views2.py --run runs\<TAG> --out runs\<TAG>\movie.mp4 --mode proj --by-material
```

`tools\explain_run.py runs\<TAG>` remains the focused narrative reader
(run_report embeds it as an appendix); `tools\xcfc_gw_plot.py` renders the
GW profile + spectrogram on extraction runs (run_report calls it
automatically when the data exist).

## Where the deeper documentation lives

`docs/XCFC_TWO_STAGE.md` (artifacts, refusals, receipts),
`docs/MANUAL_MERGER.md` (merger flag semantics), the built-in help
`--binary-id-help`, `--bin-av-help`, `--combustion-help`, `--list-eos`
(printed by the executable), `docs/STATUS_MATRIX.md` and
`docs/NOT_CERTIFIED.md` (what is and is not validated; read them before
trusting any run class).
