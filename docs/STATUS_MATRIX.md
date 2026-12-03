# XCFC capability, default, and certification matrix

This is the canonical status record for the relativistic XCFC binary driver.
Other manuals explain individual options, but when their wording differs from
this file, this matrix controls until both are updated together.

XCFC is a standalone implementation, not a port or mutation of the Newtonian
solver. Newtonian `src/main.cpp` and `Makefile` are outside this matrix. Only
repository build portability is shared: the independent build scripts expose
the same `-Portable`/`-OutDir` interface, without sharing solver code or
runtime behavior.

## Scope

This matrix describes the XCFC source shipped in this repository
(`src/xcfc*.cpp`, `src/xcfc*.hpp`). Every capability listed below is present
in that source. The flags, raw initializers, and effective defaults in the
matrix are read from the option parser and the default resolver in
`src/xcfc_main.cpp`.

The evidence cited here has two origins:

- The test harnesses in `src/tests/` and the selftest arms in
  `src/xcfc_main.cpp`. Group A is the non-physical check list run by
  `tools/run_unit_checks.py` (it calls no star solve and no `evolve()`).
  Group B (physical star and initial-data harnesses) and Group C (harnesses
  that call `evolve()`) are listed by that tool as skipped and are run by
  hand. The results obtained are Group A 26/26, a bounded Group B set 4/4,
  and a bounded Group C set 3/3, on one Windows machine.
- Merger tests at fixed, low particle number: at most 1200 realized
  particles per star, on a 64³ grid (one short test on a 96³ grid). They
  cover mergers with and without combustion, a test with half the default
  time step, and a test with the front speed tied to the sound speed.

The merger tests show that the code runs and that its ledgers close at this
resolution. They are sensitivity tests at fixed particle number, not
convergence tests. A stop at `collapse_imminent` is runaway-contraction
evidence, not a horizon or black-hole detection. The sound-speed front test
is software/model sensitivity evidence, not calibrated front physics.

The word "default" has four distinct scopes:

1. **Raw initializer** means a `RunCfg`/`EvoParams` field before route
   selection. Most optional fields initialize off. This is an API
   implementation detail, not the user-facing merger policy.
2. **Route seed** means values selected by `--binary-superpose` or
   `--binary-from-stars` before the compiled policy resolver.
3. **Effective binary hold** means the final state after
   `resolve_binary_hold_physics_defaults()` for a binary route with
   `tmax > 0`. This is the canonical meaning of "compiled default" below.
   The resolver does not apply to `tmax = 0`, single-star evolution, or test
   harness object defaults.
4. **Bare `merge`** additionally auto-loads `configs/merger.cfg`. That file has
   no active physics selectors; its active tokens change only output cadence.

## Canonical matrix

"Test/evidence present" names the harness, source fixture, or kind of merger
test behind each row. "Certified" is deliberately narrower than implemented,
compiled, test-covered, or tested in a full run.

| Capability | Raw/route seed | Effective positive-duration binary hold | Active `merger.cfg` value | Main override | Implemented | Test/evidence present | Scientific/certification status |
|---|---|---|---|---|---|---|---|
| Equilibrium artifact rescale | Raw off | ON on artifact-import routes | None | `--no-bin-eq-rescale` | Yes | Resolver/T0 source; merger tests at up to 1200 particles per star | Production numerical default; not a continuum certificate |
| Production artificial-viscosity bundle | Raw off | ON: binary AV, Balsara limiter, and time-dependent alpha; the time-dependent alpha yields to explicit constant coefficients (`--bin-av-alpha`/`--bin-av-beta`) | None | `--no-bin-av`/`--no-av`; `--no-bin-av-balsara`; `--no-bin-av-time-dependent-alpha` | Yes | Resolver/T0 source and merger tests | Shock-capture implementation; not independently calibrated (evidence is limited to at most 1200 realized particles per star) |
| Combustion | OFF | OFF; explicitly opt-in | None | `--combustion` plus mandatory front/admissibility controls (`--burn-v` or `--burn-cs-frac`, `--burn-rho-min`, `--burn-max-pressure-jump`) | Yes | Module/evolve tests; one merger test with a fixed front speed (35 conversions) and one with a sound-speed front (1133 conversions), with exact event/M0 closure in both | Tested in full runs at fixed N, but delivered-front-speed and causal-remnant claims are not certified; the sound-speed front is a detonation proxy only |
| Combustion/AV event-time entropy split | Raw off | ON when combustion and AV are both requested; AV remains on | None | `--combustion-av-split`; `--no-combustion-av-split` restores the AV-free burning envelope | Yes | Focused evolve tests; in the two combustion merger tests, 35/1133 particles were re-based across 21/458 events | Implemented, test-covered, and tested in full runs; conversion counts are model/interface evidence, not calibrated front measurements |
| Endpoint ADM replay | Raw `RunCfg` off; the binary route seed turns it on unless `--legacy-kdk` came first | ON on the production material route, **including combustion**; yields to `--legacy-kdk`; a named `--kdk-profile` sets its own value afterwards | None | `--endpoint-adm-replay` / `--no-endpoint-adm-replay` | Yes | Focused replay tests; two merger tests that differ only in combustion, with 1/13 replay calls and finite residuals | Diagnostic evidence at fixed N; roughly 1.03% ADM drift in those tests remains above the preferred 1% tier and is not continuum certification |
| Production integrator/material route | Binary route seed: implicit kick2 with 3 passes and exact metric work on (raw: 0 passes, off) | Implicit kick2, 8 passes; material/entropy staging; exact metric work off. Not applied with a named `--kdk-profile` or `--legacy-kdk` | None | `--implicit-kick2 N` (1-8), `--exact-metric-work` / `--no-exact-metric-work`, `--kdk-profile NAME` | Yes | Resolver/T0 source and merger tests | Numerical production policy; ordinary evolution is not an exact conservation proof |
| C1 metric sampling | Raw off | `--bin-c1-all` and consistent sampling ON | None | `--no-bin-c1-all`, `--no-bin-c1-consistent`, `--bin-c1-direct`, `--bin-c1-beta`, `--bin-fixed-h-deposit-adjoint` | Yes | Focused tests, merger tests, and a short 64³/96³ grid comparison | Numerical default; the 96³ grid does not improve J/ADM and changes the shift-sector torque balance, so remaining particle/grid torque is not certified away |
| Merger and collapse guards | Raw: merger guard off; lapse threshold 0.25, inactive without the merger guard | Merger guard and lapse detector ON | None | `--no-bin-merger`, `--bin-collapse-alpha 0` | Yes | Resolver/T0 source and merger tests | A lapse stop is runaway-contraction instrumentation, not a horizon or black-hole detection |
| Merged-core max-density guard | Raw off | ON with the merger guard | None | `--no-bin-core-guard-merged-maxrho` | Yes | Selected in merger tests at up to 1200 particles per star | Implemented and tested in full runs; the case that motivated it (a false guard stop long after the merger of a quark star with a neutron star) has not been repeated with it |
| Escaper removal | Raw off | ON, but yields to combustion, J projection, the legacy drag, exact metric work (explicit, or through the `conservative`/`projected` profile), and `bt25` without requalification | None | `--remove-escapers` / `--no-remove-escapers` | Yes | One quark star + neutron star merger test at about 1000 particles per star: exact event/M0 ledgers and no mass collecting at the box wall | Works as designed in that one test; no matched control |
| Passive GW extraction | Raw off | `cfc-quad` ON; yields to the diagnostic J brake | None | `--gw-extract off\|cfc-quad` | Yes | Merger tests write complete `gw.csv` streams, but those streams mark the source rows after T0 as inconsistent | Leading quadrupole source diagnostic only; the streams are not eligible for a balance check and have no wave-zone, flux, or waveform certification |
| `bt25` GW reaction | OFF | OFF; opt-in | None | `--gw-reaction bt25`, optional `--gw-reaction-fade` | Yes | Bridge/module tests and merger tests on eccentric orbits | Operational; `campaign_certified` is false; no quasi-circular, ADM/Bondi, or Schott certification |
| Removal + `bt25` composition v2 | OFF | OFF because requalification is opt-in | None | `--gw-reaction-requal-on-removal` with both partners | Yes | Bridge/module/T0 tests | Implemented and unit-test covered; **not yet tested in a full run** |
| Combustion + escaper removal | OFF | OFF; combustion makes default removal yield, with or without the switch | None | `--remove-escapers` together with `--combustion-escaper-removal`, both explicit; `--no-combustion-escaper-removal` | Yes | No harness in `src/tests/` and no selftest arm references the switch; it has not been tested in a full run | **Not tested and not certified** |
| Courant factor | Raw 0.25; binary route seed 0.125 | `0.0625` | None | `--courant X` | Yes | Resolver/T0 source; merger tests at the default and at half the default (`0.03125`) | Halving Courant reduced endpoint/worst J drift by 26.7%/22.9%, but worst J stayed above 1% and aligned-time ADM was unchanged; fixed-N sensitivity, not temporal or particle convergence |
| Cohesive tensile correction | Raw off | AUTO: on when either evolution EOS can reach negative pressure, otherwise off | None | `--cohesive-tensile` / `--no-cohesive-tensile` | Yes | A quark-star merger test with the correction on and off, plus merger tests at up to 1200 particles per star | Numerical stabilizer, not physical surface tension; coefficient remains uncalibrated |
| Diagnostic/output cadence | Raw: diag 2, ADM 10, print 2000, snapshots 0; binary seed: 1/10/1/0 | 1/10/1/0 before config | diag 1, ADM 10, print 20, snapshots 8 | `--diag-every`, `--adm-every`, `--print-every`, `--snap-every` | Yes | Config and receipt echoes | Operational metadata, not physics evidence |
| Exact production HCP count mode | N/A | N/A; standalone and non-evolving | None | `--count-lattice --N N` (no other option is accepted) | Yes | Example query: target 1200 gives realized 1195; no TOV/ID/solver/evolution/write | Establishes the builder-count projection only; not a star artifact or scientific validation |
| Static ID/relaxation acceptance propagation | N/A | Required solves, recovery, finite-state, completion, and reclosure status must be accepted before artifact writing | None | No CLI bypass | Yes | Group A status-gate fixtures (`src/tests/xcfc_id_status_test.cpp`) and the bounded Group B set 4/4 | Bounded software/solver evidence only; Group B does not certify dynamical hold |
| Transactional primitive-recovery batches | N/A | Rejected batches commit neither particle state nor accounting; accepted batches commit atomically | None | No CLI override | Yes | Focused transaction fixture, Group A 26/26, Group C 3/3, and merger tests at up to 1200 particles per star | Bounded fixed-N evidence; still not high-resolution or independent scientific validation |
| Relativistic sound-speed invariant | N/A | Every consumer requires finite `0 <= cs^2 < 1` | None | No CLI override | Yes | Group A boundary/acausal fixtures and merger tests at up to 1200 particles per star | Software and bounded fixed-N evidence; not EOS, physical causality, front-speed, or remnant certification |
| Portable repository build and standalone-XCFC Group A orchestration | N/A | N/A | None | Build-only `-Portable`, `-OutDir`; XCFC test-only `-GroupAOnly`/`-RunGroupA` | Yes | Windows portable XCFC and Newtonian compiles passed; XCFC Group A passed 26/26 | One-machine build/software evidence; the Newtonian executable was not run in that check, no hosted CI run exists, and no production physical selftest was run |

Therefore the effective cadence of a bare `merge` is diagnostics every 1,
stage ADM every 10, console print every 20, and snapshots every 8. A raw
positive-duration binary route without `merger.cfg` uses 1/10/1/0.

## Default yield rules that matter most

- Combustion does **not** disable AV when the event-time split is left at its
  conditional default. Explicitly disabling the split restores the historical
  AV-free burning envelope.
- Combustion does **not** disable endpoint ADM replay. A replay can still be
  unavailable at the final stop if the stop reason is not eligible, for
  example when the run stops because matter left the grid
  (`mass_left_grid`).
- Combustion makes default escaper removal yield. The two compose only when
  `--remove-escapers` and `--combustion-escaper-removal` are both given
  explicitly; `--remove-escapers` with `--combustion` alone is refused. The
  composition switch is off by default, not tested in a full run, and
  uncertified.
- `bt25` remains off. When explicitly combined with removal it needs
  `--gw-reaction-requal-on-removal`, which is unit-test covered but has not
  been tested in a full run.
- Passive extraction is on only in the effective positive-duration binary
  hold scope. Saying simply "extraction defaults on" without that scope is
  incomplete.

## Current parser and control-flow status

One source-level issue is open: named KDK profiles are applied after the
compiled-default resolver and can change final endpoint semantics. The
resolver also marks Courant as set, preventing later profile-specific Courant
values. For a run that names a profile, the receipt, not the profile
description, is authoritative. No test drives the full parser through every
named profile.

## Evidence anchors

In the shipped source:

- Default resolver and T0 fixture: `src/xcfc_main.cpp`
- AV split and combustion replay fixtures:
  `src/tests/xcfc_combustion_evolve_test.cpp`
- Removal/reaction composition fixtures:
  `src/tests/xcfc_rr_bt_bridge_test.cpp`
- Safe-failure fixtures: `src/tests/xcfc_id_status_test.cpp` and
  `src/tests/xcfc_cohesive_evolve_test.cpp`
- Exact production-shared HCP counter: `src/xcfc_tov.cpp` and
  `src/xcfc_main.cpp`
- Portable build/test entry points: `build.ps1`, `build_xcfc.ps1`,
  `build_xcfc_tests.ps1`, and `tools/run_unit_checks.py`; `build.ps1` builds
  the Newtonian executable, and Newtonian `src/main.cpp` and `Makefile` are
  independent from XCFC

Results of the merger tests (fixed particle number, at most 1200 particles
per star):

- With and without combustion (1195 particles per star, `tmax=180`): the
  burning test has exact zero conversion M0/E/P/J event closure, while both
  have about 1.2% endpoint J drift and about 1.03% endpoint-replay ADM drift
- Half the default Courant factor, no burning: endpoint/worst J drift is
  0.881%/1.215% versus 1.202%/1.577% at the default, while common-time stage
  ADM is unchanged. This identifies a temporal contribution to J but leaves an
  approximately 1% residual most consistent with the spatial/method floor and
  establishes no convergence order
- Finer grid, short test: the 96³ grid reaches normal `t=40` and all gates
  pass, but endpoint/worst J is 0.187%/0.188% versus 0.105%/0.116% at 64³,
  stage/replay ADM also increase, and the recomputed initial metric changes J0
  by 0.272%. The fixed-h deposit clamp changes from 100% mass at 64³ to 23.3%
  at 96³ at T0, and the shift-sector torque remainder changes most; this
  establishes sensitivity, not convergence
- Sound-speed front (detonation proxy): the test reached normal `t_end` with
  exact event/M0 closure, but has 1.51% endpoint J drift and remains a single
  fixed-N model-sensitivity test

A receipt describes the defaults of the binary that wrote it.

## Particle-count terminology

`--N` is a lattice **target**, not a guaranteed realized particle count. A
validation record needs both `N_target` and `N_realized` for each star. The
fixed-N evidence cited in this file uses at most 1,200 realized particles per
star. The exact EOS-independent production HCP tuner reports target 1200 ->
realized 1195 (`--count-lattice --N 1200`). That count-only result creates no
star artifact and supports no physical or scientific claim.
