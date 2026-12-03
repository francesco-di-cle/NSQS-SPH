# XCFC gravitational radiation: extraction, reaction, and certification

This is the authoritative guide for gravitational-radiation accounting in the
XCFC merger driver. It covers the legacy inline `--binary-superpose` route and
the reusable `--binary-from-stars` route.

The canonical distinction between raw selector defaults, the effective
positive-duration binary-hold policy, active config tokens, and certification
status is [`STATUS_MATRIX.md`](STATUS_MATRIX.md).

Commands in this guide call the executable `xcfc_evolve_g1.exe`, the name
produced by the manual `g++` command in
[`XCFC_TWO_STAGE.md`](XCFC_TWO_STAGE.md). `build_xcfc.ps1` builds the same
program from the same sources as `xcfc_evolve_eqrescale.exe`; use whichever
name you built.

The important result is also the main limitation: the code has an
independent full-matter quadrupole stream, exact ledgers for the reaction
source actually applied, and an experimental full-matter leading-quadrupole
2.5PN reaction (`bt25`) — wired into the production driver but not
certified — that has run continuously through contact and into a
remnant. The active `bt25` source is the fixed baryon rest-mass distribution;
the passive `rho_Q` extractor is an independent comparison, not the reaction
source. This is operational evidence, not a matched-run certification (a
certificate built on a matched family of runs) of a physical GW
energy/angular-momentum budget or a quasi-circular inspiral. The legacy
reaction remains a two-centroid pre-contact approximation that cannot react an
asymmetric remnant. The lower-derivative `bds25` selector is recognised and
refused; it is not implemented.

Do not turn a clean bookkeeping identity into a physics claim. Certification
requires all three of the following to agree within a measured uncertainty:

1. the matter/near-zone change;
2. the independently extracted outward GW flux;
3. the selected reaction model, including its near-zone (Schott) terms.

## 1. What is implemented

The selectors are:

```text
--gw-extract off|cfc-quad                    # raw/off-route: off; effective positive-duration binary hold: cfc-quad
--gw-every 1                                 # optional; only 1 is accepted
--gw-reaction off|legacy-bulk25|bds25|bt25   # default: off; bds25 is refused
--gw-reaction-scale F                        # legacy-bulk25 only, 0 <= F <= 10
--gw-frame-fit-samples N                     # bt25 only, 9 <= N <= 512, default 32
```

`--gw-extract cfc-quad` is passive. It does not alter momenta, energy, the
timestep, or the reaction force. It writes `OUTDIR/gw.csv` once per accepted
step and flushes every row.

`--gw-reaction legacy-bulk25` selects the existing two-fixed-group,
centre-of-mass bulk drag. It is useful for controlled pre-contact studies, but
it is not a general full-matter 2.5PN radiation-reaction operator:

- it treats the original A/B particle groups as two bulk bodies;
- it is constructed to have zero net force;
- it switches off when the separation reaches `Rbar_A + Rbar_B`;
- it cannot radiatively damp a post-contact or asymmetric remnant;
- it does not provide recoil.

The old spellings remain as deprecated aliases:

```text
--bin-rr             == --gw-reaction legacy-bulk25
--bin-rr-fac F       == --gw-reaction-scale F
```

Use the new names in new runs. A non-unity scale is an A/B diagnostic,
not a physical normalization and not certification-eligible. `--gw-reaction
off` conflicts with the deprecated `--bin-rr`; the two scale spellings also
conflict if both are present.

The following command is intentionally rejected:

```bash
./xcfc_evolve_g1.exe ... --gw-reaction bds25 ...
```

`bds25` names the lower-derivative Blanchet--Damour--Schaefer family. The
selector is recognised and refused; the model is not implemented. Refusing
without a fallback is deliberate: silently running another model under that
name would be scientifically wrong.

Both extraction and reaction require a binary evolution with `--tmax > 0`.
They are not initial-data-only options.

### `bt25`: full-matter leading-quadrupole 2.5PN reaction (production-wired, experimental)

`--gw-reaction bt25` couples the production bridge
(`src/xcfc_rr_bt_bridge.*`) to the noise-conditioned rest-mass operator in
`src/xcfc_rr_bt.*`. The fixed `2/5` coefficient is part of the implementation;
there is no fitted amplitude or user scale. The active schema-5 path is:

- **Exact low-order source moments.** At every accepted endpoint, bit-fixed
  baryon rest masses and particle transport velocities give `Q` and `Qdot`
  algebraically about the instantaneous baryon centre of mass. Here “exact”
  means exact for those discrete particle arrays and fixed masses. Higher time
  derivatives are not algebraically exact. Passive `rho_Q` moments in `gw.csv`
  remain independent comparison telemetry; the old `rho_Q -> Q5` affine-
  adjoint path survives only as a regression oracle and is not production
  `bt25`.
- **Separated causal derivative closure.** A long causal degree-5 fit to exact
  `Qdot` supplies `Q2 = Qdd`. A separate short causal degree-2 fit supplies
  `Q3`. The short estimator is an empirically gated, explicitly band-limited
  quasi-monochromatic closure, not exact `Q5`, not a universal `Q3`
  reconstruction, and not a claim that its cross-span spread is a generic
  error bar.
- **Schema-5 window and startup controls.** The period-selected short span is
  kept separate from a newest-nine-row cadence floor. The effective nominal
  span drives the `H`, `0.8H`, `0.6H`, and held-out prediction fits; both the
  delivered-span and pre-floor gap tests must pass, so cadence widening cannot
  hide a hole. A cap conflict or an `omega*H` value outside the tested envelope
  fails closed; `omega*H <= 0.30` is the calibrated passband. Before the first
  ledger anchor, candidates must remain continuously eligible for the startup
  qualification interval. A C2 homotopy then raises the reaction smoothly from
  zero to full strength over one resolved long-fit history span.
- **Bounded joint work/torque closure.** Starting from the resolved
  monochromatic tensor, an SO(3)-covariant joint solve finds the minimum bounded
  STF correction inside one trust radius. The operational gates allow at most
  a 5% torque residual and 20% energy residual, with an independent exact
  rest-mass RMS force cap of 5% of the pattern acceleration. These are explicit
  unmatched-flux budgets, not exact instantaneous flux matching and not Schott
  terms.
- **Transactional material application.** The bridge prepares a complete
  trapezoidal specific-canonical-momentum impulse without mutating live state.
  The evolver recovers and validates trial momentum/material arrays, checks the
  actual `Delta sum(m eps)` against the work quadrature, durably commits the
  proposal/telemetry, and only then swaps the validated arrays into the live
  state. Failure rolls back; a successful impulse and its ledgers advance
  exactly once.

The mode requires binary evolution, `--gw-extract cfc-quad`, an every-step
constraint solve, refreshed endpoint sources, and implicit kick2. The source
certificate may be exact metric work or the cohesive entropy/material route's
endpoint-staging predictor; the receipt records which was used. Combustion,
generalized-leapfrog, whole-operator, and constrained-midpoint routes remain
refused. Mixed-EOS recovery/application branches are wired, but the
end-to-end schema-5 test below used a same-EOS pair and does not validate the
mixed-EOS path. Before activation, named derivative-quality startup states may
wait without applying.
After the first valid anchor, any refusal is terminal: the force cannot
silently stop or thin.

There is no star tag, centroid cutoff, or contact switch;
`--gw-reaction-scale` is refused with `bt25`. The force acts on every particle
and remains available through contact, merger, and an asymmetric remnant.

Telemetry is one schema-5 row per accepted endpoint in
`OUTDIR/gw_rr_bt.csv`, including authoritative accept/flux codes, exact
rest-source moments, long-`Q2` and short-`Q3` evidence, cadence/window and
startup state, activation, force/work/torque gates, material-work defect, and
applied cumulative `dJ`/`dEps`. The `hold_rr_bt_*` receipt block carries run
totals and extrema. The older Q5/Schott-shaped prefix is compatibility
telemetry, not a current certificate. Its legacy Schott fields are deliberately
zero-valued; the legacy balance-shaped fields may be nonzero compatibility
diagnostics and still are not physical balance terms.

### Reading a `bt25` run's conservation numbers

The applied sink also accumulates into the shared `dJ_rr_cum` /
`dEps_rr_cum` ledgers, so every instrument that already removed the legacy
drag removes `bt25` too and needs no special case:

- `dJ_balance = J - J0 - dJ_rr_cum` and the `hold_dJ_balance_residual_*`
  keys are the NUMERICAL residual. Score those, never the raw `J` change:
  a radiating run is *supposed* to lose J.
- on integrated-`eps` routes, the per-step eps budget subtracts the applied
  reaction work, so `eps_budget_identity_closure` remains a numerical residual
  (`eps_budget_rr_canonical_work_applied` exposes what was removed). On the
  cohesive entropy/material route, which the end-to-end test below used, that
  legacy eps budget is `NOT_EVALUABLE` by design; use the actual transactional
  `dEps_rr_cum` together with the material sigma-tail representation closure,
  without interpreting either as ADM/Bondi energy.
- the J-attribution seam carries the impulse in its OWN additive channel
  (`jdec_bt_sum`, `jdec_ts_bt`), because the impulse is an endpoint state
  edit rather than a force inside `wk.F`; routing it through the legacy
  `Crr` slot would cancel out of the closure identically.
- `hold_rr_dJ` / `hold_rr_dEps_canonical_work` carry the TOTAL applied sink
  for either model; `hold_rr_bt_*` is the `bt25`-only mirror. `hold_rr`
  keeps its legacy meaning (the two-centroid drag) and is FALSE under
  `bt25` — use `hold_rr_bt`, or `gw_reaction_selected`, to ask "was a
  reaction applying?".
- ADM mass-energy drift is NOT a clean numerical verdict with any reaction
  live: part of it is genuinely radiated. The receipt says so
  (`hold_diag_adm_rr_physical_balance_evaluable=false`), and canonical-eps
  work must never be subtracted from it to "correct" it.

`tools/explain_run.py` states all of the above in prose, including the
radiated totals and the module's gate health, and its selftest-covered
counterpart `tools/xcfc_gw_flux.py` accepts `bt25` receipts (a `bt25` arm in
`--selftest` covers that acceptance).

Two fail-closed seams protect the reading: the receipt refuses to be written
if the `bt25` selector and evolve()'s echo disagree, or if the module was armed
and fed endpoints but never applied a single impulse. Module refusals raised
at a completed step boundary remain on the ledger-salvage whitelist, so a run
that radiated and then hit a gate still reports how much it removed.

Three honest limitations are recorded rather than hidden:

- Ordinary KDK `gw.csv` rows remain phase
  `post_drift_pre_kick2_constraint`; they are not simultaneous full-step
  endpoints. `gw_extraction_balance_eligible` and
  `gw_reaction_certification_eligible` therefore remain false on an
  ordinary-KDK merger run, including the end-to-end test below, even though
  the reaction's own endpoint-staging certificate passes.
- Schema 5 contains no exact `Q5`, analytic Schott map, or ADM/Bondi energy
  closure. `dEps_rr_cum` is the actual particle-energy transaction, not an
  outward GW energy flux. Projection residuals and activation bypass are
  explicitly not Schott terms.
- A successful single run does not replace the grid, particle, cadence, box,
  orientation, matched-reaction-off, and orbit-class ladders in sections 6 and
  7. In particular, the end-to-end test below is an eccentric capture, not a
  quasi-circular validation.

`configs/merger.cfg` has no active extraction or reaction token. On a
positive-duration binary run extraction defaults to `cfc-quad` and the
reaction stays off; select a reaction explicitly on the command line. The
config does not turn exact metric work on. On the cohesive entropy/material route, `bt25`
accepts the endpoint-staging predictor as its source certificate; exact metric
work is the stronger alternative. Quote `hold_rr_bt_source_certificate` with
the result.

### Operational schema-5 evidence (not a certification)

The evidence is one end-to-end merger test. It used two copies of one
neutron-star artifact built with `configs/eos_NS_SFHoHD.cfg` (nominal
gravitational mass 1.1 solar masses and baryon mass 1.190553 solar masses
each; 1063 particles each), `n=64`, `Lbox=40`, separation 18.5,
`bin-vfac=0.6`, and 16 threads. It reached `t=192` with `stop_reason=t_end`,
1982 accepted steps, and a merged final separation of 2.66. The movie
[`nsns_radiation_reaction.mp4`](../videos/nsns_radiation_reaction.mp4) shows
a merger with this setup.

The PowerShell command for a test of this kind is:

```powershell
.\xcfc_evolve_eqrescale.exe `
  --binary-from-stars stars\NS_test_SFHO11.xstar stars\NS_test_SFHO11.xstar `
  --config configs\merger.cfg `
  --gw-extract cfc-quad --gw-reaction bt25 `
  --n 64 --Lbox 40 --sep 18.5 --bin-vfac 0.6 --tmax 192 `
  --snap-dir runs\gw_bt25 `
  --field-dump runs\gw_bt25\fields.bin `
  --tag GW_BT25 --outdir runs\gw_bt25 --threads 16
```

Build the star artifact `stars\NS_test_SFHO11.xstar` and create the output directory
first.

In this test the schema-5 stream contained 1983 contiguous rows. The reaction
first became ready at `t=14.688`, first applied an impulse at `t=14.843`, and
committed 1886 impulses. The receipt placed the continuous C2 ramp completion
at `t=24.828` (the first sampled row with activation exactly 1 was
`t=24.964`). All 1887 `physical_flux_valid=1` rows remained ready, including
241 rows at `t>=180`.
Ready-row extrema stayed inside their declared gates: long-`Q2` disagreement
0.00793/0.10, short-`Q3` spread 0.0883/0.09, held-out residual 0.261/0.325,
unactivated force ratio 0.0371/0.05, torque residual 0.0500/0.05, energy
residual 0.1667/0.20, and `omega*H=0.176` inside the calibrated 0.30 passband.
The reaction applied `Delta Jz=-0.08863` and
`Delta sum(m eps)=-0.004647`; both are transaction ledgers, not by themselves
an ADM/Bondi balance.

This establishes that `--gw-reaction bt25` operates through a merger and
post-contact remnant while passive GW extraction continues. It does **not**
certify the physical reaction model, a converged waveform, a quasi-circular
inspiral, or an ADM+GW balance. The flux analyzer's report for this test has
`campaign_certified=false`; the analyzer emits that value for every
single-run report.

### `--gw-reaction-fade`: post-activation evidence fade

Without this flag, any operator refusal after activation stops the run
fail-closed. In a QS-QS merger test this happened at `t=191.3`, when the
remnant's quadrupole signal decayed and de-tuned during ringdown
(holdout error rising through 0.137, cross-span spread doubling per step,
while cadence, passband and the force cap stayed healthy). A fading signal
is the SUCCESS regime in which the Burke-Thorne operator should switch
itself off, so with `--gw-reaction-fade`:

- an evidence-class refusal (`derivative_error_exceeded`,
  `derivative_signal_unresolved`) after the first valid evaluation cuts the
  force to EXACT zero and the run continues; no partial-force taper is ever
  applied from an uncertified fit;
- the trapezoid anchor, the pending flux sample, and the ledger's trapezoid
  endpoint are retired at the boundary, so no stale impulse or work
  integrates across the fade; the applied ledger freezes and fade-row flux
  is unavailable-not-zero;
- rows continue in `gw_rr_bt.csv` as `energy_route` `faded` with the
  authoritative refusal in `flux_code`; the receipt reports
  `hold_rr_bt_fade_enabled/faded_rows/fade_intervals/reactivations/`
  `fade_first_time/last_applied_step/last_applied_time`, and
  `gw_reaction_bt25_availability_schema` becomes 3 (2 = rows stop at the
  first post-activation refusal);
- a returning signal must re-earn the SAME continuous startup-qualification
  interval and re-ramp the C2 activation from zero force through a fresh
  non-applying anchor — re-qualification is re-earned, never snapped back;
  the core's bounded startup deadline is suspended only while the receipted
  fade episode is open;
- hard failures are never faded: the force cap (both accept- and
  evaluate-side), torque/energy/joint budget incompatibilities, cadence
  `fit_failure`, post-ready `warming_up` history loss, particle-set changes
  (unless reported through the v2 composition flag of the next section),
  and every transaction/ledger refusal stop the run exactly as before.

The flag-off path is bit-identical by construction (every new branch gates
on the flag, never on a value being zero), verified by the bridge suite's
bitwise fade-ON/OFF twin on a healthy signal plus the retained fade-off
fatality test.

### `--gw-reaction-requal-on-removal`: removal + reaction composition v2 (unit-tested, no production run)

Without this flag, escaper removal (`--remove-escapers`) and `bt25` are
mutually exclusive: the reaction certifies a
bit-exact fixed particle set — its application anchor and per-particle
buffers are sized to N, and its derivative history is a causal fit of
`Qdot` rows accumulated on that set. A compaction makes `Q` and `Qdot`
jump by the removed particles' contribution, so a fit spanning the jump
would manufacture a derivative from the discontinuity. The upfront gates
(`--remove-escapers conflicts with --gw-reaction bt25` at the CLI,
`remove_escapers_conflicts_rr_bt` in `evolve()`) refuse the pair, and the
bridge's fixed-set check (`rr_bt_particle_set_changed`) is the in-run
backstop. All three stand unchanged with the flag off. On a
positive-duration binary run the default-on removal yields to `bt25` when
this flag is absent, so the command-line refusal applies only to an explicit
`--remove-escapers`.

With `--gw-reaction-requal-on-removal` (default OFF; requires BOTH
`--gw-reaction bt25` and `--remove-escapers`; refused outside the binary
hold), a removal event becomes a receipted RE-QUALIFICATION trigger:

- at the binary END-OF-STEP removal seam — after this step's reaction
  proposal was committed and the compaction booked — the evolver reports
  the event to the bridge (`notify_particle_set_changed`); a notification
  that would interleave with a pending proposal is refused and stops the
  run (`rr_bt_requal_notify_refused`);
- the bridge drops the trapezoid anchor and every stale per-particle
  evaluation (both sized to the pre-removal N), rebases the durable
  ledger's trapezoid endpoint with totals preserved, and the operator
  DROPS its derivative history, span selections and particle-set identity
  (`FluxMatchedModule::reset_for_source_change`; the evidence fade keeps
  the history, this cannot);
- the operator then re-enters the STARTUP contract on the survivor set,
  literally: warm-up, the continuous qualification interval with startup's
  bounded deadline, the one-span derivative wait, a fresh non-applying
  anchor, and a C2 ramp from zero. Rows in the episode are zero-force
  `requal` rows (`energy_route` `requal`; when the row is also inside an
  open fade episode `energy_route` keeps `faded` and the flag-gated trailing
  `requal_row` column of `gw_rr_bt.csv` carries the episode membership, so
  both censuses reconcile exactly); their flux is unavailable-not-zero and
  the applied ledger freezes, as for fade rows;
- a removal inside an open episode RESTARTS it (counted as a restart, not
  a new episode) — a wind removing particles every few steps therefore
  keeps the reaction at zero force for as long as it lasts; that is the
  fail-safe direction (under-radiate, never radiate noise) and the receipt
  says so (`hold_rr_bt_requal_active_at_end`,
  `hold_rr_bt_requal_zero_force_time`);
- the bounds of the re-entered startup are fatal with their own tokens
  when fade is disabled (`rr_bt_requal_derivative_wait_exceeded`,
  `rr_bt_requal_startup_qualification_exceeded`); with
  `--gw-reaction-fade` they open a fade episode instead (the survivor
  set's signal did not certify — the same statement as an evidence
  refusal), and the run continues. Hard failures stay fatal in every flag
  state;
- the removed-J ledger (`hold_escaper_Jz_removed`, `dJ_removed_cum`, jdec
  `ts_removed`) and the applied-sink ledger (`hold_rr_bt_committed_dJz`,
  jdec `ts_bt`) remain SEPARATE channels; the receipt states it
  (`hold_rr_bt_requal_ledger_semantics`) and nothing sums them;
- receipts: `hold_rr_bt_requal_on_removal_enabled/episodes/restarts/rows/`
  `reactivations/removed_particles/last_event_step/last_event_time/`
  `first_time/derivative_wait_rows/active_at_end/zero_force_time`, the
  falsifiable identity `hold_rr_bt_requal_reset_ledger_pass`
  (operator resets == episodes + restarts), and
  `gw_reaction_bt25_availability_schema` 4 (rows may continue across a
  particle-set change; whether fades are also admitted is stated by
  `gw_reaction_bt25_fade_enabled`).

Evidence (unit level): the bridge suite arm
`test_requal_on_particle_set_change` — bitwise flag-ON/OFF twin identity
while the set is fixed; the flag-off twin still dying at
`rr_bt_particle_set_changed`; zero-force coast with frozen applied count
and ledger; re-earned qualification; fresh non-applying anchor; partial
C2 re-ramp; a counted reactivation; pending-proposal and zero-count
refusals; restart inside an open episode followed by recovery; and the
post-ready history-loss fatality preserved with the flag on — plus the
module arm `test_source_change_reset` (refusal without reset, fresh
warm-up on the survivor set, readiness re-earned, C2 from zero). Both
suites and the driver's T0 selftest (with its
`t0o_reject_requal_requires_binary_hold` arm) reported 0 failures.
`build_xcfc_tests.ps1` rebuilds the two suites from `src/tests/`.

What it does not establish: no production run has composed removal with the
reaction. The composition is unit-tested only and is not certified, and the
reaction stays opt-in.

## 2. What `cfc-quad` measures

At each constraint state, the driver computes raw fixed-box moments from the
Hamiltonian-constraint volume source

```text
rho_Q = E*/psi + Ahat_ij Ahat^ij/(16 pi psi^7),
M_q   = integral rho_Q d^3x,
D_i   = integral rho_Q x_i d^3x,
Q_ij  = STF integral rho_Q x_i x_j d^3x.
```

This is the same integrand used by the live constraint-volume ADM diagnostic
and corresponds to the slow-motion CFC quadrupole source used by Oechslin,
Rosswog, and Thielemann. The offline extractor evaluates positive-outward
leading-quadrupole fluxes

```text
F_E    = (1/5) Q_ij^(3) Q_ij^(3),
F_J_i  = (2/5) epsilon_ijk Q_jm^(2) Q_km^(3).
```

The moments cover all matter and the metric-source contribution on the grid.
They do not depend on A/B group centroids and do not switch off at contact.
Consequently an unequal binary or asymmetric remnant can continue to emit
quadrupole energy and angular momentum in this diagnostic.

This does **not** make it a wave-zone GR extraction. XCFC is conformally flat
and has no propagating radiative metric degrees of freedom. `cfc-quad` is a
slow-motion quadrupole estimate whose continuum, finite-box, grid, particle,
time-level, and differentiation errors must be measured.

It also does **not** extract linear-momentum flux or a kick. Recoil first needs
a consistent extension including mass-octupole/current-quadrupole terms and
the required PN corrections. The dipole columns in `gw.csv` exist to define
and test the inertial frame, not to claim recoil.

### Coordinate-frame contract

The evolution writes `M_q`, `D_i`, and `Q_ij` about the fixed box origin. It
does not recenter every row. Per-row recentering would follow an accelerating,
particle-noisy COM and could erase real motion or manufacture third
derivatives.

By default, `tools/xcfc_gw_flux.py` translates the entire series once to the
inertial launch-COM tangent

```text
X_ref(t) = X_0 + V_0 (t - t_0),
```

fitted over the launch samples. Use `--frame box` only as a coordinate-frame
control.

### `gw.csv` schema and time level

```text
step,t,phase,source_age_steps,source_consistent,
M_q,D_x,D_y,D_z,Qxx,Qyy,Qzz,Qxy,Qxz,Qyz,trace_abs,
J_endpoint,dJ_rr_cum,dEps_rr_cum
```

The `phase`, `source_age_steps`, and `source_consistent` fields are part of the
measurement, not decoration:

- `accepted_t0_constraint` is the initial closed constraint state;
- constrained midpoint writes `accepted_fullstep_endpoint_constraint`;
- ordinary KDK writes `post_drift_pre_kick2_constraint`, which is explicitly
  not the final kicked matter endpoint;
- a nonzero source age means the constraint source is older than the accepted
  particle step;
- `source_consistent=0` means that row must not enter a balance certificate.

The receipt reports stream completeness and these gates through
`gw_moments_*` and `gw_extraction_balance_eligible`. That eligibility covers
only stream integrity and time level. Offline flux convergence and the
physical reaction/Schott balance are still required. Ordinary merger KDK is
expected to fail the simultaneous-endpoint phase gate even when its waveform
series remains useful.

## 3. Run commands

Create a fresh output directory for every arm. The examples use three OpenMP
threads because that was fastest on the tested `n=48` and `n=64` grids; measure
again on your machine and at your production grid.

Every binary run with `--tmax` greater than zero also gets the compiled hold
defaults listed in [`STATUS_MATRIX.md`](STATUS_MATRIX.md): artificial
viscosity, the merger guards, escaper removal where it is compatible, and
`cfc-quad` extraction. The commands below spell out the GW selectors and the
integrator and leave the other defaults in place unless a flag says otherwise.

### Legacy inline equal binary: extraction, no reaction

```bash
mkdir -p runs/gw_legacy_off

./xcfc_evolve_g1.exe --binary-superpose \
  --vector-sector --eos-cold --metric-inner 1 \
  --eos poly --rhoc 0.0008 --N 8000 --relax 1000 \
  --n 96 --Lbox 60 --sep 24 --bin-vfac 0.87 \
  --bin-c1-all --bin-c1-consistent --kdk-profile conservative \
  --gw-extract cfc-quad --gw-reaction off \
  --courant 0.125 --tmax 100 \
  --field-dump runs/gw_legacy_off/fields.bin \
  --tag GW_LEGACY_OFF --outdir runs/gw_legacy_off --threads 3
```

This is a numerical/no-source control. The extracted flux estimates what the
evolving quadrupole would radiate, but with reaction off the trajectory does
not lose that radiation physically.

### Legacy inline equal binary: extraction plus pre-contact reaction

```bash
mkdir -p runs/gw_legacy_rr

./xcfc_evolve_g1.exe --binary-superpose \
  --vector-sector --eos-cold --metric-inner 1 \
  --eos poly --rhoc 0.0008 --N 8000 --relax 1000 \
  --n 96 --Lbox 60 --sep 24 --bin-vfac 0.87 \
  --bin-c1-all --bin-c1-consistent --kdk-profile conservative \
  --gw-extract cfc-quad \
  --gw-reaction legacy-bulk25 --gw-reaction-scale 1 \
  --courant 0.125 --tmax 100 \
  --field-dump runs/gw_legacy_rr/fields.bin \
  --tag GW_LEGACY_RR --outdir runs/gw_legacy_rr --threads 3
```

Keep a matched reaction-off sibling with every setting, artifact, final time,
and output cadence unchanged.

### Legacy syntax compatibility

This still runs the same reaction implementation, with deprecation warnings:

```bash
./xcfc_evolve_g1.exe --binary-superpose ... \
  --gw-extract cfc-quad --bin-rr --bin-rr-fac 1 ...
```

### Two-stage equal binary

Build once:

```bash
mkdir -p stars runs/gw_equal

./xcfc_evolve_g1.exe \
  --build-star stars/poly_equal.xstar \
  --eos poly --rhoc 0.0008 --N 8000 --n 96 \
  --nngb 50 --hmax 0.5 --relax 1000 --threads 3

./xcfc_evolve_g1.exe --inspect-star stars/poly_equal.xstar
```

Evolve two copies with passive extraction:

```bash
./xcfc_evolve_g1.exe \
  --binary-from-stars stars/poly_equal.xstar stars/poly_equal.xstar \
  --vector-sector --eos-cold --metric-inner 1 \
  --n 96 --Lbox 60 --sep 24 --bin-vfac 0.87 \
  --bin-c1-all --bin-c1-consistent --kdk-profile conservative \
  --gw-extract cfc-quad --gw-reaction off \
  --courant 0.125 --tmax 100 \
  --field-dump runs/gw_equal/fields.bin \
  --tag GW_EQUAL --outdir runs/gw_equal --threads 3
```

### Two-stage unequal binary

Build and inspect two same-EOS artifacts:

```bash
mkdir -p stars runs/gw_unequal

./xcfc_evolve_g1.exe \
  --build-star stars/poly_A.xstar \
  --eos poly --rhoc 0.0008 --N 6000 --n 96 \
  --nngb 50 --hmax 0.5 --relax 1000 --threads 3

./xcfc_evolve_g1.exe \
  --build-star stars/poly_B.xstar \
  --eos poly --rhoc 0.0010 --N 7200 --n 96 \
  --nngb 50 --hmax 0.5 --relax 1000 --threads 3

./xcfc_evolve_g1.exe --inspect-star stars/poly_A.xstar
./xcfc_evolve_g1.exe --inspect-star stars/poly_B.xstar
```

Pre-contact reaction plus extraction:

```bash
./xcfc_evolve_g1.exe \
  --binary-from-stars stars/poly_A.xstar stars/poly_B.xstar \
  --vector-sector --eos-cold --metric-inner 1 \
  --n 112 --Lbox 72 --sep 28 --bin-vfac 0.8 \
  --bin-c1-all --bin-c1-consistent --kdk-profile conservative \
  --gw-extract cfc-quad \
  --gw-reaction legacy-bulk25 --gw-reaction-scale 1 \
  --courant 0.125 --tmax 100 \
  --field-dump runs/gw_unequal/fields.bin \
  --tag GW_UNEQUAL --outdir runs/gw_unequal --threads 3
```

### Unequal merger with AV and post-contact extraction

```bash
mkdir -p runs/gw_unequal_merger

./xcfc_evolve_g1.exe \
  --binary-from-stars stars/poly_A.xstar stars/poly_B.xstar \
  --vector-sector --eos-cold --metric-inner 1 \
  --n 112 --Lbox 72 --sep 28 --bin-vfac 0.8 \
  --bin-c1-all --bin-c1-consistent --kdk-profile conservative \
  --gw-extract cfc-quad \
  --gw-reaction legacy-bulk25 --gw-reaction-scale 1 \
  --bin-av --bin-av-alpha 1 --bin-av-beta 2 --cond 0 \
  --bin-merger --bin-collapse-alpha 0.25 \
  --courant 0.0625 --tmax 500 \
  --diag-every 1 --snap-every 20 --snap-dir runs/gw_unequal_merger \
  --field-dump runs/gw_unequal_merger/fields.bin \
  --tag GW_UNEQUAL_MERGER --outdir runs/gw_unequal_merger --threads 3
```

Here `gw.csv` continues through contact, but `legacy-bulk25` does not. The
post-contact quadrupole is therefore a passive radiation estimate on a
trajectory missing remnant backreaction. Do not call that segment a
self-consistent radiating remnant.

### Reaction-strength controls

Use these only to diagnose coupling and scaling:

```bash
# exact off control
... --gw-extract cfc-quad --gw-reaction off ...

# selected source with zero scale
... --gw-extract cfc-quad \
    --gw-reaction legacy-bulk25 --gw-reaction-scale 0 ...

# half-strength nonphysical A/B control
... --gw-extract cfc-quad \
    --gw-reaction legacy-bulk25 --gw-reaction-scale 0.5 ...

# nominal legacy normalization
... --gw-extract cfc-quad \
    --gw-reaction legacy-bulk25 --gw-reaction-scale 1 ...
```

Only the last has the legacy model's nominal normalization, and the legacy
model itself remains non-certified.

### Pre-contact time-level oracle

For a clean endpoint-phased extraction control, constrained midpoint is
available only with fixed material and reaction/AV/conductivity/removal off.
Artificial viscosity and escaper removal are compiled defaults on a
positive-duration run, so the command turns both off explicitly:

```bash
mkdir -p runs/gw_cm

./xcfc_evolve_g1.exe \
  --binary-from-stars stars/poly_A.xstar stars/poly_B.xstar \
  --vector-sector --eos-cold --metric-inner 1 \
  --n 96 --Lbox 72 --sep 28 --bin-vfac 0.8 \
  --kdk-profile constrained-midpoint --cm-fixed-dt 0.25 \
  --no-bin-av --no-remove-escapers \
  --gw-extract cfc-quad --gw-reaction off \
  --courant 0.125 --tmax 20 \
  --field-dump runs/gw_cm/fields.bin \
  --tag GW_CM --outdir runs/gw_cm --threads 3
```

This is a numerical oracle, not a merger-production prescription. It cannot
validate a reaction model that it refuses to run.

## 4. Offline flux analysis

The analyzer needs Python and NumPy. First test the differentiator itself:

```bash
python tools/xcfc_gw_flux.py --selftest
```

Default analysis:

```bash
python tools/xcfc_gw_flux.py runs/gw_unequal/gw.csv
```

This writes `runs/gw_unequal/gw.flux.json` and
`runs/gw_unequal/gw.flux.csv`.

Include the run receipt to compare the independent far-zone estimate with the
applied source ledger:

```bash
python tools/xcfc_gw_flux.py runs/gw_unequal/gw.csv \
  --receipt runs/gw_unequal/GW_UNEQUAL.json \
  --report runs/gw_unequal/gw_flux_report.json \
  --flux-csv runs/gw_unequal/gw_flux_series.csv
```

The receipt is mandatory for every balance screen.  Without it, the tool can
still extract fluxes, but it cannot prove that the CSV belongs to the stated
run or that its endpoint/source ledgers agree, so all balance statuses remain
`NOT_EVALUABLE`.

Differentiation and frame controls:

```bash
python tools/xcfc_gw_flux.py runs/gw_unequal/gw.csv \
  --window 21 --degree 7

python tools/xcfc_gw_flux.py runs/gw_unequal/gw.csv \
  --window 31 --degree 9 --frame-fit-samples 31

python tools/xcfc_gw_flux.py runs/gw_unequal/gw.csv \
  --window 21 --degree 7 --frame box \
  --report runs/gw_unequal/gw_flux_box_control.json

# Explicit, reproducible screening policy.  These are the defaults.
python tools/xcfc_gw_flux.py runs/gw_unequal/gw.csv \
  --receipt runs/gw_unequal/GW_UNEQUAL.json \
  --precision-fraction 0.03 --pass-fraction 0.10 \
  --warn-fraction 0.25 --signal-floor-multiplier 10 \
  --min-phase-windows 1
```

Fits use the actual accepted times, including nonuniform KDK timesteps. The
report repeats the fit with nearby window sizes and polynomial degrees,
integrates all variants over one common time interval, and reports the spread.
It also reports the fit-window duration relative to the estimated GW period.
A fit that spans a substantial fraction of a period can smooth a burst even
when its polynomial residual looks small.

With 26 accepted rows the full default nearby-window control set has a
nonempty common interval.  A smaller compatible set can be evaluated with as
few as 22 rows, but scientific use needs many more rows and several independent
phase windows per relevant waveform timescale.

`SCREEN_PRECISION_PASS`, `SCREEN_PASS`, `SCREEN_WARN`, and `SCREEN_FAIL` are
single-run numerical screens under the exact policy recorded in the report.
They are not a matched-run certification.  The analyzer always emits
`campaign_certified=false`; certification additionally requires the matched
resolution, box, orientation, reaction-off, and model controls in Section 7.

### Interrupted and early-stopped runs

`diag.csv` and `gw.csv` are flushed at every written row, so a killed process
normally leaves a readable accepted-step prefix. Both files use atomic
exclusive creation: reusing their paths is refused without changing the old
bytes, and unrelated evolutions are never appended. This is useful because
merger runs are expensive, but it is not a graceful-stop certificate:

- an externally killed run may have no final receipt, field dump, or final
  snapshot;
- a centered third derivative cannot certify the trailing half-window;
- the analyzer records `centered_derivative_valid_t_end` and
  `trailing_interval_without_centered_derivatives` and treats one-sided edge
  derivatives only as a control;
- a very short prefix may be unreadable by the selected differentiation
  window;
- carried hydro and ADM values must be read with their explicit sample ages;
- an interrupted prefix does not supply an accepted-endpoint ADM replay that
  was never completed.

An in-process guard or step-limit termination forces a terminal ADM reduction
and row if the accepted state is writable. An external kill cannot do so. In
either case the row's phase and authority remain decisive: an ordinary-KDK
terminal stage control is not an accepted-endpoint ADM certificate. If a clean
endpoint budget is required, run a deliberately shorter `--tmax`. There is
no graceful-stop command and no restart from an evolved XCFC snapshot.

## 5. Read the ledgers correctly

### Exact applied angular-momentum source

For a reaction-on run,

```text
dJ_rr_cum = sum of the actual discrete RR torque increments,
R_J_num   = J(t) - J(0) - dJ_rr_cum.
```

`R_J_num` is numerical angular-momentum contamination after removing the
selected source. In `diag.csv`, `dJ_balance` is the primary absolute value and
`dJ_balance_M0_sq` is its stable normalization. `dJ_balance_rel` is formed only
when `J0` is safely nonzero; otherwise it is `nan` and
`dJ_balance_rel_status` records `J0` zero or near zero. The receipt reports
`hold_dJ_balance_residual*`. `hold_rr_dJ` is the exact signed source total.
This does not prove that the chosen reaction model is physical; it proves what
the implemented force did.

Always report the absolute raw change and source-subtracted residual. Report
the `J0`-relative forms only when their status is `OK`; for head-on/static
controls use the `M0^2` normalization. Also report the orbit/spin decomposition.
A projection that edits particle momenta to force total J would directly edit
that decomposition and destroy the raw diagnostic; normal production and
certification commands leave the projection off.

### Live ADM monitor

`--adm-every N` selects the low-cadence constraint-volume reduction embedded
in every binary hold's `diag.csv` (default 10; 0 disables it). `t=0` and the
terminal accepted step are forced measurements. Read these fields together:

```text
M_adm_constraint_volume,dM_adm,dM_adm_rel,
adm_sample_step,adm_sample_age_steps,adm_phase,
adm_source_age_steps,adm_authoritative,adm_status
```

The constrained-midpoint phase `accepted_fullstep_endpoint_constraint` is an
authoritative simultaneous endpoint. Ordinary KDK reports
`post_drift_pre_kick2_constraint` with `adm_authoritative=0`; it is a useful
stage-control time series, not accepted-endpoint energy conservation. A fresh
ADM reduction can still represent an older constraint source, hence the
separate measurement-age and source-age columns. None of these fields makes an
RR-on ADM/Bondi balance evaluable without the far-zone and Schott accounting
below.

### Exact canonical-particle energy identity

`dEps_rr_cum` and `hold_rr_dEps_canonical_work` are the signed work of the
applied source in `sum(m eps)`. Together with the metric-work and repair
channels they close the implemented canonical-eps identity. The receipt's
`eps_budget_identity_closure` tests that discrete bookkeeping.

In `diag.csv`, read `eps_budget_applicable` and `eps_budget_status` before the
two budget numbers. Constrained midpoint derives `eps` from fixed material, so
both numbers are `nan` and the status is
`NOT_EVALUABLE_DERIVED_EPS_FIXED_MATERIAL_FORMULATION`; this is not a failed
energy balance.

This is **not** an ADM, Bondi, or radiated-energy ledger. In particular, never
form a physical energy residual by subtracting `dEps_rr_cum` from
`Delta M_ADM`. A tiny result would have no justified interpretation.
The receipt therefore sets `M_adm_rr_physical_balance_evaluable=false` and
labels any `*_minus_canonical_eps_rr_work_control` value as control arithmetic,
not a conservation result.

### Physical radiation balance

Schematically, a physical finite-near-zone balance has the form

```text
Delta E_near + E_GW_out + E_outflow + Delta E_Schott = numerical residual,
Delta J_near + J_GW_out + J_outflow + Delta J_Schott = numerical residual.
```

The exact definition depends on the reaction gauge and the chosen near-zone
energy/angular momentum. Radiation-reaction work and far-zone flux need not
match instantaneously because their difference can be a total time derivative,
the Schott term. Compare them over complete orbits or explicitly implement the
model's Schott contribution.

The far-zone quadrupole output and the applied-source ledger are independent
cross-checks. Do **not** add both as separate radiation losses in one equation;
that double counts the same intended physics. Schema-5 `bt25` does not provide
an analytic Schott/near-zone map, and `bds25` is not implemented, so
the code does not call an RR-on ADM radiation balance evaluable.

## 6. Certification gates

Use the independently extracted integrated GW budget over two kinds of
interval:

- cumulative from launch to contact (or to a stated remnant time);
- sliding windows of orbital phase `Delta phi = pi/2`.

For each quantity `X` in energy and angular momentum, define a separately
measured numerical/model uncertainty `delta X` from matched no-source runs,
resolution differences, finite-box/orientation controls, and the offline
differentiator spread. Score `delta X / |X_GW|` only when the signal satisfies

```text
|X_GW| > 10 * X_floor.
```

Here `X_floor` is measured from the matched RR-off/static/translation and
resolution controls; it is not an arbitrary epsilon.

| tier | contamination relative to the extracted physical GW budget | use |
|---|---:|---|
| precision target | `<= 3%` | quantitative science target |
| pass | `<= 10%` | minimum acceptable science run |
| warning | `> 10%` and `<= 25%` | qualitative only; no precision claim |
| fail | `> 25%` | numerical/model error competes with the signal |

Both E and J must pass; passing one does not certify the other. A small signed
endpoint residual is insufficient: inspect the full cumulative curve, the
sliding-window envelope, and whether errors reverse sign or accumulate.

These thresholds are a screening policy, not a theorem. They are configurable
with `--precision-fraction`, `--pass-fraction`, `--warn-fraction`,
`--signal-floor-multiplier`, and `--min-phase-windows`; every chosen value is
stored in the JSON report. Tighten them when the scientific effect being
claimed is smaller than 10% of the GW budget.

### Current measured baselines: not certified

The following controls explain why no production-merger claim passes. Values
are configuration-specific and are not universal error bars.

| measured control | J error per orbit | ADM drift per orbit | ADM drift as `|E_orb|` per orbit |
|---|---:|---:|---:|
| ordinary conservative KDK, matched `n=48`, `t=6` | `-0.496% J0` | `-0.284%` | `23.74%` |
| constrained midpoint, `dt=0.25`, matched `n=48`, `t=6` | `-0.116% J0` | `-0.01644%` | `1.374%` |
| co-refined `n=64`, about 2403 particles/star | `-0.494% J0` | `-0.00502%` | `0.419%` |

The short constrained-midpoint J curve also reached about `0.612%` in its
transient envelope, and its `t=20` endpoint was `-1.242% J0` per orbit. This is
why the short `-0.116%` cancellation must not be advertised as a bound.

In the tested pre-contact configuration, nominal `legacy-bulk25` applied about
`-1.1625% J0` per orbit. Its canonical-eps work scale was about `2.021%` of
`|E_orb|` per orbit; that second number is not an ADM/Bondi flux. The reported
`J operator = -2.4591%/orbit` is about 2.1 times the nominal legacy torque and
is therefore a fail, not a small correction.

## 7. Controls a certified claim requires

The full set of controls below has not been completed for any production
merger, so no radiation result from this code is certified. A single run is
not a certificate: a certified claim rests on a family of runs whose physical
conclusions stay stable under each of the following independent changes. The
subsections state what each control varies and which flags select it.

### Software and ledger checks

```bash
python tools/xcfc_gw_flux.py --selftest

mkdir -p runs/selftest
./xcfc_evolve_g1.exe --selftest --outdir runs/selftest
```

A run that enters a balance satisfies all of these:

- one `gw.csv` row per accepted step plus the explicit `t=0` row;
- finite moments, small STF trace, declared phase, and zero unacceptable
  source age;
- exact agreement between the RR JDEC channel and `hold_rr_dJ`;
- small JDEC force/closure residuals and canonical-eps identity closure;
- no repairs, clamps, divergence, writer failure, or unledgered removal;
- complete receipt and endpoint diagnostics for the scored interval.

### Matched reaction controls

For `legacy-bulk25` the matched arms are `off`, scale 0, scale 0.5, and
nominal scale 1 with identical inputs. The non-unity arms diagnose that legacy
implementation; they are not alternative physics. `bt25` has a fixed
normalization and refuses `--gw-reaction-scale`, so its source control is an
otherwise matched `--gw-reaction off` sibling, combined with the
timestep/cadence and spatial controls below. The compared quantity is the
source-subtracted J residual, not only raw `Delta J`.

### Timestep ladder

For merger-capable KDK the ladder is at least:

```bash
... --courant 0.25   ...
... --courant 0.125  ...
... --courant 0.0625 ...
```

`0.03125` is added when the convergence regime is unclear. For the
reaction-free constrained-midpoint oracle the ladder is `--cm-fixed-dt 0.5`,
`0.25`, and `0.125` at an exactly divisible `tmax`.

### Common-grid and box ladder

```bash
... --n 64  --Lbox 72 ...
... --n 96  --Lbox 72 ...
... --n 128 --Lbox 72 ...

# approximately fixed dx box check
... --n 96  --Lbox 60 ...
... --n 128 --Lbox 80 ...
```

A grid-only ladder is not a continuum study: the artifacts are rebuilt at
increasing particle N with co-refined smoothing length/neighbour sampling.

### Orientation, labels, frame, and threads

```bash
... --bin-rot-deg 0    ...
... --bin-rot-deg 22.5 ...
... --bin-rot-deg 45   ...
... --bin-rot-deg 90   ...

# unequal A/B label-swap control
... --binary-from-stars stars/poly_B.xstar stars/poly_A.xstar \
    --bin-rot-deg 180 ...

... --threads 1 ...
... --threads 3 ...
... --threads 6 ...
```

Bit identity across thread counts is not required, but the physical E/J
budgets must remain inside the stated convergence error. The frame control is
the analyzer's default inertial-COM frame against its `--frame box` sibling. A
uniform translation/boost invariance check is included in the analyzer
self-test; `--bin-offset X Y Z` translates the assembled binary on the fixed
grid for a translated-box sibling.

### Differentiation ladder

The analysis is repeated at several `window, degree` pairs and must be stable
over the common physical interval. The analyzer automatically reports nearby
controls; wider changes such as `21,7`, `31,9`, and `41,11` belong in the
family when the number of samples and waveform timescale permit them.

### Inspiral and remnant intervals

Launch-to-contact, contact-to-remnant, and sliding-phase budgets are reported
separately. A pre-contact pass cannot certify the remnant. An asymmetric
remnant quadrupole may radiate even after two-centroid language is meaningless;
that is exactly where `legacy-bulk25` is absent and schema-5 `bt25` supplies
the operational full-matter reaction. The post-contact controls have not been
run, so no certified physical claim is made for the remnant.

## 8. Performance and run layout

Extraction adds a compensated full-grid moment sweep and a flushed CSV row per
accepted step. Constraint solves still dominate many configurations, but the
extra cost and I/O are real. `--gw-every` accepts only 1 because a
third derivative is unsafe to reconstruct from casually downsampled data.

Start by benchmarking three threads. Speed up a ladder by running independent
three-thread arms concurrently, with a distinct output directory and field
dump for every process. Do not oversubscribe physical cores or memory. Reusing
`XCFSTAR1` artifacts removes repeated star construction and relaxation but not
the common-grid binary constraint solve.

Archive the executable hash, source revision (including any local
modifications), compiler and flags,
complete commands, both star bundles, receipt, `diag.csv`, `gw.csv`, flux JSON
and CSV, field dump, snapshots, and hashes of all outputs.

## 9. Primary references and implementation choice

- R. Oechslin, S. Rosswog, and F.-K. Thielemann,
  [*Conformally Flat Smoothed Particle Hydrodynamics: Application to Neutron
  Star Mergers*](https://arxiv.org/abs/gr-qc/0111005), Phys. Rev. D 65,
  103005 (2002). This is the direct CFC-SPH precedent for slow-motion
  quadrupole extraction and reaction.
- L. Blanchet,
  [*Gravitational radiation reaction and balance equations to
  post-Newtonian order*](https://arxiv.org/abs/gr-qc/9609049), Phys. Rev. D
  55, 714 (1997). This is the basis for keeping radiation-reaction work,
  far-zone flux, and Schott/near-zone terms distinct.
- L. Blanchet, T. Damour, and G. Schaefer,
  [*Post-Newtonian hydrodynamics and post-Newtonian gravitational wave
  generation for numerical relativity*](https://academic.oup.com/mnras/article/242/3/289/1106821),
  MNRAS 242, 289 (1990). This is the lower-derivative ADM-gauge family that
  the `bds25` selector names; that selector is recognised and refused, and the
  model is not implemented.

The direct causal `rho_Q -> Q5` same-source-action module remains a regression
oracle, but it is not the production `bt25` evolver path. Production schema 5
uses exact discrete rest-mass `Q/Qdot`, the long-degree-5 `Qdd` and short-
degree-2 band-limited `Q3` closure, bounded joint work/torque residuals, C2
activation, and transactional particle/material application described in
section 1. Focused core and bridge tests cover its analytic and closed-loop
contracts, and the end-to-end test of section 1 (to `t=192`) demonstrates
uninterrupted post-contact operation. The wiring and one end-to-end test are
not a certification: the section 7 controls and a quasi-circular validation
have not been completed. The lower-derivative full-matter BDS route is not
implemented.
