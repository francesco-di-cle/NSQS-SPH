# Config files: what they are and every option, in plain language

A config file is a plain text file of command-line tokens. `--config FILE`
splices its contents into the command line exactly where the option appears,
so a config behaves as if you had typed its flags there. `#` starts a comment
to end of line. Later flags override earlier ones, so anything you put on the
command line after `--config` beats the config.

For the canonical distinction between raw initializers, the effective
positive-duration binary-hold policy, active config tokens, test coverage, and
scientific certification, see [`STATUS_MATRIX.md`](STATUS_MATRIX.md).

Rules the executable enforces (fail-closed):

- one `--config` per command; no config inside a config;
- a config may not carry run identity or dispatch: `--tag`, `--outdir`,
  `--field-dump`, `--snap-dir`, `--idcache`, `--binary-from-stars`,
  `--binary-superpose`, `--build-star`, `--inspect-star`, `--count-lattice`,
  `--selftest` are refused inside a config — a config describes the physics
  of *every* run, never the identity of one run;
- the receipt records the config path, its FNV-1a-64 content hash, and the
  fully expanded token list, so a run is always reconstructable.

The `merge` subcommand auto-loads `configs/merger.cfg`; the `star`
subcommand takes the EOS config you name. Shipped configs:

| file | use it for |
|---|---|
| `merger.cfg` | auto-loaded by `merge`: output cadence plus the documented list of compiled defaults (see below) |
| `merger_legacy_av.cfg` | control arm: constant alpha/beta AV instead of the enhanced switches |
| `merger_legacy_import.cfg` | control arm: pre-fix frozen-geometry import (`--no-bin-eq-rescale`) |
| `id_check.cfg` | `--tmax 0` initial-data checks (hold flags are refused there) |
| `eos_*.cfg` | one per stellar matter model |

## 0. The right physics is the compiled default

On every **binary hold** — `merge A B`, or `--binary-from-stars` /
`--binary-superpose` with `--tmax > 0` — the executable resolves the
production physics itself, once, after parsing and before any gate. A bare

```powershell
.\xcfc_evolve_eqrescale.exe merge A.xstar B.xstar --n 64 --bin-vfac 0.73 --tmax 1000 --tag T
```

runs the full production envelope with no physics token anywhere.
`configs/merger.cfg` carries only the output cadence and a human-readable
record of the defaults. Old command lines that relied on the bare binary's
former off-defaults do not reproduce byte-identically.

| compiled default (binary hold) | off switch | the default yields (stays off, receipted) when… |
|---|---|---|
| `--bin-eq-rescale` (artifact import route) | `--no-bin-eq-rescale` | legacy inline `--binary-superpose` route |
| `--bin-av --bin-av-balsara --bin-av-time-dependent-alpha` | `--no-bin-av` (or `--no-av`), `--no-bin-av-balsara`, `--no-bin-av-time-dependent-alpha` | Combustion keeps AV on through the conditional event-time split; explicitly disabling the split restores the AV-free envelope. `--bin-av-alpha/--bin-av-beta` switch the time-dependent alpha off (constant-coefficient arm). |
| `--bin-c1-all --bin-c1-consistent` | `--no-bin-c1-all`, `--no-bin-c1-consistent` | `--bin-c1-beta`, `--bin-fixed-h-deposit-adjoint`, `--bin-c1-direct` (consistent only) |
| `--implicit-kick2 8`, endpoint staging (no exact metric work), endpoint ADM replays | `--implicit-kick2 N`, `--exact-metric-work`, `--no-endpoint-adm-replay` | a named `--kdk-profile` or `--legacy-kdk` (explicit integrator wins) |
| `--cond 0` | `--cond X` | — |
| `--bin-merger` (+ `--bin-collapse-alpha 0.25`) | `--no-bin-merger`, `--bin-collapse-alpha 0` | — |
| `--bin-core-guard-merged-maxrho` | `--no-bin-core-guard-merged-maxrho` | `--no-bin-merger` |
| `--remove-escapers` | `--no-remove-escapers` | `--combustion`, `--conserve-j-projection` (alias `--experimental-j-projection`), the legacy drag, exact metric work (explicit or via `--kdk-profile conservative/projected`), `--gw-reaction bt25` without `--gw-reaction-requal-on-removal` |
| `--gw-extract cfc-quad` (passive) | `--gw-extract off` (once-only; the default does not count as a specification) | `--diag-brake-jdot` |
| `--courant 0.0625` | `--courant X` | — |
| cohesive tensile AUTO (on for cohesive EOS) | `--no-cohesive-tensile` | non-cohesive pairs resolve off |

Off by default: `--gw-reaction bt25` / `--gw-reaction-fade`
/ `--gw-reaction-requal-on-removal` (not certified through contact; the name
`bds25` is reserved and refused as not implemented) and `--combustion` (its AV
split conditionally defaults on). Not touched
at all: single-star holds, migration, `run_one`, `--tmax 0` initial-data
checks (`id_check.cfg`), every test harness, and every `EvoParams` default.

Every receipt states how each selector was resolved:
`hold_physics_defaults_policy` and one `hold_default_<name>` per selector
(`explicit_on`, `explicit_off`, `default_on`, `yielded_to_<selector>`,
`default_8`, `default_cfc_quad`, …). The T0 selftest arm `t0d_*` certifies the
resolver (defaults on the hold; none at `--tmax 0`; none off the binary route;
explicit off wins with its dependents; combustion/brake/constant-coefficient
yields; `merge` per-run `--tmax 180` first; a named KDK profile wins).

Below: every option, grouped by purpose. Bold = you
will actually want to change it; the rest are set once per project.

---

## 1. Merger configs (`configs/merger*.cfg`)

### Route (requirements of the binary route; the bare binary already satisfies them)

| option | meaning |
|---|---|
| `--vector-sector` | solve the shift vector beta^i of the metric, not only the scalars. Mergers need it; without it orbital frame-dragging is missing. The binary route hard-wires it on (receipt `hold_vector_sector`). |
| `--eos-cold` | evolve with the cold-EOS + Gamma-law thermal split (the production thermodynamic model); the binary route requires it and the artifacts carry their EOS. |
| `--metric-inner 1` | inner passes per metric solve. Compiled default 1 on every route; every certified route refuses anything else. |

### Equilibrium import

| option | meaning |
|---|---|
| **`--bin-eq-rescale`** / `--no-bin-eq-rescale` | the quasi-equilibrium conformal rescale. Contracts each imported star to its own isolated equilibrium density in the common metric. Without it the stars start ~15% under-dense and "breathe" (the old movie artifact). **Compiled default ON on the artifact route**; `--no-bin-eq-rescale` is the A/B control arm (that is what `merger_legacy_import.cfg` says explicitly). |

### Artificial viscosity (shock capture)

| option | meaning |
|---|---|
| `--bin-av` / `--no-bin-av` (or `--no-av`) | artificial viscosity in the merger hold. **Compiled default ON** (with the two switches below); `--no-bin-av` is the no-shock-capture control arm. With combustion, the default event-time entropy split keeps AV armed. `--no-combustion-av-split` restores the historical AV-free burning envelope. |
| **`--bin-av-balsara`** / `--no-bin-av-balsara` | Balsara shear limiter: suppresses AV in pure shear (orbital motion) while keeping it in compression (shocks). Without it, AV dissipates in the orbital shear of a tidally deformed star, where there is no shock to capture. Available on every pair class. |
| **`--bin-av-time-dependent-alpha`** / `--no-bin-av-time-dependent-alpha` | Morris–Monaghan per-particle alpha in [0.1, 1.5]: viscosity rises only where compression is detected, then decays. Compiled default ON; it REPLACES the constant coefficients, so giving `--bin-av-alpha/--bin-av-beta` makes the default yield to the constant arm (explicitly arming both is still refused). Available on every pair class. Check `hold_implicit_kick2_resid_max` in the receipt: the staged per-particle alpha enters the implicit kick2 fixed point through the eps residual, so the coefficient being solved for sits inside the loop solving for it. |
| `--bin-av-alpha X` / `--bin-av-beta Y` | the constant Monaghan coefficients (archived behavior: 1 and 2). Only for control arms, never together with time-dependent alpha. |
| `--bin-av-alpha-min/max` | the bounds of the time-dependent alpha (defaults 0.1 / 1.5). Only meaningful with the time-dependent switch. |

### Cohesive tensile stabilisation

| option | meaning |
|---|---|
| `--cohesive-tensile` / `--no-cohesive-tensile` | the Monaghan artificial-stress countermeasure for the particle-pairing instability of a negative-pressure SPH stress (fixed R = -0.2 A, f^4 kernel-ratio form; deliberately no coefficient knob). **Default: AUTO — ON whenever the evolution EOS can reach negative pressure, OFF otherwise** (supported by one A/B test on the QS_ABPR Mg1.2+Mg1.4 pair: in the unarmed control min d/h fell to 0.0013 and the run stopped at t=174.6 on the per-star core guard `binary_rho_core_catastrophe`, whose reading for one star dropped to zero in one step while the minimum lapse was 0.65, so that stop is a guard reading, not a collapse, and does not show that a run fails without the stabiliser; the armed arm completed t=180 with thermodynamics PASS, dJ 0.285%, and the overlap fraction f(d/h<0.3) reduced ~30% through merger). Numerical stabilisation, NOT physical surface tension. On the entropy/material route its work is carried by the frozen-coefficient pair-potential ledger: the receipt gets `hold_cohesive_tensile_potential_*`, `hold_cohesive_tensile_work_total` and the closure residual (`resid = (E_AS - E_AS0) + W_AS`, receipted, never called matched — measured resid ~4.5x E_AS over the full merger, pure coefficient drift), plus a fail-closed budget gate `cohesive_tensile_potential_budget_exceeded` at 1e-2 of the total rest mass (10x the measured production peak E_AS/M0 = 9.9e-4). The receipted cost: spring work injected +0.37% of M0 c^2 over the armed merger of that A/B, moving the ADM drift from -0.21% (control) to +0.30%. Explicitly arming it on an EOS with P >= 0 everywhere is refused (`cohesive_tensile_requires_cohesive_eos`); the auto default just resolves OFF there, so NS-NS pairs are untouched. `cohesive_tensile_default_policy` in the receipt records how the selector was resolved. The epsilon = 0.2 coefficient itself is uncalibrated (no coefficient scan exists). |

### Metric sampling

| option | meaning |
|---|---|
| `--bin-c1-all` / `--no-bin-c1-all` | C1 (continuous-gradient) sampling of the metric at particle positions, all channels. Cut a spurious torque 54.6x on an isolated star (measured on an isolated star). **Compiled default ON**; yields to the stage-1-only `--bin-c1-beta` arm and to `--bin-fixed-h-deposit-adjoint`. |
| `--bin-c1-consistent` / `--no-bin-c1-consistent` | make value and gradient interpolation consistent with each other. Compiled default ON (with `--bin-c1-all`); yields to `--bin-c1-direct`. |

### Integrator

| option | meaning |
|---|---|
| `--implicit-kick2 N` | iterate the second KDK kick implicitly, N Picard passes. **Compiled default 8 on the hold** (receipt `hold_kdk_profile = production-material-default`); a named `--kdk-profile` is explicit and wins. This is what makes the AV heat booking exact on the cohesive route. |
| `--no-exact-metric-work` | **The compiled default of the entropy/material route** (`--exact-metric-work` switches it back on; `--kdk-profile conservative/projected` also arm it). Exact metric work freezes an extracted copy of the entropy/material invariant and iterates the matter–metric source map to a fixed point. On the material-primary route `eps` is not integrated — it is derived from the current metric every step — so the ordinary metric-work term is absent and the invariant is carried natively. The performance tradeoff is nevertheless real: the production route performs one time-aligned endpoint-predictor hierarchy per step, then reconstructs matter on the returned metric without redepositing and closing the changed sources. This is an intentionally unclosed source map; it has no general O(dt^2) source-consistency guarantee. A fully closed live map would require one to five additional complete XCFC hierarchies on every step and would leave the current material-primary implementation. |
| `--endpoint-adm-replay` | compiled default on the binary route, **including burning runs** (the replay is clone-only, species-aware, and uses the material-staging route combustion already requires): **diagnostic-only** isolated, exact-material, source-closed ADM replays at `t=0` and at the final accepted endpoint, on deep copies. It never touches the trajectory. A burning run can therefore have a source-closed endpoint pair if its final stop is replay-eligible; one burning test merger selected replay but its `mass_left_grid` stop blocked the final score. Their cost is fixed per run. Periodic `--adm-every` rows remain stage diagnostics. |
| `--no-endpoint-adm-replay` | disable the two endpoint replays. This saves only their fixed start/end cost and leaves no source-closed accepted-endpoint ADM conservation pair. |
| `--cond 0` | thermal conductivity off (compiled default 0 everywhere). Must be 0 whenever `--bin-av` is armed (the executable refuses the combination — conductivity would spread the sub-cold deficit before AV builds the thermal reservoir). |
| **`--courant X`** | the timestep safety factor. **Compiled default 0.0625 on the binary hold** (the validated merger timestep; 0.25 on the single-star routes). Halving it halves dt: more accurate, twice as slow. This is a physics-accuracy choice, not a tuning knob. |

### Merger instruments

| option | meaning |
|---|---|
| `--bin-merger` / `--no-bin-merger` | switch the core-density guard from the stationarity band (0.8-1.2x initial, for holds) to the wide catastrophe band (0.01-10x, for mergers) and arm the collapse detector. **Compiled default ON on the hold**; `--no-bin-merger` restores the stationarity guard (a merger is then killed the moment compression exceeds 20%). |
| `--bin-collapse-alpha X` | collapse detector: stop cleanly (with full science ledger) when the minimum lapse drops below X (compiled default 0.25; 0 disables). A trip means runaway contraction — not, by itself, black-hole formation. |
| `--bin-core-guard-merged-maxrho` / `--no-bin-core-guard-merged-maxrho` | merged core-guard variable (requires `--bin-merger`; **compiled default ON on the hold**). It selected and latched in two burning test mergers, so it has been tested in full runs; it has not been re-run on the long mixed NS-QS merger with escaper removal whose post-merger guard stop at t=471 motivated it. The per-star core guard normally reads each star's centroid-core density average, which can read 0 after a mixed remnant becomes a core+envelope geometry. After the centroid separation first drops below R̄_A + R̄_B, the option latches and both bounds read each star's maximum density against its own t=0 maximum. Pairing spikes and dispersed components still trip. |

### Gravitational waves

Passive extraction (`--gw-extract cfc-quad`) is a **compiled default on the
binary hold** (it yields to `--diag-brake-jdot`); the
default does not count as a specification, so one explicit `--gw-extract off`
(or `cfc-quad`) still parses under the once-only rule. The reaction
(`--gw-reaction bt25`, `--gw-reaction-fade`, `--gw-reaction-requal-on-removal`)
is off by default — it is not certified through contact —
and is not written in `merger.cfg`: pass it on the command line.
These are once-only flags: a value written in a config, even `off`, makes a
second `--gw-extract` or `--gw-reaction` on the command line a refused
duplicate. Arming `bt25` without `--gw-reaction-requal-on-removal` makes the
compiled removal default yield (every particle is kept); with the switch,
removal and reaction compose. An explicit `--remove-escapers` with `bt25` and
no switch is refused.

| option | meaning |
|---|---|
| `--gw-extract cfc-quad` | passive full-matter quadrupole extraction. Writes `gw.csv`; no back-reaction on the fluid, so the orbit is unchanged. Safe to leave on. |
| `--gw-reaction bt25` | full-matter leading-quadrupole 2.5PN reaction (production-wired, experimental). Fixed baryon masses give exact discrete instantaneous-COM `Q/Qdot`; a long causal degree-5 fit supplies `Qdd` and a separate short degree-2, band-limited fit supplies `Q3`. A bounded joint work/torque closure produces an all-particle specific-canonical-momentum rate. It has no contact cutoff, fitted scale, exact `Q5`, or analytic Schott map. Requires an every-step constraint solve, implicit kick2, and either exact metric work or the cohesive entropy route's endpoint-staging source certificate. |
| `--gw-reaction-fade` | post-activation evidence fade (requires `--gw-reaction bt25`). After activation, an evidence-class refusal — the certified quadrupole signal decayed or de-tuned, e.g. a remnant ringing down toward axisymmetry — cuts the force to exact zero and the run CONTINUES: rows are receipted as `energy_route` `faded` with `hold_rr_bt_fade_*` keys and availability schema 3, the trapezoid anchor and activation are retired at the boundary, and a returning signal must re-earn the continuous qualification interval and re-ramp the C2 activation from zero. Hard failures (force cap, budget incompatibilities, cadence `fit_failure`, history loss, transaction refusals) still stop the run. Default OFF: without this flag the first post-activation refusal stops the run fail-closed (in a QS-QS test merger that stop came at t=191.3, during remnant ringdown). Fade-row flux is unavailable-not-zero; the applied ledger freezes over the fade. |
| `--remove-escapers` / `--no-remove-escapers` | escaper removal on the binary merger route, certified in function on a long mixed NS-QS test merger (box wall gone, ledgers exact). The raw structure field initializes OFF, but the **effective compiled binary-hold default is ON**. It yields to combustion, J projection, the legacy drag, exact metric work, and `bt25` without the composition switch. Certified-unbound and face-outflow particles are removed at the end-of-step seam with rest mass, energy, angular momentum, and linear momentum booked into receipted ledgers. |
| `--gw-reaction-requal-on-removal` | removal + reaction composition (unit-tested, NOT yet tested in a full run; requires BOTH `--gw-reaction bt25` and `--remove-escapers`). Each escaper-removal compaction is reported to the reaction as a receipted particle-set change: the bridge drops its application anchor, the operator drops its derivative history and re-enters the STARTUP contract on the survivor set (warm-up, continuous qualification with startup's bounded deadline, fresh non-applying anchor, C2 ramp from zero). Rows in the episode are zero-force `requal` rows (`energy_route` `requal`, plus a flag-gated trailing `requal_row` column in `gw_rr_bt.csv`); their flux is unavailable-not-zero and the applied ledger freezes. A removal inside an open episode restarts it. The re-entered startup's bounds are fatal under their own tokens with fade disabled (`rr_bt_requal_derivative_wait_exceeded`, `rr_bt_requal_startup_qualification_exceeded`) and open a fade episode with `--gw-reaction-fade`. Receipts `hold_rr_bt_requal_*`, availability schema 4. The removed-J and applied-sink ledgers stay separate channels. Default OFF: without it an explicit `--remove-escapers` together with `bt25` is refused up front, and the compiled removal default yields. |
| `--gw-reaction legacy-bulk25` | the older two-centroid drag. Pre-contact only; it cannot react a remnant. Diagnostic use. |
| `--diag-brake-jdot <rate>` | DIAGNOSTIC angular-momentum brake: a COM-centered pure-torque endpoint state edit removing Jz at the prescribed constant rate — a collapse parameter study, **never radiated GW**. Structural zero net impulse and the exact prescription are re-verified per step fail-closed; the sink books into the shared applied-sink ledgers (dJ_balance and the eps budget keep closing) plus its own jdec channel and `hold_diag_brake_*` receipt keys. Refuses any `--gw-reaction`/`--gw-extract`, combustion, and J-projection; binary hold only; default OFF, off-path bit-identical. |
| `--diag-brake-start <t>` | apply the diagnostic brake only from this time (default 0; requires `--diag-brake-jdot`). |

`bt25` is operational through contact and post-contact evolution. Schema 5
adds a newest-nine-row cadence floor, explicit `omega*H` passband telemetry,
continuous startup qualification, C2 activation, an exact rest-mass force cap,
and transactional momentum/material application. An NS-NS test merger with
about 1000 particles per star reached `t=192`, committed 1886 impulses, and
remained ready in the remnant. It was an eccentric `bin-vfac=0.6` capture,
not a quasi-circular inspiral validation.

That operational result is not a certification. No exact
`Q5`, analytic Schott term, or RR-on ADM/Bondi balance is implemented, and the
matched grid/particle/cadence/box/orientation/reaction-off ladder has not been
completed. See `GW_RADIATION_CERTIFICATION.md` for the gates and evidence.

### Output cadence

| option | meaning |
|---|---|
| `--diag-every N` | write a diagnostics row every N accepted steps. Binary route seed 1; active `merger.cfg` value 1. `--snap-every` must be an exact multiple of it. |
| `--adm-every N` | stage ADM reduction. Binary/config value 10. |
| `--print-every N` | console progress. Binary route seed 1; active `merger.cfg` value 20. |
| **`--snap-every N`** | snapshots. Binary route seed 0; active `merger.cfg` value 8, so bare `merge` uses 8. Snapshots feed movies and disk use. |

`--snap-every 0` disables snapshots. `merge` derives the snapshot directory
(the run directory) only for a positive cadence; on the direct
`--binary-from-stars` / `--binary-superpose` routes a positive cadence needs
an explicit `--snap-dir`, and `--snap-dir` without a positive cadence is
refused.

### Per-run choices (NOT in configs — command line only)

`--sep` (separation; `merge` derives 1.3x the sum of stellar radii),
`--bin-vfac` (launch speed as a fraction of the Newtonian circular value;
0.6 = plunging capture, 0.72–0.75 = grazing high-J merger — measured circular
is ~0.78 at sep 18.5), `--bin-rot-deg` (rotate the whole configuration vs the
grid, for orientation A/Bs), `--n` (metric grid cells per axis: 64 = cheap
ladder, 96 = production), `--Lbox` (the grid HALF-width in code units — a box `--Lbox 40` spans -40..+40; `merge` derives it from the stellar edge), `--tmax` (end time, code units; 1 code
time unit = 4.9255 microseconds), `--max-steps`, `--threads` (omit = all
cores), and the identity options (`--tag`, `--outdir`, `--field-dump`,
`--snap-dir`).

### ID-check config (`configs/id_check.cfg`)

`--tmax 0` runs stop after building the initial data; hold-stage options
(`--bin-av*`, `--bin-merger`, ...) are refused there and the compiled hold
defaults are NOT applied at `--tmax 0`, so ID checks use this smaller config:
route flags + `--bin-eq-rescale` + `--kdk-profile synchronized` (the named
integrator-profile selector; do not combine it with individual KDK flags like
`--implicit-kick2`).

### Optional extras (not in the shipped configs)

`--bin-common-metric-relax` (the FIRE relaxation, a residual polisher after
the equilibrium rescale; fail-closed, no knobs), `--bin-rr`
(legacy radiation-reaction channel, diagnostic-only), `--combustion`
(hadronic-to-quark conversion).

| option | meaning |
|---|---|
| `--combustion-av-split` | **the event-time entropy split** (requires BOTH `--combustion` and `--bin-av`). **DEFAULT ON whenever `--combustion` is armed on a binary hold.** It yields if AV itself was turned off, and `--no-combustion-av-split` restores the historical AV-free burning envelope. Receipt: `hold_default_combustion_av_split`. The converted particle's half-step material base is re-based onto the product EOS at the endpoint density exactly in specific internal energy; malformed or subcold results fail closed. Existing T0/evolve test sources cover the route and it has been tested in one full merger run. Status: implemented, test-covered, tested in one full run, and not certified. |
| `--no-combustion-av-split` | the explicit off: the historical AV-free burning envelope (AV yields with it). |

### Combustion (hadronic -> quark burning): the `--burn-*` knobs

`--combustion` turns on conversion of hadronic matter into strange quark
matter on a mixed NS-QS pair. It is **opt-in** — it is a physical choice
about the system, not a numerical default — and it needs exactly one speed
selector. Every `--burn-*` option below refuses to be given without
`--combustion` (`--burn-* options require the explicit --combustion
selector`). None of them lives in a config file: they are command-line only.

`--combustion-help` prints the full reference from the binary itself.

**Speed of the conversion front** (in the unburned fluid's local rest frame;
pick one):

| option | meaning |
|---|---|
| `--burn-v V` | constant speed, `0 <= V < 1` in units of c. `0.03` is the slow/deflagration end. This is a PRESCRIBED speed, not a measured one — always quote it together with the delivered-vs-prescribed verdict from `tools/xcfc_burnfront.py`. |
| `--burn-cs-frac F` | speed as a fraction of the local sound speed, `F*c_s*rho^p`, `F > 0`. The physically self-scaling choice. |
| `--burn-cs-rho-power P` | the optional exponent `p` above (default 0). |
| `--burn-cs-cap V` | optional ceiling on the sound-speed proxy, `0 <= V < 1`. |

**Where and whether an event may fire:**

| option | meaning |
|---|---|
| `--burn-rho-min R` | **REQUIRED.** Ignition density floor in code units, `R > 0`. Physically the neutron-drip point: below it the crust's Coulomb barrier blocks strangelet absorption. There is no default because the right value depends on your EOS pair. |
| `--burn-front-cfl C` | how far the front may advance per step, `0 < C <= 1` (default 0.5). |
| `--burn-max-pressure-jump X` | **REQUIRED.** Rejects an event whose relative pressure jump exceeds `X`, `X >= 0`. The guard against converting across an unresolved discontinuity. |
| `--burn-max-substeps N` | event-substep budget per hydro step (default 256). Exceeding it stops the run on the front's own refusal rather than quietly dropping events. |

**Prompt radiation — `--burn-radiated-fraction F`:**

`F` in `[0,1]`, **default 0**. This is an uncalibrated prompt-loss bracket,
not neutrino transport. No full run has used a nonzero `F`, so no effect
on event counts, collapse timing, or remnant fate has been measured.

At each conversion the code computes the *cold-isobar affinity* — the
binding energy released per unit rest mass, `h_fuel - h_product` evaluated
on the two zero-temperature branches at the **same pressure**. `F` is the
fraction of that release emitted immediately, isotropically in the product's
rest frame. The rest stays in the fluid as heat. At `F = 0` the entire
radiative branch is dead code and the map is purely adiabatic: the release
shows up automatically as thermal energy above the lower quark cold curve
(do **not** also add the binding Q-value by hand).

What a nonzero `F` does, exactly: a covariant four-force decrements the
converted particle's canonical `(s_i, epsilon)`, and the exact opposite is
booked in an energy/momentum/angular-momentum radiation ledger that closes
to zero. Baryon mass is untouched bit-for-bit — the run aborts if it moves.
In the implemented transaction the matter source decreases because nothing
re-deposits what the ledger absorbs. This describes code semantics, not a
validated neutrino-loss model.

**Choosing a value.** There is no neutrino transport anywhere in this code —
no opacity, no leakage, no trapping criterion — so `F` is a bracket, not a
measurement:

| `F` | what it assumes | when it is the honest choice |
|---|---|---|
| `0` (default) | complete modeled retention: release remains as heat | The only branch tested in full runs |
| `0.1` | small prompt-loss sensitivity arm | Not yet tested in a full run; event acceptance may differ from `F = 0` |
| `0.3` - `0.5` | stronger prompt-loss sensitivity arm | Not yet tested in a full run; no A/B benchmark exists |
| `1.0` | extreme transaction limit | Not yet tested in a full run and likely to encounter the overdraw refusal below |

An `F = 0` burning run records a nominal retained-binding diagnostic. It
must not be reinterpreted as an `F > 0` run or used to predict an event-identical
radiating arm; prompt loss can change admissibility and event history.

**The one trap.** A large `F` does not radiate more; past a point it stops
converting. The draw is capped by the product's LOCAL thermal excess, and a
request above it rejects the event (`RadiationOverdraw`), rolls it back and
retries. The receipt only exposes an aggregate `combustion_events_rejected`,
so a front stalled by an over-aggressive `F` is not distinguishable there
from any other rejection cause — compare `combustion_events_hydro_committed`
against an `F = 0` control if the burn looks anaemic. A nonzero `F` also
requires the affinity to be strictly positive (an endothermic conversion is
refused outright) and requires event substepping headroom.

**Status, honestly:** no nonzero `F` has been tested in a full run.
It is covered by a module unit test (`F = 0.10`, `F = 0.05`) that links the
combustion and primitive-recovery translation units only — no evolve loop,
no metric. No benchmark number is quoted for Example 3c of
`docs/EXAMPLES_XCFC.md` (see `docs/NOT_CERTIFIED.md` item 8d). Treat the
first production use as the flag's first full-run test.

**Composition.** Combustion refuses the `bt25` radiation reaction and the
diagnostic J brake. The compiled escaper-removal default yields to
combustion. The two compose only when `--remove-escapers` and
`--combustion-escaper-removal` are both given explicitly; that switch is in
the source, off by default, and has not yet been tested in a full run, so it
is not a validated capability. Without it, ejecta reaching the metric-grid
edge stop a burning run on `mass_left_grid`.

**What a burning run with at least one conversion writes:** a per-event ignition CSV
(`burn_ignitions.csv`) with the exact event time, position, fuel state and
locally prescribed speed. `tools/xcfc_burnfront.py` turns it into the
delivered-vs-prescribed front-speed verdict. `tools/run_report.py` prints
the conversion and radiation ledgers.


---

## 2. Star/EOS configs (`configs/eos_*.cfg`)

A star config carries the matter model and the build numerics; per-star
choices (`--rhoc`, `--N`, `--n`, the output path) stay on the command line.

### Choosing the matter model

| option | meaning |
|---|---|
| `--eos poly` | simple polytrope (K=100, Gamma=2). Testing only. |
| **`--pp-gamma-th X`** | thermal Gamma-law index for the piecewise-polytrope path (default **1.75**, must satisfy 1 < X <= 2). Governs shock heating: a stiffer index means more thermal pressure, which holds a merger remnant up longer. The strange path has the same knob as `--sq-gamma-th`. **Star files written before this option existed carry a hardcoded 2.0 and keep it when loaded**, so an old star does not silently change meaning; rebuild it to pick up the 1.75 default. |
| `--eos pp` | piecewise polytrope; pick the star with `--pp-preset NAME` (SLy, SFHoHD, ... — a wrong name prints the full list). SFHoHD is the two-families hadronic star of the Bucciantini et al. (arXiv:1908.02501) comparison. |
| `--eos strange` | the generic self-bound strange-quark EOS (finite surface density, physical negative-pressure branch). Parameters below. |

### Strange-EOS parameters (`--eos strange` only)

| option | meaning |
|---|---|
| **`--sq-b14 X`** | bag constant as B^(1/4) in MeV. Larger B = more bound, smaller star. Use PUBLISHED values (135, 137.5); never the Newtonian code's internally rescaled 140.31. |
| **`--sq-a4 X`** | QCD correction to the quark pressure (1 = free quarks; 0.7–0.75 in the shipped configs). Smaller = softer. |
| `--sq-ms X` | strange-quark mass in MeV (100). |
| **`--sq-gap X`** | color-superconducting pairing gap in MeV. 0 = plain interacting bag; 80 in `configs/eos_ABPR_B135.cfg` (raises the maximum mass). |
| `--sq-a2 X` | alternative to ms/gap: supply the effective a2 = ms^2 - 4 gap^2 coefficient directly (MeV^2). |
| `--sq-mb X` | baryon reference mass in MeV (939.56542052, the neutron mass). Both stars of a binary must share it. |
| `--sq-gamma-th X` | thermal Gamma-law index for shock heating (1.75 everywhere in this project). |

### Build numerics

| option | meaning |
|---|---|
| `--nngb N` | SPH neighbour target (50). Both stars of a binary must share it. |
| `--hmax X` | smoothing-length ceiling as a fraction of the stellar radius (0.5). |
| `--relax N` | relaxation steps toward this code's discrete equilibrium (1000 for production stars; 0 = TOV-probe only, seconds, used to find `--rhoc` by bisection — see EXAMPLES_XCFC.md Example 1). |

### Command-line-only star choices

`--rhoc` (central baryon rest-mass density in code units — THE mass selector;
find it by TOV bisection, anchors are written in each eos config's header),
`--N` (particle count), `--n` (isolated build grid).

---

## Writing a new config: the three rules

1. **Physics of every run, identity of none.** If a value would differ
   between two runs of the same study (mass, separation, duration, tag),
   it does not belong in a config.
2. **One variable per control config.** `merger_legacy_av.cfg` differs from
   the compiled hold defaults in one physics group (artificial viscosity)
   and also switches off two diagnostics (endpoint ADM replay, passive GW
   extraction), so an A/B against `merger.cfg` isolates that group. Follow
   that pattern for new arms.
3. **State the why in comments.** Every shipped config carries its rationale
   and its verified anchors (masses, radii, receipts) in the header — a
   config without comments is a flag wall with extra steps.
