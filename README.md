# SPH-merger — compact-star merger simulations

Smoothed-particle-hydrodynamics simulations of compact-star binaries — neutron stars, self-bound quark (strange) stars, and mixed NS–QS systems — from stellar construction through merger, remnant, and (mixed pairs) hadronic-to-quark burning. C++17 + OpenMP, no external dependencies, deterministic at fixed thread count. Units are G = c = M☉ = 1 (length 1.4766 km, time 4.9255 µs).

The repository contains **two complementary engines**:

| | **Newtonian engine** (`sph_newtonian`) | **Relativistic engine** (XCFC) |
|---|---|---|
| gravity | pseudo-potentials + self-gravity | conformally-flat GR (XCFC), scalar + vector sector |
| strengths | fastest; BH–star runs; radiation-reaction drag; burning front (see the burning row) | baryon number exact; binding energy automatic; real TOV maximum mass; collapse detection |
| stars | NS (piecewise polytropes), QS (bag-model family), polytropes | same EOS families, built as reusable checksummed star files |
| binaries | any two prebuilt stars, two EOS in one run | same, incl. mixed NS–QS with per-particle species |
| burning | propagating front; the prescribed speed is certified on frozen geometry only, not in a live merger, where the delivered speed is larger (SPEC.md §24.6b) | exactly conservative event transaction; auto-substepped front; optional modeled prompt-loss branch (module-tested, not yet tested in a full run); per-run delivered-speed instrument |
| gravitational waves | radiation-reaction drag | passive quadrupole extraction on by default for positive-duration XCFC binary holds; optional `bt25` rest-mass radiation reaction, applicable through post-merger, with `--gw-reaction-fade` for a fading remnant signal |
| limits | Newtonian gravity | conformal flatness — no wave zone, no BH–star; the `bt25` radiation reaction is off by default and not certified (no exact Q5 or ADM/Schott certificate); escaper removal works as designed in one merger test (N=1000/star, no matched control); **burning has no neutrino transport** — released binding energy stays in the fluid unless you ask for prompt radiation |

Use the Newtonian engine for speed and BH–star systems; use the XCFC engine when relativistic structure, baryon exactness, or collapse matters. Cross-checks between the two on the same physical setup are a design feature.

The canonical distinction between raw fields, effective binary-hold defaults, test coverage, live evidence, and scientific certification is **[docs/STATUS_MATRIX.md](docs/STATUS_MATRIX.md)**.

## How this code was built

*A note from the author.*

I made this project to test my own way of coding with AI agents on a large physics project. I built it by directing the agents; I did not type most of the code myself. The agents (mainly Claude Code, with Codex for independent validation, and also my own custom agents) wrote most of the source, the tests and the documentation.

**Status.** The code is in pretty good shape, but it is not fully validated and it needs further work. What is tested and what is still unproven is listed in [docs/STATUS_MATRIX.md](docs/STATUS_MATRIX.md) and [docs/NOT_CERTIFIED.md](docs/NOT_CERTIFIED.md).

How I worked:

- I decide what to model, which approximations to accept, and what counts as a correct result.
- A large task starts from a written plan with fixed rules and stop conditions. The work was done on several machines, and [HANDOFF.md](HANDOFF.md) lets a new agent continue the project without me explaining it again.
- Results are checked again after they are written. Audits have withdrawn earlier claims when the evidence did not support them.
- No agent runs a simulation, commits or pushes without explicit go-ahead.
- Every new feature starts switched off and must leave existing results bit-for-bit unchanged. It becomes a default only after it passes a recorded test.

The physics choices are mine, and so are any mistakes that remain.

## What has been checked against known physics

This is a short list of the tests in which the code is compared with an exact solution, an independent calculation or a published result, with the resolution that was used. The numbers come from the project's test reports and run receipts. Errors of a few percent are normal for resolutions this low. They may get smaller with more particles and a finer grid, but in most cases that has not been measured yet. The details are in [docs/method_xcfc.pdf](docs/method_xcfc.pdf) (section "Verification and validation evidence"), [REPORT.md](REPORT.md) (Newtonian engine) and [docs/NOT_CERTIFIED.md](docs/NOT_CERTIFIED.md).

**Relativistic engine (XCFC)**

| Test | Compared with | Resolution | Result |
|---|---|---|---|
| Metric solver | manufactured solutions | grid refinement | second-order convergence (measured order 2.00); outer boundary condition good to about 0.5% |
| Spherical star, metric equations | TOV solution | one-dimensional reference | agreement to 5e-10 |
| Star on the three-dimensional grid | TOV solution | 16 and 24 cells per stellar radius | acceleration inside the star good to about 1% and 0.5% |
| Quark-star structure | coarse against fine integration | — | agreement better than 2e-5 |
| Isolated star stays in equilibrium | its own initial state | 30,000 particles, 32 cells per radius, 41 dynamical times (3.9 ms) | core density stays within -1.2% and +0.4%, slow drift -0.5%; rest mass exact |
| Radial-mode solver (offline) | published value, 1.4419 kHz | — | 1.4425 kHz, 0.04% |
| Radial oscillation, metric frozen | perturbation theory, 2.686 kHz | 30,000 particles, 32 cells per radius | 2.687 kHz, 0.03% |
| Radial oscillation, metric evolved | perturbation theory, 1.4425 kHz | same | 1.511 kHz, 4.8% high; not a clean reproduction (see below) |
| Radiation-reaction formulas | Peters formulas for two point masses | analytic orbits, no fluid | fluxes within 1-4%; orbital decay within 0.2% |
| Wave-extraction tool | analytic circular binary | — | flux and strain better than 1e-7 |
| Combustion event | conservation laws | each event | baryon number, energy and momentum unchanged to the last bit |
| Conservation in a merger | — | 1050-1450 particles per star, 64³ grid | baryon number exact; angular momentum drifts by 0.3% (0.9 ms run) to 4% (2-3.4 ms runs) |

**Newtonian engine** (17,256 particles, the resolution of Kluźniak & Lee 2002)

| Test | Compared with | Result |
|---|---|---|
| Test orbits around the black hole | analytic orbital frequencies | epicyclic frequency ratio to 0.04-0.13%; orbits stable and unstable where they should be |
| Star model | solution of the structure equations | central density -0.4%, radius -1% |
| Isolated star | its own initial state | central density drift 0.02% |
| Conservation, radiation reaction off | — | angular momentum to 1e-12, energy to 1e-4 |
| Black hole + quark star merger | Kluźniak & Lee (2002), six runs | same outcome as published in all six: the star is swallowed whole, with no disc and no ejecta; accretion times are 25-26% longer than the published ones |

The Newtonian comparison runs used the original form of the quark equation of state (`--qm-no-cohesive`).

**Not yet precise enough, or not yet tested**

- **Radial mode with the evolved metric.** The 4.8% comes from a star that was not perturbed on purpose, in a run too short to fix the frequency better than 0.28 kHz. A longer run with a seeded perturbation and more particles should do better; it has not been made.
- **Rotating stars.** The metric fields differ from the reference solution (XNS) by 0.65% to 2.8%, the shift being the least accurate. The target was 0.1%.
- **Mergers.** Angular momentum is conserved only at the percent level with about 1000 particles per star, and there is no resolution study of a full merger.
- **Shocks.** The relativistic engine has not been run on the standard shock-tube tests.
- **Inspiral.** The binaries start close together and below the circular speed. There is no quasi-circular inspiral, and radiation reaction has not been compared with a full general-relativistic one.
- **Combustion front.** Each conversion event is exactly conservative, but the speed at which the front actually moves is not converged: in the run that was checked, the prescribed speed accounted for about a third of the motion and the rest was matter flowing into the interface.
- **Collapse.** The code stops when the minimum lapse falls below a threshold. There is no horizon finder, so the code cannot show that a black hole has formed, and the collapse has not been compared with a full general-relativistic simulation.

## Build

See **[BUILDING.md](BUILDING.md)** (Windows / Linux / macOS). Short version:

```powershell
.\build.ps1          # Newtonian  -> sph_newtonian.exe
.\build_xcfc.ps1     # XCFC       -> xcfc_evolve_eqrescale.exe
```

These two scripts compile only; they run no test. The XCFC executable has a built-in self-test, `--selftest`: a fixed known-answer suite on the canonical K = 100, Γ = 2 polytrope. It builds a small star with its initial data, calls the evolution routine in several of its checks, writes `t0.json` and prints `T0 self-checks: N failure(s)`. It does not create its output directory and refuses to overwrite an existing `t0.json`:

```powershell
mkdir runs\t0_check
.\xcfc_evolve_eqrescale.exe --selftest --outdir runs\t0_check
```

Requirements: GCC ≥ 10 (OpenMP), and Python 3 with the packages in `requirements.txt` (numpy, matplotlib, scipy, imageio, imageio-ffmpeg) for analysis and movies: `python -m pip install -r requirements.txt`. Never `-ffast-math`.

## Quick start — relativistic merger in three commands

```powershell
# 1. build two stars (EOS + build numerics live in a config; rhoc selects the mass;
#    eos_NS.cfg / eos_QS.cfg are the generic configs — edit their preset/parameter
#    lines for other models, and see --list-eos for everything available)
.\xcfc_evolve_eqrescale.exe star stars\qs135.xstar --config configs\eos_QS.cfg --rhoc 9.32e-4  --N 2000 --n 48
.\xcfc_evolve_eqrescale.exe star stars\ns135.xstar --config configs\eos_NS.cfg --rhoc 1.954e-3 --N 2000 --n 48

# 2. merge them (the physics defaults are compiled in, so this one line
#    already runs the recommended setup -- configs\merger.cfg auto-loads only
#    the output cadence; every default has a --no-* switch; separation, box
#    and run name derive from the stars; all overridable)
.\xcfc_evolve_eqrescale.exe merge stars\qs135.xstar stars\ns135.xstar --tmax 300 --tag MYRUN

# 3. movie (quark matter blue, nuclear matter amber; collapse stamped; lapse status on every frame)
python analysis\make_movie_views2.py --run runs\MYRUN --out runs\MYRUN\movie.mp4 --mode proj --by-material
```

Those particle counts are generic examples. `--N` is a target: the particle lattice realizes a count that can differ from it, so `--N 1200` does not guarantee at most 1200 particles. To see the realized count for a target before building a star:

```powershell
.\xcfc_evolve_eqrescale.exe --count-lattice --N 1200
```

This calls the same lattice tuner the star builder uses and prints one line (`HCP_LATTICE_COUNT target=... realized=... delta=... unit_spacing=...`). It takes only `--N`, runs no solve and writes no file.

Then read the run:

```powershell
python tools\run_report.py runs\MYRUN     # the unified report
python tools\explain_run.py runs\MYRUN    # the focused plain-language narrative
```

`run_report.py` is the unified ten-section report (how the run ended, physics armed, conservation, merger outcome, ejecta by species, GW/reaction ledgers, Ω(r), tidal k2/Λ) with every number provenance-tagged in code and physical units; `explain_run.py` is the narrative reader backed by receipt keys.

**Burning (hadronic → quark conversion):** in the XCFC engine, mixed NS–QS pairs default to frozen composition; `--combustion` turns conversion on. (The Newtonian `sph_newtonian binary` has the opposite default: a mixed pair converts unless `--no-burning` is given.) In the XCFC engine, burning composes with the shock-capture (artificial-viscosity) bundle: an event-time entropy split re-bases every converted particle onto the product EOS at the endpoint density, exactly in the specific energy, so the conversion and the viscous heating do not double-count each other. The split arms itself whenever combustion is on and artificial viscosity is not switched off; `--no-combustion-av-split` selects the AV-free burning envelope. The conversion event keeps baryon number bit-exact by construction, and with `--burn-radiated-fraction F` the implemented event transaction removes part of the released binding from matter while booking the opposite in a radiation ledger. A nonzero `F` has not been tested in a full run, so that branch is implemented and module-tested only and supports no remnant-outcome claim.

Note what the default means physically. There is **no neutrino transport** here, so at the default `F = 0` the modeled released binding stays in the fluid as heat. Treat `--burn-radiated-fraction` as an uncalibrated sensitivity parameter, not neutrino transport and not a known control of the remnant's fate. A combustion run with at least one conversion writes a per-event ignition CSV (`burn_ignitions.csv`); `tools/xcfc_burnfront.py` turns it into the delivered-vs-prescribed front-speed verdict that must accompany any quoted burning speed. Complete worked examples: **[docs/EXAMPLES_XCFC.md](docs/EXAMPLES_XCFC.md)** (combustion section).

**Gravitational waves:** passive extraction (`--gw-extract cfc-quad`) is a compiled default of the positive-duration binary hold, so a `merge` run writes `gw.csv` (the quadrupole source at every accepted step) unless it is initial-data only (`--tmax 0`) or uses `--diag-brake-jdot`; `--gw-extract off` switches it off (once-only flag; the default does not count as a specification). Then

```powershell
python tools\xcfc_gw_flux.py runs\MYRUN\gw.csv
```

for the energy and angular-momentum fluxes and the distance-scaled strain `r·h₊`, `r·h×`. Extraction is passive — it does not touch the trajectory, so an extraction run is its own control. It is a leading-order l=2 quadrupole model evaluated on the simulated source, not a wave-zone extraction: a conformally flat spacetime carries no propagating radiative degrees of freedom.

Radiation *reaction* (`--gw-reaction bt25`) is operational through post-merger in its experimental form: exact rest-mass `Q`/`Qdot`, separate causal fits for `Qdd` and band-limited `Q3`, and a bounded, rotation-covariant work/torque closure applying the full-matter impulse. `--gw-reaction-fade` lets an evidence-class refusal after activation cut the force to exact zero and continue the run, re-qualifying if a certifiable signal returns. Both validity edges have been measured in merger tests: evidence fade at the weak edge, and the perturbative force cap at the strong edge, which a high-J mixed-EOS merger exceeded at contact. Invocation and receipt checks: **[Example 2c](docs/EXAMPLES_XCFC.md#example-2c--gravitational-waves-with-and-without)**.

The reaction is **off by default**, for two reasons. It is not certified through contact: exceeding the force cap is a hard failure that stops the run. And it does not compose with escaper removal on its own: with `--gw-reaction bt25` alone the default removal switches itself off, and keeping both needs `--gw-reaction-requal-on-removal`. Under that switch each removal re-qualifies the reaction on the surviving particles, receipted (`hold_rr_bt_requal_*`, zero-force `requal` rows, a fresh ramp), with removed-J and applied-sink ledgers kept separate; that composition is unit-tested but not yet tested in a full run.

This is not a direct `Q^(5)` implementation and has no analytic ADM/Schott certificate; the configuration tested (`--bin-vfac 0.6`) is a deliberately sub-circular eccentric merger, not a certified inspiral. Read the evidence and remaining controls in **[docs/GW_RADIATION_CERTIFICATION.md](docs/GW_RADIATION_CERTIFICATION.md)** before using it quantitatively.

**Escapers and the box wall:** on the binary merger route, escaper removal takes certified-unbound and face-outflow particles out of the simulation and books their rest mass, energy, J and P into receipted ledgers (`hold_escaper_*`, `dJ_removed_cum` in `diag.csv`; per-event rows in `escaper_events.csv`), so ejecta leaving the domain do not pile up against the box wall. It is on by default, except that it switches itself off in a few compositions, including `--combustion` and `--gw-reaction bt25` without `--gw-reaction-requal-on-removal`; `--no-remove-escapers` is the control arm. It works as designed in one NS–QS merger test (1.35 + 1.35 M☉, the arXiv:1908.02501 comparison pair, N=1000 per star, followed to t ≈ 471): no mass collects at the box wall and the ledgers are exact. That is one test with no matched control, so quote it as such. A movie of this test is described in [videos/README.md](videos/README.md).

## Quick start — Newtonian merger

```powershell
# `star` does not create the folder of --out; runs\ ships with the repository.
# Two stars without a black hole use the `binary` mode. In this engine a mixed
# NS-QS pair converts nuclear to quark matter by default; add --no-burning to
# the `binary` line for frozen composition.
.\sph_newtonian.exe star   --eos qm --B14 137.5 --a4 0.75 --gap 0 --ms 100 --M 1.35 --tov-match --n 2000 --out runs\qs.bin
.\sph_newtonian.exe star   --eos pp --pp SFHoHD --M 1.35 --tov-match --n 2000 --out runs\ns.bin
.\sph_newtonian.exe binary --star0 runs\qs.bin --star1 runs\ns.bin --ri-frac 1.35 --tmax 1000 --outdir runs\NSQS
python analysis\make_movie_views2.py --run runs\NSQS --by-material

# black hole + star (Newtonian engine only): a BH-run preset sets the black
# hole, the orbit and the duration; --mbh overrides the preset BH mass
.\sph_newtonian.exe star  --preset A --out runs\starA.bin
.\sph_newtonian.exe merge --run A50 --star runs\starA.bin --outdir runs\BH_A50
python analysis\make_movie_views2.py --run runs\BH_A50
```

Full command references: **[EXAMPLES_NEWTONIAN.md](EXAMPLES_NEWTONIAN.md)** and **[docs/MANUAL_NEWTONIAN.md](docs/MANUAL_NEWTONIAN.md)**.

## Choosing N and n (particles vs metric grid)

`--N` is the target particle count per star; the lattice realization can differ and must be read from `N_realized` in the artifact receipt. `--n` is metric-grid cells per side. They are not independent: the grid should resolve what the particles carry (spacing dx ≈ the SPH smoothing length h ∝ R/N^(1/3)), and the project's conservation study showed they must be **co-refined** — refining the grid alone at fixed particles is not a continuum sequence and actually worsens raw J while improving ADM (docs/CONSERVATION_FIX_2026-08-09.md §5). Rule of thumb at the standard merger box (`--Lbox 40`): **n ≈ 64 · (N_star/1000)^(1/3)**, rounded to {48, 64, 96, 128}; equivalently, scale n by 2^(1/3) ≈ 1.26 for every doubling of N.

Validated pairings (star builds use their own smaller auto box; the merger rows are at Lbox 40, and wall times were measured on an i7-10710U CPU):

| purpose | N per star | `--n` | anchor / cost |
|---|---|---|---|
| mass-bisection probe (`--relax 0`) | 300 | 32 | seconds |
| star build, working tier | 1000–2000 | 48 | 2–3 min |
| star build, production tier | 4000–5000 | 64 | ~10 min |
| merger, working tier | ~1000 | 64 | t=180 in ~25–35 min |
| merger, mid tier | ~2000–2400 | 96 (64 acceptable for scoping) | t=180 in ~2–3 h (interpolated, not separately measured) |
| merger, production tier | ~4500 | 96 | t=540 in ~10.5 h |
| merger, high tier | ~8000+ | 128 | co-refined extension; uncharted cost |

Two rules that keep the pair honest: (1) when you double N, move n up one step — never refine only one of them when quoting convergence; (2) if you enlarge the box, keep dx fixed by scaling n with it (n=96 at L=60 and n=128 at L=80 have the same dx). Combustion has only been run at ≤2000 particles per star, i.e. the working and mid tiers.

You can also just omit `--n` on the binary route: the driver derives it from the loaded stars by the same co-refinement rule (box-aware, choosing from 32, 48, 64, 96, 128, 192), prints the derivation at launch, and receipts it (`binary_grid_n_derived`). An explicit `--n` always wins.

## Configuration files

EOS/build parameters and legacy control arms live in editable configs. The production physics policy of a positive-duration binary hold is compiled into the executable; `merge` additionally auto-loads one cadence file:

| file | what |
|---|---|
| `configs/merger.cfg` | auto-loaded by `merge`: output cadence, plus the documented list of the **compiled defaults** of the binary hold — equilibrium star import, Balsara + time-dependent artificial viscosity, entropy/material energy route, C1 metric sampling, implicit kick with 8 passes, merger guards + collapse detector, escaper removal, passive GW extraction, courant 0.0625, each with a `--no-*` or value off switch. Cohesive tensile stabilisation auto-arms for any quark pair whose EOS reaches P < 0; `--no-cohesive-tensile` disarms it. Radiation reaction and combustion stay opt-in. See docs/CONFIG_MANUAL.md Sec. 0 |
| `configs/merger_legacy_*.cfg` | control arms for benchmark experiments; each file's header says what it changes |
| `configs/id_check.cfg` | initial-data-only checks (`--tmax 0`) |
| `configs/eos_NS.cfg`, `configs/eos_QS.cfg` | the GENERIC stellar-matter configs: pick any of the 35 built-in nuclear presets (`--list-eos` prints them) or any bag-model parameter set by editing one block |
| `configs/eos_<MODEL>.cfg` | provenance-pinned parameter sets that the benchmark runs against published results use by name — leave unedited |

Every option is explained in plain language in **[docs/CONFIG_MANUAL.md](docs/CONFIG_MANUAL.md)**. Receipts record the config path, its content hash, and the expanded flags, so any run is reconstructable from its own output directory.

## Reading results

Every run writes a JSON **receipt** (exact command, config hash, EOS parameters, conservation ledgers, refusal/repair counters) plus per-step diagnostics (`diag.csv`) and v4 snapshots carrying per-particle material and origin tags. Design rules the code enforces on itself:

- **fail closed** — malformed input, incompatible options, or a non-converged solve refuses the run rather than guessing;
- **no cancellation knobs** — conservation is measured and reported, never projected back;
- **honest instruments** — a lapse-collapse trip is labelled *runaway contraction* (there is no horizon finder); movies stamp every frame past that point as non-physics; a missing measurement prints "not recorded".

`python tools/run_report.py runs/<TAG>` renders an XCFC run directory as the unified report; `tools/explain_run.py` is the focused narrative. Single- question instruments (in `tools/`; most are described in `tools/README.md`) include `xcfc_gw_flux.py` (GW fluxes and strain; source-discontinuity guard, default ON), `remnant_omega_profile.py` (Ω(r), J transport, effective viscosity) and two independent tidal Love-number routes compared by `tidal_love.py`. The driver's `--diag-brake-jdot` is a prescribed diagnostic J sink, never reported as radiated GW.

## Documentation map

| document | contents |
|---|---|
| [BUILDING.md](BUILDING.md) | compilers, flags, per-OS instructions |
| [HANDOFF.md](HANDOFF.md) | hand-off note: the working rules and where to start on this code |
| [docs/EXAMPLES_XCFC.md](docs/EXAMPLES_XCFC.md) | XCFC manual: every workflow with copy-paste examples |
| [docs/CONFIG_MANUAL.md](docs/CONFIG_MANUAL.md) | every config option, in plain language |
| [docs/MANUAL_MERGER.md](docs/MANUAL_MERGER.md) | XCFC merger flag semantics in depth |
| [docs/XCFC_TWO_STAGE.md](docs/XCFC_TWO_STAGE.md) | star artifacts, binary construction, refusal tables |
| [docs/XCFC_COMMON_METRIC_BINARY_ID.md](docs/XCFC_COMMON_METRIC_BINARY_ID.md) | common-metric binary initial data for imported stars |
| [docs/method_xcfc.pdf](docs/method_xcfc.pdf) ([TeX source](docs/method_xcfc.tex)) | the XCFC method document: physics, derivation, numerical algorithms, validation, and known limitations |
| [docs/CONSERVATION_FIX_2026-08-09.md](docs/CONSERVATION_FIX_2026-08-09.md) | XCFC conservation status: energy, angular momentum, and the co-refinement result |
| [docs/GW_RADIATION_CERTIFICATION.md](docs/GW_RADIATION_CERTIFICATION.md) | gravitational-wave extraction/reaction status |
| [docs/STATUS_MATRIX.md](docs/STATUS_MATRIX.md) | canonical raw/effective/config defaults and implementation/test/certification status |
| [docs/NOT_CERTIFIED.md](docs/NOT_CERTIFIED.md) | what is not certified — read before trusting any run class |
| [docs/MANUAL_MOVIES.md](docs/MANUAL_MOVIES.md) | the movie renderer (both engines): layout, single-panel mode, criteria, worked examples |
| [videos/README.md](videos/README.md) | the example movies in `videos/`, with captions |
| [EXAMPLES_NEWTONIAN.md](EXAMPLES_NEWTONIAN.md), [docs/MANUAL_NEWTONIAN.md](docs/MANUAL_NEWTONIAN.md) | the Newtonian engine |
| [SPEC.md](SPEC.md), [REPORT.md](REPORT.md) | Newtonian formal specification and validation report |
| [docs/NEWTONIAN_MASS_LEDGER.md](docs/NEWTONIAN_MASS_LEDGER.md) | Newtonian engine: baryon, rest and gravitational mass bookkeeping |
| [docs/fix_strange_eos.md](docs/fix_strange_eos.md) | Newtonian engine: the cohesive (negative-pressure) branch of the self-bound quark EOS and its artificial stress |
| [tools/README.md](tools/README.md) | the post-run tools and the question each one answers |

## Repository layout

```
README.md  BUILDING.md  HANDOFF.md           start here, build instructions, hand-off note
LICENSE                                      GNU General Public License, version 3
EXAMPLES_NEWTONIAN.md  SPEC.md  REPORT.md    Newtonian engine: examples, specification, validation report
build.ps1  Makefile                          build the Newtonian engine
build_xcfc.ps1  build_xcfc_tests.ps1         build the XCFC engine and its test harnesses
requirements.txt                             Python packages for analysis and movies

src/            production sources (Newtonian: main.cpp; XCFC: xcfc*.cpp/hpp, driver xcfc_main.cpp)
src/tests/      focused test harnesses (build_xcfc_tests.ps1)
configs/        EOS/build inputs, cadence, and legacy control arms; effective hold physics is compiled
analysis/       movie renderer, readers, validators (Python)
tools/          post-run tools (run_report.py is the unified report, explain_run.py the narrative; see tools/README.md)
tests/          one Python unit test (test_validate_xcfc_qsqs.py)
docs/           manuals, status documents, and the XCFC method document (method_xcfc.tex / .pdf)
videos/         example movies, with captions in videos/README.md
runs/           empty placeholder; each run writes its own directory here: receipt, diag.csv, snapshots, movies
```

The repository contains no star files; you build them. The XCFC `star` command creates the folder of its output file (for example `stars\`), so the XCFC quick start needs no `mkdir`.

## References

The papers this code is built on, the published values it is tested against, and the external codes it names. Each entry says what the code takes from it. Every record below was checked against the publisher's or arXiv's own record. The method document ([docs/method_xcfc.pdf](docs/method_xcfc.pdf)) has its own bibliography for the relativistic engine.

### Relativistic engine: gravity

- J. Isenberg, *Waveless approximation theories of gravity*, Int. J. Mod. Phys. D 17, 265 (2008; written in 1978). [doi:10.1142/S0218271808011997](https://doi.org/10.1142/S0218271808011997). The conformal-flatness approximation of the spatial metric, which the whole engine assumes.
- J. R. Wilson, G. J. Mathews, P. Marronetti, *Relativistic numerical model for close neutron-star binaries*, Phys. Rev. D 54, 1317 (1996). [doi:10.1103/PhysRevD.54.1317](https://doi.org/10.1103/PhysRevD.54.1317). Conformal flatness applied to binary neutron stars.
- I. Cordero-Carrión, P. Cerdá-Durán, H. Dimmelmeier, J. L. Jaramillo, J. Novak, E. Gourgoulhon, *Improved constrained scheme for the Einstein equations: An approach to the uniqueness issue*, Phys. Rev. D 79, 024017 (2009). [doi:10.1103/PhysRevD.79.024017](https://doi.org/10.1103/PhysRevD.79.024017). The XCFC scheme: the sequence of elliptic equations that the metric solver solves at every metric update.

### Relativistic engine: hydrodynamics

- J. J. Monaghan, D. J. Price, *Variational principles for relativistic smoothed particle hydrodynamics*, MNRAS 328, 381 (2001). [doi:10.1046/j.1365-8711.2001.04742.x](https://doi.org/10.1046/j.1365-8711.2001.04742.x). The derivation of relativistic SPH from a Lagrangian, which the equations of motion follow.
- S. Rosswog, *Relativistic smooth particle hydrodynamics on a given background spacetime*, Class. Quantum Grav. 27, 114108 (2010). [doi:10.1088/0264-9381/27/11/114108](https://doi.org/10.1088/0264-9381/27/11/114108). The same equations written for a given spacetime metric.
- D. Liptai, D. J. Price, *General relativistic smoothed particle hydrodynamics*, MNRAS 485, 819 (2019). [doi:10.1093/mnras/stz111](https://doi.org/10.1093/mnras/stz111). General relativistic SPH in 3+1 variables, the form used here.
- V. Springel, L. Hernquist, *Cosmological smoothed particle hydrodynamics simulations: the entropy equation*, MNRAS 333, 649 (2002). [doi:10.1046/j.1365-8711.2002.05445.x](https://doi.org/10.1046/j.1365-8711.2002.05445.x); J. J. Monaghan, *SPH compressible turbulence*, MNRAS 335, 843 (2002). [doi:10.1046/j.1365-8711.2002.05678.x](https://doi.org/10.1046/j.1365-8711.2002.05678.x). The correction terms for a smoothing length that varies from particle to particle ("grad-h" terms).
- J. J. Monaghan, R. A. Gingold, *Shock simulation by the particle method SPH*, J. Comput. Phys. 52, 374 (1983). [doi:10.1016/0021-9991(83)90036-0](https://doi.org/10.1016/0021-9991%2883%2990036-0). The artificial viscosity of the Newtonian engine (`--alpha`, `--beta`).
- D. S. Balsara, *von Neumann stability analysis of smoothed particle hydrodynamics: suggestions for optimal algorithms*, J. Comput. Phys. 121, 357 (1995). [doi:10.1016/S0021-9991(95)90221-X](https://doi.org/10.1016/S0021-9991%2895%2990221-X). The factor that reduces artificial viscosity in shear flows.
- J. P. Morris, J. J. Monaghan, *A switch to reduce SPH viscosity*, J. Comput. Phys. 136, 41 (1997). [doi:10.1006/jcph.1997.5690](https://doi.org/10.1006/jcph.1997.5690). The viscosity coefficient that changes in time on each particle, in both engines.
- J. J. Monaghan, *SPH without a tensile instability*, J. Comput. Phys. 159, 290 (2000). [doi:10.1006/jcph.2000.6439](https://doi.org/10.1006/jcph.2000.6439). The artificial stress that works against particle clumping where the pressure is negative (the tensile stabiliser of quark stars), in both engines.
- D. J. Price, *Modelling discontinuities and Kelvin-Helmholtz instabilities in SPH*, J. Comput. Phys. 227, 10040 (2008). [doi:10.1016/j.jcp.2008.08.011](https://doi.org/10.1016/j.jcp.2008.08.011). The optional artificial thermal conductivity.
- J. J. Monaghan, *On the problem of penetration in particle methods*, J. Comput. Phys. 82, 1 (1989). [doi:10.1016/0021-9991(89)90032-6](https://doi.org/10.1016/0021-9991%2889%2990032-6). The optional velocity smoothing (XSPH).
- E. Bitzek, P. Koskinen, F. Gähler, M. Moseler, P. Gumbsch, *Structural relaxation made simple*, Phys. Rev. Lett. 97, 170201 (2006). [doi:10.1103/PhysRevLett.97.170201](https://doi.org/10.1103/PhysRevLett.97.170201). The FIRE minimiser used by the optional relaxation of binary initial data.

### Earlier conformally flat SPH merger simulations

This code belongs to the same class of method as the work below: SPH particles in a conformally flat metric. No equation or number in the code is taken from these papers, except where the entry says so.

- R. Oechslin, S. Rosswog, F.-K. Thielemann, *Conformally flat smoothed particle hydrodynamics: Application to neutron star mergers*, Phys. Rev. D 65, 103005 (2002). [doi:10.1103/PhysRevD.65.103005](https://doi.org/10.1103/PhysRevD.65.103005). Neutron-star mergers with this method. The mass quadrupole used here for the gravitational-wave signal is the slow-motion source of this paper.
- J. A. Faber, P. Grandclément, F. A. Rasio, *Mergers of irrotational neutron star binaries in conformally flat gravity*, Phys. Rev. D 69, 124036 (2004). [doi:10.1103/PhysRevD.69.124036](https://doi.org/10.1103/PhysRevD.69.124036).
- R. Oechslin, H.-T. Janka, A. Marek, *Relativistic neutron star merger simulations with non-zero temperature equations of state. I. Variation of binary parameters and equation of state*, Astron. Astrophys. 467, 395 (2007). [doi:10.1051/0004-6361:20066682](https://doi.org/10.1051/0004-6361:20066682).
- A. Bauswein, H.-T. Janka, R. Oechslin, G. Pagliara, I. Sagert, J. Schaffner-Bielich, M. M. Hohle, R. Neuhäuser, *Mass ejection by strange star mergers and observational implications*, Phys. Rev. Lett. 103, 011101 (2009). [doi:10.1103/PhysRevLett.103.011101](https://doi.org/10.1103/PhysRevLett.103.011101); A. Bauswein, R. Oechslin, H.-T. Janka, *Discriminating strange star mergers from neutron star mergers by gravitational-wave measurements*, Phys. Rev. D 81, 024012 (2010). [doi:10.1103/PhysRevD.81.024012](https://doi.org/10.1103/PhysRevD.81.024012). Mergers of strange stars with this method.
- S. Rosswog, *SPH methods in the modelling of compact objects*, Living Rev. Comput. Astrophys. 1, 1 (2015). [doi:10.1007/lrca-2015-1](https://doi.org/10.1007/lrca-2015-1). Review.

### Gravitational radiation

- P. C. Peters, *Gravitational radiation and the motion of two point masses*, Phys. Rev. 136, B1224 (1964). [doi:10.1103/PhysRev.136.B1224](https://doi.org/10.1103/PhysRev.136.B1224). The quadrupole formulas for the radiated energy and angular momentum.
- W. L. Burke, *Gravitational radiation damping of slowly moving systems calculated using matched asymptotic expansions*, J. Math. Phys. 12, 401 (1971). [doi:10.1063/1.1665603](https://doi.org/10.1063/1.1665603); K. S. Thorne, *Nonradial pulsation of general-relativistic stellar models. IV. The weak-field limit*, Astrophys. J. 158, 997 (1969). [doi:10.1086/150259](https://doi.org/10.1086/150259). The Burke-Thorne radiation-reaction potential, which the experimental `bt25` reaction applies.
- L. Blanchet, *Gravitational radiation reaction and balance equations to post-Newtonian order*, Phys. Rev. D 55, 714 (1997). [doi:10.1103/PhysRevD.55.714](https://doi.org/10.1103/PhysRevD.55.714). The relation between the work of the reaction force, the radiated flux and the near-zone terms, which the code keeps apart.
- L. Blanchet, T. Damour, G. Schäfer, *Post-Newtonian hydrodynamics and post-Newtonian gravitational wave generation for numerical relativity*, MNRAS 242, 289 (1990). [doi:10.1093/mnras/242.3.289](https://doi.org/10.1093/mnras/242.3.289). The reaction formula with fewer time derivatives. The code recognises its name (`bds25`) and refuses it: it is not implemented.

### Newtonian engine

- W. Kluźniak, W. H. Lee, *The swallowing of a quark star by a black hole*, MNRAS 335, L29 (2002). [doi:10.1046/j.1365-8711.2002.05819.x](https://doi.org/10.1046/j.1365-8711.2002.05819.x). The paper the Newtonian engine was written to reproduce: setup, equation of state, both black-hole potentials, and the six runs compared in [REPORT.md](REPORT.md).
- W. H. Lee, W. Kluźniak, J. Nix, *Binary coalescence of a strange star with a black hole: Newtonian results*, Acta Astron. 51, 331 (2001). [arXiv:astro-ph/0201114](https://arxiv.org/abs/astro-ph/0201114). The companion paper with a purely Newtonian black hole.
- W. H. Lee, W. Kluźniak, *Newtonian hydrodynamics of the coalescence of black holes with neutron stars - II. Tidally locked binaries with a soft equation of state*, MNRAS 308, 780 (1999). [doi:10.1046/j.1365-8711.1999.02734.x](https://doi.org/10.1046/j.1365-8711.1999.02734.x). The SPH formulation and the radiation-reaction scheme of the Newtonian engine.
- B. Paczyński, P. J. Wiita, *Thick accretion disks and supercritical luminosities*, Astron. Astrophys. 88, 23 (1980). The default black-hole potential (`--pot pw`).
- J. J. Monaghan, *Smoothed particle hydrodynamics*, Annu. Rev. Astron. Astrophys. 30, 543 (1992). [doi:10.1146/annurev.aa.30.090192.002551](https://doi.org/10.1146/annurev.aa.30.090192.002551). The SPH equations of the Newtonian engine.
- L. Hernquist, N. Katz, *TREESPH: a unification of SPH with the hierarchical tree method*, Astrophys. J. Suppl. 70, 419 (1989). [doi:10.1086/191344](https://doi.org/10.1086/191344). The softened gravitational force between particles. Gravity itself is a direct sum here, not a tree.
- A. Marek, H. Dimmelmeier, H.-T. Janka, E. Müller, R. Buras, *Exploring the relativistic regime with Newtonian hydrodynamics: an improved effective gravitational potential for supernova simulations*, Astron. Astrophys. 445, 273 (2006). [doi:10.1051/0004-6361:20052840](https://doi.org/10.1051/0004-6361:20052840). The optional relativistic correction to the monopole of the potential (`--tov-pot`, their "Case A").

### Stellar models and equations of state

- R. C. Tolman, *Static solutions of Einstein's field equations for spheres of fluid*, Phys. Rev. 55, 364 (1939). [doi:10.1103/PhysRev.55.364](https://doi.org/10.1103/PhysRev.55.364); J. R. Oppenheimer, G. M. Volkoff, *On massive neutron cores*, Phys. Rev. 55, 374 (1939). [doi:10.1103/PhysRev.55.374](https://doi.org/10.1103/PhysRev.55.374). The equations of a non-rotating star (TOV), from which every star is built.
- J. S. Read, B. D. Lackey, B. J. Owen, J. L. Friedman, *Constraints on a phenomenologically parametrized neutron-star equation of state*, Phys. Rev. D 79, 124032 (2009). [doi:10.1103/PhysRevD.79.124032](https://doi.org/10.1103/PhysRevD.79.124032). The piecewise-polytrope form, the crust, and the named parameter sets (`--pp-preset`).
- E. Farhi, R. L. Jaffe, *Strange matter*, Phys. Rev. D 30, 2379 (1984). [doi:10.1103/PhysRevD.30.2379](https://doi.org/10.1103/PhysRevD.30.2379). The bag-model description of quark matter.
- E. Witten, *Cosmic separation of phases*, Phys. Rev. D 30, 272 (1984). [doi:10.1103/PhysRevD.30.272](https://doi.org/10.1103/PhysRevD.30.272). The hypothesis that strange quark matter is the ground state. The code checks it (energy per baryon below 930 MeV at zero pressure) before it builds a quark star.
- C. Alcock, E. Farhi, A. Olinto, *Strange stars*, Astrophys. J. 310, 261 (1986). [doi:10.1086/164679](https://doi.org/10.1086/164679). Strange stars; with Farhi & Jaffe, the quark-gas thermodynamics behind the temperature estimate in `analysis/temperature.py`.
- M. Alford, M. Braby, M. Paris, S. Reddy, *Hybrid stars that masquerade as neutron stars*, Astrophys. J. 629, 969 (2005). [doi:10.1086/430902](https://doi.org/10.1086/430902). The quark-matter pressure with the QCD correction `a4` and the pairing gap.
- I. Bombaci, A. Drago, D. Logoteta, G. Pagliara, I. Vidaña, *Was GW190814 a black hole-strange quark star system?*, Phys. Rev. Lett. 126, 162702 (2021). [doi:10.1103/PhysRevLett.126.162702](https://doi.org/10.1103/PhysRevLett.126.162702). The parameter set of the Newtonian preset `ABPR`.
- R. De Pietri, A. Drago, A. Feo, G. Pagliara, M. Pasquali, S. Traversi, G. Wiktorowicz, *Merger of compact stars in the two-families scenario*, Astrophys. J. 881, 122 (2019). [doi:10.3847/1538-4357/ab2fd0](https://doi.org/10.3847/1538-4357/ab2fd0). The quark-matter parameters of `configs/eos_QS_B137p5_a4075.cfg` and the hadronic equation of state SFHo+HD.
- N. Bucciantini, A. Drago, G. Pagliara, S. Traversi, A. Bauswein, *Formation and evaporation of strangelets during the merger of two compact stars*, Phys. Rev. D 106, 103032 (2022). [doi:10.1103/PhysRevD.106.103032](https://doi.org/10.1103/PhysRevD.106.103032), [arXiv:1908.02501](https://arxiv.org/abs/1908.02501). The quark star + neutron star merger used as the comparison system. The `SFHoHD` preset is a fit to the SFHo+HD table distributed with the arXiv version of this paper.
- A. W. Steiner, M. Hempel, T. Fischer, *Core-collapse supernova equations of state based on neutron star observations*, Astrophys. J. 774, 17 (2013). [doi:10.1088/0004-637X/774/1/17](https://doi.org/10.1088/0004-637X/774/1/17); A. Drago, A. Lavagno, G. Pagliara, D. Pigato, *Early appearance of Δ isobars in neutron stars*, Phys. Rev. C 90, 065809 (2014). [doi:10.1103/PhysRevC.90.065809](https://doi.org/10.1103/PhysRevC.90.065809); G. F. Burgio, A. Drago, G. Pagliara, H.-J. Schulze, J.-B. Wei, *Are small radii of compact stars ruled out by GW170817/AT2017gfo?*, Astrophys. J. 860, 139 (2018). [doi:10.3847/1538-4357/aac6ee](https://doi.org/10.3847/1538-4357/aac6ee). Where the SFHo+HD equation of state comes from: SFHo, then hyperons and Δ resonances added.

### Published values used as tests

- J. A. Font, T. Goodale, S. Iyer, M. Miller, L. Rezzolla, E. Seidel, N. Stergioulas, W.-M. Suen, M. Tobias, *Three-dimensional numerical general relativistic hydrodynamics. II. Long-term dynamics of single relativistic stars*, Phys. Rev. D 65, 084024 (2002). [doi:10.1103/PhysRevD.65.084024](https://doi.org/10.1103/PhysRevD.65.084024). The radial oscillation frequencies of the standard test star.
- N. Stergioulas, T. A. Apostolatos, J. A. Font, *Non-linear pulsations in differentially rotating neutron stars: mass-shedding-induced damping and splitting of the fundamental mode*, MNRAS 352, 1089 (2004). [doi:10.1111/j.1365-2966.2004.07973.x](https://doi.org/10.1111/j.1365-2966.2004.07973.x); H. Dimmelmeier, N. Stergioulas, J. A. Font, *Non-linear axisymmetric pulsations of rotating relativistic stars in the conformal flatness approximation*, MNRAS 368, 1609 (2006). [doi:10.1111/j.1365-2966.2006.10274.x](https://doi.org/10.1111/j.1365-2966.2006.10274.x); P. Cerdá-Durán, G. Faye, H. Dimmelmeier, J. A. Font, J. M. Ibáñez, E. Müller, G. Schäfer, *CFC+: improved dynamics and gravitational waveforms from relativistic core collapse simulations*, Astron. Astrophys. 439, 1033 (2005). [doi:10.1051/0004-6361:20042602](https://doi.org/10.1051/0004-6361:20042602). Further frequencies of the same star, from other codes.
- D. Gondek, P. Haensel, J. L. Zdunik, *Radial pulsations and stability of protoneutron stars*, Astron. Astrophys. 325, 217 (1997). [arXiv:astro-ph/9705157](https://arxiv.org/abs/astro-ph/9705157); K. D. Kokkotas, J. Ruoff, *Radial oscillations of relativistic stars*, Astron. Astrophys. 366, 565 (2001). [doi:10.1051/0004-6361:20000216](https://doi.org/10.1051/0004-6361:20000216). The two forms of the radial-oscillation equations solved by `tools/radial_modes.py`.
- S. Chandrasekhar, *The dynamical instability of gaseous masses approaching the Schwarzschild limit in general relativity*, Astrophys. J. 140, 417 (1964). [doi:10.1086/147938](https://doi.org/10.1086/147938). The stability criterion: the fundamental frequency goes to zero at the maximum mass.
- T. Hinderer, *Tidal Love numbers of neutron stars*, Astrophys. J. 677, 1216 (2008), with erratum. [doi:10.1086/533487](https://doi.org/10.1086/533487); T. Damour, A. Nagar, *Relativistic tidal properties of neutron stars*, Phys. Rev. D 80, 084035 (2009). [doi:10.1103/PhysRevD.80.084035](https://doi.org/10.1103/PhysRevD.80.084035); S. Postnikov, M. Prakash, J. M. Lattimer, *Tidal Love numbers of neutron and self-bound quark stars*, Phys. Rev. D 82, 024016 (2010). [doi:10.1103/PhysRevD.82.024016](https://doi.org/10.1103/PhysRevD.82.024016). The tidal-deformability equations of `tools/tidal_love_tov.py`, including the surface term of quark stars.
- T. Hinderer, B. D. Lackey, R. N. Lang, J. S. Read, *Tidal deformability of neutron stars with realistic equations of state and their gravitational wave signatures in binary inspiral*, Phys. Rev. D 81, 123016 (2010). [doi:10.1103/PhysRevD.81.123016](https://doi.org/10.1103/PhysRevD.81.123016); B. P. Abbott et al. (LIGO Scientific Collaboration and Virgo Collaboration), *GW170817: Measurements of neutron star radii and equation of state*, Phys. Rev. Lett. 121, 161101 (2018). [doi:10.1103/PhysRevLett.121.161101](https://doi.org/10.1103/PhysRevLett.121.161101). The ranges against which the same tool compares its results.

### External codes

The code names the programs below. It does not link against any of them and does not call them.

- **XNS.** N. Bucciantini, L. Del Zanna, *General relativistic magnetohydrodynamics in axisymmetric dynamical spacetimes: the X-ECHO code*, Astron. Astrophys. 528, A101 (2011). [doi:10.1051/0004-6361/201015945](https://doi.org/10.1051/0004-6361/201015945); A. G. Pili, N. Bucciantini, L. Del Zanna, *Axisymmetric equilibrium models for magnetized neutron stars in General Relativity under the Conformally Flat Condition*, MNRAS 439, 3541 (2014). [doi:10.1093/mnras/stu215](https://doi.org/10.1093/mnras/stu215). `--bu-star` reads a rotating star written by XNS, and XNS is the reference solution of the rotating-star tests.
- **CoCoNuT.** H. Dimmelmeier, J. Novak, J. A. Font, J. M. Ibáñez, E. Müller, *Combining spectral and shock-capturing methods: A new numerical approach for 3D relativistic core collapse simulations*, Phys. Rev. D 71, 064023 (2005). [doi:10.1103/PhysRevD.71.064023](https://doi.org/10.1103/PhysRevD.71.064023). Named in the source for one practice: interpolating the metric in time between two metric solves.
- **Gmunu.** P. C.-K. Cheong, L.-M. Lin, T. G. F. Li, *Gmunu: toward multigrid based Einstein field equations solver for general-relativistic hydrodynamics simulations*, Class. Quantum Grav. 37, 145015 (2020). [doi:10.1088/1361-6382/ab8e9c](https://doi.org/10.1088/1361-6382/ab8e9c). Another code that solves XCFC with multigrid. Only its published oscillation frequencies are used, as test values.
- **SPHINCS_BSSN.** S. Rosswog, P. Diener, *SPHINCS_BSSN: a general relativistic smooth particle hydrodynamics code for dynamical spacetimes*, Class. Quantum Grav. 38, 115002 (2021). [doi:10.1088/1361-6382/abee65](https://doi.org/10.1088/1361-6382/abee65); S. Rosswog, P. Diener, *SPHINCS_BSSN: Numerical Relativity with Particles*, chapter of *New Frontiers in GRMHD Simulations* (Springer, 2025). [arXiv:2404.15952](https://arxiv.org/abs/2404.15952). Only its published oscillation frequencies are used, as test values.
- **LALSuite.** LIGO Scientific Collaboration, *LIGO Algorithm Library - LALSuite* (2018). [doi:10.7935/GT1W-FZ16](https://doi.org/10.7935/GT1W-FZ16). Used once, to confirm the unit convention of the crust table of Read et al.
- **Python packages.** C. R. Harris et al., *Array programming with NumPy*, Nature 585, 357 (2020). [doi:10.1038/s41586-020-2649-2](https://doi.org/10.1038/s41586-020-2649-2); P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods 17, 261 (2020). [doi:10.1038/s41592-019-0686-2](https://doi.org/10.1038/s41592-019-0686-2); J. D. Hunter, *Matplotlib: A 2D graphics environment*, Comput. Sci. Eng. 9, 90 (2007). [doi:10.1109/MCSE.2007.55](https://doi.org/10.1109/MCSE.2007.55). The analysis tools and the movie renderer use them. Movies are encoded with [FFmpeg](https://ffmpeg.org), and `analysis/to_vtk.py` writes files for [ParaView](https://www.paraview.org).

## Licence

Copyright (C) 2026 francesco-di-cle (Francesco Di Clemente).

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details. The full text is in [LICENSE](LICENSE).
