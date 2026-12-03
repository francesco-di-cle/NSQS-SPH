# HANDOFF — starting work on this code

This note has one purpose: a new contributor, or a new AI agent session with
none of the earlier conversation, can start working correctly from what is
on disk. The project is built by directing AI coding agents (see "How this
code was built" in [README.md](README.md)), and a hand-off note is part of
how that works.
Source comments cite Secs. 0B, 3, 5.4 and 6 by number, so do not renumber
them; the last table lists the citations.

## 0. Start here

1. Read Sec. 2 (the rules) and Sec. 3 (how evidence is handled). They bind all
   work on this code, by a person or by an agent.
2. Read [docs/STATUS_MATRIX.md](docs/STATUS_MATRIX.md) and
   [docs/NOT_CERTIFIED.md](docs/NOT_CERTIFIED.md) before quoting any result.
3. Build with [BUILDING.md](BUILDING.md), then follow
   [docs/EXAMPLES_XCFC.md](docs/EXAMPLES_XCFC.md) or
   [EXAMPLES_NEWTONIAN.md](EXAMPLES_NEWTONIAN.md).

The build scripts write two production executables, `sph_newtonian.exe` (Newtonian) and
`xcfc_evolve_eqrescale.exe` (XCFC), plus the test harnesses.

## 0B. Gravitational-wave extraction and radiation reaction (XCFC)

- **Extraction** (`--gw-extract cfc-quad`) is passive and on by default for a
  positive-duration binary run. It writes `gw.csv` and does not touch the
  trajectory. `--gw-extract off` disables it.
- **Reaction** (`--gw-reaction bt25`) is experimental, not certified, and off
  by default. So are its switches `--gw-reaction-fade` and
  `--gw-reaction-requal-on-removal`; without the second, the default escaper
  removal yields to `bt25`.
- **`bds25`** is a reserved selector: recognized, refused, not implemented.
- **`--diag-brake-jdot`** (with `--diag-brake-start`) is a diagnostic sink
  that removes angular momentum at a prescribed rate for parameter studies. It
  is never radiated GW and it refuses to run with either GW selector.

Semantics and limits are in
[docs/GW_RADIATION_CERTIFICATION.md](docs/GW_RADIATION_CERTIFICATION.md).

## 1. What this project is

A C++17/OpenMP smoothed-particle-hydrodynamics code for compact-star mergers
(neutron stars, quark stars, mixed pairs). It has two independent engines
that share no source code:

- **Newtonian engine**: `src/main.cpp`, built as `sph_newtonian.exe`. Specification:
  [SPEC.md](SPEC.md); validation report: [REPORT.md](REPORT.md). Its mass
  bookkeeping and the limits of it are in
  [docs/NEWTONIAN_MASS_LEDGER.md](docs/NEWTONIAN_MASS_LEDGER.md).
- **Relativistic XCFC engine**: `src/xcfc*.cpp` and `src/xcfc*.hpp`, built as
  `xcfc_evolve_eqrescale.exe`; the driver is `src/xcfc_main.cpp`. Gravity is
  conformally flat general relativity in the XCFC formulation
  (Cordero-Carrión et al. 2009), coupled to its own SPH evolver.

```
README.md  BUILDING.md  EXAMPLES_NEWTONIAN.md   overview, build, Newtonian commands
SPEC.md  REPORT.md       Newtonian specification and validation report
LICENSE                  GNU General Public License, version 3 or later
src/main.cpp             Newtonian engine
src/xcfc*.cpp|hpp        XCFC engine
src/tests/               focused C++ test harnesses
configs/                 EOS and star-build configs; merger.cfg is auto-loaded by XCFC merge
analysis/                snapshot readers, validators, movie renderer
tools/                   post-run tools (tools/README.md) and run_unit_checks.py
tests/                   one Python unit test
docs/                    manuals, status documents, the XCFC method paper
videos/                  movies produced with the code
runs/                    empty placeholder; run output goes here
build.ps1  build_xcfc.ps1  build_xcfc_tests.ps1  Makefile  requirements.txt
```

## 2. The rules

1. **Never `-ffast-math`.** It lets the compiler delete the NaN/Inf guards
   that primitive recovery depends on, and it breaks the conservation sums
   used as instruments. The flag set is
   `-O3 -march=native -fopenmp -std=c++17`, plus `-static` on Windows.
2. **A run that evolves a physical model is a simulation, even if it takes
   seconds.** In an agent session, every simulation needs the maintainer's
   explicit go-ahead for the exact command, with its expected cost. Approval
   of one run does not cover another. The production `--selftest` counts (it
   builds physical initial data and calls `evolve()`), and so do the harnesses
   that `tools/run_unit_checks.py` prints as skipped.
3. **New behaviour goes behind a flag, default OFF, and the flag-off path
   stays bit-identical.** Gate on the flag, never on a value being numerically
   zero. A feature becomes a default only after it passes a recorded test, and
   it then keeps an off switch.
4. **Every run writes receipts, and a claim needs a receipt.**
5. **Documentation lags the code. Trust the source.** Check flags and defaults
   against the parser: the `a == "--flag"` comparisons in `src/xcfc_main.cpp`,
   and the `argval`/`arghas` calls in the matching `mode_*` function of
   `src/main.cpp`.
6. **Do not commit run outputs, star artifacts or executables.**
7. **In an agent session, do not commit or push.** Prepare the change and give
   the maintainer the exact commands.
8. **Conservation errors are measured and reported as an error budget.** Do
   not add a correction that hides them.
9. **Everything committed is in English.**
10. **Do not copy third-party code into the tree.** Build external codes
    outside the repository and import only their outputs.

## 3. How evidence is handled

- **An instrument that cannot fail is not an instrument.** When you add a
  check, state what makes it FAIL, and give a selftest a control that must be
  detected.
- **Write down what a check should show before you run it.**
- **Use a control that discriminates** between the signal and its absence.
- **Quote the window and the bin width beside any number that depends on
  them.** After any fix, measure what else moved.
- **Refuse rather than guess.** A tool prints its numbers or an explicit
  `SKIPPED` / `NOT_EVALUABLE` with the reason. Silence is a bug.
- **Report gaps as loudly as results.** "I could not verify X" is a result.
- **Derive physics twice, by different routes, and compare blind.**
- **Sums that close to rounding by construction are bug detectors.** A
  departure means something wrote outside the bookkeeping.

## 4. Build and unit checks

[BUILDING.md](BUILDING.md) covers Windows, Linux and macOS, and the Python
packages. On Windows, with `g++` on PATH:

```powershell
.\build.ps1              # Newtonian  -> sph_newtonian.exe
.\build_xcfc.ps1         # XCFC       -> xcfc_evolve_eqrescale.exe
.\build_xcfc_tests.ps1 -OutDir build\group-a -RunGroupA
```

The third line compiles the "Group A" harnesses into `build\group-a` and runs
`python tools/run_unit_checks.py --bin-dir build\group-a --threads 2`. Group A
is an explicit allow-list of non-physical checks: 16 C++ harnesses, 9 Python
checks and a Markdown link check. It never runs the production executable, a
physical star or initial-data solve, or anything that calls `evolve()`. The
runner looks for `<name>.exe` in `--bin-dir`, and its link check calls
`git ls-files`, so run it from a git checkout.

## 5. Conventions a newcomer trips over

### 5.1 Units

Code units are G = c = M_sun = 1. One length unit is 1.4766250 km and one time
unit is 4.9254909e-6 s (`SPEC.md` Sec. 1).

### 5.2 Executables and modes

- `sph_newtonian.exe` modes: `star`, `binary` (two fluid stars), `merge` (black hole +
  star), `testorbit`, `burnprobe`.
- `xcfc_evolve_eqrescale.exe` subcommands: `star OUT.xstar ...` builds a star
  artifact and `merge A.xstar B.xstar ...` runs a binary. Every other route is
  selected by flags. So `merge` means different things in the two executables.
- `--n` is the target particle count in `sph_newtonian.exe star`. In the XCFC engine
  `--n` is the metric-grid cells per side and `--N` is the particle count.

### 5.3 Output and particle counts

- XCFC `merge` creates and writes `runs/<tag>/`: the receipt `<tag>.json`,
  `diag.csv`, `gw.csv` when extraction is on, and snapshots. Without `--tag`
  the tag is `MERGE_<A>__<B>`, from the star file names.
- XCFC `star` writes the artifact and a `.json` receipt beside it, and creates
  the directory. Other XCFC routes default to the output directory
  `tests/b2evo`, which does not exist here: create a directory and pass it
  with `--outdir`.
- `sph_newtonian.exe star --out FILE` does not create the parent directory.
  `sph_newtonian.exe binary` and `sph_newtonian.exe merge` require `--outdir` and create it.
- The requested particle count is a lattice target and the realized count
  differs. Read `N_realized` (beside `N_target`) in the XCFC star receipt, or
  `N` in the Newtonian star `.json`. The command
  `xcfc_evolve_eqrescale.exe --count-lattice --N 1200` prints both counts
  without solving anything or writing a file.
- Results are deterministic at a fixed thread count, so compare runs only at
  the same `--threads`. Read a finished XCFC run with
  `python tools/explain_run.py runs/<TAG>`.

### 5.4 Two-star diagnostics and guards (XCFC binary route)

Single-star diagnostics binned on distance from the box origin, such as
`rho_core`, read vacuum for a binary centred on its centre of mass, so the
single-star core guard never arms there. The binary route has its own guards
in `src/xcfc_evolve.cpp`:

- `mass_left_grid` is armed unconditionally (`m_out_box > 3e-3`).
- A per-star core guard compares `bin_rho_core_A/B` with each star's own t = 0
  value: a ±20% band, or a wide catastrophe band (x10, x0.01) under the merger
  guards (`--bin-merger`, default on for a positive-duration binary run). A
  non-positive t = 0 reading stops the run (`binary_core_guard_unarmed`).
- With `--bin-core-guard-merged-maxrho` (default on with the merger guards),
  the per-star maximum density replaces the centroid-core average once the
  stars have merged.
- The collapse detector stops the run with `collapse_imminent` when the
  minimum lapse falls below `--bin-collapse-alpha`. This is an instrument
  endpoint: the code has no apparent-horizon finder and no excision.

## 6. Where truth lives

Numbers in prose must trace to a machine-readable record.

| where | what it holds |
|---|---|
| `src/` | the authority on every flag, default and file name |
| `src/xcfc_evolve.hpp` Secs. 1-2 | the XCFC formulation, and an explicit list of what is deliberately missing |
| [docs/STATUS_MATRIX.md](docs/STATUS_MATRIX.md) | raw and effective defaults, and four separate states: implemented, test-covered, tested in a full run, certified |
| [docs/NOT_CERTIFIED.md](docs/NOT_CERTIFIED.md) | what is implemented but not yet tested in a full run, tested in a full run but not certified, or structurally uncertifiable |
| the receipt in each run directory | the exact command, config hash, resolved defaults (`hold_default_<name>`) and ledgers of that run |
| [docs/CONFIG_MANUAL.md](docs/CONFIG_MANUAL.md), [docs/MANUAL_MERGER.md](docs/MANUAL_MERGER.md), [docs/MANUAL_NEWTONIAN.md](docs/MANUAL_NEWTONIAN.md) | option semantics; check them against the parser |

`runs/` starts empty. Each run you make writes its own directory and receipt
there.

## Section references found in source comments

Each line says what the cited section covers and where it is in this file.

| cited as | cited from | what that section covers | here |
|---|---|---|---|
| Sec. 0B, ladder item 0 | `src/xcfc_evolve.cpp`, `src/xcfc_evolve.hpp`, `src/xcfc_main.cpp` | an amplified diagnostic torque study: remove angular momentum at a prescribed rate as a parameter study, never reported as radiated GW; the instrument is `--diag-brake-jdot` | Sec. 0B |
| Sec. 3 | `tools/run_report.py`, `tools/tidal_love.py`, `tools/remnant_omega_profile.py` | the evidence rules: checks that can fail, expectations written first, windows quoted beside numbers | Sec. 3 |
| Sec. 5.4 | `src/xcfc_evolve.cpp` | single-star diagnostics and guards that do not survive a two-star configuration | Sec. 5.4 |
| Sec. 6 | `tools/remnant_profile.py` | where authoritative records live; numbers in prose must trace to a machine-readable record | Sec. 6 |
