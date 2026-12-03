# XCFC two-stage stars and binary mergers

This is the reusable-star workflow for the relativistic XCFC driver:

1. build each isolated star once with `--build-star`;
2. validate it with `--inspect-star`;
3. construct and evolve a binary with `--binary-from-stars STAR_A STAR_B`.

The artifacts may have different central densities, gravitational and baryon
masses, radii, particle counts, and EOSs. Version 1 requires one shared cold
EOS; current version-5 artifacts carry complete generic-StrangeBag provenance,
build-thread metadata, the piecewise-polytrope thermal index, and an optional
checksummed isolated-surface payload.
That payload is deliberately refused for multiple-body/contact use. A mixed
pair uses immutable particle species tags
and per-particle EOS/recovery dispatch. Both phases must use the same baryon
reference mass; incompatible artifacts fail closed.

This saves repeated isolated-star construction and relaxation. It does not
remove the common-grid binary constraint solve, and it is not a restart format
for an evolved merger.

For gravitational-radiation extraction and reaction, add the independent
selectors described in
[`GW_RADIATION_CERTIFICATION.md`](GW_RADIATION_CERTIFICATION.md). That guide is
authoritative for `gw.csv`, offline flux analysis, early-stop limits, and the
energy/angular-momentum acceptance gates.

Most examples below call the executable `xcfc_evolve_g1.exe`, the name produced
by the manual `g++` command in [Build the executable](#build-the-executable).
`build_xcfc.ps1` compiles the same thirteen source files with the same flags
into `xcfc_evolve_eqrescale.exe`. The two are the same program; use whichever
name you built.

## The front door

```bash
# build a star: EOS + build numerics live in an eos config
./xcfc_evolve_eqrescale.exe star stars/qs12.xstar \
  --config configs/eos_ABPR_B135.cfg --rhoc 7.0086539229175719e-4 --N 1200 --n 48

# build the second star the same way, with its own --rhoc and --N
./xcfc_evolve_eqrescale.exe star stars/qs14.xstar \
  --config configs/eos_ABPR_B135.cfg --rhoc 7.407314414e-4 --N 1418 --n 48

# merge two stars: the hold physics defaults are compiled in,
# configs/merger.cfg adds the output cadence, separation/box derive from the
# loaded stars, the run lands in runs/MERGE_<A>__<B>/ (tmax 180, vfac 0.6
# unless overridden)
./xcfc_evolve_eqrescale.exe merge stars/qs12.xstar stars/qs14.xstar --threads 6
```

`star` aliases `--build-star`; `merge` expands to `--binary-from-stars`,
auto-loads `configs/merger.cfg` (refuses to run without it unless `--config`
names another file), and derives every per-run default it can from the
inputs: `--sep` = 1.3x the sum of the coordinate radii, `--Lbox` from the
barycentric stellar edge at 0.55 L, tag from the star file names. Every
derived value yields to an explicit flag and is receipted
(`binary_sep_derived`, `binary_Lbox_derived`, `config_*` keys, and the raw
short command in `receipt_argv`). Everything below remains the explicit
long form the subcommands expand to.

## Build the executable

Linux, MSYS2, or Git Bash:

```bash
g++ -O3 -march=native -fopenmp -static -std=c++17 -Wall -Wextra \
  -o xcfc_evolve_g1.exe \
  src/xcfc_main.cpp src/xcfc_evolve.cpp src/xcfc_binary_id.cpp \
  src/xcfc_binary_relax.cpp src/xcfc_combustion.cpp src/xcfc_vector.cpp \
  src/xcfc_id.cpp src/xcfc_surface.cpp src/xcfc_prim.cpp src/xcfc_tov.cpp \
  src/xcfc.cpp src/xcfc_rr_bt_bridge.cpp src/xcfc_rr_bt.cpp
```

PowerShell:

```powershell
g++ -O3 -march=native -fopenmp -static -std=c++17 -Wall -Wextra `
  -o xcfc_evolve_g1.exe `
  src/xcfc_main.cpp src/xcfc_evolve.cpp src/xcfc_binary_id.cpp `
  src/xcfc_binary_relax.cpp src/xcfc_combustion.cpp src/xcfc_vector.cpp `
  src/xcfc_id.cpp src/xcfc_surface.cpp src/xcfc_prim.cpp src/xcfc_tov.cpp `
  src/xcfc.cpp src/xcfc_rr_bt_bridge.cpp src/xcfc_rr_bt.cpp
```

For the automatic non-physical checks, use the isolated Group A path (never a
production run or `evolve()` harness):

```powershell
.\build_xcfc_tests.ps1 -OutDir build\group-a -RunGroupA
```

Use the same source revision to build and import artifacts. The format version
guards compatibility, but it does not replace run provenance: retain the
source revision, executable hash, compiler, and full build command.

## Quick start: equal stars

One build command, one explicit inspection, then one binary command:

```bash
mkdir -p stars runs/equal_id

./xcfc_evolve_g1.exe \
  --build-star stars/poly_rhoc8e-4.xstar \
  --eos poly --rhoc 0.0008 \
  --N 8000 --n 96 --nngb 50 --hmax 0.5 \
  --relax 1000 --threads 3

./xcfc_evolve_g1.exe \
  --inspect-star stars/poly_rhoc8e-4.xstar

./xcfc_evolve_g1.exe \
  --binary-from-stars stars/poly_rhoc8e-4.xstar stars/poly_rhoc8e-4.xstar \
  --vector-sector --eos-cold --metric-inner 1 \
  --n 96 --Lbox 60 --sep 24 --bin-vfac 0.8 \
  --tmax 0 \
  --field-dump runs/equal_id/fields.bin \
  --tag EQUAL_ID --outdir runs/equal_id --threads 3
```

## Quick start: unequal stars

Two build commands, two explicit inspections, then one binary command:

```bash
mkdir -p stars runs/unequal_id

./xcfc_evolve_g1.exe \
  --build-star stars/poly_A.xstar \
  --eos poly --rhoc 0.0008 \
  --N 6000 --n 96 --nngb 50 --hmax 0.5 \
  --relax 1000 --threads 3

./xcfc_evolve_g1.exe \
  --build-star stars/poly_B.xstar \
  --eos poly --rhoc 0.0010 \
  --N 7200 --n 96 --nngb 50 --hmax 0.5 \
  --relax 1000 --threads 3

./xcfc_evolve_g1.exe --inspect-star stars/poly_A.xstar
./xcfc_evolve_g1.exe --inspect-star stars/poly_B.xstar

./xcfc_evolve_g1.exe \
  --binary-from-stars stars/poly_A.xstar stars/poly_B.xstar \
  --vector-sector --eos-cold --metric-inner 1 \
  --n 112 --Lbox 72 --sep 28 --bin-vfac 0.8 \
  --tmax 0 \
  --field-dump runs/unequal_id/fields.bin \
  --tag UNEQUAL_ID --outdir runs/unequal_id --threads 3
```

Put `--binary-from-stars` before binary-stage overrides. The selector installs
binary defaults when parsed; later flags intentionally override those defaults.

## Stage 1: `--build-star`

```text
xcfc_evolve_g1.exe --build-star FILE
  --rhoc CENTRAL_DENSITY
  [--eos poly|pp|strange] [--pp-preset NAME]
  [--sq-b14 MEV --sq-a4 VALUE --sq-ms MEV --sq-gap MEV]
  [--sq-a2 MEV2] [--sq-mb MEV] [--sq-gamma-th VALUE]
  [--N TARGET_PARTICLES] [--n ISOLATED_GRID_CELLS]
  [--nngb TARGET_NEIGHBOURS] [--hmax FRACTION_OF_RBAR]
  [--relax STEPS] [--threads THREADS]
```

`--rhoc` is mandatory. Important defaults:

| setting | default |
|---|---:|
| EOS | `poly`, K=100, Gamma=2 |
| target particles | 30000 |
| isolated grid | 128 cubed |
| grid half-width | 2 Rbar; the current builder pins this value |
| neighbours | 50 |
| hmax/Rbar | 0.5 |
| relaxation steps | 1000 |

Write important settings explicitly in a science run.

The current `--build-star` path always constructs the isolated grid with
`Lfac=2`. `XCFSTAR1` itself records `grid_Lfac` and accepts any finite value
greater than 1, so the format is not restricted to 2; the builder has no
command-line override.

Fast software smoke only:

```bash
mkdir -p stars

./xcfc_evolve_g1.exe \
  --build-star stars/debug_A.xstar \
  --eos poly --rhoc 0.0008 \
  --N 400 --n 24 --relax 0 --threads 2
```

`--relax 0` tests software plumbing; it is not a production equilibrium.

Moderate polytropic star:

```bash
mkdir -p stars

./xcfc_evolve_g1.exe \
  --build-star stars/poly_rhoc8e-4_N2400_n64.xstar \
  --eos poly --rhoc 0.0008 \
  --N 2400 --n 64 --nngb 50 --hmax 0.5 \
  --relax 1000 --threads 3
```

SLy piecewise-polytrope star:

```bash
mkdir -p stars

./xcfc_evolve_g1.exe \
  --build-star stars/SLy_rhoc8e-4_N8000_n96.xstar \
  --eos pp --pp-preset SLy --rhoc 0.0008 \
  --N 8000 --n 96 --nngb 50 --hmax 0.5 \
  --relax 1000 --threads 3
```

Generic self-bound strange star (the `ms/gap` form derives
`a2_eff=ms^2-4 gap^2`; use `--sq-a2` instead when supplying the effective
coefficient directly):

```bash
mkdir -p stars

./xcfc_evolve_g1.exe \
  --build-star stars/QS_B135_a4p7_ms100_gap80.xstar \
  --eos strange --sq-b14 135 --sq-a4 0.7 --sq-ms 100 --sq-gap 80 \
  --sq-mb 939.56542052 --sq-gamma-th 1.75 --rhoc 0.0010 \
  --N 8000 --n 96 --nngb 50 --hmax 0.5 \
  --relax 1000 --threads 3
```

The builder requires an absolutely stable zero-pressure branch and records
the finite surface density, surface energy per baryon, all EOS inputs, and the
realized baryon mass in the artifact and its receipt.

For comparable particle mass in an unequal pair, a useful starting rule is
`N_B/N_A approximately M0_B/M0_A`. Different particle masses are supported;
this is resolution guidance, not a physics constraint.

Building `stars/A.xstar` publishes this three-file bundle:

```text
stars/A.xstar
stars/A.xstar.json
stars/A.xstar.profile.csv
```

All three files are written under staging names. The JSON and profile are
renamed first and the self-contained `.xstar` payload is renamed last, so the
presence of the final payload is the bundle's publication marker. This is not
a crash-atomic three-file transaction: a process or machine crash can leave
orphan sidecars or staging files. A normal reported failure attempts to clean
them up. Existing final output is refused; use immutable, versioned artifact
names and check the complete bundle before archiving it.

The payload has magic `XCFSTAR1`, a format version and endian marker, EOS/TOV
metadata, construction settings, centered `x,y,z,m,h` arrays, and an
FNV-1a-64 corruption checksum. Version 1 stores host-native-endian IEEE-754
binary64 values; it fails closed on a foreign endian marker and does not byte
swap. It is distinct from legacy `XCFCID01`, Newtonian `SPHQ`, particle
snapshots, and XCFC field dumps. FNV-1a is a corruption check, not a
cryptographic provenance hash.

## Inspect an artifact

```bash
./xcfc_evolve_g1.exe --inspect-star stars/poly_A.xstar
./xcfc_evolve_g1.exe --inspect-star stars/poly_B.xstar
```

Inspection validates the `.xstar` payload only: magic, version, endian, exact
length, checksum, finite coordinates, finite and strictly positive particle
`m` and `h`, mass sum, centered particle COM, EOS identity, and a fresh TOV
reconstruction of M, M0, and Rbar. It does not read, checksum, or cross-check
the `.json` and `.profile.csv` sidecars, and it does not prove that the chosen
N, grid, or relaxation duration is scientifically sufficient. Check the
sidecars' presence separately when accepting a bundle.

PowerShell batch inspection:

```powershell
Get-ChildItem stars\*.xstar | ForEach-Object {
  .\xcfc_evolve_g1.exe --inspect-star $_.FullName
  if ($LASTEXITCODE -ne 0) { throw "invalid artifact: $($_.FullName)" }
}
```

Bash batch inspection:

```bash
for f in stars/*.xstar; do
  ./xcfc_evolve_g1.exe --inspect-star "$f" || exit 1
done
```

## Stage 2: `--binary-from-stars`

```text
xcfc_evolve_g1.exe --binary-from-stars STAR_A STAR_B
  --vector-sector --eos-cold --metric-inner 1
  --tmax TIME --field-dump FILE
  [binary-grid, orbit, integrator, physics, and output options]
```

On a run with `--tmax` greater than zero the driver resolves a set of compiled
physics defaults after parsing: the equilibrium rescale (artifact route only),
artificial viscosity with the Balsara limiter and time-dependent alpha, C1
metric sampling, the merger guards, escaper removal, passive `cfc-quad`
extraction, and Courant 0.0625. An explicit flag always wins, each default has
an off switch (for example `--no-bin-av`, `--no-remove-escapers`,
`--no-bin-eq-rescale`, `--gw-extract off`), and some defaults yield to
selectors they cannot run with. A `--tmax 0` initial-data check gets none of
them. [`STATUS_MATRIX.md`](STATUS_MATRIX.md) lists every default, its switch,
and what it yields to. The commands below spell several of these flags out
explicitly.

### Project-wide defaults: `--config FILE`

A config file holds flags shared by many runs, so they do not have to be
repeated on every command line:

```text
xcfc_evolve_g1.exe --binary-from-stars STAR_A STAR_B \
  --config configs/merger.cfg \
  --n 64 --Lbox 40 --sep 18.5 --bin-vfac 0.6 --tmax 180 \
  --snap-dir DIR --field-dump DIR/fields.bin --tag TAG --outdir DIR --threads 6
```

The file holds whitespace-separated tokens (`#` comments) and is spliced into
the command line at the position of `--config`, so the ordering rules
(`--binary-from-stars` first; later flags override) apply to config tokens
exactly as if typed.  Fail-closed refusals: nested configs, dispatch
selectors, and per-run identity (`--tag`, `--outdir`, `--field-dump`,
`--snap-dir`, `--idcache`) are rejected inside a config — it carries
settings shared by many runs, never the identity of one run.  The receipt records
the raw argv, the config path, its FNV-1a-64 content hash, and the expanded
tokens (`config_*` keys), so a run stays reconstructable.

Shipped configs: `configs/merger.cfg` (output cadence only; the merger
physics is the compiled default described above),
`configs/merger_legacy_av.cfg` (constant AV control arm),
`configs/merger_legacy_import.cfg` (archived pre-fix behavior, controls
only), and `configs/id_check.cfg` for `--tmax 0` checks (hold-stage flags
are refused at the init fixed point, so ID checks use their own config).
`tools/run_qsqs_binary.ps1` is a thin wrapper that adds exe SHA-256
provenance beside the receipt.

The artifacts own `--eos`, `--pp-preset`, `--rhoc`, `--N`, `--nngb`,
`--hmax`, and `--relax`; repeating them at the binary stage is refused. The
binary-stage `--n` and `--Lbox` define a new common grid.

The code loads both artifacts, reconstructs the two static states, places them
barycentrically, and re-solves the combined constraints. For separation D:

```text
x_A = -D M_B/(M_A+M_B)
x_B = +D M_A/(M_A+M_B)
v_rel = bin_vfac sqrt((M_A+M_B)/D)
v_A = M_B/(M_A+M_B) v_rel
v_B = M_A/(M_A+M_B) v_rel.
```

Artifact A stays in `[0,NA)` and B in `[NA,NA+NB)`. Separate radii are used
for core sampling and contact. Each artifact also retains its own absolute
`hmax = (hmax/Rbar) Rbar` ceiling throughout the common-grid evolution; unequal
radii do not silently give the smaller star the larger star's cap.

### Initial-data-only check

```bash
mkdir -p runs/id_check

./xcfc_evolve_g1.exe \
  --binary-from-stars stars/poly_A.xstar stars/poly_B.xstar \
  --vector-sector --eos-cold --metric-inner 1 \
  --n 96 --Lbox 72 --sep 28 --bin-vfac 0.8 \
  --tmax 0 \
  --field-dump runs/id_check/fields.bin \
  --tag ID_CHECK --outdir runs/id_check --threads 3
```

Do this before a long run. Inspect `star_A_*`, `star_B_*`,
`N_realized_A/B`, `binary_x_A/B_t0`, `binary_sep_t0`, and the fixed-point
residuals in the receipt. Also inspect `binary_init_P_total_norm`: the
point-mass launch is gravitational-mass barycentric, but the realized
relativistic extended-star canonical momenta need not cancel exactly. The code
reports that residual rather than applying an arbitrary momentum correction.

### Quasi-equilibrium conformal rescale: `--bin-eq-rescale`

On by default for a `--binary-from-stars` run with `--tmax` greater than zero;
`--no-bin-eq-rescale` is the control arm. A `--tmax 0` initial-data check does
not apply it unless the flag is given (`configs/id_check.cfg` gives it), and
the legacy inline route refuses it.

The plain import freezes particle coordinates and masses while the common
metric raises `psi`, so every recovered `rho = D*/(psi^6 W)` drops (~16% at
`sep 18.5` for the ABPR quark-star pair measured below). For a self-bound EOS
most of the baryon mass then sits below the zero-pressure surface density on
the tensile branch — the pre-contact breathing mode. With the rescale on,
each star is contracted about its own baryon centroid, iterating
`g = exp(+e/3)` on the mass-weighted mean `e` of `ln(rho/rho_iso)` until
`|e| <= 1e-4` (max 12 iterations, 3 reclose passes per iteration, fail-closed),
where `rho_iso` is the SAME particle's recovered density in the isolated
artifact reclosure. The star's own artifact is the target; no tunable exists.
The final strict 8-pass union closure gates are unchanged.

Measured on an ABPR quark-star pair with gravitational masses 1.2 and 1.4
solar masses (`n 64`, `Lbox 40`, `sep 18.5`): converged in 6 iterations,
contractions 6.9%/5.9%, per-star mean density
defect `-17.8%/-14.7% -> -3e-5/-5e-5`, tensile (P < 0) baryon-mass fraction
`73.9%/52.4% -> 9.6%/5.6%`. What remains is the companion-psi dipole across
each star, `O(3 M_comp R/D^2)` (receipted per star, ~8%/8% peak; final RMS
`ln(rho/rho_iso)` 2.9%/2.6%), the isolated-vs-common grid discretization
difference, and the boost `1/W` (0.7%/0.5%); all are emitted, not repaired.
Receipt keys: `binary_eq_rescale_*` (scales, per-iteration means, tensile
fractions before/after, residual statement). The flag also arms a fail-soft
measured circular-speed receipt (`binary_f_circ_measured`,
`binary_a_rel_over_newtonian`) from static forces on the closed state; its
semantics key states the internal-force-cancellation assumption, and it
should be cross-checked against a trajectory fit before retuning any launch.

### Orientation control

```bash
mkdir -p runs/id_rot45

./xcfc_evolve_g1.exe \
  --binary-from-stars stars/poly_A.xstar stars/poly_B.xstar \
  --vector-sector --eos-cold --metric-inner 1 \
  --n 96 --Lbox 72 --sep 28 --bin-vfac 0.8 \
  --bin-rot-deg 45 --tmax 0 \
  --field-dump runs/id_rot45/fields.bin \
  --tag ID_ROT45 --outdir runs/id_rot45 --threads 3
```

Positions and drift targets rotate together. This measures Cartesian-grid
orientation error without changing the continuum binary.

### A/B label-swap control

```bash
mkdir -p runs/id_swap180

./xcfc_evolve_g1.exe \
  --binary-from-stars stars/poly_B.xstar stars/poly_A.xstar \
  --vector-sector --eos-cold --metric-inner 1 \
  --n 96 --Lbox 72 --sep 28 --bin-vfac 0.8 \
  --bin-rot-deg 180 --tmax 0 \
  --field-dump runs/id_swap180/fields.bin \
  --tag ID_SWAP180 --outdir runs/id_swap180 --threads 3
```

## Short pre-contact dynamics

The ordinary AV-capable profile is the practical evolution route. It leaves
the experimental J projection off, so raw angular momentum remains visible.

```bash
mkdir -p runs/precontact_t6

./xcfc_evolve_g1.exe \
  --binary-from-stars stars/poly_A.xstar stars/poly_B.xstar \
  --vector-sector --eos-cold --metric-inner 1 \
  --n 96 --Lbox 72 --sep 28 --bin-vfac 0.8 \
  --bin-c1-all --bin-c1-consistent \
  --kdk-profile conservative \
  --courant 0.125 --tmax 6 \
  --field-dump runs/precontact_t6/fields.bin \
  --tag PRECONTACT_T6 --outdir runs/precontact_t6 --threads 3
```

Do not add `--no-endpoint-adm-replay` when energy diagnostics matter. That
flag only removes the expensive accepted-endpoint ADM diagnostic; it does not
improve the trajectory.

### Fixed-material constrained-midpoint oracle

For smooth AV-free, RR-free pre-contact controls:

```bash
mkdir -p runs/cm_t6

./xcfc_evolve_g1.exe \
  --binary-from-stars stars/poly_A.xstar stars/poly_B.xstar \
  --vector-sector --eos-cold --metric-inner 1 \
  --n 96 --Lbox 72 --sep 28 --bin-vfac 0.8 \
  --kdk-profile constrained-midpoint \
  --no-bin-av --no-remove-escapers \
  --cm-fixed-dt 0.25 --courant 0.125 --tmax 6 \
  --field-dump runs/cm_t6/fields.bin \
  --tag CM_T6 --outdir runs/cm_t6 --threads 3
```

This oracle deliberately refuses AV, RR, conductivity, removal, J projection,
and through-contact merger physics. Because artificial viscosity and escaper
removal are compiled defaults on a positive-duration run, the command turns
both off explicitly. `tmax/fixed_dt` must be an integer. It is
slow because it repeatedly closes all five XCFC sources at one common state.
It also fails closed if any smoothing length hits its artifact-owned cap; use
production particle resolution rather than weakening that certification gate.

Timestep ladder:

```bash
for dt in 0.5 0.25 0.125; do
  name=$(printf '%s' "$dt" | tr . p)
  dir="runs/cm_dt_${name}"
  mkdir -p "$dir"
  ./xcfc_evolve_g1.exe \
    --binary-from-stars stars/poly_A.xstar stars/poly_B.xstar \
    --vector-sector --eos-cold --metric-inner 1 \
    --n 96 --Lbox 72 --sep 28 --bin-vfac 0.8 \
    --kdk-profile constrained-midpoint \
    --no-bin-av --no-remove-escapers \
    --cm-fixed-dt "$dt" --courant 0.125 --tmax 6 \
    --field-dump "$dir/fields.bin" \
    --tag "CM_${name}" --outdir "$dir" --threads 3 || exit 1
done
```

## Radiation reaction, AV, and merger commands

These channels do different jobs:

- `--gw-extract cfc-quad` passively records a full-matter quadrupole through
  contact and an asymmetric remnant;
- `--gw-reaction legacy-bulk25` removes orbital energy and angular momentum
  with the existing pre-contact two-centroid model;
- `--bin-av` captures shocks and prevents particle interpenetration;
- none substitutes for another.

XCFC has no propagating wave zone. The extractor is a slow-motion quadrupole
estimate, not a radiative metric. The current reaction is a pre-contact bulk
drag and switches off at `Rbar_A+Rbar_B`; it does not react merger/remnant GWs.
Its exact `dJ` and canonical-particle-eps work ledgers say what force was
applied, not that the model is physically complete. See
[`GW_RADIATION_CERTIFICATION.md`](GW_RADIATION_CERTIFICATION.md) before using
either quantity in an ADM/GW balance.

`--bin-rr` and `--bin-rr-fac` remain deprecated aliases for
`--gw-reaction legacy-bulk25` and `--gw-reaction-scale`. The selector
`--gw-reaction bds25` is recognised and refused; it is not implemented.

### RR-only inspiral

`--no-bin-av` turns the default-on artificial viscosity off, so no shock-capture
dissipation acts next to the reaction.

```bash
mkdir -p runs/rr_only

./xcfc_evolve_g1.exe \
  --binary-from-stars stars/poly_A.xstar stars/poly_B.xstar \
  --vector-sector --eos-cold --metric-inner 1 \
  --n 96 --Lbox 72 --sep 28 --bin-vfac 0.8 \
  --bin-c1-all --bin-c1-consistent --kdk-profile conservative \
  --no-bin-av \
  --gw-extract cfc-quad \
  --gw-reaction legacy-bulk25 --gw-reaction-scale 1 \
  --courant 0.125 --tmax 100 \
  --field-dump runs/rr_only/fields.bin \
  --tag RR_ONLY --outdir runs/rr_only --threads 3
```

### AV-only contact run

```bash
mkdir -p runs/av_only

./xcfc_evolve_g1.exe \
  --binary-from-stars stars/poly_A.xstar stars/poly_B.xstar \
  --vector-sector --eos-cold --metric-inner 1 \
  --n 96 --Lbox 72 --sep 28 --bin-vfac 0.8 \
  --bin-c1-all --bin-c1-consistent --kdk-profile conservative \
  --bin-av --bin-av-alpha 1 --bin-av-beta 2 --cond 0 \
  --bin-merger --courant 0.0625 --tmax 200 \
  --field-dump runs/av_only/fields.bin \
  --tag AV_ONLY --outdir runs/av_only --threads 3
```

The AV pair operator is mechanically conservative and central, but its
relativistic calibration and shear treatment are not science-certified.
Use it at contact; treat inspiral, orbit-to-spin transfer, remnant rotation,
temperature, disc mass, and ejecta as convergence-sensitive.

### RR plus AV merger

```bash
mkdir -p runs/merger_rr_av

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
  --field-dump runs/merger_rr_av/fields.bin \
  --tag MERGER_RR_AV --outdir runs/merger_rr_av --threads 3
```

RR null controls:

```bash
# RR off
... --kdk-profile conservative --gw-extract cfc-quad \
    --gw-reaction off --tmax 100

# selected, zero strength
... --kdk-profile conservative --gw-extract cfc-quad \
    --gw-reaction legacy-bulk25 --gw-reaction-scale 0 --tmax 100

# nominal
... --kdk-profile conservative --gw-extract cfc-quad \
    --gw-reaction legacy-bulk25 --gw-reaction-scale 1 --tmax 100
```

AV coefficient controls:

```bash
... --bin-av --bin-av-alpha 1.0 --bin-av-beta 2.0 --cond 0 ...
... --bin-av --bin-av-alpha 0.5 --bin-av-beta 1.0 --cond 0 ...
... --bin-av --bin-av-alpha 0.0 --bin-av-beta 2.0 --cond 0 ...
```

The armed all-zero pair is refused.

## Snapshots and live diagnostics

Ordinary KDK merger run with snapshots:

```bash
mkdir -p runs/merger_frames

./xcfc_evolve_g1.exe \
  --binary-from-stars stars/poly_A.xstar stars/poly_B.xstar \
  --vector-sector --eos-cold --metric-inner 1 \
  --n 96 --Lbox 72 --sep 28 --bin-vfac 0.8 \
  --bin-c1-all --bin-c1-consistent --kdk-profile conservative \
  --gw-extract cfc-quad --gw-reaction legacy-bulk25 \
  --bin-av --cond 0 --bin-merger \
  --courant 0.0625 --tmax 500 \
  --diag-every 1 --adm-every 10 \
  --snap-every 20 --snap-dir runs/merger_frames \
  --field-dump runs/merger_frames/fields.bin \
  --tag MERGER_FRAMES --outdir runs/merger_frames --threads 3
```

Use a fresh run directory. `diag.csv` and an enabled `gw.csv` are created
atomically and exclusively: an existing file is refused and is never truncated
or appended to another evolution. Snapshot cadence must be a multiple of
diagnostic cadence. Current particle snapshots are analysis files, not restart
files, and the constrained-midpoint oracle does not emit them.

The live `diag.csv` columns are:

```text
step,t,dt,sample_step,sample_age_steps,
J,J0,J_scale_M0_sq,dJ,dJ_M0_sq,dJ_rel,dJ_rel_status,
rho_core_A,rho_core_B,u_th_tot,alpha_min,W_max,
dJ_rr_cum,dJ_balance,dJ_balance_M0_sq,dJ_balance_rel,
dJ_balance_rel_status,dEps_rr_cum,eps_budget_applicable,eps_budget_residual,
eps_budget_identity_closure,eps_budget_status,
M_adm_constraint_volume,dM_adm,dM_adm_rel,
adm_sample_step,adm_sample_age_steps,adm_phase,adm_source_age_steps,
adm_authoritative,adm_status,wall_s
```

The first row is the explicit `t=0` reference. Each later row is flushed. The
J and applied-source columns are current at every accepted step. The more
expensive hydro fields retain their own `sample_step` and
`sample_age_steps`; a repeated density, thermal, lapse, or Lorentz-factor value
is therefore explicitly stale rather than silently labelled as current.
The terminal accepted step receives a diagnostic-only fresh hydro sample even
when it is off cadence; this does not re-run physical guards or emit an extra
snapshot.

`dJ` and `dJ_balance` are the primary absolute differences. They are formed
before division. If `J0` is zero or within 64 binary64 ulps of zero on the
stable `M0^2` scale, the two `*_rel` fields are `nan` and the corresponding
status says why; `dJ_M0_sq` and `dJ_balance_M0_sq` remain evaluable. This is the
required reading for a head-on or nominally nonrotating system.

The canonical-eps budget is meaningful only for formulations that independently
evolve `eps`. `eps_budget_applicable=0`, `nan` residual/closure values, and
`eps_budget_status=NOT_EVALUABLE_DERIVED_EPS_FIXED_MATERIAL_FORMULATION`
identify constrained midpoint, where `eps` is derived from persistent material.

`--adm-every N` controls the Hamiltonian-constraint volume reduction; the
default is 10 accepted steps and 0 disables only this reduction. A measurement
is always forced at `t=0` and at normal or guard termination, even when that
step is off cadence. `adm_sample_age_steps` is the age of the carried mass
measurement, while `adm_source_age_steps` is the age of the constraint source
represented by the grid. They are different clocks.

For constrained midpoint, phase
`accepted_fullstep_endpoint_constraint` is an authoritative simultaneous
matter/constraint endpoint. For ordinary KDK,
`post_drift_pre_kick2_constraint` is a stage control and
`adm_authoritative=0`, even when its source age is zero. It cannot be promoted
to an accepted-endpoint energy measurement by cadence alone. The terminal
receipt may separately contain the expensive accepted-endpoint replay.

The file is useful for monitoring or a killed run, but it is not a full
physical radiation certificate: `dEps_rr_cum` is canonical-particle work, not
ADM/Bondi energy. With `--gw-extract cfc-quad`, `gw.csv` supplies the
independent full-matter moment stream. A killed prefix loses the trailing
centered-derivative half-window and may lack a final receipt; prefer a
deliberately shorter `--tmax` when a clean endpoint is required.

## Parallel runs and performance

For the tested n=48 and n=64 grids, three OpenMP threads were faster than six
or twelve. Benchmark your machine; a useful starting point is:

```bash
export OMP_NUM_THREADS=3
export OMP_PLACES=cores
export OMP_PROC_BIND=close
```

Run independent arms in parallel, always with different output paths:

```bash
mkdir -p runs/C025 runs/C0125

OMP_NUM_THREADS=3 ./xcfc_evolve_g1.exe ... \
  --tag C025 --outdir runs/C025 --field-dump runs/C025/fields.bin &

OMP_NUM_THREADS=3 ./xcfc_evolve_g1.exe ... \
  --tag C0125 --outdir runs/C0125 --field-dump runs/C0125/fields.bin &

wait
```

PowerShell example:

```powershell
$env:OMP_NUM_THREADS = '3'
$env:OMP_PLACES = 'cores'
$env:OMP_PROC_BIND = 'close'
New-Item -ItemType Directory -Force runs\ARM_A | Out-Null

Start-Process -NoNewWindow .\xcfc_evolve_g1.exe -ArgumentList @(
  '--binary-from-stars','stars/A.xstar','stars/B.xstar',
  '--vector-sector','--eos-cold','--metric-inner','1',
  '--tmax','6','--tag','ARM_A','--outdir','runs/ARM_A',
  '--field-dump','runs/ARM_A/fields.bin')
```

Do not oversubscribe physical cores or memory. Reusable artifacts save startup
and relaxation time. Constrained midpoint remains slow because its repeated
all-five-source closures dominate runtime.

## Resolution and control examples

Common-grid ladder:

```bash
for n in 64 96 128; do
  dir="runs/grid_n${n}"
  mkdir -p "$dir"
  ./xcfc_evolve_g1.exe \
    --binary-from-stars stars/A.xstar stars/B.xstar \
    --vector-sector --eos-cold --metric-inner 1 \
    --n "$n" --Lbox 72 --sep 28 --bin-vfac 0.8 \
    --bin-c1-all --bin-c1-consistent --kdk-profile conservative \
    --courant 0.125 --tmax 6 \
    --field-dump "$dir/fields.bin" \
    --tag "GRID_${n}" --outdir "$dir" --threads 3 || exit 1
done
```

Box-size control at approximately fixed dx:

```bash
# n=96,L=60 and n=128,L=80 both have dx=1.25
... --n 96  --Lbox 60 ... --tag BOX60 --outdir runs/BOX60 ...
... --n 128 --Lbox 80 ... --tag BOX80 --outdir runs/BOX80 ...
```

Particle co-refinement requires newly built higher-N artifacts. Do not call a
grid-only ladder a continuum limit when particle N and h/dx are not refined.

## Legacy inline workflow

The old equal-copy route remains a regression oracle:

```bash
mkdir -p runs/legacy_id

./xcfc_evolve_g1.exe \
  --binary-superpose \
  --vector-sector --eos-cold --metric-inner 1 \
  --eos poly --rhoc 0.0008 --N 8000 --relax 1000 \
  --n 96 --Lbox 60 --sep 24 --bin-vfac 0.8 \
  --tmax 0 \
  --field-dump runs/legacy_id/fields.bin \
  --tag LEGACY_ID --outdir runs/legacy_id --threads 3
```

It builds one star inline and duplicates it. Legacy `--idcache` has weaker
provenance and is intentionally not accepted as XCFSTAR1.

## Expected refusals

| refusal | meaning |
|---|---|
| artifact already exists | choose a new immutable artifact name |
| bad magic/version/endian/checksum | wrong, truncated, modified, or unsupported file |
| TOV metadata does not reproduce | artifact/EOS inconsistency |
| mixed artifacts have different baryon reference masses | rebuild both phases with one `--sq-mb`/baryon convention |
| unsupported mixed evolution composition | use synchronized one-solve-per-step KDK; the legacy reaction, J projection, and exact-material integrators fail closed |
| incompatible nngb | rebuild artifacts with a common neighbour target |
| artifact-owned option conflict | move N/rhoc/EOS/relax settings to `--build-star` |
| unsupported build/inspect option | remove it; standalone modes reject flags they cannot apply |
| binary `--Lfac` | use the explicit common-grid `--Lbox` |
| geometry refusal | enlarge separation or Lbox after inspecting both radii |
| missing `--tmax` | explicitly choose zero or a positive time |
| missing `--field-dump` | every binary route requires a field output path |
| CM fixed schedule refusal | make tmax/fixed_dt integral and obey its dt guard |
| stale snapshot refusal | use a new empty output/snapshot directory |

## What to archive and report

Archive each `.xstar`, `.json`, and `.profile.csv`, and each binary receipt,
field dump, diagnostic, selected `gw.csv` plus offline flux outputs, and
snapshots. Also retain the exact star-build and
binary commands, source revision (including any local modifications),
compiler identity/version and flags, executable SHA-256, and SHA-256 hashes of
every artifact-bundle and run-output file. The embedded FNV-1a checksum covers
the `.xstar` payload only; it does not authenticate the sidecars or identify
the source/executable that produced them. At minimum report:

- both artifact checksums and A/B M, M0, Rbar, rhoc, and realized N;
- common n/Lbox, separation, bin-vfac, EOS, AV/RR, and integrator;
- elapsed physical time in orbital periods;
- raw J change and orbital/internal-spin split;
- authoritative accepted-endpoint ADM change when available;
- exact applied RR J and canonical-particle-eps-work ledgers when reaction is
  enabled, labeled explicitly as non-ADM work;
- independently extracted `E_GW`/`J_GW`, differentiation controls, phase/age
  gates, and their convergence uncertainty when extraction is enabled;
- AV/thermal, repair, outflow, source-residual, and guard status;
- timestep, grid, box, particle, and orientation siblings.

Never report an experimental projected run merely as `dJ=0`; put the applied
momentum edit and orbital/spin redistribution beside it. Normal artifact runs
and constrained midpoint leave projection off.

## Current scope

Implemented:

- reusable checksummed isolated-star artifacts;
- same-artifact equal binaries;
- unequal same-EOS M, M0, Rbar, rhoc, and particle counts;
- generic self-bound StrangeBag artifacts with finite-density surfaces;
- species-tagged QS-QS and mixed-EOS binaries with per-particle recovery;
- baryon-conserving H-to-Q endpoint combustion and explicit event ledgers;
- barycentric placement and mass-split launch velocities;
- separate core radii and unequal contact radius;
- unequal RR parameters and zero-net-force relative bulk drag;
- full-matter fixed-origin CFC quadrupole moments through contact, with an
  offline E/J flux analyzer;
- exact applied RR torque and canonical-particle-eps-work ledgers;
- measured realized A/B and total canonical launch momentum;
- legacy inline compatibility.

Not claimed:

- converged QS-QS/NS-QS contact, ejecta, or remnant-outcome results;
- certified combustion with artificial viscosity (the event-time entropy
  split `--combustion-av-split` composes them and is on by default with
  `--combustion`, but it is not certified);
- tidally relaxed/irrotational binary initial data;
- an automatic physical correction of residual canonical COM momentum;
- post-contact/remnant gravitational-wave reaction;
- linear-momentum GW flux or recoil;
- a full ADM+GW+Schott+outflow energy/angular-momentum certificate;
- restart from an evolved snapshot;
- quantitative certification of current artificial viscosity.

Keep these limitations explicit in merger interpretation.
