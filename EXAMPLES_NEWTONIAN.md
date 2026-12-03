# EXAMPLES — copy-paste command lines

> **NEWTONIAN ENGINE document** (`sph_newtonian.exe`). For the relativistic XCFC engine see `docs/EXAMPLES_XCFC.md` and `docs/CONFIG_MANUAL.md`.

One line per task. Full explanations: `docs/MANUAL_NEWTONIAN.md`. All commands from the repo root
(PowerShell). Stars are built once, then reused by any number of merges.

## Build (once)

```powershell
.\build.ps1                                  # produces sph_newtonian.exe (GCC + OpenMP, static)
```

## Reproduce the paper (Kluźniak & Lee 2002)

```powershell
# stars (N≈17k, ~4 min each)
# --qm-no-cohesive = the paper's EOS (P = 0 below rho0, SPEC §2). It is a global flag:
# pass it to the star build AND to every merge that uses that star.
.\sph_newtonian star --preset A --n 17256 --qm-no-cohesive --out runs\starA.bin
.\sph_newtonian star --preset B --n 17256 --qm-no-cohesive --out runs\starB.bin
.\sph_newtonian star --preset C --n 17256 --qm-no-cohesive --out runs\starC.bin

# the six Table-1 runs (~5 min each; --cold = no thermal track; with --qm-no-cohesive = exact 2002 physics)
.\sph_newtonian merge --run A50 --star runs\starA.bin --cold --qm-no-cohesive --outdir runs\A50
.\sph_newtonian merge --run A30 --star runs\starA.bin --cold --qm-no-cohesive --outdir runs\A30
.\sph_newtonian merge --run B50 --star runs\starB.bin --cold --qm-no-cohesive --outdir runs\B50
.\sph_newtonian merge --run B30 --star runs\starB.bin --cold --qm-no-cohesive --outdir runs\B30
.\sph_newtonian merge --run C50 --star runs\starC.bin --cold --qm-no-cohesive --outdir runs\C50
.\sph_newtonian merge --run C30 --star runs\starC.bin --cold --qm-no-cohesive --outdir runs\C30
```

Without `--qm-no-cohesive` the quark EOS keeps its negative-pressure branch below the surface
density, with an artificial-stress term against particle pairing. That is the default of the
current source (`docs/fix_strange_eos.md`), and it is not the 2002 EOS.

## Change one thing at a time (run B30 as the base)

```powershell
# These reuse runs\starB.bin from the section above, built with --qm-no-cohesive.
# To stay on the 2002 EOS add --qm-no-cohesive to each merge below; to use the default
# (cohesive) quark EOS instead, rebuild the star without the flag.

# other pseudo-potential (Kluźniak–Lee instead of Paczyński–Wiita)
.\sph_newtonian merge --run B30 --star runs\starB.bin --pot kl --outdir runs\B30_kl

# move the absorbing boundary (units of r_g; paper default 1.5)
.\sph_newtonian merge --run B30 --star runs\starB.bin --racc 1.05 --outdir runs\B30_tight

# start closer / farther (multiplies the preset separation)
.\sph_newtonian merge --run B30 --star runs\starB.bin --sep-mult 0.8 --outdir runs\B30_close

# different BH mass + the matching radiation switch-off time (see manual for the rule)
# example: SLy 1.4 Msun with a 3 Msun BH -> r_i = 3.5R, t_rad = 145
# (build runs/star_pp_SLy.bin first: see "Change the star / the EOS" below)
./sph_newtonian.exe merge --run NS30 --star runs/star_pp_SLy.bin --mbh 3.0 --sep-mult 0.683 --trad 145 --tmax 600 --outdir runs/SLy14_BH3

# different BH mass (preset t_rad/t_f become approximate — see manual)
.\sph_newtonian merge --run B30 --star runs\starB.bin --mbh 10 --outdir runs\B30_m10

# shock heating ON (default) vs OFF; thermal index
.\sph_newtonian merge --run B30 --star runs\starB.bin --outdir runs\B30_hot
.\sph_newtonian merge --run B30 --star runs\starB.bin --gammath 1.5 --outdir runs\B30_g15

# modern viscosity (time-dependent alpha + shear switch) and conductivity
.\sph_newtonian merge --run B30 --star runs\starB.bin --visc td --balsara --outdir runs\B30_td
.\sph_newtonian merge --run B30 --star runs\starB.bin --cond 1 --outdir runs\B30_cond

# physics switches (control/diagnostic runs)
.\sph_newtonian merge --run B30 --star runs\starB.bin --norad --noacc --sep-mult 2 --tmax 200 --outdir runs\B30_ctrl
```

## Change the star / the EOS

```powershell
# custom quark star: your own surface density (g/cm^3) and mass
.\sph_newtonian star --eos quark --rho0-cgs 5.0e14 --M 1.8 --n 17256 --out runs\myQS.bin

# same, at the general-relativistic (TOV) radius — recommended for realism
.\sph_newtonian star --eos quark --rho0-cgs 5.0e14 --M 1.8 --tov-match --n 17256 --out runs\myQS_tov.bin

# neutron star: polytrope, Gamma and (M, R) free — pass the TOV radius as --Rkm
.\sph_newtonian star --eos poly --gamma 3 --M 1.4 --Rkm 11.0 --n 17256 --out runs\myNS.bin

# realistic NS: piecewise polytrope, 34 published fits (Read et al. 2009)
./sph_newtonian.exe star --eos pp --pp SLy --M 1.4 --tov-match --n 17256 --out runs/star_pp_SLy.bin

# compare EOS stiffness: same mass, different fit (softest -> stiffest)
./sph_newtonian.exe star --eos pp --pp WFF1 --M 1.4 --tov-match --n 17256 --out runs/star_pp_WFF1.bin
./sph_newtonian.exe star --eos pp --pp MS1  --M 1.4 --tov-match --n 17256 --out runs/star_pp_MS1.bin
# (R_1.4 approx 10.4 / 11.7 / 14.9 km for WFF1 / SLy / MS1)

# realistic strange star: interacting quark matter (Alford et al.), 4 presets
./sph_newtonian.exe star --eos qm --M 1.4 --tov-match --n 17256 --out runs/star_qm.bin

# pick the parameter set, or override any single field
./sph_newtonian.exe star --eos qm --qm cfl90 --M 1.4 --tov-match --n 17256 --out runs/star_cfl90.bin
./sph_newtonian.exe star --eos qm --gap 100 --ms 120 --M 1.4 --tov-match --n 17256 --out runs/star_custom.bin

# --qm free (a4=1, no gap, no m_s) reduces EXACTLY to --eos quark: the regression check
./sph_newtonian.exe star --eos qm --qm free --M 1.4 --n 2000 --out runs/star_free.bin

# then merge any star with any preset geometry
.\sph_newtonian merge --run B30 --star runs\myQS_tov.bin --outdir runs\myrun
.\sph_newtonian merge --run NS30 --star runs\myNS.bin --outdir runs\myNSrun
```

Prefer `--eos qm` over `--eos quark` for new work. Both are quark matter, but `qm` is defined
by a grand potential, so the baryon density is a *derivative* of it rather than a
reconstruction — which is what makes an equal-baryon-mass NS/QS comparison well posed and lets
Witten's E/A criterion be evaluated at all. `--eos quark` stays because the KL2002
reproduction is pinned to it.

## Strange stars: the Witten gate

`--eos qm` builds a **bare** strange star — sharp quark surface, no nuclear crust. Such a star
exists only if strange quark matter is the true ground state, i.e. E/A < 930 MeV (Fe-56). The
build refuses otherwise:

```powershell
./sph_newtonian.exe star --eos qm --B14 175 --M 1.4 --n 2000 --out runs/bad.bin
#   CHECK FAILED: E/A = 1048 MeV >= 930 ... pass --allow-unstable-sqm

# deliberate parameter-space experiment: build it anyway, and it says so loudly
./sph_newtonian.exe star --eos qm --B14 175 --M 1.4 --n 2000 --allow-unstable-sqm --out runs/bad.bin
```

All four shipped presets pass. E/A is checked on the EOS the star is actually made of, i.e.
*after* `--tov-match` has rescaled B — read `qm_EoverA_MeV` and `qm_B14` from the sidecar, not
`qm_B14_published`.

## Two stars, no black hole (`sph_newtonian binary`)

```powershell
# equal-mass QS-QS: the same star file twice is fine
./sph_newtonian.exe star --eos qm --M 1.4 --tov-match --n 10000 --out runs/qs14.bin
./sph_newtonian.exe binary --star0 runs/qs14.bin --star1 runs/qs14.bin --ri-frac 1.35 --tmax 400 --outdir runs/QSQS

# NS-NS: same idea with a piecewise polytrope
./sph_newtonian.exe star --eos pp --pp SLy --M 1.4 --tov-match --n 10000 --out runs/ns14.bin
./sph_newtonian.exe binary --star0 runs/ns14.bin --star1 runs/ns14.bin --ri-frac 1.35 --tmax 400 --outdir runs/NSNS

# mixed NS-QS: strange-matter conversion is ON by default (SPEC §24)
./sph_newtonian.exe binary --star0 runs/ns14.bin --star1 runs/qs14.bin --cond 1 --tmax 400 --outdir runs/NSQS

# ...and --burn-speed decides the answer: at N = 7990 the default 1000 km/s converts 3.7% of
# the system by t = 400, 9000 km/s converts the whole neutron star (SPEC §24.6; the delivered
# front speed is higher than the flag, SPEC §24.6b). Quote the flag with the number.
./sph_newtonian.exe binary --star0 runs/ns14.bin --star1 runs/qs14.bin --cond 1 --burn-speed 9000 --tmax 400 --outdir runs/NSQS_fast

# opt OUT of conversion: the published no-burning baseline (Bucciantini et al. 2019 App. A)
./sph_newtonian.exe binary --star0 runs/ns14.bin --star1 runs/qs14.bin --no-burning --tmax 400 --outdir runs/NSQS_noburn
```

`--ri-frac` is in units of the contact separation, measured from the particles (R99₀+R99₁).
`2.0` (the default) is a real inspiral; `1.35` starts near contact and merges in a few orbits.
Dissipation defaults to `--visc td` + Balsara here, not the KL2002 contract.

### NS–QS with a conserved baryon ledger

Burning converts **baryons**, so baryon number — not mass — is the conserved quantity
(SPEC §25). The invariant must be **frozen at star-build time**: without
`--baryons` on the stars, the analysis falls back to *deriving* the baryon count from ρ
each snapshot, which drifts ~14% under compression — exactly what the ledger exists to
avoid.

```powershell
# 1. Build both stars WITH the frozen invariant (--baryons -> snapshot v5)
./sph_newtonian.exe star --eos pp --pp SLy --M 1.4 --tov-match --baryons --n 2000 --out runs/ns14_nb.bin
#    prints N = 2015; feed that to star 1 so particle masses match to <1%
./sph_newtonian.exe star --eos qm --qm ABPR --M 1.4 --tov-match --baryons --n 2015 --out runs/qs14_nb.bin

# 2. Merge — in binary mode the ledger is ON by default when conversion is live (--no-baryons opts out)
./sph_newtonian.exe binary --star0 runs/ns14_nb.bin --star1 runs/qs14_nb.bin --cond 1 --burn-speed 9000 --ri-frac 1.35 --tmax 400 --outdir runs/NSQS_nb

# 3. Analyse
python analysis\baryons.py    --run runs\NSQS_nb
python analysis\make_movie_views2.py --run runs\NSQS_nb --by-material --baryons
```

Flag semantics differ per mode: `star` and `merge` are **opt-in** (`--baryons`), so the
KL2002 reproduction stays byte-identical unless asked; `binary` is **on by default**
whenever conversion is live, with `--no-baryons` to disable (and `--baryons` to enable it
for a non-burning pair).

The numbers quoted below were measured in tests of this recipe; the commands above produce a
run of the same kind.

What you should see: `N_B` flat to every digit while the mean E/A slides (876.6 → 796.8
MeV for the pair above) and chemical energy converts to thermal. Both `N_B` and the
SPH mass sum are constants by construction — if you plot those two against each other
you get two flat lines and learn nothing; the physics is in **E/A and the chemical/thermal
split**.

Three things the output says that are worth understanding before quoting it (all of them
printed by the run itself, all normative in **SPEC §25**):

- **`nb_gap` is the error bar on every baryon number.** It is the gap between the EOS's own
  `n_B(ρ)V` and the frozen invariant, and on a burning run ~98% of it is a *step* injected at
  the flip, not compression. Measured +6.6% globally at the end of the run above — and
  **+17.9% for the ejecta alone**, which is why `ejecta.py` prints each partition's own gap
  rather than the run's. Only a relativistic formulation removes it (SPEC §25.3).
- **Gravitational mass is not unchanged.** There are no *neutrino* losses in this code, but the
  GW radiation-reaction drag is modelled and removes orbital energy every step until contact
  (`gw_drag_energy_removed_Msun`, 2.7e-3 M☉c² on this run, 0.144 on a B30 merge). The neutrino
  channel is reported only as a labelled counterfactual.
- **`sum m_i` is the Newtonian mass sum, not a gravitational mass.** On a `--tov-match` star the
  particle masses sum to the TOV *gravitational* mass, so the absolute baryon count is low by the
  gravitational binding energy — measured +10.45% for the SLy 1.4 and +13.32% for the ABPR 1.4.
  The corrected count is reported as `N_B_tov_object` and is deliberately **applied to nothing**
  (SPEC §25.7): in Newtonian gravity binding energy does not gravitate, so the extra baryons
  would have no inertia, and folding them in would break the release identity by the same 10%.

Keep **both star sidecars** (`<star>.bin.json`) next to the `.bin` files. A missing sidecar
is a hard, explanatory error: binary mode has no preset fallback for the EOS.

### Unequal masses — the two-pass `--n`

Star masses may differ freely; **particle** masses must match to 1%, because SPH gets ρ from
Σ mⱼW with an h that targets a neighbour *count*. The lattice is quantised, so build the
lighter star first, read its N, then scale:

```powershell
./sph_newtonian.exe star --eos qm --M 1.0 --tov-match --n 900 --out runs/qs10.bin     # -> N = 901
./sph_newtonian.exe star --eos qm --M 1.8 --tov-match --n 1622 --out runs/qs18.bin    # 1622 = 901 x 1.8
./sph_newtonian.exe binary --star0 runs/qs10.bin --star1 runs/qs18.bin --ri-frac 1.35 --tmax 400 --outdir runs/q56
```

`--n 1600` for the heavier star looks right and is refused: it gives a 1.16% mismatch. The
abort message computes the `--n` you need, so the failure is cheap.

One trap: `--tov-match` rescales B per target mass, so an unequal-mass pair ends up with two
*different* bag constants — two strange-matter species in contact (E/A = 791.74 vs 804.59 MeV
for 1.0 + 1.8 M☉). Under Witten the lower-E/A one converts the other, and in this code it
does: the pair burns by default at ~12 MeV/baryon. For a single-material pair, drop
`--tov-match` from both stars; to keep two species but not burn them, pass `--no-burning`.

## Analyze a finished BH run (`sph_newtonian merge`)

```powershell
python analysis\verify_run.py     --run runs\B30            # machine verdict (JSON)
python analysis\ejecta.py         --run runs\B30            # ejecta vs bound disc + health checks
python analysis\plot_frames.py    --run runs\B30 --auto 6   # Fig-1-style contours (+ --rho0 for polytropes and for ANY binary run)
python analysis\plot_gw.py        --run runs\B30            # GW waveform
python analysis\plot_accretion.py --run runs\B30            # M_BH, N, separation vs t
python analysis\temperature.py    runs\B30_hot              # peak effective T (thermal runs)
python analysis\make_movie_views2.py --run runs\B30 --single polar --span 75 --fps 15   # one-panel density movie
python analysis\make_movie_views2.py --run runs\NSQS_fast --by-material --span 40   # hue = material (quark blue, nuclear amber): watch the strange-matter front eat the NS (amber -> blue); the strip carries the mass budget
```

The single-panel and 2x2 renders share every scale, criterion and check —
`--single VIEW[:ZOOM]` is the corresponding 2x2 panel, larger (see
docs/MANUAL_MOVIES.md). There is no temperature movie; thermal history lives in
`temperature.py` and `diag.csv`.

```powershell
# self-bound stars (quark, qm) span only ~0.1 dex: the 4-dex default renders them flat
python analysis\make_movie_views2.py --run runs\QSQS --single polar --range-dex 0.3   # structure inside
python analysis\make_movie_views2.py --run runs\QSQS --single polar                   # faint ejecta
```

Both are the same data at different scales, not one right and one wrong. The tool measures the
run's actual range and prints the `--range-dex` to use when the default is wasting the scale.

### Analysing a `sph_newtonian binary` run — what works and what does not

A binary run has no black hole, so its `diag.csv` has no `M_BH` column. `plot_accretion.py`
keys on it and **aborts with a KeyError**. `verify_run.py` and `ejecta.py` treat the hole as
absent (M_BH = 0, no accretion); the SPEC §15 checks of `verify_run.py` are written for BH
runs. Use:

```powershell
python analysis\make_movie_views2.py --run runs\QSQS --range-dex 0.3              # works
python analysis\temperature.py runs\QSQS                                          # works
python analysis\plot_gw.py     --run runs\QSQS                                    # works
python analysis\plot_frames.py --run runs\QSQS --auto 6 --rho0 4.6e-4             # needs --rho0
```

In binary mode `A_plus`/`A_cross` are the analytic second derivative of the reduced quadrupole,
as in merge mode.

`plot_frames.py` needs `--rho0` for a binary run, whatever the EOS, because binary mode
does not write `rho0` to `run_info.json`. For a kind-3 star get the level with
`python -c "import sys;sys.path.insert(0,'analysis');import temperature,json;print(temperature.qm_surface_rho_code(json.load(open('runs/qs14.bin.json'))))"`.
Reading `rho0` from the sidecar gives 0 for `pp` and `qm` — it is the quark-EOS field.

## Two views, two zooms, and a live mass budget

Non-interactive, nothing to install, goes straight into a talk. Manual §6f.

```powershell
python analysis\make_movie_views2.py --run runs\myNSrun                    # -> movie_views_proj.mp4
python analysis\make_movie_views2.py --run runs\NSNS --every 2 --fps 24
python analysis\make_movie_views2.py --run runs\B30 --mode slice --span 60 # paper-style rho slices
python analysis\make_movie_views2.py --run runs\NSQS_fast --by-material --span 40 --every 2 --fps 20   # hue = material in all four panels; the strip's nuclear/quark masses track the front
python analysis\make_movie_views2.py --run runs\NSQS_fast --single polar --by-material --span 40     # ONE panel, same scales/strip/stamp
```

2×2 panels: polar and equatorial across the top at close zoom, the same two below as wide fields
sized to contain the ejecta, and a two-row strip underneath. Row 1 is **fate** — M_BH, accreted
mass, fluid left, bound and unbound ejecta, the disjoint partition of `ejecta.py` taken verbatim
(bit-identical to it). Row 2 is **what it is made of** — surviving mass per progenitor from the
fixed `star` tag (mixing) and per material from the mutable `spec` tag (conversion), labelled with
the real material names. Row 2 is omitted on runs without those tags. Every partition is
mass-closure checked each frame; the worst residual is printed at the end.

`--remnant-radius 25` splits the bound number into `remnant (<25 km)` and `disc (>25 km)` about
the densest bound particle. It is opt-in on purpose: `ejecta.py` defines no such split and any
radius is a choice, so the default keeps the honest combined `bound (remnant+disc)`.

`--mode proj` (default) is the mass-weighted mean density along the line of sight, g/cm³;
`--mode slice` is ρ on a plane with the ρ₀ contour, comparable to `plot_frames.py`; `--mode
column` is the surface density in g/cm². `--edge transverse` swaps the y–z view in.

Watch for the `rho clamp-limited: NN% at h_max` label on the wide panels: past the h ceiling the
plotted density is set by the clamp, not measured (100% in one NS–BH test run). Masses stay
valid.

## Interactive 3D (ParaView)

`make_movie_views2.py` gives a fixed camera and a fixed colormap; this gives the same run rotatable,
filterable and recolourable live. Adds no dependency to the repo — ParaView is installed
separately (free). Manual §6e.

```powershell
python analysis\to_vtk.py --run runs\myNSrun                              # -> runs\myNSrun\vtk\
python analysis\to_vtk.py --run runs\myNSrun --every 4 --unbound          # + bound/unbound tag
python analysis\to_vtk.py --run runs\B30 --grid 128 --span 60 --every 20  # + rho0 isosurface
```

Then open `runs\<RUN>\vtk\particles.pvd` in ParaView (not the individual `.vtp`) — the generated
`vtk\README.txt` has the click-path for that specific run. Four views worth building: *Point
Gaussian* coloured by `log10_rho` with the radius scaled by `h`; `bh.pvd` glyphed as a sphere
scaled by `d_acc` (the absorbing boundary to scale); `grid.pvd` contoured at ρ₀ (3D version of the
Fig.-1 bold contour); `particles.pvd` thresholded on `unbound` to watch the ejecta detach.

`--unbound` is O(N²) per snapshot and `--grid N` stores N³ floats per snapshot — pair both with
`--every`.

## How much mass escaped? (partial-disruption runs)

`verify_run.py`'s `disc_mass` is **all** surviving fluid outside r_acc — the unbound part is
inside it, not additional to it. For the disjoint split use `ejecta.py` (manual §6d):

```powershell
python analysis\ejecta.py --run runs\myNSrun              # bound disc vs unbound ejecta, + v_inf
python analysis\ejecta.py --run runs\myNSrun --json       # same, machine-readable
python analysis\ejecta.py --run runs\myNSrun --history 8  # denser plateau scan
```

It prints three things you must read before quoting the number: the **criterion systematic**
(geodesic vs +internal energy — a factor ~1.7 on thermal runs), the **quantization** (the ejecta
is an integer number of particles; tens of them means ~14% counting error), and the **plateau
check** — if it says `NOT CONVERGED`, the run stopped while the ejecta was still growing and the
value is a lower bound. Raise `--tmax` and rerun; the NS30 run (Γ=3 polytrope, the preset of
`REPORT.md`) is the worked counter-example (+36.2% over its last 398 code units).
Swallowed-whole quark runs report the honest form `M_ej < m_particle` instead of a bare zero.

## Quick sanity tests

```powershell
.\sph_newtonian testorbit --pot pw --mbh 6.6667 --r0 42.667 --tmax 4700     # ISCO stability check
python tools\structure.py                                          # stellar-structure tables
python analysis\temperature.py --selftest                          # EOS/temperature unit tests
```

## What to change → what you get

| Want | Change |
|---|---|
| Different star mass/size | `--M`, `--rho0-cgs` (quark) or `--M`, `--Rkm` (poly) at star build |
| GR-correct compactness | add `--tov-match` (quark, pp, qm) / pass TOV radius as `--Rkm` (poly) |
| A realistic strange star | `--eos qm` (+ `--qm` preset); gives baryon number, so E/A and equal-baryon comparisons work |
| Two stars instead of a BH | `sph_newtonian binary --star0 … --star1 …` (`--ri-frac` sets the start separation) |
| Unequal-mass binary | build star0, read its N, set star1 `--n = round(N0 × M1/M0)` |
| One-panel density movie | `make_movie_views2.py --single polar` (with `--range-dex 0.3` for self-bound stars) |
| Different mass ratio q | `--mbh` at merge (or pick preset A50/A30/B50/B30/C50/C30) |
| Faster/slower plunge | `--sep-mult`, `--pot kl`, `--racc` |
| 2002-faithful physics | `--cold --qm-no-cohesive` (+ default `--visc const`); build the star with `--qm-no-cohesive` too |
| Modern physics | thermal default + `--visc td --balsara` (+ `--cond 1`) |
| Cheap test run | `--n 2000` at star build, `--tmax 30` at merge (seconds) |
| Trustworthy ejecta mass | raise `--tmax` until `ejecta.py` says CONVERGED, then raise `--n` |
| Reproducible timing | `--threads N` (results identical for any N) |

Speed rule of thumb: N=2k → seconds per merge; N=17k → ~5 min per merge (8 threads).
