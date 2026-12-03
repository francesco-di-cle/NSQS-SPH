# MANUAL — using `sph_newtonian.exe` and the analysis suite

> **NEWTONIAN ENGINE document** (`sph_newtonian.exe`). For the relativistic XCFC engine see `docs/EXAMPLES_XCFC.md` and `docs/CONFIG_MANUAL.md`.

This is the practical companion to [`../SPEC.md`](../SPEC.md) (the formal contract the code
implements), [`../README.md`](../README.md) (condensed reference) and
[`../REPORT.md`](../REPORT.md) (science results of the KL2002 reproduction). The outputs shown are
real program output recorded on Windows 11 (PowerShell, Python 3.12.10), long ones truncated with
`...`. They were recorded with earlier builds of this source: the current build prints a few extra
lines (the `[eos]` lines of §4, a run-end audit line), and timings, step counts and source line
numbers differ. All commands are run from the repository root.

---

## 1. Overview

`sph_newtonian.exe` is a single, self-contained C++17/OpenMP SPH binary (one source file, `src/main.cpp`) that
simulates the tidal interaction and swallowing of a compact star by a black hole in a pseudo-Newtonian
potential. It reproduces Kluźniak & Lee (2002), *"The swallowing of a quark star by a black hole"*
(the six Table-1 runs A50…C30), plus modern extensions: a thermal (shock-heating) track, TOV-matched
initial stars, time-dependent viscosity / Balsara switch / artificial conductivity, and two
neutron-star EOS: a Γ=3 polytrope (the "neutron star" contrast run NS30) and a piecewise polytrope
(Read et al. 2009).

Units are **G = c = M_sun = 1** (length unit 1.4766250 km, time unit 4.9254909 µs,
density unit 6.17585e17 g/cc). Doubles everywhere, no RNG, deterministic (see §7.13).

The main subcommands of the one binary:

| mode | what it does | outputs |
|---|---|---|
| `sph_newtonian star` | solve hydrostatic structure, lay an HCP particle lattice, relax it with damped SPH + self-gravity | star file (snapshot v2) + `.json` sidecar + two CSV profiles |
| `sph_newtonian merge` | BH + star merger from a circular pseudo-Newtonian orbit with GW drag and an absorbing boundary | `diag.csv`, snapshots, `accretion.csv`, `run_info.json` |
| `sph_newtonian binary` | two fluid stars, no black hole (QS–QS, NS–NS or a mixed pair), with strange-matter conversion on a mixed pair | `diag.csv`, snapshots, `run_info.json` |
| `sph_newtonian testorbit` | test particle in the PW/KL potential; measures Ω, κ, apsides, plunge | stdout only |

A fifth, diagnostic subcommand, `sph_newtonian burnprobe`, measures the delivered conversion-front speed on
frozen particles; the usage summary printed by `.\sph_newtonian.exe` with no arguments describes it.

The Python analysis suite lives in `analysis/`: `reader.py` (I/O library), `plot_frames.py`,
`plot_gw.py`, `plot_accretion.py`, `verify_run.py`, `verify_structure.py`, `temperature.py`,
`ejecta.py`, `to_vtk.py`, `make_movie_views2.py`. Reference science numbers (17k-particle
runs) are in `REPORT.md`.

---

## 2. Build

```powershell
.\build.ps1
```

```
Using compiler: <path to g++.exe>
Built <repo>\sph_newtonian.exe
```

`build.ps1` uses the `g++` it finds on `PATH` (the listings in this manual were produced with
GCC 16.1.0, MinGW-w64 UCRT, `x86_64-ucrt-posix-seh`). A plain `Makefile` does the same via `make`.
The flags are fixed:

```
g++ -O3 -march=native -fopenmp -static -std=c++17
```

**Never add `-ffast-math`.** The timestep logic and several guards rely on IEEE inf/NaN semantics
(the per-step NaN checksum, the `1e-12` denominators, the dt-collapse CHECK); fast-math breaks them
silently. `-static` makes the exe dependency-free; `-fopenmp` enables the parallel force loops.

### Verifying the build (byte regression)

The contract: with `--cold` and the default dissipation flags the binary follows the original
pre-thermal code path, and that path is kept **byte for byte** identical to a frozen pre-thermal
reference binary in every snapshot, in `accretion.csv` and in every original `diag.csv` column
(the current `diag.csv` carries four extra trailing columns and `run_info.json` extra keys, §8).
For a quark star this holds only with `--qm-no-cohesive`, because the default quark EOS is the
cohesive branch (§4).

What any build can check directly is determinism: the same command run twice, or with different
`--threads`, gives identical bytes (§7.13).

---

## 3. Quick start

Three commands: build a 2000-particle star B, run the full B30 merger, plot it.

```powershell
.\sph_newtonian.exe star --preset B --n 2000 --out runs\manual_star_B.bin
.\sph_newtonian.exe merge --run B30 --star runs\manual_star_B.bin --outdir runs\manual_B30
python analysis\plot_frames.py --run runs\manual_B30 --auto 6
```

Recorded timings: **2.9 s** (star, 492 relaxation steps), **3.2 s** (merger, 639 steps),
**1.4 s** (figure). The merger output ends:

```
[merge] t= 158.759 step=   600 N=    81 M_BH=8.5865  (0.005 s/step)
[merge] done: t=170  N=0  M_BH=8.6667  S_z=35.024  steps=639  wall=3.2 s (0.005 s/step)
[merge] thermal: E_int_accreted=0.0103151  E_uclamp=0.000814086  u clamps 48254 / 1766271 kicks (2.732%)
[merge] all fluid accreted at t=170 code = 0.8373 ms
```

That is the paper's headline result at demo resolution: the quark star is swallowed **whole** in
under a millisecond (N=0, `M_BH` = 6.6667 + 2.0 exactly), no disc, no ejecta.
`runs\manual_B30\frames.png` is the Fig.-1-style contour sequence. At the paper's resolution
(`--n 17256`) the same pair of commands takes ~4–5 min (star) + ~5–6 min (merge) — see REPORT §3.

---

## 4. Complete CLI reference

Flags are `--name value` pairs (space-separated, not `=`) or bare switches. Unknown flags are
**silently ignored** — typos do not error, so check the run banner echo. Running `.\sph_newtonian.exe` with no
arguments prints the usage summary. Defaults below are from the argument parser in `src/main.cpp`
(functions `mode_star`, `mode_merge`, `mode_binary`, `mode_testorbit`); where README/SPEC disagree, this table (the
code) wins.

**Global switches (any mode).** Four switches are read before the mode starts and act on the two
quark EOS (`quark`, `qm`). By default quark matter keeps its **cohesive branch**: below the surface
density the pressure is negative (tension) instead of being cut to zero, and a Monaghan (2000)
artificial-stress term, active only where P < 0, counters the particle pairing that tension
causes. Its coefficient (0.2) is not calibrated. `--qm-no-cohesive` restores the truncated form
(P = 0, c_s = 0 and u_cold = 0 below the surface) and `--qm-no-astress` switches the stress term
off; `--qm-cohesive` and `--qm-astress` name the defaults explicitly. A default start prints two
`[eos]` lines that say so. Details: [`fix_strange_eos.md`](fix_strange_eos.md). **The
quark-star listings in this manual were recorded with the truncated form**, so a default run can
give different numbers; `--qm-no-cohesive` selects the form they were recorded with.

`--baryons` and `--burn-mN` (the baryon ledger; `star`, `merge` and `binary`) and `--no-baryons`
(`binary`) are described in §7.19 rather than in the tables below. Two more switches are parsed and
not described further in this manual: `--tov-pot` (`star`, `merge`, `binary`; an opt-in TOV-like
monopole correction to self-gravity, an approximation, off by default) and
`--burn-diag <file.csv>` (`binary`; one row per converted particle saying why it ignited).

### 4.1 `sph_newtonian star`

| flag | default | meaning / valid values |
|---|---|---|
| `--out <file>` | *(required)* | output star file; sidecars `<file>.json`, `<file>.profile.csv`, `<file>.binned.csv` are written next to it |
| `--preset A\|B\|C` | `A` | Table-1 star family (sets ρ₀, M, nominal R for the quark EOS). Must parse even for the other EOS, but its values are then unused and a NOTE says so |
| `--n <int>` | `17256` | *target* particle count; the HCP lattice tuner hits the closest achievable count (±~1%), reported as `N` in the sidecar |
| `--eos quark\|poly\|pp\|qm` | `quark` | EOS: MIT-bag P=(ρ−ρ₀)/3, single polytrope P=Kρ^Γ, piecewise polytrope (Read et al. 2009, §6b), or interacting quark matter (Alford et al., §6c) |
| `--pp <name>` | `SLy` | pp only: which fit. The 34 Table-III names plus `SFHoHD`, listed in §4.4 |
| `--qm <preset>` | `ABPR` | qm only: `ABPR` (the paper's set), `free` (reduces exactly to `quark`), `cfl90`, `ms150` |
| `--B14 <MeV>` | preset | qm only: bag constant as B^(1/4). Overrides the preset field |
| `--a4 <f>` | preset | qm only: QCD correction (1 = free quarks) |
| `--gap <MeV>` | preset | qm only: colour-superconducting gap Δ |
| `--ms <MeV>` | preset | qm only: strange-quark mass |
| `--allow-unstable-sqm` | off | qm only: build even when E/A ≥ 930 MeV, i.e. when Witten's hypothesis fails and a bare strange star cannot exist (§6c) |
| `--M <Msun>` | `1.4` | target mass. Poly, pp and qm: always used. Quark: overrides the preset mass **only if the flag is present** |
| `--gamma <f>` | `3` | polytrope Γ (poly only) |
| `--Rkm <km>` | `12` | polytrope radius in km — this fixes K via Lane–Emden scaling (poly only). **pp does not take a radius**: the EOS determines it |
| `--rho0-cgs <g/cc>` | preset ρ₀ | quark only: explicit physical surface density (must be > 0) |
| `--tov-match` | off | rescale the EOS so the Newtonian star reproduces (M, R_TOV). Quark: rescales ρ₀ → ρ₀_eff (SPEC §18). pp: scales every Kᵢ by a common λ (SPEC §20b). qm: scales B, and the sidecar then reports both `qm_B14` (the scaled value actually used) and `qm_B14_published`. Error with `--eos poly` |
| `--threads <N>` | `0` | OpenMP thread count; 0 = library default (all cores) |

Every flag the chosen EOS does not consume prints a NOTE and is ignored, so a
`--eos pp --Rkm 12` never silently looks like it produced a 12 km star. This covers the four
kind-3 parameter flags too — `--eos quark --B14 140` builds the *preset* bag star and prints a
NOTE that `--B14` is ignored, which matters because it is an easy thing to type, since kind 0 is
also a bag model:

```
[star] NOTE: --Rkm is not used by --eos pp and is ignored
[star] NOTE: --rho0-cgs is not used by --eos pp and is ignored
[star] NOTE: --preset is not used by --eos pp and is ignored
```


**Choosing t_rad and t_f when you change the geometry.** The preset values are Table-1
numbers tied to that run's (M_BH, r_i); change either and they are no longer right. They
follow a rule, constant to four significant figures across all six Table-1 runs: t_rad is a
fixed fraction of the point-mass inspiral time from the initial separation,

```
t_insp = (5/256) r_i^4 / (mu M_tot^2),   mu = M_fl M_BH / M_tot,  M_tot = M_fl + M_BH

              t_rad / t_insp     t_f / t_rad
r_i = 3.5 R      0.2316            1.779      (the q ~ 0.5 runs A50, B50, C50)
r_i = 5.0 R      0.2033            1.536      (the q ~ 0.3 runs A30, B30, C30)
```

Worked example — SLy 1.4 M_sun with a 3 M_sun BH (q = 0.467, so the 3.5 R convention),
R = R_TOV = 11.71 km = 7.9275 code:

```
r_i    = 3.5 x 7.9275 = 27.75 code      (--sep-mult 27.75/40.6332 = 0.683 on NS30)
t_insp = (5/256) x 27.75^4 / (0.9545 x 4.4^2) = 626
t_rad  = 0.2316 x 626 = 145             (--trad 145)
```

Do **not** apply the t_f rule blindly. It is calibrated on the quark runs, where the star is
swallowed whole and there is nothing to wait for afterwards; NS30 deliberately uses t_f = 400
rather than the 184 the rule would give, "long enough for disc/tail to develop" (SPEC §9).
Since a run stops as soon as all fluid is accreted, a generous `--tmax` costs nothing when the
star is swallowed and saves the run when it disrupts.

Interactions: `--tov-match --eos poly` is a hard error (for polytropes pass the TOV radius by hand
via `--Rkm` — that *is* the polytrope TOV matching, see §6). If `--M` exceeds the TOV maximum mass
— for the chosen ρ₀ (quark), the chosen fit (pp), or the chosen parameter set (qm) — `--tov-match`
errors out (§9.3, §9.3b). For `--eos qm` the buildable range with `--tov-match` runs from
**0.01 M☉** (a 2.6 km object; self-bound matter has no lower limit, §6c) up to the preset's TOV
M_max in §4.4, and `--allow-unstable-sqm` gates the *upper* end of the parameter space rather than
the mass (§9.10).

### 4.2 `sph_newtonian merge`

| flag | default | meaning / valid values |
|---|---|---|
| `--run <name>` | *(required)* | run preset: `A50 A30 B50 B30 C50 C30 NS30`. Supplies M_BH (overridable via `--mbh`), r_i, t_rad, t_f (table below). Also accepts `custom`, which supplies **nothing** — you pass `--mbh`, `--tmax` and either `--auto-geom` or `--ri`+`--trad` yourself |
| `--auto-geom` | off | derive r_i **and** t_rad from the star's radius, the actual masses and the Table-1 scaling rule (SPEC §7). Use whenever `--mbh` or the star differs from the preset. Mutually exclusive with `--ri`/`--sep-mult`/`--trad` |
| `--ri <code>` | preset | initial separation set explicitly (instead of `--sep-mult`); a hard error together with `--sep-mult` |
| `--mbh <Msun>` | *(preset)* | override the preset BH mass (must be > 0). Preset t_rad/t_f become approximate for custom masses (code prints a note; logged as `mbh_override` in run_info) |
| `--trad <code>` | *(preset)* | override the preset radiation-reaction switch-off time (must be >= 0; use `--norad` to disable the drag entirely). Logged as `t_rad` / `t_rad_preset` / `trad_override` in run_info. **You need this whenever you change `--mbh` or `--sep-mult`** — see the scaling rule below |
| `--star <file>` | *(required)* | star file from `sph_newtonian star` (v2 or v3 snapshot). EOS comes from `<file>.json`; without a sidecar, quark runs fall back to the preset ρ₀ with a warning, poly runs error (K unknown) |
| `--outdir <dir>` | *(required)* | output directory (created if missing) |
| `--pot pw\|kl` | `pw` | Paczyński–Wiita Φ=−M/(s−r_g), or sign-corrected Kluźniak–Lee Φ=−(M/3r_g)(e^{3r_g/s}−1) |
| `--racc <mult>` | `1.5` | absorbing-boundary radius in multiples of r_g = 2 M_BH; tested range 1.05–2.0 |
| `--alpha <f>` / `--beta <f>` | `1` / `2` | Monaghan–Gingold viscosity coefficients (`--visc const` only; ignored under `--visc td`) |
| `--sep-mult <f>` | `1.0` | multiplies the preset initial separation r_i |
| `--norad` | off | disable gravitational radiation reaction |
| `--noacc` | off | disable the absorbing boundary (conservation control; beware the dt abort, §7.11) |
| `--tmax <code>` | preset t_f | must be > 0. The run integrates to `tmax` **or, while accretion is on and fluid survives, up to a hard cap of 2×tmax** (§7.12) |
| `--cold` | off | disable the thermal track: exact pre-thermal code path (v2 snapshots, base diag columns, byte-identical regression) |
| `--gammath <f>` | `1.75` | thermal Γ_th in P = P_cold + (Γ_th−1)ρu_th; must be > 1 (validated even with `--cold`, where it is unused) |
| `--visc const\|td` | `const` | fixed α/β viscosity, or Morris–Monaghan (1997) time-dependent per-particle α_i with β_i = 2α_i |
| `--alphamin` / `--alphamax` | `0.1` / `1.5` | α_i floor/ceiling for `--visc td`; requires 0 ≤ min ≤ max (validated even under `--visc const`) |
| `--balsara` | off | Balsara shear switch multiplying Π_ij by (f_i+f_j)/2; combines with either viscosity scheme |
| `--cond <alpha_u>` | `0` (off) | Price (2008) artificial conductivity in the energy equation; must be ≥ 0; **requires the thermal track** — combining a positive value with `--cold` is a hard error |
| `--threads <N>` | `0` | as in star mode |

### 4.2b `sph_newtonian binary` — two stars, no black hole

Merges two fluid stars (QS–QS, NS–NS, or a mixed pair). Unlike `merge`, this mode carries
no reproduction obligation, so its defaults are the modern ones.

| flag | default | meaning / valid values |
|---|---|---|
| `--star0 <file>` | *(required)* | first star, as built by `sph_newtonian star` |
| `--star1 <file>` | *(required)* | second star; may be the same file, or a different EOS |
| `--outdir <dir>` | *(required)* | output directory (created if missing) |
| `--ri-frac <f>` | `2.0` | initial separation as a multiple of the contact separation (R99₀+R99₁). Must exceed 1 |
| `--ri <code>` | derived | initial separation set explicitly. **Overrides `--ri-frac`** — precedence, not exclusion; a NOTE says so, and `run_info.json` records the *effective* `ri_frac = r_i/contact` so the file cannot contradict itself. Must exceed the contact separation. (Merge makes the analogous `--ri` + `--sep-mult` combination a hard error instead) |
| `--trad <code>` | derived | radiation-reaction timescale. Default is `t_insp·(1−(r_c/r_i)⁴)`, i.e. the drag time to reach contact — **0.9375·t_insp** at the default `--ri-frac 2.0`. The BH-case fractions of §4.1 (0.2316/0.2033) deliberately do *not* transfer: applied here they switch the drag off a quarter of the way in and leave the pair orbiting forever |
| `--tmax <code>` | derived | end time. Default is `t_rad + 2·P_orb`, which at the defaults is **~4000 code units** — twenty times the short examples below. Unlike merge there is no 2× cap and no early stop |
| `--visc td\|const` | `td` | **defaults to `td`**, unlike merge mode |
| `--alphamin` / `--alphamax` | `0.1` / `1.5` | α_i floor/ceiling for `--visc td`; requires 0 ≤ min ≤ max |
| `--alpha` / `--beta` | `1` / `2` | constant-viscosity coefficients, used by `--visc const` |
| `--no-balsara` | off | Balsara is **on** by default here; this turns it off |
| `--cond <a_u>` | `0` | artificial conductivity; recommended for thermal runs, required in spirit for mixed pairs. Must be ≥ 0, and a positive value with `--cold` is a hard error |
| `--gammath <f>` | `1.75` | Γ_th; must exceed 1 |
| `--gammath-b <f>` | `= --gammath` | Γ_th for species 1. **Only has effect on a two-material pair**: it is read inside the mixed-EOS branch of the force loop, so on an identical pair (including `--star0 X --star1 X`) every particle uses `--gammath` and this is silently inert. A value ≤ 1 is also silently ignored, where `--gammath ≤ 1` is a hard error |
| `--cold` | off | disable the thermal track |
| `--norad` | off | disable radiation reaction |
| `--no-burning` | off | switch strange-matter conversion **off**. Only meaningful when the pair can convert; prints a loud acknowledgment that the run is a literature-comparison configuration (§6g, SPEC §24.7) |
| `--burn-speed <v>` | `defl` | conversion front speed: `defl` (= 1000 km/s), `det` (= local sound speed of the burnt material, a detonation proxy), `contact` (naive kernel rule — **superluminal**, see §6g), or a number in **km/s**. This is the dominant uncertainty of the result |
| `--burn-match p\|nb` | `p` | matching across the front: `p` = constant pressure (deflagration), `nb` = constant baryon density (a detonation *proxy*, not Chapman–Jouguet). They give different releases; pick one, do not average |
| `--burn-mN <MeV>` | `939.56542052` | mass per baryon assumed for the rest-mass-density side, i.e. the m_B of `rho = m_B n_B`. A ~0.1% knob on E/A\|nuclear |
| `--burn-rho-cgs <g/cc>` | *(from the EOS)* | override the conversion threshold. **Diagnostic knob only** — the default is the EOS's own neutron-drip boundary `ppB[1]` and there is no physical reason to change it |
| `--allow-unstable-sqm` | off | bypass the Witten gate (E/A ≥ 930 MeV for the product species). Same flag and same meaning as in star mode |
| `--threads <N>` | `0` | as in star mode |

Geometry is measured from the particles (R99), not from the sidecar's nominal radius, so a
relaxed star's actual extent sets contact. Radiation reaction drives the two stellar COMs
and switches off at contact.

> **Checking that `--visc td` is live.** `diag.csv` carries `alpha_mean`/`alpha_max` under
> `--visc td`: α starts at `--alphamin` and rises where the flow converges (measured on a
> 1.4+1.4 M☉ QS–QS merger: α_mean 0.100 → 0.184, α_max → 1.28 at the shock).

There is **no `--auto-geom` here, and none is needed**: this mode always derives its geometry.
r_i comes from `--ri-frac` × the *measured* contact separation, and t_rad from the drag time to
reach it, so there is no preset to deviate from and nothing for the flag to switch on. Passing it
anyway prints a NOTE, as do the other merge-only flags a reader plausibly reaches for
(`--sep-mult`, `--noacc`, `--racc`, `--mbh`, `--pot`, `--run`, `--star`, and `--balsara`, which is
the wrong direction here — Balsara is on by default and `--no-balsara` turns it off).

**Unequal masses work**, with two constraints worth knowing before you start.

*The PARTICLE masses must match to 1%, not the star masses.* SPH estimates ρ as Σ mⱼW with
an h that targets a neighbour *count*, so a particle-mass contrast biases ρ/P/cs exactly at
the contact interface. This is a hard check. The HCP lattice is quantised, so you cannot
dial it in directly — build the lighter star, read its actual N, then set the heavier one's
`--n = round(N₀ × M₁/M₀)`. It is a two-pass workflow; the abort message does the arithmetic
for you:

```
sph_newtonian star --eos qm --M 1.0 --tov-match --n 900  --out qs10.bin     # -> N = 901
sph_newtonian star --eos qm --M 1.8 --tov-match --n 1622 --out qs18.bin     # 1622 = 901 x 1.8
sph_newtonian binary --star0 qs10.bin --star1 qs18.bin --ri-frac 1.35 --tmax 400 --outdir runs/q
```

`--n 1600` for the second star looks natural and fails: it gives a 1.16% mismatch.

*`--tov-match` on an unequal-mass pair gives you two different materials.* B is rescaled per
target mass, so the two stars end up with different bag constants — for 1.0 + 1.8 M☉,
B^(1/4) = 135.85 vs 137.79, hence E/A = 791.74 vs 804.59 MeV. Both are stable, but they are
not the same matter, and under Witten's hypothesis the lower-E/A species converts the other
at the interface — which is **modelled** (SPEC §24.7): the pair burns by
default, at ~12 MeV/baryon, and `--no-burning` opts out (§6g(f)). For a single-material
unequal-mass pair, build both stars **without** `--tov-match`.

> `merged: 1` in run_info.json means **contact**, not coalescence — it latches when the two
> COMs first come within R99₀+R99₁. In the 1.0+1.8 run contact was at t=135 while the
> separation was still oscillating at t=400. Remnant physics needs several thousand code
> units, not 400.

```
sph_newtonian star --eos qm --M 1.4 --tov-match --n 20000 --out runs/qs14.bin
sph_newtonian binary --star0 runs/qs14.bin --star1 runs/qs14.bin --ri-frac 1.35 \
           --tmax 400 --outdir runs/QSQS
python analysis/make_movie_views2.py --run runs/QSQS --single polar --range-dex 0.3
```

Snapshots are format **v4** (v5 when the baryon ledger is live, §7.19): they carry a per-particle
material tag (`spec`) and star index
(`star`), and `snap_0000` is written at t = 0. The analysis suite dispatches the temperature
law per material, so a mixed pair is rendered with each side's own physics rather than one
star's EOS applied to both.

> **Scale note for self-bound stars.** A quark star is nearly incompressible: surface to
> centre is only ~0.1 dex, so the movie's 4-dex default `--range-dex` paints the whole star
> one saturated colour. Use `--range-dex 0.3`.

### 4.3 `sph_newtonian testorbit`

| flag | default | meaning |
|---|---|---|
| `--pot pw\|kl` | `pw` | potential to test |
| `--mbh <M>` | `6.6667` | BH mass (code units); r_g = 2M |
| `--r0 <code>` | *(required)* | initial radius; must exceed r_g |
| `--vphi-frac <f>` | `1.0` | tangential speed as a fraction of v_circ (use e.g. 0.9999 to seed an epicycle for κ measurement, 0.999 to trigger the sub-ISCO instability) |
| `--tmax <code>` | `2000` | integration time |
| `--dt <code>` | `P_theory/200000` | leapfrog step |

Prints circular speed, theoretical vs measured Ω and κ, energy conservation, apsides, and the plunge
time if the particle crosses 1.02 r_g. Two verified examples (each a few seconds):

```powershell
.\sph_newtonian.exe testorbit --pot pw --mbh 6.6667 --r0 42.66688 --tmax 4700
```
```
[testorbit] pot=PW M=6.6667 r_g=13.3334  r0=42.6669 (3.2 r_g)
...
[testorbit] r range: [42.66688, 42.66688]  excursion (rmax-rmin)/r0 = 5.438e-09
[testorbit] measured Omega = 0.013475548  (theory 0.013475548, err 5.20e-09)
```
```powershell
.\sph_newtonian.exe testorbit --pot kl --mbh 6.6667 --r0 53.3336 --vphi-frac 0.9999 --tmax 5000
```
```
[testorbit] theory: Omega=0.0096452733  P=651.426  kappa^2=2.32578e-05  kappa=0.0048226366  kappa/Omega=0.500000
...
[testorbit] measured kappa = 0.0048240758  kappa/Omega = 0.499371  (theory 0.500000, err 1.26e-03)
```

(κ/Ω = √(1−3r_g/r) = 0.5 at 4 r_g — the Schwarzschild epicyclic ratio the KL potential is built
to reproduce.)

### 4.4 Presets (compiled into the binary)

Star presets (`STAR_PRESETS`): the paper's three quark stars, masses = TOV maximum masses per ρ₀.

| preset | ρ₀ (code) | ρ₀ (g/cc) | M (M_sun) | nominal R (km) |
|---|---|---|---|---|
| A | 1.18494e-3 | 7.318e14 | 1.5 | 9 |
| B | 6.66467e-4 | 4.116e14 | 2.0 | 12 |
| C | 4.26500e-4 | 2.634e14 | 2.5 | 15 |

Interacting-quark-matter presets (`QM_PRESETS`, selected with `--qm`; §6c). M_max and E/A are
measured with this code, not quoted — E/A is the *as-specified* value, before any `--tov-match`
rescaling of B, and all four are below the 930 MeV Witten threshold:

| preset | B^(1/4) [MeV] | a₄ | Δ [MeV] | m_s [MeV] | TOV M_max [M☉] | E/A [MeV] | note |
|---|---|---|---|---|---|---|---|
| `ABPR` | 135 | 0.7 | 80 | 100 | 2.576 | 786.1 | default; arXiv:2010.01509 reference set (published M_max 2.58) |
| `free` | 145 | 1.0 | 0 | 0 | 2.005 | 828.5 | reduces **exactly** to `--eos quark`; the regression check |
| `cfl90` | 138 | 0.7 | 90 | 100 | 2.561 | 782.9 | stronger colour-superconducting pairing |
| `ms150` | 135 | 0.7 | 80 | 150 | 2.365 | 831.6 | heavier strange quark |

Note (SPEC §3): the relaxed *Newtonian* star is ~4.5% larger than the nominal radius (star B:
12.54 km, not 12). Validation is against the code's own ODE profile, never against 9/12/15 km.

Run presets (`RUN_PRESETS`): q = M_SS/M_BH; r_i = 3.5 R_nom (q=0.5 runs) or 5.0 R_nom (q=0.3 runs);
t_rad/t_f are the paper's Table-1 times in code units.

| run | star | M_SS | M_BH | q | r_i (code) | t_rad | t_f | EOS |
|---|---|---|---|---|---|---|---|---|
| A50 | A | 1.5 | 3.0 | 0.5 | 21.3324 | 46.208 | 82.204 | quark |
| A30 | A | 1.5 | 5.0 | 0.3 | 30.4749 | 70.186 | 107.826 | quark |
| B50 | B | 2.0 | 4.0 | 0.5 | 28.4432 | 61.679 | 109.776 | quark |
| B30 | B | 2.0 | 6.6667 | 0.3 | 40.6332 | 93.655 | 143.905 | quark |
| C50 | C | 2.5 | 5.0 | 0.5 | 35.5540 | 77.150 | 137.143 | quark |
| C30 | C | 2.5 | 8.3333 | 0.3 | 50.7915 | 117.146 | 179.941 | quark |
| NS30 | (poly) | 1.4 | 4.6667 | 0.3 | 40.6332 | 120.0 | 400.0 | poly |
| `custom` | — | — | — | — | — | — | — | requires a sidecar |

`custom` is a pseudo-preset whose fields are all zero: it supplies **nothing**. It demands
`--mbh` *and* `--tmax` *and* either `--auto-geom` or both `--ri` and `--trad`. In exchange it
skips the >3% M_SS mismatch warning and the "overrides preset" NOTEs, which would only be noise
when there is no preset to override. Use it when you pick the masses, q and EOS yourself, so a
Table-1 label would be a fiction. Because it is flagged as a non-quark preset internally, the
star **must** have a `.json` sidecar.

The preset supplies **only** M_BH, r_i, t_rad, t_f and a nominal M_SS (used for a >3% mass-mismatch
warning). The actual fluid mass, radius and EOS always come from the star file + sidecar.

There is no dedicated run preset for a piecewise-polytrope star: pass one with `--star` and
reuse whichever geometry you want (`NS30` is the natural choice for a 1.4 M_sun NS). Merge
mode reads the EOS from the sidecar, so the star's own EOS is always what is simulated.

Piecewise-polytrope fits (`PP_PRESETS`, Read et al. 2009 Table III) — 34 names, selected with
`--pp`. Each is four numbers (log₁₀ p₁ in dyn/cm², Γ₁, Γ₂, Γ₃); the crust is fixed and shared:

```
PAL6  SLy   AP1   AP2   AP3   AP4   FPS   WFF1  WFF2  WFF3  BBB2  BPAL12
ENG   MPA1  MS1   MS2   MS1b  PS    GS1   GS2   BGN1H1  GNH3
H1    H2    H3    H4    H5    H6    H7    PCL2  ALF1  ALF2  ALF3  ALF4
```

`--pp` accepts one more name, `SFHoHD`. It is not from Table III: it is a four-parameter fit to
the tabulated SFHo+HD hadronic EOS (hyperons and deltas), made on TOV observables rather than on
p(ρ) (table M_max = 1.583 M_sun, which the fit reproduces to −0.14%). The rankings below cover the
34 Table-III fits only.

`SLy` is the default and the usual choice for a standard NS. "Stiff" and "soft" split two
ways and the fits do not rank the same on both, so pick by the axis you care about:

- **highest maximum mass** — `MS1` 2.752, `MS1b` 2.747, `MPA1` 2.457, `AP3` 2.366 M_sun
- **lowest maximum mass** — `BPAL12` 1.449, `PAL6` 1.470, `PCL2` 1.470, `ALF3` 1.472 M_sun
- **largest R₁.₄** — `PS` 16.05, `MS1` 14.93, `MS1b` 14.54, `GNH3` 14.16 km
- **smallest R₁.₄** — `AP1` 9.19, `ALF1` 9.87, `AP2` 10.02, `BPAL12` 10.09 km

Note `PS`: the largest radius in the set but a modest M_max of 1.728, so it is not "the
stiffest" in any single sense. All 34 are verified to build. Values above are Table III's
FIT values (§6b d), not its tabulated-EOS column. See §6b.

### 4.5 Analysis suite CLI

All scripts run from the project root; run directories are passed with `--run` (only
`temperature.py` takes a positional target).

| tool | invocation | output |
|---|---|---|
| `plot_frames.py` | `python analysis\plot_frames.py --run <dir> [--auto N \| --times ms,ms,...] [--grid 512] [--rho0 <code>] [--out f.png] [--dpi 150]` | `<dir>\frames.png` — Fig.-1-style mid-plane density contours (0.25 dex spacing, bold contour at ρ₀, BH disk to scale) |
| `plot_gw.py` | `python analysis\plot_gw.py --run <dir> [--out f.png] [--dpi 150]` | `<dir>\gw.png` — A_plus = h₊D and A_cross vs t(ms), t_rad and last-accretion markers |
| `plot_accretion.py` | `python analysis\plot_accretion.py --run <dir> [--out f.png] [--dpi 150]` | `<dir>\accretion.png` — M_BH, M_fluid, N_alive, separation vs t |
| `verify_run.py` | `python analysis\verify_run.py --run <dir> [--indent N]` | JSON verdict: completeness, disc/unbound mass, GW shutoff sharpness, SPEC §15 checks |
| `ejecta.py` | `python analysis\ejecta.py --run <dir> [--history K] [--json] [--indent N]` | mass budget of what does **not** fall in, split into **bound disc** and **unbound ejecta** (disjoint, unlike `verify_run.py`'s `disc_mass`), + v_inf, criterion systematic, quantization and plateau checks. See §6d |
| `verify_structure.py` | `python analysis\verify_structure.py --star <file> --preset A\|B\|C [--params f.json] [--out f.png] [--dpi 150]` | JSON + plot: relaxed star vs ODE profile |
| `temperature.py` | `python analysis\temperature.py <dir\|snap.bin> [--per-snap] [--material quark\|poly] [--rho0 ...] [--gammath ...]`; also `--selftest` | peak effective T report (bulk + all-particle). For `--eos pp` runs the star sidecar is **required** (the 7-segment table cannot be passed on the command line) and `--material` is refused rather than silently overriding it |
| `to_vtk.py` | `python analysis\to_vtk.py --run <dir> [--every K] [--unbound] [--grid N] [--span km] [--units km\|code] [--no-temp] [--out <dir>]` | `<dir>\vtk\` — VTK XML time series for **interactive 3D in ParaView / VisIt**: `particles.pvd`, `bh.pvd`, optional `grid.pvd`, plus a per-run `README.txt` recipe. See §6e |
| `make_movie_views2.py` | `python analysis\make_movie_views2.py --run <dir> [--mode proj\|slice\|column] [--single VIEW[:ZOOM]] [--by-material] [--edge equatorial\|transverse] [--span km] [--wide-span km] [--every K] [--fps 15] [--hold 15] [--grid 320] [--range-dex 4] [--wide-range-dex 7] [--alpha-dex 6] [--cmap magma] [--rho0 <code>] [--no-masses] [--baryons \| --no-baryons] [--remnant-radius km] [--jobs N] [--check-prefilter] [--dpi 110] [--out f.mp4]` | `<dir>\movie_views_<mode>.mp4` — one MP4: **polar and equatorial views at two zoom levels** plus a per-frame **mass budget** strip: fate (M_BH, accreted, bound, unbound ejecta) on row 1 and provenance/composition (per progenitor star, per material) on row 2. `--by-material` colours all four panels by material. See §6f and [`MANUAL_MOVIES.md`](MANUAL_MOVIES.md) |

`--single VIEW[:ZOOM]` renders one of the four panels instead of the grid — `polar`, `equatorial`
or `transverse`, with `:close` (the default) or `:wide` — on the same fixed scales and with the
same strip; its default output is `<dir>\movie_<view>_<zoom>_<mode>.mp4`. `--range-dex` sets how
many decades below the peak the colour scale of the close panels spans; self-bound stars (`quark`,
`qm`) cover only ~0.1 dex and need about `0.3`. `--by-material` colours the frame by the v4
per-particle material tag — **quark/strange matter blue, nuclear matter orange/amber**, chosen
from each star's EOS kind rather than from the tag order; see §6h. On a merge run the strip shows
`M_BH` and the accreted mass and the panels draw the absorbing boundary; a binary run has no hole,
so both are absent (§6f). There is no temperature movie: the thermal history of a run comes from
`temperature.py` and `diag.csv`.

`analysis/reader.py` is a library, not a CLI: `read_snapshot`, `read_run_info`, `run_rho0`,
and the unit conversions. `analysis/_synth.py` fabricates a synthetic run directory for unit
testing the analysis tools without the C++ code; it is **not part of the science pipeline**.
`temperature.py` also exposes `load_run_eos_pair(rundir)`, `snapshot_Teff_multi(snap, eoslist,
gthlist)` and `qm_surface_rho_code(eos)` for binary (v4) runs, where the two stars may be
different materials and the temperature law must be dispatched per species.

Dependencies (verified working versions): numpy 2.4.6, matplotlib 3.11.1; scipy 1.18.0 for
`temperature.py --selftest`; imageio 2.37.4 + imageio-ffmpeg 0.6.0 for `make_movie_views2.py`.

---

## 5. Worked example A — a custom quark star into a BH, end to end

Goal: build a **non-preset** TOV-matched quark star (ρ₀ = 5.0e14 g/cc, M = 1.8 M_sun), merge it with
custom dissipation/boundary/potential settings, verify, and analyze. Demo resolution N=2000
throughout; scale `--n` up to 17256 for production.

### (a) Build the star

```powershell
.\sph_newtonian.exe star --eos quark --rho0-cgs 5.0e14 --M 1.8 --tov-match --n 2000 --out runs\manual_star_Q18.bin
```

Output (2.8 s wall):

```
[star] TOV(rho0_phys=0.000809608): eps_c=0.0030826629 (theta_c=3.80760)  M_grav=1.8  R_TOV=6.86297 code = 10.134 km
[star] Newtonian refit: theta_c=1.568256  rho0_eff=0.0011144352 (rho0_eff/rho0_phys=1.37651)
[star]   refit check: M=1.8 (target 1.8, err 7.72e-13)  R=6.86297 (R_TOV 6.86297, err 5.12e-13)
[star] quark EOS: rho0=0.00111444  M_target=1.8 Msun  (preset A, TOV-matched)
[star] ODE model: rho_c=0.0017477196  theta_c=1.568256  R=6.86297 code = 10.134 km  M=1.8
[star] HCP lattice: d=0.980425  N=1985 (target 2000, -0.75% off)
[star] relaxing: tau=6.7  t_end=134 code
...
[star] VALIDATION: rho_c SPH=0.00175446 vs ODE=0.00174772  (err +0.39%)
[star]             R SPH(max r)=6.1042 vs ODE=6.863 code (err -11.06%);  R_ODE=10.13 km
[star]             surface kernel h=1.193 code = 1762 m  (2h=3524 m)
[star] wall 2.8 s, 495 steps
```

Reading this: the TOV solver found R_TOV = 10.134 km for a 1.8 M_sun star at this surface density;
the Newtonian refit then raised the surface density by ×1.377 so the *Newtonian* equilibrium
reproduces exactly that (M, R). The banner still says "preset A" because `--preset` defaults to A —
with `--rho0-cgs`, `--M` and `--tov-match` all given, no preset value is actually used. The −11% "R
SPH(max r)" is the documented estimator floor at low N (particle *centers* sit ~half a surface
spacing inside the true boundary; −5.2% at 17k, REPORT §5 T4) — the ρ_c error is the meaningful
figure. Inspect the sidecar:

```powershell
Get-Content runs\manual_star_Q18.bin.json
```
```
{
  "eos": "quark",
  "rho0": 0.00111443520551,
  "K": 0,
  "gamma": 3,
  "M": 1.8,
  "M_ode": 1.8,
  "R_ode": 6.86297181435,
  "rhoc_ode": 0.00174771960956,
  "rhoc_sph": 0.00175446216447,
  "rhoc_err_pct": 0.3858,
  "Rnom_km": 10.134,
  "N": 1985,
  "h_surface": 1.19325,
  "tov_matched": 1,
  "rho0_phys": 0.000809607976994,
  "rho0_eff": 0.00111443520551,
  "R_tov_km": 10.134036,
  "M_grav": 1.8
}
```

Every field:

- **eos** — `"quark"` or `"poly"`; tells `merge` which EOS branch to use.
- **rho0** — the surface density (code units) the *dynamics* uses; `merge` reads this key. For a
  TOV-matched star this is ρ₀_eff, not the physical value.
- **K**, **gamma** — polytrope constant and exponent. These are the *single*-polytrope fields:
  they are 0 and 3 (unused defaults) for quark stars AND for piecewise-polytrope stars, whose
  segments live in the `pp_` keys below. Do not read them for `--eos pp`.
- **M** — target gravitational mass (M_sun).
- **M_ode**, **R_ode**, **rhoc_ode** — mass, surface radius (code) and central density of the
  hydrostatic ODE model actually solved (with `rho0` above).
- **rhoc_sph**, **rhoc_err_pct** — relaxed SPH central (max) density and its % error vs the ODE.
- **Rnom_km** — nominal radius used for the relaxation timescale τ = 0.5·√(R³/GM): the Table-1
  radius normally, R_TOV (km) when TOV-matched, `--Rkm` for polytropes.
- **N** — achieved particle count; **h_surface** — mean smoothing length of the outermost 5% of
  particles (code units).
- **pp_ keys** (piecewise polytrope only) — `pp_name`, `pp_log10p1`, `pp_gamma1..3` and
  `pp_lambda` are **authoritative**: merge mode rebuilds the whole segment table from exactly
  these five numbers, written at `%.17g` so the round-trip is exact. `pp_lambda` is 1 for a
  star built without `--tov-match`. The derived table (`pp_nseg`, `pp_K0..6`, `pp_G0..6`,
  `pp_A0..6`, `pp_B0..5`) is written too, for analysis and inspection —
  `analysis/temperature.py` reads it rather than re-deriving it, so the two implementations
  cannot drift. For `--eos pp` the quark-only `rho0_phys`/`rho0_eff` are **not** written:
  zeros there would read as real values.
- **tov_matched** — 1 if `--tov-match` was used; the next four keys appear only then:
- **rho0_phys** vs **rho0_eff** — ρ₀_phys is the *physical* bag-model surface density you asked
  for (`--rho0-cgs` converted to code units, or the preset value); ρ₀_eff is the rescaled value
  such that the Newtonian equilibrium reproduces (M, R_TOV). The star, its relaxation, the merge
  dynamics, the P=0 surface and the contour reference all use ρ₀_eff (= the top-level `rho0`);
  ρ₀_phys is retained as metadata only — e.g. `temperature.py`'s μ_q uses the code `rho0` it is
  given, so quote it as an *effective* model. This is a matching device (SPEC §18): compactness
  comes out GR-correct, the EOS normalization is deliberately shifted.
- **R_tov_km** — the TOV radius at (M, ρ₀_phys); **M_grav** — the TOV gravitational mass achieved
  by the shooting (= M to solver tolerance).

### (b) Merge it with custom parameters

The BH mass is settable with **`--mbh <Msun>`**, so an
arbitrary mass ratio q = M_star/M_BH is one flag away: e.g. `--mbh 6.0` with our 1.8 M_sun
star gives exactly q = 0.3. The preset still supplies r_i, t_rad, t_f — NOTE: t_rad/t_f are
Table-1 values, so for a custom BH mass they are approximate (the code prints a note;
run_info records `M_BH_preset` and `mbh_override` alongside the actual `M_BH_initial`).
This example keeps the preset M_BH = 6.6667, which with a 1.8 M_sun star gives q = 0.27 and
a >3% star/preset mass-mismatch warning. We exercise
the full custom surface: thermal default with Γ_th = 1.6, time-dependent viscosity +
Balsara switch, deeper absorbing boundary at 1.2 r_g, KL potential, shortened t_f:

```powershell
.\sph_newtonian.exe merge --run B30 --star runs\manual_star_Q18.bin --visc td --balsara --gammath 1.6 --racc 1.2 --pot kl --tmax 120 --outdir runs\manual_Q18_kl
```

Output (2.3 s wall):

```
[merge] WARNING: star mass 1.8 differs from preset M_SS=2 by >3%
[merge] P_total at t=0: pre-fold (5.462e-14) -> (0.000e+00, 5.791e-17, 0.000e+00)  [scale 5.75]
[merge] run B30: pot=kl  M_BH=6.6667  M_fl=1.8  r_i=40.633  Omega0=0.0167208  P_orb=375.8
[merge] t_rad=93.66  tmax=120  racc=1.2 r_g  rad=1 acc=1  N=1985
[merge] thermal ON: Gamma_th=1.6  (u <- u_cold(rho) after one density pass)
[merge] dissipation: visc=td  balsara ON  (alpha_min=0.1 alpha_max=1.5)
[merge] thermal init: E_int(0) = sum m u_cold(recomputed rho) = 0.0138  (u_th(0)=0)
[merge] t=  66.255 step=   200 N=  1985 M_BH=6.6667  (0.007 s/step)
[merge] t= 112.525 step=   400 N=   131 M_BH=8.3479  (0.006 s/step)
[merge] done: t=120  N=0  M_BH=8.4667  S_z=19.2777  steps=433  wall=2.3 s (0.005 s/step)
[merge] thermal: E_int_accreted=0.0082568  E_uclamp=0.00326627  u clamps 63754 / 1279899 kicks (4.981%)
[merge] all fluid accreted at t=119.3 code = 0.5876 ms
```

The banner is your parameter receipt — check it, since typo'd flags are ignored silently. The
WARNING is expected and informational (q = 0.27 run). The momentum line must show P_total folded to
< 1e-12 of the orbital momentum scale (it is asserted).

### (c) Verify

```powershell
python analysis\verify_run.py --run runs\manual_Q18_kl
```
```
{
  "run": "B30",
  ...
  "potential": "kl",
  "racc_mult_rg": 1.2,
  "M_BH_final": 8.4667,
  "M_fluid_initial": 1.8,
  "accretion_completeness": 0.9999999999999999,
  "n_accretion_events": 1985,
  "t_last_accretion_code": 119.287736531,
  "final_N_alive": 0,
  "surviving_mass": 0.0,
  "disc_mass": 0.0,
  "unbound_mass": 0.0,
  "n_unbound": 0,
  "gw_shutoff": {
    "ratio": 4.679432884453719e-30,
    "max_before": 1.6770198,
    ...
  },
  "checks": {
    "a_completeness_ge_0.999": true,
    "b_zero_survivors": true,
    "d_shutoff_drop_gt_10x": true,
    "c_complete_before_1.2_tf": true
  }
}
```

The four `checks` map to the SPEC §15 acceptance criteria (completeness ≥ 99.9%, zero survivors,
GW amplitude drop > 10× within 0.05 ms of last accretion, completion < 1.2 t_f). A compact TOV star
into a KL potential: swallowed whole, shutoff ratio ~1e-30 (the waveform terminates numerically
dead), all pass.

### (d) Analyze

```powershell
python analysis\plot_frames.py --run runs\manual_Q18_kl --auto 6 --rho0 0.00111443520551
python analysis\plot_gw.py --run runs\manual_Q18_kl
python analysis\plot_accretion.py --run runs\manual_Q18_kl
python analysis\temperature.py runs\manual_Q18_kl
python analysis\make_movie_views2.py --run runs\manual_Q18_kl
```

**`--rho0` is required knowledge for custom stars:** `plot_frames.py` infers the bold-contour ρ₀
from `run_info.json` or the *run-name letter* ("B30" → preset B). For a custom star that guess is
wrong — pass the sidecar's `rho0` value explicitly (here 0.00111443520551). `temperature.py`
does read the star sidecar via `run_info.json`'s `star_file` path (relative to the
project root), so it gets the right EOS automatically. The ρ₀ contour of
`make_movie_views2.py --mode slice` is inferred the same way as in `plot_frames.py` and takes the
same `--rho0`.

`temperature.py` output:

```
all-particle peak effective T = 19.7129 MeV at t = 78.000 code (0.3842 ms), snapshot snap_0039.bin
  particle id 674: r_BH = 25.055 code = 1.823 r_g, rho = 7.669e+14 g/cc, u = 2.0583e-02 c^2
bulk-matter (rho >= rho0) peak effective T = 19.7129 MeV at t = 78.000 code (0.3842 ms), snapshot snap_0039.bin
  particle id 674: r_BH = 25.055 code = 1.823 r_g, rho = 7.669e+14 g/cc, u = 2.0583e-02 c^2
```

Two peaks are always reported: the **bulk-matter peak** restricted to ρ ≥ ρ₀ (physically meaningful
quark matter) and the **all-particle peak**, which can sit on a stripped sub-ρ₀ "droplet" where the
clamped-μ convention governs it (SPEC §17). Here they coincide (the hottest particle is bulk matter
falling through 1.8 r_g). For quark matter T comes from the degenerate relation ε_th = a_q T²
(a_q derivation + Fermi-Dirac unit test: `python analysis\temperature.py --selftest`, 3/3 PASS);
for poly/hadronic matter T = (Γ_th−1) u_th m_n c². Always label plots *effective* T.

`make_movie_views2.py` writes `runs\manual_Q18_kl\movie_views_proj.mp4`: face-on and edge-on
density views at two zoom levels, with the mass budget in a strip underneath (§6f).

### (e) What to look for

- **frames.png** — the star should distort, form a brief tidal stream, and vanish into the black
  disk with *no surviving contour* in the last panel. Bold contour = stellar surface ρ₀ (ρ₀_eff
  here); thin contours below it are stripped-debris levels (factors of 1.78).
- **gw.png** — inspiral chirp in A_plus/A_cross growing until t_rad / plunge, then **abrupt**
  shutoff at last accretion (the dotted marker). Any post-shutoff ringing means surviving fluid.
- **accretion.png** — M_BH staircase to M_BH,0 + M_star; N_alive to 0; separation decaying smoothly
  then plunging. A plateau in M_fluid + surviving N would be a disc (see NS30).
- **temperature.py** — quark runs heat to ~10–20 MeV effective during stripping (17k B30 baseline:
  ~11 MeV bulk); heating concentrated in the stream, not the untouched core.
- **diag.csv** — the full per-step record. Columns (base 21 + thermal 4 + td 2 in this run,
  followed by four trailing columns that every merge run writes):

| column | meaning (code units) |
|---|---|
| `t`, `dt` | time; timestep actually taken |
| `N_alive` | surviving fluid particles |
| `M_BH`, `M_fluid` | current BH mass; total surviving fluid mass (sum = const to 1e-10, asserted) |
| `x_BH`, `y_BH` | BH position (z stays 0 by symmetry) |
| `x_Sc`, `y_Sc` | fluid center of mass |
| `sep`, `v_rel` | in-plane fluid-COM-to-BH distance and relative speed (COM velocity vs BH velocity) |
| `E_kin` | total kinetic energy, fluid + BH |
| `E_selfgrav` | fluid self-gravity via the **unsoftened** −Gmm/r diagnostic sum (SPEC §5; the force is spline-softened, so closure carries a small documented mismatch) |
| `E_BHpot` | Σ m_i Φ_pseudo(s_i) |
| `Jz` | orbital angular momentum about the origin, fluid + BH |
| `S_z` | BH "spin" bookkeeping: orbital J about the BH dropped at each absorption; Jz + S_z is conserved apart from GW drag |
| `P_x`, `P_y` | total linear momentum (machine zero throughout) |
| `A_plus`, `A_cross` | quadrupole waveform: A_plus = d²(Ixx−Iyy)/dt², A_cross = 2 d²Ixy/dt² from particle sums incl. the BH; h₊ = A_plus/D |
| `rad_on` | 1 while the GW drag is active (t < t_rad and not `--norad`) |
| `E_int` | Σ m·u over alive fluid (thermal runs only, as are the next three) |
| `u_th_max` | max per-particle thermal specific energy u_th = max(0, u − u_cold(ρ)) |
| `E_int_acc` | cumulative m·u removed by accretion |
| `E_uclamp` | cumulative energy *injected* by the u ≥ 0 clamp — quote it alongside any closure figure (it is the same order as the closure drift, SPEC §17) |
| `alpha_mean`, `alpha_max` | per-particle α_i summary (`--visc td` runs only) |
| `E_grav_soft` | fluid self-gravity energy computed with the same spline softening as the applied force (negative for a bound star) |
| `E_rad` | cumulative energy removed by the GW drag |
| `E_kin_acc`, `E_grav_acc` | cumulative kinetic energy and self-gravity binding energy removed with the accreted particles |

Time-series extract from this run (every ~20 code units) showing the td-viscosity behavior — α_mean
hugs α_min during inspiral and rises only where compression is detected, while u_th grows through
the stripping phase:

```
t  N_alive  u_th_max  E_int  alpha_mean  alpha_max
   0.000   1985           0     0.0138       0.1      0.1
  20.000   1985    0.003443    0.01337    0.1092   0.1524
  60.000   1985     0.01021   0.009839    0.1317   0.3856
  80.000   1686     0.01784   0.007588    0.1471   0.4574
 100.000    643     0.01558   0.002048    0.1693   0.4065
 120.000      0           0          0         0        0
```

(`E_int` *decreases* while u_th grows because accretion removes hot fluid — the removed part is in
`E_int_acc`.)

---

## 6. Worked example B — changing the EOS: a Γ=3 polytrope NS

Same pipeline, polytrope EOS. For polytropes the radius is a **free input**, so "TOV matching" is
simply: compute (or look up) the TOV radius for your EOS and pass it via `--Rkm` — exactly what the
`--tov-match` error message tells you (§9.2). Here we take R = 11.0 km for a 1.4 M_sun NS:

```powershell
.\sph_newtonian.exe star --preset B --n 2000 --eos poly --gamma 3 --M 1.4 --Rkm 11.0 --out runs\manual_star_NS.bin
```
```
[star] polytrope EOS: Gamma=3  K=41352.754  rho_c=0.0014836858  M=1.4  R=11 km
[star] central cs = 0.52258 c
[star] HCP lattice: d=1.0642  N=1977 (target 2000, -1.15% off)
[star] relaxing: tau=8.592  t_end=171.8 code
...
[star] VALIDATION: rho_c SPH=0.00147638 vs ODE=0.00148369  (err -0.49%)
[star] wall 3.4 s, 546 steps
```

K is not an input — the Lane–Emden scaling to (M, R) fixes it uniquely (41352.75 here; the sidecar
records it, and `merge` *requires* the sidecar for poly runs). `--preset B` is required syntax but
its values are unused for `--eos poly`.

Merge with the NS30 preset (M_BH = 4.6667, q = 0.3, t_rad = 120). The preset t_f is 400 code
(≈ 2 ms) and, because a disc survives, a full run continues to the 2× cap t = 800 (~17 min at 17k).
For a demo we shorten it — `--tmax 150` still runs to t = 300 (fluid survives → 2×150 cap):

```powershell
.\sph_newtonian.exe merge --run NS30 --star runs\manual_star_NS.bin --tmax 150 --outdir runs\manual_NS30
```
```
[merge] run NS30: pot=pw  M_BH=4.6667  M_fl=1.4  r_i=40.633  Omega0=0.0123451  P_orb=509
[merge] t_rad=120  tmax=150  racc=1.5 r_g  rad=1 acc=1  N=1977
...
[merge] t= 295.836 step=  1000 N=  1398 M_BH=5.0767  (0.008 s/step)
[merge] done: t=300  N=1323  M_BH=5.12983  S_z=5.19403  steps=1011  wall=8.0 s (0.008 s/step)
[merge] thermal: E_int_accreted=0.00315785  E_uclamp=2.68449e-06  u clamps 344 / 3925524 kicks (0.008763%)
```

**Contrast with the quark case:** no "all fluid accreted" line. 1323 of 1977 particles survive at
t = 300 mid-disruption. The verdict quantifies it:

```powershell
python analysis\verify_run.py --run runs\manual_NS30
```
```
{
  "run": "NS30",
  ...
  "accretion_completeness": 0.33080424886428583,
  "t_last_accretion_code": 300.0,
  "final_N_alive": 1323,
  "surviving_mass": 0.9368740515933233,
  "disc_mass": 0.9368740515933233,
  "unbound_mass": 0.0,
  ...
  "checks": {
    "a_completeness_ge_0.999": false,
    "b_zero_survivors": false,
    "d_shutoff_drop_gt_10x": false,
    "c_complete_before_1.2_tf": false
  }
}
```

All quark-run checks *fail* — by design: the stiff Γ=3 star is **partially disrupted**, mass
transfer is still trickling at the cap, and a disc/tail survives (the 17k run ends at
t = 800 with 0.162 M_sun in a disc and 0.05 M_sun unbound — REPORT §3). The GW signal decays
gradually rather than shutting off. That qualitative difference (disc vs clean swallow) is the
paper's central contrast.

**Plotting polytrope runs needs `--rho0`:** a polytrope has no surface density scale (sidecar
`rho0` = 0), and the run letter "N" maps to no preset, so `plot_frames.py` refuses:

```powershell
python analysis\plot_frames.py --run runs\manual_NS30 --auto 6
```
```
cannot infer rho0 for this run; pass --rho0 (code)
```

Pass any sensible bold-contour reference (here ~10% of ρ_c ≈ 1.5e-4; it is only a contour label):

```powershell
python analysis\plot_frames.py --run runs\manual_NS30 --auto 6 --rho0 1.5e-4
python analysis\plot_gw.py --run runs\manual_NS30
python analysis\plot_accretion.py --run runs\manual_NS30
python analysis\temperature.py runs\manual_NS30
```

`frames.png` shows the stretched star, mass-transfer stream and forming tail (vs the clean quark
swallow); `accretion.png` shows M_fluid plateauing rather than dropping to zero. Temperature (poly →
nucleon-gas conversion, no bulk/ρ₀ split since there is no ρ₀):

```
all-particle peak effective T = 7.0974 MeV at t = 284.000 code (1.3988 ms), snapshot snap_0142.bin
  particle id 1382: r_BH = 14.825 code = 1.504 r_g, rho = 2.423e+14 g/cc, u = 1.3261e-02 c^2
```

---

## 6b. Worked example C — the realistic NS EOS: a piecewise polytrope

The Γ=3 polytrope of §6 is a *stand-in*. The realistic option is the Read, Lackey, Owen &
Friedman (2009) piecewise polytrope: a fixed four-piece SLy crust plus three core segments
chosen by four published numbers, which is the standard "PP + thermal Γ-law" setup of the
GR merger literature. Unlike §6 you do **not** choose a radius — the EOS decides it.

### (a) Build the star

```
.\sph_newtonian.exe star --eos pp --pp SLy --M 1.4 --n 2000 --out runs\manual_star_pp.bin
```

```
[star] piecewise-polytrope EOS SLy: log10 p1=34.3840  Gamma=3.005/2.988/2.851
[star]   crust-core join rho0=0.00023678 code = 1.4623e+14 g/cc   (crust boundaries 2.44e+07 / 3.784e+11 / 2.628e+12 g/cc)
[star] ODE model: rho_c=0.0009875234 code = 6.0988e+14 g/cc  R=9.58977 code = 14.16 km  M=1.4
[star] central cs = 0.48708 c  (segment 5 of 7)
[star] crust note: the whole crust (rho < rho0 = 1.46e+14 g/cc) is the outer 2.076 km = 14.7% of R but only 3.46% of M. ...
[star] VALIDATION: rho_c SPH=0.000981945 vs ODE=0.000987523  (err -0.56%)
[star]             R SPH(max r)=7.3706 vs ODE=9.5898 code (err -23.14%);  R_ODE=14.16 km
```

Reading it: the four crust boundaries and the crust–core join are **computed**, not tabulated
(they are the densities where consecutive polytropes cross); `segment 5 of 7` says the centre
sits in the first core piece; 14.16 km is the *Newtonian* radius, which is too large — see (b).

The `R SPH` deficit of −23% is expected and is **not** specific to this EOS: the poly and quark
controls give −12% (poly) and −11% (quark). Equal-mass SPH cannot hold the very low surface
densities, so the relaxed star ends inside the ODE radius. The core is unaffected (ρ_c to
−0.56%). Consequence worth internalising: **no SPH particle ever sits in a crust segment** at
any practical N (the star terminates near 1.9e14 g/cc at N=17k, above the 1.46e14 join). The
crust sets the structure — M, R, and the TOV match — not the particle distribution.

### (b) The realistic version: TOV-matched

A Newtonian star built on a relativistic EOS has the wrong radius. `--tov-match` solves the
TOV equations on the physical EOS and then scales every Kᵢ by a common λ until the Newtonian
star reproduces (M, R_TOV):

```
.\sph_newtonian.exe star --eos pp --pp SLy --M 1.4 --tov-match --n 2000 --out runs\manual_star_pptov.bin
```

```
[star] TOV(physical EOS): rho_c=0.001448175 code = 8.9437e+14 g/cc  M_grav=1.4  R_TOV=7.92742 code = 11.7058 km
[star]   TOV M_max=2.04843 Msun at rho_c=2.0021e+15 g/cc (this PP fit; compare with Table III's fit value O_tab*(1+pct/100), agreement ~0.05%)
[star] Newtonian refit: lambda=0.5318225473  (all K_i scaled by it; Gammas exact, segment boundaries invariant to ~1 ULP)
[star]   NOTE: the dynamics now uses the SCALED EOS. This is a matching device (SPEC Sec. 20b) — it is no longer the published SLy EOS, so do not quote it as such.
[star]   refit check: M=1.4 (target 1.4, err 1.11e-15)  R=7.92746 (R_TOV 7.92742, err 5.58e-06)
[star] VALIDATION: rho_c SPH=0.0014388 vs ODE=0.00144628  (err -0.52%)
[star]             R SPH(max r)=6.5604 vs ODE=7.9275 code (err -17.24%);  R_ODE=11.71 km
```

The radius drops from 14.16 to 11.71 km — that is the whole point. Three things to note:

- **λ is EOS- and mass-dependent**, unlike the quark case where ρ₀_eff/ρ₀_phys = 1.441 is
  universal. Measured at M = 1.4 over the ten refit fits: 0.486 (`WFF1`) to 0.630 (`MS1`),
  with `SLy` at 0.532 as above. At fixed EOS it rises toward 1 as the star gets less compact
  (`SLy`: 0.880 at M = 0.3). A piecewise polytrope has its dividing densities fixed in
  physical units, so it is not scale-free and there is no closed form; the refit is a nested
  search. Do not read that range as covering all 34 — the other 24 have not been refit.
- **The star is no longer "SLy".** The printed NOTE is not decoration. Quote it as a matched
  model, not as the published EOS.
- **Mass convention**: `--M 1.4` becomes a Newtonian *rest* mass on the SPH side but a
  *gravitational* mass on the TOV side, and these differ by the binding energy (~10%). This is
  a deliberate compromise — compactness M_grav/R is what merger observables track. See
  SPEC §20b.1. Quote pp star masses as gravitational masses.

Radius residuals are typically 1e-13 but can reach ~5.6e-6: M(ρ_c) and R(λ) carry a ~2e-5
sawtooth from the integer number of ODE steps to the surface. That is 6.5 cm on 11.7 km.

### (c) Merge and analyse

Identical to §5/§6 — merge reads the EOS (including λ) back from the sidecar:

```
.\sph_newtonian.exe merge --run NS30 --star runs\manual_star_pptov.bin --visc td --balsara ^
                --tmax 400 --outdir runs\manual_pp
python analysis\temperature.py runs\manual_pp
```

`--visc td --balsara` is deliberate, not decoration: the defaults are the 2002 constant-α scheme,
kept for byte-reproducibility, and they destroy ~2.9% of the surviving disc mass in a run of this
type. See §7.3. If you are choosing the masses and the EOS yourself rather than reproducing a
Table-1 run, `--run custom` is the honest preset — see §4.4.

```
[merge] EOS: piecewise polytrope, log10 p1=34.3840 Gamma=3.005/2.988/2.851 lambda=0.5318225473 (rebuilt from sidecar)
```

If that line does not appear, the run is using the wrong EOS — stop and check the sidecar.
A healthy pp run reports **zero u-clamps**; a nonzero count means the cold-energy reference is
inconsistent, which is the single most sensitive symptom of a broken segment table.

### (d) Choosing a fit

`--pp SLy` is the sensible default. Across the set the **fit** values span M_max ≈ 1.45–2.75 M_sun
(`BPAL12` to `MS1`) and R₁.₄ ≈ 9.2–16.1 km (`AP1` to `PS`), so pick by what you want to vary;
§4.4 ranks the extremes on each axis separately, because they do not coincide.

Those are Table III's FIT values, recovered as O_tab·(1 + pct/100) from the percentage column
its caption defines — **not** the tabulated-EOS column, whose spans are slightly different
(1.45–2.78 and 9.4–15.5) and which is the wrong target. Validating against the fit values, the
code agrees to **0.033% on M_max and 0.040% on R₁.₄** over ten fits; against the tabulated column
the same data would read as 1.05%/0.87%, a band ~30× looser than the real accuracy. See SPEC §20
and §20b.

(Two of the 34 rows, `GS1` and `GS2`, wrap across lines in the published table and their
percentage columns interleave; their fit values are therefore not included in the spans above.)

---

## 6c. Worked example D — the realistic quark EOS: interacting quark matter

`--eos quark` is the linearised MIT bag, P = (ε−4B)/3. It is the KL2002 EOS and it stays,
but it has a structural limitation: it is a pure ε–P relation with **no baryon-number
variable**, so "energy per baryon" is undefined on the quark side. That blocks two things
outright — comparing an NS and a QS at equal baryonic mass, and evaluating Witten's
stability criterion E/A < 930 MeV.

`--eos qm` fixes this by starting from a grand potential instead of a P(ρ) fit:

```
Ω = −(3/4π²) a₄ μ⁴ + (3/4π²) μ² (m_s² − 4Δ²) + B
```

with P = −Ω and **n_B = −(1/3) ∂Ω/∂μ**, i.e. the baryon density is a *derivative*, not a
reconstruction. Source: Alford, Braby, Paris & Reddy, as used in arXiv:2010.01509.

### (a) Build one

```
sph_newtonian star --eos qm --M 1.4 --tov-match --n 20000 --out runs/qs14.bin
```

Defaults to the `--qm ABPR` preset — the paper's own parameter set (B^(1/4)=135 MeV,
a₄=0.7, Δ=80 MeV, m_s=100 MeV). Other presets: `cfl90` (stronger pairing), `ms150` (heavier
strange quark), and `free` (a₄=1, Δ=0, m_s=0), which collapses Ω to the linearised bag and
therefore reproduces `--eos quark` **exactly** — that equivalence is the regression check,
not a tuning result. Any field can be overridden individually with `--B14 --a4 --gap --ms`.

The sidecar gains the quantities the bag model could not express:

```
qm_nB_surface   0.2002    fm^-3     baryon density at the surface
qm_nB_centre    0.2515    fm^-3     at the centre
qm_EoverA_MeV   796.7               energy per baryon  -> < 930, so absolutely stable
qm_B14          136.607   MeV       the value ACTUALLY used (TOV-matched)
qm_B14_published 135      MeV       the published value it was scaled from
```

Under `--tov-match` the bag constant is rescaled, so **read `qm_B14`, not
`qm_B14_published`, when you want the EOS that produced the star.**

### (b) Which preset to use

`ABPR` unless you have a reason. It is the published set and it reproduces the paper's
M_max = 2.58 M_sun to 0.16% (this code: 2.576). Use `free` only as the kind-0 cross-check.

### (b2) What you are actually building, and the Witten gate

`--eos qm` builds a **bare** strange star: a sharp quark surface at finite density with
nothing above it, self-bound by the strong interaction rather than by gravity. There is no
nuclear crust, and that is correct, not an approximation — a crust on a strange star is
optional, present only where accreted material sits, suspended off the quark surface by the
electron layer's electric field and bounded below by neutron drip. Bare, the density falls
from ~10¹⁴ g/cc to zero across ~1 fm.

Such a star exists **only if** strange quark matter is the true ground state of baryonic
matter, i.e. E/A < 930 MeV (Fe-56) — Witten's hypothesis is its condition of existence.
Above the threshold the matter would decay to nuclei; quark matter then belongs inside a
*hybrid* star with a hadronic envelope, which this mode does not model.

Nothing in the mathematics complains there — the EOS still has a perfectly good P=0 point at
finite ε (in fact ε_s = 4B + 2a₂μs² ≥ 2B > 0 for any B > 0). So the code gates on it:

```
sph_newtonian star --eos qm --B14 175 --M 1.4 --out s.bin
  CHECK FAILED: qm: E/A = 1048 MeV >= 930 (Fe-56) for the EOS this star is actually
  made of ... pass --allow-unstable-sqm to build it anyway
```

| flag | effect |
|---|---|
| *(default)* | hard error if E/A ≥ 930 MeV |
| `--allow-unstable-sqm` | builds anyway, prints a warning that it must not be reported as a strange star |

Evaluated on the **final** EOS, after any TOV rescaling of B: E/A rises with B, so the
published parameters passing says nothing about the star you built (SPEC §22.1).

All four presets pass — E/A = 786.1 (ABPR), 828.5 (free), 782.9 (cfl90), 831.6 (ms150).
For the ABPR a₄/Δ/m_s the threshold is B^(1/4) = 156.8 MeV.

### (c) A caveat that applies to `quark` and `qm` alike

Both treat the code density as an ENERGY density, while `poly` and `pp` treat it as a
rest-mass density. Newtonian gravity cannot distinguish the two, so a **mixed** NS–QS binary
must pick one convention and carries a 5–12% error on the other species at merger densities.
SPEC §21 records the decision and the measured numbers, and it is why a mixed-pair result stays
qualitative. The conversion model of §6g does **not** fix it — it addresses the *other* objection
to mixed pairs (unmodelled Witten conversion), and the code prints this one on every mixed-kind run
whether conversion is on or off. It is inherent to Newtonian gravity and cannot be removed in this
engine. Same-species runs (QS–QS, NS–NS) are
unaffected. A further consequence for burning runs: at the instant a particle converts, the code
reinterprets its ρ from rest-mass to energy density without changing the number, a 1–7% error in
the converted material's energy density (SPEC §24.1).

---

## 6d. Ejecta and bound disc — `analysis/ejecta.py`

For a run that does **not** end in total accretion, the interesting number is what survives, and
it is two different things: the **bound disc/tail** that will keep feeding the hole, and the
**unbound ejecta** that leaves the system (the kilonova input). `verify_run.py`
reports `disc_mass` and `unbound_mass`, but those two **overlap**: `disc_mass` is all surviving
fluid outside r_acc, so it *contains* the unbound part (REPORT.md §6d). `ejecta.py` exists to
give the disjoint partition and the health checks that decide whether the numbers mean anything.

```powershell
python analysis\ejecta.py --run runs\manual_pp            # table
python analysis\ejecta.py --run runs\manual_pp --json     # machine-readable
python analysis\ejecta.py --run runs\NS30 --history 8     # denser plateau scan
```

`runs\manual_pp` is the run of §6b and `runs\NS30` the NS30 run of REPORT.md §7; any run directory
works. The listings in this section are example output from a thermal NS–BH test run that ends in
partial disruption, so your numbers will differ.

The surviving fluid is partitioned into three disjoint sets that sum to it:

| set | definition |
|---|---|
| `EJECTA (unbound)` | E_i > 0, whatever its radius |
| `bound disc/tail` | E_i ≤ 0 and s_i > r_acc |
| `inside r_acc` | E_i ≤ 0 and s_i ≤ r_acc — about to be absorbed; normally empty |

with E_i = ½ v_i² + Φ_pseudo(s_i) + Φ_self,i in the run's **actual** pseudo-potential (PW or KL),
Φ_self the direct-sum fluid potential — identical to `verify_run.py`'s criterion by construction
(the function is imported from it), so `M_ejecta` here always equals `unbound_mass` there.

```
  component                      Msun           g   % star        N
  ----------------------------------------------------------------
  accreted by BH             1.256187   2.498e+33  96.630%
  surviving fluid            0.043813   8.712e+31   3.370%      673
  ----------------------------------------------------------------
    bound disc/tail          0.040428   8.039e+31   3.110%      621
    EJECTA (unbound)         0.003385   6.731e+30   0.260%       52
  ----------------------------------------------------------------
  ejecta v_inf: mean 0.1278 c   max 0.2349 c   E_kin(inf) 3.2128e-05 code
```

`v_inf = sqrt(2 E_i)` is the velocity at infinity, mass-weighted mean and maximum, with the
kinetic energy the ejecta carries away — the three quantities a semi-analytic kilonova model
consumes, together with the mass.

### The three health checks (read them before quoting the number)

**(a) Criterion systematic — usually the largest error.** On thermal runs the tool also evaluates
E + u, and prints both:

```
  criterion systematic (thermal run):
    geodesic  0.003385 Msun (52 part.)   disc 0.040428
    +internal 0.005794 Msun (89 part.)   disc 0.038019   -> x1.71
```

The geodesic criterion ignores the pressure work still to be done, so it undercounts; adding u
recovers part of it and is **still a lower bound** on the full Bernoulli criterion, which would
add P/ρ on top. A factor ~1.7 between two defensible definitions dwarfs most resolution effects:
fix one criterion, report the other as a systematic band, and never compare a geodesic number
against a Bernoulli one from another code.

**(b) Quantization.** The ejecta is an integer number of equal-mass particles, so its resolution
is m_particle and its counting error ~1/√n:

```
  quantization: 52 particles -> mass resolution 1.92% of the ejecta, counting error ~13.9%
```

52 particles is the "tens of particles" regime that direct-sum gravity confines these runs to.
Treat such a value as an order of magnitude. When there are **zero** unbound particles the tool
says so explicitly and quotes the bound instead — for a swallowed-whole quark run the honest
result is not "M_ej = 0" but

```
  quantization: ZERO unbound particles -> ejecta only bounded, M_ej < m_particle = 1.160e-04 Msun (tightens as 1/N)
```

**(c) Plateau.** Unbound mass keeps creeping up while the bound tail is still being accreted:
each absorbed particle removes self-gravity that was holding the marginal ones, so particles
cross E = 0 with no force acting on them directly. A run stopped before that saturates reports an
ejecta that is **too low**. `--history K` (default 4) samples K snapshots over the last half of
the run and gives a verdict at a 5% threshold:

```
  plateau check (last half of the run):
       t_code     t_ms       N     M_surv   M_ejecta   n_ej     M_disc
        802.0   3.9502     838   0.054555   0.003255     50   0.051300
       1600.0   7.8808     673   0.043813   0.003385     52   0.040428
    ejecta growth over the last 798 code units: +3.8%  -> CONVERGED (5% threshold)
```

`runs\NS30` is the counter-example: +36.2% over its last 398 code units, i.e. `NOT CONVERGED` —
it stopped on the 2·tmax cap (§7.12) with accretion still trickling, so its 0.0495 M_sun is a
lower bound, roughly 5–10% short of the asymptote. The fix is a larger `--tmax`, not a longer
analysis. **Do this before comparing ejecta across resolutions or EOS**: run-to-run differences
in stopping time otherwise masquerade as physics.

Note that the *disc* can be un-converged while the ejecta is converged — the usual case once the
ejecta has detached and only the disc keeps draining (the example above: ejecta flat, `M_surv`
still falling ~1.5% per 80 code units).

### Caveats that no flag can remove

Newtonian dynamical-ejecta masses carry a factor ~2–10 systematic against GR, and
the ejecta comes from the stellar surface — precisely where the SPH density estimate is worst on
a sharp-surface star. Quote ejecta with the
criterion, the particle count, and the plateau verdict attached, or it is not a measurement.

---

## 6e. Interactive 3D — `analysis/to_vtk.py` + ParaView

`make_movie_views2.py` (§6f) renders fixed cameras, fixed windows and a fixed colormap: every new
question costs a re-render. `to_vtk.py` exports the run to VTK XML instead, and ParaView (or VisIt) then
gives rotation, zoom, time slider, arbitrary colouring, thresholding and isosurfaces on the same
data, live. It adds **no dependency to the repo** — the VTK "appended raw" containers are written
directly with numpy — but ParaView itself has to be installed separately (free, paraview.org).

```powershell
python analysis\to_vtk.py --run runs\manual_pp                      # everything, every snapshot
python analysis\to_vtk.py --run runs\manual_pp --every 4 --unbound  # + bound/unbound tagging
python analysis\to_vtk.py --run runs\B30 --grid 128 --span 60 --every 20   # + isosurface grid
```

(`runs\manual_pp` is the run of §6b and `runs\B30` the B30 run of REPORT.md §7.)

Output lands in `<run>\vtk\`:

| file | contents |
|---|---|
| `particles.pvd` | **open this one** — the time-series index for the particle cloud |
| `particles\*.vtp` | one PolyData per snapshot: `rho`, `log10_rho`, `h`, `m`, `v` (vector), `speed`, `s_bh`, `id`; `u` and `T_eff_MeV` on thermal runs; `E_bind`/`unbound` with `--unbound`; `species`/`star` on v4 binary snapshots |
| `bh.pvd`, `bh\*.vtp` | the hole as a single point carrying `M_BH`, `r_g`, `r_acc`, `d_acc` — glyph a Sphere scaled by `d_acc` to draw the absorbing boundary to scale |
| `grid.pvd`, `grid\*.vti` | with `--grid N`: kernel-interpolated ρ on an N³ regular grid, for a ρ₀ isosurface or volume rendering |
| `README.txt` | the ParaView click-path, generated per run (it fills in *this* run's ρ₀ and tells you which options you did not enable) |

`--units km` (default) puts lengths in km, density in g/cm³, time in ms, velocity in c; `--units
code` keeps G = c = M_sun = 1 throughout. The field schema is identical on every timestep — a
fully-accreted snapshot (N = 0, every quark run's last frame) still declares the same arrays with
zero length, so the series does not change shape under ParaView mid-playback.

**Binary runs** (`sph_newtonian binary`, §4.2b) are detected automatically from the v4 `hasBH` flag: there
is no `bh.pvd`, the radial field is `r_com` about the fluid centre of mass instead of `s_bh`, and
`E_bind` drops the pseudo-potential term — what remains, ½v² + Φ_self, is exactly the right
criterion for a binary remnant. In exchange you get `star` (which progenitor each particle came
from) and `species` (the EOS tag on mixed pairs); colouring by `star` with a two-colour
categorical map is the view that shows tidal-arm asymmetry and how much the two stars actually
mix, which no scalar field reveals. The generated `README.txt` swaps its step 2 accordingly.

### The four views worth building

1. **Particles that look like SPH.** Representation → *Point Gaussian*, colour by `log10_rho`,
   and tick *Scale By Array* → `h` for the Gaussian radius. A raw dot cloud under-reads the
   structure badly; the kernel size is what makes the gradient legible.
2. **The hole, to scale.** `bh.pvd` → *Glyph*, Sphere, Scale Array `d_acc`, Scale Factor 1.
3. **The stellar surface as a 3D isosurface** (needs `--grid`): `grid.pvd` → *Contour* at ρ₀ —
   the three-dimensional analogue of the bold Fig.-1 contour, and the one view a z = 0 slice
   cannot give.
4. **The ejecta separating** (needs `--unbound`): `particles.pvd` → *Threshold* on `unbound`,
   range 1–1. Same criterion as `ejecta.py` (§6d), so what you see matches the masses that tool
   reports.

### Costs and two traps

`--unbound` recomputes Φ_self, which is O(N²) per snapshot — pair it with `--every`, or accept
that it is cheap only late in the run where N has collapsed. `--grid N` costs and stores as N³
(a 128³ float32 grid is 8.4 MB **per snapshot**): grid selected times, not all 800.

The grid box is auto-sized to the **first** exported snapshot, i.e. to the initial binary. That is
right for the disruption phase and too small for the late ejecta, which reaches several hundred
km — pass `--span` explicitly when gridding late times. And keep the cell size `2·span/N`
comparable to h, or the isosurface smooths the surface away: the check is that the grid's peak
density reproduces the star's central density (validated at 0.35% for star B on a 64³ box).

### Expectation management

These remnants are **thin**: H/R ≈ 0.05 with shock heating (a thermal NS–BH test run) and ≈ 0.003
in a cold run (NS30, a 2-km-thick sheet at a 200-km radius) — the scale height is essentially all
thermal pressure. The default −Z view therefore looks much like the face-on movie panel, and the
honest gain is interactivity, not the third dimension.

---

## 6f. Two views, two zooms, and a mass budget — `analysis/make_movie_views2.py`

The non-interactive answer to what §6e solves interactively, and usually the better one: nothing
to learn, and it drops straight into a talk.

```
  +-----------------------------+-----------------------------+
  | POLAR      (x-y, face-on)   | EQUATORIAL (x-z, edge-on)   |
  +-----------------------------+-----------------------------+
  | POLAR, wide field           | EQUATORIAL, wide field      |
  +-----------------------------+-----------------------------+
  | FATE     M_BH | accreted | fluid left | bound | EJECTA     |
  | MADE OF  from star 0 | from star 1 | nuclear | quark       |
  +-----------------------------------------------------------+
```

Columns are viewing directions, rows are zoom levels, so reading **down** a column follows the
same view out to the ejecta. `--edge transverse` swaps the y–z view into column 2.

> **One renderer for both engines.** `make_movie_views2.py` also renders relativistic (XCFC) run
> directories. There the Newtonian E = ½v² + Φ_self > 0 is not used (on XCFC data it is a
> different quantity with the same units): the fate row is partitioned on the Killing energy
> `eps > 1.001` read from the `snap_NNNN.eps` sidecars (labelled `UNBOUND (eps>1.001)` on the
> strip), a relativistic run **without** sidecars gets one stderr warning and its cells read
> `NOT MEASURED`, and every frame at or after a black-hole-formation marker in `run_info.json` is
> stamped with a red banner and a red cage. See [`MANUAL_MOVIES.md`](MANUAL_MOVIES.md). Everything
> below describes Newtonian runs.

```powershell
python analysis\make_movie_views2.py --run runs\manual_pp
python analysis\make_movie_views2.py --run runs\QSQS --every 2 --fps 24
python analysis\make_movie_views2.py --run runs\B30 --mode slice --span 60
python analysis\make_movie_views2.py --run runs\NSQS_vis --by-material --span 40 --every 2 --fps 20
```

The run directories in these commands are built elsewhere: `runs\manual_pp` in §6b, `runs\QSQS`
in §4.2b, `runs\B30` in REPORT.md §7 and `runs\NSQS_vis` in §6h.

The two close panels share one colour scale and the two wide panels share another, each fixed for
the whole movie so brightness always means the same thing; the wide panels carry a dotted
rectangle marking the close window. Windows are automatic — close from the initial separation,
wide from the 99.5th mass percentile of the **last** snapshot, i.e. sized to contain the ejecta —
and `--span` / `--wide-span` override.

### `--mode`: all three are per unit volume except `column`

**`proj`** (default) is the mass-weighted mean density along the line of sight,
⟨ρ⟩ = Σ m ρ W / Σ m W, in g/cm³. Every particle along the line of sight contributes, so the
diffuse tail and the ejecta appear — which is what the wide panels exist for.

The kernel normalisation cancels in that ratio, so an isolated particle would paint its own ρ at
full strength across its whole 2h disc with a hard edge, and in the tail (large h) those discs
would take over the frame. To prevent that,
opacity is ramped over `--alpha-dex` (default 6) of line-of-sight mass, on a scale fixed for the
whole movie so the faded discs do not grow as particles are accreted.

**`slice`** is ρ on a plane, g/cm³, with the bold ρ₀ contour — the convention of the paper's
Fig. 1 and of `plot_frames.py`, so panels are directly comparable to those figures; it reuses the
validated `midplane_density()` with the axes permuted. The plane is cut through the **densest
particle**, not the origin: an off-centre star (at first pericentre) misses the y = 0 plane
entirely and would render the edge-on panel black. Each panel prints the plane it used
(`slice y = +42.1 km`). The reason `proj` is the default: a plane also misses most of the diffuse
ejecta, so the wide panels are nearly empty in this mode.

**`column`** is the surface density Σ = ∫ρ dl, g/cm² — "what you would see". Exact line-of-sight
integral of the M4 spline, tabulated at import; the table self-checks against 2∫F(q)q dq = 1 and
refuses to load otherwise (independent test: projecting one unit particle and summing Σ·dA
returns 1.000000).

### The absorbing boundary is drawn differently per mode

Not cosmetic — getting it wrong hides real matter. In **slice** mode the panel is a plane, so the
hole is that plane's intersection with the sphere, radius √(r_acc² − Δw²), and **absent** when the
plane misses it (filling is safe: no fluid survives inside r_acc). In the projected modes the map
integrates the whole line of sight, including matter in *front* of the hole, so a filled disk
would erase signal — the silhouette is a dashed outline and the accretion stream is visible
crossing it.

### The mass strip

Two rows carry the mass budget, because the strip answers two different questions and one line
of text cannot carry both. All numbers are in M_⊙; `--no-masses` skips the strip and its O(N²)
work.

**Row 1 — FATE: where the mass went.** `M_BH` and accreted mass (BH runs only), fluid left,
**bound**, and **UNBOUND** (the ejecta, highlighted). The partition is §6d `ejecta.py`'s,
taken verbatim rather than re-derived:

| strip column | condition | `ejecta.py` field |
|---|---|---|
| `UNBOUND (ejecta)` | E > 0, at any radius | `M_ejecta` |
| `bound (remnant+disc)` | E ≤ 0 and s > r_acc | `M_disc_bound` |
| `inside r_acc` (drawn only when non-empty) | E ≤ 0 and s ≤ r_acc | `M_infall` |

with E = ½|v|² + Φ_BH + Φ_self, the geodesic criterion. The strip's numbers equal `ejecta.py`'s
bit for bit — checked on an NS–BH test run (ejecta 0.003385247133, bound 0.040427662878,
difference 0.0e+00 in both) and on two binary runs, the NS–QS run of §6h and an NS–NS run.
r_acc = `racc_mult`·2M_BH is evaluated per frame; `ejecta.py` freezes it at the final snapshot,
so the two agree exactly on the frame `ejecta.py` actually reports.

**Remnant vs disc is opt-in, and that is deliberate.** `ejecta.py` defines no remnant/disc split,
and there is no threshold-free one: a merger remnant and its disc are continuous in density, in
radius and in angular momentum, so any dividing surface is a *choice*. Rather than print a
choice as if it were a measurement, the combined number is labelled `bound (remnant+disc)` and
`--remnant-radius KM` is what splits it, into `remnant (<R km)` and `disc (>R km)` measured from
the **densest bound particle** — the same centre `--mode slice` cuts its plane through, so the
picture and the number refer to one point. R appears in the on-screen label, so the number cannot
be quoted without it. On `runs\NSQS_vis` at t = 0.99 ms, `--remnant-radius 25` gives
remnant 2.0192 + disc 0.7704 + ejecta 0.0104 = 2.8000 M_⊙.

**Row 2 — MADE OF: provenance and composition.** Two *independent* v4 per-particle tags, and the
distinction is the point:

* `from star 0` / `from star 1` — the `star` tag, **fixed at birth**. This measures **mixing**:
  how much of the surviving fluid came from each progenitor.
* the material names — the `spec` tag, **mutable** (§6h: a particle flips the moment
  the burning front reaches it). This measures **conversion**, and moves visibly during a burning
  run: on `runs\NSQS_vis` the row reads nuclear 1.4000 (50.0%) → 1.3298 (47.5%) → 0.5204 (18.6%)
  → 0.0000 (0.0%) at t = 0, 0.40, 0.99, 1.97 ms. The labels are the **material names** read from
  the star sidecars, never the tag numbers.

Percentages are of the surviving fluid. Row 2 is omitted entirely — not faked, not zero-filled —
on runs that carry neither tag: BH/merge runs, v2 and v3 snapshots, and single-material binaries.

**Row 3 — BARYONS** (the baryon ledger of SPEC §25: N_B, E/A, E_chem, the converted fractions and
`nb_gap`) is drawn by default on binary runs and with `--baryons` on merge runs; `--no-baryons`
removes it. On a mixed-material run the fate row also splits the unbound mass by material.

**Closure.** Every partition is checked against the total on every frame: fate, per-star,
per-material, and (fluid left + accreted) − fluid at t = 0. Any frame worse than 1e−10 M_⊙ prints
a warning and the worst residual over the movie is printed at the end. Measured: 8.9e−16 M_⊙ on
`runs\NSQS_vis` (pure float64 round-off) and 4.2e−12 M_⊙ on an NS–BH test run, the latter being
real accumulated round-off in the accretion bookkeeping over 802 snapshots, not a plotting error.

That bound/unbound split is O(N²) per frame — 5.4 s at N = 2×10⁴ — but a particle whose
½v² + Φ_BH plus an upper bound on its Φ_self is ≤ 0 is *proven* bound without the sum. That O(N)
test runs first, so the expensive sum is paid only for the remaining candidates and is skipped
through the intact inspiral, which is exactly where the particle count is highest.
`--check-prefilter` re-runs the full sum and verifies the classification frame by frame, and
`--jobs N` renders frames in parallel.

### `--by-material`: hue = material, brightness = the field

The idea of §6h, applied to all four panels at once. The ramps, the tag→ramp assignment and
the blend live in `analysis/movie_common.py`:
**quark/strange matter is blue, nuclear (pp, poly) matter is orange/amber**, resolved from
the sidecar EOS *kind*, so building the pair with `--star0` the quark star cannot invert what a
colour means. Brightness stays on the fixed scales the ordinary render uses — the close pair its
own, the wide pair its own, both fixed for the whole movie — because the per-material maps sum
exactly to the single-material map (the SPH sum is linear in the particles). Each panel pair gets
two thin colourbars side by side on the identical numeric scale, captioned with the material
names; only the outer one is tick-labelled.

What the material fraction *f* means depends on what the panel integrates, and each mode uses the
mass-weighted fraction of its own integrand:

| mode | f | reading |
|---|---|---|
| `slice` | ρ₁/(ρ₀+ρ₁) in the plane | local density fraction |
| `column` | Σ₁/(Σ₀+Σ₁) | exactly the mass fraction of the column (Σ is a mass per area) |
| `proj` | Σⱼ∈₁ mⱼW / Σⱼ mⱼW | kernel-weighted **mass** fraction along the ray |

The `proj` choice is the natural one because it is the same Shepard denominator ⟨ρ⟩ is already
divided by, so hue and brightness are weighted the same way: a ray is called "half quark" when
half the mass it passes through is quark matter, whatever the densities of the two halves.

**A line of sight is not a point.** In `proj` and `column` an intermediate hue can mean a genuine
mixture *or* two pure clumps stacked along the ray — use `--mode slice` when that distinction
matters, and `proj` for where the mass is. The blend limitation of §6h applies on top: within one
smoothing length the two colours mix to a washed-out pale tone, so the front is never a sharp line
at 2k particles. Sharpen it with more particles, not with a finer `--grid`.

Failure modes are one-line messages, not tracebacks: a v2/v3 snapshot exits naming `sph_newtonian binary`
as the mode that writes v4, and a run whose particles all carry one tag in both the first and the
last snapshot prints why the option is pointless there and falls back to the ordinary rendering.
Note the *last* snapshot is consulted, not only the first — in a burning run every particle is
still tag 0 at t = 0 and the second tag only lights up when the front ignites.

### The h-ceiling warning

If more than 20% of the surviving particles sit at the smoothing-length ceiling (`h = 3.0` code
= 4.43 km, the clamp in [main.cpp:1977](../src/main.cpp#L1977)) the wide panels are labelled
`rho clamp-limited: NN% at h_max` and the console says so. This is not a plotting problem:
ρ ~ m/h³, so once a particle hits the ceiling its density stops being an SPH estimate and becomes
a constant set by the clamp. One NS–BH test run reaches **100%** — every surviving particle
carries ρ = 10^11.68 g/cm³, the same number, which is why its wide panels are uniform.

Positions and velocities are unaffected, so the **mass budget stays valid**; what is not valid is
any ρ- or T-derived quantity for the diffuse outflow. Concretely: the ejecta trajectories ρ(t),
T(t) that an r-process network would consume are floored by the clamp precisely during
decompression.

### What to expect

The remnants are thin (§6e), so the edge-on panels mostly show a flattened sheet — that is the
result, not a rendering failure, and it is where a warp or out-of-plane ejecta would appear if
there were any. Use `--every` freely and `--grid` to trade sharpness for speed.

---

## 6g. Worked example E — NS–QS with strange-matter conversion

Under Witten's hypothesis, nuclear matter above neutron drip in contact with strange quark matter
converts into it, exothermically. `sph_newtonian binary` models that, and it is **on by default** for any
pair of different materials where one side is self-bound quark matter. The full specification is
SPEC §24; this section is the runnable version.

### (a) Build the pair

The particle masses must match to 1% (§4.2b), so build the NS first and read its actual `N`.

```powershell
.\sph_newtonian.exe star --eos pp --pp SLy --M 1.4 --tov-match --n 1000 --out runs\ns14_1k.bin
.\sph_newtonian.exe star --eos qm --qm ABPR --M 1.4 --tov-match --n 997  --out runs\qs14_1k.bin
```

```
[star] Newtonian refit: lambda=0.5318225473  (all K_i scaled by it; Gammas exact, segment boundaries invariant to ~1 ULP)
[star]   crust-core join rho0=0.00023678 code = 1.4623e+14 g/cc   (crust boundaries 2.44e+07 / 3.784e+11 / 2.628e+12 g/cc)
[star] HCP lattice: d=1.42381  N=997 (target 1000, -0.30% off)
```
```
[star] Newtonian refit: B scaled by 1.048476436 (B^(1/4) 135 -> 136.6 MeV)
[star]   E/A (scaled EOS, the one that matters) = 796.7 MeV < 930 (Fe-56): SQM absolutely stable, Witten satisfied
[star] HCP lattice: d=1.56456  N=991 (target 997, -0.60% off)
```

The `3.784e+11 g/cc` in the NS line is the number the conversion threshold comes from: it is the
lower edge of Read et al.'s crust piece 3, which their Appendix C labels **neutron drip**. No new
constant is introduced anywhere.

### (b) Run it

```powershell
.\sph_newtonian.exe binary --star0 runs\ns14_1k.bin --star1 runs\qs14_1k.bin `
                 --cond 1 --burn-speed 9000 --ri-frac 1.35 --tmax 400 --outdir runs\nsqs_demo
```

```
[binary] star0: piecewise polytrope log10p1=34.3840 G=3.005/2.988/2.851 lambda=0.5318225473  N=997
[binary] star1: interacting quark matter B^(1/4)=136.607 a4=0.7 Delta=80 m_s=100  N=991
[binary] NOTE: particle masses differ by 0.602% (within the 1% limit but not negligible at the contact interface)
[binary] MIXED-KIND pair (kind 2 + kind 3).
[binary]   GRAVITATING DENSITY: the quark EOS treats the code density as ENERGY density; the polytrope and piecewise polytrope treat it as REST-MASS density (SPEC Sec. 21). Newtonian gravity couples to one of them, so one species carries a 4-12% error in what gravitates — the same order as the EOS differences such a run would try to measure. #7b does not fix this and cannot; only ROADMAP #8 (XCFC) can.
[binary] BURNING ON (ROADMAP #7b): species 0 -> species 1
[binary]   E/A at P=0: consumed (nuclear: m_N(1+u_cold), density-dependent), product 796.74 MeV (< 930 required)
[binary]   threshold rho > 6.12644e-07 code = 3.784e+11 g/cc (= EOS crust piece 3 lower edge, neutron drip)
[binary]   matching across the front: CONSTANT PRESSURE (subsonic deflagration)
[binary]   front speed = 0.0300208 code (c=1) = 9000 km/s. Literature: laminar deflagration cm/s-km/s (Olinto 1987), accelerated by turbulence and instabilities up to possible detonation (Horvath & Benvenuto; Niebergal et al. 2010; Herzog & Roepke 2011). This spread is the DOMINANT uncertainty of the result.
[binary]   NEUTRINO CAVEAT: there are no neutrino losses in this code. Tens to ~100 MeV/baryon deposited heats matter to where neutrino cooling competes with the dynamical time, so the RETAINED release reported here is an UPPER BOUND.
[binary]   Converted MASS and converted BARYON NUMBER are both reported: see the BARYON LEDGER block at the end of the run (SPEC Sec. 25). f_M and f_B differ because the two species price mass in different currencies, not because either is wrong.
[binary] R99 = 6.2714 / 7.4735 code = 9.26 / 11.04 km  (Rmax 6.3037 / 7.481)
[binary] M = 1.4 + 1.4 = 2.8 Msun   q = 1.0000
[binary] contact separation 13.745 code = 20.3 km;  r_i = 18.556 = 1.35 x contact = 27.4 km
[binary] thermal init: E_int(0) = 0.0467004  (u_th(0)=0)
[binary] t=  96.318 step=   200 N=  1988 sep=15.91  uth_max=1.453e-01  M_conv=0.14744 (5.27%)
[binary] t=128.2: CONTACT — COM separation 13.73 reached the contact separation 13.74. ...
[binary] t= 184.436 step=   400 N=  1988 sep=12.94  uth_max=2.077e-01  M_conv=0.69087 (24.67%)
[binary] t= 266.598 step=   600 N=  1988 sep=14.26  uth_max=2.071e-01  M_conv=1.2582 (44.93%)
[binary] t= 366.475 step=   800 N=  1988 sep=12.56  uth_max=1.554e-01  M_conv=1.4 (50.00%)
[binary] done: t=400.475  N=1988  steps=868  wall=8.7 s
[binary] thermal: E_uclamp=0.000738789  u clamps 8993 / 3451168 kicks (0.2606%)
[binary] BURNING (ROADMAP #7b): converted MASS 1.4 / 2.8 Msun = 50.000% of the system (997 particles), first conversion at t = 60.9488
[binary]   release Delta(E/A) = 154.357 MeV/baryon mass-weighted mean (range 149.177 - 165.437); energy deposited into u: E_burn = 0.22015 code
```

The whole NS converts (1.4 M☉ = 50% of the system) and `uth_max` reaches 0.21 c², an order of
magnitude above what the same pair reaches without burning. That is the point: ~155 MeV/baryon
is comparable to or larger than the shock heating this code otherwise sees, so conversion
**dominates** the post-contact thermodynamics rather than perturbing it.

### (c) Reading the outputs

`diag.csv` gains four columns after the thermal and `--visc td` ones, so nothing before them
moves: `M_conv, f_conv, E_burn, N_conv`. `run_info.json` gains the `burn_*` fields listed in §8.
Snapshots need no new version — a converted particle is `star == 0 && spec == 1` in the v4 tags,
so the material and its origin stay separable, and `analysis/temperature.py` already dispatches
the temperature law per `spec`.

**Converted MASS *and* converted BARYON NUMBER are both reported (SPEC §25).** A baryon count
*derived from ρ every step* drifts by up to 14% under compression, so it is not derived:
`--baryons` freezes
N_B,i once at star construction and carries it as a per-particle Lagrangian invariant. It is on
by default on a burning binary. The two fractions differ — measured f_B = 0.4595 against
f_M = 0.5000 for a fully converted 1.4+1.4 NS–QS pair — and **f_M is the currency-mixed one**: it
adds nuclear particles priced in rest mass to quark particles priced in energy.

A burning run therefore appends seven more `diag.csv` columns
(`N_B, N_B_conv, f_B_conv, EA_bar_MeV, E_chem, nb_gap, EA_th_MeV`), writes **snapshot v5**
(header 100 B, payload 94 B/particle)
and prints a BARYON LEDGER block. `--no-baryons` turns all of that off and restores byte-identical
output. See §7.19 for the flag and §8 for the columns.

Three numbers from that block that are easy to misread:

- **`nb_gap`** is the gap between what the EOS thinks the baryon content is (`n_B(ρ_i)V_i`) and
  what the invariant says. It is **not noise and not mainly compression**: on a burning run ~98%
  of it is a *step* injected at the flip, because m and ρ do not change but the EOS does
  (SPEC §24.1). Quote it with every baryon number. It is identically 0 for pp/poly.
- **The E/A fall is not all release.** Of a measured 64.400 MeV/baryon fall, 54.377 is conversion
  and 10.023 (15.6%) is the PdV cooling of the expanding remnant at frozen species.
- **`E_chem` falling and `E_int` rising do not cancel exactly**, and nothing here claims they do:
  E_chem prices the conversion at zero pressure, the deposit prices it at the front. Measured
  residual −0.0053 (−3.05%), printed with its explanation.

### (d) `--burn-speed` is the answer, and it is a choice

Everything above is downstream of one flag. At a generous **laminar** deflagration speed the same
run converts essentially nothing:

```powershell
.\sph_newtonian.exe binary --star0 runs\ns14_1k.bin --star1 runs\qs14_1k.bin `
                 --cond 1 --burn-speed 1000 --ri-frac 1.35 --tmax 400 --outdir runs\nsqs_defl1000
```
```
[binary] BURNING (ROADMAP #7b): converted MASS 0.00842528 / 2.8 Msun = 0.301% of the system (6 particles), first conversion at t = 333.513
[binary]   release Delta(E/A) = 161.233 MeV/baryon mass-weighted mean (range 155.405 - 165.260); energy deposited into u: E_burn = 0.00169426 code
```

6 particles in 400 code units = 2 ms, because 1000 km/s × 2 ms = 2 km against an interparticle
spacing of 2.1 km. Laminar burning is dynamically irrelevant on the merger timescale — which is
exactly the timescale argument Bucciantini et al. (2019, App. A) make when they neglect burning.
This code *demonstrates* that argument instead of assuming it, and that is what makes
`--no-burning` a legitimate comparison mode rather than a regression path.

Between those two answers there is nothing but the microphysics: laminar cm/s–km/s (Olinto 1987),
turbulence and instabilities accelerating it (Horvath & Benvenuto; Niebergal et al. 2010; Herzog
& Röpke 2011), possibly up to detonation. **Quote `--burn-speed` with every converted-mass number
you report.** It is the dominant uncertainty of the whole item, by orders of magnitude.

`--burn-speed contact` is the naive SPH rule ("convert when a converted neighbour is in the
kernel") and is kept only as a limiting case. It burns the star in ~1 code unit, a front speed of
several *c*. The code says so three times when you use it. It is not a fast-burning model; it is
no model at all.

### (e) Traps

**The front lights up before the contact latch.** In the run above the first conversion is at
t = 60.9 while `CONTACT` prints at t = 128.2. That is correct: ignition happens at first *kernel*
overlap, which is when SPH considers the two fluids to be touching, and with a surface h of ~1.8
code units (2.7 km) that precedes the COM criterion by a lot. It is a surface-smoothing artefact
of the resolution and it shrinks with N (t_first = 49.8 at N = 8k). The front *speed* is not
affected (SPEC §24.6).

**The drip threshold never fires at this resolution.** The lowest-density NS particle over the
whole run is 1.02e13 g/cc — 27× above drip. Equal-mass SPH cannot hold a crust, so every particle
is eligible and the threshold gates nothing. It is implemented and correct, but do not present it
as the operative physics: the front speed is.

**The release is a property of your quark EOS, not a constant.** B is a free parameter and
`--tov-match` rescales it, so `Delta(E/A)` moves with both. Report the EOS with the release.

**Everything downstream of the release is an upper bound.** There are no neutrino losses in this
code, and 155 MeV/baryon heats matter to where neutrino cooling competes with the dynamical time.
Temperatures, ejecta masses and remnant energetics from a burning run are all upper bounds.

**The gravitating-density objection survives.** A mixed-kind pair still has one species
carrying a 4–12% error in what gravitates (SPEC §21). Conversion does not touch it, and it cannot
be removed in Newtonian gravity. The code prints this on every mixed-kind run.

### (f) Two `qm` stars are also two species

`--tov-match` rescales B per target mass, so an unequal-mass `qm` pair is two different
strange-matter species — and under Witten the lower-E/A one converts the other. That is
modelled too (SPEC §24.7), and the gate keys on EOS identity rather than EOS *kind*:

```powershell
.\sph_newtonian.exe star --eos qm --M 1.0 --tov-match --n 900  --out runs\qm10.bin
.\sph_newtonian.exe star --eos qm --M 1.8 --tov-match --n 1622 --out runs\qm18.bin
.\sph_newtonian.exe binary --star0 runs\qm10.bin --star1 runs\qm18.bin `
                 --cond 1 --burn-speed 9000 --ri-frac 1.35 --tmax 200 --outdir runs\qmqm_demo
```
```
[binary]   two strange-matter SPECIES: E/A = 791.74 vs 804.59 MeV (delta = 12.85 MeV/baryon), surface density 0.0004498 vs 0.0004776 code. This is almost always an artefact of --tov-match rescaling B per target mass; for a single-material pair build both stars WITHOUT --tov-match, or give them the same mass.
[binary] BURNING ON (ROADMAP #7b): species 1 -> species 0
[binary]   threshold rho > 0.000477644 code = 2.95e+14 g/cc (= consumed species' surface density)
[binary] BURNING (ROADMAP #7b): converted MASS 0.75305 / 2.8 Msun = 26.895% of the system (679 particles), first conversion at t = 46.8621
[binary]   release Delta(E/A) = 12.235 MeV/baryon mass-weighted mean (range 11.118 - 12.817)
```

12 MeV/baryon, an order of magnitude below the nuclear-to-strange 155. There is no neutron drip
inside quark matter and no Coulomb barrier, so the threshold degenerates to the consumed species'
own surface density. As the message says, this configuration is almost always an artefact of the
matching device rather than a physical binary — no real pair has two bag constants. Build both
stars without `--tov-match` if you want one material.

### (g) The Witten gate applies here too

The product species must satisfy E/A < 930 MeV (Fe-56) at P = 0 or the conversion is
energetically forbidden. Star mode gates `qm` at build time (§6c), but that gate does not exist
for `--eos quark` and does not see a star file handed to `binary`, so it is re-checked on the EOS
the run actually uses. The KL2002 preset A quark star fails it:

```
CHECK FAILED (src/main.cpp:<line>): allow_unstable_sqm
  binary: burning is enabled but the PRODUCT species (spec 1) has E/A = 957.5 MeV >= 930 (Fe-56) at P = 0, so strange quark matter is NOT absolutely stable for these parameters and nuclear matter does not convert into it. The #7b conversion physics does not apply here. Use a lower bag constant, or --no-burning to run the unconverted configuration deliberately, or --allow-unstable-sqm to force it.
```

Preset B (ρ₀ = 4.116e14 g/cc) gives E/A = 829.20 MeV and passes. Both numbers are computed from
the EOS, not tabulated: `--eos quark` has no baryon variable of its own, so n_B is evaluated
through the full bag model it is the linearisation of (SPEC §24.3), which leaves P(ρ) and cs(ρ)
untouched and therefore leaves the KL2002 reproduction path untouched.

---

## 6h. Seeing the conversion front — `make_movie_views2.py --by-material`

The v4 per-particle tag `spec` is **mutable**: `burn_step()` flips a particle from nuclear to
quark matter the moment the front reaches it (SPEC §24), and the snapshot writer
stores the *live* value, so the tag counts really do move from frame to frame. `--by-material`
turns that into a picture:

> **hue = material, brightness = the field.**

One map per tag is computed for every panel. The field is normalised on the **same fixed scale**
the ordinary movie uses, both material colormaps are evaluated at that one normalised value, and
the two colours are mixed with the material fraction f of §6f (in `--mode slice`,
f = ρ₁/(ρ₀+ρ₁) in the plane). Colour therefore means exactly the same thing in every frame, and
the two per-material maps sum to the same field the single-material render draws. The ramps are
**blue/cyan = quark (strange) matter** and **orange/amber = nuclear matter** (`pp`, `poly`), the
standard colourblind-safe pair, neither ending in pure white so the densest matter keeps its hue.

**The ramp follows the material, not the tag.** It is looked up from each star's sidecar EOS kind
(`quark`/`qm` → blue, `pp`/`poly` → amber), so building the pair the other way round —
`--star0` the *quark* star — relabels the tags without touching what a colour means, and the
startup line records the mapping that was resolved:

```
[views] by-material: nuclear matter (tag 0, amber) and quark matter (tag 1, blue); t=0 counts ... / ..., final ... / ...
```

Two cases fall back to a fixed tag order (tag 0 amber, tag 1 blue): no star sidecars to read, and
a pair whose two tags are the *same* kind — two strange-matter species (§6g(f)), where the
hue separates species rather than materials and the labels carry the tag number.

Run on the §6g pair (2k particles, 9000 km/s, 202 snapshots):

```powershell
.\sph_newtonian.exe star --eos pp --pp SLy --M 1.4 --tov-match --n 2000 --out runs\ns14_2k.bin   # N=2015
.\sph_newtonian.exe star --eos qm --qm ABPR --M 1.4 --tov-match --n 2015 --out runs\qs14_2k.bin  # N=2031
.\sph_newtonian.exe binary --star0 runs\ns14_2k.bin --star1 runs\qs14_2k.bin `
                 --cond 1 --burn-speed 9000 --ri-frac 1.35 --tmax 400 --outdir runs\NSQS_vis
python analysis\make_movie_views2.py --run runs\NSQS_vis --by-material --span 40 --every 2 --fps 20
python analysis\make_movie_views2.py --run runs\NSQS_vis --mode slice --by-material --span 40 --every 2
python analysis\make_movie_views2.py --run runs\NSQS_vis --single polar --by-material --span 40 --every 2
```

The first movie is the four-panel view in projection, the second the same in a slice, the third
one large face-on panel. On this run the tag counts go from 2015 / 2031 at t = 0 to 0 / 4046 in
the last snapshot, and the mass budget closes to 8.9e−16 M_⊙.

What the conversion looks like in the orbital plane on that run: two cleanly separated discs at
t = 0 (amber NS, blue QS); a blue
rind creeping over the amber star from the contact side from t ≈ 0.24 ms; a shrinking amber core
at t ≈ 0.99 ms; and by t ≈ 1.5 ms nothing but blue quark matter apart from a couple of amber tidal
clumps that the front reaches last. Thermally the
still-nuclear core stays cold while the just-converted shell is the hottest matter, with a peak
effective temperature of 57.4 MeV (Γ_th = 1.75); the shipped renderer draws no temperature field,
and `temperature.py` reports the peak.

### No black hole, and a mass budget instead

A `sph_newtonian binary` run has no black hole, so the panels draw no absorbing boundary and the strip has
no `M_BH` or accreted cell (§6f). The two tag rows of the strip are equal at t = 0 and answer
different questions. The **material** cells follow the mutable `spec` tag: they move as the
conversion front runs (1.400/1.400 → 0.000/2.800 M_⊙ over this run). The **`from star 0` /
`from star 1`** cells follow the `star` tag, fixed at birth, so they never move at all here — they
measure mixing, not conversion.

**Limitation — the blend inside one kernel.** Where the two materials overlap within a smoothing
length, f is intermediate and the pixel is a mix of amber and blue, which reads as a washed-out
grey-lilac. That is honest (the SPH fields there genuinely are a mixture) but it means the front
is never a *sharp* line: it is smeared over ~2h ≈ 4 km at 2k particles, the same resolution limit
that makes ignition precede the contact latch in §6g(e). Sharpen it with more particles, not with
a finer `--grid`. Two further consequences worth knowing: a `--mode slice` panel is a plane, so a
converted patch out of that plane does not appear in it (`proj` and `column` integrate the whole
line of sight); and where brightness → 0 (vacuum) hue carries no information, by construction —
dark means "no field here", never "no material here".

---

## 7. Parameter guide

One subsection per physics knob: what it does, default, sane range, and what changing it costs.

### 7.1 `--n` (resolution)
Target particle count; default 17256 (the paper's N). Cost scales ~N² per step (direct-sum
gravity) and mildly in step count: full B30 is 3.2 s at N=2021 vs ~360 s at 17k. 2000 is fine for
pipeline tests and qualitative outcomes (REPORT §5 T7: completeness 1.0 at both; t_last 0.835 ms at 2k vs
0.889 ms at 17k); use 17256 for science numbers. Ejecta/strangelet statistics need more than 17k
— at 17–20k the unbound set is only tens of particles, so `ejecta.py` reports a
counting error of ~14% on it (§6d).

### 7.2 `--alpha`, `--beta` (constant viscosity)
Monaghan–Gingold coefficients, defaults 1 and 2 (LK99b convention; the letter does not state them).
They set shock dissipation and, via the Courant signal speed, the timestep. Sane range α ~ 0.5–1.5,
β = 2α. Only meaningful with `--visc const`; ignored under `--visc td`.

### 7.3 `--visc td` + `--alphamin`/`--alphamax`
Morris & Monaghan (1997) per-particle α_i(t): decays toward `--alphamin` (0.1) on a few
sound-crossing times, driven up toward `--alphamax` (1.5) by compression (−div v), β_i = 2α_i.
Less viscous where nothing is happening — in NS30 at 17k it preserves ~2.9% more disc mass than
constant-α (0.1685 vs 0.1637 M_sun) and makes B30 ~2.4 MeV hotter with +3% completion time.
Costs: extra gradient estimators in the density pass (~few % wall). Watch
`alpha_mean`/`alpha_max` in diag.csv: mean should hug α_min during inspiral and spike during
stripping (§5e table).

**Which scheme to use, and why the default is not it.** The defaults — `--visc const`, α=1, β=2,
no Balsara, no conductivity — exist to keep merge mode on the code path of the KL2002 reproduction
(SPEC §19). That is a *reproducibility contract*, not a statement that they are the best
numerics. For a star that may disrupt they are the worse choice: constant-α applies full viscosity
to smooth shearing flow, which is exactly the tail-and-disc regime, and the measured cost is
~2.9% of the surviving mass (NS30 at 17k: 0.1637 vs 0.1685 M_sun under td+Balsara).

So: for a **quark-star** run reproducing the paper, keep the defaults. For a **neutron star**
(`--eos poly` or `--eos pp`), where the question is how much mass survives, use

```
--visc td --balsara
```

Add `--cond 1` only if the run reports a nonzero u-clamp count; conductivity exists to cure that
(§7.5) and a healthy pp run reports zero clamps, in which case it buys nothing.

### 7.4 `--balsara`
Balsara (1995) shear switch: suppresses Π_ij where |curl v| dominates |div v| (shear ≠ shock).
Off by default **in merge mode**; in `sph_newtonian binary` it is ON by default and the flag to disable it
is `--no-balsara` (§4.2b). Combine with either viscosity scheme for disc-forming runs (NS30-type)
to avoid artificial disc spreading. Costs the same gradient estimators as td (shared).

### 7.5 `--cond <alpha_u>`
Price (2008) artificial conductivity in the energy equation, pair-antisymmetric (conserves Σmu
exactly), signal speed √(|P_i−P_j|/ρ̄). Default 0 = off; α_u = 1 is the standard choice. Thermal
only — with `--cold` it is a hard error (§9.1). Smooths u across contact discontinuities; at 2k it
cuts the u-clamp incidence from 2.7% of kicks to 0.06%. Adds an O(N²)-free pair
term — negligible cost.

### 7.6 `--gammath`
Γ_th of the hybrid EOS P = P_cold + (Γ_th−1)ρu_th (thermal pressure of shocked material), default
1.75, must be > 1. Physical range ~4/3 (radiation-like) to 2 (stiff). Higher Γ_th → more thermal
pressure support → slightly puffier
streams. Ignored (but still validated) under `--cold`.

### 7.7 `--cold`
Switches the thermal track off entirely: u never evolved or used, v2 snapshots, base 21 diag
columns — the exact pre-thermal code path (§2; for a quark star add `--qm-no-cohesive`, §4). Use
it for regression tests and for exact KL2002-reproduction runs (the paper's EOS is strictly barotropic,
zero-temperature). Cold runs are a few % faster and their AV does no heating (momentum-only).

### 7.8 `--racc`
Absorbing-boundary radius in units of r_g = 2M_BH; default 1.5 (the photon orbit, = 3 GM/c²).
Tested range 1.05–2.0 (the paper's insensitivity band): outcome identical, completion time changes
< 5% with no monotonic trend. **Cost warning:** deep boundaries are expensive — the BH-proximity
dt criterion tightens, B30 at `--racc 1.05` took 3.4× the steps and ~2.8× the wall time of the
default (REPORT §3).

### 7.9 `--sep-mult`
Scales the preset initial separation r_i. Default 1.0. Values > 1 (e.g. 1.5 with `--norad
--noacc`) give wide-orbit control runs; the paper's insensitivity-to-separation claim was tested
this way. Values < 1 start deeper in the potential — note the presets already start near the
test-particle ISCO (3 r_g; B30: r_i = 40.63 vs ISCO at 40.0), so even modest reductions plunge
almost immediately (0.6 plunges within ~3 code units, §9.5); small enough values put fluid inside
r_acc at t=0 (absorbed in a pre-loop sweep) or, with `--noacc`, inside r_g (instant dt abort). The
initial orbit is always *circular* at r_i·sep_mult by construction.

### 7.10 `--pot`
`pw` (default): Paczyński–Wiita, exact ISCO at 6GM/c², the paper's primary potential. `kl`:
Kluźniak–Lee exponential form with the tex eq.-2 **sign corrected** (SPEC §6), Schwarzschild
epicyclic ratio κ/Ω = √(1−3r_g/r) (verified: §4.3). Outcome is potential-insensitive; timing is
not — KL completes B30 ~33% earlier (0.60 vs 0.89 ms at 17k). Both grow r_g as the BH swallows mass.

### 7.11 `--norad`, `--noacc`
**Merge mode.** `sph_newtonian binary` accepts `--norad` but not `--noacc`: with no black hole there is no
absorbing boundary to disable (it is off unconditionally).

`--norad` disables the GW bulk-drag (otherwise active until the preset t_rad; diag `rad_on` shows
the state). `--noacc` disables the absorbing boundary. Together with a wide orbit they form the
SPEC §15(e) conservation control. Recorded run (0.9 s):

```powershell
.\sph_newtonian.exe merge --run B30 --star runs\manual_star_B.bin --norad --noacc --sep-mult 1.5 --tmax 40 --outdir runs\manual_ctrl
```

diag.csv first/last rows: `Jz` 45.2601402872 → 45.2601402872 (drift 0.0e+00 to all 12 digits),
`P_x/P_y` at 1e-14 machine noise. **Do not use `--noacc` on a plunging orbit**: with no boundary,
fluid piles onto r_g where the PW force diverges; dt collapses geometrically and the run aborts by
design (§9.5). `--noacc` also changes the stop rule: the run ends exactly at `--tmax` (no 2× cap).

### 7.12 `--tmax`
**Merge mode.** The stop rule and the 2× cap below are merge-only. `sph_newtonian binary` runs a plain
`while (t < tmax)` — no cap, no early stop — and its *default* tmax is `t_rad + 2·P_orb`, which is
~4000 code units, twenty times the short examples in §4.2b. Set it deliberately there.

Overrides the preset t_f (code units, > 0). The stop rule (SPEC §9 "runs to t_f or until all fluid
is accreted, whichever is later" + a code-added hard cap): integrate while `t < tmax`, **or** — if
accretion is enabled and fluid survives — up to `2×tmax`. Consequences you will observe: a quark
run with `--tmax 30` runs to t=60 (fluid still alive at 30); the full B30 preset (t_f=143.9) ends
at t=170 the moment the last particle is swallowed; NS30 always ends at the 2× cap because its disc
never finishes accreting. Snapshots are written every 2.0 code units regardless.

Hitting the 2× cap is exactly the case where the ejecta is **not yet saturated** — the stop is
numerical, not physical. If the surviving mass is the point of the run, raise `--tmax` until
`ejecta.py`'s plateau check reports CONVERGED (§6d); NS30 at the preset t_f=400 does not.

### 7.13b `--pp <name>` (which piecewise-polytrope fit)

Only meaningful with `--eos pp`. Selects one of the 34 four-parameter fits of Read et al.
(2009) Table III; the crust is fixed and identical for all of them. What changes is the core:

| fit | M_max (M_sun) | R₁.₄ (km) | |
|---|---|---|---|
| `AP1` | 1.656 | 9.19 | most compact |
| `BPAL12` | 1.449 | 10.09 | lowest M_max |
| `WFF1` | 2.127 | 10.42 | small radius, high M_max |
| **`SLy`** | **2.049** | **11.71** | **default** |
| `H4` | 2.015 | 13.96 | hyperonic, large radius |
| `MS1b` | 2.747 | 14.54 | |
| `MS1` | 2.752 | 14.93 | highest M_max |
| `PS` | 1.728 | 16.05 | largest radius, modest M_max |

Table III's FIT values (§6b d). Note that M_max and R₁.₄ do **not** rank together: `WFF1` has a
higher maximum mass than `SLy` but a smaller radius, and `PS` has the largest radius in the set
with one of the lowest maximum masses. So there is no single "stiffest" fit — say which axis you
mean. For compactness M/R, which is what governs tidal disruption, `AP1` and `WFF1` sit at one end
and `PS` at the other.

Practical guidance: vary `--pp` to test how a result depends on the NS EOS, and keep everything
else fixed. A stiffer fit gives a larger, less compact star, which is disrupted more easily by
tidal forces — so the fit choice matters most for anything involving disruption or mass
transfer, and least for the deep-core dynamics. If you need a mass above ≈ 2.0 M_sun you must
pick a stiffer fit; the error message in §9.3b names the limit of whichever fit you chose.

Note that `--Rkm` is **not** accepted as an input here: the EOS determines the radius. That is
the difference from `--eos poly` (§6), where the radius is a free parameter you supply.

### 7.13 `--threads` (and determinism)
OpenMP thread count; 0/omitted = all cores. Forces are per-particle full loops with fixed traversal
order and no reduction races, so **results are identical across thread counts** — verified:

```powershell
.\sph_newtonian.exe merge --run B30 --star runs\manual_star_B.bin --tmax 20 --threads 1 --outdir runs\manual_det_t1
.\sph_newtonian.exe merge --run B30 --star runs\manual_star_B.bin --tmax 20 --threads 4 --outdir runs\manual_det_t4
fc.exe /b runs\manual_det_t1\diag.csv runs\manual_det_t4\diag.csv
```
```
Comparing files RUNS\MANUAL_DET_T1\diag.csv and RUNS\MANUAL_DET_T4\DIAG.CSV
FC: no differences encountered
```

(1 thread: 3.7 s; 4 threads: 1.2 s for this 140-step run.) There is no RNG anywhere; reruns on the
same binary/hardware reproduce bytes.

### 7.14 `--auto-geom` (merge geometry, derived)

Derives **both** r_i and t_rad from the star's actual radius, the actual masses and the Table-1
scaling rule (SPEC §7), instead of making you do the arithmetic §4.1 spells out by hand. Use it
whenever `--mbh` or the star differs from the preset, which is the common case as soon as you stop
reproducing the paper. Hard error combined with `--ri`, `--sep-mult` or `--trad` — those are the
by-hand route and mixing the two would leave it ambiguous which won. Also a hard error if the star
sidecar carries no positive `Rnom_km`, since there is then no radius to scale from. Logged as
`auto_geom` in `run_info.json`.

Precedence for r_i in merge mode is `--auto-geom` > `--ri` > `--sep-mult`. `--ri` sets the
separation in code units directly; `--sep-mult` multiplies the preset's. `--run custom` requires
either `--auto-geom` or both `--ri` and `--trad`, because it supplies no geometry of its own (§4.4).

### 7.15 `--ri-frac` (binary geometry) and why the §4.1 t_rad fractions do not transfer

In `sph_newtonian binary` the start separation is set as a multiple of the **measured** contact separation
R99₀+R99₁, not of a preset. `2.0` (the default) is a real inspiral of a few thousand code units;
`1.35` starts near contact and merges in a few orbits, which is what you want for a cheap test.

The drag timescale is `t_insp·(1−(r_c/r_i)⁴)` — the point-mass time to actually *reach* contact,
0.9375·t_insp at the default. The BH-case fractions of §4.1 (0.2316/0.2033) are calibrated on a
star being swallowed whole by a much heavier companion and deliberately do **not** transfer:
applied here they switch the drag off about a quarter of the way in and leave the pair orbiting
indefinitely.

### 7.16 EOS-parameter knobs (`--qm`, `--B14`, `--a4`, `--gap`, `--ms`, `--allow-unstable-sqm`)

`--qm` picks one of the four parameter sets in §4.4; the other four flags override individual
fields of it. They apply to `--eos qm` only, and on any other EOS they print a NOTE and are
ignored (§4.1) — worth knowing because `--eos quark --B14 140` looks like it should work: kind 0
*is* a bag model, but its bag constant is set through `--rho0-cgs`, not `--B14`.

`--allow-unstable-sqm` is not a numerical knob but a physics override: it lets you build a star
whose parameters put E/A above the 930 MeV Witten threshold, i.e. one that could not exist as a
bare strange star (§6c, §9.10). Reach for it only for deliberate parameter-space work, and never
report the result as a strange star.

### 7.17 `--gammath-b` and `--no-burning` (binary, two materials)

`--gammath-b` sets Γ_th for species 1. It **only bites on a genuinely two-material pair**: the
value is read inside the mixed-EOS branch of the force loop, so on an identical pair every
particle uses `--gammath` and this is silently inert (§4.2b). A value ≤ 1 is also silently
ignored, unlike `--gammath` where it is a hard error.

`--no-burning` switches strange-matter conversion **off**. Conversion (SPEC §24) is
**on by default** whenever the pair can convert, so
this flag opts out of physics. It keys on `!same_eos`, not on EOS
*kind*: two `qm` stars with different bag constants are two strange-matter species and burn
too (§6g, SPEC §24.7).

It is supported because NS–QS *without* burning is the published baseline — Bucciantini et al.
2019, Appendix A of arXiv:1908.02501, neglects burning explicitly on timescale grounds — and this
code shows that argument is right at laminar speeds rather than assuming it (§6g).

The one objection to mixed pairs that conversion does **not** remove is the
gravitating-density one: the quark EOS treats the code density as energy density and the
polytropes treat it as rest mass (SPEC §21). That is printed on every mixed-kind run, burning or
not, and cannot be removed in Newtonian gravity.

### 7.18 `--burn-speed` (and `--burn-match`)

The single most consequential knob in the code, and the only one whose *range* is the honest
answer rather than its value. Accepts `defl` (default, 1000 km/s), `det` (local sound speed of
the burnt material, ~0.58 c — a detonation proxy), `contact` (the naive kernel rule; see below),
or a number in **km/s**.

Measured on the same 1.4+1.4 M☉ NS–QS pair at N ≈ 2k, `--tmax 400`:

| `--burn-speed` | converted mass | fraction of the system |
|---|---|---|
| `1000` (= `defl`) | 0.0084 M☉ | 0.30% |
| `9000` | 1.400 M☉ | 50.0% (the whole NS) |
| `contact` | 1.400 M☉ | 50.0%, in ~1 code unit |

Nothing about the code changed between those rows. Laminar deflagration is dynamically
irrelevant on a merger timescale; a turbulently accelerated front converts everything. The
microphysics that picks between them — weak-interaction rate, thermal conduction, neutron
diffusion, hydrodynamic instabilities — is not in this code and spans orders of magnitude in the
literature. **Report the flag value with the result.**

Sanity bounds: the front cannot exceed *c* (checked), and `contact` is not a fast model but the
absence of one — it advances one kernel per step, which here is a front at several *c*. Use it
only as a limiting case, and never as a prediction.

`--burn-match` picks the thermodynamic matching across the front: `p` (constant pressure,
deflagration, default) or `nb` (constant baryon density, a *proxy* for a detonation, not the
Chapman–Jouguet condition). They give different releases — 154.36 vs 153.44 MeV/baryon
mass-weighted mean on the same run, with `nb` reaching down to 102 MeV in the low-density
material — so pick the one that matches your front model rather than averaging them.

### 7.19 `--baryons` / `--no-baryons` (the baryon ledger) and `--burn-mN`

**What it is.** Under Witten conversion the conserved quantity is BARYON NUMBER, not mass; what
changes is the energy per baryon. `sum m_i` cannot report on that — `burn_step` never touches it,
so it is a sum over a constant array, and on a mixed pair it is not even a physical quantity
(it adds nuclear particles priced in rest mass to quark particles priced in energy). `--baryons`
turns on the **baryon ledger** of SPEC §25: a per-particle invariant N_B,i frozen once at star
construction and never recomputed.

**Availability and defaults — they differ per mode, deliberately:**

| mode | default | flag |
|---|---|---|
| `sph_newtonian star` | **off** | `--baryons` builds the invariant on the relaxed star and writes a **v5** star file that carries it. This is the ONLY way to get `NB_source = star_file` later |
| `sph_newtonian merge` | **off** | `--baryons`. Off by default so the KL2002 regression is untouched; a v5 star file's invariant is **ignored** without it, and the run says so |
| `sph_newtonian binary` | **on whenever burning is live** | `--baryons` forces it on for a non-burning pair; `--no-baryons` forces it off and restores byte-identical output |

`--burn-mN <MeV>` (default 939.56542052) sets the mass per baryon. It plays **two** roles and
they are the same number by construction: the rest-mass kinds' unpinned m_B (Read et al. define
ρ = m_B n_B without fixing m_B), and the unit the baryon COUNT is expressed in. It is accepted in
all three modes; `star` prints a NOTE if you pass it without `--baryons`, where it would do
nothing. Changing it is how you measure the ~0.1% convention sensitivity; `mN_MeV` is recorded in
every output so the choice is auditable.

**Provenance is graded and never silent** (`NB_source`):

| value | meaning |
|---|---|
| `star_file` / `star_construction` | set on the relaxed, cold star. What you want |
| `derived_at_load` | no stored invariant, star file has t = 0. Derived from the run's first density pass and frozen. Exact for pp/poly; for quark kinds it differs from construction only by h re-adaptation (~0.06% measured). Printed as a NOTE |
| `derived_at_load_from_evolved_state` | an EVOLVED snapshot was used as input. Loud `*** WARNING ***`; every baryon figure carries the documented ~14% compression drift. Label them as derived |

**Cost, stated plainly.** Turning the ledger on makes a burning run's snapshots **v5**, which is
8N+8 bytes larger than v4, so they are *not* byte-identical to the v4 files of the same run
without the ledger. Every field
the two versions share is bit-identical (verified, 102 snapshots × 13 fields, 0 mismatches), the
29 `diag.csv` columns that precede the ledger columns are byte-equal, and `--no-baryons` restores
exact byte identity.

**What to read out of it:** §6g(c) for the three numbers that are easy to misread (`nb_gap`, the
E/A decomposition, and why E_chem's fall ≠ E_burn), §8 for the columns, and SPEC §25 for the
contract. Two things it does **not** establish, and both are printed by the code:
`sum N_B` is constant *because it is a constant array*, not because the hydrodynamics conserves
baryons; and `sum m_i` is the **Newtonian** mass sum, not a gravitational mass — on a
`--tov-match` star the absolute baryon count is a further ~10–13% low (SPEC §25.7), reported as
`N_B_tov_object` and applied to nothing.

---

## 8. Outputs reference

Byte-level detail: SPEC §12 (base formats), SPEC §17 (v3/thermal additions), SPEC §23 (v4/binary)
and SPEC §25 (v5/baryon ledger). What a **merge** run directory contains:

> **Snapshot v5 (SPEC §25.2), written only when the baryon ledger is live.** Header **100 B** =
> the v4 header (92 B: magic `SPHQ`, int32 version, float64 t, M_BH, bh_pos[3], bh_vel[3], S_z,
> int32 N, int32 nstar, int32 flags) **+ float64 m_n [MeV]**. Payload **94 B/particle** = v4's
> 86 B **+ float64 mB[N] at the very end**, after the two uint8 tag arrays. File size is exactly
> **100 + 94N**. `flags` bit 3 (value 8) marks the ledger live (bits 0/1/2 are hasBH / thermal /
> mixeos). `mB` is N_B·m_n in code mass units; the COUNT is `mB × 1.1154161351872925e60 / m_n`.
> Because mB is CONSTANT in time, the t = 0 file plus the `id` column describes the whole run.
> **Both readers reject a v5 file whose `mB` contains a negative or non-finite entry**, and both
> reject `m_n ≤ 0` — a poisoned constant array would never be caught by a conservation test.
> v2/v3/v4 are unchanged and still load in both readers.

| file | contents |
|---|---|
| `diag.csv` | one row per step. Base 21 columns `t, dt, N_alive, M_BH, M_fluid, x_BH, y_BH, x_Sc, y_Sc, sep, v_rel, E_kin, E_selfgrav, E_BHpot, Jz, S_z, P_x, P_y, A_plus, A_cross, rad_on`; thermal runs append `E_int, u_th_max, E_int_acc, E_uclamp`; `--visc td` runs append `alpha_mean, alpha_max`; `--baryons` runs append `N_B, N_B_acc, EA_bar_MeV, E_chem, nb_gap, EA_th_MeV`; every run then ends with `E_grav_soft, E_rad, E_kin_acc, E_grav_acc`. Full glossary: §5(e) |
| `snap_0000.bin … snap_NNNN.bin` | snapshots every 2.0 code units (~10 µs), plus `snap_final.bin` at the end. Little-endian: magic `SPHQ`, int32 version (**2** cold / **3** thermal / **4** binary mode / **5** with the baryon ledger, see above), float64 t, M_BH, bh_pos[3], bh_vel[3], S_z, int32 N, int32 id[N] (persistent ids), then SoA float64 arrays x,y,z,vx,vy,vz,m,rho,h[N] (+ u[N] in v3 and v4). **v4** additionally writes int32 nstar and int32 flags in the header, and two uint8 arrays after the float64 block: `spec[N]` (material tag 0/1) and `star[N]` (which star the particle came from). Sizes, all verified against bytes on disk: **v2 = 84 + 76N**, **v3 = 84 + 84N**, **v4 = 92 + 86N**. Read with `analysis/reader.py` (`read_snapshot`, accepts v2 to v5; `.spec`/`.star` are `None` on v2/v3 and `.nstar` is 1) |
| `accretion.csv` | one row per absorbed particle: `t, id, m, s, dJz` (distance at absorption; orbital angular momentum about the BH dropped into S_z) |
| `run_info.json` | full parameter + result receipt. Keys: `run, pot, star_file, N_initial, N_final, M_BH_initial, M_BH_final, M_fluid_final, S_z_final, r_i, sep_mult, racc_mult, alpha, beta, t_rad, t_f_preset, tmax, t_end, t_accretion_complete` (−1 if never complete), `rad_enabled, acc_enabled, thermal, gamma_th, E_int_accreted, u_kicks, u_clamps, E_uclamp, visc, balsara, cond_alpha, alphamin, alphamax, steps, wall_seconds`, plus `M_BH_preset, mbh_override` (after `M_BH_initial`), `auto_geom` (after `sep_mult`), `t_rad_preset, trad_override` (after `t_rad`) and `gw_drag_energy_removed_Msun, gw_drag_is_an_energy_sink, E_kin_accreted, E_grav_binding_accreted, m_mB_bitwise_audit_pass, m_mB_bitwise_audit_particles` (before `steps`). A `--baryons` run appends the ledger block (SPEC §25) |

A **`sph_newtonian binary`** run writes the same three names with different contents:

| file | contents |
|---|---|
| `snap_%04d.bin` | snapshot **v4** (see above; **v5** when the baryon ledger is live, which is the default on a burning run), starting at `snap_0000` = **t = 0**, plus `snap_final.bin` |
| `diag.csv` | 21 base columns, deliberately reusing merge's column *names* where a two-star analogue exists: `t, dt, N_alive, M_fluid, M_star0, M_star1, x_c0, y_c0, x_c1, y_c1, sep, v_rel, E_kin, E_selfgrav, Jz, P_x, P_y, A_plus, A_cross, rad_on, uth_max`; a thermal run (the default) appends `E_int, E_uclamp` and `--visc td` appends
`alpha_mean, alpha_max`; a run with strange-matter conversion live (§6g) appends `M_conv, f_conv, E_burn, N_conv` after those; a run with the **baryon ledger** live (§7.19) appends seven more — `N_B, N_B_conv, f_B_conv, EA_bar_MeV, E_chem, nb_gap, EA_th_MeV` (merge mode instead appends `N_B, N_B_acc, EA_bar_MeV, E_chem, nb_gap, EA_th_MeV`, since merge cannot burn but can accrete); and every run ends with `E_grav_soft, E_rad` (the softened self-gravity energy, negative for a bound system, and the cumulative GW-drag energy removed). In this mode `E_selfgrav` has the opposite sign to merge mode's (SPEC §24.10), so form an energy-closure sum from `E_kin + E_grav_soft + E_int`. **`N_B` alone is not the conserved quantity on a merge run — `N_B + N_B_acc` is**, and `analysis/baryons.py` / `verify_run.py` read both. **Why `E_int` matters:** a cold-looking stellar interior in a
temperature plot is normally correct — during inspiral the star is in near-equilibrium, so
`u` tracks `u_cold` to ~5e-4 and `u_th` is genuinely zero. `E_int` plus `E_uclamp` is how you
tell that apart from a numerical problem: on a closed system (two isolated stars, `--norad`)
the total energy drift is ~0.2% and *oscillates* with the stellar pulsation rather than
accumulating, and the `u >= 0` clamp fires zero times. If `E_uclamp` is ever non-zero, or
`E_int` trends monotonically, that is the signal to distrust the thermal field. `sep`/`v_rel` are between the two stellar COMs, not star-to-BH. **There is no `M_BH` column**: `verify_run.py` and `ejecta.py` treat the hole as absent on such a run, and `plot_accretion.py`, which keys on that column, does not work on binary runs |
| `run_info.json` | Keys: `mode, star0, star1, eos0, eos1, mixeos, nstar, no_burning, snapshot_version, N_initial, N_final, M_star0, M_star1, M_total, R99_star0, R99_star1, contact_sep, r_i, ri_frac, Omega0, P_orb, t_insp, t_rad, tmax, t_end, merged, thermal, gamma_th, gamma_th_b, visc, balsara, cond_alpha, alphamin, alphamax, alpha, beta, rad_enabled, steps, wall_seconds`, plus the conversion fields `burning, burn_possible, burn_from_spec, burn_to_spec, burn_EoverA_product_MeV, burn_match, burn_speed_arg, burn_speed_code, burn_speed_kms, burn_front_resolution_limited, burn_threshold_code, burn_threshold_gcc, burn_threshold_from_eos, burn_mN_MeV, M_converted, M_converted_frac, N_converted, n_endothermic_refused, E_burn, burn_t_first, burn_dEA_mean_MeV, burn_dEA_min_MeV, burn_dEA_max_MeV, burn_release_is_upper_bound_no_neutrino_losses` (present with `burning: 0` when conversion is off, so the receipt exists either way). Further keys record the thermal clamp counters (`u_kicks, u_clamps, E_uclamp`), the GW-drag energy (`gw_drag_*`), the run-end mass audit (`m_mB_bitwise_audit_*`), the measured front-speed calibration (`burn_calib*`, `burn_delivered_*`) and, with the baryon ledger, the ledger totals (SPEC §25). Note `star0`/`star1` rather than merge's `star_file`, and **no `rho0`** — hence `plot_frames.py` needs an explicit `--rho0` on binary runs. `merged` latches at **contact**, not coalescence (§4.2b) |

A **star** build writes four files:

| file | contents |
|---|---|
| `<out>` | the star: snapshot v2 (v5 with `--baryons`) with M_BH = 0, t = 0 (small residual relaxation velocities remain; `merge` overwrites them with the orbital motion) |
| `<out>.json` | EOS + validation sidecar (`merge` reads the EOS from it): `eos, rho0, K, gamma, M, M_ode, R_ode, rhoc_ode, rhoc_sph, rhoc_err_pct, Rnom_km, N, h_surface, tov_matched` (+ `rho0_phys, rho0_eff, R_tov_km, M_grav` when TOV-matched; + the `pp_` block for `--eos pp`, where `R_tov_km`/`M_grav` appear but `rho0_phys`/`rho0_eff` do not; + an 11-key `qm_` block for `--eos qm` — `qm_name, qm_B14, qm_a4, qm_gap, qm_ms, qm_B14_published, qm_B_scale, qm_mu_surface, qm_nB_surface, qm_nB_centre, qm_EoverA_MeV` — which behaves like `pp` here. **For both `pp` and `qm`, `rho0` and `K` are written as 0**: they are the quark-EOS fields and reading them as a density is a bug, which is why analysis code must recompute the kind-3 surface level with `temperature.qm_surface_rho_code()`). Field meanings: §5(a) |
| `<out>.profile.csv` | the hydrostatic ODE solution: `r_code, rho_code, m_enc` |
| `<out>.binned.csv` | relaxed-star check: equal-count-binned SPH ρ(r) vs the ODE: `r_mid, rho_sph_binned, rho_ode` |

Analysis outputs land in the run directory by default: `frames.png`, `gw.png`, `accretion.png`,
`movie_views_<mode>.mp4`; `verify_run.py` and `ejecta.py` print to stdout (redirect to keep them — `ejecta.py`
takes `--json` for a machine-readable form of the same content).

---

## 9. Troubleshooting

Real errors with their causes. All `CHECK FAILED` aborts print the failing source location, then
the failed condition, then the message. The listings show the location as `src/main.cpp:<line>`:
the real output carries the path as it was given to the compiler (with `build.ps1`, the full path
of your clone) and the current line number.

**9.1 `--cond` with `--cold`** — conductivity acts on u, which cold mode does not evolve:
```
> .\sph_newtonian.exe merge --run B30 --star runs\manual_star_B.bin --cold --cond 1 --outdir runs\manual_err
CHECK FAILED (src/main.cpp:<line>): !(condA > 0.0 && cold)
  --cond requires the thermal track: artificial conductivity acts on u, which --cold does not evolve. Remove --cold or drop --cond.
```

**9.2 `--tov-match` with `--eos poly`** — the polytrope radius is already free; pass R_TOV by hand:
```
> .\sph_newtonian.exe star --preset B --eos poly --tov-match --out runs\manual_err_star.bin
CHECK FAILED (src/main.cpp:<line>): !(tovmatch && !strcmp(eoss, "poly"))
  --tov-match is not applicable to --eos poly: the polytrope radius is already a free input — pass the TOV radius directly via --Rkm
```

**9.3 M above the TOV maximum mass** — no TOV solution exists at that surface density:
```
> .\sph_newtonian.exe star --preset B --n 2000 --tov-match --M 2.5 --out runs\manual_err_star.bin
CHECK FAILED (src/main.cpp:<line>): Mmax >= Mtarget
  tov-match: M_target=2.5 Msun exceeds the TOV maximum mass M_max=2.00204 Msun for rho0_phys=0.000666467 (code units); reduce --M or the surface density
```
(The message quotes the actual M_max — for preset B, 2.002 M_sun. M_max ∝ ρ₀^(−1/2), so to support a heavier star *lower* the surface density via `--rho0-cgs`.)

**9.3b M above the maximum mass of a piecewise-polytrope fit** — same idea, but the limit
belongs to the chosen fit rather than to a surface density:
```
> .\sph_newtonian.exe star --eos pp --pp SLy --M 2.2 --tov-match --n 200 --out runs\manual_err_star.bin
CHECK FAILED (src/main.cpp:<line>): Mtarget <= Mmax_out
  tov_solve_gen: M_target=2.2 Msun exceeds the TOV maximum mass 2.04843 Msun of this piecewise polytrope (at rho_c=2.0021e+15 g/cc). Lower --M or pick a stiffer --pp fit.
```
The quoted M_max is refined off the scan grid, so it is the real maximum and not a slightly
low grid sample — a target just under it is accepted rather than wrongly rejected. To go
heavier, choose a stiffer fit: `MS1`/`MS1b` reach ≈ 2.75 M_sun, `MPA1` ≈ 2.46, `AP3` ≈ 2.37.

**9.3c Wrong EOS silently used in a merge** — always check the first line of merge output for
a piecewise-polytrope star:
```
[merge] EOS: piecewise polytrope, log10 p1=34.3840 Gamma=3.005/2.988/2.851 lambda=0.5318225473 (rebuilt from sidecar)
```
If it is missing, the sidecar was not found or not recognised and the run is using a different
EOS. A related symptom is a nonzero u-clamp count in the closing `[merge] thermal:` line —
a correct piecewise star reports **0 clamps**, because the cold-energy reference matches the
EOS exactly. Anything else means the segment table or `pp_lambda` did not round-trip.

**9.4 Missing/unreadable star file** (wrong path, or not an SPHQ snapshot):
```
> .\sph_newtonian.exe merge --run B30 --star runs\no_such_star.bin --outdir runs\manual_err
CHECK FAILED (src/main.cpp:<line>): read_snapshot(starfile, S)
  cannot read star file runs\no_such_star.bin
```

**9.5 The `--noacc` dt-collapse abort** — with the boundary off, fluid stalls at r_g where the PW
force diverges; dt shrinks below 1e-12 and the run aborts deliberately (dt progress guard, SPEC §11
note). Reproduced on a plunging orbit:
```
> .\sph_newtonian.exe merge --run B30 --star runs\manual_star_B.bin --noacc --sep-mult 0.6 --tmax 200 --outdir runs\manual_noacc_abort
CHECK FAILED (src/main.cpp:<line>): dt > 1e-12 * std::max(1.0, S.t)
  timestep collapsed (dt=2.73126e-12 at t=2.98634986528, N=2021): fluid stalled at r_g? (reachable with --noacc on a plunging orbit)
```
Fix: keep accretion on for plunging orbits; use `--noacc` only on wide orbits (`--sep-mult` ≥ 1).

**9.6 Unknown preset / missing required flag**:
```
> .\sph_newtonian.exe merge --run B40 --star runs\manual_star_B.bin --outdir runs\manual_err
CHECK FAILED (src/main.cpp:<line>): rp
  unknown run 'B40'
> .\sph_newtonian.exe star --preset B --n 2000
CHECK FAILED (src/main.cpp:<line>): out
  star: --out <file> is required
```

**9.7 `plot_frames.py`: `cannot infer rho0 for this run; pass --rho0 (code)`** — polytrope run or
custom-star run whose ρ₀ cannot be guessed from the run letter. Pass `--rho0` (sidecar value for
custom quark stars; any contour reference for polytropes). See §5(d)/§6. Related gotcha: for a
custom quark star under a preset run name (e.g. "B30"), `plot_frames.py` *silently* uses the preset
ρ₀ — always pass `--rho0` explicitly for non-preset stars.

**9.8 Plotting environment** — all analysis uses the `Agg` backend (no display needed); no
LaTeX/MiKTeX is involved in any plot (only `docs/method_xcfc.tex` needs LaTeX). Movies additionally need
`imageio` + `imageio-ffmpeg` (bundled ffmpeg/libx264; no system install). If `python` is not on
PATH, any launcher resolving to Python ≥ 3.10 with numpy/matplotlib works.

**9.9 Silent flag typos** — unknown flags are ignored (§4). If a parameter "did nothing", diff the
`[merge]` banner and `run_info.json` against what you meant.

**9.10 The Witten gate: `E/A >= 930`** — the parameters do not describe absolutely stable strange
matter, so a *bare* strange star cannot exist there (§6c):
```
> .\sph_newtonian.exe star --eos qm --B14 175 --M 1.4 --n 150 --out runs\manual_err_star.bin
CHECK FAILED (src/main.cpp:<line>): allow_unstable_sqm
  qm: E/A = 1048 MeV >= 930 (Fe-56) for the EOS this star is actually made of, so strange
  quark matter is NOT absolutely stable for these parameters. ... Lower B14 (the threshold is
  ~156.8 MeV for the ABPR a4/Delta/m_s), or pass --allow-unstable-sqm ...
```
E/A is checked on the EOS the star is *made of*, i.e. after `--tov-match` has rescaled B, so a
star whose published parameters pass can still be refused. With the flag it builds and prints a
warning that the result must not be reported as a strange star.

**9.11 Unknown `--qm` preset**:
```
> .\sph_newtonian.exe star --eos qm --qm XYZ --M 1.4 --n 150 --out runs\manual_err_star.bin
CHECK FAILED (src/main.cpp:<line>): q
  unknown --qm preset 'XYZ' (ABPR|free|cfl90|ms150)
```

**9.12 `sph_newtonian binary`: particle masses differ** — star masses may differ freely, particle masses may
not (§4.2b). The message computes the `--n` you need, so the fix is one rebuild:
```
> .\sph_newtonian.exe binary --star0 qs10.bin --star1 qs18.bin --tmax 6 --outdir runs\manual_err
CHECK FAILED (src/main.cpp:<line>): mdiff < 1e-2
  binary: particle masses differ by 1.16% (0.0011098779 vs 0.0011228946). Equal-mass SPH
  estimates rho as sum m_j W with an h that targets a neighbour COUNT, so a mass contrast
  biases rho/P/cs exactly at the contact interface. Rebuild one star with --n 1622 ...
```

**9.13 `sph_newtonian binary`: burning-related refusals** — a mixed pair is
not *refused*: conversion is modelled and runs by default (§6g). Three checks can
stop you.
- *`E/A ... >= 930 (Fe-56)`* — the Witten gate on the **product** species. The conversion being
  asked for is energetically forbidden for that quark EOS. Lower the bag constant, or
  `--no-burning`, or `--allow-unstable-sqm` to force it (§6g(g)).
- *`burning needs a neutron-drip density ... kind 1 (single polytrope)`* — a single polytrope has
  no crust structure, so the threshold would have to be an invented constant. Build the nuclear
  star with `--eos pp`, whose crust piece 3 *is* the drip piece, or pass `--no-burning`.
- *`burning deposits the conversion release into the internal energy u, which --cold does not
  evolve`* — drop `--cold` or pass `--no-burning`.

The gate keys on EOS *identity*, not EOS *kind*: two `qm` stars with different bag constants
are two strange-matter species and burn too (SPEC §24.7).

**9.14 `solve_pp`: `no equilibrium ... reached the crust-core join`** — piecewise-polytrope only.
Below the crust-core join the configuration is crust-dominated and the model is not trustworthy,
so the walk stops rather than returning a number it cannot stand behind. Raise `--M`. A
self-bound EOS (`qm`) is *not* subject to this: there the floor is only the surface density,
where M → 0 continuously, and masses down to 0.01 M☉ build (SPEC §22.3).

**9.15 Binary runs and the BH-centric analysis tools** — a binary run's `diag.csv` has no `M_BH`
column. `plot_accretion.py` keys on it and
aborts with a `KeyError` listing the available columns. `verify_run.py` and `ejecta.py` treat the
hole as absent (M_BH = 0, no accretion). `make_movie_views2.py`,
`temperature.py` and `plot_gw.py` work; `plot_frames.py` works with an explicit `--rho0`
(binary mode writes no `rho0` to `run_info.json`). See §8.

Note on `plot_gw.py`: in binary mode `A_plus`/`A_cross` are computed exactly as in merge mode
(analytic I''_jk from positions, velocities and the accelerations of the current force pass).

---

## 10. Extending the code

Everything lives in `src/main.cpp` (about 6600 lines). The extension points, in the order you will
touch them:

- **Adding an EOS** — the `EOS` struct (near the top, after the `EOS` comment banner) holds
  `kind` and three consistent member functions you must all extend: `P(rho)` (cold pressure),
  `cs(rho)` (cold sound speed) and `ucold(rho)` (cold specific energy ∫P/ρ²dρ — the thermal track
  splits u_th = u − u_cold with it, so an inconsistent `ucold` silently corrupts thermal pressure).
  Then: (1) a structure solver in star mode — follow `solve_quark`/`solve_poly` (Lane–Emden or
  RK4 shooting) and the `mode_star` branch that selects them; (2) the sidecar write in `mode_star`
  (extend the JSON with your parameters) and the sidecar *read* at the top of `mode_merge` and in
  `eos_from_sidecar` for binary mode (they key off `"qm"`, `"pp"` or `"poly"` appearing in the JSON
  text and read the parameters via the trivial
  `json_num` parser — keep sidecar keys flat numbers); (3) `analysis/temperature.py`'s
  `u_cold_code` + material conversion, and `analysis/verify_run.py` only if your EOS changes the
  potential-energy convention (it does not read the EOS).
- **Presets** — `STAR_PRESETS` / `RUN_PRESETS` tables: plain aggregate arrays
  `{name, star, M_SS, M_BH, r_i, t_rad, t_f, poly}`. New run configurations are one line each;
  keep r_i in code units (r_i = mult × R_nominal_km × 1e5/L0_CGS).
- **Snapshot format etiquette** — `write_snapshot`/`read_snapshot`. To add a
  per-particle field, bump the version int (the highest in use is 5), append the array *after* the existing ones
  (readers slice by version, never reorder), accept all older versions in `read_snapshot` **and**
  `analysis/reader.py` (extend `FIELDS`/version logic + the exact-payload size check), and document
  the layout in SPEC §12/§17 style. The byte-regression contract (§2) means default-mode output
  must stay bit-identical: gate every new field/column behind its flag, as `--visc td` gates
  `alpha_mean/alpha_max` and thermal gates v3 + the four diag columns.
- **Force pass** — `compute_forces_impl<THERMAL, TD, BAL, COND, MIXEOS>` is a single template; new
  switchable physics should follow the same pattern (a new bool template parameter +
  `if constexpr` + a dispatcher), which keeps the default instantiation byte-identical to the
  reference and costs nothing when off.

---

*Where README.md or SPEC.md disagree with the binary, the binary's behavior is documented here.*
