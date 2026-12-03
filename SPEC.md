# SPEC — SPH reproduction of Kluźniak & Lee (2002), "The swallowing of a quark star by a black hole"

> **NEWTONIAN ENGINE document** (`sph_newtonian.exe`). For the relativistic XCFC engine see `docs/EXAMPLES_XCFC.md` and `docs/CONFIG_MANUAL.md`.

Target paper: Kluźniak & Lee 2002, MNRAS 335, L29. Companion references:
Lee, Kluźniak & Nix 2001 (paper I, Newtonian quark-star–BH runs); Lee & Kluźniak 1999b
(MNRAS 308, 780 — radiation-reaction treatment, polytropic NS–BH runs); Paczyński & Wiita 1980.

Goal: a self-contained C++ (OpenMP) SPH code + Python analysis suite that reproduces the
paper's six runs (Table 1) and headline results:

1. The quark star is swallowed **whole** by the pseudo-Newtonian BH in < 1 ms from the
   start of the simulation. (Precisely: t_f = 0.40–0.89 ms ≈ 0.4 of an orbital period at
   r_i for every run; the orbital periods themselves are 1.0–2.3 ms, e.g. P_B30 ≈ 371
   code units ≈ 1.83 ms.)
2. **No** accretion disc forms; **no** fluid survives outside the hole; **no** ejecta.
3. The computed gravitational-wave signal vanishes **abruptly** when the star is accreted.
4. Insensitivity to: initial separation, choice of pseudo-potential (PW vs KL), and
   absorbing-boundary radius over (2.1, 4.0) GM/c^2 = (1.05, 2.0) r_g. [We interpret the
   paper's "(2.1 r_g, 4 r_g)" as being in units of GM/c^2: the literal reading would not
   bracket the paper's own default boundary 3 GM/c^2 = 1.5 r_g.]
5. Extension (contrast case): with a stiff polytrope "neutron star" EOS (Γ=3, per
   Lee & Kluźniak 1999b) the star should instead be partially disrupted with a disc/tail —
   demonstrating the qualitative difference the paper emphasizes vs. its NS companion papers.

---

## 1. Units

Code units: **G = c = M_sun = 1**.

Fixed CGS constants — EVERY tool (C++ and Python) must use exactly these:
GM_sun = 1.32712440018e26 cm^3 s^-2, c = 2.99792458e10 cm/s, G = 6.6743e-8 cgs,
M_sun = GM_sun/G = 1.9884099e33 g (use the FORMULA, not a rounded literal).

- Length unit: L0 = GM_sun / c^2 = 1.4766250e5 cm = 1.4766250 km
- Time unit:   T0 = L0 / c = 4.9254909e-6 s
- Density unit: RHO0u = M_sun / L0^3 = 6.17585e17 g cm^-3
- Velocity unit: c. Energy unit: M_sun c^2.

Conversions used below (4–6 significant digits; recompute, don't trust blindly):

| cgs | code |
|---|---|
| rho0_A = 7.318e14 g/cc | 1.18494e-3 |
| rho0_B = 4.116e14 g/cc | 6.66467e-4 |
| rho0_C = 2.634e14 g/cc | 4.26500e-4 |
| R = 9 km | 6.09497 |
| R = 12 km | 8.12663 |
| R = 15 km | 10.15829 |

## 2. Equation of state (quark matter, MIT bag, massless quarks)

P(rho) = (rho - rho0)/3   for rho > rho0;   P = 0 for rho <= rho0.       [c=1 units]

Sound speed: cs = 1/sqrt(3) for rho > rho0, else 0 (use cs=0 in AV for P=0 "droplet"
particles; guard divisions). Barotropic, zero temperature: **no internal-energy equation**.
Artificial viscosity acts on momenta only (no heating) — consistent with paper I.

Current source: the truncated form above (P = 0 and cs = 0 for rho <= rho0) is selected with
the global flag `--qm-no-cohesive`. Pass it to both `star` and `merge` to reproduce the paper
runs of Secs. 9 and 15. By default the code continues P = (rho - rho0)/3 below rho0 (negative
pressure, floored at rho = 0.1 rho0, with cs = 1/sqrt(3) throughout) and adds a Monaghan (2000)
artificial-stress term where P < 0 (`--qm-no-astress` disables it); see
docs/fix_strange_eos.md. The default is not the KL2002 EOS.

Extension EOS (NS mode): polytrope P = K rho^Gamma (Gamma = 3 default), cs^2 = Gamma P/rho.
K fixed by shooting so the hydrostatic model matches requested (M, R).

## 3. Stellar structure (initial model)

Newtonian hydrostatic equilibrium, nonrotating:

dm/dr = 4 pi r^2 rho ;  dP/dr = - m rho / r^2   (G=1)

with the linear EOS above. Surface is where rho -> rho0 (P -> 0): sharp boundary at
finite density rho0. Family scaling: with x = r/a, a = sqrt(K/(4 pi G rho0)), K = 1/3 c^2,
solutions depend only on theta_c = rho_c/rho0. Solve by shooting on rho_c so that
M(rho_c; rho0) equals the target Table-1 mass.

VERIFIED FACTS (tools/structure.py, build/star_params.json): all three stars give
theta_c = 1.4886 (identical to 0.003% — one dimensionless model, scaled), model
rhobar/rho0 = 1.169, and radii R = 9.407 / 12.543 / 15.679 km — i.e. **+4.5% above the
nominal Table-1 radii**. The Table-1 radii are round numbers satisfying exactly
R_km = 6 M/M_sun; the masses are the TOV maximum masses for each rho0 (paper I builds
stars at M_max; verified: TOV M_max = 1.5011/2.0015/2.5020 Msun for the three rho0).
A Newtonian star relaxed by SPH necessarily settles to the Newtonian equilibrium, so the
C++ internal solver must be validated against build/star_params.json (rho_c, profile) to
< 0.1%, NOT against the nominal 9/12/15 km. Do not "fix" the radius mismatch.

Stars (Table 1 targets): A: M=1.5 Msun (rho0_A); B: M=2.0 (rho0_B); C: M=2.5 (rho0_C).

## 4. SPH formulation (Monaghan 1992 era, matching paper I / LK99b)

- Kernel: M4 cubic spline, support 2h, 3D:
  W(u,h) = 1/(pi h^3) * { 1 - 1.5 u^2 + 0.75 u^3        (0<=u<=1)
                          0.25 (2-u)^3                    (1<u<=2)
                          0                               (u>2) },  u = r/h.
- Symmetrization: pair smoothing length hbar_ij = (h_i + h_j)/2 used in W and its gradient.
- Density (summation form, includes self term W(0,h_i)=1/(pi h_i^3)):
  rho_i = sum_j m_j W(|r_ij|, hbar_ij).
- Momentum:
  dv_i/dt = - sum_j m_j [ P_i/rho_i^2 + P_j/rho_j^2 + Pi_ij ] grad_i W(r_ij, hbar_ij)
            + a_grav,i + a_BH,i + a_rad.
- Artificial viscosity (Monaghan–Gingold), alpha = 1, beta = 2:
  Pi_ij = ( -alpha cbar_ij mu_ij + beta mu_ij^2 ) / rhobar_ij   if v_ij . r_ij < 0, else 0,
  mu_ij = hbar_ij (v_ij . r_ij) / ( |r_ij|^2 + 0.01 hbar_ij^2 ),
  cbar_ij = (cs_i + cs_j)/2, rhobar_ij = (rho_i + rho_j)/2.
  (alpha, beta are not stated in the letter; alpha=1, beta=2 follows LK99b. Make them CLI flags.)
- Smoothing length: per-particle h_i updated each step to hold N_ngb ≈ 50 neighbors
  (within 2 hbar): h_i <- h_i * 0.5 * (1 + (N_target/max(N_i,1))^(1/3)), clamped to
  [0.02, 3.0]. Initial h at lattice construction: h_0 = 0.5 * (N_target/((4 pi/3) n))^{1/3}
  with n the local lattice number density (≈ 0.43/0.58/0.72 code at the surface for A/B/C;
  sanity anchor: star-B surface kernel ≈ 0.86 km vs the paper's "close to 800 meters").
  N_i = 0 (isolated stripped particle): the update grows h by ≤ 2.35×/step until neighbors
  are found or the clamp is hit — acceptable by design.
- Neighbor search: uniform cell grid, cell size = max over particles of 2h (rebuilt each
  step). The 3.0 clamp bounds the cell size to 6.0 code units, so the grid stays usable
  even when stripped particles inflate their h.

## 5. Self-gravity (fluid–fluid): direct sum, spline-softened

Direct O(N^2) summation with OpenMP. Pair force softened by the enclosed-mass fraction of
the cubic-spline kernel, evaluated at u = r/hbar_ij (support 2 hbar; exact Newtonian at u>=2):

m(u) = (4/3)u^3 - (6/5)u^5 + (1/2)u^6                      for 0<=u<1
m(u) = -1/15 + (8/3)u^3 - 3u^4 + (6/5)u^5 - (1/6)u^6       for 1<=u<2
m(u) = 1                                                    for u>=2

a_grav,i = - sum_{j != i} m_j * m(u_ij) * (r_i - r_j)/|r_i - r_j|^3.

Checkpoints: m(1) = 19/30 ≈ 0.63333 from both branches; m(2)=1 exactly; continuity holds.
Symmetric hbar_ij ⇒ exact momentum conservation. For the diagnostic potential energy use
-Gmm/r for u>=2 and the same formula inside (small softening error is acceptable,
diagnostics only — document it).

## 6. Black hole

Point mass M_BH at r_BH(t), moving. r_g = 2 M_BH (code units; grows as M_BH grows).

**Paczyński–Wiita (default):**  Phi_PW(s) = -M_BH/(s - r_g);
  acceleration on fluid particle i at distance s_i = |r_i - r_BH|:
  a_BH,i = - M_BH/(s_i - r_g)^2 * ŝ_i,  ŝ_i = (r_i - r_BH)/s_i.

**Kluźniak–Lee (alternative, --pot kl):**  Phi_KL(s) = -(M_BH/(3 r_g)) (e^{3 r_g/s} - 1);
  a_BH,i = - (M_BH/s^2) e^{3 r_g/s} * ŝ_i.
  NOTE: the draft tex (eq. 2) prints Phi_KL = -(GM/3r_g)(1 - e^{3r_g/r}), which has the
  wrong overall sign (repulsive, wrong Newtonian limit). The form above satisfies
  Phi -> -GM/s as s->inf and reproduces kappa^2/Omega^2 = 1 - 6GM/(c^2 s) (Schwarzschild),
  ISCO at 6GM/c^2. Implement the corrected form; verify via testorbit mode.

**Back-reaction on the BH** (Newton's 3rd law within the model — required for the paper's
"code conserves angular momentum"): a_BH = + (1/M_BH) sum_i m_i |a_BH,i| ŝ_i, i.e. minus the
summed force exerted on the fluid, divided by M_BH.

**Absorbing boundary:** r_acc = 3 M_BH (code) = 1.5 r_g (photon orbit). When s_i <= r_acc:
remove particle; M_BH += m_i; v_BH <- (M_BH v_BH + m_i v_i)/(M_BH + m_i); r_BH unchanged.
Then update r_g, r_acc. CLI flag --racc in multiples of r_g: default 1.5, tested range
1.05–2.0 (= the paper's (2.1, 4.0) GM/c^2, see Goal 4 note).

**Accretion angular-momentum bookkeeping:** accretion conserves linear momentum exactly
but NOT J_z about the origin — each absorption drops the particle's orbital angular
momentum about the BH. Accumulate it as BH "spin": S_z += [m_i (r_i - r_BH) × v_i]_z at
each absorption, so J_z(orbital, about origin) + S_z is conserved (apart from the GW
drag, which removes J_z by design). Log S_z in diag.csv; expect J_z(orbital) alone to
jump at absorptions. (The pseudo-force pair itself is central with exact action–reaction:
it conserves P and J_z exactly, even discretely under KDK.)

**BH also feels** the radiation-reaction term (Sec. 7). The BH does NOT feel softened
gravity — the pseudo-potential force pair above is the only fluid–BH interaction.

## 7. Gravitational radiation reaction (LK99b scheme + PW frequency)

Active while t < t_rad (per-run value from Table 1, overridable with `--trad`), then
switched off.

Scaling rule for t_rad away from the Table-1 geometry (empirical, but constant to four
significant figures across all six runs): t_rad = f * (5/256) r_i^4/(mu M_tot^2) with
f = 0.2316 for r_i = 3.5 R and f = 0.2033 for r_i = 5.0 R; likewise t_f = 1.779 t_rad and
1.536 t_rad. The t_f rule holds only for stars that are swallowed whole — for a disrupting
star set t_f generously instead (the run terminates on full accretion anyway).

- Separation r = |r_Sc - r_BH| where r_Sc = fluid center of mass (surviving particles).
- Omega = sqrt(M_tot/r)/(r - r_g), M_tot = M_fluid + M_BH   [paper eq. for PW circular orbit]
- mu = M_fluid M_BH / M_tot
- dE/dt = -(32/5) mu^2 Omega^6 r^4        [paper eq. 3, G=c=1]
- Apply bulk drag accelerations (COM frame): gamma = (dE/dt) / (mu * v_rel^2),
  v_rel = |v_Sc - v_BH| (fluid COM velocity minus BH velocity),
  a_rad(fluid particle) = gamma * v_Sc  (same vector for every fluid particle),
  a_rad(BH) = gamma * v_BH.
  This removes orbital energy at the prescribed rate, conserves total momentum exactly,
  and does not damp internal motions (uses COM velocity, not particle velocity).
  Guard: if v_rel ~ 0 or r <= r_g, skip.

## 8. Initial orbit

COM at origin. BH at x_BH = -r_i M_fluid/M_tot (negative x-axis), star COM at
x_S = +r_i M_BH/M_tot. Omega0 = sqrt(M_tot/r_i)/(r_i - r_g). Velocities: rigid rotation
**v = Omega0 ẑ × r for BOTH bodies**, i.e. v_y = +Omega0 * x with the body's own SIGNED x:
star particles all get v = (0, +Omega0 x_S, 0) (**nonrotating star** — uniform
translation, no spin); BH gets v = (0, +Omega0 x_BH, 0), which is NEGATIVE v_y since
x_BH < 0 — opposite to the star. ASSERT total linear momentum = 0 at t=0 (machine zero);
the Sec.-7 drag conserves momentum only in the P_tot = 0 frame, so a sign error here
corrupts the whole run. Orbit counterclockwise in the x–y plane (matches Fig. 1).

## 9. Runs (Table 1 of the paper)

q = M_SS/M_BH. All quark runs N ≈ 17,256 particles (equal mass); match within a few %.

| Run | R(km) | M_SS | M_BH | q | r_i/R | r_i (code) | rho0 (code) | t_rad (code) | t_f (code) |
|-----|-------|------|------|-----|-----|-----------|-------------|--------------|------------|
| A50 | 9  | 1.5 | 3.0    | 0.5 | 3.5 | 21.3324 | 1.18494e-3 | 46.208  | 82.204  |
| A30 | 9  | 1.5 | 5.0    | 0.3 | 5.0 | 30.4749 | 1.18494e-3 | 70.186  | 107.826 |
| B50 | 12 | 2.0 | 4.0    | 0.5 | 3.5 | 28.4432 | 6.66467e-4 | 61.679  | 109.776 |
| B30 | 12 | 2.0 | 6.6667 | 0.3 | 5.0 | 40.6332 | 6.66467e-4 | 93.655  | 143.905 |
| C50 | 15 | 2.5 | 5.0    | 0.5 | 3.5 | 35.5540 | 4.26500e-4 | 77.150  | 137.143 |
| C30 | 15 | 2.5 | 8.3333 | 0.3 | 5.0 | 50.7915 | 4.26500e-4 | 117.146 | 179.941 |

NOTE: r_i is computed from the NOMINAL Table-1 radii (r_i = 3.5 or 5.0 × R_nominal), as
the paper specifies separations in units of its quoted R_SS. The relaxed star is ~4.5%
larger (Sec. 3); keep r_i at the tabulated values above.

(t_rad, t_f converted from Table 1 via T0 = 4.925491e-6 s. Simulation runs to t_f or until
all fluid is accreted, whichever is later-diagnosed; report both.)

NS contrast run (extension, not in Table 1): NS30 — Gamma=3 polytrope, M_NS=1.4 Msun,
R=12 km (K set by shooting), q=0.3 ⇒ M_BH=4.6667, r_i=5R=40.633 code, same PW potential
and rad-reaction scheme; t_rad=120, t_f=400 code (~2 ms, long enough for disc/tail to
develop). Expected qualitative outcome (LK99b): partial disruption, surviving disc + tail.

## 10. Star construction & relaxation ("star" mode)

1. Solve Sec.-3 ODE (RK4, shooting on rho_c to hit target M; verify R). Write profile CSV.
2. Place equal-mass particles on an HCP lattice trimmed to the sphere, then apply radial
   stretch map so enclosed mass matches m(r) from the ODE. Target N ≈ 17,256.
3. Relax in isolation: SPH + self-gravity + damping a += -v/tau with per-star
   tau = 0.5 sqrt(R^3/GM) (≈ 6.1/8.2/10.2 code for A/B/C, near-critical for the
   fundamental mode), for t >= 10 sqrt(R^3/GM) (≈ 125/165/205 code units), or until
   max|v| < 1e-3 and rho_c drift < 1% per dynamical time. Write star file.
4. Validation output: SPH-binned rho(r) vs ODE profile; report rho_c error, R error,
   kernel size at surface (expect ~0.5 L0 ≈ 800 m).

## 11. Integration

KDK leapfrog, global adaptive dt, ONE force evaluation per step. Explicit loop (the dt
selection point matters — get this exactly right):

(0) Once, before the loop: compute density, h, forces; store a_i, cs_i, mu_max,i.
Per step:
(1) dt = min_i over the criteria below, evaluated ONLY from the stored quantities of the
    last force pass — dt for the step is fully determined at its start. Cap dt at the
    time remaining to the next snapshot.
(2) kick:  v += (dt/2) a_stored
(3) drift: x += dt v
(4) accretion check: remove particles with s <= r_acc; update M_BH, v_BH, r_g, r_acc, S_z
(5) recompute density, h, forces -> a_new; store a_new, cs_i, mu_max,i for next step's dt
(6) kick:  v += (dt/2) a_new   — with the SAME dt as step (2).

Termination: the loop runs to t >= tmax,
EXCEPT that with accretion enabled and fluid still alive it continues past tmax up to a
hard cap of 2*tmax; with --noacc it stops exactly at tmax. After total accretion the
BH-only system is stepped to tmax (if not already past). The NS30 run of REPORT.md reaches
t=800 from preset tmax=400 via this rule.

Criteria:
  - Courant: 0.3 h_i / max( cs_i + 0.6(alpha cs_i + beta mu_max,i), 1e-3 )   [guard: P=0
    droplet particles have cs=0 and can have mu_max=0]
  - Force:   0.25 sqrt(h_i / |a_i|)
  - BH proximity: 0.2 max(s_i - r_g, 1e-9)/(|v_i| + 1)
  - Absolute cap: dt <= 0.5 code units.
  (Under --visc td the Courant term uses the per-particle alpha_i, beta_i = 2 alpha_i.)

## 12. Outputs

Per run directory `runs/<RUN>/`:
- `diag.csv` (every step): t, dt, N_alive, M_BH, M_fluid, x_BH y_BH, x_Sc y_Sc, sep,
  v_rel, E_kin, E_selfgrav, E_BHpot, J_z(orbital, about origin), S_z (BH spin
  bookkeeping, Sec. 6), P_x, P_y (total linear momentum), A_plus, A_cross, rad_on.
  GW: quadrupole formula, observer on +z axis at distance D (report code-unit amplitudes):
  A_plus = d2/dt2 (Ixx - Iyy), A_cross = 2 d2/dt2 (Ixy), computed from particle sums
  Ï_jk = sum m (2 v_j v_k + x_j a_k + a_j x_k) over fluid + BH (a = total acceleration).
  h_+ = A_plus / D in G=c=1 units (Python applies D).
- `snap_NNNN.bin` every 2.0 code units (~10 µs) + final state. Format (little-endian):
  magic "SPHQ" (4 bytes), int32 version=2, float64 t, float64 M_BH, float64 bh_pos[3],
  float64 bh_vel[3], float64 S_z, int32 N, then int32 id[N] (persistent particle ids
  assigned once at star construction, preserved through removals), then N float64 each:
  x, y, z, vx, vy, vz, m, rho, h.
- `accretion.csv`: one row per absorbed particle: t, id, m, s at absorption, dJz dropped
  into S_z.
- `run_info.json`: parameters, particle count, wall time, accretion-complete time,
  final M_BH, final N.

## 13. C++ deliverables & modes

`src/*.cpp|hpp`, built by `build.ps1` (and a plain `Makefile`) with
`g++ -O3 -march=native -fopenmp -static -std=c++17`. **No -ffast-math** (the dt logic and
guards rely on IEEE inf/NaN semantics). build.ps1 takes g++ from PATH (developed with
GCC 16.1, MinGW-w64 UCRT). Single binary `sph_newtonian` with subcommands:

- `sph_newtonian star  --preset A|B|C [--n 17256] [--eos quark|poly --gamma 3 --M 1.4 --Rkm 12] --out <file>`
- `sph_newtonian merge --run A50|A30|B50|B30|C50|C30|NS30 --star <file> [--mbh <Msun>] [--pot pw|kl]
             [--racc 1.5] [--alpha 1 --beta 2] [--sep-mult 1.0] [--norad] [--noacc]
             [--tmax <code>] [--threads N] [--cold] [--gammath 1.75] [--visc const|td]
             [--alphamin 0.1] [--alphamax 1.5] [--balsara] [--cond <alpha_u>]
             --outdir runs/<RUN>`
  (--mbh overrides the preset BH mass, applied before all derived quantities; preset
  t_rad/t_f are Table-1 values and become approximate for custom masses — noted at
  runtime and logged as M_BH_preset/mbh_override in run_info.)
  (--trad overrides the preset radiation-reaction switch-off time; needed whenever --mbh
  or --sep-mult changes the geometry.)
  (--norad: disable radiation reaction; --noacc: disable the absorbing boundary — both
  needed for the Sec.-15(e) conservation control run. --tmax overrides the preset t_f;
  see the Sec.-11 termination rule for the 2x-tmax continuation. Thermal/dissipation
  flags per Secs. 17 and 19. KNOWN WART: unknown flags
  are silently ignored — typos do not error; see docs/MANUAL_NEWTONIAN.md troubleshooting.)
- `sph_newtonian testorbit --pot pw|kl --mbh 6.6667 --r0 <code units> [--vphi-frac 1.0] --tmax 2000`
  → integrates a test particle, prints apsides, orbital & radial (epicyclic) frequencies.

Determinism: fixed iteration order or atomic-free reductions preferred; no RNG anywhere
(lattice ICs are deterministic).

## 14. Python analysis (`analysis/`)

- `reader.py` — snapshot reader (numpy).
- `plot_frames.py` — Fig.-1 style: 6 panels, density contours in orbital plane (SPH
  column-free *spatial* density via kernel interpolation on a mid-plane grid, z=0 slice),
  logarithmic contours every 0.25 dex, **bold contour at rho0**, plus 5 thin contours below
  rho0 (factors of 1.78), axes in km, time in ms, BH absorbing radius as filled black disk.
- `plot_gw.py` — h_+ D (km) vs t (ms): must show inspiral chirp then abrupt shutoff.
- `plot_accretion.py` — M_BH(t), N_alive(t), separation(t).
- `verify_run.py` — machine-readable verdict per run: accretion completeness (fraction of
  initial fluid mass in BH at end), time of last accretion, disc mass (fluid with s > r_acc
  at end), unbound mass, GW shutoff sharpness. Emits JSON. Unbound criterion (final
  snapshot): E_i = 0.5|v_i|^2 + Phi_pseudo(s_i) + Phi_self,i > 0, with Phi_pseudo the
  run's actual pseudo-potential (NOT -M/s) and Phi_self,i the direct-sum fluid potential
  (O(N^2) in numpy is fine).
- `verify_structure.py` / `tools/structure.py` — Sec. 3 checks vs Table 1.

## 15. Acceptance criteria (paper reproduction)

Per quark run: (a) ≥ 99.9% of fluid mass accreted before t_f; (b) zero particles surviving
at end (no disc, no ejecta); (c) time from simulation start to complete accretion < 1.2×
the paper's t_f and < ~1.3 orbital periods at r_i; (d) |h_+| drops by >10× within 0.05 ms
after last accretion; (e) angular-momentum bookkeeping: |ΔJ_z|/J_z(0) < 2% for a control
run with rad-reaction off and accretion off (wide orbit), and Δp total ~ machine-level in
the same control; (f) PW testorbit: circular orbit stable at 3.2 r_g for ≥ 10 orbits
(radial excursion < 1%); at 2.8 r_g circular ICs are an exact UNSTABLE equilibrium
(circular orbits exist down to 2 r_g; only stability is lost below 3 r_g), so test with a
perturbation: v_phi scaled by 0.999 (or radial kick 1e-3 v_circ) must plunge within ~2–3
orbits (growth rate |kappa| = Omega/3 at 2.8 r_g ⇒ ~2.1 e-folds/orbit). Do NOT expect
unperturbed ICs to plunge quickly (round-off seed needs ~18 orbits). KL testorbit:
measured kappa/Omega matches sqrt(1 - 3 r_g/r) to < 1% at r = 4 r_g and 5 r_g.
NS30 contrast run: surviving mass outside the hole at t_f > 1% of M_NS (disc/tail forms).

## 16. Known ambiguities (adopted choices — flag in final report)

- alpha, beta, N_ngb not stated in the letter → adopt LK99b-style alpha=1, beta=2, N_ngb≈50.
- Exact relaxation protocol of paper I unknown → damped relaxation as Sec. 10.
- Radiation-reaction force distribution: letter says "similar to LK99b" with PW Omega;
  we use the bulk-drag form of Sec. 7 (energy-consistent, momentum-conserving).
- Eq. (2) sign typo in draft tex (Sec. 6 above).
- Their N=17,256 lattice construction is unknown; we match N approximately.
- Table-1 radii are nominal (R_km = 6 M/Msun exactly; masses are TOV M_max per rho0);
  the relaxed Newtonian star is ~4.5% larger (Sec. 3). Their SPH star, relaxed the same
  way, must have had the same property; the letter quotes nominal values.
- The paper's "(2.1 r_g, 4 r_g)" boundary range read as GM/c^2 units (Goal 4 note).
- Constants convention: GM_sun = 1.32712440018e26 fixed; M_sun = GM_sun/G (Sec. 1).

---

## 17. Thermal track (extension; not part of the KL2002 reproduction)

Adds shock heating via an evolved specific internal energy, Bauswein-style hybrid EOS.
The cold mode (Secs. 2-16) must remain exactly reproducible via --cold.

- Per-particle u (specific internal energy, units of c^2). Energy equation, symmetric
  conservative pair form (Monaghan 1992), consistent with our momentum equation
  (same hbar_ij, same grad W):
    du_i/dt = 1/2 sum_j m_j (P_i/rho_i^2 + P_j/rho_j^2 + Pi_ij) (v_i - v_j) . grad_i W_ij
  With the KDK integrator, kick u with the same half-step pattern as v.
- Cold energy: u_cold(rho) = integral P_cold/rho^2 drho:
    quark: u_cold = (1/3)(ln(rho/rho0) + rho0/rho - 1) for rho >= rho0, else 0
    poly:  u_cold = K rho^(Gamma-1) / (Gamma-1)
- Hybrid EOS: u_th = max(0, u - u_cold(rho));
    P = P_cold(rho) + (Gamma_th - 1) rho u_th, Gamma_th default 1.75 (CLI --gammath);
    cs^2 = cs_cold^2 + Gamma_th (Gamma_th - 1) u_th.
- Initialization: merge mode sets u = u_cold(rho) at load (cold start; u_th = 0).
  Star construction/relaxation stays cold and unchanged; star files need no u.
- Modes: thermal is DEFAULT in merge; --cold restores the exact pre-thermal behavior
  (u never evolved or used). Regression requirement: --cold reproduces the cold code's
  diag.csv to machine level.
- Accretion: removed particles' m*u is accumulated in diag as E_int_accreted (bookkeeping).
- Clamp bookkeeping: the u>=0 clamp
  injects energy; its total is accumulated as E_uclamp (diag last column in thermal
  runs, run_info field) so closure can be quoted with and without it. Measured: ~2.7%
  of kicks clamp at N=2k, E_uclamp ~ 1e-3 |E_tot| scale — same order as the closure
  drift, so closure figures must cite E_uclamp alongside. Deeper remediation (kick
  rescaling or entropy-variable evolution) is deliberately not implemented (it changes
  dynamics).
- u initialization: after loading the star file, run ONE
  density pass and set u = u_cold(recomputed rho) — not u_cold(star-file rho) — so
  u_th(t=0) = 0 by construction (with u_cold(star-file rho), up to 8.6% of the run's peak
  u_th appears at t=0 as a load-time artifact). Applies to thermal mode only; cold path untouched.
- KNOWN DIAGNOSTIC INCONSISTENCY (pre-existing, both paths, deliberately unfixed): the
  E_selfgrav diagnostic uses the unsoftened -1/r potential while the force is
  spline-softened inside 2 hbar; part of any closure drift is this diagnostic mismatch,
  not integration error. Fixing it changes diag values in BOTH paths and requires
  re-baselining the byte regression — not done; documented here.
- temperature.py reporting: report the peak T restricted
  to rho >= rho0 (bulk matter) ALONGSIDE the all-particle peak — the all-particle peak
  can sit on a sub-rho0 droplet where the clamped-mu convention governs it.
- Outputs: snapshot version 3 = version 2 + float64 u[N] appended after h[N] (readers must
  accept v2 and v3); diag.csv appends columns E_int, u_th_max, E_int_acc, E_uclamp (in
  that order); run_info
  gains thermal (0/1), gamma_th, E_int_accreted, E_uclamp, u_kicks, u_clamps.
- Temperature diagnostic lives in analysis/ (python), not in the C++: per material,
  T from u_th with documented conversions — ideal nucleon gas for hadronic/polytrope
  matter (T = (Gamma_th-1) u_th m_n c^2 / k_B), degenerate-quark T^2 relation for quark
  matter (eps_th = a_q T^2; derive and unit-test a_q against the literature, e.g.
  Alcock-Farhi-Olinto 1986 / Haensel). Label plots "effective T" — the hybrid Gamma-law
  is approximate by construction.
- Validation: (V1) --cold regression vs pre-thermal results; (V2) total-energy
  conservation E_kin + E_int + E_selfgrav + E_BHpot in a --norad --noacc collision test
  (drift < ~1e-3 through the shock); (V3) full B30 thermal at N~17k: outcome must remain
  total accretion; report max temperature reached before swallowing.

---

## 18. TOV-matched initial stars

Purpose: a Newtonian star with the true EOS has the wrong radius at a given mass.
Rescale the quark-EOS surface density to an EFFECTIVE value rho0_eff so the Newtonian
equilibrium reproduces the TOV (general-relativistic) radius at the target mass.
Compactness-sensitive physics (tidal disruption threshold, contact frequency) then
comes out approximately right. This is a matching device — document, don't hide.

- TOV equations (code units G=c=1; for the quark EOS the code density IS the energy
  density: eps = rho, P = (eps - rho0_phys)/3, surface at P=0 i.e. eps = rho0_phys):
    dm/dr = 4 pi r^2 eps
    dP/dr = -(eps + P)(m + 4 pi r^3 P) / (r (r - 2m))
  Shoot on central eps_c for gravitational mass M(eps_c) = M_target, taking the FIRST
  crossing scanning eps_c upward (stable branch). Error out clearly if M_target exceeds
  the TOV maximum mass for the given rho0_phys. Result: R_TOV(M_target; rho0_phys).
- Newtonian refit: the Newtonian linear-EOS family obeys exact scaling — at fixed
  theta_c = rho_c/rho0, both M and R scale as rho0^(-1/2), so M/R depends on theta_c
  alone. Find theta_c such that the Newtonian M/R equals M_target/R_TOV, then set
  rho0_eff by absolute scale (1D search + scaling; nested 2D shooting also acceptable).
- The DYNAMICS then uses rho0_eff everywhere (EOS, P=0 surface, contour reference).
  rho0_phys is retained as metadata only.
- CLI: star mode flag --tov-match (quark EOS; presets A/B/C or explicit --rho0-cgs/--M).
  For polytropes the radius is already a free input — pass the TOV radius directly;
  --tov-match with --eos poly is an error with a message saying exactly that.
- Star sidecar JSON gains: tov_matched: 1, rho0_phys, rho0_eff, R_tov_km, M_grav.
- Expected preset values (verify, tolerance a few %; the TOV integration gives M_max =
  1.5011/2.0015/2.5020 Msun and R(M_max) = 8.19/10.92/13.65 km for rho0 A/B/C — the
  Table-1 masses sit essentially AT M_max, where dR/dM is steep; report achieved values
  honestly rather than forcing agreement).
- Validation: build tov-matched star A at N~17k; relaxed SPH star must match ITS OWN
  Newtonian(rho0_eff) ODE profile to the usual tolerances (rho_c < 2%), and its radius
  must be within ~3% of R_TOV (same estimator caveats as SPEC §15/T4).

## 19. Dissipation options

Selectable viscosity + optional shear switch + optional artificial conductivity.
DEFAULTS preserve the existing behavior exactly (byte-identical regression required).

- --visc const (DEFAULT): the existing fixed alpha=1, beta=2 scheme (Sec. 4).
- --visc td: Morris & Monaghan (1997) time-dependent per-particle alpha_i:
    d alpha_i/dt = -(alpha_i - alpha_min)/tau_i + max(-div v_i, 0) (alpha_max - alpha_i)
    tau_i = h_i / (0.2 (cs_i + 1e-3)),  alpha_min = 0.1, alpha_max = 1.5
    (flags --alphamin/--alphamax optional). beta_i = 2 alpha_i. Initialize alpha_i =
    alpha_min. Integrate with explicit Euler using the global dt once per step.
    Pair values: alpha_ij = (alpha_i + alpha_j)/2, beta_ij = 2 alpha_ij — symmetric,
    so momentum/Jz conservation is untouched.
- --balsara (off by default; combines with either scheme): multiply Pi_ij by
  f_ij = (f_i + f_j)/2 with
    f_i = |div v_i| / (|div v_i| + |curl v_i| + 1e-4 (cs_i + 1e-3)/h_i).
- Velocity gradients, computed in the DENSITY pass so the force pass uses same-step
  values (standard SPH estimators):
    div v_i  = -(1/rho_i) sum_j m_j (v_i - v_j) . grad_i W(hbar_ij)
    curl v_i = -(1/rho_i) sum_j m_j (v_i - v_j) x grad_i W(hbar_ij)
- --cond <alpha_u> (default 0 = off; requires thermal mode): Price (2008) artificial
  conductivity, added to the energy equation as a pair-antisymmetric term:
    (du_i/dt)_cond = sum_j (m_j / rhobar_ij) alpha_u v_sig,ij (u_j - u_i) |F_ij|
  with F_ij = rhat_ij . grad_i W(hbar_ij) (<= 0), |F_ij| = -F_ij, and
  v_sig,ij = sqrt(|P_i - P_j| / rhobar_ij). Signs: heat flows from high u to low u;
  the pair term is antisymmetric in (i,j), so sum m u is conserved exactly.
- Outputs: when --visc td, diag.csv appends alpha_mean, alpha_max columns (pattern as
  thermal: default/const keeps the previous column set exactly). Snapshot format
  unchanged (v3). run_info gains visc, balsara, cond_alpha (and alphamin/alphamax).
- Validation: (R1) default flags: B30 star_B_2k --tmax 30 byte-identical diag.csv vs
  the pre-change binary (keep a reference build, as done for §17). (R2) B30 thermal at
  N~17k with --visc td --balsara: outcome unchanged (total accretion); alpha_mean must
  sit near alpha_min during early inspiral and spike during stripping — report the
  time series summary. (R3) physics deliverable: NS30 at N~17k, thermal, --visc td
  --balsara vs --visc const (same everything else): report surviving disc mass, unbound
  mass, and last-accretion time for both. Expectation (report, don't force): the
  time-dependent scheme is LESS viscous in the shearing disk/tail, so equal-or-larger
  surviving mass; differences are a real physics result, not a bug indicator.

## 20. Piecewise-polytrope NS EOS

Purpose: replace the single-Gamma polytrope as the realistic NS option, using the
standard "PP + thermal Gamma-law" setup of the GR merger literature so results are
directly comparable. Read, Lackey, Owen & Friedman 2009 (PRD 79, 124032;
arXiv:0812.2163) parametrization: a fixed low-density crust plus three core segments
selected by four numbers.

- 7 segments, P = K_i rho^Gamma_i, rho = REST-MASS density. Segments 0-3 are the
  fixed 4-piece SLy crust of their Table II (Appendix C: non-relativistic electron
  gas, relativistic electron gas, neutron drip, drip-to-nuclear). Segments 4-6 are
  the core, set by (p1, Gamma_1, Gamma_2, Gamma_3) from Table III, where
  p1 == P(rho_1) at the first fixed core dividing density.
- FIXED densities: rho_1 = 10^14.7 g/cc, rho_2 = 10^15.0 g/cc.
- DERIVED boundaries: the three crust boundaries AND the crust-core join rho_0 are
  polytrope CROSSINGS, ppB[j] = (K_j/K_{j+1})^(1/(Gamma_{j+1}-Gamma_j)), computed at
  runtime — NOT the tabulated dividing densities. This matters: the printed 6-digit
  densities are rounded away from the true crossings by up to 1.7e-4 relative, which
  leaves a ~1.2e-4 jump in P. Computing them gives continuity to ~1e-15. Verified over
  all 34 Table III fits (max relative jump: P 3.5e-15, u_cold 2.2e-15).
- UNITS TRAP (documented because the paper is wrong): Table II's caption claims its
  K_i give P in dyn/cm^2. They do not — the printed values give P/c^2 in g/cc, i.e.
  the c=1 convention of the paper's own Sec. III. LALSuite carries the identical
  correction verbatim. Table III's p1, by contrast, really is in dyn/cm^2. So the two
  halves of the published parametrization use DIFFERENT conventions. The code stores
  the crust K in dyn/cm^2 (the 9-significant-digit values of the original fit; the
  paper prints 6) and converts uniformly:
      K_code = (K_dyn / c^2) * RHOU_CGS^(Gamma-1)
      p1_code = 10^(log10 p1) / (RHOU_CGS * c^2)
- Gamma < 1 is LEGITIMATE and must not be rejected: crust piece 2 has
  Gamma = 0.62223344, so K_i/(Gamma_i - 1) is negative there. Only Gamma_i == 1 is an
  error (u_cold is singular); pp_build CHECKs for that and for ascending boundaries.
- u_cold per segment with CHAINED integration constants:
      u_cold,i(rho) = ppA[i] + K_i rho^(Gamma_i - 1)/(Gamma_i - 1)
  ppA[0] = 0 (so u_cold -> 0 as rho -> 0; the lowest segment has Gamma > 1) and each
  later constant is fixed by continuity at the boundary below it. This is not
  optional: without chaining, u_th = max(0, u - u_cold(rho)) picks up jumps of order
  1e-2 c^2 every time a particle crosses a boundary. Validated: a merge run on a PP
  star reports 0 u-clamps out of 47592 kicks.
- The thermal hybrid (SPEC Sec. 17) is UNCHANGED and layers on top as usual, since it
  is written in terms of P_cold and u_cold.
- Sound speed: cs = sqrt(Gamma_i P/rho) is the NEWTONIAN sound speed and exceeds c
  above ~1.3-1.5e15 g/cc for every published fit, while the relativistic dP/deps stays
  subluminal much longer (SLy at 2e15: 1.48c Newtonian vs 1.00c relativistic). This is
  a property of the Newtonian formulation, not of the EOS, so it is a WARNING at star
  build, not an error; the effect is a conservative Courant timestep. At realistic
  central densities (5e14-1.2e15) the Newtonian cs is 0.34-0.93c.
- Structure solver: solve_poly's Lane-Emden reduction CANNOT be reused (it presumes a
  single index at every radius, and it solves for K from (M,R) — the inverse of what a
  PP needs). New integrate_hydro does a general RK4 hydrostatic integration with
  dP/drho = cs^2, and solve_pp shoots on rho_c for M. Unlike integrate_quark, a
  non-finite state is a CHECK failure rather than a fabricated surface.
- Surface: integration terminates at PP_RHO_FLOOR_CGS = 1e3 g/cc, the lower edge of
  the Appendix C fit validity.
- CLI: `--eos pp --pp <name>` with --M for the mass. 34 named Table III fits
  (PAL6 SLy AP1-AP4 FPS WFF1-3 BBB2 BPAL12 ENG MPA1 MS1 MS2 MS1b PS GS1 GS2 BGN1H1
  GNH3 H1-H7 PCL2 ALF1-ALF4), verified digit-for-digit by two independent lookups
  plus a tiebreaker against arXiv:0812.2163. VALIDATION TARGET: Table III gives, for
  each observable, BOTH the tabulated-EOS value O_tab AND a percentage column defined in
  its caption as (O_fit/O_tab - 1)*100, so the piecewise fit's OWN Mmax and R_1.4 are
  recoverable as O_tab*(1 + pct/100). That is the target a TOV solve on these segments
  must reproduce, and it does so to ~0.05% (Sec. 20b). Comparing against O_tab instead
  licenses a ~1% error as "expected" — about 30x looser than the real accuracy.
- Sidecar JSON gains: eos "pp", pp_name, pp_log10p1, pp_gamma1..3 (authoritative — the
  merge side rebuilds the table exactly by calling pp_build on these), plus pp_nseg and
  the derived pp_K/pp_G/pp_A/pp_B at %.17g for analysis and inspection. Merge mode
  detects "pp" BEFORE the old poly/quark substring test, which has no pp case and would
  otherwise silently run a PP star as a quark star.
- --tov-match for pp needs a general TOV solve plus a nested (lambda, rho_c) refit; it is
  specified separately in Sec. 20b.
- SPH resolution caveat, quantified rather than asserted: the crust carries very little
  mass (for SLy at M=1.4, rho < 2.63e12 g/cc is the outer 1.06 km = 7.5% of R but only
  1.9e-4 of M; the whole crust below rho_0 = 1.46e14 is 15% of R and 3.4% of M). What
  limits SPH is not the geometric thickness but the lowest density an equal-mass
  particle distribution can represent at the surface, set by the NT=50 neighbour target
  through h. Consequently the relaxed SPH star terminates well inside the ODE radius and
  the deficit shrinks only slowly with N (SLy M=1.4: -23.1% at N=2000, -18.8% at
  N=8000). This is NOT specific to the PP EOS — the pre-existing controls show -12.2%
  (poly Gamma=3) and -11.2% (quark preset B) — and the core is unaffected (rho_c error
  -0.51 to -0.56%, same as the controls). The requirement on the EOS code is therefore
  only that P, cs and u_cold stay finite and continuous for surface particles that land
  in the crust segments, which they do.

## 20b. TOV matching for the piecewise polytrope

Same purpose as Sec. 18 — a Newtonian star built on the true EOS has the wrong radius
at a given mass, so rescale the EOS until the Newtonian equilibrium reproduces the TOV
radius — but the mechanism differs, because a piecewise polytrope is NOT scale-free.

- General TOV (`tov_integrate_gen`). The quark path of Sec. 18 integrates the ENERGY
  density directly, which is only possible because deps/dP is the constant 3 for the
  linear bag EOS. Here rho is REST-MASS density, so:
      eps     = rho (1 + u_cold(rho))          (cold first law)
      dP/drho = cs^2
      dm/dr   = 4 pi r^2 eps                   (gravitational mass integrates eps)
      dP/dr   = -(eps + P)(m + 4 pi r^3 P) / (r (r - 2m))
      drho/dr = (dP/dr) / cs^2
  State vector (m, rho); surface at rho -> PP_RHO_FLOOR_CGS, the same floor as the
  Newtonian solver so the two radii are defined consistently.
- STABLE-BRANCH TRAP (this bit is not obvious and cost a bug). The quark `tov_solve`
  can safely take the first local turnover of M(eps_c) because the bag EOS has a single
  smooth branch. Doing the same here reports a spurious maximum mass of ~0.56 Msun.
  Reason: scanning rho_c upward from low density, the first equilibria have their
  CENTRES IN THE CRUST, whose Gamma = 1.35692 sits just above the 4/3 stability
  threshold; there M(rho_c) is nearly flat and in GR actually decreases, so a
  local-peak test fires on the second sample. `tov_solve_gen` therefore (a) starts the
  scan at the crust-core join ppB[3] — below it the configuration is a crust-only
  object, not a neutron star — and (b) takes the GLOBAL maximum over the scan, then
  brackets the crossing on the branch rising to it.
- The matching knob is a common scale lambda on ALL K_i (crust included), applied
  inside pp_build. Analytically this leaves every derived boundary invariant, since
  each is a ratio K_j/K_{j+1} in which lambda cancels, and ppB[4], ppB[5] are fixed
  anyway. In floating point the cancellation is only up to rounding: measured at
  lambda = 0.53, 3 of the 6 boundaries move by ~1 ULP (worst relative shift 6.5e-16).
  The chained ppA are linear in K and scale by lambda (verified to 1.3e-15). Verified
  that the scaled EOS stays thermodynamically sensible: P monotonic, u_cold >= 0,
  continuity still 3e-15.
- Refit (`pp_tov_refit`): nested search, rho_c inner via solve_pp (hits M), lambda
  outer (hits R). R grows monotonically with lambda at fixed mass because stiffening
  inflates the star; the bracket is searched in both directions anyway. There is NO
  closed form here — the closed-form rho0_eff of Sec. 18 exists only because the
  linear EOS obeys exact scaling, whereas a piecewise polytrope has its dividing
  densities fixed in PHYSICAL units.
- PRECISION, honestly. Sec. 18's quark refit reaches ~1e-13 on both M and R because it
  is closed-form. Here M reaches ~1e-13 (the inner shoot is a clean bisection) but R is
  limited by the quantisation of the ODE surface radius: typically 1e-13 to 1e-15, with
  a worst observed case of 5.6e-6 (SLy at M=1.4, where lambda happens to land on an
  unlucky grid step). The acceptance criterion is <0.1%, so even the worst case is
  ~180x inside it, and 5.6e-6 of 11.7 km is 6.5 cm. Do NOT quote 1e-13 as the
  guaranteed radius tolerance for pp.
- lambda is EOS- AND mass-dependent, unlike Sec. 18's universal rho0_eff/rho0_phys =
  1.441. Measured at M = 1.4 over the ten fits of the validation table below:
  0.486 (WFF1) to 0.630 (MS1), i.e. the softer the fit the more softening the refit
  needs. At fixed EOS (SLy) it rises toward 1 as the star becomes less compact:
  0.880 at M = 0.3, 0.532 at M = 1.4. This is expected — there is no similarity scaling
  to make it universal. Quote the range as "over these ten fits", not as the range over
  all 34: the other 24 have not been refit.
- HONEST LABELLING. After the refit the dynamics runs the SCALED EOS, which is no
  longer the published one. star mode prints an explicit NOTE saying so and naming the
  fit, and the sidecar records pp_lambda. A lambda-scaled star must not be quoted as a
  real SLy/AP4/... star.
- Sidecar / round-trip: pp_lambda is authoritative and merge mode rebuilds the table by
  calling pp_build with it; a sidecar without the key defaults to lambda = 1, which is
  correct for a star built without --tov-match. For pp, rho0_phys/rho0_eff are NOT
  written (they are unset, and zeros would read as real values); R_tov_km and M_grav
  are.
- Validation against the paper (TOV on the PP fit vs Table III's FIT values, i.e.
  O_tab*(1 + pct/100) — see the target note in Sec. 20; expected agreement ~0.05%):
      EOS    M_max(mine)  M_max(fit)   diff      R_1.4(mine)  R_1.4(fit)   diff
      SLy        2.04829     2.04941  -0.055%       11.7058     11.7113  -0.047%
      AP4        2.18801     2.18910  -0.050%       11.3198     11.3252  -0.047%
      AP3        2.36542     2.36610  -0.029%       11.9715     11.9779  -0.053%
      WFF1       2.12666     2.12681  -0.007%       10.4125     10.4161  -0.034%
      ENG        2.23792     2.23888  -0.043%       11.9699     11.9758  -0.049%
      MPA1       2.45637     2.45706  -0.028%       12.4347     12.4406  -0.047%
      H4         2.01384     2.01473  -0.044%       13.9520     13.9586  -0.047%
      MS1        2.75275     2.75206  +0.025%       14.9262     14.9269  -0.005%
      MS1b       2.74628     2.74741  -0.041%       14.5283     14.5363  -0.055%
      ALF2       1.97645     1.97628  +0.009%       12.7032     12.7053  -0.017%
  Mean |error| 0.033% on M_max and 0.040% on R_1.4, worst case 0.055%.

  The comparison target is Table III's FIT value, not its tabulated value. The table
  gives both: each observable column O_tab is followed by a percentage column defined
  in the caption as (O_fit/O_tab - 1)*100, so the piecewise fit's own M_max and R_1.4
  are recoverable as O_tab*(1 + pct/100). An earlier version of this section compared
  against O_tab and reported mean errors of 1.05% / 0.87% with ALF2 at 5.25%, calling
  it an outlier "of the parametrization". That was wrong in two ways: the accepted band
  was ~30x looser than the implementation's real accuracy, so a genuine 1% regression
  would have passed unnoticed; and ALF2 is in fact the BEST agreement in the set
  (0.009% on M_max), because -5.26% is exactly the fit error the paper publishes for
  ALF2 and this code reproduced it independently. A further symptom the loose framing
  hid: against O_tab all ten M_max errors were negative (p = 1/1024 under a random-sign
  null); against the correct target the signs are mixed. The residual R_1.4 errors
  cluster near -0.047%, consistent with the PP_RHO_FLOOR_CGS = 1e3 g/cc surface cut.

  This is an independent check of the whole chain (units, segment table, u_cold, TOV
  integrator), since none of these numbers was used in building it. Acceptance
  threshold: 0.2% on both quantities.
- Edge cases verified: M above M_max fails with a message giving the achieved M_max and
  the density at which it occurs; M just below M_max succeeds (SLy at 2.045, residuals
  9.3e-13 / 6.6e-13, central cs 0.644c in the top core segment); low mass succeeds
  (M = 0.3, residuals 8.7e-13 / 5.3e-15).
- Byte identity re-verified after this change: T1 cold path 34/34 files identical.

### 20b.1 What "the same mass" means (mass convention)

Recorded because it is a real inconsistency, deliberately accepted, that the code does
not otherwise state in one place.

`--tov-match` imposes ONE number, M_target, on TWO different integrands:

- `tov_integrate_gen` accumulates dm/dr = 4 pi r^2 eps with eps = rho(1 + u_cold), so
  the TOV side matches M_target as a GRAVITATIONAL mass.
- `integrate_hydro` accumulates dm/dr = 4 pi r^2 rho with rho the REST-MASS density, so
  the Newtonian side — and hence the sum of the SPH particle masses, which is what the
  simulation actually conserves — matches M_target as a REST (baryonic) mass.

These differ by the binding energy, of order 10% at neutron-star compactness. So a star
built with `--M 1.4 --tov-match` has a Newtonian rest mass of 1.4 Msun and reproduces the
radius of a TOV star whose GRAVITATIONAL mass is 1.4 Msun; the TOV star's own rest mass is
larger. The sidecar records both keys ("M" and "M_grav") and they are equal by
construction of the shoot, which is exactly the point being flagged.

Why accept it: the merger observables of interest (tidal disruption threshold, contact
frequency, GW phasing) track compactness M_grav/R, so pinning the gravitational mass and
the radius is the right pair to preserve. Matching the rest mass instead would reproduce
the baryon number but get the compactness wrong, which is what the whole matching device
exists to fix. This is the same compromise Sec. 18 makes for the quark EOS — with the
difference that there the code density IS the energy density, so both integrands share it
and the ambiguity does not arise. Quote pp star masses as gravitational masses.

### 20b.2 lambda and the thermal fraction

lambda multiplies P_cold, cs_cold and u_cold, but NOT the thermal term of the hybrid
P = P_cold + (Gamma_th - 1) rho u_th. So at fixed (rho, u_th) the ratio P_th/P_cold is
1/lambda times its unscaled value — about 1.9x at the lambda = 0.532 of SLy at
M = 1.4, and between 1.6x (MS1, lambda 0.630) and 2.1x (WFF1, lambda 0.486) across the
fits measured in Sec. 20b.

This is correct, not an oversight: u_th = max(0, u - u_cold) is the excess specific energy
the particle actually carries in the evolved variable u, and (Gamma_th - 1) rho u_th is
precisely the pressure that does the matching PdV work in the energy equation. Scaling it
by lambda too would break that correspondence. But the consequence is worth knowing when
reading results: in a lambda-matched star, shock heating is relatively more effective at
resisting compression than it would be in the unscaled published EOS.

## 21. Gravitating density: which rho couples to gravity

Newtonian gravity couples to ONE mass density and has no way to distinguish rest mass from
total energy. The three EOS in this code do not agree on which one the code variable `rho`
represents, and the disagreement has opposite sign on the two sides:

- quark (kind 0): `rho` IS the energy density, eps/c^2. The internal energy therefore
  GRAVITATES, which is closer to the relativistic answer.
- polytrope (kind 1) and piecewise polytrope (kind 2): `rho` is the REST-MASS density, so
  the internal energy does NOT gravitate. Measured for TOV-matched SLy, the shortfall
  eps/rho = 1 + u_cold is 1.010 at 1e14 g/cc, 1.024 at 5e14 and 1.066 at 1e15.

For strange quark matter the two differ by more than bookkeeping, because SQM is BOUND
(E/A < m_n): eps < m_N n_B, so eps/c^2 is SMALLER than the baryon-mass density —
measured 0.88 at n_B = 0.279 fm^-3, 0.96 at 0.600, crossing 1 near 0.9 where E/A passes m_n.

Consequences, and they matter for binary mode (Sec. 23):
- There is NO choice that is right for both species in a Newtonian code. Uniforming the
  conventions by moving the quark EOS to rest-mass density would make the QUARK star LESS
  accurate, not more, because it would stop the (real, relativistic) internal-energy
  contribution from gravitating.
- So a mixed NS-QS binary must PICK one gravitating-density convention, and the residual
  error on the other species must be stated with the results, not buried. The error is of
  order 5-12% in the gravitating density at merger densities, which is the same order as
  the differences between EOS that such a run would be trying to measure.
- The honest fix is a relativistic (CFC) formulation, where the distinction is not a
  convention; the separate XCFC engine of this repository is one. In this Newtonian engine a
  mixed-species result is qualitative on anything that depends on the mass ratio of the two
  components.

Kind 0 is kept as it is. The KL2002 reproduction is retained not out of
fidelity to the paper but as a VALIDATION ASSET — the byte-regression test T1 has already
caught two changes in this project that would otherwise have altered results silently.
A more realistic quark EOS is added as a NEW kind alongside (the pattern that worked for
kind 2), never by replacing kind 0: a replacement buys no physics and removes the safety
net. (The original kind-0 behaviour is the `--qm-no-cohesive` path, see the note in Sec. 2.)

## 22. Interacting quark matter (EOS kind 3)

Source: Alford, Braby, Paris & Reddy, as used in arXiv:2010.01509. The EOS is specified by
a GRAND POTENTIAL rather than by P(rho), which is the whole point of adding it:

    Omega = -(3/4pi^2) a4 mu^4 + (3/4pi^2) mu^2 (m_s^2 - 4 Delta^2) + B

with P = -Omega, eps = Omega + mu n_B_q, and the baryon density obtained as a DERIVATIVE,

    n_B = -(1/3) dOmega/dmu ,

instead of being reconstructed after the fact. That is what makes an equal-baryon-mass
NS/QS comparison well posed (Sec. 20b.1) and what lets the Witten criterion E/A be
evaluated at all; kind 0 cannot do either, because it has no independent baryon number.

Parameters and presets (`--eos qm --qm <preset>`, default ABPR = the paper's set):

| preset | B^(1/4) [MeV] | a4  | Delta [MeV] | m_s [MeV] | note                        |
|--------|---------------|-----|-------------|-----------|-----------------------------|
| ABPR   | 135           | 0.7 | 80          | 100       | arXiv:2010.01509 reference  |
| free   | 145           | 1.0 | 0           | 0         | reduces EXACTLY to kind 0   |
| cfl90  | 138           | 0.7 | 90          | 100       | stronger pairing            |
| ms150  | 135           | 0.7 | 80          | 150       | heavier strange quark       |

`--B14 --a4 --gap --ms` override individual fields of any preset.

`a4 = 1, Delta = 0, m_s = 0` collapses Omega to the linearised bag P = (eps - 4B)/3, i.e.
kind 0. That is the regression check and it is exact by construction, not by tuning.

VALIDATION
- M_max = 2.576 Msun for ABPR against 2.58 published (0.16%).
- `free` at B^(1/4) = 145 MeV: TOV M_max = 2.00542 Msun against an INDEPENDENT Python TOV
  integration of P = (eps - 4B)/3, which gives 2.00527 — agreement to 7.6e-5.
- u_cold agrees with the Python reimplementation to 2e-15 median / 5e-14 max, per particle,
  at identical rho (see below for why that check was initially misleading).

u_cold TABULATION (the accuracy limit of kind 3)
With a2 != 0 the inversion mu^2(eps) carries a square root and int P/eps^2 deps is not
elementary, so u_cold is tabulated on AL_NU points in mu over [mu_surface, 1200 MeV],
Simpson per sub-interval, LINEAR interpolation between nodes. Accuracy is set by the
interpolation, not the quadrature, so it converges as AL_NU^-2 — far slower than "Simpson"
suggests. Measured on a 1.4 Msun ABPR star via E_int(0) against the Richardson limit:

    AL_NU =   512 -> 0.42 %        2048 -> 0.023 %
            4096 -> 0.006 %       16384 -> 0.0006 %

AL_NU = 4096 is the operating point. NOTE: this was originally 512 and the resulting 0.4%
error was mistaken for a Python/C++ implementation disagreement for some time, because it
was measured through a comparison that was ALSO misaligned in time (below). Two independent
defects of similar size can hide each other; the fix was to make each check vary one thing.

SURFACE
Kind 3 has a sharp surface at finite density, like kind 0 — but at eps(mu_surface), NOT at
the sidecar `rho0`, which is written as 0 for kind 3 exactly as it is for kind 2. Analysis
code must recompute it (`temperature.qm_surface_rho_code`); reading `rho0` yields 0 and
silently disables the surface contour.

## 23. Binary mode (`sph_newtonian binary`)

Two fluid stars, no black hole. Differences from merge mode, all deliberate:

- Dissipation defaults to the MODERN scheme (`--visc td` + Balsara), whereas merge mode is
  frozen to the KL2002 contract (Sec. 19). Binary mode has no reproduction obligation.
- Geometry is measured from the PARTICLES (R99), not from the sidecar nominal radius, so a
  relaxed star's actual extent sets the contact separation.
- Radiation reaction drives the two stellar COMs (Sec. 7 applied per star), and switches
  off at contact — `r < contact_sep`. An earlier guard at 0.5x contact never fired, because
  the minimum COM separation reached 0.67x contact; the drag then pumped Jz by 25% and blew
  the separation from 12.4 to 39.9.
- Snapshot format v4 adds per-particle `spec` (material tag) and `star` (which star), so a
  mixed-EOS pair is representable. Header 92 bytes, 86 B/particle.
- A mixed-EOS pair converts by default (Sec. 24); `--no-burning` opts out. The
  gravitating-density caveat of Sec. 21 applies either way.

THERMAL INITIALISATION — ORDERING CONSTRAINT
`compute_forces()` re-adapts h in its first pass and only then computes rho, so two
consecutive calls return DIFFERENT rho. The convention u_th(0) = 0 (Sec. 17) therefore
holds only if the density pass that sets u is the LAST one before the snapshot is written.
Binary mode originally set u and then called compute_forces() again, leaving the snapshot
holding u_cold(rho_before) beside rho_after: a spurious u_th(0) that was 2% of u_cold in
the median, 34% at the worst particle, and rendered as a 2.7 MeV hot spot at t = 0 before
any physics had happened. Merge mode never had this because it writes the snapshot
immediately after setting u. Binary mode now matches merge exactly.

Binary mode also writes snap_0000 at t = 0, as merge does. Without it the first output was
at t = dt, so the initial data was not plottable and any check against the printed E_int(0)
compared different rho — which is how the tabulation error above stayed hidden.

### 22.1 The Witten check must be evaluated on the SCALED EOS

`--tov-match` rescales B, so a kind-3 star built with matching is NOT made of the published
parameter set. The E/A stability diagnostic was printed before the rescaling and therefore
described an EOS the run does not use: for ABPR at 1.4 Msun it reported 786.1 MeV while the
star actually built has E/A = 796.7 MeV (the value the sidecar writes, correctly).

This matters beyond bookkeeping because **E/A rises with B**, so the check could pass on the
published parameters and fail on the matched ones — reporting "Witten satisfied" for a star
that is not a strange star. Both numbers are now printed, the pre-matching one explicitly
labelled "as specified, before TOV matching", and the post-matching one labelled as the one
that matters. Consumers should read `qm_EoverA_MeV` and `qm_B14` from the sidecar, which
were already consistent with the scaled EOS.

### 22.2 What kind 3 models: a BARE strange star, and the Witten gate

Kind 3 models a **bare**
strange star. There is NO nuclear crust, and that is correct rather than an approximation.
A nuclear crust on a strange star is OPTIONAL — it exists only where accreted material is
present, held off the quark surface by the electric field of the electron layer and bounded
from below by neutron drip (free neutrons would fall onto the quark surface and be
converted). The bare configuration is the canonical one: density falls from ~1e14 g/cc to
zero across ~1 fm, on the scale of the strong interaction, not over a crust.

The second point is the load-bearing one. **A self-bound bare strange star
exists ONLY if strange quark matter is the true ground state of baryonic matter** — i.e.
E/A < 930 MeV (Fe-56), Witten's hypothesis. This is its condition of existence, not a
commentary on it. Above the threshold the matter decays to nuclei and the whole self-bound
configuration is void; quark matter then belongs inside a HYBRID star with a hadronic
envelope, whose surface is hadronic and where rho -> 0 continuously (a configuration this
mode does not model).

Nothing in the MATHEMATICS objects, which is why this needs an explicit gate. The surface
energy density is

    eps_s = 4B + 2 a2 mu_s^2 ,     a2 = (3/4pi^2)(m_s^2 - 4 Delta^2)/(hbar c)^3

(eliminate mu^4 between P = 0 and eps). Measured bounds over 360 parameter combinations
(B^(1/4) 120-200 MeV, a4 0.4-1, m_s 0-300 MeV, Delta 0-2000 MeV):

    a2 > 0 (m_s > 2 Delta):   eps_s > 4B
    a2 = 0 (bag, 'free'):     eps_s = 4B          exactly
    a2 < 0 (2 Delta > m_s):   2B <= eps_s < 4B

The lower bound is a floor, not an accident: for large |a2| the root of P = 0 goes as
mu_s^2 -> B/|a2|, so eps_s -> 4B - 2B = 2B. **So eps_s > 0 is guaranteed for any B > 0.**
Verified against the four shipped presets: eps_s/4B = 1.000 (free), 0.973 (ms150),
0.877 (ABPR), 0.840 (cfl90); and by brute force over 200,000 random parameter sets plus a
178,608-point grid of the physically discussed box — zero cases with eps_s <= 0.

B > 0 is SUFFICIENT but NOT NECESSARY, which is worth stating because the obvious summary
("the surface exists because the bag constant does") is wrong. Setting B = 0 exactly:

    m_s > 2 Delta (a2 > 0):   a surface SURVIVES, at eps_s -> 6 a2^2/A4
                              (m_s = 300, Delta = 0: eps_s = 228.8859223 = the limit)
    m_s <= 2 Delta (a2 <= 0): no surface at all; P > 0 for every mu > 0, so mu_s = 0

So what self-binding actually requires is a positive vacuum-like term in eps at P = 0. The
bag constant is one source of it; the strange-quark mass term is another, and it works alone.
Finite density at zero pressure is therefore not a property of quark matter as such, nor of
confinement specifically — it is a property of the EOS having such a term at all.

Formal B < 0 (an "anti-bag") has no surface: P(0) = -B > 0, and either the discriminant
a2^2 + (4/3) A4 B goes negative or both roots of mu^2 are negative, so the density falls
continuously to zero exactly as for a gravitationally bound star. Unreachable in the code:
qm_build CHECKs B14 > 0 and a4 > 0.

GATE (implemented): building a kind-3 star with E/A >= 930 MeV is a hard error naming
`--allow-unstable-sqm`, the same explicit-opt-out convention as `--no-burning`.
Evaluated on the FINAL EOS, after any TOV rescaling of B — E/A rises with B, so the
published parameters passing says nothing about the star (Sec. 22.1). With the flag the run
proceeds and prints a warning that the result must not be reported as a strange star.
All four shipped presets pass: E/A = 786.1 (ABPR), 828.5 (free), 782.9 (cfl90), 831.6
(ms150). For the ABPR a4/Delta/m_s the threshold is B^(1/4) = 156.8 MeV.

### 22.3 solve_pp: the bracket floor is a physics statement only for kind 2

solve_pp brackets a target mass by walking rho_c DOWN from 1e16 g/cc in factors of 0.8,
stopping at `scan_lo`, which is the crust-core join for kind 2 and the SURFACE density
otherwise. It used to abort when the next step fell at or below that floor.

For kind 2 that abort is correct: below the crust-core join the configuration is
crust-dominated and the model is not trustworthy. For a SELF-BOUND EOS the floor is only the
surface density, where M -> 0 continuously (Sec. 22.2), so every target below the maximum
has a root in the final interval and the fixed 0.8 factors merely stepped over it. The
symptom was masses accepted in no physical pattern: with `--eos qm --tov-match`, 1.1 and
1.3 Msun built but 1.2 did not, and 0.4-1.0 all failed. Now kind 2 keeps the abort and other
kinds bisect into [scan_lo, lo]; 0.4 through 2.5 Msun all build with monotone R_TOV.
Byte identity re-verified: 32/32 snapshots on the B30 cold regression.

### 23.1 Unequal masses, and two strange-matter species by accident

Unequal-mass binaries work and the orbital setup is correct: verified independently from
snap_0000 rather than from the code's own printout. For M0 = 1.0, M1 = 1.8 Msun at
r_i = 20.151336, the measured COMs are x0 = -12.95443007 and x1 = +7.19690560 against the
predicted -r_i M1/Mtot and +r_i M0/Mtot; the residual (2e-07) is entirely the %.8g
truncation of r_i in run_info.json, and the mass-ratio identity -x0/x1 = 1.80000000 = M1/M0
is exact to double precision. Global COM at the origin to 1e-14. Total momentum
|P|/scale = 7.5e-16 at t=0 and <= 1.5e-15 for the whole 840-step run, because a_rad is
proportional to v_COM so sum m_i a_i = gamma P = 0 identically. Per-star rigid-rotation
velocities match Omega0 x_i exactly. The lighter star sits further out, as it must.

TWO CONSTRAINTS THE USER MUST KNOW ABOUT, both found by review rather than by design:

1. PARTICLE masses must match to 1%, not star masses. The h iteration targets a neighbour
   COUNT and rho = sum m_j W, so a particle-mass contrast biases rho/P/cs exactly at the
   contact interface. This is CHECKed. The HCP lattice is quantised, so you cannot dial it
   in: build the lighter star, read its actual N, then set the heavier star's
   --n = round(N0 * M1/M0). For 1.0 + 1.8 Msun that is --n 900 then --n 1622; the natural
   --n 1600 gives a 1.16% mismatch and aborts. The abort message does the arithmetic for
   the user, but it is inherently a two-pass workflow.

2. `--tov-match` on an unequal-mass pair silently produces TWO DIFFERENT MATERIALS.
   B is rescaled per target mass, so the 1.0 and 1.8 Msun stars came out with
   qm_B14 = 135.852640 and 137.791819 (B 5.83% apart), hence different surface densities
   (4.498e-4 vs 4.776e-4 code) and different E/A: 791.74 vs 804.59 MeV, a delta of
   12.85 MeV/baryon. Both are < 930, so both are absolutely stable — but they are NOT the
   same matter, and under Witten's hypothesis the lower-E/A species converts the other at
   the contact interface. That is the physics --no-burning exists to acknowledge.
   The gate did not fire because it keys on `mixed_kind = (e0.kind != e1.kind)`, i.e. on
   KIND, not on EOS identity, so two kind-3 stars are never gated however far apart their
   parameters are. eos_identical() is bitwise, so the pair WAS flagged mixeos = 1 and the
   force pass really did evaluate two tables; the only signal was one line naming "TWO
   materials".
   RESOLUTION: a quantified warning now fires for `!same_eos && !mixed_kind`, printing both
   E/A values, their difference, both surface densities, and the fact that this is almost
   always an artefact of --tov-match rather than a physical configuration — no real binary
   has two bag constants. Warning and not a hard error, deliberately: the gravitating-density
   objection does not apply here (both sides are kind 3, same convention), and the energy
   scale is ~13 MeV/baryon against the ~100 of a nuclear-to-strange conversion. For a
   single-material unequal-mass pair, build both stars WITHOUT --tov-match. (Such a
   two-species pair converts by default, Sec. 24.7.)

ALSO FIXED, both silent before:
- `tmax < t_rad` printed a NEGATIVE orbit count and ran anyway. It is usually harmless
  because contact switches the drag off first, but if a run ends with the drag still on the
  stars were still being pulled together artificially when the data stops. Now noted, with
  a pointer to the rad_on column of diag.csv.
- The kind-3 `--tov-match` refit had NO post-condition: it only printf'd its two residuals,
  while kind 0 and kind 2 both CHECK 0.1% reproduction of (M_target, R_TOV). Until solve_pp
  learned to bisect toward the surface density (Sec. 22.3) its abort was acting as a crude
  safety net on the outer bag-scale search; removing that net without adding the real check
  would have left the branch able to fail silently. Now CHECKed. Measured residuals are
  1.6e-15 in M and 3.4e-16 in R, so the bound is not tight.

CAVEAT ON `merged`: it is latched the first time the two tag-COMs come within R99_0+R99_1,
i.e. it means CONTACT, not coalescence. In the 1.0+1.8 run contact was at t = 135 while the
separation was still oscillating at t_end = 400 (down to 1.31 at t = 361, back out to 5.61).
Do not read merged = 1 as "the remnant has formed"; remnant physics needs several thousand
code units, not 400.

## 24. Strange-matter conversion at contact

If strange quark matter and neutron stars both exist, Witten's hypothesis holds and dense
nuclear matter in contact with SQM CONVERTS, exothermically. An NS-QS binary simulated
without conversion is therefore not a rough approximation but an internally incoherent
configuration. This section is what `sph_newtonian binary` does about it. Everything here is inert
unless the two stars are DIFFERENT materials and one of them is self-bound quark matter;
the Sec. 23 behaviour is byte-identical otherwise (T7b-a below).

### 24.1 THE DENSITY CONVENTION, which this item forces (the crux)

What `rho` means, per EOS kind, as implemented:

| kind | EOS | `rho` is | `is_energy_density()` |
|------|-----|----------|-----------------------|
| 0 | quark, linearised MIT bag | ENERGY density eps/c^2 | true |
| 1 | single polytrope | REST-MASS density | false |
| 2 | piecewise polytrope | REST-MASS density | false |
| 3 | interacting quark matter (Alford et al.) | ENERGY density eps/c^2 | true |

Kind 3 was checked in the code rather than assumed: `P`, `cs`, `ucold` and `nB_fm3` all
invert `al_mu2(rho * AL_RHO_TO_MEV)`, which is eps(mu) solved for mu^2, so the argument is
an energy density in MeV/fm^3. It is on the same side of the split as kind 0.

**A mutable tag therefore collides with the convention, and the collision cannot be removed.**
In SPH `rho` is NOT stored state: it is `sum_j m_j W_ij`, recomputed from (m, x, h) every
force pass. The stored per-particle state is (m, x, v, u, h). So a tag flip cannot change
rho at all except by changing m, and changing m would (i) break the SPH mass conservation
the code CHECKs and diag reports, (ii) inject a density discontinuity through the `sum m_j W`
sum exactly at the front, where the physics is, and (iii) break conservation of the
momentum `P = sum m_i v_i` across the flip.

> **On reason (iii).** A mass change does NOT destroy the pair-antisymmetry of the momentum
> equation: the pair force `-m_i m_j (P_i/rho_i^2 + P_j/rho_j^2 + Pi_ij) grad_i W` is
> antisymmetric for ANY set of masses, so `sum m_i a_i = 0` holds instantaneously whatever m
> does. What a mid-run mass change breaks is conservation of `P = sum m_i v_i` ACROSS the
> flip: dropping m_i by ~12% at fixed v_i deletes 12% of that particle's momentum, and a front
> sweeping a star becomes a momentum sink of order 0.12 M_NS v. The full argument for not
> rescaling m is in Sec. 25.3.

**ADOPTED CONVENTION.** One density for the whole run: `rho` is the SPH mass density and
`m_i` is invariant under conversion. The flip changes only which EOS is evaluated on it
(P, cs, u_cold, n_B) and resets u (Sec. 24.3).

**The cost, stated rather than hidden.** At the instant of conversion the code silently
reinterprets rho from rest-mass density to energy density, i.e. it asserts
eps_quark = rho_restmass instead of eps = rho (1 + u_cold). The error is exactly the factor
tabulated in Sec. 21: 1.010 at 1e14, 1.024 at 5e14, 1.066 at 1e15 g/cc, so 1-7% in the
converted material's energy density (and hence in its pressure through the EOS) at merger
densities. This is ON TOP OF the 5-12% gravitating-density error Sec. 21 already documents
for any mixed run, and it has the same cure: a relativistic formulation, where the
distinction is not a convention.

A fully consistent flip is IMPOSSIBLE here. The only two ways out are to reformulate the
quark EOS in rest-mass/baryon density — which is ruled out for this item,
because it breaks byte identity with the KL2002 reproduction, the project's validation asset
(Sec. 21) — or to rescale m_i, which breaks mass conservation. The least-wrong option is
implemented and the limitation is recorded here, in the run's own stdout and in
docs/MANUAL_NEWTONIAN.md 6g.

**The ENERGETICS do not inherit the error.** The release is computed with each side in its
own correct variables: n_B on the nuclear side is rho/m_N (which is the DEFINITION of the
rest-mass convention), n_B on the quark side is the grand-potential derivative, and the
matching condition connects two correctly-evaluated states. Only the post-conversion
DYNAMICAL state carries the reinterpretation.

### 24.2 Threshold: no new constant

`rho > eos.ppB[PP_IDRIP]` = `ppB[1]` = 3.7836e11 g/cc. Read et al.'s four crust pieces are
labelled (their Appendix C) non-relativistic electron gas / relativistic electron gas /
NEUTRON DRIP / drip-to-nuclear-density, so piece 3 begins at drip and `ppB[1]` is its lower
edge. Literature drip is ~4.3e11 g/cc; the 12% gap is the accuracy of the published fit, and
the fit's own boundary is the right object because it is the boundary the run's EOS actually
has. Physics: below drip nuclei are bound in a lattice and Coulomb barriers keep a strangelet
away from nuclear matter — which is why ordinary neutron stars survive in a Witten universe;
above drip there are FREE NEUTRONS, absorbed with no barrier.

For the within-kind quark-on-quark case (Sec. 24.7) there is no Coulomb barrier and no drip,
so the threshold degenerates to the consumed species' own surface density, i.e. "is this real
matter".

**MEASURED, and it matters: at achievable SPH resolution the drip threshold never fires.**
The lowest-density NS particle over a whole N = 1988 merger is 1.02e13 g/cc, 27x above drip. Equal-
mass SPH cannot hold a crust (Sec. 20 says the same thing about the star build), so every
particle in the star is eligible and the threshold gates nothing. What actually decides how
much converts is the FRONT SPEED. The threshold is implemented, checked (T7b-b) and correct,
but it is not the operative physics at this resolution; do not present it as though it were.
`--burn-rho-cgs` overrides it, as a diagnostic knob only.

### 24.3 Energetics, computed from the EOS

No per-baryon constant appears anywhere. Per converting particle, at its current rho:

    consumed side (rest-mass kinds 1,2):  n_B = rho / m_N   (definition of the convention)
                                          E/A|nuc = m_N (1 + u_cold,nuc(rho))
                                          mass per baryon of the code variable m = m_N
    consumed side (energy kinds 0,3):     E/A|nuc = rho c^2 / n_B(rho)
                                          mass per baryon of m = E/A itself
    product side:                         E/A|quark = eps_q / n_B(eps_q)
    release:                              Delta(E/A) = E/A|nuc - E/A|quark      [MeV/baryon]
    deposited:                            Delta u = Delta(E/A) / (mass per baryon)   [c^2]

m_N = 939.56542052 MeV (the neutron), `--burn-mN` overrides. Read et al. define rho = m_B n_B
without pinning m_B, so the ~0.7 MeV spread between the proton, the neutron and the atomic
mass unit is a ~0.1% ambiguity in E/A|nuclear, i.e. ~1 MeV/baryon on a ~155 MeV release.

n_B for kind 3 is `-(1/3) dOmega/dmu`, a derivative of the potential (Sec. 22) — the reason
that EOS exists and the reason it is the preferred one here. **Kind 0 was extended to supply
n_B too**, because the shipped KL2002 star presets are kind 0 and would otherwise be unusable
as the quark side. It has no baryon variable of its own (it is the LINEARISED bag, a pure
eps-P relation), but the full bag model it reduces to does, and the two agree by construction:
with a4 = 1, a2 = 0 the kind-3 coefficient A4 IS (9/4pi^2)/(hbar c)^3, so
n_B = (4/9) A4 mu^3 = mu^3/pi^2, the free 3-flavour result. So kind 0's n_B is kind 3's
formula at a4 = 1, a2 = 0, B = rho0 c^2/4. **This is free with respect to byte identity**:
P(rho) and cs(rho) are untouched, n_B is a derived diagnostic. Verified against an
independently computed table — this implementation prints E/A = 829.20 MeV for star preset B
and 957.5 MeV for preset A, against 829.2 and 957.5 there.

The u update on conversion is

    u_new = u_cold,product(rho) + u_th,old + Delta u

i.e. rebase onto the product's cold curve, keep the thermal energy the particle already had,
add the release. `E_burn` accumulates `sum m_i (u_new - u_old)`, so the whole change to E_int
is booked, not just the release, and closure must be quoted against `E_tot - E_burn`. Measured
split on the two worked runs: the release itself is 0.23000 (N = 1988) and 0.22882 (N = 7990) code, and the
cold-curve rebasing sum m (u_cold,quark - u_cold,nuc) is NEGATIVE, -0.00985 and -0.01342, i.e.
-4.5% and -6.2% of E_burn. The sign is not a surprise: the quark cold curve sits BELOW the
piecewise-polytrope one at these densities, so rebasing gives a little internal energy back.

**Locally endothermic conversions are REFUSED**, not deposited. If Delta(E/A) <= 0 at that
density the quark state costs more per baryon and the conversion does not proceed
spontaneously; depositing a negative release instead would let the u >= 0 clamp launder it
into spurious energy. Counted as `n_endothermic_refused`. Witten's criterion is a statement at
P = 0 and does not guarantee the sign at every density.

### 24.4 Matching condition across the front — pick one, do not average

Delta(E/A) is undefined until the post-front state is fixed, and the choice has physical
content. `--burn-match`:

- `p` (DEFAULT) — CONSTANT PRESSURE, the subsonic deflagration case. Solve
  `P_cold,quark(eps_q) = P_i` for eps_q, where P_i is the TOTAL pre-front pressure (cold +
  thermal) from the force pass that has just run. Closed form for both quark kinds. The
  back-reaction of the heat about to be deposited on the post-front state is neglected: this
  is a first-order model and is declared as one.
- `nb` — CONSTANT BARYON DENSITY, a PROXY for a detonation, where the fluid has no time to
  expand. It is NOT the relativistic combustion adiabat / Chapman-Jouguet condition, and the
  code says so on stdout. Closed form for kind 0, bisection in mu for kind 3.

They give measurably different answers, which is the point: on the same N = 1988 NS-QS run,
`p` gives Delta(E/A) = 154.36 MeV mass-weighted mean (range 149.18-165.44) and `nb` gives
153.44 (range 102.10-158.14), and the run outcomes diverge (50% vs 29% of the system converted
by t = 400). The wide low tail of `nb` is the low-density material, where holding n_B fixed
puts the quark state far up its own cold curve.

Second-order but recorded: the bag constant B is a free parameter of the quark EOS, so
Delta(E/A) inherits its uncertainty. The release is a property of the chosen quark EOS, not a
universal number, and must be reported as such — `--tov-match` rescales B, so it also moves
the release.

### 24.5 The Witten gate

E/A at P = 0 for the PRODUCT species must be < 930 MeV (Fe-56) or the whole mechanism is
energetically forbidden. Star mode already gates kind 3 at build time (Sec. 22.2), but that
gate does not exist for kind 0 and does not see a star file handed to `binary`, so it is
re-evaluated here on the EOS the run actually uses, with the same `--allow-unstable-sqm`
opt-out. Measured: star preset A (kind 0, rho0 = 7.318e14 g/cc) gives E/A = 957.5 MeV and is
REFUSED with a message naming the flag; preset B (4.116e14) gives 829.20 and passes; a
TOV-matched 1.4 Msun ABPR kind-3 star gives 796.74 and passes.

### 24.6 Front propagation, and two wrong formulations worth recording

**RESOLUTION LABELS — a collision, and the convention in force throughout §24 and §25.** Two
incompatible naming conventions exist for the tests of these sections, one rung of the
same ladder apart. The relaxed STAR FILES are named for their own particle counts: `ns14_1k`
(N = 997), `ns14_2k` (N = 2015), `ns14_4k` (N = 3995), `ns14_8k` (N = 7991). The front-speed
and delivered-speed tests and the burn-probe series (24.6b) use those FILE names, so their
"8k" is a pair of two N~8000 stars, N = 16014 in total. The validation tests T7b-b to T7b-d
(24.9) name each PAIR by its total, so their "8k" is
the pair built from two `ns14_4k` stars, N = 7990, and their "2k" is N = 1988. **The token
"8k" therefore means N = 7990 in one set of tests and N = 16014 in the other, and "4k" means
N = 7990 in one and N = 4046 in the other.** Since the tier rule of 24.6c is keyed to N and to
nothing else, a reader who cannot resolve the token cannot apply the rule. **These sections
therefore quote the pair's total N with every resolution statement, and a "k" token appears
only inside a star FILE name with that file's own N beside it.**

`--burn-speed defl|det|contact|<km/s>`. This is the DOMINANT uncertainty of the whole item —
the microphysical speed spans orders of magnitude between laminar deflagration (cm/s-km/s,
Olinto 1987) and detonation, with turbulence and instabilities in between (Horvath &
Benvenuto; Niebergal et al. 2010; Herzog & Roepke 2011) — so it is a flag, never a constant.
`defl` = 1000 km/s = 1e8 cm/s, already FOUR orders of magnitude above the 1e4 cm/s top of the
laminar range of Olinto (1987) and five above the ~10 m/s the same reactive-diffusive
treatment gives; `det` = the local sound speed of the burnt material (~0.58c for quark matter,
a detonation proxy), `contact` = the naive kernel rule, see below.

THE MODEL: A RESIDUAL-GAP COUNTDOWN. Each unconverted particle carries `bgap_i`, the distance
the front still has to travel to reach it. Per step, in this order:

    bgap_i <- min( bgap_i,  min_j [ r_ij + credit_j ] )     (clamp: re-anchor to the CURRENT
                                                             separation; the front is no
                                                             farther away than this)
    bgap_i <- bgap_i - v_burn * dt                          (advance: at v_burn, and only at
                                                             v_burn)

igniting at `bgap_i <= 0`. j runs over CONVERTED neighbours inside the kernel; the sub-step
over-run `credit_j = min(bgap_j, 0) <= 0` recorded when j itself ignited makes the advance
exact to within a fraction of a step rather than a whole one. The seed material carries
`BURN_GAP_NONE` and therefore no credit. This is an eikonal/Dijkstra front on the particles,
integrated forward with a monotone clamp: the gap to the next particle is crossed in r/v and
nothing else is accrued on the way, so the delivered speed is v_burn independently of the
spacing d. h enters only through which pairs are neighbours at all. Serial, index-ordered,
two-pass (advance, then convert) so that a particle converted mid-pass cannot become a source
for its higher-indexed neighbours in the same step. Verified thread-independent (diag.csv and
snap_final.bin identical at 1 vs 8 threads with burning live).

**Superseded rule 1: an inherited ARRIVAL TIME** `t_j + r_ij/v`, stored once — a Dijkstra
front on the SPH neighbour graph. It looks right and is not: a quark particle becomes a source
the first time an NS particle enters its KERNEL, and with h capped at 3 code units and the two
stellar surfaces already within ~5 at t = 0, that happens essentially immediately. The stale
clock then banks the entire pre-contact approach, and the measured front speed came out ~17x
the prescribed one. The countdown cannot bank because the clamp is applied only while a
converted neighbour is actually in the kernel and it RE-ANCHORS the gap to the current
separation every step.

**Superseded rule 2: a PROGRESS INTEGRAL** `d(phi_i)/dt = v_burn / r_i(t)`, with r_i the
distance to the NEAREST converted neighbour, igniting at phi = 1. This is what the first
implementation used and it was WRONG BY A CONSTANT FACTOR. In steady state (front advancing one particle
layer per time tau) the nearest converted neighbour sits at m*d, then (m-1)*d, ..., then d,
one layer per tau, so the particle accrues

    sum_{j=1}^{m} tau*v/(j d) = (v tau / d) * H_m,

H_m the harmonic number over the m layers inside the kernel radius. Setting that to 1 gives a
delivered speed V = v * H_m. Note the mechanism: the over-count comes from the TIME SERIES of
the nearest-neighbour distance — the accrual earned while the front was still far away — NOT
from a spatial sum over neighbours (the shipped line used `min` over converted neighbours, so
only one ever contributed at a time). The argument that "the progress
integral cannot bank because it accrues at v/r, which is small precisely when the neighbour is
far" is FALSE: small is not zero, and integrated over the approach it is exactly H_m.

The spacing d CANCELS, so the resolution-independence test could not see the factor, and the
factor is exactly proportional to v, so the 1/v test could not see it either. At the shipped
neighbour setting (N_T = 50 => kernel radius 2.29 d => m = 2) it is H_2 = 1.5. **A
`--burn-speed X km/s` run under the progress integral delivers ~1.5X on frozen
geometry.** That factor does NOT, however, rescale live-merger results: see 24.6b.

**A third rule was evaluated and rejected**: normalising the accrual by the number of
contributing converted neighbours, `phi += dt*v*n/sum_j(r_ij)`. (`n/sum(r)` is the reciprocal
of the ARITHMETIC mean distance; a code comment called it the harmonic mean, which is wrong.)
It reduces the error to 1.048-1.050 on the glass but does not remove it, and it leaves the
delivered speed a function of the neighbour count — precisely the dependence being fixed.

**`--burn-speed contact` is the naive rule and is superluminal, not merely resolution-set.**
It converts on kernel contact, i.e. the front advances ~2h per step. Measured: it burns a
6.3-code-unit NS in ~1.0-1.1 code units of time, a front speed of several c (3.4c at N = 1988
and 3.7c at N = 7990 by the geometric estimator). It is retained only as a limiting case and every run
using it prints, three times, that its front speed is numerical. Do not read it as a
prediction.

**Two regimes.** The T7b-d result that for v >~ 0.03c the conversion rate obeys 1/v to 0.04%
does NOT hold for the countdown — it was measured against the superseded progress integral.
Measured over the SAME interval 3000-9000 km/s at all three resolutions (burn
duration = the f_conv 0.05 -> 0.30 window of diag.csv):

    t_burn ~ v_burn^-0.33 (N = 1988),  v_burn^-0.44 (N = 7990),  v_burn^-0.43 (N = 16014).

A front-controlled burn would give v^-1, so no statement of the form "halving the front speed
doubles the burn time" is true in this code. **Quote the three exponents over the SAME range or
none of them.** Quoting "0.435 at 1k over 3000-27,000; 0.440
at 4k over 3000-9000" side by side (that "1k" is N = 1988 and that "4k" is N = 7990) is wrong: those
are two different ranges, the first contains the saturated 27,000 km/s point, and over the
common range the N = 1988 figure is 0.33.

**-0.44 is NOT a universal exponent**, and must not be quoted as one — but NOT because it is
"a consequence of the additive law of 24.6b at ONE resolution, and it moves with N as v_adv
does". Neither half of that statement holds:

- The additive law does not produce -0.44. Integrated over 3000-9000 km/s from the measured
  delivered medians it predicts -0.69 (N = 1988), -0.75 (N = 7990), -0.77 (N = 16014) — a
  factor 1.7-2.1 STEEPER than measured, at every resolution. **The additive law accounts for
  about half of the observed insensitivity and the residual is UNEXPLAINED.** The candidate is
  the interface-area-limited regime below (conversion rate set by hydrodynamic growth of the
  contact area, which damps the response to any front speed), but that is a conjecture and
  nothing measured here separates it from the alternatives. Do not state it as a cause.
- It does not track v_adv either: it rises 0.33 -> 0.44 from N = 1988 to N = 7990 and is then
  FLAT to N = 16014, across a step over which v_adv falls 27%.

The exponent that IS well-founded is the sensitivity of the DELIVERED SPEED to the flag,

    d ln(v_delivered) / d ln(v_burn) = v_burn / (v_burn + v_adv(N)),

which is 0.68 at 3000 km/s and 0.87 at 9000 km/s for N = 16014, and tends to 1 only as
v_adv/v_burn -> 0 — which, per 24.6b R4, it does not do at any resolution this project will
run at low prescribed speed. That is a statement about the delivered speed, not about t_burn.
The qualitative two-regime picture stands — below some speed the
flow supplies fresh interface faster than the front consumes it — but the crossover must be
quoted from 24.6b, not from a 1/v fit and not from a v^-0.44 fit.

**And the headline consequence, now stated as the BOUND it actually is:** the slowest runs
this code has made — flags 667 and 1000 km/s at N = 7990, both TIER 3 under 24.6c and
therefore carrying NO front-speed label at all — convert 0.150% and 3.705% of a 1.4+1.4 Msun
NS-QS system in 400 code units = 2 ms. **The warrant for reading those as upper bounds is NOT
the 1.5x**, which is a frozen-geometry number and therefore inadmissible as a bound on a live
run by this section's own rule (an earlier version of this paragraph used it, and also quoted
an additive "1390-2630 km/s" whose lower end is the N = 16014 value and belongs to no such
run). The warrant is three-part and none of it is frozen-geometry:

1. MONOTONICITY, measured on these very rows: at fixed N = 7990 the converted fraction rises
   0.150% -> 3.705% -> 48.836% -> 49.975% as the flag rises 667 -> 1000 -> 6000 -> 9000 km/s.
2. STRUCTURAL: b(t) = min over s of [g(s) - v_burn*(t-s)] gives b(t) <= g(s0) - v_burn*(t-s0)
   at the first-sighting step s0, so a particle ignites no LATER than a front crossing its
   first-sighting gap at exactly v_burn. The running minimum is one-sided. Hence
   v_delivered >= v_burn particle by particle, with no frozen-geometry input — and it is
   confirmed live (v_adv positive in all ten instrumented runs; median 2630 km/s at N = 1988
   and 1900 at N = 7990, the two resolutions those rows sit at).
3. HEADROOM: the comparison the conclusion needs is against a LAMINAR front (<~0.1 km/s), not
   against the flag. Every measurement of either rule — frozen geometry (~1x the flag for the
   countdown, ~1.5x for the superseded integral) and live post-fix (1.1-3.5x) — puts the
   delivered speed within a factor of a few of a 667 or 1000 km/s flag, i.e. three to four
   orders above laminar. The bound does not depend on which factor is right.

So a genuinely laminar front must convert LESS. **Laminar
burning is dynamically irrelevant on the merger timescale** — as an upper bound, which is the
only form this code can establish, and which is all the conclusion needs. That is exactly the
timescale argument Bucciantini et al. (2019, App. A) make when they neglect burning — now
demonstrated rather than assumed, and it is why `--no-burning` is a legitimate comparison mode
and not merely a regression path. When the OTHER side of that comparison is quoted (conversion
consuming the NS at a prescribed 9000 km/s), the delivered speed must be the N = 7990 one —
10,983 km/s, p10-p90 8171-16849 = 0.027-0.056c — because that is the resolution at which the
conversion fraction was measured; the N = 16014 delivered median belongs to no conversion
result, and the two runs (pre-fix conversion, post-fix instrumentation) must be named as two.

Note what 24.6b forces into the open here: **this code cannot simulate a laminar front at
all.** A true laminar deflagration is <~1e4 cm/s = 0.1 km/s (Olinto 1987); the contamination
floor is 1390 km/s at the highest resolution run and falls only as N^-0.22, so the slowest
front the code can DELIVER is four to five orders of magnitude above the laminar range at any
achievable N. Quote any converted fraction with its
resolution and its tier (24.6c) attached. The order-of-magnitude sanity check (1000 km/s x 2 ms = 2 km
against a measured mean interparticle spacing of 1.707 km in the `ns14_1k` (N = 997) neutron star,
`<(m/rho)^(1/3)>` = 1.15617 code; an earlier figure of 2.1 km quoted here was wrong) is a
sanity check only, and a smaller spacing makes it marginally WEAKER, not stronger, since the
front then crosses more particles in the same 2 ms. The evidence is the direct measurement.

One resolution caveat on the START time, as distinct from the speed: ignition begins at first
KERNEL overlap, not at geometric contact, because that is when SPH considers the two fluids to
be in contact. With surface h ~ 1.7-1.9 code units the front therefore lights up tens of code
units before the COM contact latch fires (measured t_first = 60.9 vs contact at 128.2 for the
N = 1988 worked example). That offset is a surface-smoothing artefact and shrinks with
resolution (t_first = 49.8 at N = 7990); the SPEED, which is what T7b-d tests, does not.

### 24.6b Front-speed calibration: what is delivered, as against what is prescribed

`--burn-speed X` sets the PRESCRIBED speed. This section is the normative statement of what
the code then delivers, and it is a MEASUREMENT in every case, never an assumption.

**On frozen geometry the shipped function delivers the prescribed speed, and it is certified
by TWO SEPARATE CODE PATHS that agree.** `burn_calibrate()` runs at binary startup on the
actual initial particle distribution and prints delivered/prescribed with 10-90% spread, R/d,
the layer count m and the H_m the superseded rule would have applied. It refuses rather than
guesses in four cases (no burnable pair, no neighbour statistics, a degenerate seed, too few
local fits) and warns loudly above 10% deviation. But `burn_calibrate()` RE-IMPLEMENTS the
rule, so the shipped `burn_step()` is certified separately by `sph_newtonian burnprobe`, which calls the
real function with positions frozen and gravity and hydrodynamics never called again — so
there is no advection channel at all. Both paths have now been run on all three
consumed-species star files:

| consumed-species star file | burnprobe (the shipped `burn_step()`) | burnprobe 10-90% | `burn_calibrate` (re-implementation) |
|---|---|---|---|
| `ns14_1k`, N = 997  | 1.0007 | 0.983-1.075 | 1.0011 |
| `ns14_4k`, N = 3995 | 0.9945 | 0.977-1.025 | 0.9944 |
| `ns14_8k`, N = 7991 | 0.9955 (0.9956 at fixed dt) | 0.977-1.021 | 0.9955 |

Each burnprobe cell was measured at prescribed 1000 AND 9000 km/s, and at both a v-scaled
timestep (0.25*d_mean/v_burn) and a fixed absolute dt = 2 code units; the ratio is the same at
both speeds and moves by at most 1e-4 between the two timestep conventions (7545 local
gradient fits at N = 7991). `burn_calibrate()` is exactly v-independent by construction (its
sweep timestep is d/4v), so it has no speed entry. `burn_calibrate()` writes its
ratio to the run's `run_info.json` as `burn_delivered_over_prescribed`.

**THE AGREEMENT OF THE TWO COLUMNS IS ITSELF THE RESULT** — they differ by at most 4e-4 — and
it is the cross-check whose absence let the H_m = 1.5 defect ship through two correct tests.
Neither column alone establishes it: a re-implementation validated only against itself is what
failed last time. Any future change to `burn_step()` must be re-certified against BOTH.

The residual is the first-passage path tortuosity of a disordered point set, a property of the
particle distribution and not of the rule; on a uniform glass it approaches 1 as the kernel
widens (0.963 / 0.982 / 0.990 at R/d = 1.89 / 2.26 / 2.71, i.e. N_T = 25 / 50 / 80) while H_m
moves 1.0 -> 1.5, which is the test that the delivered speed no longer tracks H_m.

**This 0.6% accuracy constrains a LIVE merger in NO WAY WHATEVER.** It must never be quoted as
a bound on a live run, and the rest of this section is what a live run actually does.

**In a LIVE merger the delivered speed is LARGER, and this must be stated wherever a burning
result is quoted.** Over 10 instrumented runs and 26,698 ignitions spanning 1000-27,000 km/s
and three resolutions (`--burn-diag <csv>`, one row per converted particle):

- 100.00% of ignitions are the countdown reaching zero. The arrival channel — a converted
  neighbour appearing inside the kernel — fired ZERO times, and the clamp was not active on
  the ignition step for a single particle. The reason is dimensional: `v_burn*dt` is 5e-4 to
  5e-2 code length against a spacing of ~1, so no neighbour can appear that close in one step.
- **THE MECHANISM. The statement "the clamp re-anchors the gap
  DOWNWARD as the two stars close on each other, and the rule credits that closing to the
  front" is measured FALSE.** The instrumented column `v_approach` is
  `-d|r_ij|/dt` (`burn_step()` in src/main.cpp), so positive means CLOSING; its MEDIAN IS NEGATIVE
  in every run (-3583 km/s at N = 16014 / prescribed 3000, -8302 km/s at N = 16014 /
  prescribed 9000), and only 34-41% of ignitions
  have a closing source at all. At the moment of ignition the median source-target pair is
  SEPARATING, and bulk approach of the two stars accounts for only 3-9% of the clamp-closed
  distance. What the rule actually does is visible in its own algebra: the clamp and advance
  integrate to

      b(t) = min over s <= t of [ g(s) - v_burn*(t - s) ],

  so ignition is a RECORD-BREAKING statistic of the gap process — the running minimum banks
  only those excursions in which the gap closes faster than v_burn, and never gives one back.
  What it harvests is kernel-scale velocity FLUCTUATION at the churning contact interface,
  sampled over a baseline of ~1.5 h; one-sided, hence biased upward whatever the sign of the
  mean approach. Consistently, the clamp bites on only 2-10% of exposed steps and each bite is
  ~3% of a particle spacing: neither a discrete front hop nor continuous tracking of an
  approaching neighbour.
- **THE LAW IS ADDITIVE.** Writing chi = v_burn*(t_ignite - t_first_src)/r_first_src, the
  delivered speed is v_burn/chi = r_first_src/(elapsed), and

      v_delivered = v_burn + v_adv(N),

  with v_adv INDEPENDENT of the prescribed speed and a function of RESOLUTION only. At
  N = 1988 over a factor 13.5 in v_burn (1000/3000/6000/9000/13500 km/s) v_adv is
  2517/2518/2855/2736/2661 km/s — mean 2658, scatter 5.47%. (27,000 km/s = 0.09c breaks out at
  4877 and is geometric saturation, not a failure of the law.) The 1000 km/s cell is the
  WEAKEST in that sweep and carries its caveat wherever it is quoted — only 86 of the 997 NS
  particles ignited, a truncated sample biased toward the fastest deliverers — but the law
  does not rest on it: dropping it leaves mean 2693, scatter 5.2% over the other four. A
  MULTIPLICATIVE rescaling is
  beaten by 11-14x on relative residual and is EXCLUDED. TWO independent routes agree — a
  six-point speed sweep and matched-burn-progress ratios — and the sweep reproduces on direct
  recomputation from the same files. The recomputation is a reproducibility check, NOT a third
  route: re-deriving one quantity from one dataset is one measurement, however many estimators
  are applied to it. This is still the most robust result in the exercise and it is what makes
  an operational labelling rule possible at all.
- **THE NUMBERS.** Median v_adv = 2630 km/s at N = 1988, 1900 at N = 7990, 1390 at N = 16014.
  Delivered medians with p10-p90:

  | N | v_burn | n_ign | chi | delivered (median) | delivered p10-p90 |
  |---|---|---|---|---|---|
  | 1988  | 3000 | 792  | 0.5436 | 5518  | 3894-8216   |
  | 7990  | 3000 | 3358 | 0.6222 | 4822  | 3032-8157   |
  | 16014 | 3000 | 6491 | 0.6742 | 4450  | 2918-7753   |
  | 1988  | 9000 | 997  | 0.7668 | 11736 | 8967-16979  |
  | 7990  | 9000 | 3993 | 0.8195 | 10983 | 8171-16849  |
  | 16014 | 9000 | 7991 | 0.8716 | 10326 | 7973-15571  |

  The estimator systematic is ONE-SIDED and POSITIVE: the mean per-particle v_adv exceeds the
  median by +21% (N = 1988), +37% (N = 7990), +55% (N = 16014). Quote the median with that
  band. Where converted
  MASS or a burn RATE is the quantity, use the upper (mass-weighted) end.
- **THE ESTIMATOR IS VALIDATED, and not only against itself.** Identities reproduce to 1e-9;
  frozen geometry returns exactly v_burn; and the chi-derived effective speed predicts the
  MACROSCOPIC burn durations measured independently from `diag.csv` f_conv(t) to 0-7%
  (N = 16014 over N = 7990 duration ratio at 9000 km/s: predicted 1.064, observed 1.064; at
  3000: predicted 1.084, observed 1.051). Use the WALL-CLOCK definition above; a "duty-corrected" variant dividing by
  ACTIVE rather than elapsed time is a mechanistic diagnostic, NOT a delivered speed.
- CROSSOVER (v_adv = v_burn, below which the prescribed speed is not the leading term):
  ~2630 km/s at N = 1988, ~1900 at N = 7990, ~1390 at N = 16014 on the median estimator; use
  ~2200 at N = 16014 on the conservative mass-weighted estimator. A run quoted as "a
  deflagration at 1000 km/s" is MISLABELLED at every resolution this code has reached — at
  N=1988 / 1000 km/s the delivered median is 3516 km/s (p10-p90 2723-5647), 3.5x the flag.
  **That 3516 is the weakest number in the set and must always carry its caveat:** the run
  converted only 86 of 997 NS particles (8.6%) inside t_max, so it is a truncated sample and
  the truncation selects the FASTEST deliverers. It is good for the direction and the order of
  magnitude — which is all tier 3 needs — and must not be used as a calibration.
- The effect is concentrated in the FIRST-LIT CONTACT LAYER: v_adv is 3-4x larger in the early
  third of ignitions than in the late third. Any quantity dominated by the contact layer is
  more contaminated than the medians above suggest.

**Pre-fix results cannot be rescaled by 1.5.** Matched-delivered-speed runs of the pre-fix and
post-fix binaries do not reproduce each other in either direction, and at the SAME flag the
post-fix binary is ~14% FASTER although on frozen positions it delivers 1/1.5 of the pre-fix
speed. The two are different dynamical models, not the same model times a constant, so there
is no single rescaling factor for pre-fix burning results in a live merger. The 1.5 is
a FROZEN-GEOMETRY, steady-planar-front number and does not transfer.

**CONVERGENCE: neither box cleanly, and the criterion's own benchmark was wrong.** The
N = 16014 point exists.

- v_adv FALLS with resolution — monotonically, under every central-tendency estimator, at both
  prescribed speeds, matched on burn progress or not. **A finite plateau is EXCLUDED at
  3.2 sigma**; the "physical interface churning as a plateau near 1500-2000 km/s" box is dead.
- It does NOT fall as N^-1/3. Measured: **p = 0.22 +/- 0.07** (68% [0.15, 0.29], 95%
  [0.08, 0.36]). Its SECOND SIGNIFICANT FIGURE IS NOT DETERMINED: three resolutions, ONE
  realization each, and the choice of central-tendency estimator alone spans p = 0.17
  (mean/aggregate) to 0.29 (median) under identical matching. The uncertainty is SYSTEMATIC,
  not statistical — the bootstrap over particles is 0.015-0.037 and is misleadingly small.
- The BENCHMARK must be measured, not assumed. In these runs the kernel width does not fall as
  N^-1/3 either: median h at ignition is 1.677/1.181/0.966 code at 3000 km/s and
  1.817/1.201/0.974 at 9000, i.e. p_h = 0.265-0.301, because the coarser and slower runs
  ignite a more expanded remnant. Against p_h ~ 0.28 the measured p is 0.9 sigma LOW; against
  1/3 it is 1.6 sigma low, which is NOT an exclusion. The two prescribed speeds agree about
  the exponent to the third decimal (matched medians 0.290 vs 0.288).
- Convergence shows in the SHAPE too: the fraction delivering within +/-10% of the flag rises
  2.1 -> 12.0 -> 14.5% (3000 km/s) and 23.8 -> 28.8 -> 32.6% (9000 km/s), while the fraction
  above twice the flag falls 41.0 -> 28.8 -> 23.5%. A growing minority delivers BELOW the flag
  (0.6 -> 8.0 -> 12.2% at 3000) — a particle that loses its converted neighbour freezes its
  countdown and waits — so the median approaches v_burn partly as the difference of two
  unconverged effects of opposite sign. A further reason not to defend the second digit of p.
- **MUST NOT SAY:** that v_adv is a physical turbulent flame speed (the churning IS physical
  and IS resolution-converged — the second-order velocity structure function at fixed physical
  separation is the same to a few per cent over a factor 8 in N — but v_adv is the rule's
  kernel-scale SAMPLING of it and that sampling shrinks with h; do not conflate them); that
  the resolution error bar shrinks as N^-1/3; that v_adv converges to zero at any resolution
  this project will run; that the burnprobe frozen-geometry accuracy constrains a live merger.
- **MUST SAY:** at no achievable resolution is v_adv negligible at LOW prescribed speed.
  Driving v_adv below 10% of a 3000 km/s flag needs N = 1.8e6 (p = 1/3) to 5.8e8 (p = 0.15),
  against 16,014 today. At 9000 km/s the same target needs only 5e4-2e5 and IS reachable. The
  line between labelable and unlabelable is a line in PRESCRIBED SPEED, and it is real rather
  than a hedge.

### 24.6c The LABELLING RULE (BINDING)

Burning results are labelled under these terms and no others.

**R0 THE QUANTITY.** v_delivered = v_burn + v_adv(N). `--burn-speed` is an INPUT PARAMETER,
never by itself a result label.

**R1 THE NUMBERS.** Median v_adv = 2630 (N=1988) / 1900 (N=7990) / 1390 (N=16014) km/s, with
the one-sided band -0%/+21%, -0%/+37%, -0%/+55% respectively. For N > 16014 use
v_adv(N) = 1390*(N/16014)^-p with p = 0.22, propagating p = 0.22 +/- 0.14 at 95%. Do NOT use
p = 1/3. Do NOT extrapolate below N = 1988 (that point is already pre-asymptotic:
r_first_src/h = 1.96 there against 1.47-1.55 at N = 7990 and N = 16014).

**R2 THREE TIERS**, with a = median v_adv(N):

| tier | condition | how it may be quoted |
|---|---|---|
| T1 LABELABLE | v_burn >= 4a | MAY be labelled by the prescribed speed PROVIDED the delivered speed is in the same sentence or table cell. Form: "prescribed v_burn = X km/s; delivered = X + a km/s (+A%/-0), N = <N>". |
| T2 DELIVERED ONLY | a < v_burn < 4a | MUST be quoted by DELIVERED speed. The prescribed speed may appear ONLY as an input parameter in a methods/configuration table — never in a results caption, abstract, figure label or conclusion. |
| T3 UNCONTROLLED | v_burn <= a | NOTHING may be claimed about a front speed, prescribed or delivered. Describe as "front speed set by interface contamination at this resolution; prescribed speed not controlling". |

Thresholds: T1 needs v_burn >= 10500 (N=1988) / 7600 (N=7990) / 5600 (N=16014) km/s. T3 bites
at v_burn <= 2630 / 1900 / 1390, tested with the CONSERVATIVE mass-weighted a (i.e. <= 2200 at
N=16014). Worked T1: "prescribed 9000 km/s; delivered 10,300 km/s, i.e. +15% (+24%/-0) at
N = 16014". Worked T2: "delivered 4450 km/s (prescribed 3000, N = 16014, resolution
contamination +48%)". FORBIDDEN: "a deflagration at 3000 km/s" for an N=16014 run — 67.8% of
its particles exceed 3750 km/s.

**R3 NEVER A SINGLE SPEED WITHOUT ITS SPREAD.** At N=16014, prescribed 3000 -> delivered
p10-p90 2918-7753 km/s (factor 2.66), only 14.5% within +/-10% of the flag; prescribed 9000 ->
7973-15571 (factor 1.95), 32.6% within +/-10%. Minimum acceptable form: "delivered 4450 km/s
(p10-p90 2900-7800)".

**R4 CONVERGENCE** may be stated only as in 24.6b above, including its MUST-NOT list.

**R7 SCOPE.** Derived from NS-QS mergers at N = 1988-16014 with nngb = 50 and the
resolution-set limiter off (i.e. NOT `--burn-speed contact`, which sets `burn_reslim`), at
prescribed speeds 1000-27,000 km/s. NOT tested at other neighbour numbers (the
frozen-geometry ratio itself moves 0.965 -> 0.983 -> 0.991 as nngb goes 25 -> 50 -> 80, so
that lever is known to bite), for `--burn-speed contact` or `det`, or for quark-on-quark
conversion. Applying it outside that scope requires re-measurement.

**STILL UNMEASURED:** a SECOND REALIZATION at any fixed (N, v_burn)
— the whole realization-noise floor is inferred indirectly from the 5.47% scatter of the
N = 1988 speed sweep, which under an exact additive law should be zero. Also: an N = 32028 run (but
predictions there separate by only 13% against a ~6% realization floor, so it is a ~2 sigma
experiment, not decisive); separation of h from dt (both fall as ~N^-0.28 here and there is no
`--cfl` flag in binary mode); nngb variation at fixed N; direct instrumentation of the ACTIVE
elapsed time and the total clamp drop; and ANY run at 1500-2500 km/s prescribed at N = 7990 or
N = 16014 run to full conversion — every point below 3000 km/s is the N=1988 / 1000 km/s run, which
converted only 86 of the 997 NS particles (8.6%; `run_info.json` keys
`burn_calib_n_particles` = 997 and `N_converted` = 86), a truncated and selection-biased sample of the fastest deliverers, and
that is exactly the regime where the labelling rule bites hardest. Also unmeasured: whether
v_delivered converges to v_burn AT ALL rather than overshooting downward (the below-flag
population grows with N), and the physical status of the churning itself at l < 2h.

### 24.7 Scope: the gate moved from `mixed_kind` to `!same_eos`

Binary mode originally gated on EOS KIND, so two kind-3 stars with different bag constants — which is what
`--tov-match` produces on ANY unequal-mass pair — sat in contact as two distinct
strange-matter species with no gate at all. Conversion now covers that case: the species with
the HIGHER E/A at P = 0 is consumed by the one with the lower. Three cases:

- nuclear + quark: nuclear -> quark. The NS-QS case this section was written for.
- quark + quark: higher-E/A -> lower-E/A. Verified on the example of Sec. 23.1, 1.0 + 1.8
  Msun TOV-matched ABPR: E/A = 791.74 vs 804.59, the code selects species 1 -> species 0 and
  measures a release of 12.24 MeV/baryon mass-weighted mean (range 11.12-12.82) against the
  12.85 MeV static difference — the spread being the density dependence.
- nuclear + nuclear: no Witten physics at all. One NOTE, no gate, no burning.

Burning is ON by default whenever it is possible. `--no-burning` remains the escape hatch and
prints a loud acknowledgment naming the species, their E/A, and Bucciantini et al. 2019 App. A.
A single polytrope (kind 1) as the consumed side is a hard error: it has no crust structure to
compute a drip density from, so the threshold would have to be an invented constant.
`--cold` + burning is a hard error: the release has nowhere to go.

### 24.8 Reporting

Converted MASS. n_B(rho) is well defined pointwise, so the
LOCAL energetics at the front is well defined, but a per-particle baryon count
N_B,i = n_B(rho_i) m_i/rho_i DERIVED from rho each step is NOT constant along a trajectory in
the energy-density formulation (a 14% drop is measured compressing a quark particle from rho0
to 1.4e15 g/cc), so a global baryon budget built that way would be a fabricated number. Mass
is exact.

> **The baryon ledger (Sec. 25).** A count DERIVED from rho each step drifts, so the ledger of
> Sec. 25 does not recompute it: `--baryons` freezes
> N_B,i once, at star construction, and carries it as a per-particle Lagrangian invariant, so a
> global baryon budget IS available and is exactly conserved (including across BH accretion,
> which books `N_B_acc`). Converted BARYON NUMBER is reported beside converted mass; they
> differ, and f_M is the currency-mixed one. What Sec. 25 does NOT claim is that the code's
> hydrodynamics conserves baryons — see `nb_gap`, Sec. 25.4. `sum m_i` is also NOT a
> gravitational mass (Sec. 25.7), and the absence of neutrino losses stated below does NOT
> mean that no energy leaves (Sec. 25.6): the GW radiation-reaction drag is a modelled sink.

- `diag.csv` appends `M_conv, f_conv, E_burn, N_conv` LAST, after the thermal and `--visc td`
  columns, so no pre-existing column moves; present only when burning is live.
- `run_info.json` gains 22 `burn_*` fields, including
  `burn_release_is_upper_bound_no_neutrino_losses: 1`.
- Snapshots need no new version: conversion is recorded in the v4 `spec` tag, and `star` still
  says which star a particle came from, so "converted" is `star == 0 && spec == 1`.

NEUTRINO CAVEAT, printed by the code and repeated here: there are no neutrino losses anywhere
in this code. ~155 MeV/baryon heats matter to temperatures where neutrino cooling competes with
the dynamical time, so the retained release — and every temperature and every ejecta figure
downstream of it — is an UPPER BOUND.

### 24.9 Validation

| id | test | result |
|----|------|--------|
| T7b-a | conversion OFF reproduces the pre-conversion code bit-for-bit | 3 configs BYTE-IDENTICAL to a reference binary built from the pre-conversion source: QS-QS binary (diag.csv + 32 snapshots), NS-QS `--no-burning` (diag + 32), KL2002 `merge --run B30 --cold` (diag + 62 + accretion.csv) |
| T7b-b | threshold bracket | with the threshold at 3.41650e14 g/cc the interface particle converts (2 particles, t = 139.174); at 3.42030e14 it does not (0 particles). Bisected switch-over at 3.4184e14, bracketed to 1.1e-3 relative ((3.42030-3.41650)/3.4184; an earlier figure of 1.071e-4 for the same bracket was a factor-10 slip) |
| T7b-c | energy closure with the release | drift of E_kin - E_selfgrav + E_int over the drag-off window, minus E_burn: 5.41e-3 at N = 1988 and 5.10e-3 at N = 7990, against no-burning baselines of 1.16e-2 and 2.17e-2 for the same configurations. E_burn is 65% of the initial total energy, so the release term is booked to 0.8% of itself |
| T7b-d | front speed prescribed, not resolution-set | dt(25%->90% of the NS) at 9000 km/s: 135.1 (N = 1988) vs 131.6 (N = 7990), ratio 0.974. 1/v law at N = 7990: v.dt = 1184.3 (9000 km/s) and 1183.9 (18000), i.e. 0.04%. `--burn-speed contact` by contrast burns the star in 1.0-1.1 code units at both resolutions, a superluminal front. **The 1/v leg does NOT hold for the countdown (see 24.6): it is a property of the superseded progress integral; the countdown's live scaling is v^-0.44. The resolution leg stands for the RULE on frozen geometry only — in a live merger the delivered speed carries a resolution-dependent additive offset, 24.6b.** |

Tolerance adopted for T7b-c: **the release term must not raise the closure drift above the
same configuration's own no-burning baseline.** It does not — it comes in below it at both
resolutions. The project's standing 1.9e-4 figure is NOT the right comparison and quoting it
here would be misleading: it was measured on a BH merge at N ~ 17,000 (Sec. 17 V2), whereas this is
a two-star merger at N = 1988-7990 whose no-burning baseline is already 1-2e-2, dominated by the
unsoftened-E_selfgrav diagnostic mismatch that Sec. 17 records as deliberately unfixed. The
per-row maximum is not quoted because single rows spike to 0.12 when two particles pass close
and the unsoftened 1/r diagnostic diverges — that is the Sec. 17 defect, not integration error.

### 24.10 Defect found and NOT fixed: E_selfgrav has opposite signs in merge and binary

Found while building T7b-c. `mode_merge` writes `Eself -= 0.5 m_i phi_i` (negative, the
gravitational potential energy) and `mode_binary` writes `Eg += 0.5 m_i phi_i` (positive), from
the same `S.phis`. So `E_kin + E_selfgrav`, the closure sum that is correct for a merge
run, is meaningless on a binary run — it adds two positive
quantities instead of cancelling. Every closure number in Sec. 24.9 uses
`E_kin - E_selfgrav + E_int` for binary runs, which is the correct combination given what the
column contains.

Deliberately left alone: it is a pre-existing binary-mode defect, unrelated to conversion,
and fixing it changes the `E_selfgrav` column on every binary run, which would break the T7b-a
byte comparison this item is defined against.

## 25. The baryon ledger

Sec. 24 reports converted MASS. Under Witten conversion that is the wrong ledger: the process
is a strong/weak transition (d <-> s), so BARYON NUMBER is exactly conserved while the ENERGY
PER BARYON falls (~940 MeV nuclear -> 796.74 MeV for the TOV-matched ABPR star). What
Sec. 24.8 reports is `sum m_i`, which `burn_step` never modifies — a sum over a constant array,
conserved BY CONSTRUCTION and therefore incapable of saying anything about the process being
modelled. This section defines the ledger that can, and states precisely what it does and does
not establish.

**Everything here is a DIAGNOSTIC.** No force, no time step, no deposit and no snapshot field
depends on it. That is a validated property, not an intention: see 25.5, T25-a.

### 25.1 What `m_i` means, per EOS kind — the root of the issue

SPH does not store `rho`: `rho_i = sum_j m_j W_ij`, rebuilt from (m, x, h) every force pass. So
`m_i` is by definition the weight whose kernel sum reconstructs whatever field that EOS's `rho`
argument denotes (Sec. 24.1's table, `EOS::is_energy_density()`):

| kind | `rho` denotes | `m_i` is | N_B,i from m_i |
|------|---------------|----------|----------------|
| 0, 3 | ENERGY density eps/c^2 | eps V/c^2 AT THE CONSTRUCTION STATE | m_i c^2 / (E/A)(rho_i) — density-dependent |
| 1, 2 | REST-MASS density | rest (baryonic) mass = m_N N_B,i | m_i / m_N — EXACT, forever |

Two consequences.

**For kinds 1 and 2, `sum m_i` is ALREADY an exact baryon ledger** up to the constant m_N. The
convention is literally rho = m_B n_B, which is why `burn_step` writes n_B = rho/m_N "by the
definition of the convention". There is no drift on the nuclear side at any density. All of the
difficulty is on the quark side. The corollary matters for how output is read: on a pure pp/poly
run `M_B_mn == M_sph` to the last bit, and that is ONE NUMBER WEARING TWO LABELS, not two
independent ledgers that agree. Both the C++ and `analysis/baryons.py` say so explicitly when it
happens; do not quote it as a conservation result.

**For kinds 0 and 3, `m_i` is neither a rest mass nor a reliable energy.** It is fixed for all
time while eps V is not: compression does PdV work. Measured on the shipped preset-B bag
parameters (rho0 = 4.116e14 g/cc): E/A = 829.196 MeV at rho0, 905.115 at 1e15, 961.020 at
1.4e15, so a fixed m_i corresponds to 13.7% FEWER baryons at 1.4e15 than at the surface — the
same 14% quoted in Sec. 24.8, seen from the energy side. The honest description is: **for the
quark kinds, `m_i` is a conserved Lagrangian parcel weight with no invariant physical name.**

A third reading is what the dynamics actually runs, and it decides 25.3. The thermal track
(Sec. 17) defines u_cold by du = -P d(1/rho) and books E_int = sum m u into the closure, which
is self-consistent only under the REST-MASS reading (rho conserved, rho(1+u) the energy
density). The ENERGY reading appears only in gravity coupling (Sec. 21) and in the EOS argument.
The 1.9e-4 closure result is the evidence: the dynamics runs the rest-mass reading, and E_int is
booked exactly once.

**Therefore `sum m_i` on a MIXED run is not a physical quantity at all.** It adds nuclear
particles priced in rest mass (m_N per baryon) to quark particles priced in energy (~0.85 m_N
per baryon at P = 0, rising with density). The exchange rate is E/A — the very quantity
conversion changes. Two stars of equal SPH mass do NOT hold equal baryon numbers: at 1.4 Msun
each, the ABPR qm star holds 17.65% more baryons than the SLy pp star (measured
M_B_mn = 1.6470486 vs 1.4), and the gap is binding energy, not error.

`M_sph` is NOT a gravitational mass and must never be labelled one — see 25.6 and 25.7.

### 25.2 The invariant

    N_B,i = n_B(rho_i) * V_i ,   V_i = m_i / rho_i ,   evaluated ONCE, never recomputed.

`V_i = m_i/rho_i` is the standard SPH volume element under EITHER interpretation of `rho`, since
m and rho share a currency. It is NOT an exact volume partition, and the argument that
"the partition of unity makes `sum_j (m_j/rho_j) W_ij = 1` identically" is FALSE:
the SPH identity is `rho_i = sum_j m_j W_ij` (verified to 1e-15 on this code's own
snapshots), while `sum_j (m_j/rho_j) W_ij` has median 1.0027 and range 0.846–1.136 over a
4046-particle t = 0 state. So `sum_i N_B,i` is a discrete ESTIMATE of the volume integral of
n_B, and the aggregate size of that error is the SPH-vs-ODE figure the star build prints
(-0.02% for the ABPR star, +0.00% for preset B).

Per kind: kinds 1/2 give N_B,i = m_i/m_N exactly at every density for all time — the invariant
is not an approximation there and cannot drift. Kinds 0/3 give N_B,i = m_i c^2/(E/A)(rho_i),
which genuinely depends on when it is evaluated: hence freezing it.

**m_n plays two roles and they must be the same number** or the two ledgers stop being
comparable: it is the rest-mass kinds' unpinned m_B (Read et al. define rho = m_B n_B without
fixing m_B), and it is the unit the COUNT is expressed in. `--burn-mN` sets both; `mN_MeV` is
recorded so the ~0.1% convention ambiguity is auditable.

**Storage.** The array holds a baryon MASS in code units, mB_i = N_B,i m_n, so it is O(1e-4)
beside m_i and sums stably. Counts follow from one derived constant, obtained from constants
already in the file and verified two independent ways:

    MEV_PER_CODE_MASS = AL_RHO_TO_MEV * 1e39 * L0_CGS^3 = 1.1154161351872925e60 MeV / Msun

**Where it is set: star mode, after relaxation, at the point the star file is written**
(`star --baryons`). The star is cold there, so n_B(rho) carries no u_th ambiguity; it is the
state the star file describes; and it is the last density pass before the write.

**Transport: snapshot v5 — a DEVIATION from the design, recorded with its cost.** The design
(and the derivation this section is built on) called for a companion `<star>.nb` sidecar and
explicitly NO snapshot version bump, precisely so that burning-run snapshots would stay
byte-identical. What shipped is the opposite: a v5 snapshot carrying `m_n` in the header
extension and `mB[N]` at the very end. **Cost, stated plainly: a burning binary run's snapshots
are no longer byte-identical to a pre-change reference — they are v5 and 8N+8 bytes larger.**
Three things bound that cost, all measured (25.5, T25-a):
- v5 is emitted ONLY when the ledger is live, so every merge run without `--baryons`, every star
  build without `--baryons`, and every non-burning binary path still writes v2/v3/v4 and is
  byte-identical;
- `--no-baryons` restores full byte identity on the burning leg;
- every field the two versions share is BIT-identical (102 snapshots x 13 fields, 0 mismatches),
  so the difference is provably additive and the dynamics is provably unaffected.

Benefit bought in exchange: one file format instead of two, no `.nb`/`.bin` pairing to keep in
step, and the invariant travels with any snapshot rather than only with t = 0. `compact()`
carries `mB` as array 26 with the post-condition CHECK extended to cover it.

**Fallback (stars built before this change): recompute at load from the first density pass — the
same pass that sets u = u_cold(rho) — then FREEZE, and warn.** Graded, because the two cases
differ:
- header t == 0 (a relaxed star): acceptable. The only discrepancy against construction is h
  re-adaptation between star mode's last density pass and the run's first. Quantified:
  d ln(E/A)/d ln rho ~ 0.12 over 4e14–1.4e15, so 1% in rho moves N_B by 0.12%; EXACTLY zero for
  kinds 1/2. `NB_source: "derived_at_load"`, printed as a NOTE.
- header t > 0 (an evolved snapshot used as input): loud `*** WARNING ***`,
  `NB_source: "derived_at_load_from_evolved_state"`, every baryon figure labelled derived and
  drift-prone — this is the case that eats the 14%.

Never recompute per step. That is the drift this item exists to delete.

**Two edge cases, or the ledger silently loses matter.** (i) `nB_fm3` returns 0 at and below the
surface, and relaxed SPH quark stars can have such particles; the zero-pressure limit
N_B,i = m_i c^2/(E/A)_{P=0} is used there, which is the correct value for matter at P = 0, and
the affected particles are counted (`NB_sub_surface_particles/_massfrac`). Without it their
baryons would vanish one-directionally, and no conservation test could see it, because a
constant array of wrong values is still constant. (ii) Kind 1 has no pinned m_B either; the same
m_n is used with Sec. 24.3's 0.1% caveat.

**Both readers must agree on what a valid v5 file is.** `read_snapshot` in `src/main.cpp` and
`analysis/reader.py` BOTH reject a file whose `mB` array contains a negative or non-finite
entry, and both reject `m_n <= 0` and truncation. This is not defensive padding: a poisoned
constant array would propagate into every downstream sum and could never be caught by a
conservation test. Verified on a deliberately corrupted file (25.5, T25-i).

### 25.3 `m_i` DOES NOT CHANGE AT CONVERSION — decision and reasons

With an invariant available it becomes thinkable to rescale m at the flip,
m_new = N_B,i (E/A)_quark/c^2, so that m genuinely equals the particle's energy in its new
phase. **Rejected.** Five reasons.

1. **Momentum.** The objection is NOT that rescaling m "destroys the
   pair-antisymmetry of the momentum equation" (Sec. 24.1). The pair force
   -m_i m_j (P_i/rho_i^2 + P_j/rho_j^2 + Pi_ij) grad_i W is antisymmetric for ANY masses, so
   `sum m_i a_i = 0` holds instantaneously regardless. What breaks is conservation of
   `P = sum m_i v_i` ACROSS the flip: dropping m_i by ~12% at fixed v_i deletes 12% of that
   particle's momentum. Binary mode CHECKs |P| < 1e-10 x scale at t = 0 and diag carries P_x, P_y
   at 1e-15. A front sweeping a star would become a momentum sink of order 0.12 M_NS v — a
   fabricated kick and torque on precisely the remnant whose kick, spin and ejecta this physics
   exists to inform.
2. **The density field.** `rho_i = sum_j m_j W_ij` sums over neighbours regardless of tag, so a
   step change in m_j jumps rho for the converting particle and for every neighbour in its
   kernel, in one step, with no fluid motion: an impulsive P and an artificial rarefaction
   launched from the front. The front speed is the item's only quantitative result (T7b-d:
   resolution-independent to 2.6%, 1/v to 0.04%); contaminating it with a bookkeeping wave
   destroys it.
3. **Continuity.** d rho_i/dt = -rho_i div v is an identity of `sum m W` only for constant m.
   With time-varying m the density and the velocity field stop describing the same fluid. (The
   `Mfl + MBH = Mtot0` CHECK also fails; that one is merely redefinable.)
4. **Double counting, resolved explicitly.** `sum m_i c^2` is not in the code's energy ledger
   (closure is E_kin + E_int + E_selfgrav). So dropping m by E_burn/c^2 while adding E_burn to
   E_int would make the reported total RISE by E_burn with no compensating fall — the code would
   appear to create energy, which is why Sec. 24.9 already quotes closure against E_tot - E_burn.
   Curing that needs `sum m_i c^2` inside the ledger, which double-counts compression energy for
   kinds 0/3 while being correct for 1/2. A complete energy ledger therefore requires the
   conventions to be reconciled first: that needs a relativistic formulation, not this item. Separately, and the
   other way: E_int = sum m u_cold is NOT a double count today, because the dynamics runs the
   rest-mass reading (25.1) — the closure test is the evidence.
5. **No physics is bought.** The release is already deposited in u and total energy is already
   conserved. The physical change — energy moving from the rest/chemical reservoir into thermal
   energy — is completely expressed by the pair (N_B constant, E_int rising).

The one real argument FOR rescaling, recorded so it is not lost: it would make m's currency
agree with the tag and cure Sec. 24.1's 1–7% energy-density error. It is outweighed — a standing
1–7% error in one EOS term is cheaper than a fabricated 12% momentum sink plus a front artefact
— and a relativistic formulation cures it properly, since there rho_rest*W and tau are
separate primary variables and nothing is conflated in the first place.

**CONSEQUENCE: the baryon count is a DIAGNOSTIC LAYERED ON TOP.**

CAN claim: `sum N_B,i` is exactly constant; the exact baryon split between species, hence a
converted-BARYON fraction that is not currency-mixed; the baryon-weighted release; and the
magnitude — full conversion of a 1.4 Msun NS at ~155 MeV/baryon is 0.230 Msun c^2 = 4.1e53 erg,
16.43% of the NS's rest energy, so the term dominates the post-contact thermodynamics rather
than perturbing it.

CANNOT, and this must appear in these words: **the ledger does NOT show that the code conserves
baryon number.** `sum N_B,i` is constant BECAUSE IT IS A CONSTANT ARRAY, not because the
hydrodynamics respects it. The fluid the dynamics evolves has EOS baryon density n_B(rho_i),
whose volume integral disagrees with the invariant; immediately after a flip the two disagree by
1–18% per particle, because m and rho did not change but the EOS did. The invariant is a LABEL;
n_B(rho) is what the pressure feels. That gap is REPORTED, not hidden, as `nb_gap` (25.4).
Publishing baryon numbers without it would repeat the original error one level up. Only a
relativistic formulation removes it.

**NOT DONE, and deliberately: the invariant is used in the REPORT but not inside `burn_step`.**
The design's sub-recommendation was to switch the deposit to Delta u_i = N_B,i Delta(E/A)_i/m_i,
the `--burn-match nb` target to n_B,i = N_B,i rho_i/m_i, and the reported mean release to
baryon-weighted. Only the last shipped (`dEA_mean_baryon_MeV`, printed beside the pre-existing
mass-weighted `burn_dEA_mean_MeV`). Reason: for nuclear -> quark the three are ALGEBRAICALLY
identical (m_i/m_N = N_B,i exactly — measured 154.4853 both ways) but not BITWISE identical, so
switching would break T25-a's byte legs; and for quark-on-quark (Sec. 24.7) it would silently move
the validated 12.24 MeV/baryon result without re-baselining. It is not done.

### 25.4 What is reported, and what each number is called

Naming rule: every name states its definition or is unmistakable. Nothing is called "mass"
without saying which; nothing is called "gravitational" without the qualifier of 25.6.

- `N_B` [count] — the conserved quantity. 1.662026459e57 per 1.4 Msun of nucleons.
- `M_B_mn` [Msun] — N_B m_n. The definition is IN the name: a relabelling of the count, not an
  independently conserved mass. Never `M_baryon` unqualified — a reader will subtract it from
  M_sph and read binding energy as physics (the 1.4-SPH-mass ABPR star has
  M_B_mn = 1.6470486 Msun).
- `M_sph` [Msun] — sum m_i. Rest mass for kinds 1/2, energy-equivalent for 0/3, hence NOT
  additive across species and NOT a gravitational mass. The diag column keeps its name
  `M_fluid`; the documentation is what changed.
- `N_B_conv`, `f_B_conv` — converted baryons and fraction. `M_conv`/`f_conv` remain, re-documented
  as currency-mixed across species.
- `dEA_mean_baryon_MeV` — BARYON-weighted mean release, a NEW name beside the mass-weighted
  `burn_dEA_mean_MeV`, which is not silently redefined.
- `N_B_acc` (merge diag) / `N_B_accreted` (merge run_info) — baryons the black hole absorbed.
  **`N_B` alone is not the conserved quantity when a hole is present; `N_B + N_B_acc` is.** The
  analysis layer reads this column: not reading it reported a correct B30 run as a 51% breach of
  the very law this section states.

**The two ledgers and the thing that actually moves.** If both ledgers are constant array sums,
the ratio of their sums is also constant and reports nothing — two flat lines that look like a
bug. What moves is the SPLIT:
- `E_chem` [Msun c^2] = sum_i N_B,i (E/A)^0_{spec(i)}, with (E/A)^0 a per-species constant (m_n
  for 1/2, `EoverA_zeroP_MeV()` for 0/3). Changes ONLY at a conversion. **The ledger that falls.**
- `E_int` — existing. **The ledger that catches it**, by E_burn.
- **They are NOT equal, and no output may say "total unchanged".** E_chem prices the conversion
  at ZERO PRESSURE while the deposit prices it AT THE FRONT under the run's matching condition,
  and the deposit additionally rebases the particle onto the product's cold curve. Measured on
  the worked example: E_chem falls 0.1676076778, E_burn = 0.1728872181, a residual of
  -0.00527954 (-3.05%). All three energies and both residuals are printed (25.5, T25-h).
- `EA_bar_MeV` = sum_i N_B,i (E/A)_i(rho_i) / N_B — mean COLD energy per baryon; the thermal
  addition `EA_th_MeV` is reported separately so the fall of one and the rise of the other cannot
  cancel inside one number. **The fall of EA_bar is not all release**: re-evaluating at the
  current rho with each particle's t = 0 species isolates the PdV part of an expanding remnant.
  Measured: of a 64.400 MeV/baryon fall, 54.377 is conversion and 10.023 (15.6%) is state change.
  Both are printed; `EA_bar_cold_frozen_species_MeV` carries the counterfactual.

**The honesty column.** `nb_gap` = sum n_B(rho_i)V_i / sum N_B,i - 1 (mean and worst particle).
Exactly 0 for kinds 1/2. **On a burning run it is dominated by a STEP injected at conversion —
the density-convention reinterpretation of Sec. 24.1 — and NOT by compression**: measured on the
N = 1988 NS-QS example, converted material contributes ~98.6% of the gap and compression of
never-converted quark matter ~1.4%; a quark-on-quark control with 15.7% converted ends at
nb_gap = +0.001. The O(10–15%) figure quoted elsewhere is an EOS-LEVEL statement over
rho0 -> 1.4e15 g/cc, validated as such, not a run result.
**nb_gap is not uniform across the fluid, so a SUBSET must be quoted with its OWN gap.** The
ejecta of a burning NS-QS merger is compositionally biased toward converted material: measured
+17.93% for the ejecta against +2.09% for the whole fluid at the same time. `analysis/ejecta.py`
computes and prints the per-partition gap.

Also emitted: `NB_source` (provenance), `NB_sub_surface_particles/_massfrac`, and — star sidecar
— `NB_sph_vs_ode_pct`. That last one is **identically zero by construction for the rest-mass
kinds** (n_B = rho/m_n makes N_B = M/m_n on both sides, and star mode enforces M_sph = M_ode) and
is labelled as such rather than presented as a measurement; for those kinds the real resolution
error bar is the RADIUS deficit of Sec. 20.

**Placement, so nothing pre-existing moves.** binary `diag.csv` appends
`N_B,N_B_conv,f_B_conv,EA_bar_MeV,E_chem,nb_gap,EA_th_MeV` LAST; merge appends
`N_B,N_B_acc,EA_bar_MeV,E_chem,nb_gap,EA_th_MeV`. Both are gated on the ledger being live, so
non-ledger runs are untouched and T7b-a's byte legs survive automatically. `run_info.json` and
`<star>.json` gain additive keys only, on the same gate. Merge mode is opt-in `--baryons`; star
mode is opt-in `--baryons`; binary mode is ON by default whenever burning is live (reporting only
`sum m_i` on a conversion run reports a currency-mixed number) and `--no-baryons` opts out.

Names rejected, so they do not creep back: `M_baryon` (invites subtraction from M_sph),
`M_grav` for `sum m_i`, "baryon mass conservation" (the code conserves an array, not baryons),
`converted mass fraction` without a species qualifier, and reusing `burn_dEA_mean_MeV` for a
baryon-weighted quantity.

### 25.5 Validation

Reference binary for every byte leg is built from the last source revision before conversion
(Sec. 24) and the ledger, which were added together, with the mandated flags
(`-O3 -march=native -fopenmp -static -std=c++17`, NO `-ffast-math`). Comparison is by
**per-file md5 of the file CONTENTS**, computed file by file; a directory listing is not a
comparison and must never be used as one.

| id | test | result |
|----|------|--------|
| T25-a | the ledger is inert | `merge --run B30 --cold --tmax 60` 64/65 files identical (only `run_info.json`: `wall_seconds` + 2 additive keys); QS-QS binary 33/34; NS-QS `--no-burning` 33/34; star builds `pp SLy 1.4 --tov-match`, `qm ABPR 1.4 --tov-match`, `--preset B` all 4/4 (.bin, .json, .profile.csv, .binned.csv). BURNING leg: ledger ON vs OFF, all 29 pre-existing diag columns byte-equal over 521 rows, 7 columns appended; 102 snapshots compared field by field (x,y,z,vx,vy,vz,m,rho,h,u,spec,star,id) with **0 mismatches**; file size 100 + 94N exactly, delta 8N+8 exactly. Energy closure identical to the last digit between ledger-on and ledger-off (7.125223283399984e-3 both). **LIMIT: the burning leg CANNOT be byte-compared to a pre-change binary, because conversion and the ledger were added together and the pre-conversion binary refuses a mixed pair outright.** |
| T25-b | exact conservation | binary: N_B bitwise constant, drift 0.00e+00 over 521 rows. With BH accretion (`merge --run B30 --baryons`): N_B(alive) 1.313069555e57 + N_B(acc) 1.361841017e57 = 2.674910571e57 vs N_B(0) 2.674910571e57, rel **5.913e-16** (in-code CHECK at 1e-12 held every step). Python closure error **exactly 0.0**; its independent accreted count agrees with the diag `N_B_acc` column to 1.2e-15 |
| T25-c | rest-mass identity | `mB == m` for every kind-2 particle, max rel err **0.0** (not 1e-15); `nb_gap == 0.0` exactly. The inheritance path (`--burn-mN` differing from the star's) is CHECKed per particle at run start, which is the leg the star-mode test never exercised |
| T25-d | the drift the invariant removes | preset-B bag E/A 829.196 / 905.115 / 961.020 MeV at rho0 / 1e15 / 1.4e15 g/cc; n_B 0.2785 / 0.6198 / 0.8172 fm^-3; a fixed m_i is **-13.7%** in baryons at 1.4e15 while sum N_B,i does not move |
| T25-e | release identity | 1.4 Msun fully converted at 154.36 MeV/baryon predicts **0.230004** code against Sec. 24.3's recorded 0.23000. Corollary E_release/M_NS = 154.36/939.565 = **16.43%** |
| T25-f | the two fractions must differ | ABPR qm star: f_M 0.500 vs f_B **0.459**; kind-0 preset B: 0.500 vs **0.469**. On the partially-converted worked example, f_B 0.361868 vs f_M 0.393797 |
| T25-g | closure not degraded | ledger-on and ledger-off give BIT-IDENTICAL E_kin, E_selfgrav, E_int and E_burn, so closure cannot have moved. Quoted anyway on the worked example: drift of `E_kin - E_selfgrav + E_int - E_burn` = **7.125e-3** (2.34% of abs(E_0) = 0.30515), of which **2.727e-3** is the GW drag work — a real sink excluded from that sum (25.6) — leaving 4.40e-3, i.e. 1.44%. Use `E_kin - E_selfgrav + E_int` on binary runs; Sec. 24.10's sign defect makes `E_kin + E_selfgrav` meaningless there |
| T25-h | the split moves correctly, and does NOT cancel | E_chem 2.796685485 -> 2.629077807 (fall 0.1676076778) = 142.82 MeV per converted baryon exactly, the zero-pressure Delta(E/A); E_burn 0.1728872181; residual -0.00527954 (-3.05%); E_release (sum N_B dEA at the front) 0.1812967106, minus E_burn = -0.00840949, the cold-curve rebasing term of Sec. 24.3. All three printed with both residuals |
| T25-i | provenance and edges | v5 stars give `NB_source = star_file`; pre-change stars give `derived_at_load` with the quantified NOTE; an evolved input gives `derived_at_load_from_evolved_state` with the loud WARNING. A v5 file used in merge WITHOUT `--baryons` now prints a NOTE that its invariant is being discarded. Corrupted v5 (`mB` set to NaN and to -1.0): **both** readers reject it — C++ `CHECK FAILED ... cannot read star file`, Python `ValueError: v5 baryon invariant is invalid in 2 of 4046 entries` — and `baryons.load`'s fallback message now distinguishes "no mB array" from "array present but rejected". A missing star1 sidecar is a hard error instead of a silent alias to star0 |
| T25-j | ledger ratio vs mean E/A | For the ENERGY-density kinds `M_B_mn/M_sph` must equal m_n / (mass-weighted harmonic mean cold E/A). ABPR qm 1.4: 1.6470486/1.4 = **1.1764633169285714** against 939.56542/798.6355435 = **1.1764633169247367**, rel **3.3e-12**. For the REST-MASS kinds the ratio is **1.0 exactly** by the convention rho = m_B n_B, and the E/A that appears there is the ZERO-PRESSURE one (m_n); the star's mean COLD E/A is 968.3778 MeV = m_n(1 + u_cold), 3.07% higher, and that excess is compression energy which the invariant deliberately does not count (25.1). Quoting the cold E/A against the ratio for a pp star is a category error, not a failure |
| T25-k | the two movie tools agree with ejecta.py | `ejecta.budget` and the budget functions of the two movie scripts in use at the time (both since replaced by `analysis/make_movie_views2.py`) return M_ejecta equal by `==` (not approx) at three snapshots each of a burning binary and a BH merge, and the two movie tools' `baryons.report` dicts are identical on all 27 scalar fields |
| T25-l | Python vs C++ cross-check | `baryons.py --run` against the C++'s own diag columns: N_B 1.6e-15 (merge) / 2.0e-14 (binary), EA_bar 5.5e-11 / 6.6e-8, E_chem 2.2e-13 / 8.9e-8, nb_gap 8.6e-7 / 6.9e-7. `EA_th_MeV` carries its OWN 2e-2 tolerance and reached 6.6e-3: it is u - u_cold, a small difference of two close numbers, and `temperature.u_cold_code` integrates the cold curve by quadrature where the C++ reads the AL_NU table. That is a pre-existing difference in a different module, named rather than hidden by raising the global tolerance |

### 25.6 Gravitational mass: TWO sinks, and only one of them is unmodelled

**The claim "this code has no neutrino losses, SO no energy leaves the system, SO M_grav does not
change here" is a NON-SEQUITUR.** Neutrinos are not the only sink. The GW
radiation-reaction drag (`binary_rad_drag`, diag column `rad_on`, `rad_enabled: 1` by default in
BOTH binary and merge mode) removes orbital energy every step by design, with
dE/dt = -(32/5) mu^2 Omega^6 r^4 < 0, until it switches off at contact. Energy therefore does
leave, by a mechanism the code models explicitly, and the gravitational mass does fall.

What is reported, always adjacent so none can be quoted alone:

- `gw_drag_energy_removed_Msun` — the time-integrated drag work, written UNCONDITIONALLY (not
  only with `--baryons`), because "no energy leaves this system" is false on any run with
  `rad_enabled: 1`, ledger or no ledger. Measured: **0.143550022085 Msun c^2 = 2.57e53 erg** on
  the B30 merge; **0.00272733 Msun c^2 = 4.87e51 erg** on the N = 1988 NS-QS worked example at
  `--ri-frac 1.05`. From the documented default `--ri-frac 2.0` the orbital energy between 2x
  and 1x contact is ~0.034 Msun c^2, i.e. ~16% of E_burn — not a rounding term.
- `M_grav_change_in_this_code` = **-gw_drag_energy_removed_Msun**. It is NOT hard-wired to zero.
- `M_grav_change_from_neutrinos_in_this_code: 0` and `neutrino_losses_modelled: 0` — the channel
  that really is absent, named separately so the two are never conflated.
- `M_grav_deficit_if_all_release_radiated_Msun` = `E_burn` — the COUNTERFACTUAL: what M_grav
  would lose IN ADDITION if the entire retained release escaped as neutrinos. A STRICT UPPER
  BOUND twice over (the escape fraction is below 1, and Sec. 24.8 records the retained release as
  itself an upper bound). Measured 0.172887 Msun = 3.09e53 erg on the worked example.

In merge mode accretion is a third route by which mass-energy leaves the fluid; it is reported
beside the others and beside `N_B_acc`.

**The conversion release is not a sink at all.** It moves energy from the chemical ledger into u,
inside the system. That is the whole content of 25.4's triple: flat baryons, falling chemical
energy, rising thermal energy, constant total.

### 25.7 The ABSOLUTE scale of every baryon number, and why it is reported and not applied

`--tov-match` matches the star to the TOV **GRAVITATIONAL** mass (Sec. 18, Sec. 20b): the refit
Newtonian model reproduces (M_target, R_TOV), and star mode enforces `sum m_i = M_target`. So the
Newtonian fluid this code evolves carries M_grav worth of rest mass, while the relativistic star
it imitates contains

    M_B = int n_B(rho) m_n 4 pi r^2 dr / sqrt(1 - 2m/r)   (proper volume element)

worth of baryons, which is LARGER by the gravitational binding energy. Every ABSOLUTE baryon
number the ledger quotes is therefore LOW by that factor. Measured, on the two stars below, by an
extra TOV integration on the PHYSICAL EOS at the matched central density (cross-checked against
the independent `--tov-pot` path, which reproduces M_B = 1.5462353 for SLy 1.4 exactly):

| star | M_grav | M_B_mn (SPH) | M_B (TOV object) | NB_tov_scale |
|------|--------|--------------|------------------|--------------|
| pp SLy 1.4 `--tov-match` | 1.4 | 1.4 | 1.54623525 | **1.104454** (+10.45%) |
| qm ABPR 1.4 `--tov-match` | 1.4 | 1.6470486 | 1.86643967 | **1.133203** (+13.32%) |

Note the two effects are DISTINCT and must not be multiplied twice. For the quark star,
M_B_mn/M_sph = 1.17646 is the ENERGY -> BARYON currency (E/A = 798.64 < m_n), already inside
M_B_mn; `NB_tov_scale` = M_B/M_B_mn = 1.1332 is the GRAVITATIONAL binding on top of it. Their
product, 1.3332 = M_B/M_grav, is the total gap between a 1.4 Msun strange star's gravitational
mass and its baryon mass — 25.0% of the latter is binding energy of both kinds.

**Reported, applied to nothing.** `star --baryons` writes `M_grav_tov`, `M_B_tov`,
`NB_tov_scale`, `tov_gravitational_binding_pct` and `NB_total_tov_object` to the star sidecar;
`analysis/baryons.py` reads them per ORIGIN star and reports `N_B_tov_object` / `M_B_tov_object`
beside the fluid's own count; `verify_run.py` carries them in its JSON.
Measured on the 1.4+1.4 worked example: the fluid holds N_B = 3.6173396e57 (M_B_mn = 3.0470486
against M_sph = 2.8), the modelled pair holds N_B = 4.051397e57 (M_B = 3.41267), +12.00%.

Three reasons it is NOT folded into the invariant, and they are the reasons, not a preference:
1. **It would break the release identity by the same 10–13%.** The deposit `burn_step` makes is
   set by the FLUID's own m_i/m_n; scaling only the invariant would make
   E_release = sum N_B Delta(E/A) exceed E_burn by the binding fraction, swamping the 3.05%
   matching-condition residual that T25-h exists to expose. Scaling the deposit as well would
   change the dynamics and re-baseline all of Sec. 24.
2. **The extra baryons would have no inertia.** In NEWTONIAN gravity there is no mass-energy
   equivalence, so binding energy does not gravitate: M_grav < M_baryon CANNOT arise from this
   code's dynamics. It is an intrinsically relativistic statement — the ADM mass of a relativistic code —
   and manufacturing it in the bookkeeping while the fluid knows nothing about it would be a
   second version of the error this section exists to correct.
3. **It is a constant, global re-normalisation of the absolute scale.** No ratio depends on it:
   f_B, f_M, nb_gap, `sum N_B` conservation and every per-species split are unchanged, because
   the factor cancels. Only absolute counts move, and those are the ones that need the caveat.

**Consequently: `sum m_i` is the NEWTONIAN mass sum. It is not an ADM mass and it is not a
gravitational mass in the relativistic sense.** No output may label it one. On a pure
rest-mass-kind run it equals M_B_mn identically (25.1), and both the C++ and the analysis layer
say so rather than presenting the equality as agreement between independent quantities.

For kinds 0 and 1 (`--preset A|B|C`, `--eos poly`) the correction is not computed — those paths
use bespoke Newtonian solvers with no 1-2m/r factor — and the code prints a NOTE saying the
absolute count should be treated as a lower bound.

### 25.8 What this does and does not settle

Settled: baryon number is exactly conserved as a ledger, including across black-hole accretion;
total energy is conserved apart from the ONE modelled sink of 25.6; the chemical/thermal SPLIT is
what changes, and it changes by an amount comparable to a supernova's neutrino output.

Not settled in this Newtonian engine; these belong to a relativistic formulation (XCFC),
where D = rho_rest W is a primary evolved variable:
the code's own hydrodynamic state does not conserve baryons (`nb_gap`); the two species price
mass in different currencies (Sec. 21, Sec. 24.1); the absolute baryon scale of a TOV-matched
star is a reported correction rather than a property of the fluid (25.7); and no gravitational
mass in the relativistic sense can be computed here at all.

Two related notes: an EOS table supplying n_B as a column is strictly better than a derived
n_B; and ejecta budgets should be quoted in baryon number, since that is what survives to make
r-process material — `ejecta.py` does, with the partition's own `nb_gap`.
