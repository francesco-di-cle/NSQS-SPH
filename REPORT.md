# REPORT — SPH reproduction of Kluźniak & Lee (2002), "The swallowing of a quark star by a black hole"

> **NEWTONIAN ENGINE document** (`sph_newtonian.exe`). For the relativistic XCFC engine see `docs/EXAMPLES_XCFC.md` and `docs/CONFIG_MANUAL.md`.

Target paper: Kluźniak & Lee 2002, MNRAS 335, L29. Specification: `SPEC.md`.
Validation suite: tests T1–T8 (all pass; Section 5). Stellar-structure reference:
`build/star_params.json`, written by `python tools/structure.py`.
Run data: `runs/<RUN>/run_info.json` + per-run machine verdicts from `analysis/verify_run.py`.

Section 7 gives the commands that produce the runs, their figures and their verdicts. The runs
used the paper's quark EOS (P = 0 below rho0, SPEC Sec. 2) and no thermal track; in the current
source these are the `--qm-no-cohesive` and `--cold` paths, not the defaults.

---

## 1. Executive summary

We built a self-contained C++ (OpenMP) SPH code (`sph_newtonian.exe`, single binary with `star`, `merge`,
`testorbit` modes) plus a Python analysis suite, and ran all six Table-1 configurations of the
paper (A50, A30, B50, B30, C50, C30) at the paper's resolution (N within 0.2% of 17,256
equal-mass particles), plus three robustness variants of B30 (KL potential; absorbing boundary
at 1.05 r_g and 2.0 r_g) and one Γ=3 polytrope "neutron star" contrast run (NS30).

Every one of the paper's qualitative claims is reproduced:

- All six quark runs end with **accretion completeness of 1.0** (exact to round-off:
  exact in A50/A30/B50/C30, 4e-16 in B30, 4e-12 in C50 — the last flagged in Sec. 6d) —
  zero surviving particles, zero disc mass, zero unbound mass. The star is swallowed whole.
- Completion times are 0.51–1.11 ms, within ~0.5 orbital period for the featured run
  (B30: 180.5 code / P ≈ 371 code = 0.49 orbit) and < 1.3 orbital periods for all runs.
- The GW signal shuts off abruptly at last accretion. In the one run with post-accretion
  diagnostic coverage (B30_kl, 0.113 ms of coverage), |A_+| drops by a factor ~1.4e27.
- The outcome is insensitive to pseudo-potential (PW vs KL), boundary radius over
  (1.05, 2.0) r_g, mass ratio (q = 0.3, 0.5), and separation (r_i/R = 3.5, 5.0).
- The Γ=3 polytrope contrast run instead gives **partial** disruption: completeness 0.884
  and a surviving 0.162 Msun disc/tail, of which 0.0495 Msun is formally unbound ejecta
  (bound remainder 0.1126 Msun) — the LK99b-style outcome the paper contrasts itself
  against.

**One-line verdict:** every physical result of the paper is reproduced exactly (total
swallowing, no disc, no ejecta, abrupt GW shutoff, robustness); the only discrepancy is a
uniform timing offset — our complete-accretion times are a near-constant 1.253–1.260x the
paper's tabulated t_f, a systematic (not stochastic) offset discussed in Section 6.

---

## 2. Claim-by-claim comparison vs the paper

| # | Paper's claim (section of the paper) | Our measurement | Verdict |
|---|---|---|---|
| (i) | "the star is accreted within one orbital period from the start of the simulation (in less than one millisecond)" (Sec. 5); "The black hole swallows the quark star in one gulp" (Sec. 1) | Last accretion at 0.510 / 0.667 / 0.680 / 0.889 / 0.850 / 1.111 ms for A50/A30/B50/B30/C50/C30. Five of six < 1 ms; C30 at 1.11 ms (its paper t_f, 0.886 ms, is already the largest). B30 completes at 180.5 code units = 0.49 of its orbital period (P ~ 371 code ~ 1.83 ms); all runs complete in < 1.3 orbital periods at r_i. Times are 1.2532–1.2598x the paper's t_f (Sec. 6a). | **Reproduced** ("within one orbital period" holds for all six runs; "< 1 ms" holds for 5 of 6, C30 at 1.11 ms; timing 1.25x slower, systematic) |
| (ii) | "No fragment of quark matter survives the encounter to form an accretion disc around the black hole (let alone be ejected from the system)" (Sec. 6) | All six quark runs: completeness = 1.0, N_final = 0, disc mass = 0, unbound mass = 0. Same for all three B30 variants (KL potential, r_acc = 1.05 and 2.0 r_g). Final M_BH = M_BH(0) + M_SS to machine precision (e.g. B30: 8.6667; residual fluid mass ~1e-17 to 1e-16, round-off). | **Reproduced exactly** |
| (iii) | "The computed gravitational wave signal accordingly vanishes abruptly once the star is accreted" (Sec. 6) | B30_kl (only quark run with diag rows after last accretion — 46 rows spanning 0.113 ms): max abs(A_+) after = 7.54e-28 vs 1.057 in the 0.1 ms before — a drop of ~1.4e27x, vastly exceeding the SPEC 15(d) >10x requirement. The other quark runs terminate at last accretion; there the substitute metric abs(A_+)(final)/run-peak is 5e-29 to 9e-27 everywhere (machine-zero as M_fluid -> 0). | **Reproduced** (decisively quantified in B30_kl) |
| (iv) | "the results [are] insensitive to the initial separation and to the choice of pseudo-potential ... as well as to the placement of the absorbing boundary"; boundary tested over (2.1 r_g, 4 r_g) [read as GM/c^2 = (1.05, 2.0) r_g, SPEC Goal 4]; "regardless of the initial mass ratio, binary separation, stellar mass and radius" (Secs. 4, 6) | B30 / B30_kl / B30_racc105 / B30_racc200 all: completeness exactly 1.0, zero survivors, zero disc, zero unbound. Last accretion 180.5 / 121.0 / 178.2 / 172.5 code: r_acc over (1.05, 2.0) r_g changes completion by < 5% with no monotonic trend (1.05 r_g completes 1.3% earlier and 2.0 r_g 4.4% earlier than the 1.5 r_g baseline); the KL potential completes 33% earlier than PW. Across the six Table-1 runs (q = 0.3, 0.5; r_i/R = 3.5, 5.0; M_SS = 1.5–2.5 Msun) the outcome is identical in every case. | **Reproduced** for the outcome (fully insensitive); completion *timing* is moderately sensitive to the potential (0.60 ms KL vs 0.89 ms PW for B30) — the paper claims no change "of the results", which holds |
| (v) | Contrast vs the NS companion papers: with a stiff polytrope, LK99b-style runs give partial disruption, disc formation and a tail (paper Sec. 1: "the star was disrupted, to a degree, and a disk of matter formed" in the polytrope case) | NS30 (Γ=3, M = 1.4 Msun, R = 12 km, q = 0.3): completeness 0.884, surviving disc/tail 0.1621 Msun (2001 particles; > 1% of M_NS, so the SPEC Sec. 15 NS criterion passes), of which 0.0495 Msun (611 particles) is formally unbound ejecta, leaving 0.1126 Msun (1390 particles) bound; GW signal persists (max abs(A_+) after/before last accretion = 0.944) because the disc keeps radiating, and accretion was still trickling at run end (t = 800 code = 3.94 ms). | **Reproduced** — the qualitative EOS dichotomy the paper emphasizes is demonstrated in one code |

---

## 3. Table-1 reproduction

All quark runs: PW potential, r_acc = 1.5 r_g, alpha = 1, beta = 2, radiation reaction on
until the Table-1 t_rad. Masses in Msun, r_i in code units (G = c = Msun = 1; 1 code length
unit = 1.4766 km, 1 code time unit = 4.9255 microseconds). t_last = time of last accretion
(= complete accretion; all rows below end with zero survivors).

| Run | M_SS | M_BH | q | r_i (code) | t_last (code) | t_last (ms) | paper t_f (ms) | ratio t_last/t_f | final M_BH | completeness | disc (Msun) | unbound (Msun) |
|-----|------|------|-----|-----------|--------------|-------------|----------------|------------------|-----------|--------------|-----------|--------------|
| A50 | 1.5 | 3.0    | 0.5 | 21.3324 | 103.562 | 0.5101  | 0.4049 | 1.2598 | 4.5     | 1.0 | 0 | 0 |
| A30 | 1.5 | 5.0    | 0.3 | 30.4749 | 135.5   | 0.6674  | 0.5311 | 1.2566 | 6.5     | 1.0 | 0 | 0 |
| B50 | 2.0 | 4.0    | 0.5 | 28.4432 | 138.0   | 0.6797  | 0.5407 | 1.2571 | 6.0     | 1.0 | 0 | 0 |
| B30 | 2.0 | 6.6667 | 0.3 | 40.6332 | 180.5   | 0.8891  | 0.7088 | 1.2543 | 8.6667  | 1.0 | 0 | 0 |
| C50 | 2.5 | 5.0    | 0.5 | 35.5540 | 172.5   | 0.8497  | 0.6755 | 1.2578 | 7.5     | 1.0 | 0 | 0 |
| C30 | 2.5 | 8.3333 | 0.3 | 50.7915 | 225.5   | 1.1107  | 0.8863 | 1.2532 | 10.8333 | 1.0 | 0 | 0 |

Robustness variants (all on the B30 configuration) and the NS contrast run:

| Run | Variant | t_last (code) | t_last (ms) | final N | completeness | disc (Msun) | unbound (Msun) | steps / wall (s) |
|-----|---------|--------------|-------------|---------|--------------|-----------|--------------|------------------|
| B30_kl      | KL potential           | 121.0   | 0.5960 | 0    | 1.0   | 0      | 0      | 816 / 246 |
| B30_racc105 | r_acc = 1.05 r_g       | 178.232 | 0.8779 | 0    | 1.0   | 0      | 0      | 4042 / 1002 |
| B30_racc200 | r_acc = 2.0 r_g        | 172.5   | 0.8497 | 0    | 1.0   | 0      | 0      | 1055 / 250 |
| NS30        | Γ=3 polytrope, q = 0.3 | 798.5 (still trickling at t=800) | 3.933 | 2001 | 0.884 | 0.1621 | 0.0495 | 2732 / 1004 |

Notes: B30_kl completes at 0.84x the paper's B30 t_f — the only run *faster* than the paper's
tabulated time. B30_racc105 completes 1.3% earlier than baseline B30, B30_racc200 4.4%
earlier; B30_racc105 costs ~3.4x the steps (4042 vs 1186) and ~2.8x the wall time
(1002 s vs 363 s) of baseline because the deep boundary tightens dt. NS30's unbound mass
is a subset of its disc/tail mass, not additional to it (Sec. 6d). Baseline six-run cost: 893–1186 steps,
259–363 s wall each (17k particles, direct-sum gravity).

Conservation across all ten runs: worst max abs(P_total) = 3.2e-13 (C30); worst relative
(J_z + S_z) drift after t_rad while radiation reaction is off = 8.6e-12 (A50) — both many
orders inside the SPEC 15(e) 2% budget.

---

## 4. Method fidelity and resolution fingerprint

Method (SPEC Secs. 2–8, mirroring the paper and its companions paper I / LK99b):

- **EOS:** P = c^2 (rho - rho0)/3 for rho > rho0, else 0 (MIT bag, massless quarks; paper
  Sec. 3), with the paper's three rho0 values (7.318 / 4.116 / 2.634 x 1e14 g/cm^3).
  Barotropic, zero-temperature: no internal-energy equation; artificial viscosity acts on
  momenta only.
- **SPH:** Monaghan (1992)-era formulation — M4 cubic spline, pair-symmetrized hbar_ij,
  summation density, Monaghan–Gingold viscosity alpha = 1, beta = 2, N_ngb ~ 50 (alpha,
  beta, N_ngb are not stated in the letter; adopted from LK99b, exposed as CLI flags).
- **Self-gravity:** direct O(N^2) sum, spline-softened, exactly momentum-conserving.
- **BH:** Paczyński–Wiita potential (paper eq. 1) by default; corrected Kluźniak–Lee
  potential (paper eq. 2 — sign typo, Sec. 6c below) as `--pot kl`; absorbing boundary at
  3 GM/c^2 = 1.5 r_g (photon orbit) with mass+momentum added to the hole and
  angular-momentum bookkeeping via BH spin S_z, so J_z(orbital) + S_z is conserved.
- **Radiation reaction:** LK99b-style bulk drag with the PW orbital frequency
  Omega = sqrt(G M_tot / r)/(r - r_g) and dE/dt = -(32/5) G mu^2 Omega^6 r^4 / c^5
  (paper eq. 3), active until the Table-1 t_rad, momentum-conserving by construction.
- **Initial condition:** nonrotating star (uniform translation, no spin), circular PW
  orbit, COM at origin, counterclockwise — matching the paper's stated choices and Fig. 1.

Resolution fingerprint vs the paper:

- **Particle counts:** star A 17,267; B 17,243; C 17,259; NS 17,287 — all within 0.2% of
  the paper's N = 17,256 (equal-mass HCP lattice, radially stretched to the hydrostatic
  m(r), damped-relaxed to equilibrium; the paper's exact lattice construction is unknown).
- **Surface kernel:** the paper says the SPH kernel is "close to 800 meters at the stellar
  boundary". Our star A has surface smoothing length h = 0.543 code = **802 m**; stars B
  and C scale homologously with the star (h_surf = 0.722 and 0.903 code = 1.066 and
  1.334 km); NS star 0.805 code.
- **One-parameter family:** the linear-EOS star is a single dimensionless model — all three
  stars give theta_c = rho_c/rho0 = 1.4885 (identical across A/B/C to 0.003%) and
  rhobar/rho0 = 1.1692, confirming the scaling family of SPEC Sec. 3. Relaxed-star central
  densities match the ODE model to -0.37/-0.37/-0.38% (A/B/C, verify_structure); interior
  profile deviation <= 2.6%.
- Equilibrium radii are 9.406 / 12.542 / 15.678 km — +4.51/4.52/4.52% above the nominal
  Table-1 values (see Sec. 6b); separations r_i were nonetheless set from the *nominal*
  radii (3.5 R or 5 R), as the paper specifies them in units of its quoted R_SS.

---

## 5. Validation suite (T1–T8, all pass)

- **T1** PW ISCO stability: circular test orbit at 3.2 r_g holds 10.1 orbits with radial
  excursion 5.4e-9 (criterion < 1%); measured Omega = 0.013475548 = theory to all printed
  digits; energy drift 7.7e-13.
- **T2** PW instability below ISCO: at 2.8 r_g with v_phi x 0.999 perturbation, plunge in
  1.49 orbits (criterion ~2–3 orbits), crossing 1.02 r_g.
- **T3** KL epicyclic ratio: kappa/Omega matches sqrt(1 - 3 r_g/r) to 0.13% at 4 r_g and
  0.04% at 5 r_g (criterion < 1%) — validates the sign-corrected eq.-2 potential.
- **T4** Full-N star A vs ODE model: rho_c error -0.37%; half-kernel-corrected radius
  -0.97%; surface h = 802 m; mass-quantile radii -0.4% (r50) to -2.0% (r90). (The raw R
  estimator reads -5.2% due to a documented estimator floor: particle *centers* of a
  sharp-surface star necessarily sit ~half a surface spacing inside the fluid boundary.)
- **T5** Star stability in isolation (wide-orbit merge, damping off, 100 code units):
  rho_c drift -0.018%, max v = 0.0072 c_s, R999 drift 0.020%.
- **T6** Conservation control (B30, rad-reaction off, accretion off, 1214 steps):
  dJz/Jz identical to all 12 printed digits (< 1e-12; criterion < 2%), dE/E <= 1.03e-4,
  max abs(P_total) = 5.8e-14.
- **T7** End-to-end low-N (N = 2021, B30 defaults): completes in 15.4 s wall; completeness
  1.0, zero survivors, t_last = 0.835 ms < 1.2x paper t_f; all three plots generate.
- **T8** Star builds A/B/C/NS at full N: 238–289 s each; rho_c errors -0.37/-0.37/-0.38%
  (NS: -0.56%, monotonic binned profile, K = 63892.11 for M = 1.4 Msun, R_ode = 12.0002 km);
  merge per-step timing 0.25 s at 17k particles (target < 0.5 s).

---

## 6. Honest discrepancies and interpretation

**(a) The ~1.25–1.26x t_f timing ratio (the one genuine quantitative discrepancy).**
All six Table-1 runs complete accretion at 1.2532–1.2598x the paper's t_f (A50 1.2598,
A30 1.2566, B50 1.2571, B30 1.2543, C50 1.2578, C30 1.2532), so all six formally fail the
SPEC 15(c) criterion of < 1.2x. The striking feature is the near-constancy of the factor
(spread ~0.5% across runs spanning a factor 2.2 in t_f, both mass ratios, and all three
stars): this is a *systematic* offset, not run-to-run noise, and the outcome (total
swallowing, zero survivors) is unaffected. Plausible causes, none of which the letter alone
lets us discriminate:

  - **Unknown numerical parameters:** alpha, beta, N_ngb are not stated in the letter; we
    adopted LK99b-style alpha = 1, beta = 2, N_ngb ~ 50. Viscosity directly affects
    stripping and infall timing.
  - **Relaxation details:** paper I's exact relaxation protocol is unknown; we used damped
    relaxation (SPEC Sec. 10). A slightly different initial surface structure changes when
    mass transfer starts.
  - **Radiation-drag application details:** the letter says only "similar to that employed
    previously [LK99b]" with the PW Omega; we chose an energy-consistent,
    momentum-conserving bulk-drag form (SPEC Sec. 7). How the drag is distributed over
    particles alters the early inspiral rate, and t_last is dominated by the inspiral phase.
  - **The ~4.5% larger equilibrium star** (Sec. 6b): a slightly larger, less centrally
    bound star at the *same* nominal r_i changes the effective r_i/R and the onset of tidal
    stripping.
  - **Their t_f may not be a last-accretion time:** Table 1 defines t_f as "the time at
    which the simulation finished", which is not necessarily the time of last accretion.
    If their runs were stopped by a different criterion, the comparison baseline itself
    shifts.

  Consistent with a mostly-inspiral-phase origin: the KL-potential run B30_kl completes at
  0.596 ms = 0.84x the paper's PW t_f — the completion time moves by 33% between the two
  potentials while the outcome is identical, so an O(25%) timing offset from unmodeled
  details is entirely plausible without affecting any physical conclusion.

**(b) Table-1 radii are nominal labels, not our star's radius.** The paper's 9/12/15 km
satisfy R_km = 6 M/Msun exactly (constant compactness), and the masses are the TOV maximum
masses for each rho0 (verified: TOV M_max = 1.5011/2.0015/2.5020 Msun). The *Newtonian*
hydrostatic star with this EOS matched to M has R = 9.406/12.542/15.678 km — +4.5% in every
case — and a Newtonian SPH star relaxed in-code necessarily settles to that equilibrium.
Their SPH star, relaxed the same way, must have had the same property; the letter quotes
nominal values. Per SPEC we validated the SPH stars against the actual Newtonian
equilibrium (build/star_params.json) and did not "fix" the radius mismatch; separations use
the nominal radii as tabulated.

**(c) Sign typo in the draft's eq. (2).** The draft manuscript of the paper prints
Phi_KL = -(GM/3r_g)(1 - e^(3r_g/r)), which is repulsive and has the wrong Newtonian limit.
We implemented the corrected form Phi_KL = -(GM/3r_g)(e^(3r_g/r) - 1), which satisfies
Phi -> -GM/r at large r and reproduces the Schwarzschild kappa^2/Omega^2 = 1 - 6GM/(c^2 r)
with ISCO at 6GM/c^2 — verified directly by testorbit T3 (kappa/Omega to < 0.13% at
4–5 r_g).

**(d) Remaining anomalies and caveats (from `verify_run.py` and the test suite):**

  - **SPEC 15(d) GW-shutoff check is formally unevaluable for 8 of 10 runs** because the
    simulations stop at the moment of last accretion (no diag rows in the 0.05-ms post
    window); verify_run prints ratio = null / d = false there — missing data, not a
    physical failure. The substitute metric abs(A_+)(final)/peak is 5e-29 to 9e-27 in every
    such run, and B30_kl (0.113 ms of post-accretion coverage) shows the shutoff directly
    at ~27 orders of magnitude. To evaluate check (d), rerun with --tmax slightly beyond
    completion.
  - **NS30's surviving 0.1621 Msun disc/tail (2001 particles) includes 0.0495 Msun
    (611 particles) of formally unbound ejecta** — the unbound mass is a subset of the
    surviving mass, not additional to it (verify_run's disc_mass counts all surviving fluid
    with s > r_acc); the bound disc/tail is 0.1126 Msun (1390 particles). The mass budget
    closes exactly: accreted 1.2379 + surviving 0.1621 = 1.4000 Msun = M_NS. Fine for an
    LK99b-style partial disruption, but flagged because the quark runs must have (and do
    have) exactly zero. Its verify checks a/b/d are false
    *by design* for the contrast case, and accretion was still trickling at run end.
  - **Cosmetic:** M_fluid_final is a tiny negative in A50/A30 (-8.1e-17) — floating-point
    subtraction round-off. C50's completeness is 1.000000000004 (round-off above 1).
    B30_racc200 passes verify check (c) by a 0.1% margin (172.5 < 1.2 x 143.905 = 172.69).
  - **Non-blocking tooling defects**: the C++ star-mode diagnostic
    <star>.bin.binned.csv writes garbage rho in its outermost bins (nothing reads it
    programmatically); verify_structure.py's raw radius estimator clips at the outermost
    particle center, systematically underestimating a sharp-surface star's R by ~4–5% at
    N = 17k (physics checks — mass-quantile radii, interior profile, rho_c, half-kernel
    edge — were used instead).
  - Interpretive choices flagged per SPEC Sec. 16: the paper's boundary range
    "(2.1 r_g, 4 r_g)" read as GM/c^2 units (i.e. 1.05–2.0 r_g), since the literal reading
    would not bracket the paper's own default boundary of 3 GM/c^2; alpha/beta/N_ngb,
    relaxation protocol, drag distribution, and lattice construction adopted as described
    above.

---

## 7. Figures index and reproduction instructions

Per-run figures (Fig.-1-style density-contour frames with the bold rho0 contour; h_+ D (km)
vs t (ms) showing chirp then shutoff; M_BH(t), N_alive(t), separation(t)):

The analysis commands below write these as `frames.png`, `gw.png` and `accretion.png` in each
run directory (`runs/A50`, `runs/A30`, `runs/B50`, `runs/B30`, `runs/C50`, `runs/C30`,
`runs/B30_kl`, `runs/B30_racc105`, `runs/B30_racc200`, `runs/NS30`).

The B30 frames are the direct counterpart of the paper's Fig. 1 (same run, same contour
scheme: logarithmic contours every 0.25 dex, bold contour at rho0, five thin contours below
at factors of 1.78, BH absorbing radius as a filled black disk, axes in km, times in ms).

### How to rerun everything

```powershell
# 1. Build (g++ -O3 -march=native -fopenmp -static -std=c++17; no -ffast-math)
.\build.ps1                          # produces sph_newtonian.exe

# The physics of this report is the cold code with the paper's quark EOS. In the current
# source that is: --cold on every merge (no thermal track), and --qm-no-cohesive on every
# quark star build and quark merge (P = 0 below rho0; a global flag, harmless for the polytrope).

# 2. Build the four stars (~4-5 min each at N ~ 17k)
.\sph_newtonian star --preset A --qm-no-cohesive --out runs/starA.bin
.\sph_newtonian star --preset B --qm-no-cohesive --out runs/starB.bin
.\sph_newtonian star --preset C --qm-no-cohesive --out runs/starC.bin
.\sph_newtonian star --preset B --eos poly --gamma 3 --M 1.4 --Rkm 12 --out runs/starNS.bin

# 3. The six Table-1 runs (~4-6 min each; defaults: --pot pw --racc 1.5 --alpha 1 --beta 2)
.\sph_newtonian merge --run A50 --star runs/starA.bin --cold --qm-no-cohesive --outdir runs/A50
.\sph_newtonian merge --run A30 --star runs/starA.bin --cold --qm-no-cohesive --outdir runs/A30
.\sph_newtonian merge --run B50 --star runs/starB.bin --cold --qm-no-cohesive --outdir runs/B50
.\sph_newtonian merge --run B30 --star runs/starB.bin --cold --qm-no-cohesive --outdir runs/B30
.\sph_newtonian merge --run C50 --star runs/starC.bin --cold --qm-no-cohesive --outdir runs/C50
.\sph_newtonian merge --run C30 --star runs/starC.bin --cold --qm-no-cohesive --outdir runs/C30

# 4. Robustness variants and the NS contrast run
.\sph_newtonian merge --run B30  --star runs/starB.bin  --cold --qm-no-cohesive --pot kl     --outdir runs/B30_kl
.\sph_newtonian merge --run B30  --star runs/starB.bin  --cold --qm-no-cohesive --racc 1.05  --outdir runs/B30_racc105   # ~17 min
.\sph_newtonian merge --run B30  --star runs/starB.bin  --cold --qm-no-cohesive --racc 2.0   --outdir runs/B30_racc200
.\sph_newtonian merge --run NS30 --star runs/starNS.bin --cold --outdir runs/NS30                                        # ~17 min
# (NS30 uses the preset tmax=400 and reaches t=800 via the code's 2x-tmax continuation
#  rule — accretion still active with fluid surviving; passing --tmax 800 would run to 1600.)

# 5. Analysis (per run directory): machine verdict JSON + the three figures
# (all four tools require the --run flag; only temperature.py takes a positional target)
python analysis/verify_run.py     --run runs/B30
python analysis/plot_frames.py    --run runs/B30 --auto 6   # polytrope runs need --rho0
python analysis/plot_gw.py        --run runs/B30
python analysis/plot_accretion.py --run runs/B30

# 6. Structure reference:
python tools/structure.py         # writes build/star_params.json
```

Determinism: no RNG anywhere (deterministic lattice ICs, fixed reduction order), so reruns
with the flags above reproduce the numbers in this report on the same binary/hardware
configuration.
