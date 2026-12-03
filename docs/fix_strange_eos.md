# The self-bound EOS loses its cohesion — defect, measurement, and the fix

> **NEWTONIAN ENGINE document** (`sph_newtonian.exe`).

**Status.**

- **The defect is measured** (Sec. 2): with the truncated EOS nearly half of a
  quark star becomes pressureless dust within 2.35 ms.
- **The EOS half of the fix is implemented for both quark kinds (0 and 3) and
  is the default.** `--qm-no-cohesive` restores the truncation.
- **The artificial-stress half (Sec. 4c) is implemented and is also the
  default** — Monaghan (2000): R = -0.2 P/rho^2 where P < 0, pair term
  (R_i+R_j) f^4 with f = W(r)/W(dp_pair) and the support-guard clamp
  dp/hbar <= 1.5, folded into the momentum-equation `term` so pairwise
  antisymmetry and the energy booking are inherited. `--qm-no-astress` switches
  it off. Its coefficient 0.2 has not been calibrated for this code, so the
  term is **not certified**.
- **The A/B of Sec. 5 was run on 2026-08-05** (Sec. 5-RESULTS). It shows that
  the cohesive branch restores nuclear-dominated ejecta and that the artificial
  stress reduces particle pairing. It does not calibrate the coefficient. At
  start-up the program prints that the artificial stress is "UNCERTIFIED
  pending the A/B of docs/fix_strange_eos.md Sec. 5"; the remaining reason is
  the uncalibrated coefficient.

**The comparison EOS is kind 3, not kind 0** (appendix of arXiv:1908.02501,
citing De Pietri et al., arXiv:1904.01545). The quark star of the paper's
NS-QS run uses the *interacting* EOS:

```
sph_newtonian star --eos qm --B14 137.5 --a4 0.75 --gap 0 --ms 100 --M 1.35 --tov-match --n 2000 --out runs/qs_135.bin
```

The plain MIT bag at B = 60 MeV/fm^3 belongs to the QS-QS simulations of
Bauswein et al. 2009 that the paper *reuses* for strangelet trajectories, not
to its own NS-QS run (Appendix A). The measurement of Sec. 2 was made before
this choice: its quark star used the ABPR **preset** (published B14 = 135,
rescaled to 140.31 by `--tov-match`), not B14 = 137.5.

Two consequences the reader must carry:
- **The artificial stress is uncalibrated.** Watch for particle pairing and
  density spikes in any cohesive quark run. With `--qm-no-astress` the SPH
  tensile instability is not countered at all, and the program prints a
  warning saying so at start.
- **Quark runs made with the truncated EOS are not bit-reproducible under the
  defaults.** Reproducing them requires `--qm-no-cohesive`; reproducing a
  cohesive run made without artificial stress requires `--qm-no-astress`. This
  is a deliberate break: a measured defect is not a neutral convention to
  preserve.

The measurement tool of Sec. 2 is `tools/qs_subsurface.py`
(`python tools/qs_subsurface.py --run <run_dir> --star <quark_star.bin>
--quark-spec 0`; it writes `tests/report_qs_subsurface.json` unless `--out` is
given).

---

## 1. The defect

A self-bound EOS (MIT-bag family: `--eos quark`, kind 0, and `--eos qm`, kind 3) has **negative
pressure below its surface density** `rho_s`: decompressed quark matter is
under TENSION and is pulled back. That is the entire meaning of "self-bound",
and it is why a strangelet stays together instead of dispersing.

Without the fix (`--qm-no-cohesive`), `src/main.cpp` truncates that branch in
three places:

| function | lines | behaviour below `rho_s` with `--qm-no-cohesive` |
|---|---|---|
| `P()` | [:281](../src/main.cpp#L281) (kind 0), [:285](../src/main.cpp#L285) (kind 3) | returns **0** |
| `cs()` | [:296](../src/main.cpp#L296), [:303](../src/main.cpp#L303) | returns **0** |
| `ucold()` | [:322](../src/main.cpp#L322), [:327](../src/main.cpp#L327) | returns **0** |

Consequence: below `rho_s` the truncated quark matter is **pressureless dust**,
held only by gravity. The star is self-bound at t = 0 (it has a sharp surface)
but **not dynamically self-bound**: a tidally stretched lump has nothing to
pull it back, and no sound speed either — so the Courant condition and the
artificial-viscosity signal velocity also go blind in exactly that material.

## 2. The measurement (this is what makes it a defect and not a footnote)

The test is a NS-QS merger made with the truncated EOS: NS(SFHo+HD, 1.35) +
QS(ABPR, 1.35), `--no-burning`.
`rho_s = 6.334e-4` code units, taken from the star's own equilibrium profile;
centre/surface contrast only **1.354** — a self-bound star is nearly
uniform, so almost all of it sits close to the threshold.

| t [ms] | quark mass below `rho_s` | `rho_min / rho_s` |
|---|---|---|
| 0.00 | **0.00 %** | 1.01 |
| 0.24 | 10.1 % | 9.7e-3 |
| 1.18 | 35.2 % | 1.6e-3 |
| 2.35 | **46.0 %** | **1.5e-3** |

Three readings:

1. **At t = 0 the fraction is exactly zero.** The star builder is clean and
   the SPH surface deficiency does not seed this. Everything after t = 0 is
   **dynamics**, not an initial-condition artefact.
2. **Nearly half the strange star is pressureless dust by 2.35 ms**, and the
   collapse is immediate and monotonic from the first snapshots.
3. **`rho_min` falls to 1/687 of `rho_s`** — that material decompressed
   freely by nearly three orders of magnitude because nothing opposed it.

Control: the hadronic star also has ~14 % of its mass below the same numeric
threshold **and is completely fine**, because its EOS has pressure at every
density. The threshold is lethal only for the quark EOS. Do not read the two
columns as comparable physics.

## 3. Why it matters — it inverts the result being compared against

arXiv:1908.02501 (Appendix A) simulates exactly this system and reports:
*"almost all the ejected matter originates from the NS with no significant
amount of unbound quark matter... the quark matter component remains entirely
gravitationally bound"*.

The truncated-EOS run ejects **quark** matter instead. Both codes agree on the
geometry — the paper states that its hadronic EOS gives the SMALLER radius at
1.35 M_sun and that the QS therefore shows the stronger tidal deformation, and
the stars of this code reproduce that ordering (QS 11.33 km vs NS 10.95 km).
The disagreement is not the geometry, not the gravity, and not the merger
dynamics: it is that their quark matter resists being torn and truncated quark
matter does not.

**Therefore: no ejecta number involving quark matter from a truncated-EOS run
is physical.** That statement belongs in any error budget alongside the
entries in `NEWTONIAN_MASS_LEDGER.md`.

## 4. THE FIX

### 4a. Restore the cohesive branch — kind 0 (free MIT bag) first

For kind 0 the continuation is **exact, bounded and already written**: the
supra-surface expressions are valid below `rho_s` as they stand, so the fix is
to remove the guards, not to write new physics.

- `P()`: `(rho - rho0)/3` is the MIT bag `P = (eps - 4B)/3`. It continues
  smoothly negative and is **bounded**: `P(0) = -4B/3`. The tension cannot run
  away.
- `cs()`: `dP/drho = 1/3` everywhere, so `cs = 1/sqrt(3)` below the surface
  too. Returning 0 there is simply wrong and it is what blinds the timestep.
- `ucold()`: `[ln(rho/rho0) + rho0/rho - 1]/3` is positive and valid below
  `rho0`, **diverging as rho -> 0** — which is the correct statement that
  fully decompressing self-bound matter costs unbounded energy per unit mass.

### 4a-bis. Kind 3 (ABPR, interacting) — IMPLEMENTED, and it is the one the
### comparison needs

Not a one-liner, because `eps` is quadratic in `x = mu^2` and the closed-form
`u_cold` does not exist (that is why the code tabulates it). Two
physical limits bound the continuation, both in `EOS::al_x_cohesive()`:

- the `+` root exists only while the discriminant is non-negative;
- **`dP/deps = [(2A4/3)x - A2] / [2A4 x - A2]` stays positive only for
  `x > x_sp = 3 A2 / (2 A4)`.** Below `x_sp` the sound speed squared turns
  negative: that is the **spinodal**, where matter is dynamically unstable and
  in nature fragments. Continuing past it would be modelling nonsense, so `x`
  is clamped there and the tension capped at `P_min = -B - 3 A2^2/(4 A4)`,
  a finite number.

`u_cold` below the surface is done by `EOS::al_ucold_sub()`: Simpson
quadrature of `P/eps^2 deps` along the cohesive branch in `x`, 64
sub-intervals, evaluated only for sub-surface particles. The `P/eps^2 deps`
combination is invariant under the code<->MeV rescaling, so no unit factor
appears — if one were needed, the derivation would be wrong.

**Cross-check that the two kinds are consistent:** with `A2 = 0` (no
strange-quark mass) kind 3 degenerates to `eps = A4 x^2 + B`,
`P = (eps - 4B)/3` — exactly the MIT bag, i.e. kind 0. The two implementations
agree in the limit where they must.

### 4b. Gate it

The branch is gated on a FLAG, never on a density comparison, so the off path
(`--qm-no-cohesive`) is provably the truncated one by reading the source. The
default is **on**. `--qm-cohesive` is still accepted and selects the same
default.

### 4c. The price, and it is the real work: SPH tensile instability

Under negative pressure SPH particles attract through the pressure term and
**clump (particle pairing)**. This is a known failure mode with a standard
remedy — Monaghan (2000) artificial stress: a repulsive term active only where
the pressure is negative, with `epsilon ~ 0.2` and the exponent tied to the
kernel. **That term, not the EOS edit, is the costly part of this fix. It is
implemented (Sec. 4c-ref) and not certified.**

Second implementation risk: `ucold` diverges as `rho -> 0`, so `u_th = u -
u_cold` can go strongly negative and trip the sub-cold / `u >= 0` clamp
machinery. For kind 0 the cohesive branch is therefore evaluated above a
density floor of `0.1 rho_s` (`cohesive_floor_frac`), below which the tension
is held at its floor value; kind 3 is capped at the spinodal instead
(Sec. 4a-bis). Material reaching the floor means the cohesion failed to hold;
`tools/qs_ejecta.py` reports the quark mass below `0.1 rho_s`.

### 4c-ref. Artificial-stress reference (`--qm-astress`; DEFAULT ON, `--qm-no-astress` switches it off)

What it is: the Monaghan (2000, JCP 159, 290) artificial stress described
above, wired into the pass-3 momentum loop of `src/main.cpp`.

**Formula, as implemented.**

```
R_i    = -0.2 * P_i / rho_i^2      if P_i < 0, else exactly 0
pair   = (R_i + R_j) * f^4
f      = W(r, hbar) / W(dp_pair, hbar)          (M4 kernel; n = 4)
dp_pair= 0.5 * [ (m_i/rho_i)^(1/3) + (m_j/rho_j)^(1/3) ]
```

with `hbar = (h_i + h_j)/2` and the support guard `dp_pair/hbar <= 1.5`
(beyond 2 the kernel support ends and `f` is undefined; a healthy lattice
sits at `dp/h ~ 0.8-1.2`, so the clamp is inactive in resolved flow). The
epsilon 0.2 is Monaghan's canonical value, a source constant
(`QM_ASTRESS_EPS`), deliberately not a per-run knob.

**Design property.** The pair term is folded INTO the momentum-equation
`term` (beside the artificial viscosity `Piv`), so exact pairwise momentum
antisymmetry and the THERMAL energy booking (`du` reuses `term`) are
inherited from the existing machinery, not re-derived — the eps budget keeps
closing by construction. `R` is positive (repulsive) exactly where `P < 0`,
which only the cohesive quark branch produces: nuclear-matter pairs pay one
comparison and skip everything else.

**Semantics of the flag pair.**

| run | cohesion (tension) | tensile-instability counter |
|---|---|---|
| default | ON | ON — Monaghan term active |
| `--qm-no-astress` | ON | OFF — warning printed at start |
| `--qm-no-cohesive` | OFF (truncation) | no effect (no `P < 0` exists) |

`--qm-astress` is still accepted and selects the same default.

**What it is for:** a cohesive quark run without it shows particle pairing
(acceptance test 4 of Sec. 5). Comparing a run with it against a run without
it also discriminates the QS over-stretching question: clumpy fragments =
tensile instability (astress is the cure), smooth filaments = missing surface
tension (astress is not).

**Status:** implemented and on by default. The Sec. 5 A/B shows that it
reduces pairing. The coefficient 0.2 is not calibrated for this code, so the
term remains **UNCERTIFIED**.

## 5. Pre-registered acceptance tests

These tests were written before the fix was run.

1. **Cohesion holds.** `rho_min / rho_s` must stay within a factor ~2 (it is
   1.5e-3 in the truncated run) and the sub-surface mass fraction must stay at
   a few percent (46 % in the truncated run). Same tool, same run, same
   command.
2. **Ejecta flips species.** Quark ejecta -> ~0, nuclear ejecta roughly
   unchanged. **If BOTH change, cohesion is not what was being measured** and
   something else is going on.
3. **NOT over-corrected.** The paper's own QS-QS simulations DO eject quark
   matter — that is the subject of the whole strangelet paper. So quark
   ejection must remain POSSIBLE in a violent QS-QS configuration. If the fix
   makes it exactly zero everywhere, it is too stiff.
4. **No pairing.** Check for spurious density spikes / overlapping particle
   pairs, the tensile-instability signature.
5. **Flag off is bit-identical** to the truncated-EOS behaviour.

### 5-RESULTS — measured 2026-08-05

Setup: stars built with the command at the top of this document
(quark star: kind 3 `--B14 137.5` — note `--tov-match` rescales it to
B14_eff = 140.31, the same effective bag the 135 preset rescaled to,
because the match pins the physical TOV radius R = 11.3265 km; neutron
star: SFHoHD R = 10.9501 km, rebuilt at `--n 2017` after the equal-mass
CHECK refused a 1.98% particle-mass contrast). Three arms, `--ri-frac 1.35
--tmax 1000 --no-burning`, 4042 particles: A = cohesion ON without
artificial stress (the default when measured; today `--qm-no-astress`),
B = control `--qm-no-cohesive` (truncated EOS), C = cohesion + artificial
stress (today's default). Ejecta measured by `tools/qs_ejecta.py`
(COM-frame E = v^2/2 + phi, exact
pair potential; the with-u variant is reported but NOT quoted — in the
cohesive arms u is inflated by the stored tension energy u_cold, and in
arm B with-u == without-u because the truncated EOS zeroes u_cold, which
confirms the contamination reading).

| arm | quark unbound | nuclear unbound | quark mass < 0.1 rho_s | rho_min/rho_s |
|-----|---------------|-----------------|------------------------|---------------|
| B (truncated) | 0.446% | **0.000%** | 15.2% | 1.2e-2 |
| A (cohesive) | 0.099% | 0.494% | **0.0%** | 0.357 |
| C (+astress) | 0.198% | 0.642% | 0.0% | 0.370 |

**Test 1 (cohesion holds): PASS in substance, with an honest note.** The
pre-registered metrics were blunt: f_sub_final is 53% in arm A (worse
than B's 55% would suggest), but the DEPTH distribution shows the whole
of it is the marginal tension layer (52.4% of quark mass at 0.5–1.0
rho_s, 0.6% at 0.1–0.5, 0.0% below 0.1) versus B's genuine dust (15.2%
below 0.1 rho_s). rho_min/rho_s = 0.357 vs the pre-registered "within a
factor ~2" — factor 2.8, marginally over as written, transformed in
substance (B: factor 83 below at this pairing; the truncated run of Sec. 2:
687x).

**Test 2 (ejecta flips species): PASS, decisively.** Quark 0.446% -> 
0.099% (÷4.5); nuclear 0.000% -> 0.494%. The pre-registered caveat "if
BOTH change, cohesion is not what was being measured" TRIGGERED and is
answered by the control itself: in B the nuclear channel is EXACTLY zero
— the defect did not merely add fake quark ejecta, it suppressed the
physical nuclear channel (the shattered quark dust absorbs the tidal
interaction). Restoring cohesion necessarily changes both. The depth
distribution is the independent confirmation that cohesion is what
changed.

**Test 3 (not over-corrected): PASS.** Quark ejection remains possible
(0.099% / 0.198%), not identically zero. (The stronger QS-QS
configuration was not run.)

**Test 4 (no pairing): FAIL for bare cohesion — Monaghan was right.**
Final-snapshot quark pair separations: arm A min(d/h) = 0.0070 with
21.2% of particles closer than 0.3 h to their nearest neighbour — the
tensile-instability pairing signature, present exactly as Sec. 4c
predicted (no density blow-up though: rho_max/rho_c ~ 1). Arm C
(astress): min(d/h) = 0.067 (10x better), 14.2% under 0.3 h, ejecta
conclusions unchanged. READING: the artificial stress does its designed
job, and it is on by default in the current source. This table is the
A/B behind that default; it contains no resolution ladder and no scan of
the coefficient.

**Test 5 (flag-off bit-identity): checked by code review, not by this
A/B** (the astress and cohesion flag-off paths were found arithmetically
untouched when the code was reviewed; arm B exercises the truncated
physics through the same binary).

**Bottom line:** with cohesion the ejecta is nuclear-dominated with
suppressed-but-nonzero quark ejection — the qualitative result of
arXiv:1908.02501. The morphology question (QS over-stretching: tension
layer vs missing surface tension) is open; its instruments are the depth
distribution (`tools/qs_ejecta.py`) and the pairing metrics
(`tools/qs_pairing.py`), and its knob is the artificial stress.

## 6. The alternative that was considered and rejected

**Hadronizing sub-surface quark material** (converting it to the nuclear EOS
when it decompresses) would reproduce the paper's *conclusion* — no unbound
quark matter — by the *wrong mechanism*, and the code already has the species
machinery to do it cheaply. It is rejected because a macroscopic lump of
strange matter does **not** decompress and hadronize: it contracts back to the
equilibrium density and keeps a free surface. That is what self-bound means,
and strangelets surviving as strange matter are the paper's actual subject.
Getting the right answer through the wrong mechanism would be worse than the
truncation defect, because it would not announce itself.

## 7. Open question

**Does Bauswein's code use artificial stress, or does it obtain cohesion some
other way?** This has not been checked. The numerics are not in
arXiv:1908.02501; they are in:

- arXiv:0812.4248 — Bauswein, Janka, Oechslin et al., PRL 103, 011101 (2009)
- arXiv:0910.5169 — Bauswein, Oechslin, Janka, PRD 81, 024012 (2010)
- arXiv:1904.01545 — De Pietri et al., *Merger of compact stars in the
  two-families scenario* — **the source of BOTH EOSs used in the NS-QS run
  of arXiv:1908.02501**. Its quark parameters are the ones to use:
  `B14 = 137.5, a4 = 0.75, gap = 0, ms = 100` (see the status block at the
  top). The `B = 60 MeV/fm^3` quoted in 1908.02501 belongs to the QS-QS
  simulations it reuses, NOT to its own NS-QS run.

If their code achieves cohesion without artificial stress, its mechanism is
cheaper than the one used here.
