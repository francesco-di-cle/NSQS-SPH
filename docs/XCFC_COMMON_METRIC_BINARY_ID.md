# Common-metric binary initial data

## Why the imported stars breathe

An isolated artifact stores particle masses and coordinates that reproduce its
TOV solution on the isolated metric.  In the plain frozen-geometry import those
coordinates and the kernel density `D*` are frozen while the two stars are put
on one XCFC grid.  The common solution has a different conformal factor, but
the rest density is reconstructed as

\[
\rho_a={D^*_a\over \psi_a^6 W_a}.
\]

In a test with the 1.2+1.4 solar-mass ABPR pair this reduced the density
throughout both stars, not just at their surfaces.  About 68% of the total
baryon mass started below the finite zero-pressure density.  The subsequent
11--13% pre-contact radius contraction is therefore an initial-data relaxation
mode.  Metric fixed-point convergence alone cannot detect it because that
fixed point does not impose the Euler equation.

## Accepted target

The optional route (`--bin-common-metric-relax`) relaxes the particle
coordinates on the same scalar
common grid and with the same cold EOS and legacy static-force operator used by
the imported-star initializer. It returns the raw coordinate acceleration of
every particle. This deliberately narrower statement matters: the static
operator is not the first-moment assignment/transpose operator used by the
separate constrained-midpoint experiment, and the zero-velocity scalar route
does not include the post-boost vector sector.

For each star the uniform mass-weighted acceleration is the Lagrange multiplier
for a freely falling group centroid.  It is subtracted only while solving the
initial-data constraint:

\[
 r_a = a_a - {\sum_{b\in A/B}m_b a_b\over\sum_{b\in A/B}m_b}.
\]

The target solution is `r_a -> 0`, evaluated twice with freshly solved
common metrics.  Particle masses, group membership, both centroids, and their
separation are immutable.  No correction is applied during evolution and no
momentum, energy, or angular-momentum observable is projected.

`src/xcfc_binary_relax.*` implements a transactional FIRE solver for this
constraint.  Pseudo-time damping and step-size adaptation affect only the cost
of reaching the root; the pass criterion is the unmodified raw residual.  A
failed or non-converged solve leaves every input bit unchanged.

`src/xcfc_binary_id.*` is the scalar-XCFC adapter. A scheduled fresh evaluation
rebuilds density once and converges the cold material/scalar constraint fixed
point. Between those refreshes, trial states rebuild density and material and
sample the immutable cached common grid; they never certify an accepted state.
Commit requires consecutive fresh evaluations at the identical coordinates,
source redeposition closure, particle metric/density closure, converged inner
and nonlinear elliptic solves, and a final raw canonical force/torque replay.
The total-torque acceptance value is evaluated about the instantaneous total
baryon centroid, rather than the fixed grid origin, so translating the entire
binary cannot change the gate when the matter-only net-force diagnostic is
nonzero.
The two canonical force pieces are converted independently to coordinate
acceleration, so the residual scale cannot confuse a large pressure/metric
cancellation with a small physical force scale. Failed recovery, force
conversion, source closure, torque admission, or final replay restores the
complete input `IDResult`.

The focused real-operator fixture (210 particles, n=16; an integration test,
not a physical star) reduces the constrained relative residual from about
`0.9953` to `0.1850` and the absolute acceleration RMS from about `0.06568` to
`9.59e-4`. It is then deliberately rolled back because its coarse raw spin
torques miss the compiled `1e-3` canonical gate. This proves both movement
toward the scalar force root and fail-closed separation from the J admission;
it is not a production-resolution equilibrium or dynamical-hold certificate.

The immutable reference-kernel surface factor is hard-refused by this adapter.
It is an isolated-free-surface quadrature: when the other star fills missing
support at contact it overestimates density.  A merger-capable surface operator
still requires a dynamic variational reconstruction with all position
derivatives, or a conservative finite-volume partition.  The factor is never
faded or reset as a function of separation or pressure.

The canonical force is not itself a coordinate acceleration.  At fixed metric
and fixed `D*`, for an orthonormal Eulerian velocity `vhat`,

\[
 s_i=\psi^2hW\hat v_i,\qquad
 {d h\over d\rho}={c_s^2h\over\rho},\qquad
 \rho\propto W^{-1}.
\]

The module supplies the analytic rank-one Jacobian inverse from `ds_i/dt` to
`dw^i/dt`.  Its full form includes the material derivatives of `D*`, `psi`,
`alpha`, and `beta`; the shorter helper is explicitly only the fixed-metric,
fixed-`D*` kick contribution.  This conversion is required before a
group-uniform free-fall acceleration can be removed.  Otherwise particles with
different enthalpy or conformal factor would be assigned different physical
accelerations, and omitting the advective terms would mistake a split-kick
derivative for the full coordinate acceleration.

## What this does not claim

This is an instantaneous, nonspinning freely-falling equilibrium construction.
It includes the common metric and the tidal force in the declared discrete
operator.  It is not a full helical irrotational velocity-potential solve,
and it must not be described as one.  A circular-orbit condition must be
derived from the measured relative group acceleration, not obtained by tuning
`vfac` until a trajectory looks circular.

The relaxed scalar state is therefore admitted only as a breathing-ID
experiment. Production equivalence still requires a post-boost common
vector-sector replay on the actual evolution RHS and the orientation/grid-
phase angular-momentum ladder. The receipt names this limitation and never
sets an angular-momentum certification flag from the scalar relaxer.

The self-bound surface correction, adaptive shear-limited artificial viscosity,
and distributed radiation reaction are separate operators.  They must each
remain independently selectable so an apparent improvement cannot come from a
cancellation between unrelated errors.

## Minimum admission tests

- manufactured nonlinear relaxation and transactional rollback;
- canonical-force/coordinate-acceleration Jacobian finite difference;
- baryon-mass and group-label bit identity;
- translation, 3-D rotation, and A/B-label covariance;
- isolated-star common-grid hold with raw radial force residual and radius;
- binary orientation and grid-phase ladders;
- no-AV/no-RR reaction-off raw canonical `J`, including orbit/spin split;
- at least two consecutive fresh-metric residual passes before evolution.

The two focused test harnesses live in `src/tests/` and include the production
headers through `-I src`. `build_xcfc_tests.ps1` builds them together with the
other harnesses; the direct commands are:

```powershell
g++ -O3 -march=native -std=c++17 -Wall -Wextra -Wpedantic -I src `
  -o xcfc_binary_relax_test.exe `
  src\tests\xcfc_binary_relax_test.cpp src\xcfc_binary_relax.cpp
.\xcfc_binary_relax_test.exe

g++ -O3 -march=native -fopenmp -static -std=c++17 -Wall -Wextra -I src `
  -o xcfc_binary_id_test.exe `
  src\tests\xcfc_binary_id_test.cpp src\xcfc_binary_id.cpp `
  src\xcfc_binary_relax.cpp src\xcfc_id.cpp src\xcfc_surface.cpp `
  src\xcfc_tov.cpp src\xcfc_prim.cpp src\xcfc.cpp
.\xcfc_binary_id_test.exe
```

## The analytic preconditioner: `--bin-eq-rescale`

The FIRE relaxation above rolled back because the displacement it was asked to
discover step by step is not a small perturbation: it is a bulk conformal
contraction.  A command-line relaxation test shows it (initial constrained
defect coherently radial-inward at 58% of the force scale, displacement bound
tripped at 1.5 smoothing lengths while the residual had plateaued 10x above
its gate).
That contraction has a closed form, and `--bin-eq-rescale` applies it at
import instead of asking a general-purpose relaxer to find it.

Mechanism.  Proper length in CFC is `psi^2 dx`.  If the common metric lifts a
star's conformal factor by a ratio `q`, the star's equilibrium coordinate
representation contracts by `q^2`; equivalently, `D*` is a kernel sum over
fixed masses, so a coordinate contraction `g` scales every `D*` by `g^-3`, and
`rho = D*/(psi^6 W)` is restored when the per-star mass-weighted mean of
`ln(rho/rho_iso)` vanishes, `rho_iso` being the SAME particle's recovered
density in the isolated artifact reclosure.  The update is `g = exp(+e/3)`
per iteration about each star's own baryon centroid; the self-psi feedback
only under-relaxes it, so the iteration contracts monotonically (measured
ratio ~0.18 per iteration).  Fail-closed: per-iteration reclose health gates,
an iteration budget, a support-margin recheck, and the unchanged strict
8-pass union closure afterward.  Masses, species, centroids, and the
separation are untouched; there is no tunable.

Measured on the `Mg1p2+Mg1p4` ABPR pair (`n 64`, `Lbox 40`, `sep 18.5`,
receipt keys `binary_eq_rescale_*`): 6 iterations,
contractions 6.9%/5.9%, mean defect `-17.8%/-14.7% -> -3e-5/-5e-5`, tensile
(`P < 0`) baryon-mass fraction `73.9%/52.4% -> 9.6%/5.6%`.  What a single
scalar per star cannot and does not repair, stated and receipted: the
companion-psi dipole `O(3 M_comp R/D^2)` across each star (~8% peak, the
final `ln(rho/rho_iso)` RMS of 2.9%/2.6% is exactly this floor), the
isolated-vs-common-grid discretization difference, and the boost `1/W`
(0.7%/0.5%).  The FIRE relaxation remains available downstream of the
rescale as a residual polisher; the two stay independently selectable.
