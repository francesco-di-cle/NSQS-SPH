# Conservation status and physical formulation, 2026-08-09

This document is the method summary: the conservation formulation of the
XCFC binary evolution and the co-refinement study behind it. The measurements
are dated 2026-08-09.

> **Scope:** `--binary-from-stars` also constructs unequal binaries from two
> star artifacts. The conservation numbers and certification claims in this
> document are equal-mass benchmark evidence and do not certify unequal
> binaries.

The result is deliberately not "we made the ledgers constant." Energy has been
substantially repaired by putting matter and the XCFC constraints at one time
level. Angular momentum has not been made exact: its remaining raw drift is now
measured as a spatial particle/grid torque. The code does not project that
torque away in any physics result.

## 1. Current policy

- The KDK measured in this document is the unprojected, AV-capable
  `conservative` profile (`--kdk-profile conservative`), which at Courant
  `0.125` was the `--binary-superpose` default when the measurements were
  made. `conservative` is a profile name, **not a conservation certificate**.
  A KDK integrator remains necessary for merger work because the midpoint
  oracle does not implement shocks or radiation reaction.
- In the current source, a positive-duration binary hold with no
  `--kdk-profile` resolves different compiled defaults: 8 implicit second-kick
  passes, endpoint staging without exact metric work, endpoint ADM replays,
  artificial viscosity on, and Courant `0.0625` (the full list is in the header
  of `configs/merger.cfg`). That route is also unprojected. The numbers below
  were not measured with it. Courant `0.0625` also applies to a named profile
  unless `--courant` is given.
- `--kdk-profile constrained-midpoint --cm-fixed-dt <dt>` is an explicit,
  fail-closed, pre-contact conservation oracle. It requires a fixed schedule and
  forbids artificial viscosity, radiation reaction, conductivity, XSPH,
  escaper removal, migration modes, and momentum projection. Because the
  binary-hold defaults switch artificial viscosity and escaper removal on, at
  least `--no-bin-av` and `--no-remove-escapers` must be given with it;
  otherwise the run is refused.
- `--kdk-profile projected` and `--experimental-j-projection` select a bounded,
  one-sided endpoint momentum edit. It is not RATTLE. Its zero-linear-power
  witness is not exact finite energy conservation, and it can silently move
  angular momentum between centroid orbit and stellar spin. It is a correction
  experiment only.

Every headline `J` number below is the raw canonical particle quantity

```text
Jz = sum_a m_a (x_a s_y,a - y_a s_x,a),
```

with its centroid-orbital/internal-spin decomposition reported alongside it.
Every headline energy number is the live, full-C1, all-five-source-converged
constraint-volume ADM mass at the two accepted endpoints. No mixed-time live
grid or shell estimate is substituted for it.

## 2. The time-level bug

The old exact-metric-work KDK did not advance one eliminated particle/metric
system. After the drift it solved the XCFC constraints from
`(x_{n+1}, s_{n+1/2}, eps_{n+1/2})`; kick2 then changed `s` and `eps`, but no
constraint solve followed. The accepted cache was therefore

```text
F[x_{n+1}, s_{n+1}, C(x_{n+1}, s_{n+1/2}, eps_{n+1/2})],
```

not the force of the accepted state. This mixed time level is an `O(dt)` global
error and explains why both the ADM loss and the former one-signed `J` defect
scaled approximately linearly when `dt` was halved. Refreshing isolated KDK
stages could reduce the symptom, but could not define a common particle/metric
state.

## 3. Constrained fixed-material midpoint

The diagnostic formulation stores a verified material invariant for each
particle and derives `eps`; it never kicks `eps` independently. Its nonlinear
unknowns are the midpoint position and canonical momentum. For one fixed step,

```text
r_x = 2 (x_m - x_n) - dt w(x_m,s_m,C_m) = 0,
r_s = 2 (s_m - s_n) - dt F(x_m,s_m,C_m) = 0,
x_{n+1} = 2 x_m - x_n,
s_{n+1} = 2 s_m - s_n.
```

The binary-superpose cold ID is normalized once before this map is entered.
Every recovered `u` must lie within 1024 positive-binary64 ULPs of
`u_cold(rho)`; otherwise the run fails closed. If the certificate passes, all
particles are reconstructed transactionally as `Cold, sigma=0`, the primitive
and canonical seed-energy changes are booked, and `x,s,D*,h,Omega` must remain
unchanged. This removes an OpenMP-last-bit thermal/sub-cold tag checkerboard;
it is not an in-loop floor or a momentum edit. `--cm-exact-sign-seed` retains
the former last-bit-sign convention as an explicit negative control.

Every residual evaluation recomputes Grad-H `D*`, `h`, and `Omega`; reconstructs
the fixed material state; transactionally samples full-C1 values **and**
gradients of `alpha`, `psi`, and all three shift components; and outer-iterates
all five XCFC sources to `R_src <= 1e-9`. Any smoothing-length clamp, failed
`h-D*` closure, material root failure, C1 fallback, source failure, or schedule
violation refuses the step without a partial commit. The accepted endpoint is
closed independently with the same operator and supplies the authoritative
volume ADM value.

For the bilinear particle angular momentum the implementation checks the exact
finite identity

```text
Delta Jz = dt Tz(mid)
         + sum_a m_a [(x_m x r_s)_z + (r_x x s_m)_z].
```

The last term is the nonlinear-solve residual contribution. Its closure at
about `2e-14` is the key diagnostic: once it is small, raw `Delta Jz` is the
torque of the selected semidiscrete spatial operator, not a hidden time-step or
ledger error. A copied `+dt/-dt` shadow verifies reversibility of `x,s` to the
solver tolerance. This supports a fixed-step time-symmetric `x,s` map; it does
**not** establish symplecticity, a discrete action, self-adjointness of every
cache, or exact ADM conservation.

## 4. Validated evidence

All percentages in this table are fractions extrapolated to one initial orbital
period. The matched comparison uses `n=48`, about 1000 particles per star,
`t=6`, RR off, and identical initial data.

| run | raw `Delta J/J` per orbit | authoritative `Delta M_ADM/M` per orbit | ADM loss / `|E_orb|` per orbit | thermal result |
|---|---:|---:|---:|---|
| unprojected `conservative` KDK | `-0.496%` | `-0.284%` | `23.74%` | `u_th: -1.1e-17 -> -9.42e-5` |
| constrained midpoint, `dt=0.25` | `-0.116%` | `-0.01644%` | `1.374%` | fixed at roundoff |

The orbital-energy column converts the absolute ADM change using the initial
equal-mass Newtonian scale `|E_orb|=M_star^2/(2a)=0.02707296`, with
`M_star=1.13995699` and `a=24`. It is therefore a useful statement of the
size of the numerical leak relative to the orbit, not a second independent
energy diagnostic. Because this benchmark launches with `binary_vfac=0.8`, it
is a standardized circular-orbit reference rather than the exact Newtonian
mechanical energy of the launched state. Normalizing by the potential-energy
scale `M_star^2/a` instead would make every percentage in that column half as
large; that convention is the source of the earlier roughly `12%` estimate.

The endpoint `J` error is 4.3 times smaller in the midpoint arm, but this is
partly cancellation: its maximum transient `|Delta J/J|` is slightly larger
than the KDK endpoint scale. It is not evidence of exact or bounded angular
momentum.

At the same resolution and final time, the fixed-step ladder is

| `dt` | raw `Delta J/J` per orbit | ADM drift per orbit |
|---:|---:|---:|
| `0.5` | `-0.11451%` | `-0.016430%` |
| `0.25` | `-0.11567%` | `-0.016443%` |
| `0.125` | `-0.11684%` | `-0.016462%` |

The near-identical values are a fixed-resolution spatial floor, not a measured
second-order temporal regime. Halving `dt` further at this resolution does not
buy conservation.

The longer `n=48`, `dt=0.25`, `t=20` control is decisive. ADM remains small at
`-0.02306%` per orbit, but raw `J` crosses its early positive excursion and ends
at `-1.242%` per orbit. Its Noether closure is `2.13e-14`, so the late secular
tail is a real semidiscrete torque. About 72.5% of the total loss is centroid
orbital and 27.5% internal spin; no projection wrote that split. The stars still
swell by about 5% in central density and the separation falls by `0.3075%`.
Thus the energy repair does not solve the inspiral or swelling problems.

## 5. What remains spatial

Changing only the grid from `n=48` to `n=64` at fixed particles improves ADM
from `-0.01644%` to `-0.00401%` per orbit, but worsens raw `J` to `-0.905%` per
orbit and shifts the initial discrete `J` by about 1.1%. This is not a continuum
sequence. A same-cell-size box control (`n=64`, `L=80`) instead gives ADM
`-0.02075%` and raw endpoint `J` `-0.427%` per orbit. Boundary size, grid
spacing, particle realization, and particle/grid phase must therefore be
co-refined rather than interpreted one at a time.

The co-refined arm (`n=64`, 2403 particles/star, `dt=0.25`) gives ADM
`-0.00502%` per orbit, 3.27 times smaller than the `n=48` value,
equivalent to `0.419%` of the initial `|E_orb|` per orbit, while raw `J` is
`-0.494%` per orbit with all 24 increments negative. Its
finite Noether identity closes to `2.09e-14`; no root, source, cache, C1,
smoothing-length, or material gate fails. Co-refinement therefore strengthens
the evidence that ADM is spatially converging, but it does **not** make the
particle/grid torque converge monotonically. The core-density drops improve to
about 0.49%/0.47%, another indication that swelling and energy respond to
spatial resolution differently from total `J`.

The structural reason exact `J` is unavailable is known. Each particle's
normalized deposit preserves its zeroth moment, but not the first moment; the
force gather is not the variational transpose of that normalized deposit; and
the Cartesian mesh has no continuous rotational symmetry. Implicit midpoint
cannot create a Noether invariant that the spatial discretization does not
possess. A physical fix must change the spatial coupling—for example, a verified
moment-preserving/adjoint particle-mesh action or a rotationally compatible
geometry—and must pass swelling and thermal controls. A total-`J` projection is
not such a fix.

The default-off `--cm-assignment-transpose` arm tests only the gather side. At
matched `n=48,t=6` it reduces the ADM error by 6.54 times and the maximum raw
`J` excursion by 44%, but worsens the endpoint `|Delta J|` by 2.85 times,
makes 22 of 24 increments positive, and increases the two core-density drops
from 0.86%/1.21% to 2.32%/2.43%. It also changes the discrete t=0 equilibrium.
It therefore fails the combined ADM/J/core-density acceptance test and remains
a causal diagnostic. A physical replacement must pair a positive,
first-moment-complete assignment with its differentiated gather through the
nonlinear constraint response.

## 6. Scope and claim boundary

The constrained midpoint profile is an AV/RR-off, equal-mass, pre-contact
oracle. It is not validated through shocks, contact, removal, collapse, or a
merged remnant. The ordinary KDK is still required for those runs and remains
uncertified. The defensible current statement is:

> The mixed-time-level KDK defect has been identified and removed in a
> same-state diagnostic formulation. This reduces the matched ADM drift by a
> factor of about 17 and prevents the spurious thermal-energy loss. The
> remaining raw angular-momentum drift is exposed as a secular spatial
> particle/grid torque and is not projected away. Energy is accurate at the
> few `1e-4`-per-orbit level in the tested pre-contact controls, not exact.

### Runtime and parallel use

The cost is the nested physics solve, not the conservation receipts. The
`n=48,t=6` midpoint run executes 367 all-five-source hierarchy passes; each
pass contains at least ten multigrid Poisson solves. Removing a generic metric
sample that the strict transactional sampler immediately overwrote is exactly
trajectory-neutral (identical one-thread field hash), but its wall-time change
is below noise. Clean one-step tests on the development machine find three
OpenMP threads faster than 1, 6, or 12 at `n=48`, and faster than 6 at `n=64`;
excessive
threads lose to barrier/cache overhead. Use three threads for these small-grid
controls and parallelize independent Courant/grid/orientation arms as separate
processes. Do not weaken `R_src` or midpoint tolerances merely to make a run
faster without a fresh ADM/Noether validation.

## Archived measurements (historical evidence)

Sections 1–6 are the current statement. They were preceded by studies of the
legacy, synchronized, endpoint-replay and momentum-projection KDK. The main
measured results of those studies are given below. References elsewhere in
the repository to archived material in this document mean this section. These
numbers are historical evidence, not current acceptance policy. Where they
differ from Sections 1–6, Sections 1–6 hold.

### Diagnostic keys

The binary-hold JSON receipt reports the canonical total `J` and its
centroid-orbital/internal-spin split at the first and last sample
(`hold_J_total_canonical_sample_t0/_end`, `hold_J_orb_t0/_end`,
`hold_J_spin_A_t0/_end`, `hold_J_spin_B_t0/_end`), the closure of that split
(`hold_J_orbital_spin_split_residual_abs_max`), and the matching time series
(`hold_ts_J_total_canonical`, `hold_ts_J_orb`, `hold_ts_J_spin_A`,
`hold_ts_J_spin_B`). They are emitted whether or not the projection is
selected.

When the projection is selected, the receipt puts the pre-projection operator
defect beside the applied edit and splits the edit into each star's net
canonical impulse, centroid-orbital `dJ`, and internal-spin `dJ`.
`hold_J_projection_linear_power_abs_max` is `|sum m w . delta_s|`: zero first
variation in the nonsingular branch, **not** exact finite Hamiltonian or
ADM-energy preservation. In a one-step A/B, of a `-3.9590e-9` correction,
`-1.9795e-9` entered each star's internal spin while the combined
centroid-orbital edit was only `2.2e-17`. The weighting choice can therefore
write directly into the orbit-to-spin observable even while total `Jz`, net
impulse, and linear power close to roundoff.

### KDK profiles and the two legacy time-level defects

The `legacy` KDK has two time-level defects.

1. After the drift, the metric sources are deposited at the new positions from
   primitives and particle metric samples left over from before the drift. The
   elliptic source is therefore a mixed-time state.
2. The explicit second kick uses `F(x_{n+1}, s_{n+1/2})` and leaves that force
   in the cache. The next first kick reuses it as though it were
   `F(x_{n+1}, s_{n+1})`. For the rigid-shift subsystem the persistent cache
   advances by forward Euler, not leapfrog.

`--kdk-profile` selects each repair separately. `source` refreshes the metric
sources after the drift (the same switch as `--refresh-metric-sources`),
`force` refreshes the endpoint force after the explicit second kick
(`--refresh-endpoint-force`), and `both` does both. `synchronized` combines the
source refresh with a midpoint-sampled shift drift and three implicit
second-kick passes. `conservative` adds exact material metric work and the
endpoint ADM replay to `synchronized`, and `projected` adds the endpoint
momentum edit to `conservative`. A profile cannot be combined with
`--legacy-kdk` or with the individual correction flags.

A rigid 0/45/90-degree rotation of the same binary changed the same-state
torque of the synchronized KDK by `+31.9%` at 45 degrees and returned it at 90
degrees. That fourfold signature is a Cartesian particle/grid torque:
normalized deposition and force interpolation are not a discrete adjoint pair.

The factorial, J-attribution and synchronized Courant tables below use one
configuration:

```text
rhoc=0.0008, separation=24, bin-vfac=0.8
n=48, L=60, N_target=1000/star, N_realized=1049/star
C1-all gradients, artificial viscosity on, metric every step
t_end=6, RR off, no matter outside the box
```

### Factorial at Courant 0.25

Each run takes 10 accepted steps. `Delta M_V/M_V` and `Delta M_S/M_S` are the
constraint-volume and spherical-shell **stage-mass** changes. In these runs the
closing grid is the last constrained state after the drift and before the
second kick, not the accepted endpoint, so these two columns are not endpoint
energy drifts.

| profile | changed operator | `Delta J/J0` | max `|Delta J/J0|` | step signs | `Delta M_V/M_V` | `Delta M_S/M_S` | `Delta sep/sep0` |
|---|---|---:|---:|---:|---:|---:|---:|
| `legacy` | legacy state | +6.004469e-4 | 6.004469e-4 | 10+/0- | -2.797747e-5 | -2.529046e-5 | -1.444964e-4 |
| `source` | source refresh only | +2.045924e-4 | 2.194298e-4 | 8+/2- | -3.656683e-5 | -3.388368e-5 | -1.447510e-4 |
| `force` | explicit endpoint-force refresh only | +4.852676e-4 | 4.852676e-4 | 10+/0- | -2.799219e-5 | -2.530205e-5 | -1.445980e-4 |
| `both` | both explicit refreshes | +8.710540e-5 | 1.383052e-4 | 6+/4- | -3.648504e-5 | -3.379865e-5 | -1.448499e-4 |
| `synchronized` | source refresh + midpoint shift + 3 implicit second-kick passes | -4.675631e-5 | 5.450744e-5 | 5+/5- | -3.625666e-5 | -3.357401e-5 | -1.495938e-4 |

With the signed `legacy` endpoint as the denominator, the remaining magnitudes
are 34.07% for `source`, 80.82% for `force`, 14.51% for `both`, and 7.79% for
`synchronized`. The last number is partly cancellation: that run crosses zero
and its channel magnitudes are much larger than its signed sum. The separation
barely responds to either individual refresh, so these data identify the two
defects but not the force that drives the inspiral.

### J-attribution channels

These are signed `Delta J` contributions of the same five runs, not divided by
`J0`. `alpha`, `psi`, `beta` and `drift` are the receipt channels
`jdec_alpha_grad_sum`, `jdec_psi_grad_sum`, `jdec_beta_grad_sum` and
`jdec_drift_sum`. `scalar = alpha + psi` and `shift = beta + drift`.

| profile | alpha | psi | beta | drift | scalar | shift | signed total |
|---|---:|---:|---:|---:|---:|---:|---:|
| `legacy` | +1.651383e-3 | +4.269950e-4 | -8.478895e-5 | +7.579715e-4 | +2.078378e-3 | +6.731826e-4 | +2.751561e-3 |
| `source` | -5.378190e-5 | +3.208827e-4 | -8.749815e-5 | +7.579463e-4 | +2.671008e-4 | +6.704482e-4 | +9.375490e-4 |
| `force` | +1.421455e-3 | +1.471405e-4 | -1.030959e-4 | +7.582489e-4 | +1.568596e-3 | +6.551530e-4 | +2.223749e-3 |
| `both` | -2.893873e-4 | +3.613219e-5 | -1.058083e-4 | +7.582257e-4 | -2.532551e-4 | +6.524174e-4 | +3.991623e-4 |
| `synchronized` | -5.478378e-4 | -2.784483e-4 | -1.256244e-4 | +7.376484e-4 | -8.262861e-4 | +6.120241e-4 | -2.142618e-4 |

Pair torque (`jdec_pair_sum`) is at roundoff in every row. The `synchronized`
run has a sum of absolute per-step total increments of `7.138248e-4`, so its
small signed endpoint is a cancellation between the remaining scalar loss and
the shift/drift gain.

### Courant ladder, `synchronized` profile

These are fixed-final-time runs. The finest run has 39 rather than 40 steps
because the last step is clipped to land at `t=6`. The two stage-change columns
carry the same caveat as in the factorial table.

| Courant | steps | mean `dt` | `Delta J/J0` | max `|Delta J/J0|` | step signs | volume stage change | spherical stage change | `Delta sep/sep0` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | 10 | 0.600000 | -4.675631e-5 | 5.450744e-5 | 5+/5- | -3.625666e-5 | -3.357401e-5 | -1.495938e-4 |
| 0.125 | 20 | 0.300000 | -3.077966e-5 | 6.539307e-5 | 11+/9- | -7.593837e-6 | -4.860355e-6 | -2.201345e-4 |
| 0.0625 | 39 | 0.153846 | -2.129388e-5 | 7.126175e-5 | 23+/16- | +6.934887e-6 | +9.693129e-6 | -2.574330e-4 |

1. Endpoint `J` is oscillatory. Its signed final magnitude falls, but the
   maximum excursion grows. Successive endpoint differences have ratio 1.684;
   this is not evidence of second order, and the signed final cancellation is
   not an adequate norm.
2. Volume and spherical stage-mass successive differences both have ratio
   1.973, a nearly first-order **stage trend**, and both cross through zero.
   Because neither endpoint is a full-step constrained state, this is not an
   ADM conservation order or a continuum energy result.
3. The separation change becomes more negative as the timestep is reduced:
   `-1.50e-4 -> -2.20e-4 -> -2.57e-4`. The synchronized repair does not remove
   the short-time inspiral.

### Courant ladder, `projected` profile

Matched `n=48`, `N_target=1000/star`, `t=6`, RR-off results with the
experimental projection selected. Here the ADM column is the endpoint replay,
not a stage mass.

| Courant | steps | max `|Delta J/J0|` | endpoint replay `Delta M_ADM/M` | per-orbit ADM extrapolation |
|---:|---:|---:|---:|---:|
| 0.25 | 10 | `1.11e-15` | `-3.60376e-5` | `-2.9386e-3` |
| 0.125 | 20 | `8.88e-16` | `-7.62561e-6` | `-6.2181e-4` |
| 0.0625 | 39 | `9.99e-16` | `+6.98285e-6` | `+5.6940e-4` |

The roundoff-level `J` column is the result of the momentum edit, not a
conservation result (Section 1). The two successive ADM differences have ratio
`1.9449`: a remaining first-order time bias crosses a fixed-resolution
intercept of about `+2.12e-5` over this window. This is therefore not
machine-precision energy conservation, and halving the Courant number from
`0.125` to `0.0625` changes the sign of the error but hardly its size at this
resolution.
