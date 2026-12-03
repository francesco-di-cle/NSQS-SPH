// =============================================================================
// xcfc_evolve — ROADMAP #8, STAGE B2 (evolution):  a MINIMAL RELATIVISTIC SPH
// EVOLVER living entirely inside the xcfc validation harness.
//
// Per the stage-B2 architectural decision this is SELF-CONTAINED: its own
// neighbour grid, its own pair sums, its own KDK integrator.  It does NOT
// refactor src/main.cpp; how the two merge is stage C's problem.  The pieces it
// DOES reuse are the ones already validated in this harness:
//   xcfc.{hpp,cpp}      geometric multigrid for the flat scalar Laplacian
//   xcfc_tov.{hpp,cpp}  TOV reference, kernel deposition, the two XCFC scalar
//                       solves, grad + trilinear interpolation
//   xcfc_id.{hpp,cpp}   RelParticles, sph_density (h + rho* + Omega), kW/kdW
//   xcfc_prim.{hpp,cpp} conserved -> primitive inversion
//
// =============================================================================
// 1.  THE FORMULATION, AND WHAT IT ASSUMES
// =============================================================================
// Lagrangian GR-SPH in the 3+1 / Valencia variables, of the kind derived by
// Monaghan & Price (2001) and used in relativistic form by Rosswog (2010) and
// Liptai & Price (2019, MNRAS 485, 819).  Metric:
//
//     ds^2 = -alpha^2 dt^2
//            + psi^4 delta_ij (dx^i + beta^i dt)(dx^j + beta^j dt) .
//
// Eulerian (normal-observer) 3-velocity v^i, Lorentz factor
// W = 1/sqrt(1 - psi^4 v^k v^k); the COORDINATE velocity is
//
//     w^i = dx^i/dt = alpha v^i - beta^i .
//
// Densitised conserved variables (multiplied by sqrt(gamma) = psi^6):
//
//     D*   = psi^6 rho W                     (conserved rest-mass density)
//     S*_i = psi^6 rho h W^2 v_i             (v_i = psi^4 v^i, COVARIANT)
//     tau* = psi^6 (rho h W^2 - P) - D*
//     E*   = tau* + D* ,     S* = psi^6 (rho h W^2 v^k v_k + 3P)
//
// PARTICLE VARIABLES.  Each particle carries a fixed rest mass m_a = nu_a and
//
//     x^i_a                      position (flat coordinate)
//     s_{i,a} = h u_i = S*_i/D*  canonical momentum per unit rest mass
//     eps_a   = alpha (tau*/D* + 1) - beta^i s_i
//             = alpha (h W - P/(rho W)) - beta^i s_i       canonical energy
//
// D* is NEVER evolved: it is the kernel sum
//
//     D*_a = sum_b m_b W(|x_a - x_b|, h_a) ,
//
// which is exactly stage B1's deposited N* and exactly stage B2-ID's D.  So the
// continuity equation is satisfied identically and total rest mass is conserved
// to machine precision by construction.
//
// EQUATIONS OF MOTION (derived in full; the static limit is checked against
// xcfc_id.hpp's independently-derived hydrostatic balance, and the continuum
// limit against the TOV equation):
//
//   dx^i_a/dt = w^i_a = alpha_a v^i_a - beta^i_a
//
//   ds_{i,a}/dt = - sum_b m_b [ A_a d_i W_ab(h_a) + A_b d_i W_ab(h_b)
//                               + Pi_ab d_i Wbar_ab ]
//                 - [(eps_a + beta^j s_j)/alpha_a] d_i alpha
//                 + 2 alpha_a (S*/D*)_a d_i psi_a / psi_a
//                 + s_{j,a} d_i beta^j_a
//
//   deps_a/dt   = - sum_b m_b [ A_a (w_b . e) dW_ab(h_a)/dr
//                             + A_b (w_a . e) dW_ab(h_b)/dr
//                             + Pi_ab ((w_a+w_b)/2 . e) dWbar_ab/dr ]
//
//   with   A = Q / (Omega D*^2) ,   Q = sqrt(-g) P = alpha psi^6 P ,
//          (S*/D*) = s_k v^k + 3P/(rho W) ,   e = (x_a - x_b)/|x_a - x_b| ,
//          Omega_a = 1 + (h_a/(3 D*_a)) sum_b m_b dW_ab(h_a)/dh  (grad-h term).
//
// THE sqrt(-g) IN Q IS NOT OPTIONAL — drop it and the psi terms in the metric
// force stop cancelling against the pressure gradient (stage B2-ID finding).
//
// WHY eps AND NOT tau.  For a STATIONARY metric the exactly conserved quantity
// is sum_a m_a eps_a: eps = -(h u_t + P/(rho u^t)) is the Killing energy per
// unit rest mass, and its evolution equation reduces to the single divergence
// deps/dt = -(1/D*) d_i (Q w^i) with NO metric source term at all.  The pair
// discretisation above is manifestly antisymmetric, so
//     sum_a m_a deps_a/dt = 0   EXACTLY, in floating point, pair by pair.
// That gives the evolution a hard, checkable conservation law (used as a code
// test below) that the tau formulation does not have.  In the Newtonian limit
// eps -> 1 + u + v^2/2 and the equations reduce term by term to SPEC Sec. 4.
//
// eps WITH A SHIFT (F11, settled in docs/F11_CROSS_REVIEW.md; do not re-derive).
// The property above belongs to the TRUE Killing energy -(h u_t + P/(rho u^t)),
// not to the beta = 0 expression alpha(hW - P/(rho W)); the two merely COINCIDE
// at beta = 0.  With u_t = -W(alpha - beta_i v^i) the Killing energy is
//
//     eps = alpha (h W - P/(rho W))  -  beta^i s_i                        (E)
//
// and the three forms -- (E), the u_t form, and [alpha(tau* + D*) - beta^i S*_i]
// / D* -- are identical.  Keeping the beta = 0 expression and bolting beta
// source terms onto its evolution equation would demote the eps budget from
// "closes exactly for a stationary metric" to "always sourced", i.e. destroy
// the instrument the variable was chosen for.  THE REDEFINITION PRESERVES IT.
// There is no competing option worth costing.
//   s_i IS UNTOUCHED.  u_i = W psi^4 v^i is SHIFT-INDEPENDENT (the beta_i terms
// cancel exactly in g_{i mu} u^mu), so s_i = h u_i carries no beta and only the
// ENERGY variable moves.  This is load-bearing: it is why (E) is a one-line
// correction and not a reformulation.  The momentum equation does gain a source
// + s_j d_i beta^j (gradient index free, contraction on the SECOND index of
// d_i beta^j, matching d_i alpha).
//   beta -> 0 BIT-IDENTITY.  Every consumer of (E) is gated on the vector-sector
// FLAG, never on beta being numerically zero: with the sector off the code does
// not evaluate beta^i s_i at all, so the flag-off path is the original
// expression character for character.  IEEE would in fact forgive "x - 0.0",
// but a branch that is never taken needs no forgiveness, and the identity is
// then provable by reading the source rather than by trusting a rounding rule.
//   RECEIPTS book the REDEFINED eps -- "energy at infinity carried off" is (E)
// by construction, since beta -> 0 asymptotically.  Eps_removed_code_tot
// carries the old beta = 0 expression alongside for ONE release, so the L3
// archive's ADM-vs-receipts consistency check stays comparable.
//
// =============================================================================
// 2.  WHAT IS DELIBERATELY MISSING — READ THIS BEFORE TRUSTING A NUMBER
// =============================================================================
// (a) THE VECTOR SECTOR IS OPTIONAL AT THE LIBRARY/API LEVEL.  The supported
//     artifact-binary merger selector and configs/merger.cfg require it; older
//     scalar-only paths remain for controlled regression and validation.  With
//     vector_sector on, the
//     feed-forward X^i -> hatA^ij -> psi -> alpha psi -> beta^i hierarchy,
//     hatA^2 scalar sources, w^i transport, and +s_j d_i beta^j momentum source
//     are wired.  The reviewed d_t(metric) source includes -s_i d_t beta^i in
//     both its impulsive and time-interpolated forms; warm/imported beta is
//     paired with canonical eps before the first recovery, and every initial
//     inner-pass synchronization precedes eps_0 without entering the source
//     ledger.  Derivation and implementation pins:
//     docs/L4_DT_BETA_DERIVATION.md.  Nonzero beta is therefore part of the
//     standard merger model, while the beta=0 formulation remains a useful
//     scalar/regression control.  Scientific certification of a particular
//     run still depends on its route-matched convergence and conservation
//     evidence; that limitation is not a reason to mislabel the connected
//     vector implementation as absent.
// (b) NO ATMOSPHERE.  SPH needs none: vacuum is the absence of particles.  The
//     primitive-recovery atmosphere floor (PrimPolicy::rho_atm) exists only as a
//     backstop and firing it is reported as a failure.
// (c) THE METRIC IS FROZEN BETWEEN SOLVES (that is the point of XCFC's
//     amortisation).  The default d_t(metric) source books the alpha/psi change
//     impulsively at each solve.  EvoParams::metric_time_interp (default off)
//     instead linearly interpolates/extrapolates the two most recent solves and
//     spreads that source over the intervening steps.  Both routes include the
//     contravariant-shift term and resample beta/dbeta independently of whether
//     source charging is enabled; see item (a).
// =============================================================================
#ifndef XCFC_EVOLVE_HPP
#define XCFC_EVOLVE_HPP

#include "xcfc_id.hpp"
#include "xcfc_prim.hpp"
#include "xcfc_combustion.hpp"
#include <vector>
#include <cstddef>
#include <string>
#include <array>
#include <limits>

namespace xcfc {

// --------------------------------------------------------------------- params
// Explicit t=0 translational-data convention.  Selection is by this enum, not
// by testing the numerical target: ConstantW with U=(0,0,0) deliberately runs
// the new fixed-point path, while None remains the legacy initializer.
// RigidRotation (V3, BU-star oracle comparison) is the ConstantW sibling with
// the PER-PARTICLE target w^i(x_a) = (Omega x r)_a = (-Om y_a, +Om x_a, 0);
// it is TERMINAL: evolve() returns after the converged hierarchy, before any
// time stepping (stop_reason "bu_rot_init_complete") -- UNLESS
// EvoParams::rot_hold (V4) is set, in which case the converged state falls
// through into the standard KDK loop and holds to t_end.
// BinaryConstantW (BINARY SUPERPOSITION ID, 2026-08) is the third sibling:
// PIECEWISE-CONSTANT target on the two contiguous particle groups
//     U^i(a) = binary_wA  for a <  binary_nA   (star A)
//            = binary_wB  for a >= binary_nA   (star B),
// the per-star tangential quasi-circular drift of a binary realized as TWO
// same-EOS TOV stars on ONE grid (legacy equal-copy or artifact-built unequal
// M/R/N).  Same fixed
// point (one metric, combined deposits, RAW-defect scoring, two-consecutive-
// pass rule, bit-identity post-conditions).  TERMINAL with stop_reason
// "binary_superpose_init_complete" unless EvoParams::binary_hold lifts the
// return into the standard KDK loop (the registered live KDK route).
// BinaryConstantEulerian is the causal mixed/cohesive sibling.  The existing
// binary_wA/B fields denote constant orthonormal Eulerian three-velocity
// components vhat=psi^2 v, not coordinate transport velocity.  Thus
// v=vhat/psi^2 and w=alpha v-beta are rebuilt after every metric update.  A
// target with |vhat|>=1 (or above the primitive-recovery W ceiling) is refused;
// it is never clipped.  BinaryConstantW remains unchanged for regression.
enum class EvoInitDriftMode { None = 0, ConstantW = 1, RigidRotation = 2,
                              BinaryConstantW = 3,
                              BinaryConstantEulerian = 4 };

struct EvoParams {
    // --- metric update
    int    metric_every = 10;     // k: re-solve psi, alpha psi every k steps
    int    metric_inner = 1;      // deposit/solve passes per update (E* depends
                                  // on alpha through eps, so >1 self-consistent)
    bool   cowling      = false;  // freeze the metric at its t=0 value
    // ISOLATION SWITCH.  Replace the grid metric entirely by the ANALYTIC TOV
    // reference psi(rbar), alpha(rbar) and their exact radial derivatives,
    // evaluated at each particle every step.  No deposition, no solve, no
    // trilinear interpolation.  This is the Cowling approximation in its
    // textbook form (exact equilibrium metric held fixed) and it isolates the
    // SPH hydro sector from everything the grid does.  NOT a test of XCFC.
    bool   exact_metric = false;
    // FROZEN-FIELD RESAMPLE (L3 drift isolation, diagnostic only).  Keep the
    // t = 0 GRID fields (psi, alpha and their grid-CD gradients) for the whole
    // run, but re-interpolate them at the CURRENT particle positions at the
    // metric cadence, exactly as a dynamic run would.  Splits --cowling (which
    // freezes the VALUES a particle carries, so a moving particle keeps its
    // birth metric forever) from the full dynamic cycle:
    //   cowling      : no solve, no resample
    //   freeze_field : no solve,    resample      <- THIS
    //   dynamic      :    solve,    resample
    // The d_t(metric) source of a frozen field is identically zero, so
    // dEps_metric_src stays 0 and sum m eps is conserved by the flux alone.
    bool   freeze_field = false;
    // CONSISTENT GRADIENTS (L3 drift isolation, diagnostic only).  Take the
    // metric gradients at particles as the EXACT gradient of the trilinear
    // interpolant (trilerp_grad) instead of trilerp'ed grid central
    // differences.  The exact-of-interpolant field is curl-free BY
    // CONSTRUCTION with respect to the sampled potential: its line integral
    // between two points equals the difference of the trilerped values.  The
    // CD+trilerp gradient does not have that property; the mismatch is
    // invisible for closed (oscillatory) paths but accumulates along the
    // monotone traversal of the migration test and lands in u at recovery.
    bool   consistent_grad = false;
    // TIME-CENTERED ENERGY-FLUX VELOCITY (candidate fix for the residual O(dt)
    // drift, default OFF; gate it exactly like consistent_grad was gated).
    // KDK evaluates the energy flux with w(s^{n+1/2}) at both trapezoid
    // endpoints, i.e. the velocity argument LAGS its position by dt/2; the
    // per-step error is O(dt^2) x d(flux)/dv . a, a global O(dt) misbooking of
    // the kinetic/internal split that does not cancel on a monotone
    // (accelerating) migration path.  With this flag the ENERGY bracket only
    // uses the causal extrapolation  w~ = 1.5 w(s^{n+1/2}) - 0.5 w(s^{n-1/2})
    // ~= w^{n+1}; momentum flux, AV switch and drift velocities are untouched,
    // and the bracket stays exactly antisymmetric (sum m eps still conserved
    // to machine precision for ANY velocity argument).  The t = 0 force
    // evaluation has no history and runs uncentered; step 1 extrapolates from
    // w(t=0) in place of w(s^{-1/2}) — a single-step O(dt^2) transient.
    // MEASURED (FB_KFc_center_* vs FB_KFc_*): removes ~1/3 of the dt-linear
    // coefficient of the frozen-field u_th dip, ~20% of the migration
    // residual.  The velocity is only ONE lagged factor in the bracket.
    bool   eps_flux_centered = false;
    // Companion probe: also time-center the COEFFICIENT A = alpha psi^6 P /
    // (Omega D*^2) in the ENERGY bracket only (momentum flux keeps the
    // half-step A, so the dynamics are untouched and the bracket stays
    // exactly antisymmetric).  Same extrapolation and same first-step
    // fallback as eps_flux_centered.  Orthogonal flag so the two lag sources
    // can be measured factorially.
    bool   eps_coeff_centered = false;
    // TIME-INTERPOLATED METRIC BETWEEN SOLVES (the standard CFC production
    // trick: CoCoNuT, Oechslin & Bauswein).  Default OFF; gated exactly like
    // consistent_grad.  At metric_every k > 1 the metric a particle carries
    // is a STAIRCASE: frozen for k steps, impulsive jump at the solve.  The
    // d_t(metric) energy source is booked the same way — the whole
    // interval's change lands at one instant — an O((k dt)^2)-per-solve,
    // O(k dt)-global error, and the field jump is the diagnosed rho_c
    // sawtooth at the metric cadence.  With this flag the grid fields of
    // the TWO most recent solves are kept and every step resamples psi,
    // alpha, beta^i and their gradients (respecting consistent_grad) from their
    // linear time blend at the particle's CURRENT position,
    //     f(t) = f_now + (t - t_now)/(t_now - t_prev) (f_now - f_prev),
    // which past t_now is forward EXTRAPOLATION — that is the standard
    // scheme.  The energy source becomes a per-step ramp: the change of the
    // blended field at fixed coordinate over [t, t+dt], charged with the
    // same coefficients as the impulsive block; consecutive step windows
    // tile the run exactly (see the step loop), so the eps-budget identity
    // keeps closing to machine precision (the loop accumulates exactly what
    // it applies).  Until the first in-loop solve there is no pair and
    // behaviour is bit-identical to flag-off.  At k = 1 the ramp equals the
    // impulsive source shifted one interval back (backward instead of
    // forward difference) — same truncation order.  Cost: two extra
    // trilerps per retained field per particle per step (O(N), negligible vs a
    // solve).  Scalar+vector history is 5 ncell fields (~283 MB at n=192^3)
    // with consistent gradients; CD mode retains 15 more gradient fields for
    // 20 total (~1.132 GB).
    bool   metric_time_interp = false;
    // ADAPTIVE METRIC CADENCE (OPEN_PROBLEMS work-queue item 4, owner-approved
    // 2026-07-29; default OFF; gated exactly like consistent_grad — flag off
    // is bit-neutral, no FP operation added, removed or reordered).  The
    // measured design requirement (two fixed-k interpolation tests):
    // FIXED-k metric extrapolation is REFUTED at field turning points — both
    // interp arms died on the repair-energy guard exactly at the bounce of
    // the deep expansion, earlier at larger k — so the cadence must be
    // ADAPTIVE, k -> 1 near field extrema, long intervals only in
    // monotone/quiet phases.  Consequently this mode deliberately does NOT
    // reintroduce metric_time_interp: between solves the fields are HELD
    // (the ordinary metric_every k > 1 staircase semantics above) and the
    // d_t(metric) energy source is booked impulsively at each solve by the
    // EXISTING metric_update seam — no new energy bookkeeping of any kind,
    // the eps-budget identity keeps closing because the loop still
    // accumulates exactly what it applies (L4_DT_BETA_DERIVATION.md pin 7).
    // The refused interp composition is a fail-closed gate, not a comment.
    //
    // CONTROLLER (deterministic: serial index-order reductions, no wall-clock
    // or thread-count inputs; every decision lands in the receipt):
    //   * at every in-loop solve, measure the field change over the
    //     just-completed interval as the Eulerian delta at the CURRENT
    //     particle positions (old grid trilerped at x_now vs the fresh
    //     post-solve samples — the same difference the impulsive source
    //     uses): max and rms, pointwise RELATIVE for psi and alpha,
    //     ABSOLUTE in units of c for (vector sector) beta — beta enters
    //     w = alpha v - beta next to alpha v, so a 1e-4 beta delta perturbs
    //     the dynamics like a 1e-4 alpha delta, which is what one shared
    //     tolerance means (normalizing by the small |beta| scale instead
    //     was measured to inflate the channel ~100x on the n=48 smoke and
    //     rejected);
    //   * choose the next interval k in [1, metric_adaptive_kmax] so the
    //     PREDICTED per-interval change stays under metric_adaptive_tol,
    //     assuming the measured per-step rate persists (k = floor(tol /
    //     rate)); growth is clamped to at most 2x the realized interval per
    //     solve so one quiet measurement cannot open the cadence at once;
    //   * matter-motion guard (conjunctive): a running upper bound on any
    //     particle's path length since the last solve (sum of dt max|w|)
    //     exceeding metric_adaptive_disp_cells grid cells forces an EARLY
    //     solve regardless of the schedule;
    //   * turning-point rule (the measured requirement above): a SIGN CHANGE
    //     of the per-solve central-psi increment d psi_c forces k = 1;
    //   * fail-closed post-hoc check: a measured per-interval change above
    //     2x tol forces k = 1 for the next interval and — when the
    //     controller had actually OPENED the interval (k > 1; at k = 1
    //     there is no prediction to fail and no finer cadence exists, and
    //     counting there would abort the k=1 reference configuration on
    //     merely fast physics) — is COUNTED; once the count exceeds
    //     metric_adaptive_viol_frac of the measured solves (after
    //     metric_adaptive_viol_min_solves solves) the run aborts with the
    //     distinct stop_reason "metric_adaptive_overrun" rather than keep
    //     integrating outside its own tolerance.  Over-tol deltas at k = 1
    //     still land in the per-solve ledger and the delta_ctrl_max
    //     summary either way.
    // Cost: the controller adds ~5 serial trilerps per particle per solve
    // (O(N), small against a hierarchy solve).  Mean k would map closely to
    // metric-cost speedup when solves dominate, but the failed V4 experiment
    // stayed near k=1 and demonstrated no useful production acceleration.
    // Implemented ONLY on the V4 --bu-hold route (rot_hold), which supplied
    // the A/B testbed against the k=1 reference
    // V4_official_live_n192_c1all_t40; every other route refuses the flag.
    // The pre-registered cadence certification FAILED: the few opened
    // intervals injected excess J through impulsive d_t(metric) kicks.  Keep
    // this default-off controller as an experimental diagnostic, not a
    // certified optimization (docs/FUTURE_UPDATES.md, adaptive-cadence item).
    bool   metric_adaptive = false;
    int    metric_adaptive_kmax = 10;    // k upper bound, >= 1
    double metric_adaptive_tol = 1e-4;   // per-interval relative change target
    double metric_adaptive_disp_cells = 0.5;  // early-solve displacement guard
    double metric_adaptive_viol_frac = 0.2;   // abort once viol/solves exceeds
    int    metric_adaptive_viol_min_solves = 8; // ...after this many solves
    // WHOLE-OPERATOR CENTERING (L4 V2 review candidate, default OFF).  This is
    // a sibling integrator, not a composition of the two partial energy-only
    // centering probes above.  Its first implementation is deliberately
    // fail-closed to the ConstantW, vector, k=1, consistent-gradient envelope
    // documented in docs/L4_V2_WHOLE_OPERATOR_DESIGN.md Sec. 7.
    // PROBE, default OFF, ZERO DYNAMICS.  Emits the single-state semi-discrete
    // J torque once per step, immediately after compute_forces and BEFORE the
    // second half kick, where x, s, wk.w and wk.F are all current at the one
    // state (x^{n+1}, s^{n+1/2}, g_{n+1}) -- wk.w is written only by
    // recover_all (xcfc_evolve.cpp:4194, :4199) and compute_forces reads but
    // never writes it, so no extra work is needed to align them.
    //
    //   T_semi = sum_a m_a [ (w_x s_y - w_y s_x) + (x F_y - y F_x) ]
    //
    // WHY IT DECIDES SOMETHING.  J = sum_a m_a (x s_y - y s_x) is BILINEAR with
    // a constant form, so for a one-state update (x,s) -> (x + dt w, s + dt F)
    // the exact increment is dt*T_semi + dt^2*sum m (w_x F_y - w_y F_x), and an
    // implicit-midpoint step reproduces BOTH terms exactly for that frozen
    // one-state map.  In the live coupled metric/SPH step, T_semi is therefore
    // a heuristic dt->0 semi-discrete discriminator; treat it as a ceiling on
    // time-centering only when its predicted increment closes the measurement.
    // Pre-registered decision rule in
    // docs/PREREG_RIGID_SHIFT.md's successor note: intercept < 20% of the
    // courant-0.25 value -> build the integrator; >= 20% -> do not.
    // ============ J-CENTERING PROBES (V3), both default OFF ==================
    // CORRECTION 2026-08-09.  The original rigid-shift harness silently
    // refreshed the force before both half kicks, so its 100/11/89/0 table did
    // NOT represent the persistent explicit loop and is superseded. Production
    // accepts s_n=(I+dt A/2)c_n but carries F(c_n) into the next first kick;
    // therefore c_{n+1}=(I+dt A)c_n (full forward Euler) and the leading
    // cache-faithful coefficient is 1-lambda*/2. The old 3/4-lambda*/2 is the
    // fresh-force counterfactual. The binary production profile promotes these
    // fields together with synchronized metric-source recovery, exact material
    // metric work, and endpoint ADM replay.  It deliberately leaves J
    // unprojected so the conservation error and orbit/spin transfer remain
    // scientific observables.  A separate explicitly experimental projected
    // profile exposes a bounded one-sided endpoint edit and its raw defect; it
    // is not a replacement for a coupled midpoint, symmetric RATTLE map, or
    // variational particle-grid operator.
    // Measured results are in docs/CONSERVATION_FIX_2026-08-09.md and the
    // corrected algebra harness is tools/kdk_shift_model.py.
    bool   mid_drift_shift = false;
    int    implicit_kick2_iters = 0;
    // Fail closed if the accepted endpoint does not satisfy both fixed-point
    // equations to this scaled infinity-norm tolerance after the configured
    // Picard passes.  The scale includes 1, so this is also an absolute floor.
    double implicit_kick2_rel_tol = 1e-8;
    // SHADOW-METRIC PROBE.  0 = off.  At the END of this step number, with the
    // state at the accepted (x_1, s_1), evaluate every force channel twice at
    // FIXED momentum -- once on the production metric g_h = M(x_1, s_h) and once
    // on a metric re-solved from the ENDPOINT momentum, g_e = M(x_1, s_1) -- and
    // report the signed per-channel torque differences.  That isolates how much
    // of the residual manufacture is caused by sourcing the elliptic solve with
    // the half-kicked momentum while the force is evaluated with the endpoint
    // one.  The run TERMINATES after the measurement, which is what makes it
    // safe: nothing has to be saved and restored, so the probe cannot perturb a
    // production trajectory.  Use several short runs at different steps rather
    // than one long instrumented run.
    int    shadow_metric_at = 0;
    // Source the elliptic solve with the endpoint momentum predictor
    // s_p = s_h + (dt/2) F_n instead of s_h.  Default OFF.  No extra solve.
    bool   endpoint_metric_source = false;
    // Rebuild the matter state used by a metric solve at the POST-DRIFT
    // positions and density, while it is still paired with the OLD grid.
    // The legacy KDK carries wk.{rho,u,P,W,v} and p.{alpha,psi,beta} across
    // the drift, then deposits those pre-drift primitives at x^{n+1}; that is
    // an O(dt) source-time mismatch.  This switch resamples the old grid at
    // x^{n+1} and performs a non-mutating primitive recovery before deposit.
    bool   refresh_metric_sources = false;
    // Refresh F(x^{n+1},s^{n+1}) after an explicit second kick.  Without it
    // the next step's first kick reuses F(x^{n+1},s^{n+1/2}); for a
    // momentum-dependent Hamiltonian that is not an endpoint force and turns
    // the persistent half-step map into forward Euler.  The implicit-kick
    // path already performs this refresh as part of its solve.
    bool   refresh_endpoint_force = false;
    // Exact live-metric material re-pairing.  At each post-drift constraint
    // update the branchwise entropy/material invariant is frozen, the old
    // finite B/C/-s.dbeta impulse is suppressed, and the returned metric is
    // paired to (D*,s_i,material) with the exact scalar root.  The external
    // source map is then iterated until all five deposited sources describe
    // that same state.  This is initially restricted to the synchronized
    // binary k=1 route; see evolve()'s fail-closed envelope.
    bool   exact_metric_work = false;
    int    exact_metric_outer_max = 6;
    // Diagnostic-only accepted-endpoint constraint replay on deep copies.
    // It is the authoritative ADM reading; the live closing grid is normally
    // a KDK half-state and must not be scored as an endpoint invariant.
    bool   endpoint_adm_replay = false;
    // EXPERIMENTAL minimum-norm discrete Noether projection at the accepted
    // endpoint.  This is a one-sided state edit, not a symmetric RATTLE map,
    // and must remain OFF in production: it can redistribute angular momentum
    // between the binary orbit and the two stellar spins.  It removes only the
    // measured residual Jz increment, has zero net canonical impulse, and uses
    // a zero-LINEAR-power mode whenever the constraint Gram matrix is
    // nonsingular.  That orthogonality is not exact finite Hamiltonian-energy
    // conservation.  Radiation reaction remains in the target.  EvoStats
    // exposes the raw pre-projection defect and the per-star orbital/spin edit.
    bool   conserve_J_projection = false;
    double conserve_J_projection_rel_limit = 1e-3;
    // EXPERIMENTAL symmetric nonseparable particle step.  The hydro map is
    //
    //   s_h = s_n + h/2 F(x_n,s_h),
    //   x_1 = x_n + h/2 [w(x_n,s_h)+w(x_1,s_h)],
    //   s_1 = s_h + h/2 F(x_1,s_h),
    //
    // with eps advanced at the same two force states.  Every RHS is evaluated
    // on one symmetric virtual midpoint metric and every displayed implicit
    // equation is iterated to generalized_leapfrog_rel_tol.  This is a
    // generalized-leapfrog hydro discriminator, not yet a fully implicit
    // solve of the eliminated XCFC constraint: the endpoint hierarchy used to
    // construct that midpoint metric remains the reviewed O(h^2) predictor.
    // Default off and restricted to the binary A/B envelope in evolve().
    bool   generalized_leapfrog = false;
    int    generalized_leapfrog_max_iters = 8;
    double generalized_leapfrog_rel_tol = 1e-10;
    // EXPERIMENTAL constrained-material implicit midpoint (default OFF).
    // The only evolved particle unknowns are endpoint (x,s).  Every trial
    // evaluates the RHS on q_m=(q_n+q_1)/2 after closing all five XCFC
    // sources on that SAME midpoint and reconstructing eps from one frozen
    // per-particle material invariant.  eps is therefore derived, never an
    // independently kicked coordinate.  A separate endpoint constraint solve
    // supplies the accepted cache and ADM diagnostic but is not fed back into
    // the midpoint equation.  Initially restricted to fixed-material, AV-free
    // binary hold and deliberately not a production default.
    bool   constrained_material_midpoint = false;
    // Default-off spatial discriminator for the constrained midpoint.  Keep
    // the existing normalized M4 source assignment, but consume every solved
    // metric through that assignment's exact fixed-width coordinate transpose
    // (including d normalization/dx) instead of the point-C1 sampler.  This is
    // not a projection and does not edit canonical momentum.  The branch
    // fails unless h_dep=hfac*h_grid with strict margin for every particle, so
    // no omitted dh/dx can hide inside the advertised fixed-h derivative.
    bool   constrained_midpoint_assignment_transpose = false;
    // Structure-preserving spatial sibling.  Replace the source deposit by a
    // positive linear-reproducing M4 assignment and consume every solved
    // metric through its exact fixed-h coordinate transpose.  Unlike the
    // discriminator above, this changes both halves of the particle/grid map
    // and preserves Cartesian first moments.  It has the same strict fixed-h
    // and complete-support gates and never edits a particle momentum.
    bool   constrained_midpoint_first_moment_adjoint = false;
    // Optional one-time convention for initial data that are physically
    // specified as cold.  Every recovered u must first lie within the fixed
    // 1024-ULP certificate of u_cold(rho); only then are Cold/sigma=0
    // invariants built and reconstructed transactionally.  This is never an
    // in-loop floor and remains default off for exact-sign A/B comparisons.
    bool   constrained_midpoint_verified_cold_seed = false;
    int    constrained_midpoint_max_iters = 12;
    int    constrained_midpoint_source_max = 8;
    double constrained_midpoint_rel_tol = 1e-10;
    double constrained_midpoint_source_tol = 1e-9;
    // Algebraic closure required after every Grad-H density iteration.
    // This makes a max-iteration exit distinguishable from convergence and
    // prevents the midpoint RHS from depending on the incoming h warm start.
    double constrained_midpoint_hD_tol = 1e-8;
    // Registered constant step for the reversible-map certificate.  The
    // ordinary start-state Courant/force reduction remains a safety bound but
    // never chooses or clips this dt.  t_end must be an integer multiple.
    double constrained_midpoint_fixed_dt = 0.0;
    // Path for the running per-step diagnostic CSV (empty = not written).
    // Mirrors src/main.cpp's diag.csv on the Newtonian route.  Pure output.
    std::string diag_csv;
    // Cadence, in accepted evolution steps, of the Hamiltonian-constraint
    // volume ADM reduction written into diag_csv.  The most recent reduction
    // is carried between samples only with an explicit sample step/age.  Zero
    // disables the reduction; no work is done when diag_csv itself is empty.
    int diag_adm_every = 10;
    // Full-matter CFC quadrupole stream (empty = not written).  The writer
    // records raw M,D_i,Q_ij about the fixed box coordinates from the exact
    // Hamiltonian-constraint source represented by the current grid.  It is
    // an extraction diagnostic only; it never supplies a reaction force.
    std::string gw_csv;
    bool   probe_semi_torque = false;
    bool   whole_operator_centered = false;
    // Cost-receipt discipline for Sec. 11 of the same document.  This is not a
    // physics option: it requires max_steps=6, permits the bootstrap outer
    // iteration, and aborts before a second hierarchy on any steady fallback.
    // The 900 s process watchdog remains external so it can also stop a hung
    // solver call rather than only checking between calls.
    bool   whole_timing_strict = false;
    // CONTROLLED WHOLE-OPERATOR ENDPOINT TRIAD (test harness, default OFF).
    // This is a terminal, fixed-schedule certification mode, not a production
    // time-stepping option.  The driver freezes its complete manifest; evolve()
    // must populate WholeEndpointTriad below and must not fall through to the
    // ordinary t_end loop when it is selected.
    bool   whole_endpoint_triad = false;
    // FULLY OUTER-ITERATED CONTROLLED TRIAD (test harness, default OFF).
    // This is a distinct sibling of whole_endpoint_triad.  It keeps the same
    // fixed 2/4/8 endpoint protocol but requires every physical event to
    // converge the external source map to outer_tol within six calls.  The
    // two selectors are mutually exclusive and fail closed if combined.
    bool   whole_endpoint_triad_iterated = false;
    // FIXED-METRIC WHOLE-HYDRO TRIAD (test harness, default OFF).  This third,
    // mutually exclusive terminal selector runs only the explicit-midpoint
    // particle map on the initialized R.f.  It performs no predictor,
    // hierarchy/source iteration, exact-J map, metric history roll, or shadow.
    bool   whole_fixed_metric_triad = false;
    // C1 FIXED-METRIC WHOLE-HYDRO TRIAD (test harness, default OFF).  This is
    // a distinct A/B sibling of whole_fixed_metric_triad: it keeps the same
    // terminal schedule while selecting the transactionally activated C1
    // particle metric sampler.  Selector exclusivity is enforced fail closed.
    bool   whole_fixed_metric_c1_triad = false;
    // --- VECTOR (shift) SECTOR.  Off = the beta = 0 formulation this file was
    // written for, unchanged and bit-identical.  THE FLAG, NOT THE VALUE, gates
    // every beta-dependent expression: with it off the code never evaluates
    // beta^i s_i, so the eps redefinition (E) in Sec. 1 is not merely equal to
    // the old arithmetic, it IS the old arithmetic, provable by reading the
    // source.  Do not replace these guards with "if (beta != 0)".
    // With metric_time_interp, all three beta histories and (in CD mode) all
    // nine beta-gradient histories roll with the scalar pair.  Sampling stays
    // active when dt_metric_source is off; that switch controls only the
    // canonical-energy source and its ledger.
    bool   vector_sector = false;
    double mg_tol       = 1e-10;
    double outer_tol    = 1e-9;
    double hfac         = 1.0;    // h_dep = max(h_sph, hfac h_grid)  (B1 rule)
    // EXPERIMENTAL particle/grid consistency diagnostic. Metric values and
    // gradients are sampled with the fixed-h coordinate transpose of the
    // same per-particle normalised M4 stencil used by deposit(). This includes
    // d(normalisation)/dx, but deliberately omits dh/dx and the state
    // derivatives of the nonlinear XCFC sources: it is NOT a complete
    // variational/conservative action. Binary exact-material A/Bs only;
    // mutually exclusive with the C1 sampler experiments.
    bool fixed_h_deposit_adjoint_metric = false;

    // --- SPH
    SphFlavor flavor    = SphFlavor::GradH;
    double nngb         = 50.0;
    double hmax_over_Rbar = 0.5;
    int    h_iters      = 4;      // warm-started, so few are needed
    double h_tol        = 1e-8;

    // --- artificial viscosity (SPEC Sec. 4 conventions, relativistic form)
    bool   av_on        = true;
    double av_alpha     = 1.0;
    double av_beta      = 2.0;
    double av_eps       = 0.01;
    // Optional production controls for merger artificial viscosity.  Both are
    // default OFF and are admitted only on the synchronized cohesive-material
    // KDK route.  The Balsara factor is formed from the SPH divergence and curl
    // of the local-orthonormal EULERIAN velocity V^(i)=psi^2 v^i (never the
    // transport velocity alpha v^i-beta^i).  The conformal connection is part
    // of the operator, not dropped in a locally-flat shortcut:
    //
    //   div v=psi^-2[partial_i V^(i)+4 V^(i) partial_i ln psi],
    //   curl v=psi^-2[curl_flat V+2 grad ln psi cross V].
    //
    // The scalar limiter is
    //
    //   f_a=|div V|/(|div V|+|curl V|+
    //       av_balsara_eps (c_s+av_sound_floor)/(psi^2 h_a)),
    //   f_ab=(f_a+f_b)/2.
    //
    // Multiplying the already symmetric scalar Pi_ab by f_ab leaves the pair
    // force central and antisymmetric and leaves H_AV >= 0.  The gradient uses
    // the same D*, h_a, Omega_a and M4 grad-h gather as the pressure operator.
    bool   av_balsara = false;
    // Morris-Monaghan per-particle coefficient.  A pair uses
    // alpha_ab=(alpha_a+alpha_b)/2 and beta_ab=2 alpha_ab.  At frozen endpoint
    // coefficients the accepted KDK stages integrate exactly
    //
    //   d alpha/d tau = -(alpha-alpha_min)/tau_a
    //                   + max(-div V,0)(alpha_max-alpha),
    //   tau_a = psi^2 h_a/[decay_fraction (c_s+sound_floor)],
    //   d tau = lapse dt/W.
    //
    // The exponential map is bounded without an a-posteriori projection.  The
    // state is staged beside the two physical KDK half kicks; predictor/Picard
    // evaluations are scratch and the accepted endpoint is committed once.
    bool   av_time_dependent_alpha = false;
    double av_alpha_min = 0.1;
    double av_alpha_max = 1.5;
    double av_alpha_decay_signal_fraction = 0.2;
    double av_balsara_eps = 1.0e-4;
    double av_sound_floor = 1.0e-3;
    // COHESIVE-MATTER TENSILE STABILISATION (default OFF).  This is the
    // Monaghan artificial-stress countermeasure for the particle-clumping
    // instability of a negative-pressure SPH stress.  It is numerical
    // stabilisation, NOT physical surface tension and NOT an EOS term.
    //
    // There is deliberately no coefficient knob: when armed, a particle with
    // P_i < 0 contributes R_i = -0.2 A_i, where
    // A_i = alpha_i psi_i^6 P_i/(Omega_i D_i*^2).  Each pair adds
    //
    //   f_ab^4 [ R_a grad W_ab(h_a) + R_b grad W_ab(h_b) ],
    //   f_ab = W(r_ab,hbar)/W(d_ab,hbar),
    //   d_ab = min(0.5[(m_a/D_a*)^(1/3)+(m_b/D_b*)^(1/3)],1.5 hbar).
    //
    // The same artificial-stress coefficients enter the antisymmetric eps
    // bracket, so sum m eps remains pairwise conserved.  The force stays
    // central and equal-and-opposite, hence linear momentum and canonical J
    // retain their exact pair identities.  Normal-pressure particles have
    // R_i=0 independently of material tag, which makes this usable for mixed
    // hadron/strange matter without inventing an interface force.
    //
    // Flag-off arithmetic identity is structural: every new floating-point
    // operation is below `if (ep.cohesive_tensile)`.  The shipped homogeneous
    // operator therefore executes the same expressions in the same order.
    //
    // ENERGY ACCOUNTING ON THE MATERIAL ROUTE (the derived material
    // potential).  At frozen pair coefficients the force above is exactly
    // the r-gradient of the pair potential
    //     V_ab(r) = m_a m_b INT_r^{2 hbar} ( -f^4 [R_a g_a + R_b g_b] ) dr'
    // (positive, zero at and beyond 2 hbar; integrand piecewise polynomial
    // of degree <= 15, integrated EXACTLY by 8-node Gauss-Legendre per
    // kernel segment).  On cohesive_endpoint_staging the run carries
    //     E_AS = sum_pairs V_ab          (potential ledger, per force eval)
    //     W_AS = sum_kicks dt/2 * P_AS   (P_AS = spring power on particles,
    //                                     in the drift velocity w)
    // and receipts the measured closure defect (E_AS - E_AS0) + W_AS —
    // coefficient drift plus integrator error, receipted, never called
    // matched.  sigma is untouched: the term is elastic, not dissipative,
    // and writes nothing into the entropy channel.  E_AS does not gravitate
    // and feeds no dynamics; it is bookkeeping so the material formulation's
    // energy story closes.  Fail-closed: E_AS above
    // cohesive_tensile_potential_budget * (total rest mass) stops the run —
    // a stabiliser that stores macroscopic energy is a defect, not physics.
    bool   cohesive_tensile = false;
    // Fraction of the total rest mass the artificial-stress potential ledger
    // may reach before the run stops fail-closed
    // ("cohesive_tensile_potential_budget_exceeded").  A safety budget, not
    // a physics knob: the force itself deliberately has no coefficient knob.
    // Default set from the measured production operating point (2026-08-18
    // stabiliser on/off test pair, QS_ABPR Mg1.2+Mg1.4 merger through
    // post-merger): peak E_AS/M0 = 9.9e-4.  The budget sits 10x above that
    // measured peak and 100x below order-unity corruption; the original
    // 1e-3 default sat AT the operating point and would have stopped a
    // thermodynamically accepted run at 98.9% margin use.
    double cohesive_tensile_potential_budget = 1.0e-2;
    // The cold star-artifact builders evaluate u_cold through several
    // independently rounded paths.  On the entropy/material KDK route this
    // explicit contract permits a one-time, atomic normalization of states
    // that are no more than 1024 binary64 ULPs from their own EOS cold curve.
    // States outside that representational band keep their exact thermal or
    // sub-cold invariant; no later step retags them.
    bool   cohesive_material_verified_cold_seed = false;
    // On the material-primary route, artificial-viscosity work is converted
    // into the positive thermal invariant rather than applied to an
    // independent canonical-energy variable.  The rate is derived pairwise as
    // H_eps=G_AV-w^i F_i^AV >= 0 and then
    // dot(sigma)=W H_eps/[alpha rho^(Gamma_th-1)].  This selector is accepted
    // only together with av_on and with the centered-energy mutants off.
    bool   cohesive_material_av_entropy = false;
    // ARTIFICIAL CONDUCTIVITY (Price 2008, MNRAS 387, 427; ROADMAP #3's --cond
    // in the Newtonian code).  The executed pair term diffuses the UNCLAMPED
    // thermal excess u_th = u - u_cold(rho), not total specific internal
    // energy; u_th may therefore be negative in a sub-cold recovered state.
    // Its signal speed is v_sig^u = sqrt(|P_a - P_b| / Dbar), with D the
    // densitized SPH density.  The canonical-energy pair term is
    // antisymmetric, so sum_a m_a eps_a stays conserved to machine precision.
    // 0 = off; negative coefficients are inadmissible.
    double cond_alpha   = 0.0;

    // --- time integration
    double courant      = 0.25;
    double cfl_force    = 0.25;
    double dt_max       = 1.0;
    double t_end        = 200.0;
    long long max_steps = 4000000;

    // Particle-carried hadron -> strange-matter conversion.  This first
    // production envelope is deliberately narrow: a tagged two-EOS ordinary
    // KDK binary, one metric solve per accepted step, no removal and the
    // adiabatic canonical event map.  At a conversion m, x, D*, s_i and eps
    // stay fixed; the lower product cold curve therefore appears as thermal
    // excess without adding the binding release twice.  The front is advanced
    // at the post-drift endpoint before that endpoint's single shared XCFC
    // solve.  This is a first-order reaction/hydro split and must be timestep
    // refined; it adds no second elliptic solve.
    bool combustion_enabled = false;
    CombustionConfig combustion;
    // Budget for automatic front event substepping within one hydro step
    // (FrontCfl/FrontEventOverrun refinement; also carries fractional-event
    // prompt radiation).  Bounds work, not physics: refinement past the
    // budget returns the refusal and the run stops as before.
    int combustion_max_event_substeps = 256;
    // --- COMBUSTION + ARTIFICIAL VISCOSITY: THE EVENT-TIME ENTROPY SPLIT
    //     (owner decision 2026-08-20 "all the right physics need to be
    //     compatible"; default OFF, off path bit-identical).
    // WHY IT WAS REFUSED.  On the entropy/material route the thermal state
    // is carried by the invariant sigma, and `u = u_cold(rho) +
    // sigma rho^(Gamma_th-1)` is evaluated with the particle's OWN species
    // EOS (advance_material_av_entropy selects eos0/eos1 per particle).  A
    // combustion event changes only the species byte at fixed canonical
    // (eps, s_i), so after the event the SAME sigma number is read against a
    // different cold curve and a different Gamma_th -- it is not merely
    // inaccurate, it is a different quantity.  The AV-off route sidesteps
    // this by making the endpoint event authoritative
    // (cohesive_material = endpoint_material, whole vector), which under AV
    // would ALSO overwrite every unconverted particle's half-step base with
    // the full-dt predictor and double-count the first half-kick's heat.
    // WHAT THE SPLIT DOES.  At the event, for `species_changed` particles
    // ONLY, the half-step base is RE-BASED from the reactant EOS onto the
    // product EOS at the endpoint density, exactly in specific internal
    // energy:
    //     u          = u_cold,from(rho) + (sigma+tail) rho^(G_th,from - 1)
    //     sigma_to   = exact_j_invariant(eos_to, rho, u)      [tail := 0]
    // Every other particle's half-step base is untouched, so the kick2
    // identity q_1 = q_h + (dt/2) qdot(s_1,q_1) keeps its meaning for them.
    // The re-basing is EXACT rather than an approximation because rho is the
    // endpoint density throughout kick2 (the drift is already done), so the
    // density at which the two EOS are compared is the density the whole
    // fixed point uses.  The binding release is not erased and not injected:
    // it appears because the product cold curve lies lower, so the same u
    // maps to a LARGER thermal coordinate -- the same statement the AV-off
    // route makes through the product endpoint recovery.
    // FAIL-CLOSED.  A re-based state that is not a valid material-route
    // coordinate (non-finite, or Subcold -- the product cold curve should be
    // lower, so Subcold means the event landed below the product cold
    // branch) stops the run with `combustion_av_split_rebase_failed`.
    bool combustion_av_event_time_split = false;

    // COMBUSTION + ESCAPER REMOVAL (--combustion-escaper-removal).  Binds the
    // burn front's per-particle arrays into EscSeamCtl so the removal
    // compaction applies to them the identical stable survivor map it applies
    // to every other per-particle array.  Without it the pair is refused
    // (`remove_escapers_refuses_combustion`), because CombustionFrontState is
    // not a member of RelParticles and an uncompacted front would silently
    // re-attach each countdown to a different particle -- exactly the hazard
    // combustion_validate_front_state's mirrored species field exists to
    // catch.  The physics is unchanged either way: every front array is a
    // pure per-particle attribute, and the module's only relational structure
    // (the neighbour CSR) is rebuilt from the live particle set on each call.
    // Default OFF; with the flag off `EscSeamCtl::combustion_front` stays
    // null and not one floating-point operation differs.
    bool combustion_removal_compaction = false;

    // --- initial perturbation:  v^r = pert_vr * (rbar / Rbar)
    double pert_vr      = 0.0;

    // --- controlled translating-star initial data (L4 V2, default OFF)
    // ConstantW means the coordinate transport velocity is prescribed as
    //     w^i = alpha v^i - beta^i = U^i
    // at every particle.  Fixed particle positions/masses imply that the
    // proper density changes through D*=psi^6 rho W; the initializer therefore
    // rebuilds rho,u,P,h on the selected cold EOS after every one-pass metric
    // solve.  These iterations precede eps_0 and never enter any physical
    // d_t(metric) or repair ledger.
    EvoInitDriftMode init_drift_mode = EvoInitDriftMode::None;
    double init_wx = 0.0, init_wy = 0.0, init_wz = 0.0;
    // RigidRotation only: coordinate angular velocity about +z.  XNS's rigid
    // rotation is exactly  alpha v^phi - beta^phi = OMG, i.e. w^phi = Omega,
    // so this is the oracle's OMG with no conversion.  Ignored (and must stay
    // 0) for every other init_drift_mode.
    double init_omega = 0.0;
    int    init_drift_max_iter = 32;
    double init_drift_relax = 0.5;
    double init_drift_w_tol = 1e-10;
    double init_drift_metric_tol = 1e-9;
    double init_drift_source_tol = 1e-9;
    double init_drift_identity_tol = 1e-11;
    // --- V4 STATIONARITY HOLD (default OFF; driver selector --bu-hold).
    // RigidRotation only: instead of the V3 terminal return, the CONVERGED
    // rotating fixed point falls through into the standard KDK loop -- the
    // same evolution route the L4 V2 Stage-1 correct-A arm used (plain KDK,
    // vector sector, k = 1, impulsive d_t(metric) source; no whole-operator)
    // -- and holds to t_end.  Every step appends (t, J) to
    // EvoResult::rot_hold_ts_*; J = sum m (x s_y - y s_x) is the canonical
    // (Killing) angular momentum: s_i = h u_i is shift-independent, the SPH
    // pair forces are central (zero torque pair by pair), and for an
    // axisymmetric metric the phi-component of the three metric source terms
    // vanishes in the continuum, so any measured dJ/dt IS the Cartesian-grid
    // + trilerp sampling error of those source terms -- the V4 observable.
    // Flag off: the rot arm stays terminal, bit-identical.
    bool   rot_hold = false;
    // --- V4-C COWLING HOLD (default OFF; driver selector --bu-hold-cowling;
    // rot_hold ONLY, refused otherwise).  The converged rigid-rotation INIT
    // runs UNCHANGED -- it needs the live metric to converge the fixed point,
    // which is why the plain cowling/freeze_field/exact_metric flags stay
    // refused on the rot path -- and then the KDK loop performs NO metric
    // refreshes at all: the grids keep the CONVERGED init fields for the
    // whole hold and every cadence step degenerates into metric_update's
    // freeze_field resample-only early return at the CURRENT positions
    // (psi/alpha values, their gradients, AND the shift triple with its full
    // 3x3 gradient; consistent_grad respected).  The Eulerian d_t of a
    // frozen field is identically zero, so no impulsive d_t(metric) source
    // ever charges: dEps_metric_src stays 0 and the eps budget must close on
    // flux + repair alone (same invariant the freeze_field diagnostic
    // documents above).  PRE-REGISTERED discriminator, L4_GATES_LOG.md "V4
    // EXECUTED -- attempt 1" candidate (2): Cowling drift ~ live-hold drift
    // -> STATIC-field force error (kinked trilerp gradient in s_j d_i beta^j
    // / discrete hydro balance); collapse to the rest-arm class
    // (|rate| <= 0.15%/t) -> refresh-loop jitter.  Flag off: bit-identical.
    bool   rot_hold_cowling = false;
    // --- V4 C1-GRADIENT HOLD SIBLINGS (default OFF; driver selectors
    // --bu-hold-c1-beta / --bu-hold-c1-all; rot_hold ONLY, refused on every
    // other route; mutually exclusive with each other so the two experiment
    // arms stay distinct in the receipts).  This is the DIRECT V4 experiment
    // (L4_GATES_LOG.md "V4 DIAGNOSIS", post-T0 downgrade): the Cowling hold
    // re-measured with the tested C1 Catmull-Rom sampler
    // (sample_catmull_rom_c1, src/xcfc_tov.cpp) supplying the gradients the
    // momentum kicks consume, testing causality of the trilerp-vs-C1
    // gradient mismatch at ANY order, no mechanism story needed.
    //
    // STAGE 1 (rot_hold_c1_beta): ONLY the shift derivative matrix
    // d_i beta^j feeding the + s_j d_i beta^j kick is switched from
    // trilerp_grad to the C1 gradient (C1SampleMode::Direct, the tested
    // batch pattern's shift mode), at ALL THREE consumption sites --
    // prepare_initial_shift and both sample_shift_at_particle resample sites
    // inside metric_update (the resample-only early return the Cowling hold
    // takes every step, and the post-solve interpolation loop).  beta VALUES
    // stay on trilerp: the drift w = alpha v - beta, the -s.beta energy
    // bookkeeping and the eps-budget instrument are deliberately untouched,
    // so any change in the hold observables is attributable to the GRADIENT
    // sampler alone.
    //
    // STAGE 2 (rot_hold_c1_all): stage 1 PLUS the scalar gradient forces --
    // d_i psi and d_i alpha in the momentum kick -- switched to the C1
    // gradient in C1SampleMode::LogPositive, exactly the tested batch
    // pattern's scalar mode (sample_metric_c1_transactional).  psi/alpha
    // VALUES stay on trilerp for the same isolation reason.
    //
    // BOUNDARY HANDLING (explicit, not UB): sample_catmull_rom_c1 REFUSES
    // any point whose 4^3 stencil does not fit (u < 1 or u >= n-2 on any
    // axis) instead of clamping or reading out of bounds.  Such samples take
    // an EXPLICIT fallback to the flag-off sampler trilerp_grad (which
    // clamps to the boundary cell -- defined behaviour) and are tallied into
    // EvoStats::rot_hold_c1_*_stencil_fallbacks for the receipt.  On the BU
    // holds the star sits at r <= L/2, >= 22 cells inside the 2-cell C1
    // margin at n=96, so a nonzero tally is itself a finding.
    //
    // The converged rigid-rotation INIT is gradient-blind (its fixed-point
    // map and every residual read only sampled VALUES), so the converged
    // initial state is unchanged by construction; the LAST init resample
    // still writes C1 gradients so the t=0 force evaluation of the hold
    // already consumes the switched operator -- no first-step mixing.
    // Flags off: bit-identical (the C1 branch is never taken; the flag-off
    // arithmetic is character for character the archived path).
    //
    // 2026-08-07, ANGULAR MOMENTUM.  NO PRODUCTION RECOMMENDATION EITHER WAY
    // -- read this whole comment before acting on the numbers in it.
    //
    // A J-attribution scan over 30-step arms found stage 2 fully rectified
    // (R = 1.0000, every increment positive at n = 64, 96, 128, +4.3e-2 to
    // +4.9e-2 per orbit and not falling with dx) while the same arms with
    // both selectors OFF gave R = 0.32 / 0.23 / 0.46, and concluded that
    // stage 2 should not be run.  THAT CONCLUSION WAS WITHDRAWN: the
    // flag-off "oscillatory" figure is an artefact of the 30-step window.
    // The identical flag-off arm continued to 181 steps (still under a fifth
    // of one orbit) gives R = 0.84 with 153 of 181 increments one-signed,
    // dJ/J0 = -8.6e-2 per orbit; its per-30-step windows read 0.32, 0.94,
    // 0.56, 1.00, 1.00, 0.97, so the first window is the only benign one.
    // Turning stage 2 off makes the manufacture roughly 2.2x LARGER and just
    // as one-signed.  Both operators manufacture J; neither is a fix.
    //
    // What the scan did establish, and it stands: the manufacture is
    // GRID-LOCKED (0 and 90 degrees agree to 1e-11, a grid symmetry, while
    // 22.5 and 45 differ), the SPH pair force carries exactly zero torque
    // (4e-17), and the channels are alpha-gradient 52%, DRIFT 33%,
    // psi-gradient 20%, shift-gradient ~0.  Two candidate mechanisms were
    // built and BOTH falsified by measurement (rot_hold_c1_consistent and
    // rot_hold_c1_scalar_direct below carry the numbers): the value/gradient
    // mismatch and the log reconstruction are not the rectifier.
    //
    // The leading hypothesis is the TIME integrator, not the spatial sampler.
    // Cache-aware correction (2026-08-09): the persistent explicit map gains
    // J_z with leading coefficient 1-lambda*/2, not 3/4-lambda*/2, because the
    // pre-kick2 force is reused by the next first kick. The former 3/4 result
    // assumed a fresh force at both halves. See docs/HANDOFF_J_MANUFACTURE.md.
    // All three early merger tests (three total masses)
    // enabled stage 2; on this evidence that choice is neither vindicated
    // nor condemned.
    bool   rot_hold_c1_beta = false;
    bool   rot_hold_c1_all = false;
    // --- THE VALUE/GRADIENT CONSISTENCY REPAIR OF STAGE 2
    // (rot_hold_c1_consistent; default OFF; driver --bin-c1-consistent /
    // --bu-hold-c1-consistent; REFUSED unless rot_hold_c1_all is also set,
    // and refused with metric_time_interp -- see the gates in evolve()).
    //
    // READ THE RESULT FIRST: THIS DOES NOT BY ITSELF FIX OR CERTIFY ANGULAR
    // MOMENTUM.  It was built to test the value/gradient-mismatch mechanism
    // named by the 2026-08-07 attribution, and it falsified that mechanism.
    // Measured on the same short binary-hold arm, sep 24, vfac 0.8, tmax 15,
    // single-threaded:
    //     n=64  stage 2 as archived   +4.2567e-2 per orbit, R=1.0000, 30/30
    //     n=64  stage 2 + this repair +4.1336e-2 per orbit, R=1.0000, 30/30
    //     n=96  stage 2 as archived   +4.9238e-2 per orbit, R=1.0000, 30/30
    //     n=96  stage 2 + this repair +4.8487e-2 per orbit, R=1.0000, 29/29
    // A 2.9% (n=64) / 1.5% (n=96) reduction in size and NO change in the short
    // window: every increment was still positive.  Thus the mismatch was not
    // the cause of that measured behavior.  The longer flag-off record above
    // later showed that the trilinear operator also manufactures one-signed J,
    // at roughly 2.2 times the rate in that arm; the short-window comparison
    // must not be read as evidence that disabling C1 is better.  This flag is
    // retained because scalar values and gradients should come from one
    // interpolant and because a future sampler change must not silently
    // reintroduce the mismatch.  The production profile selects it by an
    // explicit owner decision, without claiming that it enforces exact J.
    //
    // WHAT STAGE 2 GETS WRONG.  Stage 2 switches GRADIENTS ONLY: d_i alpha
    // and d_i psi come from the Catmull-Rom reconstruction while alpha and
    // psi themselves stay on trilerp.  But the momentum kick is
    //     F_i = c1(alpha, eps, s.beta) d_i alpha
    //         + c2(alpha, psi, primitives) d_i psi      (compute_forces),
    // so the COEFFICIENTS are evaluated on one interpolant and the GRADIENT
    // is taken of a different one.  The force is then not the gradient of
    // anything the rest of the operator uses, and its per-cell residual
    // acquires a systematic -- rather than oscillatory -- dependence on
    // where inside a cell the particle sits.  With the flag-off pair
    // (trilerp value, trilerp_grad gradient) that cannot happen by
    // construction: trilerp_grad IS the exact gradient of the trilinear
    // interpolant whose values are used, so force and potential are one
    // object sampled once.
    //
    // HISTORICAL SHORT-WINDOW MEASUREMENT (2026-08-07 J-attribution scan; 20
    // binary-hold arms, n = 64/96/128, sep 24, single-threaded).  With stage 2
    // armed, 30 of 30 increments were positive at +4.26e-2 (n=64), +4.92e-2
    // (n=96), and +4.90e-2 (n=128) per orbit.  The first 30-step windows with
    // stage 2 off gave R = 0.320 / 0.231 / 0.457 and changed sign between n=64
    // and n=96.  The controlling longer-window record above withdrew the
    // inference that the flag-off operator remained oscillatory:
    // its later windows became one-signed and its total manufacture was
    // larger.  These short arms establish that consistency repair does not
    // cure the torque; they do not provide a production recommendation.
    //
    // WHAT THE REPAIR DOES.  psi and alpha are sampled ONCE per particle per
    // field, value AND gradient out of the SAME sample_catmull_rom_c1 call
    // (LogPositive mode: value = exp(cubic interpolant of log f), gradient =
    // value * grad of that interpolant, so the returned gradient is exactly
    // the gradient of the returned value).  On a refused stencil BOTH fall
    // back together to (trilerp, trilerp_grad) -- also a consistent pair --
    // so no particle, anywhere in the box, ever sees a mismatched pair.
    // Applied at BOTH scalar consumption sites (the resample-only early
    // return and the post-solve interpolation loop) AND to the al_old/ps_old
    // samples of the d_t(metric) energy source: that source charges
    // (alpha_new(x) - alpha_old(x)), so leaving al_old on trilerp while
    // p.alpha becomes C1 would charge the energy equation with the
    // RECONSTRUCTION difference of two samplers under the name of a time
    // derivative.  Same reconstruction on both sides, or neither.
    //
    // WHAT IT DELIBERATELY DOES NOT TOUCH: the SHIFT.  Stage 1 (inside
    // stage 2) leaves beta values on trilerp while d_i beta^j is C1, which
    // is the same class of mismatch -- but the measurement says it is not
    // the rectifier: stage 1 ALONE gives R = 0.379 and 12 of 30 steps
    // positive, no flip.  Lifting beta's value to C1 would move three more
    // ledgers at once (the drift w = alpha v - beta, the -s.beta energy
    // bookkeeping, and the beta d_t source via snapshot_shift_values), which
    // would confound exactly the isolation this flag exists to provide.  The
    // shift-sector imbalance is a SEPARATE, fully rectified defect that is
    // present with every C1 selector off (R_shift = 1.0000 in all 20 arms)
    // and is not addressed here.
    //
    // Flag off: not one branch is taken and the arithmetic is character for
    // character the archived stage-2 path -- bit-identity by construction,
    // and proven by A/B against a pre-edit build.
    bool   rot_hold_c1_consistent = false;
    // --- WHICH RECONSTRUCTION MODE THE SCALAR C1 GRADIENTS USE
    // (rot_hold_c1_scalar_direct; default OFF = LogPositive, the archived
    // stage-2 behaviour; REFUSED unless rot_hold_c1_all is set).
    //
    // A DIAGNOSTIC, and it is here because the consistency repair above did
    // NOT remove the rectification (see its "MEASURED" paragraph).  Stage 2
    // samples psi and alpha in C1SampleMode::LogPositive -- the interpolant
    // is built on log f and exponentiated -- while stage 1 samples the shift
    // in C1SampleMode::Direct, on f itself.  Stage 1 alone does not rectify
    // (R = 0.379); stage 2 does (R = 1.0000).  The two differ in WHICH field
    // they feed AND in reconstruction mode, so the mode is a live suspect
    // that no arm run so far separates.  This flag separates it: it runs the
    // stage-2 scalar gradients through the SAME Catmull-Rom stencil in
    // Direct mode, changing nothing else.
    //
    // Direct mode has no positivity requirement, so its refusal set is
    // strictly smaller than LogPositive's; the boundary fallback and its
    // tally are unchanged.  Composes with rot_hold_c1_consistent (which then
    // takes value and gradient from the Direct sample).  Flag off: the mode
    // argument is the literal C1SampleMode::LogPositive of the archived path.
    //
    // MEASURED, n = 64, same arm as above (per orbit / R / steps positive):
    //     stage 2 as archived (LogPositive) +4.2567e-2 / 1.0000 / 30 of 30
    //     stage 2 in Direct mode            +4.2708e-2 / 1.0000 / 30 of 30
    //     Direct + consistency repair       +4.1461e-2 / 1.0000 / 30 of 30
    //     stage 2 OFF (trilerp pair)        -1.7976e-2 / 0.3202 / 12 of 30
    // The mode is NOT the short-window rectifier either -- it moves the answer
    // by 0.3%.  Together with the consistency arms this closes the short-arm
    // 2x2: neither reconstruction mode nor value/gradient pairing explains
    // that 30-step result.  The longer flag-off history documented above then
    // falsified the stronger inference that the non-C1 error stays oscillatory:
    // it too became one-signed and was larger.  These arms diagnose operators;
    // they do not recommend disabling the configured C1 pair.
    bool   rot_hold_c1_scalar_direct = false;
    // --- BINARY SUPERPOSITION INITIAL DATA (default OFF: nA = 0 and the
    // BinaryConstantW mode both fail closed everywhere else).  The particle
    // set is TWO TOV realizations concatenated by the driver: indices
    // [0, binary_nA) are star A, [binary_nA, N) star B.  The legacy inline
    // route duplicates one realization; --binary-from-stars may supply
    // unequal masses, radii and particle counts with one shared EOS.
    // The split is a CONTIGUOUS-RANGE contract.  Escaper removal (the only
    // operation that compacts the arrays) is STABLE, so the star-A prefix
    // survives every compaction; when it is armed on the binary hold the
    // evolve() seam maintains a LIVE prefix count (decremented by removed
    // indices < nA) and every consumer -- per-star samples, snapshot star
    // tags, the projection split -- reads that live value, so the boundary
    // index can never silently go stale.  In BinaryConstantW, binary_wA/wB
    // are the historical per-group coordinate-transport targets
    // w^i=alpha v^i-beta^i.  In BinaryConstantEulerian the SAME numeric fields
    // are orthonormal Eulerian velocity targets vhat^i=psi^2 v^i; their norm
    // is checked against the recovery W ceiling and coordinate w is derived
    // from the current metric on every fixed-point pass.  The latter avoids a
    // strong shift turning an otherwise subluminal launch into an acausal one.
    long long binary_nA = 0;
    double binary_RbarA = 0.0, binary_RbarB = 0.0;
    // Absolute per-group smoothing-length ceilings.  Unequal stars can share
    // one dimensionless hmax/Rbar policy without silently giving the smaller
    // star the larger star's absolute cap.
    double binary_hmaxA = 0.0, binary_hmaxB = 0.0;
    double binary_wAx = 0.0, binary_wAy = 0.0, binary_wAz = 0.0;
    double binary_wBx = 0.0, binary_wBy = 0.0, binary_wBz = 0.0;
    // --- BINARY DYNAMICAL HOLD (default OFF; driver --binary-superpose with
    // --tmax > 0).  Either binary target convention only, refused otherwise:
    // instead of the
    // terminal return, the CONVERGED two-star fixed point falls through into
    // the standard KDK loop -- the registered live route (plain KDK,
    // vector sector, k = 1, impulsive d_t(metric) source, consistent
    // gradients, AV off unless binary_av arms shock capture; the C1 gradient
    // selectors compose exactly as on the V4 hold) -- and runs to t_end.
    // Every step appends (t, J) to the
    // EvoResult::rot_hold_ts_* ledger via the same pinned reductions.
    // Flag off: the binary arm stays terminal, bit-identical.
    bool   binary_hold = false;
    // --- MERGER GUARD POLICY (default OFF; driver --bin-merger).  The
    // per-star +-20% core-drift guard is a STATIONARITY instrument: on a
    // hold, a core moving 20% means the configuration is not being held and
    // continuing buys nothing.  In a MERGER the same excursion IS the
    // physics -- an early merger test was stopped at t = 130.6 with the
    // cores COMPRESSING through x2.2 mid-plunge, i.e. the guard fired on the
    // phenomenon it was never meant to police.  With this flag the
    // stationarity band is replaced by a CATASTROPHE band (x10 up / x0.01
    // down about each star's own t=0 core) that still stops a genuine
    // numerical runaway, and every other guard is untouched and still armed:
    // nonfinite cores/separation -> "diverged", off-grid mass > 3e-3 ->
    // "mass_left_grid", the unarmed-instrument refusal, causality, the
    // repair-energy budget, and the velocity ceiling.  Refused outside the
    // binary hold, so no legacy route can see it.
    bool   binary_merger_guards = false;
    // --- MERGED CORE-GUARD VARIABLE (default OFF; driver
    //     --bin-core-guard-merged-maxrho; requires binary_merger_guards).
    // WHY: the per-star core guard reads bin_rho_core_A/B, the mass-weighted
    // density of star k's particles within 0.15 Rbar_k of star k's OWN
    // centroid -- a PRE-MERGER instrument.  On a merged MIXED remnant the two
    // centroids coincide inside the denser star's core and the lighter
    // component wraps around it as an envelope; star A's centroid-core sphere
    // then holds one stray A particle, then none, and the value reads exactly
    // 0 -> below the 0.01 floor -> "binary_rho_core_catastrophe" on a healthy
    // remnant (measured in a quark star + neutron star merger test, t = 471.4,
    // OPEN_PROBLEMS 2026-08-20).
    // WHAT IT DOES: once the centroid separation first drops below
    // Rbar_A + Rbar_B (LATCHED, receipted as the merge time) BOTH bounds of
    // the per-star guard are evaluated on bin_rho_max_A/B -- each star's
    // MAXIMUM recovered density, already sampled, which cannot empty --
    // against its own t=0 maximum.  A pairing spike (x10) or a dispersed
    // component (x0.01) still trips; an envelope geometry does not.  Before
    // the latch, and with the flag off, the guard compares the same variables
    // with the same operators (no FP op is added), so the off path is
    // byte-identical.  Owner decision 2026-08-20 (suggestion (a) accepted).
    bool   binary_core_guard_merged_maxrho = false;
    // --- COLLAPSE DETECTOR (binary merger route; armed with the merger guard
    // policy, threshold overridable).  WHY IT EXISTS: a hypermassive remnant
    // held up by differential rotation must eventually collapse, and this code
    // has NO apparent-horizon finder and NO excision -- past horizon formation
    // it has no validity at all.  Without a detector the run does not stop
    // cleanly, it DIES: an early merger test reached t = 174.1 with the lapse
    // sinking, W_max climbing monotonically 1.81 -> 1.93 and the shift at 0.45,
    // then blew up over three steps into `diverged` -- a stop reason that says
    // nothing.  Worse, the AV-less control died at t = 168.3 at the SAME central
    // density from the OPPOSITE thermal state (u_th -0.21 vs +0.32), which is
    // how we know the cause is gravitational and not thermodynamic.
    // WHAT IT DOES: watches the minimum lapse over particles (already computed
    // every sample as EvoSample::alpha_min) and stops fail-closed the moment it
    // crosses the threshold, with stop_reason "collapse_imminent" and the
    // trigger state recorded, so the receipt (and the movie, which stamps every
    // frame at or after that time) can SAY "black hole formed, not trustworthy
    // beyond here" instead of showing numerics as though they were physics.
    // The threshold is deliberately NOT tuned to the horizon: alpha ~ 0.2-0.3 is
    // where a CFC-class scheme without excision stops being believable, well
    // before the singularity avoidance would matter.  Refuses outside the
    // binary hold, and 0 disables it.
    double binary_collapse_alpha = 0.25;
    // --- MERGER SHOCK CAPTURE (default OFF; driver --bin-av).  ARMS the
    // existing relativistic artificial viscosity (av_on/av_alpha/av_beta/
    // av_eps above, SPEC Sec. 4 form, xcfc_evolve.cpp compute_forces) on the
    // BINARY HOLD, and ONLY there.  Why a second bool instead of just letting
    // av_on through: the binary hold inherited the registered AV-off
    // stationarity setup, whose refusal `binary_hold_requires_av_off` exists so that a
    // caller cannot silently evolve a different operator under the binary tag.
    // That refusal must keep firing for every caller that leaves av_on set by
    // accident (it is the EvoParams DEFAULT, so "by accident" is the likely
    // case); only an EXPLICIT, merger-scoped opt-in may lift it.  Hence:
    //   binary_av == false  ->  av_on must be false     (legacy pin, unchanged)
    //   binary_av == true   ->  av_on must be true      (arming is deliberate)
    // Both directions are refused at the gate, so this pair can never be
    // half-set.  Physics rationale: a merger converts bulk kinetic energy into
    // heat at the contact shock; with AV off there is no such channel, u falls
    // below the cold curve (u_th < 0), the hybrid EOS floors P at P_cold and
    // the plunge diverges -- MEASURED on an early merger test (u_th =
    // -0.205, vrms doubling, dt collapse at t = 168 while the remnant formed;
    // docs/L4_GATES_LOG.md "GATE 5").  The heat has somewhere to go: the
    // --eos-cold route is the cold-floored HYBRID EOS (xcfc_prim.cpp
    // HybridEOS::u_th/P/cs), which evolves u fully and adds
    // (Gamma_th - 1) rho u_th to P as soon as u exceeds u_cold, so NO EOS
    // change is needed or wanted.  Conservation is untouched: the AV pair term
    // is central and antisymmetric (momentum exact to the bit, zero torque
    // pair by pair, so the V4 J ledger keeps its meaning) and the heating
    // rides the SAME antisymmetric eps flux (channel (i) of the eps-budget
    // note below), so sum_a m_a eps_a is conserved and dEps_repair_tot gains
    // nothing.  dt already carries the Monaghan signal-speed term
    // 0.6*(av_alpha*csig + av_beta*mu_max) at every production loop, and
    // mu_max is identically 0.0 with AV off -- so no Courant change is needed
    // either; the receipt echoes that the term is live.
    // Flag off: `if (ep.av_on && ...)` short-circuits with ZERO added FP ops,
    // mu_max stays exactly 0.0, and the dt expression adds +0.0 -- bit-identical.
    // NOT calibrated: av_alpha/av_beta = 1/2 come from the flat-space Newtonian
    // form, the relativistic Pi divides by the CONSERVED density D* and carries
    // none of the pressure term's alpha*psi^6/Omega weighting, and cbar is the
    // CFL over-bound csig (frame-dependent), not (cs_a+cs_b)/2.  There is also
    // The default --bin-av operator has no Balsara switch and no time-dependent
    // alpha, so a differentially rotating remnant acquires numerical shear
    // viscosity.  The two optional selectors above remove that specific caveat
    // on the cohesive material-primary KDK route; all remaining calibration
    // caveats and the selected gradient/alpha conventions are receipted.
    bool   binary_av = false;

    // --- DIAGNOSTIC SWITCHES (used to isolate the L2 instability; see the
    //     report).  None of them is part of the intended scheme.
    // isentropic: after every recovery, overwrite u by the COLD value
    //   u = K rho^(Gamma-1)/(Gamma-1) and resynchronise eps.  Turns the scheme
    //   into a barotropic (no energy equation) evolution, which is what SPEC's
    //   Newtonian quark-star mode does.  If this is stable and the full scheme
    //   is not, the instability lives in the energy variable.
    bool   isentropic   = false;
    double isen_K = 100.0, isen_Gamma = 2.0;
    // xsph: XSPH velocity smoothing on the DRIFT only (Monaghan 1989),
    //   dx/dt = alpha (v^i + xsph_eps * <dv>), which damps particle-scale
    //   velocity noise without touching the momentum equation.
    double xsph_eps     = 0.0;

    // --- primitive recovery policy
    double rho_atm      = 1e-13;
    double prim_tol     = 1e-13;

    // --- diagnostics
    int    diag_every   = 1;
    int    print_every  = 0;      // 0 = silent
    bool   verbose      = false;

    // --- L3 (MIGRATION TEST) switches
    // The L2 driver aborts as soon as rho_core moves by 20%, because for a
    // STATIC test the answer is then already "no".  The migration test changes
    // the central density by a factor ~30 ON PURPOSE, so that guard has to go.
    bool   migration    = false;
    // Book the d_t(metric) source in the ENERGY equation as described in
    // Sec. 2(c).  Harmless for a static star (it is identically zero); O(1) for
    // the migration test, where alpha nearly triples.
    //
    // DEFAULT CHANGED false -> true (L4 root-cause fix).  Leaving this off is
    // what broke L3.  In the zero-shift sector,
    // eps = alpha (h W - P/(rho W)) is the Killing energy per unit rest mass
    // and is conserved by the flux-only equation ONLY for a stationary metric.
    // With vector_sector it additionally books -s_i d_t beta^i, using the
    // stored contravariant shift.  Turning this flag off still leaves the
    // one-time, unbooked initial canonical synchronization in force: that
    // defines eps before eps_0 rather than representing physical source work.
    // In the migration test alpha_c runs 0.2893 -> 0.7273
    // (x2.514), and with eps frozen the identity eps = alpha (1+u) at rest
    // forces (1+u) to fall by that same factor: u is driven to -0.284, i.e.
    // NEGATIVE, which is precisely the state the u >= 0 clamp then repairs by
    // injecting D*|u| of energy on EVERY recovery call.  That is the observed
    // dE_uclamp/M0 = 0.96-3.94 and its growth with resolution (more calls =
    // more re-injection).  Measured directly in a test run:
    // eps_tot is constant to machine precision over t = 0..17 while alpha_c
    // rises 23% and uth_tot falls +5.6e-3 -> -1.31e-1 with ZERO clamps fired.
    // (From the root-cause analysis.)
    bool   dt_metric_source = true;
    // V2 resolving-power mutant.  TEST ONLY: omit just the contravariant-shift
    // contribution -s_i Delta beta^i while retaining the scalar metric source,
    // beta sampling/transport, vector solves and dbeta momentum force.  The
    // public driver accepts this only with explicit ConstantW initial data.
    bool   test_omit_beta_dt_source = false;
    // Ceiling on the coordinate speed used as a divergence guard.  L2 used a
    // fixed 0.9; migration reaches ~0.2-0.3 c legitimately, so it is exposed.
    double vmax_abort   = 0.9;
    // ENERGY-INJECTION GUARD.  Stop with stop_reason "repair_energy_budget"
    // once the REPAIR ENERGY exceeds this fraction of the initial rest mass.
    // The u >= 0 clamp, the tau floor and the atmosphere reset all create energy
    // from nothing; that is legitimate only as a roundoff-level repair.  Before
    // the L4 fix this ran silently to 0.96-3.94 of M0 - the repair was the
    // largest term in the energy budget - and every downstream number was void.
    // 0 disables.  1e-3 is already very generous: a healthy run keeps this at
    // roundoff (measured 1e-11 to 1e-15 of M0 on every clean archived run).
    //
    // WHICH QUANTITY IS THRESHOLDED (changed 2026-07).  It is NOT sum dE_uclamp.
    // That counter is a sum of REPAIR AMOUNTS and can only ever be as complete
    // as the list of repairs someone remembered to instrument; it also used to
    // be dimensionally wrong (xcfc_prim.hpp Sec. 5).  The guard now trips on
    //     EvoStats::dEps_repair_tot
    //       = sum over every recovery of  m_a (eps_a^after - eps_a^before),
    // accumulated inside the loop that applies the repair.  epsv is written by
    // the pairwise flux (antisymmetric, sums to zero by construction), the
    // d_t(metric) source, radiation reaction, primitive repairs and optional
    // particle removal.  The complete KDK identity is documented with
    // EvoStats::dEps_repair_tot.
    double uclamp_abort = 1e-3;
    // SPH DENSITY-CONSISTENCY DIAGNOSTIC (see EvoSample::sph_unity_*).  Costs
    // one extra neighbour loop per diagnostic sample; on by default because
    // rest-mass "conservation" has no other non-vacuous test in this scheme.
    bool   sph_check    = true;

    // --- ESCAPER REMOVAL (the L4 prerequisite, owner-approved 2026-07-29;
    //     default OFF; gated exactly like consistent_grad — flag off is
    //     bit-neutral, no FP operation added, removed or reordered).
    // Checked every step after recovery pass 2, so the primitives are
    // current.  Particle a is removed iff ALL of
    //   (i)   eps_a > 1 + ESC_MARGIN (xcfc_evolve.cpp): the Killing energy
    //         per unit rest mass is above the rest energy, i.e. unbound;
    //   (ii)  rb_a > esc_rfrac * L (L = grid half-width);
    //   (iii) x_a . w_a > 0 (moving outward; w = coordinate velocity).
    // Such a particle is causally done — its future is ballistic; keeping it
    // corrupts the metric samples (trilerp CLAMPS at the grid boundary) and
    // eventually trips the mass_left_grid guard, which killed L7_end at
    // t = 399/700 with a healthy core.  Removing it EARLY (0.8 L, before the
    // ~0.9 L clamp-corruption zone) keeps the dynamics of the survivors
    // clean.  Removal is SYNCHRONOUS COMPACTION of every per-particle array
    // in scope, with exact receipts (EvoStats::M0_removed_tot /
    // Eps_removed_tot / n_removed_tot) so both ledgers keep closing BY
    // CONSTRUCTION: the rest-mass statement becomes
    //     sum_m(survivors) + M0_removed_tot = M0(t=0)
    // (CHECKed at every sample, EvoStats::M0_ledger_*), and the eps budget
    // is extended as documented at eps_budget_residual_differenced below.
    // The mass_left_grid guard stays untouched as backstop.
    //
    // BINARY MERGER ROUTE (admitted 2026-08-19; the box-wall fix for long
    // post-merger windows).  On the binary HOLD the pass runs at a DIFFERENT
    // seam: END-OF-STEP, after the kick2 endpoint commit, the composable
    // state edits and t += dt, and before the J-ledger push -- the mid-step
    // migration placement is forbidden there because the material/alpha
    // transaction witnesses hash whole vectors and fail closed on
    // in-transaction mutation.  The binary seam additionally compacts the
    // material-route state (cohesive_material + tail, av_alpha_state,
    // init_drift_uth0, persistent snapshot ids), resizes the predictor and
    // implicit-kick scratch, books per-removal Jz = m (x s_y - y s_x) and
    // linear momentum m s_i (EvoStats::J_removed_* / P_removed_tot), records
    // one EscaperEvent per removal (escaper_events.csv), amends the jdec row
    // (jdec_ts_removed) and refreshes its S_prev, adds the exact reduction
    // difference to J_constraint_target, and maintains the live star-A
    // prefix count.  Refused compositions (evolve() gate chain): rr_bt,
    // conserve_J_projection, binary_rr (the legacy drag's per-star COM
    // split reads the immutable binary_nA inside compute_forces),
    // combustion, exact_metric_work, and the terminal (non-hold) binary arm.
    bool   remove_escapers = false;
    double esc_rfrac       = 0.8;   // removal radius as a fraction of L

    // --- PER-PARTICLE SNAPSHOTS (default OFF: snap_every = 0; driver
    //     --snap-every / --snap-dir).  The relativistic route emitted NOTHING
    //     per particle before this: the first relativistic merger has no movie
    //     because there is no particle data on disk anywhere.  These two
    //     fields turn the diagnostic deep copy that already exists (and is
    //     already thrown away) into an analysis/reader.py v4 snapshot plus an
    //     eps sidecar.
    //
    // WHERE, AND WHY ONLY THERE.  The write lives inside the diag_every
    // deep-copy branch, on the post-second-kick recovered state.  That is the
    // ONLY point in the KDK step where every column is simultaneous: the live
    // `wk` primitives were recovered from the HALF-kicked momenta and are one
    // half step stale against the fully drifted x.  It is also BEFORE the
    // guards (collapse detector included), so the frame that ends the run --
    // the single most important frame of the movie -- reaches disk.
    //
    // CADENCE.  Steps, not code time: dt is Courant-adaptive and a time-based
    // cadence would need its own interpolation contract.  snap_every MUST be
    // an exact multiple of diag_every (refused otherwise, not rounded): the
    // deep copy only exists on diag steps, so any other composition would
    // silently drop frames.
    //
    // FLAG OFF (snap_every = 0): not one branch below is entered, no file is
    // opened, no FP operation is added, removed or reordered.  Bit-identical.
    int         snap_every = 0;
    // Directory the frames land in.  evolve() does NOT create it and does not
    // probe it -- the caller must, before the minutes-long initial data, or an
    // unwritable path is discovered at the first diagnostic step and costs the
    // whole init (the driver creates and round-trips a probe file).  Refused
    // empty rather than defaulted to the CWD: the frames must sit beside
    // run_info.json, and guessing that directory is what would put them
    // somewhere analysis/make_movie.py cannot pair them with.
    std::string snap_dir;
    // --- LEGACY PRE-CONTACT GRAVITATIONAL RADIATION REACTION (default OFF).
    // XCFC is conformally flat, so the METRIC carries no radiation.  In the
    // continuum conservative problem ADM energy and J should be constant, but
    // the discrete operator has separately measured residuals.  Radiation
    // reaction is therefore an EXPLICIT FORCE, not a metric effect.  This
    // historical model has the same shape as the Newtonian engine: a drag on
    // each body's BULK motion, normalized to a circular quadrupole rate and
    // applied uniformly within a star.  It is not a full-matter 2.5PN force.
    //
    // THE COEFFICIENT.  Peters (1964) for a circular orbit gives
    //     |dL/dt| / L = (32/5) mu Omega^4 r^2
    // and this is the form used, NOT the (32/5) mu M^2 / r^4 one, because the
    // two agree only for a KEPLERIAN orbit and this binary is not Keplerian:
    // the measured gravitational acceleration is 0.754 of Newtonian at D = 24
    // (docs/GW_J_BUDGET.md Sec. 2).  Taking Omega from the MEASURED relative
    // motion self-corrects for that instead of importing a 15% error.
    //
    // THE APPLICATION.  With baryon group masses m0_A/B and
    // ds=sbar_A-sbar_B, the force uniform inside each star is
    //     F_A=-Gamma m0_B/(m0_A+m0_B) ds,
    //     F_B=+Gamma m0_A/(m0_A+m0_B) ds.
    // Thus sum m_a F_a=0 algebraically even for unequal stars, while the torque
    // damps the translation-invariant relative orbital angular momentum.  In
    // an equal-star COM state it reduces exactly to the former -Gamma*sbar_g
    // operator.
    //
    // THE ENERGY SINK IS NOT OPTIONAL.  eps = alpha(hW - P/(rho W)) - beta.s,
    // and the recovery inverts (D*, s, eps) for the primitives.  Removing
    // momentum WITHOUT removing the matching energy would leave eps unchanged
    // while the kinetic part fell, and the recovery would deposit the
    // difference as INTERNAL ENERGY -- radiation reaction would heat the stars.
    // The conjugate pair here is (s, w): the drift is x-dot = w, so the work
    // rate is G += F . w.  Validate it by watching u_th, not by trusting this
    // comment.
    bool   binary_rr = false;
    double binary_rr_M  = 0.0;   // TOTAL GRAVITATIONAL mass (not sum m_a: the
                                 // baryonic sum is 5.4% larger and Peters wants
                                 // the gravitating mass)
    double binary_rr_mu = 0.0;   // reduced gravitational mass m_A m_B / M
    double binary_rr_fac = 1.0;  // scale factor on the drag, for A/B arms;
                                 // 0 reproduces the flag-off path exactly
    double binary_rr_rmin = 0.0; // below this centroid separation the drag is
                                 // OFF.  An asymmetric contact remnant CAN
                                 // radiate; this two-centroid bulk model simply
                                 // cannot represent it, and Gamma ~ Omega^4 r^2
                                 // becomes a numerical hazard for interpenetrating
                                 // groups.  The driver sets the cutoff to
                                 // Rbar_A+Rbar_B.  Use the passive full-matter
                                 // quadrupole stream for post-contact extraction.

    // ---- full-matter Burke--Thorne 2.5PN radiation reaction (bt25) --------
    // Couples src/xcfc_rr_bt.* through src/xcfc_rr_bt_bridge.*.  Exact
    // instantaneous COM-centred Q/Qdot are accumulated from the particles'
    // fixed baryon masses; the CFC rho_Q quadrupole remains independent
    // comparison telemetry.  A nonmutating trapezoidal specific-impulse
    // proposal is reconstructed on trial state, validated, then committed.
    // There is no force multiplier, star tag, or contact switch; the module
    // refuses -- and the run then fails closed -- rather than degrade.
    // Preconditions enforced fail-closed at evolve() entry: binary hold,
    // metric_every == 1 with refresh_metric_sources and a certified endpoint
    // source route, implicit_kick2 (the endpoint transport velocity feeds the
    // kinematic gates), no combustion, no whole-operator/constrained-midpoint
    // route, no adaptive metric cadence, and no freeze/cowling.  Noncombusting
    // mixed-EOS binaries are supported through the cohesive endpoint-staging
    // route and use the explicit mixed-EOS recovery transaction.
    bool        rr_bt = false;
    int         rr_bt_frame_fit_samples = 32; // launch rows fitted into the
                                              // inertial tangent frame; >= 9
    // Post-activation evidence fade (owner decision 2026-08-18, default
    // OFF): an evidence-class refusal after activation cuts the force to
    // exact zero and the run continues, with re-qualification re-earned
    // through the startup contract.  OFF keeps the historical fail-closed
    // stop bit-identical.
    bool        rr_bt_fade = false;
    // Removal + reaction composition v2 (owner decision 2026-08-19, default
    // OFF): an escaper-removal compaction at the binary END-OF-STEP seam is
    // reported to the bt25 bridge as a receipted particle-set change; the
    // operator drops its application anchor and derivative history and
    // re-enters the STARTUP contract on the survivor set (zero-force
    // "requal" rows until it re-qualifies, fresh non-applying anchor, C2
    // ramp from zero; startup's bounded deadline and one-span derivative
    // wait apply again, and a fade composes as at any other time).  The
    // removed-J ledger (J_removed_*, dJ_removed_cum, jdec ts_removed) and
    // the applied-sink ledger (dJ_rr_*, jdec ts_bt) stay separate channels.
    // Requires rr_bt AND remove_escapers; OFF keeps the pair's upfront
    // refusal (remove_escapers_conflicts_rr_bt) and every off-path byte
    // identical.
    bool        rr_bt_requal_on_removal = false;
    std::string rr_bt_csv;       // per-step module telemetry (empty = off)
    // DIAGNOSTIC ANGULAR-MOMENTUM BRAKE (owner go 2026-08-18; HANDOFF
    // Sec. 0B validation-ladder item 0).  A COM-centered pure-torque
    // endpoint state edit removing Jz at the PRESCRIBED constant rate from
    // t >= diag_brake_start.  A parameter-study instrument answering "does
    // shedding J collapse this remnant, and how does the collapse time
    // scale" -- NEVER labelled, booked, or reported as radiated GW.  It
    // shares the applied-sink ledgers (dJ_rr_cum/dEps_rr_cum) so dJ_balance
    // and the eps budget keep closing, refuses composition with any
    // radiation reaction or GW extraction, and is default OFF with a
    // bit-identical off path (every branch gates on the flag).
    bool        diag_brake = false;
    double      diag_brake_jdot = 0.0;   // prescribed |dJz/dt| (> 0)
    double      diag_brake_start = 0.0;  // apply only at t >= this
};

// ------------------------------------------------------------------- samples
struct EvoSample {
    // Accepted evolution step at which this diagnostic snapshot was actually
    // sampled.  It is diagnostic metadata and deliberately does not enter the
    // archived physical-series determinism hash.
    long long sample_step = 0;
    double t = 0, dt = 0;
    double rho_core = 0;      // mass-weighted rho over rbar < 0.15 Rbar
    double rho_max  = 0;
    double vr_massw = 0;      // mass-weighted radial COORDINATE velocity w.rhat
    double vr_core  = 0;      // same, restricted to rbar < 0.5 Rbar
    double vrms     = 0;      // rms |w|
    double vmax     = 0;
    double eps_tot  = 0;      // sum m eps    (exactly conserved when alpha fixed)
    // sum_a m_a over the CURRENT particle set.  Without escaper removal this
    // is IDENTICALLY CONSTANT: m_a is never written after the initial data, so
    // any "drift" of it is zero BY CONSTRUCTION and says nothing whatever
    // about rest-mass conservation.  With EvoParams::remove_escapers it is
    // the sum over SURVIVORS — no longer constant, but STILL not a
    // conservation test (it just mirrors the removal receipt).  The checkable
    // conservation statement is now
    //     sum_m(survivors) + M0_removed_tot = M0(t=0),
    // and that IS checked, at every sample, to 1e-12 relative with a
    // compensated accumulator (EvoStats::M0_ledger_*).
    double M0_sum_m = 0;
    double Sr_tot   = 0;      // sum m (s.rhat)
    double r99      = 0;      // radius enclosing 99% of the rest mass / Rbar
    double rmax     = 0;      // outermost particle / Rbar
    double u_min    = 0, u_max = 0;
    double W_max    = 1;
    double psi_c    = 1, alpha_c = 1;
    double vrms_core = 0;     // rbar < 0.5 Rbar
    double vrms_surf = 0;     // rbar > 0.9 Rbar
    double uth_frac_massw = 0;// mass-weighted (u - u_cold)/u_cold
    double uth_frac_max   = 0;
    // recovery health, THIS diagnostic interval
    long long n_recov = 0, n_bisect = 0, n_uclamp = 0, n_uround = 0,
              n_subcold = 0, n_atm = 0, n_srescale = 0, n_taufloor = 0,
              n_nonfinite = 0, n_noconv = 0;
    // RECOVERY REFUSALS.  Carried at the same level as the repairs above,
    // because a run whose receipt reports every repair and no refusal reads as
    // healthy whether or not any refusal happened.  Identically zero for an EOS
    // with P_min == 0 and PrimPolicy::rho_valid_refuse off, i.e. for every run
    // to date; they exist so a cohesive EOS cannot ship into a receipt format
    // that has no place to say it was refused.
    long long n_nobracket = 0, n_rhodomain = 0;
    double dE_uclamp = 0, dE_taufloor = 0;
    double mean_iters = 0;
    double rho_atm_r  = 0;    // radius of the worst repaired particle / Rbar
    // --- L3 additions
    double rho_c_kern = 0;    // SPH kernel estimate of rho at the ORIGIN.  The
                              // rbar < 0.15 Rbar_init sphere used by rho_core is
                              // fixed in the INITIAL star's units, so once the
                              // star has expanded 1.9x it samples a shell, not
                              // the centre.  This one always samples the centre.
    double r50        = 0;    // radius enclosing 50% of the rest mass / Rbar
    double m_out_box  = 0;    // rest-mass fraction outside the metric grid
    double m_beyond_2R= 0;    // rest-mass fraction beyond 2 Rbar_init
    long long n_hclamp = 0;   // particles sitting at the h ceiling
    double u_th_tot   = 0;    // sum m (u - u_cold), the shock-heating budget
    double tensile_potential = 0; // artificial-stress potential ledger E_AS
                              // at the sampled force evaluation; exactly 0
                              // unless EvoParams::cohesive_tensile is armed
    double alpha_min  = 1;    // min lapse over particles (compactness proxy)
    // --- L4 V2 translating-star diagnostics.  Filled only for an explicitly
    //     selected init_drift_mode; the legacy diagnostic loop is untouched.
    double x_cm = 0, y_cm = 0, z_cm = 0;
    double beta_max = 0;
    double u_th_l1_from_t0 = 0; // sum m |uth_a(t)-uth_a(0)|
    long long boost_fullstep_diag_repairs = 0;
    // Report-only recovery classifications.  `subcold` means the recovered
    // state lies below the cold curve but was NOT modified; `u_roundoff` is
    // the separate tiny-roundoff class.  Keep their sum for receipt
    // continuity, but never call it a repair/floor.
    long long boost_fullstep_diag_subcold = 0;
    long long boost_fullstep_diag_u_roundoff = 0;
    long long boost_fullstep_diag_roundoff = 0;
    double boost_fullstep_diag_canonical_resid = 0;
    double dEps_metric_src_cum = 0;
    double dEps_metric_beta_cum = 0;
    double A_beta_cum = 0;      // sum_events sum_a m_a |s_i Delta beta^i|
    // --- repair energy actually handed to the state in THIS interval, measured
    //     as sum_a m_a (eps_after - eps_before) inside recover_all.  Exact.
    double dEps_repair = 0;
    // --- NON-VACUOUS REST-MASS / DENSITY-ESTIMATE CHECKS  (replacing the
    //     tautological M0 drift).  All three CAN fail; see below.
    //
    // (1) SPH DENSITY CONSISTENCY, i.e. the interpolant of unity:
    //         U_a = sum_b (m_b/D*_b) W(r_ab, h_a)
    //     The SPH mass integral  sum_a (m_a/D*_a) D*_a = sum_a m_a  is an
    //     identity and tests nothing.  What is NOT an identity is that the
    //     particle volumes V_a = m_a/D*_a tile space, i.e. that U_a = 1.  That
    //     is the discretisation error of the density estimate, it is exactly
    //     what "the density estimate integrates back to the rest mass" means
    //     at finite resolution, and it degrades whenever the distribution
    //     becomes disordered or h is clamped.
    double sph_unity_max_dev   = 0;   // max_a |U_a - 1|
    double sph_unity_massw_dev = 0;   // sum_a m_a |U_a - 1| / sum_a m_a
    // (2) THE h-D CONSTRAINT the density solver is supposed to satisfy,
    //         D*_a h_a^3 = m_a eta^3 .
    //     Violated exactly when h hits the hmax ceiling (where xcfc_id.cpp also
    //     forces Omega = 1 and the grad-h term is silently switched off), so
    //     this is the quantitative version of the n_hclamp counter.
    double sph_hD_max_resid    = 0;   // max_a |D*_a h_a^3/(m_a eta^3) - 1|
    double sph_hD_massw_resid  = 0;   // mass-weighted mean of the same
    // (3) REST MASS IMPLIED BY THE RECOVERED PRIMITIVES,
    //         M0_prim = sum_a m_a (psi_a^6 rho_a W_a / D*_a) ,
    //     which equals sum_a m_a identically UNLESS a repair has changed the
    //     rest-mass density without changing m_a - which is precisely what the
    //     atmosphere / non-finite reset does.  Reported as the relative error.
    double M0_prim_rel_err     = 0;
    // (4) BARYON LEDGER ON THE METRIC GRID (latest value at the metric cadence):
    //         ( dV sum_cells dep[D*]  -  sum_a m_a ) / sum_a m_a
    //     with dep[D*] the UN-normalised deposit of w = 1 (amp = m_a).  This is
    //     the grid-side rest-mass integral that never existed: the metric only
    //     ever received the renormalised wE/wS source deposits, whose mass
    //     closure holds by construction.  Captures kernel-quadrature error and
    //     box truncation, partial (support clipped) and total (particle out).
    double M0_dep_rel_err      = 0;
    // Rest-mass fraction beyond fixed fractions of the grid half-width L.
    // Recorded per sample because the ADM admissibility gate needs the RUN
    // MAXIMUM of the mass outside the extraction sphere, and the extraction
    // radius is only decided post-run.
    // F18 (2026-07-30): the three fractions BELOW 0.5 L exist because the ADM
    // vacuum leg needs an UPPER bound on m(> r_lo), and r_lo = max(1.1 r99,
    // 2 r50) * Rbar routinely falls inside 0.5 L on a settled star (L7_val
    // r_lo = 14.73 vs 0.5 L = 25.61).  With nothing recorded below 0.5 L the
    // gate fell back to m(> 0.5 L), which is a LOWER bound on m(> r_lo) --
    // the wrong direction -- and so claimed the strict 1e-3 tier on data that
    // could only support 1e-2.  Same single pass, three more entries.
    double m_beyond_L20 = 0, m_beyond_L30 = 0, m_beyond_L40 = 0,
           m_beyond_L50 = 0, m_beyond_L60 = 0, m_beyond_L70 = 0,
           m_beyond_L80 = 0, m_beyond_L90 = 0;
    // --- escaper removal (EvoParams::remove_escapers; both 0 when off):
    //     removals since the previous sample, and the cumulative removed
    //     rest mass at this instant (= EvoStats::M0_removed_tot).
    long long n_removed_interval = 0;
    double    M0_removed_cum     = 0;
    double    M0_outflow_cum     = 0;   // face-outflow ledger (bound loss)
    // --- BINARY SUPERPOSITION per-star instruments (BinaryConstantW only;
    // all identically zero on every other route, so pre-binary receipts stay
    // byte-identical under the emit-only-when-selected driver discipline).
    // Every origin-binned diagnostic above (rho_core, vr_core, r50/r99, the
    // core-health guard) reads a VACUUM at a binary's COM; these are the
    // two-star-safe replacements, recentred on the PER-GROUP mass-weighted
    // centroids each sample.  bin_rho_core_* uses the same 0.15 Rbar sphere
    // as rho_core but about the OWN star's centroid, over the OWN group's
    // particles only, so the companion can never leak into the estimate.
    double bin_xA = 0, bin_yA = 0, bin_zA = 0;    // star A mass-weighted centre
    double bin_xB = 0, bin_yB = 0, bin_zB = 0;    // star B mass-weighted centre
    double bin_rho_core_A = 0, bin_rho_core_B = 0;
    double bin_rho_max_A = 0, bin_rho_max_B = 0;  // per-group max recovered rho
    double bin_sep = 0;                           // |centre_A - centre_B|
    // Canonical binary J split at this accepted sample.  With group g's
    // baryon-mass centroid X_g and canonical momentum P_g=sum_a m_a s_a,
    //   J_orb = sum_g (X_g x P_g)_z,
    //   J_spin_g = sum_{a in g} m_a[(x_a-X_g) x
    //                    (s_a-P_g/M_g)]_z.
    // Their sum closes against the direct sum_a m_a(x_a x s_a)_z.  This is
    // emitted whether or not the experimental J projection is selected.
    double bin_J_total_canonical = 0;
    double bin_J_orb = 0;
    double bin_J_spin_A = 0, bin_J_spin_B = 0;
    double bin_J_split_residual = 0;
    // Literal Cartesian moments of the S*_i arrays consumed by the accepted
    // native constraint endpoint, paired with the particle canonical truth.
    // Populated only by the first-moment CM profile; no replay or alternate
    // observable enters this witness.
    bool bin_source_moments_valid = false;
    double bin_source_particle_Px = 0, bin_source_particle_Py = 0,
           bin_source_particle_Pz = 0;
    double bin_source_grid_Px = 0, bin_source_grid_Py = 0,
           bin_source_grid_Pz = 0;
    double bin_source_particle_Jx = 0, bin_source_particle_Jy = 0,
           bin_source_particle_Jz = 0;
    double bin_source_grid_Jx = 0, bin_source_grid_Jy = 0,
           bin_source_grid_Jz = 0;
    double bin_source_particle_P_l1 = 0, bin_source_particle_J_l1 = 0;
};

// Authoritative thermodynamic endpoint reduction.  This is deliberately kept
// separate from EvoSample: the latter is a historical monitoring stream whose
// t=0 row predates the verified-cold material transaction.  These two records
// are instead sampled (1) immediately after that transaction and (2) from the
// last accepted full-step primitive view.  No recovery or metric solve is
// performed to create the reduction.
//
// Array conventions are fixed and receipt-facing:
//   species: 0, 1
//   material_tag: Cold, Thermal, Subcold (NOT ExactJTag's enum values).
// Energies are baryon-weighted specific internal energies, sum_a m_a u_a.
// thermal_energy contains only the positive Thermal branch; the signed
// Subcold branch is explicit so internal = cold + thermal + subcold is a
// checkable identity rather than a cancellation hidden in a field name.
struct ThermoSummary {
    bool valid = false;                  // complete finite reduction
    bool authoritative_material = false;// ExactJ (tag,sigma) supplied
    // The compensated AV route represents the physical Thermal invariant as
    // sigma_hi + sigma_tail.  ExactJ consumes the normalized high word; the
    // signed low word is nevertheless part of the accepted thermodynamic
    // ledger and is included in thermal_energy/internal_energy below.
    bool authoritative_material_compensated = false;
    bool domain_valid = false;           // no EOS-domain violations
    bool causal_valid = false;           // EOS and ExactJ margins positive
    bool closure_valid = false;          // count, M0 and energy splits close
    long long sample_step = -1;
    double t = 0.0;
    long long particle_count = 0;

    double M0_total = 0.0;
    std::array<double,2> M0_species{};
    std::array<long long,3> particle_count_tag{};
    std::array<double,3> M0_tag{};
    std::array<std::array<long long,3>,2> particle_count_species_tag{};
    std::array<std::array<double,3>,2> M0_species_tag{};

    double internal_energy = 0.0;
    double cold_internal_energy = 0.0;
    double thermal_energy = 0.0;
    double thermal_unresolved_tail_energy = 0.0;
    double thermal_unresolved_tail_energy_abs = 0.0;
    double subcold_energy = 0.0;
    std::array<double,2> internal_energy_species{};
    std::array<double,2> cold_internal_energy_species{};
    std::array<double,2> thermal_energy_species{};
    std::array<double,2> thermal_unresolved_tail_energy_species{};
    std::array<double,2> subcold_energy_species{};

    double rho_min = 0.0, rho_max = 0.0;
    double pressure_min = 0.0, pressure_max = 0.0;
    double enthalpy_min = 0.0, enthalpy_max = 0.0;
    double cs2_min = 0.0, cs2_max = 0.0;
    // EOS causality is the strict characteristic bound 0 <= cs2 < 1.  The
    // ExactJ inversion additionally needs
    // d(D*)/d(rho) proportional to 1-v^2 cs2 to remain positive.
    double eos_causal_margin_min = 0.0;
    double exactj_causal_margin_min = 0.0;

    long long negative_pressure_count = 0;
    double negative_pressure_M0 = 0.0;
    long long below_surface_count = 0;
    double below_surface_M0 = 0.0;
    long long domain_violation_count = 0;
    double domain_violation_M0 = 0.0;
    long long acausal_count = 0;
    double acausal_M0 = 0.0;

    double alpha_min = 0.0;
    double alpha_at_rho_max = 0.0;
    double material_cache_u_residual_max = 0.0;
    long long material_sigma_tail_nonzero_count = 0;
    double material_sigma_tail_abs_max = 0.0;
    double material_sigma_tail_rel_max = 0.0;
    // |tail| divided by the directional spacing adjacent to sigma_hi.
    // A normalized round-to-nearest double-double has a value <= 0.5.
    double material_sigma_tail_ulp_fraction_max = 0.0;
    double material_sigma_tail_normalization_excess_max = 0.0;

    long long particle_count_species_closure = 0;
    long long particle_count_tag_closure = 0;
    long long particle_count_species_tag_closure = 0;
    double M0_species_closure = 0.0;
    double M0_tag_closure = 0.0;
    double M0_species_tag_closure = 0.0;
    double internal_energy_closure = 0.0;
};

struct EvoStats {
    long long steps = 0;
    int    metric_solves = 0;
    int    metric_solves_warm = 0;  // complete solve sets after the first update
    int    metric_updates = 0, metric_updates_warm = 0; // outer update calls
    double t_end = 0;
    ThermoSummary thermo_initial;
    ThermoSummary thermo_final;
    double seconds = 0;
    double sec_metric = 0, sec_sph_density = 0, sec_forces = 0,
           sec_recover = 0, sec_diag = 0, sec_other = 0;
    // Elliptic timing split used to cost L4.  sec_metric includes both pieces;
    // *_warm excludes the first complete set, whose X solve has no prior field.
    // Later persisted scalar/X/beta fields are warm; the exact-divergence D
    // auxiliary remains local zero-started scratch and is honestly included.
    double sec_metric_vec = 0;
    double sec_metric_warm = 0, sec_metric_vec_warm = 0;
    // Full metric-update wall time, overlapping sec_metric rather than adding
    // to it: includes deposits, tensor/source assembly, gradients, particle
    // interpolation and the grid baryon ledger as well as all elliptic solves.
    double sec_metric_wall = 0, sec_metric_wall_warm = 0;
    double dt_min = 0, dt_max = 0, dt_mean = 0;
    // conservation over the whole run
    // RENAMED from M0_rel_drift, which was read as "rest mass is conserved to
    // machine precision".  It is not a conservation test: S.M0_sum_m is
    // sum_a geom.m[a] over ALL particles and m_a is never modified during
    // evolution, so this is IDENTICALLY ZERO whatever the run did.  Proof:
    // one test receipt has stop_reason "diverged" and
    // eps_tot_rel_drift = 3.756e+07 and still reports 0 here.  With escaper
    // removal on it becomes -M0_removed_tot/M0_0 — the removal receipt read
    // back, still not an independent test.  The non-vacuous replacements are
    // the sph_* / M0_prim_* fields below and the M0_ledger_* CHECK.
    double M0_sum_m_rel_drift_TAUTOLOGICAL = 0;
    double eps_tot_rel_drift = 0;
    // totals
    long long n_recov = 0, n_bisect = 0, n_uclamp = 0, n_subcold = 0,
              n_atm = 0, n_srescale = 0, n_taufloor = 0, n_nonfinite = 0,
              n_noconv = 0;
    // RUN TOTALS OF THE TWO RECOVERY REFUSALS (see EvoSample).  Without these
    // the run-level aggregation could report zero repairs on a run in which
    // PrimStats::clean() and the trial-stage reject_mask were rejecting every
    // step, because nothing above carries a refusal.
    long long n_nobracket = 0, n_rhodomain = 0;
    // Atmosphere resets performed below the EOS's own domain edge -- a report,
    // not a refusal (PrimStats::n_atm_subdomain).  Non-zero means this run's
    // rho_atm is not matter on this EOS.
    long long n_atm_subdomain = 0;
    bool   blew_up = false;
    const char* stop_reason = "t_end";
    // --- L3 additions: WORST-CASE (per diagnostic interval) recovery load
    long long max_bisect_interval = 0, max_uclamp_interval = 0,
              max_atm_interval = 0, max_srescale_interval = 0,
              max_taufloor_interval = 0, max_noconv_interval = 0,
              max_nonfinite_interval = 0;
    long long n_uround = 0;
    long long max_hclamp = 0;
    double max_m_out_box = 0;
    // Repair AMOUNTS, now true energies (xcfc_prim.hpp Sec. 5).  Diagnostics:
    // they say WHICH repair spent the energy.  They are not the guard.
    double dE_uclamp_tot = 0, dE_taufloor_tot = 0, dE_atm_tot = 0;
    // The pre-fix quantity, accumulated in parallel so that every run carries
    // its own demonstration of the defect: this is what the old abort guard
    // compared against uclamp_abort * M0.
    double dE_uclamp_legacy_tot = 0;
    double W_max_run = 1, vmax_run = 0, alpha_min_run = 1;
    // Collapse-detector trigger state (EvoParams::binary_collapse_alpha).
    // detected=false is the normal case and must stay distinguishable from
    // "detected at t=0": the movie refuses to stamp on a marker it cannot
    // read, so these travel together or not at all.
    bool   collapse_detected = false;
    double collapse_t = 0.0, collapse_alpha_min = 1.0;
    double collapse_rho_core_A = 0.0, collapse_rho_core_B = 0.0;
    // Merged core-guard variable (EvoParams::binary_core_guard_merged_maxrho;
    // all false/0 with the flag off).  `latched` + `merged_t` say WHEN the
    // guard switched to the per-star maximum density; the A0/B0 references
    // and the end values let the receipt reproduce the last comparison.
    bool   core_guard_merged_latched = false;
    double core_guard_merged_t = 0.0;
    double core_guard_rho_max_A0 = 0.0, core_guard_rho_max_B0 = 0.0;
    double core_guard_rho_max_A_end = 0.0, core_guard_rho_max_B_end = 0.0;
    double dEps_metric_src = 0;   // sum m deps injected by the d_t(metric) source
    // Vector part of the same physical source ledger, plus its cumulative
    // absolute work.  Initialization passes are excluded by construction.
    double dEps_metric_beta_src = 0;
    double A_beta_metric_src = 0;
    // Counterfactual beta work evaluated, but not applied, by the V2 omission
    // mutant.  Physical beta ledgers above remain exactly zero in that arm.
    double dEps_metric_beta_src_counterfactual = 0;
    double A_beta_metric_src_counterfactual = 0;
    long long n_beta_metric_src_omitted = 0;

    // L4 whole-operator telemetry.  Every field stays at its default zero when
    // whole_operator_centered is false, providing direct inactive-allocation
    // and inactive-root receipts rather than relying on timings.
    bool whole_operator_selected = false;
    long long whole_accepted_steps = 0;
    // Activity witness for the implicit second half kick: the number of Picard
    // compute_forces passes actually executed.  Exactly
    // implicit_kick2_iters * steps when armed, and exactly 0 when off, so a
    // receipt cannot claim the fix ran when it did not.
    long long implicit_kick2_passes = 0;
    // One accepted-endpoint cache refresh follows the Picard passes per
    // completed implicit kick.  Kept separate so the work count is honest.
    long long implicit_kick2_endpoint_refreshes = 0;
    // max_a |s_1 - s_h - (dt/2) F_1| over the run: how far the accepted state
    // is from satisfying its own implicit equation.  Must be negligible
    // against the measured J error.
    double implicit_kick2_resid_max = 0.0;
    // Energy-equation sibling max_a |eps_1-eps_h-(dt/2)G_1|.  Both residuals
    // are evaluated with the accepted-endpoint force; non-finite is fatal.
    double implicit_kick2_eps_resid_max = 0.0;
    double implicit_kick2_resid_rel_max = 0.0;
    double implicit_kick2_eps_resid_rel_max = 0.0;
    // Generalized-leapfrog discriminator telemetry.  The Noether identity is
    // exact algebra for Jz=sum m (x s_y-y s_x):
    //   Delta Jz = h/2 [Tz(x_n,s_h)+Tz(x_1,s_h)].
    // Its residual therefore distinguishes an implementation/time-level bug
    // from the same-state particle/grid torque retained in `noether_torque`.
    bool generalized_leapfrog_selected = false;
    long long generalized_leapfrog_steps = 0;
    long long generalized_leapfrog_kick_iterations = 0;
    long long generalized_leapfrog_drift_iterations = 0;
    double generalized_leapfrog_kick_resid_rel_max = 0.0;
    double generalized_leapfrog_drift_resid_rel_max = 0.0;
    double generalized_leapfrog_noether_predicted_total = 0.0;
    double generalized_leapfrog_noether_residual_abs_max = 0.0;
    double generalized_leapfrog_noether_torque_abs_max = 0.0;
    double generalized_leapfrog_hydro_energy_predicted_total = 0.0;
    double generalized_leapfrog_hydro_energy_residual_abs_max = 0.0;
    double generalized_leapfrog_hydro_energy_rate_abs_max = 0.0;
    // Constrained-material midpoint telemetry.  Attempt counters include
    // scratch work and are algorithmic, not physical metric/energy ledgers.
    // Accepted-state ledgers below are updated once per atomic commit only.
    bool constrained_midpoint_selected = false;
    bool constrained_midpoint_assignment_transpose_selected = false;
    bool constrained_midpoint_first_moment_adjoint_selected = false;
    bool constrained_midpoint_verified_cold_seed_selected = false;
    long long constrained_midpoint_steps = 0;
    int constrained_midpoint_t0_h_clamped = 0;
    int constrained_midpoint_mid_h_clamped_max = 0;
    int constrained_midpoint_endpoint_h_clamped_max = 0;
    double constrained_midpoint_t0_hD_resid = 0.0;
    double constrained_midpoint_mid_hD_resid_max = 0.0;
    double constrained_midpoint_endpoint_hD_resid_max = 0.0;
    long long constrained_midpoint_t0_source_passes = 0;
    long long constrained_midpoint_iterations = 0;
    long long constrained_midpoint_mid_source_passes = 0;
    long long constrained_midpoint_endpoint_source_passes = 0;
    long long constrained_midpoint_material_maps = 0;
    // CM owns particle metric sampling through its strict transactional
    // C1/transpose batch.  Count generic samples deliberately skipped because
    // that strict batch would immediately overwrite every sampled field.
    long long constrained_midpoint_redundant_metric_samples_skipped = 0;
    long long constrained_midpoint_root_calls = 0;
    long long constrained_midpoint_root_failures = 0;
    ExactJStatus constrained_midpoint_first_root_failure = ExactJStatus::Ok;
    long long constrained_midpoint_first_root_failure_particle = -1;
    long long constrained_midpoint_root_newton_iters = 0;
    long long constrained_midpoint_root_bisect_iters = 0;
    int constrained_midpoint_root_worst_iters = 0;
    double constrained_midpoint_root_resid_max = 0.0;
    double constrained_midpoint_root_bracket_max = 0.0;
    long long constrained_midpoint_transaction_checks = 0;
    long long constrained_midpoint_transaction_passes = 0;
    long long constrained_midpoint_endpoint_cache_checks = 0;
    long long constrained_midpoint_endpoint_cache_passes = 0;
    long long constrained_midpoint_c1_sample_batches = 0;
    long long constrained_midpoint_c1_sample_batches_succeeded = 0;
    long long constrained_midpoint_c1_sampled_particles = 0;
    unsigned long long constrained_midpoint_c1_field_calls = 0;
    double constrained_midpoint_c1_min_stencil_margin =
        std::numeric_limits<double>::infinity();
    double constrained_midpoint_c1_min_alpha =
        std::numeric_limits<double>::infinity();
    double constrained_midpoint_c1_min_psi =
        std::numeric_limits<double>::infinity();
    long long constrained_midpoint_c1_first_failure_particle = -1;
    int constrained_midpoint_c1_first_failure_field = -1;
    long long constrained_midpoint_transpose_sample_batches = 0;
    long long constrained_midpoint_transpose_sample_batches_succeeded = 0;
    long long constrained_midpoint_transpose_sampled_particles = 0;
    unsigned long long constrained_midpoint_transpose_field_calls = 0;
    double constrained_midpoint_transpose_min_h_floor_margin =
        std::numeric_limits<double>::infinity();
    double constrained_midpoint_transpose_min_support_margin =
        std::numeric_limits<double>::infinity();
    double constrained_midpoint_transpose_min_alpha =
        std::numeric_limits<double>::infinity();
    double constrained_midpoint_transpose_min_psi =
        std::numeric_limits<double>::infinity();
    double constrained_midpoint_first_moment_zeroth_residual_max = 0.0;
    double constrained_midpoint_first_moment_residual_max = 0.0;
    double constrained_midpoint_first_moment_min_weight =
        std::numeric_limits<double>::infinity();
    long long constrained_midpoint_transpose_first_failure_particle = -1;
    int constrained_midpoint_transpose_first_failure_reason = -1;
    double constrained_midpoint_natural_dt_min =
        std::numeric_limits<double>::infinity();
    double constrained_midpoint_fixed_dt_margin_min =
        std::numeric_limits<double>::infinity();
    int constrained_midpoint_natural_dt_limiter = 0;
    bool constrained_midpoint_reversibility_executed = false;
    bool constrained_midpoint_reversibility_pass = false;
    double constrained_midpoint_reversibility_x_rel = 0.0;
    double constrained_midpoint_reversibility_s_rel = 0.0;
    bool constrained_midpoint_verified_cold_seed_applied = false;
    bool constrained_midpoint_verified_cold_seed_fixed_state_bit_identity = false;
    bool constrained_midpoint_verified_cold_seed_cache_valid = false;
    int constrained_midpoint_verified_cold_seed_failure_code = 0;
    long long constrained_midpoint_verified_cold_seed_first_failure_particle = -1;
    unsigned long long constrained_midpoint_verified_cold_seed_ulp_cap = 1024;
    unsigned long long constrained_midpoint_verified_cold_seed_max_ulp = 0;
    long long constrained_midpoint_preseed_cold = 0;
    long long constrained_midpoint_preseed_thermal = 0;
    long long constrained_midpoint_preseed_subcold = 0;
    long long constrained_midpoint_verified_cold_seed_root_calls = 0;
    long long constrained_midpoint_verified_cold_seed_root_failures = 0;
    ExactJStatus constrained_midpoint_verified_cold_seed_root_failure =
        ExactJStatus::Ok;
    double constrained_midpoint_verified_cold_seed_primitive_delta_signed = 0.0;
    double constrained_midpoint_verified_cold_seed_primitive_delta_abs = 0.0;
    double constrained_midpoint_verified_cold_seed_canonical_delta_signed = 0.0;
    double constrained_midpoint_verified_cold_seed_canonical_delta_abs = 0.0;
    long long constrained_midpoint_cold_seed_particles = 0;
    long long constrained_midpoint_seed_thermal = 0;
    long long constrained_midpoint_seed_subcold = 0;
    long long constrained_midpoint_cold_seed_roots = 0;
    bool constrained_midpoint_cold_seed_certified = false;
    double constrained_midpoint_cold_seed_abs_max = 0.0;
    double constrained_midpoint_cold_seed_rel_max = 0.0;
    double constrained_midpoint_t0_rsrc = 0.0;
    double constrained_midpoint_x_resid_rel_max = 0.0;
    double constrained_midpoint_s_resid_rel_max = 0.0;
    double constrained_midpoint_mid_rsrc_max = 0.0;
    double constrained_midpoint_endpoint_rsrc_max = 0.0;
    double constrained_midpoint_raw_dJ_total = 0.0;
    double constrained_midpoint_solver_residual_prediction_total = 0.0;
    double constrained_midpoint_solver_residual_prediction_abs_max = 0.0;
    double constrained_midpoint_noether_predicted_total = 0.0;
    double constrained_midpoint_noether_residual_abs_max = 0.0;
    double constrained_midpoint_noether_torque_abs_max = 0.0;
    double constrained_midpoint_eps_derived_total = 0.0;
    // Counterfactual only: derived endpoint eps change minus dt*G_mid.  This
    // exposes the energy equation discarded by the material formulation; it
    // is not booked into the evolved state or ADM ledger.
    double constrained_midpoint_G_counterfactual_signed_total = 0.0;
    double constrained_midpoint_G_counterfactual_abs_total = 0.0;
    double constrained_midpoint_G_counterfactual_abs_step_max = 0.0;
    // Exact metric-work/source fixed-point telemetry.  A map is one exact
    // material re-pairing after one hierarchy call; passes counts hierarchy
    // calls, while steps counts accepted KDK metric seams.
    long long exact_metric_work_steps = 0;
    long long exact_metric_work_passes = 0;
    long long exact_metric_work_maps = 0;
    long long exact_metric_work_branch_changes = 0;
    long long exact_metric_work_root_failures = 0;
    double exact_metric_work_rsrc_first_max = 0.0;
    double exact_metric_work_rsrc_final_max = 0.0;
    double exact_metric_work_root_resid_max = 0.0;
    // EXPERIMENTAL accepted-endpoint Jz projection telemetry. `raw` is the
    // correction requested before projection (target-J_pre); the more physical
    // preprojection_defect is its negative, J_pre-target, accumulated along
    // the projected trajectory. `applied` is the measured state edit after
    // rounded writes. `linear_power` is sum m w_i delta s_i: it should be at
    // reduction roundoff but is only the first variation of energy.  The
    // orbital/internal split uses the immutable binary_nA membership and each
    // star's instantaneous mass centroid at the edited endpoint.
    long long J_projection_steps = 0;
    long long J_projection_power_fallback_steps = 0;
    double J_projection_raw_total = 0.0;
    double J_projection_preprojection_defect_total = 0.0;
    double J_projection_preprojection_defect_abs_total = 0.0;
    double J_projection_preprojection_defect_abs_step_max = 0.0;
    double J_projection_applied_total = 0.0;
    double J_projection_abs_total = 0.0;
    double J_projection_orbital_A_total = 0.0;
    double J_projection_orbital_B_total = 0.0;
    double J_projection_spin_A_total = 0.0;
    double J_projection_spin_B_total = 0.0;
    double J_projection_dPx_A_total = 0.0;
    double J_projection_dPy_A_total = 0.0;
    double J_projection_dPx_B_total = 0.0;
    double J_projection_dPy_B_total = 0.0;
    double J_projection_net_impulse_abs_max = 0.0;
    double J_projection_split_residual_abs_max = 0.0;
    double J_projection_rel_step_max = 0.0;
    double J_projection_ds_rel_max = 0.0;
    // Backward-compatible name; this is linear power, not a finite energy.
    double J_projection_power_abs_max = 0.0;
    double J_projection_residual_abs_max = 0.0;
    // Shadow-metric probe results (EvoParams::shadow_metric_at).  Torques are
    // the SIGNED global z-torque per channel; _h is on the production metric
    // M(x_1,s_h), _e on the endpoint-sourced metric M(x_1,s_1), both evaluated
    // at the SAME accepted momentum s_1 with primitives rebuilt from scratch.
    long long endpoint_metric_source_steps = 0;
    long long metric_source_refresh_steps = 0;
    long long endpoint_force_refresh_steps = 0;
    bool   shadow_done = false;
    double shadow_T_alpha_h = 0, shadow_T_alpha_e = 0;
    double shadow_T_psi_h = 0,   shadow_T_psi_e = 0;
    double shadow_T_beta_h = 0,  shadow_T_beta_e = 0;
    double shadow_T_drift_h = 0, shadow_T_drift_e = 0;
    // RMS response of the sampled fields between the two solves.
    double shadow_d_psi_rms = 0, shadow_d_alpha_rms = 0, shadow_d_beta_rms = 0;
    double shadow_d_gpsi_rms = 0, shadow_d_galpha_rms = 0;
    // |sum d_tau| / sum |d_tau| for the drift channel: distinguishes a weak
    // field response from a large local one that cancels in the global torque.
    double shadow_drift_cancellation = 0;
    double shadow_dt = 0;
    long long whole_fixed_metric_steps = 0;
    int whole_centered_grid_fields_allocated = 0;
    unsigned long long whole_centered_grid_capacity = 0;
    long long whole_history_rolls = 0;
    long long whole_fast_seed_steps = 0;
    long long whole_bootstrap_steps = 0;
    long long whole_source_fallback_steps = 0;
    long long whole_bad_ratio_fallbacks = 0;
    long long whole_bad_field_fallbacks = 0;
    long long whole_hierarchy_calls = 0;
    long long whole_hierarchy_fast_calls = 0;
    long long whole_hierarchy_startup_calls = 0;
    // Deliberate post-first source-map passes in the fully iterated controlled
    // triad.  These are not source fallbacks; keeping a separate category
    // makes the no-fallback receipt literal.
    long long whole_hierarchy_controlled_iteration_calls = 0;
    long long whole_hierarchy_fallback_calls = 0;
    long long whole_shadow_hierarchy_calls = 0;
    double whole_sec_update_wall = 0;
    double whole_sec_predictor = 0;
    double whole_sec_hierarchy = 0;
    double whole_sec_hierarchy_scalar_solve = 0;
    double whole_sec_hierarchy_vector_solve = 0;
    double whole_sec_hierarchy_overhead = 0;
    double whole_sec_j_apply = 0;
    double whole_sec_replay = 0;
    double whole_sec_endpoint_rhs = 0;
    double whole_sec_redeposit_reduce = 0;
    double whole_rsrc_first_max = 0;
    double whole_rsrc_accepted_max = 0;
    double whole_dt_ratio_min = 0, whole_dt_ratio_max = 0;
    bool whole_restore_hash_pass = false;
    bool whole_grid_history_hash_pass = false;
    long long whole_restore_hash_checks = 0;
    long long whole_restore_hash_passes = 0;
    long long whole_grid_history_hash_checks = 0;
    long long whole_grid_history_hash_passes = 0;
    long long whole_predictor_j_maps = 0;
    long long whole_iteration_j_maps = 0;
    long long whole_accepted_j_maps = 0;
    long long whole_j_calls = 0;
    long long whole_j_same_metric = 0;
    long long whole_j_thermal = 0, whole_j_cold = 0, whole_j_subcold = 0;
    long long whole_j_branch_changes = 0;
    long long whole_j_root_failures = 0, whole_j_negative_u = 0;
    long long whole_j_density_domain = 0;
    long long whole_j_noncausal = 0, whole_j_lorentz_limit = 0;
    long long whole_j_newton_iters = 0, whole_j_bisect_iters = 0;
    int whole_j_worst_iters = 0;
    double whole_j_max_residual = 0;
    double whole_j_max_bracket_width = 0;
    double whole_j_min_target_u = 0;
    double whole_j_min_causal_margin = 0;

    // V4 rot-hold selector flag, emitted into HOLD receipts only (key
    // "hold_selected_evolve", written for success and failure receipts
    // alike); a pure --bu-star receipt gains no key, preserving flag-off
    // bit-identity.  Stays false whenever the selector is off.
    bool   rot_hold_selected = false;
    // V4-C sibling echo: true only when the loop actually armed the frozen
    // (Cowling) resample-only hold.  Emitted as "hold_cowling_selected_evolve"
    // in COWLING hold receipts only; every other receipt gains no key.
    bool   rot_hold_cowling_selected = false;
    // V4 C1-gradient sibling echoes (EvoParams::rot_hold_c1_beta/_all), same
    // key discipline: emitted in C1 hold receipts only, so every pre-C1 hold
    // receipt stays byte-identical.  beta_selected is true whenever the SHIFT
    // derivative matrix is C1-sampled (i.e. under EITHER selector, since
    // c1_all includes stage 1); all_selected additionally certifies the
    // scalar (alpha/psi) gradient switch.
    bool   rot_hold_c1_beta_selected = false;
    bool   rot_hold_c1_all_selected = false;
    // Boundary-fallback tallies for the C1 hold (see the EvoParams comment):
    // exact count of per-particle-per-field GRADIENT samples that fell back
    // to trilerp_grad because the 4^3 C1 stencil did not fit (or the sampler
    // refused a non-finite/non-positive node).  Deterministic (independent of
    // thread schedule); identically 0 with the flags off, and expected 0 on
    // the BU holds -- nonzero means particles reached the 2-cell boundary
    // margin and the arm's operator was locally the flag-off one.
    long long rot_hold_c1_beta_stencil_fallbacks = 0;
    long long rot_hold_c1_scalar_stencil_fallbacks = 0;
    // VALUE/GRADIENT CONSISTENCY REPAIR echo + its own tally
    // (EvoParams::rot_hold_c1_consistent).  The tally counts the per-particle
    // per-field VALUE samples that fell back to trilerp because the C1
    // stencil was refused -- those particles ran the flag-off (also
    // consistent) pair, so a nonzero count is not a mixed-sampler warning,
    // it is the size of the boundary shell that did not get the repair.
    // Counted separately from the gradient tally so the two cannot be
    // confused in a receipt.
    bool   rot_hold_c1_consistent_selected = false;
    long long rot_hold_c1_value_stencil_fallbacks = 0;
    // Echo of the scalar reconstruction-mode diagnostic
    // (EvoParams::rot_hold_c1_scalar_direct): true only when stage 2 actually
    // ran its scalar samples in Direct mode instead of LogPositive.
    bool   rot_hold_c1_scalar_direct_selected = false;

    // BINARY SUPERPOSITION selector echoes (EvoParams::init_drift_mode ==
    // BinaryConstantW / EvoParams::binary_hold).  Same key discipline as
    // rot_hold_selected: emitted into BINARY receipts only (success AND
    // failure alike, so the driver's seam cross-check can refuse to score a
    // mis-armed run); every other receipt gains no key and stays
    // byte-identical.  Both stay false whenever the selector is off.
    bool   binary_selected = false;
    bool   binary_hold_selected = false;
    // True iff the selected binary target is constant orthonormal Eulerian
    // velocity.  Under this selector init_drift_w_resid stores max|vhat-vhat0|
    // (the field name is retained for receipt compatibility); otherwise it is
    // the historical max|w-U| coordinate-transport residual.
    bool   binary_constant_eulerian_selected = false;
    // Cohesive cold matter has no admissible sub-cold buffer: the ordinary
    // KDK half-kicked eps paired with a fully drifted D* can lie O(dt) below
    // u_cold even for an exactly cold state.  The synchronized cohesive route
    // therefore evaluates metric sources/forces on an explicit full-endpoint
    // predictor, applies the same solved metric-work increment to the stored
    // half state, and lets the implicit kick close the accepted endpoint.
    // This is time staging, not a cold-floor repair; no canonical variable is
    // clamped.  These receipts prove that route was actually used.
    bool cohesive_endpoint_predictor_selected = false;
    long long cohesive_endpoint_predictor_steps = 0;
    double cohesive_endpoint_predictor_canonical_residual_max = 0.0;
    // Low-cost entropy/material formulation used by the admitted cohesive
    // route.  The branchwise invariant (cold or positive thermal sigma) is the
    // evolved thermodynamic coordinate; canonical epsilon is reconstructed by
    // a per-particle scalar root before every source/force evaluation.  No
    // elliptic solve is added.  Artificial-viscosity heat may be advanced by
    // the explicitly selected pairwise entropy source below.  Conductivity and
    // radiation reaction remain refused until they have equally explicit
    // material/source ledgers.
    bool cohesive_material_formulation_selected = false;
    long long cohesive_material_maps = 0;
    long long cohesive_material_root_failures = 0;
    long long cohesive_material_branch_changes = 0;
    double cohesive_material_root_residual_max = 0.0;
    // Sum of m*(epsilon_derived-epsilon_previous) over every coordinate map.
    // This is map telemetry and may count reversible representation changes
    // more than once; it is not advertised as radiated or artificial energy.
    double cohesive_material_eps_coordinate_change = 0.0;
    bool cohesive_material_verified_cold_seed_applied = false;
    int cohesive_material_seed_failure_code = 0;
    long long cohesive_material_seed_first_failure_particle = -1;
    unsigned long long cohesive_material_seed_ulp_cap = 1024;
    unsigned long long cohesive_material_seed_max_normalized_ulp = 0;
    long long cohesive_material_seed_pre_cold = 0;
    long long cohesive_material_seed_pre_thermal = 0;
    long long cohesive_material_seed_pre_subcold = 0;
    long long cohesive_material_seed_normalized_thermal = 0;
    long long cohesive_material_seed_normalized_subcold = 0;
    long long cohesive_material_seed_retained_thermal = 0;
    long long cohesive_material_seed_retained_subcold = 0;
    bool cohesive_material_seed_fixed_state_bit_identity = false;
    double cohesive_material_seed_primitive_delta_signed = 0.0;
    double cohesive_material_seed_primitive_delta_abs = 0.0;
    double cohesive_material_seed_canonical_delta_signed = 0.0;
    double cohesive_material_seed_canonical_delta_abs = 0.0;
    bool cohesive_material_av_entropy_selected = false;
    // Physical commits count the two accepted half-kicks.  Predictor/Picard
    // transactions are reported separately and never accumulate into the
    // authoritative material state or the committed-update counter.
    long long cohesive_material_av_entropy_updates = 0;
    long long cohesive_material_av_attempted_half_kicks = 0;
    long long cohesive_material_av_hydro_accepted_half_kicks = 0;
    long long cohesive_material_av_predictor_builds = 0;
    long long cohesive_material_av_trial_builds = 0;
    long long cohesive_material_av_residual_builds = 0;
    long long cohesive_material_av_cold_to_thermal = 0;
    long long cohesive_material_av_failures = 0;
    long long cohesive_material_av_compensated_adds = 0;
    long long cohesive_material_av_binary64_stalls_rescued = 0;
    long long cohesive_material_av_tail_only_updates = 0;
    long long cohesive_material_av_carry_updates = 0;
    int cohesive_material_av_failure_code = 0;
    long long cohesive_material_av_first_failure_particle = -1;
    double cohesive_material_av_heat_min = 1.0e300;
    double cohesive_material_av_heat_max = 0.0;
    double cohesive_material_av_sigma_increment_max = 0.0;
    double cohesive_material_av_sigma_max = 0.0;
    double cohesive_material_av_sigma_resid_max = 0.0;
    double cohesive_material_av_sigma_resid_rel_max = 0.0;
    double cohesive_material_av_sigma_tail_resid_max = 0.0;
    double cohesive_material_av_sigma_tail_resid_rel_max = 0.0;
    double cohesive_material_av_sigma_tail_abs_max = 0.0;
    double cohesive_material_av_sigma_tail_rel_max = 0.0;
    double cohesive_material_av_sigma_tail_ulp_fraction_max = 0.0;
    double cohesive_material_av_increment_residual_max = 0.0;
    bool cohesive_material_av_compensation_selftest_pass = false;
    bool cohesive_material_av_transaction_input_bit_identity = true;
    bool cohesive_material_av_tail_normalized = true;
    unsigned long long cohesive_material_av_state_hash_initial = 0;
    unsigned long long cohesive_material_av_state_hash_final = 0;
    bool cohesive_material_av_schedule_pass = false;
    bool cohesive_material_av_incomplete_step = false;
    // Checkpoints do not yet serialize sigma_tail.  Keep this false on the
    // compensated route so a restart can never silently discard the ledger.
    bool cohesive_material_av_restart_serialized = false;
    bool cohesive_material_av_restart_certifiable = false;
    long long cohesive_material_cold_tags_initial = 0;
    long long cohesive_material_thermal_tags_initial = 0;
    long long cohesive_material_subcold_tags_initial = 0;
    long long cohesive_material_cold_tags_final = 0;
    long long cohesive_material_thermal_tags_final = 0;
    long long cohesive_material_subcold_tags_final = 0;
    // Cohesive tensile stabilisation receipts.  *_selected echoes the armed
    // force; *_material_ledger_selected echoes the staging-route potential
    // accounting (EvoParams::cohesive_tensile doc).  All defaulted on every
    // pre-existing route and emitted only when the selector is on.
    bool cohesive_tensile_selected = false;
    bool cohesive_tensile_material_ledger_selected = false;
    double cohesive_tensile_potential_initial = 0.0;
    double cohesive_tensile_potential_final = 0.0;
    double cohesive_tensile_potential_max = 0.0;
    double cohesive_tensile_work_total = 0.0;
    // resid = (E_AS - E_AS0) + W_AS: coefficient drift + integrator error.
    // Receipted, never called matched.
    double cohesive_tensile_resid_max = 0.0;
    double cohesive_tensile_resid_final = 0.0;
    long long cohesive_tensile_pairs_max = 0;
    double cohesive_tensile_potential_budget = 0.0;
    bool cohesive_tensile_potential_budget_exceeded = false;

    // Baryon-conserving combustion receipts.  These fields remain defaulted
    // on every pre-existing route and are emitted only when the driver selected
    // combustion.  The complete event E/P/J accounting is retained in the
    // module ledger; species masses are independent sums over immutable
    // particle baryon weights, not inferred from gravitational mass.
    bool combustion_selected = false;
    bool combustion_runtime_hookup_complete = false;
    bool combustion_endpoint_split = false;
    long long combustion_steps = 0;
    // The front module commits atomically before the containing hydro step is
    // complete.  Keep module-level acceptance distinct from full KDK endpoint
    // acceptance so a later metric/root failure cannot masquerade as a
    // production conversion result.
    long long combustion_front_steps_hydro_committed = 0;
    long long combustion_events_hydro_committed = 0;
    long long combustion_events_pending_uncommitted = 0;
    bool combustion_adiabatic_event_canonical_bit_identity = true;
    // Event-time entropy split (EvoParams::combustion_av_event_time_split;
    // all false/0 with the flag off).
    bool combustion_av_split_selected = false;
    long long combustion_av_split_rebased_particles = 0;
    long long combustion_av_split_events = 0;
    double combustion_av_split_sigma_ratio_max = 0.0;
    // Prompt-radiation route (radiated_binding_fraction > 0): converted
    // particles legitimately change (s_i, epsilon), so bit identity is
    // enforced per particle on the UNCONVERTED set instead of on the whole
    // canonical arrays.  True on every adiabatic run by construction.
    bool combustion_unconverted_canonical_bit_identity = true;
    bool combustion_prompt_radiation_active = false;
    long long combustion_exposed_max = 0;
    double combustion_front_cfl_max = 0.0;
    int combustion_recommended_substeps_max = 1;
    int combustion_event_substeps_taken_max = 0;
    long long combustion_verified_cold_normalized = 0;
    unsigned long long combustion_verified_cold_ulp_max = 0;
    double combustion_species_M0_initial[2] = {0.0, 0.0};
    double combustion_species_M0_final[2] = {0.0, 0.0};
    double combustion_total_M0_initial = 0.0;
    double combustion_total_M0_final = 0.0;
    double combustion_first_ignition_t =
        std::numeric_limits<double>::infinity();
    double combustion_last_ignition_t =
        -std::numeric_limits<double>::infinity();
    std::uint64_t combustion_config_fingerprint = 0;
    std::uint64_t combustion_from_eos_fingerprint = 0;
    std::uint64_t combustion_to_eos_fingerprint = 0;
    CombustionFailure combustion_failure = CombustionFailure::None;
    CombustionLedger combustion_ledger;
    // Per-event ignition record for delivered-front-speed measurement (the
    // XCFC analogue of the Newtonian --burn-diag channel): coordinate time of
    // the event (exact within the substepped piece), particle index and
    // position at the event step, the fuel-state density/energy and the local
    // prescribed front speed evaluated on that fuel state.  At most one entry
    // per particle for the whole run.
    struct CombustionIgnition {
        double t = 0.0;
        // POSITION AT THE EVENT, not a key.  Escaper removal compacts every
        // per-particle array, so this index names a DIFFERENT particle after
        // any removal, and two records may legitimately carry the same one.
        // `id` below is the stable identity; join on that, never on `index`.
        long long index = -1;
        // Stable particle id (the same identity the snapshots and the escaper
        // events carry), taken from the validated front-state mirror.  This
        // is what makes the record survive a compaction, and it is why
        // --combustion-escaper-removal can compose the two at all.
        unsigned long long id = 0;
        double x = 0.0, y = 0.0, z = 0.0;
        double rho_fuel = 0.0, u_fuel = 0.0;
        // NaN when the speed-law re-evaluation on the fuel state failed --
        // distinguishable from a genuine zero prescribed speed.
        double v_front_local = 0.0;
        // Metric factors at the event, so the delivered-speed analysis can
        // convert coordinate chain speeds to proper-length / local-time
        // speeds instead of documenting the frame gap as a caveat.
        double psi = 1.0, alpha = 1.0, W = 1.0;
    };
    std::vector<CombustionIgnition> combustion_ignitions;
    // MERGER SHOCK CAPTURE echo (EvoParams::binary_av).  Same discipline: the
    // driver refuses to SCORE a run whose evolver arm did not actually arm the
    // AV it asked for.  False whenever the selector is off.
    bool   binary_av_selected = false;
    // max over the run of max_a mu_max_a, the Monaghan AV signal-speed
    // quantity (-mu, positive only for APPROACHING pairs).  Measured inside
    // take_sample, ONLY when binary_av is armed, so every other route pays
    // nothing and stays bit-identical.  This is the "did the AV branch
    // actually execute" receipt: the relativistic AV pair term had never run
    // in an evolving state before this switch existed (the only T0 fixture
    // that sets av_on = true is a STATIC star, where wdotr == 0 identically
    // and the branch is dead).  Exactly 0.0 means AV never fired.
    double binary_av_mu_max_run = 0.0;
    // Balsara/Morris-Monaghan production receipts.  These stay at their
    // defaults unless the corresponding selector is active; the driver emits
    // the detailed block only for a selected new operator.
    bool binary_av_balsara_selected = false;
    bool binary_av_time_dependent_alpha_selected = false;
    bool binary_av_gradient_is_eulerian_orthonormal = false;
    long long binary_av_gradient_evaluations = 0;
    double binary_av_div_min_run = std::numeric_limits<double>::infinity();
    double binary_av_div_max_run = -std::numeric_limits<double>::infinity();
    double binary_av_curl_max_run = 0.0;
    double binary_av_balsara_min_run = 1.0;
    double binary_av_balsara_max_run = 0.0;
    long long binary_av_alpha_attempted_half_kicks = 0;
    long long binary_av_alpha_hydro_accepted_half_kicks = 0;
    long long binary_av_alpha_predictor_builds = 0;
    long long binary_av_alpha_trial_builds = 0;
    long long binary_av_alpha_residual_builds = 0;
    long long binary_av_alpha_failures = 0;
    long long binary_av_alpha_roundoff_clamps = 0;
    int binary_av_alpha_failure_code = 0;
    long long binary_av_alpha_first_failure_particle = -1;
    double binary_av_alpha_initial_min = 0.0;
    double binary_av_alpha_initial_max = 0.0;
    double binary_av_alpha_final_min = 0.0;
    double binary_av_alpha_final_max = 0.0;
    double binary_av_alpha_min_run = std::numeric_limits<double>::infinity();
    double binary_av_alpha_max_run = 0.0;
    double binary_av_alpha_source_max_run = 0.0;
    double binary_av_alpha_tau_min_run =
        std::numeric_limits<double>::infinity();
    double binary_av_alpha_proper_dt_max_run = 0.0;
    double binary_av_alpha_residual_max = 0.0;
    double binary_av_alpha_residual_rel_max = 0.0;
    unsigned long long binary_av_alpha_state_hash_initial = 0;
    unsigned long long binary_av_alpha_state_hash_final = 0;
    bool binary_av_alpha_transaction_input_bit_identity = true;
    bool binary_av_alpha_schedule_pass = false;
    bool binary_av_alpha_incomplete_step = false;
    // No versioned checkpoint currently serializes this new N-vector.  A run
    // may be certified from t0, but a restart is explicitly non-certifiable.
    bool binary_av_alpha_restart_serialized = false;
    bool binary_av_alpha_restart_certifiable = false;

    // ---- ADAPTIVE METRIC CADENCE receipts (EvoParams::metric_adaptive; all
    // identically zero/false with the flag off, so pre-cadence receipts stay
    // byte-identical under the emit-only-when-selected driver discipline).
    // The per-solve ledger lives in EvoResult::adaptive_ts_*; these are the
    // run summaries the certification methodology compares against the k=1
    // reference (sawtooth amplitude via the per-solve deltas, eps budget and
    // baryon ledger via the existing instruments, cost via adaptive_k_mean).
    bool      metric_adaptive_selected = false;
    long long adaptive_solves = 0;       // measured in-loop solves
    long long adaptive_steps = 0;        // KDK steps governed by the controller
    double    adaptive_k_mean = 0;       // steps/solves = realized wall-cost
                                         // multiplier (metric ~99% of a step)
    long long adaptive_k_interval_max = 0; // longest realized interval (steps)
    long long adaptive_viol_count = 0;   // post-hoc >2x-tol events (forced k=1)
    long long adaptive_disp_triggers = 0;// early solves forced by displacement
    long long adaptive_sign_triggers = 0;// k=1 forced by d psi_c sign change
    double    adaptive_delta_ctrl_max = 0; // worst per-interval control delta

    // L4 V2 constant-w initial-data fixed point.  These counters are separate
    // from production timings so setup does not contaminate seconds/update.
    bool   init_drift_selected = false;
    bool   init_drift_converged = false;
    bool   init_drift_xyz_m_bit_identity = false;
    bool   init_drift_sph_state_bit_identity = false;
    bool   init_drift_recovery_clean = false;
    bool   init_drift_physical_ledgers_excluded = false;
    int    init_drift_iterations = 0;
    int    init_drift_metric_updates = 0;
    int    init_drift_metric_updates_warm = 0;
    int    init_drift_metric_solves = 0;
    int    init_drift_metric_solves_warm = 0;
    double init_drift_w_resid = 0;
    double init_drift_metric_resid = 0;
    double init_drift_source_resid = 0;
    double init_drift_identity_resid = 0;
    double init_drift_beta_max = 0;
    double init_drift_vhat_max = 0;
    double init_drift_causal_margin_min = 0;
    double init_drift_deposit_raw_mass_err_max = 0;
    double init_drift_deposit_prenorm_mass_err_max = 0;
    double init_drift_sec_wall = 0;
    double init_drift_sec_metric = 0;
    double init_drift_sec_metric_vec = 0;
    double init_drift_sec_metric_warm = 0;
    double init_drift_sec_metric_vec_warm = 0;
    double init_drift_sec_metric_wall = 0;
    double init_drift_sec_metric_wall_warm = 0;
    // Realized canonical group momenta after the binary ConstantW fixed point.
    // Unequal gravitational-mass launch velocities need not make these cancel
    // exactly once the extended relativistic stars are reconstructed.
    double binary_init_PAx = 0, binary_init_PAy = 0, binary_init_PAz = 0;
    double binary_init_PBx = 0, binary_init_PBy = 0, binary_init_PBz = 0;

    // ===================== THE EPS BUDGET (the authoritative check) ==========
    // sum_a m_a eps_a is written by exactly five things:
    //   (i)   the pairwise energy flux, which is antisymmetric by construction
    //         (ae[a] -= m_b E, ae[b] += m_a E) and therefore cancels EXACTLY;
    //   (ii)  the d_t(metric) source, accumulated exactly into dEps_metric_src
    //         in the same loop that applies it;
    //   (iii) the repairs written back by recover_all (and, in the diagnostic
    //         --isentropic mode, force_cold);
    //   (iv)  ESCAPER REMOVAL (EvoParams::remove_escapers), which lowers the
    //         total by exactly the removed particles' m eps, accumulated
    //         exactly into Eps_removed_tot at the point of removal.  Removal
    //         is NOT a repair — no energy is created or destroyed, it is
    //         carried off the books with a receipt — so it extends the
    //         DIFFERENCED residual and leaves the incremental one untouched:
    //   (v)   radiation reaction, whose G_RR half-kick increments are booked
    //         at the point of application into signed dEps_rr_tot.  Thus
    //             Delta(sum m eps) - dEps_metric_src - dEps_rr_tot
    //                 + Eps_removed_tot + Eps_outflow_tot
    //                 = dEps_repair_tot + dEps_forcecold_tot  (+ roundoff).
    // So the differenced combination above is (iii) plus flux roundoff, and
    // that identity is what exposed the broken dE_uclamp: on every clean
    // archived run it closes to 1e-11..1e-15, on L4_end6 it is 4.762e-3, i.e.
    // 3.1x the abort limit that run was allowed to pass.
    //
    // ACCUMULATED INCREMENTALLY, NOT DIFFERENCED.  Delta(sum m eps) is a
    // difference of two numbers of order 1 while the residual can be 1e-15, so
    // differencing totals at the end throws away every digit that matters.
    // Each term m_a (eps_after - eps_before) is instead formed at the point of
    // application, where both operands are within an ulp of each other, and
    // summed with Neumaier compensation.  eps_budget_residual_differenced below
    // is computed the naive way too, and reported ONLY as a cross-check.
    double dEps_repair_tot    = 0;  // (iii) recover_all, exact, incremental
    double dEps_forcecold_tot = 0;  // (iii) force_cold (--isentropic only)
    double eps_budget_residual_incr = 0;        // = repair + forcecold
    double eps_budget_residual_differenced = 0; // = Delta(sum m eps) - src
                                                //   - RR (+ removed/outflow)
    // The actual falsifier of the identity above.  Unlike either side alone,
    // this must be at accumulation/differencing roundoff on a clean run.
    double eps_budget_identity_closure = 0;     // differenced - incremental
    // Self-check: do the per-repair AMOUNTS add up to the energy the state
    // actually gained?  |sum dE_* - dEps_repair_tot| / max(|dEps_repair_tot|,.)
    // A large value means a repair path exists that nobody is accounting for.
    double repair_attrib_rel_err = 0;

    // ============ NON-VACUOUS REST-MASS CHECKS (see EvoSample) ==============
    double sph_unity_max_dev_run   = 0;   // worst over the run
    double sph_unity_massw_dev_run = 0;   // worst over the run
    double sph_unity_massw_dev_final = 0;
    double sph_hD_max_resid_run    = 0;
    double sph_hD_massw_resid_run  = 0;
    // Per-call GradH closure returned at the ordinary live KDK density seam.
    // Unlike sph_hD_* above, this is evaluated every live step, distinguishes
    // intentional hmax caps from uncapped max-iteration exhaustion, and owns a
    // fail-closed gate before recovery/deposition.  Experimental integrators
    // do not contribute to these fields.
    long long sph_gradh_live_calls = 0;
    long long sph_gradh_live_max_iterations_used = 0;
    long long sph_gradh_live_max_capped = 0;
    long long sph_gradh_live_uncapped_exhausted = 0;
    long long sph_gradh_live_nonfinite = 0;
    double sph_gradh_live_max_target_rel_resid = 0;
    double sph_gradh_live_max_uncapped_target_rel_resid = 0;
    double M0_prim_rel_err_max     = 0;   // worst |.| over the run
    double M0_prim_rel_err_final   = 0;
    // (4) THE DEPOSITED SOURCE FIELD's own mass integral.  CAUTION: with
    // normalise=true (the source deposits) the deposit() RETURN closes to
    // roundoff BY CONSTRUCTION — each in-box particle is renormalised to
    // deposit its full weight — so this field only detects particles whose
    // support misses the grid entirely.  Measured 1e-14 on every archived run
    // that records it; kept for continuity, it is NOT the quadrature error.
    // Zero in --cowling / --exact-metric runs, which never deposit.
    double deposit_raw_mass_err_max = 0;
    // (4a) The HONEST version: the PRE-normalisation mass error of the wE
    // source deposit (kernel quadrature + support clipping at the box edge),
    // i.e. what the renormalisation silently corrects.  Worst |.| over the run.
    double deposit_prenorm_mass_err_max = 0;
    // (5) BARYON LEDGER ON THE METRIC GRID (see EvoSample::M0_dep_rel_err):
    // un-normalised D* deposit integrated back against sum m_a.  This is the
    // first non-vacuous grid-side rest-mass check this code has had.  Stays
    // consistent through ESCAPER REMOVAL automatically: both the deposit
    // (over the current p.geom) and the reference sum m_a are formed from the
    // SAME post-compaction particle set at every solve, so the two sides
    // shrink together.
    double M0_dep_grid_rel_err_t0    = 0;
    double M0_dep_grid_rel_err_max   = 0;   // worst |.| over the run
    double M0_dep_grid_rel_err_final = 0;   // last metric solve

    // ================= ESCAPER-REMOVAL RECEIPTS (remove_escapers) ===========
    // Exact, Kahan-compensated at the point of removal, so the two ledgers
    // keep closing BY CONSTRUCTION:
    //   rest mass:  sum_m(survivors) + M0_removed_tot = M0(t=0),
    //     CHECKed at every sample to 1e-12 relative (M0_ledger_* below);
    //   energy: the extended differenced eps-budget identity above.
    long long n_removed_tot  = 0;
    double M0_removed_tot    = 0;   // sum of removed m
    double Eps_removed_tot   = 0;   // sum of removed m * eps at removal
    // OUTFLOW CHANNEL (face crossing, ANY eps — see ESC_OUTFLOW_FRAC in the
    // cpp).  Separate ledger: outflow of BOUND material is a measured
    // systematic of the finite box, not ejecta; the split keeps the ejecta
    // number honest and gives the error budget its entry.  Both ledgers enter
    // the extended identities:
    //   rest mass: sum_m + M0_removed_tot + M0_outflow_tot = M0(t=0)
    //   eps:       Delta(sum m eps) - dEps_metric_src - dEps_rr_tot
    //              + Eps_removed_tot + Eps_outflow_tot -> repairs
    long long n_outflow_tot  = 0;
    double M0_outflow_tot    = 0;
    double Eps_outflow_tot   = 0;
    double M0_ledger_rel_err_max = 0;  // worst |sum m + removed - M0_0| / M0_0
    bool   M0_ledger_pass    = true;   // every sample within ESC_LEDGER_TOL
    // ADVISORY, ONE RELEASE ONLY (F11 item b).  The receipts above book the
    // REDEFINED eps (E), which is what "energy at infinity carried off" means.
    // These carry the OLD beta = 0 expression alongside so the L3 archive's
    // ADM-vs-receipts consistency check (-4.05% vs -3.12% +- 2%) stays
    // comparable across the redefinition.  With vector_sector off they are
    // identical to the ledgers above by construction.  Delete after one
    // release; they are not part of any identity.
    double Eps_removed_code_tot = 0;
    double Eps_outflow_code_tot = 0;
    // ---- BINARY END-OF-STEP SEAM EXTENSION (2026-08-19; all zero / empty
    // when the seam never arms, i.e. on every non-binary route and with the
    // flag off).  Angular momentum is booked TWICE, deliberately:
    //   J_removed_*   per-particle Kahan sums of m (x s_y - y s_x) at the
    //                 values in hand at removal (jdec_torque_term rounding-
    //                 barrier discipline), split by channel; this is "what
    //                 left" and is what the events-CSV cross-check reproduces
    //                 to 1e-12 (hold_escaper_events_ledger_pass).
    //   dJ_removed_cum  the cumulative EXACT change of the pinned J
    //                 reduction across the compactions (sum of
    //                 J_post - J_pre, Kahan-carried).  This is the number the
    //                 J-constraint target, the jdec ts_removed channel and
    //                 diag.csv's dJ_balance consume, so those identities
    //                 close by construction; it differs from -J_removed_tot
    //                 only by serial-sum roundoff.
    double J_removed_tot         = 0;   // both channels, what left
    double J_removed_esc_tot     = 0;   // certified-escaper channel
    double J_removed_outflow_tot = 0;   // face-outflow channel
    double P_removed_tot[3]      = {0, 0, 0};   // sum of removed m s_i
    double dJ_removed_cum        = 0;
    // Live star-A prefix count at run end (stable compaction preserves the
    // [0, nA) origin contract; removed indices < live nA decrement it).
    // -1 = the binary seam never armed.
    long long esc_nA_live_final  = -1;
    // Per-removal event record, pushed inside the pass at the values in hand
    // (burn_ignitions.csv mechanics; the driver writes escaper_events.csv
    // with the accretion.csv column precedent).  This is the reconstruction
    // record for pre-removal analysis tools that assume constant N
    // (analysis/reader.py:43-46, analysis/baryons.py).
    struct EscaperEvent {
        double t = 0.0;
        long long step = 0;
        long long id = -1;      // persistent id = t=0 array index
        int star = 0;           // origin star at removal: 0 = A, 1 = B
        int channel = 0;        // 1 = certified escaper, 2 = face outflow
        double m = 0.0, eps = 0.0;
        double x = 0.0, y = 0.0, z = 0.0;
        double wx = 0.0, wy = 0.0, wz = 0.0;   // coordinate velocity
        double dJz = 0.0;                      // m (x s_y - y s_x)
        double dPx = 0.0, dPy = 0.0, dPz = 0.0;   // m s_i
    };
    std::vector<EscaperEvent> escaper_events;

    // ================= SNAPSHOT RECEIPTS (EvoParams::snap_every) ============
    // All zero / false with the flag off, and then they are not merely zero by
    // accident: `snapshots_selected` false is the positive statement that the
    // writer never armed, which is what a driver-side seam cross-check needs.
    bool      snapshots_selected  = false;
    long long snapshots_written   = 0;   // v4 files (each with an eps sidecar)
    double    snapshot_t_first    = 0;   // code time of snap_0000
    double    snapshot_t_last     = 0;   // code time of the LAST file written
    // Set when the writer REFUSED a frame (non-finite column, h <= 0, m <= 0,
    // rho < 0, short write, index overflow).  The run then stops fail-closed
    // with stop_reason "snapshot_refused": a movie that silently skips the
    // frames where the state went bad is the worst possible instrument, and a
    // file that fails analysis/reader.py's plausibility test is not rejected
    // by that reader -- it is silently REINTERPRETED as array-of-structs and
    // rendered as physics.  Refusing at the writer is the only place the lie
    // can be caught.
    const char* snapshot_refuse_reason = "";
    long long snapshot_refuse_index    = -1;

    // ============ ADM MASS FROM THE CONFORMAL-FACTOR FALL-OFF ===============
    // (adm_falloff_mass below; see its comment for the estimator.)  Filled on
    // the HOLD routes (rot_hold || binary_hold) at the t = 0 fixed point and
    // again at loop exit, so a driver can quote a conservation law rather than
    // a self-proving budget: CFC/XCFC is conformally flat and therefore
    // carries NO gravitational radiation, so with no matter leaving the grid
    // M_ADM is exactly conserved and any drift here is numerical.  This is the
    // independent energy check the binary route never had -- its eps-budget
    // residual is machine-zero BY CONSTRUCTION (the d_t(metric) source is
    // accumulated into its own ledger inside the loop that applies it), so it
    // is structurally blind to an error in the source itself.
    //
    // `measured` false means the route never armed it; 0.0 is then the absence
    // of a measurement and must never be read as a mass.  A NON-VACUUM
    // extraction shell makes these numbers biased low by O(m_exterior), which
    // is why the radius is receipted alongside them.
    bool   M_adm_falloff_measured = false;
    double M_adm_falloff_t0       = 0;
    double M_adm_falloff_end      = 0;
    double M_adm_falloff_radius   = 0;   // absolute r of the six axis points
    // SHELL-AVERAGED companions (adm_falloff_mass_sphavg): same radius, same
    // sampler, cubature with no preferred axis.  Filled by the same two
    // readings so the pair can be compared at both ends of a run; the spread
    // between the six-axis and shell numbers is the honest orientation error
    // bar on this check, and it is the reason a drift smaller than that
    // spread must not be quoted as a measurement.
    double M_adm_falloff_sphavg_t0  = 0;
    double M_adm_falloff_sphavg_end = 0;
    // Constraint-volume companion.  Integrating the Hamiltonian-constraint
    // source gives the asymptotic monopole of THAT CONSTRAINT SOLVE directly,
    //
    //   M_ADM = integral [ E*/psi + Ahat_ij Ahat^ij/(16 pi psi^7) ] d^3x.
    //
    // Unlike either finite-radius falloff cubature this has no shell-angle
    // aliasing or residual finite-shell multipoles.  It still has finite-box
    // error, including the truncated exterior Ahat^2 tail.  It is evaluated
    // from the exact source arrays used by the accepted metric solve, so
    // disagreement with the falloff readings diagnoses estimator/boundary
    // effects rather than being silently folded into an alleged energy loss.
    // At loop exit this
    // is the last post-drift, pre-kick2 (s_half-sourced) constraint state, NOT
    // a constraint replay of the accepted full-step matter state.  It is an
    // honest stage diagnostic but cannot by itself certify endpoint energy
    // conservation; the binary receipt states that phase explicitly.
    double M_adm_volume_t0  = 0;
    double M_adm_volume_end = 0;
    // --- radiation-reaction ledger (binary_rr).  Booked at the point of
    // application, like every other sink here, so it is a measurement rather
    // than a difference of two large numbers.  dJ_rr_tot is directly
    // comparable with the quadrupole prediction: that comparison is the
    // verification of the whole channel and needs no second run.
    double dJ_rr_tot     = 0;   // angular momentum removed, signed (< 0)
    double dEps_rr_tot   = 0;   // energy removed, signed (< 0)
    double rr_Gamma_last = 0;   // last drag coefficient
    double rr_Omega_last = 0;   // last MEASURED orbital frequency
    double rr_sep_last   = 0;   // last centroid separation
    long long rr_steps   = 0;   // steps on which the drag was applied

    // Full-matter quadrupole stream.  ``max_source_age_steps`` is zero for a
    // constraint solve at every accepted endpoint.  Nonzero rows remain useful
    // controls but are not certified waveform samples.  KDK rows are explicitly
    // phase-labelled post-drift/pre-kick2 even at age zero; CM rows are accepted
    // full-step endpoint constraints.
    bool gw_moments_selected = false;
    long long gw_moments_rows = 0;
    long long gw_moments_inconsistent_rows = 0;
    long long gw_moments_max_source_age_steps = 0;
    double gw_moments_trace_rel_max = 0.0;

    // --- Burke--Thorne 2.5PN (rr_bt) applied-force ledger and module gates.
    // The applied dJ/dEps ALSO accumulate into dJ_rr_tot/dEps_rr_tot above,
    // so dJ_balance and the eps budget read unchanged; the mirrors here keep
    // the bt25 channel separately auditable.  Ledger totals are the module's
    // own durable Ledger::totals at the last committed proposal; a failed
    // recovery, CSV write, or token check cannot leak prospective totals here.
    bool rr_bt_selected = false;
    long long rr_bt_rows = 0;            // rest-mass endpoint sources accepted
    // Rows before the causal multiscale/held-out derivative evidence is ready.
    // The launch-tangent reporting-frame fit proceeds independently and does
    // not gate the rest-mass reaction force.
    long long rr_bt_warmup_rows = 0;
    long long rr_bt_derivative_wait_rows = 0;
    long long rr_bt_startup_qualification_rows = 0;
    long long rr_bt_startup_qualification_resets = 0;
    long long rr_bt_startup_qualification_consecutive_rows_last = 0;
    bool rr_bt_startup_qualification_complete = false;
    double rr_bt_startup_qualification_deadline_start_time =
        std::numeric_limits<double>::quiet_NaN();
    double rr_bt_startup_qualification_start_time =
        std::numeric_limits<double>::quiet_NaN();
    double rr_bt_startup_qualification_duration = 0.0;
    double rr_bt_startup_qualification_required = 0.0;
    double rr_bt_startup_qualification_limit = 0.0;
    double rr_bt_derivative_wait_start_time =
        std::numeric_limits<double>::quiet_NaN();
    double rr_bt_derivative_wait_duration = 0.0;
    double rr_bt_derivative_wait_limit = 0.0;
    bool rr_bt_ever_ready = false;
    long long rr_bt_first_ready_step = -1;
    double rr_bt_first_ready_time =
        std::numeric_limits<double>::quiet_NaN();
    long long rr_bt_first_applied_step = -1;
    double rr_bt_first_applied_time =
        std::numeric_limits<double>::quiet_NaN();
    long long rr_bt_last_applied_step = -1;
    double rr_bt_last_applied_time =
        std::numeric_limits<double>::quiet_NaN();
    long long rr_bt_applied_steps = 0;   // steps with a trapezoidal impulse
    // Post-activation fade telemetry (all zero/absent with the flag off).
    long long rr_bt_faded_rows = 0;
    long long rr_bt_fade_intervals = 0;
    long long rr_bt_reactivations = 0;
    double rr_bt_fade_first_time =
        std::numeric_limits<double>::quiet_NaN();
    // Particle-set re-qualification telemetry (EvoParams::
    // rr_bt_requal_on_removal; all zero/absent with the flag off).
    long long rr_bt_requal_episodes = 0;
    long long rr_bt_requal_restarts = 0;
    long long rr_bt_requal_rows = 0;
    long long rr_bt_requal_reactivations = 0;
    long long rr_bt_requal_removed_particles = 0;
    long long rr_bt_requal_last_event_step = -1;
    double rr_bt_requal_last_event_time =
        std::numeric_limits<double>::quiet_NaN();
    double rr_bt_requal_first_time =
        std::numeric_limits<double>::quiet_NaN();
    long long rr_bt_requal_derivative_wait_rows = 0;
    bool rr_bt_requal_active_final = false;
    double rr_bt_requal_zero_force_time = 0.0;
    long long rr_bt_requal_source_change_resets = 0;
    // Diagnostic angular-momentum brake telemetry (EvoParams::diag_brake;
    // all zero/NaN with the flag off).
    long long diag_brake_steps = 0;
    double diag_brake_dJz_tot = 0.0;
    double diag_brake_dEps_tot = 0.0;
    double diag_brake_first_time =
        std::numeric_limits<double>::quiet_NaN();
    double diag_brake_last_time =
        std::numeric_limits<double>::quiet_NaN();
    double diag_brake_net_impulse_rel_max = 0.0;
    double diag_brake_prescription_defect_rel_max = 0.0;
    double diag_brake_work_defect_rel_max = 0.0;
    long long rr_bt_nodes_last = 0, rr_bt_nodes_max = 0;
    long long rr_bt_entries_last = 0, rr_bt_entries_max = 0;
    long long rr_bt_nodes_widened_max = 0;
    double rr_bt_dropped_weight_rel_max = 0.0; // dropped/retained mass
    double rr_bt_tail_mass_rel_max = 0.0;      // full-grid vs retained row
    double rr_bt_tail_quad_rel_max = 0.0;
    // Compatibility aggregate: long-fit Qdd bias evidence and short-fit Q3
    // cross-span spread.  No numerical Q5 is formed on the production path.
    double rr_bt_worst_disagreement_max = 0.0;
    double rr_bt_action_work_id_relerr_max = 0.0;
    double rr_bt_action_torque_id_relerr_max = 0.0;
    double rr_bt_action_linear_id_relerr_max = 0.0;
    double rr_bt_kinematic_relerr_max = 0.0;   // D1/Q1 source-current gates
    long long rr_bt_zero_flux_rows = 0;
    long long rr_bt_fit_points_last = 0;
    double rr_bt_period_last = 0.0;
    double rr_bt_q2_fitted_period_last = 0.0;
    double rr_bt_span_last = 0.0;
    long long rr_bt_control_fit_points_last = 0;
    long long rr_bt_validation_fit_points_last = 0;
    long long rr_bt_holdout_fit_points_last = 0;
    long long rr_bt_holdout_points_last = 0;
    double rr_bt_control_span_last = 0.0;
    double rr_bt_validation_span_last = 0.0;
    double rr_bt_holdout_fit_span_last = 0.0;
    double rr_bt_holdout_duration_last = 0.0;
    long long rr_bt_q3_fit_points_last = 0;
    long long rr_bt_q3_control_fit_points_last = 0;
    long long rr_bt_q3_validation_fit_points_last = 0;
    double rr_bt_q3_span_last = 0.0;
    double rr_bt_q3_control_span_last = 0.0;
    double rr_bt_q3_validation_span_last = 0.0;
    double rr_bt_q3_max_gap_fraction_max = 0.0;
    // Maximum over mature (non-warming) long-support fits.  Early partial
    // spans have a different denominator and are not cadence evidence.
    double rr_bt_max_history_gap_fraction_max = 0.0;
    double rr_bt_long_to_short_q3_difference_max = 0.0;
    double rr_bt_q2_disagreement_max = 0.0;
    double rr_bt_q3_disagreement_max = 0.0;
    double rr_bt_raw_q2_disagreement_max = 0.0;
    double rr_bt_raw_q3_disagreement_max = 0.0;
    // Compatibility name: this is signal / cross-span-spread evidence, not a
    // statistical noise estimate or a generic Q3 error bound.
    double rr_bt_raw_q3_snr_last = 0.0;
    double rr_bt_raw_q3_holdout_relerr_last = 0.0;
    double rr_bt_raw_q3_holdout_relerr_max = 0.0;
    double rr_bt_q3_holdout_relerr_last = 0.0;
    double rr_bt_q3_holdout_relerr_max = 0.0;
    double rr_bt_raw_q3_holdout_signal_to_error_last = 0.0;
    double rr_bt_raw_q3_holdout_signal_to_error_max = 0.0;
    double rr_bt_q3_holdout_signal_to_error_last = 0.0;
    double rr_bt_q3_holdout_signal_to_error_max = 0.0;
    long long rr_bt_harmonic_conditioned_rows = 0;
    long long rr_bt_harmonic_fallback_rows = 0;
    double rr_bt_q3_conditioning_change_max = 0.0;
    double rr_bt_harmonicity_residual_max = 0.0;
    double rr_bt_activation_last = 0.0;
    double rr_bt_activation_start_time = 0.0;
    double rr_bt_activation_span = 0.0;
    long long rr_bt_activation_full_rows = 0;
    bool rr_bt_activation_flux_prev_valid = false;
    double rr_bt_activation_flux_prev_t = 0.0;
    double rr_bt_activation_flux_prev = 0.0;
    double rr_bt_activation_flux_prev_energy = 0.0;
    double rr_bt_activation_flux_prev_Jz = 0.0;
    double rr_bt_activation_ready_energy_out = 0.0;
    double rr_bt_activation_ready_angular_out_z = 0.0;
    double rr_bt_activation_command_energy_out = 0.0;
    double rr_bt_activation_command_angular_out_z = 0.0;
    double rr_bt_activation_bypass_energy_out = 0.0;
    double rr_bt_activation_bypass_angular_out_z = 0.0;
    int rr_bt_torque_rank_last = 0;
    long long rr_bt_torque_projected_rows = 0;
    double rr_bt_torque_projection_max = 0.0;
    double rr_bt_physical_torque_projection_max = 0.0;
    double rr_bt_torque_sigma_min_ratio_last = 0.0;
    double rr_bt_energy_projection_max = 0.0;
    double rr_bt_physical_energy_projection_max = 0.0;
    long long rr_bt_energy_unmatched_rows = 0;
    long long rr_bt_joint_budget_rows = 0;
    long long rr_bt_joint_model_radius_exceeded_rows = 0;
    int rr_bt_joint_failure_stage_last = 0;
    double rr_bt_joint_correction_ratio_max = 0.0;
    double rr_bt_material_work_defect_rel_max = 0.0;
    double rr_bt_reaction_to_pattern_accel_max = 0.0;
    double rr_bt_unactivated_reaction_to_pattern_accel_max = 0.0;
    double rr_bt_source_particle_force_relerr_max = 0.0;
    std::string rr_bt_operator_code_last = "not_run";
    double rr_bt_dJx_tot = 0.0, rr_bt_dJy_tot = 0.0, rr_bt_dJz_tot = 0.0;
    double rr_bt_dPx_tot = 0.0, rr_bt_dPy_tot = 0.0, rr_bt_dPz_tot = 0.0;
    double rr_bt_dEps_tot = 0.0;
    unsigned long long rr_bt_frame_id = 0;
    double rr_bt_frame_t0 = 0.0;
    double rr_bt_frame_x0[3] = {0.0, 0.0, 0.0};
    double rr_bt_frame_v0[3] = {0.0, 0.0, 0.0};
    double rr_bt_energy_out = 0.0;             // integrated quadrupole fluxes
    double rr_bt_angular_out_z = 0.0;
    double rr_bt_matter_energy_frame = 0.0;    // module ledger matter sums
    double rr_bt_matter_angular_frame_z = 0.0;
    double rr_bt_energy_schott_change = 0.0;
    double rr_bt_angular_schott_change_z = 0.0;
    double rr_bt_energy_balance_frame = 0.0;   // E + E_out + Delta E_Schott
    double rr_bt_angular_balance_frame_z = 0.0;
    bool rr_bt_linear_schott_valid = false;
    double rr_bt_linear_balance_frame_norm = 0.0;

    // Low-cadence volume-ADM stream embedded in diag_csv.  These are output
    // cost/contract receipts only and do not enter the physical-state hashes.
    bool diag_adm_selected = false;
    long long diag_adm_reductions = 0;
    long long diag_adm_authoritative_reductions = 0;
    long long diag_adm_stage_control_reductions = 0;

};

struct EvoResult {
    // Complete five-component source-map norm in the fixed order
    // E*, S*, S*_x, S*_y, S*_z.  The used norms and explicit denominators
    // make every reported ratio and the maximum independently recomputable
    // without retaining an additional ncell grid in the result object.
    struct WholeTriadSourceNorm {
        bool valid = false;
        std::array<double,5> used_linf{}, used_l2v{};
        std::array<double,5> abs_linf{}, abs_l2v{};
        std::array<double,5> denominator_linf{}, denominator_l2v{};
        std::array<double,5> rel_linf{}, rel_l2v{};
        double maximum = 0;
    };

    // One forced event in one arm of the controlled endpoint triad.  The
    // natural production bound is recomputed at the stored state before every
    // event; forced_dt_pass certifies forced_dt <= natural_dt with no retry.
    struct WholeTriadEvent {
        int arm_index = -1, event_index = -1;
        double t_start = 0, t_end = 0;
        double forced_dt = 0, natural_dt = 0, natural_dt_margin = 0;
        double natural_dt_margin_fraction = 0;
        double natural_dt_signal = 0, natural_dt_force = 0;
        std::string natural_dt_limiter;
        long long limiter_particle = -1;
        int seed_mode = -1;
        double dt_ratio = 0;
        double rsrc_first = 0, rsrc_accepted = 0;
        WholeTriadSourceNorm source_first, source_accepted;
        double sec_update_wall = 0, sec_predictor = 0;
        double sec_hierarchy = 0, sec_hierarchy_scalar_solve = 0;
        double sec_hierarchy_vector_solve = 0, sec_hierarchy_overhead = 0;
        double sec_j_apply = 0, sec_accepted_j_apply = 0;
        double sec_replay = 0, sec_endpoint_rhs = 0;
        double sec_redeposit_reduce = 0;
        unsigned long long fixed_metric_hash_before = 0;
        unsigned long long fixed_metric_hash_after = 0;
        int hierarchy_calls = 0;
        bool bootstrap = false, fast_path = false;
        bool history_at_start = false, dt_ratio_valid = false;
        bool forced_dt_pass = false, source_pass = false;
        bool natural_dt_reduction_match = false;
        bool endpoint_cache_pass = false;
        bool accepted = false, fallback = false;
    };

    // The terminal certification solve is disposable and fully isolated from
    // the accepted arm.  Component arrays use the fixed order recorded by
    // rg_component_names and retain both grid/particle norm splits.
    struct WholeTriadShadow {
        bool executed = false, converged = false, isolation_pass = false;
        // First refusal site inside the shadow ("" = none).  Repaired
        // 2026-08-18: every early return used to be silent, which made the
        // first hot-endpoint failure undiagnosable.
        const char* failure_stage = "";
        int hierarchy_calls = 0;
        double rsrc_first = 0, rsrc_accepted = 0;
        WholeTriadSourceNorm source_first, source_accepted;
        double rg = 0, reps = 0, rf = 0;
        double rf_x = 0, rf_s = 0, rf_eps = 0;
        double reps_numerator = 0, rf_x_numerator = 0;
        double rf_s_numerator = 0, rf_eps_numerator = 0;
        std::vector<std::string> rg_component_names;
        std::vector<double> rg_linf, rg_l2;
        double sec_total_wall = 0;
        std::vector<double> pass_sec_wall, pass_sec_metric_solve;
        std::vector<double> pass_sec_metric_scalar_solve;
        std::vector<double> pass_sec_metric_vector_solve;
        std::vector<double> pass_sec_metric_overhead;
        std::vector<double> pass_sec_j_apply, pass_sec_redeposit_reduce;
        bool endpoint_cache_pass = false;
        long long j_maps = 0, j_calls = 0, j_same_metric = 0;
        long long j_thermal = 0, j_cold = 0, j_subcold = 0;
        long long j_branch_changes = 0, j_root_failures = 0;
        long long j_negative_u = 0, j_density_domain = 0;
        long long j_noncausal = 0, j_lorentz_limit = 0;
        long long j_newton_iters = 0, j_bisect_iters = 0;
        int j_worst_iters = 0;
        double j_max_residual = 0, j_max_bracket_width = 0;
        double j_min_target_u = 0, j_min_causal_margin = 0;
        int grid_fields_allocated = 0;
        unsigned long long grid_capacity = 0;
        bool fixed_state_pass = false;
        unsigned long long fixed_state_hash_before = 0;
        unsigned long long fixed_state_hash_after = 0;
        unsigned long long accepted_state_hash_before = 0;
        unsigned long long accepted_state_hash_after = 0;
        // Converged copied-state observables.  Outside the historical triad
        // the same transaction is used for accepted-endpoint ADM replay and
        // the common-state semi-discrete Noether residual.
        double adm_volume = 0, adm_falloff = 0, adm_falloff_sphavg = 0;
        // Source-deposition closure on the exact S*_i arrays used by the
        // converged replay solve.  The zeroth moments must close because each
        // particle stencil is normalised; the first moment need not, because
        // that normalisation does not enforce a discrete centroid.  Keeping
        // both particle and grid values makes the spatial coupling defect
        // auditable without enabling any momentum projection or new sampler.
        double particle_Px = 0, particle_Py = 0, particle_Pz = 0;
        double grid_Px = 0, grid_Py = 0, grid_Pz = 0;
        double particle_P_l1_scale = 0;
        double Jx = 0, Jy = 0, Jz = 0;
        double grid_Jx = 0, grid_Jy = 0, grid_Jz = 0;
        double particle_J_l1_scale = 0, particle_Jz_l1_scale = 0;
        // Scope witness for the fixed-h transpose experiment.  A clamped
        // particle has h_dep=hfac*h_grid rather than its SPH h; its derivative
        // is genuinely fixed while the clamp remains active.  Unclamped
        // particles omit the evolution/position dependence of SPH h.
        long long h_dep_clamped_count = 0;
        double h_dep_clamped_mass = 0, h_dep_total_mass = 0;
        double h_dep_clamped_mass_fraction = 0;
        double noether_Tz = 0;
    };

    struct WholeTriadArm {
        std::string name;
        double dt = 0, t_final = 0;
        int planned_steps = 0, executed_steps = 0;
        int bootstrap_steps = 0, fast_steps = 0;
        bool initial_history_invalid = false;
        bool initial_clone_identity_pass = false;
        bool schedule_pass = false, terminal_pass = false;
        unsigned long long initial_state_hash = 0, endpoint_state_hash = 0;
        unsigned long long fixed_metric_hash_before = 0;
        unsigned long long fixed_metric_hash_after = 0;
        std::vector<WholeTriadEvent> events;
        WholeTriadShadow shadow;
    };

    // Three direct per-level defects yield two adjacent orders.  The vectors
    // have registered sizes values=3, adjacent_orders/order_suspended=2 and
    // amplitude_limits=3.  Pair i is suspended only when its finer value
    // values[i+1] is at or below floor.  Keeping the sizes explicit in the
    // receipt lets the driver reject an incompletely populated scorer rather
    // than invent data.
    struct WholeTriadDirectFit {
        std::vector<double> values, adjacent_orders, amplitude_limits;
        std::vector<bool> order_suspended;
        double floor = 0, required_order = 0;
        bool values_finite = false, amplitude_pass = false;
        bool order_pass = false, pass = false;
    };

    // Three common-time endpoints yield two adjacent differences and one
    // Richardson order.  truncation_estimates is ordered coarse,
    // middle-from-coarse, middle-from-fine, fine.  The endpoint-difference
    // floor is registered before execution and is never inferred here.  The
    // single order is suspended only when the finer adjacent difference is at
    // or below that floor.
    struct WholeTriadEndpointFit {
        std::vector<double> adjacent_deltas, truncation_estimates;
        double richardson_order = 0, floor = 0, required_order = 0;
        bool values_finite = false, floor_registered = false;
        bool order_suspended = false, order_pass = false, pass = false;
    };

    // Raw common-time difference for one adjacent arm pair.  The scalar
    // maxima feed the registered fits; the component/split fields let an
    // external auditor reproduce those maxima and the Delta_step reduction.
    struct WholeTriadEndpointDifference {
        bool valid = false;
        double delta_g = 0, delta_eps = 0, delta_step = 0;
        double delta_step_x = 0, delta_step_s = 0, delta_step_eps = 0;
        double delta_eps_numerator = 0, delta_step_x_numerator = 0;
        double delta_step_s_numerator = 0;
        double delta_step_eps_numerator = 0;
        std::vector<std::string> delta_g_component_names;
        std::vector<double> delta_g_linf, delta_g_l2;
    };

    // Complete terminal receipt.  Provenance/protocol validity is deliberately
    // separate from the scientific verdict: a valid completed science failure
    // is authoritative and has its own driver exit status.
    struct WholeEndpointTriad {
        static constexpr double endpoint_delta_g_floor = 1e-5;
        static constexpr double endpoint_delta_eps_floor = 1e-12;
        static constexpr double endpoint_delta_step_floor = 1e-12;
        bool selected = false;
        std::string manifest_version, manifest_mismatch, stop_reason;
        double h_base = 0, scheduled_endpoint = 0;
        double normalizer_m0 = 0, normalizer_lbox = 0;
        double source_q0 = 0, source_floor = 0;
        double source_cell_volume = 0, source_grid_volume = 0;
        double natural_dt_cap = 0;
        long long realized_particles = 0;
        int scheduled_events = 0, executed_events = 0;
        int scheduled_shadows = 0, executed_shadows = 0;
        int centered_grid_fields_allocated = 0;
        unsigned long long centered_grid_capacity = 0;
        int shadow_grid_fields_allocated = 0;
        unsigned long long shadow_grid_capacity = 0;
        // Cloned ID/work/canonical/material object headers plus owned vector
        // capacities.  This is a branch-payload allocation receipt, not peak
        // process/solver or shadow memory.
        unsigned long long branch_state_bytes = 0;
        unsigned long long initialized_state_hash = 0;
        std::vector<WholeTriadArm> arms;
        WholeTriadEndpointDifference coarse_middle, middle_fine;
        WholeTriadDirectFit rsrc, rg, reps, rf;
        WholeTriadEndpointFit delta_g, delta_eps, delta_step;
        bool initialized_state_valid = false;
        bool returned_state_is_initialized_snapshot = false;
        bool fully_iterated_mode = false;
        bool fixed_metric_mode = false;
        // The C1 A/B sibling uses the same immutable grid and 2/4/8 schedule,
        // but transactionally replaces all particle metric samples and their
        // derivatives.  The one initialization exact-J map is deliberately
        // separate from the physical whole_j_* and metric-source ledgers.
        bool c1_metric_mode = false;
        bool c1_activation_pass = false, c1_sampling_pass = false;
        long long c1_sample_batches_expected = 0;
        long long c1_sample_batches_attempted = 0;
        long long c1_sample_batches_succeeded = 0;
        long long c1_sample_batches_failed = 0;
        long long c1_sampled_particles = 0;
        unsigned long long c1_sample_field_calls = 0;
        double c1_min_stencil_margin = 0;
        double c1_min_alpha = 0, c1_min_psi = 0;
        long long c1_first_failure_particle = -1;
        int c1_first_failure_field = -1;
        unsigned long long c1_activation_fixed_state_hash_before = 0;
        unsigned long long c1_activation_fixed_state_hash_after = 0;
        unsigned long long c1_activation_grid_hash_before = 0;
        unsigned long long c1_activation_grid_hash_after = 0;
        long long c1_activation_j_calls = 0;
        long long c1_activation_j_same_metric = 0;
        long long c1_activation_j_thermal = 0;
        long long c1_activation_j_cold = 0;
        long long c1_activation_j_subcold = 0;
        long long c1_activation_j_branch_changes = 0;
        long long c1_activation_j_root_failures = 0;
        long long c1_activation_j_negative_u = 0;
        long long c1_activation_j_density_domain = 0;
        long long c1_activation_j_noncausal = 0;
        long long c1_activation_j_lorentz_limit = 0;
        long long c1_activation_j_newton_iters = 0;
        long long c1_activation_j_bisect_iters = 0;
        int c1_activation_j_worst_iters = 0;
        double c1_activation_j_max_residual = 0;
        double c1_activation_j_max_bracket_width = 0;
        double c1_activation_j_min_target_u = 0;
        double c1_activation_j_min_causal_margin = 0;
        double c1_activation_j_applied_total = 0;
        double c1_activation_j_beta_signed = 0;
        double c1_activation_j_beta_absolute = 0;
        double c1_activation_metric_max_delta = 0;
        double c1_activation_eps_l1_delta = 0;
        unsigned long long c1_activation_state_hash_before = 0;
        unsigned long long c1_activation_state_hash_after = 0;
        bool c1_activation_recovery_pass = false;
        bool c1_activation_endpoint_cache_pass = false;
        int c1_activation_recovery_flags_or = 0;
        int c1_activation_recovery_reject_flags_or = 0;
        long long c1_activation_recovery_rejected = 0;
        double c1_activation_recovery_canonical_residual = 0;
        bool fixed_metric_immutability_pass = false;
        bool fully_iterated_policy_pass = false;
        bool rsrc_fit_gate_required = false;
        bool clone_identity_pass = false, allocation_pass = false;
        bool schedule_pass = false, natural_dt_pass = false;
        bool bootstrap_pass = false, fast_path_pass = false;
        bool no_fallback_pass = false, shadow_pass = false;
        bool shadow_isolation_pass = false, structural_pass = false;
        bool counter_gate_pass = false, j_gate_pass = false;
        bool internal_provenance_pass = false, protocol_complete = false;
        bool science_verdict_available = false, science_pass = false;
    };

    std::vector<EvoSample> series;
    // V4 ROT-HOLD J LEDGER (EvoParams::rot_hold only; both empty otherwise).
    // Entry 0 is the converged rotating fixed point at t = 0; then ONE ENTRY
    // PER KDK STEP, formed after the second half kick from the live canonical
    // arrays:  J = sum_a m_a (x_a s_{y,a} - y_a s_{x,a}).  This IS the
    // bu-star receipt integral sum m (x S*_y - y S*_x)/D* (recover_all keeps
    // Sx = D* s_x), evaluated on the CURRENT full-step state rather than the
    // half-step-stale particle copies.  Plain serial sum in particle index
    // order: deterministic, and the same reduction order V3's ours_J uses.
    std::vector<double> rot_hold_ts_t, rot_hold_ts_J;
    // PROBE SERIES (EvoParams::probe_semi_torque, default OFF, empty unless
    // armed).  One entry per KDK step, same cadence as rot_hold_ts_J.
    // probe_ts_Tsemi is the single-state semi-discrete torque; probe_ts_Tcross
    // is the dt^2 cross term sum m (w_x F_y - w_y F_x), kept separately so the
    // exact one-state increment dt*Tsemi + dt^2*Tcross can be compared against
    // the ledger's measured dJ without refitting anything.
    std::vector<double> probe_ts_Tsemi, probe_ts_Tcross;
    // One row per accepted constrained-material midpoint step.  These are
    // raw diagnostics of the unprojected trajectory: dJ is measured directly,
    // while dt*Tz is the discrete midpoint Noether prediction.
    std::vector<double> constrained_midpoint_ts_t,
                        constrained_midpoint_ts_dt,
                        constrained_midpoint_ts_x_resid,
                        constrained_midpoint_ts_s_resid,
                        constrained_midpoint_ts_mid_rsrc,
                        constrained_midpoint_ts_endpoint_rsrc,
                        constrained_midpoint_ts_dJ,
                        constrained_midpoint_ts_Tz,
                        constrained_midpoint_ts_T_alpha,
                        constrained_midpoint_ts_T_psi,
                        constrained_midpoint_ts_T_beta,
                        constrained_midpoint_ts_T_pair,
                        constrained_midpoint_ts_T_force_total,
                        constrained_midpoint_ts_T_force_residual,
                        constrained_midpoint_ts_T_drift,
                        constrained_midpoint_ts_T_drift_v,
                        constrained_midpoint_ts_T_drift_beta,
                        constrained_midpoint_ts_T_channel_residual,
                        constrained_midpoint_ts_solver_residual_prediction,
                        constrained_midpoint_ts_noether_residual,
                        constrained_midpoint_ts_eps_derived,
                        constrained_midpoint_ts_G_counterfactual;
    // ==================== ANGULAR-MOMENTUM ATTRIBUTION LEDGER ================
    // (docs/OPEN_MERGER_PROBLEMS.md Problem B.)  ONE ENTRY PER KDK STEP, in
    // step order, on the SAME routes and the SAME cadence as rot_hold_ts_J
    // above (rot_hold || binary_hold; all empty otherwise).  Index q here is
    // step q+1, i.e. jdec_ts_t[q] == rot_hold_ts_t[q+1] and
    // jdec_ts_dJ[q] ~ rot_hold_ts_J[q+1] - rot_hold_ts_J[q].
    //
    // ARMED ON BOTH HOLDS, EMITTED (so far) BY THE BINARY DRIVER ONLY.  The
    // arming condition is deliberately the J ledger's own, rather than a
    // second and divergent notion of "hold".  The rot-hold supplied the
    // historical control data, but its physical torque-floor interpretation
    // was later invalidated because the imported lattice was not this code's
    // discrete equilibrium.  The channel decomposition remains an
    // implementation diagnostic; it is not a stationarity certificate.
    // The cost is six O(N) reductions per step against a k = 1 metric solve.
    //
    // WHAT IT IS.  The J ledger says angular momentum is manufactured; it does
    // not say BY WHAT.  This ledger splits each step's dJ into the channels
    // that can carry z-torque, so the manufacture can be attributed instead of
    // inferred.  The split is EXACT ALGEBRA on the KDK step, not a model:
    //
    //   x1 = x^n (unchanged from the previous force evaluation), s0 = s^n
    //   (2) half kick 1 : s0 -> sA = s0 + dt/2 F_old       at x1
    //       recovery 1  : sA -> sB (primitive repair)      at x1
    //   (3) drift       : x1 -> x2 = x1 + dt w             with sB
    //       recovery 2  : sB -> sC (primitive repair)      at x2
    //   (7) half kick 2 : sC -> s^{n+1} = sC + dt/2 F_new  at x2
    //
    // and J = sum_a m_a (x_a s_{y,a} - y_a s_{x,a}) is bilinear, so
    //   dJ = [kick 1] + [repair 1] + [drift] + [repair 2] + [kick 2]
    // identically.  Each kick's torque is further split by FORCE CHANNEL, the
    // only place a non-central term can enter (src/xcfc_evolve.cpp
    // compute_forces): the alpha-gradient force c1*grad(alpha), the
    // psi-gradient force c2*grad(psi), the shift term s_j d_i beta^j, the SPH
    // pair force, and the explicitly applied RR torque.  The pair force is
    // strictly central (equal and opposite
    // along the separation unit vector), so its torque must be zero -- that is
    // MEASURED here (jdec_ts_pair), never assumed.
    //
    // EVERY SERIES IS AN ABSOLUTE CONTRIBUTION TO dJ over the step (same units
    // as J, already multiplied by dt/2 or dt), so
    //
    //   dJ = alpha + psi + beta + pair + rr + force_resid
    //          + drift + repair + closure
    //
    // holds entry by entry.  `closure` is the leftover after every modelled
    // channel is subtracted and is the ledger's own falsifier: it must be at
    // the roundoff of the J reduction (~1e-15 absolute here), and if it is not
    // the decomposition is wrong and nothing downstream of it is worth
    // reading.  `force_resid` is the analogous falsifier one level down: the
    // total force torque minus the five named channels, i.e. anything in
    // wk.F that the five terms do not account for.
    //
    //   jdec_ts_t/dt      time at the END of the step, and the step's dt.
    //   jdec_ts_dJ        J(end of step) - J(start of step), both by the
    //                     PLAIN pinned reduction (rot_hold_J_reduce), so this
    //                     series never inherits rot_hold_ts_J[1]'s archived
    //                     FMA contraction (see rot_hold_J_reduce_first).
    //   jdec_ts_alpha     dt/2 (T_alpha^old + T_alpha^new), T = sum_a m_a
    //                     (x_a F_y,a - y_a F_x,a) over that force channel,
    //                     each half kick evaluated at ITS OWN positions.
    //   jdec_ts_psi       same for the psi-gradient force.
    //   jdec_ts_beta      same for s_j d_i beta^j (identically 0 with the
    //                     vector sector off, where the term is not evaluated).
    //   jdec_ts_pair      same for the SPH pair force (pressure + AV).
    //                     EXPECTED ZERO to roundoff -- the central-force
    //                     check, measured.
    //   jdec_ts_rr        the exact two applied RR half-kick torques, copied
    //                     from the physical dJ_rr ledger rather than inferred
    //                     by subtracting two large force-channel totals.
    //   jdec_ts_force_resid  total kick torque minus all five named channels.
    //   jdec_ts_drift     dt sum_a m_a (w_x sB_y - w_y sB_x): J moved by the
    //                     coordinate drift of the particles.
    //   jdec_ts_drift_v   the alpha v^i part of that.  s_i = h W psi^4 v^i is
    //                     PARALLEL to v^i, so this is analytically zero; it is
    //                     emitted as a second numerical-zero witness.
    //   jdec_ts_drift_beta  the -beta^i part, the whole of the drift term in
    //                     exact arithmetic.
    //   jdec_ts_repair    (J after recovery 1 - J before) + (same for recovery
    //                     2), i.e. angular momentum added by primitive repair.
    //                     Measured by differencing J across the recovery calls
    //                     because a repair is a state edit, not a force.  On
    //                     the MIGRATION route with escaper removal armed the
    //                     removal sits inside the second window and is booked
    //                     here; the BINARY hold removes at its own end-of-step
    //                     seam and books into jdec_ts_removed instead.
    //   jdec_ts_removed   ESCAPER REMOVAL (binary end-of-step seam only;
    //                     all-zero whenever the flag is off).  The EXACT J
    //                     difference across the compaction, measured by the
    //                     same pinned reduction and AMENDED into the closing
    //                     step's row after its books were pushed: dJ gains
    //                     the identical amount, so the stored closure is
    //                     untouched and stays exact, and S_prev is refreshed
    //                     to the survivor-set J so the next step opens clean.
    //                     Additive in the closure formula exactly like
    //                     ts_bt/ts_diag (a state edit, not a force).
    //   jdec_ts_closure   dJ minus everything above.  The falsifier.
    std::vector<double> jdec_ts_t, jdec_ts_dt, jdec_ts_dJ;
    std::vector<double> jdec_ts_alpha, jdec_ts_psi, jdec_ts_beta,
                        jdec_ts_pair, jdec_ts_rr, jdec_ts_force_resid;
    std::vector<double> jdec_ts_drift, jdec_ts_drift_v, jdec_ts_drift_beta;
    std::vector<double> jdec_ts_repair, jdec_ts_projection, jdec_ts_bt,
                        jdec_ts_diag, jdec_ts_removed,
                        jdec_ts_closure;
    // ADAPTIVE METRIC CADENCE per-solve controller ledger (EvoParams::
    // metric_adaptive only; ALL empty otherwise).  ONE ENTRY PER IN-LOOP
    // SOLVE, appended after the solve's measurement, in step order:
    //   t          : time at the end of the triggering step (the solve sees
    //                the drifted positions, exactly like t_now_solve);
    //   step       : 1-based index of the triggering KDK step;
    //   k_interval : steps the just-completed interval actually covered;
    //   k_next     : interval chosen for the next solve, in [1, kmax];
    //   trigger    : why THIS solve fired -- bit 1 = schedule (interval
    //                reached k), bit 2 = displacement guard;
    //   choice     : how k_next was chosen -- bit 1 = rate law, bit 2 = kmax
    //                clamp, bit 4 = 2x-growth clamp, bit 8 = forced k=1 by a
    //                COUNTED >2x-tol post-hoc violation (opened intervals,
    //                k_interval > 1, only), bit 16 = forced k=1 by the
    //                d psi_c sign change (turning point);
    //   d*_max/_l2 : measured per-interval field deltas (Eulerian, at
    //                current positions; psi/alpha pointwise relative, beta
    //                ABSOLUTE in units of c), the "sawtooth amplitude"
    //                observables;
    //   delta_ctrl : max(dpsi_max, dalpha_max, dbeta_max), the control input.
    std::vector<double>    adaptive_ts_t;
    std::vector<long long> adaptive_ts_step;
    std::vector<int>       adaptive_ts_k_interval, adaptive_ts_k_next;
    std::vector<int>       adaptive_ts_trigger, adaptive_ts_choice;
    std::vector<double>    adaptive_ts_dpsi_max, adaptive_ts_dalpha_max,
                           adaptive_ts_dbeta_max;
    std::vector<double>    adaptive_ts_dpsi_l2, adaptive_ts_dalpha_l2,
                           adaptive_ts_dbeta_l2;
    std::vector<double>    adaptive_ts_delta_ctrl;
    struct WholeOperatorStep {
        double t = 0, dt = 0, dt_ratio = 0;
        double rsrc_first = 0, rsrc_accepted = 0;
        double sec_update_wall = 0, sec_predictor = 0;
        double sec_hierarchy = 0, sec_redeposit_reduce = 0;
        double sec_hierarchy_scalar_solve = 0;
        double sec_hierarchy_vector_solve = 0;
        double sec_hierarchy_overhead = 0;
        double sec_j_apply = 0, sec_accepted_j_apply = 0;
        double sec_replay = 0, sec_endpoint_rhs = 0;
        int hierarchy_calls = 0;
        int seed_mode = 1; // 0 fast, 1 bootstrap, 2 bad ratio, 3 bad field
        bool history_at_start = false;
        bool dt_ratio_valid = false;
        bool fast_seed = false;
        bool source_fallback = false;
    };
    // Attempt telemetry is deliberately outside the accepted transaction
    // digest: rejected outer passes must remain visible instead of being rolled
    // back with physical state.  Each record is one source-map hierarchy pass.
    struct WholeOperatorPass {
        long long step_index = 0;
        int call_index = 0;
        int seed_mode = 1;
        double rsrc = 0;
        double sec_full = 0, sec_metric_wall = 0;
        double sec_scalar_solve = 0, sec_vector_solve = 0;
        double sec_metric_overhead = 0, sec_trial_j_apply = 0;
        double sec_redeposit_reduce = 0, sec_unclassified = 0;
        bool accepted = false;
    };
    std::vector<WholeOperatorStep> whole_steps;
    std::vector<WholeOperatorPass> whole_passes;
    WholeEndpointTriad whole_endpoint_triad;
    WholeTriadShadow endpoint_replay_t0, endpoint_replay_final;
    // Final-replay admission is separate from replay validity.  A finite
    // accepted guard may stop the live evolution while still leaving a valid
    // endpoint for a clone-only ADM diagnostic.  Corrupt/operator failures
    // remain blocked, and a whitelisted guard must pass the clone/cache
    // preflight before the expensive replay is attempted.
    bool endpoint_replay_final_policy_allowed = false;
    bool endpoint_replay_final_after_finite_guard = false;
    bool endpoint_replay_final_clone_preflight_pass = false;
    const char* endpoint_replay_final_allow_reason = "blocked";
    const char* endpoint_replay_final_failure_reason = "";
    EvoStats st;
};

// ============================== THE INTERFACE ================================
// `R` is modified in place (it IS the evolving state).  `eos` is the EVOLUTION
// EOS -- for the canonical test star use make_poly(0, 2, /*Gamma_th=*/2), which
// is the pure Gamma = 2 ideal gas  P = (Gamma-1) rho u  that Font et al. (2002)
// evolve, and which reproduces the cold TOV data exactly because the K = 100,
// Gamma = 2 adiabat IS that gas's adiabat.
EvoResult evolve(IDResult& R, const TOVStar& s, const HybridEOS& eos,
                 const EvoParams& ep);

// Production two-material entry point.  Species is particle-carried:
// p.species[a] == 0 selects eos0 and == 1 selects eos1.  The first admitted
// envelope is deliberately narrow: BinaryConstantW or
// BinaryConstantEulerian initial data followed by the ordinary independent-eps
// KDK loop on one shared XCFC grid.  Exact-
// material/whole/midpoint integrators, isentropic forcing, analytic one-star
// metrics, endpoint exact-material replay, J projection, and radiation
// reaction fail closed rather than silently falling back to eos0.  Empty or
// malformed species arrays are rejected before the state is touched.
EvoResult evolve(IDResult& R, const TOVStar& s,
                 const HybridEOS& eos0, const HybridEOS& eos1,
                 const EvoParams& ep);
// =============================================================================

// Validate the particle-carried material tags used by two-EOS recovery.
// `nullptr` means valid.  Empty tags are the exact legacy homogeneous
// representation unless `require_tags` is true; a populated array must have
// n() entries and contain only 0 or 1.  This is deliberately separate from
// the origin-star split: material identity must continue to follow particles
// after the two stars mix.
const char* rel_species_layout_error(const RelParticles& p,
                                     bool require_tags = false);

// Build the two v4 tag columns and capability bits without touching the
// filesystem.  The snapshot writer calls this exact function, which also
// makes the material/origin distinction independently testable.
const char* rel_snapshot_tags_v4(
    const RelParticles& p, long long binary_nA, int& nstar, int& flags,
    std::vector<unsigned char>& species,
    std::vector<unsigned char>& origin_star);

// ------------------------------------------- ADM mass from the psi fall-off
// C(r) = mean over the SIX axis points at radius r = r_over_L * g.L of
// 2 r (psi(r) - 1).  Where the shell is vacuum psi -> 1 + M/(2 rbar), so
// C(r) -> M_ADM; the six-axis cubature cancels the l = 1, 2, 3 moments, which
// is what makes a single shell usable on a NON-spherical source (an orbiting
// pair has a large l = 2).  In CFC/XCFC the metric is conformally flat and
// carries no radiation, so this quantity is exactly conserved for an isolated
// system and its drift is a pure numerical diagnostic.
//
// THIS IS THE ONE IMPLEMENTATION.  It was lifted verbatim out of run_one (the
// single-star driver, which was the only route emitting t0_M_adm_falloff /
// final_M_adm_falloff) so the binary route measures the SAME estimator with
// the same arithmetic rather than a second one that happens to agree.  It is
// declared here rather than kept driver-local because the binary route's t = 0
// field only exists INSIDE evolve(): its initial data is the converged
// two-star fixed point that evolve() itself iterates.
//
// Reads the grid only; no state of any kind is touched.
double adm_falloff_mass(const Grid& g, const std::vector<double>& psi,
                        double r_over_L);
// ORIENTATION-INSENSITIVE sibling of the above: the same fall-off integral at
// the same radius, averaged over the whole shell by an 8x16 Gauss-Legendre x
// uniform product cubature instead of over six axis points.  Added because the
// six-axis number was MEASURED to move by 1.75e-3 relative under a rigid
// rotation of the source that cannot change any physical quantity -- 6x the
// drift it is used to report.  See the definition for the cubature and the
// measurement; both estimators are emitted, neither replaces the other.
double adm_falloff_mass_sphavg(const Grid& g, const std::vector<double>& psi,
                               double r_over_L);

// ADM mass from the volume integral of the solved Hamiltonian constraint.
// `hatA2 == nullptr` is the scalar/zero-shift limit.  Returns NaN on a layout
// or positivity failure; it never repairs or mutates a field.
double adm_constraint_volume_mass(const Grid& g,
                                  const std::vector<double>& Estar,
                                  const std::vector<double>& psi,
                                  const std::vector<double>* hatA2 = nullptr);

// Full CFC slow-motion mass quadrupole from the SAME Hamiltonian-constraint
// source as adm_constraint_volume_mass.  In Oechslin, Rosswog & Thielemann
// (PRD 65, 103005), Q_ij = STF[-2 int S_psi x_i x_j d^3x].  With this XCFC
// hierarchy -2 S_psi is exactly
//
//     rho_Q = E*/psi + Ahat_ij Ahat^ij/(16 pi psi^7),
//
// so m is identically the constraint-volume ADM estimator above.  d and q are
// RAW moments about the fixed coordinate origin, never re-centred on each
// instantaneous source centroid: differentiating in an accelerating/noisy COM
// frame would manufacture radiation and erase physical recoil.  Offline tools
// may translate q to one registered inertial frame x_ref=x0+v0 t using m,d.
// Component order is xx,yy,zz,xy,xz,yz; q is symmetric trace-free.
struct CfcGwMoments {
    bool valid = false;
    double m = 0.0;
    double d[3] = {0.0, 0.0, 0.0};
    double q[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double trace_abs = 0.0;
};
CfcGwMoments cfc_gw_constraint_moments(
    const Grid& g, const std::vector<double>& Estar,
    const std::vector<double>& psi,
    const std::vector<double>* hatA2 = nullptr);
// =============================================================================

// Set the initial (s_i, eps) from a static IDResult, optionally with a radial
// velocity kick  v^r = amp * (rbar/Rbar).  Exposed so the driver can perturb.
void evo_init_state(IDResult& R, const HybridEOS& eos, double Rbar, double amp,
                    std::vector<double>& sx, std::vector<double>& sy,
                    std::vector<double>& sz, std::vector<double>& epsv,
                    bool vector_sector = false);

// ------------------------------------------------------------- evolution EOS
// The pure Gamma-law ideal gas  P = (Gamma-1) rho u,  which is what Font et al.
// (2002) evolve for this test star.  It is built as a HybridEOS with a ZERO
// cold branch (K = 0), so P_cold = u_cold = 0 and the hybrid's max(0, u-u_cold)
// reduces to the physically-correct floor u >= 0 with no one-sided cold clamp.
// (make_poly() rejects K = 0 by design, so the struct is filled directly.)
// It reproduces the K = 100, Gamma = 2 COLD TOV data exactly, because that
// polytrope's adiabat IS this gas's adiabat: u = K rho / (Gamma-1) gives
// P = (Gamma-1) rho u = K rho^Gamma.
HybridEOS evo_gamma_law(double Gamma);

// ------------------------------------------------------------- test hook
// One right-hand-side evaluation on the CURRENT state (assumes h, D*, Omega and
// the metric at the particles are already current).  Exposed so the driver can
// check the conservation identities and compare against xcfc_id::static_forces.
struct EvoRHS {
    std::vector<double> Fx, Fy, Fz, G;               // ds_i/dt, deps/dt
    // Pairwise artificial-viscosity canonical heat H=G_AV-w.F_AV.  Empty
    // unless EvoParams::cohesive_material_av_entropy is selected.
    std::vector<double> Hav;
    // Artificial-stress potential ledger E_AS = sum_pairs V_ab and its
    // instantaneous power on the particles P_AS (transport-velocity
    // variables), from this evaluation's pairs.  Exactly 0.0 unless
    // EvoParams::cohesive_tensile is armed.  See the EvoParams doc.
    double tensile_potential = 0.0;
    double tensile_power = 0.0;
    // Populated only when the Balsara or time-dependent-alpha operator is
    // selected.  av_alpha_used is the per-particle coefficient supplied to the
    // pair operator; it permits focused unequal-alpha symmetry tests.
    std::vector<double> av_div, av_curl, av_balsara, av_alpha_used,
                        av_cfl_pair;
    std::vector<double> rho, u, P, W, vx, vy, vz, wx, wy, wz, cs;
};
EvoRHS evo_rhs(const EvoParams& ep, RelParticles& p, const HybridEOS& eos,
               std::vector<double>& sx, std::vector<double>& sy,
               std::vector<double>& sz, std::vector<double>& epsv,
               PrimStats& stats,
               const std::vector<double>* av_alpha_state = nullptr);

// Two-material sibling of the RHS test hook.  Species 0 uses eos0 and species
// 1 uses eos1 for primitive recovery and every recovered thermodynamic mirror
// (cold energy, pressure, and sound speed).  It fails closed with an empty
// result when rel_species_layout_error(p, true) is non-null.  The one-EOS
// overload above remains the production regression oracle.
EvoRHS evo_rhs(const EvoParams& ep, RelParticles& p,
               const HybridEOS& eos0, const HybridEOS& eos1,
               std::vector<double>& sx, std::vector<double>& sy,
               std::vector<double>& sz, std::vector<double>& epsv,
               PrimStats& stats,
               const std::vector<double>* av_alpha_state = nullptr);

// Public, allocation-free-in-the-input test seam for the exact frozen-rate
// Morris-Monaghan update used by production KDK staging.
enum class AvAlphaAdvanceFailure : int {
    None = 0,
    Layout = 1,
    Parameters = 2,
    ParticleState = 3,
    NonFiniteResult = 4,
    Monotonicity = 5
};
struct AvAlphaAdvanceResult {
    bool ok = false;
    AvAlphaAdvanceFailure failure = AvAlphaAdvanceFailure::None;
    size_t first_failure_particle = std::numeric_limits<size_t>::max();
    long long roundoff_clamps = 0;
    double alpha_min = std::numeric_limits<double>::infinity();
    double alpha_max = -std::numeric_limits<double>::infinity();
    double source_max = 0.0;
    double tau_min = std::numeric_limits<double>::infinity();
    double proper_dt_max = 0.0;
};
AvAlphaAdvanceResult advance_time_dependent_av_alpha(
    const EvoParams& ep, const RelParticles& p,
    const std::vector<double>& W, const std::vector<double>& cs,
    const std::vector<double>& div_v, double dt,
    const std::vector<double>& alpha_in,
    std::vector<double>& alpha_out);

// Deterministic probe of the d_t beta implementation.  It exercises the same
// private sampling, source-application, interpolation and history-roll helpers
// used by evolve(), plus two real metric_inner passes on a tiny 8^3 grid.  It
// performs no time evolution.  T0 publishes every discriminator rather than
// reducing this to one bool.
struct MetricBetaDeskReport {
    double apply_rel = 0, ledger_rel = 0, state_ledger_rel = 0;
    double wrong_sign_control_rel = 0, unweighted_control_rel = 0;
    double inner_pass1_rel = 0, inner_pass2_rel = 0, inner_final_rel = 0;
    double inner_old2_rel = 0, inner_frozen_old_control_rel = 0;
    double production_inner_canonical_rel = 0;
    double production_inner_ledger_abs = 0, production_inner_beta_change = 0;
    bool production_inner_two_pass = false;
    double init_sample_rel = 0, init_canonical_rel = 0;
    double init_poison_control_rel = 0, init_beta_norm = 0;
    bool init_ready = false, malformed_rejected = false;
    bool exact_nonzero_rejected = false;
    double stationary_eps_abs = 0, stationary_ledger_abs = 0;
    double stationary_beta_rel = 0, stationary_material_control_abs = 0;
    double interp_source_rel = 0, interp_ledger_rel = 0;
    double interp_beta_rel = 0, interp_grad_rel = 0;
    double interp_transpose_control_rel = 0;
    double interp_cd_grad_rel = 0, interp_cd_current_only_control_rel = 0;
    bool no_source_eps_bit = false;
    double no_source_beta_rel = 0, no_source_grad_rel = 0;
    double tiling_rel = 0;
    bool history_beta_copy_bit = false, history_grad_copy_bit = false;
    bool history_deep_copy_bit = false, history_grad_omitted_bit = false;
    bool omission_eps_bit = false;
    double omission_counterfactual_rel = 0, omission_absolute_rel = 0;
};
MetricBetaDeskReport evo_metric_beta_desk_probe();

// Deterministic manufactured check of the constant-coordinate-drift state
// builder.  It uses nonuniform alpha, psi, beta and D*, performs the production
// conserved-to-primitive recovery, and carries deliberately wrong constant-v
// and constant-local-speed controls.  No metric solve or evolution is run.
struct ConstantWDeskReport {
    double w_abs_err = 0, W_rel = 0, s_rel = 0, eps_rel = 0;
    double Dstar_rel = 0, rho_identity_rel = 0;
    double ucold_rel = 0, pcold_rel = 0, h_rel = 0;
    double canonical_rel = 0, roundtrip_rel = 0;
    double constant_v_control_rel = 0;
    double constant_vhat_control_rel = 0;
    long long repair_count = 0, subcold_count = 0, roundoff_count = 0;
    bool built = false;
};
ConstantWDeskReport evo_constant_w_desk_probe();

// Deterministic check of the whole-operator virtual midpoint metric sampler.
// It materializes midpoint fields only inside the independent desk oracle;
// the production helper samples arithmetic alpha/beta and geometric psi node
// values directly and differentiates that same trilinear interpolant.  No
// metric solve or evolution is run.
struct WholeMidpointDeskReport {
    double alpha_value_rel = 0, psi_value_rel = 0, beta_value_rel = 0;
    double alpha_grad_rel = 0, psi_grad_rel = 0, beta_grad_rel = 0;
    double arithmetic_psi_control_rel = 0;
    double sampled_endpoint_psi_control_rel = 0;
    double averaged_endpoint_grad_control_rel = 0;
    double cd_grad_control_rel = 0;
    double transpose_control_rel = 0;
    bool sampled = false;
    bool endpoint_fields_bitwise = false;
    bool malformed_rejected = false;
};
WholeMidpointDeskReport evo_whole_midpoint_desk_probe();

// Deterministic diagnosis of the temporal-order loss produced when an exact
// derivative of the trilinear metric interpolant is sampled across a grid
// knot.  The probe integrates no production state and performs no solve: it
// compares midpoint quadrature of trilerp_grad against the exact line integral,
// with continuous CD-gradient and no-knot controls.
struct WholeGradientKnotDeskReport {
    std::array<double,3> crossing_phases{{0,0,0}};
    std::array<double,3> trilerp_grad_errors{{0,0,0}};
    std::array<double,2> trilerp_grad_orders{{0,0}};
    std::array<double,3> cd_grad_errors{{0,0,0}};
    std::array<double,3> no_crossing_errors{{0,0,0}};
    double crossing_reference = 0;
    double no_crossing_reference = 0;
    bool odd_cell_centered_grid = false;
    bool crossing_phase_schedule = false;
    bool trilerp_grad_first_order = false;
    bool cd_grad_roundoff_exact = false;
    bool no_crossing_exact = false;
};
WholeGradientKnotDeskReport evo_whole_gradient_knot_desk_probe();

// Deterministic, O(1) fail-closed checks for the private whole-operator
// recovery/J/seed transaction helpers.  No grid solve or evolution is run.
struct WholeAtomicDeskReport {
    bool recover_preflight_rejected = false;
    bool recover_preflight_no_calls = false;
    bool recover_preflight_no_mutation = false;
    bool recover_canonical_rejected = false;
    bool recover_canonical_no_repair = false;
    bool recover_canonical_no_mutation = false;
    double recover_canonical_residual = 0;
    bool j_atomic_rejected = false;
    bool j_atomic_status_particle = false;
    bool j_atomic_stats = false;
    bool j_atomic_zero_ledgers = false;
    bool j_atomic_no_mutation = false;
    double j_atomic_nonvacuous_control = 0;
    bool j_same_metric_invalid_rejected = false;
    bool j_same_metric_invalid_no_mutation = false;
    bool j_same_metric_valid_bit_identity = false;
    bool material_reconstruct_same_metric_roots = false;
    bool material_reconstruct_nonvacuous = false;
    bool material_reconstruct_preserves_xs = false;
    bool material_reconstruct_failure_rollback = false;
    bool j_source_poison_rejected_before_root = false;
    bool j_source_poison_no_mutation = false;
    bool j_same_tag_sigma_rejected = false;
    bool j_same_tag_sigma_no_mutation = false;
    bool j_near_cold_roundoff_accepted = false;
    bool j_near_cold_outside_band_rejected = false;
    bool j_omit_clone_maps_ok = false;
    bool j_omit_clone_start_unchanged = false;
    bool j_omit_clone_nonzero = false;
    bool j_omit_clone_signed_match = false;
    bool j_omit_clone_absolute_match = false;
    bool j_omit_clone_endpoint_match = false;
    bool j_omit_clone_ledger_match = false;
    bool j_omit_clone_mutant_view = false;
    double j_omit_clone_signed_rel_error = 0;
    double j_omit_clone_absolute_rel_error = 0;
    bool seed_invalid_current_rejected = false;
    bool seed_invalid_current_f_unchanged = false;
    bool seed_invalid_current_h_unchanged = false;
    bool seed_overflow_control = false;
    bool seed_overflow_fallback = false;
    bool seed_overflow_f_unchanged = false;
    bool seed_overflow_h_copy = false;
    bool seed_bad_dt_fallback = false;
    bool seed_bad_dt_f_unchanged = false;
    bool seed_bad_dt_h_copy = false;
    bool metric_grid_valid = false;
    bool metric_grid_physical_poison_rejected = false;
    bool metric_grid_aux_poison_rejected = false;
    bool metric_grid_alphapsi_poison_rejected = false;
    bool transaction_tag_hash = false;
    bool transaction_sigma_hash = false;
    bool transaction_ledger_hash = false;
    bool transaction_acc_hash = false;
    bool transaction_adaptive_hash = false;
    long long transaction_authoritative_poison_expected = 0;
    long long transaction_authoritative_poison_checks = 0;
    long long transaction_authoritative_poison_passes = 0;
    long long transaction_physical_poison_expected = 0;
    long long transaction_physical_poison_checks = 0;
    long long transaction_physical_poison_passes = 0;
    long long transaction_history_poison_expected = 0;
    long long transaction_history_poison_checks = 0;
    long long transaction_history_poison_passes = 0;
    bool endpoint_cache_valid = false;
    bool endpoint_cache_cancellation_control = false;
    bool endpoint_cache_transport_poison_rejected = false;
    bool endpoint_cache_poison_rejected = false;
    bool c1_batch_late_stencil_rejected = false;
    bool c1_batch_late_stencil_no_mutation = false;
    bool c1_batch_late_stencil_nonvacuous = false;
    bool c1_batch_late_log_rejected = false;
    bool c1_batch_late_log_no_mutation = false;
    bool c1_batch_late_log_nonvacuous = false;
    bool c1_batch_late_shift_rejected = false;
    bool c1_batch_late_shift_no_mutation = false;
    bool c1_batch_late_shift_deep_path = false;
    bool c1_activation_j_failure_rollback = false;
    bool c1_activation_recovery_failure_rollback = false;
    bool c1_activation_cache_failure_rollback = false;
    bool c1_activation_success_nonvacuous = false;
};
WholeAtomicDeskReport evo_whole_atomic_desk_probe();

// Deterministic scorer/schedule/clone checks for the terminal whole-endpoint
// triad.  These exercise no hierarchy solve and perform no time evolution.
struct WholeTriadDeskReport {
    bool schedule_exact = false;
    bool direct_order_two = false, direct_order_three = false;
    bool finer_floor_suspends = false;
    bool upward_floor_crossing_fails = false;
    bool endpoint_order_two = false, endpoint_coefficients = false;
    bool endpoint_floor_suspends = false;
    bool amplitude_cap_rejects = false, middle_allocation_uses_min = false;
    bool metric_norm_valid = false, metric_norm_symmetric = false;
    bool metric_gradient_nonzero = false, retained_defect_formula = false;
    bool endpoint_difference_formula = false;
    bool source_momentum_poison_detected = false;
    bool clone_hash_identity = false, clone_storage_disjoint = false;
    bool clone_poison_detected = false;
    bool natural_dt_pass = false, natural_dt_fail_control = false;
    bool natural_dt_limiter = false, natural_dt_force_limiter = false;
    bool natural_dt_reduction_mismatch = false;
    bool science_failure_preserves_protocol = false;
    bool legacy_fast_candidate_accepts = false;
    bool iterated_fast_candidate_rejected = false;
    bool iterated_converged_candidate_accepts = false;
    bool iterated_six_call_bound = false;
    bool iterated_first_accepted_distinct = false;
    bool iterated_science_excludes_only_rsrc = false;
};
WholeTriadDeskReport evo_whole_triad_desk_probe();

// --------------------------------------------------------------- spectrum
// Direct (slow) DFT of an unevenly sampled real series with a Hann window and
// trapezoidal weights.  Frequencies in CODE units (1/M_sun).  Used instead of
// an FFT because the KDK timestep is adaptive, so the samples are not uniform.
struct Spectrum {
    std::vector<double> f, power;
    // peaks, sorted by descending power, with parabolic sub-bin refinement
    std::vector<double> peak_f, peak_p;
};
Spectrum dft_peaks(const std::vector<double>& t, const std::vector<double>& y,
                   double fmin, double fmax, int nf, int npeaks,
                   double t_skip = 0.0);

// Code frequency -> kHz.  1 code time unit = G M_sun / c^3.
double code_freq_to_kHz(double f_code);

// EVENT-TIME ENTROPY SPLIT (EvoParams::combustion_av_event_time_split).
// Re-express one particle's material coordinate from the reactant EOS onto
// the product EOS at a COMMON density, exactly in specific internal energy:
//
//     u        = from.u_cold(rho) + (sigma_in + tail_in) rho^(G_th,from - 1)
//     q_out    = exact_j_invariant(to, rho, u)          [its tail is 0]
//
// The caller supplies the density at which the two EOS are compared; on the
// combustion event that is the endpoint density, which is also the density
// the whole kick2 fixed point uses, so the re-basing is exact rather than an
// approximation.  Returns false (and leaves q_out unspecified) unless the
// input is a valid material-route coordinate -- Cold with sigma == 0 and
// tail == 0, or Thermal with sigma > 0 -- and the result is one too.  A
// Subcold result is refused on purpose: the product cold curve is expected
// to lie lower, so Subcold means the state landed below the product cold
// branch and the caller must fail closed rather than clamp.
bool combustion_av_rebase_material(const HybridEOS& from_eos,
                                   const HybridEOS& to_eos, double rho,
                                   const ExactJInvariant& q_in, double tail_in,
                                   ExactJInvariant& q_out);

} // namespace xcfc

#endif // XCFC_EVOLVE_HPP
