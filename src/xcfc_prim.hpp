// =============================================================================
// xcfc_prim — ROADMAP #8, STAGE B2: CONSERVED -> PRIMITIVE RECOVERY.
//
// "The per-particle root find that runs every step, on every particle, for the
//  whole run, and that is where relativistic hydro codes actually bleed."
//
// This module is STANDALONE and is validated STANDALONE, before any relativistic
// evolution exists (src/xcfc_prim_test.cpp -> tests/report_xcfc_B2_prim.json).  It
// includes nothing from the project except <cmath> and friends; in particular it
// does NOT include xcfc.hpp or xcfc_tov.hpp and knows nothing about grids, SPH
// neighbours or multigrid.  Nothing in src/main.cpp is touched.
//
// =============================================================================
// 1. CONVENTIONS  (G = c = M_sun = 1, SPEC Sec. 1)
// =============================================================================
// Metric (conformal flatness, as in stage B1):
//     ds^2 = -alpha^2 dt^2 + psi^4 delta_ij (dx^i + beta^i dt)(dx^j + beta^j dt)
//     gamma_ij = psi^4 delta_ij ,   gamma^ij = psi^-4 delta^ij ,   sqrt(gamma) = psi^6
//
// Fluid: rho is the REST-MASS density, u the specific internal energy,
//        P the pressure, h = 1 + u + P/rho the specific enthalpy,
//        v^i the Eulerian (normal-observer) 3-velocity, so that
//        v^2 = gamma_ij v^i v^j = psi^4 (v^x v^x + v^y v^y + v^z v^z),
//        W = 1/sqrt(1 - v^2).
//
// Conserved (Valencia) variables, UNDENSITISED:
//     D    = rho W                                  rest-mass density
//     S_i  = rho h W^2 v_i ,   v_i = gamma_ij v^j    momentum density (COVARIANT)
//     tau  = rho h W^2 - P - D                       energy density minus rest mass
// and their metric-contracted momentum scalar
//     S2   = gamma^ij S_i S_j = psi^-4 (S_x^2 + S_y^2 + S_z^2).
//
// DENSITISED ("starred") variables, which are the ones the SPH particles carry
// and the ones stage B1 deposits on the grid:
//     D*   = psi^6 D ,   S*_i = psi^6 S_i ,   tau* = psi^6 tau .
// Stage B1's report states this explicitly: "sum_p m_p W(|x-x_p|, h_dep) ->
// N*(x) because the SPH particle masses ARE the conserved densitised rest
// masses", i.e. N* == D* and m_p is a constant of the motion.  Recovery is
// therefore always performed on the UNDENSITISED triple obtained by dividing by
// psi^6, which is exactly what recover_densitised() below does.  For the static
// star of B1 (W = 1, beta^i = 0) this reduces to E* = psi^6 rho(1+u) and
// S* = psi^6 * 3P, reproducing B1's source formulas; the relation between B1's
// E and the tau used here is E = tau + D, with E* = tau* + D*.
//
// Index placement is fixed and is NOT symmetric: S_i is stored with a LOWER
// index (it is the natural conserved momentum), v^i with an UPPER index (it is
// the natural transport velocity).  The conversions v_i = psi^4 v^i and
// S^i = psi^-4 S_i are applied inside this module and nowhere else.
//
// =============================================================================
// 2. WHY THIS IS A 1D ROOT FIND HERE (and what that buys)
// =============================================================================
// The hard case in the literature is a tabulated finite-temperature EOS with a
// composition variable, where recovery is a 2D or 3D inversion with table
// look-ups inside the iteration.  This project's EOS family is the Bauswein-style
// hybrid of SPEC Sec. 17,
//
//     P(rho, u) = P_cold(rho) + (Gamma_th - 1) rho u_th ,
//     u_th      = max(0, u - u_cold(rho)) ,      u_cold' (rho) = P_cold/rho^2 ,
//
// with P_cold an explicit analytic function (polytrope SPEC Sec. 2, piecewise
// polytrope Sec. 20, linearised MIT bag Sec. 2).  P is therefore LINEAR IN u at
// fixed rho, and the whole inversion collapses to a single scalar equation in
// the Lorentz factor.  Derivation, with T := tau + D and x := W:
//
//     rho = D/x                                              (definition of D)
//     Z  := rho h W^2 = tau + D + P = T + P                  (definition of tau)
//     h   = Z/(D x)                                          (Z = D h x)
//     u   = h - 1 - P/rho = (T+P)/(D x) - 1 - P x/D          (*)
//
// Substituting (*) into the hybrid EOS and solving the resulting LINEAR equation
// for P gives P explicitly as a function of x alone:
//
//     A(x) = Gamma_th - (Gamma_th - 1)/x^2                                > 0
//     N(x) = P_cold(rho) + (Gamma_th - 1) [ T/x^2 - D/x - D u_cold(rho)/x ]
//     P(x) = N(x)/A(x)                                       (thermal branch)
//     P(x) = P_cold(rho)                                     (cold branch, u_th = 0)
//
// with the branch chosen exactly (no iteration): evaluate u at P = P_cold via
// (*); if it is <= u_cold(rho) the cold branch IS the solution, otherwise the
// thermal branch is.  This is rigorous because P - P_cold - (Gamma_th-1) rho
// max(0, u(P) - u_cold) is strictly increasing in P (du/dP = (1-x^2)/(D x) <= 0),
// so the root in P is unique and the two branches cannot both be valid.
//
// The remaining equation is the momentum constraint,
//
//     f(x) = S2 - Z(x)^2 (1 - 1/x^2) = 0 ,      Z(x) = T + P(x),
//
// solved for x = W in [1, W_ub].  NO nested root find, NO table inversion, NO
// automatic differentiation: dP/dx is written out analytically below (and in
// xcfc_prim.cpp), using the exact identity d u_cold/dx = -P_cold(rho)/D that
// follows from u_cold'(rho) = P_cold/rho^2 together with rho = D/x.
//
// =============================================================================
// 3. WHY THE BRACKET CANNOT FAIL  (the reason this is safe, stated once)
// =============================================================================
//   f(1)   = S2 >= 0                       because (1 - 1/x^2) vanishes at x = 1
//   f(W_ub) <= 0  with  W_ub = 1/sqrt(1 - S2/(T + P_min)^2),
// because P >= P_min for every admissible state of the EOS implies Z >= T+P_min,
// hence
//     S2 = Z^2 (1 - 1/W^2) >= (T+P_min)^2 (1 - 1/W^2)  =>  W <= W_ub .
// So an ANALYTIC bracket [1, W_ub] with a guaranteed sign change exists for every
// conserved state with S2 < (T+P_min)^2, and bisection on it cannot fail.  Newton
// is used for speed and is safeguarded against that bracket; the bracket is what
// carries the guarantee.
//
// P_min IS NOT DECORATION.  Until 2026-08 this section read W_ub = 1/sqrt(1 -
// S2/T^2), which is the P_min = 0 case, and the premise "P >= 0 for every EOS in
// this family" was stated as if it were a property of the module.  It is a
// property of the EOS.  A COHESIVE (self-bound) cold branch has P < 0 below its
// surface density, and there Z = T + P < T, so
//     1 - 1/W^2 = S2/Z^2 > S2/T^2 ,
// i.e. the true root lies strictly ABOVE the old bound for EVERY state with
// P < 0 and S2 > 0.  f(hi) was never evaluated -- the invariant was asserted,
// not checked -- so the iterate walked to hi, |dx| fell below tol*x there, and
// convergence was declared with PRIM_NO_CONVERGE UNSET.  The outer shell of
// every self-bound star is sub-surface by construction, so this was every
// surface particle, silently.  MEASURED on the cohesive bag test vehicle before
// the fix (src/xcfc_prim_negp_sweep.cpp): 8 of 8 states on the pre-registered
// grid and 187 of 480 on the full sweep returned a wrong primitive with NO flag
// set, worst 40%; after it, 0 and 0, with 63 states refused.
//
// The bound is now built by prim_build_bracket and VERIFIED:
//   - for P_min == 0 (Poly, PiecewisePoly and the truncated Bag) it is the
//     old expression and the sign change is a theorem, so no f(hi) vote is
//     taken -- see the comment on prim_build_bracket for why re-checking a
//     theorem in floating point would be a regression, not a safeguard;
//   - for P_min < 0 the P_min-aware bound is used, checked explicitly against
//     f(hi) <= 0, and widened geometrically (bounded) if that check fails;
//   - when no such bound exists (T + P_min <= 0, or S2 >= (T+P_min)^2) the
//     state is REFUSED with PRIM_NO_BRACKET.  There is no march.
//
// WHAT A BRACKET STILL DOES NOT GIVE YOU, on a cohesive branch, is a UNIQUE
// root -- see Sec. 3b.
//
// WHEN IS S2 < T^2?  This is NOT the same statement as v < c, and getting that
// wrong is easy.  Writing S2 = Z^2 v^2 and T = Z - P,
//     S2 >= T^2   <=>   Z v >= Z - P   <=>   P >= Z (1 - v) = rho h W^2 (1 - v)
//                 <=>   P >= (eps + P)/(1 + v)   <=>   P v >= eps
// Because v < 1, P v >= eps IMPLIES P > eps (for eps > 0), but the converse is
// false: P > eps does not imply P v >= eps at an arbitrary velocity.  Thus the
// dominant energy condition P <= eps is a sufficient condition for S2 < T^2
// and for this analytic bracket to exist, not a necessary one.  Some
// DEC-violating states still have S2 < T^2 when P v < eps.  States that fail
// the actual conserved-variable inequality, and states whose W would exceed
// the W_max ceiling, are handled by the documented repair policy in Sec. 4,
// never by an unbounded iteration.
//
// WHAT THE BRACKET DOES NOT GIVE YOU is uniqueness.  f is not globally monotone:
// for very hot, ultrarelativistic states (measured: |v| > 0.70 c together with
// u_th of order the rest mass) it can have three roots, all of them genuine
// inversions of the same conserved state.  See T6 in tests/report_xcfc_B2_prim.json
// for the measured region and the consequences; the practical answer is to warm
// start from the previous step, which is the default here.
//
// =============================================================================
// 3b. WHERE A COHESIVE BRANCH LOSES UNIQUENESS  (measured, and why we refuse)
// =============================================================================
// On a cohesive branch the specific enthalpy h = 1 + u_cold + P_cold/rho falls
// towards zero as rho falls (for the bag vehicle, exactly h = 1 + u_bind +
// (1/3) ln(rho/rho0)), and where it is small the map (rho, v) -> (D, S_i, tau)
// STOPS BEING INJECTIVE.  MEASURED on the vehicle at rho = 0.05 rho0, u_bind = 0,
// |v| = 0.3, where h = 1.4e-3: the conserved state has TWO inversions,
//     W = 1.0482848, rho = 0.050000 rho0   (the state it was built from), and
//     W = 1.00032  , rho = 0.052399 rho0   (a companion, u just above u_cold),
// and both reproduce D, S_i and tau to roundoff.  f is POSITIVE at both ends of
// the physical interval there, so no sign-changing bracket can isolate either
// one; a bracket built by widening upward from the old bound converges to the
// companion, which is a silently wrong answer of a different kind.
//
// This is why an absent P_min-aware bound is a REFUSAL and not a licence to
// widen.  The bound's existence (T + P_min > 0 and S2 < (T+P_min)^2) is the
// available certificate that the state is far enough from the h -> 0 edge for
// the root find to mean something; where the certificate is missing, the module
// says PRIM_NO_BRACKET rather than pick one of two answers.  Selecting between
// genuine inversions is a continuity question (warm start), not an algebraic
// one, and this module does not have the history to answer it.
//
// =============================================================================
// 4. FAILURE / REPAIR POLICY  (nothing is clamped silently)
// =============================================================================
// SPEC Sec. 17 established this project's convention for the u >= 0 clamp: the
// injected energy is ACCOUNTED (E_uclamp) and quoted with the closure, not
// hidden.  The same convention is applied here.  Repairs are attempted in this
// fixed order, each one setting a bit in the returned flag word and incrementing
// a counter (and, where it changes the physical content, accumulating the amount
// injected or removed) in PrimStats:
//
//   (a) PRIM_NONFINITE   any input non-finite -> atmosphere reset. Hard error.
//   (b) PRIM_ATMOSPHERE  D <= rho_atm -> rho = rho_atm, v^i = 0, u = u_cold.
//   (c) PRIM_TAU_FLOORED tau < 0 -> tau = 0 (policy.floor_tau, default on) for
//                        NON-COHESIVE EOS only.  On absolutely stable strange
//                        matter tau is physically negative even at rest:
//                        tau=rho u_cold and u_cold=(E/A)/m_b-1<0.  Flooring it
//                        would erase the binding energy and make gravitational
//                        mass follow baryonic mass.  A cohesive EOS therefore
//                        passes finite tau<0 into the proven bracket and only
//                        refuses if T=tau+D or that bracket is invalid.
//                        Where applied, records dE_tau_floor =
//                        w_E (tau_new - tau_old), a true ENERGY.
//   (d) PRIM_S_RESCALED  S2 > q_cap^2 T^2 (v would exceed the W_max ceiling)
//                        -> S_i multiplied by q_cap T/|S|.  Records the removed
//                        momentum, w_cons (|S|_old - |S|_new).  This is the
//                        standard Noble-style repair.
//   (e) PRIM_U_CLAMPED   recovered u < u_floor -> u = u_floor.  P is UNCHANGED
//                        (u < u_floor <= u_cold means the cold branch was taken,
//                        so P = P_cold(rho) already).  The clamp raises the
//                        specific enthalpy by |u| at fixed rho, W and P, so the
//                        conserved energy density moves by
//                            dtau = rho W^2 |u| = D W |u| ,
//                        and the recorded quantity is the ENERGY
//                            dE_uclamp = w_E D W |u| ,
//                        which for an SPH particle (weights below) is exactly
//                            m_a alpha_a W_a |u_a| .
//                        NOTE THE FACTOR W: it is not optional, it is what
//                        makes this reproduce the energy the evolution actually
//                        gained.  Dividing the sum by the total rest mass now
//                        gives a genuine mass fraction.
//                        SPLIT INTO TWO CATEGORIES, because otherwise this
//                        counter is useless: an EXACTLY cold state (u_th = 0,
//                        which is what a relaxed star and every dust particle
//                        below the bag surface is) lands on u = 0 +- roundoff,
//                        so half of them come back with u < 0 at the 1e-16
//                        level and would fire a "clamp" every step.  If |u| is
//                        within the predicted roundoff band of u,
//                            du_noise = 16 eps (|tau| + D + 2 P W) / (D W),
//                        the repair is reported as PRIM_U_ROUNDOFF and counted
//                        in n_u_roundoff; only a genuinely sub-floor u sets
//                        PRIM_U_CLAMPED.  Both accumulate dE_uclamp, so the
//                        energy accounting is complete either way.
//                        THE FLOOR IS u_floor(rho), NOT 0.  It is 0 for every
//                        EOS whose cold branch has u_cold >= 0.  It is
//                        u_cold(rho) where u_cold is itself negative, which is
//                        the signature of an absolutely stable self-bound
//                        branch: there u_cold(rho_s) IS the binding energy per
//                        unit rest mass (the plan measures -0.0629, -0.1089,
//                        -0.1634 for three published parameter sets), so a
//                        floor at 0 would fire on every particle every step and
//                        inject the binding energy back into the star.  The
//                        du_noise band is recalibrated to match: P enters as a
//                        magnitude (it cancels against D once negative), and
//                        the roundoff of the floor itself, ~eps|u_cold|, is
//                        added -- deep below the surface u_cold is large.
//   (f) PRIM_SUBCOLD     u_floor <= u < u_cold(rho): COUNTED AND REPORTED, NOT
//                        MODIFIED.  u_th = max(0, .) in the EOS already gives
//                        the correct (cold) pressure, so no energy is injected;
//                        but a persistent sub-cold population is the signature
//                        of an energy-losing scheme and stage C must watch it.
//                        The interval is EMPTY where u_cold < 0, because the
//                        floor is then the cold curve itself.  That is the
//                        correct answer, not a suppression: a state cannot be
//                        below the cold curve and above the floor at once.
//   (g) PRIM_BISECT      the safeguarded Newton had to fall back on bisection.
//                        Not an error; reported so the fallback rate is visible.
//   (h) PRIM_NO_CONVERGE  bisection hit max_bisect without meeting tol.  With
//                        the analytic bracket this cannot happen for sane
//                        max_bisect (each step halves), and it is a CHECK-level
//                        event for the caller; the best bracket midpoint is
//                        still returned so the caller can decide.
//   (i) PRIM_NO_BRACKET  no PROVEN sign-changing interval exists for this state
//                        on this EOS (Sec. 3, Sec. 3b).  A REFUSAL: no
//                        iteration is performed at all, nothing is repaired,
//                        and the returned primitive is the EVALUATION POINT
//                        handed back so the caller can report what it refused
//                        on.  It is NOT a solution.  Unreachable for any EOS
//                        with P_min == 0.
//                        v^i IS RETURNED AS ZERO on this path and only on this
//                        path.  v = S/(psi^4 Z) is exact only when Z came out of
//                        a converged solve; at the un-solved evaluation point it
//                        is not bounded by c (measured worst |v| = 47.5), and a
//                        superluminal v is not a conservative report -- the next
//                        prim_to_cons on it aborts the process.
//   (j) PRIM_RHO_DOMAIN  the recovered rho is below the EOS's rho_valid_min,
//                        i.e. outside the range where its cold branch describes
//                        matter at all.  A REFUSAL, DEFAULT OFF: only raised
//                        when pol.rho_valid_refuse is set, because the shipped
//                        behaviour is to return the extrapolated state and the
//                        archived receipts depend on it.  Raised only on a
//                        CONVERGED recovery whose rho landed below the edge; the
//                        atmosphere reset does not raise it (that reset is an
//                        accounted repair, see PrimStats::n_atm_subdomain).
//
// A return value of PRIM_OK (0) means: no repair, Newton converged, and the
// state is fully consistent.  Anything else must be surfaced by the caller.
// PRIM_REFUSED (the OR of (i) and (j)) must be REJECTED by the caller, and the
// recovery holds up its half of that contract in one specific way: a refused
// call NEVER writes back a conserved state.  recover() and
// recover_densitised() gate the re-synchronisation on
// `(flags & PRIM_REPAIRED) && !(flags & PRIM_REFUSED)`, so on a refusal the
// caller's Cons is left bit-identical to what it passed in.
// WHAT "no accounting" DOES AND DOES NOT MEAN.  A refused call can still have
// run the tau floor (c) and the momentum cap (d) first -- they execute before
// the bracket is built -- so PrimStats can come back with dE_tau_floor or
// dS_rescaled on a refusal.  Those amounts describe what the INTERNAL evaluation
// did to (tau_use, S2u); because the conserved state is not re-synchronised they
// were applied to nothing, and they are diagnostics, not ledger entries.  Both
// refusal bits fail PrimStats::clean(), and every caller counts them with the
// repairs, so a refused call stops the caller instead of entering a budget.
//
// =============================================================================
// 5. ACCOUNTING WEIGHTS  (w_cons, alpha) -- WHY THE COUNTERS TAKE THEM
// =============================================================================
// A REPAIR COUNTER IS ONLY USEFUL IF IT IS THE SAME KIND OF THING AS THE BUDGET
// IT IS COMPARED AGAINST.  Until 2026-07 the counters here accumulated bare
// conserved DENSITIES -- dE_uclamp += D*|u| summed over particles -- while the
// caller thresholded the sum against a MASS (|dE_uclamp| > tol * M0).  That is
// a dimensional error, not a small one: the missing factor is the particle
// volume, which varies by more than an order of magnitude between a clamped
// core particle and an h-clamped surface particle, and the measured error in
// the total ran from 0.26x to 7.2x across four archived runs.  It let one run
// through at 3.1x its own abort limit and stopped another at 0.98x.
//
// The fix is to make the caller hand in the conversion, because only the caller
// knows the particle's volume and the metric:
//
//   w_cons  converts an UNDENSITISED conserved DENSITY (D, S_i, tau) into this
//           particle's contribution to the corresponding conserved TOTAL.  An
//           SPH particle carries the densitised rest mass m_a with D*_a =
//           psi^6 D_a = sum_b m_b W_ab, so its flat coordinate volume is
//           V_a = m_a/D*_a and
//               w_cons = psi^6 m_a / D*_a          (the PROPER volume),
//           chosen so that w_cons * D_a = m_a identically.
//   alpha   the lapse.  The evolved specific energy is the Killing-like
//           eps = alpha (h W - P/(rho W)) = alpha (tau + D)/D, so a change dtau
//           in the undensitised tau moves the conserved total sum_a m_a eps_a
//           by  alpha * w_cons * dtau.  Write  w_E := alpha * w_cons.
//
// Defaults (1, 1) reproduce the old metric-free "per unit flat coordinate
// volume" convention, which is all the standalone B2 driver needs; the ONE
// number that then differs from the pre-fix code is dE_uclamp, which gains its
// missing factor W (see (e) above).
// =============================================================================
#ifndef XCFC_PRIM_HPP
#define XCFC_PRIM_HPP

#include <cmath>
#include <cstddef>
#include <vector>

namespace xcfc {

// One invariant for every relativistic sound-speed consumer.  A value at the
// light-speed boundary is already inadmissible: characteristic speeds must be
// strictly subluminal, not merely no larger than c.  Keep this predicate here
// beside HybridEOS so initial data, combustion, recovery and binary helpers do
// not grow subtly different NaN/range policies.
inline bool valid_relativistic_cs2(double cs2) noexcept {
    return std::isfinite(cs2) && cs2 >= 0.0 && cs2 < 1.0;
}

// ---------------------------------------------------------------- unit system
// SPEC Sec. 1.  Recomputed from the primary constants, never from a rounded
// literal.  Needed by the piecewise polytrope, whose published parameters are
// in cgs, and by the human-facing radius reports.
double rho_unit_cgs();   // M_sun / L0^3   ~ 6.17585e17 g/cc
double c_cgs();
double length_unit_km(); // L0 = G M_sun / c^2  ~ 1.4766250 km

// ================================================================ EOS
// Hybrid cold + Gamma-law-thermal EOS of SPEC Sec. 17:
//     P = P_cold(rho) + (Gamma_th - 1) rho max(0, u - u_cold(rho))
// with four cold branches.  rho is the REST-MASS density throughout.
//
// NOTE ON THE BAG EOS AND SPEC Sec. 21.  In the Newtonian code the quark EOS
// (kind 0) interprets its density variable as the ENERGY density, because a
// Newtonian code has only one density and that choice makes the internal energy
// gravitate.  SPEC Sec. 21 records that this is a convention forced by the
// Newtonian formulation and that "the honest fix is ROADMAP #8, where the
// distinction is not a convention".  This module IS that fix: rho here is
// unambiguously the rest-mass density, eps = rho(1+u) is the energy density,
// and the two enter the metric through different conserved variables (D and
// tau).  P_cold and u_cold for the bag branch are SPEC Sec. 17's own formulas,
// P_cold = max(0, (rho - rho0)/3) and u_cold = (1/3)(ln(rho/rho0) + rho0/rho - 1),
// now read with rho = rest mass.  What matters for THIS module is the structure
// they share with the physical bag EOS and not their calibration: P_cold is
// continuous but has a DISCONTINUOUS derivative at rho0 (cs_cold jumps from 0 to
// 1/sqrt(3)) and the material below rho0 is pressureless dust.  That is the
// awkward corner recovery has to survive, and it is tested here.
enum class EosKind { Poly = 0, PiecewisePoly = 1, Bag = 2, StrangeBag = 3 };

// The quadratic coefficient in the generic strange-matter potential is often
// written either as one effective parameter a2, or as
//
//     a2 = m_s^2 - 4 Delta^2 .
//
// Those are two parameterisations of the SAME term, not independent terms to
// add together.  Keeping the provenance prevents a restart or paper table from
// silently double-counting the superconducting gap.
enum class StrangeA2Provenance {
    None = 0,
    ExplicitEffectiveA2 = 1,
    DerivedFromMsAndGap = 2
};

struct StrangeBagParameters {
    // User-facing physical inputs.  B14 is B^(1/4), in MeV; a2 is the effective
    // m_s^2 - 4 Delta^2 coefficient, in MeV^2.  For ExplicitEffectiveA2 the ms
    // and gap fields are zero and must not be interpreted as measured inputs.
    double B14_MeV = 0.0;
    double a4 = 0.0;
    double a2_MeV2 = 0.0;
    double ms_MeV = 0.0;
    double gap_MeV = 0.0;
    double baryon_mass_MeV = 939.56542052;
    StrangeA2Provenance a2_provenance = StrangeA2Provenance::None;

    // Derived coefficients, with mu_q in MeV and P, eps in MeV/fm^3:
    //   P   = (A4/3) mu_q^4 - A2 mu_q^2 - B
    //   eps =  A4    mu_q^4 - A2 mu_q^2 + B
    //   n_B = (4/9) A4 mu_q^3 - (2/3) A2 mu_q .
    double A4_MeVfm3_per_MeV4 = 0.0;
    double A2_MeVfm3_per_MeV2 = 0.0;
    double B_MeVfm3 = 0.0;

    // Zero-pressure surface and lower (zero-baryon-density) end of the stable
    // analytic branch.  rho_surface is the CONSERVED baryon rest-mass density,
    // m_b n_B, in code units; eps_surface is the gravitating cold energy
    // density and is generally different.
    double mu_surface_MeV = 0.0;
    double nB_surface_fm3 = 0.0;
    double rho_surface = 0.0;
    double eps_surface = 0.0;
    double mu_zero_nB_MeV = 0.0;
};

struct HybridEOS {
    static constexpr int MAXSEG = 7;

    EosKind kind      = EosKind::Poly;
    double  Gamma_th  = 1.75;      // SPEC Sec. 17 default

    // --- Poly:  P_cold = K rho^Gamma
    double K = 100.0, Gamma = 2.0;

    // --- Bag:   P_cold = max(0, (rho - rho0)/3)
    double rho0 = 0.0;

    // --- Relativistically consistent generic strange/quark matter ---------
    // Unlike the legacy Newtonian quark kind, rho is NOT eps/c^2.  It is
    // exactly m_b n_B, so sum_a m_a is a conserved baryonic rest mass while
    // eps = rho(1+u_cold) carries the EOS-dependent binding energy into the
    // metric.  This is the separation required for conservative combustion.
    StrangeBagParameters strange;

    // --- Bag COHESIVE CONTINUATION -- TEST VEHICLE, DEFAULT OFF -------------
    // With bag_cohesive the SAME closed forms are continued below rho0 instead
    // of being truncated to zero, so P_cold = (rho - rho0)/3 goes NEGATIVE and
    // u_cold keeps its first-law value.  bag_u_bind is the integration constant
    // of u_cold' = P_cold/rho^2, i.e. the binding energy per unit rest mass at
    // rho0: u_cold(rho0) = bag_u_bind.  An absolutely stable self-bound branch
    // has bag_u_bind < 0, which is the ONLY way this family produces u_cold < 0
    // and therefore the only way the u_cold-centred repair policy below is
    // exercised.  A constant added to u_cold leaves u_cold' = P_cold/rho^2
    // exactly intact, so the recovery Jacobian is unaffected.
    //
    // THIS IS A CLOSED-FORM TEST VEHICLE FOR THE RECOVERY, NOT PRODUCTION
    // PHYSICS: it is the SPEC Sec. 17 linearised bag with its truncation
    // removed, not a calibrated quark EOS, and nothing outside the desk tests
    // constructs it.  Default construction and make_bag() leave it off, and
    // with it off every expression below is the shipped one.
    bool   bag_cohesive = false;
    double bag_u_bind   = 0.0;

    // --- PiecewisePoly: segments i on [segB[i-1], segB[i]),
    //     P_cold = segK[i] rho^segG[i],  u_cold = segA[i] + segK[i] rho^(G-1)/(G-1)
    int    nseg = 0;
    double segK[MAXSEG] = {0}, segG[MAXSEG] = {0}, segA[MAXSEG] = {0};
    double segB[MAXSEG - 1] = {0};
    double rho_valid_min = 0.0;    // lower edge of the fit (crust floor), if any

    // GREATEST LOWER BOUND ON P over the EOS's admissible density range, i.e. a
    // number with P(rho, u) >= P_min for every admissible (rho, u).  It is the
    // single field the recovery consults to decide whether the P >= 0 bracket
    // theorem of Sec. 3 applies to this EOS.  ZERO FOR EVERY EXISTING KIND
    // (Poly, PiecewisePoly and the truncated Bag all have P_cold >= 0 and
    // u_th >= 0), so every bound and every clamp below collapses to the shipped
    // expression identically -- not approximately.  The cohesive Bag
    // continuation and physical StrangeBag branch set it negative.
    double P_min = 0.0;

    // The EOS declares that it can produce negative pressure.  This is the ONE
    // predicate that gates cohesive recovery behaviour; it is false for the
    // legacy production kinds and true for StrangeBag.
    bool   cohesive() const { return P_min < 0.0; }
    // Lower bound the recovered specific internal energy may legitimately
    // reach: 0 for a normal EOS, u_cold(rho) where the cold branch itself is
    // negative.  See the repair policy, Sec. 4 (e)/(f) below.
    double u_floor(double rho) const;

    int    seg(double rho) const;
    double P_cold(double rho) const;
    double dPcold_drho(double rho) const;      // analytic, used by the Jacobian
    double u_cold(double rho) const;
    double cs2_cold(double rho) const;         // relativistic (dP/deps)_cold

    double P(double rho, double u) const;      // full hybrid pressure
    double u_th(double rho, double u) const;
    double h(double rho, double u) const;      // specific enthalpy
    double eps(double rho, double u) const;    // energy density rho(1+u)
    double cs2(double rho, double u) const;    // relativistic sound speed squared

    // StrangeBag thermodynamic accessors.  They return zero for another EOS
    // kind, making accidental use visible without imposing a process exit in a
    // diagnostic.  mu is the QUARK chemical potential; mu_B = 3 mu.
    double strange_mu_q_MeV(double rho) const;
    double strange_nB_fm3(double rho) const;
    double strange_cold_eps(double rho) const;
    double surface_rho() const;
};

HybridEOS make_poly(double K, double Gamma, double Gamma_th = 1.75);
HybridEOS make_bag (double rho0, double Gamma_th = 1.75);
// The cohesive continuation of the SAME bag, as a DESK TEST VEHICLE for the
// negative-pressure recovery.  P_cold = (rho - rho0)/3 and u_cold =
// (1/3)(ln(rho/rho0) + rho0/rho - 1) + u_bind are evaluated for every rho > 0,
// so P < 0 below rho0.  Sets P_min = -rho0/3 and rho_valid_min to the density
// where the specific enthalpy h = 1 + u_bind + (1/3) ln(rho/rho0) reaches zero,
// which is the hard lower edge of the branch's validity (h <= 0 is not matter).
HybridEOS make_bag_cohesive(double rho0, double u_bind = 0.0,
                            double Gamma_th = 1.75);
// Generic zero-temperature strange-matter grand potential, using the same
// convention as the Newtonian `qm` EOS but with the density variable repaired:
// rho = m_b n_B is conserved and eps = rho(1+u_cold) gravitates.
//
// The first constructor derives a2 = m_s^2 - 4 gap^2 and records that
// provenance.  The second takes the already-effective a2 directly.  They are
// deliberately separate APIs so the gap cannot be counted twice.
HybridEOS make_strange_bag(double B14_MeV, double a4,
                           double ms_MeV, double gap_MeV,
                           double baryon_mass_MeV = 939.56542052,
                           double Gamma_th = 1.75);
HybridEOS make_strange_bag_a2(double B14_MeV, double a4,
                              double a2_MeV2,
                              double baryon_mass_MeV = 939.56542052,
                              double Gamma_th = 1.75);
// Read, Lackey, Owen & Friedman 2009 4-parameter fit, built exactly as
// SPEC Sec. 20 / main.cpp::pp_build (derived crossings, chained u_cold
// constants).  `name` selects a Table III preset; lambda is the Sec. 20b
// stiffness knob (1 = published EOS).
HybridEOS make_pp  (const char* name, double lambda = 1.0, double Gamma_th = 1.75);
// Preset-table introspection.  Exposed so a caller can VALIDATE a name (and
// print the legal set) before make_pp is reached; make_pp's own reaction to an
// unknown name is a hard exit, which is the right answer inside a solve and the
// wrong one for an argv typo.  Index order is the table's own.
int         pp_preset_count();
const char* pp_preset_name(int i);          // nullptr if i is out of range
bool        pp_preset_exists(const char* name);
HybridEOS make_pp_params(double log10p1, double g1, double g2, double g3,
                         double lambda = 1.0, double Gamma_th = 1.75);

// ================================================================ states
struct Prim {
    double rho = 0.0;      // rest-mass density
    double u   = 0.0;      // specific internal energy
    double P   = 0.0;      // pressure (consistent with rho,u through the EOS)
    double W   = 1.0;      // Lorentz factor
    double vx = 0.0, vy = 0.0, vz = 0.0;   // v^i, CONTRAVARIANT
};

struct Cons {
    double D  = 0.0;                       // rho W
    double Sx = 0.0, Sy = 0.0, Sz = 0.0;   // S_i, COVARIANT
    double tau = 0.0;                      // rho h W^2 - P - D
};

// Exact forward map (no iteration).  psi is the conformal factor; psi = 1 gives
// the flat-metric form.
Cons prim_to_cons(const HybridEOS& eos, const Prim& p, double psi);
// Densitised version: every component multiplied by psi^6.  These are the
// quantities an SPH particle carries (m_p == D* integrated over its volume).
Cons prim_to_cons_densitised(const HybridEOS& eos, const Prim& p, double psi);

// ================================================================ policy
struct PrimPolicy {
    double rho_atm    = 1.0e-13;  // atmosphere rest-mass density (code units)
    double W_max      = 1.0e3;    // hard Lorentz-factor ceiling
    double tol        = 1.0e-12;  // relative convergence tolerance on W
    int    max_newton = 60;
    int    max_bisect = 200;
    bool   floor_tau  = true;     // tau < 0 -> 0 for non-cohesive EOS; see (c)
    bool   clamp_u    = true;     // u < u_floor -> u_floor (see policy (e) above)
    bool   warm_start = true;     // use the incoming Prim::W as the first guess
    // Bounded geometric widening of the root bracket (hi - 1 doubles), used
    // ONLY when the EOS declares P_min < 0 and the analytic bound it supplies
    // fails its explicit f(hi) <= 0 verification at floating-point margin.
    // Never reached by an EOS with P >= 0, where the sign change at hi0 is a
    // theorem (Sec. 3).
    //
    // THE DEFAULT IS ZERO: NO WIDENING AT ALL.  A state whose analytic bound
    // fails its own f(hi) <= 0 check is REFUSED, not marched on.
    //
    // The budget used to be 4, on the strength of a 480-state table that said 4
    // "never guesses".  IT WAS GRID LUCK, and the way it failed is the reason
    // the knob now defaults off.  Measured on make_bag_cohesive(6.5e-4, 0, 1.75)
    // with |P_min| deliberately UNDERSTATED (xcfc_prim_negp_sweep --pmin-scale
    // s, --max-widen w, --dense), silent = wrong round trip with NO flag set:
    //
    //   s = 0.5, 480-state FULL grid -- THE OLD TABLE, REPRODUCED EXACTLY, so
    //   the disagreement below is about the grid and not about the harness:
    //     max_widen   1     2     4     8    64
    //     silent      0     0     0     1    15
    //     refused    84    71    53    26     1
    //   s = 0.5, 3450-state DENSE grid, same region and same EOS:
    //     max_widen   0     1     2     4     8    64
    //     silent      0     0     0     0    24   133
    //     refused  1656  1257   999   679   291    59
    //   s = 0.9 -- a TEN PER CENT understatement -- DENSE grid:
    //     max_widen   0     1     2     4     8    64
    //     silent      0     3    27    69   108   133
    //     refused   504   363   282   156    84    53
    //     worst silent round-trip error 7.5e-02 (w=1) rising to 4.0e-01 (w>=4).
    //
    // A MILD MIS-DECLARATION IS MORE DANGEROUS THAN A SEVERE ONE, which is what
    // the old table's coarse grid hid.  At s = 0.5 the bound is so tight that f
    // stays positive through the whole budget and the state is refused; at
    // s = 0.9 a single doubling steps over the physical root and lands on the
    // companion root of Sec. 3b, which reproduces (D, S_i, tau) to roundoff and
    // is returned with no flag.  So the budget does NOT trade "refuse" against
    // "guess" monotonically in the size of the EOS bug -- it guesses precisely
    // where the bug is small enough to be plausible.  ONE doubling is already
    // enough to guess.  The largest budget that never guesses is 0.
    //
    // WHAT ZERO COSTS: nothing measured.  Widening was justified as a net for
    // the floating-point margin by which a PROVEN bound can land the wrong side
    // of zero.  On the correctly declared EOS (s = 1) that margin has never been
    // needed once: 0 widening steps and an IDENTICAL 2455 OK / 995 refused split
    // at max_widen 0, 1, 2, 4, 8 and 64 over the 3450-state DENSE grid, the same
    // at every budget over the 480-state FULL grid, and 0 steps with an
    // identical 2730/720 split over two further DENSE arms restricted to
    // |v| <= 0.01 and |v| <= 0.001 -- the near-rest region where the bound is
    // most likely to round to hi == 1.0 and where a budget of 0 would first show
    // up as an over-refusal.  The net is safe exactly where it is not needed.
    // Raise it only with a specific state in hand that needs it, knowing that a
    // state which needs a doubling on a correctly declared EOS is indisputably
    // a roundoff case -- and that the same doubling on a 10%-wrong P_min is a
    // 40%-wrong primitive with no flag.  Unreachable for any EOS with
    // P_min == 0: prim_build_bracket returns the shipped bound before it.
    // Receipts: tests/stage2/negp_sweep_REPAIR_widen_s{1.0,0.9,0.5}_w{0,1,2,4,8,64}
    // .json and negp_sweep_REPAIR_nearrest_v{0.001,0.01}_w{0,4}.json, all from
    // the shipped xcfc_prim_negp_sweep with --dense --pmin-scale --max-widen, so
    // the table above is reproducible from the binary and not from an edit to
    // this default.
    int    max_widen  = 0;
    // REFUSE (PRIM_RHO_DOMAIN) instead of returning a state whose recovered
    // rest-mass density is below the EOS's declared rho_valid_min.  DEFAULT
    // OFF: the shipped behaviour is to return the extrapolated state, and every
    // archived run and receipt depends on that.  Turn it on for an EOS whose
    // rho_valid_min is a HARD domain edge (the cohesive bag's h = 0 density)
    // rather than the soft lower edge of a fit.
    bool   rho_valid_refuse = false;
};

// ================================================================ flags
enum PrimFlags {
    PRIM_OK          = 0,
    PRIM_BISECT      = 1 << 0,
    PRIM_ATMOSPHERE  = 1 << 1,
    PRIM_S_RESCALED  = 1 << 2,
    PRIM_TAU_FLOORED = 1 << 3,
    PRIM_U_CLAMPED   = 1 << 4,
    PRIM_SUBCOLD     = 1 << 5,
    PRIM_NO_CONVERGE = 1 << 6,
    PRIM_NONFINITE   = 1 << 7,
    PRIM_U_ROUNDOFF  = 1 << 8,
    // REFUSALS.  Neither bit repairs anything and neither may be treated as a
    // converged answer: the returned primitive is an EVALUATION POINT handed
    // back so the caller can report it, not a solution of the conserved state.
    PRIM_NO_BRACKET  = 1 << 9,   // no PROVEN sign-changing bracket for this state
    PRIM_RHO_DOMAIN  = 1 << 10   // recovered rho below the EOS's rho_valid_min
};
// Bits that mean "the returned state is not the exact inverse of the input".
// PRIM_REPAIRED drives the conserved re-synchronisation c = prim_to_cons(p) in
// recover(); the refusals are deliberately not members.
//
// KEEPING THEM OUT OF THIS MASK IS NOT SUFFICIENT AND MUST NOT BE MISTAKEN FOR
// THE GUARD.  The repairs are not mutually exclusive with the refusals: the tau
// floor and the momentum cap run BEFORE the bracket is built, so
// PRIM_TAU_FLOORED and PRIM_S_RESCALED co-occur with PRIM_NO_BRACKET routinely
// (measured: 3840 of 7860 refusals over a 10004-state evolution-shaped grid on
// make_bag_cohesive).  The re-synchronisation is therefore gated on
// `(flags & PRIM_REPAIRED) && !(flags & PRIM_REFUSED)` at both call sites, and
// that test -- not this mask -- is what keeps a refused evaluation point out of
// the conserved state.
const int PRIM_REPAIRED = PRIM_ATMOSPHERE | PRIM_S_RESCALED | PRIM_TAU_FLOORED
                        | PRIM_U_CLAMPED  | PRIM_NONFINITE;
// Bits a caller must reject before accepting the returned primitive.
const int PRIM_REFUSED  = PRIM_NO_BRACKET | PRIM_RHO_DOMAIN;

// ================================================================ statistics
// Accumulated over many calls.  ALL repairs are counted and, where they change
// the physical content, the amount is accumulated (SPEC Sec. 17's E_uclamp
// convention).  THE ACCUMULATED AMOUNTS ARE IN THE CALLER'S CONSERVED UNITS,
// set by the (w_cons, alpha) weights of Sec. 5 above: with the SPH weights
// dE_* are ENERGIES, dM_atmosphere is a MASS and dS_rescaled is a MOMENTUM, all
// directly comparable with sum_a m_a eps_a, sum_a m_a and sum_a m_a s_i,a.
// With the default weights (1, 1) they are per unit flat coordinate volume of
// the undensitised variables, as before.
struct PrimStats {
    long long n_calls        = 0;
    long long n_newton_iters = 0;   // total Newton steps
    long long n_bisect_iters = 0;   // total bisection steps
    int       worst_iters    = 0;   // worst total (newton+bisect) for one call
    long long n_used_bisect  = 0;   // calls that needed >= 1 bisection step
    long long n_atmosphere   = 0;
    long long n_S_rescaled   = 0;
    long long n_tau_floored  = 0;
    long long n_u_clamped    = 0;   // genuine u < 0, outside the roundoff band
    long long n_u_roundoff   = 0;   // u < 0 at the roundoff level of u itself
    long long n_subcold      = 0;
    long long n_no_converge  = 0;
    long long n_nonfinite    = 0;
    long long n_no_bracket   = 0;   // refusals: no proven bracket (never a march)
    long long n_rho_domain   = 0;   // refusals: recovered rho below rho_valid_min
    long long n_bracket_widen = 0;  // total geometric widening steps taken
    // ATMOSPHERE RESETS PERFORMED BELOW THE EOS's OWN DOMAIN EDGE.  A REPORT,
    // NOT A REFUSAL: the reset is a repair, it books dM_atmosphere/dE_atmosphere
    // and it requires the conserved re-synchronisation, so it cannot also be a
    // refusal (which vetoes that write-back).  What this counts is a property of
    // the POLICY, not of the state -- pol.rho_atm < eos.rho_valid_min is either
    // true for every particle in the run or for none -- so a non-zero value here
    // says "this run's atmosphere floor is not matter on this EOS", which on a
    // cohesive branch means h < 0 at rho_atm.  Counted only when the caller
    // asked for the domain to be honoured (pol.rho_valid_refuse).  The
    // cohesive-aware floor that removes it is Stage 3.
    long long n_atm_subdomain = 0;
    // Every one of these is w * (new - old) with w the matching weight of
    // Sec. 5, i.e. an EXTENSIVE amount, not a density.
    double    dE_uclamp      = 0.0; // sum w_E   D W (u_new - u_old) (E INJECTED)
    double    dE_tau_floor   = 0.0; // sum w_E   (tau_new - tau_old) (E INJECTED)
    double    dE_atmosphere  = 0.0; // sum w_E   (tau_atm - tau_old) (E INJECTED)
    double    dS_rescaled    = 0.0; // sum w_cons(|S|_old - |S|_new) (p REMOVED)
    double    dM_atmosphere  = 0.0; // sum w_cons(D_new - D_old)     (M INJECTED)
    // THE PRE-2026-07 FORMULA, kept and accumulated alongside so that any run
    // exhibits the defect and its repair on the same particles: sum D |du| with
    // no volume weight and no factor W, i.e. a DENSITY that was being compared
    // against a mass.  Reported, never used.
    double    dE_uclamp_legacy_density = 0.0;
    // Convenience: total energy handed to the state by ALL repairs.  This is
    // the quantity a caller's energy budget must be able to close on.
    double    dE_repair_total() const {
        return dE_uclamp + dE_tau_floor + dE_atmosphere;
    }

    void reset();
    void merge(const PrimStats& o);
    bool clean() const;             // no repairs, no non-convergence
};

// ================================================================ the solver
// CORE, metric-free scalar form.  Takes the undensitised (D, S2, tau) with
// S2 = gamma^ij S_i S_j already contracted, and the warm-start Lorentz factor
// W_guess (pass 1.0 for a cold start).  Writes rho, u, P, W into `out` and
// leaves out.v{x,y,z} untouched.  Returns the OR of PrimFlags.
// `S2_out`, if non-null, receives the (possibly rescaled) S2 actually used, so
// the caller can rescale S_i consistently.  `Z_out`, if non-null, receives
// Z = rho h W^2 BEFORE any u clamp — the quantity the velocity must be divided
// by, since S_i = Z v_i is the relation the root find actually solved.
// `w_cons` and `alpha` are the accounting weights of Sec. 5; they affect ONLY
// the PrimStats amounts and never the returned state.
int recover_core(const HybridEOS& eos, const PrimPolicy& pol,
                 double D, double S2, double tau, double W_guess,
                 Prim& out, PrimStats* st = nullptr,
                 int* iters = nullptr, double* S2_out = nullptr,
                 double* Z_out = nullptr,
                 double w_cons = 1.0, double alpha = 1.0);

// UNDENSITISED vector form.  `p` is in/out: on entry p.W is the warm start
// (ignored if pol.warm_start is false), on exit p is the full primitive state
// including v^i.  `c` is modified only if S_i has to be rescaled, so pass a copy
// if the caller must keep the original.
int recover(const HybridEOS& eos, const PrimPolicy& pol,
            Cons& c, double psi, Prim& p,
            PrimStats* st = nullptr, int* iters = nullptr,
            double w_cons = 1.0, double alpha = 1.0);

// DENSITISED vector form — the one stage C calls.  `c` holds (D*, S*_i, tau*)
// = psi^6 (D, S_i, tau).  Divides by psi^6, recovers, and rescales the stored
// S*_i in place if the repair policy had to touch the momentum.
// `w_cons` should be psi^6 m_a / D*_a (the particle's proper volume) and
// `alpha` the lapse, so that the PrimStats amounts come out as contributions to
// sum_a m_a (rest mass), sum_a m_a s_i,a (momentum) and sum_a m_a eps_a
// (energy).  The defaults leave the amounts as densities.
int recover_densitised(const HybridEOS& eos, const PrimPolicy& pol,
                       Cons& c, double psi, Prim& p,
                       PrimStats* st = nullptr, int* iters = nullptr,
                       double w_cons = 1.0, double alpha = 1.0);

// Read-only form for trial stages and diagnostics.  Recovery is performed on a
// private copy of `c`; every flag and returned primitive is exactly the one the
// mutating routine would have produced, but the caller's canonical state is
// never round-tripped.  A no-repair caller must keep the normal repair policy
// enabled and reject PRIM_REPAIRED, PRIM_U_ROUNDOFF and PRIM_NO_CONVERGE before
// accepting `p` (PRIM_SUBCOLD alone is report-only and is admissible).
int recover_densitised_view(const HybridEOS& eos, const PrimPolicy& pol,
                            const Cons& c, double psi, Prim& p,
                            PrimStats* st = nullptr, int* iters = nullptr,
                            double w_cons = 1.0, double alpha = 1.0);

// Batch form over particle arrays (OpenMP over particles, per-thread stats
// merged).  `psi` may be null, in which case psi = 1 everywhere.  `flags`, if
// non-null, receives the per-particle flag word.  Returns the OR of all flags.
int recover_batch(const HybridEOS& eos, const PrimPolicy& pol,
                  std::vector<Cons>& cons, const double* psi,
                  std::vector<Prim>& prim, PrimStats& st,
                  std::vector<int>* flags = nullptr);

// ======================================================= exact material jump
// Exact endpoint re-pairing at fixed (x,D*,s_i) and fixed branchwise material
// invariant.  This is the map called J in docs/L4_V2_WHOLE_OPERATOR_DESIGN.md:
//
//   D*  = psi^6 rho sqrt(1 + s^2/(h^2 psi^4)),
//   eps = alpha [h W - P/(rho W)] - beta^i s_i.
//
// It is deliberately a standalone, dormant API.  It owns no evolution state,
// performs no repair and writes no physical ledger.  The evolution layer owns
// persistent per-particle (tag,sigma), applies the returned delta_eps, and
// merges per-thread ExactJStats only for accepted J events.
enum class ExactJTag : unsigned char {
    Thermal = 0,     // sigma = kappa = (u-u_cold)/rho^(Gamma_th-1) > 0
    Cold    = 1,     // sigma = 0 exactly
    Subcold = 2      // sigma = delta = u-u_cold < 0
};

struct ExactJInvariant {
    ExactJTag tag = ExactJTag::Cold;
    double sigma = 0.0;
};

struct ExactJMetric {
    double alpha = 1.0, psi = 1.0;
    double betax = 0.0, betay = 0.0, betaz = 0.0; // beta^i, contravariant
};

struct ExactJPolicy {
    double residual_tol = 1.0e-13; // |psi^6 rho W-D*|/D*
    double bracket_tol  = 1.0e-13; // (rho_hi-rho_lo)/max(rho_mid,1e-14)
    double W_max        = 1.0e3;   // reject; never rescale momentum
    int    max_iters    = 64;      // total bracketed Newton/bisection iterations
};

enum class ExactJStatus {
    Ok = 0,
    SameMetric,
    InvalidInput,
    InvalidInvariant,
    BranchChange,
    DensityDomain,
    NegativeInternalEnergy,
    NonPositiveEnthalpy,
    NonCausal,
    LorentzLimit,
    NoBracket,
    NoConvergence
};

// Public scalar hook used by the derivative, bracket and EOS-join desk tests.
// `mass_derivative` is analytic along the retained branchwise invariant:
//   d(psi^6 rho W)/d rho = psi^6 W (1-v^2 c_sigma^2).
// A NegativeInternalEnergy result means u lies below eos.u_floor(rho), not
// necessarily below zero: a bound StrangeBag cold state legitimately has
// u_cold<0.  The result is expected below the admissible boundary of a subcold
// branch; no value in `out` is then an admissible physical state.
struct ExactJRootPoint {
    double rho = 0.0, u = 0.0, P = 0.0, h = 0.0;
    double W = 1.0, v2 = 0.0, cs2 = 0.0, causal_margin = 0.0;
    double mass_residual = 0.0, mass_derivative = 0.0;
};

struct ExactJResult {
    Prim prim;
    double eps = 0.0, delta_eps = 0.0;
    double B = 0.0, beta_dot_s = 0.0, tau_star = 0.0;
    double normalized_residual = 0.0, relative_bracket_width = 0.0;
    double causal_margin = 0.0, rho_lo = 0.0, rho_hi = 0.0;
    int iterations = 0, newton_iters = 0, bisect_iters = 0;
};

struct ExactJStats {
    long long n_calls = 0, n_same_metric = 0;
    long long n_thermal = 0, n_cold = 0, n_subcold = 0;
    long long n_root_failures = 0, n_branch_changes = 0, n_negative_u = 0;
    long long n_density_domain = 0, n_noncausal = 0, n_lorentz_limit = 0;
    long long n_newton_iters = 0, n_bisect_iters = 0;
    int worst_iters = 0;
    double max_normalized_residual = 0.0;
    double max_relative_bracket_width = 0.0;
    double min_target_u = 1.0e300;
    double min_causal_margin = 1.0e300;

    void reset();
    void merge(const ExactJStats& o);
};

// Extract the invariant ONCE from a non-mutating primitive view of an accepted
// hydro endpoint.  Comparisons are exact: no tolerance silently changes an
// exactly-cold or report-only subcold state into another branch.
ExactJStatus exact_j_invariant(const HybridEOS& eos, double rho, double u,
                               ExactJInvariant& out);

ExactJStatus exact_j_root_point(const HybridEOS& eos,
                                const ExactJInvariant& invariant,
                                double Dstar, double sx, double sy, double sz,
                                const ExactJMetric& metric, double rho,
                                ExactJRootPoint& out);

// Re-pair `source_prim` with `target_metric`.  The source metric is needed only
// for the REQUIRED literal same-metric early return.  In that arm no EOS/root
// expression is evaluated and source_prim/source_eps are copied bit-for-bit.
// Otherwise source_prim.rho is merely a warm root guess; the target state is
// determined solely by (D*,s_i,invariant,target_metric).  `out` is diagnostic
// scratch on failure and must be accepted only for Ok or SameMetric.
ExactJStatus exact_j_apply(const HybridEOS& eos, const ExactJPolicy& policy,
                           double Dstar, double sx, double sy, double sz,
                           const ExactJInvariant& invariant,
                           const ExactJMetric& source_metric,
                           const ExactJMetric& target_metric,
                           const Prim& source_prim, double source_eps,
                           ExactJResult& out, ExactJStats* stats = nullptr);

// Reconstruct the canonical/primitive state from the material invariant even
// when the metric is bit-identical to the current one.  Unlike exact_j_apply,
// this routine has no SameMetric copy arm: eps is a derived coordinate of
// (D*,s_i,metric,invariant), and source_prim is used only as a root warm start.
// This is the scalar building block for entropy/material formulations; it does
// not edit D*, s_i, position, or the invariant.
ExactJStatus exact_j_reconstruct(const HybridEOS& eos,
                                 const ExactJPolicy& policy,
                                 double Dstar, double sx, double sy, double sz,
                                 const ExactJInvariant& invariant,
                                 const ExactJMetric& metric,
                                 const Prim& source_prim, double source_eps,
                                 ExactJResult& out,
                                 ExactJStats* stats = nullptr);

const char* exact_j_status_string(ExactJStatus status);

// ------------------------------------------------------------- introspection
// The residual f(x) and its analytic derivative, exposed for testing: the
// uniqueness scan and the Jacobian check in xcfc_prim_test.cpp use them.
// Returns f, writes df/dx to *dfdx and the branch pressure to *P_out.
double prim_residual(const HybridEOS& eos, double D, double S2, double tau,
                     double x, double* dfdx = nullptr, double* P_out = nullptr,
                     bool* thermal_branch = nullptr);

// Analytic upper bound on W for a given conserved state (see Sec. 3 above).
// Returns a negative value if S2 >= T^2, i.e. if the state is unphysical.
// `P_min` is the EOS's greatest lower bound on P (HybridEOS::P_min).  The
// default 0 reproduces the shipped P >= 0 bound exactly; a negative value
// widens the bound to 1/sqrt(1 - S2/(T+P_min)^2), which is the smallest bound
// that is still PROVEN for an EOS whose pressure can go negative.
double prim_W_upper_bound(double D, double S2, double tau, double P_min = 0.0);

const char* prim_flags_string(int flags);   // human-readable, static buffer

} // namespace xcfc

#endif // XCFC_PRIM_HPP
