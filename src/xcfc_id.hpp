// =============================================================================
// xcfc_id — ROADMAP #8, STAGE B2:  RELATIVISTIC INITIAL DATA.
//
// "Turn stage B1's static TOV star into a CONSISTENT set of conserved variables
//  plus metric, ready to evolve."
//
// WHAT THIS ADDS OVER B1
// ----------------------
// B1 produced a particle realisation whose PRIMITIVES came from the analytic
// TOV profile and a metric solved from those particles.  Those two are NOT
// consistent with each other: the SPH density estimator does not reproduce the
// analytic rho, and the grid metric does not reproduce the analytic psi/alpha.
// An evolution started from analytically-exact data on a discretely-approximate
// metric oscillates spuriously, because the DISCRETE force terms do not cancel
// even though the CONTINUUM ones do.
//
// This module closes the loop:
//
//     positions + masses  ->  h, rho* (SPH sums)
//        -> primitives via psi        (primitive recovery, W = 1)
//        -> densitised sources E*, S* (kernel deposition, B1's deposit())
//        -> metric psi, alpha psi     (B1's fixed-point solves)
//        -> back to primitives ...                        (repeat)
//
// and then MEASURES the thing that actually predicts whether the evolution
// stage will work: the per-particle residual of the discrete relativistic
// Euler equation in the static limit.
//
// THE STATIC MOMENTUM EQUATION (derivation, because the balance test is only
// meaningful if the two force terms are the ones the evolution will use)
// -----------------------------------------------------------------------------
// SPH-in-GR from a discrete Lagrangian (Monaghan & Price 2001 -> Liptai & Price
// 2019 for the GR case).  With g = diag(-alpha^2, psi^4, psi^4, psi^4),
//
//     L = - sum_a m_a (1 + u_a) / u^t_a ,     1/u^t = sqrt(alpha^2 - psi^4 v^2)
//
// the canonical momentum per unit rest mass is  s_i = h u_i  (h = 1+u+P/rho the
// specific enthalpy, u_i the covariant 4-velocity), and the Euler-Lagrange
// equations give, for the STATIC case (v = 0, W = 1, u_i = 0):
//
//   ds_i/dt = -sum_b m_b [ Q_a/(Om_a rho*_a^2) d_i W_ab(h_a)
//                        + Q_b/(Om_b rho*_b^2) d_i W_ab(h_b) ]     (pressure)
//             - (1 + u_a) d_i alpha  +  6 alpha_a (P_a/rho_a) d_i psi_a / psi_a
//                                                                  (metric)
// with
//   Q = sqrt(-g) P = alpha psi^6 P          (the EFFECTIVE pressure; the
//                                            sqrt(-g) is NOT optional)
//   rho* = psi^6 rho W                      (the conserved/computing-frame
//                                            density; = sum_b m_b W_ab)
//   Om_a = 1 + (h_a/(3 rho*_a)) sum_b m_b dW_ab(h_a)/dh   (grad-h term)
//
// CONTINUUM CHECK (the reason to trust the split): the SPH pressure term tends
// to -(1/rho*) d_i(alpha psi^6 P); adding the metric terms and using
// rho* = psi^6 rho gives exactly
//
//     ds_i/dt  ->  -(alpha/rho) d_i P - h d_i alpha
//
// i.e. equilibrium <=> d_i P = -(eps + P) d_i ln alpha, the relativistic
// hydrostatic equation.  Note that psi CANCELS from the balance condition even
// though it appears in both force terms separately.
//
// The same equation is offered in the project's own SPEC Sec. 4 flavour
// (hbar_ab = (h_a+h_b)/2 symmetrisation, no grad-h Omega), so the Evolve stage
// can see what the choice costs.
//
// CONSERVED VARIABLES (Cordero-Carrion et al. 2009 / Valencia, densitised by
// psi^6 so that flat-space coordinate integrals are the conserved quantities)
// -----------------------------------------------------------------------------
//   D    = psi^6 rho W                      -> static: psi^6 rho   = rho*
//   S_i  = psi^6 rho h W^2 v_i              -> static: 0
//   tau  = psi^6 (rho h W^2 - P) - D        -> static: psi^6 rho u = rho* u
//   E*   = tau + D = psi^6 (rho h W^2 - P)  (source of the psi equation)
//   S*   = psi^6 S = psi^6 (3P + rho h W^2 v^k v_k) -> static: psi^6 3P
//
// ISOLATION: new files, include only xcfc.hpp / xcfc_tov.hpp.  Nothing in
// src/main.cpp, src/xcfc.cpp or src/xcfc_tov.cpp is touched.
// =============================================================================
#ifndef XCFC_ID_HPP
#define XCFC_ID_HPP

#include "xcfc.hpp"
#include "xcfc_tov.hpp"
#include "xcfc_surface.hpp"
#include <vector>
#include <cstddef>

namespace xcfc {

// --------------------------------------------------------------- SPH flavour
//   Hbar   SPEC Sec. 4: rho*_a = sum_b m_b W(r_ab, hbar_ab),
//          force uses (Q_a/rho*_a^2 + Q_b/rho*_b^2) grad W(r_ab, hbar_ab).
//          Momentum-conserving but NOT derivable from the discrete Lagrangian,
//          so it carries no grad-h (Omega) correction.
//   GradH  gather density rho*_a = sum_b m_b W(r_ab, h_a) with the exact
//          variable-h correction Omega_a; this is what the Lagrangian above
//          actually gives, and is the standard modern choice.
enum class SphFlavor { Hbar = 0, GradH = 1 };
const char* flavor_name(SphFlavor f);

// How the particle rest masses are assigned.
//   Equal        project convention: identical m_a, radial stretch of an HCP
//                lattice so the enclosed particle count tracks the enclosed
//                REST mass.  Spacing grows as rho falls -> the surface is the
//                worst-resolved region.
//   EqualVolume  uniform (unstretched) lattice, m_a proportional to the local
//                psi^6 rho.  Uniform resolution everywhere, huge mass contrast.
//                Provided only to MEASURE what equal-mass costs at the surface.
enum class MassMode { Equal = 0, EqualVolume = 1 };
const char* mass_mode_name(MassMode m);

// ------------------------------------------------------------------- params
struct IDParams {
    // --- grid / metric solve
    int    n         = 128;      // cells per dimension
    double Lfac      = 2.0;      // box half width / Rbar (B1: box does not
                                 // affect the FORCE, so keep it tight)
    double hfac      = 1.0;      // h_dep = max(h_sph, hfac * h_grid); B1 says
                                 // a fixed multiple of h_grid alone is fatal
    double mg_tol    = 1e-10;
    double outer_tol = 1e-9;

    // --- particles
    int      Ntarget  = 30000;
    double   nngb     = 50.0;
    SphFlavor flavor  = SphFlavor::GradH;
    MassMode  mass_mode = MassMode::Equal;
    double   hmax_over_Rbar = 0.5;   // clamp; particles at the clamp get Om = 1
    int      h_iters  = 40;
    double   h_tol    = 1e-10;

    // --- consistency loop
    int    max_iters  = 25;
    double tol        = 1e-12;   // max_a |dpsi_a| / psi_a
    bool   analytic_primitives = false;  // A/B: keep B1's analytic rho, u, P
    // Default OFF.  For a finite-density StrangeBag surface, calibrate the
    // conservative reference-kernel support sidecar before the first density
    // pass and carry it through the existing discrete relaxation.
    bool   finite_surface_support = false;
    bool   verbose    = false;
};

// ------------------------------------------------------------------ results
struct IDStats {
    int    iters = 0;
    double last_dpsi = 0.0, last_drho = 0.0;
    std::vector<double> hist_dpsi, hist_drho;
    // Safe-failure contract for reusable static data.  These report only work
    // the builder already performs; they never trigger an additional density
    // pass, elliptic solve, or consistency iteration.
    int    metric_solves = 0;
    bool   metric_solvers_converged = true;
    bool   gradh_density_required = false;
    bool   gradh_density_evaluated = false;
    bool   gradh_density_converged = true;
    bool   fixed_point_converged = false;
    long long n_recover_fail = 0;
    bool   primitive_recovery_converged = true;
    bool   finite = false;
    bool   completed_cleanly = false;
    int    outer_psi = 0, outer_ap = 0, cyc_psi = 0, cyc_ap = 0;
    double sec_metric = 0.0, sec_sph = 0.0, sec_total = 0.0;
    double dep_mass_err = 0.0;
    // bookkeeping
    size_t N = 0;
    double cells_per_radius = 0.0;
    double M0_particles = 0.0, M0_rel_err = 0.0;
    double M_adm_grid = 0.0, M_adm_rel_err = 0.0;
    double rho_max = 0.0, rho_c_rel_shift = 0.0;   // vs the TOV central density
    int    n_h_clamped = 0;
    double h_over_hgrid_min = 0.0, h_over_hgrid_max = 0.0;
    double rhostar_vs_analytic_l2 = 0.0;   // SPH sum vs psi^6 rho (exact)
    double psi_l2_vs_ref = 0.0, alpha_l2_vs_ref = 0.0;   // grid vs TOV, inside
    double omega_min = 0.0, omega_max = 0.0;
    double r_outermost_over_Rbar = 0.0;
    double mass_contrast = 1.0;            // max m / min m
    SurfaceSupportCalibration surface_support;
    // Enabled-path A/B on the SAME converged grid metric and particle
    // coordinates.  `raw_counterfactual` removes only the stored support
    // state, re-solves h/D, and recovers cold primitives; it is diagnostic and
    // is never committed to the returned IDResult.
    double surface_balance_corrected_l2 = 0.0;
    double surface_balance_corrected_shell_radial_l2 = 0.0;
    double surface_balance_raw_counterfactual_l2 = 0.0;
    double surface_balance_raw_counterfactual_shell_radial_l2 = 0.0;
    double surface_corrected_subsurface_M0_fraction = 0.0;
    double surface_raw_counterfactual_subsurface_M0_fraction = 0.0;
};

// One acceptance predicate for every artifact/cache publication seam.  It is
// deliberately pure so failure-gate tests can construct statuses without
// running the star, density or elliptic solvers.
inline bool static_id_status_accepted(const IDStats& s) {
    return s.completed_cleanly && s.metric_solves > 0 &&
           s.metric_solvers_converged &&
           (!s.gradh_density_required ||
            (s.gradh_density_evaluated && s.gradh_density_converged)) &&
           s.fixed_point_converged && s.n_recover_fail == 0 &&
           s.primitive_recovery_converged && s.finite;
}

// ------------------------------------------------------------- particle set
// `geom` reuses B1's Particles so that B1's deposit() can be called unchanged.
//   geom.m   = conserved baryon rest mass nu_a (this IS the conserved D per
//              particle: sum_b m_b W_ab -> D(x))
//   geom.rho, geom.u, geom.Pp = RECOVERED primitives (not the analytic ones,
//              unless IDParams::analytic_primitives)
struct RelParticles {
    Particles geom;

    // Immutable material/reference-volume support data for a sharp self-bound
    // surface.  Disabled/empty is the historical arithmetic.  When enabled,
    // sph_density and every compatible pressure operator must use it together.
    SurfaceSupportState surface_support;

    // Material/EOS identity.  An empty vector is the legacy homogeneous
    // representation and means species 0 for every particle.  When present
    // it must have exactly n() entries and each entry must be 0 or 1.  The
    // tag is particle-carried (unlike the origin-star split) and therefore
    // survives mixing; only an explicit conversion/combustion operator may
    // change it.  geom.m remains the conserved baryonic rest mass regardless
    // of species.
    std::vector<unsigned char> species;

    // conserved variables, per unit FLAT coordinate volume
    std::vector<double> D;                 // psi^6 rho W   (= rho*)
    std::vector<double> Sx, Sy, Sz;        // psi^6 rho h W^2 v_i
    std::vector<double> tau;               // psi^6(rho h W^2 - P) - D

    // SPH bookkeeping
    std::vector<double> Omega;             // grad-h term (1 for Hbar)
    std::vector<double> Wlor;              // Lorentz factor

    // metric interpolated to the particle
    std::vector<double> psi, alpha;
    std::vector<double> gpsix, gpsiy, gpsiz;   // grad psi
    std::vector<double> galx, galy, galz;      // grad alpha
    // SHIFT, interpolated to the particle.  Sized and written ONLY when
    // EvoParams::vector_sector is on; every consumer is gated on that FLAG and
    // not on these values, so with the sector off they are never read and the
    // arithmetic that would use them is not even reached (see the
    // "beta -> 0 BIT-IDENTITY" note in xcfc_evolve.hpp Sec. 1).
    std::vector<double> betax, betay, betaz;
    // dbeta[i][j] = d_i beta^j at the particle.  Index placement matters: the
    // momentum source is + s_j d_i beta^j, gradient index FREE and contraction
    // on the SECOND index, matching d_i alpha (F11 cross-review item a).
    std::vector<double> dbeta[3][3];

    size_t n() const { return geom.n(); }
};

// ------------------------------------------------------------- metric grid
struct MetricGrid {
    Grid g;
    std::vector<double> psi, alphapsi, alpha;
    std::vector<double> Estar, Sstar;
    // --- VECTOR SECTOR.  Allocated ONLY when EvoParams::vector_sector is on;
    // empty otherwise, so the beta = 0 path cannot even index them.  Order of
    // use is XCFC's feed-forward hierarchy and is not negotiable:
    //     S*_i (metric-independent)  ->  X^i  ->  hatA^ij  ->  psi
    //     ->  alpha psi  ->  beta^i
    // hatA is the 6 independent components, xx, yy, zz, xy, xz, yz.
    std::vector<double> Sstar_i[3];   // S*_x, S*_y, S*_z, deposited separately
    std::vector<double> Xv[3];        // auxiliary vector X^i        (eq. 30)
    std::vector<double> hatA[6];      // (L X)^ij                    (eq. 29)
    std::vector<double> hatA2;        // hatA_ij hatA^ij, sources (31) and (32)
    std::vector<double> betav[3];     // shift                       (eq. 33)
    std::vector<double> beta_src[3];  // scratch: d_j(2 alpha psi^-6 hatA^ij)
};

struct IDResult {
    RelParticles p;
    MetricGrid   f;
    IDStats      st;
};

// =============================== THE INTERFACE ===============================
// Build a self-consistent static relativistic initial state from a TOV star.
IDResult build_static_id(const TOVStar& s, const IDParams& pr);
// ============================================================================

// --------------------------------------------------- primitive recovery (cold)
// Given the conserved variables and psi at a point, recover (rho, u, P, W) on
// the COLD (barotropic) branch of the EOS: u == u_cold(rho) is IMPOSED, so this
// is initial-data machinery and not a substitute for xcfc_prim's recovery,
// which inverts the full hybrid (rho, u).  Static data is the trivial case
// W = 1, but the general root find is exercised by the round-trip test in the
// driver because it is the piece stage C actually has to make robust.
// Returns the number of iterations; sets ok = false if it failed to converge.
int recover_primitives_cold(const HybridEOS& eos,
                            double D, double Sx, double Sy, double Sz,
                            double psi,
                            double& rho, double& u, double& P, double& W,
                            bool& ok, double tol = 1e-13, int maxit = 100);

// --------------------------------------------------------------- SPH kernels
double kW  (double q);      // dimensionless f(q), W = f(q)/(pi h^3)
double kdW (double q);      // f'(q)

// Optional live status for the per-particle GradH solve.  Intentional hmax
// caps are reported separately and do not make all_uncapped_converged false.
// Hbar does not implement this local Newton solve; for that flavor evaluated
// remains false and the other fields retain their zero/default values.
struct GradHDensityStatus {
    bool evaluated = false;
    bool all_uncapped_converged = false;
    int max_iterations_used = 0;
    long long capped = 0;
    long long uncapped_exhausted = 0;
    long long nonfinite = 0;
    double max_target_rel_resid = 0.0;
    double max_uncapped_target_rel_resid = 0.0;
};

// Recompute h and rho* self-consistently (and Omega for GradH).  Exposed
// because the relaxation loop and the driver both need it.
void sph_density(RelParticles& p, SphFlavor fl, double nngb,
                 double hmax, int maxit, double tol, int* n_clamped,
                 size_t hmax_split = 0,
                 double hmax_A = 0.0, double hmax_B = 0.0,
                 GradHDensityStatus* gradh_status = nullptr);

// ------------------------------------------------------ discrete force split
// Per-particle rate of change of the specific canonical momentum s_i = h u_i,
// split into the SPH pressure term and the metric term.  For exact static
// equilibrium the two must cancel.
//
// If `use_ref` the metric and its gradients are taken from the ANALYTIC TOV
// reference instead of the grid, which separates "SPH pressure sum error" from
// "grid metric error".
void static_forces(const RelParticles& p, SphFlavor fl,
                   std::vector<double>& fpx, std::vector<double>& fpy,
                   std::vector<double>& fpz,
                   std::vector<double>& fmx, std::vector<double>& fmy,
                   std::vector<double>& fmz,
                   const TOVStar* ref_for_metric = nullptr);

// ------------------------------------------------- hydrostatic balance report
struct BalanceBin {
    double r_lo = 0, r_hi = 0;       // r_bar / Rbar
    int    count = 0;
    double mass_frac = 0;
    double frac_mean = 0, frac_med = 0, frac_max = 0;
    double fp_rms = 0, fm_rms = 0, res_rms = 0;
    // SIGNED radial part, averaged over the bin: a coherent nonzero value is a
    // breathing mode waiting to happen; a value near zero with a large
    // frac_mean is incoherent particle noise, which merely thermalises.
    double frac_radial_signed = 0;
};

struct BalanceReport {
    // |F_press + F_metric| / max(|F_press|, |F_metric|), per particle
    double l2         = 0;   // sqrt(sum |res|^2 / sum scale^2)  (force-weighted)
    double l2_r090    = 0;   // same, restricted to rbar < 0.90 Rbar
    double l2_r095    = 0;
    double l2_r099    = 0;
    double mean_massw = 0;   // mass-weighted mean of the per-particle fraction
    double median     = 0;
    double p90        = 0, p99 = 0;
    double max_frac   = 0, max_frac_r = 0;   // and where it is
    // dimensional: spurious velocity acquired in one dynamical time, in units
    // of c.  THE number that says whether the star will visibly oscillate.
    double dv_over_c_l2   = 0;
    double dv_over_c_max  = 0, dv_over_c_max_r = 0;
    double dv_over_c_massw = 0;
    double t_dyn = 0;
    // raw magnitudes for context
    double fp_rms = 0, fm_rms = 0, res_rms = 0;
    // decomposition of the residual: COHERENT radial imbalance (drives the
    // fundamental radial mode) vs the rest (incoherent particle noise).
    double radial_l2      = 0;   // |res . rhat| in the same force-weighted L2
    double tangential_l2  = 0;
    double radial_signed_massw = 0;   // mass-weighted mean of (res.rhat)/scale
    // same, but of the residual after averaging over each radial shell -- this
    // is the part that cannot cancel and is what actually drives a mode
    double shell_radial_l2 = 0;
    std::vector<BalanceBin> bins;
};

BalanceReport hydrostatic_balance(const RelParticles& p, const TOVStar& s,
                                  SphFlavor fl, int nbins = 20,
                                  const TOVStar* ref_for_metric = nullptr);

// --------------------------------------------------------------- relaxation
// Optional damped relaxation of the particle POSITIONS towards discrete
// equilibrium.  The metric is re-solved every `metric_every` steps (exactly the
// amortisation XCFC uses in production).  Returns the balance L2 history.
struct RelaxParams {
    int    steps        = 0;
    int    metric_every = 20;
    double courant      = 0.20;
    double tau_over_tdyn = 0.5;   // SPEC Sec. 10 uses 0.5 sqrt(R^3/GM)
    bool   verbose      = false;
};
struct RelaxStats {
    int    steps = 0;
    int    metric_solves = 0;
    double seconds = 0.0;
    double t_end = 0.0;
    double max_disp_over_Rbar = 0.0;
    std::vector<double> balance_l2_history;
    std::vector<double> dv_history;
    // L3 / foundation-review instrumentation.  recover_primitives_cold returns
    // an `ok` flag that this loop previously DISCARDED.  It is counted here so
    // that a run can state, rather than assume, that the ID recovery never
    // failed -- the review flagged divergence above |v| ~ 0.65 c, which only a
    // violently relaxing (e.g. unstable-branch) star can reach.
    long long n_recover_fail = 0;
    double    max_v_over_c   = 0.0;   // max |v| (normal-observer) during relax
    bool metric_solvers_converged = true;
    bool gradh_density_required = false;
    bool gradh_density_evaluated = false;
    bool gradh_density_converged = true;
    bool primitive_recovery_converged = true;
    long long n_sound_speed_fail = 0;
    bool sound_speeds_admissible = true;
    // Relaxation is a requested fixed-step pseudo-time map, not a physical
    // equilibrium root.  Do not mislabel step completion as convergence.
    bool requested_steps_completed = false;
    bool final_reclosure_completed = false;
    bool finite = false;
    bool completed_cleanly = false;
};
inline bool relax_status_accepted(const RelaxStats& s) {
    return s.completed_cleanly && s.requested_steps_completed &&
           s.final_reclosure_completed && s.metric_solves > 0 &&
           s.metric_solvers_converged &&
           (!s.gradh_density_required ||
            (s.gradh_density_evaluated && s.gradh_density_converged)) &&
           s.n_recover_fail == 0 && s.primitive_recovery_converged &&
           s.n_sound_speed_fail == 0 && s.sound_speeds_admissible && s.finite;
}
RelaxStats relax_to_equilibrium(IDResult& R, const TOVStar& s,
                                const IDParams& pr, const RelaxParams& rp);

// Rebuild the static scalar XCFC constraints and cold primitives for an
// arbitrary particle union without moving particles and without comparing to
// one analytic TOV profile.  This is the correct bridge between independently
// relaxed star artifacts and their common binary grid.
struct StaticRecloseStats {
    int passes = 0, metric_solves = 0, recover_failures = 0;
    int h_clamped = 0;
    // After the final material recovery, redeposit the sources that the
    // current particle state would feed to the NEXT scalar solve and compare
    // them with the sources used by the just-completed solve.  Counting passes
    // alone is not a fixed-point certificate.
    double source_closure_rel = 0.0;
    double particle_metric_change_rel = 0.0;
    double density_change_rel = 0.0;
    bool metric_solvers_converged = false;
    bool finite = false;
};
StaticRecloseStats reclose_static_state(IDResult& R, const HybridEOS& eos,
                                        const IDParams& pr,
                                        double hmax_absolute,
                                        int passes = 3,
                                        size_t hmax_split = 0,
                                        double hmax_A = 0.0,
                                        double hmax_B = 0.0);

// Two-material sibling of the static union reclosure.  The particle-carried
// species tag is authoritative (0 -> eos0, 1 -> eos1); origin-star ranges are
// used only for the independent smoothing-length ceilings.  The shared XCFC
// constraint solve and density pass are unchanged, so admitting a second EOS
// does not imply a second gravity solve.  Invalid/missing tags fail closed by
// returning an all-zero report without mutating the state.
StaticRecloseStats reclose_static_state_mixed(
    IDResult& R, const HybridEOS& eos0, const HybridEOS& eos1,
    const IDParams& pr, double hmax_absolute, int passes = 3,
    size_t hmax_split = 0, double hmax_A = 0.0, double hmax_B = 0.0);

// Sample one already-solved scalar common metric (including gradients) onto a
// new particle geometry.  This performs no density pass, material recovery,
// deposition, or elliptic solve.  It is the declared low-cost seam used
// between scheduled common-metric refreshes during binary ID relaxation.
bool sample_static_metric_from_grid(const MetricGrid& f, RelParticles& p);

// Rebuild h/D/Omega and the cold material state on an immutable cached scalar
// metric, without solving the constraints.  The returned source_closure_rel
// deliberately measures how stale that cached metric has become; only a
// subsequent full reclose may certify an accepted state.
StaticRecloseStats reclose_static_material_on_cached_metric(
    IDResult& R, const HybridEOS& eos, const IDParams& pr,
    double hmax_absolute, size_t hmax_split = 0,
    double hmax_A = 0.0, double hmax_B = 0.0);

StaticRecloseStats reclose_static_material_on_cached_metric_mixed(
    IDResult& R, const HybridEOS& eos0, const HybridEOS& eos1,
    const IDParams& pr, double hmax_absolute, size_t hmax_split = 0,
    double hmax_A = 0.0, double hmax_B = 0.0);

} // namespace xcfc

#endif // XCFC_ID_HPP
