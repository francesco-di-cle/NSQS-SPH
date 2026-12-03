// =============================================================================
// xcfc_tov — ROADMAP #8, STAGE B1.
//
// "Build the metric of a REAL relativistic star from SPH particle sources and
//  validate it against the exact reference."
//
// WHY THIS IS A TRUE KNOWN-ANSWER TEST
// ------------------------------------
// For a STATIC, SPHERICALLY SYMMETRIC star, a conformally flat spatial slice
// exists EXACTLY: Schwarzschild-interior in isotropic coordinates has
//     gamma_ij = psi^4 delta_ij ,      beta^i = 0 ,      K_ij = 0 .
// So the CFC/XCFC ansatz introduces ZERO modelling error here, and every
// discrepancy between the solved metric and the reference is NUMERICAL:
// grid resolution, SPH->grid deposition, multigrid tolerance, outer BC.
//
// WHAT THIS MODULE PROVIDES
// -------------------------
//   1. (EOS)        NOT owned here.  The cold matter comes in as an
//                   xcfc::HybridEOS (src/xcfc_prim.hpp), the SAME object the
//                   recovery and the evolution loop use.  See the note below.
//   2. TOVStar      TOV in Schwarzschild coordinates (RK4) + the exact
//                   transformation to ISOTROPIC coordinates, giving the
//                   reference fields psi(rbar), alpha(rbar) and their exact
//                   radial derivatives.
//   3. Particles    equal-mass SPH realisation of that relativistic profile
//                   (HCP lattice + radial stretch on enclosed REST mass, with
//                   the proper GR volume element).
//   4. deposit()    SPH cubic-spline (SPEC Sec. 4) deposition of the DENSITISED
//                   XCFC sources onto the stage-A grid.
//   5. solve_psi / solve_alpha_psi — the two XCFC scalar stages that are
//                   non-trivial for a static star, each a LOCALLY NONLINEAR
//                   elliptic problem handled by an outer fixed-point loop on
//                   top of the stage-A linear multigrid.
//   6. gradient + trilinear interpolation back to particle positions, which is
//                   what actually becomes the gravitational force.
//
// CONVENTIONS (G = c = 1)
// -----------------------
// Metric        ds^2 = -alpha^2 dt^2 + psi^4 delta_ij dx^i dx^j
// Hydro         E   = rho h W^2 - P            (Eulerian energy density)
//               S   = gamma^ij S_ij            (stress trace)
//               For a STATIC fluid  W = 1  =>  E = eps = rho(1+u),  S = 3P.
// Densitised    E* = psi^6 E,   S* = psi^6 S,   N* = psi^6 rho W
//               (the "starred" variables of Cordero-Carrion et al. 2009; they
//                are exactly the quantities whose FLAT-space volume integrals
//                are the conserved ones, which is why SPH particles deposit
//                them directly:  sum_p m_p W(|x-x_p|,h_p)  ->  N*(x) .)
// XCFC          Delta psi        = -2 pi psi^{-1} E*                  (hatA = 0)
//               Delta (alpha psi) = 2 pi psi^{-2} (E* + 2 S*) (alpha psi)
// Stage-A solver convention is  Delta phi = S  with  phi -> -Q0/(4 pi r),
// so psi = 1 + u_psi with  Delta u_psi = -2 pi psi^{-1} E*  and the multipole
// outer BC applied to u_psi (which does decay); likewise alpha psi = 1 + v.
//
// ISOLATION: this file and xcfc_tov.cpp include only xcfc.hpp and
// xcfc_prim.hpp.  Nothing in src/main.cpp is touched or called.
//
// THE COLD EOS IS xcfc::HybridEOS, AND THERE IS ONLY ONE OF THEM
// --------------------------------------------------------------
// This module used to own a private `PolyEOS { K, Gamma }` while recovery and
// the evolution loop used `xcfc::HybridEOS`.  Two EOS objects that never
// cross-check is a correctness hazard, not a style one: the initial data and
// the evolution then describe the same matter only for as long as the driver's
// hardcoded constants happen to agree, and nothing in the code would notice if
// they stopped.  The struct is gone; the TOV integrator, the ID module and the
// evolver now read ONE HybridEOS.
//
// The COLD branch is what a TOV solve needs, so the mapping onto HybridEOS is
// fixed and total:
//     P(rho)       ->  eos.P_cold(rho)
//     dP/drho(rho) ->  eos.dPcold_drho(rho)          (analytic, no FD)
//     u(rho)       ->  eos.u_cold(rho)
//     eps(rho)     ->  eos.eps(rho, eos.u_cold(rho)) = rho (1 + u_cold)
// For EosKind::Poly these are the identical closed forms the retired struct
// evaluated, in the same float order, so a Poly star is bit-identical.
// Gamma_th never enters a cold TOV solve.
//
// SURFACES.  Poly and PiecewisePoly terminate at the historical low-density
// floor.  StrangeBag instead terminates on the finite-density P=0 event stored
// by the EOS constructor.  The endpoint is the interior (matter-side) surface;
// rho_at() returns vacuum at and outside Rbar.  The older truncated Bag branch
// remains a recovery test vehicle and is still refused here: its entire
// rho<=rho0 interval has P=0, so it does not define a unique stellar surface.
// =============================================================================
#ifndef XCFC_TOV_HPP
#define XCFC_TOV_HPP

#include "xcfc.hpp"
#include "xcfc_prim.hpp"
#include <array>
#include <vector>
#include <cstddef>

namespace xcfc {

// -------------------------------------------------------------- TOV star
// Tables are stored on the Schwarzschild radial grid used by the integrator and
// are strictly ascending in r (and hence in rbar).
struct TOVStar {
    HybridEOS eos;
    double rhoc = 0.0;     // central rest-mass density
    double R    = 0.0;     // Schwarzschild (areal) surface radius
    double M    = 0.0;     // gravitational (ADM) mass
    double M0   = 0.0;     // total REST mass (what the particle masses sum to)
    double Rbar = 0.0;     // ISOTROPIC surface radius
    double compactness() const { return M / R; }

    std::vector<double> r, m, rho, Pr, epsv, Phi, rbar, m0;
    // derived reference fields, tabulated on the same rbar grid
    std::vector<double> psiv, alphav, dpsiv, dalphav;

    // --- exterior closed forms (isotropic Schwarzschild)
    double psi_ext  (double rb) const { return 1.0 + 0.5 * M / rb; }
    double alpha_ext(double rb) const {
        const double x = 0.5 * M / rb;
        return (1.0 - x) / (1.0 + x);
    }

    // --- reference fields at an arbitrary isotropic radius
    double psi_at    (double rb) const;
    double alpha_at  (double rb) const;
    double dpsi_at   (double rb) const;   // d psi / d rbar
    double dalpha_at (double rb) const;   // d alpha / d rbar
    double rho_at    (double rb) const;   // rest-mass density (0 outside)

    // --- particle placement helper: isotropic radius enclosing rest-mass
    //     fraction f of M0
    double rbar_at_m0frac(double f) const;

    // index of the last table point with rbar <= rb (binary search)
    size_t locate(double rb) const;
};

// Integrate the TOV equations for this EOS and central density, then transform
// to isotropic coordinates.  dr = (Newtonian length scale) / dr_div.  A
// StrangeBag star is stopped at its finite-density zero-pressure surface;
// ordinary EOS use rho_floor_frac*rhoc.  Other ambiguous self-bound branches
// are refused fail-closed.
void tov_build(TOVStar& s, const HybridEOS& eos, double rhoc,
               double rho_floor_frac = 1e-9, int dr_div = 16000);

// ------------------------------------------------------------ verification
struct RefCheck {
    // Gauss-law residual of  Delta psi = -2 pi psi^5 eps  in isotropic coords:
    //     -2 rb^2 psi'(rb)  ==  int_0^rb psi^5 eps 4 pi rb'^2 drb'
    double psi_gauss_max_rel   = 0.0;
    double psi_gauss_at_R_rel  = 0.0;
    // same for  Delta(alpha psi) = 2 pi psi^4 (eps + 6P) (alpha psi)
    double lapse_gauss_max_rel = 0.0;
    // ADM mass from the volume integral int psi^5 eps dV_flat vs TOV M
    double M_from_volume_integral = 0.0;
    double M_volume_rel_err       = 0.0;
    // M from the asymptotic falloff 2 rb (psi - 1) -> M, evaluated far outside
    double M_from_falloff         = 0.0;
    double M_falloff_rel_err      = 0.0;
    // surface matching: interior sqrt(R/Rbar) vs exterior 1 + M/(2 Rbar)
    double psi_surface_match_rel  = 0.0;
    // exp(Phi(R)) vs sqrt(1 - 2M/R) and vs the isotropic exterior lapse
    double alpha_surface_match_rel = 0.0;
    // analytic d psi/d rbar vs a centred finite difference of the table
    double dpsi_fd_max_rel        = 0.0;
    double dalpha_fd_max_rel      = 0.0;
    // exterior closed forms reproduced by r = rb (1 + M/2rb)^2 round trip
    double exterior_roundtrip_max  = 0.0;
    // rest mass: table integral vs int psi^6 rho dV_flat
    double M0_isotropic_rel_err   = 0.0;
};
RefCheck verify_reference(const TOVStar& s);

// -------------------------------------------------------------- particles
struct Particles {
    std::vector<double> x, y, z;
    std::vector<double> m;      // equal rest masses, sum = M0
    std::vector<double> h;      // SPH smoothing length (flat-coordinate)
    std::vector<double> rho;    // rest-mass density from the exact profile
    std::vector<double> u;      // specific internal energy
    std::vector<double> Pp;     // pressure
    std::vector<double> rb;     // isotropic radius
    size_t n() const { return x.size(); }
};

// Exact population selected by the production HCP tuner.  The count-only CLI
// calls this same implementation as make_particles(): same unit ball, bounds,
// 50 bisection updates, trimming inequalities and final midpoint.  Keeping the
// seam here prevents a dry-run estimator from drifting away from the artifact
// builder when the lattice implementation changes.
struct HcpLatticeCount {
    int target = 0;
    size_t realized = 0;
    double spacing = 0.0;  // dimensionless spacing in the production unit ball
};
HcpLatticeCount hcp_lattice_count(int Ntarget);

// HCP lattice trimmed to a ball, then stretched radially so that the enclosed
// particle count matches the enclosed REST mass fraction of the TOV star.
Particles make_particles(const TOVStar& s, int Ntarget, double nngb = 50.0);

// ------------------------------------------------------------- deposition
// M4 cubic spline of SPEC Sec. 4, support 2h.
double kernelW(double q, double hh);

// out(x) = sum_p m_p * w_p * W(|x - x_p|, h_dep_p),
// h_dep_p = max(h_p, hfac * h_grid).   If `normalise`, each particle's kernel
// sum over cells is renormalised to 1 so the deposited volume integral equals
// sum_p m_p w_p EXACTLY (removes an O(h_grid^2/h_dep^2) quadrature mass error
// that would otherwise masquerade as a metric error).
// Returns the RAW (unnormalised) relative mass error for reporting.
// Return value: (integral of the deposited field - sum_i m_i w_i) / (sum_i m_i w_i).
// With normalise=true each in-box particle is renormalised to deposit its full
// weight, so the return closes to roundoff BY CONSTRUCTION and only detects
// particles whose support misses the grid entirely.  The honest kernel-quadrature
// + clipping error is the PRE-normalisation integral, reported via prenorm_rel_err
// when non-null (with normalise=false the two coincide and both are honest).
double deposit(const Grid& g, const Particles& p, const std::vector<double>& w,
               double hfac, bool normalise, std::vector<double>& out,
               double* prenorm_rel_err = nullptr);

// Positivity-gated linear-reproducing M4 assignment.  For every particle the
// cell weights A_c
// obey
//
//     sum_c A_c = 1,       sum_c A_c (x_c-x_a) = 0,
//
// so both the deposited zeroth moment and Cartesian first moment are retained.
// The weights are the minimum local reproducing-kernel correction
//
//     A_c = K_c [lambda_0 + lambda_i (x_c^i-x_a^i)/h_d],
//
// with lambda obtained from the symmetric 4x4 moment matrix.  This is a
// spatial assignment, not a momentum edit.  It is intentionally a separate
// entry point so every established deposit() caller stays byte-for-byte on the
// historical zeroth-moment rule unless it explicitly selects this operator.
// Reproduction alone does not guarantee non-negative weights at arbitrary
// h_d/h_grid.  This entry point therefore fails closed (NaN field and return)
// on a negative, singular, non-finite, or inaccurate particle stencil.  The
// constrained-midpoint certification profile separately registers hfac=1.
struct FirstMomentDepositStats {
    double zeroth_residual_max = 0.0;
    double first_moment_residual_max = 0.0;
    double min_weight = 0.0;
    long long negative_weight_stencils = 0;
    long long failed_stencils = 0;
};

double deposit_first_moment(
    const Grid& g, const Particles& p, const std::vector<double>& w,
    double hfac, std::vector<double>& out,
    double* prenorm_rel_err = nullptr,
    FirstMomentDepositStats* stats = nullptr);

// Fixed-h transpose of ONE particle's normalised deposition stencil.  If
//
//   S_c += m q K_c(x_a,h_d) / [dV sum_c K_c(x_a,h_d)] ,
//
// then the corresponding grid-field value and coordinate derivative are
//
//   f_a       = sum_c K_c f_c / sum_c K_c,
//   d_i f_a   = sum_c (d_i K_c) (f_c-f_a) / sum_c K_c.
//
// The second term differentiates the per-particle normalisation used by
// deposit(); omitting it is not an adjoint near a clipped or under-resolved
// stencil.  h_d=max(particle_h,hfac*h_grid) is HELD FIXED.  Consequently this
// is a precise diagnostic for the position dependence of the deposited
// stencil, not the derivative of the complete SPH/XCFC action: dh/dx and the
// state dependence of the five nonlinear sources are deliberately absent.
struct FixedHDepositAdjointSample {
    double value = 0.0;
    double gx = 0.0, gy = 0.0, gz = 0.0;
    double kernel_sum = 0.0;
    double kernel_gx = 0.0, kernel_gy = 0.0, kernel_gz = 0.0;
    bool valid = false;
};

bool sample_fixed_h_normalized_deposit_adjoint(
    const Grid& g, const std::vector<double>& field,
    double x, double y, double z, double particle_h, double hfac,
    FixedHDepositAdjointSample& out);

// Exact fixed-h coordinate derivative of the linear-reproducing assignment
// above.  The derivative includes the position dependence of the kernel, the
// polynomial basis, and all 16 entries of the inverse moment matrix.  Thus the
// gather is the literal coordinate transpose of deposit_first_moment at fixed
// source weight and fixed h_d.
struct FirstMomentDepositAdjointSample {
    double value = 0.0;
    double gx = 0.0, gy = 0.0, gz = 0.0;
    double zeroth_residual = 0.0;
    double first_moment_residual = 0.0;
    double min_weight = 0.0;
    bool valid = false;
};

bool sample_fixed_h_first_moment_deposit_adjoint(
    const Grid& g, const std::vector<double>& field,
    double x, double y, double z, double particle_h, double hfac,
    FirstMomentDepositAdjointSample& out);

struct FirstMomentDepositAdjointCertification {
    double zeroth_moment_max_abs = 0.0;
    double first_moment_max_abs = 0.0;
    double affine_value_max_abs = 0.0;
    double affine_gradient_max_abs = 0.0;
    double nonlinear_fd_gradient_max_rel = 0.0;
    double grid_floor_affine_value_max_abs = 0.0;
    double grid_floor_affine_gradient_max_abs = 0.0;
    double grid_floor_nonlinear_fd_gradient_max_rel = 0.0;
    double grid_floor_min_weight = 0.0;
    double deposit_zeroth_max_abs = 0.0;
    double deposit_first_moment_max_abs = 0.0;
    double deposit_momentum_max_abs = 0.0;
    double deposit_angular_momentum_max_abs = 0.0;
    double transpose_dot_product_rel = 0.0;
    double min_weight = 0.0;
    bool grid_floor_branch_tested = false;
    bool invalid_input_rejected = false;
    bool pass = false;
};

FirstMomentDepositAdjointCertification
certify_first_moment_deposit_adjoint();

struct FixedHDepositAdjointCertification {
    double constant_value_max_abs = 0.0;
    double constant_gradient_max_abs = 0.0;
    double interior_fd_gradient_max_rel = 0.0;
    double clipped_fd_gradient_max_rel = 0.0;
    double clipped_naive_gradient_error = 0.0;
    bool invalid_input_rejected = false;
    bool normalization_derivative_detected = false;
    bool pass = false;
};

FixedHDepositAdjointCertification
certify_fixed_h_normalized_deposit_adjoint();

// --------------------------------------------------------- nonlinear solves
struct NLStats {
    int    outer          = 0;   // fixed-point iterations
    int    mg_cycles      = 0;   // total multigrid cycles summed over them
    double seconds        = 0.0;
    double last_rel_change= 0.0;
    bool   mg_converged   = true;  // every inner Poisson solve converged
    bool   converged      = false; // inner solves + nonlinear outer criterion
    std::vector<double> change_history;
};

// Delta u = -2 pi (1+u)^{-1} E*,  psi = 1 + u.
// hatA2 (optional, XCFC eq. 31): adds -(1/8) psi^-7 hatA_ij hatA^ij to the
// source.  nullptr reproduces the beta = 0 solve BIT-FOR-BIT -- the branch is
// skipped entirely, not multiplied by zero.
NLStats solve_psi(PoissonSolver& S, const Grid& g,
                  const std::vector<double>& Estar,
                  std::vector<double>& psi,
                  double outer_tol, double mg_tol, bool warm,
                  const std::vector<double>* hatA2 = nullptr);

// Delta v = 2 pi psi^{-2} (E* + 2 S*) (1 + v),  alpha psi = 1 + v.
// hatA2 (optional, XCFC eq. 32): adds +(7/8) psi^-8 hatA_ij hatA^ij to the
// COEFFICIENT of (alpha psi), since eq. (32)'s term is N psi^-7 (7/8) hatA^2
// and N psi^-7 = (alpha psi) psi^-8.  nullptr is bit-for-bit the old solve.
NLStats solve_alpha_psi(PoissonSolver& S, const Grid& g,
                        const std::vector<double>& Estar,
                        const std::vector<double>& Sstar,
                        const std::vector<double>& psi,
                        std::vector<double>& alphapsi,
                        double outer_tol, double mg_tol, bool warm,
                        const std::vector<double>* hatA2 = nullptr);

// Experimental particle-adjoint replacement for solve_alpha_psi().  It is a
// separate, default-OFF entry point: no established caller changes arithmetic
// unless it constructs options with enabled=true and calls this function.
//
// With B_ca the positivity-gated, first-moment assignment returned by
// deposit_first_moment(), psi_a=sum_c B_ca psi_c, sigma_a the per-particle
// stress weight which deposits S*, and chi=alpha*psi, this solves the LINEAR
// (at fixed particle/material state and fixed forward psi) equation
//
//   Delta_h chi_c = [2 pi E*_c/psi_c^2
//                    + (7/8) hatA2_c/psi_c^8] chi_c
//       + (4 pi/dV) sum_a m_a B_ca (sigma_a/psi_a)
//                                  sum_d B_da (chi_d/psi_d).
//
// Thus the nonlinear-source contribution is the literal
// B diag(m sigma/psi_a) B^T action, not the mass-lumped
// S*_c chi_c/psi_c approximation.  h_d=max(h_a,hfac*h_grid) is held fixed,
// exactly as in deposit_first_moment().  The historical mass-lumped solve is
// used only to make an initial guess; every convergence test is against the
// nonlocal equation above.
//
// The operation is transactional.  Disabled, invalid, uncertified, or
// unconverged calls leave alphapsi byte-for-byte unchanged.  In particular,
// callers must treat committed && converged as the only successful outcome.
enum class ParticleAdjointLapseFailure {
    None = 0,
    Disabled,
    InvalidInput,
    AssignmentFailure,
    DotProductFailure,
    JacobianFailure,
    MassLumpedInitialGuessFailure,
    PoissonFailure,
    NonFiniteIterate,
    NonPositiveIterate,
    NonConvergence
};

const char* particle_adjoint_lapse_failure_name(
    ParticleAdjointLapseFailure failure);

struct ParticleAdjointLapseOptions {
    bool enabled = false;
    bool require_runtime_operator_tests = true;
    int max_outer = 100;
    double outer_tol = 1.0e-9;
    double mg_tol = 1.0e-10;
    double dot_product_tol = 5.0e-11;
    double jacobian_fd_tol = 5.0e-8;
};

struct ParticleAdjointLapseStats {
    ParticleAdjointLapseFailure failure =
        ParticleAdjointLapseFailure::Disabled;
    int outer = 0;
    int mg_cycles = 0;
    double seconds = 0.0;
    double last_rel_change = 0.0;
    double exact_fixed_point_residual = 0.0;
    double assignment_dot_product_rel = 0.0;
    double normal_operator_dot_product_rel = 0.0;
    double nonlinear_source_jacobian_fd_rel = 0.0;
    bool attempted = false;
    bool runtime_operator_tests_passed = false;
    bool mass_lumped_initial_guess_converged = false;
    bool mg_converged = true;
    bool converged = false;
    bool committed = false;
};

ParticleAdjointLapseStats solve_alpha_psi_particle_adjoint(
    PoissonSolver& S, const Grid& g,
    const std::vector<double>& Estar,
    const std::vector<double>& psi,
    const Particles& particles,
    const std::vector<double>& sigma,
    double hfac,
    std::vector<double>& alphapsi,
    const ParticleAdjointLapseOptions& options = {},
    bool warm = false,
    const std::vector<double>* hatA2 = nullptr);

// Deterministic desk certification of the actual operator used above.  The
// Jacobian check differentiates a nonlinear particle source with
// de_a/dpsi_a=-2 sigma_a/psi_a and verifies
//
//   <u, E_psi delta_psi>_dV = <E_psi^T u, delta_psi>_dV,
//
// while the two dot products separately test deposit/gather adjointness and
// symmetry of B diag(m sigma/psi_a) B^T.  The manufactured solve must also
// close the exact nonlocal fixed-point residual and reject invalid input
// without changing the caller's output.
struct ParticleAdjointLapseCertification {
    double assignment_dot_product_rel = 0.0;
    double normal_operator_dot_product_rel = 0.0;
    double nonlinear_source_jacobian_fd_rel = 0.0;
    double exact_vs_mass_lumped_rel = 0.0;
    double solve_fixed_point_residual = 0.0;
    bool nonlocal_term_distinguished = false;
    bool solve_converged = false;
    bool invalid_input_rejected = false;
    bool failed_call_preserved_output = false;
    bool pass = false;
};

ParticleAdjointLapseCertification
certify_particle_adjoint_lapse_operator();

// ---------------------------------------------------- grid -> particle maps
// Centred differences (one-sided in the outermost cell layer, which no particle
// ever reaches in these tests).
void grad_field(const Grid& g, const std::vector<double>& f,
                std::vector<double>& gx, std::vector<double>& gy,
                std::vector<double>& gz);

double trilerp(const Grid& g, const std::vector<double>& f,
               double x, double y, double z);

// EXACT gradient of the trilinear interpolant itself (piecewise bilinear in the
// transverse directions, piecewise constant along the differenced one, so
// discontinuous across cell faces).  This is the gradient CONSISTENT with the
// potential trilerp() samples: the line integral of this field between two
// points equals the difference of the trilerped values, path-independently.
// The smoother grad_field()+trilerp() gradient does NOT have that property,
// which is invisible for closed (oscillatory) particle paths but accumulates
// on monotone traversals.  Used by EvoParams::consistent_grad (L3 isolation).
void trilerp_grad(const Grid& g, const std::vector<double>& f,
                  double x, double y, double z,
                  double& gx, double& gy, double& gz);

// Joint value/gradient sample from one tensor-product Catmull--Rom
// reconstruction on the uniform, cell-centred grid.  Adjacent cells share
// centred nodal slopes, so both the reconstructed value and its analytic
// gradient are continuous across interior cell faces.  No clamping or lower-
// order fallback is performed: n >= 4 and the complete 4x4x4 stencil require
// each base index i,j,k to lie in [1,n-3].
enum class C1SampleMode {
    Direct,       // reconstruct f
    LogPositive   // reconstruct log(f), then transform value and gradient
};

struct C1Sample {
    double value = 0.0;
    double gx = 0.0;
    double gy = 0.0;
    double gz = 0.0;
};

// Returns false for an invalid mode, grid, coordinate, stencil, or sample.
// LogPositive additionally requires every stencil value to be finite and > 0,
// and requires the exponentiated value and transformed gradient to be finite.
// On failure, out is left unchanged so callers can fail closed atomically.
bool sample_catmull_rom_c1(const Grid& g, const std::vector<double>& f,
                           double x, double y, double z,
                           C1SampleMode mode, C1Sample& out);

// Deterministic, solver-free certification of sample_catmull_rom_c1().  This
// is exported so the evolver's official T0 receipt can exercise exactly the
// same low-level sampler that production wiring will use.  Failure-path counts
// include every deliberately malformed call; each must both reject and leave
// a bit-pattern poison in the output object untouched.
struct C1CertificationReport {
    double tensor_value_max_rel = 0.0;
    double tensor_gradient_max_rel = 0.0;
    double face_x_max_rel_jump = 0.0;
    double face_y_max_rel_jump = 0.0;
    double face_z_max_rel_jump = 0.0;
    double log_value_max_rel = 0.0;
    double log_gradient_max_rel = 0.0;
    double fd5_gradient_max_rel = 0.0;
    std::array<double,3> knot_midpoint_errors{{0.0,0.0,0.0}};
    std::array<double,2> knot_midpoint_orders{{0.0,0.0}};
    std::array<double,3> knot_control_errors{{0.0,0.0,0.0}};
    std::array<double,2> knot_control_orders{{0.0,0.0}};
    int failure_cases_expected = 0;
    int failure_cases_rejected = 0;
    int failure_cases_atomic = 0;
    bool tensor_polynomial_pass = false;
    bool face_side_selection_pass = false;
    bool face_x_c1_pass = false;
    bool face_y_c1_pass = false;
    bool face_z_c1_pass = false;
    bool log_positive_pass = false;
    bool fd5_gradient_pass = false;
    bool invalid_mode_rejected = false;
    bool small_grid_rejected = false;
    bool wrong_size_rejected = false;
    bool invalid_spacing_rejected = false;
    bool nonfinite_grid_rejected = false;
    bool nonfinite_coords_rejected = false;
    bool nonfinite_nodes_rejected = false;
    bool nonpositive_log_nodes_rejected = false;
    bool lower_boundary_pass = false;
    bool lower_below_rejected = false;
    bool upper_inside_pass = false;
    bool upper_boundary_rejected = false;
    bool exp_overflow_rejected = false;
    bool all_failures_atomic = false;
    bool knot_midpoint_second_order = false;
    bool knot_no_crossing_control_second_order = false;
    bool pass = false;
};

C1CertificationReport certify_catmull_rom_c1();

// ------------------------------------------------------ Newtonian direct sum
// SPEC Sec. 5: spline-softened O(N^2) sum, softening from the enclosed-mass
// fraction of the cubic spline at u = r / hbar_ij.
void newtonian_direct_sum(const Particles& p,
                          std::vector<double>& ax,
                          std::vector<double>& ay,
                          std::vector<double>& az);

} // namespace xcfc

#endif // XCFC_TOV_HPP
