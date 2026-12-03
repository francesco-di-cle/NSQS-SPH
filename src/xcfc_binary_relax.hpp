// Conservative common-metric relaxation for binary XCFC initial data.
//
// This module deliberately knows nothing about an EOS, SPH kernels, or the
// elliptic solver.  The production adapter supplies the RAW coordinate
// acceleration of every particle after rebuilding density, thermodynamics,
// and (at the requested cadence) the common metric.  The relaxer removes only
// the two uniform group accelerations as exact Lagrange multipliers.  The
// remaining acceleration is the internal/tidal force-balance defect that must
// converge to zero.  No force, momentum, energy, or angular-momentum observable
// is edited and no residual is fed into a physical evolution.
//
// Positions are changed transactionally.  The caller's arrays are committed
// only after consecutive fresh-metric evaluations pass the registered raw
// residual gate.  Failure or non-convergence leaves every input bit unchanged.
#ifndef XCFC_BINARY_RELAX_HPP
#define XCFC_BINARY_RELAX_HPP

#include <cstddef>
#include <functional>
#include <string>
#include <vector>

namespace xcfc {

struct BinaryRelaxParticles {
    std::vector<double> x, y, z;
    std::vector<double> m;
    // A positive local length scale, normally h_a.  It is used only to cap a
    // pseudo-time displacement; it never enters the equilibrium residual.
    std::vector<double> support;
    std::size_t nA = 0;

    std::size_t size() const { return x.size(); }
};

struct BinaryRelaxEvaluation {
    // RAW coordinate accelerations from the declared physical discrete model.
    std::vector<double> ax, ay, az;
    // Positive local normalization for the dimensionless residual, normally
    // max(|a_pressure|, |a_metric|, a_floor).  It affects PASS scaling only,
    // never the relaxation direction or the accepted physical state.
    std::vector<double> scale;
    bool finite = true;
    bool domain_valid = true;
    std::string failure;
};

// `fresh_common_metric=true` requires a complete density/material/common-grid
// metric rebuild.  False permits the production adapter to reuse the most
// recent grid fields while still recomputing particle density and forces.
// Evaluators must be deterministic and must not mutate `p`.
using BinaryRelaxEvaluator = std::function<bool(
    const BinaryRelaxParticles& p, bool fresh_common_metric,
    BinaryRelaxEvaluation& out)>;

struct BinaryRelaxOptions {
    int max_iterations = 2000;
    int fresh_metric_every = 20;
    int required_fresh_passes = 2;

    // FIRE pseudo-time controls.  These control convergence cost, not the
    // equilibrium target.  Every successful run must satisfy residual_tol on
    // fresh common-metric evaluations regardless of these values.
    double dt_initial = 0.01;
    double dt_max = 0.20;
    double dt_growth = 1.10;
    double dt_shrink = 0.50;
    double alpha_initial = 0.10;
    double alpha_decay = 0.99;
    int positive_power_before_growth = 5;
    double max_displacement_over_support = 0.05;

    // Raw internal/tidal acceleration defect.  The numerator is
    // sqrt(sum m |a-a_group|^2); the denominator uses evaluator.scale.
    double residual_tol = 1e-4;
    double absolute_acceleration_tol = 1e-10;

    // Fail closed before a pseudo trajectory can wander far from the imported
    // state.  This is an admission bound, not an equilibrium penalty.
    double max_total_displacement_over_support = 2.0;
};

struct BinaryRelaxSample {
    int iteration = 0;
    bool fresh_common_metric = false;
    double residual_rel = 0.0;
    double residual_abs = 0.0;
    double radial_signed_rel = 0.0;
    double max_particle_rel = 0.0;
    double group_accel_A[3] = {0.0, 0.0, 0.0};
    double group_accel_B[3] = {0.0, 0.0, 0.0};
    double orbital_omega2 = 0.0;
    double orbital_tangential_rel = 0.0;
    double centroid_error_max = 0.0;
    double dt = 0.0;
};

struct BinaryRelaxResult {
    bool converged = false;
    bool committed = false;
    bool input_valid = false;
    bool evaluator_valid = false;
    bool mass_bit_identity = false;
    bool group_membership_identity = false;
    bool finite = false;
    int iterations = 0;
    int evaluations = 0;
    int fresh_evaluations = 0;
    int consecutive_fresh_passes = 0;
    std::string stop_reason;
    BinaryRelaxSample initial, final;
    std::vector<BinaryRelaxSample> history;
};

// Convert a canonical specific-momentum rate ds_i/dt to coordinate
// acceleration dw^i/dt at fixed metric and fixed D*.  For the cold barotrope
//
//   s_i = psi^2 h(rho) W vhat_i,  rho = D*/(psi^6 W),
//
// and dh/d rho = c_s^2 h/rho.  The rank-one Jacobian is inverted analytically.
// This is the adapter needed before group-uniform coordinate acceleration can
// be removed as a binary-frame Lagrange multiplier.  Treating ds_i/dt itself
// as coordinate acceleration would give particles of different h/psi the
// wrong common free-fall acceleration.
bool canonical_force_to_coordinate_acceleration(
    double psi, double alpha, double enthalpy, double cs2,
    const double vhat[3], const double dsdt[3], double dwdt[3]);

// Full material derivative sibling.  dlnDdt, dlnpsidt, dalphadt, and
// dbetadt are the derivatives experienced by the particle excluding the
// velocity response being solved (for a stationary grid field these are
// w.grad lnD/psi/alpha/beta as appropriate).  This includes the convective
// metric and density terms omitted by the kick-only helper above.
bool canonical_force_to_coordinate_acceleration_advected(
    double psi, double alpha, double enthalpy, double cs2,
    const double vhat[3], const double dsdt[3],
    double dlnDdt, double dlnpsidt, double dalphadt,
    const double dbetadt[3], double dwdt[3]);

// Relax in place on success.  On every other return the complete `p` object is
// bit-identical to its input value.
BinaryRelaxResult relax_binary_common_metric(
    BinaryRelaxParticles& p, const BinaryRelaxEvaluator& evaluator,
    const BinaryRelaxOptions& options = BinaryRelaxOptions{});

} // namespace xcfc

#endif
