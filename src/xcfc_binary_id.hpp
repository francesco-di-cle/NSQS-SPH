// Common-grid XCFC adapter for the transactional binary force relaxer.
//
// This layer supplies the actual scalar-XCFC density/material/metric closure
// and the matching static SPH force to xcfc_binary_relax.  It is deliberately
// separate from the evolution driver so that the physical target can be
// tested without a CLI, orbital-velocity, or radiation-reaction dependency.
//
// Scope: cold, instantaneously nonspinning/free-falling initial data.  This is
// not a helical irrotational velocity-potential solve.  The isolated reference
// surface-support factor is explicitly inadmissible for a multiple-body state.
#ifndef XCFC_BINARY_ID_HPP
#define XCFC_BINARY_ID_HPP

#include "xcfc_binary_relax.hpp"
#include "xcfc_id.hpp"

#include <cstddef>
#include <string>

namespace xcfc {

struct BinaryStaticIDOptions {
    BinaryRelaxOptions relax;

    // Every evaluator call performs this many complete common-grid scalar
    // constraint/material passes.  The current public reclosure is a fixed
    // point pass, so fewer than three passes is refused for certification.
    int reclose_passes = 8;

    // A fresh evaluator is accepted only if redepositing its final recovered
    // material reproduces the scalar-grid sources used by the final solve.
    // This is a fixed-point gate, not a force-balance or cancellation knob.
    double source_closure_tolerance = 1.0e-8;
    double particle_change_tolerance = 1.0e-8;

    // Raw, independently measured final-state admission gates.  They do not
    // project or tune the force; an orientation/metric defect simply refuses
    // the relaxed ID.
    double canonical_force_torque_tolerance = 1.0e-3;
    double orbital_tangential_tolerance = 1.0e-3;

    // Independent smoothing-length ceilings for the two imported artifacts.
    // Both are absolute coordinate lengths and must be positive.
    double hmax_A = 0.0;
    double hmax_B = 0.0;
};

struct BinaryStaticIDResult {
    bool input_valid = false;
    bool multiple_body_surface_admissible = false;
    bool common_metric_sampled_every_evaluation = false;
    bool cached_common_metric_between_refreshes = false;
    bool full_metric_solve_every_evaluation = false;
    bool fresh_metric_final_gate = false;
    bool raw_canonical_ledger_gate = false;
    bool final_reclose_valid = false;
    bool mass_bit_identity = false;
    bool species_bit_identity = false;
    bool committed = false;
    bool finite = false;
    bool mixed_eos = false;
    int evaluator_reclose_calls = 0;
    int evaluator_metric_solves = 0;
    int evaluator_cached_material_calls = 0;
    int evaluator_recover_failures = 0;
    double evaluator_last_fresh_source_closure_rel = 0.0;
    double evaluator_max_fresh_source_closure_rel = 0.0;
    double evaluator_last_fresh_particle_metric_change_rel = 0.0;
    double evaluator_last_fresh_density_change_rel = 0.0;
    double final_source_closure_rel = 0.0;
    double final_particle_metric_change_rel = 0.0;
    double final_density_change_rel = 0.0;
    double final_force_residual_rel = 0.0;
    double final_force_residual_abs = 0.0;
    // Raw final canonical diagnostics.  These are measured, never projected
    // away or fed back into the relaxation.
    double final_net_canonical_force_rel = 0.0;
    // Raw canonical torque about the instantaneous total baryon centroid;
    // translation covariant even if the matter-only net-force diagnostic is
    // nonzero.
    double final_total_canonical_torque_rel = 0.0;
    double final_spin_torque_A_rel = 0.0;
    double final_spin_torque_B_rel = 0.0;
    double final_orbital_tangential_rel = 0.0;
    double final_orbital_omega2 = 0.0;
    std::string stop_reason;
    BinaryRelaxResult relaxation;
};

// Homogeneous-EOS binary.  `R` must already be the union on its authoritative
// common grid, with A=[0,nA) and B=[nA,N).  On every unsuccessful return the
// complete IDResult is restored to its input value.
BinaryStaticIDResult relax_binary_static_id(
    IDResult& R, std::size_t nA, const HybridEOS& eos,
    const IDParams& id_options,
    const BinaryStaticIDOptions& options = BinaryStaticIDOptions{});

// Particle-carried two-EOS sibling (species 0 -> eosA, 1 -> eosB).  Origin
// ranges still define only the centroid constraints and h ceilings.
BinaryStaticIDResult relax_binary_static_id_mixed(
    IDResult& R, std::size_t nA,
    const HybridEOS& eosA, const HybridEOS& eosB,
    const IDParams& id_options,
    const BinaryStaticIDOptions& options = BinaryStaticIDOptions{});

} // namespace xcfc

#endif // XCFC_BINARY_ID_HPP
