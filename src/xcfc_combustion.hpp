// =============================================================================
// xcfc_combustion.hpp -- conservative, particle-carried XCFC combustion.
//
// This module is intentionally independent of xcfc_evolve.cpp.  The evolver
// owns neighbour construction and the canonical arrays; this file owns only a
// small integration record and the rules for proposing/committing an event.
// There is no global momentum projection and no cancellation/tuning term.
//
// The no-radiation reaction map is the conservative one:
//
//   (m_a, x_a, D*_a, s_i,a, epsilon_a) are held fixed,
//   species H -> Q,
//   primitives are recovered with the product EOS on a private copy.
//
// Therefore baryon number, canonical energy, momentum and
// J=sum m x cross s are unchanged at the event.  Binding release is not added
// to epsilon: the lower product cold curve appears as thermal excess.  Adding
// a Newtonian d(E/A) term here would count the same release twice.
// =============================================================================
#ifndef XCFC_COMBUSTION_HPP
#define XCFC_COMBUSTION_HPP

#include "xcfc_prim.hpp"

#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <limits>
#include <string>
#include <vector>

namespace xcfc {

enum class CombustionSpeedKind : unsigned char {
    ConstantLocal = 0,
    DensityTableLocal = 1,
    SoundSpeedFractionProxy = 2
};

// All speeds are fractions of c measured in the UNBURNED fluid rest frame.
// SoundSpeedFractionProxy is deliberately named a proxy: M*c_s*rho^p is a
// reproducible state law, not a weak-interaction calculation.
struct CombustionSpeedLaw {
    CombustionSpeedKind kind = CombustionSpeedKind::ConstantLocal;
    double constant_v = 0.0;

    // Piecewise-linear interpolation in log(rho).  Densities must be strictly
    // increasing and positive; speeds must lie in [0,1).  End values are held
    // outside the tabulated interval.
    std::vector<double> table_rho;
    std::vector<double> table_v;

    // v = min(v_cap, sound_speed_fraction*c_s*(rho/rho_ref)^rho_power).
    double sound_speed_fraction = 0.0;
    double rho_ref = 1.0;
    double rho_power = 0.0;
    double v_cap = 1.0 - 1.0e-12;
};

struct CombustionConfig {
    unsigned char from_species = 0;
    unsigned char to_species = 1;

    // ONE reference mass defines rho=m_ref*n_B for every material.  A strange
    // EOS carrying another value is refused, because otherwise changing a tag
    // would change the inferred baryon number at fixed rho.
    double baryon_reference_mass_MeV = 939.56542052;

    CombustionSpeedLaw speed;
    double rho_ignition_min = 0.0;
    double front_cfl = 0.5;

    // Thermodynamic gates.  The default cold gate compares Gibbs energy per
    // baryon (m_ref*h) on the two cold branches at the same pressure.  It is a
    // T=0 affinity test; a Gamma_th hybrid EOS has no composition or
    // temperature with which to claim a finite-T weak rate.
    bool require_cold_exothermic = true;
    double min_binding_affinity = 0.0; // (h_from-h_to), in m_ref*c^2 per m_ref
    double min_product_pressure = 0.0;
    double min_product_enthalpy = 0.0;
    double max_product_cs2 = 1.0;
    double max_relative_pressure_jump =
        std::numeric_limits<double>::infinity();

    // Fraction of the cold-isobar affinity emitted immediately and
    // isotropically in the product fluid frame.  Zero is the conservative
    // adiabatic default.  A nonzero value applies a covariant local four-force
    // update to (epsilon,s_i) and books the opposite E/P/J in radiation.
    // Neutrino transport should eventually replace this prompt-loss model.
    double radiated_binding_fraction = 0.0;

    PrimPolicy primitive_policy;
};

// Minimal adapter record.  baryon_mass is m_ref*N_B and is immutable.
// Dstar, s_i and epsilon are the XCFC canonical state.  primitive is a mirror
// used by the front law and replaced only after a successful event.
struct CombustionParticle {
    std::uint64_t id = 0;
    unsigned char species = 0;
    double baryon_mass = 0.0;
    double x = 0.0, y = 0.0, z = 0.0;
    double smoothing_length = 0.0; // coordinate length; diagnostic/CFL scale
    double Dstar = 0.0;
    double sx = 0.0, sy = 0.0, sz = 0.0;
    double epsilon = 0.0;
    double psi = 1.0, alpha = 1.0;
    double betax = 0.0, betay = 0.0, betaz = 0.0;
    Prim primitive;
};

// Caller-supplied CSR neighbour graph.  Advancing the front is O(N+E), with no
// all-pairs search.  A newly converted particle seeds neighbours on the NEXT
// call (two-pass semantics), which removes index-order propagation.
struct CombustionNeighborGraph {
    std::vector<std::size_t> offset; // N+1
    std::vector<std::uint32_t> index;
};

// FRONT-ONLY restart state.  remaining_rest_distance is the front path still
// to travel in the upstream local inertial frame.  edge_scale_rest is the
// exposure edge scale used by the burn CFL.  Species is mirrored so a
// mismatched hydro checkpoint fails closed instead of silently moving a front
// to different particles.  This is NOT a production checkpoint by itself: a
// restart must also restore the particle canonical/metric state, EOS/config,
// complete CombustionLedger and the checkpoint fingerprint defined below.
struct CombustionFrontState {
    static constexpr std::uint32_t FORMAT_VERSION = 2;
    std::uint32_t format_version = FORMAT_VERSION;
    std::uint64_t config_fingerprint = 0;
    std::uint64_t from_eos_fingerprint = 0;
    std::uint64_t to_eos_fingerprint = 0;
    std::vector<std::uint64_t> id;
    std::vector<unsigned char> species;
    std::vector<double> remaining_rest_distance;
    std::vector<double> edge_scale_rest;
    std::vector<double> ignition_coordinate_time;
};

enum class CombustionFailure : unsigned char {
    None = 0,
    BadConfiguration,
    BadParticle,
    WrongSpecies,
    BaryonReferenceMismatch,
    UpstreamRecovery,
    ProductRecovery,
    ProductSubcold,
    ProductPressure,
    ProductEnthalpy,
    ProductNoncausal,
    ColdIsobarUnavailable,
    Endothermic,
    PressureJump,
    RadiationOverdraw,
    RadiationRecovery,
    StateChangedBeforeCommit,
    BadNeighborGraph,
    BadFrontState,
    FrontCfl,
    FrontEventOverrun
};

const char* combustion_failure_string(CombustionFailure f);

struct CombustionSpeedEvaluation {
    bool ok = false;
    double local_speed = 0.0;
    CombustionFailure failure = CombustionFailure::BadConfiguration;
};

CombustionSpeedEvaluation combustion_local_speed(
    const CombustionSpeedLaw& law, const HybridEOS& upstream_eos,
    const Prim& upstream);

// Cold, common-pressure Gibbs/enthalpy comparison.  affinity=h_from-h_to;
// positive means the product has lower cold Gibbs energy per baryon.
struct CombustionColdAffinity {
    bool ok = false;
    double pressure = 0.0;
    double rho_from = 0.0, rho_to = 0.0;
    double h_from = 0.0, h_to = 0.0;
    double affinity = 0.0;
};

CombustionColdAffinity combustion_cold_affinity(
    const HybridEOS& from, const HybridEOS& to, double pressure,
    double rho_from_hint = 0.0, double rho_to_hint = 0.0);

// Local-inertial exposure geometry.  The returned rest_gap includes the
// relativity-of-simultaneity offset between a source event and a target lying
// on the same Eulerian slice.  For constant uniform flow, decrementing it by
// v_front*alpha*dt/W gives the exact special-relativistic catch time.
struct CombustionEdgeGeometry {
    bool ok = false;
    double rest_length = 0.0;
    double rest_gap = 0.0;
};

CombustionEdgeGeometry combustion_edge_geometry(
    const CombustionParticle& unburned,
    const CombustionParticle& burned,
    double local_front_speed);

struct CombustionTrial {
    bool accepted = false;
    CombustionFailure failure = CombustionFailure::BadParticle;
    int upstream_flags = 0, product_flags = 0;
    // The strict public trial rejects every sub-cold/roundoff inverse.  The
    // production material overload may instead use an authoritative exactly
    // Cold invariant to normalize only the private upstream primitive, within
    // the registered 1024-binary64-ULP band.  D*, s_i and epsilon are never
    // changed by this witness.
    bool upstream_verified_cold_normalized = false;
    unsigned long long upstream_verified_cold_ulp = 0;

    std::uint64_t expected_id = 0;
    unsigned char expected_species = 0;
    double expected_baryon_mass = 0.0, expected_Dstar = 0.0;
    double expected_x = 0.0, expected_y = 0.0, expected_z = 0.0;
    double expected_smoothing_length = 0.0;
    double expected_sx = 0.0, expected_sy = 0.0, expected_sz = 0.0;
    double expected_epsilon = 0.0;
    double expected_psi = 1.0, expected_alpha = 1.0;
    double expected_betax = 0.0, expected_betay = 0.0,
           expected_betaz = 0.0;
    Prim expected_primitive;

    unsigned char new_species = 0;
    double new_sx = 0.0, new_sy = 0.0, new_sz = 0.0;
    double new_epsilon = 0.0;
    Prim upstream, adiabatic_product, final_product;

    double cold_affinity = 0.0;
    double radiated_comoving_per_baryon_mass = 0.0;
    double nominal_retained_binding_per_baryon_mass = 0.0;
    double actual_thermal_gain_per_baryon_mass = 0.0;
    double relative_pressure_jump = 0.0;
};

CombustionTrial combustion_trial_conversion(
    const CombustionConfig& config,
    const HybridEOS& from_eos, const HybridEOS& to_eos,
    const CombustionParticle& particle);

// Preferred production form on GCC/MinGW: constructs directly in caller-owned
// storage and avoids a large aggregate temporary in an optimized caller.  The
// returning overload is retained for source compatibility.
void combustion_trial_conversion(
    const CombustionConfig& config,
    const HybridEOS& from_eos, const HybridEOS& to_eos,
    const CombustionParticle& particle, CombustionTrial& trial_out);

struct CombustionLedger {
    std::uint64_t attempted = 0, accepted = 0, rejected = 0;
    double converted_baryon_mass = 0.0;
    double baryon_mass_change = 0.0;

    // Exact canonical event split.  For every accepted event:
    // matter_delta + radiation == 0 for E, P and J.
    double matter_delta_energy = 0.0;
    double matter_delta_px = 0.0, matter_delta_py = 0.0,
           matter_delta_pz = 0.0;
    double matter_delta_jx = 0.0, matter_delta_jy = 0.0,
           matter_delta_jz = 0.0;
    double radiation_energy = 0.0;
    double radiation_px = 0.0, radiation_py = 0.0,
           radiation_pz = 0.0;
    double radiation_jx = 0.0, radiation_jy = 0.0,
           radiation_jz = 0.0;

    // Thermodynamic diagnostics.  These are not additional conserved terms.
    double cold_affinity_available = 0.0;
    double prompt_radiated_comoving = 0.0;
    double nominal_binding_retained = 0.0;
    double actual_hybrid_thermal_gain = 0.0;
    double max_relative_pressure_jump = 0.0;
};

// Commit refuses if any identity/canonical field changed since the trial.
// On success the species, optional radiative canonical decrement and primitive
// mirror are changed together and the exact opposite radiation ledger is
// accumulated.  m, x and D* are never written.
CombustionFailure combustion_commit_conversion(
    const CombustionTrial& trial, CombustionParticle& particle,
    CombustionLedger& ledger);

struct CombustionStepResult {
    bool ok = false;
    CombustionFailure failure = CombustionFailure::BadConfiguration;
    std::size_t exposed = 0, attempted = 0, converted = 0, rejected = 0;
    double max_front_cfl = 0.0;
    int recommended_substeps = 1;
    // Sub-advances actually executed by the substepped drivers below; a plain
    // advance reports 0 on validation failure and does not use this field.
    int substeps_taken = 0;
    std::size_t verified_cold_normalized = 0;
    unsigned long long verified_cold_ulp_max = 0;
};

CombustionFrontState combustion_make_front_state(
    const std::vector<CombustionParticle>& particles,
    const CombustionConfig& config,
    const HybridEOS& from_eos, const HybridEOS& to_eos);

void combustion_make_front_state(
    const std::vector<CombustionParticle>& particles,
    const CombustionConfig& config,
    const HybridEOS& from_eos, const HybridEOS& to_eos,
    CombustionFrontState& state_out);

std::string combustion_validate_front_state(
    const CombustionFrontState& state,
    const std::vector<CombustionParticle>& particles);

// A stable, explicit bit-pattern fingerprint is used instead of hashing raw
// structs (which would include padding and make restarts compiler-dependent).
// The front state binds config/from/to EOS.  The separate ledger fingerprint
// belongs in the enclosing production checkpoint and changes after each event.
std::uint64_t combustion_config_fingerprint(const CombustionConfig& config);
std::uint64_t combustion_eos_fingerprint(const HybridEOS& eos);
std::uint64_t combustion_ledger_fingerprint(const CombustionLedger& ledger);

struct CombustionCheckpointFingerprint {
    static constexpr std::uint32_t FORMAT_VERSION = 1;
    std::uint32_t format_version = FORMAT_VERSION;
    std::uint64_t config = 0;
    std::uint64_t from_eos = 0;
    std::uint64_t to_eos = 0;
    std::uint64_t ledger = 0;
};

CombustionCheckpointFingerprint combustion_make_checkpoint_fingerprint(
    const CombustionConfig& config,
    const HybridEOS& from_eos, const HybridEOS& to_eos,
    const CombustionLedger& ledger);

// Empty means an exact match; otherwise the returned token identifies the
// mismatched component.  A fingerprint detects a mismatched restore but does
// not replace storing the actual ledger or hydrodynamic state.
std::string combustion_validate_checkpoint_fingerprint(
    const CombustionCheckpointFingerprint& saved,
    const CombustionConfig& config,
    const HybridEOS& from_eos, const HybridEOS& to_eos,
    const CombustionLedger& ledger);

std::string combustion_write_checkpoint_fingerprint(
    std::ostream& out, const CombustionCheckpointFingerprint& fingerprint);
std::string combustion_read_checkpoint_fingerprint(
    std::istream& in, CombustionCheckpointFingerprint& fingerprint);

CombustionStepResult combustion_advance_front(
    const CombustionConfig& config,
    const HybridEOS& from_eos, const HybridEOS& to_eos,
    double coordinate_time, double dt,
    const CombustionNeighborGraph& graph,
    std::vector<CombustionParticle>& particles,
    CombustionFrontState& front,
    CombustionLedger& ledger);

// Production material-formulation overload.  `material[a]` is the
// authoritative invariant already used to derive the synchronized canonical
// endpoint.  It permits only an exactly Cold tag with sigma=+0 to witness a
// last-bit sub-cold/U_ROUNDOFF inverse, and only within 1024 signed binary64
// ULPs of u_cold.  The original overload above remains strictly fail-closed.
CombustionStepResult combustion_advance_front_verified_material(
    const CombustionConfig& config,
    const HybridEOS& from_eos, const HybridEOS& to_eos,
    double coordinate_time, double dt,
    const CombustionNeighborGraph& graph,
    std::vector<CombustionParticle>& particles,
    const std::vector<ExactJInvariant>& material,
    CombustionFrontState& front,
    CombustionLedger& ledger);

// Event-substepped drivers.  A FrontCfl/FrontEventOverrun refusal is an
// atomic preflight (nothing committed), so the remaining coordinate-time
// interval is re-split into the module's own recommended_substeps equal
// pieces and re-attempted; each successful piece commits normally and the
// refinement repeats on the not-yet-consumed remainder.  Geometry, metric and
// primitives stay frozen at the caller's exported state for every piece --
// this is the same first-order reaction-hydro split as the single call, with
// the front CFL and the one-event-per-edge-per-call invariant now enforced by
// refinement instead of run termination.  With no refusal the single attempt
// is the plain advance, bit for bit.  max_total_substeps bounds the total
// committed pieces; exceeding it returns the triggering refusal unchanged.
// Any other failure aborts immediately with pieces already committed
// reported in substeps_taken.
CombustionStepResult combustion_advance_front_substepped(
    const CombustionConfig& config,
    const HybridEOS& from_eos, const HybridEOS& to_eos,
    double coordinate_time, double dt,
    const CombustionNeighborGraph& graph,
    std::vector<CombustionParticle>& particles,
    CombustionFrontState& front,
    CombustionLedger& ledger,
    int max_total_substeps);

CombustionStepResult combustion_advance_front_substepped_verified_material(
    const CombustionConfig& config,
    const HybridEOS& from_eos, const HybridEOS& to_eos,
    double coordinate_time, double dt,
    const CombustionNeighborGraph& graph,
    std::vector<CombustionParticle>& particles,
    const std::vector<ExactJInvariant>& material,
    CombustionFrontState& front,
    CombustionLedger& ledger,
    int max_total_substeps);

// Exact FRONT-ONLY text restart: floating-point fields are stored as their
// uint64 bit patterns, so inf sentinels and finite residuals round-trip
// byte-for-byte.  Empty string means success; parsing is transactional.
std::string combustion_write_front_state(
    std::ostream& out, const CombustionFrontState& state);
std::string combustion_read_front_state(
    std::istream& in, CombustionFrontState& state);

} // namespace xcfc

#endif
