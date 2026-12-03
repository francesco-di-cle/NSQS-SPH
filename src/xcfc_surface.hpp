// =============================================================================
// Conservative support correction for a sharp, finite-density SPH surface.
//
// A bare strange star has rho=rho_s>0 and P=0 on the matter side of its free
// surface.  An uncorrected kernel sum loses support there and therefore puts
// otherwise-equilibrium particles at rho<rho_s (the tensile EOS branch).
// Clamping rho or P would hide that quadrature error and break the cold first
// law.  This module instead calibrates a particle-carried, dimensionless
// reference-support factor C_a and defines
//
//   D_a = C_a sum_b m_b W_ab(h_a),
//   h_a = eta (m_a/D_a)^(1/3).
//
// C_a is fixed material/reference-volume data.  It is not selected from the
// instantaneous density or pressure.  Consequently a real expansion can
// still take the EOS below rho_s and onto its negative-pressure metastable
// branch.  At the reference configuration it removes the missing-support
// bias without changing a single baryon mass.
//
// SCOPE LIMIT (load-bearing): fixed C_a is an ISOLATED-SINGLE-FREE-SURFACE
// construction.  It is not merger admissible.  When another body fills the
// formerly missing kernel support at contact, retaining C_a double-counts
// that support and biases D high.  A merger-capable correction must reconstruct
// support from the instantaneous boundary and include every dC/dx term in the
// discrete action.  Fading/resetting C from a distance or pressure switch is
// not conservative and is not offered here.
//
// The matching grad-h pressure equation follows from the same discrete
// density.  Its a-side coefficient is
//
//   C_a Q_a / (Omega_a D_a^2),
//   Omega_a = 1 + h_a/(3 sum_b m_b W_ab) sum_b m_b dW_ab/dh_a.
//
// Thus every interaction is an antisymmetric central pair: total canonical
// linear momentum and J=sum x cross p close pair by pair.  Both the momentum
// and compatible-energy brackets must carry C_a.  Applying C_a only during
// primitive recovery is explicitly unsupported.
//
// DEFAULT-OFF CONTRACT.  The disabled calibration entry point does not touch
// its output state.  Production callers must keep the historical path behind
// an outer branch (rather than multiply by a stored 1) to retain bit identity.
// =============================================================================
#ifndef XCFC_SURFACE_HPP
#define XCFC_SURFACE_HPP

#include "xcfc_tov.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace xcfc {

enum class SurfaceSupportMode : std::uint8_t {
    Disabled = 0,
    ReferenceKernel = 1
};

enum class SurfaceSupportUse : std::uint8_t {
    IsolatedSingleFreeSurface = 0,
    MultipleBodyOrContact = 1
};

struct SurfaceSupportOptions {
    bool enabled = false;
    double nngb = 50.0;
    // Absolute flat-coordinate ceiling.  It must match the ceiling used by
    // sph_density for the corresponding isolated star.
    double hmax = 0.0;
    // A corrected reference pressure may be negative only by this many
    // machine-epsilon-scaled EOS energy-density units.
    double pressure_roundoff_ulps = 1024.0;
};

// Sidecar state.  It is deliberately separate from Particles so the legacy
// particle layout and all default-off arithmetic remain untouched.
struct SurfaceSupportState {
    SurfaceSupportMode mode = SurfaceSupportMode::Disabled;
    std::vector<double> factor;          // C_a
    std::vector<double> D_reference;     // psi^6 rho at calibration
    std::vector<double> h_reference;     // exact compatible h root
    std::vector<double> Omega_reference;
    std::uint64_t fnv1a64 = 0;

    bool enabled() const {
        return mode == SurfaceSupportMode::ReferenceKernel;
    }
    std::size_t size() const { return factor.size(); }
};

struct SurfaceSupportCalibration {
    bool attempted = false;
    bool default_off_noop = false;
    bool input_valid = false;
    bool finite_density_surface = false;
    bool particle_state_immutable = false;
    bool baryon_mass_exact = false;
    bool corrected_pressure_nonnegative = false;
    bool valid = false;

    std::size_t particles = 0;
    std::size_t surface_shell_particles = 0; // rho_ref <= 1.05 rho_s
    std::size_t raw_negative_pressure_particles = 0;
    std::size_t corrected_negative_pressure_particles = 0;

    double rho_surface = 0.0;
    double M0_baryon = 0.0;
    double raw_negative_pressure_M0 = 0.0;
    double corrected_negative_pressure_M0 = 0.0;
    double raw_negative_pressure_M0_fraction = 0.0;
    double corrected_negative_pressure_M0_fraction = 0.0;
    double factor_min = 0.0;
    double factor_max = 0.0;
    double factor_mass_weighted_mean = 0.0;
    double surface_factor_min = 0.0;
    double surface_factor_max = 0.0;
    double raw_D_reference_l2 = 0.0;
    double corrected_D_reference_l2 = 0.0;
    double corrected_D_reference_linf = 0.0;
    double corrected_pressure_min = 0.0;
    double omega_min = 0.0;
    double omega_max = 0.0;
};

// Generic calibration seam.  psi_reference and rho_reference are the
// authoritative target state at the supplied particle coordinates.  On any
// failure, `out` is unchanged.  With options.enabled=false the call succeeds,
// marks default_off_noop, and also leaves `out` unchanged.
bool calibrate_surface_support(
    const Particles& particles,
    const std::vector<double>& psi_reference,
    const std::vector<double>& rho_reference,
    const HybridEOS& eos,
    const SurfaceSupportOptions& options,
    SurfaceSupportState& out,
    SurfaceSupportCalibration& report);

// Convenience wrapper for an unmodified isolated TOV particle realization.
// The target is rho_at(rb), psi_at(rb).  It fails closed if a particle centre
// is at/outside the tabulated matter-side surface.
bool calibrate_tov_surface_support(
    const TOVStar& star,
    const Particles& particles,
    const SurfaceSupportOptions& options,
    SurfaceSupportState& out,
    SurfaceSupportCalibration& report);

// Apply the corrected density algebra to one already-computed raw gather.
// `sum_dWdh` is sum_b m_b dW_ab/dh_a.  This performs no clipping.  It is the
// exact small seam needed inside sph_density's enabled branch.
bool surface_density_terms(
    const SurfaceSupportState& state, std::size_t a,
    double raw_sum, double sum_dWdh, double h, bool h_is_capped,
    double& D, double& Omega);

struct SurfacePairRates {
    // Canonical total momentum force dp_a/dt (not the specific ds_a/dt).
    std::vector<double> dpx, dpy, dpz;
    // Compatible pair exchange of m_a epsilon_a.
    std::vector<double> denergy;
};

struct SurfacePairClosure {
    bool valid = false;
    std::uint64_t pairs = 0;
    double linear_abs = 0.0;
    double linear_rel = 0.0;
    double angular_abs = 0.0;
    double angular_rel = 0.0;
    double energy_abs = 0.0;
    double energy_rel = 0.0;
    double max_pair_radial_torque_rel = 0.0;
};

// Deterministic O(N^2) reference implementation of the enabled pressure/work
// operator.  It is intended for unit certification and finite-difference
// comparison, not the production neighbour loop.  Q=alpha psi^6 P and w is
// the coordinate kernel-centre velocity used by the canonical energy bracket.
// Output is transactional.
bool surface_pressure_pair_reference(
    const Particles& particles,
    const SurfaceSupportState& state,
    const std::vector<double>& D,
    const std::vector<double>& Omega,
    const std::vector<double>& Q,
    const std::vector<double>& wx,
    const std::vector<double>& wy,
    const std::vector<double>& wz,
    SurfacePairRates& rates,
    SurfacePairClosure& closure);

// Stable hash for artifact/restart/receipt identity.  It covers the mode and
// all four sidecar arrays in their stored binary64 representation.
std::uint64_t surface_support_hash(const SurfaceSupportState& state);

// Central admission gate.  ReferenceKernel deliberately returns false for a
// multiple-body/contact use; callers must refuse rather than silently carry an
// isolated support calibration into a merger.
bool surface_support_admissible(const SurfaceSupportState& state,
                                SurfaceSupportUse use);

// Self-contained artifact payload.  It carries the calibrated state itself,
// not enough inputs to recalibrate it later: a translated/common-metric binary
// must load these exact material factors.  Both operations are transactional;
// malformed/corrupt payloads leave the destination untouched.
bool serialize_surface_support(const SurfaceSupportState& state,
                               std::vector<unsigned char>& bytes);
bool deserialize_surface_support(const unsigned char* bytes,std::size_t size,
                                 SurfaceSupportState& state);

} // namespace xcfc

#endif // XCFC_SURFACE_HPP
