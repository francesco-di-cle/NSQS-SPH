#pragma once

// Standalone leading-quadrupole 2.5PN radiation reaction for XCFC.
//
// The production FluxMatchedModule uses bit-fixed baryon rest masses.  About
// the instantaneous rest-mass COM it accumulates Q and Qdot algebraically,
// obtains Qdd from a long causal degree-five QR fit and Q3 from a separately
// calibrated short causal quadratic fit, and returns a specific canonical
// momentum rate for every particle.  The fixed 2/5 coefficient, zero net
// force, work/torque identities, rank/projection residuals and force cap are
// executable gates.  There is no multiplier, star tag, centroid cutoff or
// post-contact switch.
//
// Passive rho_Q extraction remains independent.  The older rho_Q -> Q5
// Module/SameSourceAction API is retained below as a regression oracle while
// production telemetry and tools migrate; it is no longer the bt25 evolver
// path.
//
// This is a leading slow-motion effective reaction, not a unique force in
// full GR/XCFC.  Instantaneous far-zone energy and angular fluxes are not
// always jointly representable by a momentum force (near-zone/balance-term
// obstruction).  Starting from the resolved monochromatic tensor, the
// operator finds the smallest bounded STF correction that enters explicit
// torque- and energy-residual budgets.  It receipts both residuals without
// calling either a Schott term.  Cadence/refinement convergence and live-XCFC
// validation remain mandatory.

#include <array>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <limits>
#include <vector>

namespace xcfc::rr_bt {

constexpr double BURKE_THORNE_COEFFICIENT = 2.0 / 5.0;

struct Vec3 {
    double x = 0.0, y = 0.0, z = 0.0;
};

// xx, yy, zz, xy, xz, yz.  Inputs must already be symmetric and STF, as in
// CfcGwMoments.  The implementation checks rather than silently projecting.
struct Stf3 {
    double xx = 0.0, yy = 0.0, zz = 0.0;
    double xy = 0.0, xz = 0.0, yz = 0.0;
};

// A symmetric Cartesian tensor with no trace restriction.  The rest-mass
// reaction source keeps the full second moment I_ij because its eigenvalue
// differences, not only STF(I), determine the torque map.
struct Sym3 {
    double xx = 0.0, yy = 0.0, zz = 0.0;
    double xy = 0.0, xz = 0.0, yz = 0.0;
};

enum class SourceModel {
    cfc_slow_motion_constraint_source_stf_quadrupole
};

enum class FrameModel {
    launch_com_inertial_tangent
};

struct InertialFrame {
    FrameModel model = FrameModel::launch_com_inertial_tangent;
    std::uint64_t id = 0;       // joins the matter, J_out and P_out ledgers
    double t0 = 0.0;
    Vec3 x_ref_t0{};
    Vec3 v_ref{};
};

// One raw extractor row at a fully accepted endpoint.  A candidate/rejected
// state, half-step metric source, or source_age_steps != 0 is refused before
// history is mutated.
struct AcceptedSource {
    SourceModel model =
        SourceModel::cfc_slow_motion_constraint_source_stf_quadrupole;
    long long accepted_step = -1;
    long long source_step = -1;
    int source_age_steps = -1;
    bool source_consistent = false;
    double t = std::numeric_limits<double>::quiet_NaN();
    double mass = std::numeric_limits<double>::quiet_NaN();
    Vec3 dipole_box{};
    Stf3 quadrupole_box{};
};

struct Config {
    // Causal one-sided interpolation at the newest accepted endpoint.  A
    // nine-point primary gives a fourth-order Q5 stencil on a uniform history;
    // the eight-point third-order result is an independent local error
    // control.
    // Longer high-order endpoint stencils are deliberately not the default:
    // their huge alternating coefficients amplify binary64 extractor noise
    // and can get *worse* under timestep refinement.
    std::size_t primary_points = 9;
    std::size_t control_points = 8;
    double max_relative_derivative_disagreement = 5.0e-2;
    double absolute_derivative_floor_factor = 1.0e-9;
    double max_dt_ratio = 4.0;
    double max_input_trace_relative = 2.0e-12;
    double max_source_moment_relative = 2.0e-12;
    double max_kinematic_moment_relative = 2.0e-4;
    double max_dipole_noninertial_relative = 2.0e-4;
    double max_adjoint_partition_error = 2.0e-13;
    double max_adjoint_position_relative = 2.0e-12;
    double max_canonical_identity_relative = 2.0e-4;
    std::size_t reduction_block_size = 256;
};

enum class AcceptCode {
    ready,
    warming_up,
    invalid_configuration,
    wrong_source_model,
    invalid_frame,
    nonfinite_source,
    nonpositive_mass,
    non_stf_source,
    stale_source,
    inconsistent_source,
    noncontiguous_step,
    nonmonotone_time,
    timestep_ratio_exceeded,
    derivative_failure,
    derivative_error_exceeded,
    eligibility_latched
};

const char* accept_code_name(AcceptCode code);

struct DerivativeQuality {
    bool ready = false;
    int source_age_steps = -1;
    int derivative_age_steps = -1;  // zero: evaluated at newest endpoint
    std::size_t primary_points = 0;
    std::size_t control_points = 0;
    double history_span = 0.0;
    double dt_ratio = std::numeric_limits<double>::infinity();
    std::array<double, 5> relative_disagreement{{
        std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::infinity()}}; // Q1 ... Q5
    double worst_relative_disagreement =
        std::numeric_limits<double>::infinity();
};

struct Derivatives {
    // q[n] = Q^(n), d[n] = D_frame^(n), n=0..5.
    std::array<Stf3, 6> q{};
    std::array<Vec3, 6> d{};
};

struct AcceptResult {
    AcceptCode code = AcceptCode::invalid_configuration;
    bool history_mutated = false;
    DerivativeQuality quality{};
};

struct SchottTerms {
    // E_S=(1/5)(Q1:Q4-Q2:Q3)
    double energy = 0.0;
    // J_S=(2/5)[eps Q Q4 - eps Q1 Q3]
    Vec3 angular{};
    // Leading quadrupole-gauge linear Schott term.  It closes exactly when the
    // registered-frame source dipole is inertial (D''=0).  validity and the
    // measured D2..D5 control are explicit; no P claim is made when false.
    Vec3 linear{};
    bool linear_valid = false;
    double dipole_noninertial_control =
        std::numeric_limits<double>::infinity();
};

struct QuadrupoleFlux {
    // Positive outward fluxes.
    double energy_out = 0.0;
    Vec3 angular_out{};
    // The mass-quadrupole formula has no physical linear-momentum flux.  A
    // higher-multipole/extraction implementation must enter through FluxSeam.
    Vec3 linear_out{};
};

// ---------------------------------------------------------------------------
// Noise-conditioned rest-mass reaction operator.
//
// This is the production replacement for taking five numerical derivatives
// of rho_Q.  For fixed baryon masses it accumulates Q and Qdot exactly about
// the instantaneous baryonic COM.  Qdd comes from a low-noise long degree-five
// fit to exact Qdot; Q3 comes from a short degree-two, empirically gated,
// explicitly band-limited fit.  This is not exact Q5 and the cross-span spread
// is not a generic Q3 error bar.  The returned quantity is ds_i/dt per particle
// (a specific canonical momentum rate), so no downstream m divide is possible.
//
// The force uses an STF tensor R.  A rotation-covariant joint projection finds
// the minimum correction to a resolved-monochromatic reference that satisfies
// declared torque (5%) and energy (20%) residual budgets.  Departure from the
// historical reference radius is receipted as model-deviation telemetry, not
// used as a safety veto; the independent RMS force cap is the physical bound.
// The accepted tensor need not exactly match either target.
// Residuals remain explicit telemetry and are never described as Schott terms
// or exact pointwise flux matching.
// ---------------------------------------------------------------------------

struct RestMassSource {
    bool valid = false;
    long long accepted_step = -1;
    std::size_t particle_count = 0;
    double t = std::numeric_limits<double>::quiet_NaN();
    double mass = 0.0;
    Vec3 com{};
    Vec3 com_velocity{};
    Sym3 inertia{};
    Stf3 quadrupole{};
    Stf3 quadrupole_rate{};
    double rms_radius = 0.0;
    double rms_speed = 0.0;
    double characteristic_period =
        std::numeric_limits<double>::infinity();
};

struct RestMassAction {
    long long accepted_step = -1;
    double t = std::numeric_limits<double>::quiet_NaN();
    std::vector<Vec3> position;
    std::vector<Vec3> velocity;
    std::vector<double> mass;
};

struct FluxMatchConfig {
    std::size_t min_fit_points = 33;
    // Shorter .80H/.65H evidence windows need enough rows to keep a
    // six-coefficient endpoint fit overdetermined, but need not contain the
    // full long-window population.
    std::size_t min_multiscale_fit_points = 24;
    std::size_t max_history_points = 512;
    int primary_degree = 5;
    int control_degree = 5;
    // Qdd is taken from the low-noise long degree-five fit above.  Q3 needs a
    // materially shorter causal support: differentiating Qdot twice over the
    // long window is truncation/model limited on the live inspiral even when
    // Qdd is converged.  The short estimator is an explicitly band-limited
    // local closure, not a universal guarantee against unresolved aliases.
    std::size_t q3_min_fit_points = 9;
    int q3_degree = 2;
    double q3_target_period_fraction = 0.015;
    double q3_min_history_span = 1.5;
    double q3_max_history_span = 2.5;
    double q3_control_span_fraction = 0.80;
    double q3_validation_span_fraction = 0.60;
    double q3_holdout_fraction = 0.40;
    // Every accepted short window must resolve its largest cadence gap to this
    // fraction of H3.  The sampled-data model cannot measure its own spectral
    // support: receipts therefore declare both the calibrated ~10%-accuracy
    // passband and the broader <~20% empirical safety ensemble explicitly.
    double q3_max_gap_fraction = 0.20;
    double max_history_gap_fraction = 0.20;
    double q3_calibrated_passband_omegaH = 0.30;
    double q3_tested_envelope_omegaH = 2.0;
    double target_period_fraction = 0.06;
    double min_history_span = 6.0;
    double max_history_span = 10.2;
    double span_smoothing = 0.20;
    double max_derivative_disagreement = 0.10;
    double max_q3_span_spread = 0.09;
    double derivative_floor_factor = 1.0e-10;
    // Three genuinely separated degree-five fits are used for Q2 evidence.
    // The long-window Q2 is delivered and the shorter fits estimate its
    // leading H^5 endpoint-fit bias.
    double derivative_control_span_fraction = 0.80;
    double derivative_validation_span_fraction = 0.65;
    // A fresh short-window quadratic fit ending q3_holdout_fraction*H3 behind
    // the live endpoint predicts the withheld newest samples.  The relatively
    // loose bound is calibrated as a nonstationarity/alias screen; it is not a
    // claimed Q3 error bar.
    double max_q3_holdout_relative_error = 0.325;
    // Fail-closed resolved-signal check.  For Q3 this uses the minimum
    // amplitude of the H3/.8H3/.6H3 fits divided by max(their pairwise span
    // spread, the derivative floor), so a weak fit cannot borrow certainty
    // from a larger one.
    double min_q3_signal_to_control = 10.0;
    double svd_relative_cutoff = 1.0e-10;
    // Deprecated per-channel reference scales retained for source
    // compatibility.  Their minimum with max_joint_correction_factor is
    // receipted as a model-deviation threshold, not used as a safety gate.
    double max_torque_correction_factor = 3.0;
    double max_torque_relative_residual = 2.0e-8;
    double max_torque_projection_fraction = 0.05;
    double min_energy_null_fraction = 1.0e-4; // legacy, no solver effect
    double max_energy_correction_factor = 3.0;
    // Euclidean-STF model-deviation receipt threshold about the monochromatic
    // reference.  Physical safety is instead gated by the exact rest-mass
    // RMS response and independently reproduced by the particle evaluation.
    double max_joint_correction_factor = 3.0;
    // Operational fail-closed bound.  `energy_matched` remains a separate,
    // stricter 2% certification label.  The instantaneous far-zone work and
    // torque targets need not be jointly representable (Schott/balance
    // obstruction), so a bounded residual up to 20% is receipted but never
    // described as matched.
    double max_energy_relative_residual = 0.20;
    double max_reaction_to_pattern_acceleration = 5.0e-2;
    double max_harmonicity_residual = 0.20;
    double max_q3_conditioning_relative_change = 0.15;
    // Before the first force/ledger anchor, require continuously eligible
    // derivative/operator candidates for this many complete short-estimator
    // supports.  1 + holdout_fraction washes both the live H3 fit and its
    // older held-out prediction interval.  The total attempt remains bounded
    // by max_history_span.
    double startup_qualification_support_factor = 1.40;
    // C2 startup homotopy in units of the first resolved causal-fit span.
    // It scales the reaction targets, not the physical extraction flux.
    double activation_history_spans = 1.0;
    std::size_t period_median_samples = 9;
};

enum class FluxMatchCode {
    ready,
    ready_zero_flux,
    warming_up,
    startup_qualifying,
    startup_qualification_exceeded,
    invalid_configuration,
    invalid_source,
    inconsistent_source,
    particle_set_changed,
    noncontiguous_step,
    nonmonotone_time,
    fit_failure,
    derivative_error_exceeded,
    derivative_signal_unresolved,
    torque_incompatible,
    energy_incompatible,
    joint_budget_incompatible,
    force_cap_exceeded,
    action_mismatch,
    nonfinite_action
};

const char* flux_match_code_name(FluxMatchCode code);

struct FluxMatchQuality {
    bool ready = false;
    bool zero_flux = false;
    bool torque_projected = false;
    // Legacy decomposition labels: these are the retained torque-rowspace and
    // numerical-nullspace pieces of one joint correction, not causal
    // attributions to the torque and energy constraints.
    bool torque_correction_limited = false; // global joint radius is active
    bool energy_matched = false;
    bool energy_correction_limited = false; // energy slab boundary is active
    bool joint_budget_active = false;
    bool joint_model_radius_exceeded = false;
    bool harmonic_conditioning_applied = false;
    bool harmonic_conditioning_fallback = false;
    bool startup_qualifying = false;
    bool startup_qualification_complete = false;
    double harmonic_conditioning_weight = 0.0;
    double q3_conditioning_relative_change = 0.0;
    double reaction_activation = 0.0;
    double activation_start_time =
        std::numeric_limits<double>::quiet_NaN();
    double activation_span = 0.0;
    std::size_t fit_points = 0;
    std::size_t control_fit_points = 0;
    std::size_t validation_fit_points = 0;
    std::size_t holdout_fit_points = 0;
    std::size_t holdout_points = 0;
    int primary_degree = 0;
    int control_degree = 0;
    int q3_degree = 0;
    double characteristic_period =
        std::numeric_limits<double>::infinity();
    double q2_fitted_period =
        std::numeric_limits<double>::infinity();
    double selected_span = 0.0;
    double actual_span = 0.0;
    double control_span = 0.0;
    double validation_span = 0.0;
    double holdout_fit_span = 0.0;
    double holdout_duration = 0.0;
    double control_span_fraction = 0.0;
    double validation_span_fraction = 0.0;
    std::size_t q3_fit_points = 0;
    std::size_t q3_control_fit_points = 0;
    std::size_t q3_validation_fit_points = 0;
    // The period-only EMA is kept separate from the sampling requirement so
    // a coarse row cannot feed a widened span back into the physical-period
    // estimator.  q3_selected_span is the effective (delivered) support.
    double q3_period_selected_span = 0.0;
    double q3_cadence_required_span = 0.0;
    bool q3_cadence_floor_active = false;
    bool q3_cadence_cap_conflict = false;
    double q3_selected_span = 0.0;
    double q3_actual_span = 0.0;
    double q3_control_span = 0.0;
    double q3_validation_span = 0.0;
    double q3_control_span_fraction = 0.0;
    double q3_validation_span_fraction = 0.0;
    double q3_actual_gap_fraction =
        std::numeric_limits<double>::infinity();
    double q3_prefloor_gap_fraction =
        std::numeric_limits<double>::infinity();
    double q3_max_gap_fraction =
        std::numeric_limits<double>::infinity();
    double q3_omega_times_H =
        std::numeric_limits<double>::infinity();
    bool q3_in_calibrated_passband = false;
    double max_history_gap_fraction =
        std::numeric_limits<double>::infinity();
    std::size_t startup_qualification_consecutive_rows = 0;
    long long startup_qualification_resets = 0;
    double startup_qualification_deadline_start_time =
        std::numeric_limits<double>::quiet_NaN();
    double startup_qualification_start_time =
        std::numeric_limits<double>::quiet_NaN();
    double startup_qualification_duration = 0.0;
    double startup_qualification_required = 0.0;
    double startup_qualification_limit = 0.0;
    // Diagnostic only: the known truncation-limited long degree-five Q3
    // compared with the delivered short quadratic Q3.  It never gates or
    // conditions the reaction.
    double long_to_short_q3_relative_difference =
        std::numeric_limits<double>::infinity();
    double q2_relative_disagreement =
        std::numeric_limits<double>::infinity();
    double q3_relative_disagreement =
        std::numeric_limits<double>::infinity();
    double q3_signal_to_control = 0.0;
    // Q2 fields are three-span leading-bias evidence.  Q3 fields are the
    // unamplified maximum pairwise spread of the short H3/.8H3/.6H3 fits.
    // Raw cross-span evidence and the raw held-out prediction must pass before
    // conditioning.  If the optional analytic projection is used, its
    // cross-span evidence must pass independently; the conditioned holdout
    // fields remain compatibility aliases of the already-passed raw test.  The
    // `*_q3_bias_estimate` names remain compatibility aliases for the absolute
    // pairwise spread; they are not statistical error bounds.
    double raw_q2_relative_disagreement =
        std::numeric_limits<double>::infinity();
    double raw_q3_relative_disagreement =
        std::numeric_limits<double>::infinity();
    double raw_q3_signal_to_control = 0.0;
    double raw_q2_bias_estimate =
        std::numeric_limits<double>::infinity();
    double raw_q3_bias_estimate =
        std::numeric_limits<double>::infinity();
    double q2_bias_estimate =
        std::numeric_limits<double>::infinity();
    double q3_bias_estimate =
        std::numeric_limits<double>::infinity();
    double q3_holdout_error =
        std::numeric_limits<double>::infinity();
    double raw_q3_holdout_relative_error =
        std::numeric_limits<double>::infinity();
    double q3_holdout_relative_error =
        std::numeric_limits<double>::infinity();
    double raw_q3_holdout_signal_to_error = 0.0;
    double q3_holdout_signal_to_error = 0.0;
    double harmonicity_residual =
        std::numeric_limits<double>::infinity();
    int torque_rank = 0;
    int joint_failure_stage = 0;
    std::array<double, 3> torque_singular_values{{0.0, 0.0, 0.0}};
    double torque_relative_residual = 0.0;
    double torque_projection_fraction = 0.0;
    double physical_torque_projection_fraction = 0.0;
    // Legacy names: rowspace/nullspace norms of the joint correction.
    double torque_correction_norm = 0.0;
    double torque_correction_limit = 0.0;
    double energy_relative_residual = 0.0;
    double physical_energy_relative_residual = 0.0;
    double energy_correction_norm = 0.0;
    double energy_correction_limit = 0.0;
    double joint_correction_norm = 0.0;
    double joint_correction_limit = 0.0;
    double reaction_tensor_norm = 0.0;
    double reaction_to_pattern_acceleration = 0.0;
    double unactivated_reaction_to_pattern_acceleration = 0.0;
    double source_particle_force_relative_error = 0.0;
    double direct_work_relative_error = 0.0;
    double direct_torque_relative_error = 0.0;
    double direct_linear_relative_error = 0.0;
};

struct FluxMatchAcceptResult {
    FluxMatchCode code = FluxMatchCode::invalid_configuration;
    bool history_mutated = false;
    FluxMatchQuality quality{};
};

struct FluxMatchedEvaluation {
    bool valid = false;
    bool zero_flux = false;
    FluxMatchCode code = FluxMatchCode::invalid_configuration;
    long long accepted_step = -1;
    double t = std::numeric_limits<double>::quiet_NaN();
    RestMassSource source{};
    Stf3 q2{};
    Stf3 q3{};
    Stf3 reaction_tensor{};
    QuadrupoleFlux flux{};
    double matter_work = 0.0;
    Vec3 matter_torque{};
    Vec3 matter_linear_rate{};
    std::vector<Vec3> specific_momentum_rate;
    FluxMatchQuality quality{};
};

bool accumulate_rest_mass_source(
    long long accepted_step, double t,
    const std::vector<Vec3>& position,
    const std::vector<Vec3>& velocity,
    const std::vector<double>& mass,
    RestMassSource& source);

class FluxMatchedModule {
public:
    explicit FluxMatchedModule(const FluxMatchConfig& config = {});

    FluxMatchAcceptResult accept_endpoint(const RestMassSource& source,
                                          bool source_consistent = true);
    FluxMatchedEvaluation evaluate(const RestMassAction& action) const;

    bool ready() const { return ready_; }
    const FluxMatchQuality& quality() const { return quality_; }
    const RestMassSource& source() const { return accepted_source_; }
    const Stf3& q2() const { return q2_; }
    const Stf3& q3() const { return q3_; }
    const Stf3& reaction_tensor() const { return reaction_tensor_; }
    bool startup_qualification_deadline_started() const {
        return startup_qualification_deadline_started_;
    }
    // Post-activation evidence fade support (bridge-driven, default-OFF
    // production flag).  Re-arms the continuous startup-qualification
    // contract so recovery must re-earn one continuous evidence interval and
    // re-ramp the C2 activation from zero force.  History rows, span EMAs
    // and the particle-set identity are deliberately preserved.  While the
    // re-qualification episode is open the bounded startup deadline is
    // suspended: that bound exists to stop a vacuous startup, whereas a
    // receipted post-activation fade is bounded by the run end instead.
    void rearm_startup_qualification();
    long long requalification_episodes() const {
        return requalification_episodes_;
    }
    // Particle-set change re-qualification (removal + reaction composition
    // v2, owner decision 2026-08-19; bridge-driven, default-OFF production
    // flag).  Unlike the evidence fade, the derivative history is NOT
    // evidence across an escaper-removal compaction: Q and Qdot jump by the
    // removed particles' contribution and a causal fit spanning the jump
    // would manufacture a derivative from the discontinuity.  This drops
    // the history, the span selections, the accepted source and the
    // particle-set identity, and re-enters the STARTUP contract from
    // nothing on the survivor set -- bounded deadline included, exactly as
    // at t=0 -- preserving only the monotone telemetry counters.  An open
    // fade episode keeps its suspended deadline (requalification_mode_).
    // DECISION (recorded): the span selections / period memory and the
    // completed-qualification duration are dropped WITH the history -- they
    // were measured on the pre-removal set and the re-entered startup must
    // re-measure them; the cost is the same warm-up startup pays.
    void reset_for_source_change();
    long long source_change_resets() const { return source_change_resets_; }

private:
    struct HistoryRow {
        long long step = -1;
        double t = 0.0;
        Stf3 qdot{};
        double characteristic_period =
            std::numeric_limits<double>::infinity();
    };

    FluxMatchConfig config_{};
    std::deque<HistoryRow> history_{};
    bool configuration_valid_ = false;
    bool ready_ = false;
    std::size_t history_particle_count_ = 0;
    double history_mass_ = 0.0;
    double selected_span_ = 0.0;
    double selected_q3_span_ = 0.0;
    RestMassSource accepted_source_{};
    Stf3 q2_{};
    Stf3 q3_{};
    Stf3 control_q2_{};
    Stf3 control_q3_{};
    Stf3 reaction_tensor_{};
    FluxMatchQuality quality_{};
    bool activation_started_ = false;
    double activation_start_time_ = 0.0;
    double activation_span_ = 0.0;
    bool startup_qualification_deadline_started_ = false;
    bool startup_qualification_streak_started_ = false;
    bool startup_qualification_complete_ = false;
    double startup_qualification_deadline_start_time_ = 0.0;
    double startup_qualification_start_time_ = 0.0;
    double startup_qualification_completed_duration_ = 0.0;
    double startup_qualification_required_ = 0.0;
    std::size_t startup_qualification_consecutive_rows_ = 0;
    long long startup_qualification_resets_ = 0;
    // Post-activation fade re-qualification episode state.  Both stay at
    // their defaults unless rearm_startup_qualification() is called, which
    // only the fade-enabled bridge path does; the flag-off path is therefore
    // bit-identical by construction.
    bool requalification_mode_ = false;
    long long requalification_episodes_ = 0;
    // Particle-set change resets (reset_for_source_change(); zero unless the
    // removal-requalification bridge path called it).
    long long source_change_resets_ = 0;
};

enum class ActionModel {
    same_constraint_source_affine_adjoint
};

// One nonzero entry A[g,a].  Each source row g maps canonical particle
// coordinates/velocities to the rho_Q action node.  Coefficients may be signed
// (e.g. a linearly corrected kernel), but every row must reproduce constants
// and its source-node position.  The module itself applies A^T to force
// covectors, so the caller cannot silently substitute a non-adjoint gather.
struct AdjointEntry {
    std::size_t canonical_index = 0;
    double coefficient = 0.0;
};

struct SameSourceAction {
    ActionModel model = ActionModel::same_constraint_source_affine_adjoint;
    SourceModel source_model =
        SourceModel::cfc_slow_motion_constraint_source_stf_quadrupole;
    std::uint64_t frame_id = 0;
    long long accepted_step = -1;
    long long source_step = -1;
    int source_age_steps = -1;
    bool source_consistent = false;

    // rho_Q dV weights and fixed-box locations from the exact extractor
    // quadrature used for the AcceptedSource row.
    std::vector<double> source_weight;
    std::vector<Vec3> source_position_box;

    // Canonical degrees of freedom that receive A^T F_source.  `row_offset`
    // has source_weight.size()+1 entries and indexes `entry` in CSR form.
    std::vector<Vec3> canonical_position_box;
    std::vector<Vec3> canonical_velocity_box;
    std::vector<std::size_t> row_offset;
    std::vector<AdjointEntry> entry;
};

enum class ActionCode {
    same_source_action_valid,
    source_not_ready,
    wrong_action_model,
    wrong_source_model,
    wrong_frame,
    stale_action,
    inconsistent_action,
    invalid_sizes,
    nonfinite_action,
    nonpositive_source_weight,
    invalid_adjoint_index,
    adjoint_partition_failure,
    adjoint_first_moment_failure,
    source_mass_mismatch,
    source_dipole_mismatch,
    source_quadrupole_mismatch,
    source_dipole_rate_mismatch,
    source_quadrupole_rate_mismatch,
    canonical_identity_failure
};

const char* action_code_name(ActionCode code);

struct ActionQuality {
    double source_mass_relative_error =
        std::numeric_limits<double>::infinity();
    double source_dipole_relative_error =
        std::numeric_limits<double>::infinity();
    double source_quadrupole_relative_error =
        std::numeric_limits<double>::infinity();
    double source_dipole_rate_relative_error =
        std::numeric_limits<double>::infinity();
    double source_quadrupole_rate_relative_error =
        std::numeric_limits<double>::infinity();
    double max_adjoint_partition_error =
        std::numeric_limits<double>::infinity();
    double max_adjoint_position_relative_error =
        std::numeric_limits<double>::infinity();
    double work_identity_relative_error =
        std::numeric_limits<double>::infinity();
    double torque_identity_relative_error =
        std::numeric_limits<double>::infinity();
    double linear_identity_relative_error =
        std::numeric_limits<double>::infinity();
};

struct Evaluation {
    bool valid = false;
    ActionCode action_code = ActionCode::source_not_ready;
    std::uint64_t frame_id = 0;
    long long accepted_step = -1;
    double t = std::numeric_limits<double>::quiet_NaN();
    Vec3 frame_origin{};
    Vec3 frame_velocity{};
    // b at rho_Q nodes, rho_Q dV b covectors, and their exact A^T image on
    // canonical particle degrees of freedom.  These are forces, not an
    // acceleration per baryon mass.
    std::vector<Vec3> source_specific_force;
    std::vector<Vec3> source_canonical_force;
    std::vector<Vec3> canonical_force;

    // Direct compensated sums after the A^T map.  These are the canonical
    // identities an integrator books at the point the force is applied.
    double canonical_work_box = 0.0;   // sum F_a . w_a
    double canonical_work_frame = 0.0; // sum F_a . (w_a-v_ref)
    Vec3 canonical_torque_box{};       // sum x_a cross F_a
    Vec3 canonical_torque_frame{};     // sum (x_a-x_ref) cross F_a
    Vec3 canonical_linear_rate{};      // sum F_a

    // Same-source analytic identities.  Evaluation is invalid unless the
    // recomputed quadrature moments, kinematic Q1/D1, affine map, and all three
    // direct canonical sums close within Config tolerances.
    double source_work_identity_frame = 0.0; // -(1/5) Q1:Q5
    double source_work_identity_box = 0.0;
    Vec3 source_torque_identity_frame{}; // -(2/5) eps Q Q5
    Vec3 source_torque_identity_box{};
    Vec3 source_linear_identity{};       // -(2/5) Q5 D
    ActionQuality action_quality{};

    QuadrupoleFlux flux{};
    SchottTerms schott{};
    DerivativeQuality derivative_quality{};
};

// Extra positive-outward channels.  Declaration is mandatory even when all
// values are zero, and frame_id must match the source frame.  This is the
// integration seam for higher-multipole J_out/P_out and grid-boundary outflow;
// the Burke--Thorne module never invents either from a matter deficit.
struct FluxSeam {
    bool declared = false;
    std::uint64_t frame_id = 0;
    double energy_out_extra = 0.0;
    Vec3 angular_out_extra{};
    Vec3 linear_out = {};

    static FluxSeam quadrupole_only(std::uint64_t frame_id);
};

struct LedgerTotals {
    bool initialized = false;
    long long accepted_step = -1;
    double t = std::numeric_limits<double>::quiet_NaN();

    double matter_energy_box = 0.0;
    double matter_energy_frame = 0.0;
    double energy_out = 0.0;
    double energy_schott_change = 0.0;
    double energy_balance_frame = 0.0;

    Vec3 matter_angular_box{};
    Vec3 matter_angular_frame{};
    Vec3 angular_out{};
    Vec3 angular_schott_change{};
    Vec3 angular_balance_frame{};

    Vec3 matter_linear{};
    Vec3 linear_out{};
    Vec3 linear_schott_change{};
    Vec3 linear_balance_frame{};
    bool linear_schott_valid = false;
};

enum class LedgerCode {
    accepted,
    initialized,
    invalid_evaluation,
    evaluation_frame_mismatch,
    seam_not_declared,
    seam_frame_mismatch,
    nonfinite_seam,
    noncontiguous_step,
    nonmonotone_time
};

const char* ledger_code_name(LedgerCode code);

struct LedgerResult {
    LedgerCode code = LedgerCode::invalid_evaluation;
    LedgerTotals totals{};
};

class Ledger {
public:
    explicit Ledger(std::uint64_t frame_id) : frame_id_(frame_id) {}
    LedgerResult accept(const Evaluation& value, const FluxSeam& seam);
    const LedgerTotals& totals() const { return totals_; }
    // Zero-force fade gap (bridge-driven, default-OFF production flag): no
    // work or torque accrues while the reaction is faded, so the next
    // accepted evaluation re-initializes the trapezoid endpoint instead of
    // integrating across the gap.  Accumulated totals are preserved.
    void rebase_for_gap();

private:
    std::uint64_t frame_id_ = 0;
    LedgerTotals totals_{};
    bool have_previous_ = false;
    Evaluation previous_{};
    FluxSeam previous_seam_{};
    SchottTerms schott0_{};
};

class Module {
public:
    explicit Module(const InertialFrame& frame);
    Module(const InertialFrame& frame, const Config& config);

    AcceptResult accept_endpoint(const AcceptedSource& source);

    // `thread_count` changes only which fixed index blocks execute in parallel;
    // block sums and their merge order are fixed, making ledger values exactly
    // thread-count reproducible.  It is not a physics parameter.
    // Returns canonical force covectors already mapped by the exact A^T in
    // `action`.  Applying any different gather, applying at a different state,
    // or applying more than once lies outside this validation and must make a
    // production run ineligible.
    Evaluation evaluate_same_source(const SameSourceAction& action,
                                    int thread_count = 1) const;

    bool ready() const { return ready_; }
    const DerivativeQuality& quality() const { return quality_; }
    const Derivatives& derivatives() const { return derivatives_; }
    const InertialFrame& frame() const { return frame_; }
    long long accepted_step() const { return accepted_step_; }
    double accepted_time() const { return accepted_time_; }

public:
    // Public only so the standalone differentiation kernel can remain a small
    // ordinary function in xcfc_rr_bt.cpp; callers should treat it as an
    // implementation record, not as an alternate ingestion API.
    struct HistoryRow {
        long long step = -1;
        double t = 0.0;
        double mass = 0.0;
        Vec3 dipole_frame{};
        Stf3 quadrupole_frame{};
    };

private:
    InertialFrame frame_{};
    Config config_{};
    std::deque<HistoryRow> history_{};
    bool configuration_valid_ = false;
    bool ready_ = false;
    bool failure_latched_ = false;
    long long accepted_step_ = -1;
    double accepted_time_ = std::numeric_limits<double>::quiet_NaN();
    DerivativeQuality quality_{};
    Derivatives derivatives_{};
    AcceptedSource accepted_source_{};
};

// Public algebra helpers make rotation/translation and analytic-orbit tests
// independent of private implementation details.
Vec3 frame_origin(const InertialFrame& frame, double t);
Stf3 translate_quadrupole(const Stf3& q_box, double mass,
                          const Vec3& dipole_box, const Vec3& origin);
Vec3 translate_dipole(double mass, const Vec3& dipole_box,
                      const Vec3& origin);
QuadrupoleFlux quadrupole_flux(const Stf3& q2, const Stf3& q3);
SchottTerms schott_terms(const Derivatives& derivatives,
                         double derivative_timescale,
                         double max_dipole_noninertial_relative);

} // namespace xcfc::rr_bt
