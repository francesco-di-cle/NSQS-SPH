#pragma once

// Production bridge between the XCFC evolver and its leading-quadrupole 2.5PN
// reaction module (xcfc_rr_bt.hpp).
//
// The active path consumes accepted particle positions, transport velocities
// and fixed baryon masses, applies the returned specific ds/dt exactly once,
// and leaves route-aware energy reconstruction to the evolver.  Passive rho_Q
// moments are comparison telemetry only.
//
// The older grid affine-adjoint helpers and accepted_endpoint overload remain
// as focused regression oracles.  Production calls
// accepted_rest_mass_endpoint.  The bridge deliberately has no dependency on
// xcfc_evolve.hpp, so the actual normalization/application path is exercised
// by the closed-loop Peters test without linking the evolver.

#include "xcfc.hpp"
#include "xcfc_rr_bt.hpp"

#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

namespace xcfc { namespace rr_bt_bridge {

// Moments of a quadrature subset, computed with serial Neumaier-compensated
// sums in fixed cell-index order about the fixed box origin (the same frame
// convention as cfc_gw_constraint_moments).
struct SourceMoments {
    bool valid = false;
    double m = 0.0;
    double d[3] = {0.0, 0.0, 0.0};
    double q[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}; // xx,yy,zz,xy,xz,yz; STF
    double trace_abs = 0.0;
};

// Full-grid extractor moments, passed in from cfc_gw_constraint_moments so
// the tail is measured against the authoritative row, not a re-derivation.
struct FullGridMoments {
    bool valid = false;
    double m = 0.0;
    double d[3] = {0.0, 0.0, 0.0};
    double q[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
};

struct BuildStats {
    long long nodes_candidate = 0;   // every rho_Q > 0 cell
    long long nodes_retained = 0;    // candidate AND affine-certified
    long long nodes_widened = 0;     // retained via the widened gather
    long long nodes_dropped_unsolvable = 0; // no affine stencil within reach
    long long nodes_positive_no_particles = 0; // no particle covers the cell
    long long entries = 0;
    double dropped_positive_weight = 0.0;  // sum w of positive cells not retained
    double negative_weight_abs = 0.0;      // sum |w| of rho_Q < 0 cells (excluded)
    // Retained-vs-full-grid relative differences (0 when full moments invalid).
    double tail_mass_rel = 0.0;
    double tail_dipole_rel = 0.0;   // |d_full - d_ret| / max(|d_full|, m*rms)
    double tail_quad_rel = 0.0;
};

// Build the same-source action for one accepted endpoint.  Fills every field
// of `action` EXCEPT frame_id / accepted_step / source_step / source_age_steps
// / source_consistent, which carry evolver metadata the bridge cannot invent.
// amp[a] is the per-particle deposit amplitude m_a * wE_a of the E* deposit
// (particles with amp <= 0 contribute no base weight, as in deposit()).
// vx/vy/vz are the coordinate transport velocities w^i = alpha v^i - beta^i
// at the accepted endpoint.  Returns false only on malformed inputs (size
// mismatches, nonfinite grid geometry); an empty retained set is reported
// through `retained.valid == false`, not a crash.
bool build_same_source_action(
    const Grid& g,
    const std::vector<double>& Estar,
    const std::vector<double>& psi,
    const std::vector<double>* hatA2,
    const std::vector<double>& px, const std::vector<double>& py,
    const std::vector<double>& pz, const std::vector<double>& ph,
    const std::vector<double>& amp,
    const std::vector<double>& vx, const std::vector<double>& vy,
    const std::vector<double>& vz,
    double hfac, int nthr,
    rr_bt::SameSourceAction& action,
    SourceMoments& retained,
    BuildStats& stats);

// Fill the tail_* fields of `stats` from the full-grid extractor row versus
// the retained-set moments.  No-op when either side is invalid.
void measure_tail(const FullGridMoments& full, const SourceMoments& ret,
                  BuildStats& stats);

// One buffered launch row for the frame fit.
struct FrameFitRow {
    long long step = -1;
    double t = 0.0;
    double mass = 0.0;
    double d[3] = {0.0, 0.0, 0.0};
    double q[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double trace_abs = 0.0;
};

// Least-squares line through the COM series d/m of the buffered launch rows:
// x_ref(t) = x0 + v0 (t - t0), t0 = first row time.  This is the same
// convention as tools/xcfc_gw_flux.py::_inertial_frame_quadrupole with
// fit_samples = rows.size().  Serial long-double arithmetic; needs >= 2 rows
// with distinct times and positive masses.
bool fit_launch_frame(const std::vector<FrameFitRow>& rows,
                      std::uint64_t frame_id,
                      rr_bt::InertialFrame& frame);

// ---------------------------------------------------------------------------
// Production driver: owns the buffering, frame fit, module, ledger, and the
// exactly-once trapezoidal endpoint application.
//
// Active application scheme (declared, not tunable): the module evaluation at
// each accepted endpoint is a specific canonical RATE.  The impulse applied
// at endpoint n+1 is the trapezoid over the completed step,
//
//   ds_a = (h/2) (b_a^n + b_a^{n+1}),   h=t^{n+1}-t^n.
//
// There is intentionally no m_a divide.  Per-particle b.w increments are
// returned separately: the entropy/material route reconstructs eps from its
// persistent invariant, while the integrated-energy route applies them.
// The applied TORQUE is booked exactly for the edit made -- sum m x^{n+1}
// cross ds -- which differs from the Ledger's per-endpoint trapezoid
// (h/2)(x^n cross F^n + x^{n+1} cross F^{n+1}) by (h/2)(x^{n+1}-x^n) cross
// F^n = O(h^2) per step; the bridge test measures that scheme difference
// rather than hiding it.  The first valid evaluation initialises the ledger
// and applies nothing.
//
// Fail-closed: after the first valid rest-mass evaluation, any refused row,
// invalid action, or ledger refusal returns ok = false with a named stop
// reason; the caller must stop the run.  Before that first evaluation only,
// derivative-quality refusals remain non-applying startup waits while their
// authoritative FluxMatchCode is retained, for at most one configured maximum
// history span from the first such refusal.  They create no impulse or ledger
// anchor.  A force that silently stops or thins after activation is exactly
// the legacy-bulk25 defect this mode exists to remove.
// ---------------------------------------------------------------------------

struct SpecificImpulseResult {
    bool ok = false;
    double dJ[3] = {0.0,0.0,0.0};
    double dP[3] = {0.0,0.0,0.0};
    double work_quadrature = 0.0;
    std::vector<rr_bt::Vec3> delta_s{};
    std::vector<double> specific_work_increment{};
};

// Construct the complete finite impulse without touching canonical state.
bool prepare_specific_trapezoidal_impulse(
    double dt,
    const std::vector<rr_bt::Vec3>& current_position,
    const std::vector<double>& mass,
    const std::vector<rr_bt::Vec3>& previous_rate,
    const std::vector<rr_bt::Vec3>& current_rate,
    const std::vector<rr_bt::Vec3>& previous_velocity,
    const std::vector<rr_bt::Vec3>& current_velocity,
    SpecificImpulseResult& result);

// Shared by production and the closed-loop Peters driver.  Rates are already
// specific canonical ds/dt values; there is intentionally no mass divide.
bool apply_specific_trapezoidal_impulse(
    double dt,
    const std::vector<rr_bt::Vec3>& current_position,
    const std::vector<double>& mass,
    const std::vector<rr_bt::Vec3>& previous_rate,
    const std::vector<rr_bt::Vec3>& current_rate,
    const std::vector<rr_bt::Vec3>& previous_velocity,
    const std::vector<rr_bt::Vec3>& current_velocity,
    std::vector<double>& sx, std::vector<double>& sy,
    std::vector<double>& sz, SpecificImpulseResult& result);

class Production {
public:
    struct Params {
        double hfac = 1.0;
        int frame_fit_samples = 32;   // rows buffered before the frame fit; >= 9
        std::uint64_t frame_id = 0x62743235ULL; // "bt25"; joins all ledgers
        rr_bt::FluxMatchConfig flux_match{};
        // Post-activation evidence fade (owner decision 2026-08-18, default
        // OFF).  When true, an evidence-class refusal after the first valid
        // evaluation cuts the force to exact zero and the run continues,
        // with re-qualification re-earned through the startup contract; when
        // false the historical fail-closed stop is bit-identical.
        bool fade_enabled = false;
        // Particle-set change re-qualification (removal + reaction
        // composition v2, owner decision 2026-08-19, default OFF).  When
        // true the evolver reports each escaper-removal compaction through
        // notify_particle_set_changed() and the operator re-enters the
        // startup contract on the survivor set; when false a compaction
        // under an armed reaction stays the fatal rr_bt_particle_set_changed
        // stop, bit-identical to the pre-v2 contract.
        bool requal_on_source_change = false;
    };

    struct StepResult {
        bool ok = false;
        const char* stop_reason = "rr_bt_not_armed";
        bool applied = false;
        bool needs_commit = false;
        std::uint64_t proposal_token = 0;
        // Booked applied increments (exact compensated sums over particles).
        double dJ[3] = {0.0, 0.0, 0.0};   // sum m x cross ds
        double dP[3] = {0.0, 0.0, 0.0};   // sum m ds
        double dEps = 0.0;                // sum m deps
        double work_quadrature = 0.0;     // expected integral of F.w
        std::vector<rr_bt::Vec3> delta_s{};
        std::vector<double> specific_work_increment{};
        // Valid zero-force row inside a post-activation fade episode.  The
        // authoritative refusal stays in last_flux_accept(); the true flux
        // on such a row is unavailable-not-zero.
        bool faded = false;
        // Valid zero-force row inside a particle-set re-qualification
        // episode (startup contract re-entered after a removal); the true
        // flux on such a row is unavailable-not-zero.
        bool requal = false;
    };

    explicit Production(const Params& p)
        : params_(p), flux_module_(new rr_bt::FluxMatchedModule(p.flux_match)) {}

    // Feed one accepted endpoint.  `accepted_step`/`t` follow the gw.csv row
    // numbering (t0 row is step 0).  `source_consistent` is the evolver's
    // internally_closed predicate for this endpoint; false fails closed.
    // sx/sy/sz/epsv are the canonical arrays and are edited in place when a
    // trapezoidal impulse is due; pm is the conserved baryon rest mass.
    // On ok == false the canonical arrays are untouched.
    StepResult accepted_endpoint(
        long long accepted_step, double t, bool source_consistent,
        const Grid& g,
        const std::vector<double>& Estar,
        const std::vector<double>& psi,
        const std::vector<double>* hatA2,
        const FullGridMoments& full,
        const std::vector<double>& px, const std::vector<double>& py,
        const std::vector<double>& pz, const std::vector<double>& ph,
        const std::vector<double>& amp,
        const std::vector<double>& vx, const std::vector<double>& vy,
        const std::vector<double>& vz,
        const std::vector<double>& pm,
        std::vector<double>& sx, std::vector<double>& sy,
        std::vector<double>& sz, std::vector<double>& epsv,
        int nthr);

    // Production rest-mass path.  Q and Qdot are accumulated from these
    // accepted particle arrays; the full-grid row is comparison telemetry
    // only.  This is phase 1 of a physical transaction: it returns a complete
    // impulse proposal and stages a copied ledger candidate, but edits neither
    // canonical state nor the durable ledger.  The caller validates recovery,
    // installs the proposal, then calls commit_rest_mass_endpoint.
    StepResult accepted_rest_mass_endpoint(
        long long accepted_step, double t, bool source_consistent,
        const FullGridMoments& full,
        const std::vector<double>& px, const std::vector<double>& py,
        const std::vector<double>& pz,
        const std::vector<double>& vx, const std::vector<double>& vy,
        const std::vector<double>& vz,
        const std::vector<double>& pm, int nthr);

    // Commit exactly the pending proposal.  A stale/wrong token is refused and
    // neither the previous-rate endpoint, applied counter, nor durable ledger
    // advances.
    bool commit_rest_mass_endpoint(std::uint64_t proposal_token);

    // Particle-set change (escaper removal) notification -- phase 0 of the
    // NEXT endpoint transaction, called by the evolver at its removal seam
    // after this step's proposal was committed.  Refused (false, nothing
    // touched) unless Params.requal_on_source_change is set, no proposal is
    // pending and removed_count > 0.  Drops the trapezoid anchor and every
    // stale per-particle evaluation (both sized to the pre-removal N),
    // rebases the durable ledger's trapezoid endpoint (totals preserved),
    // resets the operator's derivative history and opens -- or, inside an
    // open episode, restarts -- a re-qualification episode.  The next
    // accepted endpoint is the first row of a fresh startup contract on the
    // survivor set: warm-up, continuous qualification, fresh non-applying
    // anchor, C2 ramp from zero.  Startup's bounds apply again (deadline,
    // one-span derivative wait); a fade, when enabled, composes exactly as
    // it does at any other time.
    bool notify_particle_set_changed(long long accepted_step, double t,
                                     long long removed_count);

    bool module_ready() const {
        return using_rest_mass_ ? (flux_module_&&flux_module_->ready())
                                : (module_&&module_->ready());
    }
    bool frame_fitted() const {
        return using_rest_mass_ ? static_cast<bool>(report_frame_)
                                : static_cast<bool>(module_);
    }
    const rr_bt::InertialFrame* frame() const {
        if (using_rest_mass_) return report_frame_.get();
        return module_ ? &module_->frame() : nullptr;
    }
    const rr_bt::Module* module() const { return module_.get(); }
    const rr_bt::LedgerTotals* ledger_totals() const {
        return ledger_ ? &ledger_->totals() : nullptr;
    }
    // Totals for the row that would become durable if the pending proposal is
    // committed.  CSV is flushed before commit, so it needs this candidate;
    // callers handling a refusal must use ledger_totals() instead.  With no
    // pending rest-mass proposal this falls back to the committed ledger.
    const rr_bt::LedgerTotals* prospective_ledger_totals() const {
        return pending_rest_ledger_ ? &pending_rest_ledger_->totals()
                                    : ledger_totals();
    }
    // Last completed step's telemetry, for the per-step CSV and EvoStats.
    const rr_bt::AcceptResult& last_accept() const { return last_accept_; }
    const rr_bt::Evaluation& last_evaluation() const { return last_eval_; }
    const rr_bt::FluxMatchAcceptResult& last_flux_accept() const {
        return last_flux_accept_;
    }
    const rr_bt::FluxMatchedEvaluation& last_flux_evaluation() const {
        return last_flux_eval_;
    }
    // Exact aggregate that was presented to the causal derivative module on
    // this attempt.  Kept separately from the evaluation so warm-up and
    // rejected rows remain replayable.
    const rr_bt::RestMassSource& last_rest_mass_source() const {
        return last_rest_source_;
    }
    const BuildStats& last_build() const { return last_build_; }
    const SourceMoments& last_retained() const { return last_retained_; }
    long long rows() const { return rows_; }
    long long warmup_rows() const { return warmup_rows_; }
    long long derivative_wait_rows() const { return derivative_wait_rows_; }
    long long startup_qualification_rows() const {
        return startup_qualification_rows_;
    }
    double derivative_wait_start_time() const {
        return derivative_wait_start_time_;
    }
    // Elapsed time from the first evaluable startup derivative refusal to the
    // first valid force evaluation.  It freezes at recovery; it is not the
    // lifetime of the production object or a sum over refused rows.
    double derivative_wait_duration() const {
        return derivative_wait_duration_;
    }
    double derivative_wait_limit() const {
        return params_.flux_match.max_history_span;
    }
    bool ever_rest_ready() const {
        return rest_flux_evaluation_ever_valid_;
    }
    long long applied_steps() const { return applied_steps_; }
    // Post-activation fade telemetry (all zero with the flag off).
    bool fade_active() const { return fade_active_; }
    long long faded_rows() const { return faded_rows_; }
    long long fade_intervals() const { return fade_intervals_; }
    long long reactivations() const { return reactivations_; }
    double fade_first_time() const { return fade_first_time_; }
    // Particle-set re-qualification telemetry (all zero/absent with the
    // flag off).
    bool requal_active() const { return requal_active_; }
    long long requal_rows() const { return requal_rows_; }
    long long requal_episodes() const { return requal_episodes_; }
    long long requal_restarts() const { return requal_restarts_; }
    long long requal_reactivations() const { return requal_reactivations_; }
    long long requal_removed_total() const { return requal_removed_total_; }
    long long requal_last_event_step() const { return requal_last_event_step_; }
    double requal_last_event_time() const { return requal_last_event_time_; }
    double requal_first_time() const { return requal_first_time_; }
    long long requal_derivative_wait_rows() const {
        return requal_derivative_wait_rows_;
    }
    // Code time spent at exact zero force inside re-qualification episodes
    // (sum of accepted-row spacings over requal rows).
    double requal_zero_force_time() const { return requal_zero_force_time_; }
    // Operator-side count of history resets; the receipt cross-checks it
    // against requal_episodes + requal_restarts.
    long long module_source_change_resets() const {
        return flux_module_ ? flux_module_->source_change_resets() : 0;
    }

private:
    Params params_{};
    std::vector<FrameFitRow> buffer_{};
    std::unique_ptr<rr_bt::Module> module_{};
    std::unique_ptr<rr_bt::FluxMatchedModule> flux_module_{};
    std::unique_ptr<rr_bt::InertialFrame> report_frame_{};
    std::unique_ptr<rr_bt::Ledger> ledger_{};
    bool have_prev_ = false;
    double prev_t_ = 0.0;
    std::vector<rr_bt::Vec3> prev_force_{};   // F^n per canonical particle
    std::vector<double> prev_power_{};        // (F^n . w^n) per particle
    bool using_rest_mass_ = false;
    // This becomes true only after evaluate(action) returns valid.  Core
    // `ready()` is row-local and returns false on a later refused endpoint,
    // so it cannot distinguish startup evidence gathering from an outage.
    bool rest_flux_evaluation_ever_valid_ = false;
    bool derivative_wait_started_ = false;
    double derivative_wait_start_time_ =
        std::numeric_limits<double>::quiet_NaN();
    double derivative_wait_duration_ = 0.0;
    bool have_rest_prev_ = false;
    double prev_rest_t_ = 0.0;
    std::vector<rr_bt::Vec3> prev_rest_rate_{};
    std::vector<rr_bt::Vec3> prev_rest_velocity_{};
    bool rest_proposal_pending_ = false;
    bool pending_rest_applied_ = false;
    std::uint64_t pending_rest_token_ = 0;
    std::uint64_t next_rest_token_ = 1;
    double pending_rest_t_ = 0.0;
    std::vector<rr_bt::Vec3> pending_rest_rate_{};
    std::vector<rr_bt::Vec3> pending_rest_velocity_{};
    // Copy-on-proposal ledger transaction.  accepted_rest_mass_endpoint edits
    // only this candidate; commit moves it into ledger_ without allocation.
    std::unique_ptr<rr_bt::Ledger> pending_rest_ledger_{};
    rr_bt::FluxMatchAcceptResult last_flux_accept_{};
    rr_bt::FluxMatchedEvaluation last_flux_eval_{};
    rr_bt::RestMassSource last_rest_source_{};
    rr_bt::AcceptResult last_accept_{};
    rr_bt::Evaluation last_eval_{};
    BuildStats last_build_{};
    SourceMoments last_retained_{};
    long long rows_ = 0;
    long long warmup_rows_ = 0;
    long long derivative_wait_rows_ = 0;
    long long startup_qualification_rows_ = 0;
    long long applied_steps_ = 0;
    // Post-activation fade episode state (inert with fade_enabled false).
    bool fade_active_ = false;
    long long faded_rows_ = 0;
    long long fade_intervals_ = 0;
    long long reactivations_ = 0;
    double fade_first_time_ = 0.0;
    // Particle-set re-qualification episode state (inert with
    // requal_on_source_change false).
    bool requal_active_ = false;
    long long requal_rows_ = 0;
    long long requal_episodes_ = 0;
    long long requal_restarts_ = 0;
    long long requal_reactivations_ = 0;
    long long requal_removed_total_ = 0;
    long long requal_last_event_step_ = -1;
    double requal_last_event_time_ =
        std::numeric_limits<double>::quiet_NaN();
    double requal_first_time_ = std::numeric_limits<double>::quiet_NaN();
    // Bounded derivative wait of the re-entered startup contract (fade
    // disabled): one max_history_span from the first evidence refusal.
    bool requal_derivative_wait_started_ = false;
    double requal_derivative_wait_start_time_ =
        std::numeric_limits<double>::quiet_NaN();
    long long requal_derivative_wait_rows_ = 0;
    double requal_zero_force_time_ = 0.0;
    double requal_last_row_time_ = std::numeric_limits<double>::quiet_NaN();
};

} } // namespace xcfc::rr_bt_bridge
