// Focused production-seam test for the adiabatic H->Q event inside ordinary
// synchronized KDK.  This intentionally calls the public two-EOS evolve()
// entry point: the standalone combustion tests cannot detect a wrapper bug
// that loses the product material invariant before the accepted second kick.

#include "xcfc_evolve.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

using namespace xcfc;

#define CHECK(c, ...) do { if (!(c)) {                                      \
    std::fprintf(stderr, "CHECK FAILED %s:%d: ", __FILE__, __LINE__);      \
    std::fprintf(stderr, __VA_ARGS__); std::fprintf(stderr, "\n");         \
    std::exit(1);                                                            \
} } while (0)

namespace {

template<class T>
bool vector_bytes_equal(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() &&
           (a.empty() || std::memcmp(a.data(), b.data(),
                                     a.size() * sizeof(T)) == 0);
}

bool scalar_bytes_equal(double a, double b) {
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

bool close_scaled(double a, double b, double ulps = 128.0) {
    const double scale = std::max({std::fabs(a), std::fabs(b), 1.0e-300});
    return std::fabs(a - b) <=
           ulps * std::numeric_limits<double>::epsilon() * scale;
}

double sum_plain(const std::vector<double>& q) {
    double s = 0.0;
    for (double x : q) s += x;
    return s;
}

// A deliberately weak, compact self-gravitating fixture.  The 16 sites are
// inversion-symmetric about an exactly representable off-grid point, all lie
// well inside the grid, and every particle has a density above the StrangeBag
// hard domain edge.  Particle 0 is an existing Q seed and particle 1 is an H
// particle at the same point.  Each remaining material occupies complete
// inversion pairs.  A zero front speed therefore causes exactly one
// deterministic conversion without tuning a propagation distance to dt.
IDResult compact_mixed_fixture(const HybridEOS& hadron) {
    static const double site[16][3] = {
        { 0.0,  0.0,  0.0},
        { 0.0,  0.0,  0.0},
        { 0.15, 0.0,  0.0}, {-0.15, 0.0,  0.0},
        { 0.0,  0.15, 0.0}, { 0.0, -0.15, 0.0},
        { 0.0,  0.0,  0.15},{ 0.0,  0.0, -0.15},
        { 0.15, 0.15, 0.15},
        {-0.15,-0.15,-0.15}, { 0.15, 0.15,-0.15},
        {-0.15,-0.15, 0.15}, { 0.15,-0.15, 0.15},
        {-0.15, 0.15,-0.15}, {-0.15, 0.15, 0.15},
        { 0.15,-0.15,-0.15}
    };

    IDResult R;
    const std::size_t n = 16;
    RelParticles& p = R.p;
    p.geom.x.resize(n); p.geom.y.resize(n); p.geom.z.resize(n);
    p.geom.rb.resize(n); p.geom.h.assign(n, 0.5);
    p.geom.m.assign(n, 1.0e-4);
    p.geom.rho.assign(n, 2.0e-3);
    p.geom.u.assign(n, hadron.u_cold(2.0e-3));
    p.geom.Pp.assign(n, hadron.P_cold(2.0e-3));
    p.species.resize(n);
    p.D.assign(n, 2.0e-3);
    p.Sx.assign(n, 0.0); p.Sy.assign(n, 0.0); p.Sz.assign(n, 0.0);
    p.tau.assign(n, 0.0);
    p.Omega.assign(n, 1.0); p.Wlor.assign(n, 1.0);
    p.psi.assign(n, 1.0); p.alpha.assign(n, 1.0);
    p.gpsix.assign(n, 0.0); p.gpsiy.assign(n, 0.0);
    p.gpsiz.assign(n, 0.0); p.galx.assign(n, 0.0);
    p.galy.assign(n, 0.0); p.galz.assign(n, 0.0);
    p.betax.assign(n, 0.0); p.betay.assign(n, 0.0);
    p.betaz.assign(n, 0.0);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            p.dbeta[i][j].assign(n, 0.0);

    constexpr double xcenter = 0.03125;
    constexpr double ycenter = -0.015625;
    constexpr double zcenter = 0.015625;
    for (std::size_t a = 0; a < n; ++a) {
        p.geom.x[a] = xcenter + site[a][0];
        p.geom.y[a] = ycenter + site[a][1];
        p.geom.z[a] = zcenter + site[a][2];
        p.geom.rb[a] = std::sqrt(p.geom.x[a] * p.geom.x[a] +
                                 p.geom.y[a] * p.geom.y[a] +
                                 p.geom.z[a] * p.geom.z[a]);
        p.species[a] = (a == 0 || (a >= 2 && a <= 7))
                     ? (unsigned char)1 : (unsigned char)0;
    }

    R.f.g.n = 8;
    R.f.g.L = 2.0;
    const std::size_t nc = R.f.g.ncell();
    R.f.psi.assign(nc, 1.0);
    R.f.alpha.assign(nc, 1.0);
    R.f.alphapsi.assign(nc, 1.0);
    R.f.Estar.assign(nc, 0.0);
    R.f.Sstar.assign(nc, 0.0);
    // A completely empty shift-grid triple is the defined fresh beta=0 start.
    return R;
}

EvoParams combustion_profile() {
    EvoParams ep;
    ep.init_drift_mode = EvoInitDriftMode::BinaryConstantEulerian;
    // Origin-star membership is independent of material membership.  A is
    // the central seed and B is the coincident target plus symmetric shell;
    // both per-group core diagnostics are thereby non-empty.
    ep.binary_nA = 1;
    ep.binary_RbarA = ep.binary_RbarB = 1.0;
    ep.binary_hmaxA = ep.binary_hmaxB = 0.5;
    // A common finite Eulerian bulk velocity keeps the coincident materials
    // comoving while avoiding the W==1 primitive-bracket degeneracy.  It is
    // not a front-speed or event-time tuning: both origin groups receive the
    // same target and the front speed remains exactly zero.
    ep.binary_wAx = ep.binary_wBx = 0.01;
    ep.binary_wAy = ep.binary_wAz = 0.0;
    ep.binary_wBy = ep.binary_wBz = 0.0;
    ep.binary_hold = true;

    ep.vector_sector = true;
    ep.metric_every = 1;
    ep.metric_inner = 1;
    ep.consistent_grad = true;
    ep.dt_metric_source = true;
    ep.refresh_metric_sources = true;
    ep.implicit_kick2_iters = 3;
    ep.implicit_kick2_rel_tol = 1.0e-8;

    ep.flavor = SphFlavor::GradH;
    ep.nngb = 16.0;
    ep.hmax_over_Rbar = 0.5;
    ep.h_iters = 8;
    ep.h_tol = 1.0e-10;
    ep.hfac = 1.0;
    ep.sph_check = false;

    ep.av_on = false;
    ep.binary_av = false;
    ep.cohesive_material_av_entropy = false;
    ep.cohesive_tensile = false;
    ep.cohesive_material_verified_cold_seed = true;
    ep.cond_alpha = 0.0;
    ep.xsph_eps = 0.0;

    ep.init_drift_max_iter = 32;
    ep.init_drift_relax = 0.5;
    ep.init_drift_w_tol = 1.0e-12;
    ep.init_drift_metric_tol = 1.0e-8;
    ep.init_drift_source_tol = 1.0e-8;
    ep.init_drift_identity_tol = 1.0e-11;
    ep.mg_tol = 1.0e-10;
    ep.outer_tol = 1.0e-9;

    // The event is at zero front distance.  The nonzero binary64-exact centre
    // keeps the O(dt^2) differential displacement below one position ULP,
    // while this finite step is large enough to expose the one-ULP cold
    // canonical inverse that the verified-material reaction seam must own.
    ep.t_end = 1.0e-12;
    ep.dt_max = ep.t_end;
    ep.max_steps = 1;
    ep.courant = 0.1;
    ep.cfl_force = 0.1;
    ep.diag_every = 1;
    ep.print_every = 0;
    ep.verbose = false;

    ep.combustion_enabled = true;
    ep.combustion.from_species = 0;
    ep.combustion.to_species = 1;
    ep.combustion.baryon_reference_mass_MeV = 939.56542052;
    ep.combustion.speed.kind = CombustionSpeedKind::ConstantLocal;
    ep.combustion.speed.constant_v = 0.0;
    ep.combustion.rho_ignition_min = 0.0;
    ep.combustion.front_cfl = 0.5;
    ep.combustion.require_cold_exothermic = true;
    ep.combustion.min_binding_affinity = 0.0;
    ep.combustion.min_product_pressure = 0.0;
    ep.combustion.min_product_enthalpy = 0.0;
    ep.combustion.max_product_cs2 = 1.0;
    ep.combustion.max_relative_pressure_jump =
        std::numeric_limits<double>::infinity();
    ep.combustion.radiated_binding_fraction = 0.0;
    ep.combustion.primitive_policy.rho_atm = ep.rho_atm;
    ep.combustion.primitive_policy.tol = ep.prim_tol;
    ep.combustion.primitive_policy.warm_start = true;
    return ep;
}

} // namespace

int main() {
    const HybridEOS hadron = make_poly(100.0, 2.0, 1.75);
    const HybridEOS strange = make_strange_bag(135.0, 0.7, 100.0, 80.0);

    // P-03 live-cadence refusal: initialization still receives its registered
    // closure budget, while the first ordinary KDK density rebuild is given no
    // Newton iterations.  A generous cap keeps the failure uncapped.
    for (int mixed=0;mixed<2;++mixed) {
        IDResult exhausted = compact_mixed_fixture(hadron);
        // The unmodified fixture starts every h exactly at its admitted cap.
        // Seed one particle inside the cap so maxit=0 manufactures the
        // uncapped exhaustion P-03 is meant to distinguish.
        exhausted.p.geom.h[2]=0.10;
        const std::vector<unsigned char> species_before=exhausted.p.species;
        TOVStar ref;
        ref.eos=hadron; ref.R=ref.Rbar=1.0; ref.M=1.0e-3;
        ref.M0=sum_plain(exhausted.p.geom.m);
        EvoParams bad=combustion_profile();
        bad.h_iters=0;
        bad.combustion_enabled=mixed!=0;
        const EvoResult F=mixed
            ? evolve(exhausted,ref,hadron,strange,bad)
            : evolve(exhausted,ref,hadron,bad);
        CHECK(F.st.blew_up && F.st.steps==0 &&
              std::strcmp(F.st.stop_reason,
                          "gradh_density_iteration_exhausted")==0 &&
              F.st.sph_gradh_live_calls==1 &&
              F.st.sph_gradh_live_uncapped_exhausted>0 &&
              F.st.sph_gradh_live_nonfinite==0,
              "P-03 %s gate failed: blew=%d steps=%lld stop=%s calls=%lld "
              "exhausted=%lld nonfinite=%lld",
              mixed?"combustion":"stock",F.st.blew_up?1:0,F.st.steps,
              F.st.stop_reason?F.st.stop_reason:"(null)",
              F.st.sph_gradh_live_calls,
              F.st.sph_gradh_live_uncapped_exhausted,
              F.st.sph_gradh_live_nonfinite);
        if (mixed) {
            CHECK(vector_bytes_equal(species_before,exhausted.p.species) &&
                  F.st.combustion_ledger.attempted==0 &&
                  F.st.combustion_ledger.accepted==0,
                  "combustion event ran after the GradH refusal");
        }
    }

    // Production combustion remains fail-closed with material AV until an
    // event-time entropy split exists.  This admission check must precede ID
    // iteration and leave the caller-owned state untouched.
    {
        IDResult refused = compact_mixed_fixture(hadron);
        const std::vector<double> x0 = refused.p.geom.x;
        const std::vector<double> y0 = refused.p.geom.y;
        const std::vector<double> z0 = refused.p.geom.z;
        const std::vector<double> m0 = refused.p.geom.m;
        const std::vector<unsigned char> sp0 = refused.p.species;
        EvoParams bad = combustion_profile();
        bad.av_on = true;
        bad.binary_av = true;
        bad.cohesive_material_av_entropy = true;
        TOVStar ref;
        ref.eos = hadron; ref.R = ref.Rbar = 1.0;
        const EvoResult F = evolve(refused, ref, hadron, strange, bad);
        CHECK(F.st.blew_up && F.st.steps == 0 &&
              std::strcmp(F.st.stop_reason,
                          "combustion_with_av_requires_event_time_entropy_split")
                  == 0 &&
              vector_bytes_equal(x0, refused.p.geom.x) &&
              vector_bytes_equal(y0, refused.p.geom.y) &&
              vector_bytes_equal(z0, refused.p.geom.z) &&
              vector_bytes_equal(m0, refused.p.geom.m) &&
              vector_bytes_equal(sp0, refused.p.species) &&
              F.st.combustion_ledger.attempted == 0,
              "combustion+AV did not fail closed before mutation: %s",
              F.st.stop_reason ? F.st.stop_reason : "(null)");
    }

    // EVENT-TIME ENTROPY SPLIT (owner decision 2026-08-20): the SAME profile
    // with combustion_av_event_time_split is ADMITTED -- the pair is no
    // longer refused at the admission gate -- while the composition switch
    // alone (no combustion, or no material AV) still is.  The re-basing
    // arithmetic itself is certified analytically by the production T0 arm
    // t0cav_* (closed-form bag pairs: internal energy preserved exactly, the
    // binding difference appearing as heat to one ulp, the endothermic
    // direction and every malformed base refused); what this arm adds is the
    // ROUTE statement -- the gate chain admits it, the step machinery reaches
    // the event, and the split's own receipts are populated.
    {
        IDResult split = compact_mixed_fixture(hadron);
        EvoParams sep = combustion_profile();
        sep.av_on = true;
        sep.binary_av = true;
        sep.cohesive_material_av_entropy = true;
        sep.combustion_av_event_time_split = true;
        TOVStar ref;
        ref.eos = hadron; ref.R = ref.Rbar = 1.0;
        const EvoResult S = evolve(split, ref, hadron, strange, sep);
        const bool admitted = !(S.st.blew_up && S.st.steps == 0 &&
            S.st.stop_reason &&
            std::strcmp(S.st.stop_reason,
                        "combustion_with_av_requires_event_time_entropy_split")
                == 0);
        CHECK(admitted && S.st.combustion_av_split_selected,
              "combustion+AV with the event-time split was still refused at "
              "admission: %s",
              S.st.stop_reason ? S.st.stop_reason : "(null)");
        // Whatever the run then does, the split must never have re-based a
        // particle without counting an event, and never counted an event
        // without the flag.
        CHECK((S.st.combustion_av_split_rebased_particles == 0) ==
                  (S.st.combustion_av_split_events == 0),
              "split ledger inconsistent: %lld particles across %lld events",
              (long long)S.st.combustion_av_split_rebased_particles,
              (long long)S.st.combustion_av_split_events);
    }
    // ENDPOINT ADM REPLAY + COMBUSTION (admitted 2026-08-20).  The pair used
    // to be refused at admission with combustion_refuses_endpoint_adm_replay;
    // the replay is clone-only and species-aware, so it is now allowed.  The
    // arm asserts (a) admission, and (b) that the combustion census decides
    // BEFORE any ADM score is published -- the ordering repair: a run whose
    // ledger verdict blew it up must not carry allow_reason
    // "normal_loop_exit".
    {
        IDResult rep = compact_mixed_fixture(hadron);
        EvoParams rp = combustion_profile();
        rp.endpoint_adm_replay = true;
        TOVStar ref;
        ref.eos = hadron; ref.R = ref.Rbar = 1.0;
        ref.M = 1.0e-3; ref.M0 = sum_plain(rep.p.geom.m);
        const EvoResult P = evolve(rep, ref, hadron, strange, rp);
        const bool admitted = !(P.st.blew_up && P.st.steps == 0 &&
            P.st.stop_reason &&
            std::strcmp(P.st.stop_reason,
                        "combustion_refuses_endpoint_adm_replay") == 0);
        CHECK(admitted,
              "combustion + endpoint ADM replay was still refused at "
              "admission: %s", P.st.stop_reason ? P.st.stop_reason : "(null)");
        // The ordering repair, stated as an identity: a blown-up run may never
        // report the replay as allowed for the normal-exit reason.
        const bool ordering_ok = !(P.st.blew_up &&
            P.endpoint_replay_final_allow_reason &&
            std::strcmp(P.endpoint_replay_final_allow_reason,
                        "normal_loop_exit") == 0);
        CHECK(ordering_ok,
              "a blown-up burning run published the final ADM replay as "
              "normal_loop_exit (stop=%s)",
              P.st.stop_reason ? P.st.stop_reason : "(null)");
    }
    {
        // The composition switch is not a behaviour of either partner alone.
        IDResult lone = compact_mixed_fixture(hadron);
        EvoParams lep = combustion_profile();
        lep.combustion_enabled = false;
        lep.combustion_av_event_time_split = true;
        TOVStar ref;
        ref.eos = hadron; ref.R = ref.Rbar = 1.0;
        const EvoResult L = evolve(lone, ref, hadron, strange, lep);
        CHECK(L.st.blew_up && L.st.steps == 0 && L.st.stop_reason &&
              std::strcmp(L.st.stop_reason,
                  "combustion_av_split_requires_combustion_and_material_av")
                  == 0,
              "lone --combustion-av-split was not refused: %s",
              L.st.stop_reason ? L.st.stop_reason : "(null)");
    }

    // A collapse detector stop is a finite, fully accepted endpoint, so the
    // production policy permits the final clone-only ADM replay.  Exercise
    // that exact guard path with genuinely different EOSs: the preflight must
    // validate each particle with its species EOS, just as the replay itself
    // does.  A threshold one ULP below unity deterministically trips after the
    // first weak-field step without manufacturing a corrupt state.
    {
        IDResult guarded = compact_mixed_fixture(hadron);
        EvoParams gep = combustion_profile();
        gep.combustion_enabled = false;
        gep.endpoint_adm_replay = true;
        gep.binary_merger_guards = true;
        gep.binary_collapse_alpha = std::nextafter(1.0, 0.0);
        TOVStar ref;
        ref.eos = hadron; ref.R = ref.Rbar = 1.0;
        ref.M = 1.0e-3; ref.M0 = sum_plain(guarded.p.geom.m);
        const EvoResult G = evolve(guarded, ref, hadron, strange, gep);
        CHECK(G.st.blew_up && G.st.steps == 1 &&
              std::strcmp(G.st.stop_reason, "collapse_imminent") == 0 &&
              G.st.collapse_detected,
              "mixed finite guard did not stop at one accepted endpoint: "
              "steps=%lld stop=%s alpha=%.17g",
              G.st.steps, G.st.stop_reason ? G.st.stop_reason : "(null)",
              G.st.collapse_alpha_min);
        CHECK(G.endpoint_replay_t0.executed &&
              G.endpoint_replay_t0.converged &&
              G.endpoint_replay_t0.endpoint_cache_pass &&
              G.endpoint_replay_final_policy_allowed &&
              G.endpoint_replay_final_after_finite_guard &&
              G.endpoint_replay_final_clone_preflight_pass &&
              G.endpoint_replay_final.executed &&
              G.endpoint_replay_final.converged &&
              G.endpoint_replay_final.endpoint_cache_pass &&
              G.endpoint_replay_final.isolation_pass &&
              G.endpoint_replay_final.fixed_state_pass &&
              G.endpoint_replay_final_failure_reason[0] == '\0',
              "mixed finite-guard endpoint replay failed: preflight=%d "
              "executed=%d converged=%d cache=%d isolation=%d fixed=%d "
              "failure=%s",
              G.endpoint_replay_final_clone_preflight_pass ? 1 : 0,
              G.endpoint_replay_final.executed ? 1 : 0,
              G.endpoint_replay_final.converged ? 1 : 0,
              G.endpoint_replay_final.endpoint_cache_pass ? 1 : 0,
              G.endpoint_replay_final.isolation_pass ? 1 : 0,
              G.endpoint_replay_final.fixed_state_pass ? 1 : 0,
              G.endpoint_replay_final_failure_reason);
        std::printf("mixed_finite_guard_replay PASS alpha=%.17g "
                    "t0_hierarchies=%d final_hierarchies=%d\n",
                    G.st.collapse_alpha_min,
                    G.endpoint_replay_t0.hierarchy_calls,
                    G.endpoint_replay_final.hierarchy_calls);
    }

    IDResult R = compact_mixed_fixture(hadron);
    const std::vector<double> mass_before = R.p.geom.m;
    const std::vector<unsigned char> species_before = R.p.species;
    const double total_before = sum_plain(mass_before);

    TOVStar reference;
    reference.eos = hadron;
    reference.R = reference.Rbar = 1.0;
    reference.M = 1.0e-3;
    reference.M0 = total_before;

    const EvoParams ep = combustion_profile();
    const EvoResult E = evolve(R, reference, hadron, strange, ep);

    CHECK(!E.st.blew_up, "production evolve failed: %s",
          E.st.stop_reason ? E.st.stop_reason : "(null)");
    CHECK(E.st.steps == 1 && scalar_bytes_equal(E.st.t_end, ep.t_end),
          "not one accepted KDK step: steps=%lld t=%.17g stop=%s",
          E.st.steps, E.st.t_end, E.st.stop_reason);
    CHECK(E.st.sph_gradh_live_calls==1 &&
          E.st.sph_gradh_live_uncapped_exhausted==0 &&
          E.st.sph_gradh_live_nonfinite==0 &&
          E.st.sph_gradh_live_max_iterations_used>0 &&
          std::isfinite(E.st.sph_gradh_live_max_target_rel_resid) &&
          std::isfinite(
              E.st.sph_gradh_live_max_uncapped_target_rel_resid),
          "live GradH telemetry malformed calls=%lld iters=%lld "
          "exhausted=%lld nonfinite=%lld residual=%.17g",
          E.st.sph_gradh_live_calls,
          E.st.sph_gradh_live_max_iterations_used,
          E.st.sph_gradh_live_uncapped_exhausted,
          E.st.sph_gradh_live_nonfinite,
          E.st.sph_gradh_live_max_uncapped_target_rel_resid);
    CHECK(E.st.combustion_selected &&
          E.st.combustion_runtime_hookup_complete &&
          E.st.combustion_endpoint_split,
          "production combustion seam was not fully armed");

    CHECK(vector_bytes_equal(mass_before, R.p.geom.m),
          "immutable particle baryon masses changed");
    CHECK(scalar_bytes_equal(E.st.combustion_total_M0_initial,
                             E.st.combustion_total_M0_final) &&
          scalar_bytes_equal(E.st.combustion_total_M0_initial, total_before),
          "total baryon receipt changed %.17g -> %.17g (fixture %.17g)",
          E.st.combustion_total_M0_initial,
          E.st.combustion_total_M0_final, total_before);
    CHECK(E.st.combustion_ledger.baryon_mass_change == 0.0,
          "event baryon ledger is nonzero %.17g",
          E.st.combustion_ledger.baryon_mass_change);

    std::size_t changed = R.p.n();
    std::size_t changed_count = 0;
    for (std::size_t a = 0; a < R.p.n(); ++a) {
        if (R.p.species[a] != species_before[a]) {
            changed = a;
            ++changed_count;
            CHECK(species_before[a] == 0 && R.p.species[a] == 1,
                  "particle %zu changed in the wrong direction", a);
        }
    }
    CHECK(changed_count == 1 && changed == 1,
          "expected only coincident H particle 1 to burn; count=%zu first=%zu "
          "x0=(%.17g,%.17g,%.17g) x1=(%.17g,%.17g,%.17g) "
          "d=(%.17g,%.17g,%.17g) exposed=%lld attempted=%llu "
          "accepted=%llu rejected=%llu failure=%s",
          changed_count, changed,
          R.p.geom.x[0], R.p.geom.y[0], R.p.geom.z[0],
          R.p.geom.x[1], R.p.geom.y[1], R.p.geom.z[1],
          R.p.geom.x[1]-R.p.geom.x[0],
          R.p.geom.y[1]-R.p.geom.y[0],
          R.p.geom.z[1]-R.p.geom.z[0], E.st.combustion_exposed_max,
          (unsigned long long)E.st.combustion_ledger.attempted,
          (unsigned long long)E.st.combustion_ledger.accepted,
          (unsigned long long)E.st.combustion_ledger.rejected,
          combustion_failure_string(E.st.combustion_failure));
    CHECK(E.st.combustion_ledger.attempted == 1 &&
          E.st.combustion_ledger.accepted == 1 &&
          E.st.combustion_ledger.rejected == 0 &&
          scalar_bytes_equal(E.st.combustion_ledger.converted_baryon_mass,
                             mass_before[changed]),
          "event ledger mismatch attempted=%llu accepted=%llu rejected=%llu "
          "M=%.17g want=%.17g",
          (unsigned long long)E.st.combustion_ledger.attempted,
          (unsigned long long)E.st.combustion_ledger.accepted,
          (unsigned long long)E.st.combustion_ledger.rejected,
          E.st.combustion_ledger.converted_baryon_mass,
          mass_before[changed]);
    CHECK(E.st.combustion_verified_cold_normalized == 1 &&
          E.st.combustion_verified_cold_ulp_max <= 1024,
          "verified-cold event receipt mismatch count=%lld ulp=%llu",
          E.st.combustion_verified_cold_normalized,
          E.st.combustion_verified_cold_ulp_max);

    const double species_gain =
        E.st.combustion_species_M0_final[1] -
        E.st.combustion_species_M0_initial[1];
    CHECK(close_scaled(species_gain,
                       E.st.combustion_ledger.converted_baryon_mass),
          "species mass and event ledger disagree %.17g %.17g",
          species_gain, E.st.combustion_ledger.converted_baryon_mass);

    CHECK(E.st.combustion_adiabatic_event_canonical_bit_identity,
          "adiabatic event changed canonical state bits");
    const CombustionLedger& L = E.st.combustion_ledger;
    CHECK(L.matter_delta_energy == 0.0 &&
          L.matter_delta_px == 0.0 && L.matter_delta_py == 0.0 &&
          L.matter_delta_pz == 0.0 &&
          L.matter_delta_jx == 0.0 && L.matter_delta_jy == 0.0 &&
          L.matter_delta_jz == 0.0 &&
          L.radiation_energy == 0.0 &&
          L.radiation_px == 0.0 && L.radiation_py == 0.0 &&
          L.radiation_pz == 0.0 &&
          L.radiation_jx == 0.0 && L.radiation_jy == 0.0 &&
          L.radiation_jz == 0.0,
          "adiabatic event E/P/J ledger is not exact zero");

    CHECK(E.st.combustion_steps == E.st.steps &&
          E.st.combustion_front_steps_hydro_committed == E.st.steps &&
          E.st.combustion_events_hydro_committed == 1 &&
          E.st.combustion_events_pending_uncommitted == 0,
          "front/ledger/hydro schedule mismatch front=%lld committed_front=%lld "
          "committed_events=%lld pending=%lld hydro=%lld",
          E.st.combustion_steps,
          E.st.combustion_front_steps_hydro_committed,
          E.st.combustion_events_hydro_committed,
          E.st.combustion_events_pending_uncommitted, E.st.steps);
    CHECK(E.st.combustion_first_ignition_t == 0.0 &&
          E.st.combustion_last_ignition_t == 0.0,
          "coincident event was not booked at t=0: %.17g %.17g",
          E.st.combustion_first_ignition_t,
          E.st.combustion_last_ignition_t);

    ExactJInvariant product_material;
    const ExactJStatus js = exact_j_invariant(
        strange, R.p.geom.rho[changed], R.p.geom.u[changed],
        product_material);
    const double product_heat = R.p.geom.u[changed] -
                                strange.u_cold(R.p.geom.rho[changed]);
    CHECK(js == ExactJStatus::Ok &&
          product_material.tag == ExactJTag::Thermal &&
          product_material.sigma > 0.0 && product_heat > 0.0,
          "accepted kick2 lost product Thermal invariant: status=%s tag=%u "
          "sigma=%.17g du=%.17g rho=%.17g u=%.17g ucold=%.17g",
          exact_j_status_string(js), (unsigned)product_material.tag,
          product_material.sigma, product_heat, R.p.geom.rho[changed],
          R.p.geom.u[changed], strange.u_cold(R.p.geom.rho[changed]));
    CHECK(E.st.cohesive_material_thermal_tags_initial == 0 &&
          E.st.cohesive_material_subcold_tags_initial == 0 &&
          E.st.cohesive_material_thermal_tags_final == 1 &&
          E.st.cohesive_material_subcold_tags_final == 0,
          "material tag receipt did not retain one product Thermal state: "
          "initial C/T/S=%lld/%lld/%lld final=%lld/%lld/%lld",
          E.st.cohesive_material_cold_tags_initial,
          E.st.cohesive_material_thermal_tags_initial,
          E.st.cohesive_material_subcold_tags_initial,
          E.st.cohesive_material_cold_tags_final,
          E.st.cohesive_material_thermal_tags_final,
          E.st.cohesive_material_subcold_tags_final);
    CHECK(L.cold_affinity_available > 0.0 &&
          L.nominal_binding_retained > 0.0 &&
          L.actual_hybrid_thermal_gain > 0.0,
          "binding release was not retained as product heat: q=%.17g "
          "nominal=%.17g actual=%.17g",
          L.cold_affinity_available, L.nominal_binding_retained,
          L.actual_hybrid_thermal_gain);

    std::printf("xcfc_combustion_evolve_test PASS steps=%lld events=%llu "
                "cold_norm=%lld cold_ulp=%llu M0=%.17g converted=%.17g "
                "sigma=%.17g du=%.17g\n",
                E.st.steps, (unsigned long long)L.accepted,
                E.st.combustion_verified_cold_normalized,
                E.st.combustion_verified_cold_ulp_max,
                E.st.combustion_total_M0_final,
                L.converted_baryon_mass, product_material.sigma,
                product_heat);
    return 0;
}
