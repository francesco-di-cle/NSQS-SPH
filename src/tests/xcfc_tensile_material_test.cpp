// Focused production-seam test for the cohesive-tensile stabiliser on the
// entropy/material KDK route.  This intentionally calls the public one-EOS
// evolve() entry point: the RHS-library tensile test cannot detect a route
// admission or ledger-booking bug in the synchronized KDK loop.  Certified
// here: (a) the staging route now ADMITS the armed stabiliser and selects the
// pair-potential ledger; (b) the ledger receipts are populated and finite,
// the potential is positive with every pair on the negative-pressure branch,
// and sigma stays exactly cold (the term is elastic, never an entropy
// source); (c) each new refusal fires by name; (d) the flag-off arm is
// accepted with every ledger field at its default.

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

bool scalar_bytes_equal(double a, double b) {
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

double sum_plain(const std::vector<double>& q) {
    double s = 0.0;
    for (double x : q) s += x;
    return s;
}

// The compact 16-site inversion-symmetric self-gravitating fixture of the
// combustion evolve test, homogeneous single-EOS form (no species tags).
// The seed density is BELOW the cohesive EOS's zero-pressure density, so
// every particle sits on the negative-pressure branch and every admitted
// pair feeds the tensile term.
IDResult compact_cohesive_fixture(const HybridEOS& e, double rho_seed,
                                  double m_each) {
    static const double site[16][3] = {
        { 0.0,  0.0,  0.0},
        { 0.075, 0.075, -0.075},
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
    p.geom.m.assign(n, m_each);
    p.geom.rho.assign(n, rho_seed);
    p.geom.u.assign(n, e.u_cold(rho_seed));
    p.geom.Pp.assign(n, e.P_cold(rho_seed));
    p.D.assign(n, rho_seed);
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
    }

    R.f.g.n = 8;
    R.f.g.L = 2.0;
    const std::size_t nc = R.f.g.ncell();
    R.f.psi.assign(nc, 1.0);
    R.f.alpha.assign(nc, 1.0);
    R.f.alphapsi.assign(nc, 1.0);
    R.f.Estar.assign(nc, 0.0);
    R.f.Sstar.assign(nc, 0.0);
    return R;
}

// The combustion evolve test's tiny synchronized-KDK hold, combustion off.
// Every cohesive_endpoint_staging conjunct is satisfied, so a cohesive EOS
// is admitted and the material route is REQUIRED.
EvoParams staging_profile() {
    EvoParams ep;
    ep.init_drift_mode = EvoInitDriftMode::BinaryConstantEulerian;
    ep.binary_nA = 1;
    ep.binary_RbarA = ep.binary_RbarB = 1.0;
    ep.binary_hmaxA = ep.binary_hmaxB = 0.5;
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

    ep.t_end = 1.0e-12;
    ep.dt_max = ep.t_end;
    ep.max_steps = 1;
    ep.courant = 0.1;
    ep.cfl_force = 0.1;
    ep.diag_every = 1;
    ep.print_every = 0;
    ep.verbose = false;
    return ep;
}

TOVStar synthetic_reference(const HybridEOS& e, double M0) {
    TOVStar reference;
    reference.eos = e;
    reference.R = reference.Rbar = 1.0;
    reference.M = 1.0e-3;
    reference.M0 = M0;
    return reference;
}

} // namespace

int main() {
    // The certified self-bound production branch: the cohesive-evolve test
    // certifies exactly these builders for this EOS at sub-surface
    // densities.  The seed density targets the negative-pressure branch just
    // below the zero-pressure surface; the particle mass is scaled so the
    // fixture's kernel densities land near it (the exact landing density is
    // read back through the pairs-fired witness, not assumed).
    const HybridEOS cohesive = make_strange_bag(135.0, 0.7, 100.0, 80.0);
    CHECK(cohesive.cohesive(), "fixture EOS is not cohesive");
    const double rho_s = cohesive.surface_rho();
    CHECK(rho_s > 0.0, "no finite surface density");
    const double rho_seed = 0.8 * rho_s;
    CHECK(cohesive.P_cold(rho_seed) < 0.0,
          "fixture seed density is not on the negative-pressure branch");
    // Kernel-sum scale of this 16-site fixture at the capped h = 0.5 is
    // ~30/m, so this mass lands the rebuilt kernel densities near the seed
    // target; whether the negative-pressure branch was actually reached is
    // asserted through the pairs-fired witness, never assumed.
    const double m_each = rho_seed / 30.0;

    // ---- arm A: production staging step with the stabiliser armed
    {
        IDResult R = compact_cohesive_fixture(cohesive, rho_seed, m_each);
        const double M0 = sum_plain(R.p.geom.m);
        EvoParams ep = staging_profile();
        ep.cohesive_tensile = true;
        // This synthetic blob is deliberately pairing-compressed (sites well
        // inside the nominal m/D spacing), so the artificial-stress spring
        // legitimately stores far more than a healthy production
        // configuration would.  Raise the safety budget for this arm; the
        // default budget's fail-closed trip has its own arm below.
        ep.cohesive_tensile_potential_budget = 1.0;
        const EvoResult E =
            evolve(R, synthetic_reference(cohesive, M0), cohesive, ep);

        CHECK(!E.st.blew_up,
              "armed staging evolve failed: %s (seed pre C/T/S="
              "%lld/%lld/%lld normalized T/S=%lld/%lld retained T/S="
              "%lld/%lld max_ulp=%llu)",
              E.st.stop_reason ? E.st.stop_reason : "(null)",
              E.st.cohesive_material_seed_pre_cold,
              E.st.cohesive_material_seed_pre_thermal,
              E.st.cohesive_material_seed_pre_subcold,
              E.st.cohesive_material_seed_normalized_thermal,
              E.st.cohesive_material_seed_normalized_subcold,
              E.st.cohesive_material_seed_retained_thermal,
              E.st.cohesive_material_seed_retained_subcold,
              E.st.cohesive_material_seed_max_normalized_ulp);
        CHECK(E.st.steps == 1 && scalar_bytes_equal(E.st.t_end, ep.t_end),
              "not one accepted KDK step: steps=%lld t=%.17g stop=%s",
              E.st.steps, E.st.t_end, E.st.stop_reason);
        CHECK(E.st.cohesive_material_formulation_selected,
              "material route was not selected");
        CHECK(E.st.cohesive_tensile_selected &&
              E.st.cohesive_tensile_material_ledger_selected,
              "tensile selector/ledger echoes not armed");
        CHECK(std::isfinite(E.st.cohesive_tensile_potential_initial) &&
              E.st.cohesive_tensile_potential_initial > 0.0,
              "E_AS(0) not positive: %.17g",
              E.st.cohesive_tensile_potential_initial);
        CHECK(std::isfinite(E.st.cohesive_tensile_potential_final) &&
              E.st.cohesive_tensile_potential_final > 0.0 &&
              std::isfinite(E.st.cohesive_tensile_potential_max) &&
              E.st.cohesive_tensile_potential_max >=
                  E.st.cohesive_tensile_potential_final,
              "E_AS receipts malformed final=%.17g max=%.17g",
              E.st.cohesive_tensile_potential_final,
              E.st.cohesive_tensile_potential_max);
        CHECK(std::isfinite(E.st.cohesive_tensile_work_total) &&
              std::isfinite(E.st.cohesive_tensile_resid_final) &&
              std::isfinite(E.st.cohesive_tensile_resid_max),
              "ledger work/residual receipts malformed");
        CHECK(E.st.cohesive_tensile_pairs_max > 0,
              "no tensile pair ever fired");
        CHECK(!E.st.cohesive_tensile_potential_budget_exceeded &&
              E.st.cohesive_tensile_potential_budget == 1.0,
              "budget receipts malformed");
        // The term is elastic: with AV off there is NO entropy source, so
        // every particle must still carry the exactly-cold invariant.
        CHECK(E.st.cohesive_material_cold_tags_final == 16 &&
              E.st.cohesive_material_thermal_tags_final == 0 &&
              E.st.cohesive_material_subcold_tags_final == 0,
              "sigma was touched: cold=%lld thermal=%lld subcold=%lld",
              E.st.cohesive_material_cold_tags_final,
              E.st.cohesive_material_thermal_tags_final,
              E.st.cohesive_material_subcold_tags_final);
        // The sampled series carries the same ledger the receipts do.
        CHECK(!E.series.empty() &&
              std::isfinite(E.series.back().tensile_potential) &&
              E.series.back().tensile_potential > 0.0,
              "sampled tensile potential missing");
        std::printf("tensile_material arm A: E_AS0=%.17g E_ASend=%.17g "
                    "W=%.17g resid=%.17g pairs_max=%lld\n",
                    E.st.cohesive_tensile_potential_initial,
                    E.st.cohesive_tensile_potential_final,
                    E.st.cohesive_tensile_work_total,
                    E.st.cohesive_tensile_resid_final,
                    E.st.cohesive_tensile_pairs_max);
    }

    // ---- arm B: flag off — accepted, ledger fields at defaults
    {
        IDResult R = compact_cohesive_fixture(cohesive, rho_seed, m_each);
        const double M0 = sum_plain(R.p.geom.m);
        const EvoParams ep = staging_profile();
        const EvoResult E =
            evolve(R, synthetic_reference(cohesive, M0), cohesive, ep);
        CHECK(!E.st.blew_up, "flag-off staging evolve failed: %s",
              E.st.stop_reason ? E.st.stop_reason : "(null)");
        CHECK(!E.st.cohesive_tensile_selected &&
              !E.st.cohesive_tensile_material_ledger_selected &&
              E.st.cohesive_tensile_potential_initial == 0.0 &&
              E.st.cohesive_tensile_potential_final == 0.0 &&
              E.st.cohesive_tensile_potential_max == 0.0 &&
              E.st.cohesive_tensile_work_total == 0.0 &&
              E.st.cohesive_tensile_resid_max == 0.0 &&
              E.st.cohesive_tensile_pairs_max == 0 &&
              E.st.cohesive_tensile_potential_budget == 0.0 &&
              !E.st.cohesive_tensile_potential_budget_exceeded,
              "flag-off ledger fields not at defaults");
        CHECK(!E.series.empty() &&
              E.series.back().tensile_potential == 0.0,
              "flag-off sampled tensile potential nonzero");
        std::printf("tensile_material arm B: flag-off defaults OK\n");
    }

    // ---- arm C: non-cohesive EOS refusal, by name, before any step
    {
        const HybridEOS poly = make_poly(100.0, 2.0, 1.75);
        IDResult R = compact_cohesive_fixture(poly, rho_seed, m_each);
        const double M0 = sum_plain(R.p.geom.m);
        EvoParams ep = staging_profile();
        ep.cohesive_tensile = true;
        const EvoResult E =
            evolve(R, synthetic_reference(poly, M0), poly, ep);
        CHECK(E.st.blew_up && E.st.stop_reason &&
              std::strcmp(E.st.stop_reason,
                          "cohesive_tensile_requires_cohesive_eos") == 0,
              "wrong refusal: %s",
              E.st.stop_reason ? E.st.stop_reason : "(null)");
        CHECK(E.st.steps == 0, "refusal did not fire at admission");
        std::printf("tensile_material arm C: non-cohesive refusal OK\n");
    }

    // ---- arm D: invalid budget refusal, by name, before any step
    {
        IDResult R = compact_cohesive_fixture(cohesive, rho_seed, m_each);
        const double M0 = sum_plain(R.p.geom.m);
        EvoParams ep = staging_profile();
        ep.cohesive_tensile = true;
        ep.cohesive_tensile_potential_budget = 0.0;
        const EvoResult E =
            evolve(R, synthetic_reference(cohesive, M0), cohesive, ep);
        CHECK(E.st.blew_up && E.st.stop_reason &&
              std::strcmp(E.st.stop_reason,
                          "cohesive_tensile_potential_budget_invalid") == 0,
              "wrong refusal: %s",
              E.st.stop_reason ? E.st.stop_reason : "(null)");
        CHECK(E.st.steps == 0, "refusal did not fire at admission");
        std::printf("tensile_material arm D: invalid-budget refusal OK\n");
    }

    // ---- arm E: budget exceeded fail-closed gate
    {
        IDResult R = compact_cohesive_fixture(cohesive, rho_seed, m_each);
        const double M0 = sum_plain(R.p.geom.m);
        EvoParams ep = staging_profile();
        ep.cohesive_tensile = true;
        ep.cohesive_tensile_potential_budget = 1.0e-300;
        const EvoResult E =
            evolve(R, synthetic_reference(cohesive, M0), cohesive, ep);
        CHECK(E.st.blew_up && E.st.stop_reason &&
              std::strcmp(E.st.stop_reason,
                          "cohesive_tensile_potential_budget_exceeded") == 0,
              "wrong stop: %s",
              E.st.stop_reason ? E.st.stop_reason : "(null)");
        CHECK(E.st.cohesive_tensile_potential_budget_exceeded,
              "budget-exceeded flag not set");
        std::printf("tensile_material arm E: budget gate OK\n");
    }

    // ---- arm F: head-on two-particle pair — the spring work ledger sees
    // genuine relative motion with a sign-definite geometry (approaching
    // pair: the repulsive spring decelerates it, so its power on the
    // particles is negative and W_AS < 0).  The closure residual itself is
    // dominated by coefficient drift in any self-consistent fixture (that
    // is WHY it is receipted, never matched), so the ledger's sign and
    // non-vacuity are the mechanically certifiable statements here; the
    // instantaneous power formula is pinned to 2e-12 in the RHS test.
    {
        // Two-particle mass from the UNCAPPED GradH root: with nngb = 16
        // (eta^3 = 0.4776) and separation 0.3, the h root solves
        // 1 + kW(0.3/h) = pi*0.4776, i.e. kW(q) = 0.5005 -> q = 0.756,
        // h = 0.397 — and at any uncapped root D = m eta^3 / h^3
        // identically, so m = rho_target h^3 / eta^3 lands the kernel
        // density exactly on target (0.8 rho_s, the tension branch).
        IDResult R = compact_cohesive_fixture(cohesive, rho_seed,
                                              rho_seed * 0.1309);
        RelParticles& p = R.p;
        const std::size_t keep = 2;
        p.geom.x.resize(keep); p.geom.y.resize(keep); p.geom.z.resize(keep);
        p.geom.rb.resize(keep); p.geom.h.resize(keep); p.geom.m.resize(keep);
        p.geom.rho.resize(keep); p.geom.u.resize(keep);
        p.geom.Pp.resize(keep);
        p.D.resize(keep); p.Sx.resize(keep); p.Sy.resize(keep);
        p.Sz.resize(keep); p.tau.resize(keep);
        p.Omega.resize(keep); p.Wlor.resize(keep);
        p.psi.resize(keep); p.alpha.resize(keep);
        p.gpsix.resize(keep); p.gpsiy.resize(keep); p.gpsiz.resize(keep);
        p.galx.resize(keep); p.galy.resize(keep); p.galz.resize(keep);
        p.betax.resize(keep); p.betay.resize(keep); p.betaz.resize(keep);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                p.dbeta[i][j].resize(keep);
        p.geom.x[0] = 0.03125 - 0.15; p.geom.x[1] = 0.03125 + 0.15;
        p.geom.y[0] = p.geom.y[1] = -0.015625;
        p.geom.z[0] = p.geom.z[1] = 0.015625;
        for (std::size_t a = 0; a < keep; ++a)
            p.geom.rb[a] = std::sqrt(p.geom.x[a]*p.geom.x[a] +
                                     p.geom.y[a]*p.geom.y[a] +
                                     p.geom.z[a]*p.geom.z[a]);
        const double M0 = sum_plain(p.geom.m);
        EvoParams ep = staging_profile();
        ep.cohesive_tensile = true;
        ep.cohesive_tensile_potential_budget = 1.0e6;
        ep.binary_wAx = 0.01; ep.binary_wBx = -0.01;   // head-on approach
        const EvoResult E =
            evolve(R, synthetic_reference(cohesive, M0), cohesive, ep);
        CHECK(!E.st.blew_up, "head-on pair evolve failed: %s",
              E.st.stop_reason ? E.st.stop_reason : "(null)");
        CHECK(E.st.cohesive_tensile_pairs_max > 0,
              "head-on pair never fired (steps=%lld ledger=%d E0=%.17g "
              "Emax=%.17g stop=%s)",
              E.st.steps,
              (int)E.st.cohesive_tensile_material_ledger_selected,
              E.st.cohesive_tensile_potential_initial,
              E.st.cohesive_tensile_potential_max,
              E.st.stop_reason ? E.st.stop_reason : "(null)");
        CHECK(std::isfinite(E.st.cohesive_tensile_work_total) &&
              E.st.cohesive_tensile_work_total < 0.0,
              "approaching-pair spring work not negative: %.17g",
              E.st.cohesive_tensile_work_total);
        std::printf("tensile_material arm F: W_AS=%.17g (approach, <0 OK)\n",
                    E.st.cohesive_tensile_work_total);
    }

    // ---- arm G: supra-surface no-op — every particle at P > 0, the armed
    // run must produce the bitwise-identical trajectory to the unarmed run
    // (the ledger blocks read, they never write state), with zero potential
    // and zero pairs.
    {
        // Target 3 rho_s: the 16-site kernel densities spread by roughly a
        // factor two between the centre and the corners, so this keeps even
        // the least-dense particle above the zero-pressure surface.
        const double rho_hi = 3.0 * rho_s;
        CHECK(cohesive.P_cold(rho_hi) > 0.0, "supra-surface seed not P>0");
        const double m_hi = rho_hi / 30.0;
        IDResult Ron  = compact_cohesive_fixture(cohesive, rho_hi, m_hi);
        IDResult Roff = compact_cohesive_fixture(cohesive, rho_hi, m_hi);
        const double M0 = sum_plain(Ron.p.geom.m);
        EvoParams epoff = staging_profile();
        EvoParams epon  = epoff;
        epon.cohesive_tensile = true;
        const EvoResult Eoff =
            evolve(Roff, synthetic_reference(cohesive, M0), cohesive, epoff);
        const EvoResult Eon =
            evolve(Ron,  synthetic_reference(cohesive, M0), cohesive, epon);
        CHECK(!Eoff.st.blew_up && !Eon.st.blew_up,
              "supra-surface arms failed: off=%s on=%s",
              Eoff.st.stop_reason ? Eoff.st.stop_reason : "(null)",
              Eon.st.stop_reason ? Eon.st.stop_reason : "(null)");
        CHECK(Eon.st.cohesive_tensile_pairs_max == 0 &&
              Eon.st.cohesive_tensile_potential_initial == 0.0 &&
              Eon.st.cohesive_tensile_potential_max == 0.0,
              "supra-surface run fired the stabiliser");
        auto bytes_eq = [](const std::vector<double>& a,
                           const std::vector<double>& b) {
            return a.size() == b.size() &&
                   (a.empty() || std::memcmp(a.data(), b.data(),
                                             a.size()*sizeof(double)) == 0);
        };
        CHECK(bytes_eq(Ron.p.geom.x, Roff.p.geom.x) &&
              bytes_eq(Ron.p.geom.y, Roff.p.geom.y) &&
              bytes_eq(Ron.p.geom.z, Roff.p.geom.z) &&
              bytes_eq(Ron.p.Sx, Roff.p.Sx) &&
              bytes_eq(Ron.p.Sy, Roff.p.Sy) &&
              bytes_eq(Ron.p.Sz, Roff.p.Sz) &&
              bytes_eq(Ron.p.tau, Roff.p.tau),
              "armed no-op trajectory is not bitwise identical");
        std::printf("tensile_material arm G: supra-surface bitwise no-op OK\n");
    }

    std::printf("XCFC_TENSILE_MATERIAL PASS\n");
    return 0;
}
