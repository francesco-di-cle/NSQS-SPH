// =============================================================================
// xcfc_exact_j_test -- standalone desk gates for the exact material jump J.
// No grid, SPH neighbour loop, metric solve or evolution run is performed.
// =============================================================================
#include "xcfc_prim.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

using namespace xcfc;

#define CHECK(c, ...) do { if (!(c)) {                                      \
    std::fprintf(stderr, "CHECK FAILED (%s:%d): %s\n  ", __FILE__, __LINE__, #c); \
    std::fprintf(stderr, __VA_ARGS__); std::fprintf(stderr, "\n");          \
    std::exit(1);                                                            \
} } while (0)

static double psi6(double p) { const double p2 = p * p; return p2 * p2 * p2; }

static double nerr(double a, double b) {
    return std::fabs(a - b) /
           std::max(std::max(std::fabs(a), std::fabs(b)), 1.0e-2);
}

static double state_error(const Prim& a, double ea, const Prim& b, double eb) {
    double e = 0.0;
    e = std::max(e, nerr(a.rho, b.rho)); e = std::max(e, nerr(a.u, b.u));
    e = std::max(e, nerr(a.P, b.P));     e = std::max(e, nerr(a.W, b.W));
    e = std::max(e, nerr(ea, eb));
    return e;
}

struct FixedState {
    const HybridEOS* eos = nullptr;
    ExactJMetric metric;
    ExactJInvariant invariant;
    double Dstar = 0.0, sx = 0.0, sy = 0.0, sz = 0.0;
    Prim prim;
    double eps = 0.0;
};

static void make_state(const HybridEOS& eos, double rho, double u,
                       const ExactJMetric& g, FixedState& s,
                       double sx = 0.03, double sy = -0.01,
                       double sz = 0.02) {
    s.eos = &eos; s.metric = g;
    s.sx = sx; s.sy = sy; s.sz = sz;
    CHECK(exact_j_invariant(eos, rho, u, s.invariant) == ExactJStatus::Ok,
          "invariant extraction failed at rho=%.17g u=%.17g", rho, u);
    const double h = eos.h(rho, u);
    const double ss = sx * sx + sy * sy + sz * sz;
    const double W = std::sqrt(1.0 + ss / (h * h * std::pow(g.psi, 4.0)));
    s.Dstar = psi6(g.psi) * rho * W;
    s.prim.rho = rho; s.prim.u = u; s.prim.P = eos.P(rho, u); s.prim.W = W;
    const double den = h * W * std::pow(g.psi, 4.0);
    s.prim.vx = sx / den; s.prim.vy = sy / den; s.prim.vz = sz / den;
    const double B = h * W - s.prim.P / (rho * W);
    s.eps = g.alpha * B - g.betax * sx - g.betay * sy - g.betaz * sz;
}

struct CaseDef {
    std::string name;
    FixedState a;
    ExactJMetric b, c;
    bool must_cross_segment = false;
};

struct Receipt {
    int cases = 0, pp_join_cases = 0, pp_join_crossed = 0;
    double inverse_max = 0.0, transitive_max = 0.0;
    double residual_max = 0.0, bracket_max = 0.0;
    double derivative_max = 0.0;
    int worst_iters = 0;
    ExactJStats stats;
};

static void exercise(const CaseDef& tc, const ExactJPolicy& pol, Receipt& z) {
    const FixedState& a = tc.a;
    ExactJResult ab, aba, abc, ac;
    const ExactJStatus sab = exact_j_apply(*a.eos, pol, a.Dstar,
        a.sx, a.sy, a.sz, a.invariant, a.metric, tc.b, a.prim, a.eps,
        ab, &z.stats);
    CHECK(sab == ExactJStatus::Ok, "%s a->b: %s", tc.name.c_str(),
          exact_j_status_string(sab));
    const ExactJStatus saba = exact_j_apply(*a.eos, pol, a.Dstar,
        a.sx, a.sy, a.sz, a.invariant, tc.b, a.metric, ab.prim, ab.eps,
        aba, &z.stats);
    CHECK(saba == ExactJStatus::Ok, "%s b->a: %s", tc.name.c_str(),
          exact_j_status_string(saba));
    const ExactJStatus sabc = exact_j_apply(*a.eos, pol, a.Dstar,
        a.sx, a.sy, a.sz, a.invariant, tc.b, tc.c, ab.prim, ab.eps,
        abc, &z.stats);
    const ExactJStatus sac = exact_j_apply(*a.eos, pol, a.Dstar,
        a.sx, a.sy, a.sz, a.invariant, a.metric, tc.c, a.prim, a.eps,
        ac, &z.stats);
    CHECK(sabc == ExactJStatus::Ok && sac == ExactJStatus::Ok,
          "%s transitivity statuses %s/%s", tc.name.c_str(),
          exact_j_status_string(sabc), exact_j_status_string(sac));

    z.inverse_max = std::max(z.inverse_max,
                              state_error(a.prim, a.eps, aba.prim, aba.eps));
    z.transitive_max = std::max(z.transitive_max,
                                state_error(abc.prim, abc.eps, ac.prim, ac.eps));
    const ExactJResult* rr[4] = {&ab, &aba, &abc, &ac};
    for (const ExactJResult* r : rr) {
        z.residual_max = std::max(z.residual_max, r->normalized_residual);
        z.bracket_max = std::max(z.bracket_max, r->relative_bracket_width);
        z.worst_iters = std::max(z.worst_iters, r->iterations);
    }

    // Independent finite difference of the exposed analytic root derivative.
    // Join-crossing value cases deliberately skip this local differentiability
    // check; the dedicated smooth cases cover all three branch tags/EOSes.
    if (!tc.must_cross_segment) {
        ExactJRootPoint p0, pm, pp;
        CHECK(exact_j_root_point(*a.eos, a.invariant, a.Dstar, a.sx, a.sy,
                                 a.sz, tc.b, ab.prim.rho, p0) == ExactJStatus::Ok,
              "%s root hook", tc.name.c_str());
        const double dr = ab.prim.rho * 1.0e-6;
        const ExactJStatus sm = exact_j_root_point(*a.eos, a.invariant,
            a.Dstar, a.sx, a.sy, a.sz, tc.b, ab.prim.rho - dr, pm);
        const ExactJStatus sp = exact_j_root_point(*a.eos, a.invariant,
            a.Dstar, a.sx, a.sy, a.sz, tc.b, ab.prim.rho + dr, pp);
        if (sm == ExactJStatus::Ok && sp == ExactJStatus::Ok) {
            const double fd = (pp.mass_residual - pm.mass_residual) / (2.0 * dr);
            z.derivative_max = std::max(z.derivative_max,
                                        nerr(fd, p0.mass_derivative));
        }
    }
    if (tc.must_cross_segment) {
        ++z.pp_join_cases;
        if (a.eos->seg(a.prim.rho) != a.eos->seg(ab.prim.rho))
            ++z.pp_join_crossed;
    }
    ++z.cases;
}

static double endpoint_eps(const FixedState& s, const ExactJMetric& g,
                           const ExactJPolicy& p) {
    ExactJResult r;
    const ExactJStatus st = exact_j_apply(*s.eos, p, s.Dstar, s.sx, s.sy,
        s.sz, s.invariant, s.metric, g, s.prim, s.eps, r, nullptr);
    CHECK(st == ExactJStatus::Ok || st == ExactJStatus::SameMetric,
          "endpoint_eps: %s", exact_j_status_string(st));
    return r.eps;
}

int main() {
    const HybridEOS poly = make_poly(100.0, 2.0, 1.75);
    const double rho0 = 1.18494e-3;
    const HybridEOS bag = make_bag(rho0, 1.75);
    const HybridEOS pp = make_pp("SLy", 1.0, 1.75);
    const ExactJPolicy pol;

    ExactJMetric a; a.alpha = 0.82; a.psi = 1.0;
    a.betax = 0.012; a.betay = -0.007; a.betaz = 0.003;
    ExactJMetric b = a; b.alpha = 0.91; b.psi = 1.02;
    b.betax = -0.009; b.betay = 0.004; b.betaz = 0.011;
    ExactJMetric c = a; c.alpha = 0.77; c.psi = 0.985;
    c.betax = 0.005; c.betay = 0.008; c.betaz = -0.006;

    std::vector<CaseDef> cases;
    cases.reserve(23);
    auto add = [&](const char* name, const HybridEOS& e, double rho, double u,
                   const ExactJMetric& gb, const ExactJMetric& gc) {
        cases.emplace_back();
        CaseDef& tc = cases.back(); tc.name = name; tc.b = gb; tc.c = gc;
        make_state(e, rho, u, a, tc.a);
    };

    double r = 1.0e-3, uc = poly.u_cold(r);
    add("poly_thermal", poly, r, uc + 0.025, b, c);
    add("poly_cold", poly, r, uc, b, c);
    add("poly_subcold", poly, r, uc - 0.025, b, c);

    // Bag thermal/cold coverage on both sides of rho0; subcold is admissible
    // only above rho0 where u_cold>0.
    ExactJMetric bb = b, bc = c; bb.psi = 1.01; bc.psi = 1.015;
    r = 0.8 * rho0; uc = bag.u_cold(r);
    add("bag_below_thermal", bag, r, 0.02, bb, bc);
    add("bag_below_cold", bag, r, uc, bb, bc);
    r = 2.0 * rho0; uc = bag.u_cold(r);
    add("bag_above_thermal", bag, r, uc + 0.02, b, c);
    add("bag_above_cold", bag, r, uc, b, c);
    add("bag_above_subcold", bag, r, 0.5 * uc, b, c);

    r = 1.0e-3; uc = pp.u_cold(r);
    add("pp_thermal", pp, r, uc + 0.02, b, c);
    add("pp_cold", pp, r, uc, b, c);
    add("pp_subcold", pp, r, 0.8 * uc, b, c);

    // Value/inverse maps cross every piecewise-polytrope join on both the cold
    // and thermal branches.  Local derivative fits remain away from the kinks.
    for (int j = 0; j < pp.nseg - 1; ++j) {
        const double rho = 1.05 * pp.segB[j];
        ExactJMetric jb = b, jc = c; jb.psi = 1.02; jc.psi = 0.99;
        const std::string stem = "pp_join_" + std::to_string(j);
        cases.emplace_back();
        CaseDef& ccold = cases.back(); ccold.name = stem + "_cold";
        ccold.b = jb; ccold.c = jc; ccold.must_cross_segment = true;
        make_state(pp, rho, pp.u_cold(rho), a, ccold.a);
        cases.emplace_back();
        CaseDef& cthermal = cases.back(); cthermal.name = stem + "_thermal";
        cthermal.b = jb; cthermal.c = jc; cthermal.must_cross_segment = true;
        make_state(pp, rho, pp.u_cold(rho) + 0.01, a, cthermal.a);
    }

    Receipt z;
    for (const CaseDef& tc : cases) exercise(tc, pol, z);

    CHECK(z.inverse_max <= 1.0e-11, "inverse %.17g", z.inverse_max);
    CHECK(z.transitive_max <= 1.0e-11, "transitive %.17g", z.transitive_max);
    CHECK(z.residual_max <= 1.0e-13, "J1 residual %.17g", z.residual_max);
    CHECK(z.bracket_max <= 1.0e-13, "bracket %.17g", z.bracket_max);
    CHECK(z.worst_iters <= 64, "iterations %d", z.worst_iters);
    CHECK(z.pp_join_crossed == z.pp_join_cases,
          "only %d/%d join cases crossed", z.pp_join_crossed, z.pp_join_cases);
    CHECK(z.derivative_max <= 1.0e-7, "root derivative %.17g", z.derivative_max);

    // Literal same-metric early return: use a deliberately subcold primitive
    // and compare every bit of the returned primitive and eps.
    FixedState same;
    make_state(poly, 1.0e-3, 0.75 * poly.u_cold(1.0e-3), a, same);
    ExactJResult sr;
    const ExactJStatus ss = exact_j_apply(poly, pol, same.Dstar, same.sx,
        same.sy, same.sz, same.invariant, a, a, same.prim, same.eps, sr, &z.stats);
    const bool same_bit = ss == ExactJStatus::SameMetric &&
        std::memcmp(&same.prim, &sr.prim, sizeof(Prim)) == 0 &&
        std::memcmp(&same.eps, &sr.eps, sizeof(double)) == 0;
    CHECK(same_bit, "same-metric path was not bit-inert");

    // Pure lapse and contravariant-shift directions are algebraic identities.
    FixedState alg;
    make_state(poly, 1.2e-3, poly.u_cold(1.2e-3) + 0.03, a, alg,
               0.17, -0.08, 0.04);
    const double hh = poly.h(alg.prim.rho, alg.prim.u);
    const double B0 = hh * alg.prim.W - alg.prim.P / (alg.prim.rho * alg.prim.W);
    ExactJMetric al = a; al.alpha += 0.037;
    ExactJResult ar;
    CHECK(exact_j_apply(poly, pol, alg.Dstar, alg.sx, alg.sy, alg.sz,
        alg.invariant, a, al, alg.prim, alg.eps, ar, nullptr) == ExactJStatus::Ok,
        "pure-alpha jump");
    const double alpha_err = nerr(ar.delta_eps, B0 * (al.alpha - a.alpha));
    ExactJMetric be = a; be.betax += 0.021; be.betay -= 0.013; be.betaz += 0.008;
    CHECK(exact_j_apply(poly, pol, alg.Dstar, alg.sx, alg.sy, alg.sz,
        alg.invariant, a, be, alg.prim, alg.eps, ar, nullptr) == ExactJStatus::Ok,
        "pure-beta jump");
    const double beta_expected = -alg.sx * (be.betax - a.betax)
                               - alg.sy * (be.betay - a.betay)
                               - alg.sz * (be.betaz - a.betaz);
    const double beta_err = nerr(ar.delta_eps, beta_expected);
    CHECK(alpha_err <= 1.0e-11 && beta_err <= 1.0e-11,
          "algebraic identities %.17g %.17g", alpha_err, beta_err);

    // Independent differential route: centered exact-J values converge to J3.
    const double v2 = 1.0 - 1.0 / (alg.prim.W * alg.prim.W);
    const double C0 = hh * alg.prim.W * v2
                    + 3.0 * alg.prim.P / (alg.prim.rho * alg.prim.W);
    auto centered_error = [&](double step, bool coupled) {
        const double da = coupled ? 0.19 : 0.0;
        const double dlpsi = coupled ? -0.23 : 1.0;
        const double dbx = coupled ? 0.031 : 0.0;
        const double dby = coupled ? -0.017 : 0.0;
        const double dbz = coupled ? 0.009 : 0.0;
        auto set_metric = [&](double q, ExactJMetric& g) {
            g = a; g.alpha += q * da;
            g.psi *= std::exp(q * dlpsi);
            g.betax += q * dbx; g.betay += q * dby; g.betaz += q * dbz;
        };
        ExactJMetric gp, gm; set_metric(step, gp); set_metric(-step, gm);
        const double fd = (endpoint_eps(alg, gp, pol) -
                           endpoint_eps(alg, gm, pol)) / (2.0 * step);
        const double an = B0 * da - 2.0 * a.alpha * C0 * dlpsi
                        - alg.sx * dbx - alg.sy * dby - alg.sz * dbz;
        return std::fabs(fd - an);
    };
    double pe[3], ce[3];
    const double hs[3] = {2.0e-2, 1.0e-2, 5.0e-3};
    for (int i = 0; i < 3; ++i) {
        pe[i] = centered_error(hs[i], false);
        ce[i] = centered_error(hs[i], true);
    }
    const double po1 = std::log(pe[0] / pe[1]) / std::log(2.0);
    const double po2 = std::log(pe[1] / pe[2]) / std::log(2.0);
    const double co1 = std::log(ce[0] / ce[1]) / std::log(2.0);
    const double co2 = std::log(ce[1] / ce[2]) / std::log(2.0);
    CHECK(po1 >= 1.8 && po2 >= 1.8 && co1 >= 1.8 && co2 >= 1.8,
          "J3 orders psi %.6g %.6g coupled %.6g %.6g", po1, po2, co1, co2);

    // Expected fail-closed controls: bag subcold crossing u=0, and PP target
    // below the published density floor.  Neither is merged into live stats.
    ExactJMetric far = a; far.psi = 2.0;
    FixedState bs;
    make_state(bag, 2.0 * rho0, 0.5 * bag.u_cold(2.0 * rho0), a, bs);
    ExactJResult fr;
    const ExactJStatus neg = exact_j_apply(bag, pol, bs.Dstar, bs.sx, bs.sy,
        bs.sz, bs.invariant, a, far, bs.prim, bs.eps, fr, nullptr);
    CHECK(neg == ExactJStatus::NegativeInternalEnergy,
          "subcold crossing returned %s", exact_j_status_string(neg));
    const double rf = 2.0 * pp.rho_valid_min;
    FixedState pf;
    make_state(pp, rf, pp.u_cold(rf), a, pf, 0.0, 0.0, 0.0);
    const ExactJStatus dom = exact_j_apply(pp, pol, pf.Dstar, 0.0, 0.0, 0.0,
        pf.invariant, a, far, pf.prim, pf.eps, fr, nullptr);
    CHECK(dom == ExactJStatus::DensityDomain,
          "PP floor crossing returned %s", exact_j_status_string(dom));
    ExactJRootPoint below;
    CHECK(exact_j_root_point(pp, pf.invariant, pf.Dstar, 0.0, 0.0, 0.0,
        a, 0.5 * pp.rho_valid_min, below) == ExactJStatus::DensityDomain,
        "root hook extrapolated below PP floor");

    // Const recovery view must leave the supplied canonical state byte-exact.
    Cons dc = prim_to_cons_densitised(poly, alg.prim, a.psi), dc0 = dc;
    Prim view; view.W = alg.prim.W; PrimStats vst;
    const int vf = recover_densitised_view(poly, PrimPolicy(), dc, a.psi,
                                            view, &vst, nullptr);
    const bool view_const = std::memcmp(&dc, &dc0, sizeof(Cons)) == 0;
    CHECK(view_const && !(vf & (PRIM_REPAIRED | PRIM_U_ROUNDOFF |
                                PRIM_NO_CONVERGE)),
          "const recovery view flags=%s", prim_flags_string(vf));

    FILE* f = std::fopen("tests/report_xcfc_L4_exact_j.json", "w");
    CHECK(f != nullptr, "cannot open exact-J report");
    std::fprintf(f, "{\n");
    std::fprintf(f, "  \"date\": \"2026-08-02\",\n");
    std::fprintf(f, "  \"subject\": \"L4 exact branchwise material jump J -- standalone desk gates, no evolution\",\n");
    std::fprintf(f, "  \"cases\": %d,\n", z.cases);
    std::fprintf(f, "  \"branches\": {\"thermal_calls\": %lld, \"cold_calls\": %lld, \"subcold_calls\": %lld},\n",
                 z.stats.n_thermal, z.stats.n_cold, z.stats.n_subcold);
    std::fprintf(f, "  \"inverse_max_normalized\": %.17g,\n", z.inverse_max);
    std::fprintf(f, "  \"transitivity_max_normalized\": %.17g,\n", z.transitive_max);
    std::fprintf(f, "  \"J1_residual_max_normalized\": %.17g,\n", z.residual_max);
    std::fprintf(f, "  \"bracket_width_max_relative\": %.17g,\n", z.bracket_max);
    std::fprintf(f, "  \"root_iterations_worst\": %d,\n", z.worst_iters);
    std::fprintf(f, "  \"root_derivative_max_normalized\": %.17g,\n", z.derivative_max);
    std::fprintf(f, "  \"pp_join_crossings\": \"%d/%d\",\n",
                 z.pp_join_crossed, z.pp_join_cases);
    std::fprintf(f, "  \"same_metric_bit_inert\": %s,\n", same_bit ? "true" : "false");
    std::fprintf(f, "  \"pure_alpha_error_normalized\": %.17g,\n", alpha_err);
    std::fprintf(f, "  \"pure_beta_error_normalized\": %.17g,\n", beta_err);
    std::fprintf(f, "  \"J3_pure_psi_errors\": [%.17g, %.17g, %.17g],\n", pe[0], pe[1], pe[2]);
    std::fprintf(f, "  \"J3_pure_psi_orders\": [%.17g, %.17g],\n", po1, po2);
    std::fprintf(f, "  \"J3_coupled_errors\": [%.17g, %.17g, %.17g],\n", ce[0], ce[1], ce[2]);
    std::fprintf(f, "  \"J3_coupled_orders\": [%.17g, %.17g],\n", co1, co2);
    std::fprintf(f, "  \"min_target_u\": %.17g,\n", z.stats.min_target_u);
    std::fprintf(f, "  \"min_1_minus_v2_cs2\": %.17g,\n", z.stats.min_causal_margin);
    std::fprintf(f, "  \"live_failures\": {\"root\": %lld, \"branch_change\": %lld, \"negative_u\": %lld, \"density_domain\": %lld, \"noncausal\": %lld, \"lorentz_limit\": %lld},\n",
                 z.stats.n_root_failures, z.stats.n_branch_changes,
                 z.stats.n_negative_u,
                 z.stats.n_density_domain, z.stats.n_noncausal,
                 z.stats.n_lorentz_limit);
    std::fprintf(f, "  \"expected_fail_closed\": {\"subcold_crossing\": \"%s\", \"pp_floor_crossing\": \"%s\"},\n",
                 exact_j_status_string(neg), exact_j_status_string(dom));
    std::fprintf(f, "  \"const_recovery_view_bit_inert\": %s,\n",
                 view_const ? "true" : "false");
    std::fprintf(f, "  \"verdict\": \"PASS\"\n}\n");
    std::fclose(f);

    std::printf("exact-J PASS: %d cases, inverse %.3e, transitive %.3e, "
                "J1 %.3e, bracket %.3e, worst %d iterations\n",
                z.cases, z.inverse_max, z.transitive_max, z.residual_max,
                z.bracket_max, z.worst_iters);
    return 0;
}
