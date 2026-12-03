// Focused thermodynamic and primitive-recovery certification for the
// baryon-density generic strange-matter EOS in xcfc_prim.
#include "xcfc_prim.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

using namespace xcfc;

#define CHECK(c, ...) do { if (!(c)) {                                      \
    std::fprintf(stderr, "CHECK FAILED %s:%d: ", __FILE__, __LINE__);       \
    std::fprintf(stderr, __VA_ARGS__); std::fprintf(stderr, "\n");          \
    std::exit(1);                                                            \
} } while (0)

static double relerr(double a, double b) {
    return std::fabs(a - b) / std::max({std::fabs(a), std::fabs(b), 1.0e-300});
}

struct Receipt {
    double max_nB = 0.0;
    double max_first_law = 0.0;
    double max_dP = 0.0;
    double max_cs = 0.0;
    double max_roundtrip = 0.0;
    double max_exact_jump_inverse = 0.0;
    double cs_min = 1.0;
    double cs_max = 0.0;
    int roundtrip_states = 0;
    int negative_tau_states = 0;
    int exact_jump_states = 0;
};

static double direct_nB(const HybridEOS& e, double mu) {
    const StrangeBagParameters& q = e.strange;
    return (4.0 / 9.0) * q.A4_MeVfm3_per_MeV4 * mu * mu * mu
         - (2.0 / 3.0) * q.A2_MeVfm3_per_MeV2 * mu;
}

static double direct_cs2(const HybridEOS& e, double mu) {
    const StrangeBagParameters& q = e.strange;
    const double x = mu * mu;
    const double num = 2.0 * q.A4_MeVfm3_per_MeV4 * x
                     - 3.0 * q.A2_MeVfm3_per_MeV2;
    const double den = 3.0 * (2.0 * q.A4_MeVfm3_per_MeV4 * x
                            - q.A2_MeVfm3_per_MeV2);
    return num / den;
}

static void check_thermo(const HybridEOS& e, Receipt& r) {
    CHECK(e.kind == EosKind::StrangeBag, "wrong EOS kind");
    CHECK(e.cohesive() && e.P_min < 0.0, "strange EOS must declare P_min<0");
    const double rs = e.surface_rho();
    CHECK(rs == e.strange.rho_surface && rs > 0.0, "surface rho not recorded");
    CHECK(std::fabs(e.P_cold(rs)) < 2.0e-13 * e.strange.eps_surface,
          "P(surface)=%g", e.P_cold(rs));
    CHECK(relerr(e.strange_cold_eps(rs), e.strange.eps_surface) < 3.0e-14,
          "surface eps mismatch");

    // At zero pressure Gibbs energy per baryon is mu_B=3mu_q.  Consequently
    // u_surface is the physical mass defect relative to the conserved m_b.
    const double us = e.u_cold(rs);
    const double us_ref = 3.0 * e.strange.mu_surface_MeV /
                          e.strange.baryon_mass_MeV - 1.0;
    CHECK(relerr(us, us_ref) < 3.0e-13, "surface binding mismatch %g %g", us, us_ref);
    CHECK(relerr(rs * (1.0 + us), e.strange.eps_surface) < 3.0e-14,
          "eps != rho(1+u) at surface");

    static const double fac[] = {
        1.0e-6, 1.0e-3, 0.1, 0.5, 0.8, 1.0, 1.5, 3.0, 10.0, 100.0
    };
    for (double f : fac) {
        const double rho = f * rs;
        const double mu = e.strange_mu_q_MeV(rho);
        const double n_id = e.strange_nB_fm3(rho);
        const double n_mu = direct_nB(e, mu);
        r.max_nB = std::max(r.max_nB, relerr(n_id, n_mu));
        CHECK(n_mu >= 0.0 && mu >= e.strange.mu_zero_nB_MeV,
              "wrong cubic branch at rho/rs=%g", f);
        CHECK(e.P_cold(rho) >= e.P_min * (1.0 + 2.0e-14),
              "pressure below declared P_min at rho/rs=%g", f);

        const double eps = e.strange_cold_eps(rho);
        const double u = e.u_cold(rho);
        CHECK(relerr(eps, rho * (1.0 + u)) < 5.0e-14,
              "energy split mismatch at rho/rs=%g", f);
        const double h = e.h(rho, u);
        CHECK(relerr(h, 3.0 * mu / e.strange.baryon_mass_MeV) < 2.0e-12,
              "h != mu_B/m_b at rho/rs=%g: h=%.17g ref=%.17g rel=%.3e",
              f, h, 3.0 * mu / e.strange.baryon_mass_MeV,
              relerr(h, 3.0 * mu / e.strange.baryon_mass_MeV));

        const double cs = e.cs2_cold(rho);
        const double cs_ref = direct_cs2(e, mu);
        r.max_cs = std::max(r.max_cs, relerr(cs, cs_ref));
        r.cs_min = std::min(r.cs_min, cs);
        r.cs_max = std::max(r.cs_max, cs);
        CHECK(cs >= -2.0e-14 && cs <= 1.0 + 2.0e-14,
              "non-causal cs2=%g at rho/rs=%g", cs, f);

        if (f != 1.0e-6) {
            const double dh = 2.0e-6;
            const double rp = rho * (1.0 + dh), rm = rho * (1.0 - dh);
            const double du_num = (e.u_cold(rp) - e.u_cold(rm)) / (rp - rm);
            const double du_ref = e.P_cold(rho) / (rho * rho);
            // At the exact zero-pressure surface both sides vanish; neighbouring
            // points test the identity without dividing a roundoff residual by 0.
            if (f != 1.0)
                r.max_first_law = std::max(r.max_first_law,
                                            relerr(du_num, du_ref));
            const double dP_num = (e.P_cold(rp) - e.P_cold(rm)) / (rp - rm);
            r.max_dP = std::max(r.max_dP,
                                relerr(dP_num, e.dPcold_drho(rho)));
        }
    }
}

static void check_roundtrip(const HybridEOS& e, Receipt& r) {
    PrimPolicy pol;
    pol.rho_atm = e.surface_rho() * 1.0e-10;
    pol.W_max = 20.0;
    pol.tol = 2.0e-13;
    const double psi = 1.17;
    const double rho_fac[] = {1.0e-3, 0.1, 0.5, 0.8, 1.0, 2.0, 10.0};
    const double Ws[] = {1.0, 1.05, 1.4, 2.0};
    const double duth[] = {0.0, 0.03};
    for (double rf : rho_fac) for (double W : Ws) for (double du : duth) {
        Prim p;
        p.rho = rf * e.surface_rho();
        p.u = e.u_cold(p.rho) + du;
        p.P = e.P(p.rho, p.u);
        p.W = W;
        const double v = std::sqrt(1.0 - 1.0 / (W * W));
        p.vx = v / (psi * psi);
        Cons c = prim_to_cons(e, p, psi);
        if (c.tau < 0.0) ++r.negative_tau_states;
        Prim got;
        got.W = W;
        int it = 0;
        const int fl = recover(e, pol, c, psi, got, nullptr, &it);
        CHECK(!(fl & (PRIM_REPAIRED | PRIM_REFUSED | PRIM_NO_CONVERGE)),
              "round trip flags=%s rho/rs=%g W=%g du=%g",
              prim_flags_string(fl), rf, W, du);
        r.max_roundtrip = std::max(r.max_roundtrip, relerr(got.rho, p.rho));
        r.max_roundtrip = std::max(r.max_roundtrip, relerr(got.u, p.u));
        // P=0 at the sharp surface, so an ordinary relative error is undefined;
        // normalize its absolute residual by the finite surface energy density.
        const double Perr = std::fabs(got.P - p.P) / e.strange.eps_surface;
        r.max_roundtrip = std::max(r.max_roundtrip, Perr);
        r.max_roundtrip = std::max(r.max_roundtrip, relerr(got.W, p.W));
        ++r.roundtrip_states;
    }
    CHECK(r.negative_tau_states > 0,
          "test did not exercise physical negative tau from binding");
}

static double psi6(double x) {
    const double x2 = x * x;
    return x2 * x2 * x2;
}

static void check_exact_metric_jump(const HybridEOS& e, Receipt& r) {
    ExactJMetric a;
    a.alpha = 0.82; a.psi = 1.0;
    a.betax = 0.012; a.betay = -0.007; a.betaz = 0.003;
    ExactJMetric b = a;
    b.alpha = 0.91; b.psi = 1.02;
    b.betax = -0.009; b.betay = 0.004; b.betaz = 0.011;
    ExactJPolicy pol;
    const double sx = 0.03, sy = -0.01, sz = 0.02;
    const double s2 = sx * sx + sy * sy + sz * sz;
    const double rho_fac[] = {0.8, 1.0, 2.0, 10.0};
    const double duth[] = {0.0, 0.02};
    for (double rf : rho_fac) for (double du : duth) {
        Prim src;
        src.rho = rf * e.surface_rho();
        src.u = e.u_cold(src.rho) + du;
        src.P = e.P(src.rho, src.u);
        const double hs = e.h(src.rho, src.u);
        src.W = std::sqrt(1.0 + s2 / (hs * hs * std::pow(a.psi, 4.0)));
        const double den = hs * src.W * std::pow(a.psi, 4.0);
        src.vx = sx / den; src.vy = sy / den; src.vz = sz / den;
        const double Dstar = psi6(a.psi) * src.rho * src.W;
        const double Bs = hs * src.W - src.P / (src.rho * src.W);
        const double eps = a.alpha * Bs - a.betax * sx - a.betay * sy - a.betaz * sz;
        ExactJInvariant inv;
        CHECK(exact_j_invariant(e, src.rho, src.u, inv) == ExactJStatus::Ok,
              "strange exact-J invariant rejected rho/rs=%g du=%g", rf, du);
        ExactJResult ab, back;
        ExactJStatus st = exact_j_apply(e, pol, Dstar, sx, sy, sz, inv,
                                        a, b, src, eps, ab, nullptr);
        CHECK(st == ExactJStatus::Ok, "strange exact-J a->b: %s",
              exact_j_status_string(st));
        st = exact_j_apply(e, pol, Dstar, sx, sy, sz, inv,
                           b, a, ab.prim, ab.eps, back, nullptr);
        CHECK(st == ExactJStatus::Ok, "strange exact-J b->a: %s",
              exact_j_status_string(st));
        r.max_exact_jump_inverse = std::max(r.max_exact_jump_inverse,
                                             relerr(back.prim.rho, src.rho));
        r.max_exact_jump_inverse = std::max(r.max_exact_jump_inverse,
                                             relerr(back.prim.u, src.u));
        r.max_exact_jump_inverse = std::max(r.max_exact_jump_inverse,
                                             relerr(back.prim.W, src.W));
        r.max_exact_jump_inverse = std::max(r.max_exact_jump_inverse,
                                             relerr(back.eps, eps));
        ++r.exact_jump_states;
    }
}

int main() {
    // ABPR-like negative effective a2, a positive-a2 massive unpaired arm, and
    // the exact massless free-bag limit exercise all three cubic inversions.
    const HybridEOS abpr = make_strange_bag(135.0, 0.7, 100.0, 80.0);
    const HybridEOS positive = make_strange_bag(145.0, 0.75, 150.0, 0.0);
    const HybridEOS freebag = make_strange_bag(145.0, 1.0, 0.0, 0.0);
    const HybridEOS explicit_a2 = make_strange_bag_a2(
        135.0, 0.7, 100.0 * 100.0 - 4.0 * 80.0 * 80.0);

    CHECK(abpr.strange.a2_provenance == StrangeA2Provenance::DerivedFromMsAndGap,
          "derived provenance missing");
    CHECK(explicit_a2.strange.a2_provenance ==
          StrangeA2Provenance::ExplicitEffectiveA2,
          "explicit provenance missing");
    CHECK(abpr.strange.a2_MeV2 == explicit_a2.strange.a2_MeV2,
          "a2 parameterisations disagree");
    CHECK(abpr.strange.A4_MeVfm3_per_MeV4 ==
              explicit_a2.strange.A4_MeVfm3_per_MeV4 &&
          abpr.strange.A2_MeVfm3_per_MeV2 ==
              explicit_a2.strange.A2_MeVfm3_per_MeV2 &&
          abpr.strange.B_MeVfm3 == explicit_a2.strange.B_MeVfm3 &&
          abpr.strange.mu_surface_MeV == explicit_a2.strange.mu_surface_MeV &&
          abpr.strange.nB_surface_fm3 == explicit_a2.strange.nB_surface_fm3 &&
          abpr.strange.rho_surface == explicit_a2.strange.rho_surface &&
          abpr.strange.eps_surface == explicit_a2.strange.eps_surface &&
          abpr.strange.mu_zero_nB_MeV == explicit_a2.strange.mu_zero_nB_MeV,
          "derived and explicit a2 do not produce identical thermodynamics");

    Receipt r;
    check_thermo(abpr, r);
    check_thermo(positive, r);
    check_thermo(freebag, r);
    check_roundtrip(abpr, r);
    check_roundtrip(positive, r);
    check_roundtrip(freebag, r);
    check_exact_metric_jump(abpr, r);
    check_exact_metric_jump(positive, r);
    check_exact_metric_jump(freebag, r);

    CHECK(r.max_nB < 5.0e-11, "mu(rho) inversion error %g", r.max_nB);
    CHECK(r.max_first_law < 2.0e-6, "first-law error %g", r.max_first_law);
    CHECK(r.max_dP < 2.0e-6, "dP/drho error %g", r.max_dP);
    CHECK(r.max_cs < 3.0e-11, "sound-speed identity error %g", r.max_cs);
    CHECK(r.max_roundtrip < 3.0e-10, "primitive round-trip error %g",
          r.max_roundtrip);
    CHECK(r.max_exact_jump_inverse < 3.0e-10,
          "exact metric-jump inverse error %g", r.max_exact_jump_inverse);

    std::printf("{\n");
    std::printf("  \"status\": \"PASS\",\n");
    std::printf("  \"rho_definition\": \"rho = m_b n_B (conserved baryon rest-mass density)\",\n");
    std::printf("  \"energy_definition\": \"eps = rho (1 + u_cold)\",\n");
    std::printf("  \"max_mu_to_nB_relerr\": %.17g,\n", r.max_nB);
    std::printf("  \"max_first_law_relerr\": %.17g,\n", r.max_first_law);
    std::printf("  \"max_dPdrho_relerr\": %.17g,\n", r.max_dP);
    std::printf("  \"max_cs2_identity_relerr\": %.17g,\n", r.max_cs);
    std::printf("  \"cs2_range\": [%.17g, %.17g],\n", r.cs_min, r.cs_max);
    std::printf("  \"primitive_roundtrip_states\": %d,\n", r.roundtrip_states);
    std::printf("  \"negative_tau_states\": %d,\n", r.negative_tau_states);
    std::printf("  \"max_primitive_roundtrip_relerr\": %.17g,\n", r.max_roundtrip);
    std::printf("  \"exact_metric_jump_states\": %d,\n", r.exact_jump_states);
    std::printf("  \"max_exact_metric_jump_inverse_relerr\": %.17g\n",
                r.max_exact_jump_inverse);
    std::printf("}\n");
    return 0;
}
