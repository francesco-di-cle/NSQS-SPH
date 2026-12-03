#include "xcfc_combustion.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <sstream>
#include <vector>

using namespace xcfc;

#define CHECK(c, ...) do { if (!(c)) {                                      \
    std::fprintf(stderr, "CHECK FAILED %s:%d: ", __FILE__, __LINE__);       \
    std::fprintf(stderr, __VA_ARGS__); std::fprintf(stderr, "\n");          \
    std::exit(1);                                                            \
} } while (0)

namespace {

template<class T>
bool bytes_equal(const T& a, const T& b) {
    return std::memcmp(&a, &b, sizeof(T)) == 0;
}

template<class T>
bool vector_bytes_equal(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() &&
           (a.empty() || std::memcmp(a.data(), b.data(),
                                     a.size() * sizeof(T)) == 0);
}

bool close_scaled(double a, double b, double ulps = 256.0) {
    const double scale = std::max({std::fabs(a), std::fabs(b), 1.0e-300});
    return std::fabs(a - b) <=
           ulps * std::numeric_limits<double>::epsilon() * scale;
}

CombustionParticle make_particle(std::uint64_t id, unsigned char species,
                                 const HybridEOS& eos, double x,
                                 double physical_vy = 0.08) {
    CombustionParticle p;
    p.id = id; p.species = species;
    p.baryon_mass = 0.08 + 0.003 * (double)id;
    p.x = x; p.y = 0.004 * (double)id; p.z = -0.002 * (double)id;
    p.smoothing_length = 0.04;
    p.psi = 1.03; p.alpha = 0.94;
    p.betax = 0.006; p.betay = -0.004; p.betaz = 0.002;

    Prim q;
    q.rho = 1.2e-3 + 3.0e-5 * (double)id;
    q.u = eos.u_cold(q.rho) + 0.025;
    q.P = eos.P(q.rho, q.u);
    const double psi2 = p.psi * p.psi;
    q.vx = 0.015 / psi2;
    q.vy = physical_vy / psi2;
    q.vz = -0.01 / psi2;
    const double v2 = psi2 * psi2 *
        (q.vx * q.vx + q.vy * q.vy + q.vz * q.vz);
    q.W = 1.0 / std::sqrt(1.0 - v2);
    const Cons c = prim_to_cons_densitised(eos, q, p.psi);
    p.Dstar = c.D;
    p.sx = c.Sx / c.D; p.sy = c.Sy / c.D; p.sz = c.Sz / c.D;
    p.epsilon = p.alpha * (c.tau / c.D + 1.0) -
                (p.betax * p.sx + p.betay * p.sy + p.betaz * p.sz);
    p.primitive = q;
    return p;
}

CombustionConfig base_config() {
    CombustionConfig c;
    c.from_species = 0; c.to_species = 1;
    c.speed.kind = CombustionSpeedKind::ConstantLocal;
    c.speed.constant_v = 0.2;
    c.front_cfl = 0.6;
    c.require_cold_exothermic = true;
    c.min_product_pressure = 0.0;
    c.max_product_cs2 = 1.0;
    c.primitive_policy.rho_atm = 1.0e-14;
    c.primitive_policy.rho_valid_refuse = true;
    return c;
}

void set_static_thermo(CombustionParticle& p, const HybridEOS& eos,
                       double rho, double alpha = 1.0) {
    p.psi = 1.0; p.alpha = alpha;
    p.betax = p.betay = p.betaz = 0.0;
    p.y = p.z = 0.0;
    p.primitive.rho = rho;
    p.primitive.u = eos.u_cold(rho) + 0.025;
    p.primitive.P = eos.P(rho, p.primitive.u);
    p.primitive.W = 1.0;
    p.primitive.vx = p.primitive.vy = p.primitive.vz = 0.0;
    const Cons c = prim_to_cons_densitised(eos, p.primitive, p.psi);
    p.Dstar = c.D;
    p.sx = c.Sx / c.D; p.sy = c.Sy / c.D; p.sz = c.Sz / c.D;
    p.epsilon = p.alpha * (c.tau / c.D + 1.0);
}

CombustionNeighborGraph line_graph() {
    CombustionNeighborGraph g;
    g.offset = {0, 1, 3, 4};
    g.index = {1, 0, 2, 1};
    return g;
}

struct FrontRun {
    std::vector<CombustionParticle> p;
    CombustionFrontState f;
    CombustionLedger L;
};

FrontRun run_line(const HybridEOS& h, const HybridEOS& q,
                  const CombustionConfig& c, double dt = 0.02,
                  int nstep = 6, bool use_substepped = false) {
    FrontRun z;
    z.p.push_back(make_particle(10, 1, q, 0.00, 0.0));
    z.p.push_back(make_particle(11, 0, h, 0.01, 0.0));
    z.p.push_back(make_particle(12, 0, h, 0.02, 0.0));
    // Make the geometry exactly static/Minkowski for an unambiguous speed
    // receipt, then rebuild the canonical state in that metric.
    for (std::size_t a = 0; a < z.p.size(); ++a) {
        const HybridEOS& e = a == 0 ? q : h;
        Prim pr = z.p[a].primitive;
        pr.vx = pr.vy = pr.vz = 0.0; pr.W = 1.0;
        pr.P = e.P(pr.rho, pr.u);
        z.p[a].y = z.p[a].z = 0.0;
        z.p[a].psi = z.p[a].alpha = 1.0;
        z.p[a].betax = z.p[a].betay = z.p[a].betaz = 0.0;
        const Cons cc = prim_to_cons_densitised(e, pr, 1.0);
        z.p[a].Dstar = cc.D;
        z.p[a].sx = cc.Sx / cc.D; z.p[a].sy = cc.Sy / cc.D;
        z.p[a].sz = cc.Sz / cc.D;
        z.p[a].epsilon = cc.tau / cc.D + 1.0;
        z.p[a].primitive = pr;
    }
    combustion_make_front_state(z.p, c, h, q, z.f);
    const CombustionNeighborGraph g = line_graph();
    for (int k = 0; k < nstep; ++k) {
        const CombustionStepResult r = use_substepped
            ? combustion_advance_front_substepped(
                  c, h, q, dt * k, dt, g, z.p, z.f, z.L, 8)
            : combustion_advance_front(
                  c, h, q, dt * k, dt, g, z.p, z.f, z.L);
        CHECK(r.ok, "front step %d failed: %s cfl=%g", k,
              combustion_failure_string(r.failure), r.max_front_cfl);
        if (dt == 0.02) {
            if (k == 1) CHECK(z.p[1].species == 0 && z.p[2].species == 0,
                              "front arrived too early");
            if (k == 2) CHECK(z.p[1].species == 1 && z.p[2].species == 0,
                              "two-pass front did not isolate the new seed");
        }
    }
    return z;
}

} // namespace

int main() {
    const HybridEOS had = make_poly(100.0, 2.0, 1.75);
    const HybridEOS strange = make_strange_bag(135.0, 0.7, 100.0, 80.0);
    CombustionConfig cfg = base_config();

    // ---- selectable local-frame speed laws -------------------------------
    const Prim speed_state = make_particle(1, 0, had, 0.0).primitive;
    CombustionSpeedLaw constant;
    constant.kind = CombustionSpeedKind::ConstantLocal;
    constant.constant_v = 0.123;
    const auto vc = combustion_local_speed(constant, had, speed_state);
    CHECK(vc.ok && vc.local_speed == 0.123, "constant local speed");

    CombustionSpeedLaw table;
    table.kind = CombustionSpeedKind::DensityTableLocal;
    table.table_rho = {speed_state.rho / 2.0, speed_state.rho * 2.0};
    table.table_v = {0.1, 0.3};
    const auto vt = combustion_local_speed(table, had, speed_state);
    CHECK(vt.ok && std::fabs(vt.local_speed - 0.2) < 2.0e-15,
          "log-density table interpolation %.17g", vt.local_speed);

    CombustionSpeedLaw proxy;
    proxy.kind = CombustionSpeedKind::SoundSpeedFractionProxy;
    proxy.sound_speed_fraction = 0.4;
    proxy.rho_ref = speed_state.rho; proxy.rho_power = 0.0; proxy.v_cap = 0.9;
    const auto vp = combustion_local_speed(proxy, had, speed_state);
    const double vpwant = 0.4 * std::sqrt(had.cs2(speed_state.rho,
                                                  speed_state.u));
    CHECK(vp.ok && std::fabs(vp.local_speed - vpwant) < 3.0e-15,
          "state proxy speed %.17g %.17g", vp.local_speed, vpwant);
    constant.constant_v = 1.0;
    CHECK(!combustion_local_speed(constant, had, speed_state).ok,
          "superluminal speed accepted");

    // ---- cold Gibbs/enthalpy gate ----------------------------------------
    const CombustionColdAffinity aff = combustion_cold_affinity(
        had, strange, speed_state.P, speed_state.rho, speed_state.rho);
    CHECK(aff.ok && aff.affinity > 0.0,
          "expected exothermic hadron->strange cold affinity, q=%g", aff.affinity);

    // ---- conservative trial and atomic commit ----------------------------
    CombustionParticle a = make_particle(20, 0, had, 0.12);
    const CombustionParticle a0 = a;
    CombustionTrial ta;
    combustion_trial_conversion(cfg, had, strange, a, ta);
    CHECK(ta.accepted, "adiabatic trial refused: %s flags=%d/%d Pjump=%g",
          combustion_failure_string(ta.failure), ta.upstream_flags,
          ta.product_flags, ta.relative_pressure_jump);
    CHECK(ta.adiabatic_product.u - strange.u_cold(ta.adiabatic_product.rho) >
          ta.upstream.u - had.u_cold(ta.upstream.rho),
          "binding release did not appear as product heat");
    CombustionLedger La;
    CHECK(combustion_commit_conversion(ta, a, La) == CombustionFailure::None,
          "adiabatic commit failed");
    CHECK(a.species == 1 && bytes_equal(a.baryon_mass, a0.baryon_mass) &&
          bytes_equal(a.Dstar, a0.Dstar) && bytes_equal(a.x, a0.x) &&
          bytes_equal(a.y, a0.y) && bytes_equal(a.z, a0.z) &&
          bytes_equal(a.sx, a0.sx) && bytes_equal(a.sy, a0.sy) &&
          bytes_equal(a.sz, a0.sz) && bytes_equal(a.epsilon, a0.epsilon),
          "adiabatic event changed a canonical invariant");
    CHECK(La.baryon_mass_change == 0.0 && La.matter_delta_energy == 0.0 &&
          La.matter_delta_px == 0.0 && La.matter_delta_py == 0.0 &&
          La.matter_delta_pz == 0.0 && La.matter_delta_jx == 0.0 &&
          La.matter_delta_jy == 0.0 && La.matter_delta_jz == 0.0 &&
          La.radiation_energy == 0.0,
          "adiabatic event ledger not exactly zero");

    const CombustionParticle changed0 = make_particle(21, 0, had, 0.2);
    CombustionTrial tc;
    combustion_trial_conversion(cfg, had, strange, changed0, tc);
    CHECK(tc.accepted, "state-change trial setup");
    // Pass by reference.  GCC 16 MinGW otherwise lowers this 192-byte
    // by-value aggregate argument to 32-byte vmovdqa stores in main without
    // realigning the Win64 (only 16-byte guaranteed) stack.  The result is an
    // ASLR-dependent 0xc0000005 before the lambda body is entered.
    auto stale_refuses = [&](CombustionParticle& changed,
                             const char* field) {
        CombustionLedger Lc;
        const CombustionFailure f = combustion_commit_conversion(tc, changed, Lc);
        CHECK(f == CombustionFailure::StateChangedBeforeCommit &&
              changed.species == 0 && Lc.accepted == 0 && Lc.rejected == 1,
              "stale %s trial did not fail atomically: %s", field,
              combustion_failure_string(f));
    };
    auto bump = [](double& x) {
        x = std::nextafter(x, std::numeric_limits<double>::infinity());
    };
    {
        CombustionParticle p = changed0; bump(p.epsilon);
        stale_refuses(p, "epsilon");
    }
    {
        CombustionParticle p = changed0; bump(p.x); stale_refuses(p, "x");
        p = changed0; bump(p.y); stale_refuses(p, "y");
        p = changed0; bump(p.z); stale_refuses(p, "z");
        p = changed0; bump(p.smoothing_length);
        stale_refuses(p, "smoothing_length");
    }
    {
        CombustionParticle p = changed0; bump(p.psi);
        stale_refuses(p, "psi");
        p = changed0; bump(p.alpha); stale_refuses(p, "alpha");
        p = changed0; bump(p.betax); stale_refuses(p, "betax");
        p = changed0; bump(p.betay); stale_refuses(p, "betay");
        p = changed0; bump(p.betaz); stale_refuses(p, "betaz");
    }
    {
        CombustionParticle p = changed0; bump(p.primitive.rho);
        stale_refuses(p, "primitive.rho");
        p = changed0; bump(p.primitive.u); stale_refuses(p, "primitive.u");
        p = changed0; bump(p.primitive.P); stale_refuses(p, "primitive.P");
        p = changed0; bump(p.primitive.W); stale_refuses(p, "primitive.W");
        p = changed0; bump(p.primitive.vx); stale_refuses(p, "primitive.vx");
        p = changed0; bump(p.primitive.vy); stale_refuses(p, "primitive.vy");
        p = changed0; bump(p.primitive.vz); stale_refuses(p, "primitive.vz");
    }

    // ---- optional covariant prompt-radiation leg -------------------------
    CombustionConfig radcfg = cfg;
    radcfg.radiated_binding_fraction = 0.10;
    CombustionParticle rad = make_particle(30, 0, had, 0.17, 0.12);
    const CombustionParticle rad0 = rad;
    const double mrad0 = rad.baryon_mass;
    CombustionTrial tr;
    combustion_trial_conversion(radcfg, had, strange, rad, tr);
    CHECK(tr.accepted, "radiative trial refused: %s q=%g qrad=%g uth=%g",
          combustion_failure_string(tr.failure), tr.cold_affinity,
          tr.radiated_comoving_per_baryon_mass,
          tr.adiabatic_product.u - strange.u_cold(tr.adiabatic_product.rho));
    CombustionLedger Lr;
    CHECK(combustion_commit_conversion(tr, rad, Lr) == CombustionFailure::None,
          "radiative commit");
    CHECK(bytes_equal(rad.baryon_mass, mrad0), "radiation changed baryon mass");

    // Reconstruct the emitted four-momentum independently from
    // m*q*(-u_t,u_i), using the pre-commit metric and the adiabatic product
    // four-velocity.  This is deliberately not ledger = -matter.
    const double psi2r = rad0.psi * rad0.psi;
    const double psi4r = psi2r * psi2r;
    const double urx = tr.adiabatic_product.W * psi4r *
                       tr.adiabatic_product.vx;
    const double ury = tr.adiabatic_product.W * psi4r *
                       tr.adiabatic_product.vy;
    const double urz = tr.adiabatic_product.W * psi4r *
                       tr.adiabatic_product.vz;
    const double minus_ut = rad0.alpha * tr.adiabatic_product.W -
        (rad0.betax * urx + rad0.betay * ury + rad0.betaz * urz);
    const double mq = mrad0 * tr.radiated_comoving_per_baryon_mass;
    const double Er = mq * minus_ut;
    const double Prx = mq * urx, Pry = mq * ury, Prz = mq * urz;
    const double Jrx = rad0.y * Prz - rad0.z * Pry;
    const double Jry = rad0.z * Prx - rad0.x * Prz;
    const double Jrz = rad0.x * Pry - rad0.y * Prx;
    CHECK(close_scaled(Lr.radiation_energy, Er) &&
          close_scaled(Lr.radiation_px, Prx) &&
          close_scaled(Lr.radiation_py, Pry) &&
          close_scaled(Lr.radiation_pz, Prz) &&
          close_scaled(Lr.radiation_jx, Jrx) &&
          close_scaled(Lr.radiation_jy, Jry) &&
          close_scaled(Lr.radiation_jz, Jrz) &&
          close_scaled(Lr.matter_delta_energy, -Er) &&
          close_scaled(Lr.matter_delta_px, -Prx) &&
          close_scaled(Lr.matter_delta_py, -Pry) &&
          close_scaled(Lr.matter_delta_pz, -Prz),
          "radiation is not m*q*(-u_t,u_i) with x cross P");
    CHECK(Lr.radiation_energy > 0.0 &&
          Lr.matter_delta_energy + Lr.radiation_energy == 0.0 &&
          Lr.matter_delta_px + Lr.radiation_px == 0.0 &&
          Lr.matter_delta_py + Lr.radiation_py == 0.0 &&
          Lr.matter_delta_pz + Lr.radiation_pz == 0.0 &&
          Lr.matter_delta_jx + Lr.radiation_jx == 0.0 &&
          Lr.matter_delta_jy + Lr.radiation_jy == 0.0 &&
          Lr.matter_delta_jz + Lr.radiation_jz == 0.0,
          "radiation E/P/J ledger did not close exactly");

    // An independently rerun translated event must obey
    // J' = J - a cross P when x' = x - a.
    const double ax = 1.7, ay = -0.8, az = 0.35;
    CombustionParticle shifted = rad0;
    shifted.x -= ax; shifted.y -= ay; shifted.z -= az;
    CombustionTrial trs;
    combustion_trial_conversion(radcfg, had, strange, shifted, trs);
    CHECK(trs.accepted, "translated radiative trial refused");
    CombustionLedger Ls;
    CHECK(combustion_commit_conversion(trs, shifted, Ls) ==
          CombustionFailure::None, "translated radiative commit");
    const double acPx = ay * Lr.radiation_pz - az * Lr.radiation_py;
    const double acPy = az * Lr.radiation_px - ax * Lr.radiation_pz;
    const double acPz = ax * Lr.radiation_py - ay * Lr.radiation_px;
    CHECK(close_scaled(Ls.radiation_energy, Lr.radiation_energy) &&
          close_scaled(Ls.radiation_px, Lr.radiation_px) &&
          close_scaled(Ls.radiation_py, Lr.radiation_py) &&
          close_scaled(Ls.radiation_pz, Lr.radiation_pz) &&
          close_scaled(Ls.radiation_jx, Lr.radiation_jx - acPx) &&
          close_scaled(Ls.radiation_jy, Lr.radiation_jy - acPy) &&
          close_scaled(Ls.radiation_jz, Lr.radiation_jz - acPz),
          "radiation translation law J'=J-a cross P failed");

    HybridEOS wrong_ref = make_strange_bag(135.0, 0.7, 100.0, 80.0, 930.0);
    CombustionTrial tw;
    combustion_trial_conversion(
        cfg, had, wrong_ref, make_particle(31, 0, had, 0.0), tw);
    CHECK(!tw.accepted && tw.failure ==
          CombustionFailure::BaryonReferenceMismatch,
          "different m_ref did not fail closed");

    CombustionConfig reverse = cfg;
    CombustionParticle qr = make_particle(32, 0, strange, 0.0);
    // Supply enough pre-existing heat that the hadronic product is a valid
    // primitive.  The refusal must then come from the cold Gibbs affinity,
    // rather than from the earlier (also correct) sub-cold gate.
    qr.primitive.u += 0.35;
    qr.primitive.P = strange.P(qr.primitive.rho, qr.primitive.u);
    {
        const Cons cc = prim_to_cons_densitised(strange, qr.primitive, qr.psi);
        qr.Dstar = cc.D;
        qr.sx = cc.Sx / cc.D; qr.sy = cc.Sy / cc.D; qr.sz = cc.Sz / cc.D;
        qr.epsilon = qr.alpha * (cc.tau / cc.D + 1.0) -
            (qr.betax * qr.sx + qr.betay * qr.sy + qr.betaz * qr.sz);
    }
    CombustionTrial te;
    combustion_trial_conversion(reverse, strange, had, qr, te);
    CHECK(!te.accepted && te.failure == CombustionFailure::Endothermic,
          "reverse endothermic reaction accepted: %s",
          combustion_failure_string(te.failure));

    // ---- local-inertial front geometry: translation/rotation/SR ----------
    CombustionParticle gu = make_particle(40, 0, had, 0.3, 0.0);
    CombustionParticle gb = make_particle(41, 1, strange, 0.1, 0.0);
    gu.psi = gb.psi = 1.0;
    gu.primitive.vx = 0.3; gu.primitive.vy = gu.primitive.vz = 0.0;
    gu.primitive.W = 1.0 / std::sqrt(1.0 - 0.09);
    gb.primitive.vx = gu.primitive.vx; gb.primitive.vy = gb.primitive.vz = 0.0;
    gb.primitive.W = gu.primitive.W;
    gu.y = gu.z = gb.y = gb.z = 0.0;
    const double vf = 0.2;
    const auto eg = combustion_edge_geometry(gu, gb, vf);
    const double L = gu.x - gb.x;
    const double want_len = gu.primitive.W * L;
    const double want_gap = want_len * (1.0 + vf * 0.3);
    CHECK(eg.ok && std::fabs(eg.rest_length - want_len) < 3.0e-15 &&
          std::fabs(eg.rest_gap - want_gap) < 3.0e-15,
          "SR front geometry %g/%g %g/%g", eg.rest_length, want_len,
          eg.rest_gap, want_gap);

    CombustionParticle ru = gu, rb = gb;
    // Rotate by +pi/2 around z and translate.  Rotate the fluid velocity too.
    ru.x = -gu.y + 7.0; ru.y = gu.x - 3.0; ru.z = gu.z + 2.0;
    rb.x = -gb.y + 7.0; rb.y = gb.x - 3.0; rb.z = gb.z + 2.0;
    ru.primitive.vx = -gu.primitive.vy; ru.primitive.vy = gu.primitive.vx;
    rb.primitive.vx = -gb.primitive.vy; rb.primitive.vy = gb.primitive.vx;
    const auto er = combustion_edge_geometry(ru, rb, vf);
    CHECK(er.ok && std::fabs(er.rest_length - eg.rest_length) < 2.0e-14 &&
          std::fabs(er.rest_gap - eg.rest_gap) < 2.0e-14,
          "front geometry changed under rigid rotation/translation");

    // ---- graph front, two-pass causality, restart and determinism ---------
    const FrontRun f1 = run_line(had, strange, cfg);
    CHECK(f1.p[0].species == 1 && f1.p[1].species == 1 &&
          f1.p[2].species == 1 && f1.L.accepted == 2 &&
          f1.L.baryon_mass_change == 0.0 &&
          f1.L.matter_delta_energy == 0.0 && f1.L.matter_delta_jz == 0.0,
          "line front final state/ledger");
    CHECK(std::fabs(f1.f.ignition_coordinate_time[1] - 0.05) < 2.0e-15 &&
          std::fabs(f1.f.ignition_coordinate_time[2] - 0.10) < 3.0e-15,
          "front timestamps do not deliver v=0.2: %.17g %.17g",
          f1.f.ignition_coordinate_time[1],
          f1.f.ignition_coordinate_time[2]);
    const FrontRun fine = run_line(had, strange, cfg, 0.01, 11);
    CHECK(std::fabs(fine.f.ignition_coordinate_time[1] - 0.05) < 2.0e-15 &&
          std::fabs(fine.f.ignition_coordinate_time[2] - 0.10) < 3.0e-15,
          "front speed changed under dt refinement: %.17g %.17g",
          fine.f.ignition_coordinate_time[1],
          fine.f.ignition_coordinate_time[2]);

    // A new seed's fractional-step credit is frozen at the event.  Change the
    // target from v_front=0.1, alpha=1 to v_front=0.4, alpha=0.5 before the
    // next call.  Only the new interval may use the new rate; recomputing the
    // elapsed 0.01 from the new state would produce 0.007 instead of 0.008.
    CombustionConfig variable = cfg;
    variable.speed.kind = CombustionSpeedKind::DensityTableLocal;
    const double rho_lo = 1.0e-3, rho_mid = 2.0e-3, rho_hi = 4.0e-3;
    variable.speed.table_rho = {rho_lo, rho_mid, rho_hi};
    variable.speed.table_v = {0.1, 0.2, 0.4};
    std::vector<CombustionParticle> pv;
    pv.push_back(make_particle(60, 1, strange, 0.00, 0.0));
    pv.push_back(make_particle(61, 0, had,     0.01, 0.0));
    pv.push_back(make_particle(62, 0, had,     0.02, 0.0));
    set_static_thermo(pv[0], strange,
                      std::max(2.0e-3, 1.1 * strange.surface_rho()));
    set_static_thermo(pv[1], had, rho_mid);
    set_static_thermo(pv[2], had, rho_lo);
    CombustionFrontState fv;
    combustion_make_front_state(pv, variable, had, strange, fv);
    CombustionLedger Lv;
    for (int k = 0; k < 3; ++k) {
        const CombustionStepResult rr = combustion_advance_front(
            variable, had, strange, 0.02 * k, 0.02, line_graph(), pv, fv, Lv);
        CHECK(rr.ok, "variable front setup step %d: %s", k,
              combustion_failure_string(rr.failure));
    }
    CHECK(pv[1].species == 1 && pv[2].species == 0 &&
          close_scaled(fv.ignition_coordinate_time[1], 0.05) &&
          close_scaled(fv.remaining_rest_distance[2], 0.009),
          "event-step credit was not stored with old state: t=%g rem=%g",
          fv.ignition_coordinate_time[1], fv.remaining_rest_distance[2]);
    set_static_thermo(pv[2], had, rho_hi, 0.5);
    const CombustionStepResult vr = combustion_advance_front(
        variable, had, strange, 0.06, 0.005, line_graph(), pv, fv, Lv);
    CHECK(vr.ok && pv[2].species == 0 &&
          close_scaled(fv.remaining_rest_distance[2], 0.008),
          "front recomputed historical speed/metric credit: rem=%.17g",
          fv.remaining_rest_distance[2]);

    // If the leftover piece would reach a second particle, strict two-pass
    // state cannot represent the next event segment.  Refuse the whole step
    // instead of clamping away the overrun.
    CombustionConfig overcfg = cfg;
    overcfg.front_cfl = 1.0;
    std::vector<CombustionParticle> po;
    po.push_back(make_particle(70, 1, strange, 0.000, 0.0));
    po.push_back(make_particle(71, 0, had,     0.010, 0.0));
    po.push_back(make_particle(72, 0, had,     0.012, 0.0));
    set_static_thermo(po[0], strange,
                      std::max(2.0e-3, 1.1 * strange.surface_rho()));
    set_static_thermo(po[1], had, rho_mid);
    set_static_thermo(po[2], had, rho_mid);
    CombustionFrontState fo;
    combustion_make_front_state(po, overcfg, had, strange, fo);
    CombustionLedger Lo;
    for (int k = 0; k < 2; ++k) {
        const CombustionStepResult rr = combustion_advance_front(
            overcfg, had, strange, 0.02 * k, 0.02, line_graph(), po, fo, Lo);
        CHECK(rr.ok, "overrun setup step %d", k);
    }
    const std::vector<CombustionParticle> po0 = po;
    const CombustionFrontState fo0 = fo;
    const CombustionLedger Lo0 = Lo;
    const CombustionStepResult over = combustion_advance_front(
        overcfg, had, strange, 0.04, 0.02, line_graph(), po, fo, Lo);
    CHECK(!over.ok && over.failure == CombustionFailure::FrontEventOverrun &&
          over.recommended_substeps >= 2 &&
          vector_bytes_equal(fo.species, fo0.species) &&
          vector_bytes_equal(fo.remaining_rest_distance,
                             fo0.remaining_rest_distance) &&
          po[1].species == po0[1].species &&
          combustion_ledger_fingerprint(Lo) ==
              combustion_ledger_fingerprint(Lo0),
          "front event overrun did not fail atomically: %s",
          combustion_failure_string(over.failure));

    // The substepped driver turns the same overrun refusal into refinement:
    // the second arrival is represented on its own sub-piece.  The front
    // reaches particle 1 at t=0.05 and travels the remaining 0.002 at v=0.2,
    // so particle 2 must ignite at t=0.06 exactly.
    const CombustionStepResult over_sub =
        combustion_advance_front_substepped(
            overcfg, had, strange, 0.04, 0.02, line_graph(), po, fo, Lo, 16);
    CHECK(over_sub.ok && over_sub.substeps_taken >= 2 &&
          po[1].species == 1 && po[2].species == 1 &&
          close_scaled(fo.ignition_coordinate_time[1], 0.05) &&
          close_scaled(fo.ignition_coordinate_time[2], 0.06),
          "substepped overrun refinement wrong: taken=%d t1=%.17g t2=%.17g",
          over_sub.substeps_taken, fo.ignition_coordinate_time[1],
          fo.ignition_coordinate_time[2]);

    const FrontRun f2 = run_line(had, strange, cfg);
    for (std::size_t k = 0; k < f1.p.size(); ++k) {
        CHECK(f1.p[k].species == f2.p[k].species &&
              bytes_equal(f1.p[k].sx, f2.p[k].sx) &&
              bytes_equal(f1.p[k].sy, f2.p[k].sy) &&
              bytes_equal(f1.p[k].sz, f2.p[k].sz) &&
              bytes_equal(f1.p[k].epsilon, f2.p[k].epsilon),
              "front replay differs at particle %zu", k);
    }
    CHECK(vector_bytes_equal(f1.f.remaining_rest_distance,
                             f2.f.remaining_rest_distance) &&
          vector_bytes_equal(f1.f.ignition_coordinate_time,
                             f2.f.ignition_coordinate_time),
          "front state replay differs");

    std::stringstream ss;
    CHECK(combustion_write_front_state(ss, f1.f).empty(),
          "front restart write");
    CombustionFrontState loaded;
    CHECK(combustion_read_front_state(ss, loaded).empty(),
          "front restart read");
    CHECK(vector_bytes_equal(loaded.id, f1.f.id) &&
          loaded.config_fingerprint == f1.f.config_fingerprint &&
          loaded.from_eos_fingerprint == f1.f.from_eos_fingerprint &&
          loaded.to_eos_fingerprint == f1.f.to_eos_fingerprint &&
          vector_bytes_equal(loaded.species, f1.f.species) &&
          vector_bytes_equal(loaded.remaining_rest_distance,
                             f1.f.remaining_rest_distance) &&
          vector_bytes_equal(loaded.edge_scale_rest, f1.f.edge_scale_rest) &&
          vector_bytes_equal(loaded.ignition_coordinate_time,
                             f1.f.ignition_coordinate_time),
          "restart state not bit-exact");

    // The production checkpoint must carry the actual hydro particles and
    // ledger; this compact stamp detects cross-wiring those records with a
    // different reaction law, EOS, or ledger state.
    const CombustionCheckpointFingerprint stamp =
        combustion_make_checkpoint_fingerprint(cfg, had, strange, f1.L);
    CHECK(combustion_validate_checkpoint_fingerprint(
              stamp, cfg, had, strange, f1.L).empty(),
          "checkpoint stamp did not validate itself");
    CombustionConfig cfg_changed = cfg;
    cfg_changed.speed.constant_v = std::nextafter(
        cfg_changed.speed.constant_v,
        std::numeric_limits<double>::infinity());
    CHECK(combustion_validate_checkpoint_fingerprint(
              stamp, cfg_changed, had, strange, f1.L) ==
              "checkpoint_config_mismatch",
          "checkpoint accepted changed front config");
    HybridEOS eos_changed = strange;
    eos_changed.Gamma_th = std::nextafter(
        eos_changed.Gamma_th, std::numeric_limits<double>::infinity());
    CHECK(combustion_validate_checkpoint_fingerprint(
              stamp, cfg, had, eos_changed, f1.L) ==
              "checkpoint_to_eos_mismatch",
          "checkpoint accepted changed EOS");
    CombustionLedger ledger_changed = f1.L;
    ledger_changed.accepted += 1;
    CHECK(combustion_validate_checkpoint_fingerprint(
              stamp, cfg, had, strange, ledger_changed) ==
              "checkpoint_ledger_mismatch",
          "checkpoint accepted changed ledger");
    std::stringstream sfp;
    CHECK(combustion_write_checkpoint_fingerprint(sfp, stamp).empty(),
          "checkpoint fingerprint write");
    CombustionCheckpointFingerprint stamp_loaded;
    CHECK(combustion_read_checkpoint_fingerprint(sfp, stamp_loaded).empty() &&
          stamp_loaded.format_version == stamp.format_version &&
          stamp_loaded.config == stamp.config &&
          stamp_loaded.from_eos == stamp.from_eos &&
          stamp_loaded.to_eos == stamp.to_eos &&
          stamp_loaded.ledger == stamp.ledger,
          "checkpoint fingerprint did not round-trip");

    // Front state itself is bound to its config/EOS and must refuse a caller
    // trying to resume it with altered parameters before changing anything.
    std::vector<CombustionParticle> bound_p = f1.p;
    CombustionFrontState bound_f = f1.f;
    CombustionLedger bound_L = f1.L;
    const CombustionStepResult bound_bad = combustion_advance_front(
        cfg_changed, had, strange, 1.0, 0.001, line_graph(),
        bound_p, bound_f, bound_L);
    CHECK(!bound_bad.ok &&
          bound_bad.failure == CombustionFailure::BadFrontState &&
          combustion_ledger_fingerprint(bound_L) ==
              combustion_ledger_fingerprint(f1.L),
          "front restart accepted a changed config");

    // CFL refusal is a whole-step preflight: no particle/front/ledger changes.
    std::vector<CombustionParticle> cp;
    cp.push_back(make_particle(50, 1, strange, 0.0, 0.0));
    cp.push_back(make_particle(51, 0, had, 0.01, 0.0));
    cp.push_back(make_particle(52, 0, had, 0.02, 0.0));
    for (CombustionParticle& x : cp) {
        x.psi = x.alpha = 1.0; x.betax = x.betay = x.betaz = 0.0;
        x.y = x.z = 0.0; x.primitive.vx = x.primitive.vy = x.primitive.vz = 0.0;
        x.primitive.W = 1.0;
    }
    CombustionFrontState cf;
    combustion_make_front_state(cp, cfg, had, strange, cf);
    const CombustionFrontState cf0 = cf;
    const std::vector<CombustionParticle> cp0 = cp;
    CombustionLedger CL;
    const CombustionStepResult cr = combustion_advance_front(
        cfg, had, strange, 0.0, 0.1, line_graph(), cp, cf, CL);
    CHECK(!cr.ok && cr.failure == CombustionFailure::FrontCfl &&
          cr.recommended_substeps >= 4 && CL.attempted == 0 &&
          vector_bytes_equal(cf.species, cf0.species) &&
          vector_bytes_equal(cf.remaining_rest_distance,
                             cf0.remaining_rest_distance),
          "front CFL did not fail atomically");
    for (std::size_t k = 0; k < cp.size(); ++k)
        CHECK(cp[k].species == cp0[k].species &&
              bytes_equal(cp[k].epsilon, cp0[k].epsilon),
              "CFL refusal changed particle %zu", k);

    // ---- substepped driver ------------------------------------------------
    // With no refusal the substepped driver IS the plain advance, bit for
    // bit: replay the certified line run through it and require identity.
    const FrontRun f3 = run_line(had, strange, cfg, 0.02, 6, true);
    for (std::size_t k = 0; k < f1.p.size(); ++k)
        CHECK(f1.p[k].species == f3.p[k].species &&
              bytes_equal(f1.p[k].sx, f3.p[k].sx) &&
              bytes_equal(f1.p[k].epsilon, f3.p[k].epsilon),
              "substepped no-refusal replay differs at particle %zu", k);
    CHECK(vector_bytes_equal(f1.f.remaining_rest_distance,
                             f3.f.remaining_rest_distance) &&
          vector_bytes_equal(f1.f.ignition_coordinate_time,
                             f3.f.ignition_coordinate_time),
          "substepped no-refusal front state differs");

    // A dt that the plain advance refuses on front CFL must be carried by
    // refinement and still deliver v=0.2 exactly on the frozen line:
    // ignitions at t=0.05 and t=0.10 as in the certified fine-dt run.
    auto make_static_line = [&](std::uint64_t id0) {
        std::vector<CombustionParticle> v;
        v.push_back(make_particle(id0, 1, strange, 0.00, 0.0));
        v.push_back(make_particle(id0 + 1, 0, had, 0.01, 0.0));
        v.push_back(make_particle(id0 + 2, 0, had, 0.02, 0.0));
        set_static_thermo(v[0], strange,
                          std::max(2.0e-3, 1.1 * strange.surface_rho()));
        set_static_thermo(v[1], had, 2.0e-3);
        set_static_thermo(v[2], had, 2.0e-3);
        return v;
    };
    std::vector<CombustionParticle> sp = make_static_line(80);
    CombustionFrontState sf;
    combustion_make_front_state(sp, cfg, had, strange, sf);
    CombustionLedger SL;
    {
        std::vector<CombustionParticle> chk = sp;
        CombustionFrontState chkf = sf;
        CombustionLedger chkL;
        const CombustionStepResult plain = combustion_advance_front(
            cfg, had, strange, 0.0, 0.1, line_graph(), chk, chkf, chkL);
        CHECK(!plain.ok && plain.failure == CombustionFailure::FrontCfl,
              "expected plain CFL refusal before substepped carry");
        // An insufficient budget must return the refusal atomically.
        const CombustionStepResult starved =
            combustion_advance_front_substepped(
                cfg, had, strange, 0.0, 0.1, line_graph(), chk, chkf,
                chkL, 3);
        CHECK(!starved.ok &&
              starved.failure == CombustionFailure::FrontCfl &&
              starved.substeps_taken == 0 &&
              vector_bytes_equal(chkf.species, sf.species) &&
              vector_bytes_equal(chkf.remaining_rest_distance,
                                 sf.remaining_rest_distance) &&
              chkL.accepted == 0,
              "starved substep budget was not an atomic refusal");
    }
    const CombustionStepResult sub = combustion_advance_front_substepped(
        cfg, had, strange, 0.0, 0.1, line_graph(), sp, sf, SL, 64);
    CHECK(sub.ok && sub.substeps_taken >= 4 && sub.converted == 2 &&
          sp[1].species == 1 && sp[2].species == 1 &&
          SL.accepted == 2 && SL.baryon_mass_change == 0.0,
          "substepped CFL carry failed: taken=%d conv=%zu",
          sub.substeps_taken, sub.converted);
    CHECK(close_scaled(sf.ignition_coordinate_time[1], 0.05) &&
          close_scaled(sf.ignition_coordinate_time[2], 0.10),
          "substepped carry does not deliver v=0.2: %.17g %.17g",
          sf.ignition_coordinate_time[1], sf.ignition_coordinate_time[2]);

    // Prompt radiation through the substepped path: converted particles lose
    // canonical energy, the ledger closes exactly, and baryon mass is
    // untouched.  On the static line e_inf = alpha*W = 1, so the epsilon
    // decrement per baryon mass equals qrad.
    CombustionConfig cfg_rad = cfg;
    cfg_rad.radiated_binding_fraction = 0.05;
    std::vector<CombustionParticle> sr = make_static_line(90);
    const double eps_before_1 = sr[1].epsilon;
    const double eps_before_2 = sr[2].epsilon;
    const CombustionParticle seed_before = sr[0];
    CombustionFrontState rf;
    combustion_make_front_state(sr, cfg_rad, had, strange, rf);
    CombustionLedger RL;
    const CombustionStepResult rsub = combustion_advance_front_substepped(
        cfg_rad, had, strange, 0.0, 0.1, line_graph(), sr, rf, RL, 64);
    CHECK(rsub.ok && rsub.converted == 2 &&
          sr[1].species == 1 && sr[2].species == 1,
          "radiating substepped run failed: %s conv=%zu",
          combustion_failure_string(rsub.failure), rsub.converted);
    CHECK(RL.matter_delta_energy < 0.0 &&
          RL.matter_delta_energy + RL.radiation_energy == 0.0 &&
          RL.matter_delta_px + RL.radiation_px == 0.0 &&
          RL.matter_delta_jz + RL.radiation_jz == 0.0 &&
          RL.baryon_mass_change == 0.0 &&
          RL.prompt_radiated_comoving > 0.0,
          "radiating substepped ledger closure: dE=%.17g close=%.17g",
          RL.matter_delta_energy,
          RL.matter_delta_energy + RL.radiation_energy);
    CHECK(sr[1].epsilon < eps_before_1 && sr[2].epsilon < eps_before_2 &&
          bytes_equal(sr[0].epsilon, seed_before.epsilon) &&
          bytes_equal(sr[0].sx, seed_before.sx),
          "radiating events did not decrement only converted particles");

    // MID-LOOP STARVATION CONTRACT: a budget exhausted after k > 0 pieces
    // returns !ok with substeps_taken == k, and those pieces ARE committed
    // (ledger, front, particles all agree); the recommendation is rescaled
    // to the caller's full interval.  All lengths/speeds are powers of two
    // so every due/overrun boundary is exact.
    CombustionConfig cfgm = cfg;
    cfgm.speed.constant_v = 0.25;
    cfgm.front_cfl = 1.0;
    std::vector<CombustionParticle> sm;
    sm.push_back(make_particle(95, 1, strange, 0.0, 0.0));
    sm.push_back(make_particle(96, 0, had, 0.5, 0.0));
    sm.push_back(make_particle(97, 0, had, 0.875, 0.0));
    sm.push_back(make_particle(98, 0, had, 0.96875, 0.0));
    set_static_thermo(sm[0], strange,
                      std::max(2.0e-3, 1.1 * strange.surface_rho()));
    set_static_thermo(sm[1], had, 2.0e-3);
    set_static_thermo(sm[2], had, 2.0e-3);
    set_static_thermo(sm[3], had, 2.0e-3);
    CombustionNeighborGraph gm;
    gm.offset = {0, 1, 3, 5, 6};
    gm.index = {1, 0, 2, 1, 3, 2};
    CombustionFrontState mf;
    combustion_make_front_state(sm, cfgm, had, strange, mf);
    CombustionLedger ML;
    const CombustionStepResult starve_mid =
        combustion_advance_front_substepped(
            cfgm, had, strange, 0.0, 4.0, gm, sm, mf, ML, 3);
    // Which preflight refuses (the credit-leg CFL fires before the overrun
    // check on this geometry) is not the contract; the partial commit is.
    CHECK(!starve_mid.ok &&
          (starve_mid.failure == CombustionFailure::FrontEventOverrun ||
           starve_mid.failure == CombustionFailure::FrontCfl) &&
          starve_mid.substeps_taken == 2 &&
          ML.accepted == 1 && sm[1].species == 1 &&
          sm[2].species == 0 && sm[3].species == 0 &&
          mf.species[1] == 1 &&
          close_scaled(mf.remaining_rest_distance[2], 0.125) &&
          starve_mid.recommended_substeps >= 4,
          "mid-loop starvation contract broken: ok=%d f=%s taken=%d "
          "acc=%llu rec=%d rem2=%.17g",
          (int)starve_mid.ok,
          combustion_failure_string(starve_mid.failure),
          starve_mid.substeps_taken,
          (unsigned long long)ML.accepted,
          starve_mid.recommended_substeps,
          mf.remaining_rest_distance[2]);
    // A successful substepped call must keep the plain-advance invariant
    // that the committed pieces' CFL never exceeds the configured limit
    // (the refused planning pass's CFL is not leaked into the aggregate).
    CHECK(sub.max_front_cfl <= cfg.front_cfl * (1.0 + 1.0e-12),
          "refused planning CFL leaked into a successful aggregate: %.17g",
          sub.max_front_cfl);

    std::printf("{\n");
    std::printf("  \"verdict\": \"PASS\",\n");
    std::printf("  \"baryon_mass_event_change\": %.17g,\n",
                La.baryon_mass_change + Lr.baryon_mass_change +
                f1.L.baryon_mass_change);
    std::printf("  \"adiabatic_dE\": %.17g,\n", La.matter_delta_energy);
    std::printf("  \"adiabatic_dJz\": %.17g,\n", La.matter_delta_jz);
    std::printf("  \"radiation_energy_closure\": %.17g,\n",
                Lr.matter_delta_energy + Lr.radiation_energy);
    std::printf("  \"radiation_Jz_closure\": %.17g,\n",
                Lr.matter_delta_jz + Lr.radiation_jz);
    std::printf("  \"radiation_four_momentum_independent\": true,\n");
    std::printf("  \"radiation_translation_law\": true,\n");
    std::printf("  \"trial_stale_guard_complete\": true,\n");
    std::printf("  \"cold_affinity_h_units\": %.17g,\n", aff.affinity);
    std::printf("  \"front_converted\": %llu,\n",
                (unsigned long long)f1.L.accepted);
    std::printf("  \"front_two_pass\": true,\n");
    std::printf("  \"front_ignition_times_dt_0p02\": [%.17g, %.17g],\n",
                f1.f.ignition_coordinate_time[1],
                f1.f.ignition_coordinate_time[2]);
    std::printf("  \"front_ignition_times_dt_0p01\": [%.17g, %.17g],\n",
                fine.f.ignition_coordinate_time[1],
                fine.f.ignition_coordinate_time[2]);
    std::printf("  \"front_restart_bit_exact\": true,\n");
    std::printf("  \"checkpoint_fingerprint_bit_exact\": true,\n");
    std::printf("  \"front_config_eos_bound\": true,\n");
    std::printf("  \"front_replay_bit_exact\": true,\n");
    std::printf("  \"front_piecewise_event_credit\": true,\n");
    std::printf("  \"front_dynamic_state_no_history_rewrite\": true,\n");
    std::printf("  \"front_event_overrun_refusal_atomic\": true,\n");
    std::printf("  \"front_cfl_refusal_atomic\": true,\n");
    std::printf("  \"front_substepped_plain_bit_identity\": true,\n");
    std::printf("  \"front_substepped_cfl_carry_times\": [%.17g, %.17g],\n",
                sf.ignition_coordinate_time[1],
                sf.ignition_coordinate_time[2]);
    std::printf("  \"front_substepped_overrun_refinement_t2\": %.17g,\n",
                fo.ignition_coordinate_time[2]);
    std::printf("  \"front_substepped_budget_refusal_atomic\": true,\n");
    std::printf("  \"front_substepped_partial_commit_honest\": true,\n");
    std::printf("  \"front_substepped_success_cfl_bounded\": true,\n");
    std::printf("  \"radiation_substepped_matter_dE\": %.17g,\n",
                RL.matter_delta_energy);
    std::printf("  \"radiation_substepped_energy_closure\": %.17g,\n",
                RL.matter_delta_energy + RL.radiation_energy);
    std::printf("  \"speed_laws\": [\"constant_local\", "
                "\"density_table_local\", \"sound_speed_fraction_proxy\"]\n");
    std::printf("}\n");
    return 0;
}
