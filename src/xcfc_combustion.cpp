#include "xcfc_combustion.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <istream>
#include <ostream>

namespace xcfc {
namespace {

static constexpr double FP_EPS = 2.22044604925031308085e-16;

static bool same_bits(double a, double b) {
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

// Monotone ordering of every finite IEEE-754 binary64 value.  This is the
// same signed-ULP contract used by the cohesive cold-seed transaction in the
// evolver; it is duplicated here so the standalone combustion module remains
// independent of xcfc_evolve.cpp.
static bool signed_binary64_ulp_distance(
        double a, double b, unsigned long long& distance) {
    static_assert(sizeof(double) == sizeof(unsigned long long),
                  "binary64 ULP receipt requires a 64-bit unsigned integer");
    if (!std::numeric_limits<double>::is_iec559 ||
        !std::isfinite(a) || !std::isfinite(b))
        return false;
    unsigned long long ia = 0, ib = 0;
    std::memcpy(&ia, &a, sizeof(a));
    std::memcpy(&ib, &b, sizeof(b));
    constexpr unsigned long long sign = 1ULL << 63;
    const unsigned long long ka = (ia & sign) ? ~ia : (ia | sign);
    const unsigned long long kb = (ib & sign) ? ~ib : (ib | sign);
    distance = ka >= kb ? ka - kb : kb - ka;
    return true;
}

static bool same_prim_bits(const Prim& a, const Prim& b) {
    return same_bits(a.rho, b.rho) && same_bits(a.u, b.u) &&
           same_bits(a.P, b.P) && same_bits(a.W, b.W) &&
           same_bits(a.vx, b.vx) && same_bits(a.vy, b.vy) &&
           same_bits(a.vz, b.vz);
}

static std::uint64_t double_bits(double x) {
    std::uint64_t u = 0;
    static_assert(sizeof(u) == sizeof(x), "binary64 required");
    std::memcpy(&u, &x, sizeof(u));
    return u;
}

static double bits_double(std::uint64_t u) {
    double x = 0.0;
    std::memcpy(&x, &u, sizeof(x));
    return x;
}

// FNV-1a over an explicitly defined little-endian byte stream.  Never hash a
// C++ object representation here: padding would make a restart dependent on
// compiler and build flags.
struct StableFingerprint {
    std::uint64_t value = UINT64_C(14695981039346656037);

    void byte(unsigned char b) {
        value ^= (std::uint64_t)b;
        value *= UINT64_C(1099511628211);
    }
    void u64(std::uint64_t x) {
        for (int k = 0; k < 8; ++k) {
            byte((unsigned char)(x & UINT64_C(0xff)));
            x >>= 8;
        }
    }
    void scalar(double x) { u64(double_bits(x)); }
    void text(const char* s) {
        while (*s) byte((unsigned char)*s++);
        byte(0);
    }
};

static void fingerprint_prim_policy(StableFingerprint& h,
                                    const PrimPolicy& p) {
    h.scalar(p.rho_atm); h.scalar(p.W_max); h.scalar(p.tol);
    h.u64((std::uint64_t)(std::int64_t)p.max_newton);
    h.u64((std::uint64_t)(std::int64_t)p.max_bisect);
    h.u64(p.floor_tau ? 1 : 0); h.u64(p.clamp_u ? 1 : 0);
    h.u64(p.warm_start ? 1 : 0);
    h.u64((std::uint64_t)(std::int64_t)p.max_widen);
    h.u64(p.rho_valid_refuse ? 1 : 0);
}

static bool finite_prim(const Prim& p) {
    return std::isfinite(p.rho) && std::isfinite(p.u) &&
           std::isfinite(p.P) && std::isfinite(p.W) &&
           std::isfinite(p.vx) && std::isfinite(p.vy) &&
           std::isfinite(p.vz) && p.rho > 0.0 && p.W >= 1.0;
}

static bool finite_particle(const CombustionParticle& p) {
    return p.species <= 1 && p.baryon_mass > 0.0 && p.Dstar > 0.0 &&
           p.psi > 0.0 && p.alpha > 0.0 && p.smoothing_length > 0.0 &&
           std::isfinite(p.baryon_mass) && std::isfinite(p.Dstar) &&
           std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z) &&
           std::isfinite(p.sx) && std::isfinite(p.sy) &&
           std::isfinite(p.sz) && std::isfinite(p.epsilon) &&
           std::isfinite(p.psi) && std::isfinite(p.alpha) &&
           std::isfinite(p.betax) && std::isfinite(p.betay) &&
           std::isfinite(p.betaz) && finite_prim(p.primitive);
}

static bool compatible_reference(const HybridEOS& e, double mb) {
    if (e.kind != EosKind::StrangeBag) return true;
    const double qmb = e.strange.baryon_mass_MeV;
    const double scale = std::max(std::fabs(qmb), std::fabs(mb));
    return std::isfinite(qmb) && std::isfinite(mb) && mb > 0.0 &&
           std::fabs(qmb - mb) <= 16.0 * FP_EPS * scale;
}

static bool speed_law_valid(const CombustionSpeedLaw& law) {
    if (law.kind == CombustionSpeedKind::ConstantLocal)
        return std::isfinite(law.constant_v) && law.constant_v >= 0.0 &&
               law.constant_v < 1.0;
    if (law.kind == CombustionSpeedKind::DensityTableLocal) {
        if (law.table_rho.empty() || law.table_rho.size() != law.table_v.size())
            return false;
        for (std::size_t i = 0; i < law.table_rho.size(); ++i) {
            if (!std::isfinite(law.table_rho[i]) || !(law.table_rho[i] > 0.0) ||
                !std::isfinite(law.table_v[i]) || law.table_v[i] < 0.0 ||
                !(law.table_v[i] < 1.0) ||
                (i && !(law.table_rho[i] > law.table_rho[i - 1])))
                return false;
        }
        return true;
    }
    if (law.kind == CombustionSpeedKind::SoundSpeedFractionProxy)
        return std::isfinite(law.sound_speed_fraction) &&
               law.sound_speed_fraction >= 0.0 &&
               std::isfinite(law.rho_ref) && law.rho_ref > 0.0 &&
               std::isfinite(law.rho_power) && std::isfinite(law.v_cap) &&
               law.v_cap >= 0.0 && law.v_cap < 1.0;
    return false;
}

static bool config_valid(const CombustionConfig& c) {
    return c.from_species <= 1 && c.to_species <= 1 &&
           c.from_species != c.to_species &&
           std::isfinite(c.baryon_reference_mass_MeV) &&
           c.baryon_reference_mass_MeV > 0.0 &&
           speed_law_valid(c.speed) &&
           std::isfinite(c.rho_ignition_min) && c.rho_ignition_min >= 0.0 &&
           std::isfinite(c.front_cfl) && c.front_cfl > 0.0 &&
           c.front_cfl <= 1.0 &&
           std::isfinite(c.min_binding_affinity) &&
           std::isfinite(c.min_product_pressure) &&
           std::isfinite(c.min_product_enthalpy) &&
           std::isfinite(c.max_product_cs2) && c.max_product_cs2 > 0.0 &&
           !std::isnan(c.max_relative_pressure_jump) &&
           c.max_relative_pressure_jump >= 0.0 &&
           std::isfinite(c.radiated_binding_fraction) &&
           c.radiated_binding_fraction >= 0.0 &&
           c.radiated_binding_fraction <= 1.0;
}

static bool flags_clean_for_reaction(int flags) {
    const int reject = PRIM_REPAIRED | PRIM_U_ROUNDOFF |
                       PRIM_NO_CONVERGE | PRIM_REFUSED;
    return (flags & reject) == 0;
}

static bool canonical_cons(const CombustionParticle& p,
                           double sx, double sy, double sz, double eps,
                           Cons& c) {
    if (!(p.Dstar > 0.0) || !(p.alpha > 0.0) ||
        !std::isfinite(sx) || !std::isfinite(sy) ||
        !std::isfinite(sz) || !std::isfinite(eps))
        return false;
    const double bs = p.betax * sx + p.betay * sy + p.betaz * sz;
    c.D = p.Dstar;
    c.Sx = p.Dstar * sx;
    c.Sy = p.Dstar * sy;
    c.Sz = p.Dstar * sz;
    c.tau = p.Dstar * ((eps + bs) / p.alpha - 1.0);
    return std::isfinite(c.Sx) && std::isfinite(c.Sy) &&
           std::isfinite(c.Sz) && std::isfinite(c.tau);
}

struct ColdRoot {
    bool ok = false;
    double rho = 0.0;
    double h = 0.0;
};

static ColdRoot cold_root(const HybridEOS& e, double pressure,
                          double hint) {
    ColdRoot r;
    if (!std::isfinite(pressure) || pressure < 0.0) return r;

    const double surface = e.surface_rho();
    if (pressure == 0.0) {
        if (surface > 0.0) {
            const double uc = e.u_cold(surface);
            const double h = 1.0 + uc;
            if (std::isfinite(h) && h > 0.0) {
                r.ok = true; r.rho = surface; r.h = h;
            }
            return r;
        }
        // A normal cold branch tends to h=1 as rho->0.  A piecewise fit with
        // a hard positive domain edge cannot represent that limit.
        if (e.rho_valid_min > 0.0) return r;
        r.ok = true; r.rho = 0.0; r.h = 1.0;
        return r;
    }

    double lo = surface > 0.0 ? surface :
                (e.rho_valid_min > 0.0 ? e.rho_valid_min : 1.0e-18);
    double plo = e.P_cold(lo);
    const double pscale = std::max(std::fabs(pressure), 1.0e-300);
    if (!std::isfinite(plo) || plo > pressure + 128.0 * FP_EPS * pscale)
        return r;

    double hi = std::max({hint, 2.0 * lo, 1.0e-12});
    double phi = e.P_cold(hi);
    for (int k = 0; k < 256 && (!std::isfinite(phi) || phi < pressure); ++k) {
        if (!std::isfinite(phi) || hi > 1.0e100) return r;
        hi *= 2.0;
        phi = e.P_cold(hi);
    }
    if (!std::isfinite(phi) || phi < pressure) return r;

    for (int k = 0; k < 180; ++k) {
        const double mid = lo + 0.5 * (hi - lo);
        const double pm = e.P_cold(mid);
        if (!std::isfinite(pm)) return r;
        if (pm < pressure) lo = mid; else hi = mid;
        if ((hi - lo) <= 4.0e-14 * std::max(mid, 1.0e-18)) break;
    }
    const double rho = lo + 0.5 * (hi - lo);
    const double uc = e.u_cold(rho);
    const double h = 1.0 + uc + pressure / rho;
    if (!std::isfinite(rho) || !(rho > 0.0) ||
        !std::isfinite(h) || !(h > 0.0))
        return r;
    r.ok = true; r.rho = rho; r.h = h;
    return r;
}

static double pressure_jump(const Prim& a, const Prim& b) {
    const double scale = std::max({std::fabs(a.P), std::fabs(b.P),
                                   1.0e-14 * std::max(a.rho, b.rho),
                                   1.0e-300});
    return std::fabs(b.P - a.P) / scale;
}

static bool admissible_product(const CombustionConfig& c,
                               const HybridEOS& eos, const Prim& p,
                               int flags, CombustionFailure& why) {
    if (!flags_clean_for_reaction(flags)) {
        why = CombustionFailure::ProductRecovery; return false;
    }
    if ((flags & PRIM_SUBCOLD) || p.u < eos.u_cold(p.rho)) {
        why = CombustionFailure::ProductSubcold; return false;
    }
    const double h = eos.h(p.rho, p.u);
    const double cs2 = eos.cs2(p.rho, p.u);
    const double scale = std::max({std::fabs(p.P), p.rho, 1.0e-300});
    if (!std::isfinite(p.P) ||
        p.P < c.min_product_pressure - 128.0 * FP_EPS * scale) {
        why = CombustionFailure::ProductPressure; return false;
    }
    if (!std::isfinite(h) || !(h > c.min_product_enthalpy)) {
        why = CombustionFailure::ProductEnthalpy; return false;
    }
    if (!valid_relativistic_cs2(cs2) ||
        cs2 > c.max_product_cs2 + 128.0 * FP_EPS) {
        why = CombustionFailure::ProductNoncausal; return false;
    }
    why = CombustionFailure::None;
    return true;
}

static std::string graph_error(const CombustionNeighborGraph& g,
                               std::size_t n) {
    if (g.offset.size() != n + 1) return "neighbor_offset_length";
    if (g.offset.empty() || g.offset[0] != 0 ||
        g.offset.back() != g.index.size())
        return "neighbor_offset_bounds";
    for (std::size_t a = 0; a < n; ++a) {
        if (g.offset[a] > g.offset[a + 1]) return "neighbor_offset_order";
        for (std::size_t k = g.offset[a]; k < g.offset[a + 1]; ++k)
            if (g.index[k] >= n || g.index[k] == a)
                return "neighbor_index_invalid";
    }
    return std::string();
}

} // anonymous namespace

const char* combustion_failure_string(CombustionFailure f) {
    switch (f) {
        case CombustionFailure::None: return "NONE";
        case CombustionFailure::BadConfiguration: return "BAD_CONFIGURATION";
        case CombustionFailure::BadParticle: return "BAD_PARTICLE";
        case CombustionFailure::WrongSpecies: return "WRONG_SPECIES";
        case CombustionFailure::BaryonReferenceMismatch: return "BARYON_REFERENCE_MISMATCH";
        case CombustionFailure::UpstreamRecovery: return "UPSTREAM_RECOVERY";
        case CombustionFailure::ProductRecovery: return "PRODUCT_RECOVERY";
        case CombustionFailure::ProductSubcold: return "PRODUCT_SUBCOLD";
        case CombustionFailure::ProductPressure: return "PRODUCT_PRESSURE";
        case CombustionFailure::ProductEnthalpy: return "PRODUCT_ENTHALPY";
        case CombustionFailure::ProductNoncausal: return "PRODUCT_NONCAUSAL";
        case CombustionFailure::ColdIsobarUnavailable: return "COLD_ISOBAR_UNAVAILABLE";
        case CombustionFailure::Endothermic: return "ENDOTHERMIC";
        case CombustionFailure::PressureJump: return "PRESSURE_JUMP";
        case CombustionFailure::RadiationOverdraw: return "RADIATION_OVERDRAW";
        case CombustionFailure::RadiationRecovery: return "RADIATION_RECOVERY";
        case CombustionFailure::StateChangedBeforeCommit: return "STATE_CHANGED_BEFORE_COMMIT";
        case CombustionFailure::BadNeighborGraph: return "BAD_NEIGHBOR_GRAPH";
        case CombustionFailure::BadFrontState: return "BAD_FRONT_STATE";
        case CombustionFailure::FrontCfl: return "FRONT_CFL";
        case CombustionFailure::FrontEventOverrun: return "FRONT_EVENT_OVERRUN";
    }
    return "UNKNOWN";
}

CombustionSpeedEvaluation combustion_local_speed(
    const CombustionSpeedLaw& law, const HybridEOS& upstream_eos,
    const Prim& upstream) {
    CombustionSpeedEvaluation r;
    if (!speed_law_valid(law) || !finite_prim(upstream)) return r;
    double v = 0.0;
    if (law.kind == CombustionSpeedKind::ConstantLocal) {
        v = law.constant_v;
    } else if (law.kind == CombustionSpeedKind::DensityTableLocal) {
        if (upstream.rho <= law.table_rho.front()) v = law.table_v.front();
        else if (upstream.rho >= law.table_rho.back()) v = law.table_v.back();
        else {
            const auto it = std::upper_bound(law.table_rho.begin(),
                                             law.table_rho.end(), upstream.rho);
            const std::size_t j = (std::size_t)(it - law.table_rho.begin());
            const double x0 = std::log(law.table_rho[j - 1]);
            const double x1 = std::log(law.table_rho[j]);
            const double w = (std::log(upstream.rho) - x0) / (x1 - x0);
            v = law.table_v[j - 1] + w * (law.table_v[j] - law.table_v[j - 1]);
        }
    } else {
        const double cs2 = upstream_eos.cs2(upstream.rho, upstream.u);
        if (!valid_relativistic_cs2(cs2))
            return r;
        const double density_factor = std::pow(upstream.rho / law.rho_ref,
                                               law.rho_power);
        if (!std::isfinite(density_factor) || density_factor < 0.0) return r;
        v = law.sound_speed_fraction * std::sqrt(cs2) *
            density_factor;
        v = std::min(v, law.v_cap);
    }
    if (!std::isfinite(v) || v < 0.0 || !(v < 1.0)) return r;
    r.ok = true;
    r.local_speed = v;
    r.failure = CombustionFailure::None;
    return r;
}

CombustionColdAffinity combustion_cold_affinity(
    const HybridEOS& from, const HybridEOS& to, double pressure,
    double rho_from_hint, double rho_to_hint) {
    CombustionColdAffinity r;
    r.pressure = pressure;
    const ColdRoot a = cold_root(from, pressure, rho_from_hint);
    const ColdRoot b = cold_root(to, pressure, rho_to_hint);
    if (!a.ok || !b.ok) return r;
    r.ok = true;
    r.rho_from = a.rho; r.rho_to = b.rho;
    r.h_from = a.h; r.h_to = b.h;
    r.affinity = a.h - b.h;
    return r;
}

CombustionEdgeGeometry combustion_edge_geometry(
    const CombustionParticle& u, const CombustionParticle& b,
    double vf) {
    CombustionEdgeGeometry r;
    if (!finite_particle(u) || !finite_particle(b) ||
        !std::isfinite(vf) || vf < 0.0 || !(vf < 1.0))
        return r;

    const double psi2 = u.psi * u.psi;
    const double lx = psi2 * (u.x - b.x);
    const double ly = psi2 * (u.y - b.y);
    const double lz = psi2 * (u.z - b.z);
    const double vx = psi2 * u.primitive.vx;
    const double vy = psi2 * u.primitive.vy;
    const double vz = psi2 * u.primitive.vz;
    const double v2 = vx * vx + vy * vy + vz * vz;
    if (!std::isfinite(v2) || v2 >= 1.0) return r;
    const double Wwant = 1.0 / std::sqrt(1.0 - v2);
    if (std::fabs(u.primitive.W - Wwant) >
        2.0e-9 * std::max(u.primitive.W, Wwant))
        return r;

    // Lorentz-transform an Eulerian-simultaneous separation into the target
    // fluid frame.  W^2/(W+1) is (W-1)/v^2 without the v->0 cancellation.
    const double dot = vx * lx + vy * ly + vz * lz;
    const double boost = u.primitive.W * u.primitive.W /
                         (u.primitive.W + 1.0);
    const double lpx = lx + boost * dot * vx;
    const double lpy = ly + boost * dot * vy;
    const double lpz = lz + boost * dot * vz;
    const double len = std::hypot(std::hypot(lpx, lpy), lpz);
    const double vdotlp = vx * lpx + vy * lpy + vz * lpz;
    const double gap = len + vf * vdotlp;
    const double tol = 128.0 * FP_EPS * std::max(len, 1.0e-300);
    if (!std::isfinite(len) || !std::isfinite(gap) || gap < -tol)
        return r;
    r.ok = true;
    r.rest_length = len;
    r.rest_gap = std::max(0.0, gap);
    return r;
}

static void combustion_trial_conversion_impl(
    const CombustionConfig& c,
    const HybridEOS& from, const HybridEOS& to,
    const CombustionParticle& p,
    const ExactJInvariant* verified_material,
    CombustionTrial& q) {
    q = CombustionTrial{};
    q.expected_id = p.id;
    q.expected_species = p.species;
    q.expected_baryon_mass = p.baryon_mass;
    q.expected_Dstar = p.Dstar;
    q.expected_x = p.x; q.expected_y = p.y; q.expected_z = p.z;
    q.expected_smoothing_length = p.smoothing_length;
    q.expected_sx = p.sx; q.expected_sy = p.sy; q.expected_sz = p.sz;
    q.expected_epsilon = p.epsilon;
    q.expected_psi = p.psi; q.expected_alpha = p.alpha;
    q.expected_betax = p.betax; q.expected_betay = p.betay;
    q.expected_betaz = p.betaz;
    q.expected_primitive = p.primitive;
    q.new_species = c.to_species;
    q.new_sx = p.sx; q.new_sy = p.sy; q.new_sz = p.sz;
    q.new_epsilon = p.epsilon;

    if (!config_valid(c)) { q.failure = CombustionFailure::BadConfiguration; return; }
    if (!finite_particle(p)) { q.failure = CombustionFailure::BadParticle; return; }
    if (p.species != c.from_species) { q.failure = CombustionFailure::WrongSpecies; return; }
    if (!compatible_reference(from, c.baryon_reference_mass_MeV) ||
        !compatible_reference(to, c.baryon_reference_mass_MeV)) {
        q.failure = CombustionFailure::BaryonReferenceMismatch; return;
    }

    Cons cons;
    if (!canonical_cons(p, p.sx, p.sy, p.sz, p.epsilon, cons)) {
        q.failure = CombustionFailure::BadParticle; return;
    }
    Prim up; up.W = p.primitive.W;
    PrimStats st0; st0.reset();
    q.upstream_flags = recover_densitised_view(
        from, c.primitive_policy, cons, p.psi, up, &st0, nullptr,
        p.psi * p.psi * p.psi * p.psi * p.psi * p.psi *
            p.baryon_mass / p.Dstar,
        p.alpha);
    bool upstream_ok = flags_clean_for_reaction(q.upstream_flags) &&
                       !(q.upstream_flags & PRIM_SUBCOLD) && finite_prim(up);
    if (!upstream_ok && verified_material && finite_prim(up) &&
        verified_material->tag == ExactJTag::Cold &&
        same_bits(verified_material->sigma, 0.0)) {
        // A material-formulation endpoint has already solved the canonical
        // state on this exact branch.  Permit only the two diagnostic inverse
        // bits that can straddle the cold curve by roundoff; repairs,
        // refusals and nonconvergence remain hard failures.
        const int hard = PRIM_REPAIRED | PRIM_NO_CONVERGE | PRIM_REFUSED;
        const int allowed = PRIM_BISECT | PRIM_SUBCOLD | PRIM_U_ROUNDOFF;
        unsigned long long ulps = 0;
        const double ucold = from.u_cold(up.rho);
        const bool roundoff_only =
            (q.upstream_flags & hard) == 0 &&
            (q.upstream_flags & ~allowed) == 0 &&
            (q.upstream_flags & (PRIM_SUBCOLD | PRIM_U_ROUNDOFF)) != 0;
        if (roundoff_only &&
            signed_binary64_ulp_distance(up.u, ucold, ulps) &&
            ulps <= 1024) {
            // Normalize only this private thermodynamic view.  The event's
            // D*, s_i and epsilon stay bit-identical, and the raw inverse flags
            // plus ULP distance remain in the trial receipt.
            up.u = ucold;
            up.P = from.P(up.rho, up.u);
            if (finite_prim(up) && std::isfinite(from.h(up.rho, up.u)) &&
                from.h(up.rho, up.u) > 0.0) {
                q.upstream_verified_cold_normalized = true;
                q.upstream_verified_cold_ulp = ulps;
                upstream_ok = true;
            }
        }
    }
    if (!upstream_ok) {
        q.failure = CombustionFailure::UpstreamRecovery; return;
    }
    q.upstream = up;

    Prim product; product.W = up.W;
    PrimStats st1; st1.reset();
    q.product_flags = recover_densitised_view(
        to, c.primitive_policy, cons, p.psi, product, &st1, nullptr,
        p.psi * p.psi * p.psi * p.psi * p.psi * p.psi *
            p.baryon_mass / p.Dstar,
        p.alpha);
    CombustionFailure admissibility = CombustionFailure::None;
    if (!admissible_product(c, to, product, q.product_flags, admissibility)) {
        q.failure = admissibility; return;
    }
    q.adiabatic_product = product;

    const bool need_affinity = c.require_cold_exothermic ||
                               c.radiated_binding_fraction > 0.0;
    const CombustionColdAffinity affinity = combustion_cold_affinity(
        from, to, up.P, up.rho, product.rho);
    if (affinity.ok) q.cold_affinity = affinity.affinity;
    if (need_affinity && !affinity.ok) {
        q.failure = CombustionFailure::ColdIsobarUnavailable; return;
    }
    if (c.require_cold_exothermic &&
        q.cold_affinity + 128.0 * FP_EPS < c.min_binding_affinity) {
        q.failure = CombustionFailure::Endothermic; return;
    }
    if (c.radiated_binding_fraction > 0.0 &&
        !(q.cold_affinity > 0.0)) {
        q.failure = CombustionFailure::Endothermic; return;
    }

    const double qrad = c.radiated_binding_fraction * q.cold_affinity;
    q.radiated_comoving_per_baryon_mass = qrad;
    q.nominal_retained_binding_per_baryon_mass = q.cold_affinity - qrad;
    Prim finalp = product;
    if (qrad > 0.0) {
        const double uth = product.u - to.u_cold(product.rho);
        const double uscale = std::max({std::fabs(product.u),
                                        std::fabs(to.u_cold(product.rho)),
                                        1.0e-300});
        if (qrad > uth + 128.0 * FP_EPS * uscale) {
            q.failure = CombustionFailure::RadiationOverdraw; return;
        }

        // Isotropic comoving emission dP^mu_rad=m*qrad*u^mu.  In canonical
        // per-baryon variables this removes qrad*u_i from s_i and
        // qrad*(alpha W-beta^i u_i) from epsilon.  Its exact opposite is booked
        // by commit(), including x cross dP_rad.
        const double psi2 = p.psi * p.psi;
        const double psi4 = psi2 * psi2;
        const double ux = product.W * psi4 * product.vx;
        const double uy = product.W * psi4 * product.vy;
        const double uz = product.W * psi4 * product.vz;
        const double e_inf = p.alpha * product.W -
            (p.betax * ux + p.betay * uy + p.betaz * uz);
        if (!std::isfinite(e_inf) || !(e_inf > 0.0)) {
            q.failure = CombustionFailure::RadiationRecovery; return;
        }
        q.new_sx = p.sx - qrad * ux;
        q.new_sy = p.sy - qrad * uy;
        q.new_sz = p.sz - qrad * uz;
        q.new_epsilon = p.epsilon - qrad * e_inf;

        Cons cooled;
        if (!canonical_cons(p, q.new_sx, q.new_sy, q.new_sz,
                            q.new_epsilon, cooled)) {
            q.failure = CombustionFailure::RadiationRecovery; return;
        }
        finalp.W = product.W;
        PrimStats st2; st2.reset();
        const int cooled_flags = recover_densitised_view(
            to, c.primitive_policy, cooled, p.psi, finalp, &st2, nullptr,
            p.psi * p.psi * p.psi * p.psi * p.psi * p.psi *
                p.baryon_mass / p.Dstar,
            p.alpha);
        q.product_flags |= cooled_flags;
        if (!admissible_product(c, to, finalp, cooled_flags, admissibility)) {
            q.failure = CombustionFailure::RadiationRecovery; return;
        }
    }

    q.final_product = finalp;
    q.actual_thermal_gain_per_baryon_mass =
        (finalp.u - to.u_cold(finalp.rho)) -
        (up.u - from.u_cold(up.rho));
    q.relative_pressure_jump = pressure_jump(up, finalp);
    if (q.relative_pressure_jump > c.max_relative_pressure_jump) {
        q.failure = CombustionFailure::PressureJump; return;
    }
    q.accepted = true;
    q.failure = CombustionFailure::None;
}

void combustion_trial_conversion(
    const CombustionConfig& c,
    const HybridEOS& from, const HybridEOS& to,
    const CombustionParticle& p, CombustionTrial& q) {
    combustion_trial_conversion_impl(c, from, to, p, nullptr, q);
}

CombustionTrial combustion_trial_conversion(
    const CombustionConfig& c,
    const HybridEOS& from, const HybridEOS& to,
    const CombustionParticle& p) {
    CombustionTrial q;
    combustion_trial_conversion_impl(c, from, to, p, nullptr, q);
    return q;
}

CombustionFailure combustion_commit_conversion(
    const CombustionTrial& q, CombustionParticle& p,
    CombustionLedger& L) {
    ++L.attempted;
    if (!q.accepted) {
        ++L.rejected;
        return q.failure;
    }
    if (p.id != q.expected_id || p.species != q.expected_species ||
        !same_bits(p.baryon_mass, q.expected_baryon_mass) ||
        !same_bits(p.Dstar, q.expected_Dstar) ||
        !same_bits(p.x, q.expected_x) ||
        !same_bits(p.y, q.expected_y) ||
        !same_bits(p.z, q.expected_z) ||
        !same_bits(p.smoothing_length, q.expected_smoothing_length) ||
        !same_bits(p.sx, q.expected_sx) ||
        !same_bits(p.sy, q.expected_sy) ||
        !same_bits(p.sz, q.expected_sz) ||
        !same_bits(p.epsilon, q.expected_epsilon) ||
        !same_bits(p.psi, q.expected_psi) ||
        !same_bits(p.alpha, q.expected_alpha) ||
        !same_bits(p.betax, q.expected_betax) ||
        !same_bits(p.betay, q.expected_betay) ||
        !same_bits(p.betaz, q.expected_betaz) ||
        !same_prim_bits(p.primitive, q.expected_primitive)) {
        ++L.rejected;
        return CombustionFailure::StateChangedBeforeCommit;
    }

    const double m = p.baryon_mass;
    const double dE = m * (q.new_epsilon - p.epsilon);
    const double dpx = m * (q.new_sx - p.sx);
    const double dpy = m * (q.new_sy - p.sy);
    const double dpz = m * (q.new_sz - p.sz);
    const double djx = p.y * dpz - p.z * dpy;
    const double djy = p.z * dpx - p.x * dpz;
    const double djz = p.x * dpy - p.y * dpx;

    // No operation below can fail.  This is the atomic commit boundary.
    p.species = q.new_species;
    p.sx = q.new_sx; p.sy = q.new_sy; p.sz = q.new_sz;
    p.epsilon = q.new_epsilon;
    p.primitive = q.final_product;

    ++L.accepted;
    L.converted_baryon_mass += m;
    // baryon_mass_change is exactly zero: m is deliberately not assigned.
    L.matter_delta_energy += dE;
    L.matter_delta_px += dpx; L.matter_delta_py += dpy;
    L.matter_delta_pz += dpz;
    L.matter_delta_jx += djx; L.matter_delta_jy += djy;
    L.matter_delta_jz += djz;
    L.radiation_energy -= dE;
    L.radiation_px -= dpx; L.radiation_py -= dpy;
    L.radiation_pz -= dpz;
    L.radiation_jx -= djx; L.radiation_jy -= djy;
    L.radiation_jz -= djz;
    L.cold_affinity_available += m * q.cold_affinity;
    L.prompt_radiated_comoving +=
        m * q.radiated_comoving_per_baryon_mass;
    L.nominal_binding_retained +=
        m * q.nominal_retained_binding_per_baryon_mass;
    L.actual_hybrid_thermal_gain +=
        m * q.actual_thermal_gain_per_baryon_mass;
    L.max_relative_pressure_jump = std::max(
        L.max_relative_pressure_jump, q.relative_pressure_jump);
    return CombustionFailure::None;
}

std::uint64_t combustion_config_fingerprint(const CombustionConfig& c) {
    StableFingerprint h;
    h.text("XCFC_COMBUSTION_CONFIG_V1");
    h.u64(c.from_species); h.u64(c.to_species);
    h.scalar(c.baryon_reference_mass_MeV);
    h.u64((std::uint64_t)c.speed.kind);
    h.scalar(c.speed.constant_v);
    h.u64((std::uint64_t)c.speed.table_rho.size());
    for (double x : c.speed.table_rho) h.scalar(x);
    h.u64((std::uint64_t)c.speed.table_v.size());
    for (double x : c.speed.table_v) h.scalar(x);
    h.scalar(c.speed.sound_speed_fraction);
    h.scalar(c.speed.rho_ref); h.scalar(c.speed.rho_power);
    h.scalar(c.speed.v_cap);
    h.scalar(c.rho_ignition_min); h.scalar(c.front_cfl);
    h.u64(c.require_cold_exothermic ? 1 : 0);
    h.scalar(c.min_binding_affinity);
    h.scalar(c.min_product_pressure);
    h.scalar(c.min_product_enthalpy);
    h.scalar(c.max_product_cs2);
    h.scalar(c.max_relative_pressure_jump);
    h.scalar(c.radiated_binding_fraction);
    fingerprint_prim_policy(h, c.primitive_policy);
    return h.value;
}

std::uint64_t combustion_eos_fingerprint(const HybridEOS& e) {
    StableFingerprint h;
    h.text("XCFC_COMBUSTION_EOS_V1");
    h.u64((std::uint64_t)e.kind);
    h.scalar(e.Gamma_th); h.scalar(e.K); h.scalar(e.Gamma);
    h.scalar(e.rho0);
    h.scalar(e.strange.B14_MeV); h.scalar(e.strange.a4);
    h.scalar(e.strange.a2_MeV2); h.scalar(e.strange.ms_MeV);
    h.scalar(e.strange.gap_MeV);
    h.scalar(e.strange.baryon_mass_MeV);
    h.u64((std::uint64_t)e.strange.a2_provenance);
    h.scalar(e.strange.A4_MeVfm3_per_MeV4);
    h.scalar(e.strange.A2_MeVfm3_per_MeV2);
    h.scalar(e.strange.B_MeVfm3);
    h.scalar(e.strange.mu_surface_MeV);
    h.scalar(e.strange.nB_surface_fm3);
    h.scalar(e.strange.rho_surface);
    h.scalar(e.strange.eps_surface);
    h.scalar(e.strange.mu_zero_nB_MeV);
    h.u64(e.bag_cohesive ? 1 : 0); h.scalar(e.bag_u_bind);
    h.u64((std::uint64_t)(std::int64_t)e.nseg);
    for (int i = 0; i < HybridEOS::MAXSEG; ++i) {
        h.scalar(e.segK[i]); h.scalar(e.segG[i]); h.scalar(e.segA[i]);
    }
    for (int i = 0; i < HybridEOS::MAXSEG - 1; ++i) h.scalar(e.segB[i]);
    h.scalar(e.rho_valid_min); h.scalar(e.P_min);
    return h.value;
}

std::uint64_t combustion_ledger_fingerprint(const CombustionLedger& L) {
    StableFingerprint h;
    h.text("XCFC_COMBUSTION_LEDGER_V1");
    h.u64(L.attempted); h.u64(L.accepted); h.u64(L.rejected);
    h.scalar(L.converted_baryon_mass); h.scalar(L.baryon_mass_change);
    h.scalar(L.matter_delta_energy);
    h.scalar(L.matter_delta_px); h.scalar(L.matter_delta_py);
    h.scalar(L.matter_delta_pz);
    h.scalar(L.matter_delta_jx); h.scalar(L.matter_delta_jy);
    h.scalar(L.matter_delta_jz);
    h.scalar(L.radiation_energy);
    h.scalar(L.radiation_px); h.scalar(L.radiation_py);
    h.scalar(L.radiation_pz);
    h.scalar(L.radiation_jx); h.scalar(L.radiation_jy);
    h.scalar(L.radiation_jz);
    h.scalar(L.cold_affinity_available);
    h.scalar(L.prompt_radiated_comoving);
    h.scalar(L.nominal_binding_retained);
    h.scalar(L.actual_hybrid_thermal_gain);
    h.scalar(L.max_relative_pressure_jump);
    return h.value;
}

CombustionCheckpointFingerprint combustion_make_checkpoint_fingerprint(
    const CombustionConfig& c,
    const HybridEOS& from, const HybridEOS& to,
    const CombustionLedger& L) {
    CombustionCheckpointFingerprint s;
    s.config = combustion_config_fingerprint(c);
    s.from_eos = combustion_eos_fingerprint(from);
    s.to_eos = combustion_eos_fingerprint(to);
    s.ledger = combustion_ledger_fingerprint(L);
    return s;
}

std::string combustion_validate_checkpoint_fingerprint(
    const CombustionCheckpointFingerprint& s,
    const CombustionConfig& c,
    const HybridEOS& from, const HybridEOS& to,
    const CombustionLedger& L) {
    if (s.format_version != CombustionCheckpointFingerprint::FORMAT_VERSION)
        return "checkpoint_fingerprint_version";
    if (s.config != combustion_config_fingerprint(c))
        return "checkpoint_config_mismatch";
    if (s.from_eos != combustion_eos_fingerprint(from))
        return "checkpoint_from_eos_mismatch";
    if (s.to_eos != combustion_eos_fingerprint(to))
        return "checkpoint_to_eos_mismatch";
    if (s.ledger != combustion_ledger_fingerprint(L))
        return "checkpoint_ledger_mismatch";
    return std::string();
}

void combustion_make_front_state(
    const std::vector<CombustionParticle>& p,
    const CombustionConfig& c,
    const HybridEOS& from, const HybridEOS& to,
    CombustionFrontState& s) {
    s = CombustionFrontState{};
    s.config_fingerprint = combustion_config_fingerprint(c);
    s.from_eos_fingerprint = combustion_eos_fingerprint(from);
    s.to_eos_fingerprint = combustion_eos_fingerprint(to);
    const double inf = std::numeric_limits<double>::infinity();
    s.id.resize(p.size()); s.species.resize(p.size());
    s.remaining_rest_distance.resize(p.size());
    s.edge_scale_rest.resize(p.size());
    s.ignition_coordinate_time.resize(p.size());
    for (std::size_t a = 0; a < p.size(); ++a) {
        s.id[a] = p[a].id;
        s.species[a] = p[a].species;
        const bool seed = p[a].species == c.to_species;
        s.remaining_rest_distance[a] = seed ? 0.0 : inf;
        s.edge_scale_rest[a] = seed ? 0.0 : inf;
        s.ignition_coordinate_time[a] = seed ? -inf : inf;
    }
}

CombustionFrontState combustion_make_front_state(
    const std::vector<CombustionParticle>& p,
    const CombustionConfig& c,
    const HybridEOS& from, const HybridEOS& to) {
    CombustionFrontState s;
    combustion_make_front_state(p, c, from, to, s);
    return s;
}

std::string combustion_validate_front_state(
    const CombustionFrontState& s,
    const std::vector<CombustionParticle>& p) {
    const std::size_t n = p.size();
    if (s.format_version != CombustionFrontState::FORMAT_VERSION)
        return "front_version";
    if (s.id.size() != n || s.species.size() != n ||
        s.remaining_rest_distance.size() != n ||
        s.edge_scale_rest.size() != n ||
        s.ignition_coordinate_time.size() != n)
        return "front_length";
    for (std::size_t a = 0; a < n; ++a) {
        if (s.id[a] != p[a].id) return "front_id_mismatch";
        if (s.species[a] != p[a].species) return "front_species_mismatch";
        const double rem = s.remaining_rest_distance[a];
        const double scale = s.edge_scale_rest[a];
        const double ti = s.ignition_coordinate_time[a];
        if (std::isnan(rem) || rem < 0.0) return "front_remaining_invalid";
        if (std::isnan(scale) || scale < 0.0) return "front_scale_invalid";
        if (std::isnan(ti)) return "front_ignition_invalid";
    }
    return std::string();
}

static CombustionStepResult combustion_advance_front_impl(
    const CombustionConfig& c,
    const HybridEOS& from, const HybridEOS& to,
    double time, double dt,
    const CombustionNeighborGraph& graph,
    std::vector<CombustionParticle>& p,
    const std::vector<ExactJInvariant>* verified_material,
    CombustionFrontState& front,
    CombustionLedger& ledger) {
    CombustionStepResult r;
    if (!config_valid(c) || !std::isfinite(time) ||
        !std::isfinite(dt) || !(dt > 0.0)) {
        r.failure = CombustionFailure::BadConfiguration; return r;
    }
    if (!compatible_reference(from, c.baryon_reference_mass_MeV) ||
        !compatible_reference(to, c.baryon_reference_mass_MeV)) {
        r.failure = CombustionFailure::BaryonReferenceMismatch; return r;
    }
    for (const CombustionParticle& q : p) if (!finite_particle(q)) {
        r.failure = CombustionFailure::BadParticle; return r;
    }
    if (!graph_error(graph, p.size()).empty()) {
        r.failure = CombustionFailure::BadNeighborGraph; return r;
    }
    if (verified_material && verified_material->size() != p.size()) {
        r.failure = CombustionFailure::BadParticle; return r;
    }
    if (!combustion_validate_front_state(front, p).empty()) {
        r.failure = CombustionFailure::BadFrontState; return r;
    }
    if (front.config_fingerprint != combustion_config_fingerprint(c) ||
        front.from_eos_fingerprint != combustion_eos_fingerprint(from) ||
        front.to_eos_fingerprint != combustion_eos_fingerprint(to)) {
        r.failure = CombustionFailure::BadFrontState; return r;
    }

    struct Plan {
        bool active = false, due = false;
        double old_remaining = 0.0, new_remaining = 0.0;
        double scale = 0.0, progress = 0.0;
        double event_fraction = 1.0;
        CombustionTrial trial;
    };
    struct SeedCredit {
        std::size_t source = 0, target = 0;
        double remaining = 0.0, scale = 0.0;
    };
    const std::size_t n = p.size();
    std::vector<Plan> plan(n);
    std::vector<SeedCredit> seed_credit;
    std::vector<unsigned char> exposed(n, 0);
    const std::vector<unsigned char> old_species = front.species;

    for (std::size_t a = 0; a < n; ++a) {
        if (old_species[a] != c.from_species ||
            p[a].primitive.rho < c.rho_ignition_min)
            continue;
        const CombustionSpeedEvaluation sv = combustion_local_speed(
            c.speed, from, p[a].primitive);
        if (!sv.ok) {
            r.failure = sv.failure; return r;
        }

        double rem = front.remaining_rest_distance[a];
        double scale = front.edge_scale_rest[a];
        bool exposed_now = false;
        for (std::size_t k = graph.offset[a]; k < graph.offset[a + 1]; ++k) {
            const std::size_t b = graph.index[k];
            if (old_species[b] != c.to_species) continue;
            const CombustionEdgeGeometry e = combustion_edge_geometry(
                p[a], p[b], sv.local_speed);
            if (!e.ok) { r.failure = CombustionFailure::BadParticle; return r; }
            exposed_now = true;
            const double offered_gap = e.rest_gap;
            if (!std::isfinite(rem) || offered_gap < rem) {
                rem = offered_gap;
                scale = e.rest_length;
            }
        }
        if (!exposed_now && !std::isfinite(rem)) continue;
        exposed[a] = 1;
        const double proper_dt = p[a].alpha * dt / p[a].primitive.W;
        const double progress = sv.local_speed * proper_dt;
        if (!std::isfinite(progress) || progress < 0.0 ||
            !std::isfinite(scale) || scale < 0.0) {
            r.failure = CombustionFailure::BadFrontState; return r;
        }
        // Coincident particles have no edge to traverse and are an immediate
        // event, not an infinite-CFL propagation step.
        const double cfl = scale > 0.0 ? progress / scale :
                           (rem == 0.0 ? 0.0 :
                            (progress > 0.0
                                ? std::numeric_limits<double>::infinity()
                                : 0.0));
        r.max_front_cfl = std::max(r.max_front_cfl, cfl);
        Plan& z = plan[a];
        z.active = true; z.old_remaining = rem; z.scale = scale;
        z.progress = progress;
        z.new_remaining = std::max(0.0, rem - progress);
        z.due = rem <= progress;
        if (z.due) {
            if (rem <= 0.0) z.event_fraction = 0.0;
            else if (progress > 0.0)
                z.event_fraction = std::max(0.0, std::min(1.0,
                                             rem / progress));
            combustion_trial_conversion_impl(
                c, from, to, p[a],
                verified_material ? &(*verified_material)[a] : nullptr,
                z.trial);
            if (z.trial.upstream_verified_cold_normalized) {
                ++r.verified_cold_normalized;
                r.verified_cold_ulp_max = std::max(
                    r.verified_cold_ulp_max,
                    z.trial.upstream_verified_cold_ulp);
            }
        }
    }

    // A newly accepted event may expose a neighbour for the unused fraction
    // of THIS hydro step.  Compute and store that credit now, with the frozen
    // speed, lapse, W and geometry that existed at the event.  The neighbour
    // is not converted in this call (two-pass semantics).  In particular, the
    // next call must not reconstruct historical progress from its new state.
    double max_event_ratio = 0.0;
    bool event_overrun = false;
    for (std::size_t a = 0; a < n; ++a) {
        if (old_species[a] != c.from_species || plan[a].due ||
            p[a].primitive.rho < c.rho_ignition_min)
            continue;
        const CombustionSpeedEvaluation sv = combustion_local_speed(
            c.speed, from, p[a].primitive);
        if (!sv.ok) { r.failure = sv.failure; return r; }
        for (std::size_t k = graph.offset[a]; k < graph.offset[a + 1]; ++k) {
            const std::size_t b = graph.index[k];
            if (!plan[b].due || !plan[b].trial.accepted) continue;
            const CombustionEdgeGeometry e = combustion_edge_geometry(
                p[a], p[b], sv.local_speed);
            if (!e.ok) { r.failure = CombustionFailure::BadParticle; return r; }
            const double coordinate_left =
                (1.0 - plan[b].event_fraction) * dt;
            const double proper_left = p[a].alpha * coordinate_left /
                                       p[a].primitive.W;
            const double progress = sv.local_speed * proper_left;
            if (!std::isfinite(progress) || progress < 0.0) {
                r.failure = CombustionFailure::BadFrontState; return r;
            }
            const double cfl = e.rest_length > 0.0
                             ? progress / e.rest_length
                             : (progress > 0.0
                                ? std::numeric_limits<double>::infinity()
                                : 0.0);
            r.max_front_cfl = std::max(r.max_front_cfl, cfl);

            const double event_ratio = e.rest_gap > 0.0
                ? progress / e.rest_gap
                : std::numeric_limits<double>::infinity();
            max_event_ratio = std::max(max_event_ratio, event_ratio);
            // A second arrival in the same call would require another event
            // state and another piecewise segment.  Do not erase that residual
            // by clamping to zero: require a smaller front step instead.
            const double margin = 64.0 * FP_EPS *
                                  std::max(e.rest_gap, 1.0e-300);
            if (progress >= e.rest_gap - margin) event_overrun = true;

            SeedCredit z;
            z.source = b; z.target = a;
            z.remaining = e.rest_gap - progress;
            z.scale = e.rest_length;
            seed_credit.push_back(z);
            exposed[a] = 1;
        }
    }

    for (unsigned char x : exposed) if (x) ++r.exposed;

    if (r.max_front_cfl > c.front_cfl * (1.0 + 64.0 * FP_EPS)) {
        r.failure = CombustionFailure::FrontCfl;
        const double need = std::ceil(r.max_front_cfl / c.front_cfl);
        r.recommended_substeps = !std::isfinite(need) || need > (double)INT_MAX
                               ? INT_MAX : (int)need;
        return r; // preflight: no front or particle state has changed
    }

    if (event_overrun) {
        r.failure = CombustionFailure::FrontEventOverrun;
        const double need = std::ceil(max_event_ratio) + 1.0;
        r.recommended_substeps = !std::isfinite(need) || need > (double)INT_MAX
                               ? INT_MAX : std::max(2, (int)need);
        return r; // cannot represent another event without another segment
    }

    std::vector<unsigned char> committed(n, 0);
    for (std::size_t a = 0; a < n; ++a) {
        if (!plan[a].active) continue;
        if (!plan[a].due) {
            front.remaining_rest_distance[a] = plan[a].new_remaining;
            front.edge_scale_rest[a] = plan[a].scale;
            continue;
        }
        ++r.attempted;
        const CombustionFailure f = combustion_commit_conversion(
            plan[a].trial, p[a], ledger);
        if (f != CombustionFailure::None) {
            ++r.rejected;
            continue; // event and its front-state transition both roll back
        }
        ++r.converted;
        committed[a] = 1;
        front.species[a] = p[a].species;
        front.remaining_rest_distance[a] = 0.0;
        front.edge_scale_rest[a] = plan[a].scale;
        front.ignition_coordinate_time[a] =
            time + plan[a].event_fraction * dt;
    }

    // Apply only credits whose source transaction actually committed.  This
    // is a separate pass so graph/index order cannot expose or convert a peer
    // during the event loop.
    for (const SeedCredit& z : seed_credit) {
        if (!committed[z.source] ||
            front.species[z.target] != c.from_species)
            continue;
        if (!std::isfinite(front.remaining_rest_distance[z.target]) ||
            z.remaining < front.remaining_rest_distance[z.target]) {
            front.remaining_rest_distance[z.target] = z.remaining;
            front.edge_scale_rest[z.target] = z.scale;
        }
    }
    r.ok = true;
    r.failure = CombustionFailure::None;
    return r;
}

CombustionStepResult combustion_advance_front(
    const CombustionConfig& c,
    const HybridEOS& from, const HybridEOS& to,
    double time, double dt,
    const CombustionNeighborGraph& graph,
    std::vector<CombustionParticle>& p,
    CombustionFrontState& front,
    CombustionLedger& ledger) {
    return combustion_advance_front_impl(
        c, from, to, time, dt, graph, p, nullptr, front, ledger);
}

CombustionStepResult combustion_advance_front_verified_material(
    const CombustionConfig& c,
    const HybridEOS& from, const HybridEOS& to,
    double time, double dt,
    const CombustionNeighborGraph& graph,
    std::vector<CombustionParticle>& p,
    const std::vector<ExactJInvariant>& material,
    CombustionFrontState& front,
    CombustionLedger& ledger) {
    return combustion_advance_front_impl(
        c, from, to, time, dt, graph, p, &material, front, ledger);
}

static void combustion_merge_step_results(
    CombustionStepResult& agg, const CombustionStepResult& r) {
    // Planning exposure merges from every attempt.  The front CFL and the
    // transaction counters (attempted/converted/rejected, verified-cold
    // witnesses) merge only from committed pieces: a refused-and-refined
    // preflight must neither double-count its planning pass nor leak its
    // pre-refinement CFL into a successful step's receipt, so on an ok
    // result max_front_cfl <= front_cfl still holds exactly as it did for
    // the plain advance.  recommended_substeps is NOT merged here: the
    // refinement loop records it rescaled to the caller's full interval.
    agg.exposed = std::max(agg.exposed, r.exposed);
    if (!r.ok) return;
    agg.max_front_cfl = std::max(agg.max_front_cfl, r.max_front_cfl);
    agg.attempted += r.attempted;
    agg.converted += r.converted;
    agg.rejected += r.rejected;
    agg.verified_cold_normalized += r.verified_cold_normalized;
    agg.verified_cold_ulp_max =
        std::max(agg.verified_cold_ulp_max, r.verified_cold_ulp_max);
}

// FAILURE CONTRACT: a refusal on the FIRST piece commits nothing (fully
// atomic, like the plain advance).  A refusal or hard failure after k > 0
// committed pieces returns !ok with substeps_taken == k; those k pieces ARE
// committed to particles/front/ledger and the caller must treat them as such
// (the evolver imports them before stopping, so the ledger and the particle
// snapshot never diverge).
static CombustionStepResult combustion_advance_front_substepped_impl(
    const CombustionConfig& c,
    const HybridEOS& from, const HybridEOS& to,
    double time, double dt,
    const CombustionNeighborGraph& graph,
    std::vector<CombustionParticle>& p,
    const std::vector<ExactJInvariant>* verified_material,
    CombustionFrontState& front,
    CombustionLedger& ledger,
    int max_total_substeps) {
    CombustionStepResult agg;
    if (max_total_substeps < 1 || !std::isfinite(time) ||
        !std::isfinite(dt)) {
        agg.failure = CombustionFailure::BadConfiguration;
        return agg;
    }
    if (!(dt > 0.0))
        // Preserve the plain advance's own refusal semantics for dt <= 0.
        return combustion_advance_front_impl(
            c, from, to, time, dt, graph, p, verified_material, front,
            ledger);
    double done = 0.0;      // coordinate time already consumed
    int pieces_left = 1;    // planned equal pieces for the remainder
    int taken = 0;
    for (;;) {
        const double remaining = dt - done;
        if (!(remaining > 0.0))
            // The equal-piece accumulation closed the interval early by
            // floating-point rounding; the whole dt has been integrated.
            break;
        // The last planned piece takes the exact remainder, so the interval
        // closes at time+dt with no rounding drift.
        const double dt_piece = remaining / pieces_left;
        const CombustionStepResult r = combustion_advance_front_impl(
            c, from, to, time + done, dt_piece, graph, p,
            verified_material, front, ledger);
        combustion_merge_step_results(agg, r);
        if (r.ok) {
            ++taken;
            done += dt_piece;
            --pieces_left;
            if (pieces_left <= 0) break;
            continue;
        }
        if (r.failure != CombustionFailure::FrontCfl &&
            r.failure != CombustionFailure::FrontEventOverrun) {
            agg.failure = r.failure;
            agg.substeps_taken = taken;
            return agg;
        }
        // Atomic preflight refusal: nothing was committed by this piece.
        // Re-split the remainder by the module's own recommendation, and
        // record the need rescaled to the caller's FULL interval so the
        // receipt field keeps its pieces-per-hydro-step meaning.
        const long long want =
            std::max(2LL, (long long)r.recommended_substeps);
        const long long full_interval_need =
            (long long)taken + want * (long long)pieces_left;
        agg.recommended_substeps = (int)std::min(
            (long long)INT_MAX,
            std::max((long long)agg.recommended_substeps,
                     full_interval_need));
        const long long new_pieces = want * (long long)pieces_left;
        if (new_pieces > (long long)max_total_substeps - taken) {
            agg.failure = r.failure;
            agg.substeps_taken = taken;
            return agg;
        }
        pieces_left = (int)new_pieces;
    }
    agg.ok = true;
    agg.failure = CombustionFailure::None;
    agg.substeps_taken = taken;
    return agg;
}

CombustionStepResult combustion_advance_front_substepped(
    const CombustionConfig& c,
    const HybridEOS& from, const HybridEOS& to,
    double time, double dt,
    const CombustionNeighborGraph& graph,
    std::vector<CombustionParticle>& p,
    CombustionFrontState& front,
    CombustionLedger& ledger,
    int max_total_substeps) {
    return combustion_advance_front_substepped_impl(
        c, from, to, time, dt, graph, p, nullptr, front, ledger,
        max_total_substeps);
}

CombustionStepResult combustion_advance_front_substepped_verified_material(
    const CombustionConfig& c,
    const HybridEOS& from, const HybridEOS& to,
    double time, double dt,
    const CombustionNeighborGraph& graph,
    std::vector<CombustionParticle>& p,
    const std::vector<ExactJInvariant>& material,
    CombustionFrontState& front,
    CombustionLedger& ledger,
    int max_total_substeps) {
    return combustion_advance_front_substepped_impl(
        c, from, to, time, dt, graph, p, &material, front, ledger,
        max_total_substeps);
}

std::string combustion_write_front_state(
    std::ostream& out, const CombustionFrontState& s) {
    const std::size_t n = s.id.size();
    if (s.format_version != CombustionFrontState::FORMAT_VERSION ||
        s.species.size() != n || s.remaining_rest_distance.size() != n ||
        s.edge_scale_rest.size() != n ||
        s.ignition_coordinate_time.size() != n)
        return "front_state_not_serializable";
    for (std::size_t a = 0; a < n; ++a) {
        if (s.species[a] > 1 || std::isnan(s.remaining_rest_distance[a]) ||
            s.remaining_rest_distance[a] < 0.0 ||
            std::isnan(s.edge_scale_rest[a]) || s.edge_scale_rest[a] < 0.0 ||
            std::isnan(s.ignition_coordinate_time[a]))
            return "front_state_value_invalid";
    }
    out << "XCFC_COMBUSTION_FRONT " << std::dec << s.format_version << ' '
        << n << ' '
        << std::hex << s.config_fingerprint << ' '
        << s.from_eos_fingerprint << ' ' << s.to_eos_fingerprint
        << std::dec << '\n';
    for (std::size_t a = 0; a < n; ++a) {
        out << std::dec << s.id[a] << ' ' << (unsigned)s.species[a] << ' '
            << std::hex << double_bits(s.remaining_rest_distance[a]) << ' '
            << double_bits(s.edge_scale_rest[a]) << ' '
            << double_bits(s.ignition_coordinate_time[a]) << std::dec << '\n';
    }
    out << "END\n";
    return out.good() ? std::string() : "front_state_write_failed";
}

std::string combustion_read_front_state(
    std::istream& in, CombustionFrontState& s) {
    std::string magic;
    std::uint32_t version = 0;
    std::size_t n = 0;
    std::uint64_t config_fp = 0, from_fp = 0, to_fp = 0;
    if (!(in >> magic >> std::dec >> version >> n >> std::hex >> config_fp >> from_fp >>
          to_fp >> std::dec) || magic != "XCFC_COMBUSTION_FRONT")
        return "front_state_header";
    if (version != CombustionFrontState::FORMAT_VERSION)
        return "front_state_version";
    if (n > (std::size_t)1000000000) return "front_state_count";

    CombustionFrontState q;
    q.format_version = version;
    q.config_fingerprint = config_fp;
    q.from_eos_fingerprint = from_fp;
    q.to_eos_fingerprint = to_fp;
    q.id.resize(n); q.species.resize(n);
    q.remaining_rest_distance.resize(n);
    q.edge_scale_rest.resize(n);
    q.ignition_coordinate_time.resize(n);
    for (std::size_t a = 0; a < n; ++a) {
        unsigned spec = 0;
        std::uint64_t rb = 0, sb = 0, tb = 0;
        if (!(in >> std::dec >> q.id[a] >> spec >> std::hex >> rb >> sb >> tb))
            return "front_state_record";
        if (spec > 1) return "front_state_species";
        q.species[a] = (unsigned char)spec;
        q.remaining_rest_distance[a] = bits_double(rb);
        q.edge_scale_rest[a] = bits_double(sb);
        q.ignition_coordinate_time[a] = bits_double(tb);
        if (std::isnan(q.remaining_rest_distance[a]) ||
            q.remaining_rest_distance[a] < 0.0 ||
            std::isnan(q.edge_scale_rest[a]) || q.edge_scale_rest[a] < 0.0 ||
            std::isnan(q.ignition_coordinate_time[a]))
            return "front_state_value";
    }
    std::string end;
    if (!(in >> std::dec >> end) || end != "END") return "front_state_end";
    in >> std::ws;
    if (in.peek() != std::char_traits<char>::eof())
        return "front_state_trailing_data";
    s = q; // transactional: caller state changes only after the whole parse
    return std::string();
}

std::string combustion_write_checkpoint_fingerprint(
    std::ostream& out, const CombustionCheckpointFingerprint& s) {
    if (s.format_version != CombustionCheckpointFingerprint::FORMAT_VERSION)
        return "checkpoint_fingerprint_not_serializable";
    out << "XCFC_COMBUSTION_CHECKPOINT_FINGERPRINT " << std::dec
        << s.format_version
        << ' ' << std::hex << s.config << ' ' << s.from_eos << ' '
        << s.to_eos << ' ' << s.ledger << std::dec << "\nEND\n";
    return out.good() ? std::string() :
                        "checkpoint_fingerprint_write_failed";
}

std::string combustion_read_checkpoint_fingerprint(
    std::istream& in, CombustionCheckpointFingerprint& s) {
    std::string magic, end;
    CombustionCheckpointFingerprint q;
    if (!(in >> magic >> std::dec >> q.format_version >> std::hex >> q.config >>
          q.from_eos >> q.to_eos >> q.ledger >> std::dec) ||
        magic != "XCFC_COMBUSTION_CHECKPOINT_FINGERPRINT")
        return "checkpoint_fingerprint_header";
    if (q.format_version != CombustionCheckpointFingerprint::FORMAT_VERSION)
        return "checkpoint_fingerprint_version";
    if (!(in >> end) || end != "END") return "checkpoint_fingerprint_end";
    in >> std::ws;
    if (in.peek() != std::char_traits<char>::eof())
        return "checkpoint_fingerprint_trailing_data";
    s = q;
    return std::string();
}

} // namespace xcfc
