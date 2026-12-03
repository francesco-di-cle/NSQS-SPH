// =============================================================================
// xcfc_prim.cpp — ROADMAP #8 stage B2: conserved -> primitive recovery.
// All conventions, the derivation of the 1D reduction, the bracket argument and
// the repair policy are documented in xcfc_prim.hpp.  Read that first.
// =============================================================================
#include "xcfc_prim.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace xcfc {

// --------------------------------------------------------------- unit system
// SPEC Sec. 1: recompute, do not trust rounded literals.
static const double C_CGS      = 2.99792458e10;
static const double GMSUN_CGS  = 1.32712440018e26;
static const double G_CGS      = 6.6743e-8;
static const double MSUN_CGS   = GMSUN_CGS / G_CGS;
static const double L0_CGS     = GMSUN_CGS / (C_CGS * C_CGS);
static const double RHOU_CGS   = MSUN_CGS / (L0_CGS * L0_CGS * L0_CGS);
static const double HBARC_MEVFM = 197.3269804;
static const double ERG_PER_MEV = 1.602176634e-6;
// One code density as an energy density in MeV/fm^3.  rho itself remains a
// baryon REST-MASS density; this factor merely puts m_b n_B, eps and P into the
// common geometrised code units.
static const double RHO_CODE_TO_MEVFM3 =
    RHOU_CGS * C_CGS * C_CGS / (ERG_PER_MEV * 1.0e39);

double rho_unit_cgs()  { return RHOU_CGS; }
double c_cgs()         { return C_CGS; }
double length_unit_km() { return L0_CGS / 1.0e5; }

#define PRIM_FATAL(...) do { fprintf(stderr, "xcfc_prim FATAL: "); \
    fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); exit(1); } while (0)

// =============================================================================
// EOS
// =============================================================================
int HybridEOS::seg(double rho) const {
    for (int i = 0; i < nseg - 1; ++i) if (rho < segB[i]) return i;
    return nseg - 1;
}

namespace {

static double strange_nB_of_mu(const StrangeBagParameters& q, double mu) {
    if (!(mu > 0.0)) return 0.0;
    const double x = mu * mu;
    const double n = (4.0 / 9.0) * q.A4_MeVfm3_per_MeV4 * x * mu
                   - (2.0 / 3.0) * q.A2_MeVfm3_per_MeV2 * mu;
    return (n > 0.0) ? n : 0.0;
}

static double strange_P_of_mu(const StrangeBagParameters& q, double mu) {
    const double x = mu * mu;
    return (q.A4_MeVfm3_per_MeV4 / 3.0) * x * x
         - q.A2_MeVfm3_per_MeV2 * x - q.B_MeVfm3;
}

static double strange_eps_of_mu(const StrangeBagParameters& q, double mu) {
    const double x = mu * mu;
    return q.A4_MeVfm3_per_MeV4 * x * x
         - q.A2_MeVfm3_per_MeV2 * x + q.B_MeVfm3;
}

// Invert n_B = (4/9) A4 mu^3 - (2/3) A2 mu on the mechanically stable branch.
// Written as mu^3 + p mu - R = 0.  For p < 0 the cubic has three roots at low
// density; the largest one is the continuation from the stellar surface and is
// the only root with n_B >= 0 and dP/deps >= 0.  The trigonometric expression
// selects it explicitly.  For p > 0 the hyperbolic expression avoids the
// catastrophic cancellation in Cardano at small n_B.
static double strange_mu_of_nB(const StrangeBagParameters& q, double nB) {
    if (!(nB > 0.0)) return q.mu_zero_nB_MeV;
    const double A4 = q.A4_MeVfm3_per_MeV4;
    const double A2 = q.A2_MeVfm3_per_MeV2;
    const double c3 = (4.0 / 9.0) * A4;
    const double p = -1.5 * A2 / A4;
    const double R = nB / c3;
    double mu = 0.0;
    if (p == 0.0) {
        mu = std::cbrt(R);
    } else if (p > 0.0) {
        const double sp = std::sqrt(p / 3.0);
        const double arg = (3.0 * R / (2.0 * p)) * std::sqrt(3.0 / p);
        mu = 2.0 * sp * std::sinh(std::asinh(arg) / 3.0);
    } else {
        const double disc = 0.25 * R * R + (p * p * p) / 27.0;
        if (disc <= 0.0) {
            const double scale = 2.0 * std::sqrt(-p / 3.0);
            const double den = 2.0 * std::sqrt(-(p * p * p) / 27.0);
            double arg = R / den;
            if (arg > 1.0) arg = 1.0;
            if (arg < -1.0) arg = -1.0;
            mu = scale * std::cos(std::acos(arg) / 3.0);
        } else {
            const double sd = std::sqrt(disc);
            mu = std::cbrt(0.5 * R + sd) + std::cbrt(0.5 * R - sd);
        }
    }

    // One safeguarded Newton polishing step removes the last few ulps left by
    // the transcendental forms without changing which cubic root was selected.
    const double mu0 = q.mu_zero_nB_MeV;
    if (mu < mu0) mu = mu0;
    const double f = mu * mu * mu + p * mu - R;
    const double df = 3.0 * mu * mu + p;
    if (df > 0.0 && std::isfinite(f) && std::isfinite(df)) {
        const double mn = mu - f / df;
        if (mn >= mu0 && std::isfinite(mn)) mu = mn;
    }
    return mu;
}

struct StrangeColdPoint {
    double mu = 0.0, nB = 0.0, P = 0.0, eps = 0.0;
    double u = 0.0, dPdrho = 0.0, h = 0.0;
};

static StrangeColdPoint strange_cold_point(const StrangeBagParameters& q,
                                            double rho) {
    StrangeColdPoint z;
    if (!(rho > 0.0)) return z;
    z.nB = rho * RHO_CODE_TO_MEVFM3 / q.baryon_mass_MeV;
    z.mu = strange_mu_of_nB(q, z.nB);
    z.P = strange_P_of_mu(q, z.mu) / RHO_CODE_TO_MEVFM3;
    z.eps = strange_eps_of_mu(q, z.mu) / RHO_CODE_TO_MEVFM3;
    z.u = z.eps / rho - 1.0;
    const double dndmu = (4.0 / 3.0) * q.A4_MeVfm3_per_MeV4 * z.mu * z.mu
                       - (2.0 / 3.0) * q.A2_MeVfm3_per_MeV2;
    z.dPdrho = (dndmu > 0.0)
              ? 3.0 * z.nB / (q.baryon_mass_MeV * dndmu) : 0.0;
    z.h = 3.0 * z.mu / q.baryon_mass_MeV;
    return z;
}

} // anonymous namespace

double HybridEOS::strange_mu_q_MeV(double rho) const {
    if (kind != EosKind::StrangeBag || !(rho >= 0.0)) return 0.0;
    const double nB = rho * RHO_CODE_TO_MEVFM3 / strange.baryon_mass_MeV;
    return strange_mu_of_nB(strange, nB);
}

double HybridEOS::strange_nB_fm3(double rho) const {
    if (kind != EosKind::StrangeBag || !(rho > 0.0)) return 0.0;
    // This is an identity, not an EOS reconstruction: rho := m_b n_B.
    return rho * RHO_CODE_TO_MEVFM3 / strange.baryon_mass_MeV;
}

double HybridEOS::strange_cold_eps(double rho) const {
    if (kind != EosKind::StrangeBag || !(rho > 0.0)) return 0.0;
    return strange_cold_point(strange, rho).eps;
}

double HybridEOS::surface_rho() const {
    if (kind == EosKind::Bag) return rho0;
    if (kind == EosKind::StrangeBag) return strange.rho_surface;
    return 0.0;
}

// THE BAG BRANCH HAS TWO FORMS AND THE DEFAULT IS THE ARCHIVED ONE.  Without
// bag_cohesive the cold branch is truncated at rho0 exactly as it has always
// been (P, dP/drho and u_cold all identically zero below rho0, i.e. pressureless
// dust).  With bag_cohesive the SAME closed forms are evaluated for every
// rho > 0, so P_cold goes negative below rho0.  StrangeBag below is the physical
// self-bound branch; this older cohesive Bag remains a recovery test vehicle.
// The truncated arm is written out separately rather than folded into one
// expression so that with the selector off the emitted arithmetic is the
// shipped arithmetic, operation for operation.
double HybridEOS::P_cold(double rho) const {
    if (rho <= 0.0) return 0.0;
    switch (kind) {
        case EosKind::Poly:          return K * std::pow(rho, Gamma);
        case EosKind::Bag:           if (bag_cohesive) return (rho - rho0) / 3.0;
                                     return (rho > rho0) ? (rho - rho0) / 3.0 : 0.0;
        case EosKind::StrangeBag:    return strange_cold_point(strange, rho).P;
        case EosKind::PiecewisePoly: { const int i = seg(rho);
                                       return segK[i] * std::pow(rho, segG[i]); }
    }
    return 0.0;
}

double HybridEOS::dPcold_drho(double rho) const {
    if (rho <= 0.0) return 0.0;
    switch (kind) {
        case EosKind::Poly:          return K * Gamma * std::pow(rho, Gamma - 1.0);
        case EosKind::Bag:           if (bag_cohesive) return (1.0 / 3.0);
                                     return (rho > rho0) ? (1.0 / 3.0) : 0.0;
        case EosKind::StrangeBag:    return strange_cold_point(strange, rho).dPdrho;
        case EosKind::PiecewisePoly: { const int i = seg(rho);
                                       return segK[i] * segG[i] * std::pow(rho, segG[i] - 1.0); }
    }
    return 0.0;
}

// u_cold(rho) = int_0^rho P_cold/rho'^2 drho'  (first law at T = 0), so that
// u_cold'(rho) = P_cold/rho^2 EXACTLY — the identity the Jacobian below uses.
double HybridEOS::u_cold(double rho) const {
    if (rho <= 0.0) return 0.0;
    switch (kind) {
        case EosKind::Poly:
            return K * std::pow(rho, Gamma - 1.0) / (Gamma - 1.0);
        case EosKind::Bag:
            // SPEC Sec. 17: (1/3)(ln(rho/rho0) + rho0/rho - 1) above rho0, 0 below.
            // Cohesive continuation: the same primitive for every rho > 0, plus
            // the integration constant bag_u_bind = u_cold(rho0).  The constant
            // does not enter u_cold' = P_cold/rho^2, so the Jacobian identity
            // the root find relies on is untouched by it.
            if (bag_cohesive)
                return (std::log(rho / rho0) + rho0 / rho - 1.0) / 3.0 + bag_u_bind;
            return (rho > rho0) ? (std::log(rho / rho0) + rho0 / rho - 1.0) / 3.0 : 0.0;
        case EosKind::StrangeBag:
            // eps/rho - 1 is the definition of specific cold internal energy.
            // Since rho=m_b n_B and eps+P=3 mu_q n_B, differentiating this
            // expression gives du_cold/drho=P/rho^2 exactly.
            return strange_cold_point(strange, rho).u;
        case EosKind::PiecewisePoly: { const int i = seg(rho);
            return segA[i] + segK[i] * std::pow(rho, segG[i] - 1.0) / (segG[i] - 1.0); }
    }
    return 0.0;
}

double HybridEOS::u_th(double rho, double u) const {
    const double ut = u - u_cold(rho);
    return (ut > 0.0) ? ut : 0.0;
}

double HybridEOS::P(double rho, double u) const {
    if (rho <= 0.0) return 0.0;
    if (kind == EosKind::StrangeBag) {
        const StrangeColdPoint z = strange_cold_point(strange, rho);
        const double du = u - z.u;
        return z.P + (Gamma_th - 1.0) * rho * ((du > 0.0) ? du : 0.0);
    }
    return P_cold(rho) + (Gamma_th - 1.0) * rho * u_th(rho, u);
}

double HybridEOS::eps(double rho, double u) const { return rho * (1.0 + u); }

double HybridEOS::h(double rho, double u) const {
    if (rho <= 0.0) return 1.0;
    if (kind == EosKind::StrangeBag) {
        // Avoid subtracting eps/rho against P/rho on the stretched cohesive
        // branch.  Cold thermodynamics gives h_c=(eps+P)/rho=mu_B/m_b exactly;
        // a Gamma-law thermal excess adds Gamma_th*u_th.  Preserve the report-
        // only sub-cold branch by adding its signed offset without thermalising.
        const StrangeColdPoint z = strange_cold_point(strange, rho);
        const double du = u - z.u;
        return z.h + ((du > 0.0) ? Gamma_th * du : du);
    }
    return 1.0 + u + P(rho, u) / rho;
}

// Relativistic sound speed, cs^2 = (1/h)[ dP/drho|_u + (P/rho^2) dP/du|_rho ].
// (SPEC Sec. 17 quotes the NEWTONIAN cs^2 = cs_cold^2 + Gth(Gth-1) u_th; the
//  relativistic form is the one a GR code needs and is what is returned here.
//  SPEC Sec. 20 already records that the Newtonian form goes superluminal for
//  realistic piecewise polytropes while the relativistic one does not.)
double HybridEOS::cs2(double rho, double u) const {
    if (rho <= 0.0) return 0.0;
    if (kind == EosKind::StrangeBag) {
        const StrangeColdPoint z = strange_cold_point(strange, rho);
        const double du = u - z.u;
        const double ut = (du > 0.0) ? du : 0.0;
        const double Pt = z.P + (Gamma_th - 1.0) * rho * ut;
        const double dPdrho = z.dPdrho + (Gamma_th - 1.0) *
                              (ut - z.P / rho + Pt / rho);
        const double hh = z.h + ((du > 0.0) ? Gamma_th * du : du);
        const double c2 = dPdrho / hh;
        // Negative and non-finite values are EOS failures, not vacuum.  Older
        // code mapped both (including NaN) to zero and let consumers mistake a
        // malformed state for pressureless matter.  Preserve the invalidity so
        // valid_relativistic_cs2() can reject it at the physical seam.
        return (std::isfinite(c2) && c2 >= 0.0)
             ? c2 : std::numeric_limits<double>::quiet_NaN();
    }
    const double Pc  = P_cold(rho);
    const double ut  = u_th(rho, u);
    const double Pt  = Pc + (Gamma_th - 1.0) * rho * ut;
    const double dP_drho = dPcold_drho(rho) + (Gamma_th - 1.0) * (ut - Pc / rho + Pt / rho);
    const double hh = 1.0 + u + Pt / rho;
    const double c2 = dP_drho / hh;
    return (std::isfinite(c2) && c2 >= 0.0)
         ? c2 : std::numeric_limits<double>::quiet_NaN();
}

double HybridEOS::cs2_cold(double rho) const { return cs2(rho, u_cold(rho)); }

// THE PREMISE EVERY P_min RESTS ON, and the reason it is checked in every
// constructor rather than trusted.  P = P_cold(rho) + (Gamma_th - 1) rho u_th
// with u_th >= 0, so "P >= P_cold(rho) >= P_min" -- the statement the root
// bracket of hpp Sec. 3 is derived from, and the one the P_min-aware bound of
// prim_build_bracket is derived from -- holds if and only if Gamma_th > 1.  A
// Gamma_th < 1 leaves P_min at 0 (or at the cold infimum) while P itself goes
// negative on any thermal state, so the bound stops holding with nothing raised:
// the failure is silent by construction, because it breaks the theorem rather
// than the arithmetic.  Harmless while P_min was cosmetic; load-bearing now.
static void prim_check_gamma_th(const char* who, double Gamma_th) {
    if (!std::isfinite(Gamma_th) || !(Gamma_th > 1.0))
        PRIM_FATAL("%s: Gamma_th = %.17g must be > 1 -- P = P_cold + "
                   "(Gamma_th-1) rho u_th is not bounded below by P_cold "
                   "otherwise, and every P_min bound assumes it is",
                   who, Gamma_th);
}

HybridEOS make_poly(double K, double Gamma, double Gamma_th) {
    HybridEOS e; e.kind = EosKind::Poly; e.K = K; e.Gamma = Gamma; e.Gamma_th = Gamma_th;
    if (!(K > 0.0) || !(Gamma > 1.0)) PRIM_FATAL("make_poly: need K>0 and Gamma>1");
    prim_check_gamma_th("make_poly", Gamma_th);
    return e;
}

// LOWEST u THE RECOVERY MAY LEGITIMATELY RETURN.  For every EOS whose pressure
// cannot go negative this is 0 and the clamp of Sec. 4 (e) is the shipped one,
// bit for bit.  For a cohesive branch whose cold energy is itself negative --
// the signature of an absolutely stable self-bound EOS, where u_cold(rho_s) is
// the binding energy per unit rest mass -- flooring at 0 would inject energy
// into EVERY particle on EVERY step, so the floor is u_cold(rho) instead.
// The gate is the EOS's own P_min, not the sign of u_cold alone: an EOS that
// has not declared that it can produce negative pressure keeps the old policy,
// which is what makes this change invisible to every existing kind.
double HybridEOS::u_floor(double rho) const {
    if (!cohesive()) return 0.0;
    const double uc = u_cold(rho);
    return (uc < 0.0) ? uc : 0.0;
}

HybridEOS make_bag(double rho0, double Gamma_th) {
    HybridEOS e; e.kind = EosKind::Bag; e.rho0 = rho0; e.Gamma_th = Gamma_th;
    if (!(rho0 > 0.0)) PRIM_FATAL("make_bag: need rho0>0");
    prim_check_gamma_th("make_bag", Gamma_th);
    return e;
}

// DESK TEST VEHICLE (hpp).  Two derived numbers are recorded on the EOS rather
// than recomputed by callers, because the recovery consults them per particle:
//
//   P_min        = -rho0/3 = inf_{rho>0} (rho - rho0)/3.  P = P_cold +
//                  (Gamma_th-1) rho u_th with u_th >= 0, so P >= P_cold > P_min
//                  for every admissible state -- which is exactly the property
//                  the P_min-aware root bracket needs.
//   rho_valid_min= rho0 exp(-3 (1 + u_bind)), the density at which the specific
//                  enthalpy h = 1 + u_cold + P_cold/rho = 1 + u_bind +
//                  (1/3) ln(rho/rho0) reaches ZERO.  Below it h <= 0: the
//                  branch has run out of matter, the cold state is not a fluid
//                  and no recovery on it means anything.  It is a HARD domain
//                  edge, not a fit floor, and it is the reason recovery has to
//                  honour rho_valid_min rather than march past it.
HybridEOS make_bag_cohesive(double rho0, double u_bind, double Gamma_th) {
    HybridEOS e; e.kind = EosKind::Bag; e.rho0 = rho0; e.Gamma_th = Gamma_th;
    if (!(rho0 > 0.0)) PRIM_FATAL("make_bag_cohesive: need rho0>0");
    prim_check_gamma_th("make_bag_cohesive", Gamma_th);
    if (!std::isfinite(u_bind) || !(u_bind > -1.0))
        PRIM_FATAL("make_bag_cohesive: u_bind = %.17g leaves h <= 0 at rho0", u_bind);
    e.bag_cohesive  = true;
    e.bag_u_bind    = u_bind;
    e.P_min         = -rho0 / 3.0;
    e.rho_valid_min = rho0 * std::exp(-3.0 * (1.0 + u_bind));
    if (!(e.rho_valid_min > 0.0) || !std::isfinite(e.rho_valid_min))
        PRIM_FATAL("make_bag_cohesive: rho_valid_min = %.17g is not usable",
                   e.rho_valid_min);
    return e;
}

// Generic strange-matter grand potential.  This deliberately shares the
// Newtonian qm coefficients and parameter names, but NOT its density convention:
// the Newtonian implementation uses eps/c^2 as its SPH density, whereas here
// rho=m_b n_B is the conserved variable and eps/rho-1 is u_cold.
static HybridEOS make_strange_bag_impl(double B14_MeV, double a4,
                                       double a2_MeV2, double ms_MeV,
                                       double gap_MeV,
                                       StrangeA2Provenance provenance,
                                       double baryon_mass_MeV,
                                       double Gamma_th) {
    if (!std::isfinite(B14_MeV) || !(B14_MeV > 0.0) ||
        !std::isfinite(a4) || !(a4 > 0.0) ||
        !std::isfinite(a2_MeV2) ||
        !std::isfinite(baryon_mass_MeV) || !(baryon_mass_MeV > 0.0))
        PRIM_FATAL("make_strange_bag: require finite B14>0, a4>0, a2 and m_b>0 "
                   "(got %.17g, %.17g, %.17g, %.17g)",
                   B14_MeV, a4, a2_MeV2, baryon_mass_MeV);
    prim_check_gamma_th("make_strange_bag", Gamma_th);
    // For a Gamma-law thermal excess, cs^2 -> Gamma_th-1 as u_th dominates.
    // Values above 2 are therefore acausal regardless of the cold parameters.
    if (Gamma_th > 2.0)
        PRIM_FATAL("make_strange_bag: Gamma_th = %.17g exceeds the causal "
                   "hybrid-EOS limit 2", Gamma_th);

    HybridEOS e;
    e.kind = EosKind::StrangeBag;
    e.Gamma_th = Gamma_th;
    StrangeBagParameters& q = e.strange;
    q.B14_MeV = B14_MeV;
    q.a4 = a4;
    q.a2_MeV2 = a2_MeV2;
    q.ms_MeV = ms_MeV;
    q.gap_MeV = gap_MeV;
    q.baryon_mass_MeV = baryon_mass_MeV;
    q.a2_provenance = provenance;

    const double h3 = HBARC_MEVFM * HBARC_MEVFM * HBARC_MEVFM;
    const double B2 = B14_MeV * B14_MeV;
    q.B_MeVfm3 = (B2 * B2) / h3;
    q.A4_MeVfm3_per_MeV4 = (9.0 / (4.0 * std::acos(-1.0) * std::acos(-1.0)))
                          * a4 / h3;
    q.A2_MeVfm3_per_MeV2 = (3.0 / (4.0 * std::acos(-1.0) * std::acos(-1.0)))
                          * a2_MeV2 / h3;
    if (!(q.B_MeVfm3 > 0.0) || !(q.A4_MeVfm3_per_MeV4 > 0.0) ||
        !std::isfinite(q.B_MeVfm3) ||
        !std::isfinite(q.A4_MeVfm3_per_MeV4) ||
        !std::isfinite(q.A2_MeVfm3_per_MeV2))
        PRIM_FATAL("make_strange_bag: derived coefficients are not finite");

    // P=0 is quadratic in x=mu_q^2.  The alternate form for A2<0 avoids
    // cancellation when sqrt(A2^2+4(A4/3)B) nearly equals -A2.
    const double a = q.A4_MeVfm3_per_MeV4 / 3.0;
    const double A2 = q.A2_MeVfm3_per_MeV2;
    const double sd = std::sqrt(A2 * A2 + 4.0 * a * q.B_MeVfm3);
    const double xs = (A2 >= 0.0)
                    ? (A2 + sd) / (2.0 * a)
                    : (2.0 * q.B_MeVfm3) / (sd - A2);
    q.mu_surface_MeV = std::sqrt(xs);
    q.nB_surface_fm3 = strange_nB_of_mu(q, q.mu_surface_MeV);
    const double epss = strange_eps_of_mu(q, q.mu_surface_MeV);
    q.rho_surface = baryon_mass_MeV * q.nB_surface_fm3 /
                    RHO_CODE_TO_MEVFM3;
    q.eps_surface = epss / RHO_CODE_TO_MEVFM3;
    if (!(q.mu_surface_MeV > 0.0) || !(q.nB_surface_fm3 > 0.0) ||
        !(q.rho_surface > 0.0) || !(q.eps_surface > 0.0) ||
        !std::isfinite(q.mu_surface_MeV) ||
        !std::isfinite(q.rho_surface) || !std::isfinite(q.eps_surface))
        PRIM_FATAL("make_strange_bag: parameters give no physical zero-pressure surface");

    // n_B first reaches zero at this point.  For positive A2 it is also where
    // dP/deps reaches zero; for A2<=0 the endpoint is mu=0 and cs^2 tends to a
    // causal value (1 for A2<0, 1/3 for A2=0).  The cold pressure is bounded
    // below there, which is the exact global lower bound primitive recovery uses.
    q.mu_zero_nB_MeV = (A2 > 0.0)
                     ? std::sqrt(1.5 * A2 / q.A4_MeVfm3_per_MeV4) : 0.0;
    const double Pmin_MeVfm3 = (A2 > 0.0)
        ? -q.B_MeVfm3 - 0.75 * A2 * A2 / q.A4_MeVfm3_per_MeV4
        : -q.B_MeVfm3;
    e.P_min = Pmin_MeVfm3 / RHO_CODE_TO_MEVFM3;
    e.rho_valid_min = 0.0;
    e.rho0 = q.rho_surface; // generic self-bound surface-density convenience

    // At P=0, eps/n_B=mu_B=3mu_q.  This cross-check is load-bearing: it verifies
    // that the baryon derivative and the energy potential use the same chemical-
    // potential convention before particle masses are assigned from rho.
    const double EA = epss / q.nB_surface_fm3;
    const double EA_thermo = 3.0 * q.mu_surface_MeV;
    const double EA_scale = std::max(std::fabs(EA), std::fabs(EA_thermo));
    if (!(std::fabs(EA - EA_thermo) <= 64.0 *
          std::numeric_limits<double>::epsilon() * EA_scale))
        PRIM_FATAL("make_strange_bag: eps/n_B != 3 mu at the surface "
                   "(%.17g versus %.17g MeV)", EA, EA_thermo);
    return e;
}

HybridEOS make_strange_bag(double B14_MeV, double a4,
                           double ms_MeV, double gap_MeV,
                           double baryon_mass_MeV, double Gamma_th) {
    if (!std::isfinite(ms_MeV) || !(ms_MeV >= 0.0) ||
        !std::isfinite(gap_MeV) || !(gap_MeV >= 0.0))
        PRIM_FATAL("make_strange_bag: require finite ms>=0 and gap>=0 "
                   "(got %.17g, %.17g)", ms_MeV, gap_MeV);
    const double a2 = ms_MeV * ms_MeV - 4.0 * gap_MeV * gap_MeV;
    return make_strange_bag_impl(B14_MeV, a4, a2, ms_MeV, gap_MeV,
                                 StrangeA2Provenance::DerivedFromMsAndGap,
                                 baryon_mass_MeV, Gamma_th);
}

HybridEOS make_strange_bag_a2(double B14_MeV, double a4,
                              double a2_MeV2,
                              double baryon_mass_MeV, double Gamma_th) {
    return make_strange_bag_impl(B14_MeV, a4, a2_MeV2, 0.0, 0.0,
                                 StrangeA2Provenance::ExplicitEffectiveA2,
                                 baryon_mass_MeV, Gamma_th);
}

// ------------------------------------------------- piecewise polytrope (SPEC 20)
// Reproduces main.cpp::pp_build exactly: the fixed 4-piece SLy crust at
// 9-significant-digit precision, derived polytrope CROSSINGS for the boundaries
// (not the rounded tabulated dividing densities), and CHAINED u_cold constants.
// Duplicated here rather than shared because this harness must not include or
// link src/main.cpp (ROADMAP #8 isolation rule); the duplication is 30 lines and
// is checked against main.cpp's numbers in the test driver.
static const double PP_CRUST_G[4]    = { 1.58424999, 1.28732904, 0.62223344, 1.35692395 };
static const double PP_CRUST_KDYN[4] = { 6.11252036792443e12, 9.54352947022931e14,
                                         4.787640050002652e22, 3.593885515256112e13 };
static const double PP_RHO1_CGS      = 5.011872336272714e14;
static const double PP_RHO2_CGS      = 1.0e15;
static const double PP_RHO_FLOOR_CGS = 1.0e3;

struct PPPreset { const char* name; double log10p1, g1, g2, g3; };
static const PPPreset PP_PRESETS[] = {
    { "PAL6",   34.380, 2.227, 2.189, 2.159 }, { "SLy",    34.384, 3.005, 2.988, 2.851 },
    { "AP1",    33.943, 2.442, 3.256, 2.908 }, { "AP2",    34.126, 2.643, 3.014, 2.945 },
    { "AP3",    34.392, 3.166, 3.573, 3.281 }, { "AP4",    34.269, 2.830, 3.445, 3.348 },
    { "FPS",    34.283, 2.985, 2.863, 2.600 }, { "WFF1",   34.031, 2.519, 3.791, 3.660 },
    { "WFF2",   34.233, 2.888, 3.475, 3.517 }, { "WFF3",   34.283, 3.329, 2.952, 2.589 },
    { "BBB2",   34.331, 3.418, 2.835, 2.832 }, { "BPAL12", 34.358, 2.209, 2.201, 2.176 },
    { "ENG",    34.437, 3.514, 3.130, 3.168 }, { "MPA1",   34.495, 3.446, 3.572, 2.887 },
    { "MS1",    34.858, 3.224, 3.033, 1.325 }, { "MS2",    34.605, 2.447, 2.184, 1.855 },
    { "MS1b",   34.855, 3.456, 3.011, 1.425 }, { "PS",     34.671, 2.216, 1.640, 2.365 },
    { "GS1",    34.504, 2.350, 1.267, 2.421 }, { "GS2",    34.642, 2.519, 1.571, 2.314 },
    { "BGN1H1", 34.623, 3.258, 1.472, 2.464 }, { "GNH3",   34.648, 2.664, 2.194, 2.304 },
    { "H1",     34.564, 2.595, 1.845, 1.897 }, { "H2",     34.617, 2.775, 1.855, 1.858 },
    { "H3",     34.646, 2.787, 1.951, 1.901 }, { "H4",     34.669, 2.909, 2.246, 2.144 },
    { "H5",     34.609, 2.793, 1.974, 1.915 }, { "H6",     34.593, 2.637, 2.121, 2.064 },
    { "H7",     34.559, 2.621, 2.048, 2.006 }, { "PCL2",   34.507, 2.554, 1.880, 1.977 },
    { "ALF1",   34.055, 2.013, 3.389, 2.033 }, { "ALF2",   34.616, 4.070, 2.411, 1.890 },
    { "ALF3",   34.283, 2.883, 2.653, 1.952 }, { "ALF4",   34.314, 3.009, 3.438, 1.803 },
    // NOT a Read et al. Table III row.  Local 4-parameter fit to the tabulated
    // SFHo+HD EOS (SFHo + hyperons + deltas, x_sigma_delta = 1.15), the soft
    // hadronic member of the two-families scenario of arXiv:1904.01545 /
    // arXiv:1908.02501, which is the star the NS-QS comparison needs.  The four
    // numbers are the SAME OBJECT as main.cpp's SFHoHD row and are duplicated,
    // not shared, because this module must not include src/main.cpp (the
    // ROADMAP #8 isolation rule that also governs PP_CRUST_* above).  NOTHING
    // ENFORCES THAT EQUALITY AT BUILD OR RUN TIME: an edit to either row must
    // be mirrored into the other by hand, or the Newtonian and relativistic
    // codes will silently be running different stars under one name.
    // WHAT THE FIT CLAIMS, and what it does not: the parameters were refit on
    // TOV OBSERVABLES (M, R over p_c from 1.1 Msun to M_max) with a log-p
    // regulariser, because a plain log-p fit leaves 1.6-1.8% TOV errors.
    // Against the table, both solved from the same construction: M_max -0.14%,
    // R(1.35) +0.37%, R(1.20) +0.09%.  The pointwise p(rho) residual is LARGE
    // (rms 0.048 dex, max 0.13 dex over rho = 1.6e14..2.3e15 g/cc) because the
    // hyperon/delta onset kink cannot live inside 3 fixed-boundary segments.
    // The M-R curve is the fidelity claim; p(rho) pointwise is not.
    { "SFHoHD", 34.272, 2.413, 2.845, 2.052 },
};

HybridEOS make_pp_params(double log10p1, double g1, double g2, double g3,
                         double lambda, double Gamma_th) {
    HybridEOS e; e.kind = EosKind::PiecewisePoly; e.Gamma_th = Gamma_th; e.nseg = 7;
    if (!(lambda > 0.0)) PRIM_FATAL("make_pp: lambda must be positive");
    prim_check_gamma_th("make_pp", Gamma_th);
    const double c2 = C_CGS * C_CGS;
    for (int i = 0; i < 4; ++i) {
        e.segG[i] = PP_CRUST_G[i];
        e.segK[i] = lambda * (PP_CRUST_KDYN[i] / c2) * std::pow(RHOU_CGS, PP_CRUST_G[i] - 1.0);
    }
    e.segG[4] = g1; e.segG[5] = g2; e.segG[6] = g3;
    for (int i = 0; i < 7; ++i)
        if (std::fabs(e.segG[i] - 1.0) < 1e-9) PRIM_FATAL("make_pp: Gamma[%d] == 1", i);
    for (int j = 0; j < 3; ++j)
        e.segB[j] = std::pow(e.segK[j] / e.segK[j + 1], 1.0 / (e.segG[j + 1] - e.segG[j]));
    const double r1 = PP_RHO1_CGS / RHOU_CGS, r2 = PP_RHO2_CGS / RHOU_CGS;
    const double p1 = lambda * std::pow(10.0, log10p1) / (RHOU_CGS * c2);
    e.segK[4] = p1 / std::pow(r1, g1);
    e.segK[5] = e.segK[4] * std::pow(r1, g1 - g2);
    e.segK[6] = e.segK[5] * std::pow(r2, g2 - g3);
    e.segB[3] = std::pow(e.segK[3] / e.segK[4], 1.0 / (g1 - e.segG[3]));
    e.segB[4] = r1; e.segB[5] = r2;
    for (int j = 0; j + 2 < 7; ++j)
        if (!(e.segB[j] < e.segB[j + 1]))
            PRIM_FATAL("make_pp: boundaries not ascending at %d", j);
    e.segA[0] = 0.0;
    for (int i = 0; i + 1 < 7; ++i) {
        const double b = e.segB[i];
        e.segA[i + 1] = e.segA[i] + e.segK[i] * std::pow(b, e.segG[i] - 1.0) / (e.segG[i] - 1.0)
                                  - e.segK[i + 1] * std::pow(b, e.segG[i + 1] - 1.0) / (e.segG[i + 1] - 1.0);
    }
    e.rho_valid_min = PP_RHO_FLOOR_CGS / RHOU_CGS;
    return e;
}

HybridEOS make_pp(const char* name, double lambda, double Gamma_th) {
    for (const PPPreset& p : PP_PRESETS)
        if (!std::strcmp(p.name, name))
            return make_pp_params(p.log10p1, p.g1, p.g2, p.g3, lambda, Gamma_th);
    PRIM_FATAL("make_pp: unknown preset '%s'", name);
    return HybridEOS();
}

int pp_preset_count() {
    return (int)(sizeof(PP_PRESETS) / sizeof(PP_PRESETS[0]));
}

const char* pp_preset_name(int i) {
    if (i < 0 || i >= pp_preset_count()) return nullptr;
    return PP_PRESETS[i].name;
}

bool pp_preset_exists(const char* name) {
    if (!name) return false;
    for (const PPPreset& p : PP_PRESETS)
        if (!std::strcmp(p.name, name)) return true;
    return false;
}

// =============================================================================
// forward map
// =============================================================================
Cons prim_to_cons(const HybridEOS& eos, const Prim& p, double psi) {
    const double psi4 = psi * psi * psi * psi;
    const double v2   = psi4 * (p.vx * p.vx + p.vy * p.vy + p.vz * p.vz);
    if (!(v2 < 1.0)) PRIM_FATAL("prim_to_cons: v^2 = %.17g >= 1", v2);
    const double W   = 1.0 / std::sqrt(1.0 - v2);
    const double Pp  = eos.P(p.rho, p.u);
    const double rhh = p.rho * (1.0 + p.u) + Pp;      // rho h
    const double Z   = rhh * W * W;                   // rho h W^2
    Cons c;
    c.D   = p.rho * W;
    c.Sx  = Z * psi4 * p.vx;                          // S_i = Z v_i = Z psi^4 v^i
    c.Sy  = Z * psi4 * p.vy;
    c.Sz  = Z * psi4 * p.vz;
    c.tau = Z - Pp - c.D;
    return c;
}

Cons prim_to_cons_densitised(const HybridEOS& eos, const Prim& p, double psi) {
    Cons c = prim_to_cons(eos, p, psi);
    const double psi6 = std::pow(psi, 6.0);
    c.D *= psi6; c.Sx *= psi6; c.Sy *= psi6; c.Sz *= psi6; c.tau *= psi6;
    return c;
}

// =============================================================================
// statistics
// =============================================================================
void PrimStats::reset() { *this = PrimStats(); }

void PrimStats::merge(const PrimStats& o) {
    n_calls += o.n_calls; n_newton_iters += o.n_newton_iters;
    n_bisect_iters += o.n_bisect_iters;
    worst_iters = std::max(worst_iters, o.worst_iters);
    n_used_bisect += o.n_used_bisect; n_atmosphere += o.n_atmosphere;
    n_S_rescaled += o.n_S_rescaled;   n_tau_floored += o.n_tau_floored;
    n_u_clamped += o.n_u_clamped;     n_subcold += o.n_subcold;
    n_u_roundoff += o.n_u_roundoff;
    n_no_converge += o.n_no_converge; n_nonfinite += o.n_nonfinite;
    n_no_bracket += o.n_no_bracket;   n_rho_domain += o.n_rho_domain;
    n_bracket_widen += o.n_bracket_widen;
    n_atm_subdomain += o.n_atm_subdomain;
    dE_uclamp += o.dE_uclamp; dE_tau_floor += o.dE_tau_floor;
    dE_atmosphere += o.dE_atmosphere;
    dS_rescaled += o.dS_rescaled; dM_atmosphere += o.dM_atmosphere;
    dE_uclamp_legacy_density += o.dE_uclamp_legacy_density;
}

bool PrimStats::clean() const {
    return n_atmosphere == 0 && n_S_rescaled == 0 && n_tau_floored == 0
        && n_u_clamped == 0 && n_no_converge == 0 && n_nonfinite == 0
        && n_no_bracket == 0 && n_rho_domain == 0;
}

void ExactJStats::reset() { *this = ExactJStats(); }

void ExactJStats::merge(const ExactJStats& o) {
    n_calls += o.n_calls; n_same_metric += o.n_same_metric;
    n_thermal += o.n_thermal; n_cold += o.n_cold; n_subcold += o.n_subcold;
    n_root_failures += o.n_root_failures;
    n_branch_changes += o.n_branch_changes; n_negative_u += o.n_negative_u;
    n_density_domain += o.n_density_domain;
    n_noncausal += o.n_noncausal; n_lorentz_limit += o.n_lorentz_limit;
    n_newton_iters += o.n_newton_iters; n_bisect_iters += o.n_bisect_iters;
    worst_iters = std::max(worst_iters, o.worst_iters);
    max_normalized_residual = std::max(max_normalized_residual,
                                       o.max_normalized_residual);
    max_relative_bracket_width = std::max(max_relative_bracket_width,
                                           o.max_relative_bracket_width);
    min_target_u = std::min(min_target_u, o.min_target_u);
    min_causal_margin = std::min(min_causal_margin, o.min_causal_margin);
}

const char* prim_flags_string(int f) {
    static thread_local char buf[256];
    buf[0] = 0;
    if (f == 0) { std::strcpy(buf, "OK"); return buf; }
    if (f & PRIM_BISECT)      std::strcat(buf, "BISECT ");
    if (f & PRIM_ATMOSPHERE)  std::strcat(buf, "ATMOSPHERE ");
    if (f & PRIM_S_RESCALED)  std::strcat(buf, "S_RESCALED ");
    if (f & PRIM_TAU_FLOORED) std::strcat(buf, "TAU_FLOORED ");
    if (f & PRIM_U_CLAMPED)   std::strcat(buf, "U_CLAMPED ");
    if (f & PRIM_U_ROUNDOFF)  std::strcat(buf, "U_ROUNDOFF ");
    if (f & PRIM_SUBCOLD)     std::strcat(buf, "SUBCOLD ");
    if (f & PRIM_NO_CONVERGE) std::strcat(buf, "NO_CONVERGE ");
    if (f & PRIM_NONFINITE)   std::strcat(buf, "NONFINITE ");
    if (f & PRIM_NO_BRACKET)  std::strcat(buf, "NO_BRACKET ");
    if (f & PRIM_RHO_DOMAIN)  std::strcat(buf, "RHO_DOMAIN ");
    const size_t n = std::strlen(buf);
    if (n && buf[n - 1] == ' ') buf[n - 1] = 0;
    return buf;
}

// =============================================================================
// exact branchwise material jump (J)
// =============================================================================
namespace {

struct ExactJContext {
    const HybridEOS* eos = nullptr;
    ExactJInvariant invariant;
    double Dstar = 0.0, snorm = 0.0;
    double psi2 = 0.0, psi4 = 0.0, psi6 = 0.0;
    double rho_min = 0.0;
};

static bool exact_j_same_metric(const ExactJMetric& a, const ExactJMetric& b) {
    return a.alpha == b.alpha && a.psi == b.psi &&
           a.betax == b.betax && a.betay == b.betay && a.betaz == b.betaz;
}

static bool exact_j_metric_valid(const ExactJMetric& g) {
    return std::isfinite(g.alpha) && g.alpha > 0.0 &&
           std::isfinite(g.psi) && g.psi > 0.0 &&
           std::isfinite(g.betax) && std::isfinite(g.betay) &&
           std::isfinite(g.betaz);
}

static ExactJStatus exact_j_check_invariant(const HybridEOS& eos,
                                             const ExactJInvariant& q) {
    switch (q.tag) {
        case ExactJTag::Thermal:
            if (!std::isfinite(q.sigma) || !(q.sigma > 0.0) ||
                !std::isfinite(eos.Gamma_th) || !(eos.Gamma_th > 1.0))
                return ExactJStatus::InvalidInvariant;
            return ExactJStatus::Ok;
        case ExactJTag::Cold:
            return (q.sigma == 0.0 && std::isfinite(q.sigma))
                 ? ExactJStatus::Ok : ExactJStatus::InvalidInvariant;
        case ExactJTag::Subcold:
            return (std::isfinite(q.sigma) && q.sigma < 0.0)
                 ? ExactJStatus::Ok : ExactJStatus::InvalidInvariant;
    }
    return ExactJStatus::InvalidInvariant;
}

static ExactJStatus exact_j_make_context(const HybridEOS& eos,
                                          const ExactJInvariant& invariant,
                                          double Dstar, double sx, double sy,
                                          double sz, double psi,
                                          ExactJContext& c) {
    const ExactJStatus qi = exact_j_check_invariant(eos, invariant);
    if (qi != ExactJStatus::Ok) return qi;
    if (!std::isfinite(Dstar) || !(Dstar > 0.0) ||
        !std::isfinite(sx) || !std::isfinite(sy) || !std::isfinite(sz) ||
        !std::isfinite(psi) || !(psi > 0.0))
        return ExactJStatus::InvalidInput;

    c.eos = &eos; c.invariant = invariant; c.Dstar = Dstar;
    // A cohesive branch may carry a rho_valid_min too, so it is honoured on the
    // same line.  The test-vehicle cohesive Bag has a hard h=0 edge; StrangeBag
    // has a thermodynamic branch down to rho -> 0 and therefore stores zero.
    c.rho_min = (eos.kind == EosKind::PiecewisePoly || eos.cohesive())
              ? eos.rho_valid_min : 0.0;
    c.snorm = std::hypot(std::hypot(sx, sy), sz);
    c.psi2 = psi * psi;
    c.psi4 = c.psi2 * c.psi2;
    c.psi6 = c.psi4 * c.psi2;
    if (!std::isfinite(c.snorm) || !std::isfinite(c.psi2) ||
        !std::isfinite(c.psi4) || !std::isfinite(c.psi6) ||
        !(c.psi2 > 0.0) || !(c.psi4 > 0.0) || !(c.psi6 > 0.0) ||
        !std::isfinite(c.rho_min) || c.rho_min < 0.0)
        return ExactJStatus::InvalidInput;
    return ExactJStatus::Ok;
}

static ExactJStatus exact_j_eval(const ExactJContext& c, double rho,
                                  ExactJRootPoint& out) {
    ExactJRootPoint r;
    r.rho = rho;
    if (!std::isfinite(rho) || !(rho > 0.0)) {
        out = r; return ExactJStatus::InvalidInput;
    }
    if (c.rho_min > 0.0 && rho < c.rho_min) {
        out = r; return ExactJStatus::DensityDomain;
    }

    const HybridEOS& eos = *c.eos;
    double uc, Pc, dPc;
    if (eos.kind == EosKind::StrangeBag) {
        const StrangeColdPoint z = strange_cold_point(eos.strange, rho);
        uc = z.u; Pc = z.P; dPc = z.dPdrho;
    } else {
        uc = eos.u_cold(rho);
        Pc = eos.P_cold(rho);
        dPc = eos.dPcold_drho(rho);
    }
    if (!std::isfinite(uc) || !std::isfinite(Pc) || !std::isfinite(dPc) ||
        (!eos.cohesive() && Pc < 0.0) || dPc < 0.0) {
        out = r; return ExactJStatus::InvalidInput;
    }

    const double hc=eos.h(rho,uc);
    if (!std::isfinite(hc) || !(hc>0.0)) {
        out=r; return ExactJStatus::NonPositiveEnthalpy;
    }
    double dP = dPc;
    if (c.invariant.tag == ExactJTag::Thermal) {
        const double g = eos.Gamma_th;
        const double rp = std::pow(rho, g - 1.0);
        const double uth = c.invariant.sigma * rp;
        const double Pth = (g - 1.0) * rho * uth;
        r.u = uc + uth;
        r.P = Pc + Pth;
        // The material tag and sigma are authoritative.  A positive thermal
        // increment can be smaller than one ULP of total u, so evaluating h
        // through eos.h(rho, rounded_u) would erase stored heat.  The split
        // identity is exact for the hybrid Gamma-law thermal extension.
        r.h = hc + g*uth;
        dP += g * (g - 1.0) * uth;
    } else if (c.invariant.tag == ExactJTag::Cold) {
        r.u = uc; r.P = Pc; r.h=hc;
    } else {
        r.u = uc + c.invariant.sigma;
        r.P = Pc;
        r.h=hc+c.invariant.sigma;
    }
    if (!std::isfinite(r.u) || !std::isfinite(r.P) || !std::isfinite(r.h) ||
        !std::isfinite(dP)) {
        out = r; return ExactJStatus::InvalidInput;
    }
    const double ufl = (eos.cohesive() && uc < 0.0) ? uc : 0.0;
    if (!(r.u >= ufl)) {
        out = r; return ExactJStatus::NegativeInternalEnergy;
    }
    // Do not re-tag from rounded total u.  A sub-ULP thermal increment remains
    // stored in sigma and participates in h/P as soon as representable; later
    // positive increments accumulate instead of being silently discarded.
    if (!std::isfinite(r.h) || !(r.h > 0.0)) {
        out = r; return ExactJStatus::NonPositiveEnthalpy;
    }
    const double q = (c.snorm / r.h) / c.psi2;
    r.W = std::hypot(1.0, q);
    const double vmag = q / r.W;
    r.v2 = vmag * vmag;
    r.cs2 = dP / r.h;
    r.causal_margin = 1.0 - r.v2 * r.cs2;
    const double mass = c.psi6 * rho * r.W;
    r.mass_residual = mass - c.Dstar;
    r.mass_derivative = c.psi6 * r.W * r.causal_margin;
    out = r;
    if (!std::isfinite(r.W) || !std::isfinite(r.v2) ||
        !valid_relativistic_cs2(r.cs2) ||
        !std::isfinite(r.mass_residual) ||
        !std::isfinite(r.mass_derivative))
        return ExactJStatus::InvalidInput;
    if (!(r.causal_margin > 0.0) || !(r.mass_derivative > 0.0))
        return ExactJStatus::NonCausal;
    return ExactJStatus::Ok;
}

static double exact_j_bracket_width(double lo, double hi) {
    const double mid = lo + 0.5 * (hi - lo);
    return (hi - lo) / std::max(mid, 1.0e-14);
}

// Conservative number of bisections needed to meet the registered width gate.
// Using lo (rather than the moving midpoint) in the denominator leaves a small
// deterministic reserve for safeguarded Newton steps while preserving the
// <=64 hard cap at W_max=1000.
static int exact_j_bisections_needed(double lo, double hi, double tol) {
    const double target = tol * std::max(lo, 1.0e-14);
    const double width = hi - lo;
    if (!(width > target)) return 0;
    const double ratio = width / target;
    if (!std::isfinite(ratio)) return 1000000;
    return (int)std::ceil(std::log(ratio) / std::log(2.0));
}

} // anonymous namespace

ExactJStatus exact_j_invariant(const HybridEOS& eos, double rho, double u,
                               ExactJInvariant& out) {
    if (!std::isfinite(rho) || !(rho > 0.0) || !std::isfinite(u))
        return ExactJStatus::InvalidInput;
    if ((eos.kind == EosKind::PiecewisePoly || eos.cohesive()) &&
        (!std::isfinite(eos.rho_valid_min) || eos.rho_valid_min < 0.0 ||
         (eos.rho_valid_min > 0.0 && rho < eos.rho_valid_min)))
        return ExactJStatus::DensityDomain;
    const double uc = eos.u_cold(rho);
    if (!std::isfinite(uc)) return ExactJStatus::InvalidInput;
    const double ufl = (eos.cohesive() && uc < 0.0) ? uc : 0.0;
    if (!(u >= ufl))
        return ExactJStatus::NegativeInternalEnergy;
    const double du = u - uc;
    ExactJInvariant q;
    if (du > 0.0) {
        if (!std::isfinite(eos.Gamma_th) || !(eos.Gamma_th > 1.0))
            return ExactJStatus::InvalidInvariant;
        const double den = std::pow(rho, eos.Gamma_th - 1.0);
        q.tag = ExactJTag::Thermal;
        q.sigma = du / den;
    } else if (du < 0.0) {
        q.tag = ExactJTag::Subcold;
        q.sigma = du;
    } else {
        q.tag = ExactJTag::Cold;
        q.sigma = 0.0;
    }
    const ExactJStatus st = exact_j_check_invariant(eos, q);
    if (st == ExactJStatus::Ok) out = q;
    return st;
}

ExactJStatus exact_j_root_point(const HybridEOS& eos,
                                const ExactJInvariant& invariant,
                                double Dstar, double sx, double sy, double sz,
                                const ExactJMetric& metric, double rho,
                                ExactJRootPoint& out) {
    ExactJContext c;
    const ExactJStatus st = exact_j_make_context(eos, invariant, Dstar,
                                                  sx, sy, sz, metric.psi, c);
    if (st != ExactJStatus::Ok) { out = ExactJRootPoint(); return st; }
    return exact_j_eval(c, rho, out);
}

const char* exact_j_status_string(ExactJStatus status) {
    switch (status) {
        case ExactJStatus::Ok:                     return "OK";
        case ExactJStatus::SameMetric:             return "SAME_METRIC";
        case ExactJStatus::InvalidInput:           return "INVALID_INPUT";
        case ExactJStatus::InvalidInvariant:       return "INVALID_INVARIANT";
        case ExactJStatus::BranchChange:           return "BRANCH_CHANGE";
        case ExactJStatus::DensityDomain:          return "DENSITY_DOMAIN";
        case ExactJStatus::NegativeInternalEnergy: return "NEGATIVE_INTERNAL_ENERGY";
        case ExactJStatus::NonPositiveEnthalpy:    return "NONPOSITIVE_ENTHALPY";
        case ExactJStatus::NonCausal:              return "NONCAUSAL";
        case ExactJStatus::LorentzLimit:           return "LORENTZ_LIMIT";
        case ExactJStatus::NoBracket:              return "NO_BRACKET";
        case ExactJStatus::NoConvergence:          return "NO_CONVERGENCE";
    }
    return "UNKNOWN";
}

static ExactJStatus exact_j_solve(const HybridEOS& eos,
                                  const ExactJPolicy& policy,
                                  double Dstar, double sx, double sy,
                                  double sz,
                                  const ExactJInvariant& invariant,
                                  const ExactJMetric& source_metric,
                                  const ExactJMetric& target_metric,
                                  const Prim& source_prim, double source_eps,
                                  bool copy_same_metric,
                                  ExactJResult& out, ExactJStats* stats) {
    ExactJStats loc; loc.n_calls = 1;
    ExactJResult r;
    auto count_branch = [&]() {
        if (invariant.tag == ExactJTag::Thermal) ++loc.n_thermal;
        else if (invariant.tag == ExactJTag::Cold) ++loc.n_cold;
        else if (invariant.tag == ExactJTag::Subcold) ++loc.n_subcold;
    };
    auto finish = [&](ExactJStatus status) {
        r.iterations = r.newton_iters + r.bisect_iters;
        loc.n_newton_iters = r.newton_iters;
        loc.n_bisect_iters = r.bisect_iters;
        loc.worst_iters = r.iterations;
        if (std::isfinite(r.normalized_residual))
            loc.max_normalized_residual = r.normalized_residual;
        if (std::isfinite(r.relative_bracket_width))
            loc.max_relative_bracket_width = r.relative_bracket_width;
        if (status != ExactJStatus::Ok && status != ExactJStatus::SameMetric)
            ++loc.n_root_failures;
        if (status == ExactJStatus::BranchChange) ++loc.n_branch_changes;
        if (status == ExactJStatus::NegativeInternalEnergy) ++loc.n_negative_u;
        if (status == ExactJStatus::DensityDomain) ++loc.n_density_domain;
        if (status == ExactJStatus::NonCausal) ++loc.n_noncausal;
        if (status == ExactJStatus::LorentzLimit) ++loc.n_lorentz_limit;
        out = r;
        if (stats) stats->merge(loc);
        return status;
    };

    // REQUIRED literal early return.  In particular, do not reconstruct a
    // subcold state through u_th=max(0,...), and do not even evaluate the EOS.
    if (copy_same_metric && exact_j_same_metric(source_metric, target_metric)) {
        count_branch(); ++loc.n_same_metric;
        r.prim = source_prim; r.eps = source_eps; r.delta_eps = 0.0;
        return finish(ExactJStatus::SameMetric);
    }
    count_branch();

    if (!exact_j_metric_valid(source_metric) ||
        !exact_j_metric_valid(target_metric) ||
        !std::isfinite(source_eps) ||
        !std::isfinite(policy.residual_tol) || !(policy.residual_tol > 0.0) ||
        !std::isfinite(policy.bracket_tol) || !(policy.bracket_tol > 0.0) ||
        !std::isfinite(policy.W_max) || !(policy.W_max >= 1.0) ||
        policy.max_iters <= 0 || policy.max_iters > 64)
        return finish(ExactJStatus::InvalidInput);

    ExactJContext c;
    ExactJStatus status = exact_j_make_context(eos, invariant, Dstar,
                                                sx, sy, sz,
                                                target_metric.psi, c);
    if (status != ExactJStatus::Ok) return finish(status);

    const double Wvac = std::hypot(1.0, c.snorm / c.psi2);
    // Wvac assumes h>=1.  Bound strange matter has h=mu_B/m_b<1, so that
    // expression can lie BELOW the physical W and cut the root out of the
    // bracket.  A cohesive EOS instead uses the explicit Lorentz policy as the
    // proven bound.  The legacy h>=1 branches retain their old arithmetic.
    const double Wbound = eos.cohesive()
                        ? policy.W_max : std::min(Wvac, policy.W_max);
    const bool policy_limited = eos.cohesive() || Wbound < Wvac;
    double hi = Dstar / c.psi6;
    double lo = hi / Wbound;
    if (!std::isfinite(Wvac) || !std::isfinite(hi) || !std::isfinite(lo) ||
        !(hi > 0.0) || !(lo > 0.0))
        return finish(ExactJStatus::InvalidInput);

    // One outward ulp absorbs the D*/psi^6 multiply/divide round trip while
    // retaining the analytic bracket.  At the lower end, an outward ulp toward
    // zero is also a legal marker for the inadmissible part of a subcold branch.
    const double inf = std::numeric_limits<double>::infinity();
    if (c.rho_min > 0.0 && hi < c.rho_min)
        return finish(ExactJStatus::DensityDomain);
    const double lo_down = std::nextafter(lo, 0.0);
    const bool floor_limited = c.rho_min > 0.0 && c.rho_min >= lo_down;
    if (floor_limited) {
        lo = c.rho_min;
    } else {
        if (lo_down > 0.0) lo = lo_down;
    }
    hi = std::nextafter(hi, inf);
    r.rho_lo = lo; r.rho_hi = hi;

    ExactJRootPoint ph, pl;
    status = exact_j_eval(c, hi, ph);
    if (status != ExactJStatus::Ok) return finish(status);
    if (ph.W > policy.W_max) return finish(ExactJStatus::LorentzLimit);

    // The upper sign is analytic.  Tiny momentum can make W-1 round to zero;
    // advance a few ulps rather than reject an otherwise exact rest root.
    for (int k = 0; ph.mass_residual < 0.0 && k < 8; ++k) {
        hi = std::nextafter(hi, inf);
        status = exact_j_eval(c, hi, ph);
        if (status != ExactJStatus::Ok) return finish(status);
    }

    ExactJStatus slo = exact_j_eval(c, lo, pl);
    bool lo_admissible = (slo == ExactJStatus::Ok);
    if (!lo_admissible &&
        !(slo == ExactJStatus::NegativeInternalEnergy &&
          invariant.tag == ExactJTag::Subcold))
        return finish(slo);

    r.rho_lo = lo; r.rho_hi = hi;
    r.relative_bracket_width = exact_j_bracket_width(lo, hi);
    ExactJRootPoint best = ph;
    r.normalized_residual = std::fabs(ph.mass_residual) / Dstar;
    if (lo_admissible &&
        std::fabs(pl.mass_residual) < std::fabs(best.mass_residual)) {
        best = pl;
        r.normalized_residual = std::fabs(pl.mass_residual) / Dstar;
    }
    bool have_valid_lower_sign = lo_admissible && pl.mass_residual <= 0.0;
    if (have_valid_lower_sign &&
        r.normalized_residual <= policy.residual_tol &&
        r.relative_bracket_width <= policy.bracket_tol) {
        // The representable rest/tiny-momentum root can finish here.
    } else {
        if (ph.mass_residual < 0.0)
            return finish(ExactJStatus::NoBracket);
        if (lo_admissible && pl.mass_residual > 0.0) {
            if (floor_limited) return finish(ExactJStatus::DensityDomain);
            return finish(policy_limited ? ExactJStatus::LorentzLimit
                                         : ExactJStatus::NoBracket);
        }

        double x = source_prim.rho;
        if (!std::isfinite(x) || !(x > lo) || !(x < hi))
            x = lo + 0.5 * (hi - lo);
        ExactJRootPoint px;
        ExactJStatus sxstat = exact_j_eval(c, x, px);
        if (sxstat == ExactJStatus::NegativeInternalEnergy &&
            invariant.tag == ExactJTag::Subcold) {
            lo = x; lo_admissible = false;
        } else if (sxstat != ExactJStatus::Ok) {
            return finish(sxstat);
        } else {
            if (px.W > policy.W_max) return finish(ExactJStatus::LorentzLimit);
            if (std::fabs(px.mass_residual) < std::fabs(best.mass_residual))
                best = px;
            if (px.mass_residual <= 0.0) {
                lo = x; pl = px; lo_admissible = true;
                have_valid_lower_sign = true;
            } else {
                hi = x; ph = px;
            }
        }

        r.rho_lo = lo; r.rho_hi = hi;
        r.relative_bracket_width = exact_j_bracket_width(lo, hi);
        r.normalized_residual = std::fabs(best.mass_residual) / Dstar;

        while ((!have_valid_lower_sign ||
                r.normalized_residual > policy.residual_tol ||
                r.relative_bracket_width > policy.bracket_tol) &&
               r.newton_iters + r.bisect_iters < policy.max_iters) {
            const int used = r.newton_iters + r.bisect_iters;
            const int remaining = policy.max_iters - used;
            const int need_bisect = exact_j_bisections_needed(
                lo, hi, policy.bracket_tol);
            bool take_newton = (sxstat == ExactJStatus::Ok &&
                                px.mass_derivative > 0.0 &&
                                need_bisect < remaining);
            double xn = 0.0;
            if (take_newton) {
                xn = x - px.mass_residual / px.mass_derivative;
                if (!std::isfinite(xn) || !(xn > lo) || !(xn < hi))
                    take_newton = false;
            }
            if (take_newton) {
                ++r.newton_iters;
            } else {
                xn = lo + 0.5 * (hi - lo);
                ++r.bisect_iters;
            }
            if (!(xn > lo) || !(xn < hi)) break; // adjacent floating values
            x = xn;
            sxstat = exact_j_eval(c, x, px);
            if (sxstat == ExactJStatus::NegativeInternalEnergy &&
                invariant.tag == ExactJTag::Subcold) {
                lo = x; lo_admissible = false;
            } else if (sxstat != ExactJStatus::Ok) {
                return finish(sxstat);
            } else {
                if (px.W > policy.W_max)
                    return finish(ExactJStatus::LorentzLimit);
                if (std::fabs(px.mass_residual) < std::fabs(best.mass_residual))
                    best = px;
                if (px.mass_residual <= 0.0) {
                    lo = x; pl = px; lo_admissible = true;
                    have_valid_lower_sign = true;
                } else {
                    hi = x; ph = px;
                }
            }
            r.rho_lo = lo; r.rho_hi = hi;
            r.relative_bracket_width = exact_j_bracket_width(lo, hi);
            r.normalized_residual = std::fabs(best.mass_residual) / Dstar;
        }
        if (!have_valid_lower_sign && invariant.tag == ExactJTag::Subcold)
            return finish(ExactJStatus::NegativeInternalEnergy);
        if (r.normalized_residual > policy.residual_tol ||
            r.relative_bracket_width > policy.bracket_tol) {
            return finish(ExactJStatus::NoConvergence);
        }
    }

    if (best.W > policy.W_max) return finish(ExactJStatus::LorentzLimit);
    const double denom = best.h * best.W * c.psi4;
    if (!std::isfinite(denom) || !(denom > 0.0))
        return finish(ExactJStatus::InvalidInput);
    r.prim.rho = best.rho; r.prim.u = best.u; r.prim.P = best.P;
    r.prim.W = best.W;
    r.prim.vx = sx / denom; r.prim.vy = sy / denom; r.prim.vz = sz / denom;
    r.beta_dot_s = target_metric.betax * sx + target_metric.betay * sy +
                   target_metric.betaz * sz;
    r.B = best.h * best.W - best.P / (best.rho * best.W);
    r.eps = target_metric.alpha * r.B - r.beta_dot_s;
    r.delta_eps = r.eps - source_eps;
    r.tau_star = Dstar * (r.B - 1.0);
    r.causal_margin = best.causal_margin;
    if (!std::isfinite(r.prim.vx) || !std::isfinite(r.prim.vy) ||
        !std::isfinite(r.prim.vz) || !std::isfinite(r.B) ||
        !std::isfinite(r.beta_dot_s) || !std::isfinite(r.eps) ||
        !std::isfinite(r.delta_eps) || !std::isfinite(r.tau_star))
        return finish(ExactJStatus::InvalidInput);

    loc.min_target_u = best.u;
    loc.min_causal_margin = best.causal_margin;
    return finish(ExactJStatus::Ok);
}

ExactJStatus exact_j_apply(const HybridEOS& eos, const ExactJPolicy& policy,
                           double Dstar, double sx, double sy, double sz,
                           const ExactJInvariant& invariant,
                           const ExactJMetric& source_metric,
                           const ExactJMetric& target_metric,
                           const Prim& source_prim, double source_eps,
                           ExactJResult& out, ExactJStats* stats) {
    return exact_j_solve(eos, policy, Dstar, sx, sy, sz, invariant,
                         source_metric, target_metric, source_prim, source_eps,
                         true, out, stats);
}

ExactJStatus exact_j_reconstruct(const HybridEOS& eos,
                                 const ExactJPolicy& policy,
                                 double Dstar, double sx, double sy, double sz,
                                 const ExactJInvariant& invariant,
                                 const ExactJMetric& metric,
                                 const Prim& source_prim, double source_eps,
                                 ExactJResult& out, ExactJStats* stats) {
    return exact_j_solve(eos, policy, Dstar, sx, sy, sz, invariant,
                         metric, metric, source_prim, source_eps,
                         false, out, stats);
}

// =============================================================================
// the 1D reduction: P(x) and dP/dx on the correct EOS branch
// =============================================================================
// See xcfc_prim.hpp Sec. 2.  x = W, T = tau + D, rho = D/x.
// The branch is decided EXACTLY (no iteration) by evaluating u at P = P_cold.
//
// CANCELLATION.  The textbook form u = (T+P)/(Dx) - 1 - Px/D subtracts 1 from a
// number that is 1 + O(u), so it loses every digit of u when u is small — and
// the surface of a cold star has u down to 1e-12.  The algebraically identical
//
//     u = [ tau - (x-1) (D + P (x+1)) ] / (D x)
//
// has no such cancellation (at x = 1 it is exactly tau/D), and the same rewrite
// applied to the thermal numerator gives
//
//     N = P_cold + (Gamma_th-1) [ tau - D(x-1) - D u_cold x ] / x^2 .
//
// Both are used below.  What CANNOT be repaired this way is the residual
// sensitivity of u to roundoff in tau itself, du = dtau/(D x) with dtau ~ eps*tau
// and tau ~ D h W^2: for u << W^2 eps the recovered u is noise no matter how the
// arithmetic is arranged.  That floor is a property of the conserved-variable
// representation, not of this solver, and it is measured in the B2 report.
struct BranchEval { double P, dPdx; bool thermal; };

static inline BranchEval branch_eval(const HybridEOS& eos, double D, double tau, double x) {
    BranchEval b;
    const double T   = tau + D;
    const double xm1 = x - 1.0;
    const double rho = D / x;
    double Pc, uc, dPc;
    if (eos.kind == EosKind::StrangeBag) {
        // Primitive recovery queries all three cold quantities at the same rho.
        // Share the analytic n_B->mu inversion; doing it independently in each
        // accessor would triple the only transcendental work in this EOS.
        const StrangeColdPoint z = strange_cold_point(eos.strange, rho);
        Pc = z.P; uc = z.u; dPc = z.dPdrho;
    } else {
        Pc = eos.P_cold(rho);
        uc = eos.u_cold(rho);
        dPc = eos.dPcold_drho(rho);
    }
    // u that the tau equation implies if P were P_cold (cancellation-free form)
    const double u_at_Pc = (tau - xm1 * (D + Pc * (x + 1.0))) / (D * x);
    if (u_at_Pc <= uc) {
        // cold branch: u_th = 0 exactly, so P = P_cold(rho) with rho = D/x
        b.thermal = false;
        b.P    = Pc;
        b.dPdx = -dPc * D / (x * x);
        return b;
    }
    const double g  = eos.Gamma_th - 1.0;
    const double x2 = x * x, x3 = x2 * x;
    const double A  = eos.Gamma_th - g / x2;                       // > 0 always
    const double N  = Pc + g * (tau - D * xm1 - D * uc * x) / x2;
    const double Ap = 2.0 * g / x3;
    // d u_cold/dx = u_cold'(rho) drho/dx = (Pc/rho^2)(-D/x^2) = -Pc/D  (exact)
    const double Np = -dPc * D / x2 + g * (-2.0 * T / x3 + D / x2 + (Pc * x + D * uc) / x2);
    b.thermal = true;
    b.P    = N / A;
    b.dPdx = (Np * A - N * Ap) / (A * A);
    return b;
}

// u from (D, tau, x, P), cancellation-free.
static inline double u_from_root(double D, double tau, double x, double P) {
    return (tau - (x - 1.0) * (D + P * (x + 1.0))) / (D * x);
}

double prim_residual(const HybridEOS& eos, double D, double S2, double tau,
                     double x, double* dfdx, double* P_out, bool* thermal_branch) {
    const BranchEval b = branch_eval(eos, D, tau, x);
    const double Z = tau + D + b.P;
    const double x2 = x * x;
    // 1 - 1/x^2 written as (x-1)(x+1)/x^2: no cancellation as x -> 1.
    const double w  = (x - 1.0) * (x + 1.0) / x2;
    const double f = S2 - Z * Z * w;
    if (dfdx) *dfdx = -2.0 * Z * b.dPdx * w - 2.0 * Z * Z / (x2 * x);
    if (P_out) *P_out = b.P;
    if (thermal_branch) *thermal_branch = b.thermal;
    return f;
}

// hpp Sec. 3, generalised.  S2 = Z^2 (1 - 1/W^2) with Z = T + P, and P >= P_min
// for every admissible state of the EOS, so Z >= T + P_min and
//     1 - 1/W^2 = S2/Z^2 <= S2/(T+P_min)^2 ,
// which is a bound on W whenever T + P_min > 0 and S2 < (T+P_min)^2.  With
// P_min = 0 the expression is the shipped one and the ADDED +P_min is an exact
// no-op on every finite T.  A negative return means NO BOUND EXISTS for this
// state: the caller must refuse, not substitute something.
double prim_W_upper_bound(double D, double S2, double tau, double P_min) {
    const double T = tau + D + P_min;
    if (!(T > 0.0)) return -1.0;
    const double q2 = S2 / (T * T);
    if (!(q2 < 1.0)) return -1.0;
    return 1.0 / std::sqrt(1.0 - q2);
}

// =============================================================================
// THE ROOT BRACKET
// =============================================================================
// hpp Sec. 3 proves f(1) > 0 >= f(W_ub) with W_ub = 1/sqrt(1 - S2/T^2) FROM
// P >= 0.  That premise is not a property of the root find, it is a property of
// the EOS, and the moment a cold branch is cohesive it is FALSE: with P < 0 we
// have Z = T + P < T, so
//     1 - 1/W^2 = S2/Z^2 > S2/T^2 ,
// i.e. the true root lies strictly ABOVE the shipped bound for EVERY state with
// P < 0 and S2 > 0 -- not for a corner of them.  The shipped loop never
// evaluated f(hi), so the interval was assumed rather than checked: the iterate
// walked to `hi`, |dx| fell below tol*x there, and convergence was declared with
// no bit set.  Measured on the cohesive bag before this function existed: 8 of 8
// states on the plan's pre-registered grid and 187 of 480 on the full sweep came
// back wrong with NO flag, the worst by 40%.
//
// So the bracket is now BUILT AND VERIFIED rather than assumed:
//
//   P >= 0 EOS (P_min == 0: Poly, PiecewisePoly, truncated Bag):
//       the shipped expression, unchanged, and NO f(hi) re-check.  The re-check
//       is deliberately absent here: on an exactly pressureless state Z == T
//       identically, f(hi0) is the difference of two equal quantities and lands
//       on +-roundoff, so a numerical verification would fire the widening at
//       random and move the bisection path of runs that have no cohesion in
//       them at all.  For those states the sign change is a theorem; a theorem
//       does not need a floating-point vote.
//
//   P_min < 0:
//       W_ub = 1/sqrt(1 - S2/(T+P_min)^2), the smallest bound still PROVEN once
//       P can go negative (prim_W_upper_bound).  If it does not exist -- either
//       T + P_min <= 0 or S2 >= (T+P_min)^2 -- THE STATE IS REFUSED.  It is not
//       widened into: without the proven bound there is nothing to stop the
//       search swallowing a SECOND root.  That is not hypothetical; it was
//       measured on this EOS.  Deep below the surface, where h = 1 + u_bind +
//       (1/3)ln(rho/rho0) approaches zero, f has TWO roots in the physical
//       interval and both are genuine inversions of the same conserved state
//       (measured at rho = 0.05 rho0, |v| = 0.3: the physical root W = 1.048285
//       at rho = 0.05 rho0, and a companion at W = 1.00032, rho = 0.05240 rho0,
//       reproducing D, S_i and tau to roundoff).  f is positive at BOTH ends of
//       the physical interval there, so no bracket can isolate the physical
//       root and the honest answer is PRIM_NO_BRACKET.
//
//       The bound is additionally capped by the EOS's own domain: with
//       pol.rho_valid_refuse the search may not walk rho = D/x below
//       eos.rho_valid_min, so hi <= D/rho_valid_min.
//
//       The explicit f(hi) <= 0 verification then runs, because the analytic
//       bound is proven in exact arithmetic and evaluated in floating point,
//       and a state sitting on the bound can land the wrong side of zero.
//       BOUNDED GEOMETRIC WIDENING can cover that margin -- hi - 1 doubles, at
//       most pol.max_widen times and never past the cap -- but it is OFF BY
//       DEFAULT (pol.max_widen == 0), so the verification failing means the
//       state is refused.  The measurement behind that default is in the hpp:
//       on a correctly declared P_min the widening has never fired in any
//       measured arm, while on a P_min understated by only 10% even a single
//       doubling walks past the physical root onto the companion above and
//       returns it with no flag.
//
// Returns false for "no proven bracket"; the caller must then refuse and MUST
// NOT iterate.
static bool prim_build_bracket(const HybridEOS& eos, const PrimPolicy& pol,
                               double D, double S2u, double tau_use, double T,
                               double& hi_out, int& n_widen) {
    n_widen = 0;
    if (!eos.cohesive()) {
        hi_out = 1.0 / std::sqrt(1.0 - S2u / (T * T));   // shipped bound
        return true;
    }

    // Hard ceiling: the Lorentz-factor policy, and the EOS's density domain.
    double cap = pol.W_max;
    if (pol.rho_valid_refuse && eos.rho_valid_min > 0.0) {
        const double x_dom = D / eos.rho_valid_min;
        if (std::isfinite(x_dom) && x_dom < cap) cap = x_dom;
    }
    if (!(cap > 1.0) || !std::isfinite(cap)) return false;

    // A NEGATIVE RETURN IS THE ONLY "no bound" ANSWER.  hi == 1.0 exactly is
    // NOT one: it means S2/(T+P_min)^2 underflowed the subtraction, and since
    // Z >= T+P_min gives v^2 = S2/Z^2 <= S2/(T+P_min)^2, that state's true W is
    // 1 to machine precision.  With a non-zero max_widen the loop below seeds a
    // bracket from it (gap = 1e-16) and the solve returns 1; with the default
    // budget of 0 such a state is REFUSED instead, which is an over-refusal on a
    // state at rest and is accepted as the price of never guessing.  It is not
    // an abstract price and it is not zero -- but it was never paid in the
    // measured sweeps: on a correctly declared EOS the widening loop was entered
    // ZERO times in every arm, including two dense arms restricted to
    // |v| <= 0.01 and |v| <= 0.001 where this rounding is most likely, and the
    // OK/refused split there is identical at max_widen 0 and 4.
    double hi = prim_W_upper_bound(D, S2u, tau_use, eos.P_min);
    if (!(hi >= 1.0) || !std::isfinite(hi)) return false;   // no proven bound
    if (hi > cap) hi = cap;

    double fh = prim_residual(eos, D, S2u, tau_use, hi);
    while (fh > 0.0 && n_widen < pol.max_widen && hi < cap) {
        double gap = hi - 1.0;
        if (!(gap > 0.0)) gap = 1.0e-16;      // hi rounded to 1: seed the doubling
        hi = 1.0 + 2.0 * gap;
        if (hi > cap) hi = cap;
        ++n_widen;
        fh = prim_residual(eos, D, S2u, tau_use, hi);
    }
    if (!(fh <= 0.0) || !std::isfinite(fh)) return false;
    hi_out = hi;
    return true;
}

// =============================================================================
// recover_core
// =============================================================================
int recover_core(const HybridEOS& eos, const PrimPolicy& pol,
                 double D, double S2, double tau, double W_guess,
                 Prim& out, PrimStats* st, int* iters, double* S2_out,
                 double* Z_out, double w_cons, double alpha) {
    int flags = 0;
    int nnewt = 0, nbis = 0;
    PrimStats loc;                      // accumulated then merged, so `st` may be shared
    loc.n_calls = 1;

    // Accounting weights (hpp Sec. 5).  wE turns an undensitised energy DENSITY
    // into this particle's contribution to the caller's conserved energy.
    const double wE = w_cons * alpha;
    // The tau the state currently represents.  Every repair below records
    // w * (its own new - old) and then updates this, so the recorded amounts
    // are additive and their sum is exactly w_E (tau_final - tau_input) with no
    // double counting when two repairs fire on the same particle.
    double tau_ref = tau;

    auto finish = [&](int fl) {
        loc.n_newton_iters += nnewt;
        loc.n_bisect_iters += nbis;
        loc.worst_iters = nnewt + nbis;
        if (nbis > 0) loc.n_used_bisect = 1;
        if (st) st->merge(loc);
        if (iters) *iters = nnewt + nbis;
        return fl;
    };
    auto atmosphere = [&](int fl) {
        loc.n_atmosphere = 1;
        loc.dM_atmosphere += w_cons * (pol.rho_atm - (std::isfinite(D) ? D : 0.0));
        out.rho = pol.rho_atm;
        out.u   = eos.u_cold(pol.rho_atm);
        out.P   = eos.P_cold(pol.rho_atm);
        out.W   = 1.0;
        out.vx = out.vy = out.vz = 0.0;
        // Atmosphere at rest: tau = rho h W^2 - P - D = rho(1+u) + P - P - rho
        //                         = rho_atm u_cold(rho_atm).
        // A non-finite input has no meaningful "old", so it is charged against
        // zero, exactly as dM_atmosphere already does for D.
        const double tau_atm = pol.rho_atm * out.u;
        loc.dE_atmosphere += wE * (tau_atm -
                                   (std::isfinite(tau_ref) ? tau_ref : 0.0));
        tau_ref = tau_atm;
        if (S2_out) *S2_out = 0.0;
        if (Z_out)  *Z_out  = 0.0;
        // THE ATMOSPHERE IS NOT EXEMPT FROM THE EOS's DOMAIN.  rho_atm is a
        // numerical floor chosen by the policy, not a density the EOS was fitted
        // or derived at; on a cohesive branch it sits far below rho_valid_min,
        // where u_cold is large and the specific enthalpy is NEGATIVE, so the
        // reset state is not matter.
        //
        // COUNTED, NOT REFUSED, and the distinction is not cosmetic.  The
        // atmosphere reset is a REPAIR: it invents (rho_atm, u_cold, v = 0),
        // books dM_atmosphere and dE_atmosphere for it, and REQUIRES recover()
        // to re-synchronise the conserved state, or the ledger it just wrote
        // describes a change nobody made.  Raising PRIM_RHO_DOMAIN here made
        // that reset a refusal, which is a contradiction in both directions:
        // before the re-sync veto it returned a "refusal" carrying full
        // accounting and an overwritten Cons (measured: D = 0.5 rho_atm on a
        // cohesive bag returned [ATMOSPHERE RHO_DOMAIN] with D rewritten to
        // rho_atm and tau to 2.1666666588016439e-04), and after the veto it
        // would instead suppress the reset's own mandatory write-back.
        // rho_atm < rho_valid_min is a PROPERTY OF THE POLICY, not of the state
        // being recovered -- the same for every particle in the run -- so it is
        // reported as a count and the cohesive-aware floor that removes it is
        // Stage 3 (TOV surface events and floors).
        if (pol.rho_valid_refuse && eos.rho_valid_min > 0.0 &&
            pol.rho_atm < eos.rho_valid_min)
            loc.n_atm_subdomain = 1;
        return finish(fl | PRIM_ATMOSPHERE);
    };

    // (a) non-finite input --------------------------------------------------
    if (!std::isfinite(D) || !std::isfinite(S2) || !std::isfinite(tau) || S2 < 0.0) {
        loc.n_nonfinite = 1;
        return atmosphere(PRIM_NONFINITE);
    }
    // (b) atmosphere --------------------------------------------------------
    if (!(D > pol.rho_atm)) return atmosphere(0);

    // (c) tau floor ---------------------------------------------------------
    double tau_use = tau;
    // A negative tau is a repair condition for ordinary matter, but it is the
    // physical binding energy of absolutely stable self-bound matter.  On a
    // cohesive EOS retain it and let T>0 plus the P_min-aware bracket decide
    // admissibility.  cohesive() is false for every legacy production EOS, so
    // their arithmetic and repair flags are unchanged.
    if (pol.floor_tau && tau < 0.0 && !eos.cohesive()) {
        loc.n_tau_floored = 1;
        loc.dE_tau_floor += wE * (0.0 - tau);
        tau_use = 0.0; tau_ref = 0.0;
        flags |= PRIM_TAU_FLOORED;
    }
    const double T = tau_use + D;
    if (!(T > 0.0)) {                      // energy below rest mass: unrecoverable
        loc.n_tau_floored = 1;
        loc.dE_tau_floor += wE * (0.0 - tau_use);
        tau_ref = 0.0;
        return atmosphere(flags | PRIM_TAU_FLOORED);
    }

    // (d) momentum cap ------------------------------------------------------
    const double q_cap2 = 1.0 - 1.0 / (pol.W_max * pol.W_max);
    double S2u = S2;
    if (S2u > q_cap2 * T * T) {
        const double S2new = q_cap2 * T * T;
        loc.n_S_rescaled = 1;
        loc.dS_rescaled += w_cons * (std::sqrt(S2u) - std::sqrt(S2new));
        S2u = S2new;
        flags |= PRIM_S_RESCALED;
    }
    if (S2_out) *S2_out = S2u;

    // ---------------------------------------------------------------- solve
    double x;
    double hi0 = 0.0;
    int    n_widen = 0;
    const bool bracket_ok = (S2u > 0.0)
        ? prim_build_bracket(eos, pol, D, S2u, tau_use, T, hi0, n_widen)
        : true;
    loc.n_bracket_widen = n_widen;
    if (!(S2u > 0.0)) {
        x = 1.0;                            // fluid at rest: exact, no iteration
    } else if (!bracket_ok) {
        // (i) PRIM_NO_BRACKET -- A REFUSAL, NOT A MARCH.  No proven
        // sign-changing interval exists for this conserved state on this EOS,
        // so NO iteration is performed: iterating inside an unproven interval
        // is precisely the failure this bit exists to replace.  `out` is filled
        // from the evaluation point below purely so the caller can report the
        // state it refused on; it is NOT a solution, it is NOT flagged as a
        // repair (repairs re-synchronise the conserved state, which would write
        // this guess back into the evolution), and PRIM_REFUSED must be
        // rejected by the caller before any returned field is used.
        x = (pol.warm_start && std::isfinite(W_guess) && W_guess >= 1.0)
          ? W_guess : 1.0;
        if (x > pol.W_max) x = pol.W_max;
        loc.n_no_bracket = 1;
        flags |= PRIM_NO_BRACKET;
    } else {
        const double lo0 = 1.0;
        double lo = lo0, hi = hi0;
        // f(lo) = S2u > 0 and f(hi) <= 0 by construction (hpp Sec. 3): the sign
        // change is guaranteed, so bisection alone would already be safe.
        // Cold start (W_guess <= 0) uses hi0 itself: it is free, it is exact for
        // dust, and it approaches from the correct side.
        double xg = (pol.warm_start && W_guess > 0.0) ? W_guess : hi0;
        if (!(xg >= lo) || !std::isfinite(xg)) xg = lo;
        if (xg > hi) xg = hi;
        x = xg;

        double dxold = hi - lo, dx = dxold;
        double dfdx = 0.0;
        double f = prim_residual(eos, D, S2u, tau_use, x, &dfdx);
        // RESIDUAL-LEVEL CONVERGENCE.  At the root, f = S2 - Z^2(1-1/W^2) is the
        // difference of two quantities each equal to S2, so its roundoff level is
        // ~eps*S2.  Below that, further iteration (in particular further
        // bisection) only shuffles noise and can cost 40+ steps grinding the
        // bracket down to the |dx| tolerance.  Stopping on either criterion is
        // what keeps the worst case near the mean.
        // Three equivalent statements of "done", whichever fires first:
        //  (i)   the last step was smaller than tol*x;
        //  (ii)  the NEWTON CORRECTION f/f' is smaller than tol*x -- this is the
        //        one that matters, because it fires as soon as the iterate is
        //        within tol of the root even when the step that produced it was
        //        a bisection, and without it a bisection-heavy state grinds the
        //        bracket down for 40+ steps;
        //  (iii) |f| has reached its own roundoff level ~eps*S2, below which
        //        nothing further can be extracted.  (iii) is the binding one at
        //        large W, where f flattens: it leaves dx ~ eps S2/|f'| ~ eps x^3/2,
        //        which IS the intrinsic conditioning of the problem, not slack.
        const double f_scale = 2.0 * 2.220446049250313e-16 * S2u;
        bool converged = (std::fabs(f) <= f_scale);
        if (!converged && dfdx != 0.0 && std::fabs(f / dfdx) <= pol.tol * x) {
            const double xn0 = x - f / dfdx;
            if (std::isfinite(xn0) && xn0 > lo && xn0 < hi) x = xn0;
            converged = true;
        }
        const int maxit = pol.max_newton + pol.max_bisect;
        for (int it = 0; it < maxit && !converged; ++it) {
            // Maintain the INVARIANT f(lo) > 0, f(hi) <= 0.  Note this is valid
            // whether or not f is monotone: it only ever narrows an interval that
            // still contains a sign change, so bisection always converges to A
            // root.  (Uniqueness is a separate claim, scanned in the test driver.)
            if (f > 0.0) { if (x > lo) lo = x; }
            else         { if (x < hi) hi = x; }

            bool bisect = (nnewt >= pol.max_newton);
            double xn = x;
            if (!bisect) {
                if (dfdx == 0.0 || !std::isfinite(dfdx)) bisect = true;
                else {
                    xn = x - f / dfdx;
                    // Newton out of bracket, or not halving fast enough -> bisect.
                    // The "not halving fast enough" test is skipped on the first
                    // step, where dxold is the whole (possibly tiny) initial
                    // bracket and would reject a perfectly good Newton step.
                    if (!std::isfinite(xn) || xn <= lo || xn >= hi ||
                        (it > 0 && std::fabs(2.0 * f) > std::fabs(dxold * dfdx)))
                        bisect = true;
                }
            }
            dxold = dx;
            if (bisect) { xn = 0.5 * (lo + hi); ++nbis; }
            else                                 ++nnewt;
            dx = xn - x;
            x  = xn;
            if (std::fabs(dx) <= pol.tol * x) { converged = true; break; }
            f = prim_residual(eos, D, S2u, tau_use, x, &dfdx);
            if (std::fabs(f) <= f_scale) { converged = true; break; }
            if (dfdx != 0.0 && std::fabs(f / dfdx) <= pol.tol * x) {
                // APPLY the pending correction before stopping — it is already
                // paid for (f and dfdx are in hand) and it converts a tol-level
                // answer into a machine-level one for free.
                const double xn2 = x - f / dfdx;
                if (std::isfinite(xn2) && xn2 > lo && xn2 < hi) x = xn2;
                converged = true; break;
            }
        }
        if (nbis > 0) flags |= PRIM_BISECT;
        if (!converged) { loc.n_no_converge = 1; flags |= PRIM_NO_CONVERGE; }
    }

    // ---------------------------------------------------- primitives at x = W
    // POLISH.  v, not W, is the accurately recoverable velocity variable: the
    // converged relation is |v| = sqrt(S2)/Z exactly, and evaluating it directly
    // costs nothing and is cancellation-free, whereas reconstructing v from W via
    // v = sqrt(1 - 1/W^2) loses all precision when W - 1 is below eps (a star
    // moving at 1e-6 c has W - 1 = 5e-13, which is 4 digits from the roundoff
    // level of W itself).  So take v from S2/Z, rebuild W from v, and evaluate
    // rho, P, u at that W.  The shift from the root x is O(eps).
    //
    // TWO GUARDS, both no-ops for every EOS with P >= 0 and both required once
    // P can be negative:
    //   - the polish is skipped entirely on a refusal.  x is then an evaluation
    //     point, not a root, and |v| = sqrt(S2)/Z is not the relation anything
    //     solved; polishing it would dress a refusal up as an answer.
    //   - Z0 = T + P must be POSITIVE.  Z = rho h W^2 is positive for matter,
    //     but T + P(x) evaluated at an arbitrary x on a cohesive branch is not:
    //     P is bounded below by P_min, and T + P_min can be <= 0.  The shipped
    //     line divides by Z0^2, so a non-positive Z0 turns the polish into a
    //     silent producer of a wrong v2 (Z0 = 0 gives an infinity that the
    //     q_cap2 clamp then quietly converts into the W_max ceiling).  With
    //     P >= 0 and T > 0 -- both already established above -- Z0 > 0 always
    //     holds and this guard cannot change anything.
    if (!(flags & PRIM_NO_BRACKET)) {
        const double Z0 = T + branch_eval(eos, D, tau_use, x).P;
        if (Z0 > 0.0) {
        double v2 = S2u / (Z0 * Z0);
        if (!(v2 >= 0.0)) v2 = 0.0;
        if (v2 > q_cap2)  v2 = q_cap2;
        const double xp = 1.0 / std::sqrt(1.0 - v2);
        if (std::isfinite(xp) && xp >= 1.0) x = xp;
        }
    }
    const double rho = D / x;
    const BranchEval b = branch_eval(eos, D, tau_use, x);
    double Pp = b.P;
    double u  = u_from_root(D, tau_use, x, Pp);
    // Z = rho h W^2 = tau + D + P, taken BEFORE the u clamp below so that
    // |v| = sqrt(S2)/Z is exactly the relation the root find solved.  (The clamp
    // does not change P — u < 0 <= u_cold means the cold branch was taken — but
    // it does change Z, and using the post-clamp Z would leave v inconsistent
    // with the returned W.)
    if (Z_out) *Z_out = tau_use + D + Pp;

    // THE FLOOR THE REPAIR POLICY IS CENTRED ON.  u_cold is needed by both the
    // clamp and the sub-cold test, so it is evaluated once here.
    //
    // The shipped floor is 0, which is right for every EOS whose cold branch
    // has u_cold >= 0 -- and wrong the moment it does not.  For an absolutely
    // stable self-bound branch u_cold(rho_s) is the BINDING ENERGY per unit
    // rest mass and is negative (the plan measures -0.0629, -0.1089 and -0.1634
    // for three published parameter sets), so a floor at 0 would clamp EVERY
    // particle on EVERY step and inject the binding energy back into the star.
    // The floor is therefore u_cold where u_cold itself is negative:
    //     u_floor = (EOS declares P_min < 0 and u_cold < 0) ? u_cold : 0 .
    // The gate is the EOS's declared P_min, not the sign of u_cold alone, so an
    // EOS that has not declared cohesion keeps the shipped policy exactly.
    // With u_floor == 0 every line below is the shipped line with a variable
    // holding the literal zero.
    //
    // THE POLICY LIVES IN ONE PLACE, HybridEOS::u_floor, and is called rather
    // than re-inlined here: two copies of a repair floor are two things that can
    // drift, and this one is the single number Stage 4's quark branch will be
    // built on.  The cost is one extra u_cold evaluation only on a cohesive EOS;
    // legacy production kinds still return before that evaluation.  uc is still
    // needed below for the sub-cold interval.
    const double uc  = eos.u_cold(rho);
    const double ufl = eos.u_floor(rho);

    // (e) u >= u_floor clamp, ACCOUNTED (SPEC Sec. 17's E_uclamp convention) --
    if (u < ufl && pol.clamp_u) {
        // Roundoff band of u itself: an exactly cold state cannot do better than
        // this, and calling that a "clamp" would make the counter fire every step
        // on a relaxed star (or on any dust particle below the bag surface).
        // Two contributions, both measured in T1 and both irreducible:
        //   (i)  roundoff in tau,  du ~ eps |tau| / (D W);
        //   (ii) the residual-limited error in W, dW ~ eps S2/|df/dW| ~ eps W^3/2,
        //        fed through du/dW = (D + 2 P W)/(D W).  (ii) dominates at large W.
        // RECALIBRATED FOR A COHESIVE BRANCH, in two places, both no-ops where
        // P >= 0 and u_floor == 0:
        //   - P enters (i) and (ii) as a MAGNITUDE.  The shipped form uses P
        //     itself, which is the same number while P >= 0 but cancels against
        //     D once P is negative and can drive the whole estimate to zero (or
        //     below it), turning an honest roundoff-level clamp into a reported
        //     genuine one.  |P| is the size of the term the error propagates
        //     through, so |P| is what belongs here.
        //   - the floor itself carries roundoff.  u is compared against u_floor,
        //     not against an exact zero, and u_floor = u_cold(rho) is a computed
        //     transcendental whose own error is ~eps|u_cold| -- which on this
        //     branch is not small (u_cold ~ rho0/(3 rho) deep below the
        //     surface).  Without that term every sub-surface particle would
        //     report a genuine clamp at the level of its own arithmetic noise.
        const double eps_m = 2.220446049250313e-16;
        const double Pn = std::fabs(Pp);
        const double du_noise = 16.0 * eps_m * (std::fabs(tau_use) + D + 2.0 * Pn * x) / (D * x)
                              +  8.0 * eps_m * x * x * (D + 2.0 * Pn * x) / D
                              + 16.0 * eps_m * std::fabs(ufl);
        // ENERGY ADDED.  The clamp raises h by |u| at fixed rho, W and P, so the
        // conserved energy density moves by dtau = rho W^2 |u| = D x |u| and the
        // ENERGY handed to the state is wE * D * x * |u|.  With the SPH weights
        // (hpp Sec. 5) that is m_a alpha_a W_a |u_a|.  The pre-2026-07 code
        // recorded the bare D*|u|, missing BOTH the volume and the factor x; the
        // resulting total was wrong by 0.26x-7.2x depending on where in the star
        // the clamps happened, and it was being thresholded against a mass.
        loc.dE_uclamp += wE * D * x * (ufl - u);
        loc.dE_uclamp_legacy_density += D * (ufl - u);   // the old, broken line
        tau_ref += D * x * (ufl - u);
        if (ufl - u <= du_noise) { loc.n_u_roundoff = 1; flags |= PRIM_U_ROUNDOFF; }
        else                     { loc.n_u_clamped  = 1; flags |= PRIM_U_CLAMPED;  }
        u  = ufl;
        Pp = eos.P(rho, u);                   // == P_cold(rho): u <= u_floor <= u_cold
    }
    // (f) sub-cold: counted, NOT modified -------------------------------------
    // The interval is [u_floor, u_cold).  It is the shipped [0, u_cold) for
    // every EOS with u_cold >= 0, and it is EMPTY where u_cold < 0 -- which is
    // the correct answer there and not an accident: with u_floor = u_cold the
    // cold branch IS the floor, so no state can sit below the cold curve and
    // above the floor at the same time.  Without this the counter would fire on
    // every quark particle on every step and mean nothing.
    if (u >= ufl && u < uc) { loc.n_subcold = 1; flags |= PRIM_SUBCOLD; }

    // (j) EOS DENSITY DOMAIN -- refusal, DEFAULT OFF (pol.rho_valid_refuse).
    // rho_valid_min is the EOS's own statement of where its cold branch stops
    // describing matter: the crust floor of a piecewise-polytrope fit, or the
    // density at which a cohesive branch's specific enthalpy reaches zero.
    // The shipped behaviour is to return the extrapolated state, and every
    // archived receipt depends on that, so this refusal is opt-in per policy
    // rather than a property of the EOS.  It is a REFUSAL and not a repair: no
    // density is invented, the state is handed back with the bit set.
    if (pol.rho_valid_refuse && eos.rho_valid_min > 0.0 && rho < eos.rho_valid_min) {
        loc.n_rho_domain = 1;
        flags |= PRIM_RHO_DOMAIN;
    }

    out.rho = rho;
    out.u   = u;
    out.P   = Pp;
    out.W   = x;
    return finish(flags);
}

// =============================================================================
// vector wrappers
// =============================================================================
// v^i = gamma^ij S_j / Z = psi^-4 S_i / Z, with Z = rho h W^2 rebuilt from the
// recovered primitives.  This is the DEFINING relation S_i = Z v_i evaluated
// directly, so it is exact to roundoff at any velocity — in particular it does
// NOT go through v = sqrt(1 - 1/W^2), which is worthless below v ~ 1e-8.
static inline void fill_velocity(Prim& p, double Sx, double Sy, double Sz,
                                 double scale, double psi4, double Z) {
    if (!(Z > 0.0)) { p.vx = p.vy = p.vz = 0.0; return; }
    const double s = scale / (psi4 * Z);
    p.vx = s * Sx; p.vy = s * Sy; p.vz = s * Sz;
}

int recover(const HybridEOS& eos, const PrimPolicy& pol,
            Cons& c, double psi, Prim& p, PrimStats* st, int* iters,
            double w_cons, double alpha) {
    if (!(psi > 0.0) || !std::isfinite(psi))
        PRIM_FATAL("recover: psi = %.17g is not a positive finite conformal factor", psi);
    const double psi4 = psi * psi * psi * psi;
    const double Sflat = c.Sx * c.Sx + c.Sy * c.Sy + c.Sz * c.Sz;
    const double S2 = Sflat / psi4;                 // gamma^ij S_i S_j
    double S2u = S2, Z = 0.0;
    const double Wg = pol.warm_start ? p.W : -1.0;
    const int flags = recover_core(eos, pol, c.D, S2, c.tau, Wg, p, st, iters,
                                   &S2u, &Z, w_cons, alpha);

    if (flags & PRIM_ATMOSPHERE) {
        if (st && std::isfinite(S2) && S2 > 0.0)
            st->dS_rescaled += w_cons * std::sqrt(S2);
        p.vx = p.vy = p.vz = 0.0;
    } else if (flags & PRIM_NO_BRACKET) {
        // NO VELOCITY EXISTS ON THIS PATH, so none is returned.  v = S/(psi^4 Z)
        // is exact only because Z = rho h W^2 came out of a CONVERGED solve of
        // f(W) = 0; on PRIM_NO_BRACKET nothing was solved and Z is the EOS
        // evaluated at the un-solved evaluation point recover_core hands back
        // for reporting.  That Z is not bounded below by sqrt(S2), so the
        // quotient is not bounded by c: MEASURED on make_bag_cohesive(6.5e-4,
        // 0, 1.75) with default policy over a 10004-state evolution-shaped
        // conserved grid (D = 0.01..1.0 rho_s, tau/D in [-1%,+1%], |S|/D in
        // {0.01,0.05,0.10,0.30}), 274 states returned |v| >= 1, worst |v| =
        // 47.547865533416399, and EVERY ONE of them carried PRIM_NO_BRACKET.
        // A superluminal v is not a conservative report, it is a landmine: any
        // downstream prim_to_cons on it calls PRIM_FATAL and exits the process,
        // which is how a refusal used to kill a run (v^2 = 2260.8 on
        // D = 1.6327261804812267e-4, tau = -1.6327261804812267e-06,
        // Sx = 4.89817854144368e-05).  Zero is the honest "not computed": the
        // refusal bit, not this field, is the answer, and rho/u/P/W still carry
        // the evaluation point the caller has to report.  Note that (W, v) is
        // then NOT a consistent pair -- W is the evaluation point's and v is
        // zero.  That is deliberate and it is safe in the one direction that
        // matters: prim_to_cons rebuilds W from v, so even a caller that
        // wrongly forwards this state produces a state at rest instead of
        // exiting the process.  It is still not a state; it is a report.
        p.vx = p.vy = p.vz = 0.0;
    } else {
        // If the momentum was capped, S_i is scaled by sqrt(S2u/S2) first.
        const double scale = (S2u == S2) ? 1.0 : std::sqrt(S2u / S2);
        fill_velocity(p, c.Sx, c.Sy, c.Sz, scale, psi4, Z);
    }
    // Any repair CHANGES the physical content, so re-synchronise the conserved
    // state with the repaired primitive: on exit (c, p) are always a consistent
    // pair, and the amounts injected/removed are recorded in PrimStats.
    //
    // A REFUSAL VETOES THAT RE-SYNCHRONISATION, and testing PRIM_REPAIRED alone
    // did not deliver it.  The tau floor (c) and the momentum cap (d) run BEFORE
    // the bracket is built, so PRIM_TAU_FLOORED / PRIM_S_RESCALED routinely
    // co-occur with PRIM_NO_BRACKET -- 3840 of the 7860 refusals on the grid
    // above -- and each of those wrote prim_to_cons(evaluation point) over the
    // caller's conserved state, i.e. wrote back exactly the guess the refusal
    // exists to prevent (one measured case: Sx 1.7371980724307586e-08 -> -0,
    // all momentum destroyed, tau -6.5e-08 -> -4.2e-21).  The refusal is the
    // stronger statement and wins.
    //
    // WHAT THE PrimStats AMOUNTS MEAN ON A REFUSED CALL, stated so no budget is
    // closed across one by accident: dE_tau_floor / dS_rescaled / dE_uclamp
    // accumulated before the refusal describe what the INTERNAL evaluation did
    // to (tau_use, S2u), and since `c` is now left untouched they are NOT
    // applied to any conserved state.  They are diagnostics.  PrimStats::clean()
    // fails on both refusal bits and every caller counts them with the repairs
    // (xcfc_evolve.cpp reject_mask / repair_count), so a refused call stops the
    // caller rather than being carried into a ledger.
    if ((flags & PRIM_REPAIRED) && !(flags & PRIM_REFUSED))
        c = prim_to_cons(eos, p, psi);
    return flags;
}

int recover_densitised(const HybridEOS& eos, const PrimPolicy& pol,
                       Cons& c, double psi, Prim& p, PrimStats* st, int* iters,
                       double w_cons, double alpha) {
    const double psi6 = std::pow(psi, 6.0);
    Cons u; u.D = c.D / psi6; u.Sx = c.Sx / psi6; u.Sy = c.Sy / psi6;
    u.Sz = c.Sz / psi6; u.tau = c.tau / psi6;
    const int flags = recover(eos, pol, u, psi, p, st, iters, w_cons, alpha);
    // Same veto as recover(), and it has to be repeated here rather than
    // inherited: on a refusal recover() leaves `u` at the undensitised input, so
    // multiplying it back would be a no-op only up to the psi^6 round trip.  The
    // caller's densitised state is left BIT-identical instead.
    if ((flags & PRIM_REPAIRED) && !(flags & PRIM_REFUSED)) {
        c.D = u.D * psi6; c.Sx = u.Sx * psi6; c.Sy = u.Sy * psi6;
        c.Sz = u.Sz * psi6; c.tau = u.tau * psi6;
    }
    return flags;
}

int recover_densitised_view(const HybridEOS& eos, const PrimPolicy& pol,
                            const Cons& c, double psi, Prim& p,
                            PrimStats* st, int* iters,
                            double w_cons, double alpha) {
    Cons scratch = c;
    return recover_densitised(eos, pol, scratch, psi, p, st, iters,
                              w_cons, alpha);
}

int recover_batch(const HybridEOS& eos, const PrimPolicy& pol,
                  std::vector<Cons>& cons, const double* psi,
                  std::vector<Prim>& prim, PrimStats& st,
                  std::vector<int>* flags) {
    const size_t n = cons.size();
    if (prim.size() != n) prim.resize(n);
    if (flags) flags->assign(n, 0);
    int all = 0;
#ifdef _OPENMP
#pragma omp parallel
    {
        PrimStats tl; int mine = 0;
#pragma omp for schedule(static)
        for (long long i = 0; i < (long long)n; ++i) {
            const int f = recover_densitised(eos, pol, cons[i], psi ? psi[i] : 1.0,
                                             prim[i], &tl, nullptr);
            if (flags) (*flags)[i] = f;
            mine |= f;
        }
#pragma omp critical
        { st.merge(tl); all |= mine; }
    }
#else
    for (size_t i = 0; i < n; ++i) {
        const int f = recover_densitised(eos, pol, cons[i], psi ? psi[i] : 1.0,
                                         prim[i], &st, nullptr);
        if (flags) (*flags)[i] = f;
        all |= f;
    }
#endif
    return all;
}

} // namespace xcfc
