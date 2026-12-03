// =============================================================================
// xcfc_tov — implementation.  ROADMAP #8, STAGE B1.  See xcfc_tov.hpp.
// =============================================================================
#include "xcfc_tov.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <limits>
#include <algorithm>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace xcfc {

static const double PI = 3.14159265358979323846;

#define XCHECK(cond, ...) do { if (!(cond)) { \
    std::fprintf(stderr, "xcfc_tov CHECK FAILED (%s:%d): %s\n  ", \
                 __FILE__, __LINE__, #cond); \
    std::fprintf(stderr, __VA_ARGS__); std::fprintf(stderr, "\n"); \
    std::exit(1); } } while (0)

// ------------------------------------------------------------------- EOS
// The cold branch of xcfc::HybridEOS, read through the fixed mapping documented
// in xcfc_tov.hpp.  These three wrappers exist so the TOV right-hand side reads
// as the textbook equations and so the mapping is written down exactly once.
static inline double tov_P   (const HybridEOS& e, double rho) {
    return e.P_cold(rho);
}
static inline double tov_dPdrho(const HybridEOS& e, double rho) {
    return e.dPcold_drho(rho);
}
static inline double tov_eps (const HybridEOS& e, double rho) {
    return e.eps(rho, e.u_cold(rho));           // rho (1 + u_cold)
}

// -------------------------------------------------------------- TOV star
size_t TOVStar::locate(double rb) const {
    if (rbar.empty()) return 0;
    if (rb <= rbar.front()) return 0;
    if (rb >= rbar.back())  return rbar.size() - 1;
    size_t lo = 0, hi = rbar.size() - 1;
    while (hi - lo > 1) {
        size_t mid = (lo + hi) / 2;
        if (rbar[mid] <= rb) lo = mid; else hi = mid;
    }
    return lo;
}

static double interp_at(const std::vector<double>& xs,
                        const std::vector<double>& ys, size_t i, double x) {
    if (i + 1 >= xs.size()) return ys.back();
    const double dx = xs[i + 1] - xs[i];
    if (dx <= 0.0) return ys[i];
    const double t = (x - xs[i]) / dx;
    return ys[i] + t * (ys[i + 1] - ys[i]);
}

double TOVStar::psi_at(double rb) const {
    if (rb >= Rbar) return psi_ext(rb);
    if (rb <= rbar.front()) return psiv.front();
    return interp_at(rbar, psiv, locate(rb), rb);
}
double TOVStar::alpha_at(double rb) const {
    if (rb >= Rbar) return alpha_ext(rb);
    if (rb <= rbar.front()) return alphav.front();
    return interp_at(rbar, alphav, locate(rb), rb);
}
double TOVStar::dpsi_at(double rb) const {
    if (rb >= Rbar) return -0.5 * M / (rb * rb);
    if (rb <= rbar.front()) return dpsiv.front();
    return interp_at(rbar, dpsiv, locate(rb), rb);
}
double TOVStar::dalpha_at(double rb) const {
    if (rb >= Rbar) {
        // alpha = (1-x)/(1+x), x = M/(2 rb);  dalpha/drb = 2 x / (rb (1+x)^2)
        const double x = 0.5 * M / rb;
        return 2.0 * x / (rb * (1.0 + x) * (1.0 + x));
    }
    if (rb <= rbar.front()) return dalphav.front();
    return interp_at(rbar, dalphav, locate(rb), rb);
}
double TOVStar::rho_at(double rb) const {
    if (rb >= Rbar) return 0.0;
    if (rb <= rbar.front()) return rho.front();
    return interp_at(rbar, rho, locate(rb), rb);
}
double TOVStar::rbar_at_m0frac(double f) const {
    const double target = f * m0.back();
    if (target <= m0.front()) return rbar.front();
    if (target >= m0.back())  return Rbar;
    size_t lo = 0, hi = m0.size() - 1;
    while (hi - lo > 1) {
        size_t mid = (lo + hi) / 2;
        if (m0[mid] <= target) lo = mid; else hi = mid;
    }
    const double dm = m0[lo + 1] - m0[lo];
    const double t = (dm > 0.0) ? (target - m0[lo]) / dm : 0.0;
    return rbar[lo] + t * (rbar[lo + 1] - rbar[lo]);
}

// ---------------------------------------------------------------- TOV RK4
// State y = (m, rho, Phi, ln rbar, m0).
//   dm/dr     = 4 pi r^2 eps
//   dP/dr     = -(eps + P)(m + 4 pi r^3 P) / (r (r - 2m))
//   drho/dr   = (dP/dr) / (dP/drho)
//   dPhi/dr   = (m + 4 pi r^3 P) / (r (r - 2m))
//   dm0/dr    = 4 pi r^2 rho / sqrt(1 - 2m/r) <-- PROPER volume element
//
// THE ISOTROPIC TRANSFORMATION, and the trap in it.  The defining ODE is
//     d ln(rbar) / dr = 1 / (r sqrt(1 - 2m/r))
// which is SINGULAR at r -> 0 (it behaves like 1/r).  Integrating ln(rbar)
// itself from r = dr therefore takes a step of relative size 1 across the
// singular region: RK4 on 1/r over [dr, 2dr] returns 0.694444 for a true
// increment of ln 2 = 0.693147, an error of 1.3e-3.  That error is a CONSTANT
// offset for every point outside the first few, so the surface rescaling
// silently absorbs it -- and then re-imposes it, with the wrong sign, on the
// innermost points.  The observable symptom is a ~1e-3 relative error in the
// CENTRAL psi and a completely wrong dpsi/drbar near r = 0, while every
// integral check still passes (both sides of a Gauss law vanish at the centre,
// so the error hides there).  It was caught by comparing the analytic
// dpsi/drbar against a finite difference of the table, which disagreed by a
// factor of 134.
//
// The fix is to integrate the REGULAR part.  With w = ln(rbar) - ln(r),
//     dw/dr = (1/r) (1/sqrt(1 - 2m/r) - 1)  ->  (4 pi/3) eps_c r   as r -> 0,
// which is smooth and vanishes at the origin, so w(dr) = 0 is correct to
// O(dr^2) and RK4 is fourth-order everywhere.  Then rbar = scale * r * e^w.
void tov_build(TOVStar& s, const HybridEOS& eos, double rhoc,
               double rho_floor_frac, int dr_div) {
    XCHECK(rhoc > 0.0, "tov_build: rhoc = %.8g", rhoc);
    const bool finite_surface = eos.kind == EosKind::StrangeBag;
    XCHECK(eos.kind == EosKind::Poly || eos.kind == EosKind::PiecewisePoly ||
           finite_surface,
           "tov_build: EOS kind %d has no registered unique stellar-surface "
           "event", (int)eos.kind);
    s = TOVStar();
    s.eos = eos;
    s.rhoc = rhoc;

    const double rho_surface = finite_surface ? eos.surface_rho() : 0.0;
    XCHECK(!finite_surface ||
           (std::isfinite(rho_surface) && rho_surface > 0.0 &&
            rhoc > rho_surface && std::fabs(tov_P(eos,rho_surface)) <=
            256.0*std::numeric_limits<double>::epsilon()*
            std::max(std::fabs(tov_eps(eos,rho_surface)),1.0)),
           "tov_build: invalid StrangeBag surface/rhoc (rho_s=%.17g, "
           "rhoc=%.17g, P_s=%.17g)", rho_surface, rhoc,
           tov_P(eos,rho_surface));

    const double dPdrhoc=tov_dPdrho(eos,rhoc);
    const double sound2c=eos.cs2_cold(rhoc);
    XCHECK(std::isfinite(dPdrhoc) && dPdrhoc>0.0,
           "tov_build: dP/drho = %.8g at rhoc = %.8g",dPdrhoc,rhoc);
    XCHECK(valid_relativistic_cs2(sound2c),
           "tov_build: inadmissible relativistic cs2 = %.17g at rhoc = %.17g",
           sound2c,rhoc);
    const double a  = std::sqrt(dPdrhoc / (4.0 * PI * rhoc)); // length scale
    const double dr = a / dr_div;
    const double rho_floor = finite_surface ? rho_surface
                                            : rho_floor_frac * rhoc;

    auto deriv = [&](double r, const double y[5], double d[5]) {
        const double mm = y[0];
        const double rr = std::max(y[1], 0.0);
        const double P  = tov_P(eos, rr);
        const double ee = tov_eps(eos, rr);
        const double f  = 1.0 - 2.0 * mm / r;
        const double den = r * (r - 2.0 * mm);
        const double dPdr = (den > 0.0)
            ? -(ee + P) * (mm + 4.0 * PI * r * r * r * P) / den : 0.0;
        const double dPdrho=tov_dPdrho(eos,rr);
        const double sound2=eos.cs2_cold(rr);
        XCHECK(valid_relativistic_cs2(sound2) &&
               (rr==0.0 || (std::isfinite(dPdrho) && dPdrho>0.0)),
               "tov_build: inadmissible EOS derivative/sound speed at "
               "r=%.17g rho=%.17g (dPdrho=%.17g cs2=%.17g)",
               r,rr,dPdrho,sound2);
        d[0] = 4.0 * PI * r * r * ee;
        // An RK surface-crossing stage may lie at the vacuum extension
        // rr==0 before the event is interpolated.  cs2==0 is admissible there;
        // the zero derivative preserves the historical vacuum extension and
        // is not a clamp of a negative/nonfinite sound speed.
        d[1] = (rr>0.0) ? dPdr/dPdrho : 0.0;
        d[2] = (den > 0.0)
            ? (mm + 4.0 * PI * r * r * r * P) / den : 0.0;
        const double sf = std::sqrt(std::max(f, 1e-14));
        d[3] = (1.0 / sf - 1.0) / r;      // w = ln(rbar) - ln(r), regular at 0
        d[4] = 4.0 * PI * r * r * rr / sf;
    };

    double r = dr;
    double y[5];
    y[0] = (4.0 * PI / 3.0) * tov_eps(eos, rhoc) * r * r * r;   // m
    y[1] = rhoc;                                            // rho
    y[2] = 0.0;                                             // Phi (shifted later)
    y[3] = 0.0;                                             // w = ln(rbar/r)
    y[4] = (4.0 * PI / 3.0) * rhoc * r * r * r;             // rest mass

    const size_t cap = (size_t)dr_div * 40;
    s.r.reserve(cap); s.m.reserve(cap); s.rho.reserve(cap);
    s.Phi.reserve(cap); s.rbar.reserve(cap); s.m0.reserve(cap);

    s.r.push_back(r); s.m.push_back(y[0]); s.rho.push_back(y[1]);
    s.Phi.push_back(y[2]); s.rbar.push_back(y[3]); s.m0.push_back(y[4]);

    bool hit = false;
    const double rmax = 400.0 * a;
    while (r < rmax) {
        double k1[5], k2[5], k3[5], k4[5], yt[5];
        deriv(r, y, k1);
        for (int i = 0; i < 5; ++i) yt[i] = y[i] + 0.5 * dr * k1[i];
        deriv(r + 0.5 * dr, yt, k2);
        for (int i = 0; i < 5; ++i) yt[i] = y[i] + 0.5 * dr * k2[i];
        deriv(r + 0.5 * dr, yt, k3);
        for (int i = 0; i < 5; ++i) yt[i] = y[i] + dr * k3[i];
        deriv(r + dr, yt, k4);
        double yn[5];
        for (int i = 0; i < 5; ++i)
            yn[i] = y[i] + dr / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
        const double rn = r + dr;

        bool finite_step=std::isfinite(rn);
        for (double v:yn) finite_step=finite_step && std::isfinite(v);
        XCHECK(finite_step,
               "tov_build: non-finite RK state before the surface "
               "(r=%.17g, rhoc=%.17g)",rn,rhoc);
        XCHECK(rn>2.0*yn[0],
               "tov_build: trapped/horizon state reached before a stellar "
               "surface (r=%.17g, 2m=%.17g)",rn,2.0*yn[0]);

        if (yn[1] <= rho_floor) {
            // Linear event interpolation on the evolved baryon rest-mass
            // density.  For StrangeBag, rho_floor is exactly the finite-density
            // P=0 surface computed from the same thermodynamic potential; for
            // ordinary stars it is the historical atmosphere-free floor.
            const double frac = (y[1] - rho_floor) /
                                std::max(y[1] - yn[1], 1e-300);
            const double f = std::min(std::max(frac, 0.0), 1.0);
            double ys[5];
            for (int i = 0; i < 5; ++i) ys[i] = y[i] + f * (yn[i] - y[i]);
            const double rs = r + f * dr;
            s.r.push_back(rs); s.m.push_back(ys[0]); s.rho.push_back(rho_floor);
            s.Phi.push_back(ys[2]); s.rbar.push_back(ys[3]); s.m0.push_back(ys[4]);
            s.R = rs; s.M = ys[0]; s.M0 = ys[4];
            hit = true;
            break;
        }
        for (int i = 0; i < 5; ++i) y[i] = yn[i];
        r = rn;
        s.r.push_back(r); s.m.push_back(y[0]); s.rho.push_back(y[1]);
        s.Phi.push_back(y[2]); s.rbar.push_back(y[3]); s.m0.push_back(y[4]);
    }
    XCHECK(hit, "tov_build: surface not reached within r < %.6g (rhoc=%.6g)",
           rmax, rhoc);

    // --- fix the two integration constants -----------------------------------
    // Phi: match the exterior Schwarzschild lapse, alpha(R) = sqrt(1 - 2M/R).
    const double Phi_surf_target = 0.5 * std::log(1.0 - 2.0 * s.M / s.R);
    const double dPhi = Phi_surf_target - s.Phi.back();
    for (double& p : s.Phi) p += dPhi;

    // rbar: match r = rbar (1 + M/(2 rbar))^2 at the surface, i.e.
    //       Rbar = 0.5 ( sqrt(R^2 - 2 M R) + R - M ).
    s.Rbar = 0.5 * (std::sqrt(s.R * s.R - 2.0 * s.M * s.R) + s.R - s.M);
    const double scale = s.Rbar / (s.R * std::exp(s.rbar.back()));
    for (size_t i = 0; i < s.rbar.size(); ++i)
        s.rbar[i] = scale * s.r[i] * std::exp(s.rbar[i]);
    s.rbar.back() = s.Rbar;   // exact, avoids a 1-ulp overshoot past Rbar

    // --- derived reference fields -------------------------------------------
    const size_t np = s.r.size();
    s.Pr.resize(np); s.epsv.resize(np);
    s.psiv.resize(np); s.alphav.resize(np);
    s.dpsiv.resize(np); s.dalphav.resize(np);
    for (size_t i = 0; i < np; ++i) {
        const double rr = s.r[i], mm = s.m[i], rb = s.rbar[i];
        const double rh = s.rho[i];
        s.Pr[i]   = tov_P(eos, rh);
        s.epsv[i] = tov_eps(eos, rh);
        const double sf = std::sqrt(std::max(1.0 - 2.0 * mm / rr, 0.0));
        const double psi = std::sqrt(rr / rb);
        s.psiv[i]   = psi;
        s.alphav[i] = std::exp(s.Phi[i]);
        // psi^2 = r/rb  =>  2 psi dpsi/drb = (dr/drb)/rb - r/rb^2, and
        // dr/drb = r sqrt(1-2m/r) / rb, hence
        s.dpsiv[i]  = 0.5 * psi * (sf - 1.0) / rb;
        // dalpha/drb = alpha dPhi/dr dr/drb
        const double num = mm + 4.0 * PI * rr * rr * rr * s.Pr[i];
        const double den = (rr - 2.0 * mm) * rb;
        s.dalphav[i] = (den > 0.0) ? s.alphav[i] * num * sf / den : 0.0;
    }
}

// ------------------------------------------------------------ verification
RefCheck verify_reference(const TOVStar& s) {
    RefCheck c;
    const size_t np = s.r.size();

    // --- Gauss law for  Delta psi = -2 pi psi^5 eps  in isotropic coordinates.
    // Integrating once:  rb^2 psi'(rb) = -(1/2) int_0^rb psi^5 eps 4 pi rb'^2 drb'
    // The LEFT side comes from the analytic derivative of the coordinate
    // transformation; the RIGHT side from the XCFC source.  Nothing in the
    // construction of psi(rbar) used the field equation, so this is a genuine,
    // independent check of the whole chain (TOV -> isotropic -> psi -> source).
    {
        double acc = 0.0, worst = 0.0;
        double prev_int = 0.0;
        // seed: integrand ~ rb^2, so the first shell contributes ~ (4pi/3) rb0^3 f
        acc = (4.0 * PI / 3.0) * std::pow(s.rbar[0], 3.0) *
              std::pow(s.psiv[0], 5.0) * s.epsv[0];
        prev_int = acc;
        double f_prev = 4.0 * PI * s.rbar[0] * s.rbar[0] *
                        std::pow(s.psiv[0], 5.0) * s.epsv[0];
        for (size_t i = 1; i < np; ++i) {
            const double f_i = 4.0 * PI * s.rbar[i] * s.rbar[i] *
                               std::pow(s.psiv[i], 5.0) * s.epsv[i];
            acc += 0.5 * (f_prev + f_i) * (s.rbar[i] - s.rbar[i - 1]);
            f_prev = f_i;
            const double lhs = -2.0 * s.rbar[i] * s.rbar[i] * s.dpsiv[i];
            const double rel = std::fabs(lhs - acc) / s.M;
            worst = std::max(worst, rel);
            prev_int = acc;
        }
        c.psi_gauss_max_rel  = worst;
        c.M_from_volume_integral = prev_int;   // int psi^5 eps dV_flat
        c.M_volume_rel_err   = std::fabs(prev_int - s.M) / s.M;
        c.psi_gauss_at_R_rel =
            std::fabs(-2.0 * s.Rbar * s.Rbar * s.dpsiv.back() - s.M) / s.M;
    }

    // --- Gauss law for  Delta(alpha psi) = 2 pi psi^4 (eps + 6 P) (alpha psi)
    {
        double acc = 0.0, worst = 0.0, scale = 0.0;
        auto integ = [&](size_t i) {
            return 2.0 * PI * s.rbar[i] * s.rbar[i] * std::pow(s.psiv[i], 4.0) *
                   (s.epsv[i] + 6.0 * s.Pr[i]) * s.alphav[i] * s.psiv[i];
        };
        acc = integ(0) * s.rbar[0] / 3.0;   // ~ int of a ~rb^2 integrand
        double f_prev = integ(0);
        std::vector<double> lhsv(np, 0.0), rhsv(np, 0.0);
        for (size_t i = 1; i < np; ++i) {
            const double f_i = integ(i);
            acc += 0.5 * (f_prev + f_i) * (s.rbar[i] - s.rbar[i - 1]);
            f_prev = f_i;
            const double dap = s.dalphav[i] * s.psiv[i] +
                               s.alphav[i] * s.dpsiv[i];
            lhsv[i] = s.rbar[i] * s.rbar[i] * dap;
            rhsv[i] = acc;
            scale = std::max(scale, std::fabs(acc));
        }
        for (size_t i = 1; i < np; ++i)
            worst = std::max(worst, std::fabs(lhsv[i] - rhsv[i]) / scale);
        c.lapse_gauss_max_rel = worst;
    }

    // --- asymptotic falloff of the EXACT exterior psi (algebraic consistency)
    {
        const double rb = 50.0 * s.Rbar;
        c.M_from_falloff = 2.0 * rb * (s.psi_ext(rb) - 1.0);
        c.M_falloff_rel_err = std::fabs(c.M_from_falloff - s.M) / s.M;
    }

    // --- surface matching
    c.psi_surface_match_rel =
        std::fabs(std::sqrt(s.R / s.Rbar) - s.psi_ext(s.Rbar)) / s.psi_ext(s.Rbar);
    {
        const double a_int = std::exp(s.Phi.back());
        const double a_ext = s.alpha_ext(s.Rbar);
        c.alpha_surface_match_rel = std::fabs(a_int - a_ext) / a_ext;
    }

    // --- analytic derivatives vs centred finite differences of the tables
    {
        double wp = 0.0, wa = 0.0, sp = 0.0, sa = 0.0;
        for (size_t i = 1; i + 1 < np; ++i) {
            const double dpsi_fd = (s.psiv[i + 1] - s.psiv[i - 1]) /
                                   (s.rbar[i + 1] - s.rbar[i - 1]);
            const double dal_fd  = (s.alphav[i + 1] - s.alphav[i - 1]) /
                                   (s.rbar[i + 1] - s.rbar[i - 1]);
            sp = std::max(sp, std::fabs(s.dpsiv[i]));
            sa = std::max(sa, std::fabs(s.dalphav[i]));
            wp = std::max(wp, std::fabs(dpsi_fd - s.dpsiv[i]));
            wa = std::max(wa, std::fabs(dal_fd  - s.dalphav[i]));
        }
        c.dpsi_fd_max_rel   = wp / std::max(sp, 1e-300);
        c.dalpha_fd_max_rel = wa / std::max(sa, 1e-300);
    }

    // --- exterior round trip: r = rb (1 + M/2rb)^2 must reproduce both
    //     psi = sqrt(r/rb) and alpha = sqrt(1 - 2M/r) exactly
    {
        double worst = 0.0;
        for (int k = 0; k < 200; ++k) {
            const double rb = s.Rbar * (1.0 + 0.1 * k);
            const double x  = 0.5 * s.M / rb;
            const double rr = rb * (1.0 + x) * (1.0 + x);
            worst = std::max(worst,
                std::fabs(std::sqrt(rr / rb) - (1.0 + x)) / (1.0 + x));
            const double al = std::sqrt(1.0 - 2.0 * s.M / rr);
            worst = std::max(worst,
                std::fabs(al - (1.0 - x) / (1.0 + x)) / al);
        }
        c.exterior_roundtrip_max = worst;
    }

    // --- rest mass: int psi^6 rho dV_flat must equal the Schwarzschild-proper
    //     integral int rho 4 pi r^2 dr / sqrt(1 - 2m/r) that produced M0
    {
        double acc = (4.0 * PI / 3.0) * std::pow(s.rbar[0], 3.0) *
                     std::pow(s.psiv[0], 6.0) * s.rho[0];
        double f_prev = 4.0 * PI * s.rbar[0] * s.rbar[0] *
                        std::pow(s.psiv[0], 6.0) * s.rho[0];
        for (size_t i = 1; i < np; ++i) {
            const double f_i = 4.0 * PI * s.rbar[i] * s.rbar[i] *
                               std::pow(s.psiv[i], 6.0) * s.rho[i];
            acc += 0.5 * (f_prev + f_i) * (s.rbar[i] - s.rbar[i - 1]);
            f_prev = f_i;
        }
        c.M0_isotropic_rel_err = std::fabs(acc - s.M0) / s.M0;
    }

    return c;
}

// -------------------------------------------------------------- particles
static void hcp_fill(double d, double R, std::vector<double>& X,
                     std::vector<double>& Y, std::vector<double>& Z) {
    X.clear(); Y.clear(); Z.clear();
    const double dz = d * std::sqrt(2.0 / 3.0);
    const double dy = d * std::sqrt(3.0) / 2.0;
    const int Kk = (int)std::ceil(R / dz) + 1;
    for (int k = -Kk; k <= Kk; ++k) {
        const double zz = k * dz;
        const bool odd = (k & 1) != 0;
        const double yo = odd ? d / (2.0 * std::sqrt(3.0)) : 0.0;
        const double xo = odd ? 0.5 * d : 0.0;
        const int Jj = (int)std::ceil((R + d) / dy) + 1;
        for (int j = -Jj; j <= Jj; ++j) {
            const double yy = j * dy + yo;
            if (yy * yy + zz * zz > R * R) continue;
            const double xbase = 0.5 * d * j + xo;
            const int i0 = (int)std::floor((-R - d - xbase) / d);
            const int i1 = (int)std::ceil((R + d - xbase) / d);
            for (int i = i0; i <= i1; ++i) {
                const double xx = i * d + xbase;
                if (xx * xx + yy * yy + zz * zz <= R * R) {
                    X.push_back(xx); Y.push_back(yy); Z.push_back(zz);
                }
            }
        }
    }
}

static HcpLatticeCount tuned_hcp_fill(
        int Ntarget, double R, std::vector<double>& X,
        std::vector<double>& Y, std::vector<double>& Z) {
    XCHECK(Ntarget > 0, "tuned_hcp_fill: Ntarget must be positive");
    const double d0 = std::cbrt(
        std::sqrt(2.0) * (4.0 * PI / 3.0) * R * R * R / Ntarget);
    double dlo = 0.80 * d0, dhi = 1.25 * d0;
    for (int it = 0; it < 50; ++it) {
        const double mid = 0.5 * (dlo + dhi);
        hcp_fill(mid, R, X, Y, Z);
        if ((int)X.size() > Ntarget) dlo = mid; else dhi = mid;
    }
    const double d = 0.5 * (dlo + dhi);
    hcp_fill(d, R, X, Y, Z);
    HcpLatticeCount c;
    c.target = Ntarget;
    c.realized = X.size();
    c.spacing = d;
    return c;
}

HcpLatticeCount hcp_lattice_count(int Ntarget) {
    std::vector<double> X, Y, Z;
    return tuned_hcp_fill(Ntarget, 1.0, X, Y, Z);
}

Particles make_particles(const TOVStar& s, int Ntarget, double nngb) {
    std::vector<double> LX, LY, LZ;
    const double Rl = 1.0;   // unit ball; the stretch supplies the physics
    const HcpLatticeCount lattice =
        tuned_hcp_fill(Ntarget, Rl, LX, LY, LZ);
    const size_t N = lattice.realized;
    XCHECK(N > 0, "make_particles: empty lattice");

    Particles p;
    p.x.resize(N); p.y.resize(N); p.z.resize(N);
    p.m.assign(N, s.M0 / (double)N);
    p.h.resize(N); p.rho.resize(N); p.u.resize(N); p.Pp.resize(N); p.rb.resize(N);

    const double mp = s.M0 / (double)N;
    const double fmax = 1.0 - 0.5 / (double)N;
    for (size_t i = 0; i < N; ++i) {
        const double rl = std::sqrt(LX[i] * LX[i] + LY[i] * LY[i] + LZ[i] * LZ[i]);
        // enclosed particle-count fraction of a uniform unit ball = (rl/Rl)^3
        const double f = std::min(std::pow(rl / Rl, 3.0), fmax);
        const double rn = s.rbar_at_m0frac(f);
        const double sc = (rl > 1e-14) ? rn / rl : 0.0;
        p.x[i] = LX[i] * sc; p.y[i] = LY[i] * sc; p.z[i] = LZ[i] * sc;
        p.rb[i] = rn;
        const double rh = std::max(s.rho_at(rn), 1e-8 * s.rhoc);
        p.rho[i] = rh;
        p.u[i]   = s.eos.u_cold(rh);
        p.Pp[i]  = s.eos.P_cold(rh);
        // Local particle number density in FLAT coordinate space is
        // n = N*/m_p = psi^6 rho / m_p, because the particle masses are the
        // conserved (densitised) rest masses.  SPEC Sec. 4 smoothing length.
        const double psi = s.psi_at(rn);
        const double nloc = std::pow(psi, 6.0) * rh / mp;
        // Clamped like SPEC Sec. 4's [0.02, 3.0] (3.0 is ~0.33 R for the
        // project's stars): without a cap the outermost shell, where rho -> 0,
        // would ask for an unboundedly large kernel.
        p.h[i] = std::min(0.5 * std::cbrt(nngb / ((4.0 * PI / 3.0) * nloc)),
                          0.25 * s.Rbar);
    }
    return p;
}

// ------------------------------------------------------------- deposition
double kernelW(double q, double hh) {
    const double s3 = 1.0 / (PI * hh * hh * hh);
    if (q < 1.0)      return s3 * (1.0 - 1.5 * q * q + 0.75 * q * q * q);
    else if (q < 2.0) { const double t = 2.0 - q; return s3 * 0.25 * t * t * t; }
    return 0.0;
}

double deposit(const Grid& g, const Particles& p, const std::vector<double>& w,
               double hfac, bool normalise, std::vector<double>& out,
               double* prenorm_rel_err) {
    out.assign(g.ncell(), 0.0);
    const int n = g.n;
    const double hg = g.h(), dV = hg * hg * hg;
    const double x0 = g.cx - g.L, y0 = g.cy - g.L, z0 = g.cz - g.L;
    const size_t N = p.n();

    double target = 0.0;
    for (size_t i = 0; i < N; ++i) target += p.m[i] * w[i];

    // per-particle two-pass (sum, then add) so the normalisation is exact
    double raw_got = 0.0;
#pragma omp parallel for schedule(static) reduction(+:raw_got)
    for (long long ii = 0; ii < (long long)N; ++ii) {
        const size_t i = (size_t)ii;
        const double hd = std::max(p.h[i], hfac * hg);
        const double sup = 2.0 * hd;
        const double amp = p.m[i] * w[i];
        if (amp == 0.0) continue;
        int ia = (int)std::floor((p.x[i] - sup - x0) / hg - 0.5);
        int ib = (int)std::ceil ((p.x[i] + sup - x0) / hg - 0.5);
        int ja = (int)std::floor((p.y[i] - sup - y0) / hg - 0.5);
        int jb = (int)std::ceil ((p.y[i] + sup - y0) / hg - 0.5);
        int ka = (int)std::floor((p.z[i] - sup - z0) / hg - 0.5);
        int kb = (int)std::ceil ((p.z[i] + sup - z0) / hg - 0.5);
        ia = std::max(ia, 0); ib = std::min(ib, n - 1);
        ja = std::max(ja, 0); jb = std::min(jb, n - 1);
        ka = std::max(ka, 0); kb = std::min(kb, n - 1);
        double ssum = 0.0;
        if (normalise) {
            for (int a = ia; a <= ib; ++a) {
                const double dx = g.xc(a) - p.x[i];
                for (int b = ja; b <= jb; ++b) {
                    const double dy = g.yc(b) - p.y[i];
                    for (int cc = ka; cc <= kb; ++cc) {
                        const double dz = g.zc(cc) - p.z[i];
                        const double q = std::sqrt(dx * dx + dy * dy + dz * dz) / hd;
                        ssum += kernelW(q, hd);
                    }
                }
            }
            ssum *= dV;
            // what this particle's kernel would deposit BEFORE renormalisation
            raw_got += amp * ssum;
        }
        const double fac = (normalise && ssum > 1e-12) ? amp / ssum : amp;
        for (int a = ia; a <= ib; ++a) {
            const double dx = g.xc(a) - p.x[i];
            for (int b = ja; b <= jb; ++b) {
                const double dy = g.yc(b) - p.y[i];
                const size_t base = ((size_t)a * n + (size_t)b) * n;
                for (int cc = ka; cc <= kb; ++cc) {
                    const double dz = g.zc(cc) - p.z[i];
                    const double q = std::sqrt(dx * dx + dy * dy + dz * dz) / hd;
                    if (q >= 2.0) continue;
                    const double val = fac * kernelW(q, hd);
#pragma omp atomic
                    out[base + (size_t)cc] += val;
                }
            }
        }
    }

    double got = 0.0;
#pragma omp parallel for reduction(+:got) schedule(static)
    for (long long c = 0; c < (long long)out.size(); ++c) got += out[(size_t)c];
    got *= dV;
    if (prenorm_rel_err)
        *prenorm_rel_err = (target != 0.0)
            ? ((normalise ? raw_got : got) - target) / target : 0.0;
    return (target != 0.0) ? (got - target) / target : 0.0;
}

namespace {

double fixed_h_kernel_dWdr(double q, double hh) {
    if (!(q >= 0.0) || !(hh > 0.0) || q >= 2.0) return 0.0;
    const double sigma = 1.0 / (PI * hh * hh * hh);
    double fp = 0.0;
    if (q < 1.0)
        fp = -3.0 * q + 2.25 * q * q;
    else {
        const double t = 2.0 - q;
        fp = -0.75 * t * t;
    }
    return sigma * fp / hh;
}

bool solve_symmetric_moment4(const double ain[4][4], const double bin[4],
                             double x[4]) {
    double a[4][5];
    double scale = 0.0;
    for (int i=0;i<4;++i) {
        for (int j=0;j<4;++j) {
            a[i][j]=ain[i][j];
            scale=std::max(scale,std::fabs(a[i][j]));
        }
        a[i][4]=bin[i];
    }
    if (!(std::isfinite(scale) && scale>0.0)) return false;
    const double gate=1024.0*std::numeric_limits<double>::epsilon()*scale;
    for (int k=0;k<4;++k) {
        int pivot=k;
        for (int i=k+1;i<4;++i)
            if (std::fabs(a[i][k])>std::fabs(a[pivot][k])) pivot=i;
        if (!(std::isfinite(a[pivot][k]) && std::fabs(a[pivot][k])>gate))
            return false;
        if (pivot!=k) for (int j=k;j<5;++j) std::swap(a[k][j],a[pivot][j]);
        const double ip=1.0/a[k][k];
        for (int j=k;j<5;++j) a[k][j]*=ip;
        for (int i=0;i<4;++i) if (i!=k) {
            const double f=a[i][k];
            for (int j=k;j<5;++j) a[i][j]-=f*a[k][j];
        }
    }
    for (int i=0;i<4;++i) {
        x[i]=a[i][4];
        if (!std::isfinite(x[i])) return false;
    }
    return true;
}

struct MomentStencilGeometry {
    int ia=0,ib=-1,ja=0,jb=-1,ka=0,kb=-1;
    double hd=0.0;
    double lambda[4]={0.0,0.0,0.0,0.0};
    double matrix[4][4]={{0.0}};
};

bool build_first_moment_geometry(const Grid& g, double x, double y, double z,
                                 double particle_h, double hfac,
                                 MomentStencilGeometry& s) {
    s=MomentStencilGeometry{};
    if (g.n<=0 || !(std::isfinite(x) && std::isfinite(y) && std::isfinite(z) &&
                    std::isfinite(particle_h) && particle_h>0.0 &&
                    std::isfinite(hfac) && hfac>=0.0))
        return false;
    const double hg=g.h();
    if (!(std::isfinite(hg) && hg>0.0)) return false;
    s.hd=std::max(particle_h,hfac*hg);
    const double sup=2.0*s.hd;
    const double x0=g.cx-g.L,y0=g.cy-g.L,z0=g.cz-g.L;
    s.ia=(int)std::floor((x-sup-x0)/hg-0.5);
    s.ib=(int)std::ceil ((x+sup-x0)/hg-0.5);
    s.ja=(int)std::floor((y-sup-y0)/hg-0.5);
    s.jb=(int)std::ceil ((y+sup-y0)/hg-0.5);
    s.ka=(int)std::floor((z-sup-z0)/hg-0.5);
    s.kb=(int)std::ceil ((z+sup-z0)/hg-0.5);
    s.ia=std::max(s.ia,0); s.ib=std::min(s.ib,g.n-1);
    s.ja=std::max(s.ja,0); s.jb=std::min(s.jb,g.n-1);
    s.ka=std::max(s.ka,0); s.kb=std::min(s.kb,g.n-1);
    if (s.ia>s.ib || s.ja>s.jb || s.ka>s.kb) return false;
    const double ih=1.0/s.hd;
    for (int i=s.ia;i<=s.ib;++i) {
        const double dx=g.xc(i)-x;
        for (int j=s.ja;j<=s.jb;++j) {
            const double dy=g.yc(j)-y;
            for (int k=s.ka;k<=s.kb;++k) {
                const double dz=g.zc(k)-z;
                const double q=std::sqrt(dx*dx+dy*dy+dz*dz)*ih;
                if (q>=2.0) continue;
                const double K=kernelW(q,s.hd);
                const double b[4]={1.0,dx*ih,dy*ih,dz*ih};
                for (int u=0;u<4;++u)
                    for (int v=0;v<4;++v) s.matrix[u][v]+=K*b[u]*b[v];
            }
        }
    }
    const double rhs[4]={1.0,0.0,0.0,0.0};
    return solve_symmetric_moment4(s.matrix,rhs,s.lambda);
}

} // namespace

double deposit_first_moment(
        const Grid& g, const Particles& p, const std::vector<double>& w,
        double hfac, std::vector<double>& out, double* prenorm_rel_err,
        FirstMomentDepositStats* stats) {
    out.assign(g.ncell(),0.0);
    const size_t N=p.n();
    if (g.n<=0 || w.size()!=N || p.y.size()!=N || p.z.size()!=N ||
        p.h.size()!=N || p.m.size()!=N || !std::isfinite(hfac) ||
        hfac<0.0) {
        if (stats) { *stats=FirstMomentDepositStats{}; stats->failed_stencils=1; }
        if (prenorm_rel_err)
            *prenorm_rel_err=std::numeric_limits<double>::quiet_NaN();
        return std::numeric_limits<double>::quiet_NaN();
    }
    for (size_t a=0;a<N;++a) {
        if (!(std::isfinite(p.x[a]) && std::isfinite(p.y[a]) &&
              std::isfinite(p.z[a]) && std::isfinite(p.h[a]) &&
              p.h[a]>0.0 && std::isfinite(p.m[a]) &&
              std::isfinite(w[a]))) {
            if (stats) {
                *stats=FirstMomentDepositStats{};
                stats->failed_stencils=1;
            }
            if (prenorm_rel_err)
                *prenorm_rel_err=std::numeric_limits<double>::quiet_NaN();
            std::fill(out.begin(),out.end(),
                      std::numeric_limits<double>::quiet_NaN());
            return std::numeric_limits<double>::quiet_NaN();
        }
    }
    const double hg=g.h(),dV=hg*hg*hg;
    double target=0.0;
    for (size_t a=0;a<N;++a) target+=p.m[a]*w[a];
    double raw_got=0.0,zero_max=0.0,first_max=0.0;
    double min_weight=std::numeric_limits<double>::infinity();
    long long negative=0,failed=0;
#pragma omp parallel for schedule(static) reduction(+:raw_got,negative,failed) \
        reduction(max:zero_max,first_max) reduction(min:min_weight)
    for (long long aa=0;aa<(long long)N;++aa) {
        const size_t a=(size_t)aa;
        MomentStencilGeometry s;
        if (!build_first_moment_geometry(
                g,p.x[a],p.y[a],p.z[a],p.h[a],hfac,s)) {
            ++failed;
            continue;
        }
        const double amp=p.m[a]*w[a];
        const double ih=1.0/s.hd;
        double sumA=0.0,sumK=0.0,sumU[3]={0.0,0.0,0.0};
        double local_min=std::numeric_limits<double>::infinity();
        for (int i=s.ia;i<=s.ib;++i) {
            const double dx=g.xc(i)-p.x[a];
            for (int j=s.ja;j<=s.jb;++j) {
                const double dy=g.yc(j)-p.y[a];
                const size_t base=((size_t)i*(size_t)g.n+(size_t)j)*
                                  (size_t)g.n;
                for (int k=s.ka;k<=s.kb;++k) {
                    const double dz=g.zc(k)-p.z[a];
                    const double q=std::sqrt(dx*dx+dy*dy+dz*dz)*ih;
                    if (q>=2.0) continue;
                    const double K=kernelW(q,s.hd);
                    const double u[3]={dx*ih,dy*ih,dz*ih};
                    const double poly=s.lambda[0]+s.lambda[1]*u[0]+
                                      s.lambda[2]*u[1]+s.lambda[3]*u[2];
                    const double A=K*poly;
                    sumK+=K; sumA+=A;
                    for (int d=0;d<3;++d) sumU[d]+=A*u[d];
                    local_min=std::min(local_min,A);
                    if (amp!=0.0) {
                        const double val=amp*A/dV;
#pragma omp atomic
                        out[base+(size_t)k]+=val;
                    }
                }
            }
        }
        raw_got+=amp*(dV*sumK);
        zero_max=std::max(zero_max,std::fabs(sumA-1.0));
        const double local_first=s.hd*std::max(
            std::fabs(sumU[0]),std::max(std::fabs(sumU[1]),
                                       std::fabs(sumU[2])));
        first_max=std::max(first_max,local_first);
        min_weight=std::min(min_weight,local_min);
        const double neg_gate=1024.0*std::numeric_limits<double>::epsilon();
        if (local_min < -neg_gate) ++negative;
        const double moment_gate=1.0e-11;
        if (!(std::isfinite(sumA) && std::isfinite(local_first) &&
              std::fabs(sumA-1.0)<=moment_gate &&
              local_first<=moment_gate*std::max(1.0,s.hd))) ++failed;
    }
    if (stats) {
        stats->zeroth_residual_max=zero_max;
        stats->first_moment_residual_max=first_max;
        stats->min_weight=std::isfinite(min_weight)?min_weight:0.0;
        stats->negative_weight_stencils=negative;
        stats->failed_stencils=failed;
    }
    if (failed!=0 || negative!=0) {
        std::fill(out.begin(),out.end(),
                  std::numeric_limits<double>::quiet_NaN());
        if (prenorm_rel_err)
            *prenorm_rel_err=std::numeric_limits<double>::quiet_NaN();
        return std::numeric_limits<double>::quiet_NaN();
    }
    double got=0.0;
#pragma omp parallel for reduction(+:got) schedule(static)
    for (long long c=0;c<(long long)out.size();++c) got+=out[(size_t)c];
    got*=dV;
    if (prenorm_rel_err)
        *prenorm_rel_err=(target!=0.0)?(raw_got-target)/target:0.0;
    return (target!=0.0)?(got-target)/target:0.0;
}

bool sample_fixed_h_first_moment_deposit_adjoint(
        const Grid& g, const std::vector<double>& field,
        double x, double y, double z, double particle_h, double hfac,
        FirstMomentDepositAdjointSample& out) {
    out=FirstMomentDepositAdjointSample{};
    if (field.size()!=g.ncell()) return false;
    MomentStencilGeometry s;
    if (!build_first_moment_geometry(g,x,y,z,particle_h,hfac,s)) return false;
    const double ih=1.0/s.hd;
    double dM[3][4][4]={{{0.0}}};
    for (int i=s.ia;i<=s.ib;++i) {
        const double dx=g.xc(i)-x;
        for (int j=s.ja;j<=s.jb;++j) {
            const double dy=g.yc(j)-y;
            for (int k=s.ka;k<=s.kb;++k) {
                const double dz=g.zc(k)-z;
                const double rr=std::sqrt(dx*dx+dy*dy+dz*dz);
                const double q=rr*ih;
                if (q>=2.0) continue;
                const double K=kernelW(q,s.hd);
                double dK[3]={0.0,0.0,0.0};
                if (rr>0.0) {
                    const double dKdr=fixed_h_kernel_dWdr(q,s.hd);
                    const double fac=-dKdr/rr;
                    dK[0]=fac*dx; dK[1]=fac*dy; dK[2]=fac*dz;
                }
                const double b[4]={1.0,dx*ih,dy*ih,dz*ih};
                for (int d=0;d<3;++d) {
                    double db[4]={0.0,0.0,0.0,0.0};
                    db[d+1]=-ih;
                    for (int u=0;u<4;++u) for (int v=0;v<4;++v)
                        dM[d][u][v]+=dK[d]*b[u]*b[v]+K*(db[u]*b[v]+b[u]*db[v]);
                }
            }
        }
    }
    double dlambda[3][4]={{0.0}};
    for (int d=0;d<3;++d) {
        double rhs[4]={0.0,0.0,0.0,0.0};
        for (int u=0;u<4;++u)
            for (int v=0;v<4;++v) rhs[u]-=dM[d][u][v]*s.lambda[v];
        if (!solve_symmetric_moment4(s.matrix,rhs,dlambda[d])) return false;
    }
    double sumA=0.0,sumU[3]={0.0,0.0,0.0};
    double value=0.0,grad[3]={0.0,0.0,0.0};
    double minA=std::numeric_limits<double>::infinity();
    for (int i=s.ia;i<=s.ib;++i) {
        const double dx=g.xc(i)-x;
        for (int j=s.ja;j<=s.jb;++j) {
            const double dy=g.yc(j)-y;
            const size_t base=((size_t)i*(size_t)g.n+(size_t)j)*(size_t)g.n;
            for (int k=s.ka;k<=s.kb;++k) {
                const double dz=g.zc(k)-z;
                const double rr=std::sqrt(dx*dx+dy*dy+dz*dz);
                const double q=rr*ih;
                if (q>=2.0) continue;
                const size_t c=base+(size_t)k;
                const double fv=field[c];
                if (!std::isfinite(fv)) return false;
                const double K=kernelW(q,s.hd);
                double dK[3]={0.0,0.0,0.0};
                if (rr>0.0) {
                    const double dKdr=fixed_h_kernel_dWdr(q,s.hd);
                    const double fac=-dKdr/rr;
                    dK[0]=fac*dx; dK[1]=fac*dy; dK[2]=fac*dz;
                }
                const double u[3]={dx*ih,dy*ih,dz*ih};
                const double b[4]={1.0,u[0],u[1],u[2]};
                double poly=0.0;
                for (int v=0;v<4;++v) poly+=b[v]*s.lambda[v];
                const double A=K*poly;
                sumA+=A; minA=std::min(minA,A);
                for (int d=0;d<3;++d) sumU[d]+=A*u[d];
                value+=A*fv;
                for (int d=0;d<3;++d) {
                    double dpoly=-ih*s.lambda[d+1];
                    for (int v=0;v<4;++v) dpoly+=b[v]*dlambda[d][v];
                    grad[d]+=(dK[d]*poly+K*dpoly)*fv;
                }
            }
        }
    }
    out.value=value; out.gx=grad[0]; out.gy=grad[1]; out.gz=grad[2];
    out.zeroth_residual=std::fabs(sumA-1.0);
    out.first_moment_residual=s.hd*std::max(
        std::fabs(sumU[0]),std::max(std::fabs(sumU[1]),std::fabs(sumU[2])));
    out.min_weight=minA;
    out.valid=std::isfinite(value) && std::isfinite(grad[0]) &&
        std::isfinite(grad[1]) && std::isfinite(grad[2]) &&
        std::isfinite(minA) && minA>=-1024.0*std::numeric_limits<double>::epsilon() &&
        out.zeroth_residual<=1.0e-11 &&
        out.first_moment_residual<=1.0e-11*std::max(1.0,s.hd);
    return out.valid;
}

FirstMomentDepositAdjointCertification
certify_first_moment_deposit_adjoint() {
    FirstMomentDepositAdjointCertification r;
    Grid g; g.n=16; g.L=4.0;
    const size_t nc=g.ncell();
    std::vector<double> affine(nc,0.0),nonlinear(nc,0.0);
    for (int i=0;i<g.n;++i) for (int j=0;j<g.n;++j)
        for (int k=0;k<g.n;++k) {
            const size_t c=g.idx(i,j,k);
            const double X=g.xc(i),Y=g.yc(j),Z=g.zc(k);
            affine[c]=2.0+0.3*X-0.2*Y+0.1*Z;
            nonlinear[c]=std::sin(0.37*X)+0.11*Y*Y-0.07*X*Z;
        }
    const std::array<std::array<double,3>,3> pts{{
        {{0.31,-0.27,0.18}},{{-0.44,0.39,-0.21}},{{2.73,-0.16,0.22}}
    }};
    r.min_weight=std::numeric_limits<double>::infinity();
    r.grid_floor_min_weight=std::numeric_limits<double>::infinity();
    const std::array<double,2> particle_hs{{0.83,0.40}};
    for (double particle_h:particle_hs) for (const auto& p:pts) {
        FirstMomentDepositAdjointSample a,n;
        if (!sample_fixed_h_first_moment_deposit_adjoint(
                g,affine,p[0],p[1],p[2],particle_h,1.0,a) ||
            !sample_fixed_h_first_moment_deposit_adjoint(
                g,nonlinear,p[0],p[1],p[2],particle_h,1.0,n)) return r;
        r.zeroth_moment_max_abs=std::max(r.zeroth_moment_max_abs,a.zeroth_residual);
        r.first_moment_max_abs=std::max(r.first_moment_max_abs,a.first_moment_residual);
        const double exact=2.0+0.3*p[0]-0.2*p[1]+0.1*p[2];
        r.affine_value_max_abs=std::max(r.affine_value_max_abs,std::fabs(a.value-exact));
        r.affine_gradient_max_abs=std::max(r.affine_gradient_max_abs,
            std::max(std::fabs(a.gx-0.3),std::max(std::fabs(a.gy+0.2),
                                                std::fabs(a.gz-0.1))));
        r.min_weight=std::min(r.min_weight,std::min(a.min_weight,n.min_weight));
        const bool floor_branch=particle_h<g.h();
        if (floor_branch) {
            r.grid_floor_branch_tested=true;
            r.grid_floor_affine_value_max_abs=std::max(
                r.grid_floor_affine_value_max_abs,std::fabs(a.value-exact));
            r.grid_floor_affine_gradient_max_abs=std::max(
                r.grid_floor_affine_gradient_max_abs,
                std::max(std::fabs(a.gx-0.3),std::max(std::fabs(a.gy+0.2),
                                                    std::fabs(a.gz-0.1))));
            r.grid_floor_min_weight=std::min(
                r.grid_floor_min_weight,std::min(a.min_weight,n.min_weight));
        }
        const double hd=std::max(particle_h,g.h());
        const double delta=2.0e-5*hd;
        const double an[3]={n.gx,n.gy,n.gz};
        for (int d=0;d<3;++d) {
            std::array<double,3> pp=p,pm=p; pp[d]+=delta;pm[d]-=delta;
            FirstMomentDepositAdjointSample sp,sm;
            if (!sample_fixed_h_first_moment_deposit_adjoint(
                    g,nonlinear,pp[0],pp[1],pp[2],particle_h,1.0,sp) ||
                !sample_fixed_h_first_moment_deposit_adjoint(
                    g,nonlinear,pm[0],pm[1],pm[2],particle_h,1.0,sm)) return r;
            const double fd=(sp.value-sm.value)/(2.0*delta);
            const double fdrel=std::fabs(an[d]-fd)/
                               std::max(1.0,std::fabs(fd));
            r.nonlinear_fd_gradient_max_rel=std::max(
                r.nonlinear_fd_gradient_max_rel,fdrel);
            if (floor_branch)
                r.grid_floor_nonlinear_fd_gradient_max_rel=std::max(
                    r.grid_floor_nonlinear_fd_gradient_max_rel,fdrel);
        }
    }

    // End-to-end deposit moments and the global Jacobian-transpose identity.
    Particles P;
    P.x={0.31,-0.44,1.17,-0.83};
    P.y={-0.27,0.39,0.08,-0.71};
    P.z={0.18,-0.21,-0.33,0.42};
    P.m={0.7,1.1,0.9,0.6};
    // Exercise the same strict grid-floor branch registered for production:
    // particle_h < hfac*h_grid, hfac=1, so fixed h_d=h_grid.
    P.h.assign(P.x.size(),0.40);
    const std::vector<double> one(P.x.size(),1.0);
    const std::vector<double> sx={0.23,-0.41,0.17,0.52};
    const std::vector<double> sy={-0.37,0.29,0.44,-0.16};
    const std::vector<double> sz={0.11,0.33,-0.28,0.07};
    std::vector<double> D,Sx,Sy,Sz;
    FirstMomentDepositStats ds[4];
    const double de[4]={
        deposit_first_moment(g,P,one,1.0,D,nullptr,&ds[0]),
        deposit_first_moment(g,P,sx,1.0,Sx,nullptr,&ds[1]),
        deposit_first_moment(g,P,sy,1.0,Sy,nullptr,&ds[2]),
        deposit_first_moment(g,P,sz,1.0,Sz,nullptr,&ds[3])};
    for (double v:de) if (!std::isfinite(v)) return r;
    const double dv=g.h()*g.h()*g.h();
    double gm=0.0,gx=0.0,gy=0.0,gz=0.0,gp[3]={0.0,0.0,0.0};
    double gj[3]={0.0,0.0,0.0};
    for (int i=0;i<g.n;++i) for (int j=0;j<g.n;++j)
        for (int k=0;k<g.n;++k) {
            const size_t c=g.idx(i,j,k);
            const double X=g.xc(i),Y=g.yc(j),Z=g.zc(k);
            gm+=D[c]*dv; gx+=X*D[c]*dv; gy+=Y*D[c]*dv;
            gz+=Z*D[c]*dv;
            gp[0]+=Sx[c]*dv; gp[1]+=Sy[c]*dv; gp[2]+=Sz[c]*dv;
            gj[0]+=(Y*Sz[c]-Z*Sy[c])*dv;
            gj[1]+=(Z*Sx[c]-X*Sz[c])*dv;
            gj[2]+=(X*Sy[c]-Y*Sx[c])*dv;
        }
    double pm=0.0,px=0.0,py=0.0,pz=0.0,pp[3]={0.0,0.0,0.0};
    double pj[3]={0.0,0.0,0.0};
    for (size_t a=0;a<P.n();++a) {
        pm+=P.m[a]; px+=P.m[a]*P.x[a]; py+=P.m[a]*P.y[a];
        pz+=P.m[a]*P.z[a];
        pp[0]+=P.m[a]*sx[a]; pp[1]+=P.m[a]*sy[a]; pp[2]+=P.m[a]*sz[a];
        pj[0]+=P.m[a]*(P.y[a]*sz[a]-P.z[a]*sy[a]);
        pj[1]+=P.m[a]*(P.z[a]*sx[a]-P.x[a]*sz[a]);
        pj[2]+=P.m[a]*(P.x[a]*sy[a]-P.y[a]*sx[a]);
    }
    r.deposit_zeroth_max_abs=std::fabs(gm-pm);
    r.deposit_first_moment_max_abs=std::max(
        std::fabs(gx-px),std::max(std::fabs(gy-py),std::fabs(gz-pz)));
    for (int d=0;d<3;++d) {
        r.deposit_momentum_max_abs=std::max(
            r.deposit_momentum_max_abs,std::fabs(gp[d]-pp[d]));
        r.deposit_angular_momentum_max_abs=std::max(
            r.deposit_angular_momentum_max_abs,std::fabs(gj[d]-pj[d]));
    }
    for (const auto& s:ds) {
        if (s.failed_stencils!=0 || s.negative_weight_stencils!=0) return r;
        r.min_weight=std::min(r.min_weight,s.min_weight);
    }

    const std::vector<double> qweight={0.71,-0.36,0.52,0.19};
    const std::array<std::array<double,3>,4> direction{{
        {{0.3,-0.2,0.1}},{{-0.1,0.4,0.2}},{{0.25,0.15,-0.35}},
        {{-0.2,-0.3,0.45}}
    }};
    Particles Pp=P,Pm=P;
    const double delta=2.0e-5*g.h();
    for (size_t a=0;a<P.n();++a) {
        Pp.x[a]+=delta*direction[a][0];
        Pp.y[a]+=delta*direction[a][1];
        Pp.z[a]+=delta*direction[a][2];
        Pm.x[a]-=delta*direction[a][0];
        Pm.y[a]-=delta*direction[a][1];
        Pm.z[a]-=delta*direction[a][2];
    }
    std::vector<double> Dp,Dm;
    if (!std::isfinite(deposit_first_moment(
            g,Pp,qweight,1.0,Dp,nullptr,nullptr)) ||
        !std::isfinite(deposit_first_moment(
            g,Pm,qweight,1.0,Dm,nullptr,nullptr))) return r;
    double lhs=0.0,rhs=0.0;
    for (size_t c=0;c<nc;++c)
        lhs+=nonlinear[c]*(Dp[c]-Dm[c])*(dv/(2.0*delta));
    for (size_t a=0;a<P.n();++a) {
        FirstMomentDepositAdjointSample smp;
        if (!sample_fixed_h_first_moment_deposit_adjoint(
                g,nonlinear,P.x[a],P.y[a],P.z[a],P.h[a],1.0,smp)) return r;
        rhs+=P.m[a]*qweight[a]*(direction[a][0]*smp.gx+
             direction[a][1]*smp.gy+direction[a][2]*smp.gz);
    }
    r.transpose_dot_product_rel=std::fabs(lhs-rhs)/
        std::max(1.0e-12,std::max(std::fabs(lhs),std::fabs(rhs)));

    FirstMomentDepositAdjointSample poison;
    std::vector<double> wrong(nc-1,1.0);
    r.invalid_input_rejected=!sample_fixed_h_first_moment_deposit_adjoint(
        g,wrong,0.0,0.0,0.0,0.83,1.0,poison) && !poison.valid;
    r.pass=r.zeroth_moment_max_abs<5.0e-14 &&
           r.first_moment_max_abs<5.0e-14 &&
           r.affine_value_max_abs<5.0e-13 &&
           r.affine_gradient_max_abs<5.0e-12 &&
           r.nonlinear_fd_gradient_max_rel<5.0e-8 &&
           r.grid_floor_branch_tested &&
           r.grid_floor_affine_value_max_abs<5.0e-13 &&
           r.grid_floor_affine_gradient_max_abs<5.0e-12 &&
           r.grid_floor_nonlinear_fd_gradient_max_rel<5.0e-8 &&
           r.grid_floor_min_weight>=0.0 &&
           r.deposit_zeroth_max_abs<5.0e-13 &&
           r.deposit_first_moment_max_abs<5.0e-13 &&
           r.deposit_momentum_max_abs<5.0e-13 &&
           r.deposit_angular_momentum_max_abs<5.0e-13 &&
           r.transpose_dot_product_rel<5.0e-8 && r.min_weight>=0.0 &&
           r.invalid_input_rejected;
    return r;
}

bool sample_fixed_h_normalized_deposit_adjoint(
        const Grid& g, const std::vector<double>& field,
        double x, double y, double z, double particle_h, double hfac,
        FixedHDepositAdjointSample& out) {
    out = FixedHDepositAdjointSample{};
    const size_t nc = g.ncell();
    if (g.n <= 0 || nc == 0 || field.size() != nc ||
        !(std::isfinite(x) && std::isfinite(y) && std::isfinite(z) &&
          std::isfinite(particle_h) && particle_h > 0.0 &&
          std::isfinite(hfac) && hfac >= 0.0))
        return false;
    const double hg = g.h();
    if (!(std::isfinite(hg) && hg > 0.0)) return false;
    const double hd = std::max(particle_h, hfac * hg);
    const double sup = 2.0 * hd;
    const double x0 = g.cx - g.L, y0 = g.cy - g.L, z0 = g.cz - g.L;
    int ia = (int)std::floor((x - sup - x0) / hg - 0.5);
    int ib = (int)std::ceil ((x + sup - x0) / hg - 0.5);
    int ja = (int)std::floor((y - sup - y0) / hg - 0.5);
    int jb = (int)std::ceil ((y + sup - y0) / hg - 0.5);
    int ka = (int)std::floor((z - sup - z0) / hg - 0.5);
    int kb = (int)std::ceil ((z + sup - z0) / hg - 0.5);
    ia = std::max(ia, 0); ib = std::min(ib, g.n - 1);
    ja = std::max(ja, 0); jb = std::min(jb, g.n - 1);
    ka = std::max(ka, 0); kb = std::min(kb, g.n - 1);
    if (ia > ib || ja > jb || ka > kb) return false;

    double sk = 0.0, sf = 0.0;
    double skx = 0.0, sky = 0.0, skz = 0.0;
    double sfx = 0.0, sfy = 0.0, sfz = 0.0;
    for (int a = ia; a <= ib; ++a) {
        const double dx = g.xc(a) - x;
        for (int b = ja; b <= jb; ++b) {
            const double dy = g.yc(b) - y;
            const size_t base = ((size_t)a * (size_t)g.n + (size_t)b) *
                                (size_t)g.n;
            for (int c = ka; c <= kb; ++c) {
                const double dz = g.zc(c) - z;
                const double rr = std::sqrt(dx * dx + dy * dy + dz * dz);
                const double q = rr / hd;
                if (q >= 2.0) continue;
                const double fv = field[base + (size_t)c];
                if (!std::isfinite(fv)) return false;
                const double K = kernelW(q, hd);
                double kx = 0.0, ky = 0.0, kz = 0.0;
                if (rr > 0.0) {
                    const double dKdr = fixed_h_kernel_dWdr(q, hd);
                    const double fac = -dKdr / rr;
                    kx = fac * dx; ky = fac * dy; kz = fac * dz;
                }
                sk += K; sf += K * fv;
                skx += kx; sky += ky; skz += kz;
                sfx += kx * fv; sfy += ky * fv; sfz += kz * fv;
            }
        }
    }
    if (!(std::isfinite(sk) && sk > 1.0e-12 &&
          std::isfinite(sf) && std::isfinite(skx) &&
          std::isfinite(sky) && std::isfinite(skz) &&
          std::isfinite(sfx) && std::isfinite(sfy) &&
          std::isfinite(sfz)))
        return false;
    out.value = sf / sk;
    out.gx = (sfx - out.value * skx) / sk;
    out.gy = (sfy - out.value * sky) / sk;
    out.gz = (sfz - out.value * skz) / sk;
    out.kernel_sum = sk;
    out.kernel_gx = skx; out.kernel_gy = sky; out.kernel_gz = skz;
    out.valid = std::isfinite(out.value) && std::isfinite(out.gx) &&
                std::isfinite(out.gy) && std::isfinite(out.gz);
    return out.valid;
}

FixedHDepositAdjointCertification
certify_fixed_h_normalized_deposit_adjoint() {
    FixedHDepositAdjointCertification r;
    Grid g; g.n = 16; g.L = 4.0;
    const size_t nc = g.ncell();
    std::vector<double> constant(nc, 3.25), affine(nc, 0.0);
    for (int i = 0; i < g.n; ++i)
        for (int j = 0; j < g.n; ++j)
            for (int k = 0; k < g.n; ++k) {
                const size_t c = ((size_t)i * (size_t)g.n + (size_t)j) *
                                 (size_t)g.n + (size_t)k;
                affine[c] = 2.0 + 0.3 * g.xc(i) - 0.2 * g.yc(j) +
                            0.1 * g.zc(k);
            }
    const double h = 0.83, hfac = 1.0;
    const std::array<std::array<double,3>,2> p{{
        {{0.31,-0.27,0.18}}, {{3.63,0.19,-0.11}}
    }};
    for (size_t q = 0; q < p.size(); ++q) {
        FixedHDepositAdjointSample cs;
        if (!sample_fixed_h_normalized_deposit_adjoint(
                g,constant,p[q][0],p[q][1],p[q][2],h,hfac,cs))
            return r;
        r.constant_value_max_abs = std::max(
            r.constant_value_max_abs,std::fabs(cs.value-3.25));
        r.constant_gradient_max_abs = std::max(
            r.constant_gradient_max_abs,
            std::max(std::fabs(cs.gx),
                std::max(std::fabs(cs.gy),std::fabs(cs.gz))));

        FixedHDepositAdjointSample s0;
        if (!sample_fixed_h_normalized_deposit_adjoint(
                g,affine,p[q][0],p[q][1],p[q][2],h,hfac,s0))
            return r;
        const double delta = 2.0e-5 * h;
        double fd[3] = {0.0,0.0,0.0};
        for (int d = 0; d < 3; ++d) {
            std::array<double,3> pp=p[q], pm=p[q];
            pp[(size_t)d] += delta; pm[(size_t)d] -= delta;
            FixedHDepositAdjointSample sp,sm;
            if (!sample_fixed_h_normalized_deposit_adjoint(
                    g,affine,pp[0],pp[1],pp[2],h,hfac,sp) ||
                !sample_fixed_h_normalized_deposit_adjoint(
                    g,affine,pm[0],pm[1],pm[2],h,hfac,sm))
                return r;
            fd[d]=(sp.value-sm.value)/(2.0*delta);
        }
        const double an[3]={s0.gx,s0.gy,s0.gz};
        double err=0.0;
        for (int d=0;d<3;++d)
            err=std::max(err,std::fabs(an[d]-fd[d]) /
                              std::max(1.0,std::fabs(fd[d])));
        if (q==0) r.interior_fd_gradient_max_rel=err;
        else {
            r.clipped_fd_gradient_max_rel=err;
            const double naive_x=s0.gx+s0.value*s0.kernel_gx/s0.kernel_sum;
            r.clipped_naive_gradient_error=std::fabs(naive_x-fd[0]);
        }
    }
    FixedHDepositAdjointSample poison;
    std::vector<double> wrong(nc-1,1.0);
    r.invalid_input_rejected=
        !sample_fixed_h_normalized_deposit_adjoint(
            g,wrong,0.0,0.0,0.0,h,hfac,poison) && !poison.valid;
    r.normalization_derivative_detected=
        r.clipped_naive_gradient_error>1.0e-3;
    r.pass=r.constant_value_max_abs<2.0e-14 &&
           r.constant_gradient_max_abs<2.0e-13 &&
           r.interior_fd_gradient_max_rel<2.0e-8 &&
           r.clipped_fd_gradient_max_rel<2.0e-8 &&
           r.invalid_input_rejected && r.normalization_derivative_detected;
    return r;
}

// --------------------------------------------------------- nonlinear solves
NLStats solve_psi(PoissonSolver& S, const Grid& g,
                  const std::vector<double>& Estar,
                  std::vector<double>& psi,
                  double outer_tol, double mg_tol, bool warm,
                  const std::vector<double>* hatA2) {
    NLStats st;
    const size_t nc = g.ncell();
    SolveOptions o = S.options();
    o.tol = mg_tol;
    o.warm_start = true;
    S.set_options(o);

    std::vector<double> u(nc, 0.0), src(nc, 0.0);
    if (warm && psi.size() == nc) {
        for (size_t c = 0; c < nc; ++c) u[c] = psi[c] - 1.0;
    }
    const auto t0 = std::chrono::steady_clock::now();
    for (int it = 0; it < 100; ++it) {
#pragma omp parallel for schedule(static)
        for (long long c = 0; c < (long long)nc; ++c) {
            const double ps = 1.0 + u[(size_t)c];
            src[(size_t)c] = -2.0 * PI * Estar[(size_t)c] / ps;
            if (hatA2) {                      // eq. (31): -(1/8) psi^-7 hatA^2
                const double p2 = ps * ps, p4 = p2 * p2;
                src[(size_t)c] -= 0.125 * (*hatA2)[(size_t)c] / (p4 * p2 * ps);
            }
        }
        std::vector<double> un = u;
        SolveStats ss = S.solve(src.data(), un.data());
        st.mg_converged = st.mg_converged && ss.converged;
        st.mg_cycles += ss.cycles;
        double dmax = 0.0, umax = 0.0;
        for (size_t c = 0; c < nc; ++c) {
            dmax = std::max(dmax, std::fabs(un[c] - u[c]));
            umax = std::max(umax, std::fabs(un[c]));
        }
        u.swap(un);
        ++st.outer;
        const double rel = dmax / std::max(umax, 1e-300);
        st.last_rel_change = rel;
        st.change_history.push_back(rel);
        if (rel < outer_tol) break;
    }
    st.seconds = std::chrono::duration<double>(
                     std::chrono::steady_clock::now() - t0).count();
    st.converged = st.mg_converged && st.last_rel_change < outer_tol;
    psi.assign(nc, 0.0);
    for (size_t c = 0; c < nc; ++c) psi[c] = 1.0 + u[c];
    return st;
}

NLStats solve_alpha_psi(PoissonSolver& S, const Grid& g,
                        const std::vector<double>& Estar,
                        const std::vector<double>& Sstar,
                        const std::vector<double>& psi,
                        std::vector<double>& alphapsi,
                        double outer_tol, double mg_tol, bool warm,
                        const std::vector<double>* hatA2) {
    NLStats st;
    const size_t nc = g.ncell();
    SolveOptions o = S.options();
    o.tol = mg_tol;
    o.warm_start = true;
    S.set_options(o);

    std::vector<double> v(nc, 0.0), src(nc, 0.0), coef(nc, 0.0);
#pragma omp parallel for schedule(static)
    for (long long c = 0; c < (long long)nc; ++c) {
        const size_t i = (size_t)c;
        coef[i] = 2.0 * PI * (Estar[i] + 2.0 * Sstar[i]) / (psi[i] * psi[i]);
        if (hatA2) {                          // eq. (32): +(7/8) psi^-8 hatA^2
            const double q2 = psi[i] * psi[i], q4 = q2 * q2;
            coef[i] += 0.875 * (*hatA2)[i] / (q4 * q4);
        }
    }
    if (warm && alphapsi.size() == nc) {
        for (size_t c = 0; c < nc; ++c) v[c] = alphapsi[c] - 1.0;
    }
    const auto t0 = std::chrono::steady_clock::now();
    for (int it = 0; it < 100; ++it) {
#pragma omp parallel for schedule(static)
        for (long long c = 0; c < (long long)nc; ++c)
            src[(size_t)c] = coef[(size_t)c] * (1.0 + v[(size_t)c]);
        std::vector<double> vn = v;
        SolveStats ss = S.solve(src.data(), vn.data());
        st.mg_converged = st.mg_converged && ss.converged;
        st.mg_cycles += ss.cycles;
        double dmax = 0.0, vmax = 0.0;
        for (size_t c = 0; c < nc; ++c) {
            dmax = std::max(dmax, std::fabs(vn[c] - v[c]));
            vmax = std::max(vmax, std::fabs(vn[c]));
        }
        v.swap(vn);
        ++st.outer;
        const double rel = dmax / std::max(vmax, 1e-300);
        st.last_rel_change = rel;
        st.change_history.push_back(rel);
        if (rel < outer_tol) break;
    }
    st.seconds = std::chrono::duration<double>(
                     std::chrono::steady_clock::now() - t0).count();
    st.converged = st.mg_converged && st.last_rel_change < outer_tol;
    alphapsi.assign(nc, 0.0);
    for (size_t c = 0; c < nc; ++c) alphapsi[c] = 1.0 + v[c];
    return st;
}

// ---------------------------------------------------- grid -> particle maps
void grad_field(const Grid& g, const std::vector<double>& f,
                std::vector<double>& gx, std::vector<double>& gy,
                std::vector<double>& gz) {
    const int n = g.n;
    const double h = g.h(), i2h = 0.5 / h;
    gx.assign(g.ncell(), 0.0);
    gy.assign(g.ncell(), 0.0);
    gz.assign(g.ncell(), 0.0);
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                const size_t c = g.idx(i, j, k);
                gx[c] = (i > 0 && i < n - 1)
                    ? (f[g.idx(i + 1, j, k)] - f[g.idx(i - 1, j, k)]) * i2h
                    : (i == 0 ? (f[g.idx(1, j, k)] - f[g.idx(0, j, k)]) / h
                              : (f[g.idx(n - 1, j, k)] - f[g.idx(n - 2, j, k)]) / h);
                gy[c] = (j > 0 && j < n - 1)
                    ? (f[g.idx(i, j + 1, k)] - f[g.idx(i, j - 1, k)]) * i2h
                    : (j == 0 ? (f[g.idx(i, 1, k)] - f[g.idx(i, 0, k)]) / h
                              : (f[g.idx(i, n - 1, k)] - f[g.idx(i, n - 2, k)]) / h);
                gz[c] = (k > 0 && k < n - 1)
                    ? (f[g.idx(i, j, k + 1)] - f[g.idx(i, j, k - 1)]) * i2h
                    : (k == 0 ? (f[g.idx(i, j, 1)] - f[g.idx(i, j, 0)]) / h
                              : (f[g.idx(i, j, n - 1)] - f[g.idx(i, j, n - 2)]) / h);
            }
}

double trilerp(const Grid& g, const std::vector<double>& f,
               double x, double y, double z) {
    const int n = g.n;
    const double h = g.h();
    double fx = (x - (g.cx - g.L)) / h - 0.5;
    double fy = (y - (g.cy - g.L)) / h - 0.5;
    double fz = (z - (g.cz - g.L)) / h - 0.5;
    int i = (int)std::floor(fx), j = (int)std::floor(fy), k = (int)std::floor(fz);
    double tx = fx - i, ty = fy - j, tz = fz - k;
    if (i < 0) { i = 0; tx = 0.0; } if (i > n - 2) { i = n - 2; tx = 1.0; }
    if (j < 0) { j = 0; ty = 0.0; } if (j > n - 2) { j = n - 2; ty = 1.0; }
    if (k < 0) { k = 0; tz = 0.0; } if (k > n - 2) { k = n - 2; tz = 1.0; }
    const double c000 = f[g.idx(i, j, k)],       c001 = f[g.idx(i, j, k + 1)];
    const double c010 = f[g.idx(i, j + 1, k)],   c011 = f[g.idx(i, j + 1, k + 1)];
    const double c100 = f[g.idx(i + 1, j, k)],   c101 = f[g.idx(i + 1, j, k + 1)];
    const double c110 = f[g.idx(i + 1, j + 1, k)], c111 = f[g.idx(i + 1, j + 1, k + 1)];
    const double c00 = c000 * (1 - tx) + c100 * tx;
    const double c01 = c001 * (1 - tx) + c101 * tx;
    const double c10 = c010 * (1 - tx) + c110 * tx;
    const double c11 = c011 * (1 - tx) + c111 * tx;
    const double c0 = c00 * (1 - ty) + c10 * ty;
    const double c1 = c01 * (1 - ty) + c11 * ty;
    return c0 * (1 - tz) + c1 * tz;
}

void trilerp_grad(const Grid& g, const std::vector<double>& f,
                  double x, double y, double z,
                  double& gx, double& gy, double& gz) {
    const int n = g.n;
    const double h = g.h(), ih = 1.0 / h;
    double fx = (x - (g.cx - g.L)) * ih - 0.5;
    double fy = (y - (g.cy - g.L)) * ih - 0.5;
    double fz = (z - (g.cz - g.L)) * ih - 0.5;
    int i = (int)std::floor(fx), j = (int)std::floor(fy), k = (int)std::floor(fz);
    double tx = fx - i, ty = fy - j, tz = fz - k;
    if (i < 0) { i = 0; tx = 0.0; } if (i > n - 2) { i = n - 2; tx = 1.0; }
    if (j < 0) { j = 0; ty = 0.0; } if (j > n - 2) { j = n - 2; ty = 1.0; }
    if (k < 0) { k = 0; tz = 0.0; } if (k > n - 2) { k = n - 2; tz = 1.0; }
    const double c000 = f[g.idx(i, j, k)],         c001 = f[g.idx(i, j, k + 1)];
    const double c010 = f[g.idx(i, j + 1, k)],     c011 = f[g.idx(i, j + 1, k + 1)];
    const double c100 = f[g.idx(i + 1, j, k)],     c101 = f[g.idx(i + 1, j, k + 1)];
    const double c110 = f[g.idx(i + 1, j + 1, k)], c111 = f[g.idx(i + 1, j + 1, k + 1)];
    // d/dx: difference in x, bilinear in (y,z); likewise for y, z.
    gx = ih * ((c100 - c000) * (1 - ty) * (1 - tz) + (c110 - c010) * ty * (1 - tz)
             + (c101 - c001) * (1 - ty) * tz       + (c111 - c011) * ty * tz);
    gy = ih * ((c010 - c000) * (1 - tx) * (1 - tz) + (c110 - c100) * tx * (1 - tz)
             + (c011 - c001) * (1 - tx) * tz       + (c111 - c101) * tx * tz);
    gz = ih * ((c001 - c000) * (1 - tx) * (1 - ty) + (c101 - c100) * tx * (1 - ty)
             + (c011 - c010) * (1 - tx) * ty       + (c111 - c110) * tx * ty);
}

namespace {

// Cardinal Catmull--Rom basis on [0,1], with derivatives with respect to the
// dimensionless cell coordinate.  Entries correspond to nodes -1,0,1,2.
void catmull_rom_weights(double t, double w[4], double dw[4]) {
    const double t2 = t * t;
    const double t3 = t2 * t;

    w[0] = -0.5 * t + t2 - 0.5 * t3;
    w[1] = 1.0 - 2.5 * t2 + 1.5 * t3;
    w[2] = 0.5 * t + 2.0 * t2 - 1.5 * t3;
    w[3] = -0.5 * t2 + 0.5 * t3;

    dw[0] = -0.5 + 2.0 * t - 1.5 * t2;
    dw[1] = -5.0 * t + 4.5 * t2;
    dw[2] = 0.5 + 4.0 * t - 4.5 * t2;
    dw[3] = -t + 1.5 * t2;
}

} // namespace

bool sample_catmull_rom_c1(const Grid& g, const std::vector<double>& f,
                           double x, double y, double z,
                           C1SampleMode mode, C1Sample& out) {
    if (mode != C1SampleMode::Direct && mode != C1SampleMode::LogPositive)
        return false;
    if (g.n < 4 || f.size() != g.ncell()) return false;
    if (!std::isfinite(g.L) || !std::isfinite(g.cx) ||
        !std::isfinite(g.cy) || !std::isfinite(g.cz) ||
        !std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
        return false;

    const double h = g.h();
    if (!std::isfinite(h) || !(h > 0.0)) return false;
    const double ih = 1.0 / h;
    if (!std::isfinite(ih)) return false;

    // Use this single coordinate construction for both value and gradient.
    const double ux = (x - (g.cx - g.L)) * ih - 0.5;
    const double uy = (y - (g.cy - g.L)) * ih - 0.5;
    const double uz = (z - (g.cz - g.L)) * ih - 0.5;
    if (!std::isfinite(ux) || !std::isfinite(uy) || !std::isfinite(uz))
        return false;

    // This precheck also makes the following conversions to int safe.  The
    // upper endpoint is deliberately excluded: no alternate-cell selection,
    // clamping, or hidden boundary fallback is allowed.
    const double upper = static_cast<double>(g.n - 2);
    if (ux < 1.0 || !(ux < upper) ||
        uy < 1.0 || !(uy < upper) ||
        uz < 1.0 || !(uz < upper))
        return false;

    const int i = static_cast<int>(std::floor(ux));
    const int j = static_cast<int>(std::floor(uy));
    const int k = static_cast<int>(std::floor(uz));
    if (i < 1 || i > g.n - 3 ||
        j < 1 || j > g.n - 3 ||
        k < 1 || k > g.n - 3)
        return false;

    const double tx = ux - i, ty = uy - j, tz = uz - k;
    if (tx < 0.0 || !(tx < 1.0) ||
        ty < 0.0 || !(ty < 1.0) ||
        tz < 0.0 || !(tz < 1.0))
        return false;

    double wx[4], wy[4], wz[4];
    double dwx[4], dwy[4], dwz[4];
    catmull_rom_weights(tx, wx, dwx);
    catmull_rom_weights(ty, wy, dwy);
    catmull_rom_weights(tz, wz, dwz);

    double q = 0.0, qx = 0.0, qy = 0.0, qz = 0.0;
    for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
            for (int c = 0; c < 4; ++c) {
                double node = f[g.idx(i + a - 1, j + b - 1, k + c - 1)];
                if (!std::isfinite(node)) return false;
                if (mode == C1SampleMode::LogPositive) {
                    if (!(node > 0.0)) return false;
                    node = std::log(node);
                    if (!std::isfinite(node)) return false;
                }

                q  += wx[a]  * wy[b]  * wz[c]  * node;
                qx += dwx[a] * wy[b]  * wz[c]  * node;
                qy += wx[a]  * dwy[b] * wz[c]  * node;
                qz += wx[a]  * wy[b]  * dwz[c] * node;
            }

    qx *= ih;
    qy *= ih;
    qz *= ih;
    if (!std::isfinite(q) || !std::isfinite(qx) ||
        !std::isfinite(qy) || !std::isfinite(qz))
        return false;

    C1Sample candidate;
    if (mode == C1SampleMode::Direct) {
        candidate.value = q;
        candidate.gx = qx;
        candidate.gy = qy;
        candidate.gz = qz;
    } else {
        candidate.value = std::exp(q);
        if (!std::isfinite(candidate.value) || !(candidate.value > 0.0))
            return false;
        candidate.gx = candidate.value * qx;
        candidate.gy = candidate.value * qy;
        candidate.gz = candidate.value * qz;
    }
    if (!std::isfinite(candidate.value) || !std::isfinite(candidate.gx) ||
        !std::isfinite(candidate.gy) || !std::isfinite(candidate.gz))
        return false;

    out = candidate;
    return true;
}

namespace {

double c1_scaled_error(double got, double want) {
    return std::fabs(got - want) /
        std::max(1.0, std::max(std::fabs(got), std::fabs(want)));
}

// A non-rank-one tensor polynomial with every x^a y^b z^c coefficient
// nonzero for 0 <= a,b,c <= 2.  Tensor Catmull--Rom must reproduce both this
// value and its analytic gradient, including all mixed terms.
void c1_tensor_polynomial(double x, double y, double z,
                          double& value, double& gx,
                          double& gy, double& gz) {
    const double xp[3] = {1.0, x, x * x};
    const double yp[3] = {1.0, y, y * y};
    const double zp[3] = {1.0, z, z * z};
    const double dxp[3] = {0.0, 1.0, 2.0 * x};
    const double dyp[3] = {0.0, 1.0, 2.0 * y};
    const double dzp[3] = {0.0, 1.0, 2.0 * z};
    value = 0.75;
    gx = gy = gz = 0.0;
    for (int a = 0; a <= 2; ++a)
        for (int b = 0; b <= 2; ++b)
            for (int c = 0; c <= 2; ++c) {
                const int ordinal = 1 + 9 * a + 3 * b + c;
                const double sign = ((a + 2 * b + 3 * c) & 1) ? -1.0 : 1.0;
                const double coef = sign * 2.5e-4 * ordinal;
                value += coef * xp[a] * yp[b] * zp[c];
                gx += coef * dxp[a] * yp[b] * zp[c];
                gy += coef * xp[a] * dyp[b] * zp[c];
                gz += coef * xp[a] * yp[b] * dzp[c];
            }
}

double c1_nonpolynomial_node(double x, double y, double z) {
    return std::sin(0.31 * x + 0.017 * y * y)
         + std::cos(0.23 * y - 0.11 * z)
         + std::exp(0.02 * (x - z))
         + 0.003 * x * y * z;
}

void c1_log_quadratic(double x, double y, double z,
                      double& q, double& qx, double& qy, double& qz) {
    q = 0.15 + 0.03 * x - 0.02 * y + 0.015 * z
      + 0.004 * x * x - 0.003 * y * y + 0.002 * z * z
      + 0.001 * x * y - 0.0015 * x * z + 0.0007 * y * z;
    qx = 0.03 + 0.008 * x + 0.001 * y - 0.0015 * z;
    qy = -0.02 - 0.006 * y + 0.001 * x + 0.0007 * z;
    qz = 0.015 + 0.004 * z - 0.0015 * x + 0.0007 * y;
}

C1Sample c1_poison_sample() {
    // Deliberately unrelated bit patterns, including signed zero and a quiet
    // NaN payload.  memcpy prevents value conversions from canonicalising the
    // poison before the failure-path atomicity comparison.
    const std::uint64_t bits[4] = {
        UINT64_C(0x3fd5555555555555), UINT64_C(0x8000000000000000),
        UINT64_C(0x7ff800000000c1a5), UINT64_C(0xc0123456789abcde)};
    C1Sample out{};
    std::memcpy(&out.value, &bits[0], sizeof(double));
    std::memcpy(&out.gx, &bits[1], sizeof(double));
    std::memcpy(&out.gy, &bits[2], sizeof(double));
    std::memcpy(&out.gz, &bits[3], sizeof(double));
    return out;
}

bool c1_sample_bitwise_equal(const C1Sample& a, const C1Sample& b) {
    return std::memcmp(&a.value, &b.value, sizeof(double)) == 0 &&
           std::memcmp(&a.gx, &b.gx, sizeof(double)) == 0 &&
           std::memcmp(&a.gy, &b.gy, sizeof(double)) == 0 &&
           std::memcmp(&a.gz, &b.gz, sizeof(double)) == 0;
}

} // namespace

C1CertificationReport certify_catmull_rom_c1() {
    C1CertificationReport r;
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();

    // h=1 and nodes at the exact integers 0,...,7 make face and half-open
    // boundary checks independent of an inexact coordinate convention.
    Grid g;
    g.n = 8;
    g.L = 4.0;
    g.cx = g.cy = g.cz = 3.5;
    const size_t NC = g.ncell();

    std::vector<double> tensor(NC, 0.0);
    std::vector<double> nonpoly(NC, 0.0);
    std::vector<double> logfield(NC, 0.0);
    bool log_nodes_positive = true;
    for (int i = 0; i < g.n; ++i)
        for (int j = 0; j < g.n; ++j)
            for (int k = 0; k < g.n; ++k) {
                const double x = g.xc(i), y = g.yc(j), z = g.zc(k);
                double q, qx, qy, qz, v, vx, vy, vz;
                c1_tensor_polynomial(x, y, z, v, vx, vy, vz);
                tensor[g.idx(i,j,k)] = v;
                nonpoly[g.idx(i,j,k)] = c1_nonpolynomial_node(x,y,z);
                c1_log_quadratic(x,y,z,q,qx,qy,qz);
                logfield[g.idx(i,j,k)] = std::exp(q);
                log_nodes_positive = log_nodes_positive &&
                    std::isfinite(logfield[g.idx(i,j,k)]) &&
                    logfield[g.idx(i,j,k)] > 0.0;
            }

    // Exactness for the full tensor polynomial space Q2.
    const double tensor_points[4][3] = {
        {1.125, 2.375, 4.625}, {2.5, 3.25, 1.75},
        {5.5, 4.125, 2.25}, {3.875, 1.5, 5.25}};
    bool tensor_samples_ok = true;
    for (const auto& p : tensor_points) {
        C1Sample got;
        tensor_samples_ok = tensor_samples_ok &&
            sample_catmull_rom_c1(g,tensor,p[0],p[1],p[2],
                                  C1SampleMode::Direct,got);
        if (!tensor_samples_ok) break;
        double v, vx, vy, vz;
        c1_tensor_polynomial(p[0],p[1],p[2],v,vx,vy,vz);
        r.tensor_value_max_rel = std::max(r.tensor_value_max_rel,
                                          c1_scaled_error(got.value,v));
        r.tensor_gradient_max_rel = std::max(r.tensor_gradient_max_rel,
            std::max(c1_scaled_error(got.gx,vx),
            std::max(c1_scaled_error(got.gy,vy),
                     c1_scaled_error(got.gz,vz))));
    }
    r.tensor_polynomial_pass = tensor_samples_ok &&
        r.tensor_value_max_rel <= 2.0e-12 &&
        r.tensor_gradient_max_rel <= 2.0e-12;

    // Evaluate immediately on both sides of the same interior knot.  The
    // non-polynomial nodal data ensures this is a continuity test rather than
    // another polynomial-reproduction identity.  Every component (value and
    // gx/gy/gz) is compared to the exact-knot sample as well as to its peer.
    const double face = 3.0;
    const double face_lo = std::nextafter(face, -inf);
    const double face_hi = std::nextafter(face, inf);
    const auto ucoord = [&](double x, double center) {
        return (x - (center - g.L)) / g.h() - 0.5;
    };
    r.face_side_selection_pass =
        std::floor(ucoord(face_lo,g.cx)) == 2.0 &&
        std::floor(ucoord(face_hi,g.cx)) == 3.0 &&
        std::floor(ucoord(face_lo,g.cy)) == 2.0 &&
        std::floor(ucoord(face_hi,g.cy)) == 3.0 &&
        std::floor(ucoord(face_lo,g.cz)) == 2.0 &&
        std::floor(ucoord(face_hi,g.cz)) == 3.0;

    const auto face_jump = [&](int axis, bool& ok) {
        double p0[3] = {2.375, 4.125, 2.625};
        double pl[3] = {p0[0],p0[1],p0[2]};
        double ph[3] = {p0[0],p0[1],p0[2]};
        double pe[3] = {p0[0],p0[1],p0[2]};
        pl[axis] = face_lo;
        ph[axis] = face_hi;
        pe[axis] = face;
        C1Sample lo, hi, exact;
        ok = sample_catmull_rom_c1(g,nonpoly,pl[0],pl[1],pl[2],
                                   C1SampleMode::Direct,lo) &&
             sample_catmull_rom_c1(g,nonpoly,ph[0],ph[1],ph[2],
                                   C1SampleMode::Direct,hi) &&
             sample_catmull_rom_c1(g,nonpoly,pe[0],pe[1],pe[2],
                                   C1SampleMode::Direct,exact);
        if (!ok) return inf;
        const double a[4] = {lo.value,lo.gx,lo.gy,lo.gz};
        const double b[4] = {hi.value,hi.gx,hi.gy,hi.gz};
        const double e[4] = {exact.value,exact.gx,exact.gy,exact.gz};
        double jump = 0.0;
        for (int q = 0; q < 4; ++q) {
            jump = std::max(jump,c1_scaled_error(a[q],b[q]));
            jump = std::max(jump,c1_scaled_error(a[q],e[q]));
            jump = std::max(jump,c1_scaled_error(b[q],e[q]));
        }
        return jump;
    };
    bool fx = false, fy = false, fz = false;
    r.face_x_max_rel_jump = face_jump(0,fx);
    r.face_y_max_rel_jump = face_jump(1,fy);
    r.face_z_max_rel_jump = face_jump(2,fz);
    const double face_tol = 2.0e-12;
    r.face_x_c1_pass = fx && r.face_x_max_rel_jump <= face_tol;
    r.face_y_c1_pass = fy && r.face_y_max_rel_jump <= face_tol;
    r.face_z_c1_pass = fz && r.face_z_max_rel_jump <= face_tol;

    // LogPositive must reproduce exp(q) where q is a mixed quadratic, and its
    // gradient must be the same reconstruction transformed by the chain rule.
    const double log_points[3][3] = {
        {1.25,2.75,4.5}, {3.125,5.25,2.375}, {5.5,1.625,3.875}};
    bool log_samples_ok = log_nodes_positive;
    for (const auto& p : log_points) {
        C1Sample got;
        const bool sampled = sample_catmull_rom_c1(
            g,logfield,p[0],p[1],p[2],C1SampleMode::LogPositive,got);
        log_samples_ok = log_samples_ok && sampled;
        if (!sampled) continue;
        double q,qx,qy,qz;
        c1_log_quadratic(p[0],p[1],p[2],q,qx,qy,qz);
        const double v = std::exp(q);
        r.log_value_max_rel = std::max(r.log_value_max_rel,
                                       c1_scaled_error(got.value,v));
        r.log_gradient_max_rel = std::max(r.log_gradient_max_rel,
            std::max(c1_scaled_error(got.gx,v*qx),
            std::max(c1_scaled_error(got.gy,v*qy),
                     c1_scaled_error(got.gz,v*qz))));
        log_samples_ok = log_samples_ok && got.value > 0.0 &&
            std::isfinite(got.value) && std::isfinite(got.gx) &&
            std::isfinite(got.gy) && std::isfinite(got.gz);
    }
    r.log_positive_pass = log_samples_ok &&
        r.log_value_max_rel <= 2.0e-12 &&
        r.log_gradient_max_rel <= 2.0e-12;

    // Independent five-point finite differences of returned values.  The
    // offsets remain in one tensor cell, where the reconstruction is cubic,
    // so the five-point stencil differentiates it to roundoff.
    const double fp[3] = {2.375,3.25,4.125};
    const double fd = 1.0 / 128.0;
    C1Sample analytic;
    bool fd_ok = sample_catmull_rom_c1(g,nonpoly,fp[0],fp[1],fp[2],
                                      C1SampleMode::Direct,analytic);
    double fd_grad[3] = {0.0,0.0,0.0};
    for (int axis = 0; axis < 3; ++axis) {
        double values[4] = {0.0,0.0,0.0,0.0};
        const int offsets[4] = {-2,-1,1,2};
        for (int q = 0; q < 4; ++q) {
            double p[3] = {fp[0],fp[1],fp[2]};
            p[axis] += offsets[q] * fd;
            C1Sample s;
            const bool sampled = sample_catmull_rom_c1(
                g,nonpoly,p[0],p[1],p[2],C1SampleMode::Direct,s);
            fd_ok = fd_ok && sampled;
            if (sampled) values[q] = s.value;
        }
        fd_grad[axis] = (values[0] - 8.0 * values[1]
                        + 8.0 * values[2] - values[3]) / (12.0 * fd);
    }
    const double analytic_grad[3] = {analytic.gx,analytic.gy,analytic.gz};
    for (int q = 0; q < 3; ++q)
        r.fd5_gradient_max_rel = std::max(r.fd5_gradient_max_rel,
            c1_scaled_error(fd_grad[q],analytic_grad[q]));
    r.fd5_gradient_pass = fd_ok && r.fd5_gradient_max_rel <= 2.0e-11;

    // All malformed calls go through the same poison harness.  A category is
    // true only if every case both returned false and left all four output
    // doubles bit-for-bit untouched.
    const auto reject_atomic = [&](const Grid& tg,
                                   const std::vector<double>& tf,
                                   double x,double y,double z,
                                   C1SampleMode mode) {
        C1Sample out = c1_poison_sample();
        C1Sample before{};
        std::memcpy(&before,&out,sizeof(C1Sample));
        ++r.failure_cases_expected;
        const bool rejected = !sample_catmull_rom_c1(tg,tf,x,y,z,mode,out);
        const bool atomic = c1_sample_bitwise_equal(out,before);
        if (rejected) ++r.failure_cases_rejected;
        if (atomic) ++r.failure_cases_atomic;
        return rejected && atomic;
    };
    const double goodx = 2.375, goody = 3.25, goodz = 4.125;
    r.invalid_mode_rejected = reject_atomic(
        g,nonpoly,goodx,goody,goodz,static_cast<C1SampleMode>(-17));

    Grid small = g;
    small.n = 3;
    const std::vector<double> smallfield(small.ncell(),1.0);
    r.small_grid_rejected = reject_atomic(
        small,smallfield,1.0,1.0,1.0,C1SampleMode::Direct);

    std::vector<double> shortfield = nonpoly;
    shortfield.pop_back();
    std::vector<double> longfield = nonpoly;
    longfield.push_back(1.0);
    const bool short_rejected = reject_atomic(
        g,shortfield,goodx,goody,goodz,C1SampleMode::Direct);
    const bool long_rejected = reject_atomic(
        g,longfield,goodx,goody,goodz,C1SampleMode::Direct);
    r.wrong_size_rejected = short_rejected && long_rejected;

    r.invalid_spacing_rejected = true;
    for (double badL : {0.0,-4.0,std::numeric_limits<double>::denorm_min(),
                        std::numeric_limits<double>::max()}) {
        Grid bad = g;
        bad.L = badL;
        const bool rejected = reject_atomic(
            bad,nonpoly,goodx,goody,goodz,C1SampleMode::Direct);
        r.invalid_spacing_rejected = rejected && r.invalid_spacing_rejected;
    }

    r.nonfinite_grid_rejected = true;
    for (int q = 0; q < 5; ++q) {
        Grid bad = g;
        if (q == 0) bad.L = nan;
        if (q == 1) bad.L = inf;
        if (q == 2) bad.cx = nan;
        if (q == 3) bad.cy = inf;
        if (q == 4) bad.cz = -inf;
        const bool rejected = reject_atomic(
            bad,nonpoly,goodx,goody,goodz,C1SampleMode::Direct);
        r.nonfinite_grid_rejected = rejected && r.nonfinite_grid_rejected;
    }

    r.nonfinite_coords_rejected = true;
    const double bad_coords[6][3] = {
        {nan,goody,goodz}, {inf,goody,goodz},
        {goodx,nan,goodz}, {goodx,-inf,goodz},
        {goodx,goody,nan}, {goodx,goody,inf}};
    for (const auto& p : bad_coords) {
        const bool rejected = reject_atomic(
            g,nonpoly,p[0],p[1],p[2],C1SampleMode::Direct);
        r.nonfinite_coords_rejected = rejected &&
            r.nonfinite_coords_rejected;
    }

    r.nonfinite_nodes_rejected = true;
    for (double badnode : {nan,inf,-inf}) {
        std::vector<double> bad = nonpoly;
        bad[g.idx(2,3,4)] = badnode; // inside this query's 4^3 stencil
        const bool rejected = reject_atomic(
            g,bad,goodx,goody,goodz,C1SampleMode::Direct);
        r.nonfinite_nodes_rejected = rejected &&
            r.nonfinite_nodes_rejected;
    }

    r.nonpositive_log_nodes_rejected = true;
    for (double badnode : {0.0,-1.0}) {
        std::vector<double> bad = logfield;
        bad[g.idx(2,3,4)] = badnode;
        const bool rejected = reject_atomic(
            g,bad,goodx,goody,goodz,C1SampleMode::LogPositive);
        r.nonpositive_log_nodes_rejected = rejected &&
            r.nonpositive_log_nodes_rejected;
    }

    // The supported coordinate domain is exactly u in [1,n-2) on every
    // axis.  Test the inclusive lower boundary, both adjacent exterior ulps,
    // the last representable interior points, and the excluded upper boundary.
    C1Sample boundary;
    r.lower_boundary_pass = sample_catmull_rom_c1(
        g,nonpoly,1.0,1.0,1.0,C1SampleMode::Direct,boundary);
    r.lower_below_rejected = true;
    r.upper_inside_pass = true;
    r.upper_boundary_rejected = true;
    // One predecessor of x=1 rounds back to u=1 in the required affine
    // coordinate transform; the second predecessor is the nearest input that
    // is representably below the transformed lower boundary.
    const double lower_out = std::nextafter(
        std::nextafter(1.0,-inf),-inf);
    const double upper_in = std::nextafter(6.0,-inf);
    for (int axis = 0; axis < 3; ++axis) {
        double p[3] = {goodx,goody,goodz};
        p[axis] = lower_out;
        const bool lower_rejected = reject_atomic(
            g,nonpoly,p[0],p[1],p[2],C1SampleMode::Direct);
        r.lower_below_rejected = lower_rejected && r.lower_below_rejected;
        p[axis] = upper_in;
        C1Sample inside;
        r.upper_inside_pass = r.upper_inside_pass &&
            sample_catmull_rom_c1(g,nonpoly,p[0],p[1],p[2],
                                  C1SampleMode::Direct,inside);
        p[axis] = 6.0;
        const bool upper_rejected = reject_atomic(
            g,nonpoly,p[0],p[1],p[2],C1SampleMode::Direct);
        r.upper_boundary_rejected = upper_rejected &&
            r.upper_boundary_rejected;
    }

    // Finite positive input nodes can still make the unconstrained cubic
    // overshoot in log space.  This stencil makes q > log(DBL_MAX), proving
    // that exp overflow is rejected before the atomic output commit.
    std::vector<double> overflow(NC,1.0);
    for (int i = 0; i < g.n; ++i)
        for (int j = 0; j < g.n; ++j)
            for (int k = 0; k < g.n; ++k) {
                const bool central_high = i == 2 || i == 3;
                overflow[g.idx(i,j,k)] = central_high
                    ? std::numeric_limits<double>::max()
                    : std::numeric_limits<double>::denorm_min();
            }
    r.exp_overflow_rejected = reject_atomic(
        g,overflow,2.5,2.5,2.5,C1SampleMode::LogPositive);

    r.all_failures_atomic = r.failure_cases_expected > 0 &&
        r.failure_cases_rejected == r.failure_cases_expected &&
        r.failure_cases_atomic == r.failure_cases_expected;

    // Legacy knot-shaped midpoint diagnostic, now with a C1 x^4
    // reconstruction.  The crossing path uses a deliberately non-dyadic
    // phase at every 2/4/8 level; the same-cell control has the exact O(h^2)
    // midpoint ratio for the quadratic derivative of a cubic segment.
    Grid kg;
    kg.n = 9;
    kg.L = 4.5;
    kg.cx = kg.cy = kg.cz = 0.0;
    std::vector<double> x4(kg.ncell(),0.0);
    for (int i = 0; i < kg.n; ++i)
        for (int j = 0; j < kg.n; ++j)
            for (int k = 0; k < kg.n; ++k) {
                const double x = kg.xc(i);
                x4[kg.idx(i,j,k)] = x*x*x*x;
            }
    const auto midpoint_errors = [&](double x0,double U,
                                     std::array<double,3>& errors,
                                     std::array<double,2>& orders) {
        C1Sample begin,end;
        bool ok = sample_catmull_rom_c1(
            kg,x4,x0,0.25,-0.25,C1SampleMode::Direct,begin) &&
            sample_catmull_rom_c1(
            kg,x4,x0+U,0.25,-0.25,C1SampleMode::Direct,end);
        const double reference = ok ? (end.value-begin.value)/U : 0.0;
        const int steps[3] = {2,4,8};
        for (int q = 0; q < 3; ++q) {
            const double dt = 1.0 / steps[q];
            double sum = 0.0;
            for (int n = 0; n < steps[q]; ++n) {
                const double x = x0 + U * (n + 0.5) * dt;
                C1Sample s;
                const bool sampled = sample_catmull_rom_c1(
                    kg,x4,x,0.25,-0.25,C1SampleMode::Direct,s);
                ok = ok && sampled;
                if (sampled) sum += dt * s.gx;
            }
            errors[(size_t)q] = ok ? std::fabs(sum-reference) : inf;
        }
        for (int q = 0; q < 2; ++q)
            orders[(size_t)q] =
                errors[(size_t)q] > 0.0 &&
                std::isfinite(errors[(size_t)q]) &&
                std::isfinite(errors[(size_t)q+1])
                ? std::log(errors[(size_t)q]/errors[(size_t)q+1]) /
                    std::log(2.0)
                : -inf;
        return ok;
    };
    const bool knot_ok = midpoint_errors(-0.1,1.0,
        r.knot_midpoint_errors,r.knot_midpoint_orders);
    const bool control_ok = midpoint_errors(0.1,0.8,
        r.knot_control_errors,r.knot_control_orders);
    r.knot_midpoint_second_order = knot_ok &&
        r.knot_midpoint_errors[0] > r.knot_midpoint_errors[1] &&
        r.knot_midpoint_errors[1] > r.knot_midpoint_errors[2] &&
        r.knot_midpoint_orders[0] >= 1.8 &&
        r.knot_midpoint_orders[1] >= 1.8;
    r.knot_no_crossing_control_second_order = control_ok &&
        std::fabs(r.knot_control_orders[0]-2.0) <= 1.0e-10 &&
        std::fabs(r.knot_control_orders[1]-2.0) <= 1.0e-10;

    r.pass = r.tensor_polynomial_pass && r.face_side_selection_pass &&
        r.face_x_c1_pass && r.face_y_c1_pass && r.face_z_c1_pass &&
        r.log_positive_pass && r.fd5_gradient_pass &&
        r.invalid_mode_rejected && r.small_grid_rejected &&
        r.wrong_size_rejected && r.invalid_spacing_rejected &&
        r.nonfinite_grid_rejected && r.nonfinite_coords_rejected &&
        r.nonfinite_nodes_rejected && r.nonpositive_log_nodes_rejected &&
        r.lower_boundary_pass && r.lower_below_rejected &&
        r.upper_inside_pass && r.upper_boundary_rejected &&
        r.exp_overflow_rejected && r.all_failures_atomic &&
        r.knot_midpoint_second_order &&
        r.knot_no_crossing_control_second_order;
    return r;
}

// ------------------------------------------------------ Newtonian direct sum
void newtonian_direct_sum(const Particles& p,
                          std::vector<double>& ax,
                          std::vector<double>& ay,
                          std::vector<double>& az) {
    const size_t N = p.n();
    ax.assign(N, 0.0); ay.assign(N, 0.0); az.assign(N, 0.0);
    auto mfrac = [](double u) {
        if (u >= 2.0) return 1.0;
        const double u3 = u * u * u, u4 = u3 * u, u5 = u4 * u, u6 = u5 * u;
        if (u < 1.0) return (4.0 / 3.0) * u3 - 1.2 * u5 + 0.5 * u6;
        return -1.0 / 15.0 + (8.0 / 3.0) * u3 - 3.0 * u4 + 1.2 * u5 - u6 / 6.0;
    };
#pragma omp parallel for schedule(static)
    for (long long ii = 0; ii < (long long)N; ++ii) {
        const size_t i = (size_t)ii;
        double sx = 0.0, sy = 0.0, sz = 0.0;
        for (size_t j = 0; j < N; ++j) {
            if (j == i) continue;
            const double dx = p.x[i] - p.x[j];
            const double dy = p.y[i] - p.y[j];
            const double dz = p.z[i] - p.z[j];
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 <= 0.0) continue;
            const double r = std::sqrt(r2);
            const double hb = 0.5 * (p.h[i] + p.h[j]);
            const double f = p.m[j] * mfrac(r / hb) / (r2 * r);
            sx -= f * dx; sy -= f * dy; sz -= f * dz;
        }
        ax[i] = sx; ay[i] = sy; az[i] = sz;
    }
}

} // namespace xcfc
