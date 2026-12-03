// =============================================================================
// sph_newtonian — SPH reproduction of Kluzniak & Lee (2002), "The swallowing of a quark
// star by a black hole".  Implements SPEC.md Sections 1-13.
//
// Single binary, three modes:
//   sph_newtonian star      — build + relax a stellar model (quark or polytrope EOS)
//   sph_newtonian merge     — BH + star merger run (PW or KL pseudo-potential)
//   sph_newtonian testorbit — test-particle orbit integrator (apsides, frequencies)
//
// Units: G = c = M_sun = 1 (SPEC Sec. 1). Doubles everywhere. No RNG.
// =============================================================================
#include <cstdio>
#include <cstdint>
#include <cmath>
#include <cstring>
#include <cstdlib>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
#include <filesystem>
#ifdef _OPENMP
#include <omp.h>
#endif

using std::vector;
using std::string;

// ----------------------------------------------------------------------- units
static const double PI = 3.14159265358979323846;
// Fixed CGS constants (SPEC Sec. 1) — every tool must use exactly these.
static const double GMSUN_CGS = 1.32712440018e26;   // cm^3 s^-2
static const double C_CGS     = 2.99792458e10;      // cm/s
static const double G_CGS     = 6.6743e-8;          // cgs
static const double L0_CGS    = GMSUN_CGS / (C_CGS * C_CGS); // 1.4766250e5 cm
static const double T0_CGS    = L0_CGS / C_CGS;              // 4.9254909e-6 s

static double km2code(double km) { return km * 1.0e5 / L0_CGS; }
static double code2km(double x)  { return x * L0_CGS / 1.0e5; }
// density unit M_sun / L0^3 = 6.17585e17 g/cc (SPEC Sec. 1)
static const double RHOU_CGS = (GMSUN_CGS / G_CGS) / (L0_CGS * L0_CGS * L0_CGS);

#define CHECK(cond, ...) do { if (!(cond)) { \
    fprintf(stderr, "CHECK FAILED (%s:%d): %s\n  ", __FILE__, __LINE__, #cond); \
    fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); exit(1); } } while (0)

// ------------------------------------------------------------------------- EOS
// kind 2 = piecewise polytrope (Read, Lackey, Owen & Friedman 2009, PRD 79,
// 124032).  PP_NSEG segments with P = ppK[i] rho^ppG[i] on [ppB[i-1], ppB[i]);
// segments 0-3 are their fixed 4-piece SLy crust (Table II), 4-6 the three core
// pieces set by (p1, Gamma1, Gamma2, Gamma3) from Table III.  See pp_build for
// how the boundaries ppB and the chained u_cold constants ppA are derived.
//
// Byte-identity note: the kind 0/1 arithmetic below is reproduced verbatim from
// the pre-piecewise version and must stay that way (tests/report_v23.json T1).
// Each kind-2 branch is therefore an *added* test placed after the kind-0 line
// (and after the shared rho<=0 guard where one exists), never a restructure.
static const int PP_NSEG = 7;
// kind 3: interacting quark matter, grand potential of Alford, Braby, Paris &
// Reddy (2005) as used by Bombaci et al. (arXiv:2010.01509):
//     Omega = -(3/4pi^2) a4 mu^4 + (3/4pi^2) mu^2 (m_s^2 - 4 Delta^2) + B
// with mu the QUARK chemical potential, B the bag constant, a4 the perturbative
// QCD correction, Delta the colour-flavour-locking gap and m_s the strange quark
// mass. Writing a2 = m_s^2 - 4 Delta^2 and absorbing constants,
//     eps = A4 mu^4 - A2 mu^2 + B          P   = (A4/3) mu^4 - A2 mu^2 - B
//     n_B = (4/9) A4 mu^3 - (2/3) A2 mu    cs^2 = dP/deps
// The point of this kind over the linearised bag (kind 0) is n_B: it is a
// DERIVATIVE OF THE POTENTIAL, so the baryon number is primary rather than
// reconstructed after the fact. a2 = 0 and a4 = 1 reduce it exactly to
// P = (eps - 4B)/3, i.e. kind 0, which is the regression check.
//
// u_cold is tabulated in mu: with a2 != 0 the inversion mu^2(eps) carries a
// square root and the integral of P/eps^2 is not elementary. AL_NU points over
// [mu_surface, AL_MUMAX], Simpson per sub-interval, linear interpolation between
// nodes. Accuracy is set by the LINEAR INTERPOLATION, not the quadrature, so it
// converges as AL_NU^-2 -- much slower than the Simpson rule suggests. Measured
// on a 1.4 Msun ABPR star via E_int(0), against the Richardson limit:
//   AL_NU =   512 -> 0.42 %      2048 -> 0.023 %
//           4096 -> 0.006 %     16384 -> 0.0006 %
// 4096 is the operating point: 0.006% is far below any physical uncertainty and
// keeps the table at 32 KB per EOS (Sim holds two, and Sim is stack-allocated).
// Raising this is safe up to ~16384; beyond that check the stack budget first.
static const int    AL_NU    = 4096;
static const double AL_MUMAX = 1200.0;   // MeV, well above any stellar centre
static const double HBARC_MEVFM = 197.3269804;   // MeV fm
// code density unit -> MeV/fm^3 (as an ENERGY density, i.e. rho c^2):
//   1 g/cc * c^2 = 1.78266e12 MeV/fm^3 inverted, so MeV/fm^3 = 1.78266e12 g/cc
static const double AL_RHO_TO_MEV =
    RHOU_CGS * C_CGS * C_CGS / (1.602176634e-6 * 1.0e39);
// Index into EOS::ppB of the crust-core join rho_0 (the boundary between the last
// crust piece and the first core piece).  Both shooting solvers start their scan
// here: below it a star's centre lies in the crust, where Gamma = 1.35692 sits
// barely above the 4/3 stability threshold and M(rho_c) stops being monotonic.
static const int PP_IJOIN = 3;
// Index into EOS::ppB of the NEUTRON DRIP boundary. Read et al.'s four crust
// pieces are labelled (their Appendix C) non-relativistic electron gas /
// relativistic electron gas / NEUTRON DRIP / drip-to-nuclear-density, so piece 3
// begins exactly at drip and ppB[1] is its lower edge: 3.784e11 g/cc, against a
// literature drip of ~4.3e11. That is the accuracy of the fit, and it is why
// ROADMAP #7b takes the threshold from here rather than adding a constant.
static const int PP_IDRIP = 1;
// Nucleon rest mass, the mass-per-baryon of the REST-MASS-density kinds (1 and 2).
// Read et al. define rho = m_B n_B without pinning m_B; 939.565 MeV (the neutron)
// is the choice here and the ~0.7 MeV spread against the proton or the atomic mass
// unit is a ~0.1% ambiguity in E/A|nuclear, i.e. ~1 MeV/baryon on a ~100 MeV
// release. Overridable with --burn-mN so the sensitivity can be measured.
static const double MN_MEV_DEFAULT = 939.56542052;
// MeV per code MASS unit (M_sun c^2), the single conversion the baryon ledger of
// SPEC Sec. 25 needs. Derived from constants already here, not a new input:
//   AL_RHO_TO_MEV  [MeV/fm^3 per code density] * (code volume in fm^3)
//   code volume in fm^3 = (L0_CGS cm)^3 = L0_CGS^3 * 1e39 fm^3
// Value: 1.1154161351872925e60 MeV / Msun, cross-checked against 1.4 Msun of
// nucleons = 1.66203e57 baryons.
static const double MEV_PER_CODE_MASS =
    AL_RHO_TO_MEV * 1.0e39 * (L0_CGS * L0_CGS * L0_CGS);

// --qm-cohesive (docs/fix_strange_eos.md).  Scanned from argv in main() BEFORE
// any mode builds an EOS, so every EOS constructed afterwards picks it up
// through the member initialiser below.  A global rather than a per-mode
// option because EOS objects are constructed at four sites (star build, binary
// load, merge load, burnprobe) and they must not disagree.
// DEFAULT ON since 2026-08-02 (owner decision): the truncated branch is a
// measured defect, not a neutral convention, so the honest default is the
// physical EOS.  --qm-no-cohesive restores the shipped behaviour for
// reproducing archived quark runs, which are NOT bit-reproducible under the
// new default.
static bool g_qm_cohesive = true;

// --qm-astress (docs/fix_strange_eos.md Sec. 4c).  Monaghan JCP 159, 290
// (2000) artificial stress against the SPH tensile instability the cohesive
// branch exposes: where P < 0 the pressure term is attractive and particles
// pair.  A short-range pair repulsion (R_i + R_j) f^4, R = -eps P/rho^2 where
// P < 0 else 0, f = W(r)/W(dp), folded into the momentum-equation `term` so
// pairwise antisymmetry and the energy booking are inherited.  Scanned from
// argv beside --qm-cohesive.
//
// DEFAULT ON as of 2026-08-07 (owner decision), with --qm-no-astress to
// restore the shipped behaviour.  Why on: the pre-registered A/B of Sec. 5
// measured that bare cohesion FAILS the pairing test -- nearest-neighbour
// separation down to 0.0070 smoothing lengths with 21.2% of quark particles
// inside 0.3 h -- and that this term improves the minimum tenfold (0.067,
// 14.2%) while leaving the ejecta conclusions unchanged.  Pairing corrupts
// the density estimate exactly in the tension region, which is where the
// physics being studied lives.
//
// Why turning it on by default is nearly free: R is nonzero ONLY where
// P < 0, and P < 0 happens ONLY on the cohesive self-bound branch.  For
// every other EOS in this code the term is identically zero, so a
// nuclear-matter run pays one comparison per pair and nothing else, and its
// arithmetic is unchanged.
//
// STILL UNCERTIFIED: eps_AS = 0.2 is Monaghan's canonical value and has
// never been calibrated for this code.  The A/B establishes that the term
// helps, not that its coefficient is right.
static bool g_qm_astress = true;
// Monaghan (2000) canonical epsilon; tunable in SOURCE only, not per-run.
static const double QM_ASTRESS_EPS = 0.2;

struct EOS {
    int kind = 0;          // 0 = quark (MIT bag, massless), 1 = polytrope, 2 = piecewise poly
    double rho0 = 0.0;     // quark: surface density
    double K = 0.0;        // polytrope constant
    double gamma = 3.0;    // polytrope index
    double ppK[PP_NSEG] = {0};     // kind 2: segment constant (code units)
    double ppG[PP_NSEG] = {0};     // kind 2: segment adiabatic index
    double ppA[PP_NSEG] = {0};     // kind 2: chained u_cold integration constants
    double ppB[PP_NSEG - 1] = {0}; // kind 2: upper boundary of segment i (ascending)
    // --- kind 3 only (interacting quark matter) ---
    // A4, A2, alB are in MeV/fm^3 with mu in MeV; alB_code is the same B in code
    // density units. The code variable rho IS the energy density for this kind,
    // as for kind 0 (SPEC Sec. 21).
    double alA4 = 0, alA2 = 0, alB = 0, alB_code = 0;
    double alMuS = 0;              // surface: P(alMuS) = 0
    double alRho0 = 0;             // eps at the surface, in code units
    double alDmu = 0;              // tabulation step
    double alU[AL_NU] = {0};       // u_cold on a uniform mu grid from alMuS
    // mu^2 from the energy density, in closed form: eps is quadratic in mu^2, so
    //   A4 x^2 - A2 x + (B - eps) = 0,  x = mu^2  ->  take the + root.
    double al_mu2(double eps_mev) const {
        const double disc = alA2 * alA2 + 4.0 * alA4 * (eps_mev - alB);
        if (disc <= 0.0) return 0.0;
        return (alA2 + std::sqrt(disc)) / (2.0 * alA4);
    }
    // COHESIVE BRANCH of the self-bound EOS (docs/fix_strange_eos.md).
    // A self-bound EOS has P < 0 below its surface density: decompressed quark
    // matter is under TENSION and is pulled back.  The shipped code truncates
    // P, cs and u_cold to zero there, so its quark matter is pressureless dust
    // below rho_s -- self-bound at t = 0 (sharp surface) but NOT dynamically.
    // MEASURED consequence (tests/report_qs_subsurface.json): 0% of the star
    // below rho_s at t = 0, 46% by t = 2.35 ms, rho_min 687x below rho_s.
    //
    // DEFAULT ON as of 2026-08-07 (owner decision), with --qm-no-cohesive to
    // restore the truncation described above.  Gated on the FLAG, never on a
    // density comparison, so the off path is provably the pre-2026-08-07
    // shipped behaviour by reading the source.  (This comment said "DEFAULT
    // OFF" until 2026-08-07; g_qm_cohesive has been true since the flip.)
    // KIND 0 ONLY.  For the free MIT bag the continuation is EXACT and already
    // written: P = (rho - rho0)/3 is P = (eps - 4B)/3, bounded below by
    // P(0) = -rho0/3 = -4B/3; dP/drho = 1/3 everywhere so cs is unchanged; and
    // u_cold = [ln(rho/rho0) + rho0/rho - 1]/3 is positive and valid below
    // rho0, diverging as rho -> 0 (fully decompressing self-bound matter costs
    // unbounded energy per unit mass -- the correct statement).
    // KIND 3 (ABPR) is ALSO done, in al_x_cohesive() + al_ucold_sub() below:
    // the continuation there is not closed-form, so it carries a spinodal cap
    // on the tension and an on-the-fly quadrature for u_cold.  Both kinds
    // agree in the A2 -> 0 limit, which is the cross-check.
    bool cohesive = g_qm_cohesive;
    // Density floor for the cohesive branch, as a fraction of rho0.  u_cold
    // diverges as rho -> 0, which would drive u_th strongly negative and trip
    // the sub-cold / u >= 0 clamps; below this the tension is held at its
    // floor value.  REACHING IT IS A DIAGNOSTIC: it means cohesion failed to
    // hold the material, which is exactly what the fix is supposed to prevent.
    double cohesive_floor_frac = 0.1;
    double cohesive_rho(double rho) const {
        const double fl = cohesive_floor_frac * rho0;
        return (rho > fl) ? rho : fl;
    }
    // KIND 3 (ABPR) COHESIVE BRANCH.  eps is quadratic in x = mu^2, so the
    // + root continues smoothly below the surface and P = (A4/3)x^2 - A2 x - B
    // goes negative there: that IS the tension.  Two limits, both physical:
    //   * the root exists only while disc >= 0;
    //   * dP/deps = [(2A4/3)x - A2] / [2A4 x - A2] stays POSITIVE only while
    //     x > x_sp = 3 A2/(2 A4).  Below x_sp the sound speed squared turns
    //     negative — that is the SPINODAL: matter there is dynamically
    //     unstable and in nature fragments.  Continuing past it would be
    //     modelling nonsense, so x is clamped at x_sp and the tension capped
    //     at P_min = -B - 3 A2^2/(4 A4), a finite number.
    // Above the surface x > x_sp always (the surface sits on the stable
    // branch), so this reduces EXACTLY to al_mu2 there: the flag-off path and
    // all supra-surface physics are untouched.  Sanity check: with A2 = 0 it
    // degenerates to eps = A4 x^2 + B, P = (eps - 4B)/3 — the MIT bag, i.e.
    // kind 0.  The two kinds agree in the limit where they must.
    double al_x_cohesive(double eps_mev) const {
        const double x_sp = (alA4 > 0.0) ? 3.0 * alA2 / (2.0 * alA4) : 0.0;
        const double disc = alA2 * alA2 + 4.0 * alA4 * (eps_mev - alB);
        const double x = (disc > 0.0)
                       ? (alA2 + std::sqrt(disc)) / (2.0 * alA4) : 0.0;
        return (x > x_sp) ? x : x_sp;
    }
    // u_cold BELOW the surface for kind 3.  The alU table is built upward from
    // mu_S and does not cover this region, and the integral of P/eps^2 is not
    // elementary with a2 != 0 (the reason the table exists at all), so it is
    // done by direct quadrature along the cohesive branch, parametrised by
    // x = mu^2 with deps = (2 A4 x - A2) dx:
    //     u_cold(x) = int_{x_S}^{x} [P(x')/eps(x')^2] (2 A4 x' - A2) dx' .
    // UNITS: P/eps^2 deps is invariant under the code<->MeV rescaling (the
    // factor cancels between P, eps^2 and deps), so no conversion is applied.
    // SIGN: on the sub-surface branch P < 0 and (2 A4 x - A2) > 0, so the
    // forward integral is negative and u_cold comes out POSITIVE and rising as
    // the material decompresses — the same behaviour as the kind-0 closed form,
    // i.e. decompressing self-bound matter costs energy.  Simpson with 64
    // sub-intervals; the cost is per sub-surface particle only, and the whole
    // point of the fix is that there should be few of them.
    double al_ucold_sub(double x) const {
        const double xs = alMuS * alMuS;
        if (!(x < xs) || !(alA4 > 0.0)) return 0.0;
        const int NQ = 64;
        const double h = (xs - x) / NQ;
        double s = 0.0;
        for (int k = 0; k <= NQ; ++k) {
            const double xx = x + k * h;
            const double e = alA4 * xx * xx - alA2 * xx + alB;
            const double p = (alA4 / 3.0) * xx * xx - alA2 * xx - alB;
            if (!(e > 0.0)) continue;
            const double w = (k == 0 || k == NQ) ? 1.0 : ((k % 2) ? 4.0 : 2.0);
            s += w * (p / (e * e)) * (2.0 * alA4 * xx - alA2);
        }
        return -s * h / 3.0;
    }
    // Segment owning rho.  A boundary belongs to the UPPER segment; because every
    // boundary is a crossing (or is made continuous by construction), P, cs and
    // ucold agree there to round-off either way, but the rule must be identical
    // in all three or u_th picks up a spurious jump.
    int pp_seg(double rho) const {
        for (int i = 0; i < PP_NSEG - 1; ++i) if (rho < ppB[i]) return i;
        return PP_NSEG - 1;
    }
    double P(double rho) const {
        if (kind == 0) {
            if (cohesive) return (cohesive_rho(rho) - rho0) / 3.0;  // P(0) = -4B/3
            return (rho > rho0) ? (rho - rho0) / 3.0 : 0.0;
        }
        if (kind == 2) { if (rho <= 0.0) return 0.0; int i = pp_seg(rho); return ppK[i] * std::pow(rho, ppG[i]); }
        if (kind == 3) {
            if (!cohesive && rho <= alRho0) return 0.0;
            const double x = al_x_cohesive(rho * AL_RHO_TO_MEV);
            return ((alA4 / 3.0) * x * x - alA2 * x - alB) / AL_RHO_TO_MEV;
        }
        return K * std::pow(rho, gamma);
    }
    double cs(double rho) const {
        // dP/drho = 1/3 on BOTH sides of the surface for the free bag, so with
        // the cohesive branch on, cs is unchanged below rho0.  Returning 0
        // there (the shipped behaviour) blinds the Courant condition and the
        // AV signal velocity in exactly the material that is being stretched.
        if (kind == 0) return (cohesive || rho > rho0)
                                  ? 0.57735026918962576451 : 0.0; // 1/sqrt(3)
        if (rho <= 0.0) return 0.0;
        if (kind == 2) { int i = pp_seg(rho); return std::sqrt(ppG[i] * ppK[i] * std::pow(rho, ppG[i] - 1.0)); }
        if (kind == 3) {
            // cs^2 = dP/deps = [(4A4/3)mu^3 - 2A2 mu] / [4A4 mu^3 - 2A2 mu].
            // a2 = 0 gives exactly 1/3, i.e. the kind-0 value.
            if (!cohesive && rho <= alRho0) return 0.0;
            const double x = al_x_cohesive(rho * AL_RHO_TO_MEV), mu = std::sqrt(x);
            const double num = (4.0 * alA4 / 3.0) * x * mu - 2.0 * alA2 * mu;
            const double den = 4.0 * alA4 * x * mu - 2.0 * alA2 * mu;
            if (!(den > 0.0) || !(num > 0.0)) return 0.0;
            return std::sqrt(num / den);
        }
        return std::sqrt(gamma * K * std::pow(rho, gamma - 1.0)); // sqrt(Gamma P / rho)
    }
    // Cold specific internal energy u_cold = integral P_cold/rho^2 drho (SPEC Sec. 17)
    double ucold(double rho) const {
        // The same closed form is valid BELOW rho0 (positive there, diverging
        // as rho -> 0), which is why the cohesive branch needs no new integral
        // -- only the floor in cohesive_rho() to keep the divergence finite.
        if (kind == 0) {
            if (cohesive) {
                const double r = cohesive_rho(rho);
                return (std::log(r / rho0) + rho0 / r - 1.0) / 3.0;
            }
            return (rho > rho0) ? (std::log(rho / rho0) + rho0 / rho - 1.0) / 3.0 : 0.0;
        }
        if (rho <= 0.0) return 0.0;
        if (kind == 2) { int i = pp_seg(rho); return ppA[i] + ppK[i] * std::pow(rho, ppG[i] - 1.0) / (ppG[i] - 1.0); }
        if (kind == 3) {
            if (rho <= alRho0)
                return cohesive
                     ? al_ucold_sub(al_x_cohesive(rho * AL_RHO_TO_MEV)) : 0.0;
            const double mu = std::sqrt(al_mu2(rho * AL_RHO_TO_MEV));
            const double f = (mu - alMuS) / alDmu;
            if (f <= 0.0) return 0.0;
            const int j = (int)f;
            if (j >= AL_NU - 1) return alU[AL_NU - 1];
            return alU[j] + (f - j) * (alU[j + 1] - alU[j]);
        }
        return K * std::pow(rho, gamma - 1.0) / (gamma - 1.0);
    }
    // Baryon number density [fm^-3], the reason kind 3 exists: it is
    // -(1/3) dOmega/dmu, a derivative of the potential, not a reconstruction.
    // Defined for the two QUARK kinds; returns 0 elsewhere, so callers must check.
    //
    // Kind 0 (ROADMAP #7b) has no baryon variable of its own — it is the LINEARISED
    // bag, a pure eps-P relation — but the full bag model it is the reduction of
    // does, and the two agree by construction: with a4 = 1, a2 = 0 the kind-3
    // coefficient A4 IS (9/4pi^2)/(hbar c)^3 and n_B = (4/9) A4 mu^3 = mu^3/pi^2,
    // which is the free 3-flavour result quoted in analysis/temperature.py's header.
    // So kind 0's n_B is obtained by evaluating kind 3's formula at a4 = 1, a2 = 0
    // and B = rho0 c^2/4 — a derived diagnostic, not a change to P(rho) or cs(rho),
    // hence free with respect to the KL2002 byte regression.
    double nB_fm3(double rho) const {
        if (kind == 0) {
            if (rho <= rho0 || rho0 <= 0.0) return 0.0;
            const double A4f = qm_A4_free();
            const double epsq = (rho - 0.25 * rho0) * AL_RHO_TO_MEV;  // eps - B
            if (!(epsq > 0.0)) return 0.0;
            const double mu = std::pow(epsq / A4f, 0.25);
            return (4.0 / 9.0) * A4f * mu * mu * mu;
        }
        if (kind != 3 || rho <= alRho0) return 0.0;
        // alA4 and alA2 already carry the 1/(hbar c)^3, so the result is in fm^-3
        // directly. Dividing by (hbar c)^3 again here was a bug: it put n_B at
        // 2.5e-8 fm^-3 and E/A at 6e9 MeV.
        const double x = al_mu2(rho * AL_RHO_TO_MEV), mu = std::sqrt(x);
        const double n = (4.0 / 9.0) * alA4 * x * mu - (2.0 / 3.0) * alA2 * mu;
        return n > 0.0 ? n : 0.0;
    }
    // The code density is the ENERGY density for kinds 0 and 3, and the REST-MASS
    // density for 1 and 2 (SPEC Sec. 21). The TOV solver has to know which.
    bool is_energy_density() const { return kind == 0 || kind == 3; }

    // ------------------------------------------------- ROADMAP #7b helpers
    // A4 of the FREE massless 3-flavour gas, eps_q = A4 mu^4, in MeV/fm^3 per MeV^4.
    static double qm_A4_free() {
        const double h3 = HBARC_MEVFM * HBARC_MEVFM * HBARC_MEVFM;
        return (9.0 / (4.0 * PI * PI)) / h3;
    }
    bool is_quark() const { return kind == 0 || kind == 3; }
    // Density at which P = 0, i.e. the self-bound surface. Zero for the two
    // gravitationally bound kinds, which have no surface at finite density.
    double surface_rho() const { return kind == 0 ? rho0 : (kind == 3 ? alRho0 : 0.0); }
    // Energy per baryon [MeV]. Quark kinds only: eps/n_B with eps = rho c^2,
    // which is the code density by convention for exactly these two kinds.
    double EoverA_MeV(double rho) const {
        const double n = nB_fm3(rho);
        if (!(n > 0.0)) return 0.0;
        return rho * AL_RHO_TO_MEV / n;
    }
    // E/A at P = 0 — the Witten criterion (SPEC Sec. 22.2). Evaluated just above
    // the surface because n_B is defined to vanish at and below it.
    double EoverA_zeroP_MeV() const {
        const double s = surface_rho();
        return (s > 0.0) ? EoverA_MeV(s * (1.0 + 1e-7)) : 0.0;
    }
    // ------------------------------------------- SPEC Sec. 25: the baryon ledger
    // ONE mass-per-baryon constant, m_n, plays two roles below and they must be the
    // same number or the two ledgers stop being comparable: it is the rest-mass
    // kinds' unpinned m_B (Read et al. define rho = m_B n_B without fixing m_B), and
    // it is the unit the baryon COUNT is expressed in (mB = N_B * m_n).
    //
    // nb_mass(): the per-particle baryon invariant of Sec. 25.2, expressed as a MASS
    // in code units so it is O(1e-4) beside m_i instead of O(1e53):
    //     mB = N_B * m_n = n_B(rho) * (m/rho) * m_n
    // with V = m/rho the standard SPH volume element, which is the right choice under
    // EITHER interpretation of rho. It is NOT an exact volume partition: the identity
    // in SPH is rho_i = sum_j m_j W_ij (verified to 1e-15 on this code's own
    // snapshots), whereas sum_j (m_j/rho_j) W_ij is only approximately 1 — measured
    // median 1.0027, range 0.846-1.136 over a 4046-particle t=0 state. So sum_i N_B,i
    // is a discrete estimate of the volume integral of n_B, not an exact one, and the
    // aggregate size of that error is the SPH-vs-ODE baryon number the star build
    // prints (-0.02% for the shipped quark star). Per kind:
    //   kinds 1, 2 (REST-MASS density): n_B = rho/m_B by the definition of the
    //     convention, so N_B = (rho/m_n)(m/rho) = m/m_n EXACTLY, at every density,
    //     for all time, and mB = m. Returned in the cancelled form on purpose:
    //     multiplying by rho and dividing by it again would put round-off into an
    //     algebraic identity that test T25-c checks to 1e-15.
    //   kinds 0, 3 (ENERGY density): mB = m * m_n / (E/A)(rho), which genuinely
    //     depends on WHEN it is evaluated — that is the whole reason it is frozen.
    //
    // Sub-surface particles: nB_fm3 returns 0 at and below the surface and a relaxed
    // SPH quark star does have such particles, so the naive value would be 0 and
    // their baryons would silently vanish (a one-directional loss no conservation
    // test can see, because a constant array of wrong values is still constant).
    // The zero-pressure limit is the physically correct value for matter at P = 0.
    double nb_mass(double rho, double m, double mn_MeV, bool* below_surface) const {
        if (below_surface) *below_surface = false;
        if (!is_energy_density()) return m;
        const double s = surface_rho();
        double EA;
        if (rho > s) {
            EA = EoverA_MeV(rho);
        } else {
            EA = EoverA_zeroP_MeV();
            if (below_surface) *below_surface = true;
        }
        return (EA > 0.0) ? (m * mn_MeV / EA) : 0.0;
    }
    // Cold energy per baryon at rho, defined for EVERY kind (the quark kinds' own
    // eps/n_B, the rest-mass kinds' m_n(1 + u_cold) — rest mass plus the compression
    // energy the EOS itself integrates). Used only for reporting.
    double EoverA_cold_MeV(double rho, double mn_MeV) const {
        if (is_energy_density()) {
            const double s = surface_rho();
            return (rho > s) ? EoverA_MeV(rho) : EoverA_zeroP_MeV();
        }
        return mn_MeV * (1.0 + ucold(rho));
    }
    // E/A at zero pressure for every kind: the per-species CONSTANT that defines the
    // chemical ledger E_chem = sum N_B (E/A)^0. m_n for the rest-mass kinds (their
    // zero-pressure state is free nucleons by construction of the convention).
    double EoverA_zeroP_any_MeV(double mn_MeV) const {
        return is_energy_density() ? EoverA_zeroP_MeV() : mn_MeV;
    }
    // ---- the two matching conditions across a conversion front (ROADMAP #7b) ----
    // Both are inversions of this EOS's COLD relations, so both are exact for
    // kind 0 and closed-form-or-bisected for kind 3. Quark kinds only.
    //
    // (i) constant pressure — the subsonic deflagration case: P is continuous
    //     across the front, so the post-conversion state is the quark state at the
    //     pre-conversion pressure.
    double rho_at_P(double Pt) const {
        if (Pt < 0.0) Pt = 0.0;
        if (kind == 0) return rho0 + 3.0 * Pt;                       // P = (rho - rho0)/3
        if (kind != 3) return 0.0;
        // (A4/3) x^2 - A2 x - (B + P) = 0 with x = mu^2; take the + root, then
        // eps = A4 x^2 - A2 x + B.
        const double Pm = Pt * AL_RHO_TO_MEV;
        const double a = alA4 / 3.0, b = -alA2, c = -(alB + Pm);
        const double disc = b * b - 4.0 * a * c;
        if (!(disc > 0.0)) return alRho0;
        const double x = (-b + std::sqrt(disc)) / (2.0 * a);
        const double eps = alA4 * x * x - alA2 * x + alB;
        const double r = eps / AL_RHO_TO_MEV;
        return r > alRho0 ? r : alRho0;
    }
    // (ii) constant baryon density — a PROXY for a detonation, where the fluid has
    //      no time to expand. It is not the relativistic combustion adiabat /
    //      Chapman-Jouguet condition, and is declared as a proxy wherever reported.
    double rho_at_nB(double n) const {
        if (!(n > 0.0)) return surface_rho();
        if (kind == 0) {
            const double A4f = qm_A4_free();
            const double mu = std::cbrt(9.0 * n / (4.0 * A4f));
            const double epsq = A4f * mu * mu * mu * mu;
            const double r = (epsq + 0.25 * rho0 * AL_RHO_TO_MEV) / AL_RHO_TO_MEV;
            return r > rho0 ? r : rho0;
        }
        if (kind != 3) return 0.0;
        // n_B(mu) = (4/9) A4 mu^3 - (2/3) A2 mu is monotonic above the surface, so
        // bisect in mu. Called only at a conversion EVENT (once per particle, ever),
        // so 200 iterations cost nothing and are deterministic.
        auto nof = [&](double mu) {
            return (4.0 / 9.0) * alA4 * mu * mu * mu - (2.0 / 3.0) * alA2 * mu;
        };
        double lo = alMuS, hi = AL_MUMAX;
        if (nof(hi) <= n) hi = AL_MUMAX;              // clamp at the top of the table
        for (int i = 0; i < 200; ++i) {
            const double m = 0.5 * (lo + hi);
            if (nof(m) < n) lo = m; else hi = m;
        }
        const double mu = 0.5 * (lo + hi), x = mu * mu;
        const double eps = alA4 * x * x - alA2 * x + alB;
        const double r = eps / AL_RHO_TO_MEV;
        return r > alRho0 ? r : alRho0;
    }
};

// ------------------------------- interacting quark matter (kind 3) construction
// Named parameter sets. The default is the reference set of arXiv:2010.01509
// (B^1/4 = 135 MeV, a4 = 0.7, Delta = 80 MeV, m_s = 100 MeV), for which that paper
// quotes M_max = 2.58 Msun — the number this implementation is validated against.
// Note a2 = m_s^2 - 4 Delta^2 is NEGATIVE for that set, which the paper discusses:
// it lowers the effective bag constant and favours quark stars.
struct QMPreset { const char* name; double B14, a4, Delta, ms; };
static const QMPreset QM_PRESETS[] = {
    { "ABPR",  135.0, 0.7, 80.0, 100.0 },   // arXiv:2010.01509 reference set
    { "free",  145.0, 1.0,  0.0,   0.0 },   // massless, no QCD correction, no gap
                                            // == the kind-0 linearised bag
    { "cfl90", 138.0, 0.7, 90.0, 100.0 },
    { "ms150", 135.0, 0.7, 80.0, 150.0 },
};
static const QMPreset* qm_find(const char* n) {
    for (auto& q : QM_PRESETS) if (!strcmp(q.name, n)) return &q;
    return nullptr;
}

static void qm_build(EOS& e, double B14, double a4, double Delta, double ms) {
    e.kind = 3;
    CHECK(B14 > 0 && a4 > 0 && Delta >= 0 && ms >= 0,
          "quark matter: need B^(1/4)>0, a4>0, Delta>=0, m_s>=0 "
          "(got %.6g, %.6g, %.6g, %.6g)", B14, a4, Delta, ms);
    const double h3 = HBARC_MEVFM * HBARC_MEVFM * HBARC_MEVFM;
    e.alB  = (B14 * B14 * B14 * B14) / h3;                       // MeV/fm^3
    e.alA4 = (9.0 / (4.0 * PI * PI)) * a4 / h3;                  // eps = A4 mu^4 - ...
    e.alA2 = (3.0 / (4.0 * PI * PI)) * (ms * ms - 4.0 * Delta * Delta) / h3;
    // Surface: P = 0. P is monotonic in mu above the physical branch, so bisect.
    double lo = 1.0, hi = AL_MUMAX;
    auto Pof = [&](double mu) {
        const double x = mu * mu;
        return (e.alA4 / 3.0) * x * x - e.alA2 * x - e.alB;
    };
    CHECK(Pof(hi) > 0, "quark matter: P stays negative up to mu=%g MeV; parameters "
          "give no physical branch", AL_MUMAX);
    for (int i = 0; i < 200; ++i) { double m = 0.5 * (lo + hi); if (Pof(m) < 0) lo = m; else hi = m; }
    e.alMuS = 0.5 * (lo + hi);
    const double x0 = e.alMuS * e.alMuS;
    e.alRho0 = (e.alA4 * x0 * x0 - e.alA2 * x0 + e.alB) / AL_RHO_TO_MEV;   // code units
    e.alB_code = e.alB / AL_RHO_TO_MEV;
    // u_cold = int_{eps_s}^{eps} P/eps'^2 deps', accumulated in mu (smooth integrand).
    //   deps/dmu = 4 A4 mu^3 - 2 A2 mu
    e.alDmu = (AL_MUMAX - e.alMuS) / (AL_NU - 1);
    e.alU[0] = 0.0;
    auto integrand = [&](double mu) {
        const double x = mu * mu;
        const double P = (e.alA4 / 3.0) * x * x - e.alA2 * x - e.alB;
        const double eps = e.alA4 * x * x - e.alA2 * x + e.alB;
        const double depsdmu = 4.0 * e.alA4 * x * mu - 2.0 * e.alA2 * mu;
        return (eps > 0.0) ? P / (eps * eps) * depsdmu : 0.0;
    };
    for (int i = 1; i < AL_NU; ++i) {   // Simpson on each sub-interval
        const double a = e.alMuS + (i - 1) * e.alDmu, b = a + e.alDmu;
        e.alU[i] = e.alU[i - 1] +
                   (e.alDmu / 6.0) * (integrand(a) + 4.0 * integrand(0.5 * (a + b)) + integrand(b));
    }
    // u_cold is dimensionless (units of c^2) only if P and eps share units, which
    // they do here (both MeV/fm^3), so no conversion is needed on alU.
    CHECK(std::isfinite(e.alU[AL_NU - 1]) && e.alU[AL_NU - 1] >= 0.0,
          "quark matter: u_cold tabulation produced %g at the top of the grid",
          e.alU[AL_NU - 1]);
}

// Bitwise EOS comparison, used to decide whether a binary pair is one material
// or two. Exact, not tolerance-based: a 1-ULP difference in K IS a different EOS,
// and running star B's particles on star A's table would be silent. Field by
// field rather than memcmp, because EOS has padding after `kind`.
static bool eos_identical(const EOS& a, const EOS& b) {
    if (a.kind != b.kind || a.rho0 != b.rho0 || a.K != b.K || a.gamma != b.gamma) return false;
    for (int i = 0; i < PP_NSEG; ++i)
        if (a.ppK[i] != b.ppK[i] || a.ppG[i] != b.ppG[i] || a.ppA[i] != b.ppA[i]) return false;
    for (int i = 0; i < PP_NSEG - 1; ++i) if (a.ppB[i] != b.ppB[i]) return false;
    if (a.alA4 != b.alA4 || a.alA2 != b.alA2 || a.alB != b.alB || a.alMuS != b.alMuS) return false;
    return true;
}

// A default-constructed EOS is kind 0 with rho0 = 0, i.e. P = rho/3 with no
// surface — perfectly runnable nonsense. Anything that loads an EOS from a file
// must be able to refuse that, rather than simulate it.
static bool eos_is_configured(const EOS& e) {
    if (e.kind == 0) return e.rho0 > 0.0 && std::isfinite(e.rho0);
    if (e.kind == 1) return e.K > 0.0 && e.gamma > 1.0 && std::isfinite(e.K);
    if (e.kind == 2) return e.ppK[0] > 0.0 && e.ppB[0] > 0.0;
    return e.kind == 3 && e.alA4 > 0.0 && e.alB > 0.0 && e.alMuS > 0.0;
}

// ------------------------------------------- piecewise-polytrope construction
// Fixed 4-piece SLy crust (Read et al. Table II) at the 9-significant-digit
// precision of the original fit; the paper prints 6, which is not enough (see
// the boundary discussion below).  PP_CRUST_KDYN is K for P in dyn/cm^2 and rho
// in g/cc.
//
// UNITS TRAP: Table II's caption claims its K_i give P in dyn/cm^2.  That is
// wrong — the printed values are these divided by c^2, i.e. they give P/c^2 in
// g/cc (the c=1 convention of the paper's own Sec. III).  LALSuite carries the
// same correction verbatim.  Table III's p1, by contrast, really is in dyn/cm^2.
// So the two halves of the published parametrization use different conventions;
// pp_build below applies /c^2 to both because both arrays here are dyn/cm^2.
static const double PP_CRUST_G[4]    = { 1.58424999, 1.28732904, 0.62223344, 1.35692395 };
static const double PP_CRUST_KDYN[4] = { 6.11252036792443e12, 9.54352947022931e14,
                                         4.787640050002652e22, 3.593885515256112e13 };
static const double PP_RHO1_CGS   = 5.011872336272714e14; // 10^14.7 g/cc, fixed by the parametrization
static const double PP_RHO2_CGS   = 1.0e15;               // 10^15.0 g/cc, fixed
static const double PP_RHO_FLOOR_CGS = 1.0e3;             // lower edge of the Appendix C crust fit

// Named 4-parameter fits, Read et al. 2009 Table III (log10 p1 with p1 in
// dyn/cm^2).  Verified digit-for-digit against arXiv:0812.2163 Table III by two
// independent lookups plus a tiebreaker.
//
// VALIDATION TARGET.  Table III gives, for every observable, BOTH the tabulated
// EOS value O_tab AND a percentage column defined in its caption as
// (O_fit/O_tab - 1)*100, i.e. the error of the piecewise fit itself.  So the
// fit's own M_max and R_1.4 are recoverable as O_tab*(1 + pct/100), and THAT is
// what a TOV solve on these segments must reproduce — not O_tab.  Measured over
// ten fits: mean |error| 0.033% on M_max and 0.040% on R_1.4, worst 0.055%.
// Comparing against O_tab instead licenses a ~1% error as "expected", which is
// ~30x looser than the real accuracy, and it misattributes ALF2: against O_tab
// it looks like a 5.2% outlier, but -5.26% is precisely the fit error the PAPER
// publishes for ALF2, and this code reproduces the fit value to 0.009%.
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
    // NOT from Read et al. Table III.  Fit to the tabulated SFHo+HD EOS (SFHo +
    // hyperons + deltas, x_sigma_delta = 1.15; Drago et al. 2014 / Burgio et al.
    // 2018) shipped as arXiv-1908.02501v2/EOS_SFho+HD.dat (cols: p [km^-2],
    // eps [km^-2], n_B [fm^-3]; rho = 1.66e-24 g * n_B).  The two-families soft
    // hadronic EOS of arXiv:1904.01545 / arXiv:1908.02501.  A plain log-p fit
    // leaves 1.6-1.8% TOV errors, so the four parameters were refit directly on
    // TOV observables (M, R at fixed p_c spanning 1.1 Msun..M_max) with a log-p
    // regularizer.  VALIDATION TARGET (this fit vs table TOV, both solved with
    // eps(p) from the same construction): table M_max = 1.583 Msun @ R = 10.10 km,
    // R(1.35) = 10.91 km, R(1.20) = 11.16 km; fit gives M_max -0.14%,
    // R(1.35) +0.37%, R(1.20) +0.09%.  Segment shape residual vs table is large
    // (rms 0.048 dex, max 0.13 dex over rho = 1.6e14..2.3e15) — the hyperon/delta
    // onset kink cannot be captured by 3 fixed-boundary segments; the M-R curve
    // is the fidelity claim here, NOT p(rho) pointwise.
    { "SFHoHD", 34.272, 2.413, 2.845, 2.052 },
};
static const PPPreset* pp_find(const char* name) {
    for (auto& p : PP_PRESETS) if (!strcmp(p.name, name)) return &p;
    return nullptr;
}

// Build the 7-segment table from the 4 free parameters, with every segment
// constant multiplied by lambda (lambda = 1 is the published EOS).
//
// lambda is the TOV-matching knob (SPEC Sec. 20b).  Scaling ALL K_i by a common
// factor leaves the segment structure invariant ANALYTICALLY: every derived
// boundary is a ratio K_j/K_{j+1} in which lambda cancels, and ppB[4], ppB[5] are
// fixed by the parametrization anyway.  In floating point the cancellation is only
// up to rounding — measured, 3 of the 6 boundaries move by ~1 ULP (worst relative
// shift 6.5e-16 at lambda = 0.53) because (lambda a)/(lambda b) need not round to
// a/b.  That is far below every physical tolerance here, but it is why the code
// says "invariant", not "bit-identical".  The chained ppA are linear in K and so
// scale by lambda (verified to 1.3e-15).  The net effect is purely to stiffen
// (lambda > 1) or soften (lambda < 1) the star at fixed composition — a clean
// one-parameter family, which is what makes the (M, R) refit possible.  Verified
// at lambda = 0.53: P still monotonic, u_cold still >= 0, continuity still 3e-15.
//   K_code = lambda * (K_dyn / c^2) * RHOU_CGS^(Gamma-1)
// Boundaries: the three crust boundaries and the crust-core join rho0 are all
// polytrope CROSSINGS, computed here rather than taken from the tabulated
// dividing densities.  This matters: the printed 6-digit densities are rounded
// away from the true crossings by up to 1.7e-4 relative, which leaves a ~1.2e-4
// jump in P; computing them instead makes P continuous to ~1e-15.  ppB[4] and
// ppB[5] are fixed by the parametrization, with continuity carried by K2 and K3.
static void pp_build(EOS& e, double log10p1, double g1, double g2, double g3, double lambda) {
    e.kind = 2;
    CHECK(lambda > 0.0 && std::isfinite(lambda),
          "piecewise polytrope: lambda must be a positive finite scale (got %.8g)", lambda);
    const double c2 = C_CGS * C_CGS;
    for (int i = 0; i < 4; ++i) {
        e.ppG[i] = PP_CRUST_G[i];
        e.ppK[i] = lambda * (PP_CRUST_KDYN[i] / c2) * std::pow(RHOU_CGS, PP_CRUST_G[i] - 1.0);
    }
    e.ppG[4] = g1; e.ppG[5] = g2; e.ppG[6] = g3;
    // Gamma == 1 would divide by zero in ucold.  Gamma < 1 is legitimate and must
    // NOT be rejected: crust piece 3 has Gamma = 0.62223344.
    for (int i = 0; i < PP_NSEG; ++i)
        CHECK(std::fabs(e.ppG[i] - 1.0) > 1e-9,
              "piecewise polytrope: Gamma[%d] = %.12g is 1, u_cold is singular there", i, e.ppG[i]);
    for (int j = 0; j < 3; ++j)
        e.ppB[j] = std::pow(e.ppK[j] / e.ppK[j + 1], 1.0 / (e.ppG[j + 1] - e.ppG[j]));
    const double r1 = PP_RHO1_CGS / RHOU_CGS, r2 = PP_RHO2_CGS / RHOU_CGS;
    const double p1 = lambda * std::pow(10.0, log10p1) / (RHOU_CGS * c2);
    e.ppK[4] = p1 / std::pow(r1, g1);
    e.ppK[5] = e.ppK[4] * std::pow(r1, g1 - g2);
    e.ppK[6] = e.ppK[5] * std::pow(r2, g2 - g3);
    e.ppB[3] = std::pow(e.ppK[3] / e.ppK[4], 1.0 / (g1 - e.ppG[3])); // crust-core join
    e.ppB[4] = r1; e.ppB[5] = r2;
    for (int j = 0; j + 2 < PP_NSEG; ++j)
        CHECK(e.ppB[j] < e.ppB[j + 1],
              "piecewise polytrope: boundaries not ascending, ppB[%d]=%.8g >= ppB[%d]=%.8g "
              "(log10p1=%.4f Gammas=%.4g/%.4g/%.4g) — the crust-core join fell outside "
              "the crust range, so this parameter set is unusable",
              j, e.ppB[j], j + 1, e.ppB[j + 1], log10p1, g1, g2, g3);
    // Chained u_cold constants: ppA[0] = 0 makes u_cold -> 0 as rho -> 0 (the
    // lowest segment has Gamma > 1), and each later constant is fixed by
    // continuity at the boundary below it.  Omitting this chaining injects
    // discontinuities of order 1e-2 c^2 into u_th = max(0, u - u_cold).
    e.ppA[0] = 0.0;
    for (int i = 0; i + 1 < PP_NSEG; ++i) {
        const double b = e.ppB[i];
        e.ppA[i + 1] = e.ppA[i] + e.ppK[i] * std::pow(b, e.ppG[i] - 1.0) / (e.ppG[i] - 1.0)
                                - e.ppK[i + 1] * std::pow(b, e.ppG[i + 1] - 1.0) / (e.ppG[i + 1] - 1.0);
    }
}

// ------------------------------------------------------------- pseudo-potential
struct Pot {
    int kind = 0; // 0 = Paczynski-Wiita, 1 = Kluzniak-Lee (corrected sign)
    double phi(double M, double s) const {
        double rg = 2.0 * M;
        if (kind == 0) {
            double d = s - rg; if (d < 1e-12) d = 1e-12;
            return -M / d;
        }
        double ex = 3.0 * rg / s; if (ex > 600.0) ex = 600.0; // finite for s << r_g (no inf)
        return -(M / (3.0 * rg)) * (std::exp(ex) - 1.0);
    }
    // magnitude of the (inward) acceleration at distance s
    double amag(double M, double s) const {
        double rg = 2.0 * M;
        if (kind == 0) { double d = s - rg; if (d < 1e-12) d = 1e-12; return M / (d * d); }
        double ex = 3.0 * rg / s; if (ex > 600.0) ex = 600.0; // finite for s << r_g (no inf)
        return (M / (s * s)) * std::exp(ex);
    }
    double vcirc(double M, double s) const { return std::sqrt(s * amag(M, s)); }
    double Omega(double M, double s) const { return vcirc(M, s) / s; }
    double kappa2(double M, double s) const { // (1/r^3) d(r^4 Omega^2)/dr
        double rg = 2.0 * M;
        if (kind == 0) {
            double d = s - rg;
            return M * (s - 3.0 * rg) / (s * d * d * d);
        }
        return (M / (s * s * s)) * std::exp(3.0 * rg / s) * (1.0 - 3.0 * rg / s);
    }
};

// ---------------------------------------------------------------------- kernel
// M4 cubic spline, support 2h (SPEC Sec. 4). W = f(u)/(pi h^3), u = r/h.
static inline double kernW(double r, double h) {
    double u = r / h;
    double f;
    if (u < 1.0)      f = 1.0 - 1.5 * u * u + 0.75 * u * u * u;
    else if (u < 2.0) { double t = 2.0 - u; f = 0.25 * t * t * t; }
    else return 0.0;
    return f / (PI * h * h * h);
}
static inline double kernFprime(double u) { // dW/dr = fprime(u)/(pi h^4)
    if (u < 1.0)      return -3.0 * u + 2.25 * u * u;
    else if (u < 2.0) { double t = 2.0 - u; return -0.75 * t * t; }
    return 0.0;
}
// Enclosed-mass fraction of the spline kernel for gravity softening (SPEC Sec. 5)
static inline double msoft(double u) {
    if (u >= 2.0) return 1.0;
    double u2 = u * u, u3 = u2 * u;
    if (u < 1.0) return (4.0 / 3.0) * u3 - 1.2 * u2 * u3 + 0.5 * u3 * u3;
    double u4 = u2 * u2, u5 = u4 * u, u6 = u3 * u3;
    return -1.0 / 15.0 + (8.0 / 3.0) * u3 - 3.0 * u4 + 1.2 * u5 - u6 / 6.0;
}
// Sec. 3 fixes, 2026-07-29 (docs/NEWTONIAN_MASS_LEDGER.md): pair POTENTIAL of the
// spline-softened force above. psisoft is the exact antiderivative of msoft,
//     d/du [-psisoft(u)] = msoft(u) / u^2,   psisoft(u >= 2) = 1/u,
// continuous at u = 1 and u = 2 (14/15 and 1/2), so the pair interaction energy
// -m_i m_j psisoft(r/hbar)/hbar is the potential whose gradient is exactly the
// softened force the momentum equation applies (Hernquist & Katz 1989). Feeds ONLY
// the appended E_grav_soft column; the unsoftened phi diagnostic of SPEC Sec. 17
// is deliberately left untouched (byte continuity of the E_selfgrav column).
static inline double psisoft(double u) {
    if (u >= 2.0) return 1.0 / u;
    double u2 = u * u, u3 = u2 * u;
    if (u < 1.0) return 1.4 - (2.0 / 3.0) * u2 + 0.3 * u2 * u2 - 0.1 * u2 * u3;
    double u4 = u2 * u2, u5 = u4 * u;
    return -1.0 / (15.0 * u) + 1.6 - (4.0 / 3.0) * u2 + u3 - 0.3 * u4 + u5 / 30.0;
}

// ------------------------------------------------------------ stellar structure
struct Profile {
    vector<double> r, rho, men;  // radius, density, enclosed mass (ascending r)
    double R = 0, M = 0, rhoc = 0;
    // SPEC Sec. 25.7. BARYON mass with the PROPER GR volume element,
    //     M_B = int n_B(rho) m_n 4 pi r^2 dr / sqrt(1 - 2m/r),
    // filled only by tov_integrate_gen (a TOV integration is the only place
    // 1-2m/r exists). Zero from the Newtonian solvers, which have no such
    // factor and for which it would be meaningless. For the rest-mass kinds it
    // is identically the rest-mass integral `M`; for the quark kinds it is NOT
    // (there `rho` is an energy density, so `M` is a proper-volume ENERGY
    // integral and only this one counts baryons).
    double MB = 0;
    double rho_at(double rr) const { return interp(rr, rho); }
    double m_at(double rr) const { return interp(rr, men); }
    double r_at_massfrac(double f) const { // inverse of men/M
        double target = f * M;
        size_t lo = 0, hi = men.size() - 1;
        if (target <= men.front()) return r.front();
        if (target >= men.back()) return r.back();
        while (hi - lo > 1) { size_t mid = (lo + hi) / 2; if (men[mid] < target) lo = mid; else hi = mid; }
        double t = (target - men[lo]) / std::max(men[hi] - men[lo], 1e-300);
        return r[lo] + t * (r[hi] - r[lo]);
    }
private:
    double interp(double rr, const vector<double>& y) const {
        if (rr <= r.front()) return y.front();
        if (rr >= r.back()) return y.back();
        size_t lo = 0, hi = r.size() - 1;
        while (hi - lo > 1) { size_t mid = (lo + hi) / 2; if (r[mid] < rr) lo = mid; else hi = mid; }
        double t = (rr - r[lo]) / std::max(r[hi] - r[lo], 1e-300);
        return y[lo] + t * (y[hi] - y[lo]);
    }
};

// Quark star: dm/dr = 4 pi r^2 rho ; drho/dr = -3 m rho / r^2 (from dP/dr, P=(rho-rho0)/3)
static Profile integrate_quark(double rho0, double rhoc, int store_every) {
    Profile p; p.rhoc = rhoc;
    double a = std::sqrt((1.0 / 3.0) / (4.0 * PI * rho0)); // length scale
    double dr = a / 8000.0;
    double r = dr;                       // series start
    double m = (4.0 * PI / 3.0) * rhoc * r * r * r;
    double rho = rhoc;
    p.r.push_back(0.0); p.rho.push_back(rhoc); p.men.push_back(0.0);
    auto fm = [](double r, double rho) { return 4.0 * PI * r * r * rho; };
    auto fr = [](double r, double m, double rho) { return (r > 0) ? -3.0 * m * rho / (r * r) : 0.0; };
    int step = 0;
    while (r < 100.0 * a) {
        double m0 = m, rho0v = rho, r0 = r;
        double k1m = fm(r, rho),                 k1r = fr(r, m, rho);
        double k2m = fm(r + 0.5 * dr, rho + 0.5 * dr * k1r), k2r = fr(r + 0.5 * dr, m + 0.5 * dr * k1m, rho + 0.5 * dr * k1r);
        double k3m = fm(r + 0.5 * dr, rho + 0.5 * dr * k2r), k3r = fr(r + 0.5 * dr, m + 0.5 * dr * k2m, rho + 0.5 * dr * k2r);
        double k4m = fm(r + dr, rho + dr * k3r), k4r = fr(r + dr, m + dr * k3m, rho + dr * k3r);
        m   += dr / 6.0 * (k1m + 2 * k2m + 2 * k3m + k4m);
        rho += dr / 6.0 * (k1r + 2 * k2r + 2 * k3r + k4r);
        r += dr; step++;
        if (rho <= rho0 || !std::isfinite(rho)) {
            double f = (rho0v - rho0) / std::max(rho0v - rho, 1e-300);
            f = std::min(std::max(f, 0.0), 1.0);
            double Rs = r0 + f * dr, Ms = m0 + f * (m - m0);
            p.r.push_back(Rs); p.rho.push_back(rho0); p.men.push_back(Ms);
            p.R = Rs; p.M = Ms;
            return p;
        }
        if (step % store_every == 0) { p.r.push_back(r); p.rho.push_back(rho); p.men.push_back(m); }
    }
    p.R = r; p.M = m;
    return p;
}

static Profile solve_quark(double rho0, double Mtarget) {
    auto Mof = [&](double th) { return integrate_quark(rho0, th * rho0, 1000000).M; };
    double lo = 1.0 + 1e-6, hi = 1.5;
    while (Mof(hi) < Mtarget && hi < 1e6) hi *= 1.5;
    CHECK(Mof(hi) >= Mtarget, "quark shooting: cannot bracket M=%g (rho0=%g)", Mtarget, rho0);
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi);
        if (Mof(mid) < Mtarget) lo = mid; else hi = mid;
    }
    Profile p = integrate_quark(rho0, 0.5 * (lo + hi) * rho0, 4);
    return p;
}

// Polytrope: Lane-Emden n = 1/(Gamma-1), then scale to (M, R). This IS the
// shooting solution for K (the LE scaling gives the unique K, rho_c matching M,R).
static Profile solve_poly(double gamma, double Mtarget, double Rcode, double& Kout, double& rhocOut) {
    double n = 1.0 / (gamma - 1.0);
    // integrate theta'' = -theta^n - (2/xi) theta'
    vector<double> XI, TH, DTH;
    double xi = 1e-8, th = 1.0, dth = 0.0, dxi = 1e-4;
    XI.push_back(0); TH.push_back(1); DTH.push_back(0);
    auto f2 = [&](double xi, double th, double dth) {
        double tp = (th > 0) ? std::pow(th, n) : 0.0;
        return -tp - 2.0 / std::max(xi, 1e-12) * dth;
    };
    int step = 0;
    double xi1 = 0, dth1 = 0;
    while (xi < 100.0) {
        double th0 = th, dth0 = dth, xi0 = xi;
        double k1t = dth,                      k1d = f2(xi, th, dth);
        double k2t = dth + 0.5 * dxi * k1d,    k2d = f2(xi + 0.5 * dxi, th + 0.5 * dxi * k1t, dth + 0.5 * dxi * k1d);
        double k3t = dth + 0.5 * dxi * k2d,    k3d = f2(xi + 0.5 * dxi, th + 0.5 * dxi * k2t, dth + 0.5 * dxi * k2d);
        double k4t = dth + dxi * k3d,          k4d = f2(xi + dxi, th + dxi * k3t, dth + dxi * k3d);
        th  += dxi / 6.0 * (k1t + 2 * k2t + 2 * k3t + k4t);
        dth += dxi / 6.0 * (k1d + 2 * k2d + 2 * k3d + k4d);
        xi += dxi; step++;
        if (th <= 0.0) {
            double f = th0 / std::max(th0 - th, 1e-300);
            xi1 = xi0 + f * dxi;
            dth1 = dth0 + f * (dth - dth0);
            break;
        }
        if (step % 10 == 0) { XI.push_back(xi); TH.push_back(th); DTH.push_back(dth); }
    }
    CHECK(xi1 > 0, "Lane-Emden integration failed (gamma=%g)", gamma);
    double a = Rcode / xi1;
    double rhoc = Mtarget / (4.0 * PI * a * a * a * xi1 * xi1 * (-dth1));
    double K = 4.0 * PI * a * a * std::pow(rhoc, 1.0 - 1.0 / n) / (n + 1.0);
    Kout = K; rhocOut = rhoc;
    Profile p; p.rhoc = rhoc; p.R = Rcode; p.M = Mtarget;
    for (size_t i = 0; i < XI.size(); ++i) {
        double rr = a * XI[i];
        double rh = rhoc * ((TH[i] > 0) ? std::pow(TH[i], n) : 0.0);
        double mm = -4.0 * PI * a * a * a * rhoc * XI[i] * XI[i] * DTH[i];
        p.r.push_back(rr); p.rho.push_back(rh); p.men.push_back(mm);
    }
    p.r.push_back(Rcode); p.rho.push_back(0.0);
    p.men.push_back(-4.0 * PI * a * a * a * rhoc * xi1 * xi1 * dth1);
    // normalize enclosed mass exactly to Mtarget (round-off of LE integration)
    double scale = Mtarget / p.men.back();
    for (auto& v : p.men) v *= scale;
    return p;
}

// General Newtonian hydrostatic integration for an arbitrary cold EOS.  Used by
// the piecewise polytrope; the quark and single-polytrope paths keep their own
// specialised solvers so their floating-point output is untouched.
//   dm/dr   = 4 pi r^2 rho
//   drho/dr = -rho m / (r^2 dP/drho),   dP/drho = cs^2
// Note solve_poly's Lane-Emden reduction cannot be reused here: it presumes one
// (K, Gamma) at every radius, and it solves for K from (M, R) — the inverse of
// what a piecewise polytrope needs, where the K_i are fixed by the fit.
static Profile integrate_hydro(const EOS& eos, double rhoc, double rho_floor, int store_every) {
    Profile p; p.rhoc = rhoc;
    const double cs0 = eos.cs(rhoc);
    CHECK(cs0 > 0.0 && std::isfinite(cs0),
          "integrate_hydro: non-positive central sound speed (rhoc=%.8g, cs=%.8g)", rhoc, cs0);
    const double a = std::sqrt(cs0 * cs0 / (4.0 * PI * rhoc)); // hydrostatic length scale
    const double dr = a / 8000.0;
    double r = dr;                       // series start, as in integrate_quark
    double m = (4.0 * PI / 3.0) * rhoc * r * r * r;
    double rho = rhoc;
    p.r.push_back(0.0); p.rho.push_back(rhoc); p.men.push_back(0.0);
    auto fm = [](double r, double rho) { return 4.0 * PI * r * r * rho; };
    auto fr = [&](double r, double m, double rho) {
        if (r <= 0.0 || rho <= 0.0) return 0.0;
        const double cs = eos.cs(rho), dPdrho = cs * cs;
        if (!(dPdrho > 0.0)) return 0.0;
        return -rho * m / (r * r * dPdrho);
    };
    int step = 0;
    // Domain cap. 100a (what integrate_quark uses) is NOT enough here: a star
    // centred near the crust-core join is crust-dominated and enormous — measured
    // for SLy at rho_c = rho_0, R = 883a. The cap is only a runaway guard, and
    // overrunning it is a hard error below, so make it generous.
    while (r < 2000.0 * a) {
        double m0 = m, rho0v = rho, r0 = r;
        double k1m = fm(r, rho),                 k1r = fr(r, m, rho);
        double k2m = fm(r + 0.5 * dr, rho + 0.5 * dr * k1r), k2r = fr(r + 0.5 * dr, m + 0.5 * dr * k1m, rho + 0.5 * dr * k1r);
        double k3m = fm(r + 0.5 * dr, rho + 0.5 * dr * k2r), k3r = fr(r + 0.5 * dr, m + 0.5 * dr * k2m, rho + 0.5 * dr * k2r);
        double k4m = fm(r + dr, rho + dr * k3r), k4r = fr(r + dr, m + dr * k3m, rho + dr * k3r);
        m   += dr / 6.0 * (k1m + 2 * k2m + 2 * k3m + k4m);
        rho += dr / 6.0 * (k1r + 2 * k2r + 2 * k3r + k4r);
        r += dr; step++;
        // Unlike integrate_quark, a non-finite density is an error rather than a
        // surface: silently treating NaN as "surface reached" fabricates a radius.
        CHECK(std::isfinite(rho) && std::isfinite(m),
              "integrate_hydro: non-finite state at r=%.8g (rhoc=%.8g, rho=%.8g, m=%.8g)",
              r, rhoc, rho, m);
        if (rho <= rho_floor) {
            double f = (rho0v - rho_floor) / std::max(rho0v - rho, 1e-300);
            f = std::min(std::max(f, 0.0), 1.0);
            double Rs = r0 + f * dr, Ms = m0 + f * (m - m0);
            p.r.push_back(Rs); p.rho.push_back(rho_floor); p.men.push_back(Ms);
            p.R = Rs; p.M = Ms;
            return p;
        }
        if (step % store_every == 0) { p.r.push_back(r); p.rho.push_back(rho); p.men.push_back(m); }
    }
    // Falling out of the loop means the density never reached rho_floor inside the
    // domain. Returning (r, m) would fabricate a radius and a mass that look
    // perfectly ordinary downstream, so refuse instead.
    CHECK(false, "integrate_hydro: density did not reach the surface floor %.6g within "
          "r < 2000a = %.6g (rhoc=%.8g; rho=%.8g, m=%.8g at the cap). The star exceeds the "
          "assumed domain.", rho_floor, 2000.0 * a, rhoc, rho, m);
    p.R = r; p.M = m;
    return p;
}

// Shoot on the central density to hit Mtarget, scanning UPWARD from the crust-core
// join only.
//
// The first version started from a fixed 0.2*rho_1 = 1.0e14 g/cc and expanded the
// bracket in both directions. That is below rho_0 for 17 of the 34 published fits
// (SLy included), i.e. it starts on the crust branch, where Gamma = 1.35692 is
// barely above 4/3 and M(rho_c) is not monotonic. The damage was real, not
// theoretical: for SLy, M = 0.1 and 0.2 Msun failed to bracket at all, and
// M = 0.5 converged to a wrong root (2.0e-5 relative mass error) while 0.3, 0.8
// and 1.4 came out exact. Pinning lo at the join removes the excursion. This is
// the same trap tov_solve_gen documents.
static Profile solve_pp(const EOS& eos, double Mtarget, double rho_floor, double& rhocOut) {
    // Also serves kind 3: it is a general hydrostatic shooter, and the only
    // kind-specific thing it needs is where to start the scan, which the caller
    // supplies as rho_floor for kind 3 and via ppB[PP_IJOIN] for kind 2.
    CHECK(eos.kind == 2 || eos.kind == 3,
          "solve_pp: called with an EOS it does not handle (kind=%d)", eos.kind);
    const double scan_lo = (eos.kind == 2) ? eos.ppB[PP_IJOIN] : rho_floor;
    auto Mof = [&](double rc) { return integrate_hydro(eos, rc, rho_floor, 1000000).M; };
    // Scan the whole core branch rather than assuming monotonicity. Measured for
    // SLy: M(rho_c) starts at 0.581 Msun at the crust-core join, DIPS to 0.109 near
    // 2e14 g/cc (where the configuration is still crust-dominated and enormous,
    // R = 17a there and 883a at the join), then rises through 0.860 at rho_1 to
    // 1.400 at 6.1e14. A target inside the dip therefore has up to three roots. We
    // take the LAST upward crossing: that is the branch which continues to higher
    // masses, i.e. the stable one, and it is what every other root would collapse
    // onto physically.
    // Walk DOWN from a high central density and stop at the FIRST crossing. That is
    // the highest-density root, which is the one on the branch continuing to higher
    // masses — the stable one. Direction matters for cost, not just correctness:
    // scanning upward from the join is equally correct but ~100x slower (measured:
    // 70-213 s per star instead of ~1 s), because the low-rho_c configurations are
    // enormous and each costs millions of RK4 steps. Walking down, realistic masses
    // are bracketed within a few dozen evaluations of compact, cheap stars.
    const double rc_join = scan_lo;
    double hi = 1.0e16 / RHOU_CGS, Mhi = Mof(hi);
    CHECK(Mhi >= Mtarget,
          "solve_pp: M_target=%.6g Msun exceeds the Newtonian mass at rho_c=1e16 g/cc "
          "(%.6g Msun) for this EOS. Lower --M or choose a stiffer --pp fit.",
          Mtarget, Mhi);
    double lo = hi, Mlo = Mhi;
    int guard = 0;
    while (Mlo >= Mtarget) {
        hi = lo; Mhi = Mlo;
        double next = lo * 0.8;
        if (next <= rc_join) {
            // kind 2: rc_join is the CRUST-CORE JOIN, and stopping here is a physics
            // statement — below it the configuration is crust-dominated and the model
            // is not trustworthy.
            CHECK(eos.kind != 2,
                  "solve_pp: no equilibrium with M=%.6g Msun on the core branch — walking rho_c "
                  "down reached the crust-core join (%.6g g/cc) while the mass was still %.6g "
                  "Msun. Below the join the configuration is crust-dominated and this model is "
                  "not trustworthy; raise --M.",
                  Mtarget, rc_join * RHOU_CGS, Mlo);
            // kind 3 (and any future self-bound kind — NOT kind 0, which never gets
            // here: it shoots through solve_quark, and the guard at the top of this
            // function only admits kinds 2 and 3). rc_join is then only the SURFACE
            // density, where M -> 0 continuously, so any target below the maximum has a
            // root inside this last interval — the fixed 0.8 factors just step over it.
            // Bisect in instead of giving up. Without this, kind 3 rejected masses in no
            // physical pattern: 1.1 and 1.3 Msun built, 1.2 did not.
            // This is NOT confined to a low-mass tail: with --tov-match the bag scale s
            // moves the surface density under the fixed ladder, so the firing threshold
            // is Mof(last ladder point) ~ 1.33/sqrt(s) Msun — measured 0.11 Msun at s=1
            // but 1.19 at s=0.8^5. It fires at astrophysical masses.
            next = 0.5 * (lo + rc_join);
            CHECK(next > rc_join && next < lo,
                  "solve_pp: cannot refine toward the surface density for M=%.6g Msun "
                  "(lo=%.6g, floor=%.6g)", Mtarget, lo, rc_join);
        }
        lo = next;
        CHECK(++guard < 400, "solve_pp: bracket walk did not terminate for M=%.6g Msun", Mtarget);
        Mlo = Mof(lo);
    }
    // 60 halvings take a bracket of ratio 1.25 far below double precision; 80 was
    // simply wasted work, and each iteration is a full ODE integration.
    for (int it = 0; it < 60; ++it) {
        double mid = 0.5 * (lo + hi);
        if (Mof(mid) < Mtarget) lo = mid; else hi = mid;
    }
    rhocOut = 0.5 * (lo + hi);
    Profile p = integrate_hydro(eos, rhocOut, rho_floor, 4);
    // Post-condition. The bisection itself converges to machine precision, but
    // M(rho_c) is not a smooth function of rho_c: the number of RK4 steps taken to
    // reach the surface is an integer, and as rho_c varies that count changes by
    // one, putting a sawtooth of ~2e-5 relative amplitude on top of the smooth
    // trend (measured for SLy near rho_c = 4.03e14 g/cc: step counts 20803 down to
    // 20794, with the mass increment jumping from 5.46e-5 to 7.7e-5 exactly where
    // the count drops by two). So the achieved mass can miss the target by up to
    // that sawtooth amplitude, sporadically — for SLy, M = 0.48/0.50/0.60 land
    // 1-2e-5 off while 0.35/0.40/0.45/0.52/0.55/0.70/0.90/1.10/1.40/1.80 come out
    // exact. That is far below any physical tolerance here (2e-5 of 1.4 Msun is
    // 3e-5 Msun), but it must not be allowed to degrade silently.
    const double merr = std::fabs(p.M - Mtarget) / Mtarget;
    CHECK(merr < 1e-3,
          "solve_pp: converged to M=%.10g Msun against target %.10g (relative error %.3e). "
          "Expected <= ~2e-5 from the ODE step quantisation; this is far worse, so the "
          "shooting or the EOS is wrong.", p.M, Mtarget, merr);
    if (merr > 1e-4)
        printf("[star] NOTE: solve_pp mass residual %.2e (ODE step quantisation; "
               "target %.8g, achieved %.8g)\n", merr, Mtarget, p.M);
    return p;
}

// -------------------------------------------------- TOV structure (SPEC Sec. 18)
// Quark EOS in code units: the code density IS the energy density (eps = rho),
// P = (eps - rho0)/3, surface at eps = rho0.  RK4, same style as the Newtonian
// solver above:
//   dm/dr   = 4 pi r^2 eps
//   deps/dr = 3 dP/dr = -3 (eps + P)(m + 4 pi r^3 P) / (r (r - 2m))
static void tov_integrate(double rho0, double epsc, double& Rout, double& Mout) {
    double a = std::sqrt((1.0 / 3.0) / (4.0 * PI * rho0)); // Newtonian length scale
    double dr = a / 8000.0;
    auto fm = [](double r, double eps) { return 4.0 * PI * r * r * eps; };
    auto fe = [&](double r, double m, double eps) {
        double P = (eps - rho0) / 3.0;
        double den = r * (r - 2.0 * m);
        if (den < 1e-30) den = 1e-30; // near-horizon guard (config is then unphysical anyway)
        return -3.0 * (eps + P) * (m + 4.0 * PI * r * r * r * P) / den;
    };
    double r = dr;
    double m = (4.0 * PI / 3.0) * epsc * r * r * r; // series start
    double eps = epsc;
    while (r < 200.0 * a) {
        double m0 = m, eps0 = eps, r0 = r;
        double k1m = fm(r, eps),                  k1e = fe(r, m, eps);
        double k2m = fm(r + 0.5 * dr, eps + 0.5 * dr * k1e), k2e = fe(r + 0.5 * dr, m + 0.5 * dr * k1m, eps + 0.5 * dr * k1e);
        double k3m = fm(r + 0.5 * dr, eps + 0.5 * dr * k2e), k3e = fe(r + 0.5 * dr, m + 0.5 * dr * k2m, eps + 0.5 * dr * k2e);
        double k4m = fm(r + dr, eps + dr * k3e),  k4e = fe(r + dr, m + dr * k3m, eps + dr * k3e);
        m   += dr / 6.0 * (k1m + 2 * k2m + 2 * k3m + k4m);
        eps += dr / 6.0 * (k1e + 2 * k2e + 2 * k3e + k4e);
        r += dr;
        if (eps <= rho0 || !std::isfinite(eps)) {
            double f = (eps0 - rho0) / std::max(eps0 - eps, 1e-300);
            f = std::min(std::max(f, 0.0), 1.0);
            Rout = r0 + f * dr; Mout = m0 + f * (m - m0);
            return;
        }
    }
    Rout = r; Mout = m;
}

// Shooting on eps_c for M(eps_c) = M_target, FIRST crossing scanning upward
// (stable branch).  Errors out clearly if M_target > M_max(rho0).
static void tov_solve(double rho0, double Mtarget, double& epsc_out, double& R_out, double& M_out) {
    double lo = rho0 * (1.0 + 1e-6), hi = -1.0;
    double eps_prev = lo, Mmax = 0.0, eps_at_max = lo;
    for (double epsc = rho0 * 1.02; epsc < rho0 * 1e6; epsc *= 1.02) {
        double R, M; tov_integrate(rho0, epsc, R, M);
        if (M >= Mtarget) { lo = eps_prev; hi = epsc; break; } // first crossing bracket
        if (M > Mmax) { Mmax = M; eps_at_max = epsc; }
        else if (M < 0.98 * Mmax) break;                        // safely past the peak
        eps_prev = epsc;
    }
    if (hi < 0) {
        // no crossing on the scan grid: refine the peak (ternary search) and
        // either bisect on the rising side or report M_max honestly.
        double a = eps_at_max / 1.02, b = eps_at_max * 1.02;
        for (int it = 0; it < 120; ++it) {
            double m1 = a + (b - a) / 3.0, m2 = b - (b - a) / 3.0, R, M1, M2;
            tov_integrate(rho0, m1, R, M1); tov_integrate(rho0, m2, R, M2);
            if (M1 < M2) a = m1; else b = m2;
        }
        double eps_pk = 0.5 * (a + b), Rpk;
        tov_integrate(rho0, eps_pk, Rpk, Mmax);
        CHECK(Mmax >= Mtarget,
              "tov-match: M_target=%.6g Msun exceeds the TOV maximum mass M_max=%.6g Msun "
              "for rho0_phys=%.6g (code units); reduce --M or the surface density",
              Mtarget, Mmax, rho0);
        lo = rho0 * (1.0 + 1e-6); hi = eps_pk; // rising (stable) side of the peak
    }
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi), R, M;
        tov_integrate(rho0, mid, R, M);
        if (M < Mtarget) lo = mid; else hi = mid;
    }
    epsc_out = 0.5 * (lo + hi);
    tov_integrate(rho0, epsc_out, R_out, M_out);
}

// Newtonian refit (SPEC Sec. 18): the linear-EOS Newtonian family obeys exact
// scaling — at fixed theta_c = rho_c/rho0 both M and R scale as rho0^(-1/2), so
// M/R depends on theta_c alone.  1D search on theta_c for the target M/R, then
// rho0_eff from the absolute mass scale.
static double newtonian_refit(double rho0_ref, double Mtarget, double Rtov, double& thetac_out) {
    double ratio_target = Mtarget / Rtov; // code units (G=c=1 compactness*1)
    auto ratio = [&](double th) {
        Profile p = integrate_quark(rho0_ref, th * rho0_ref, 1000000);
        return p.M / p.R;
    };
    double lo = 1.0 + 1e-6, hi = 1.5;
    while (ratio(hi) < ratio_target && hi < 1e8) hi *= 1.5;
    CHECK(ratio(hi) >= ratio_target,
          "tov-match refit: cannot reach Newtonian M/R=%.6g (theta_c search hit %g)",
          ratio_target, hi);
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi);
        if (ratio(mid) < ratio_target) lo = mid; else hi = mid;
    }
    double thetac = 0.5 * (lo + hi);
    Profile pref = integrate_quark(rho0_ref, thetac * rho0_ref, 1000000);
    thetac_out = thetac;
    // M ~ rho0^(-1/2) at fixed theta_c  =>  rho0_eff = rho0_ref (M_ref/M_target)^2
    return rho0_ref * (pref.M / Mtarget) * (pref.M / Mtarget);
}

// ------------------------------------- general TOV (SPEC Sec. 20b, ROADMAP #10)
// The quark TOV path above integrates the ENERGY density directly, which is only
// possible because deps/dP is the constant 3 for the linear bag EOS.  For a
// piecewise polytrope the code density is REST-MASS density, so:
//   eps      = rho (1 + u_cold(rho))          (first law, cold)
//   dP/drho  = cs^2
//   dm/dr    = 4 pi r^2 eps                  (gravitational mass integrates eps)
//   dP/dr    = -(eps + P)(m + 4 pi r^3 P) / (r (r - 2m))
//   drho/dr  = (dP/dr) / cs^2
// State vector is (m, rho); the surface is rho -> rho_floor.
// pout (optional): records the profile for use as SPH initial data under --tov-pot.
// men is the enclosed REST mass and M the total rest mass, because that is what the
// particle masses must sum to; the TOV gravitational mass is returned in Mout as before,
// and is reconstructed at runtime by tov_monopole from sum m (1 + u).
static void tov_integrate_gen(const EOS& eos, double rhoc, double rho_floor,
                              double& Rout, double& Mout, Profile* pout = nullptr) {
    const double cs0 = eos.cs(rhoc);
    CHECK(cs0 > 0.0 && std::isfinite(cs0),
          "tov_integrate_gen: non-positive central sound speed (rhoc=%.8g)", rhoc);
    const double a = std::sqrt(cs0 * cs0 / (4.0 * PI * rhoc));
    const double dr = a / 8000.0;
    // For kinds 0 and 3 the code density IS the energy density, so eps = rho and
    // adding u_cold would double-count. For 1 and 2 it is the rest-mass density
    // and the internal energy must be added (SPEC Sec. 21).
    const bool ed = eos.is_energy_density();
    auto epsof = [&](double rho) { return ed ? rho : rho * (1.0 + eos.ucold(rho)); };
    auto fm = [&](double r, double rho) {
        return 4.0 * PI * r * r * epsof(rho);
    };
    auto fr = [&](double r, double m, double rho) {
        if (r <= 0.0 || rho <= 0.0) return 0.0;
        const double P = eos.P(rho), cs = eos.cs(rho), cs2 = cs * cs;
        const double eps = epsof(rho);
        const double den = r * (r - 2.0 * m);
        if (den <= 0.0 || cs2 <= 0.0) return 0.0;
        return -(eps + P) * (m + 4.0 * PI * r * r * r * P) / (den * cs2);
    };
    double r = dr;
    double m = (4.0 * PI / 3.0) * epsof(rhoc) * r * r * r;
    double rho = rhoc;
    double mrest = (4.0 * PI / 3.0) * rhoc * r * r * r;
    // SPEC Sec. 25.7: the BARYON-mass density, in the same code units as rho.
    // nb_mass(rho, m, m_n) returns the parcel's baryon mass; feeding it m = rho
    // therefore returns the baryon mass PER UNIT VOLUME. It reduces to rho for
    // the rest-mass kinds (so mbar tracks mrest there exactly) and to
    // rho m_n/(E/A)(rho) for the quark kinds, which is the only correct baryon
    // weighting when the code density is an energy density.
    auto nbdens = [&](double rr) {
        return eos.nb_mass(rr, rr, MN_MEV_DEFAULT, nullptr);
    };
    double mbar = (4.0 * PI / 3.0) * nbdens(rhoc) * r * r * r;
    // Subsample like integrate_hydro's store_every: dr = a/8000 and the loop may run to
    // 2000a, so recording every step can mean millions of samples and hundreds of MB.
    int pstep = 0;
    const int store_every = 40;
    if (pout) {
        pout->r.clear(); pout->rho.clear(); pout->men.clear();
        pout->r.reserve(4096); pout->rho.reserve(4096); pout->men.reserve(4096);
        pout->rhoc = rhoc;
        pout->r.push_back(r); pout->rho.push_back(rho); pout->men.push_back(mrest);
    }
    // Same domain reasoning as integrate_hydro: tov_solve_gen scans from the
    // crust-core join upward, and a star centred there is crust-dominated and
    // enormous (R = 883a Newtonian). 200a truncated those points silently.
    while (r < 2000.0 * a) {
        double m0 = m, rho0v = rho, r0 = r;
        double k1m = fm(r, rho),                 k1r = fr(r, m, rho);
        double k2m = fm(r + 0.5 * dr, rho + 0.5 * dr * k1r), k2r = fr(r + 0.5 * dr, m + 0.5 * dr * k1m, rho + 0.5 * dr * k1r);
        double k3m = fm(r + 0.5 * dr, rho + 0.5 * dr * k2r), k3r = fr(r + 0.5 * dr, m + 0.5 * dr * k2m, rho + 0.5 * dr * k2r);
        double k4m = fm(r + dr, rho + dr * k3r), k4r = fr(r + dr, m + dr * k3m, rho + dr * k3r);
        m   += dr / 6.0 * (k1m + 2 * k2m + 2 * k3m + k4m);
        rho += dr / 6.0 * (k1r + 2 * k2r + 2 * k3r + k4r);
        r += dr;
        // REST (baryonic) mass, with the PROPER GR volume element:
        //     M_rest = int rho * 4 pi r^2 dr / sqrt(1 - 2m/r)
        // Dropping the 1/sqrt factor is not a small error and it shows up with the wrong
        // SIGN: it gave M_rest = 1.659 against M_grav = 1.8 for an SLy 1.8 Msun star, i.e.
        // a negative binding energy, which is impossible. Trapezoid on the same grid.
        {
            auto dmr = [&](double rr, double rr_rho, double mm) {
                if (rr <= 0.0) return 0.0;
                const double f = 1.0 - 2.0 * mm / rr;
                return 4.0 * PI * rr * rr * rr_rho / std::sqrt(std::max(f, 1e-12));
            };
            mrest += 0.5 * dr * (dmr(r0, rho0v, m0) + dmr(r, rho, m));
            // Same quadrature, same proper-volume factor, baryon weighting.
            mbar += 0.5 * dr * (dmr(r0, nbdens(rho0v), m0)
                                + dmr(r, nbdens(rho), m));
        }
        if (pout && ++pstep % store_every == 0 && rho > rho_floor && std::isfinite(rho)) {
            pout->r.push_back(r); pout->rho.push_back(rho); pout->men.push_back(mrest);
        }
        if (!std::isfinite(rho) || !std::isfinite(m)) { Rout = r; Mout = m; return; }
        if (rho <= rho_floor) {
            double f = (rho0v - rho_floor) / std::max(rho0v - rho, 1e-300);
            f = std::min(std::max(f, 0.0), 1.0);
            Rout = r0 + f * dr;
            Mout = m0 + f * (m - m0);
            if (pout) {
                pout->R = Rout;
                pout->M = pout->men.empty() ? mrest : pout->men.back();
                pout->MB = mbar;
                pout->r.push_back(Rout);
                pout->rho.push_back(rho_floor);
                pout->men.push_back(pout->M);
            }
            return;
        }
    }
    // Same rule as integrate_hydro: never hand back a radius the integration did
    // not actually reach. tov_solve_gen scans a wide rho_c range, so a silent
    // fabrication here would corrupt the M(rho_c) curve and hence M_max.
    CHECK(false, "tov_integrate_gen: density did not reach the surface floor %.6g within "
          "r < 2000a = %.6g (rhoc=%.8g; rho=%.8g, m=%.8g at the cap).",
          rho_floor, 2000.0 * a, rhoc, rho, m);
    Rout = r; Mout = m;
}

// Shoot on central rest-mass density for gravitational mass M(rho_c) = Mtarget on
// the stable branch, and report the TOV maximum mass.
//
// A "first local peak" test — which is what the quark tov_solve can safely use,
// because the linear bag EOS has a single smooth M(eps_c) branch — is WRONG here.
// Scanning upward from low density, the first equilibria have their centres in the
// CRUST, whose Gamma = 1.35692 sits just above the 4/3 stability threshold; there
// M(rho_c) is nearly flat and in GR actually DECREASES, so a local-peak test fires
// on the second sample and reports a spurious maximum mass of ~0.56 Msun. Two
// fixes: start the scan at rho_start (the caller passes the crust-core join, below
// which the object is a crust-only configuration and not a neutron star), and take
// the GLOBAL maximum over the whole scan rather than the first turnover.
static void tov_solve_gen(const EOS& eos, double Mtarget, double rho_floor,
                          double rho_start, double& rhoc_out, double& R_out, double& M_out,
                          double& Mmax_out, double& rhoc_max_out) {
    vector<double> RC, MM;
    for (double rc = rho_start; rc < 5.0e16 / RHOU_CGS; rc *= 1.03) {
        double R, M; tov_integrate_gen(eos, rc, rho_floor, R, M);
        if (!std::isfinite(M) || M <= 0.0) break;
        RC.push_back(rc); MM.push_back(M);
    }
    CHECK(RC.size() > 8, "tov_solve_gen: TOV scan produced too few usable points (%d) "
          "starting from rho_c=%.6g g/cc", (int)RC.size(), rho_start * RHOU_CGS);
    size_t imax = 0;
    for (size_t i = 1; i < MM.size(); ++i) if (MM[i] > MM[imax]) imax = i;
    // Refine the peak. Taking the scan grid's arg-max directly biases M_max LOW by
    // O(grid^2) near a quadratic maximum, and since the CHECK below uses it, a
    // target legitimately just under the true M_max would be rejected. Golden-section
    // search over the bracketing grid interval costs a few dozen integrations.
    Mmax_out = MM[imax]; rhoc_max_out = RC[imax];
    if (imax > 0 && imax + 1 < RC.size()) {
        double a = RC[imax - 1], b = RC[imax + 1];
        const double gr = 0.6180339887498949;
        double c1 = b - gr * (b - a), c2 = a + gr * (b - a);
        double R1, M1, R2, M2;
        tov_integrate_gen(eos, c1, rho_floor, R1, M1);
        tov_integrate_gen(eos, c2, rho_floor, R2, M2);
        for (int it = 0; it < 60 && (b - a) > 1e-14 * b; ++it) {
            if (M1 > M2) { b = c2; c2 = c1; M2 = M1; c1 = b - gr * (b - a);
                           tov_integrate_gen(eos, c1, rho_floor, R1, M1); }
            else         { a = c1; c1 = c2; M1 = M2; c2 = a + gr * (b - a);
                           tov_integrate_gen(eos, c2, rho_floor, R2, M2); }
        }
        const double rc_pk = 0.5 * (a + b);
        double Rpk, Mpk; tov_integrate_gen(eos, rc_pk, rho_floor, Rpk, Mpk);
        if (Mpk > Mmax_out) { Mmax_out = Mpk; rhoc_max_out = rc_pk; }
    }
    // Test against the REFINED maximum, not the scan grid's arg-max: the grid value
    // is biased low, so using it here would reject targets that are legitimately
    // below the true maximum.
    CHECK(Mtarget <= Mmax_out,
          "tov_solve_gen: M_target=%.6g Msun exceeds the TOV maximum mass %.6g Msun of this "
          "piecewise polytrope (at rho_c=%.6g g/cc). Lower --M or pick a stiffer --pp fit.",
          Mtarget, Mmax_out, rhoc_max_out * RHOU_CGS);
    // Last sample below the target on the branch rising to the global maximum.
    size_t ilo = 0; bool found = false;
    for (size_t i = imax; i-- > 0; ) if (MM[i] < Mtarget) { ilo = i; found = true; break; }
    CHECK(found, "tov_solve_gen: M_target=%.6g Msun lies below the entire scanned branch "
          "(lowest M=%.6g Msun at rho_c=%.6g g/cc); raise --M",
          Mtarget, MM[0], RC[0] * RHOU_CGS);
    double lo = RC[ilo], hi = RC[ilo + 1];
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi);
        double R, M; tov_integrate_gen(eos, mid, rho_floor, R, M);
        if (M < Mtarget) lo = mid; else hi = mid;
    }
    rhoc_out = 0.5 * (lo + hi);
    tov_integrate_gen(eos, rhoc_out, rho_floor, R_out, M_out);
}

// Newtonian refit for the piecewise polytrope: find the common scale lambda such
// that the NEWTONIAN equilibrium at Mtarget has radius Rtov.  Unlike the linear
// quark EOS — which is scale-free and therefore admits the closed-form rho0_eff of
// newtonian_refit — a piecewise polytrope has its dividing densities FIXED in
// physical units, so there is no similarity scaling and no closed form.  Hence a
// nested search: rho_c inside (via solve_pp, hitting M) and lambda outside
// (hitting R).  R grows monotonically with lambda at fixed mass, since stiffening
// the EOS inflates the star.
static double pp_tov_refit(double log10p1, double g1, double g2, double g3,
                           double Mtarget, double Rtov, double rho_floor,
                           double& rhoc_out, double& R_out) {
    auto Rof = [&](double lam, double& rc) {
        EOS t; pp_build(t, log10p1, g1, g2, g3, lam);
        Profile p = solve_pp(t, Mtarget, rho_floor, rc);
        return p.R;
    };
    double rc = 0;
    double lam_lo = 1.0, lam_hi = 1.0;
    int guard = 0;
    // Newtonian stars are less compact than their TOV counterparts, so the bracket
    // normally runs downward from lambda = 1; both directions are handled anyway.
    if (Rof(1.0, rc) > Rtov) {
        while (Rof(lam_lo, rc) > Rtov) {
            lam_lo *= 0.8;
            CHECK(++guard < 60, "pp tov refit: cannot bracket R_TOV=%.6g from below "
                  "(lambda down to %.4g still gives R=%.6g)", Rtov, lam_lo, Rof(lam_lo, rc));
        }
        lam_hi = lam_lo / 0.8;
    } else {
        while (Rof(lam_hi, rc) < Rtov) {
            lam_hi *= 1.25;
            CHECK(++guard < 60, "pp tov refit: cannot bracket R_TOV=%.6g from above "
                  "(lambda up to %.4g still gives R=%.6g)", Rtov, lam_hi, Rof(lam_hi, rc));
        }
        lam_lo = lam_hi / 1.25;
    }
    for (int it = 0; it < 60; ++it) {
        double mid = 0.5 * (lam_lo + lam_hi);
        if (Rof(mid, rc) < Rtov) lam_lo = mid; else lam_hi = mid;
    }
    const double lam = 0.5 * (lam_lo + lam_hi);
    R_out = Rof(lam, rhoc_out);
    return lam;
}

// ------------------------------------------------------------------ HCP lattice
// Deterministic HCP lattice trimmed to sphere of radius R (SPEC Sec. 10).
static void hcp_fill(double d, double R, vector<double>& X, vector<double>& Y, vector<double>& Z) {
    X.clear(); Y.clear(); Z.clear();
    double dz = d * std::sqrt(2.0 / 3.0);
    double dy = d * std::sqrt(3.0) / 2.0;
    int Kk = (int)std::ceil(R / dz) + 1;
    for (int k = -Kk; k <= Kk; ++k) {
        double zz = k * dz;
        bool odd = (k & 1) != 0;
        double yo = odd ? d / (2.0 * std::sqrt(3.0)) : 0.0;
        double xo = odd ? 0.5 * d : 0.0;
        int Jj = (int)std::ceil((R + d) / dy) + 1;
        for (int j = -Jj; j <= Jj; ++j) {
            double yy = j * dy + yo;
            if (yy * yy + zz * zz > R * R) continue;
            double xbase = 0.5 * d * j + xo;
            int i0 = (int)std::floor((-R - d - xbase) / d);
            int i1 = (int)std::ceil((R + d - xbase) / d);
            for (int i = i0; i <= i1; ++i) {
                double xx = i * d + xbase;
                if (xx * xx + yy * yy + zz * zz <= R * R) { X.push_back(xx); Y.push_back(yy); Z.push_back(zz); }
            }
        }
    }
}
static size_t hcp_count(double d, double R) {
    double dz = d * std::sqrt(2.0 / 3.0), dy = d * std::sqrt(3.0) / 2.0;
    size_t cnt = 0;
    int Kk = (int)std::ceil(R / dz) + 1;
    for (int k = -Kk; k <= Kk; ++k) {
        double zz = k * dz;
        bool odd = (k & 1) != 0;
        double yo = odd ? d / (2.0 * std::sqrt(3.0)) : 0.0;
        double xo = odd ? 0.5 * d : 0.0;
        int Jj = (int)std::ceil((R + d) / dy) + 1;
        for (int j = -Jj; j <= Jj; ++j) {
            double yy = j * dy + yo;
            double rem = R * R - yy * yy - zz * zz;
            if (rem < 0) continue;
            double xr = std::sqrt(rem), xbase = 0.5 * d * j + xo;
            // x = i*d + xbase in [-xr, xr]
            int i0 = (int)std::ceil((-xr - xbase) / d);
            int i1 = (int)std::floor((xr - xbase) / d);
            if (i1 >= i0) cnt += (size_t)(i1 - i0 + 1);
        }
    }
    return cnt;
}

// ROADMAP #7b. "The burning front has never been seen from this particle" (an
// unconverted particle), and equivalently "this particle carries no sub-step credit"
// (a converted one, since the credit is read as min(bgap, 0)). One value serves both
// because it is the neutral element of each: an infinite remaining gap never ignites,
// and a positive bgap contributes zero credit.
static const double BURN_GAP_NONE = 1e300;

// ---------------------------------------------------------------- particle data
struct Sim {
    int N = 0;
    vector<int> id;
    vector<double> x, y, z, vx, vy, vz, m, h;
    vector<double> rho, P, cs, ax, ay, az, mumax, phis; // per force pass
    vector<int> ncnt;
    // thermal track (SPEC Sec. 17)
    vector<double> u;     // specific internal energy [c^2], kicked like v
    vector<double> uth;   // u_th = max(0, u - u_cold(rho)), from last force pass
    vector<double> dudt;  // du/dt from last force pass, stored like accelerations
    bool thermal = false; // merge default ON; --cold restores the exact old path
    double gamma_th = 1.75;
    double Eint_acc = 0;  // sum of m*u removed by accretion (bookkeeping)
    double E_uclamp = 0;  // energy injected by u>=0 clamp: sum m*(0 - u_would) (bookkeeping)
    long long n_ukick = 0, n_uclamp = 0; // u-kick / negative-clamp counters
    EOS eos;
    double alpha = 1.0, beta = 2.0;
    // dissipation options (SPEC Sec. 19); defaults preserve the existing behavior
    bool visc_td = false;          // --visc td: Morris-Monaghan per-particle alpha
    bool balsara = false;          // --balsara shear switch
    double cond_alpha = 0.0;       // --cond <alpha_u> artificial conductivity (thermal only)
    double alphamin = 0.1, alphamax = 1.5;
    // ROADMAP #6: TOV-effective monopole correction (Marek-Dimmelmeier "Case A").
    // OFF by default and skipped entirely when off, so the KL2002 byte regression cannot see it.
    bool tovpot = false;
    long long n_tovpot_cap = 0;    // times the 1 - 2m/r factor had to be clamped (collapse marker)
    double tovpot_minfac = 1.0;    // smallest 1 - 2m/r reached, i.e. how close to collapse
    // Latched by binary mode at contact. Before contact the two stars need SEPARATE monopoles;
    // after, one about the merged centre. Nothing else reads it, so merge mode leaves it false.
    bool merged_latch = false;
    // Set by tov_monopole when 2m/r exceeds any value a stable configuration can reach.
    // The time loops stop on it: that IS the collapse, reported rather than crashed into.
    bool collapsed = false;
    double collapse_t = -1;
    vector<double> alphap;         // per-particle alpha_i (td scheme)
    vector<double> divv, curlv;    // velocity-gradient estimators (density pass)
    vector<double> fbals;          // Balsara factor f_i
    // BH
    bool hasBH = false;
    Pot pot;
    double MBH = 0, bx = 0, by = 0, bz = 0, bvx = 0, bvy = 0, bvz = 0;
    double bax = 0, bay = 0, baz = 0;
    double Sz = 0;
    double racc_mult = 1.5;
    bool do_acc = true;
    bool do_rad = false; double t_rad = 0;
    // ---- GW radiation-reaction drag: the ONE energy sink this code models ----
    // The drag of SPEC Sec. 7 (merge, BH case) and of binary_rad_drag (binary case)
    // prescribes dE/dt = -(32/5) mu^2 Omega^6 r^4 < 0 and applies it as an
    // acceleration gamma*v with gamma = (dE/dt)/(mu v_rel^2). Because the total
    // momentum of the pair is zero, sum_i m_i a_i . v_i = gamma (M_a|v_a|^2 +
    // M_b|v_b|^2) = gamma mu v_rel^2 = dE/dt EXACTLY, so the accumulator below is
    // the work the drag actually does on the fluid, not a separate model.
    // DIAGNOSTIC ONLY: nothing feeds back into the dynamics. Since the Sec. 3
    // fixes (2026-07-29) E_rad is ALSO written per step as an APPENDED-LAST
    // diag.csv column in both modes; every pre-existing column and all snapshot
    // bytes are untouched (SPEC Sec. 24.9 T7b-a discipline).
    // Time integration is first order in dt, like update_alpha's Euler step.
    double rad_dEdt = 0;  // instantaneous prescribed dE/dt from the last force pass
    double E_rad = 0;     // time-integrated energy REMOVED by the drag (>= 0)
    double damp_tau = 0;  // >0: relaxation drag -v/tau
    double t = 0;
    double Mfl = 0, Mtot0 = 0;
    double Ebh = 0;       // diagnostic: sum m_i Phi(s_i), from last force pass
    FILE* facc = nullptr;
    // ---- binary mode (ROADMAP #7) -------------------------------------------
    // Appended at the END of the struct on purpose: every pre-existing member
    // keeps its offset, so the verification assembly diff of the force pass is
    // empty rather than full of shifted displacements.
    //
    // TWO ORTHOGONAL TAGS, not one. `spec` selects the material (0 -> eos,
    // 1 -> eos_b) and `star` records which star the particle came from. They are
    // NOT the same thing: a QS-QS or NS-NS binary has ONE material and TWO stars,
    // and collapsing them would silently lose the star labelling in exactly that
    // case — which is most of what #7 ships. Both are always sized N (all zeros
    // outside binary mode) so compact() can copy them unconditionally.
    //
    // BYTE IDENTITY: `eos` stays the species-0 EOS and every existing
    // S.eos.P/cs/ucold(...) expression is untouched. The tag is read only inside
    // the MIXEOS instantiation of the force pass, which `if constexpr` discards
    // entirely for every pre-existing instantiation.
    EOS eos_b;                  // species-1 EOS; bit-equal to eos unless mixeos
    vector<uint8_t> spec;       // 0/1 material tag. uint8_t, NOT vector<bool>
    vector<uint8_t> star;       // 0/1 which star it started in
    bool mixeos = false;        // true iff eos_b differs from eos bitwise
    bool binary = false;        // binary mode. NOT the same as !hasBH: !hasBH is
                                // also the default state and what star mode runs in
    int nstar = 1;
    double gth_b = 1.75;        // species-1 thermal index (quark matter's is not
                                // the hadronic 1.75; equal to gamma_th unless set)
    int snap_ver = 0;           // version of the snapshot this Sim was loaded from
    // ---- ROADMAP #7b: strange-matter conversion at contact -------------------
    // The material tag `spec` is MUTABLE from here on: burn_step() flips it from
    // burn_from to burn_to, so compact() must carry it (it already does) and every
    // consumer must read it per step rather than caching it at setup.
    bool burning = false;         // conversion active (off => none of this runs)
    int  burn_match = 0;          // 0 = constant pressure (deflagration), 1 = constant n_B
    double burn_v = 0.0;          // prescribed front speed, code units (c = 1)
    bool burn_v_cs = false;       // instead: local sound speed (detonation proxy)
    bool burn_reslim = false;     // instead: convert on kernel contact => RESOLUTION-SET speed
    double burn_thresh = 0.0;     // conversion threshold, code density (neutron drip)
    bool burn_thresh_override = false;
    uint8_t burn_from = 0, burn_to = 1;  // spec tags: consumed species -> product species
    double burn_mN = MN_MEV_DEFAULT;     // mass per baryon of a rest-mass-density kind [MeV]
    // ROADMAP #7b front state, ONE array with two meanings selected by spec[i]:
    //   spec[i] == burn_from (unconverted): bgap[i] is the REMAINING DISTANCE the front
    //       still has to travel to reach this particle, in code length. Ignition at <= 0.
    //       BURN_GAP_NONE means the front has never been seen from this particle.
    //   spec[i] == burn_to (converted): min(bgap[i], 0) is the (negative) SUB-STEP CREDIT
    //       — the distance the front over-ran this particle inside the step that ignited
    //       it, which its own neighbours must be given back so the discretisation error
    //       does not accumulate front-normal. Initially-converted particles carry
    //       BURN_GAP_NONE, i.e. zero credit: the seed star is a source ONLY from now on,
    //       which is what stops the front banking the pre-contact approach.
    // This REPLACES the progress integral bprog (see burn_step); the rename is deliberate,
    // the old variable counted UP to 1 and the new one counts DOWN to 0.
    vector<double> bgap;
    double burn_M = 0;            // converted MASS (SPH conserves it exactly). The converted
                                  // BARYON number is burn_NB below, from the frozen
                                  // invariant of SPEC Sec. 25 — both are reported with
                                  // --baryons, and they differ because the two species
                                  // price mass in different currencies (Sec. 25.3)
    double burn_E = 0;            // total energy deposited into u by conversion
    long long burn_n = 0;         // particles converted
    long long burn_n_endo = 0;    // conversions refused because Delta(E/A) <= 0
    double burn_t0 = -1;          // time of the first conversion
    double burn_dEA_sum = 0;      // mass-weighted sum of Delta(E/A) [MeV], for the mean
    double burn_dEA_min = 1e300, burn_dEA_max = -1e300;
    // ---- ROADMAP #7b IGNITION DIAGNOSTIC (2026-07-28) -------------------------
    // WHY. The countdown rule delivers v_burn exactly on FROZEN positions (see
    // burn_calibrate). It does not follow that v_burn controls the conversion rate in a
    // LIVE merger, because there are TWO ways for bgap_i to reach zero:
    //   (a) COUNTDOWN — the gap the particle already carried was eaten by v_burn*dt.
    //       This is the modelled physics: a front propagating at the prescribed speed.
    //   (b) ARRIVAL — a converted neighbour appeared THIS STEP at an effective distance
    //       already inside v_burn*dt, so the monotone clamp dropped the gap to ~0 and the
    //       particle ignited without the front having travelled. That is BULK ADVECTION
    //       of the contact interface, and its speed is set by the hydrodynamics, not by
    //       --burn-speed.
    // The two are separated EXACTLY: at the ignition step, (a) iff bgap_before <= v*dt,
    // i.e. iff the particle would have ignited even with this step's clamp removed.
    // Everything below is written to a CSV and to counters; nothing here is read back by
    // burn_step's decision, so the diagnostic cannot change a single converted particle.
    FILE*  burn_diag = nullptr;   // per-ignition CSV, or null
    long long burn_diag_rows = 0, burn_diag_max = 2000000;
    // Front history per PARTICLE ID (not index): compact() renumbers indices, ids are
    // stable, and a history that silently re-attached to a different particle would be
    // worse than no history. Sized id_max+1 on first use.
    vector<double> bd_t0;         // time this particle FIRST had a converted neighbour
    vector<double> bd_r0;         // and the effective gap to it then (its first clamp)
    vector<int>    bd_ns;         // steps with a converted neighbour in the kernel
    vector<int>    bd_nc;         // of those, steps where the clamp actually re-anchored
    long long bn_ig_countdown = 0;   // (a): the countdown reached zero on its own
    long long bn_ig_geom = 0;        // (b1): a converted neighbour arrived within v*dt
    long long bn_ig_credit = 0;      // (b2): it arrived farther out but its over-run
                                     //       credit carried the front the rest of the way
    long long bn_ig_first = 0;       // ignitions on the FIRST step a source was ever seen
    double bd_chi_sum = 0;           // sum of elapsed / (r_first/v) over ignitions with
    long long bd_chi_n = 0;          // a finite countdown expectation (r_first>0, elapsed>0)
    // ---- SPEC Sec. 25: the baryon ledger (ROADMAP #7b upgrade, 2026-07-27) ----
    // A DIAGNOSTIC LAYERED ON TOP. Nothing here is read by the force pass, the
    // timestep, the integrator or burn_step's deposit: when `nbal` is false every
    // block below is skipped entirely, so the pre-existing paths are untouched.
    //
    // WHAT IT DOES AND DOES NOT CLAIM. sum(mB) is exactly constant BECAUSE IT IS A
    // SUM OVER A CONSTANT ARRAY, not because the hydrodynamics conserves baryons.
    // The fluid the dynamics evolves has EOS baryon density n_B(rho_i), whose volume
    // integral drifts by up to ~14% under compression for the energy-density kinds.
    // That disagreement is REPORTED as nb_gap, never hidden; publishing baryon
    // numbers without it would repeat one level up the error this ledger fixes.
    bool nbal = false;            // ledger live
    int nb_source = 0;            // 0 none, 1 star file (the invariant as constructed),
                                  // 2 derived at load from a t=0 star, 3 derived at load
                                  // from an EVOLVED state (drift-prone; loud warning)
    double nb_mn = MN_MEV_DEFAULT;// m_n: the rest-mass kinds' m_B AND the unit of the count
    vector<double> mB;            // THE INVARIANT: N_B,i * m_n [code mass]. Set ONCE,
                                  // never recomputed. Always sized N (like spec/star/
                                  // bgap) so compact() copies it unconditionally.
    double MB0 = 0;               // sum mB at t = 0 — the closure baseline
    double MB_acc = 0;            // baryon mass removed by the BH (accretion bookkeeping)
    double EA0_spec[2] = { 0, 0 };// zero-pressure E/A per species tag [MeV]
    double E_chem0 = 0;           // E_chem at t = 0 [code energy]
    double E_chem_drop = 0;       // total fall of E_chem from conversions [code energy]
    long long nb_subsurf = 0;     // particles that took the zero-pressure floor
    double nb_subsurf_mfrac = 0;  // and their SPH-mass fraction
    double nb_gap0 = 0;           // derived/invariant - 1 at t = 0
    double EA_bar0 = 0;           // baryon-weighted mean cold E/A at t = 0 [MeV], the
                                  // baseline the fall is measured from (SPEC Sec. 25.5)
    double burn_NB = 0;           // converted BARYON mass [code], the honest analogue of burn_M
    double burn_dEA_NB_sum = 0;   // BARYON-weighted sum of Delta(E/A) [MeV * code mass]
    // ---- Sec. 3 fixes, 2026-07-29 (docs/NEWTONIAN_MASS_LEDGER.md Sec. 3) -------
    // Appended at the END of the struct (same offset-preservation rule as the #7
    // block above). ALL of this is diagnostic: nothing here is read by the force
    // pass, the timestep, kick/drift, burn_step or accrete's dynamics.
    vector<double> phisoft;  // fix #1: sum_j m_j psisoft(r/hbar)/hbar (positive,
                             // same convention as phis), accumulated in the SAME
                             // O(N^2) gravity loop as phis; the appended column is
                             // E_grav_soft = -0.5 sum m_i phisoft_i (negative
                             // binding in BOTH modes). NOT touched by tov_monopole
                             // (which only edits accelerations), so it is the pure
                             // spline-softened Newtonian pair energy always.
    double Ekin_acc = 0;     // fix #3: 0.5 m v^2 of each accreted particle at removal
    double Egrav_acc = 0;    // fix #3: 0.5 m phis_i of each accreted particle — a
                             // FIRST-ORDER binding receipt (see accrete())
    vector<int> id0;         // fix #4: t=0 audit baseline — bit copies of id, m, mB
    vector<double> m0_audit, mB0_audit;
    double rg() const { return 2.0 * MBH; }
    double racc() const { return racc_mult * rg(); }
};

// ------------------------------------------- SPEC Sec. 25: baryon ledger readout
// Everything the ledger reports, from ONE pass over the live particles. Called from
// the diagnostic writers only; never from the force pass, the timestep or kick/drift.
struct NBReport {
    double MB = 0;       // sum mB [code mass]; N_B = MB * MEV_PER_CODE_MASS / m_n
    double MB_der = 0;   // the same quantity DERIVED from the EOS at the CURRENT rho
    double E_chem = 0;   // sum mB (E/A)^0_spec / m_n [code energy] — the ledger that FALLS
    double EA_bar = 0;   // baryon-weighted mean COLD E/A of the live fluid [MeV]
    double EA_bar_frozen = 0;  // the SAME average with each particle's species FROZEN at
                         // its t=0 value but rho at its CURRENT value. The difference
                         // EA_bar_frozen - EA_bar is the CONVERSION-attributable fall;
                         // the rest of the fall is the PdV cooling of an expanding
                         // remnant, which is a state change and not a release. Without
                         // this split the headline "876.7 -> 800.3 MeV/baryon" over-reads
                         // the conversion by ~15% (SPEC Sec. 25.5).
    double EA_th = 0;    // thermal energy per baryon [MeV] — reported SEPARATELY from
                         // EA_bar on purpose, so the fall of the cold part and the rise
                         // of the thermal part cannot cancel inside one number
    double gap = 0;      // MB_der / MB - 1: the honesty column. Exactly 0 for the
                         // rest-mass kinds; O(10-15%) for compressed quark matter
    long long nsub = 0;  // particles currently below their species' surface density
};
static NBReport nb_measure(const Sim& S) {
    NBReport r;
    if (!S.nbal) return r;
    double eabar = 0.0, eabar_fr = 0.0, eth = 0.0;
    const bool has_star = (int)S.star.size() == S.N;
    for (int i = 0; i < S.N; ++i) {
        const EOS& e = S.spec[i] ? S.eos_b : S.eos;
        // The species this particle STARTED with: conversion is the only thing that
        // moves `spec`, and the initial assignment is "star 1 gets tag 1 iff the pair
        // is mixed" (see mode_binary's concatenation), so it is recoverable exactly.
        const uint8_t s0 = (S.mixeos && has_star && S.star[i]) ? 1 : 0;
        const EOS& e0 = s0 ? S.eos_b : S.eos;
        const double b = S.mB[i];
        bool sub = false;
        r.MB += b;
        r.MB_der += e.nb_mass(S.rho[i], S.m[i], S.nb_mn, &sub);
        if (sub) r.nsub++;
        r.E_chem += b * S.EA0_spec[S.spec[i] & 1] / S.nb_mn;
        eabar += b * e.EoverA_cold_MeV(S.rho[i], S.nb_mn);
        eabar_fr += b * e0.EoverA_cold_MeV(S.rho[i], S.nb_mn);
        eth += S.m[i] * S.uth[i];
    }
    if (r.MB > 0.0) {
        r.EA_bar = eabar / r.MB;
        r.EA_bar_frozen = eabar_fr / r.MB;
        r.EA_th = eth * S.nb_mn / r.MB;
        r.gap = r.MB_der / r.MB - 1.0;
    }
    return r;
}
// The baryon COUNT behind a code-unit baryon mass. Kept as one function so the unit
// chain appears exactly once (validated by T25-e's release identity).
static double nb_count(double mB_code, double mn_MeV) {
    return (mn_MeV > 0.0) ? mB_code * MEV_PER_CODE_MASS / mn_MeV : 0.0;
}
// Set the invariant on every particle from the CURRENT density field, and report the
// sub-surface tally. This is called ONCE — at star construction, or as the documented
// fallback on the run's first density pass — and never again.
static void nb_set_from_state(Sim& S) {
    S.mB.assign(S.N, 0.0);
    S.nb_subsurf = 0;
    double msub = 0.0, mtot = 0.0;
    for (int i = 0; i < S.N; ++i) {
        const EOS& e = S.spec[i] ? S.eos_b : S.eos;
        bool sub = false;
        S.mB[i] = e.nb_mass(S.rho[i], S.m[i], S.nb_mn, &sub);
        if (sub) { S.nb_subsurf++; msub += S.m[i]; }
        mtot += S.m[i];
    }
    S.nb_subsurf_mfrac = (mtot > 0.0) ? msub / mtot : 0.0;
}

// ------------------------------------------------------------------- cell grid
struct CellGrid {
    double cell = 1.0, ox = 0, oy = 0, oz = 0;
    int nx = 1, ny = 1, nz = 1;
    vector<int> head, nxt;
    void build(const Sim& S, double cellsize) {
        int N = S.N;
        double mnx = 1e300, mny = 1e300, mnz = 1e300, mxx = -1e300, mxy = -1e300, mxz = -1e300;
        for (int i = 0; i < N; ++i) {
            mnx = std::min(mnx, S.x[i]); mxx = std::max(mxx, S.x[i]);
            mny = std::min(mny, S.y[i]); mxy = std::max(mxy, S.y[i]);
            mnz = std::min(mnz, S.z[i]); mxz = std::max(mxz, S.z[i]);
        }
        cell = std::max(cellsize, 1e-6);
        for (;;) {
            nx = (int)((mxx - mnx) / cell) + 1;
            ny = (int)((mxy - mny) / cell) + 1;
            nz = (int)((mxz - mnz) / cell) + 1;
            if ((long long)nx * ny * nz <= 30000000LL) break;
            cell *= 1.5;
        }
        ox = mnx; oy = mny; oz = mnz;
        head.assign((size_t)nx * ny * nz, -1);
        nxt.assign(N, -1);
        for (int i = 0; i < N; ++i) {
            int c = cidx(S.x[i], S.y[i], S.z[i]);
            nxt[i] = head[c]; head[c] = i;
        }
    }
    inline int clampi(int v, int hi) const { return v < 0 ? 0 : (v >= hi ? hi - 1 : v); }
    inline int cidx(double X, double Y, double Z) const {
        int cx = clampi((int)((X - ox) / cell), nx);
        int cy = clampi((int)((Y - oy) / cell), ny);
        int cz = clampi((int)((Z - oz) / cell), nz);
        return (cz * ny + cy) * nx + cx;
    }
};

// ------------------------------------------------------------------ force pass
// One full evaluation: neighbor count -> h update -> density -> EOS -> SPH force
// -> self-gravity (direct sum, softened) -> BH force + back-reaction ->
// radiation-reaction drag -> relaxation damping.  (SPEC Sec. 4-7, 11 step 5.)
// Templated on THERMAL (SPEC Sec. 17) and on the dissipation options TD
// (--visc td), BAL (--balsara), COND (--cond, thermal only) (SPEC Sec. 19):
// the default instantiation is compiled from source identical to the reference
// code (all extras are if constexpr'd out), so defaults reproduce the old
// results bit-for-bit.
// ---------------------------------------------------------------------------
// ROADMAP #6: TOV-effective monopole correction (Marek-Dimmelmeier "Case A").
//
// WHY. Newtonian gravity has no maximum mass: this code will build an 8 Msun SLy star
// against a TOV M_max of 2.05. That missing maximum is the one thing that makes "does the
// remnant collapse?" unanswerable, so it blocks every post-merger statement.
//
// DERIVATION (self-verifying, so it needs no appeal to the paper). Demand that Newtonian
// hydrostatic equilibrium dP/dr = -rho dPhi/dr reproduce the TOV pressure gradient. Solving
// for dPhi/dr gives, in the code's geometrised units (G = c = 1):
//
//     dPhi_eff/dr = (m_TOV + 4 pi r^3 P) / (r^2 (1 - 2 m_TOV / r))  *  (eps + P) / rho
//
//     m_TOV(r) = 4 pi int_0^r r'^2 eps dr'        (ENERGY density, not rest mass)
//
// Substituting it back into the Newtonian equation returns the TOV equation identically, so
// for a SPHERICAL configuration this is exact rather than approximate. Verified numerically
// against a direct TOV integration for a Gamma = 2 polytrope: the M(rho_c) curves agree to
// 0.0e+00 and both turn over at the same maximum, M_max = 1.63618262.
//
// The approximation therefore lives entirely in the NON-spherical case, which is the honest
// content of "Case A": only the MONOPOLE of the potential is replaced, higher multipoles stay
// Newtonian. For a rotating or tidally deformed remnant that is a genuine approximation with
// known limits, and it is why this is a stepping stone to #8 (CFC) rather than a substitute.
//
// EOS CONVENTIONS (SPEC Sec. 21). eps and rho are the same variable for kinds 0 and 3, where
// the code density IS the energy density, so (eps + P)/rho = 1 + P/rho and the particle masses
// already sum to m_TOV. For kinds 1 and 2 the density is rest mass, so eps = rho (1 + u) and
// the two enclosed masses differ. Both cases are handled below from the per-particle u.
//
// COST. The acceleration correction is ALGEBRAIC per particle -- dPhi/dr is local, so no
// integration is needed for the force, only a radial sort and two prefix sums. O(N log N),
// negligible beside the O(N^2) direct-summation gravity it corrects.
static void tov_monopole(Sim& S) {
    const int N = S.N;
    if (N < 8) return;
    // Centre: mass-weighted, per star before contact and combined after. A single monopole
    // about the system centre of mass would be wrong while the two stars are still separated
    // -- each star's own structure is what needs the correction, not the pair's.
    const int ncen = (S.nstar > 1 && !S.merged_latch && (int)S.star.size() == N) ? 2 : 1;
    for (int c = 0; c < ncen; ++c) {
        double cx = 0, cy = 0, cz = 0, mt = 0;
        for (int i = 0; i < N; ++i) {
            if (ncen > 1 && S.star[i] != c) continue;
            cx += S.m[i] * S.x[i]; cy += S.m[i] * S.y[i]; cz += S.m[i] * S.z[i]; mt += S.m[i];
        }
        if (mt <= 0) continue;
        cx /= mt; cy /= mt; cz /= mt;
        // Gather (radius, index) for this centre and sort outward.
        static thread_local vector<std::pair<double, int>> ord;
        ord.clear();
        for (int i = 0; i < N; ++i) {
            if (ncen > 1 && S.star[i] != c) continue;
            const double dx = S.x[i] - cx, dy = S.y[i] - cy, dz = S.z[i] - cz;
            ord.push_back({std::sqrt(dx * dx + dy * dy + dz * dz), i});
        }
        if (ord.size() < 8) continue;
        std::sort(ord.begin(), ord.end());
        // Walk outward accumulating both enclosed masses, then apply the correction. The
        // enclosed mass excludes the particle itself (a shell exerts no net force on itself),
        // matching the Newtonian monopole it replaces.
        double mN = 0, mTOV = 0;
        for (size_t k = 0; k < ord.size(); ++k) {
            const int i = ord[k].second;
            const double r = ord[k].first;
            const EOS& e = (S.mixeos && !S.spec.empty() && S.spec[i]) ? S.eos_b : S.eos;
            const double eps_over_rho = e.is_energy_density() ? 1.0 : (1.0 + S.u[i]);
            // Skip the innermost smoothing region. The Newtonian force there is
            // kernel-softened, so subtracting an UNsoftened 1/r^2 monopole would be
            // inconsistent -- and the enclosed mass is negligible anyway, so the
            // correction is small exactly where it would otherwise diverge.
            if (r > S.h[i]) {
                const double fac = 1.0 - 2.0 * mTOV / r;
                if (fac < S.tovpot_minfac) S.tovpot_minfac = fac;
                // A stable TOV configuration has 2M/R <~ 0.7 at its surface and less inside,
                // so fac below 0.2 is past anything that can be in equilibrium: the
                // configuration is collapsing. Report it and let the caller stop, instead of
                // integrating into the divergence and crashing somewhere downstream (which is
                // what happened first: runaway acceleration -> non-finite positions -> the
                // neighbour grid tried to allocate a vector larger than max_size).
                if (fac < 0.2) {
                    S.n_tovpot_cap++;
                    if (!S.collapsed) { S.collapsed = true; S.collapse_t = S.t; }
                }
                const double f = std::max(fac, 0.2);
                const double dphi_eff = (mTOV + 4.0 * PI * r * r * r * S.P[i]) / (r * r * f)
                                        * (eps_over_rho + S.P[i] / std::max(S.rho[i], 1e-300));
                const double dphi_N = mN / (r * r);
                const double dcorr = dphi_eff - dphi_N;   // extra inward pull
                if (std::isfinite(dcorr)) {
                    const double ux = (S.x[i] - cx) / r, uy = (S.y[i] - cy) / r, uz = (S.z[i] - cz) / r;
                    S.ax[i] -= dcorr * ux; S.ay[i] -= dcorr * uy; S.az[i] -= dcorr * uz;
                }
            }
            mN += S.m[i];
            // The particles carry REST mass, whose integral uses the PROPER volume element
            // 4 pi r^2 dr / sqrt(1 - 2m/r), while the TOV gravitational mass uses the
            // COORDINATE element. So the factor has to be divided back out, otherwise
            // sum m (1 + u) overestimates m_grav by the mean 1/sqrt -- measured 18% for an
            // SLy 2.0 Msun star (M_rest/M_grav = 2.354/2.0), which inflated 2m/r enough to
            // trigger a false collapse at t = 0. Self-consistent to first order in the step:
            // the factor uses the mTOV accumulated so far.
            {
                const double fprev = (r > 1e-8) ? (1.0 - 2.0 * mTOV / r) : 1.0;
                mTOV += S.m[i] * eps_over_rho * std::sqrt(std::max(fprev, 1e-6));
            }
        }
    }
}

template <bool THERMAL, bool TD, bool BAL, bool COND, bool MIXEOS>
static void compute_forces_impl(Sim& S) {
    constexpr bool NEEDGRAD = TD || BAL; // div v / curl v estimators required
    const int N = S.N;
    S.bax = S.bay = S.baz = 0; S.Ebh = 0;
    if (N == 0) return;
    static CellGrid grid;

    // --- pass 1: neighbor counts with current h; then update h --------------
    double hmax = 0; for (int i = 0; i < N; ++i) hmax = std::max(hmax, S.h[i]);
    grid.build(S, 2.0 * hmax);
    const double* px = S.x.data(); const double* py = S.y.data(); const double* pz = S.z.data();
    double* ph = S.h.data();
    S.ncnt.assign(N, 0);
#pragma omp parallel for schedule(static)
    for (int i = 0; i < N; ++i) {
        double xi = px[i], yi = py[i], zi = pz[i], hi = ph[i];
        int cx = grid.clampi((int)((xi - grid.ox) / grid.cell), grid.nx);
        int cy = grid.clampi((int)((yi - grid.oy) / grid.cell), grid.ny);
        int cz = grid.clampi((int)((zi - grid.oz) / grid.cell), grid.nz);
        int cnt = 0;
        for (int dzc = -1; dzc <= 1; ++dzc) for (int dyc = -1; dyc <= 1; ++dyc) for (int dxc = -1; dxc <= 1; ++dxc) {
            int ccx = cx + dxc, ccy = cy + dyc, ccz = cz + dzc;
            if (ccx < 0 || ccx >= grid.nx || ccy < 0 || ccy >= grid.ny || ccz < 0 || ccz >= grid.nz) continue;
            for (int j = grid.head[((size_t)ccz * grid.ny + ccy) * grid.nx + ccx]; j >= 0; j = grid.nxt[j]) {
                if (j == i) continue;
                double dx = xi - px[j], dy = yi - py[j], dz = zi - pz[j];
                double r2 = dx * dx + dy * dy + dz * dz;
                double tw = hi + ph[j]; // 2*hbar
                if (r2 < tw * tw) cnt++;
            }
        }
        S.ncnt[i] = cnt;
    }
    const double NT = 50.0;
    for (int i = 0; i < N; ++i) {
        double f = 0.5 * (1.0 + std::cbrt(NT / std::max(S.ncnt[i], 1)));
        S.h[i] = std::min(std::max(S.h[i] * f, 0.02), 3.0);
    }

    // --- pass 2: density (with updated h) -----------------------------------
    // With TD/BAL the same pass also accumulates the SPH velocity-gradient
    // estimators (SPEC Sec. 19):
    //   div v_i  = -(1/rho_i) sum_j m_j (v_i - v_j) . grad_i W(hbar_ij)
    //   curl v_i = -(1/rho_i) sum_j m_j (v_i - v_j) x grad_i W(hbar_ij)
    // in SEPARATE accumulators (the rho sum's FP order is untouched).
    hmax = 0; for (int i = 0; i < N; ++i) hmax = std::max(hmax, S.h[i]);
    grid.build(S, 2.0 * hmax);
    const double* pm = S.m.data();
    const double* pvx = S.vx.data(); const double* pvy = S.vy.data(); const double* pvz = S.vz.data();
#pragma omp parallel for schedule(static)
    for (int i = 0; i < N; ++i) {
        double xi = px[i], yi = py[i], zi = pz[i], hi = ph[i];
        double rr = pm[i] / (PI * hi * hi * hi);  // self term W(0,h_i)
        double sdiv = 0, scx = 0, scy = 0, scz = 0; // gradient sums (dead unless NEEDGRAD)
        int cx = grid.clampi((int)((xi - grid.ox) / grid.cell), grid.nx);
        int cy = grid.clampi((int)((yi - grid.oy) / grid.cell), grid.ny);
        int cz = grid.clampi((int)((zi - grid.oz) / grid.cell), grid.nz);
        for (int dzc = -1; dzc <= 1; ++dzc) for (int dyc = -1; dyc <= 1; ++dyc) for (int dxc = -1; dxc <= 1; ++dxc) {
            int ccx = cx + dxc, ccy = cy + dyc, ccz = cz + dzc;
            if (ccx < 0 || ccx >= grid.nx || ccy < 0 || ccy >= grid.ny || ccz < 0 || ccz >= grid.nz) continue;
            for (int j = grid.head[((size_t)ccz * grid.ny + ccy) * grid.nx + ccx]; j >= 0; j = grid.nxt[j]) {
                if (j == i) continue;
                double dx = xi - px[j], dy = yi - py[j], dz = zi - pz[j];
                double r2 = dx * dx + dy * dy + dz * dz;
                double hbar = 0.5 * (hi + ph[j]);
                if (r2 < 4.0 * hbar * hbar) {
                    if constexpr (NEEDGRAD) {
                        double r = std::sqrt(r2);
                        rr += pm[j] * kernW(r, hbar);
                        if (r2 >= 1e-24) { // grad W ~ 1/r: coincident-pair guard
                            double gc = kernFprime(r / hbar) / (PI * hbar * hbar * hbar * hbar * r); // gradW = gc * rvec
                            double dvx = pvx[i] - pvx[j], dvy = pvy[i] - pvy[j], dvz = pvz[i] - pvz[j];
                            sdiv += pm[j] * gc * (dvx * dx + dvy * dy + dvz * dz);
                            scx  += pm[j] * gc * (dvy * dz - dvz * dy);
                            scy  += pm[j] * gc * (dvz * dx - dvx * dz);
                            scz  += pm[j] * gc * (dvx * dy - dvy * dx);
                        }
                    } else {
                        rr += pm[j] * kernW(std::sqrt(r2), hbar);
                    }
                }
            }
        }
        S.rho[i] = rr;
        if constexpr (NEEDGRAD) {
            S.divv[i]  = -sdiv / rr;
            S.curlv[i] = std::sqrt(scx * scx + scy * scy + scz * scz) / rr; // |curl v|
        }
    }
    if constexpr (THERMAL) {
        // hybrid EOS (SPEC Sec. 17): P = P_cold + (G_th-1) rho u_th,
        // cs^2 = cs_cold^2 + G_th (G_th-1) u_th, u_th = max(0, u - u_cold(rho))
        const double gth = S.gamma_th;
        const double* pu = S.u.data();
        if constexpr (MIXEOS) {
            // Two materials. Per-particle Gamma_th too: quark matter's thermal
            // index is not the hadronic 1.75, so it cannot be hoisted.
            CHECK((int)S.spec.size() == N,
                  "spec tag has %d entries but N=%d", (int)S.spec.size(), N);
            const uint8_t* psp = S.spec.data();
            const double gthb = S.gth_b;
            for (int i = 0; i < N; ++i) {
                const EOS& e = psp[i] ? S.eos_b : S.eos;
                const double g = psp[i] ? gthb : gth;
                double uc = e.ucold(S.rho[i]);
                double ut = pu[i] - uc; if (ut < 0.0) ut = 0.0;
                S.uth[i] = ut;
                double csc = e.cs(S.rho[i]);
                S.P[i] = e.P(S.rho[i]) + (g - 1.0) * S.rho[i] * ut;
                S.cs[i] = std::sqrt(csc * csc + g * (g - 1.0) * ut);
            }
        } else {
        for (int i = 0; i < N; ++i) {
            double uc = S.eos.ucold(S.rho[i]);
            double ut = pu[i] - uc; if (ut < 0.0) ut = 0.0;
            S.uth[i] = ut;
            double csc = S.eos.cs(S.rho[i]);
            S.P[i] = S.eos.P(S.rho[i]) + (gth - 1.0) * S.rho[i] * ut;
            S.cs[i] = std::sqrt(csc * csc + gth * (gth - 1.0) * ut);
        }
        }
    } else {
    if constexpr (MIXEOS) {
        CHECK((int)S.spec.size() == N, "spec tag has %d entries but N=%d", (int)S.spec.size(), N);
        const uint8_t* psp = S.spec.data();
        for (int i = 0; i < N; ++i) {
            const EOS& e = psp[i] ? S.eos_b : S.eos;
            S.P[i] = e.P(S.rho[i]); S.cs[i] = e.cs(S.rho[i]);
        }
    } else {
    for (int i = 0; i < N; ++i) { S.P[i] = S.eos.P(S.rho[i]); S.cs[i] = S.eos.cs(S.rho[i]); }
    }
    }
    if constexpr (BAL) {
        // Balsara (1995) switch with cs floor (SPEC Sec. 19):
        //   f_i = |div v_i| / (|div v_i| + |curl v_i| + 1e-4 (cs_i + 1e-3)/h_i)
        for (int i = 0; i < N; ++i) {
            double ad = std::fabs(S.divv[i]);
            S.fbals[i] = ad / (ad + S.curlv[i] + 1e-4 * (S.cs[i] + 1e-3) / S.h[i]);
        }
    }

    // --- pass 3: SPH momentum equation + mu_max -----------------------------
    const double* prho = S.rho.data(); const double* pP = S.P.data(); const double* pcs = S.cs.data();
    const double alpha = S.alpha, beta = S.beta;
    const double* palf = S.alphap.data();   // td per-particle alpha (unused otherwise)
    const double* pfb = S.fbals.data();     // Balsara factors (unused otherwise)
    const double* pu = S.u.data();          // u for conductivity (unused otherwise)
    const double condA = S.cond_alpha;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < N; ++i) {
        double xi = px[i], yi = py[i], zi = pz[i], hi = ph[i];
        double vxi = pvx[i], vyi = pvy[i], vzi = pvz[i];
        double Poi = pP[i] / (prho[i] * prho[i]);
        // --qm-astress: R_i = -eps P_i/rho_i^2, POSITIVE (repulsive) iff
        // P_i < 0, exactly 0.0 otherwise so the pair gate below is one test.
        // -QM_ASTRESS_EPS * Poi has the SAME association as the inline R_j
        // (eps times the quotient), so R of a given particle is bit-identical
        // whether it is the row or the neighbour — exact pair antisymmetry.
        const double Ri = (g_qm_astress && pP[i] < 0.0) ? -QM_ASTRESS_EPS * Poi : 0.0;
        double axx = 0, ayy = 0, azz = 0, mm = 0;
        double du = 0; // thermal only: du_i/dt accumulator (dead in cold build)
        int cx = grid.clampi((int)((xi - grid.ox) / grid.cell), grid.nx);
        int cy = grid.clampi((int)((yi - grid.oy) / grid.cell), grid.ny);
        int cz = grid.clampi((int)((zi - grid.oz) / grid.cell), grid.nz);
        for (int dzc = -1; dzc <= 1; ++dzc) for (int dyc = -1; dyc <= 1; ++dyc) for (int dxc = -1; dxc <= 1; ++dxc) {
            int ccx = cx + dxc, ccy = cy + dyc, ccz = cz + dzc;
            if (ccx < 0 || ccx >= grid.nx || ccy < 0 || ccy >= grid.ny || ccz < 0 || ccz >= grid.nz) continue;
            for (int j = grid.head[((size_t)ccz * grid.ny + ccy) * grid.nx + ccx]; j >= 0; j = grid.nxt[j]) {
                if (j == i) continue;
                double dx = xi - px[j], dy = yi - py[j], dz = zi - pz[j];
                double r2 = dx * dx + dy * dy + dz * dz;
                double hbar = 0.5 * (hi + ph[j]);
                if (r2 >= 4.0 * hbar * hbar || r2 < 1e-24) continue;
                double r = std::sqrt(r2);
                double u = r / hbar;
                double gc = kernFprime(u) / (PI * hbar * hbar * hbar * hbar * r); // gradW = gc * rvec
                double term = Poi + pP[j] / (prho[j] * prho[j]);
                double dvx = vxi - pvx[j], dvy = vyi - pvy[j], dvz = vzi - pvz[j];
                double vdotr = dvx * dx + dvy * dy + dvz * dz;
                if (vdotr < 0.0) {
                    double mu = hbar * vdotr / (r2 + 0.01 * hbar * hbar);   // mu < 0
                    double cbar = 0.5 * (pcs[i] + pcs[j]);
                    double rhobar = 0.5 * (prho[i] + prho[j]);
                    double aij = alpha, bij = beta;
                    if constexpr (TD) { aij = 0.5 * (palf[i] + palf[j]); bij = 2.0 * aij; } // SPEC Sec. 19
                    double Piv = (-aij * cbar * mu + bij * mu * mu) / rhobar;
                    if constexpr (BAL) Piv *= 0.5 * (pfb[i] + pfb[j]);
                    term += Piv;
                    if (-mu > mm) mm = -mu;
                }
                // --qm-astress (Monaghan JCP 159, 290 (2000); docs/fix_strange_eos.md
                // Sec. 4c): repulsion countering the tensile instability of P < 0,
                // added INTO `term` exactly like Piv so pairwise momentum anti-
                // symmetry and the THERMAL energy booking (du reuses term via w)
                // are inherited, not re-derived.  The added term is symmetric
                // under i<->j: Ri+Rj, hbar, r and dpbar all are (FP addition is
                // commutative, so both orderings produce the same bits).
                // SIGN, verified on THIS code: kernFprime < 0 on (0,2) so gc < 0;
                // term > 0 gives w < 0 and axx -= w*dx accelerates i along
                // +(x_i - x_j), i.e. repulsion.  P < 0 drives term < 0 through
                // the same channel (attraction = the pairing mode); R_i+R_j > 0
                // opposes it with the correct sign through the same machinery.
                if (g_qm_astress) {
                    double Rsum = Ri + ((pP[j] < 0.0)
                        ? -QM_ASTRESS_EPS * (pP[j] / (prho[j] * prho[j])) : 0.0);
                    // Both R >= 0, so Rsum == 0 iff NEITHER pressure is negative:
                    // nuclear-matter pairs (P >= 0 always) skip everything below.
                    if (Rsum != 0.0) {
                        // f = W(r)/W(dp), exponent n = 4 (Sec. 4c: tied to the M4
                        // kernel); the shared 1/(pi h^3) normalisation cancels in
                        // the ratio.  dpbar = pair-mean local spacing (m/rho)^(1/3),
                        // symmetric in i<->j by construction.
                        double dpbar = 0.5 * (std::cbrt(pm[i] / prho[i])
                                            + std::cbrt(pm[j] / prho[j]));
                        // W support ends at 2h: dpbar/hbar >= 2 makes W(dp) = 0 and
                        // f undefined.  Clamp the ratio at 1.5 so f stays finite in
                        // badly stretched regions; healthy spacing is dp/h ~ 0.8-1.2,
                        // so the clamp is inactive in resolved flow.
                        if (dpbar > 1.5 * hbar) dpbar = 1.5 * hbar;
                        double fas = kernW(r, hbar) / kernW(dpbar, hbar);
                        double fas2 = fas * fas;
                        term += Rsum * (fas2 * fas2); // n = 4
                    }
                }
                double w = pm[j] * term * gc;
                axx -= w * dx; ayy -= w * dy; azz -= w * dz;
                // SPEC Sec. 17: du_i/dt = 1/2 sum_j m_j (P_i/rho_i^2 + P_j/rho_j^2
                //   + Pi_ij) (v_i - v_j) . grad_i W_ij  — same hbar_ij, same grad W,
                // same Pi_ij as the momentum equation (term, gc reused verbatim).
                if constexpr (THERMAL) du += 0.5 * w * vdotr;
                // SPEC Sec. 19: Price (2008) artificial conductivity, pair-
                // antisymmetric: (du_i/dt)_cond = (m_j/rhobar) alpha_u v_sig
                //   (u_j - u_i) |F_ij|, F_ij = rhat.gradW = gc*r <= 0,
                //   v_sig = sqrt(|P_i - P_j| / rhobar).
                if constexpr (COND) {
                    double rb = 0.5 * (prho[i] + prho[j]);
                    double vsig = std::sqrt(std::fabs(pP[i] - pP[j]) / rb);
                    du += (pm[j] / rb) * condA * vsig * (pu[j] - pu[i]) * (-(gc * r));
                }
            }
        }
        S.ax[i] = axx; S.ay[i] = ayy; S.az[i] = azz; S.mumax[i] = mm;
        if constexpr (THERMAL) S.dudt[i] = du;
    }

    // --- self-gravity: direct O(N^2), spline-softened; also phi for E_self --
    // ROADMAP #6 helper: TOV-effective monopole correction, applied AFTER the Newtonian
    // self-gravity pass below. See tov_monopole() for the derivation and the caveats.
#pragma omp parallel for schedule(static)
    for (int i = 0; i < N; ++i) {
        double xi = px[i], yi = py[i], zi = pz[i], hi = ph[i];
        double gx = 0, gy = 0, gz = 0, phi = 0, phs = 0;
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            double dx = xi - px[j], dy = yi - py[j], dz = zi - pz[j];
            double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < 1e-24) continue; // coincident-particle guard (matches SPH force loop)
            double inv_r = 1.0 / std::sqrt(r2);
            double hbar = 0.5 * (hi + ph[j]);
            double s = 1.0;
            double r = r2 * inv_r;
            // Sec. 3 fix #1 (2026-07-29): ps is the pair potential CONSISTENT with
            // the softened force applied below (psisoft' = -msoft/u^2), reducing to
            // m/r beyond 2 hbar. Accumulated in this SAME loop — no extra pass. The
            // unsoftened phi below is deliberately unchanged (E_selfgrav continuity).
            double ps = inv_r;
            if (r < 2.0 * hbar) { double uu = r / hbar; s = msoft(uu); ps = psisoft(uu) / hbar; }
            double w = pm[j] * s * inv_r * inv_r * inv_r;
            gx -= w * dx; gy -= w * dy; gz -= w * dz;
            phi += pm[j] * inv_r;
            phs += pm[j] * ps;
        }
        S.ax[i] += gx; S.ay[i] += gy; S.az[i] += gz;
        S.phis[i] = phi;
        S.phisoft[i] = phs;
    }

    // ROADMAP #6: replace the MONOPOLE of the potential just accumulated with its
    // TOV-effective counterpart. Entirely skipped when off, so the default path — and the
    // KL2002 byte regression that guards it — cannot observe this code at all.
    if (S.tovpot) tov_monopole(S);

    // --- BH pseudo-force on fluid + exact back-reaction on BH (serial) ------
    if (S.hasBH) {
        double fbx = 0, fby = 0, fbz = 0, ebh = 0;
        for (int i = 0; i < N; ++i) {
            double sx = px[i] - S.bx, sy = py[i] - S.by, sz = pz[i] - S.bz;
            double s = std::sqrt(sx * sx + sy * sy + sz * sz);
            double am = S.pot.amag(S.MBH, s) / s; // per unit displacement
            S.ax[i] -= am * sx; S.ay[i] -= am * sy; S.az[i] -= am * sz;
            fbx += pm[i] * am * sx; fby += pm[i] * am * sy; fbz += pm[i] * am * sz;
            ebh += pm[i] * S.pot.phi(S.MBH, s);
        }
        S.bax = fbx / S.MBH; S.bay = fby / S.MBH; S.baz = fbz / S.MBH;
        S.Ebh = ebh;
    }

    // --- gravitational radiation reaction: bulk drag (SPEC Sec. 7) ----------
    S.rad_dEdt = 0.0;   // diagnostic only; reset so a stale value cannot accumulate
    if (S.hasBH && S.do_rad && S.t < S.t_rad) {
        double cmx = 0, cmy = 0, cmz = 0, cvx = 0, cvy = 0, cvz = 0;
        for (int i = 0; i < N; ++i) {
            cmx += pm[i] * px[i]; cmy += pm[i] * py[i]; cmz += pm[i] * pz[i];
            cvx += pm[i] * pvx[i]; cvy += pm[i] * pvy[i]; cvz += pm[i] * pvz[i];
        }
        cmx /= S.Mfl; cmy /= S.Mfl; cmz /= S.Mfl;
        cvx /= S.Mfl; cvy /= S.Mfl; cvz /= S.Mfl;
        double rx = cmx - S.bx, ry = cmy - S.by, rz = cmz - S.bz;
        double r = std::sqrt(rx * rx + ry * ry + rz * rz);
        double wx = cvx - S.bvx, wy = cvy - S.bvy, wz = cvz - S.bvz;
        double vrel = std::sqrt(wx * wx + wy * wy + wz * wz);
        if (r > S.rg() && vrel > 1e-10) {
            double Mtot = S.Mfl + S.MBH;
            double mu = S.Mfl * S.MBH / Mtot;
            double Om = std::sqrt(Mtot / r) / (r - S.rg());
            double Om2 = Om * Om;
            double dEdt = -(32.0 / 5.0) * mu * mu * Om2 * Om2 * Om2 * r * r * r * r;
            double gam = dEdt / (mu * vrel * vrel); // < 0
            for (int i = 0; i < N; ++i) { S.ax[i] += gam * cvx; S.ay[i] += gam * cvy; S.az[i] += gam * cvz; }
            S.bax += gam * S.bvx; S.bay += gam * S.bvy; S.baz += gam * S.bvz;
            S.rad_dEdt = dEdt;   // diagnostic (SPEC Sec. 25.6): the energy sink, booked
        }
    }

    // --- relaxation damping --------------------------------------------------
    if (S.damp_tau > 0) {
        double it = 1.0 / S.damp_tau;
        for (int i = 0; i < N; ++i) { S.ax[i] -= pvx[i] * it; S.ay[i] -= pvy[i] * it; S.az[i] -= pvz[i] * it; }
    }
}

// MIXEOS dispatched innermost: it is the newest axis and the only one that is
// false for every pre-existing run, so putting it last keeps the existing
// dispatch chain and the existing template argument ORDER unchanged.
template <bool TH, bool TD, bool BAL, bool COND>
static void dispatch_mix(Sim& S) {
    if (S.mixeos) { compute_forces_impl<TH, TD, BAL, COND, true>(S); return; }
    compute_forces_impl<TH, TD, BAL, COND, false>(S);
}
template <bool TH, bool TD, bool BAL>
static void dispatch_cond(Sim& S) {
    if constexpr (TH) {
        if (S.cond_alpha > 0.0) { dispatch_mix<TH, TD, BAL, true>(S); return; }
    }
    dispatch_mix<TH, TD, BAL, false>(S);
}
template <bool TH, bool TD>
static void dispatch_bal(Sim& S) {
    if (S.balsara) dispatch_cond<TH, TD, true>(S); else dispatch_cond<TH, TD, false>(S);
}
template <bool TH>
static void dispatch_td(Sim& S) {
    if (S.visc_td) dispatch_bal<TH, true>(S); else dispatch_bal<TH, false>(S);
}
static void compute_forces(Sim& S) {
    if (S.thermal) dispatch_td<true>(S);
    else           dispatch_td<false>(S);
}

// Morris & Monaghan (1997) per-particle alpha, explicit Euler with the global
// dt once per step (SPEC Sec. 19); called after each force pass when --visc td.
// Clamped to [alphamin, alphamax] (Euler overshoot guard; the continuous ODE
// cannot leave that interval).
static void update_alpha(Sim& S, double dt) {
    for (int i = 0; i < S.N; ++i) {
        double tau = S.h[i] / (0.2 * (S.cs[i] + 1e-3));
        double da = -(S.alphap[i] - S.alphamin) / tau
                    + std::max(-S.divv[i], 0.0) * (S.alphamax - S.alphap[i]);
        double a = S.alphap[i] + dt * da;
        S.alphap[i] = std::min(std::max(a, S.alphamin), S.alphamax);
    }
}

// ============================================ ROADMAP #7b: burning (conversion)
// Strange-matter conversion at contact. Called once per step, immediately after
// compute_forces() (so rho, P, cs, uth are the CURRENT ones) and before the second
// half-kick. Serial and index-ordered: determinism is a requirement, not a bonus.
//
// DENSITY CONVENTION (the decision this item forces, SPEC Sec. 24).
// rho is not stored: it is sum_j m_j W_ij, recomputed every force pass from the
// per-particle state (m, x, h). A tag flip therefore CANNOT change a particle's
// rho, because the only way to change it is to change m — which would break SPH
// mass conservation and inject a density discontinuity through the sum exactly at
// the front. (An earlier version of this note also claimed a change in m would
// destroy the pair-antisymmetry of the momentum equation. That argument is
// WITHDRAWN: the pair force carries m_i m_j times a symmetric bracket times grad W,
// which is antisymmetric for ANY masses. The two objections above stand on their
// own.) So m and rho are invariant under conversion and the flip changes only WHICH EOS is evaluated
// on rho. The cost is stated rather than hidden: at the instant of conversion the
// code silently reinterprets rho from rest-mass density to energy density, i.e. it
// asserts eps_quark = rho_restmass instead of eps = rho (1 + u_cold). That is the
// factor tabulated in SPEC Sec. 21 — 1.010 at 1e14, 1.024 at 5e14, 1.066 at 1e15
// g/cc — a 1-7% error in the converted material's energy density. The ENERGETICS
// below do not inherit it: n_B, E/A on both sides and the matching condition are
// all evaluated in each side's own correct variables.
//
// FRONT PROPAGATION (SPEC Sec. 24.6, REWRITTEN — see the two superseded rules below).
// The naive rule "convert as soon as a converted neighbour is inside the kernel"
// makes the front advance ~2h per step, i.e. at a NUMERICAL speed. (Measured here:
// ~3.5c. It is not merely resolution-dependent, it is superluminal, so it cannot be
// read as a prediction under any interpretation.) The physical speed is imposed
// instead by a RESIDUAL-GAP COUNTDOWN. Each unconverted particle carries the distance
// the front still has to travel to reach it,
//     bgap_i <- min( bgap_i,  min_j [ r_ij + credit_j ] )      (clamp: the front is
//                                                               no farther than this)
//     bgap_i <- bgap_i - v_burn * dt                            (advance: at v_burn)
// and ignites at bgap_i <= 0. j runs over converted neighbours inside the kernel and
// credit_j = min(bgap_j, 0) <= 0 is the sub-step over-run recorded when j itself
// ignited (see Sim::bgap). This is an eikonal/Dijkstra front on the particles, solved
// forward in time with a monotone clamp, and it delivers v_burn EXACTLY: the gap to
// the next particle is crossed in r/v and nothing else is accrued on the way.
//
// TWO SUPERSEDED RULES, both recorded because both looked right.
// (1) An ARRIVAL TIME inherited as t_j + r_ij/v and stored once. A quark particle
//     activates as a source the first time an NS particle enters its kernel, which —
//     with h capped at 3 code units and the two surfaces already within ~5 — happens
//     near t = 0, LONG before contact. The stale clock let the front bank the whole
//     approach and the measured front speed came out ~17x the prescribed one. The
//     countdown cannot bank for the same reason the progress integral could not: the
//     clamp is applied only while a converted neighbour is actually in the kernel, and
//     the seed star carries NO credit (its bgap is BURN_GAP_NONE, so credit_j = 0), so
//     it re-anchors the gap at the current separation every step.
// (2) A PROGRESS INTEGRAL d(phi_i)/dt = v/r_i(t), r_i the distance to the NEAREST
//     converted neighbour, igniting at phi = 1. This is what shipped with #7b and it
//     was WRONG BY A CONSTANT FACTOR — the reason it survived validation is that the
//     factor is invisible to both of the tests that were run. The factor is a
//     HARMONIC NUMBER, but NOT for the reason first written here: the shipped line was
//     `S.bprog[i] += dt*v/max(rmin,1e-12)` with rmin the MINIMUM over converted
//     neighbours, so only one neighbour ever contributed at a time and there was no
//     spatial sum. H_m arises from the TIME SERIES of rmin instead. In steady state
//     (front advancing one particle layer per time tau) the nearest converted
//     neighbour sits at m*d, then (m-1)*d, ... , then d, one layer per tau, so the
//     particle accrues
//         sum_{j=1}^{m} tau*v/(j d) = (v tau / d) * H_m,
//     H_m the harmonic number over the m particle layers inside the kernel radius:
//     the accrual earned while the front was still FAR AWAY is what over-counts.
//     Setting that to 1 gives the delivered speed V = v * H_m, not v. The particle
//     spacing d CANCELS, so the resolution-independence test could not see it; the
//     factor is exactly proportional to v, so the 1/v test could not see it either.
//     At this code's neighbour setting (NT = 50 => kernel radius 2.29 d => m = 2) that
//     is H_2 = 1.5, measured 1.45-1.51 on the project's own stars. Every "--burn-speed
//     X km/s" run made before this change delivered ~1.5X.
//     The countdown REMOVES the mechanism rather than cancelling its magnitude, and
//     it does so by DISCARDING the long-range accrual, not by dropping a sum: the gap
//     is re-anchored to the CURRENT separation every step (a monotone min) and only
//     v*dt is ever subtracted, so time spent with the front m layers away buys nothing
//     beyond the m*d it re-anchors to. Measured on the same uniform glass that gives
//     1.502-1.508 for the progress integral, the countdown gives 0.980-0.982 (the
//     residual is the Euclidean first-passage path tortuosity of a disordered point
//     set: the front must hop particle-to-particle, so the path is slightly longer
//     than the straight line. It is a property of the particle distribution, NOT of
//     the rule; on the glass it approaches 1 as the kernel widens — 0.963 / 0.982 /
//     0.990 at R/d = 1.89 / 2.26 / 2.71 — and burn_calibrate() below MEASURES it per
//     run instead of assuming it.)
//     A third rule was evaluated and rejected: normalising the accrual by the number
//     of contributing converted neighbours, phi += dt*v*n/sum_j(r_ij). Note n/sum(r)
//     is the reciprocal of the ARITHMETIC mean distance, not the harmonic mean it was
//     first called. It reduces the error but does not remove it (measured 1.048-1.050
//     on the same glass) and it leaves the delivered speed a function of the neighbour
//     count, which is precisely the dependence being fixed.
//
// SCOPE OF THE "delivers v_burn EXACTLY" CLAIM (measured, tests/report_burnfront_fix.json).
// It is a FROZEN-GEOMETRY statement, and at that it is now certified on THIS function
// and not merely on a re-implementation of the rule: `sph_newtonian burnprobe` calls burn_step()
// itself with the particles held fixed and gets delivered/prescribed = 1.0007 (1k) and
// 0.9945 (4k). In a LIVE merger the delivered speed is LARGER. 100.00% of 12,220 live
// ignitions were the countdown reaching zero (the arrival channel never fired once:
// v_burn*dt is 5e-4 to 5e-2 code length against a spacing of ~1, so a converted
// neighbour cannot appear that close in one step) — but the gap the countdown eats is
// re-anchored DOWNWARD by the two stars closing on each other, and the rule credits
// that closing to the front. Empirically delivered ~= v_burn + v_adv with v_adv ~ 2700
// km/s at 1k and ~1900 km/s at 4k, so converted mass scales as v^-0.44 rather than
// v^-1, and below ~2600 km/s (1k) / ~1900 (4k) the prescribed speed is no longer the
// leading term. Whether v_adv converges to a finite physical churning speed or to zero
// is NOT yet decided by the 1k/4k pair; until it is, quote --burn-speed as the
// PRESCRIBED speed with the delivered/prescribed ratio attached.
static void burn_step(Sim& S, double dt) {
    if (!S.burning || S.N == 0) return;
    const int N = S.N;
    CHECK((int)S.spec.size() == N && (int)S.bgap.size() == N,
          "burn: tag arrays out of step with N (%d, spec=%d, bgap=%d)",
          N, (int)S.spec.size(), (int)S.bgap.size());
    const EOS& en = S.burn_from ? S.eos_b : S.eos;   // consumed species
    const EOS& eq = S.burn_to   ? S.eos_b : S.eos;   // product species (quark matter)
    // SPEC Sec. 25: burning must NOT change the baryon invariant — that IS the
    // physics being asserted (the conversion is a strong/weak process, d <-> s, so
    // strangeness changes and baryon number does not). Asserted, not trusted: the
    // sum is taken over the same values in the same index order before and after,
    // so anything but BITWISE equality means something below wrote to S.mB.
    double mb_before = 0.0;
    if (S.nbal) {
        CHECK((int)S.mB.size() == N, "burn: mB out of step with N (%d vs %d)",
              (int)S.mB.size(), N);
        for (int i = 0; i < N; ++i) mb_before += S.mB[i];
    }

    static CellGrid bgrid;
    double hmax = 0; for (int i = 0; i < N; ++i) hmax = std::max(hmax, S.h[i]);
    bgrid.build(S, 2.0 * hmax);

    // Pass 1: advance the front. Kept separate from the conversion pass so
    // that the decision cannot depend on how far down the index order the loop has
    // got — a particle converted mid-pass would otherwise become a source for its
    // higher-indexed neighbours within the SAME step, which is both order-dependent
    // and a second, uncontrolled propagation channel.
    static thread_local vector<char> fire;
    fire.assign(N, 0);
    // Ignition diagnostic scratch (see Sim::burn_diag). Filled in pass 1, consumed in
    // pass 2, allocated only when the diagnostic is on.
    const bool dg = (S.burn_diag != nullptr);
    static thread_local vector<double> dg_prev, dg_gmin, dg_rsrc, dg_cred, dg_vap, dg_dtv;
    if (dg) {
        dg_prev.assign(N, 0); dg_gmin.assign(N, 0); dg_rsrc.assign(N, 0);
        dg_cred.assign(N, 0); dg_vap.assign(N, 0);  dg_dtv.assign(N, 0);
        int idmax = 0;
        for (int i = 0; i < N; ++i) idmax = std::max(idmax, S.id[i]);
        if ((int)S.bd_ns.size() <= idmax) {
            S.bd_t0.resize(idmax + 1, -1.0); S.bd_r0.resize(idmax + 1, -1.0);
            S.bd_ns.resize(idmax + 1, 0);    S.bd_nc.resize(idmax + 1, 0);
        }
    }
    for (int i = 0; i < N; ++i) {
        if (S.spec[i] != S.burn_from) continue;
        // THRESHOLD: above neutron drip there are free neutrons, which a strangelet
        // absorbs with no Coulomb barrier. Below it nuclei are bound in a lattice and
        // the barrier holds — which is the whole reason ordinary neutron stars survive
        // in a universe where Witten's hypothesis is true.
        if (!(S.rho[i] > S.burn_thresh)) continue;
        const double xi = S.x[i], yi = S.y[i], zi = S.z[i], hi = S.h[i];
        const int cx = bgrid.clampi((int)((xi - bgrid.ox) / bgrid.cell), bgrid.nx);
        const int cy = bgrid.clampi((int)((yi - bgrid.oy) / bgrid.cell), bgrid.ny);
        const int cz = bgrid.clampi((int)((zi - bgrid.oz) / bgrid.cell), bgrid.nz);
        // gmin = the smallest EFFECTIVE gap over converted neighbours in the kernel:
        // the geometric distance r_ij, less the sub-step over-run credit_j <= 0 that j
        // banked when it ignited. Only the single earliest arrival is kept — a second,
        // farther converted neighbour adds NOTHING. That is the whole fix: the
        // superseded progress integral summed a 1/r contribution from every converted
        // neighbour, and that sum is what delivered v * H_m instead of v.
        double gmin = 1e300, csrc = 0.0; bool have = false;
        int jsrc = -1;                                  // diagnostic only: who set gmin
        for (int dzc = -1; dzc <= 1; ++dzc) for (int dyc = -1; dyc <= 1; ++dyc) for (int dxc = -1; dxc <= 1; ++dxc) {
            const int ccx = cx + dxc, ccy = cy + dyc, ccz = cz + dzc;
            if (ccx < 0 || ccx >= bgrid.nx || ccy < 0 || ccy >= bgrid.ny || ccz < 0 || ccz >= bgrid.nz) continue;
            for (int j = bgrid.head[((size_t)ccz * bgrid.ny + ccy) * bgrid.nx + ccx]; j >= 0; j = bgrid.nxt[j]) {
                if (j == i || S.spec[j] != S.burn_to) continue;
                const double dx = xi - S.x[j], dy = yi - S.y[j], dz = zi - S.z[j];
                const double r2 = dx * dx + dy * dy + dz * dz;
                const double hbar = 0.5 * (hi + S.h[j]);
                if (r2 >= 4.0 * hbar * hbar) continue;
                const double reff = std::sqrt(r2) + std::min(S.bgap[j], 0.0);
                if (!have || reff < gmin) { gmin = reff; csrc = S.cs[j]; jsrc = j; have = true; }
            }
        }
        if (!have) continue;                            // no converted neighbour: no front
        const double bprev = S.bgap[i];                 // BEFORE this step's clamp+advance
        if (S.burn_reslim) {
            S.bgap[i] = 0.0;                            // one kernel per step (numerical)
        } else {
            const double v = S.burn_v_cs ? std::max(csrc, 1e-6) : S.burn_v;
            if (gmin < S.bgap[i]) S.bgap[i] = gmin;     // clamp: monotone, cannot bank
            S.bgap[i] -= dt * v;                        // advance the front at v_burn
        }
        if (S.bgap[i] <= 0.0) fire[i] = 1;
        if (dg) {
            const double v = S.burn_reslim ? 0.0
                           : (S.burn_v_cs ? std::max(csrc, 1e-6) : S.burn_v);
            const double dxs = xi - S.x[jsrc], dys = yi - S.y[jsrc], dzs = zi - S.z[jsrc];
            const double rs = std::sqrt(dxs * dxs + dys * dys + dzs * dzs);
            dg_prev[i] = bprev;
            dg_gmin[i] = gmin;
            dg_rsrc[i] = rs;
            dg_cred[i] = std::min(S.bgap[jsrc], 0.0);
            // Radial approach rate of the source that set the gap: positive = closing.
            // This is the LOCAL advection speed the front is competing with.
            dg_vap[i]  = rs > 0.0 ? -((dxs * (S.vx[i] - S.vx[jsrc])
                                     + dys * (S.vy[i] - S.vy[jsrc])
                                     + dzs * (S.vz[i] - S.vz[jsrc])) / rs) : 0.0;
            dg_dtv[i]  = dt * v;
            const int idi = S.id[i];
            if (S.bd_ns[idi] == 0) { S.bd_t0[idi] = S.t; S.bd_r0[idi] = gmin; }
            S.bd_ns[idi]++;
            if (gmin < bprev) S.bd_nc[idi]++;
        }
    }

    // Pass 2: convert. The release is computed FROM THE EOS on both sides
    // (ROADMAP #7b): no per-baryon constant appears anywhere below.
    for (int i = 0; i < N; ++i) {
        if (!fire[i]) continue;
        const double rho = S.rho[i];
        // --- consumed side: E/A and the mass per baryon of the code variable m ---
        double EA_n, mpb;                                  // MeV, MeV
        if (en.is_energy_density()) {
            // Quark-on-quark (ROADMAP #7b0): both sides carry their own n_B.
            EA_n = en.EoverA_MeV(rho);
            mpb  = EA_n;          // m is energy here, so energy per baryon IS E/A
        } else {
            // rho is REST-MASS density, so n_B = rho / m_N exactly, by the definition
            // of that convention. E/A = m_N (1 + u_cold(rho)): rest mass plus the
            // cold compression energy the EOS itself integrates.
            EA_n = S.burn_mN * (1.0 + en.ucold(rho));
            mpb  = S.burn_mN;
        }
        if (!(EA_n > 0.0)) continue;
        // --- product side: where to evaluate E/A is the MATCHING CONDITION -------
        double rq;
        if (S.burn_match == 1) {
            // constant baryon density (detonation PROXY, not Chapman-Jouguet)
            const double nB = en.is_energy_density()
                                ? en.nB_fm3(rho)
                                : rho * AL_RHO_TO_MEV / S.burn_mN;
            rq = eq.rho_at_nB(nB);
        } else {
            // constant pressure (deflagration): P continuous across the front. The
            // pre-front P is the TOTAL pressure the force pass just computed, cold
            // plus thermal; the back-reaction of the heat about to be deposited on
            // the post-front state is neglected (first-order model, declared).
            rq = eq.rho_at_P(S.P[i]);
        }
        const double EA_q = eq.EoverA_MeV(rq);
        if (!(EA_q > 0.0)) continue;
        const double dEA = EA_n - EA_q;                    // MeV per baryon
        if (!(dEA > 0.0)) {
            // Locally endothermic: at this density the quark state costs MORE per
            // baryon, so the conversion does not proceed spontaneously. Refuse
            // rather than deposit a negative release and let the u >= 0 clamp
            // launder it into spurious energy.
            S.burn_n_endo++;
            continue;
        }
        const double du = dEA / mpb;                       // specific, in units of c^2
        const double u_old = S.u[i];
        // Rebase onto the product's cold curve, keep the thermal energy the particle
        // already had, add the release. u_th is the one from the force pass that just
        // ran, i.e. against the CONSUMED species' u_cold — which is what "the thermal
        // energy it already had" means.
        double u_new = eq.ucold(rho) + S.uth[i] + du;
        if (!(u_new >= 0.0)) u_new = 0.0;
        S.burn_E += S.m[i] * (u_new - u_old);
        S.u[i] = u_new;
        S.spec[i] = S.burn_to;
        S.burn_M += S.m[i];
        S.burn_n++;
        S.burn_dEA_sum += S.m[i] * dEA;
        if (dEA < S.burn_dEA_min) S.burn_dEA_min = dEA;
        if (dEA > S.burn_dEA_max) S.burn_dEA_max = dEA;
        if (S.burn_t0 < 0.0) S.burn_t0 = S.t;
        // ---- ignition diagnostic (Sim::burn_diag). Counters + one CSV row. Reads only
        // quantities pass 1 recorded; writes nothing the front rule will ever look at.
        if (dg) {
            const double dtv = dg_dtv[i], bprev = dg_prev[i], rs = dg_rsrc[i];
            // EXACT separation of the two channels: would this particle have ignited
            // with THIS step's clamp deleted? bprev is the gap it already carried.
            const int cls = (bprev <= dtv) ? 0 : ((rs <= dtv) ? 1 : 2);
            if (cls == 0) S.bn_ig_countdown++;
            else if (cls == 1) S.bn_ig_geom++;
            else S.bn_ig_credit++;
            const int idi = S.id[i];
            const int ns = S.bd_ns[idi], nc = S.bd_nc[idi];
            if (ns <= 1) S.bn_ig_first++;
            const double t0 = S.bd_t0[idi], r0 = S.bd_r0[idi];
            const double elapsed = S.t - t0;
            // v_eff = the speed the front ACTUALLY covered r0 at. chi = v/v_eff: 1 means
            // the countdown set the pace, << 1 means something else delivered the front.
            const double vburn = dtv > 0.0 && dt > 0.0 ? dtv / dt : 0.0;
            double chi = -1.0, veff = -1.0;
            if (r0 > 0.0 && vburn > 0.0) {
                if (elapsed > 0.0) { veff = r0 / elapsed; chi = elapsed / (r0 / vburn); }
                else { veff = 1e300; chi = 0.0; }
                S.bd_chi_sum += chi; S.bd_chi_n++;
            }
            if (S.burn_diag_rows < S.burn_diag_max) {
                static const char* CLS[] = { "countdown", "arrival_geom", "arrival_credit" };
                fprintf(S.burn_diag,
                        "%d,%.10g,%s,%.10g,%.10g,%.10g,%.10g,%.10g,%d,%d,%.10g,%.10g,"
                        "%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n",
                        idi, S.t, CLS[cls], bprev >= BURN_GAP_NONE ? -1.0 : bprev,
                        dg_gmin[i], rs, dg_cred[i], dtv, ns, nc, t0, r0,
                        elapsed, chi, veff >= 1e299 ? -1.0 : veff, dg_vap[i],
                        S.rho[i], S.h[i]);
                S.burn_diag_rows++;
            }
        }
        // ---- SPEC Sec. 25 accounting. Accumulators ONLY: S.mB is not written, S.m
        // is not rescaled (Sec. 25.3), and the deposit above is untouched, so this
        // block cannot move a single bit of the dynamics.
        if (S.nbal) {
            S.burn_NB += S.mB[i];
            S.burn_dEA_NB_sum += S.mB[i] * dEA;
            // The CHEMICAL ledger falls, by the ZERO-PRESSURE E/A difference — a
            // per-species constant. It is NOT equal to the deposit, which uses the
            // local, matching-condition-dependent Delta(E/A); the residual is
            // printed rather than ignored (T25-h).
            S.E_chem_drop += S.mB[i] *
                (S.EA0_spec[S.burn_from & 1] - S.EA0_spec[S.burn_to & 1]) / S.nb_mn;
        }
    }

    if (S.nbal) {
        double mb_after = 0.0;
        for (int i = 0; i < N; ++i) mb_after += S.mB[i];
        CHECK(mb_after == mb_before,
              "burn_step changed the baryon invariant: sum(mB) %.17g -> %.17g. "
              "Baryon number is exactly conserved under d <-> s conversion; if the "
              "code moved it, the ledger is reporting the conversion rather than "
              "measuring it (SPEC Sec. 25).", mb_before, mb_after);
    }
}

// ------------------------------------- ROADMAP #7b: front-speed calibration (SPEC 24.6b)
// WHY THIS EXISTS. The rule burn_step uses to propagate the front does not deliver
// exactly v_burn on a disordered particle set, and the previous rule did not deliver
// v_burn AT ALL — it delivered v_burn * H_m with H_m the harmonic number over the
// particle layers inside the kernel, a factor of 1.5 at this code's neighbour setting.
// It survived two validation tests because a CONSTANT MULTIPLICATIVE FACTOR is invisible
// to both of them (it cancels out of the 1/v scaling and out of the resolution
// independence). The lesson is not "use a better rule", it is "MEASURE the delivered
// speed and print it", so that no future rule can be wrong by a constant in silence.
//
// WHAT IS MEASURED. A planar front is swept, on FROZEN positions, through the particles
// that will actually burn (spec == burn_from), using the same clamp/advance rule and the
// same neighbour condition r < 2 hbar as burn_step. Ignition times are recorded to
// sub-step accuracy (t + bgap/v, bgap <= 0 being the over-run). The delivered speed is
// then the median of 1/|grad t_arrival|, with grad t fitted by least squares over each
// particle's OWN kernel — a LOCAL estimator, so it carries no front-curvature bias and
// no fit-window choice. Ratio = delivered / prescribed.
//
// H_m IS ALSO REPORTED, computed from the run's own neighbour statistics rather than
// assumed: the mean neighbour count NT inside the burn kernel fixes the kernel radius in
// units of the mean particle spacing, R/d = (3 NT / 4 pi)^(1/3), and m = floor(R/d) is
// the number of particle layers inside it. That is the factor the SUPERSEDED rule
// applied. It is printed so that results produced before this change can be reinterpreted
// (multiply their prescribed speed by H_m), NOT because anything divides by it.
struct BurnCalib {
    bool   ok = false;
    long long n_particles = 0;   // particles the sweep ran on
    long long n_grad = 0;        // particles the gradient estimator used
    double nngb_mean = 0;        // mean neighbours inside the burn kernel (r < 2 hbar)
    double R_over_d = 0;         // kernel radius / mean particle spacing
    int    m_layers = 0;         // particle layers inside the kernel radius
    double H_m = 0;              // harmonic number over them = the SUPERSEDED rule's factor
    double ratio = 0;            // delivered / prescribed, measured
    double ratio_p10 = 0, ratio_p90 = 0;   // spread over particles
    const char* skipped = nullptr;
};

static BurnCalib burn_calibrate(const Sim& S) {
    BurnCalib C;
    if (!S.burning) { C.skipped = "burning is off"; return C; }
    if (S.burn_reslim) { C.skipped = "--burn-speed contact: the front is resolution-set by "
                                     "construction, there is no prescribed speed to compare to";
                         return C; }
    const double v = S.burn_v_cs ? 0.0 : S.burn_v;
    if (S.burn_v_cs) { C.skipped = "--burn-speed det: the prescribed speed is the LOCAL sound "
                                   "speed, which varies per particle; no single ratio applies";
                       return C; }
    if (!(v > 0.0)) { C.skipped = "prescribed speed is zero"; return C; }

    // --- the subset that will burn ------------------------------------------------
    vector<int> idx;
    idx.reserve(S.N);
    for (int i = 0; i < S.N; ++i) if (S.spec[i] == S.burn_from) idx.push_back(i);
    const int n = (int)idx.size();
    if (n < 200) { C.skipped = "fewer than 200 particles of the consumed species"; return C; }
    if (n > 300000) { C.skipped = "consumed species too large for the calibration sweep"; return C; }
    C.n_particles = n;
    vector<int> back(S.N, -1);
    for (int a = 0; a < n; ++a) back[idx[a]] = a;

    // --- neighbour lists, once, exactly burn_step's condition ---------------------
    static CellGrid cg;
    double hmax = 0; for (int a = 0; a < n; ++a) hmax = std::max(hmax, S.h[idx[a]]);
    cg.build(S, 2.0 * hmax);
    vector<int> off(n + 1, 0);
    vector<int> nj; vector<double> nr;
    nj.reserve((size_t)n * 60); nr.reserve((size_t)n * 60);
    double dnn_sum = 0.0; long long dnn_cnt = 0;
    for (int a = 0; a < n; ++a) {
        const int i = idx[a];
        const double xi = S.x[i], yi = S.y[i], zi = S.z[i], hi = S.h[i];
        const int cx = cg.clampi((int)((xi - cg.ox) / cg.cell), cg.nx);
        const int cy = cg.clampi((int)((yi - cg.oy) / cg.cell), cg.ny);
        const int cz = cg.clampi((int)((zi - cg.oz) / cg.cell), cg.nz);
        double rmin = 1e300;
        for (int dzc = -1; dzc <= 1; ++dzc) for (int dyc = -1; dyc <= 1; ++dyc) for (int dxc = -1; dxc <= 1; ++dxc) {
            const int ccx = cx + dxc, ccy = cy + dyc, ccz = cz + dzc;
            if (ccx < 0 || ccx >= cg.nx || ccy < 0 || ccy >= cg.ny || ccz < 0 || ccz >= cg.nz) continue;
            for (int j = cg.head[((size_t)ccz * cg.ny + ccy) * cg.nx + ccx]; j >= 0; j = cg.nxt[j]) {
                if (j == i || back[j] < 0) continue;
                const double dx = xi - S.x[j], dy = yi - S.y[j], dz = zi - S.z[j];
                const double r2 = dx * dx + dy * dy + dz * dz;
                const double hbar = 0.5 * (hi + S.h[j]);
                if (r2 >= 4.0 * hbar * hbar) continue;
                const double r = std::sqrt(r2);
                nj.push_back(back[j]); nr.push_back(r);
                if (r < rmin) rmin = r;
            }
        }
        off[a + 1] = (int)nj.size();
        if (rmin < 1e299) { dnn_sum += rmin; dnn_cnt++; }
    }
    C.nngb_mean = n ? (double)nj.size() / (double)n : 0.0;
    if (!(C.nngb_mean > 1.0) || dnn_cnt == 0) { C.skipped = "no usable neighbour statistics"; return C; }
    // R/d from the neighbour count alone: NT = (4/3) pi R^3 / d^3.
    C.R_over_d = std::cbrt(3.0 * C.nngb_mean / (4.0 * PI));
    C.m_layers = (int)C.R_over_d;
    C.H_m = 0.0; for (int k = 1; k <= C.m_layers; ++k) C.H_m += 1.0 / k;
    const double dmean = dnn_sum / (double)dnn_cnt;   // mean NEAREST-neighbour distance

    // --- sweep a planar front along the subset's longest axis ---------------------
    double lo[3] = { 1e300, 1e300, 1e300 }, hi3[3] = { -1e300, -1e300, -1e300 };
    for (int a = 0; a < n; ++a) {
        const double p[3] = { S.x[idx[a]], S.y[idx[a]], S.z[idx[a]] };
        for (int d = 0; d < 3; ++d) { lo[d] = std::min(lo[d], p[d]); hi3[d] = std::max(hi3[d], p[d]); }
    }
    int ax = 0;
    for (int d = 1; d < 3; ++d) if (hi3[d] - lo[d] > hi3[ax] - lo[ax]) ax = d;
    auto coord = [&](int a) { const int i = idx[a];
                              return ax == 0 ? S.x[i] : (ax == 1 ? S.y[i] : S.z[i]); };
    const double span = hi3[ax] - lo[ax];
    if (!(span > 4.0 * dmean)) { C.skipped = "consumed species is too thin to sweep"; return C; }
    // One MEAN kernel diameter of seed. hmax (which the h cap of 3 code units can pin far
    // above the typical h) would eat most of a 1k star and leave nothing to measure on.
    double hsum = 0.0; for (int a = 0; a < n; ++a) hsum += S.h[idx[a]];
    const double margin = 2.0 * (hsum / (double)n);
    const double seed_edge = lo[ax] + margin;

    vector<char> conv(n, 0);
    vector<double> gap(n, BURN_GAP_NONE), tarr(n, -1.0);
    long long nconv = 0;
    for (int a = 0; a < n; ++a) if (coord(a) < seed_edge) { conv[a] = 1; tarr[a] = 0.0; nconv++; }
    if (nconv == 0 || nconv == n) { C.skipped = "planar seed degenerate"; return C; }
    const double dtc = 0.25 * dmean / v;      // the rule is dt-independent; this is only
                                              // the resolution of the recorded ignition times
    const long long maxstep = 400000;
    // A stall is NOT one quiet step: with dtc = d/(4v) the front ignites a layer only
    // every ~4 steps, so breaking on the first step with no ignition would stop the sweep
    // immediately (it did, and the calibration reported "too few gradients" instead).
    const long long stall_max = 2000;
    long long last_fire = 0;
    double t = 0.0;
    vector<char> fire(n, 0);
    for (long long st = 0; st < maxstep; ++st) {
        t += dtc;
        bool any = false;
        std::fill(fire.begin(), fire.end(), 0);
        for (int a = 0; a < n; ++a) {
            if (conv[a]) continue;
            double gmin = 1e300; bool have = false;
            for (int k = off[a]; k < off[a + 1]; ++k) {
                const int b = nj[k];
                if (!conv[b]) continue;
                // SAME expression as burn_step pass 1.
                const double reff = nr[k] + std::min(gap[b], 0.0);
                if (!have || reff < gmin) { gmin = reff; have = true; }
            }
            if (!have) continue;
            if (gmin < gap[a]) gap[a] = gmin;
            gap[a] -= dtc * v;
            if (gap[a] <= 0.0) { fire[a] = 1; any = true; }
        }
        for (int a = 0; a < n; ++a) if (fire[a]) {
            conv[a] = 1; nconv++;
            tarr[a] = t + gap[a] / v;         // sub-step exact: gap <= 0 is the over-run
        }
        if (any) last_fire = st;
        else if (st - last_fire > stall_max) break;
        if (nconv >= (long long)(0.98 * n)) break;
    }

    // --- local speed = 1/|grad t_arrival|, least squares over each particle's kernel
    vector<double> vr;
    vr.reserve(n);
    for (int a = 0; a < n; ++a) {
        if (tarr[a] <= 0.0) continue;                      // seed layer, or never reached
        if (coord(a) > hi3[ax] - margin) continue;         // far edge: no downstream neighbours
        double A[6] = { 0,0,0,0,0,0 }, b3[3] = { 0,0,0 };  // symmetric 3x3 as xx,xy,xz,yy,yz,zz
        int used = 0;
        const int ia = idx[a];
        for (int k = off[a]; k < off[a + 1]; ++k) {
            const int c = nj[k];
            if (tarr[c] < 0.0) continue;
            const int ic = idx[c];
            const double dx = S.x[ic] - S.x[ia], dy = S.y[ic] - S.y[ia], dz = S.z[ic] - S.z[ia];
            const double dtv = tarr[c] - tarr[a];
            A[0] += dx*dx; A[1] += dx*dy; A[2] += dx*dz;
            A[3] += dy*dy; A[4] += dy*dz; A[5] += dz*dz;
            b3[0] += dx*dtv; b3[1] += dy*dtv; b3[2] += dz*dtv;
            used++;
        }
        if (used < 6) continue;
        const double M[3][3] = { { A[0], A[1], A[2] }, { A[1], A[3], A[4] }, { A[2], A[4], A[5] } };
        const double det = M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])
                         - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
                         + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
        if (!(std::fabs(det) > 1e-30)) continue;
        const double inv[3][3] = {
            { (M[1][1]*M[2][2]-M[1][2]*M[2][1])/det, (M[0][2]*M[2][1]-M[0][1]*M[2][2])/det,
              (M[0][1]*M[1][2]-M[0][2]*M[1][1])/det },
            { (M[1][2]*M[2][0]-M[1][0]*M[2][2])/det, (M[0][0]*M[2][2]-M[0][2]*M[2][0])/det,
              (M[0][2]*M[1][0]-M[0][0]*M[1][2])/det },
            { (M[1][0]*M[2][1]-M[1][1]*M[2][0])/det, (M[0][1]*M[2][0]-M[0][0]*M[2][1])/det,
              (M[0][0]*M[1][1]-M[0][1]*M[1][0])/det } };
        double g[3] = { 0,0,0 };
        for (int r = 0; r < 3; ++r) for (int c2 = 0; c2 < 3; ++c2) g[r] += inv[r][c2] * b3[c2];
        const double gn = std::sqrt(g[0]*g[0] + g[1]*g[1] + g[2]*g[2]);
        if (!(gn > 0.0) || !std::isfinite(gn)) continue;
        vr.push_back(1.0 / (gn * v));    // delivered / prescribed for this particle
    }
    if (vr.size() < 50) { C.skipped = "too few particles with a usable arrival-time gradient";
                          return C; }
    std::sort(vr.begin(), vr.end());
    C.n_grad = (long long)vr.size();
    C.ratio     = vr[vr.size() / 2];
    C.ratio_p10 = vr[(size_t)(0.10 * vr.size())];
    C.ratio_p90 = vr[(size_t)(0.90 * vr.size())];
    C.ok = true;
    return C;
}

// -------------------------------------------------------------- dt (SPEC Sec.11)
static double compute_dt(const Sim& S) {
    double dt = 0.5; // absolute cap
    double rg = S.rg();
    for (int i = 0; i < S.N; ++i) {
        double sig;
        if (S.visc_td) // per-particle alpha_i, beta_i = 2 alpha_i (SPEC Sec. 19)
            sig = S.cs[i] + 0.6 * (S.alphap[i] * S.cs[i] + 2.0 * S.alphap[i] * S.mumax[i]);
        else
            sig = S.cs[i] + 0.6 * (S.alpha * S.cs[i] + S.beta * S.mumax[i]);
        dt = std::min(dt, 0.3 * S.h[i] / std::max(sig, 1e-3));
        double am = std::sqrt(S.ax[i] * S.ax[i] + S.ay[i] * S.ay[i] + S.az[i] * S.az[i]);
        if (am > 1e-30) dt = std::min(dt, 0.25 * std::sqrt(S.h[i] / am));
        if (S.hasBH) {
            double sx = S.x[i] - S.bx, sy = S.y[i] - S.by, sz = S.z[i] - S.bz;
            double s = std::sqrt(sx * sx + sy * sy + sz * sz);
            double v = std::sqrt(S.vx[i] * S.vx[i] + S.vy[i] * S.vy[i] + S.vz[i] * S.vz[i]);
            dt = std::min(dt, 0.2 * std::max(s - rg, 1e-9) / (v + 1.0));
        }
    }
    return dt;
}

// ---------------------------------------------------------------- kick / drift
static void kick(Sim& S, double hdt) {
    for (int i = 0; i < S.N; ++i) {
        S.vx[i] += hdt * S.ax[i]; S.vy[i] += hdt * S.ay[i]; S.vz[i] += hdt * S.az[i];
    }
    if (S.hasBH) { S.bvx += hdt * S.bax; S.bvy += hdt * S.bay; S.bvz += hdt * S.baz; }
    if (S.thermal) { // u kicked with the same half-step pattern as v (SPEC Sec. 17)
        for (int i = 0; i < S.N; ++i) {
            S.u[i] += hdt * S.dudt[i];
            if (S.u[i] < 0.0) { S.E_uclamp -= S.m[i] * S.u[i]; S.u[i] = 0.0; S.n_uclamp++; } // guard negative overshoot; record injected energy
        }
        S.n_ukick += S.N;
    }
}
static void drift(Sim& S, double dt) {
    for (int i = 0; i < S.N; ++i) {
        S.x[i] += dt * S.vx[i]; S.y[i] += dt * S.vy[i]; S.z[i] += dt * S.vz[i];
    }
    if (S.hasBH) { S.bx += dt * S.bvx; S.by += dt * S.bvy; S.bz += dt * S.bvz; }
}

// -------------------------------------------------------------------- accretion
static void compact(Sim& S, const vector<char>& dead) {
    int k = 0;
    for (int i = 0; i < S.N; ++i) {
        if (dead[i]) continue;
        if (k != i) {
            S.id[k] = S.id[i];
            S.x[k] = S.x[i]; S.y[k] = S.y[i]; S.z[k] = S.z[i];
            S.vx[k] = S.vx[i]; S.vy[k] = S.vy[i]; S.vz[k] = S.vz[i];
            S.m[k] = S.m[i]; S.h[k] = S.h[i]; S.rho[k] = S.rho[i];
            S.P[k] = S.P[i]; S.cs[k] = S.cs[i];
            S.ax[k] = S.ax[i]; S.ay[k] = S.ay[i]; S.az[k] = S.az[i];
            S.mumax[k] = S.mumax[i]; S.phis[k] = S.phis[i];
            S.phisoft[k] = S.phisoft[i];   // Sec. 3 fix #1 (recomputed next force pass)
            S.u[k] = S.u[i]; S.uth[k] = S.uth[i]; S.dudt[k] = S.dudt[i];
            S.alphap[k] = S.alphap[i]; S.divv[k] = S.divv[i];
            S.curlv[k] = S.curlv[i]; S.fbals[k] = S.fbals[i];
            S.spec[k] = S.spec[i]; S.star[k] = S.star[i];
            S.bgap[k] = S.bgap[i];     // ROADMAP #7b front state (residual gap)
            S.mB[k] = S.mB[i];         // SPEC Sec. 25 baryon invariant
        }
        k++;
    }
    S.N = k;
    S.id.resize(k);
    S.x.resize(k); S.y.resize(k); S.z.resize(k);
    S.vx.resize(k); S.vy.resize(k); S.vz.resize(k);
    S.m.resize(k); S.h.resize(k); S.rho.resize(k); S.P.resize(k); S.cs.resize(k);
    S.ax.resize(k); S.ay.resize(k); S.az.resize(k); S.mumax.resize(k); S.phis.resize(k);
    S.phisoft.resize(k);   // Sec. 3 fix #1
    S.u.resize(k); S.uth.resize(k); S.dudt.resize(k);
    S.alphap.resize(k); S.divv.resize(k); S.curlv.resize(k); S.fbals.resize(k);
    S.spec.resize(k); S.star.resize(k); S.bgap.resize(k);
    S.mB.resize(k);
    // Post-condition. compact() hand-copies and hand-resizes 27 per-particle
    // arrays in two separate blocks; omitting a new one from either is silent
    // (stale tags => wrong EOS per particle, or a length mismatch the force
    // pass would index past). Assert rather than trust the edit.
    CHECK((int)S.spec.size() == k && (int)S.star.size() == k &&
          (int)S.m.size() == k && (int)S.u.size() == k && (int)S.h.size() == k &&
          (int)S.bgap.size() == k && (int)S.mB.size() == k &&
          (int)S.phisoft.size() == k,
          "compact: array lengths disagree after compaction (N=%d, spec=%d, star=%d, "
          "m=%d, u=%d, h=%d, bgap=%d, mB=%d, phisoft=%d)", k, (int)S.spec.size(),
          (int)S.star.size(), (int)S.m.size(), (int)S.u.size(), (int)S.h.size(),
          (int)S.bgap.size(), (int)S.mB.size(), (int)S.phisoft.size());
}

static int accrete(Sim& S) { // returns number absorbed
    if (!S.hasBH || !S.do_acc || S.N == 0) return 0;
    double racc = S.racc();
    vector<char> dead(S.N, 0);
    int nab = 0;
    for (int i = 0; i < S.N; ++i) {
        double sx = S.x[i] - S.bx, sy = S.y[i] - S.by, sz = S.z[i] - S.bz;
        double s = std::sqrt(sx * sx + sy * sy + sz * sz);
        if (s <= racc) {
            double mi = S.m[i];
            double dJ = mi * (sx * S.vy[i] - sy * S.vx[i]); // [m (r - r_BH) x v]_z
            S.Sz += dJ;
            S.Eint_acc += mi * S.u[i]; // SPEC Sec. 17 bookkeeping (u=0 in cold mode)
            // Sec. 3 fix #3 (2026-07-29, docs/NEWTONIAN_MASS_LEDGER.md): energy
            // receipts for the removed particle, previously unbooked (only m*u was).
            // Kinetic: exact at removal. Binding: 0.5 m phis[i] with the LAST
            // COMPUTED phis — a FIRST-ORDER receipt, for two stated reasons: phis
            // is one force pass stale (accrete runs after drift, before forces),
            // and the surviving partners' half-shares of the removed pair energies
            // are not deducted from the fluid ledger. Both are POSITIVE magnitudes;
            // the potential energy removed from the fluid is MINUS Egrav_acc.
            // Surfaced as appended diag columns E_kin_acc / E_grav_acc + run_info.
            S.Ekin_acc += 0.5 * mi * (S.vx[i] * S.vx[i] + S.vy[i] * S.vy[i] + S.vz[i] * S.vz[i]);
            S.Egrav_acc += 0.5 * mi * S.phis[i];
            if (S.nbal) S.MB_acc += S.mB[i];  // SPEC Sec. 25: baryons leave with the particle
            double Mn = S.MBH + mi;
            S.bvx = (S.MBH * S.bvx + mi * S.vx[i]) / Mn;
            S.bvy = (S.MBH * S.bvy + mi * S.vy[i]) / Mn;
            S.bvz = (S.MBH * S.bvz + mi * S.vz[i]) / Mn;
            S.MBH = Mn;
            S.Mfl -= mi;
            racc = S.racc(); // r_g, r_acc grow with M_BH
            if (S.facc) fprintf(S.facc, "%.12g,%d,%.12g,%.12g,%.12g\n", S.t, S.id[i], mi, s, dJ);
            dead[i] = 1; nab++;
        }
    }
    if (nab) {
        compact(S, dead);   // NOTE: preserves ids (Sec. 3 fix #4 relies on this)
        // tolerance 1e-10: incremental Mfl-=mi / MBH+=mi drift measured ~4e-12*Mtot0
        // at N~17k and grows ~linearly with absorption count; 1e-12 left <2x margin.
        CHECK(std::fabs(S.Mfl + S.MBH - S.Mtot0) < 1e-10 * S.Mtot0,
              "mass bookkeeping violated: Mfl+MBH=%.17g vs Mtot0=%.17g", S.Mfl + S.MBH, S.Mtot0);
        // SPEC Sec. 25 (T25-b), mirroring the mass CHECK one line up. Tighter than
        // it (1e-12 vs 1e-10) because nothing here is incremental on the fluid side:
        // sum_alive is a fresh sum over a constant array, so the only error is the
        // running MB_acc accumulation.
        // MB0 > 0 also means "the ledger has been baselined". Merge mode calls
        // accrete() once BEFORE the density pass that sets the invariant (reachable
        // only with a tiny --sep-mult); those particles predate the ledger and sit
        // outside it, the same caveat SPEC Sec. 17 already records for E_int_accreted.
        if (S.nbal && S.MB0 > 0.0) {
            double mb = 0.0;
            for (int i = 0; i < S.N; ++i) mb += S.mB[i];
            CHECK(std::fabs(mb + S.MB_acc - S.MB0) <= 1e-12 * std::max(S.MB0, 1e-300),
                  "baryon bookkeeping violated: sum_alive(mB)+MB_acc=%.17g vs MB0=%.17g "
                  "(rel %.3e). Baryon number is conserved exactly under accretion — the "
                  "particle's baryons move to the BH, they do not disappear (SPEC Sec. 25).",
                  mb + S.MB_acc, S.MB0,
                  std::fabs(mb + S.MB_acc - S.MB0) / std::max(S.MB0, 1e-300));
        }
        if (S.facc) fflush(S.facc);
    }
    return nab;
}

// ---- Sec. 3 fix #4 (2026-07-29, docs/NEWTONIAN_MASS_LEDGER.md): run-end m/mB audit
// Turns "m and mB are conserved by construction" into "audited that nothing wrote
// them" (the XCFC lesson: two of that code's own diagnostics were broken while
// reporting success). For every SURVIVING particle, matched by id against the t=0
// baseline captured in S.id0/m0_audit/mB0_audit (compact() preserves ids), m and mB
// must be BIT-identical to their t=0 copies. memcmp, not ==: a 0.0 -> -0.0 flip or
// a NaN must FAIL the audit, not slip through IEEE equality. A surviving id absent
// from the baseline is also a failure (a particle appeared from nowhere).
// Returns pass/fail so the caller can print + write the run_info receipt FIRST and
// only then CHECK(pass, ...) — the failure then aborts loudly, repo style, with the
// receipts already on disk.
static bool audit_m_mB_bitwise(const Sim& S, long long* n_checked, int* first_bad_id) {
    *n_checked = 0; *first_bad_id = -1;
    if (S.id0.empty()) return true;  // no baseline captured (modes without the audit)
    vector<std::pair<int, int>> ix(S.id0.size());
    for (size_t k = 0; k < S.id0.size(); ++k) ix[k] = { S.id0[k], (int)k };
    std::sort(ix.begin(), ix.end());
    bool pass = true;
    for (int i = 0; i < S.N; ++i) {
        auto it = std::lower_bound(ix.begin(), ix.end(), std::pair<int, int>{ S.id[i], -1 });
        if (it == ix.end() || it->first != S.id[i]) {
            pass = false; if (*first_bad_id < 0) *first_bad_id = S.id[i];
            continue;
        }
        const int k = it->second;
        (*n_checked)++;
        if (memcmp(&S.m[i], &S.m0_audit[k], sizeof(double)) != 0 ||
            memcmp(&S.mB[i], &S.mB0_audit[k], sizeof(double)) != 0) {
            pass = false; if (*first_bad_id < 0) *first_bad_id = S.id[i];
        }
    }
    return pass;
}

// ----------------------------------------------------------------- snapshot IO
static void write_snapshot(const string& path, const Sim& S) {
    FILE* f = fopen(path.c_str(), "wb");
    CHECK(f, "cannot open snapshot %s", path.c_str());
    fwrite("SPHQ", 1, 4, f);
    // v3 = v2 + float64 u[N] after h[N] (SPEC Sec. 17).
    // v4 = v3 + an 8-byte header extension + uint8 spec[N] + uint8 star[N], for
    // binary mode. The gate is nstar > 1 OR mixeos, not mixeos alone: a QS-QS or
    // NS-NS binary has ONE material and TWO stars, and gating on mixeos would
    // silently drop the star labelling in exactly that case. v4 ALWAYS carries u,
    // so there is one v4 layout and one size formula.
    //
    // v5 = v4 + float64 m_n in the header extension + float64 mB[N] at the very end
    // (SPEC Sec. 25). Written ONLY when the baryon ledger is live, which is exactly
    // why every pre-existing configuration still emits the byte-identical v2/v3/v4
    // file it always did. Like v4 it ALWAYS carries u, spec and star, so there is one
    // v5 layout and one size formula. mB is CONSTANT in time, so a reader that wants
    // it for a whole run needs only the t=0 file and the `id` column to join on — the
    // per-snapshot copy is convenience, not information.
    int32_t ver = S.nbal ? 5 : ((S.nstar > 1 || S.mixeos) ? 4 : (S.thermal ? 3 : 2));
    fwrite(&ver, 4, 1, f);
    double td = S.t; fwrite(&td, 8, 1, f);
    double mb = S.MBH; fwrite(&mb, 8, 1, f);
    double bp[3] = { S.bx, S.by, S.bz }; fwrite(bp, 8, 3, f);
    double bv[3] = { S.bvx, S.bvy, S.bvz }; fwrite(bv, 8, 3, f);
    double sz = S.Sz; fwrite(&sz, 8, 1, f);
    int32_t N = S.N; fwrite(&N, 4, 1, f);
    if (ver >= 4) {
        int32_t ns = S.nstar; fwrite(&ns, 4, 1, f);
        // bit 3 (value 8) = the baryon ledger is live. Redundant with ver == 5 today;
        // written so a reader can branch on capability rather than on a version number.
        int32_t flags = (S.hasBH ? 1 : 0) | (S.thermal ? 2 : 0) | (S.mixeos ? 4 : 0)
                      | (S.nbal ? 8 : 0);
        fwrite(&flags, 4, 1, f);
    }
    if (ver >= 5) { double mn = S.nb_mn; fwrite(&mn, 8, 1, f); }
    if (N > 0) {
        fwrite(S.id.data(), 4, N, f);
        fwrite(S.x.data(), 8, N, f); fwrite(S.y.data(), 8, N, f); fwrite(S.z.data(), 8, N, f);
        fwrite(S.vx.data(), 8, N, f); fwrite(S.vy.data(), 8, N, f); fwrite(S.vz.data(), 8, N, f);
        fwrite(S.m.data(), 8, N, f); fwrite(S.rho.data(), 8, N, f); fwrite(S.h.data(), 8, N, f);
        if (S.thermal || ver >= 4) fwrite(S.u.data(), 8, N, f);
        if (ver >= 4) {
            fwrite(S.spec.data(), 1, N, f);
            fwrite(S.star.data(), 1, N, f);
        }
        if (ver >= 5) fwrite(S.mB.data(), 8, N, f);
    }
    fclose(f);
}

static bool read_snapshot(const string& path, Sim& S) {
    std::error_code fec;
    uintmax_t fsz = std::filesystem::file_size(path, fec);
    if (fec) return false;
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return false;
    char magic[4]; if (fread(magic, 1, 4, f) != 4 || memcmp(magic, "SPHQ", 4)) { fclose(f); return false; }
    int32_t ver = 0;
    // Every older version is still accepted, unchanged: v2 (cold), v3 (+u), v4
    // (+spec/star), v5 (+m_n in the header and mB[N] at the end, SPEC Sec. 25).
    if (fread(&ver, 4, 1, f) != 1 || ver < 2 || ver > 5) { fclose(f); return false; }
    double hd[9]; // t, M_BH, bh_pos[3], bh_vel[3], S_z
    if (fread(hd, 8, 9, f) != 9) { fclose(f); return false; }
    int32_t N = -1;
    if (fread(&N, 4, 1, f) != 1 || N < 0 || N > 100000000) { fclose(f); return false; }
    // exact payload check: header 84 bytes + per particle 4 id + 9*8 doubles (v2)
    // or + 10*8 doubles (v3, trailing u[N])
    // v2: 76 B/particle. v3: +u = 84. v4: +u +spec +star = 86, and the header
    // carries an 8-byte extension, so 92 + 86 N.
    // v5: +8 B of header (m_n) and +8 B/particle (mB), i.e. 100 + 94 N.
    uintmax_t perpart = (ver >= 5) ? 94 : ((ver == 4) ? 86 : ((ver == 3) ? 84 : 76));
    uintmax_t hdr = (ver >= 5) ? 100 : ((ver == 4) ? 92 : 84);
    if (fsz != hdr + perpart * (uintmax_t)N) { fclose(f); return false; }
    int32_t v4_nstar = 1, v4_flags = 0;
    double v5_mn = MN_MEV_DEFAULT;
    if (ver >= 4) {
        if (fread(&v4_nstar, 4, 1, f) != 1 || fread(&v4_flags, 4, 1, f) != 1) { fclose(f); return false; }
        if (v4_nstar < 1 || v4_nstar > 2) { fclose(f); return false; }
    }
    if (ver >= 5) {
        if (fread(&v5_mn, 8, 1, f) != 1) { fclose(f); return false; }
        if (!(v5_mn > 0.0) || !std::isfinite(v5_mn)) { fclose(f); return false; }
    }
    S.t = hd[0]; S.MBH = hd[1];
    S.bx = hd[2]; S.by = hd[3]; S.bz = hd[4];
    S.bvx = hd[5]; S.bvy = hd[6]; S.bvz = hd[7];
    S.Sz = hd[8];
    S.N = N;
    S.id.resize(N);
    S.x.resize(N); S.y.resize(N); S.z.resize(N);
    S.vx.resize(N); S.vy.resize(N); S.vz.resize(N);
    S.m.resize(N); S.rho.resize(N); S.h.resize(N);
    // Always sized, for every version: compact() copies them unconditionally and
    // the force pass CHECKs their length when mixeos. v2/v3 have one species and
    // one star, so zeros are the correct content, not a placeholder.
    S.spec.assign(N, 0); S.star.assign(N, 0);
    // ROADMAP #7b: sized for every version and every mode, for the same reason as
    // spec/star — compact() copies it unconditionally. BURN_GAP_NONE means "the front
    // has not reached this particle", which is the correct content outside a burning run.
    S.bgap.assign(N, BURN_GAP_NONE);
    // SPEC Sec. 25: sized for every version and every mode, again so compact() can
    // copy it unconditionally. Zeros mean "no invariant stored"; S.nbal below is what
    // says whether the contents are meaningful, and it is set only for v5.
    S.mB.assign(N, 0.0);
    S.nbal = false; S.nb_source = 0; S.nb_mn = v5_mn;
    S.nstar = v4_nstar; S.snap_ver = ver;
    bool ok = true;
    if (N > 0) {
        ok = ok && fread(S.id.data(), 4, N, f) == (size_t)N;
        ok = ok && fread(S.x.data(), 8, N, f) == (size_t)N;
        ok = ok && fread(S.y.data(), 8, N, f) == (size_t)N;
        ok = ok && fread(S.z.data(), 8, N, f) == (size_t)N;
        ok = ok && fread(S.vx.data(), 8, N, f) == (size_t)N;
        ok = ok && fread(S.vy.data(), 8, N, f) == (size_t)N;
        ok = ok && fread(S.vz.data(), 8, N, f) == (size_t)N;
        ok = ok && fread(S.m.data(), 8, N, f) == (size_t)N;
        ok = ok && fread(S.rho.data(), 8, N, f) == (size_t)N;
        ok = ok && fread(S.h.data(), 8, N, f) == (size_t)N;
    }
    S.u.assign(N, 0.0);
    if (ok && ver >= 3 && N > 0) ok = fread(S.u.data(), 8, N, f) == (size_t)N;
    if (ok && ver >= 4 && N > 0) {
        ok = ok && fread(S.spec.data(), 1, N, f) == (size_t)N;
        ok = ok && fread(S.star.data(), 1, N, f) == (size_t)N;
        // The tags index a two-element table; anything else would index out of
        // bounds in the force pass, so refuse the file rather than trust it.
        for (int i = 0; ok && i < N; ++i)
            if (S.spec[i] > 1 || S.star[i] > 1) ok = false;
    }
    if (ok && ver >= 5) {
        if (N > 0) ok = fread(S.mB.data(), 8, N, f) == (size_t)N;
        // A non-finite or negative baryon weight would poison every sum downstream
        // and, being a constant array, would never be caught by a conservation test.
        for (int i = 0; ok && i < N; ++i)
            if (!(S.mB[i] >= 0.0) || !std::isfinite(S.mB[i])) ok = false;
        if (ok) { S.nbal = true; S.nb_source = 1; }
    }
    fclose(f);
    if (!ok) return false;
    S.P.assign(N, 0); S.cs.assign(N, 0);
    S.ax.assign(N, 0); S.ay.assign(N, 0); S.az.assign(N, 0);
    S.mumax.assign(N, 0); S.phis.assign(N, 0); S.ncnt.assign(N, 0);
    S.phisoft.assign(N, 0);   // Sec. 3 fix #1: sized wherever phis is sized
    S.uth.assign(N, 0); S.dudt.assign(N, 0);
    S.alphap.assign(N, 0); S.divv.assign(N, 0); S.curlv.assign(N, 0); S.fbals.assign(N, 0);
    return true;
}

// ----------------------------------------------------------- trivial JSON read
static double json_num(const string& txt, const char* key, double def) {
    string pat = string("\"") + key + "\"";
    size_t p = txt.find(pat);
    if (p == string::npos) return def;
    p = txt.find(':', p);
    if (p == string::npos) return def;
    return strtod(txt.c_str() + p + 1, nullptr);
}
static string read_file(const string& path) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return "";
    string s; char buf[4096]; size_t n;
    while ((n = fread(buf, 1, sizeof buf, f)) > 0) s.append(buf, n);
    fclose(f);
    return s;
}

// -------------------------------------------------------------------- presets
struct StarPreset { char name; double rho0, M, Rkm; };
static const StarPreset STAR_PRESETS[] = {
    { 'A', 1.18494e-3, 1.5, 9.0 },
    { 'B', 6.66467e-4, 2.0, 12.0 },
    { 'C', 4.26500e-4, 2.5, 15.0 },
};
struct RunPreset { const char* name; char star; double MSS, MBH, ri, trad, tf; bool poly; };
static const RunPreset RUN_PRESETS[] = {
    { "A50", 'A', 1.5, 3.0,    21.3324, 46.208,  82.204,  false },
    { "A30", 'A', 1.5, 5.0,    30.4749, 70.186,  107.826, false },
    { "B50", 'B', 2.0, 4.0,    28.4432, 61.679,  109.776, false },
    { "B30", 'B', 2.0, 6.6667, 40.6332, 93.655,  143.905, false },
    { "C50", 'C', 2.5, 5.0,    35.5540, 77.150,  137.143, false },
    { "C30", 'C', 2.5, 8.3333, 50.7915, 117.146, 179.941, false },
    { "NS30", 'B', 1.4, 4.6667, 40.6332, 120.0,  400.0,   true  },
    // Pseudo-preset that supplies NOTHING. For a run whose masses, mass ratio, EOS
    // and geometry are all chosen explicitly, a Table-1 preset is a label rather
    // than a description, and overriding its every field one flag at a time invites
    // exactly the mistake of forgetting one. Every value here is zero and mode_merge
    // demands the corresponding flag instead. (Minimal form of the run-config idea
    // in ROADMAP #11b; a real config file would supersede it.)
    { "custom", 'B', 0.0, 0.0, 0.0, 0.0, 0.0, true },
};

// ---------------------------------------------------------------- CLI helpers
static const char* argval(int argc, char** argv, const char* key, const char* def) {
    for (int i = 0; i < argc - 1; ++i) if (!strcmp(argv[i], key)) return argv[i + 1];
    return def;
}
static bool arghas(int argc, char** argv, const char* key) {
    for (int i = 0; i < argc; ++i) if (!strcmp(argv[i], key)) return true;
    return false;
}

// ================================================================== star mode
static int mode_star(int argc, char** argv) {
    const char* preset = argval(argc, argv, "--preset", "A");
    int Ntarget = atoi(argval(argc, argv, "--n", "17256"));
    const char* eoss = argval(argc, argv, "--eos", "quark");
    const char* ppname = argval(argc, argv, "--pp", "SLy");
    const char* qmname = argval(argc, argv, "--qm", "ABPR");
    double gamma = atof(argval(argc, argv, "--gamma", "3"));
    double Mreq = atof(argval(argc, argv, "--M", "1.4"));
    double Rkm = atof(argval(argc, argv, "--Rkm", "12"));
    const char* out = argval(argc, argv, "--out", nullptr);
    bool tovmatch = arghas(argc, argv, "--tov-match");           // SPEC Sec. 18
    // Opt out of the Witten gate on kind 3 (see the gate itself for what it protects).
    bool allow_unstable_sqm = arghas(argc, argv, "--allow-unstable-sqm");
    // ROADMAP #6: TOV-effective monopole correction during relaxation (opt-in).
    bool tovpot = arghas(argc, argv, "--tov-pot");
    const char* rho0cgs_s = argval(argc, argv, "--rho0-cgs", nullptr);
    // SPEC Sec. 25: build the per-particle baryon invariant and store it in the star
    // file (which then becomes snapshot v5). OPT-IN, so every star file built without
    // it is byte-for-byte the file this code has always written.
    const bool baryons = arghas(argc, argv, "--baryons");
    const double nb_mn = atof(argval(argc, argv, "--burn-mN", "939.56542052"));
    CHECK(nb_mn > 0.0 && std::isfinite(nb_mn),
          "--burn-mN must be a positive mass per baryon in MeV (got %g)", nb_mn);
    int nthreads = atoi(argval(argc, argv, "--threads", "0"));
#ifdef _OPENMP
    if (nthreads > 0) omp_set_num_threads(nthreads);
#endif
    CHECK(out, "star: --out <file> is required");
    CHECK(!strcmp(eoss, "quark") || !strcmp(eoss, "poly") || !strcmp(eoss, "pp") ||
          !strcmp(eoss, "qm"),
          "--eos must be quark|poly|pp|qm (got '%s')", eoss);
    CHECK(!(tovmatch && !strcmp(eoss, "poly")),
          "--tov-match is not applicable to --eos poly: the polytrope radius is already "
          "a free input — pass the TOV radius directly via --Rkm");

    // Report EVERY flag the selected EOS does not consume, not just --preset.
    // Silently ignoring --Rkm or --rho0-cgs on a pp run is how someone ends up
    // believing they built a 12 km star when the EOS decided the radius.
    {
        // --allow-unstable-sqm gates kind 3 only (the Witten gate), so it is dead
        // weight on every other EOS and must say so rather than look effective.
        // The four kind-3 parameter flags belong here too. They were missing, so
        // `--eos quark --B14 140` printed NO note and quietly built the PRESET bag star
        // — the exact silent-wrong-EOS failure this whole block exists to prevent, and a
        // plausible thing to type since kind 0 is also a bag model.
        static const char* UN_QUARK[] = { "--gamma", "--Rkm", "--pp", "--qm",
                                          "--allow-unstable-sqm",
                                          "--B14", "--a4", "--gap", "--ms" };
        static const char* UN_POLY[]  = { "--rho0-cgs", "--pp", "--qm", "--preset",
                                          "--allow-unstable-sqm",
                                          "--B14", "--a4", "--gap", "--ms" };
        static const char* UN_PP[]    = { "--gamma", "--Rkm", "--rho0-cgs", "--qm", "--preset",
                                          "--allow-unstable-sqm",
                                          "--B14", "--a4", "--gap", "--ms" };
        static const char* UN_QM[]    = { "--gamma", "--Rkm", "--rho0-cgs", "--pp", "--preset" };
        const char** un = UN_QUARK; int nun = 9;
        if (!strcmp(eoss, "poly")) { un = UN_POLY; nun = 9; }
        else if (!strcmp(eoss, "pp")) { un = UN_PP; nun = 10; }
        else if (!strcmp(eoss, "qm")) { un = UN_QM; nun = 5; }
        for (int k = 0; k < nun; ++k)
            if (arghas(argc, argv, un[k]))
                printf("[star] NOTE: %s is not used by --eos %s and is ignored\n", un[k], eoss);
        // --burn-mN only bites through the baryon ledger here (it is the m_B of the
        // rest-mass kinds and the unit of the count, SPEC Sec. 25), so without
        // --baryons it is accepted and does nothing. Say so rather than swallow it.
        if (arghas(argc, argv, "--burn-mN") && !baryons)
            printf("[star] NOTE: --burn-mN is ignored without --baryons — it is the mass per "
                   "baryon of the baryon ledger (SPEC Sec. 25), which is off by default\n");
    }
    const StarPreset* sp = nullptr;
    for (auto& s : STAR_PRESETS) if (s.name == preset[0]) sp = &s;
    CHECK(sp, "unknown star preset '%s' (A|B|C)", preset);

    EOS eos;
    Profile prof;
    double Mtarget, Rnom_km;
    // TOV-match metadata (SPEC Sec. 18; quark only)
    double rho0_phys = 0, rho0_eff = 0, R_tov = 0, M_tov = 0, thetac_tov = 0;
    // SPEC Sec. 25.7 — the ABSOLUTE-SCALE correction on every baryon number a
    // TOV-matched star reports. --tov-match matches sum(m_i) to the TOV
    // GRAVITATIONAL mass, so the Newtonian star this code evolves carries
    // M_grav worth of rest mass where the star it imitates carries M_B_tov,
    // larger by the gravitational binding energy. MB_tov is the modelled
    // object's baryon mass, computed on the PHYSICAL EOS with the proper
    // volume element; 0 means "not computed for this path".
    double MB_tov = 0, Mgrav_tov = 0;
    const PPPreset* pp_used = nullptr;   // set for --eos pp, for the sidecar
    const QMPreset* qm_used = nullptr;   // set for --eos qm
    // The EFFECTIVE parameters actually used to build eos. For a TOV-matched qm
    // star B is scaled, so this is what merge must rebuild from — storing the
    // published value instead would silently run a different EOS.
    double qm_B14e = 0, qm_a4e = 0, qm_gape = 0, qm_mse = 0, qm_Bscale = 1.0;
    double pp_lambda = 1.0;              // pp TOV-match scale (1 = published EOS)
    if (!strcmp(eoss, "quark")) {
        eos.kind = 0;
        // explicit params (SPEC Sec. 18): --rho0-cgs overrides the preset surface
        // density; --M (when given) overrides the preset mass.
        rho0_phys = rho0cgs_s ? atof(rho0cgs_s) / RHOU_CGS : sp->rho0;
        CHECK(rho0_phys > 0, "--rho0-cgs must be a positive density in g/cc");
        Mtarget = arghas(argc, argv, "--M") ? Mreq : sp->M;
        Rnom_km = sp->Rkm;
        if (tovmatch) {
            double epsc;
            tov_solve(rho0_phys, Mtarget, epsc, R_tov, M_tov);
            printf("[star] TOV(rho0_phys=%.6g): eps_c=%.8g (theta_c=%.5f)  M_grav=%.8g  R_TOV=%.6g code = %.6g km\n",
                   rho0_phys, epsc, epsc / rho0_phys, M_tov, R_tov, code2km(R_tov));
            rho0_eff = newtonian_refit(rho0_phys, Mtarget, R_tov, thetac_tov);
            // verify the refit Newtonian model reproduces (M_target, R_TOV) < 0.1%
            Profile chk = integrate_quark(rho0_eff, thetac_tov * rho0_eff, 1000000);
            printf("[star] Newtonian refit: theta_c=%.6f  rho0_eff=%.8g (rho0_eff/rho0_phys=%.5f)\n",
                   thetac_tov, rho0_eff, rho0_eff / rho0_phys);
            printf("[star]   refit check: M=%.8g (target %.8g, err %.2e)  R=%.6g (R_TOV %.6g, err %.2e)\n",
                   chk.M, Mtarget, std::fabs(chk.M - Mtarget) / Mtarget,
                   chk.R, R_tov, std::fabs(chk.R - R_tov) / R_tov);
            CHECK(std::fabs(chk.M - Mtarget) / Mtarget < 1e-3 &&
                  std::fabs(chk.R - R_tov) / R_tov < 1e-3,
                  "tov-match refit failed <0.1%% reproduction of (M_target, R_TOV)");
            eos.rho0 = rho0_eff;
            Rnom_km = code2km(R_tov); // relaxation timescale + sidecar nominal radius
        } else {
            eos.rho0 = rho0_phys;
        }
        printf("[star] quark EOS: rho0=%.6g  M_target=%.4g Msun  (preset %c%s)\n",
               eos.rho0, Mtarget, sp->name, tovmatch ? ", TOV-matched" : "");
        prof = solve_quark(eos.rho0, Mtarget);
        printf("[star] ODE model: rho_c=%.8g  theta_c=%.6f  R=%.6g code = %.5g km  M=%.8g\n",
               prof.rhoc, prof.rhoc / eos.rho0, prof.R, code2km(prof.R), prof.M);
    } else if (!strcmp(eoss, "qm")) {
        const QMPreset* q = qm_find(qmname);
        CHECK(q, "unknown --qm preset '%s' (ABPR|free|cfl90|ms150)", qmname);
        double B14 = arghas(argc, argv, "--B14") ? atof(argval(argc, argv, "--B14", "0")) : q->B14;
        double a4  = arghas(argc, argv, "--a4")  ? atof(argval(argc, argv, "--a4",  "0")) : q->a4;
        double Dl  = arghas(argc, argv, "--gap") ? atof(argval(argc, argv, "--gap", "0")) : q->Delta;
        double ms  = arghas(argc, argv, "--ms")  ? atof(argval(argc, argv, "--ms",  "0")) : q->ms;
        qm_build(eos, B14, a4, Dl, ms);
        qm_used = q; qm_B14e = B14; qm_a4e = a4; qm_gape = Dl; qm_mse = ms;
        Mtarget = Mreq;
        const double a2v = ms * ms - 4.0 * Dl * Dl;
        const double nb_s = eos.nB_fm3(eos.alRho0 * 1.0000001);
        const double EA = eos.alRho0 * AL_RHO_TO_MEV / std::max(nb_s, 1e-300);
        printf("[star] interacting quark matter '%s': B^(1/4)=%.4g MeV  a4=%.4g  "
               "Delta=%.4g MeV  m_s=%.4g MeV\n", q->name, B14, a4, Dl, ms);
        printf("[star]   a2 = m_s^2-4Delta^2 = %.6g MeV^2%s\n", a2v,
               a2v < 0 ? " (negative: lowers the effective bag, favours quark stars)" : "");
        printf("[star]   surface: mu = %.4g MeV, eps = %.6g code = %.5g g/cc, "
               "n_B = %.6g fm^-3\n", eos.alMuS, eos.alRho0, eos.alRho0 * RHOU_CGS, nb_s);
        printf("[star]   E/A (as specified%s) = %.4g MeV %s\n",
               tovmatch ? ", before TOV matching" : "", EA,
               EA < 930.0 ? "< 930 (Fe-56): SQM absolutely stable, Witten satisfied"
                          : ">= 930 (Fe-56): SQM NOT absolutely stable for these parameters");
        double rhoc = 0;
        if (tovmatch) {
            // TOV on the PHYSICAL parameters, then refit by scaling the bag
            // constant — the kind-3 analogue of kind 0's rho0 -> rho0_eff. Same
            // compromise, same caveat: the refit star is a matching device and is
            // no longer the published parameter set (SPEC Sec. 18, 20b).
            EOS phys; qm_build(phys, B14, a4, Dl, ms);
            double rc_tov = 0, Mmax_tov = 0, rc_max = 0;
            tov_solve_gen(phys, Mtarget, phys.alRho0 * (1.0 + 1e-9),
                          phys.alRho0 * (1.0 + 1e-6), rc_tov, R_tov, M_tov, Mmax_tov, rc_max);
            printf("[star] TOV(physical): rho_c=%.6g code = %.5g g/cc  M_grav=%.8g  "
                   "R_TOV=%.6g code = %.6g km\n",
                   rc_tov, rc_tov * RHOU_CGS, M_tov, R_tov, code2km(R_tov));
            printf("[star]   TOV M_max = %.6g Msun at rho_c = %.5g g/cc\n",
                   Mmax_tov, rc_max * RHOU_CGS);
            // SPEC Sec. 25.7, as for the pp branch. For a quark star the code
            // density is an ENERGY density, so the proper-volume REST-mass
            // integral is not a baryon count; Profile::MB weights by n_B and is.
            {
                Profile tvp; double Rg = 0, Mg = 0;
                tov_integrate_gen(phys, rc_tov, phys.alRho0 * (1.0 + 1e-9), Rg, Mg, &tvp);
                Mgrav_tov = Mg; MB_tov = tvp.MB;
                printf("[star]   TOV baryon content: M_grav=%.8g   M_B(proper volume, n_B "
                       "weighted)=%.8g   binding %.3f%%. --tov-match sets sum(m_i) = M_grav, "
                       "so every ABSOLUTE baryon number below is low by that factor (SPEC "
                       "Sec. 25.7); ratios are unaffected.\n",
                       Mgrav_tov, MB_tov,
                       MB_tov > 0 ? 100.0 * (MB_tov - Mgrav_tov) / MB_tov : 0.0);
            }
            // scale B by s until the Newtonian radius matches R_TOV. R grows as B
            // falls (softer surface, bigger star), so the bracket runs downward.
            auto Rof = [&](double s, double& rc) {
                EOS t; qm_build(t, B14 * std::pow(s, 0.25), a4, Dl, ms);
                Profile p = solve_pp(t, Mtarget, t.alRho0 * (1.0 + 1e-9), rc);
                return p.R;
            };
            double rc_tmp = 0, slo = 1.0, shi = 1.0;
            int guard = 0;
            if (Rof(1.0, rc_tmp) > R_tov) {
                while (Rof(shi, rc_tmp) > R_tov) {
                    shi *= 1.25;
                    CHECK(++guard < 60, "qm tov refit: cannot bracket R_TOV from above");
                }
                slo = shi / 1.25;
            } else {
                while (Rof(slo, rc_tmp) < R_tov) {
                    slo *= 0.8;
                    CHECK(++guard < 60, "qm tov refit: cannot bracket R_TOV from below");
                }
                shi = slo / 0.8;
            }
            for (int it = 0; it < 60; ++it) {
                double mid = 0.5 * (slo + shi);
                if (Rof(mid, rc_tmp) > R_tov) slo = mid; else shi = mid;
            }
            const double sB = 0.5 * (slo + shi);
            qm_build(eos, B14 * std::pow(sB, 0.25), a4, Dl, ms);
            qm_B14e = B14 * std::pow(sB, 0.25); qm_Bscale = sB;
            prof = solve_pp(eos, Mtarget, eos.alRho0 * (1.0 + 1e-9), rhoc);
            printf("[star] Newtonian refit: B scaled by %.10g (B^(1/4) %.4g -> %.4g MeV)\n",
                   sB, B14, B14 * std::pow(sB, 0.25));
            printf("[star]   refit check: M=%.8g (target %.8g, err %.2e)  R=%.6g "
                   "(R_TOV %.6g, err %.2e)\n", prof.M, Mtarget,
                   std::fabs(prof.M - Mtarget) / Mtarget, prof.R, R_tov,
                   std::fabs(prof.R - R_tov) / R_tov);
            // Post-condition, matching what kind 0 and kind 2 already enforce. This was
            // missing here: the block only PRINTED the two residuals. Until solve_pp
            // learned to bisect toward the surface density, its abort was acting as a
            // crude safety net on this outer bag-scale search — a search that wandered
            // into the near-surface regime died loudly. That net is now gone (correctly:
            // it fired on valid configurations), so the real check has to be stated.
            CHECK(std::fabs(prof.M - Mtarget) / Mtarget < 1e-3 &&
                  std::fabs(prof.R - R_tov) / R_tov < 1e-3,
                  "qm tov-match refit failed <0.1%% reproduction of (M_target, R_TOV): "
                  "M=%.8g vs %.8g (err %.2e), R=%.6g vs %.6g (err %.2e)",
                  prof.M, Mtarget, std::fabs(prof.M - Mtarget) / Mtarget,
                  prof.R, R_tov, std::fabs(prof.R - R_tov) / R_tov);
            printf("[star]   NOTE: the dynamics now uses the SCALED bag constant. It is a "
                   "matching device, not the published '%s' parameter set.\n", q->name);
            // Re-run the Witten check on the SCALED EOS. The one printed above was
            // evaluated on the published parameters, which are not what the star is
            // made of once B has been rescaled -- and E/A rises with B, so a check
            // that passes on the published set can fail on the matched one. Only
            // this second number is a statement about the star being built.
            {
                const double nb2 = eos.nB_fm3(eos.alRho0 * 1.0000001);
                const double EA2 = eos.alRho0 * AL_RHO_TO_MEV / std::max(nb2, 1e-300);
                printf("[star]   E/A (scaled EOS, the one that matters) = %.4g MeV %s\n", EA2,
                       EA2 < 930.0 ? "< 930 (Fe-56): SQM absolutely stable, Witten satisfied"
                                   : ">= 930 (Fe-56): SQM NOT absolutely stable — this star is "
                                     "NOT a strange star under Witten's hypothesis");
                CHECK(std::isfinite(EA2) && EA2 > 0, "qm: non-finite E/A after TOV refit");
            }
            Rnom_km = code2km(R_tov);
        } else {
            prof = solve_pp(eos, Mtarget, eos.alRho0 * (1.0 + 1e-9), rhoc);
            Rnom_km = code2km(prof.R);
        }
        printf("[star] ODE model: rho_c=%.8g code = %.5g g/cc  R=%.6g code = %.5g km  M=%.8g\n",
               prof.rhoc, prof.rhoc * RHOU_CGS, prof.R, code2km(prof.R), prof.M);
        printf("[star] central cs = %.5g c   n_B(centre) = %.6g fm^-3\n",
               eos.cs(prof.rhoc), eos.nB_fm3(prof.rhoc));
        // WITTEN GATE. What this mode builds is a BARE strange star: a sharp quark
        // surface at finite density with nothing above it, self-bound by the strong
        // interaction rather than by gravity, and therefore existing at any mass down
        // to strangelets. That object exists ONLY if strange quark matter is the true
        // ground state of baryonic matter, i.e. E/A < 930 MeV (Fe-56) — Witten's
        // hypothesis is its condition of existence, not a side remark. Above the
        // threshold the matter would decay to nuclei and the whole self-bound
        // configuration is void, even though the EOS still has a perfectly good P = 0
        // point at finite eps (eps_s = 4B + 2 a2 mu_s^2 >= 2B > 0 always, so nothing
        // in the mathematics complains). Refuse by default, with the same
        // explicit-opt-out convention as --no-burning (ROADMAP #7).
        // Evaluated on the FINAL eos, i.e. after any TOV rescaling of B: E/A rises
        // with B, so the published parameters passing says nothing about the star.
        {
            const double nbf = eos.nB_fm3(eos.alRho0 * 1.0000001);
            const double EAf = eos.alRho0 * AL_RHO_TO_MEV / std::max(nbf, 1e-300);
            if (EAf >= 930.0) {
                CHECK(allow_unstable_sqm,
                      "qm: E/A = %.4g MeV >= 930 (Fe-56) for the EOS this star is actually "
                      "made of%s, so strange quark matter is NOT absolutely stable for these "
                      "parameters. A bare strange star cannot exist there — it is self-bound "
                      "only under Witten's hypothesis, and this matter would decay to nuclei. "
                      "For these parameters quark matter belongs inside a HYBRID star with a "
                      "hadronic envelope, which this mode does not model. Lower B14 (the "
                      "threshold is ~156.8 MeV for the ABPR a4/Delta/m_s), or pass "
                      "--allow-unstable-sqm to build it anyway as a deliberate "
                      "parameter-space experiment.",
                      EAf, tovmatch ? " (after TOV rescaling of B)" : "");
                printf("[star] WARNING: --allow-unstable-sqm: E/A = %.4g MeV >= 930. This is "
                       "NOT a strange star; it is a self-bound configuration that Witten's "
                       "hypothesis forbids. Do not report it as a strange-star result.\n", EAf);
            }
        }
    } else if (!strcmp(eoss, "pp")) {
        const PPPreset* ppp = pp_find(ppname);
        CHECK(ppp, "unknown --pp preset '%s' — see the usage text for the Read et al. 2009 "
                   "Table III names", ppname);
        pp_used = ppp;
        Mtarget = Mreq;
        const double rfloor = PP_RHO_FLOOR_CGS / RHOU_CGS;
        double rhoc = 0;
        printf("[star] piecewise-polytrope EOS %s: log10 p1=%.4f  Gamma=%.4g/%.4g/%.4g\n",
               ppp->name, ppp->log10p1, ppp->g1, ppp->g2, ppp->g3);
        if (tovmatch) {
            // TOV on the PHYSICAL EOS (lambda = 1) gives R at the target mass; the
            // Newtonian model is then refit by scaling all K_i. As in SPEC Sec. 18,
            // M_target is matched to the TOV GRAVITATIONAL mass, and the scaled EOS
            // is a matching device, not the published EOS any more — documented.
            EOS phys; pp_build(phys, ppp->log10p1, ppp->g1, ppp->g2, ppp->g3, 1.0);
            double rhoc_tov = 0, Mmax_tov = 0, rhoc_max = 0;
            // Scan starts at the crust-core join: below it the equilibrium is a
            // crust-only object, not a neutron star (see tov_solve_gen).
            tov_solve_gen(phys, Mtarget, rfloor, phys.ppB[PP_IJOIN],
                          rhoc_tov, R_tov, M_tov, Mmax_tov, rhoc_max);
            printf("[star] TOV(physical EOS): rho_c=%.8g code = %.5g g/cc  M_grav=%.8g  "
                   "R_TOV=%.6g code = %.6g km\n",
                   rhoc_tov, rhoc_tov * RHOU_CGS, M_tov, R_tov, code2km(R_tov));
            // Compare against Table III's FIT value, O_tab*(1+pct/100), not against
            // the tabulated column: expected agreement is ~0.05%, not "a few percent"
            // (SPEC Sec. 20). rho_c at the maximum is a scan grid point.
            printf("[star]   TOV M_max=%.6g Msun at rho_c=%.5g g/cc (this PP fit; compare with "
                   "Table III's fit value O_tab*(1+pct/100), agreement ~0.05%%)\n",
                   Mmax_tov, rhoc_max * RHOU_CGS);
            // SPEC Sec. 25.7: the modelled star's BARYON content, which is not
            // M_target. One extra integration on the physical EOS at the matched
            // rho_c; it touches nothing the refit below uses.
            {
                Profile tvp; double Rg = 0, Mg = 0;
                tov_integrate_gen(phys, rhoc_tov, rfloor, Rg, Mg, &tvp);
                Mgrav_tov = Mg; MB_tov = tvp.MB;
                printf("[star]   TOV baryon content: M_grav=%.8g   M_B(proper volume)=%.8g   "
                       "binding %.3f%%. --tov-match sets sum(m_i) = M_grav, so every "
                       "ABSOLUTE baryon number below is low by that factor (SPEC Sec. 25.7); "
                       "ratios (f_B, nb_gap, conservation) are unaffected.\n",
                       Mgrav_tov, MB_tov,
                       MB_tov > 0 ? 100.0 * (MB_tov - Mgrav_tov) / MB_tov : 0.0);
            }
            double R_refit = 0;
            pp_lambda = pp_tov_refit(ppp->log10p1, ppp->g1, ppp->g2, ppp->g3,
                                     Mtarget, R_tov, rfloor, rhoc, R_refit);
            pp_build(eos, ppp->log10p1, ppp->g1, ppp->g2, ppp->g3, pp_lambda);
            prof = solve_pp(eos, Mtarget, rfloor, rhoc);
            printf("[star] Newtonian refit: lambda=%.10g  (all K_i scaled by it; Gammas exact, "
                   "segment boundaries invariant to ~1 ULP)\n", pp_lambda);
            printf("[star]   NOTE: the dynamics now uses the SCALED EOS. This is a matching "
                   "device (SPEC Sec. 20b) — it is no longer the published %s EOS, so do not "
                   "quote it as such.\n", ppp->name);
            printf("[star]   refit check: M=%.8g (target %.8g, err %.2e)  R=%.6g (R_TOV %.6g, "
                   "err %.2e)\n",
                   prof.M, Mtarget, std::fabs(prof.M - Mtarget) / Mtarget,
                   prof.R, R_tov, std::fabs(prof.R - R_tov) / R_tov);
            CHECK(std::fabs(prof.M - Mtarget) / Mtarget < 1e-3 &&
                  std::fabs(prof.R - R_tov) / R_tov < 1e-3,
                  "pp tov-match refit failed <0.1%% reproduction of (M_target, R_TOV)");
            Rnom_km = code2km(R_tov);
        } else {
            pp_build(eos, ppp->log10p1, ppp->g1, ppp->g2, ppp->g3, 1.0);
            prof = solve_pp(eos, Mtarget, rfloor, rhoc);
            Rnom_km = code2km(prof.R);
        }
        printf("[star]   crust-core join rho0=%.6g code = %.5g g/cc   (crust boundaries "
               "%.4g / %.4g / %.4g g/cc)\n",
               eos.ppB[3], eos.ppB[3] * RHOU_CGS,
               eos.ppB[0] * RHOU_CGS, eos.ppB[1] * RHOU_CGS, eos.ppB[2] * RHOU_CGS);
        printf("[star] ODE model: rho_c=%.8g code = %.5g g/cc  R=%.6g code = %.5g km  M=%.8g\n",
               prof.rhoc, prof.rhoc * RHOU_CGS, prof.R, code2km(prof.R), prof.M);
        printf("[star] central cs = %.5g c  (segment %d of %d)\n",
               eos.cs(prof.rhoc), eos.pp_seg(prof.rhoc), PP_NSEG);
        // cs here is the NEWTONIAN sqrt(Gamma P/rho), which overestimates the
        // relativistic dP/deps and can exceed c in the core even for fits that
        // stay causal.  This is a property of the Newtonian formulation, not of
        // the EOS, so it is a warning: it makes the Courant dt conservative.
        if (eos.cs(prof.rhoc) >= 1.0)
            printf("[star] WARNING: central Newtonian cs = %.4g c exceeds light speed. The "
                   "EOS itself may still be causal (dP/deps < 1); this is the Newtonian "
                   "sound speed. Effect is a conservative timestep, not an instability.\n",
                   eos.cs(prof.rhoc));
        // Crust extent report.  The limit on representing it is NOT the geometric
        // thickness but the lowest surface density an equal-mass particle set can
        // hold, which is set by the NT=50 neighbour target through h.  Measured for
        // SLy at M=1.4: the relaxed star terminates at 2.72/2.16/1.93e14 g/cc for
        // N = 2k/8k/17k — all ABOVE the crust-core join, i.e. at production
        // resolution no SPH particle sits in any crust segment.  The crust still
        // sets the ODE structure (hence M, R and the step-2 TOV match); it is just
        // not sampled by particles.  Reaching the join needs N ~ 1e5.
        {
            double r_at = 0.0, m_at = 0.0;
            for (size_t i = 0; i + 1 < prof.rho.size(); ++i)
                if (prof.rho[i] >= eos.ppB[3] && prof.rho[i + 1] < eos.ppB[3]) {
                    r_at = prof.r[i]; m_at = prof.men[i]; break;
                }
            if (r_at > 0.0)
                printf("[star] crust note: the whole crust (rho < rho0 = %.3g g/cc) is the outer "
                       "%.4g km = %.3g%% of R but only %.3g%% of M. Equal-mass SPH cannot hold "
                       "densities that low at the surface, so expect the relaxed star to end "
                       "well inside R_ODE; the crust sets the structure, not the particles.\n",
                       eos.ppB[3] * RHOU_CGS, code2km(prof.R - r_at),
                       100.0 * (prof.R - r_at) / prof.R,
                       100.0 * (prof.M - m_at) / prof.M);
        }
    } else {
        eos.kind = 1; eos.gamma = gamma;
        Mtarget = Mreq; Rnom_km = Rkm;
        double Rcode = km2code(Rkm), K, rhoc;
        prof = solve_poly(gamma, Mtarget, Rcode, K, rhoc);
        eos.K = K;
        printf("[star] polytrope EOS: Gamma=%.3g  K=%.8g  rho_c=%.8g  M=%.4g  R=%.4g km\n",
               gamma, K, rhoc, Mtarget, Rkm);
        printf("[star] central cs = %.5g c\n", eos.cs(rhoc));
    }

    // ---- ROADMAP #6: TOV initial data when --tov-pot is on ------------------
    // With the effective potential the Newtonian equilibrium equation IS the TOV equation
    // (see tov_monopole), so the equilibrium configuration is the TOV star. Sampling the
    // NEWTONIAN profile instead would start the star badly out of equilibrium: measured for
    // SLy at 1.8 Msun, the correction very nearly DOUBLES gravity at the surface
    // (dPhi_eff/dr = 0.0523 vs dPhi_N/dr = 0.0264), the star contracts from R = 8.19 to 5.62
    // and runs away. Every mass collapsed that way, which looked like a maximum-mass result
    // and was not one -- it was measuring how much disequilibrium a star can absorb.
    if (tovpot) {
        CHECK(eos.kind == 2 || eos.kind == 3,
              "--tov-pot needs a general TOV solve and is implemented for --eos pp and "
              "--eos qm only (got kind %d). kinds 0/1 have their own bespoke solvers.",
              eos.kind);
        CHECK(!tovmatch,
              "--tov-pot and --tov-match are two different devices and must not be combined: "
              "--tov-match rescales the EOS so a NEWTONIAN star lands on the TOV radius, while "
              "--tov-pot changes the GRAVITY so the star is genuinely relativistic. Using both "
              "would rescale an EOS that no longer needs rescaling.");
        const double rfl = (eos.kind == 3) ? eos.alRho0 * (1.0 + 1e-9) : PP_RHO_FLOOR_CGS / RHOU_CGS;
        // Start the M(rho_c) scan where the existing --tov-match paths start it, NOT at the
        // surface floor: below the crust-core join the configuration is crust-dominated and
        // enormous (R = 883a), so each trial integration costs millions of RK4 steps and the
        // scan appears to hang. Same rho_start as the kind-2 and kind-3 --tov-match callers.
        const double rstart = (eos.kind == 3) ? eos.alRho0 * (1.0 + 1e-6) : eos.ppB[PP_IJOIN];
        double rc_t = 0, R_t = 0, M_t = 0, Mmax_t = 0, rc_max_t = 0;
        // Refuses M > M_max by construction: with --tov-pot a maximum mass EXISTS, so a star
        // above it is rejected at build time instead of collapsing mid-run.
        tov_solve_gen(eos, Mtarget, rfl, rstart, rc_t, R_t, M_t, Mmax_t, rc_max_t);
        Profile tp;
        double Rchk = 0, Mchk = 0;
        tov_integrate_gen(eos, rc_t, rfl, Rchk, Mchk, &tp);
        CHECK(tp.r.size() > 16 && tp.R > 0 && tp.M > 0,
              "--tov-pot: TOV profile came back degenerate (%zu samples, R=%.6g, M=%.6g)",
              tp.r.size(), tp.R, tp.M);
        printf("[star] --tov-pot: TOV initial data. rho_c=%.8g code = %.5g g/cc  "
               "R=%.6g code = %.5g km\n", rc_t, rc_t * RHOU_CGS, tp.R, code2km(tp.R));
        printf("[star]   M_grav=%.8g (target %.8g)   M_rest=%.8g   binding %.3f%%   "
               "TOV M_max=%.6g Msun\n",
               Mchk, Mtarget, tp.M, 100.0 * (tp.M - Mchk) / tp.M, Mmax_t);
        // M_rest < M_grav would be a negative gravitational binding energy, i.e. impossible.
        // This fired once, on a rest-mass integral missing its proper-volume factor.
        CHECK(tp.M > Mchk, "--tov-pot: rest mass %.8g is not above the gravitational mass "
              "%.8g, i.e. negative binding energy. The 1/sqrt(1-2m/r) proper-volume factor "
              "in the rest-mass integral is the usual culprit.", tp.M, Mchk);
        printf("[star]   NOTE: particle masses sum to the REST mass (%.6g), not the "
               "gravitational mass. --M is the gravitational mass, as for --tov-match.\n", tp.M);
        prof = tp;
        Rnom_km = code2km(tp.R);
    }

    // ---- profile CSV --------------------------------------------------------
    {
        string pcsv = string(out) + ".profile.csv";
        FILE* f = fopen(pcsv.c_str(), "w");
        CHECK(f, "cannot open %s", pcsv.c_str());
        fprintf(f, "r_code,rho_code,m_enc\n");
        for (size_t i = 0; i < prof.r.size(); ++i)
            fprintf(f, "%.10g,%.10g,%.10g\n", prof.r[i], prof.rho[i], prof.men[i]);
        fclose(f);
    }

    // ---- HCP lattice, trimmed + tuned to hit N ------------------------------
    double R = prof.R;
    double d0 = std::cbrt(std::sqrt(2.0) * (4.0 * PI / 3.0) * R * R * R / Ntarget);
    double dlo = 0.85 * d0, dhi = 1.15 * d0; // count(dlo) > N > count(dhi)
    for (int it = 0; it < 60; ++it) {
        double mid = 0.5 * (dlo + dhi);
        if (hcp_count(mid, R) > (size_t)Ntarget) dlo = mid; else dhi = mid;
    }
    double dbest = ((long long)std::llabs((long long)hcp_count(dlo, R) - Ntarget)
                  <= (long long)std::llabs((long long)hcp_count(dhi, R) - Ntarget)) ? dlo : dhi;
    vector<double> LX, LY, LZ;
    hcp_fill(dbest, R, LX, LY, LZ);
    int N = (int)LX.size();
    printf("[star] HCP lattice: d=%.6g  N=%d (target %d, %.2f%% off)\n",
           dbest, N, Ntarget, 100.0 * (N - Ntarget) / (double)Ntarget);

    // ---- radial stretch so enclosed mass matches m(r) -----------------------
    double nlat = std::sqrt(2.0) / (dbest * dbest * dbest);
    double Rlat = std::cbrt(N / ((4.0 * PI / 3.0) * nlat));
    double mp = prof.M / N;
    Sim S;
    S.eos = eos;
    S.N = N;
    S.id.resize(N);
    S.x.resize(N); S.y.resize(N); S.z.resize(N);
    S.vx.assign(N, 0); S.vy.assign(N, 0); S.vz.assign(N, 0);
    S.m.assign(N, mp); S.h.resize(N);
    S.rho.assign(N, 0); S.P.assign(N, 0); S.cs.assign(N, 0);
    S.ax.assign(N, 0); S.ay.assign(N, 0); S.az.assign(N, 0);
    S.mumax.assign(N, 0); S.phis.assign(N, 0); S.ncnt.assign(N, 0);
    S.phisoft.assign(N, 0);   // Sec. 3 fix #1: sized wherever phis is sized
    S.u.assign(N, 0); S.uth.assign(N, 0); S.dudt.assign(N, 0); // star stays cold (v2 file)
    S.alphap.assign(N, 0); S.divv.assign(N, 0); S.curlv.assign(N, 0); S.fbals.assign(N, 0);
    // One star, one species: zeros are correct, and sizing them here keeps the
    // compact() post-condition and the force-pass length CHECK satisfiable in
    // every mode. nstar stays 1, so write_snapshot still emits v2.
    S.spec.assign(N, 0); S.star.assign(N, 0);
    // SPEC Sec. 25: sized here for the same reason, so the array is never shorter
    // than N if compact() is ever reached from this mode. Left at zero unless
    // --baryons, in which case it is filled from the RELAXED state further down.
    S.mB.assign(N, 0.0);
    double fmax = 1.0 - 0.5 / N;
    for (int i = 0; i < N; ++i) {
        S.id[i] = i;
        double rl = std::sqrt(LX[i] * LX[i] + LY[i] * LY[i] + LZ[i] * LZ[i]);
        double f = std::min(std::pow(rl / Rlat, 3.0), fmax);
        double rn = prof.r_at_massfrac(f);
        double sc = (rl > 1e-12) ? rn / rl : 0.0;
        S.x[i] = LX[i] * sc; S.y[i] = LY[i] * sc; S.z[i] = LZ[i] * sc;
        double rhoi = std::max(prof.rho_at(rn), 1e-3 * prof.rhoc);
        double nloc = rhoi / mp;
        S.h[i] = std::min(std::max(0.5 * std::cbrt(50.0 / ((4.0 * PI / 3.0) * nloc)), 0.02), 3.0);
    }

    // ---- damped relaxation (SPEC Sec. 10.3); tau from NOMINAL radius --------
    // ROADMAP #6: relax under the SAME gravity the star will be evolved with, otherwise the
    // relaxation drives it to the Newtonian equilibrium and the mismatch reappears the moment
    // it is used. Only the flag is passed; the correction itself is off unless asked for.
    S.tovpot = tovpot;
    double Rnom = km2code(Rnom_km);
    double tdyn = std::sqrt(Rnom * Rnom * Rnom / prof.M);
    S.damp_tau = 0.5 * tdyn;
    double tend = 10.0 * tdyn;
    printf("[star] relaxing: tau=%.4g  t_end=%.4g code\n", S.damp_tau, tend);

    compute_forces(S);
    double rhoc_prev = *std::max_element(S.rho.begin(), S.rho.end());
    double t_lastchk = 0;
    int step = 0;
    auto tw0 = std::chrono::steady_clock::now();
    while (S.t < tend) {
        double dt = compute_dt(S);
        dt = std::min(dt, tend - S.t);
        kick(S, 0.5 * dt);
        drift(S, dt);
        S.t += dt;
        compute_forces(S);
        kick(S, 0.5 * dt);
        step++;
        if (S.t - t_lastchk >= tdyn) {
            double maxv = 0, rhoc = 0;
            for (int i = 0; i < S.N; ++i) {
                maxv = std::max(maxv, std::sqrt(S.vx[i] * S.vx[i] + S.vy[i] * S.vy[i] + S.vz[i] * S.vz[i]));
                rhoc = std::max(rhoc, S.rho[i]);
            }
            double drift_rc = std::fabs(rhoc - rhoc_prev) / rhoc;
            printf("[star] t=%7.2f step=%5d  max|v|=%.3e  rho_c=%.6g (drift %.2f%%/t_dyn)\n",
                   S.t, step, maxv, rhoc, 100 * drift_rc);
            fflush(stdout);
            if (maxv < 1e-3 && drift_rc < 0.01) { printf("[star] converged early\n"); break; }
            rhoc_prev = rhoc;
            t_lastchk = S.t;
        }
    }
    auto tw1 = std::chrono::steady_clock::now();
    double wall = std::chrono::duration<double>(tw1 - tw0).count();

    // ---- validation ---------------------------------------------------------
    double rhoc_sph = 0, rmax = 0;
    for (int i = 0; i < S.N; ++i) {
        rhoc_sph = std::max(rhoc_sph, S.rho[i]);
        rmax = std::max(rmax, std::sqrt(S.x[i] * S.x[i] + S.y[i] * S.y[i] + S.z[i] * S.z[i]));
    }
    // kernel size at surface: mean h of outermost 5% (by radius)
    vector<double> rr(S.N);
    for (int i = 0; i < S.N; ++i) rr[i] = std::sqrt(S.x[i] * S.x[i] + S.y[i] * S.y[i] + S.z[i] * S.z[i]);
    vector<int> idx(S.N); for (int i = 0; i < S.N; ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return rr[a] < rr[b]; });
    double hsurf = 0; int nsurf = std::max(S.N / 20, 1);
    for (int k = S.N - nsurf; k < S.N; ++k) hsurf += S.h[idx[k]];
    hsurf /= nsurf;
    double rhoc_err = 100.0 * (rhoc_sph - prof.rhoc) / prof.rhoc;
    double R_err = 100.0 * (rmax - prof.R) / prof.R;
    printf("[star] VALIDATION: rho_c SPH=%.6g vs ODE=%.6g  (err %+.2f%%)\n", rhoc_sph, prof.rhoc, rhoc_err);
    printf("[star]             R SPH(max r)=%.5g vs ODE=%.5g code (err %+.2f%%);  R_ODE=%.4g km\n",
           rmax, prof.R, R_err, code2km(prof.R));
    printf("[star]             surface kernel h=%.4g code = %.0f m  (2h=%.0f m)\n",
           hsurf, hsurf * L0_CGS / 100.0, 2 * hsurf * L0_CGS / 100.0);
    printf("[star] wall %.1f s, %d steps\n", wall, step);

    // ---- binned rho(r) vs ODE ----------------------------------------------
    {
        // equal-count shells (robust at low N; fixed-width bins alias the lattice)
        string bcsv = string(out) + ".binned.csv";
        FILE* f = fopen(bcsv.c_str(), "w");
        int NB = std::max(8, std::min(40, S.N / 100));
        fprintf(f, "r_mid,rho_sph_binned,rho_ode\n");
        int per = S.N / NB;
        double rprev = 0.0;
        for (int b = 0; b < NB; ++b) {
            int k0 = b * per, k1 = (b == NB - 1) ? S.N : (b + 1) * per;
            double r1 = (k1 < S.N) ? 0.5 * (rr[idx[k1 - 1]] + rr[idx[k1]]) : rr[idx[S.N - 1]];
            double msum = 0;
            for (int k = k0; k < k1; ++k) msum += S.m[idx[k]];
            double vol = 4.0 * PI / 3.0 * (r1 * r1 * r1 - rprev * rprev * rprev);
            double rmid = 0.5 * (rprev + r1);
            fprintf(f, "%.8g,%.8g,%.8g\n", rmid, msum / std::max(vol, 1e-300),
                    (rmid <= prof.R) ? prof.rho_at(rmid) : 0.0);
            rprev = r1;
        }
        fclose(f);
    }

    // ---- SPEC Sec. 25: freeze the baryon invariant on the RELAXED star --------
    // Set here, and only here, for three reasons: the star is COLD at this point by
    // construction, so n_B(rho) carries no u_th ambiguity; it is the state the star
    // file actually describes; and it is the last density pass before the write, so
    // the rho used is the rho the file records.
    double NB_total = 0, NB_ode = 0, NB_sph_vs_ode_pct = 0, EA_mean = 0;
    if (baryons) {
        S.nbal = true; S.nb_mn = nb_mn; S.nb_source = 1;
        nb_set_from_state(S);
        NBReport r = nb_measure(S);
        S.MB0 = r.MB; S.nb_gap0 = r.gap;
        NB_total = nb_count(r.MB, S.nb_mn);
        EA_mean = r.EA_bar;
        // Cross-check against the ODE profile: 4 pi int n_B(rho(r)) r^2 dr. The gap
        // is the SPH SURFACE DEFICIT (SPEC Sec. 20) expressed in baryons, and it is
        // the honest resolution error bar on every ABSOLUTE baryon number this code
        // quotes — the ledger's internal conservation says nothing about it.
        {
            double acc = 0.0;   // trapezoid in r over the stored profile
            for (size_t k = 1; k < prof.r.size(); ++k) {
                const double r0 = prof.r[k - 1], r1 = prof.r[k];
                const double f0 = eos.nB_fm3(prof.rho[k - 1]) * r0 * r0;
                const double f1 = eos.nB_fm3(prof.rho[k]) * r1 * r1;
                acc += 0.5 * (f0 + f1) * (r1 - r0);
            }
            // n_B [fm^-3] * code volume -> count: * L0^3 * 1e39
            NB_ode = 4.0 * PI * acc * (L0_CGS * L0_CGS * L0_CGS) * 1.0e39;
            if (!eos.is_energy_density()) {
                // rest-mass kinds: n_B = rho/m_n, so the integral is just M_ode/m_n
                NB_ode = nb_count(prof.M, S.nb_mn);
            }
            NB_sph_vs_ode_pct = (NB_ode > 0.0) ? 100.0 * (NB_total - NB_ode) / NB_ode : 0.0;
        }
        printf("[star] BARYON LEDGER (SPEC Sec. 25): N_B = %.8g  (M_B_mn = %.8g Msun "
               "= N_B m_n, a RELABELLING of the count, not an independently conserved "
               "mass)\n", NB_total, r.MB);
        double M_sph = 0.0; for (int i = 0; i < S.N; ++i) M_sph += S.m[i];
        printf("[star]   M_sph = sum m_i = %.8g Msun — %s. The %+.2f%% gap to M_B_mn is "
               "BINDING ENERGY, not error.\n", M_sph,
               eos.is_energy_density()
                 ? "an ENERGY-equivalent parcel weight for this EOS kind, NOT a rest mass "
                   "and NOT a gravitational mass"
                 : "a rest (baryonic) mass for this EOS kind",
               100.0 * (r.MB - M_sph) / std::max(M_sph, 1e-300));
        printf("[star]   mean cold E/A = %.4f MeV/baryon;  m_n = %.8g MeV\n", EA_mean, S.nb_mn);
        // For the rest-mass kinds this comparison CANNOT FAIL: NB_ode is nb_count(prof.M)
        // and NB_total is M_sph/m_n, and star mode enforces M_sph = M_target = prof.M, so
        // the two are the same number by construction. Printing it as "the resolution
        // error bar" would be reassurance exactly where the model is weakest (the same
        // build reports a -17% SPH-vs-ODE RADIUS three lines earlier). Labelled, not hidden.
        if (eos.is_energy_density())
            printf("[star]   SPH vs ODE profile: N_B = %.8g vs %.8g (%+.2f%%) — the SPH "
                   "surface deficit in baryons; this is the resolution error bar on any "
                   "ABSOLUTE baryon number, and it does not shrink because sum(N_B) is "
                   "conserved.\n", NB_total, NB_ode, NB_sph_vs_ode_pct);
        else
            printf("[star]   SPH vs ODE profile: N_B = %.8g vs %.8g (%+.2f%%) — IDENTICALLY "
                   "ZERO BY CONSTRUCTION for this EOS kind, not a measurement: n_B = rho/m_n "
                   "makes N_B = M/m_n on both sides and star mode enforces M_sph = M_ode. "
                   "The real resolution error bar for this kind is the RADIUS deficit above "
                   "(the crust is not sampled, SPEC Sec. 20).\n",
                   NB_total, NB_ode, NB_sph_vs_ode_pct);
        printf("[star]   sub-surface particles taking the zero-pressure E/A floor: %lld "
               "(%.4g%% of M_sph)\n", S.nb_subsurf, 100.0 * S.nb_subsurf_mfrac);
        // SPEC Sec. 25.7 — the absolute-scale correction, reported and NOT applied.
        // It is not folded into mB on purpose: the deposit burn_step makes is set
        // by the FLUID's own m_i/m_n, so scaling the invariant would break the
        // release identity E_release = sum N_B dEA = E_burn (T25-e, verified to
        // five digits) by the whole binding fraction; and in Newtonian gravity
        // the extra baryons would carry no inertia, because binding energy does
        // not gravitate. M_B > M_grav is intrinsically relativistic -- it is the
        // ADM mass of ROADMAP #8, not something this code's dynamics can express.
        if (MB_tov > 0.0 && NB_total > 0.0 && S.MB0 > 0.0) {
            // The scale is M_B(TOV object) / M_B(SPH star), NOT M_B/M_grav.
            // For the quark kinds M_B_mn ALREADY carries the energy->baryon
            // conversion (E/A < m_n, worth +17.6%), so dividing by M_grav would
            // count that factor twice and report a 33% correction where the
            // GRAVITATIONAL binding is 13%. Both integrals must be expressed in
            // the same m_n; Profile::MB uses the default, S.MB0 the run's.
            const double mbt = eos.is_energy_density()
                             ? MB_tov * (S.nb_mn / MN_MEV_DEFAULT) : MB_tov;
            const double scale = mbt / S.MB0;
            printf("[star]   TOV ABSOLUTE-SCALE CORRECTION (SPEC Sec. 25.7): this star is "
                   "--tov-match'ed, so sum(m_i) = %.8g = the TOV GRAVITATIONAL mass, and the "
                   "SPH star holds M_B_mn = %.8g where the star it imitates holds M_B = %.8g "
                   "— a factor %.6f, i.e. %.2f%% more baryons. N_B above is an UNDERCOUNT by "
                   "that factor: the object's count is %.8g. (Gravitational binding only; the "
                   "energy->baryon currency, worth %.2f%% here, is already inside M_B_mn.)\n",
                   Mgrav_tov, S.MB0, mbt, scale, 100.0 * (scale - 1.0),
                   NB_total * scale, 100.0 * (S.MB0 / Mgrav_tov - 1.0));
            printf("[star]   It is NOT applied to the invariant, deliberately: the burn "
                   "deposit is set by the fluid's own m_i/m_n, so rescaling would break the "
                   "release identity by the same 10%%; and in NEWTONIAN gravity binding "
                   "energy does not gravitate, so M_B > M_grav cannot arise from this code's "
                   "dynamics at all (it is the ADM mass of ROADMAP #8). Every RATIO — f_B, "
                   "nb_gap, sum(N_B) conservation — is unaffected.\n");
        } else if (tovmatch) {
            printf("[star]   NOTE (SPEC Sec. 25.7): this is a --tov-match star, so its "
                   "ABSOLUTE baryon number is low by the TOV binding fraction (~10%%), but "
                   "the correction is not computed for this EOS kind (kinds 0/1 use bespoke "
                   "Newtonian solvers with no 1-2m/r factor). Treat N_B as a lower bound.\n");
        }
        printf("[star]   nb_gap at construction = %.3e (must be 0 here: the invariant was "
               "just set from this rho). In a RUN it is dominated by a STEP injected when a "
               "particle converts — the density-convention reinterpretation of SPEC Sec. "
               "24.1, worth ~18%% on converted material — with compression drift a distinct "
               "and much smaller term (~0.2%% measured). No choice of invariant removes it; "
               "only ROADMAP #8 does. Report it with every baryon number.\n", S.nb_gap0);
    }

    // ---- write star file + sidecar -----------------------------------------
    S.t = 0;
    write_snapshot(out, S);
    {
        string j = string(out) + ".json";
        FILE* f = fopen(j.c_str(), "w");
        fprintf(f, "{\n  \"eos\": \"%s\",\n  \"rho0\": %.12g,\n  \"K\": %.12g,\n  \"gamma\": %.12g,\n"
                   "  \"M\": %.12g,\n  \"M_ode\": %.12g,\n  \"R_ode\": %.12g,\n  \"rhoc_ode\": %.12g,\n"
                   "  \"rhoc_sph\": %.12g,\n  \"rhoc_err_pct\": %.4g,\n  \"Rnom_km\": %.6g,\n  \"N\": %d,\n"
                   "  \"h_surface\": %.6g,\n  \"tov_matched\": %d",
                eos.kind == 0 ? "quark" : (eos.kind == 2 ? "pp" : (eos.kind == 3 ? "qm" : "poly")),
                eos.rho0, eos.K, eos.gamma,
                Mtarget, prof.M, prof.R, prof.rhoc, rhoc_sph, rhoc_err, Rnom_km, S.N, hsurf,
                tovmatch ? 1 : 0);
        // Piecewise polytrope: the four free parameters are authoritative and are
        // what merge mode rebuilds the table from (exactly, via pp_build). The
        // derived segments are written too, at full precision, for the analysis
        // scripts and for inspection — never round-tripped through %.12g, which
        // would reintroduce the ~1e-12 pressure jumps this construction removes.
        // kind 3: the four EFFECTIVE parameters are authoritative — merge and
        // binary rebuild the EOS by calling qm_build on exactly these. For a
        // TOV-matched star qm_B14 is the SCALED value; qm_B14_published and
        // qm_B_scale record what it was scaled from, as metadata only.
        if (eos.kind == 3 && qm_used) {
            fprintf(f, ",\n  \"qm_name\": \"%s\",\n  \"qm_B14\": %.17g,\n  \"qm_a4\": %.17g,\n"
                       "  \"qm_gap\": %.17g,\n  \"qm_ms\": %.17g,\n"
                       "  \"qm_B14_published\": %.17g,\n  \"qm_B_scale\": %.17g,\n"
                       "  \"qm_mu_surface\": %.17g,\n  \"qm_nB_surface\": %.17g,\n"
                       "  \"qm_nB_centre\": %.17g,\n  \"qm_EoverA_MeV\": %.10g",
                    qm_used->name, qm_B14e, qm_a4e, qm_gape, qm_mse,
                    qm_used->B14, qm_Bscale, eos.alMuS,
                    eos.nB_fm3(eos.alRho0 * 1.0000001), eos.nB_fm3(prof.rhoc),
                    eos.alRho0 * AL_RHO_TO_MEV /
                        std::max(eos.nB_fm3(eos.alRho0 * 1.0000001), 1e-300));
        }
        if (eos.kind == 2 && pp_used) {
            fprintf(f, ",\n  \"pp_name\": \"%s\",\n  \"pp_log10p1\": %.17g,\n"
                       "  \"pp_gamma1\": %.17g,\n  \"pp_gamma2\": %.17g,\n  \"pp_gamma3\": %.17g,\n"
                       "  \"pp_lambda\": %.17g,\n  \"pp_nseg\": %d",
                    pp_used->name, pp_used->log10p1, pp_used->g1, pp_used->g2, pp_used->g3,
                    pp_lambda, PP_NSEG);
            for (int i = 0; i < PP_NSEG; ++i)
                fprintf(f, ",\n  \"pp_K%d\": %.17g,\n  \"pp_G%d\": %.17g,\n  \"pp_A%d\": %.17g",
                        i, eos.ppK[i], i, eos.ppG[i], i, eos.ppA[i]);
            for (int i = 0; i < PP_NSEG - 1; ++i)
                fprintf(f, ",\n  \"pp_B%d\": %.17g", i, eos.ppB[i]);
        }
        // SPEC Sec. 18: dynamics uses "rho0" above (= rho0_eff when TOV-matched);
        // rho0_phys is metadata only.  For --eos pp the matching knob is pp_lambda
        // (written above) instead of rho0_eff, so do not emit rho0_phys/rho0_eff
        // there: they are unset and zeros would read as real values.
        if (tovmatch && eos.kind == 0)
            fprintf(f, ",\n  \"rho0_phys\": %.12g,\n  \"rho0_eff\": %.12g,\n"
                       "  \"R_tov_km\": %.8g,\n  \"M_grav\": %.12g",
                    rho0_phys, rho0_eff, code2km(R_tov), M_tov);
        else if (tovmatch)
            fprintf(f, ",\n  \"R_tov_km\": %.8g,\n  \"M_grav\": %.12g",
                    code2km(R_tov), M_tov);
        // SPEC Sec. 25. ADDITIVE keys only, and only with --baryons: json_num() looks
        // keys up by name, so appending cannot disturb any existing lookup, and a star
        // built without the flag has a byte-identical sidecar.
        if (baryons) {
            double M_sph = 0.0; for (int i = 0; i < S.N; ++i) M_sph += S.m[i];
            fprintf(f, ",\n  \"baryon_ledger\": 1,\n  \"snapshot_version\": 5,\n"
                       "  \"mN_MeV\": %.12g,\n  \"NB_total\": %.10g,\n"
                       "  \"M_B_mn\": %.12g,\n  \"M_sph\": %.12g,\n"
                       "  \"NB_total_ode\": %.10g,\n  \"NB_sph_vs_ode_pct\": %.6g,\n"
                       "  \"EoverA_mean_MeV\": %.10g,\n  \"EoverA_zeroP_MeV\": %.10g,\n"
                       "  \"NB_sub_surface_particles\": %lld,\n"
                       "  \"NB_sub_surface_massfrac\": %.8g,\n"
                       "  \"NB_source\": \"star_construction\",\n"
                       "  \"MEV_PER_CODE_MASS\": %.17g",
                    S.nb_mn, NB_total, S.MB0, M_sph, NB_ode, NB_sph_vs_ode_pct,
                    EA_mean, eos.EoverA_zeroP_any_MeV(S.nb_mn),
                    S.nb_subsurf, S.nb_subsurf_mfrac, MEV_PER_CODE_MASS);
            // SPEC Sec. 25.7 — the absolute-scale correction, carried so the
            // analysis layer can quote the modelled object's baryon number
            // without re-solving TOV. Written only with --baryons, so a star
            // built the old way still has a byte-identical sidecar.
            if (MB_tov > 0.0 && S.MB0 > 0.0) {
                const double mbt = eos.is_energy_density()
                                 ? MB_tov * (S.nb_mn / MN_MEV_DEFAULT) : MB_tov;
                fprintf(f, ",\n  \"tov_matched_to\": \"gravitational_mass\",\n"
                           "  \"M_grav_tov\": %.12g,\n  \"M_B_tov\": %.12g,\n"
                           "  \"NB_tov_scale\": %.12g,\n"
                           "  \"tov_gravitational_binding_pct\": %.6g,\n"
                           "  \"NB_total_tov_object\": %.10g,\n"
                           "  \"NB_tov_scale_note\": \"sum(m_i) equals the TOV "
                           "GRAVITATIONAL mass because --tov-match targets it, so "
                           "NB_total UNDERCOUNTS the modelled star's baryons by "
                           "NB_tov_scale = M_B_tov / M_B_mn. Applied to nothing: the "
                           "invariant stays consistent with the fluid the code "
                           "evolves (SPEC Sec. 25.7). Absolute scale only; every "
                           "ratio is unaffected\"",
                        Mgrav_tov, mbt, mbt / S.MB0,
                        100.0 * (mbt - S.MB0) / mbt, NB_total * mbt / S.MB0);
            }
        }
        fprintf(f, "\n}\n");
        fclose(f);
    }
    printf("[star] wrote %s (+.json, .profile.csv, .binned.csv)\n", out);
    return 0;
}

// ================================================================== merge mode
static int mode_merge(int argc, char** argv) {
    const char* runname = argval(argc, argv, "--run", nullptr);
    const char* starfile = argval(argc, argv, "--star", nullptr);
    const char* pots = argval(argc, argv, "--pot", "pw");
    double racc_mult = atof(argval(argc, argv, "--racc", "1.5"));
    double alpha = atof(argval(argc, argv, "--alpha", "1"));
    double beta = atof(argval(argc, argv, "--beta", "2"));
    double sep_mult = atof(argval(argc, argv, "--sep-mult", "1.0"));
    const bool auto_geom = arghas(argc, argv, "--auto-geom");
    bool norad = arghas(argc, argv, "--norad");
    bool noacc = arghas(argc, argv, "--noacc");
    bool cold = arghas(argc, argv, "--cold");                  // SPEC Sec. 17
    double gammath = atof(argval(argc, argv, "--gammath", "1.75"));
    CHECK(gammath > 1.0, "--gammath must exceed 1 (got %g)", gammath);
    // dissipation options (SPEC Sec. 19)
    const char* viscs = argval(argc, argv, "--visc", "const");
    CHECK(!strcmp(viscs, "const") || !strcmp(viscs, "td"),
          "--visc must be const|td (got '%s')", viscs);
    const bool tovpot_m = arghas(argc, argv, "--tov-pot");   // ROADMAP #6, opt-in
    bool visc_td = !strcmp(viscs, "td");
    double amin = atof(argval(argc, argv, "--alphamin", "0.1"));
    double amaxv = atof(argval(argc, argv, "--alphamax", "1.5"));
    CHECK(amin >= 0.0 && amaxv >= amin, "need 0 <= --alphamin <= --alphamax (got %g, %g)", amin, amaxv);
    bool balsara = arghas(argc, argv, "--balsara");
    double condA = atof(argval(argc, argv, "--cond", "0"));
    CHECK(condA >= 0.0, "--cond must be >= 0 (got %g)", condA);
    CHECK(!(condA > 0.0 && cold),
          "--cond requires the thermal track: artificial conductivity acts on u, "
          "which --cold does not evolve. Remove --cold or drop --cond.");
    const char* outdir = argval(argc, argv, "--outdir", nullptr);
    // SPEC Sec. 25: OPT-IN here and nowhere else on by default, so the KL2002
    // reproduction is untouched unless it is asked for explicitly.
    const bool baryons_m = arghas(argc, argv, "--baryons");
    const double nb_mn_m = atof(argval(argc, argv, "--burn-mN", "939.56542052"));
    CHECK(nb_mn_m > 0.0 && std::isfinite(nb_mn_m),
          "--burn-mN must be a positive mass per baryon in MeV (got %g)", nb_mn_m);
    int nthreads = atoi(argval(argc, argv, "--threads", "0"));
#ifdef _OPENMP
    if (nthreads > 0) omp_set_num_threads(nthreads);
#endif
    CHECK(runname && starfile && outdir, "merge: --run, --star, --outdir are required");
    CHECK(!strcmp(pots, "pw") || !strcmp(pots, "kl"), "--pot must be pw|kl (got '%s')", pots);

    const RunPreset* rp = nullptr;
    for (auto& r : RUN_PRESETS) if (!strcmp(r.name, runname)) rp = &r;
    CHECK(rp, "unknown run '%s'", runname);
    // --run custom supplies nothing, so everything a preset would have supplied must
    // be given explicitly. Checked up front rather than letting a zero propagate.
    const bool custom_run = !strcmp(rp->name, "custom");
    if (custom_run) {
        CHECK(arghas(argc, argv, "--mbh"),
              "--run custom has no preset BH mass: pass --mbh <Msun>.");
        CHECK(arghas(argc, argv, "--tmax"),
              "--run custom has no preset end time: pass --tmax <code units>.");
        CHECK(arghas(argc, argv, "--auto-geom") ||
              (arghas(argc, argv, "--ri") && arghas(argc, argv, "--trad")),
              "--run custom has no preset geometry: pass --auto-geom to derive r_i and "
              "t_rad from the star and the masses (SPEC Sec. 7), or set both by hand with "
              "--ri and --trad.");
    }
    // --mbh: override the preset BH mass. Applied at the single S.MBH assignment
    // below, BEFORE any derived quantity (r_g, r_acc, Omega0, COM placement,
    // drag mu all follow from S.MBH). Preset t_rad/t_f stay as-is: they are
    // Table-1 values, approximate for custom masses (note printed below).
    const bool mbh_override = arghas(argc, argv, "--mbh");
    double MBH0 = rp->MBH;
    if (mbh_override) {
        MBH0 = atof(argval(argc, argv, "--mbh", "0"));
        CHECK(MBH0 > 0, "--mbh must be a positive BH mass in Msun (got %g)", MBH0);
        if (!custom_run && std::fabs(MBH0 - rp->MBH) > 1e-12 * rp->MBH)
            printf("[merge] NOTE: --mbh %.6g overrides preset M_BH=%.6g; preset t_rad/t_f "
                   "are Table-1 values, approximate for custom masses\n", MBH0, rp->MBH);
    }
    double tmax = rp->tf;
    if (arghas(argc, argv, "--tmax")) tmax = atof(argval(argc, argv, "--tmax", "0"));
    CHECK(tmax > 0, "--tmax must be a positive number of code units (got %g)", tmax);

    // --trad: override the preset radiation-reaction switch-off time (ROADMAP #11b').
    // Needed because the preset t_rad is a Table-1 value tied to that run's (M_BH, r_i);
    // change either with --mbh or --sep-mult and it is no longer the right time.
    //
    // Scaling rule for choosing a value, calibrated on all six Table-1 runs (constant to
    // four significant figures within each convention): t_rad is a fixed fraction of the
    // point-mass inspiral time from r_i,
    //     t_insp = (5/256) r_i^4 / (mu M_tot^2),   mu = M_fl M_BH / M_tot
    //     t_rad  = 0.2316 t_insp   for r_i = 3.5 R (the q ~ 0.5 runs)
    //     t_rad  = 0.2033 t_insp   for r_i = 5.0 R (the q ~ 0.3 runs)
    // and t_f = 1.779 t_rad / 1.536 t_rad respectively — though t_f is better set
    // generously via --tmax for a star that may disrupt, since the run stops early once
    // all fluid is accreted (SPEC Sec. 9).
    const bool trad_override = arghas(argc, argv, "--trad");
    double trad0 = rp->trad;
    if (trad_override) {
        trad0 = atof(argval(argc, argv, "--trad", "-1"));
        CHECK(trad0 >= 0.0 && std::isfinite(trad0),
              "--trad must be a non-negative time in code units (got %g). Use --norad to "
              "disable radiation reaction entirely.", trad0);
        if (!custom_run)
            printf("[merge] NOTE: --trad %.6g overrides preset t_rad=%.6g\n", trad0, rp->trad);
    }

    Sim S;
    CHECK(read_snapshot(starfile, S), "cannot read star file %s", starfile);
    // SPEC Sec. 25: what the FILE carried, captured before anything below can reset
    // S.t or S.nbal. A v5 star file brings the invariant as constructed; anything
    // older leaves it to be derived at load, and the file's own t grades the warning.
    const bool nb_from_file = S.nbal;
    const double nb_star_t = S.t;
    const double nb_file_mn = S.nb_mn;
    // The FLAG is set here, well before the diag header is written, because the
    // header gates on it; the ARRAY is filled further down, after the density pass
    // that the fallback derivation needs. Nothing reads the array in between.
    S.nbal = baryons_m;
    S.nb_mn = nb_mn_m;
    // Say when a deliberately-built invariant is being thrown away. The code already
    // prints a NOTE for --burn-mN without --baryons; silence here was the inconsistent
    // case, and it costs a user who rebuilt their stars for the ledger a whole run.
    if (nb_from_file && !baryons_m)
        printf("[merge] NOTE: this star file carries a baryon invariant (snapshot v5, SPEC "
               "Sec. 25); it is IGNORED without --baryons, and this run writes v3/v4 "
               "snapshots with no mB array.\n");
    // EOS from sidecar (fallback: preset values)
    double star_Rkm = 0.0;   // nominal radius from the sidecar; 0 = unknown (--auto-geom needs it)
    {
        string j = read_file(string(starfile) + ".json");
        star_Rkm = json_num(j, "Rnom_km", 0.0);
        if (!j.empty()) {
            // A piecewise-polytrope star must be detected BEFORE the poly/quark
            // test: the old two-way substring check has no "pp" case and would
            // silently classify it as a quark star, i.e. run the wrong EOS.
            if (j.find("\"qm\"") != string::npos) {
                double b14 = json_num(j, "qm_B14", 0.0), a4v = json_num(j, "qm_a4", 0.0);
                double gp = json_num(j, "qm_gap", -1.0), msv = json_num(j, "qm_ms", -1.0);
                CHECK(b14 > 0.0 && a4v > 0.0 && gp >= 0.0 && msv >= 0.0,
                      "quark-matter sidecar %s.json lacks qm_B14/qm_a4/qm_gap/qm_ms "
                      "(got %.6g/%.6g/%.6g/%.6g) — rebuild the star with a current binary",
                      starfile, b14, a4v, gp, msv);
                qm_build(S.eos, b14, a4v, gp, msv);
                printf("[merge] EOS: interacting quark matter, B^(1/4)=%.6g MeV a4=%.4g "
                       "Delta=%.4g m_s=%.4g (rebuilt from sidecar)\n", b14, a4v, gp, msv);
            } else if (j.find("\"pp\"") != string::npos) {
                double lp1 = json_num(j, "pp_log10p1", 0.0);
                double q1 = json_num(j, "pp_gamma1", 0.0);
                double q2 = json_num(j, "pp_gamma2", 0.0);
                double q3 = json_num(j, "pp_gamma3", 0.0);
                CHECK(lp1 > 0.0 && q1 > 0.0 && q2 > 0.0 && q3 > 0.0,
                      "piecewise-polytrope sidecar %s.json lacks pp_log10p1/pp_gamma1..3 "
                      "(got %.6g / %.6g / %.6g / %.6g) — rebuild the star with a current binary",
                      starfile, lp1, q1, q2, q3);
                // lambda defaults to 1 for a star built without --tov-match; a
                // TOV-matched star carries its refit scale and MUST be rebuilt with
                // it, or the dynamics would silently run the unscaled EOS.
                double lam = json_num(j, "pp_lambda", 1.0);
                CHECK(lam > 0.0, "pp sidecar %s.json has non-positive pp_lambda=%.8g", starfile, lam);
                pp_build(S.eos, lp1, q1, q2, q3, lam);
                printf("[merge] EOS: piecewise polytrope, log10 p1=%.4f Gamma=%.4g/%.4g/%.4g "
                       "lambda=%.10g (rebuilt from sidecar)\n", lp1, q1, q2, q3, lam);
            } else {
                S.eos.kind = (j.find("\"poly\"") != string::npos) ? 1 : 0;
                S.eos.rho0 = json_num(j, "rho0", 0.0);
                S.eos.K = json_num(j, "K", 0.0);
                S.eos.gamma = json_num(j, "gamma", 3.0);
            }
        } else {
            CHECK(!rp->poly, "NS run requires the star sidecar json (K unknown)");
            const StarPreset* sp = nullptr;
            for (auto& s : STAR_PRESETS) if (s.name == rp->star) sp = &s;
            S.eos.kind = 0; S.eos.rho0 = sp->rho0;
            printf("[merge] WARNING: no sidecar %s.json — using preset rho0=%g\n", starfile, S.eos.rho0);
        }
    }
    S.alpha = alpha; S.beta = beta;
    // thermal track: ON by default, --cold restores the exact pre-thermal path.
    // Cold start (SPEC Sec. 17, revised): u is set to u_cold(recomputed rho)
    // AFTER the first density pass below, so u_th(t=0) = 0 by construction.
    // Until then u = 0 (star files are cold): u_th = max(0, 0 - u_cold) = 0,
    // so the t=0 forces are identical either way.
    S.thermal = !cold;
    S.gamma_th = gammath;
    // dissipation options (SPEC Sec. 19)
    S.visc_td = visc_td; S.balsara = balsara; S.cond_alpha = condA;
    S.alphamin = amin; S.alphamax = amaxv;
    S.tovpot = tovpot_m;   // ROADMAP #6
    if (S.visc_td) S.alphap.assign(S.N, S.alphamin); // init alpha_i = alpha_min
    S.hasBH = true;
    S.pot.kind = strcmp(pots, "kl") ? 0 : 1;
    S.MBH = MBH0;
    S.racc_mult = racc_mult;
    S.do_acc = !noacc;
    S.do_rad = !norad;
    S.t_rad = trad0;   // preset value unless --trad was given
    S.t = 0;
    S.Sz = 0;

    double Mfl = 0; for (int i = 0; i < S.N; ++i) Mfl += S.m[i];
    S.Mfl = Mfl;
    S.Mtot0 = Mfl + S.MBH;
    if (!custom_run && std::fabs(Mfl - rp->MSS) > 0.03 * rp->MSS)
        printf("[merge] WARNING: star mass %.5g differs from preset M_SS=%.5g by >3%%\n", Mfl, rp->MSS);

    // ---- initial orbit (SPEC Sec. 8) ---------------------------------------
    // Three ways to set the initial separation, in precedence order:
    //   --auto-geom  derive r_i AND t_rad from the star's own radius, the actual
    //                masses, and the documented scaling rule (SPEC Sec. 7)
    //   --ri <code>  set it absolutely
    //   --sep-mult   multiply the preset value (the original knob)
    // They are mutually exclusive: silently ignoring one would be exactly the
    // failure mode this flag exists to prevent.
    double ri = rp->ri * sep_mult;
    if (auto_geom) {
        CHECK(!arghas(argc, argv, "--ri") && !arghas(argc, argv, "--sep-mult") &&
              !trad_override,
              "--auto-geom derives r_i and t_rad itself; do not combine it with --ri, "
              "--sep-mult or --trad. Drop the one you do not want.");
        CHECK(star_Rkm > 0.0,
              "--auto-geom needs the star's radius, which comes from \"Rnom_km\" in "
              "%s.json. That key is missing or zero — rebuild the star with a current "
              "binary, or set the geometry by hand with --ri and --trad.", starfile);
        const double R = km2code(star_Rkm);
        const double q_ratio = Mfl / S.MBH;
        // The paper uses two conventions, r_i = 3.5R at q ~ 0.5 and 5.0R at q ~ 0.3,
        // each with its own calibrated fraction. Pick the nearer one rather than
        // interpolating: they are discrete choices, not samples of a continuum.
        const bool near50 = std::fabs(q_ratio - 0.5) <= std::fabs(q_ratio - 0.3);
        const double fac  = near50 ? 3.5    : 5.0;
        const double frac = near50 ? 0.2316 : 0.2033;
        const double tfr  = near50 ? 1.779  : 1.536;
        ri = fac * R;
        const double mu = Mfl * S.MBH / S.Mtot0;
        const double t_insp = (5.0 / 256.0) * ri * ri * ri * ri / (mu * S.Mtot0 * S.Mtot0);
        S.t_rad = frac * t_insp;
        printf("[merge] --auto-geom: R=%.5g km  q=%.4f -> convention r_i=%.1fR (the "
               "q~%.1f runs)\n", star_Rkm, q_ratio, fac, near50 ? 0.5 : 0.3);
        printf("[merge]   r_i=%.6g code = %.4g km   t_insp=%.4g -> t_rad=%.6g "
               "(rule: t_rad = %.4f t_insp, SPEC Sec. 7)\n",
               ri, code2km(ri), t_insp, S.t_rad, frac);
        printf("[merge]   the same rule gives t_f = %.4g, but --tmax is %.4g: the t_f "
               "rule holds only for a star swallowed whole, and the run stops on full "
               "accretion anyway\n", tfr * S.t_rad, tmax);
    } else if (arghas(argc, argv, "--ri")) {
        CHECK(!arghas(argc, argv, "--sep-mult"),
              "--ri sets the separation absolutely; --sep-mult multiplies the preset. "
              "Use one or the other.");
        ri = atof(argval(argc, argv, "--ri", "0"));
        CHECK(ri > 0.0 && std::isfinite(ri),
              "--ri must be a positive separation in code units (got %g)", ri);
        if (custom_run)
            printf("[merge] --ri %.6g code = %.4g km\n", ri, code2km(ri));
        else
            printf("[merge] NOTE: --ri %.6g overrides the preset r_i=%.6g (%.4g km)\n",
                   ri, rp->ri, code2km(ri));
    }
    double Mtot = S.Mtot0;
    double rg = S.rg();
    double xS = ri * S.MBH / Mtot;
    double xB = -ri * Mfl / Mtot;
    double Omega0 = std::sqrt(Mtot / ri) / (ri - rg);
    // recenter star COM to (xS, 0, 0)
    double cx = 0, cy = 0, cz = 0;
    for (int i = 0; i < S.N; ++i) { cx += S.m[i] * S.x[i]; cy += S.m[i] * S.y[i]; cz += S.m[i] * S.z[i]; }
    cx /= Mfl; cy /= Mfl; cz /= Mfl;
    for (int i = 0; i < S.N; ++i) {
        S.x[i] += xS - cx; S.y[i] -= cy; S.z[i] -= cz;
        S.vx[i] = 0; S.vy[i] = Omega0 * xS; S.vz[i] = 0;  // nonrotating star: uniform translation
    }
    S.bx = xB; S.by = 0; S.bz = 0;
    S.bvx = 0; S.bvy = Omega0 * xB; S.bvz = 0;
    // zero total momentum exactly (FP residual folded into BH velocity)
    {
        double Px = 0, Py = 0, Pz = 0;
        for (int i = 0; i < S.N; ++i) { Px += S.m[i] * S.vx[i]; Py += S.m[i] * S.vy[i]; Pz += S.m[i] * S.vz[i]; }
        double Py_pre = Py + S.MBH * S.bvy;
        S.bvx -= (Px + S.MBH * S.bvx) / S.MBH;
        S.bvy -= (Py + S.MBH * S.bvy) / S.MBH;
        S.bvz -= (Pz + S.MBH * S.bvz) / S.MBH;
        Px = 0; Py = 0; Pz = 0;
        for (int i = 0; i < S.N; ++i) { Px += S.m[i] * S.vx[i]; Py += S.m[i] * S.vy[i]; Pz += S.m[i] * S.vz[i]; }
        Px += S.MBH * S.bvx; Py += S.MBH * S.bvy; Pz += S.MBH * S.bvz;
        double scale = Mtot * Omega0 * ri; // momentum scale
        printf("[merge] P_total at t=0: pre-fold (%.3e) -> (%.3e, %.3e, %.3e)  [scale %.3g]\n",
               Py_pre, Px, Py, Pz, scale);
        CHECK(std::fabs(Px) + std::fabs(Py) + std::fabs(Pz) < 1e-12 * scale,
              "P_total != 0 at t=0 (Sec. 8): P=(%g,%g,%g)", Px, Py, Pz);
    }
    printf("[merge] run %s: pot=%s  M_BH=%.5g  M_fl=%.6g  r_i=%.5g  Omega0=%.6g  P_orb=%.4g\n",
           rp->name, S.pot.kind ? "kl" : "pw", S.MBH, Mfl, ri, Omega0, 2 * PI / Omega0);
    printf("[merge] t_rad=%.4g  tmax=%.4g  racc=%.3g r_g  rad=%d acc=%d  N=%d\n",
           S.t_rad, tmax, racc_mult, (int)S.do_rad, (int)S.do_acc, S.N);
    if (S.thermal) {
        printf("[merge] thermal ON: Gamma_th=%.4g  (u <- u_cold(rho) after one density pass)\n", S.gamma_th);
    } else {
        printf("[merge] thermal OFF (--cold): exact pre-thermal code path\n");
    }
    printf("[merge] dissipation: visc=%s%s%s", S.visc_td ? "td" : "const",
           S.balsara ? "  balsara ON" : "", S.cond_alpha > 0 ? "  cond ON" : "");
    if (S.visc_td) printf("  (alpha_min=%g alpha_max=%g)", S.alphamin, S.alphamax);
    if (S.cond_alpha > 0) printf("  (alpha_u=%g)", S.cond_alpha);
    printf("\n");
    const int N_initial = S.N;

    // ---- outputs ------------------------------------------------------------
    std::filesystem::create_directories(outdir);
    string od = outdir;
    FILE* fdiag = fopen((od + "/diag.csv").c_str(), "w");
    CHECK(fdiag, "cannot open diag.csv in %s", outdir);
    // Defaults write the exact pre-thermal header/rows (byte-identical regression);
    // thermal appends E_int (sum m u, alive fluid), u_th_max, E_int_acc, E_uclamp
    // (Sec. 17); --visc td appends alpha_mean, alpha_max after those (Sec. 19).
    fprintf(fdiag, "t,dt,N_alive,M_BH,M_fluid,x_BH,y_BH,x_Sc,y_Sc,sep,v_rel,"
                   "E_kin,E_selfgrav,E_BHpot,Jz,S_z,P_x,P_y,A_plus,A_cross,rad_on");
    if (S.thermal) fprintf(fdiag, ",E_int,u_th_max,E_int_acc,E_uclamp");
    if (S.visc_td) fprintf(fdiag, ",alpha_mean,alpha_max");
    // SPEC Sec. 25, appended LAST and only with --baryons. N_B_acc is the ledger's
    // accretion leg: baryons that entered the BH still exist, so N_B + N_B_acc is
    // what closes, exactly as M_fluid + M_BH does.
    if (S.nbal) fprintf(fdiag, ",N_B,N_B_acc,EA_bar_MeV,E_chem,nb_gap,EA_th_MeV");
    // ---- Sec. 3 fixes (2026-07-29, docs/NEWTONIAN_MASS_LEDGER.md Sec. 3) --------
    // Appended AFTER every pre-existing group so no prior column moves. These four
    // are UNCONDITIONAL (owner-approved): a whole-file byte comparison of diag.csv
    // against a pre-fix binary now differs by this header tail and the trailing
    // fields of each row — every PRE-EXISTING column's bytes are unchanged
    // (verified field-by-field), and snapshots + accretion.csv stay byte-identical.
    //   E_grav_soft  -0.5 sum m_i phisoft_i: self-gravity energy CONSISTENT with
    //                the spline-softened force actually applied (SPEC Sec. 17
    //                defect), NEGATIVE binding — ONE sign convention in BOTH modes
    //                (SPEC 24.10 fixed here; old E_selfgrav left as-is, defect and
    //                all, per SPEC 24.10 continuity).
    //   E_rad        cumulative GW-drag energy removed (was run_info-only).
    //   E_kin_acc,   fix #3 receipts: kinetic / first-order self-gravity binding
    //   E_grav_acc   energy removed with accreted particles (m*u was already
    //                booked as E_int_acc; these two legs vanished unrecorded).
    fprintf(fdiag, ",E_grav_soft,E_rad,E_kin_acc,E_grav_acc");
    fprintf(fdiag, "\n");
    S.facc = fopen((od + "/accretion.csv").c_str(), "w");
    CHECK(S.facc, "cannot open accretion.csv in %s", outdir);
    fprintf(S.facc, "t,id,m,s,dJz\n");

    auto write_diag = [&](double dt) {
        double Ekin = 0.5 * S.MBH * (S.bvx * S.bvx + S.bvy * S.bvy + S.bvz * S.bvz);
        double Jz = S.MBH * (S.bx * S.bvy - S.by * S.bvx);
        double Px = S.MBH * S.bvx, Py = S.MBH * S.bvy;
        double Eself = 0, cmx = 0, cmy = 0, cvx = 0, cvy = 0;
        double Ixx = 0, Iyy = 0, Ixy = 0;
        for (int i = 0; i < S.N; ++i) {
            double mi = S.m[i];
            Ekin += 0.5 * mi * (S.vx[i] * S.vx[i] + S.vy[i] * S.vy[i] + S.vz[i] * S.vz[i]);
            Jz += mi * (S.x[i] * S.vy[i] - S.y[i] * S.vx[i]);
            Px += mi * S.vx[i]; Py += mi * S.vy[i];
            Eself -= 0.5 * mi * S.phis[i];
            cmx += mi * S.x[i]; cmy += mi * S.y[i]; cvx += mi * S.vx[i]; cvy += mi * S.vy[i];
            Ixx += mi * (2.0 * S.vx[i] * S.vx[i] + 2.0 * S.x[i] * S.ax[i]);
            Iyy += mi * (2.0 * S.vy[i] * S.vy[i] + 2.0 * S.y[i] * S.ay[i]);
            Ixy += mi * (2.0 * S.vx[i] * S.vy[i] + S.x[i] * S.ay[i] + S.ax[i] * S.y[i]);
        }
        Ixx += S.MBH * (2.0 * S.bvx * S.bvx + 2.0 * S.bx * S.bax);
        Iyy += S.MBH * (2.0 * S.bvy * S.bvy + 2.0 * S.by * S.bay);
        Ixy += S.MBH * (2.0 * S.bvx * S.bvy + S.bx * S.bay + S.bax * S.by);
        double xSc = 0, ySc = 0, sep = 0, vrel = 0;
        if (S.N > 0) {
            xSc = cmx / S.Mfl; ySc = cmy / S.Mfl;
            double dx = xSc - S.bx, dy = ySc - S.by;
            sep = std::sqrt(dx * dx + dy * dy);
            double dvx = cvx / S.Mfl - S.bvx, dvy = cvy / S.Mfl - S.bvy;
            vrel = std::sqrt(dvx * dvx + dvy * dvy);
        }
        int radon = (S.do_rad && S.t < S.t_rad) ? 1 : 0;
        double Eint = 0, uthmax = 0;
        if (S.thermal) { // separate loop: cold-path FP untouched
            for (int i = 0; i < S.N; ++i) {
                Eint += S.m[i] * S.u[i];
                if (S.uth[i] > uthmax) uthmax = S.uth[i];
            }
        }
        fprintf(fdiag, "%.12g,%.6g,%d,%.12g,%.12g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,"
                       "%.10g,%.10g,%.10g,%.12g,%.12g,%.6g,%.6g,%.8g,%.8g,%d",
                S.t, dt, S.N, S.MBH, S.Mfl, S.bx, S.by, xSc, ySc, sep, vrel,
                Ekin, Eself, S.Ebh, Jz, S.Sz, Px, Py, Ixx - Iyy, 2.0 * Ixy, radon);
        if (S.thermal)
            fprintf(fdiag, ",%.12g,%.10g,%.12g,%.12g", Eint, uthmax, S.Eint_acc, S.E_uclamp);
        if (S.visc_td) { // SPEC Sec. 19: per-particle alpha summary
            double amean = 0, amax2 = 0;
            for (int i = 0; i < S.N; ++i) {
                amean += S.alphap[i];
                if (S.alphap[i] > amax2) amax2 = S.alphap[i];
            }
            if (S.N > 0) amean /= S.N;
            fprintf(fdiag, ",%.10g,%.10g", amean, amax2);
        }
        if (S.nbal) {   // SPEC Sec. 25
            NBReport r = nb_measure(S);
            fprintf(fdiag, ",%.17g,%.17g,%.10g,%.12g,%.6g,%.10g",
                    nb_count(r.MB, S.nb_mn), nb_count(S.MB_acc, S.nb_mn),
                    r.EA_bar, r.E_chem, r.gap, r.EA_th);
        }
        // Sec. 3 fixes: separate O(N) loop (same pattern as the thermal one above,
        // so the pre-existing accumulations' FP is untouched). Sign: negative
        // binding, exactly the merge convention Eself uses above.
        double Egs = 0;
        for (int i = 0; i < S.N; ++i) Egs -= 0.5 * S.m[i] * S.phisoft[i];
        fprintf(fdiag, ",%.10g,%.12g,%.12g,%.12g", Egs, S.E_rad, S.Ekin_acc, S.Egrav_acc);
        fprintf(fdiag, "\n");
        // finite <=> no NaN/Inf anywhere in x,y,v,a,rho,u-derived sums (particles + BH);
        // adding 0.0 in cold mode leaves the checksum's finiteness (and value) unchanged
        return Ekin + Jz + Px + Py + (Ixx - Iyy) + Ixy + S.Ebh + Eself
             + (S.thermal ? Eint + uthmax : 0.0) + Egs;
    };

    // ---- main loop: KDK exactly as SPEC Sec. 11 -----------------------------
    const double SNAP_DT = 2.0;
    accrete(S);          // absorb any particle already inside r_acc (e.g. small --sep-mult)
                         // BEFORE forces: PW/KL accel diverges inside r_g.
                         // Caveat: particles absorbed HERE book m*u = 0 into
                         // E_int_accreted (thermal u init happens below, after the
                         // density pass it requires) — reachable only with a tiny
                         // --sep-mult; bookkeeping-only, dynamics unaffected.
                         // Same caveat for the Sec. 3 fix #3 receipts: phis is
                         // still all-zero here, so E_grav_acc books 0 for these
                         // particles (E_kin_acc uses v and is exact).
    compute_forces(S);                                 // (0)
    if (S.thermal) {
        // SPEC Sec. 17 (u initialization, revised): set u = u_cold(recomputed rho)
        // after the ONE density pass above — not u_cold(star-file rho) — so
        // u_th(t=0) = 0 by construction.  The forces/dudt just computed used
        // u = 0, which gives the same u_th = 0, P, cs: forces and the adiabatic
        // du/dt need no recompute.  The --cond term is the one exception (below).
        double u0 = 0;
        for (int i = 0; i < S.N; ++i) { S.u[i] = S.eos.ucold(S.rho[i]); u0 += S.m[i] * S.u[i]; }
        printf("[merge] thermal init: E_int(0) = sum m u_cold(recomputed rho) = %.6g  (u_th(0)=0)\n", u0);
        if (S.cond_alpha > 0.0) {
            // SPEC Sec. 19 (--cond): the force pass above evaluated the Price
            // conductivity term with the pre-init uniform u = 0 (u_j - u_i = 0
            // for every pair), so the stored dudt is missing its COND part
            // exactly.  rho, h, P, cs are unchanged by the init (u_th = 0
            // either way), so re-adding ONLY the COND contribution with the
            // initialized u reconstructs the consistent dudt for step 1's
            // first half-kick.  One-time O(N^2) pass at t=0 (self-gravity is
            // already O(N^2) every step); same pair terms as the force loop.
#pragma omp parallel for schedule(static)
            for (int i = 0; i < S.N; ++i) {
                double du = 0;
                for (int j = 0; j < S.N; ++j) {
                    if (j == i) continue;
                    double dx = S.x[i] - S.x[j], dy = S.y[i] - S.y[j], dz = S.z[i] - S.z[j];
                    double r2 = dx * dx + dy * dy + dz * dz;
                    double hbar = 0.5 * (S.h[i] + S.h[j]);
                    if (r2 >= 4.0 * hbar * hbar || r2 < 1e-24) continue;
                    double r = std::sqrt(r2);
                    double gc = kernFprime(r / hbar) / (PI * hbar * hbar * hbar * hbar * r);
                    double rb = 0.5 * (S.rho[i] + S.rho[j]);
                    double vsig = std::sqrt(std::fabs(S.P[i] - S.P[j]) / rb);
                    du += (S.m[j] / rb) * S.cond_alpha * vsig * (S.u[j] - S.u[i]) * (-(gc * r));
                }
                S.dudt[i] += du;
            }
        }
    }
    // ---- SPEC Sec. 25: the baryon ledger (merge mode, --baryons only) --------
    // Same placement rule as binary mode: after the density pass that sets u, so the
    // fallback derivation uses the density the run actually starts from. Caveat, the
    // same one SPEC Sec. 17 already records for E_int_accreted: any particle absorbed
    // by the accrete() call ABOVE (reachable only with a tiny --sep-mult) predates the
    // ledger and is therefore outside MB0 rather than inside MB_acc.
    if (baryons_m) {
        S.nbal = true; S.nb_mn = nb_mn_m;
        // A star file that carries the invariant keeps it; anything older is derived
        // here and frozen. The star file's own t is what grades the warning.
        if (!nb_from_file) {
            nb_set_from_state(S);
            S.nb_source = (nb_star_t == 0.0) ? 2 : 3;
        } else {
            S.nb_source = 1;
            // The stored value is a COUNT expressed in the star's m_n; rescale if the
            // run chose a different one, so there is one currency in the file. This is
            // correct ONLY for the energy-density kinds, where the count is physical and
            // m_n is just its unit. For the rest-mass kinds the count is DEFINED as
            // m/m_B, so it must move with m_B — see the same block in binary mode and
            // SPEC Sec. 25.2.
            if (nb_file_mn != nb_mn_m && S.eos.is_energy_density())
                for (int i = 0; i < S.N; ++i) S.mB[i] *= nb_mn_m / nb_file_mn;
            if (!S.eos.is_energy_density())
                for (int i = 0; i < S.N; ++i) S.mB[i] = S.m[i];
            for (int i = 0; i < S.N; ++i)
                CHECK(S.eos.is_energy_density() || S.mB[i] == S.m[i],
                      "baryon ledger: inherited invariant broke the rest-mass identity "
                      "mB[%d] == m[%d] (%.17g vs %.17g)", i, i, S.mB[i], S.m[i]);
        }
        S.EA0_spec[0] = S.eos.EoverA_zeroP_any_MeV(S.nb_mn);
        S.EA0_spec[1] = S.EA0_spec[0];   // merge is single-species; spec is all zero
        NBReport r0 = nb_measure(S);
        S.MB0 = r0.MB; S.E_chem0 = r0.E_chem; S.nb_gap0 = r0.gap;
        static const char* SRC[] = { "none", "star_file", "derived_at_load",
                                     "derived_at_load_from_evolved_state" };
        printf("[merge] BARYON LEDGER (SPEC Sec. 25): N_B = %.10g  (M_B_mn = %.10g Msun, "
               "M_sph = %.10g Msun; the gap is BINDING ENERGY, not error)\n",
               nb_count(r0.MB, S.nb_mn), r0.MB, S.Mfl);
        printf("[merge]   NB_source = %s;  m_n = %.10g MeV;  sub-surface particles %lld "
               "(%.4g%% of M_sph);  nb_gap(0) = %.3e\n", SRC[S.nb_source & 3], S.nb_mn,
               S.nb_subsurf, 100.0 * S.nb_subsurf_mfrac, S.nb_gap0);
        if (S.nb_source == 3)
            printf("[merge]   *** WARNING: the input has t = %.6g > 0, i.e. an EVOLVED state, "
                   "and no stored invariant. The baryon numbers here are DERIVED and "
                   "DRIFT-PRONE (up to ~14%% for the energy-density kinds under "
                   "compression). Label them as derived. ***\n", nb_star_t);
        printf("[merge]   sum(N_B) is constant because it is a sum over a CONSTANT ARRAY, not "
               "because the hydrodynamics conserves baryons; nb_gap is the error bar. "
               "Baryons absorbed by the BH are reported as N_B_acc, and N_B + N_B_acc is "
               "what closes.\n");
    }
    // ---- Sec. 3 fix #4: t=0 baseline for the run-end m/mB bitwise audit ---------
    // Captured AFTER setup froze everything (ledger included, so mB is final) and
    // BEFORE the first step. Survivors are matched by id at run end (compact()
    // preserves ids) and their m, mB verified bit-for-bit against these copies.
    S.id0 = S.id; S.m0_audit = S.m; S.mB0_audit = S.mB;
    CHECK(std::isfinite(write_diag(0.0)), "non-finite initial state (t=0)");
    int snapidx = 0;
    char snap[64];
    snprintf(snap, sizeof snap, "/snap_%04d.bin", snapidx++);
    write_snapshot(od + snap, S);
    double next_snap = SNAP_DT;
    double t_complete = -1;
    int step = 0;
    auto tw0 = std::chrono::steady_clock::now();
    // SPEC Sec. 9: run to t_f (tmax) or until all fluid accreted, whichever is later;
    // hard cap 2*tmax so surviving-disc (NS30) and --noacc runs still terminate.
    const double t_cap = 2.0 * tmax;
    while (S.t < tmax - 1e-12 || (S.do_acc && S.N > 0 && S.t < t_cap - 1e-12)) {
        double dt = compute_dt(S);                     // (1) from stored quantities
        CHECK(dt > 1e-12 * std::max(1.0, S.t),
              "timestep collapsed (dt=%g at t=%.12g, N=%d): fluid stalled at r_g? "
              "(reachable with --noacc on a plunging orbit)", dt, S.t, S.N);
        double tstop = (S.do_acc && S.N > 0) ? t_cap : tmax;
        dt = std::min(dt, tstop - S.t);
        if (next_snap - S.t < dt) dt = next_snap - S.t;
        kick(S, 0.5 * dt);                             // (2)
        drift(S, dt);                                  // (3)
        S.t += dt;
        accrete(S);                                    // (4)
        compute_forces(S);                             // (5)
        S.E_rad += -S.rad_dEdt * dt;   // SPEC Sec. 25.6; diagnostic — appended E_rad
                                       // diag column (Sec. 3 fix #2) + run_info;
                                       // nothing feeds back into the dynamics
        if (S.visc_td) update_alpha(S, dt);            // Euler, global dt, once per step (Sec. 19)
        kick(S, 0.5 * dt);                             // (6) same dt
        step++;
        double chk = write_diag(dt);
        CHECK(std::isfinite(chk), "NaN/Inf detected at t=%.6g step=%d N=%d", S.t, step, S.N);
        if (S.t >= next_snap - 1e-9) {
            snprintf(snap, sizeof snap, "/snap_%04d.bin", snapidx++);
            write_snapshot(od + snap, S);
            next_snap += SNAP_DT;
        }
        if (S.N == 0 && t_complete < 0) t_complete = S.t;
        if (step % 200 == 0) {
            auto twn = std::chrono::steady_clock::now();
            double w = std::chrono::duration<double>(twn - tw0).count();
            printf("[merge] t=%8.3f step=%6d N=%6d M_BH=%.5g  (%.3f s/step)\n",
                   S.t, step, S.N, S.MBH, w / step);
            fflush(stdout); fflush(fdiag);
        }
    }
    if (S.N == 0 && t_complete < 0) t_complete = S.t;
    auto tw1 = std::chrono::steady_clock::now();
    double wall = std::chrono::duration<double>(tw1 - tw0).count();
    write_snapshot(od + "/snap_final.bin", S);
    fclose(fdiag);
    fclose(S.facc); S.facc = nullptr;
    // ---- Sec. 3 fix #4: run-end m/mB bitwise audit vs t=0, by particle id ------
    // Computed BEFORE run_info so the verdict is in the file; the hard CHECK is
    // issued AFTER the receipts are on disk (see below).
    long long audit_n = 0; int audit_bad = -1;
    const bool audit_pass = audit_m_mB_bitwise(S, &audit_n, &audit_bad);
    {
        // sanitize user-supplied path for JSON: '\' would be an invalid escape sequence
        string sfjson(starfile);
        std::replace(sfjson.begin(), sfjson.end(), '\\', '/');
        FILE* f = fopen((od + "/run_info.json").c_str(), "w");
        CHECK(f, "cannot open run_info.json in %s", outdir);
        fprintf(f, "{\n  \"run\": \"%s\",\n  \"pot\": \"%s\",\n  \"star_file\": \"%s\",\n"
                   "  \"N_initial\": %d,\n  \"N_final\": %d,\n  \"M_BH_initial\": %.10g,\n"
                   "  \"M_BH_preset\": %.10g,\n  \"mbh_override\": %d,\n"
                   "  \"M_BH_final\": %.12g,\n  \"M_fluid_final\": %.12g,\n  \"S_z_final\": %.12g,\n"
                   "  \"r_i\": %.8g,\n  \"sep_mult\": %g,\n  \"auto_geom\": %d,\n"
                   "  \"racc_mult\": %g,\n  \"alpha\": %g,\n  \"beta\": %g,\n"
                   "  \"t_rad\": %g,\n  \"t_rad_preset\": %g,\n  \"trad_override\": %d,\n"
                   "  \"t_f_preset\": %g,\n  \"tmax\": %g,\n  \"t_end\": %.8g,\n"
                   "  \"t_accretion_complete\": %.8g,\n  \"rad_enabled\": %d,\n  \"acc_enabled\": %d,\n"
                   "  \"thermal\": %d,\n  \"gamma_th\": %.10g,\n  \"E_int_accreted\": %.12g,\n"
                   "  \"u_kicks\": %lld,\n  \"u_clamps\": %lld,\n  \"E_uclamp\": %.12g,\n"
                   "  \"visc\": \"%s\",\n  \"balsara\": %d,\n  \"cond_alpha\": %.10g,\n"
                   "  \"alphamin\": %.10g,\n  \"alphamax\": %.10g,\n"
                   // SPEC Sec. 25.6: the ONE energy sink this code models, written
                   // unconditionally. "No energy leaves this system" is false whenever
                   // rad_enabled = 1 (and accretion removes more).
                   "  \"gw_drag_energy_removed_Msun\": %.12g,\n"
                   "  \"gw_drag_is_an_energy_sink\": 1,\n"
                   // Sec. 3 fixes (2026-07-29): accretion energy receipts (fix #3;
                   // E_int_accreted above was the only booked leg) and the m/mB
                   // bitwise-audit verdict (fix #4).
                   "  \"E_kin_accreted\": %.12g,\n"
                   "  \"E_grav_binding_accreted\": %.12g,\n"
                   "  \"m_mB_bitwise_audit_pass\": %d,\n"
                   "  \"m_mB_bitwise_audit_particles\": %lld,\n"
                   "  \"steps\": %d,\n  \"wall_seconds\": %.2f",
                rp->name, S.pot.kind ? "kl" : "pw", sfjson.c_str(),
                N_initial, S.N, MBH0, rp->MBH, (int)mbh_override, S.MBH, S.Mfl, S.Sz,
                ri, sep_mult, (int)auto_geom, racc_mult, alpha, beta,
                S.t_rad, rp->trad, (int)trad_override,
                rp->tf, tmax, S.t, t_complete, (int)S.do_rad, (int)S.do_acc,
                (int)S.thermal, S.gamma_th, S.Eint_acc,
                S.n_ukick, S.n_uclamp, S.E_uclamp,
                S.visc_td ? "td" : "const", (int)S.balsara, S.cond_alpha,
                S.alphamin, S.alphamax, S.E_rad,
                S.Ekin_acc, S.Egrav_acc, (int)audit_pass, audit_n,
                step, wall);
        if (S.nbal) {   // SPEC Sec. 25
            NBReport r = nb_measure(S);
            static const char* SRC[] = { "none", "star_file", "derived_at_load",
                                         "derived_at_load_from_evolved_state" };
            fprintf(f, ",\n  \"baryon_ledger\": 1,\n  \"snapshot_version\": 5,\n"
                       "  \"NB_source\": \"%s\",\n  \"mN_MeV\": %.12g,\n"
                       "  \"MEV_PER_CODE_MASS\": %.17g,\n"
                       "  \"N_B\": %.17g,\n  \"N_B_initial\": %.17g,\n"
                       "  \"N_B_accreted\": %.17g,\n  \"NB_conservation_rel_err\": %.6g,\n"
                       "  \"M_B_mn\": %.17g,\n  \"M_sph\": %.12g,\n"
                       "  \"EA_bar_cold_MeV\": %.10g,\n  \"EA_th_per_baryon_MeV\": %.10g,\n"
                       "  \"E_chem_initial\": %.12g,\n  \"E_chem_final\": %.12g,\n"
                       "  \"nb_gap\": %.8g,\n  \"nb_gap_initial\": %.8g,\n"
                       "  \"NB_sub_surface_particles\": %lld,\n"
                       "  \"NB_sub_surface_massfrac\": %.8g,\n"
                       // SPEC Sec. 25.6, same wording as binary mode: the neutrino channel
                       // is unmodelled, the GW drag is modelled AND IS A SINK, and on top of
                       // that merge mode removes both baryons and energy through the BH.
                       "  \"neutrino_losses_modelled\": 0,\n"
                       "  \"M_grav_change_from_neutrinos_in_this_code\": 0,\n"
                       "  \"M_grav_change_in_this_code\": %.12g,\n"
                       "  \"M_grav_change_note\": \"= -gw_drag_energy_removed_Msun; "
                       "accretion onto the BH additionally moves mass-energy out of the "
                       "fluid (see N_B_accreted)\",\n"
                       "  \"ledger_shows_hydro_conserves_baryons\": 0\n}\n",
                    SRC[S.nb_source & 3], S.nb_mn, MEV_PER_CODE_MASS,
                    nb_count(r.MB, S.nb_mn), nb_count(S.MB0, S.nb_mn),
                    nb_count(S.MB_acc, S.nb_mn),
                    S.MB0 > 0 ? std::fabs(r.MB + S.MB_acc - S.MB0) / S.MB0 : 0.0,
                    r.MB, S.Mfl, r.EA_bar, r.EA_th, S.E_chem0, r.E_chem,
                    r.gap, S.nb_gap0, S.nb_subsurf, S.nb_subsurf_mfrac, -S.E_rad);
        } else {
            fprintf(f, "\n}\n");
        }
        fclose(f);
    }
    // Sec. 3 fix #4: verdict on stdout, then the hard CHECK (receipts are on disk).
    printf("[merge] m/mB BITWISE AUDIT (Sec. 3 fix #4): %s — %lld surviving particles "
           "matched by id; m and mB bit-identical to their t=0 copies\n",
           audit_pass ? "PASS" : "FAIL", audit_n);
    CHECK(audit_pass, "m/mB bitwise audit FAILED (first offending id %d, %lld survivors "
          "checked): a surviving particle's m or mB differs bit-for-bit from t=0, or its "
          "id is not in the t=0 baseline. Something WROTE the constant arrays during "
          "evolution (docs/NEWTONIAN_MASS_LEDGER.md Sec. 3, fix #4).", audit_bad, audit_n);
    printf("[merge] done: t=%.4g  N=%d  M_BH=%.6g  S_z=%.6g  steps=%d  wall=%.1f s (%.3f s/step)\n",
           S.t, S.N, S.MBH, S.Sz, step, wall, wall / std::max(step, 1));
    if (S.thermal)
        printf("[merge] thermal: E_int_accreted=%.6g  E_uclamp=%.6g  u clamps %lld / %lld kicks (%.4g%%)\n",
               S.Eint_acc, S.E_uclamp, S.n_uclamp, S.n_ukick,
               100.0 * S.n_uclamp / std::max(S.n_ukick, 1LL));
    if (S.nbal) {   // SPEC Sec. 25
        NBReport r = nb_measure(S);
        printf("[merge] BARYON LEDGER: N_B(alive) = %.10g, N_B(accreted) = %.10g, "
               "sum = %.10g vs N_B(0) = %.10g  (rel %.3e)\n",
               nb_count(r.MB, S.nb_mn), nb_count(S.MB_acc, S.nb_mn),
               nb_count(r.MB + S.MB_acc, S.nb_mn), nb_count(S.MB0, S.nb_mn),
               S.MB0 > 0 ? std::fabs(r.MB + S.MB_acc - S.MB0) / S.MB0 : 0.0);
        printf("[merge]   nb_gap = %+.4f (was %+.4f at t=0): the EOS-derived baryon content "
               "against the invariant. Quote it with every baryon number.\n", r.gap, S.nb_gap0);
        printf("[merge]   GRAVITATIONAL MASS (SPEC Sec. 25.6): NO neutrino losses are "
               "modelled, but energy DOES leave this run — the GW radiation-reaction drag "
               "removed %.6g Msun c^2 (%.3g erg) before t_rad, and accretion moves fluid "
               "mass-energy into the BH. \"No sinks\" would be wrong on both counts.\n",
               S.E_rad, S.E_rad * GMSUN_CGS / G_CGS * C_CGS * C_CGS);
    }
    if (t_complete > 0) printf("[merge] all fluid accreted at t=%.4g code = %.4g ms\n",
                               t_complete, t_complete * T0_CGS * 1e3);
    return 0;
}

// ================================================================= binary mode
// ROADMAP #7. Two fluid stars, no black hole.
//
// Why a separate mode rather than a flag on merge: mode_merge's floating-point
// setup and main loop are frozen by the T1 byte-regression contract, and this
// project has twice had a change to that region silently alter results. The
// orchestration below is therefore DELIBERATELY duplicated rather than factored
// out of mode_merge — the shared physics already lives in standalone functions
// (compute_forces, compute_dt, kick, drift), so what is duplicated is only the
// loop scaffolding, and the copy costs less than the risk of touching the frozen
// path. If mode_merge's loop ever changes, this one must be reviewed alongside it.

// Mass-weighted centre of mass and velocity of one star tag.
struct ComState { double x = 0, y = 0, z = 0, vx = 0, vy = 0, vz = 0, M = 0; };
static ComState star_com(const Sim& S, int which) {
    ComState c;
    for (int i = 0; i < S.N; ++i) {
        if (S.star[i] != which) continue;
        const double m = S.m[i];
        c.M += m;
        c.x += m * S.x[i]; c.y += m * S.y[i]; c.z += m * S.z[i];
        c.vx += m * S.vx[i]; c.vy += m * S.vy[i]; c.vz += m * S.vz[i];
    }
    if (c.M > 0) {
        c.x /= c.M; c.y /= c.M; c.z /= c.M;
        c.vx /= c.M; c.vy /= c.M; c.vz /= c.M;
    }
    return c;
}

// Two-COM radiation-reaction drag, the two-fluid-star analogue of SPEC Sec. 7.
// Applied AFTER compute_forces so that compute_forces itself stays untouched:
// it adds to the accelerations exactly as the BH version does inside the force
// pass, and the KDK kick that follows therefore sees it.
//   Omega  = sqrt(M_tot/r^3)   (Keplerian: there is no r_g without a BH)
//   dE/dt  = -(32/5) mu^2 Omega^6 r^4
//   gamma  = (dE/dt)/(mu v_rel^2),  a_rad(particle) = gamma * v_COM(its star)
// Momentum is conserved exactly: sum m_i a_i = gamma (M1 v1 + M2 v2) = gamma P = 0.
// Returns the separation used, or -1 if the drag was skipped.
static double binary_rad_drag(Sim& S, double contact_sep, bool* merged_flag) {
    S.rad_dEdt = 0.0;   // diagnostic only; every early return below means "no sink"
    if (!S.binary || !S.do_rad || S.t >= S.t_rad) return -1.0;
    ComState a = star_com(S, 0), b = star_com(S, 1);
    if (a.M <= 0 || b.M <= 0) return -1.0;
    const double dx = a.x - b.x, dy = a.y - b.y, dz = a.z - b.z;
    const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
    // Once the two clouds touch, the two-COM construction still returns finite
    // numbers but they no longer describe two point masses, so the drag is
    // meaningless — and not harmlessly so: applying it across a merger PUMPS the
    // orbit. Measured on the first long NS-NS run with the threshold at half the
    // contact separation (which never fires, because the COMs of two merging
    // clouds do not approach that closely — the minimum reached was 0.67 of
    // contact): Jz rose 5.58 -> 6.97, a 25% gain with no external torque, and the
    // separation was blown back out from 12.4 to 39.9. The threshold is therefore
    // CONTACT, which is where the two-body description actually ends.
    if (r < contact_sep) {
        if (merged_flag && !*merged_flag) {
            *merged_flag = true;
            printf("[binary] t=%.4g: CONTACT — COM separation %.4g reached the contact "
                   "separation %.4g. Two-COM drag switched OFF: it models two point "
                   "masses and there are no longer two. What follows is the merger "
                   "proper, driven by hydrodynamics and self-gravity alone.\n",
                   S.t, r, contact_sep);
        }
        return -1.0;
    }
    const double dvx = a.vx - b.vx, dvy = a.vy - b.vy, dvz = a.vz - b.vz;
    const double vrel2 = dvx * dvx + dvy * dvy + dvz * dvz;
    if (!(r > 0.0) || !(vrel2 > 0.0)) return -1.0;
    const double Mtot = a.M + b.M, mu = a.M * b.M / Mtot;
    const double Om = std::sqrt(Mtot / (r * r * r));
    const double Om3 = Om * Om * Om;
    const double dEdt = -(32.0 / 5.0) * mu * mu * Om3 * Om3 * r * r * r * r;
    const double gam = dEdt / (mu * vrel2);
    for (int i = 0; i < S.N; ++i) {
        const ComState& c = S.star[i] ? b : a;
        S.ax[i] += gam * c.vx; S.ay[i] += gam * c.vy; S.az[i] += gam * c.vz;
    }
    S.rad_dEdt = dEdt;   // diagnostic (SPEC Sec. 25.6): the energy sink, booked
    return r;
}

// Radius enclosing a given fraction of one star's particle mass, measured from
// that star's own particles. NOT taken from the sidecar's Rnom_km/R_ode: for
// --eos pp the ODE radius exceeds the particle radius by kilometres because the
// crust is never sampled (SPEC Sec. 20), so trusting it would place the stars
// too far apart and mislabel contact.
static double star_radius_frac(const Sim& S, int which, double frac) {
    vector<double> r2; r2.reserve(S.N);
    ComState c = star_com(S, which);
    for (int i = 0; i < S.N; ++i) {
        if (S.star[i] != which) continue;
        const double dx = S.x[i] - c.x, dy = S.y[i] - c.y, dz = S.z[i] - c.z;
        r2.push_back(dx * dx + dy * dy + dz * dz);
    }
    if (r2.empty()) return 0.0;
    std::sort(r2.begin(), r2.end());
    size_t k = (size_t)(frac * (double)r2.size());
    if (k >= r2.size()) k = r2.size() - 1;
    return std::sqrt(r2[k]);
}

// EOS from a star sidecar. A fresh implementation rather than a refactor of the
// equivalent block in mode_merge, for the byte-identity reason in the header
// comment above. Returns false if the file is absent or unusable.
static bool eos_from_sidecar(const char* starfile, EOS& e, string* what) {
    string j = read_file(string(starfile) + ".json");
    if (j.empty()) return false;
    if (j.find("\"qm\"") != string::npos) {
        double b14 = json_num(j, "qm_B14", 0.0), a4v = json_num(j, "qm_a4", 0.0);
        double gp = json_num(j, "qm_gap", -1.0), msv = json_num(j, "qm_ms", -1.0);
        if (!(b14 > 0.0 && a4v > 0.0 && gp >= 0.0 && msv >= 0.0)) return false;
        qm_build(e, b14, a4v, gp, msv);
        if (what) {
            char b[256];
            snprintf(b, sizeof b, "interacting quark matter B^(1/4)=%.6g a4=%.4g Delta=%.4g m_s=%.4g",
                     b14, a4v, gp, msv);
            *what = b;
        }
        return true;
    }
    if (j.find("\"pp\"") != string::npos) {
        double lp1 = json_num(j, "pp_log10p1", 0.0);
        double q1 = json_num(j, "pp_gamma1", 0.0);
        double q2 = json_num(j, "pp_gamma2", 0.0);
        double q3 = json_num(j, "pp_gamma3", 0.0);
        double lam = json_num(j, "pp_lambda", 1.0);
        if (!(lp1 > 0.0 && q1 > 0.0 && q2 > 0.0 && q3 > 0.0 && lam > 0.0)) return false;
        pp_build(e, lp1, q1, q2, q3, lam);
        if (what) {
            char b[256];
            snprintf(b, sizeof b, "piecewise polytrope log10p1=%.4f G=%.4g/%.4g/%.4g lambda=%.10g",
                     lp1, q1, q2, q3, lam);
            *what = b;
        }
        return true;
    }
    e.kind = (j.find("\"poly\"") != string::npos) ? 1 : 0;
    e.rho0 = json_num(j, "rho0", 0.0);
    e.K = json_num(j, "K", 0.0);
    e.gamma = json_num(j, "gamma", 3.0);
    if (what) {
        char b[256];
        if (e.kind == 0) snprintf(b, sizeof b, "quark (MIT bag) rho0=%.8g", e.rho0);
        else snprintf(b, sizeof b, "polytrope K=%.8g Gamma=%.6g", e.K, e.gamma);
        *what = b;
    }
    return eos_is_configured(e);
}

static int mode_binary(int argc, char** argv) {
    const char* f0 = argval(argc, argv, "--star0", nullptr);
    const char* f1 = argval(argc, argv, "--star1", nullptr);
    const char* outdir = argval(argc, argv, "--outdir", nullptr);
    CHECK(f0 && f1, "binary: --star0 <file> and --star1 <file> are both required");
    CHECK(outdir, "binary: --outdir <dir> is required");
    // Dissipation DEFAULTS DIFFER from merge mode (ROADMAP #7): this is a new mode
    // with no regression baseline to protect, so it starts from the modern scheme.
    // --visc const remains available for era-faithful comparison.
    const char* viscs = argval(argc, argv, "--visc", "td");
    CHECK(!strcmp(viscs, "const") || !strcmp(viscs, "td"), "--visc must be const|td (got '%s')", viscs);
    const bool balsara = !arghas(argc, argv, "--no-balsara");
    double condA = atof(argval(argc, argv, "--cond", "0"));
    // Merge validates this and binary did not, so `--cond -1` ran to completion and was
    // logged as cond_alpha: -1 — anti-diffusion accepted in silence.
    CHECK(condA >= 0.0, "binary: --cond must be >= 0 (got %g)", condA);
    // Same names and defaults as merge mode (Sec. 19). These were missing entirely, so
    // there was no way to tune the scheme this mode defaults to.
    double amin_b = atof(argval(argc, argv, "--alphamin", "0.1"));
    double amaxv_b = atof(argval(argc, argv, "--alphamax", "1.5"));
    double alpha = atof(argval(argc, argv, "--alpha", "1"));
    double beta = atof(argval(argc, argv, "--beta", "2"));
    double gammath = atof(argval(argc, argv, "--gammath", "1.75"));
    double gammath_b = atof(argval(argc, argv, "--gammath-b", "0"));  // 0 = same as gammath
    const bool cold = arghas(argc, argv, "--cold");
    const bool norad = arghas(argc, argv, "--norad");
    const bool no_burning = arghas(argc, argv, "--no-burning");
    // ---- ROADMAP #7b: strange-matter conversion ------------------------------
    // --burn-speed is the DOMINANT uncertainty of the whole item, which is why it
    // is a flag and not a constant: the microphysical front speed spans orders of
    // magnitude between laminar deflagration (cm/s-km/s, Olinto 1987) and
    // detonation, and that range — not the threshold — decides how much mass
    // converts before the remnant disperses.
    const char* bspeed = argval(argc, argv, "--burn-speed", "defl");
    const char* bmatch = argval(argc, argv, "--burn-match", "p");
    CHECK(!strcmp(bmatch, "p") || !strcmp(bmatch, "nb"),
          "--burn-match must be p (constant pressure, deflagration) or nb "
          "(constant baryon density, a detonation PROXY) — got '%s'. They give "
          "different releases and different post-front states; pick per model, do "
          "not average them.", bmatch);
    const double burn_mN = atof(argval(argc, argv, "--burn-mN", "939.56542052"));
    CHECK(burn_mN > 0.0 && std::isfinite(burn_mN),
          "--burn-mN must be a positive mass in MeV (got %g)", burn_mN);
    const bool allow_unstable_sqm = arghas(argc, argv, "--allow-unstable-sqm");
    // ---- SPEC Sec. 25: the baryon ledger -------------------------------------
    // ON by default when burning is live, because a burning run that reports only
    // converted MASS reports a currency-mixed number (Sec. 25.1). --baryons forces
    // it on for a non-burning pair; --no-baryons forces it off, which is what
    // restores byte identity with a pre-Sec.25 binary on a burning run.
    const bool baryons_flag = arghas(argc, argv, "--baryons");
    const bool no_baryons = arghas(argc, argv, "--no-baryons");
    CHECK(!(baryons_flag && no_baryons), "binary: --baryons and --no-baryons conflict");
    // ROADMAP #7b ignition diagnostic: one CSV row per converted particle, classifying
    // WHY it ignited (countdown vs arrival). Off unless asked for; see Sim::burn_diag.
    const char* bdiag = argval(argc, argv, "--burn-diag", nullptr);
    const bool burn_rho_set = arghas(argc, argv, "--burn-rho-cgs");
    const double burn_rho_cgs = atof(argval(argc, argv, "--burn-rho-cgs", "0"));
    CHECK(!burn_rho_set || burn_rho_cgs > 0.0,
          "--burn-rho-cgs must be a positive density in g/cc (got %g)", burn_rho_cgs);
    double ri_frac = atof(argval(argc, argv, "--ri-frac", "2.0"));
    // ROADMAP #6. Off by default: it is an approximation (monopole only) and turning it on
    // silently would change every remnant result without the output saying why.
    const bool tovpot_b = arghas(argc, argv, "--tov-pot");
    // Merge-mode flags a user reaching for this mode plausibly tries, none of which this
    // mode reads. Silently ignoring them is the same trap the star-mode ignore tables
    // exist to close: --auto-geom in particular LOOKS like it should apply, because this
    // mode does derive its geometry — but it derives it unconditionally, so there is no
    // preset to opt out of and nothing for the flag to switch on.
    {
        struct Unused { const char* flag; const char* why; };
        static const Unused UN_BIN[] = {
            { "--auto-geom", "this mode always derives its geometry: r_i from --ri-frac x the "
                             "MEASURED contact separation (R99_0+R99_1), t_rad from the drag "
                             "time to contact. There is no preset to deviate from" },
            { "--sep-mult",  "no preset separation to multiply; use --ri-frac or --ri" },
            { "--noacc",     "there is no black hole, so no absorbing boundary to disable" },
            { "--racc",      "there is no black hole" },
            { "--mbh",       "there is no black hole" },
            { "--pot",       "there is no black hole potential; gravity is pure self-gravity" },
            { "--run",       "run presets are a merge-mode concept" },
            { "--star",      "use --star0 and --star1" },
            { "--balsara",   "Balsara is ON by default here; disable it with --no-balsara" },
        };
        for (const auto& u : UN_BIN)
            if (arghas(argc, argv, u.flag))
                printf("[binary] NOTE: %s is not used by binary mode and is ignored — %s\n",
                       u.flag, u.why);
    }
    int nthreads = atoi(argval(argc, argv, "--threads", "0"));
#ifdef _OPENMP
    if (nthreads > 0) omp_set_num_threads(nthreads);
#endif
    CHECK(gammath > 1.0, "--gammath must exceed 1 (got %g)", gammath);
    // Only validate --ri-frac if it is the one that will be used: --ri overrides it
    // (precedence, not exclusion), and aborting on an ignored flag's value is a trap —
    // `--ri-frac 0.5 --ri 25` used to die on the 0.5 that was never going to be read.
    CHECK(ri_frac > 1.0 || arghas(argc, argv, "--ri"),
          "--ri-frac must exceed 1 (got %g): the stars would start in contact", ri_frac);
    if (arghas(argc, argv, "--ri") && arghas(argc, argv, "--ri-frac"))
        printf("[binary] NOTE: --ri overrides --ri-frac (%g), which is ignored\n", ri_frac);

    // ---- load the two stars -------------------------------------------------
    Sim A, Bs;
    CHECK(read_snapshot(f0, A), "binary: cannot read star file %s", f0);
    CHECK(read_snapshot(f1, Bs), "binary: cannot read star file %s", f1);
    CHECK(A.N > 0 && Bs.N > 0, "binary: a star file is empty (N=%d, %d)", A.N, Bs.N);
    EOS e0, e1; string w0, w1;
    CHECK(eos_from_sidecar(f0, e0, &w0),
          "binary: cannot get a usable EOS from %s.json. Binary mode has no preset "
          "fallback on purpose — a default-constructed EOS is kind 0 with rho0=0, which "
          "is runnable nonsense.", f0);
    CHECK(eos_from_sidecar(f1, e1, &w1),
          "binary: cannot get a usable EOS from %s.json (same reason)", f1);
    printf("[binary] star0: %s  N=%d\n[binary] star1: %s  N=%d\n",
           w0.c_str(), A.N, w1.c_str(), Bs.N);

    const bool same_eos = eos_identical(e0, e1);
    const bool mixed_kind = (e0.kind != e1.kind);
    // Equal-mass SPH: the h iteration targets a NEIGHBOUR COUNT and the density is
    // sum m_j W, so a particle-mass contrast biases rho, P and cs precisely at the
    // contact interface. Unequal STAR masses are fine and expected; unequal
    // PARTICLE masses are not.
    const double mp0 = A.m[0], mp1 = Bs.m[0];
    const double mdiff = std::fabs(mp0 - mp1) / std::max(mp0, mp1);
    CHECK(mdiff < 1e-2,
          "binary: particle masses differ by %.3g%% (%.8g vs %.8g). Equal-mass SPH "
          "estimates rho as sum m_j W with an h that targets a neighbour COUNT, so a "
          "mass contrast biases rho/P/cs exactly at the contact interface. Rebuild one "
          "star with --n %d so the particle masses match.",
          100.0 * mdiff, mp0, mp1, (int)std::lround(A.N * (Bs.N * mp1) / (A.N * mp0)));
    if (mdiff > 1e-3)
        printf("[binary] NOTE: particle masses differ by %.3g%% (within the 1%% limit but "
               "not negligible at the contact interface)\n", 100.0 * mdiff);

    // ---- ROADMAP #7b: who converts into whom, and is it gated? ------------------
    // The gate has MOVED from mixed_kind to !same_eos (ROADMAP #7b0). Keying it on
    // KIND let two kind-3 stars with different bag constants — which is what
    // --tov-match produces on any unequal-mass pair — sit in contact as two distinct
    // strange-matter species with no gate at all.
    //
    // Conversion needs a self-bound quark side to convert INTO and a species with a
    // higher energy per baryon to consume. Three cases:
    //   nuclear + quark : the NS-QS case #7b was written for; nuclear -> quark.
    //   quark  + quark  : #7b0; the higher-E/A species converts into the lower-E/A one.
    //   nuclear+ nuclear: no Witten physics at all — two hadronic EOS in contact do not
    //                     convert. No gate, no burning, one NOTE.
    int burn_from = -1, burn_to = -1;      // spec tags; -1 = no conversion possible
    const double EA0 = e0.is_quark() ? e0.EoverA_zeroP_MeV() : 0.0;
    const double EA1 = e1.is_quark() ? e1.EoverA_zeroP_MeV() : 0.0;
    if (!same_eos) {
        if (e0.is_quark() != e1.is_quark()) {
            burn_to = e0.is_quark() ? 0 : 1;
            burn_from = 1 - burn_to;
        } else if (e0.is_quark() && EA0 != EA1) {
            burn_to = (EA0 < EA1) ? 0 : 1;     // the lower-E/A species is the sink
            burn_from = 1 - burn_to;
        }
    }
    const bool burn_possible = (burn_from >= 0);
    bool burning = burn_possible && !no_burning;
    const EOS& e_from = burn_possible ? (burn_from ? e1 : e0) : e0;
    const EOS& e_to   = burn_possible ? (burn_to   ? e1 : e0) : e0;

    if (mixed_kind) {
        printf("[binary] MIXED-KIND pair (kind %d + kind %d).\n", e0.kind, e1.kind);
        // Objection (2) below is NOT cured by #7b and cannot be cured in a Newtonian
        // code — only #8 (XCFC) can. It is printed on every mixed-kind run, burning
        // or not, and it is the reason a mixed result stays qualitative.
        printf("[binary]   GRAVITATING DENSITY: the quark EOS treats the code density as "
              "ENERGY density; the polytrope and piecewise polytrope treat it as "
              "REST-MASS density (SPEC Sec. 21). Newtonian gravity couples to one of "
              "them, so one species carries a 4-12%% error in what gravitates — the same "
              "order as the EOS differences such a run would try to measure. #7b does "
              "not fix this and cannot; only ROADMAP #8 (XCFC) can.\n");
    }
    // Same KIND but different EOS. For kind 3 this is not a corner case: --tov-match
    // rescales B per target mass, so an UNEQUAL-MASS pair necessarily ends up with two
    // different bag constants, i.e. two different strange-matter species in contact.
    // Under Witten's hypothesis the lower-E/A species converts the other at the
    // interface — which #7b now models, so this is no longer only a warning.
    if (!same_eos && !mixed_kind) {
        printf("[binary] NOTE: both stars are kind %d but their EOS are NOT identical, so "
               "they are two different materials (spec tag 0/1).\n", e0.kind);
        if (e0.kind == 3)
            printf("[binary]   two strange-matter SPECIES: E/A = %.2f vs %.2f MeV "
                   "(delta = %.2f MeV/baryon), surface density %.4g vs %.4g code. This is "
                   "almost always an artefact of --tov-match rescaling B per target mass; "
                   "for a single-material pair build both stars WITHOUT --tov-match, or "
                   "give them the same mass.\n",
                   EA0, EA1, std::fabs(EA0 - EA1), e0.alRho0, e1.alRho0);
    }
    if (!same_eos && !burn_possible)
        printf("[binary] NOTE: two materials, but neither side is self-bound quark matter "
               "(or their E/A are equal), so there is no Witten conversion to model. "
               "Burning is inactive and --no-burning is neither required nor meaningful.\n");
    if (burn_possible && no_burning) {
        // The escape hatch, kept because NS-QS-without-burning is not merely a
        // regression config: it is the PUBLISHED baseline (Bucciantini et al. 2019,
        // Appendix A of arXiv:1908.02501, which neglects burning explicitly on
        // timescale grounds), and reproducing it has comparison value.
        printf("[binary] *** --no-burning: RUN WITHOUT STRANGE-MATTER CONVERSION ***\n"
               "[binary]   Conversion IS implemented (ROADMAP #7b) and you have switched it "
               "OFF. Species %d (E/A = %.2f MeV at P=0) is in contact with species %d and "
               "should convert it exothermically; here it does not.\n"
               "[binary]   This depicts a configuration Witten's hypothesis forbids. It is a "
               "LITERATURE-COMPARISON configuration (Bucciantini et al. 2019 App. A neglects "
               "burning on timescale grounds), NOT a prediction.\n",
               burn_to, burn_to ? EA1 : EA0, burn_from);
    }

    // ---- burning setup: Witten gate, threshold, front speed --------------------
    double burn_v_code = 0.0;      // prescribed front speed, code units (c = 1)
    bool burn_v_cs = false, burn_reslim = false;
    double burn_thresh = 0.0;      // code density
    double EA_product = 0.0;
    if (burning) {
        EA_product = burn_to ? EA1 : EA0;
        // WITTEN GATE. Above E/A = 930 MeV (Fe-56) strange quark matter is not the
        // ground state, nuclear matter does not convert, and the entire #7b mechanism
        // is energetically forbidden — running it would be as incoherent as running
        // NS-QS with no conversion at all. Star mode gates kind 3 at BUILD time
        // (SPEC Sec. 22.2), but that gate does not exist for kind 0 and does not see
        // a star file handed to this mode, so it is re-evaluated here on the EOS the
        // run actually uses. Same flag, same opt-out convention.
        if (!(EA_product < 930.0)) {
            CHECK(allow_unstable_sqm,
                  "binary: burning is enabled but the PRODUCT species (spec %d) has "
                  "E/A = %.4g MeV >= 930 (Fe-56) at P = 0, so strange quark matter is NOT "
                  "absolutely stable for these parameters and nuclear matter does not "
                  "convert into it. The #7b conversion physics does not apply here. Use a "
                  "lower bag constant, or --no-burning to run the unconverted "
                  "configuration deliberately, or --allow-unstable-sqm to force it.",
                  burn_to, EA_product);
            printf("[binary] WARNING: --allow-unstable-sqm: product E/A = %.4g MeV >= 930. "
                   "The conversion being modelled is energetically forbidden for these "
                   "parameters. Do not report this as a strange-matter conversion result.\n",
                   EA_product);
        }
        // THRESHOLD, taken from the EOS's own computed crust boundary — no new
        // constant. Read et al.'s crust piece 3 IS the neutron-drip piece, so its
        // lower edge ppB[1] is drip: 3.784e11 g/cc against a literature ~4.3e11.
        if (e_from.kind == 2) {
            burn_thresh = e_from.ppB[PP_IDRIP];
        } else if (e_from.is_quark()) {
            // Quark-on-quark (#7b0): there is no Coulomb barrier and no drip, so the
            // threshold degenerates to "is this real matter" — the surface density.
            burn_thresh = e_from.surface_rho();
        } else {
            CHECK(false,
                  "binary: burning needs a neutron-drip density for the consumed species, "
                  "and EOS kind %d (single polytrope) has no crust structure to compute one "
                  "from — the threshold would have to be an invented constant. Build the "
                  "nuclear star with --eos pp (whose crust piece 3 IS the drip piece), or "
                  "pass --no-burning.", e_from.kind);
        }
        if (burn_rho_set) {
            burn_thresh = burn_rho_cgs / RHOU_CGS;
            printf("[binary] NOTE: --burn-rho-cgs overrides the EOS's own drip boundary. "
                   "This is a diagnostic knob (ROADMAP #7b validation rung b), not a "
                   "physical parameter.\n");
        }
        // FRONT SPEED.
        if (!strcmp(bspeed, "contact")) {
            burn_reslim = true;
        } else if (!strcmp(bspeed, "det")) {
            burn_v_cs = true;
        } else {
            double kms;
            if (!strcmp(bspeed, "defl")) kms = 1000.0;
            else {
                kms = atof(bspeed);
                CHECK(kms > 0.0 && std::isfinite(kms),
                      "--burn-speed must be defl, det, contact, or a positive speed in km/s "
                      "(got '%s')", bspeed);
            }
            burn_v_code = kms * 1.0e5 / C_CGS;   // km/s -> units of c
            CHECK(burn_v_code < 1.0,
                  "--burn-speed %g km/s exceeds c; a combustion front cannot be "
                  "superluminal", kms);
        }
        printf("[binary] BURNING ON (ROADMAP #7b): species %d -> species %d\n", burn_from, burn_to);
        printf("[binary]   E/A at P=0: consumed %s, product %.2f MeV (< 930 required)\n",
               e_from.is_quark() ? "(quark) see above" : "(nuclear: m_N(1+u_cold), density-dependent)",
               EA_product);
        printf("[binary]   threshold rho > %.6g code = %.4g g/cc%s\n",
               burn_thresh, burn_thresh * RHOU_CGS,
               burn_rho_set ? " (--burn-rho-cgs override)"
                            : (e_from.kind == 2 ? " (= EOS crust piece 3 lower edge, neutron drip)"
                                                : " (= consumed species' surface density)"));
        printf("[binary]   matching across the front: %s\n",
               !strcmp(bmatch, "nb") ? "CONSTANT BARYON DENSITY (a detonation PROXY — not the "
                                       "relativistic combustion adiabat / Chapman-Jouguet condition)"
                                     : "CONSTANT PRESSURE (subsonic deflagration)");
        if (burn_reslim)
            printf("[binary]   *** --burn-speed contact: the front advances one KERNEL PER "
                   "STEP. That is a NUMERICAL speed set by resolution, not a physical one. "
                   "Any converted-mass-vs-time result from this setting is resolution-limited "
                   "and MUST NOT be read as a prediction. ***\n");
        else if (burn_v_cs)
            printf("[binary]   front speed = local sound speed of the burnt material "
                   "(detonation proxy, ~0.58c for quark matter)\n");
        else
            printf("[binary]   front speed = %.6g code (c=1) = %.4g km/s. Literature: laminar "
                   "deflagration cm/s-km/s (Olinto 1987), accelerated by turbulence and "
                   "instabilities up to possible detonation (Horvath & Benvenuto; Niebergal "
                   "et al. 2010; Herzog & Roepke 2011). This spread is the DOMINANT "
                   "uncertainty of the result.\n",
               burn_v_code, burn_v_code * C_CGS / 1.0e5);
        printf("[binary]   NEUTRINO CAVEAT: there are no neutrino losses in this code. Tens "
               "to ~100 MeV/baryon deposited heats matter to where neutrino cooling competes "
               "with the dynamical time, so the RETAINED release reported here is an UPPER "
               "BOUND.\n");
        // Superseded by the ledger (SPEC Sec. 25): with --baryons live BOTH currencies
        // are reported, so the old "mass only" caveat would contradict this same run's
        // own summary ~25 lines later. Printed only when the ledger is off.
        if (!no_baryons)   // == nbal here: this branch is inside if (burning)
            printf("[binary]   Converted MASS and converted BARYON NUMBER are both reported: "
                   "see the BARYON LEDGER block at the end of the run (SPEC Sec. 25). f_M "
                   "and f_B differ because the two species price mass in different "
                   "currencies, not because either is wrong.\n");
        else
            printf("[binary]   Converted MASS is reported, not converted baryon number: n_B "
                   "is well defined pointwise but a per-particle baryon count DERIVED from "
                   "rho is not constant along a trajectory. Pass --baryons for the frozen "
                   "invariant and the baryon ledger (SPEC Sec. 25).\n");
    }

    // ---- concatenate into one Sim ------------------------------------------
    Sim S;
    S.binary = true; S.hasBH = false; S.nstar = 2;
    S.eos = e0; S.eos_b = same_eos ? e0 : e1;
    S.mixeos = !same_eos;
    S.N = A.N + Bs.N;
    auto app = [&](vector<double>& dst, const vector<double>& a, const vector<double>& b) {
        dst.clear(); dst.reserve(a.size() + b.size());
        dst.insert(dst.end(), a.begin(), a.end());
        dst.insert(dst.end(), b.begin(), b.end());
    };
    app(S.x, A.x, Bs.x); app(S.y, A.y, Bs.y); app(S.z, A.z, Bs.z);
    app(S.vx, A.vx, Bs.vx); app(S.vy, A.vy, Bs.vy); app(S.vz, A.vz, Bs.vz);
    app(S.m, A.m, Bs.m); app(S.h, A.h, Bs.h); app(S.rho, A.rho, Bs.rho);
    S.id.clear(); S.id.reserve(S.N);
    for (int i = 0; i < A.N; ++i) S.id.push_back(A.id[i]);
    for (int i = 0; i < Bs.N; ++i) S.id.push_back(A.N + Bs.id[i]);  // keep ids unique
    S.spec.assign(S.N, 0); S.star.assign(S.N, 0);
    for (int i = A.N; i < S.N; ++i) { S.star[i] = 1; S.spec[i] = same_eos ? 0 : 1; }
    S.bgap.assign(S.N, BURN_GAP_NONE);   // ROADMAP #7b: no front anywhere yet
    S.mB.assign(S.N, 0.0);       // SPEC Sec. 25; filled below if the ledger is live
    S.P.assign(S.N, 0); S.cs.assign(S.N, 0);
    S.ax.assign(S.N, 0); S.ay.assign(S.N, 0); S.az.assign(S.N, 0);
    S.mumax.assign(S.N, 0); S.phis.assign(S.N, 0); S.ncnt.assign(S.N, 0);
    S.phisoft.assign(S.N, 0);   // Sec. 3 fix #1: sized wherever phis is sized
    S.u.assign(S.N, 0); S.uth.assign(S.N, 0); S.dudt.assign(S.N, 0);
    S.alphap.assign(S.N, 0); S.divv.assign(S.N, 0); S.curlv.assign(S.N, 0);
    S.fbals.assign(S.N, 0);
    S.alpha = alpha; S.beta = beta;
    S.thermal = !cold; S.gamma_th = gammath;
    S.gth_b = (gammath_b > 1.0) ? gammath_b : gammath;
    S.visc_td = !strcmp(viscs, "td"); S.balsara = balsara; S.cond_alpha = condA;
    // alpha_min/alpha_max and the alpha_i = alpha_min initialisation. Both were MISSING
    // here, and the omission silently disabled the scheme this mode defaults to: the TD
    // branch of the force loop uses aij = (alpha_i + alpha_j)/2, so with alphap left at
    // the 0 assigned above, --visc td meant ZERO artificial viscosity for the whole run
    // while run_info.json still reported "visc": "td" — a false receipt on every binary
    // run. Balsara then multiplied zero, so that was inert too.
    S.alphamin = amin_b; S.alphamax = amaxv_b;
    S.tovpot = tovpot_b;   // ROADMAP #6
    CHECK(S.alphamin >= 0.0 && S.alphamin <= S.alphamax,
          "binary: need 0 <= --alphamin (%g) <= --alphamax (%g)", S.alphamin, S.alphamax);
    if (S.visc_td) S.alphap.assign(S.N, S.alphamin);
    S.do_acc = false;             // no BH, so no absorbing boundary
    S.do_rad = !norad;
    S.t = 0;
    CHECK(!(condA > 0.0 && cold), "--cond needs the thermal track; drop --cold or --cond");
    // ---- ROADMAP #7b state ---------------------------------------------------
    // The release is deposited into u, so burning without the thermal track has
    // nowhere to put the energy: it would flip the tag and silently discard ~100
    // MeV/baryon, which is worse than not burning at all.
    CHECK(!(burning && cold),
          "binary: burning deposits the conversion release into the internal energy u, "
          "which --cold does not evolve — the release would be silently discarded. Drop "
          "--cold, or pass --no-burning to run the unconverted configuration.");
    S.burning = burning;
    S.burn_match = !strcmp(bmatch, "nb") ? 1 : 0;
    S.burn_v = burn_v_code; S.burn_v_cs = burn_v_cs; S.burn_reslim = burn_reslim;
    S.burn_thresh = burn_thresh; S.burn_thresh_override = burn_rho_set;
    S.burn_mN = burn_mN;
    if (burn_possible) { S.burn_from = (uint8_t)burn_from; S.burn_to = (uint8_t)burn_to; }
    // ---- ignition diagnostic (--burn-diag). Opened only if burning is live, so the
    // non-burning path cannot even acquire a file handle. See Sim::burn_diag.
    if (bdiag && S.burning) {
        S.burn_diag = fopen(bdiag, "w");
        CHECK(S.burn_diag != nullptr, "binary: cannot open --burn-diag file %s", bdiag);
        fprintf(S.burn_diag,
                "id,t_ignite,channel,bgap_before,gmin,r_src,credit_src,v_burn_dt,"
                "n_src_steps,n_clamp_steps,t_first_src,r_first_src,elapsed,chi,v_eff,"
                "v_approach,rho,h\n");
        printf("[binary] IGNITION DIAGNOSTIC ON: per-ignition rows -> %s\n"
               "[binary]   channel = countdown (the gap the particle already carried was "
               "eaten by v_burn*dt, i.e. the modelled front) vs arrival_geom / "
               "arrival_credit (a converted neighbour appeared inside v_burn*dt this step, "
               "so the clamp ignited it and the front did not have to travel — that is "
               "ADVECTION of the interface, at a speed the hydrodynamics sets, not "
               "--burn-speed).\n", bdiag);
    } else if (bdiag) {
        printf("[binary] NOTE: --burn-diag ignored, burning is not active in this run\n");
    }
    // ---- SPEC Sec. 25: the baryon ledger ------------------------------------
    // The per-particle invariant is either INHERITED from the two star files (both
    // must carry it — a half-populated ledger is worse than none) or DERIVED at load
    // and then frozen. Which one happened is recorded in NB_source and printed, so a
    // drift-prone fallback can never be mistaken for the invariant.
    const bool nbal = !no_baryons && (baryons_flag || burning);
    bool nb_inherit = false;
    if (nbal) {
        S.nbal = true;
        S.nb_mn = burn_mN;
        S.EA0_spec[0] = e0.EoverA_zeroP_any_MeV(S.nb_mn);
        S.EA0_spec[1] = (same_eos ? e0 : e1).EoverA_zeroP_any_MeV(S.nb_mn);
        nb_inherit = (A.nbal && Bs.nbal);
        if (nb_inherit && (A.nb_mn != burn_mN || Bs.nb_mn != burn_mN)) {
            printf("[binary] NOTE: the star files carry m_n = %.10g / %.10g MeV but this run "
                   "uses %.10g. The stored invariant is a baryon COUNT expressed in the "
                   "star's m_n, so it is rescaled by m_n_run/m_n_star to keep one currency.\n",
                   A.nb_mn, Bs.nb_mn, burn_mN);
        }
        if (nb_inherit) {
            S.nb_source = 1;
            for (int i = 0; i < A.N; ++i)  S.mB[i] = A.mB[i] * (burn_mN / A.nb_mn);
            for (int i = 0; i < Bs.N; ++i) S.mB[A.N + i] = Bs.mB[i] * (burn_mN / Bs.nb_mn);
            // m_n PLAYS TWO ROLES (SPEC Sec. 25.2) and the rescale above is right for
            // only one of them. For the ENERGY-density kinds the baryon COUNT is a
            // physical quantity and m_n is merely the unit it is expressed in, so
            // preserving the count by rescaling mB is correct. For the REST-MASS kinds
            // the count is DEFINED by the convention rho = m_B n_B, so N_B = m/m_B must
            // CHANGE when m_B does: rescaling would carry the star's old m_B into a run
            // that declared a different one and would break the algebraic identity
            // mB == m (Sec. 25.2, T25-c). Re-set them from the identity instead.
            for (int i = 0; i < S.N; ++i) {
                const EOS& e = S.spec[i] ? S.eos_b : S.eos;
                if (!e.is_energy_density()) S.mB[i] = S.m[i];
            }
            // Post-condition, because the inheritance path is exactly the one T25-c's
            // star-mode leg never exercises.
            for (int i = 0; i < S.N; ++i) {
                const EOS& e = S.spec[i] ? S.eos_b : S.eos;
                CHECK(e.is_energy_density() || S.mB[i] == S.m[i],
                      "baryon ledger: inherited invariant broke the rest-mass identity "
                      "mB[%d] == m[%d] (%.17g vs %.17g)", i, i, S.mB[i], S.m[i]);
            }
        } else {
            // Fallback. GRADED, because the two cases are not equally bad: a star
            // file with t == 0 differs from its construction state only by h
            // re-adaptation between star mode's last density pass and this run's
            // first (d ln(E/A)/d ln rho ~ 0.12 for the bag EOS, so 1% in rho moves
            // N_B by 0.12%, and it is EXACTLY zero for the rest-mass kinds). An
            // EVOLVED snapshot used as input is the case that eats the documented
            // 14% compression drift. Filled after the first force pass, below.
            S.nb_source = (A.t == 0.0 && Bs.t == 0.0) ? 2 : 3;
        }
    }
    // Flags that only bite when conversion is live, reported rather than swallowed.
    if (!burning) {
        static const char* BF[] = { "--burn-speed", "--burn-match", "--burn-mN", "--burn-rho-cgs" };
        for (const char* f : BF)
            if (arghas(argc, argv, f))
                printf("[binary] NOTE: %s is ignored — %s\n", f,
                       burn_possible ? "burning is disabled by --no-burning"
                                     : "there is no Witten conversion to model for this pair");
    }

    // ---- geometry, measured from the particles ------------------------------
    const double R0 = star_radius_frac(S, 0, 0.99), R1 = star_radius_frac(S, 1, 0.99);
    const double R0max = star_radius_frac(S, 0, 1.0), R1max = star_radius_frac(S, 1, 1.0);
    CHECK(R0 > 0 && R1 > 0, "binary: measured a zero stellar radius (R99 = %g, %g)", R0, R1);
    const double contact = R0 + R1;
    double ri = ri_frac * contact;
    if (arghas(argc, argv, "--ri")) {
        ri = atof(argval(argc, argv, "--ri", "0"));
        CHECK(ri > contact, "binary: --ri %.6g is inside contact separation %.6g", ri, contact);
    }
    ComState c0 = star_com(S, 0), c1 = star_com(S, 1);
    const double M0 = c0.M, M1 = c1.M, Mtot = M0 + M1;
    S.Mfl = Mtot; S.Mtot0 = Mtot;
    printf("[binary] R99 = %.5g / %.5g code = %.4g / %.4g km  (Rmax %.5g / %.5g)\n",
           R0, R1, code2km(R0), code2km(R1), R0max, R1max);
    printf("[binary] M = %.6g + %.6g = %.6g Msun   q = %.4f\n", M0, M1, Mtot,
           M0 < M1 ? M0 / M1 : M1 / M0);
    printf("[binary] contact separation %.5g code = %.4g km;  r_i = %.5g = %.3g x contact "
           "= %.4g km\n", contact, code2km(contact), ri, ri / contact, code2km(ri));

    // Place the two centres of mass on the x axis about the origin, then give the
    // whole configuration rigid rotation. Keplerian Omega: no r_g without a BH.
    const double Om0 = std::sqrt(Mtot / (ri * ri * ri));
    const double x0 = -ri * M1 / Mtot, x1 = +ri * M0 / Mtot;
    for (int i = 0; i < S.N; ++i) {
        const ComState& c = S.star[i] ? c1 : c0;
        const double xt = S.star[i] ? x1 : x0;
        // shift this star's COM to its slot, keeping the relaxed internal structure
        S.x[i] += xt - c.x; S.y[i] += -c.y; S.z[i] += -c.z;
        // remove any residual internal COM velocity, then add rigid rotation
        S.vx[i] += -c.vx; S.vy[i] += -c.vy; S.vz[i] += -c.vz;
        S.vy[i] += Om0 * S.x[i];
        S.vx[i] += -Om0 * S.y[i];
    }
    {   // momentum must vanish by construction; verify rather than assume
        double Px = 0, Py = 0, Pz = 0;
        for (int i = 0; i < S.N; ++i) {
            Px += S.m[i] * S.vx[i]; Py += S.m[i] * S.vy[i]; Pz += S.m[i] * S.vz[i];
        }
        const double scale = Mtot * Om0 * ri;
        printf("[binary] P_total at t=0: (%.3e, %.3e, %.3e)  [scale %.3g]\n", Px, Py, Pz, scale);
        CHECK(std::fabs(Px) + std::fabs(Py) + std::fabs(Pz) < 1e-10 * scale,
              "binary: P_total != 0 at t=0: P=(%g,%g,%g)", Px, Py, Pz);
    }
    const double Porb = 2.0 * PI / Om0;
    printf("[binary] Omega0 = %.6g   P_orb = %.5g code = %.4g ms\n",
           Om0, Porb, Porb * T0_CGS * 1e3);

    // ---- timing --------------------------------------------------------------
    // t_rad. The BH-case fractions of SPEC Sec. 7 (0.2316 / 0.2033 of t_insp) do
    // NOT transfer, and using them is a mistake worth spelling out: there the drag
    // only has to establish an inspiralling trajectory, after which the star is
    // swallowed by an absorbing boundary a few r_g away. Here nothing swallows
    // anything — the run ends when the two stars touch — so the drag has to work
    // all the way down to contact. From the point-mass result t ~ r^4,
    //     t(r_i -> r_contact) = t_insp [1 - (r_contact/r_i)^4]
    // which at the default r_i = 2 r_contact is 0.9375 t_insp, i.e. FOUR TIMES the
    // BH-case fraction. Applying 0.2316 here switches the drag off at a quarter of
    // the way in and leaves the pair orbiting forever.
    const double mu = M0 * M1 / Mtot;
    const double t_insp = (5.0 / 256.0) * ri * ri * ri * ri / (mu * Mtot * Mtot);
    const double contact_frac = contact / ri;
    const double cf4 = contact_frac * contact_frac * contact_frac * contact_frac;
    double trad = t_insp * (1.0 - cf4);
    if (arghas(argc, argv, "--trad")) {
        trad = atof(argval(argc, argv, "--trad", "-1"));
        CHECK(trad >= 0.0 && std::isfinite(trad), "--trad must be >= 0 (got %g)", trad);
    }
    S.t_rad = trad;
    // Default tmax: contact plus a margin for the merger itself. The run is not
    // "done" at contact — that is where the interesting part starts.
    double tmax = trad + 2.0 * Porb;
    if (arghas(argc, argv, "--tmax")) {
        tmax = atof(argval(argc, argv, "--tmax", "0"));
        CHECK(tmax > 0, "--tmax must be positive (got %g)", tmax);
    }
    printf("[binary] t_insp = %.5g (point-mass from r_i); drag to contact needs "
           "t_insp*(1-(r_c/r_i)^4) = %.5g\n", t_insp, t_insp * (1.0 - cf4));
    printf("[binary]   t_rad = %.5g%s   tmax = %.5g (= t_rad + %.3g orbits)   rad=%d\n",
           S.t_rad, arghas(argc, argv, "--trad") ? " (--trad)" : "",
           tmax, (tmax - S.t_rad) / Porb, (int)S.do_rad);
    // tmax < t_rad printed a NEGATIVE orbit count above and ran anyway. It is not always
    // wrong — contact switches the drag off, and if that happens first (it usually does)
    // t_rad never matters. But if the run ends while the drag is still on, the stars were
    // still being pulled together artificially when the data stops, and nothing said so.
    if (S.do_rad && tmax < S.t_rad)
        printf("[binary] NOTE: tmax (%.5g) is BEFORE t_rad (%.5g), so the run may end with "
               "the radiation drag still active — harmless if contact is reached first "
               "(it switches the drag off), misleading otherwise. Check the rad_on column "
               "of diag.csv at t_end before interpreting the final state.\n",
               tmax, S.t_rad);
    printf("[binary] EOS: %s\n", same_eos ? "one material (both stars identical)"
                                          : "TWO materials (per-particle spec tag)");
    printf("[binary] thermal %s  Gamma_th=%.4g%s   dissipation: visc=%s%s%s\n",
           S.thermal ? "ON" : "OFF", S.gamma_th,
           (S.mixeos && S.gth_b != S.gamma_th) ? " (species 1 differs)" : "",
           S.visc_td ? "td" : "const", S.balsara ? " balsara" : "",
           S.cond_alpha > 0 ? " cond" : "");

    // ---- outputs -------------------------------------------------------------
    std::filesystem::create_directories(outdir);
    const string od(outdir);
    FILE* fd = fopen((od + "/diag.csv").c_str(), "w");
    CHECK(fd, "binary: cannot open diag.csv in %s", outdir);
    // Same column NAMES as merge mode where the quantity has a two-star analogue,
    // so the existing analysis scripts keep working: sep and v_rel are the two
    // stellar COMs instead of star-to-BH. M_BH is written as 0 and is meaningless.
    fprintf(fd, "t,dt,N_alive,M_fluid,M_star0,M_star1,x_c0,y_c0,x_c1,y_c1,sep,v_rel,"
                "E_kin,E_selfgrav,Jz,P_x,P_y,A_plus,A_cross,rad_on,uth_max");
    // --visc td appends alpha_mean, alpha_max, as merge mode does (Sec. 19). Without
    // these there is no way to see from the outputs whether the scheme is live — which
    // is exactly how it went unnoticed that alpha_i was pinned at 0 here.
    // Thermal bookkeeping, as merge appends it (Sec. 17). Its absence here meant the
    // u >= 0 clamp fired invisibly: no count, no injected-energy total, and no E_int
    // series to check energy conservation against.
    if (S.thermal) fprintf(fd, ",E_int,E_uclamp");
    if (S.visc_td) fprintf(fd, ",alpha_mean,alpha_max");
    // ROADMAP #7b, appended LAST so no pre-existing column moves. M_conv is a MASS,
    // which SPH conserves exactly; a converted-baryon-number column is deliberately
    // absent because a per-particle baryon count is not conserved here.
    if (S.burning) fprintf(fd, ",M_conv,f_conv,E_burn,N_conv");
    // SPEC Sec. 25, appended LAST so no pre-existing column moves and the #7b columns
    // keep their positions. Gated on the ledger, which is off for every configuration
    // that existed before it, so those files stay byte-identical.
    //   N_B        the conserved COUNT (a sum over a constant array)
    //   N_B_conv   converted baryons; f_B_conv the fraction — the honest analogue of
    //              f_conv, which is currency-mixed across species
    //   EA_bar_MeV baryon-weighted mean COLD E/A of the live fluid; EA_th_MeV the
    //              thermal addition, kept SEPARATE so the fall of one and the rise of
    //              the other cannot cancel inside a single number
    //   E_chem     sum N_B (E/A)^0 — the ledger that FALLS as conversion proceeds
    //   nb_gap     EOS-derived baryon content / invariant - 1: the honesty column
    if (S.nbal) fprintf(fd, ",N_B,N_B_conv,f_B_conv,EA_bar_MeV,E_chem,nb_gap,EA_th_MeV");
    // ---- Sec. 3 fixes (2026-07-29, docs/NEWTONIAN_MASS_LEDGER.md Sec. 3) --------
    // Appended AFTER every pre-existing group (same note as merge mode: these two
    // are UNCONDITIONAL, so whole-file diag.csv byte identity vs a pre-fix binary
    // is broken by the header tail and these trailing fields ONLY; every
    // pre-existing column's bytes are unchanged, snapshots untouched).
    //   E_grav_soft: softened self-gravity energy consistent with the applied
    //   force, with the SAME sign convention as merge mode (NEGATIVE binding) —
    //   NOT the +0.5 sum m phi of this mode's pre-existing E_selfgrav column,
    //   whose SPEC 24.10 sign defect is left in place for byte continuity. Energy
    //   closure on binary runs should be formed from E_kin + E_grav_soft + E_int.
    //   E_rad: cumulative GW-drag energy removed (fix #2; was run_info-only).
    fprintf(fd, ",E_grav_soft,E_rad");
    fprintf(fd, "\n");

    const int N_initial = S.N;
    BurnCalib bcal;              // ROADMAP #7b front-speed calibration; filled below
    bool merged = false;
    int step = 0; double next_snap = 0.0;
    const double SNAP_DT = 2.0;
    int snap_idx = 0;
    compute_forces(S);
    if (S.thermal) {
        // Same convention as merge mode (SPEC Sec. 17): u <- u_cold(recomputed rho)
        // after ONE density pass, so u_th(0) = 0 by construction. Per species here.
        //
        // The order matters and is not cosmetic. compute_forces() re-adapts h in
        // its first pass and only then computes rho, so two consecutive calls
        // return DIFFERENT rho. Freezing u against one rho and then calling
        // compute_forces() again -- which is what this did -- leaves the snapshot
        // holding u_cold(rho_before) next to rho_after, i.e. a spurious u_th(0)
        // that was 2% of u_cold in the median and 34% at the worst particle.
        // So the density pass that sets u must be the last one before the write.
        double Eint = 0;
        for (int i = 0; i < S.N; ++i) {
            const EOS& e = S.spec[i] ? S.eos_b : S.eos;
            S.u[i] = e.ucold(S.rho[i]);
            Eint += S.m[i] * S.u[i];
        }
        printf("[binary] thermal init: E_int(0) = %.6g  (u_th(0)=0)\n", Eint);
    }
    // ---- ROADMAP #7b: front-speed calibration, MEASURED on this run's particles ----
    // Placed after the first force pass so h (hence the burn kernel r < 2 hbar) is the
    // one the run will actually use. Reads S, writes nothing but the report.
    //
    // THIS BLOCK EXISTS BECAUSE THE FACTOR WAS SILENT ONCE. The rule that shipped with
    // #7b delivered v_burn * H_m (H_m = 1.5 here) and passed both of its front tests,
    // because a constant multiplicative factor cancels out of a 1/v scaling test and out
    // of a resolution-independence test. Printing the delivered/prescribed ratio, from a
    // measurement on the run's own particle distribution, is what makes that class of
    // error impossible to repeat quietly.
    if (S.burning) {
        bcal = burn_calibrate(S);
        printf("[binary] FRONT-SPEED CALIBRATION (ROADMAP #7b, SPEC Sec. 24.6b) — measured, "
               "not assumed:\n");
        if (!bcal.ok) {
            printf("[binary]   NOT MEASURED: %s. The delivered front speed for this "
                   "configuration is UNVERIFIED — do not quote --burn-speed as a delivered "
                   "speed.\n", bcal.skipped ? bcal.skipped : "unavailable");
        } else {
            printf("[binary]   neighbours inside the burn kernel (r < 2 hbar): %.2f mean over "
                   "%lld particles  =>  R/d = %.3f, m = %d particle layers\n",
                   bcal.nngb_mean, bcal.n_particles, bcal.R_over_d, bcal.m_layers);
            printf("[binary]   H_m = %.4f  <-- the factor the SUPERSEDED progress-integral rule "
                   "multiplied the prescribed speed by. It is NOT applied here and nothing "
                   "divides by it; it is printed so that pre-2026-07-28 burning results can be "
                   "reinterpreted (their delivered speed was ~%.2f x their flag).\n",
                   bcal.H_m, bcal.H_m);
            printf("[binary]   DELIVERED / PRESCRIBED = %.4f  (10-90%% over particles: "
                   "%.3f-%.3f, from %lld local 1/|grad t_arrival| fits)\n",
                   bcal.ratio, bcal.ratio_p10, bcal.ratio_p90, bcal.n_grad);
            printf("[binary]   => --burn-speed %.4g km/s DELIVERS %.4g km/s. The residual is "
                   "the first-passage path tortuosity of a disordered particle set (the front "
                   "hops particle to particle, so its path is slightly longer than the straight "
                   "line); it tends to 1 as the kernel widens and is a property of the particle "
                   "distribution, not of the rule.\n",
                   S.burn_v * C_CGS / 1.0e5, bcal.ratio * S.burn_v * C_CGS / 1.0e5);
            if (std::fabs(bcal.ratio - 1.0) > 0.10)
                printf("[binary]   *** WARNING: the delivered front speed is off the prescribed "
                       "one by %.1f%%, which is more than the %.0f%% this configuration should "
                       "show. Something in the front rule or in the particle distribution is not "
                       "what SPEC Sec. 24.6b assumes — treat every converted-mass figure from "
                       "this run as carrying that error. ***\n",
                       100.0 * (bcal.ratio - 1.0), 10.0);
        }
    }
    // ---- SPEC Sec. 25: freeze the baryon invariant ---------------------------
    // Placed here, after the SAME density pass that sets u = u_cold(rho), so the
    // fallback uses the density the run actually starts from rather than the one the
    // star file was written with (compute_forces re-adapts h, so those differ).
    if (S.nbal) {
        if (!nb_inherit) nb_set_from_state(S);
        NBReport r0 = nb_measure(S);
        S.MB0 = r0.MB; S.E_chem0 = r0.E_chem; S.nb_gap0 = r0.gap;
        S.EA_bar0 = r0.EA_bar;
        static const char* SRC[] = { "none", "star_file", "derived_at_load",
                                     "derived_at_load_from_evolved_state" };
        printf("[binary] BARYON LEDGER (SPEC Sec. 25): N_B = %.8g  (M_B_mn = %.8g Msun; "
               "M_sph = %.8g Msun)\n", nb_count(r0.MB, S.nb_mn), r0.MB, Mtot);
        printf("[binary]   NB_source = %s;  m_n = %.10g MeV\n", SRC[S.nb_source & 3], S.nb_mn);
        if (S.nb_source == 2)
            printf("[binary]   NOTE: the star files predate the ledger, so the invariant was "
                   "DERIVED from this run's first density pass and then frozen. Both files "
                   "have t = 0, so the only discrepancy against construction is h "
                   "re-adaptation; d ln(E/A)/d ln rho ~ 0.12 for the bag EOS, so 1%% in rho "
                   "moves N_B by 0.12%%, and it is EXACTLY zero for the rest-mass kinds. "
                   "Rebuild the stars with `star --baryons` to remove even that.\n");
        else if (S.nb_source == 3)
            printf("[binary]   *** WARNING: an input file has t > 0 (t = %.6g / %.6g), i.e. an "
                   "EVOLVED state, and no stored invariant. The baryon numbers in this run "
                   "are DERIVED and DRIFT-PRONE: for the energy-density kinds a compressed "
                   "particle's derived count is up to ~14%% below its value at the surface, "
                   "and that error is baked into the frozen array. Label every baryon figure "
                   "from this run as derived. ***\n", A.t, Bs.t);
        printf("[binary]   sub-surface particles on the zero-pressure E/A floor: %lld "
               "(%.4g%% of M_sph);  nb_gap(0) = %.3e\n",
               S.nb_subsurf, 100.0 * S.nb_subsurf_mfrac, S.nb_gap0);
        printf("[binary]   E_chem(0) = %.10g code (= sum N_B (E/A)^0, the ledger that FALLS); "
               "E/A^0 per species = %.4f / %.4f MeV\n",
               S.E_chem0, S.EA0_spec[0], S.EA0_spec[1]);
        printf("[binary]   WHAT THIS LEDGER DOES NOT SHOW: it does NOT show that the code "
               "conserves baryon number. sum(N_B) is constant BECAUSE IT IS A CONSTANT "
               "ARRAY. The fluid the dynamics evolves has EOS baryon density n_B(rho_i), "
               "and the gap between the two is the nb_gap column — quote it with every "
               "baryon number. Only ROADMAP #8 removes it.\n");
        printf("[binary]   GRAVITATIONAL MASS (SPEC Sec. 25.6): this code has NO NEUTRINO "
               "losses, so the conversion release itself stays in the system and is not a "
               "sink. The ONE sink that is modelled is the GW radiation-reaction drag "
               "(diag column rad_on; it switches off at contact), which removes orbital "
               "energy and therefore does lower M_grav — its time-integrated work is "
               "reported at the end of the run and as gw_drag_energy_removed_Msun. What is "
               "NOT modelled is neutrino escape; run_info.json reports the counterfactual "
               "M_grav_deficit_if_all_release_radiated_Msun = E_burn for that, a STRICT "
               "UPPER BOUND twice over.\n");
    }
    // ---- Sec. 3 fix #4: t=0 baseline for the run-end m/mB bitwise audit ---------
    // Same placement rule as merge mode: AFTER the ledger froze mB (nb_set_from_state
    // above), BEFORE the first step. Binary mode never compacts, but burn_step and
    // the u-clamp run every step — the audit is what certifies they never wrote m/mB.
    S.id0 = S.id; S.m0_audit = S.m; S.mB0_audit = S.mB;
    // Write the initial state, as merge mode does. Without this the first output
    // was at t = dt, so the initial data was not plottable and any check against
    // the E_int(0) printed above compared different rho -- which is exactly how
    // the u_cold tabulation error hid behind a plausible-looking 0.4% offset.
    {
        char nm0[64]; snprintf(nm0, sizeof nm0, "/snap_%04d.bin", snap_idx++);
        write_snapshot(od + nm0, S);
        next_snap = SNAP_DT;
    }
    const double t0wall = (double)clock() / CLOCKS_PER_SEC;
    while (S.t < tmax) {
        const double dt = compute_dt(S);
        CHECK(dt > 0 && std::isfinite(dt), "binary: bad timestep %g at t=%g", dt, S.t);
        kick(S, 0.5 * dt);
        drift(S, dt);
        compute_forces(S);
        // Same placement as merge mode: after the force pass (which fills divv), before
        // the second half-kick, Euler with the global dt, once per step (SPEC Sec. 19).
        // This call was absent, which is what made --visc td inert here.
        if (S.visc_td) update_alpha(S, dt);
        // ROADMAP #7b. Placed here for the same reason as update_alpha: rho, P, cs and
        // u_th are the ones the force pass has just filled, and the deposited energy is
        // in u before the second half-kick reads it. Entirely skipped when burning is
        // off, so the #7 behaviour is untouched bit-for-bit.
        burn_step(S, dt);
        const double sep_now = binary_rad_drag(S, contact, &merged);
        S.E_rad += -S.rad_dEdt * dt;   // SPEC Sec. 25.6; diagnostic — appended E_rad
                                       // diag column (Sec. 3 fix #2) + run_info;
                                       // nothing feeds back into the dynamics
        // Feed the contact latch to the monopole correction: two centres before, one after.
        S.merged_latch = merged;
        if (S.collapsed) {
            printf("[binary] COLLAPSE at t=%.6g: 2m/r reached %.4g, past any equilibrium "
                   "configuration. The TOV-effective potential (ROADMAP #6) has left its "
                   "domain of validity, so the run stops here rather than integrating into "
                   "the divergence. This is the collapse ONSET, computed from the EOS -- not "
                   "a black hole, which would need #8.\n", S.collapse_t, 1.0 - S.tovpot_minfac);
            break;
        }
        kick(S, 0.5 * dt);
        S.t += dt; step++;
        if (S.t >= next_snap) {
            char nm[64]; snprintf(nm, sizeof nm, "/snap_%04d.bin", snap_idx++);
            write_snapshot(od + nm, S);
            next_snap += SNAP_DT;
        }
        {
            ComState a = star_com(S, 0), b = star_com(S, 1);
            const double dx = a.x - b.x, dy = a.y - b.y, dz = a.z - b.z;
            const double sep = std::sqrt(dx * dx + dy * dy + dz * dz);
            const double dvx = a.vx - b.vx, dvy = a.vy - b.vy, dvz = a.vz - b.vz;
            double Ek = 0, Jz = 0, Px = 0, Py = 0, uthmax = 0, Mf = 0;
            // Second time derivative of the reduced quadrupole moment, the same
            // ANALYTIC form merge mode uses (Sec. 7): I''_jk = sum m (2 v_j v_k
            // + x_j a_k + x_k a_j), evaluated from the accelerations that
            // compute_forces() has just filled — no finite differencing. The BH
            // terms of the merge version simply have no counterpart here.
            // These two columns used to be hard-wired to 0.0, so plot_gw.py ran
            // happily on a binary run and drew a flat line: a merger with no
            // waveform at all, which is the one observable you would want.
            double Ixx = 0, Iyy = 0, Ixy = 0;
            for (int i = 0; i < S.N; ++i) {
                const double m = S.m[i];
                Mf += m;
                Ek += 0.5 * m * (S.vx[i] * S.vx[i] + S.vy[i] * S.vy[i] + S.vz[i] * S.vz[i]);
                Jz += m * (S.x[i] * S.vy[i] - S.y[i] * S.vx[i]);
                Px += m * S.vx[i]; Py += m * S.vy[i];
                if (S.uth[i] > uthmax) uthmax = S.uth[i];
                Ixx += m * (2.0 * S.vx[i] * S.vx[i] + 2.0 * S.x[i] * S.ax[i]);
                Iyy += m * (2.0 * S.vy[i] * S.vy[i] + 2.0 * S.y[i] * S.ay[i]);
                Ixy += m * (2.0 * S.vx[i] * S.vy[i] + S.x[i] * S.ay[i] + S.ax[i] * S.y[i]);
            }
            double Eg = 0; for (int i = 0; i < S.N; ++i) Eg += 0.5 * S.m[i] * S.phis[i];
            fprintf(fd, "%.10g,%.6g,%d,%.10g,%.10g,%.10g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,"
                        "%.10g,%.10g,%.10g,%.4g,%.4g,%.6g,%.6g,%d,%.6g",
                    S.t, dt, S.N, Mf, a.M, b.M, a.x, a.y, b.x, b.y, sep,
                    std::sqrt(dvx * dvx + dvy * dvy + dvz * dvz),
                    Ek, Eg, Jz, Px, Py, Ixx - Iyy, 2.0 * Ixy,
                    sep_now > 0 ? 1 : 0, uthmax);
            if (S.thermal) {
                double Eint = 0;
                for (int i = 0; i < S.N; ++i) Eint += S.m[i] * S.u[i];
                fprintf(fd, ",%.12g,%.12g", Eint, S.E_uclamp);
            }
            if (S.visc_td) {
                double asum = 0, amax = 0;
                for (int i = 0; i < S.N; ++i) {
                    asum += S.alphap[i];
                    if (S.alphap[i] > amax) amax = S.alphap[i];
                }
                fprintf(fd, ",%.6g,%.6g", S.N ? asum / S.N : 0.0, amax);
            }
            if (S.burning)
                fprintf(fd, ",%.12g,%.8g,%.12g,%lld", S.burn_M,
                        Mf > 0 ? S.burn_M / Mtot : 0.0, S.burn_E, S.burn_n);
            if (S.nbal) {   // SPEC Sec. 25
                NBReport r = nb_measure(S);
                fprintf(fd, ",%.17g,%.17g,%.10g,%.10g,%.12g,%.6g,%.10g",
                        nb_count(r.MB, S.nb_mn), nb_count(S.burn_NB, S.nb_mn),
                        S.MB0 > 0 ? S.burn_NB / S.MB0 : 0.0,
                        r.EA_bar, r.E_chem, r.gap, r.EA_th);
            }
            {   // Sec. 3 fixes: E_grav_soft (negative binding, the MERGE sign
                // convention — deliberately not this mode's E_selfgrav sign) + E_rad.
                double Egs = 0;
                for (int i = 0; i < S.N; ++i) Egs -= 0.5 * S.m[i] * S.phisoft[i];
                fprintf(fd, ",%.10g,%.12g", Egs, S.E_rad);
            }
            fprintf(fd, "\n");
            if (step % 200 == 0) {
                if (S.burning)
                    printf("[binary] t=%8.3f step=%6d N=%6d sep=%.4g  uth_max=%.3e  "
                           "M_conv=%.5g (%.2f%%)\n", S.t, step, S.N, sep, uthmax,
                           S.burn_M, 100.0 * S.burn_M / Mtot);
                else
                    printf("[binary] t=%8.3f step=%6d N=%6d sep=%.4g  uth_max=%.3e\n",
                           S.t, step, S.N, sep, uthmax);
            }
        }
    }
    write_snapshot(od + "/snap_final.bin", S);
    fclose(fd);
    if (S.burn_diag) {
        fclose(S.burn_diag); S.burn_diag = nullptr;
        const long long nig = S.bn_ig_countdown + S.bn_ig_geom + S.bn_ig_credit;
        printf("[binary] IGNITION CHANNELS (ROADMAP #7b diagnostic), %lld ignitions:\n", nig);
        if (nig > 0) {
            printf("[binary]   countdown       %8lld  (%.2f%%)  <- the prescribed front: the "
                   "gap already carried was eaten by v_burn*dt\n",
                   S.bn_ig_countdown, 100.0 * S.bn_ig_countdown / nig);
            printf("[binary]   arrival_geom    %8lld  (%.2f%%)  <- a converted neighbour "
                   "appeared within v_burn*dt this step\n",
                   S.bn_ig_geom, 100.0 * S.bn_ig_geom / nig);
            printf("[binary]   arrival_credit  %8lld  (%.2f%%)  <- farther out, but its "
                   "sub-step over-run credit closed the gap\n",
                   S.bn_ig_credit, 100.0 * S.bn_ig_credit / nig);
            printf("[binary]   ignited on the FIRST step a source was ever in the kernel: "
                   "%lld (%.2f%%)\n", S.bn_ig_first, 100.0 * S.bn_ig_first / nig);
            if (S.bd_chi_n > 0)
                printf("[binary]   mean chi = elapsed / (r_first/v_burn) = %.4g over %lld "
                       "ignitions. chi = 1 means the countdown set the pace; chi << 1 means "
                       "the front arrived faster than v_burn could carry it.\n",
                       S.bd_chi_sum / (double)S.bd_chi_n, S.bd_chi_n);
            if (S.bn_ig_countdown < nig / 2)
                printf("[binary]   *** MOST IGNITIONS ARE NOT COUNTDOWN-DRIVEN. In this "
                       "configuration --burn-speed is NOT the parameter controlling the "
                       "converted mass; the interface is being advected through the "
                       "unconverted material faster than the prescribed front propagates. "
                       "Do not describe this run's conversion history as a front at "
                       "%.4g km/s. ***\n", S.burn_v * C_CGS / 1.0e5);
        }
    }
    const double wall = (double)clock() / CLOCKS_PER_SEC - t0wall;
    printf("[binary] done: t=%.6g  N=%d  steps=%d  wall=%.1f s\n", S.t, S.N, step, wall);
    // ---- Sec. 3 fix #4: run-end m/mB bitwise audit vs t=0, by particle id ------
    // Verdict computed before run_info so it is in the file; the hard CHECK comes
    // after the receipts are on disk (below the run_info block).
    long long audit_n = 0; int audit_bad = -1;
    const bool audit_pass = audit_m_mB_bitwise(S, &audit_n, &audit_bad);
    {
        FILE* f = fopen((od + "/run_info.json").c_str(), "w");
        CHECK(f, "binary: cannot open run_info.json in %s", outdir);
        string s0(f0), s1(f1);
        std::replace(s0.begin(), s0.end(), '\\', '/');
        std::replace(s1.begin(), s1.end(), '\\', '/');
        fprintf(f, "{\n  \"mode\": \"binary\",\n  \"star0\": \"%s\",\n  \"star1\": \"%s\",\n"
                   "  \"eos0\": \"%s\",\n  \"eos1\": \"%s\",\n  \"mixeos\": %d,\n"
                   "  \"nstar\": 2,\n  \"no_burning\": %d,\n  \"snapshot_version\": %d,\n"
                   "  \"N_initial\": %d,\n  \"N_final\": %d,\n"
                   "  \"M_star0\": %.12g,\n  \"M_star1\": %.12g,\n  \"M_total\": %.12g,\n"
                   "  \"R99_star0\": %.8g,\n  \"R99_star1\": %.8g,\n  \"contact_sep\": %.8g,\n"
                   "  \"r_i\": %.8g,\n  \"ri_frac\": %g,\n  \"Omega0\": %.10g,\n  \"P_orb\": %.8g,\n"
                   "  \"t_insp\": %.8g,\n  \"t_rad\": %.8g,\n  \"tmax\": %.8g,\n  \"t_end\": %.8g,\n"
                   "  \"merged\": %d,\n  \"thermal\": %d,\n  \"gamma_th\": %.10g,\n"
                   "  \"gamma_th_b\": %.10g,\n  \"visc\": \"%s\",\n  \"balsara\": %d,\n"
                   // alphamin/alphamax are recorded as merge does. They were accepted but
                   // NOT written, leaving the only two knobs of the mode's default scheme
                   // without a receipt — the same class of omission that let --visc td run
                   // inert while run_info still claimed "visc": "td".
                   "  \"cond_alpha\": %.10g,\n  \"alphamin\": %g,\n  \"alphamax\": %g,\n"
                   // Thermal clamp accounting, as merge records it. Without these three the
                   // u >= 0 clamp fired with no trace at all.
                   "  \"u_kicks\": %lld,\n  \"u_clamps\": %lld,\n  \"E_uclamp\": %.12g,\n"
                   "  \"alpha\": %g,\n  \"beta\": %g,\n"
                   "  \"rad_enabled\": %d,\n"
                   // SPEC Sec. 25.6: the ONE energy sink this code models. Written
                   // unconditionally (not only with --baryons) because "no energy leaves
                   // this system" is false on any run with rad_enabled = 1, ledger or no
                   // ledger. Time-integrated prescribed drag work, first order in dt.
                   "  \"gw_drag_energy_removed_Msun\": %.12g,\n"
                   "  \"gw_drag_is_an_energy_sink\": 1,\n"
                   // Sec. 3 fix #4 (2026-07-29): m/mB bitwise-audit verdict.
                   "  \"m_mB_bitwise_audit_pass\": %d,\n"
                   "  \"m_mB_bitwise_audit_particles\": %lld,\n"
                   "  \"steps\": %d,\n  \"wall_seconds\": %.2f,\n"
                   // ---- ROADMAP #7b ------------------------------------------------
                   // M_converted is a MASS. There is deliberately no converted-baryon
                   // number here: n_B(rho) is well defined pointwise, but a per-particle
                   // baryon count built as n_B(rho_i) m_i/rho_i is NOT constant along a
                   // trajectory in the energy-density formulation (it drops 14% when a
                   // quark particle is compressed from rho0 to 1.4e15 g/cc), so a global
                   // baryon budget would be a fabricated number. Mass is exact.
                   "  \"burning\": %d,\n  \"burn_possible\": %d,\n"
                   "  \"burn_from_spec\": %d,\n  \"burn_to_spec\": %d,\n"
                   "  \"burn_EoverA_product_MeV\": %.10g,\n"
                   "  \"burn_match\": \"%s\",\n  \"burn_speed_arg\": \"%s\",\n"
                   "  \"burn_speed_code\": %.10g,\n  \"burn_speed_kms\": %.10g,\n"
                   "  \"burn_front_resolution_limited\": %d,\n"
                   "  \"burn_threshold_code\": %.10g,\n  \"burn_threshold_gcc\": %.10g,\n"
                   "  \"burn_threshold_from_eos\": %d,\n  \"burn_mN_MeV\": %.10g,\n"
                   "  \"M_converted\": %.12g,\n  \"M_converted_frac\": %.10g,\n"
                   "  \"N_converted\": %lld,\n  \"n_endothermic_refused\": %lld,\n"
                   "  \"E_burn\": %.12g,\n  \"burn_t_first\": %.8g,\n"
                   "  \"burn_dEA_mean_MeV\": %.8g,\n  \"burn_dEA_min_MeV\": %.8g,\n"
                   "  \"burn_dEA_max_MeV\": %.8g,\n"
                   "  \"burn_release_is_upper_bound_no_neutrino_losses\": 1",
                s0.c_str(), s1.c_str(), w0.c_str(), w1.c_str(), (int)S.mixeos,
                (int)no_burning, S.nbal ? 5 : 4,
                N_initial, S.N, M0, M1, Mtot, R0, R1, contact,
                // Record the EFFECTIVE ratio, not the flag value: with --ri overriding
                // --ri-frac the two used to disagree in the same file ("r_i": 30 beside
                // "ri_frac": 3), so a reader could not tell which one the run used.
                ri, ri / contact, Om0, Porb, t_insp, S.t_rad, tmax, S.t, (int)merged,
                (int)S.thermal, S.gamma_th, S.gth_b, S.visc_td ? "td" : "const",
                (int)S.balsara, S.cond_alpha, S.alphamin, S.alphamax,
                S.n_ukick, S.n_uclamp, S.E_uclamp,
                alpha, beta, (int)S.do_rad, S.E_rad,
                (int)audit_pass, audit_n, step, wall,
                (int)S.burning, (int)burn_possible, burn_from, burn_to, EA_product,
                S.burn_match ? "nb" : "p", bspeed, S.burn_v,
                S.burn_v * C_CGS / 1.0e5, (int)S.burn_reslim,
                S.burn_thresh, S.burn_thresh * RHOU_CGS, (int)(!S.burn_thresh_override),
                S.burn_mN, S.burn_M, Mtot > 0 ? S.burn_M / Mtot : 0.0,
                S.burn_n, S.burn_n_endo, S.burn_E, S.burn_t0,
                S.burn_M > 0 ? S.burn_dEA_sum / S.burn_M : 0.0,
                S.burn_n ? S.burn_dEA_min : 0.0, S.burn_n ? S.burn_dEA_max : 0.0);
        // ---- ROADMAP #7b: the front-speed calibration, in the file as well as on
        // stdout. Gated on S.burning so a non-burning run's run_info.json is unchanged.
        // burn_delivered_speed_kms is the number to quote in a paper; burn_speed_kms is
        // only what was ASKED FOR. burn_H_m_superseded_rule_factor is what a result
        // produced before 2026-07-28 must be multiplied by to recover its true speed.
        if (S.burning) {
            fprintf(f, ",\n  \"burn_calibration_measured\": %d,\n", (int)bcal.ok);
            if (bcal.ok)
                fprintf(f, "  \"burn_calib_nngb_mean\": %.6g,\n"
                           "  \"burn_calib_R_over_d\": %.6g,\n"
                           "  \"burn_calib_m_layers\": %d,\n"
                           "  \"burn_H_m_superseded_rule_factor\": %.6g,\n"
                           "  \"burn_delivered_over_prescribed\": %.6g,\n"
                           "  \"burn_delivered_over_prescribed_p10\": %.6g,\n"
                           "  \"burn_delivered_over_prescribed_p90\": %.6g,\n"
                           "  \"burn_delivered_speed_kms\": %.6g,\n"
                           "  \"burn_calib_n_particles\": %lld,\n"
                           "  \"burn_calib_n_gradient_fits\": %lld",
                        bcal.nngb_mean, bcal.R_over_d, bcal.m_layers, bcal.H_m,
                        bcal.ratio, bcal.ratio_p10, bcal.ratio_p90,
                        bcal.ratio * S.burn_v * C_CGS / 1.0e5,
                        bcal.n_particles, bcal.n_grad);
            else
                fprintf(f, "  \"burn_calibration_skipped_because\": \"%s\"",
                        bcal.skipped ? bcal.skipped : "unavailable");
        }
        // ---- SPEC Sec. 25: the baryon ledger -----------------------------------
        // Naming rule: every name states its definition or is unmistakable. Nothing
        // is called "mass" without saying WHICH mass, and nothing is called
        // "gravitational" without the counterfactual attached.
        if (S.nbal) {
            NBReport r = nb_measure(S);
            static const char* SRC[] = { "none", "star_file", "derived_at_load",
                                         "derived_at_load_from_evolved_state" };
            const double NB = nb_count(r.MB, S.nb_mn);
            const double NB0 = nb_count(S.MB0, S.nb_mn);
            fprintf(f, ",\n  \"baryon_ledger\": 1,\n"
                       "  \"NB_source\": \"%s\",\n  \"mN_MeV\": %.12g,\n"
                       "  \"MEV_PER_CODE_MASS\": %.17g,\n"
                       "  \"N_B\": %.17g,\n  \"N_B_initial\": %.17g,\n"
                       "  \"NB_conservation_rel_err\": %.6g,\n"
                       "  \"M_B_mn\": %.17g,\n  \"M_sph\": %.12g,\n"
                       "  \"N_B_conv\": %.17g,\n  \"f_B_conv\": %.12g,\n"
                       "  \"M_converted_frac_mass\": %.12g,\n"
                       "  \"dEA_mean_baryon_MeV\": %.10g,\n"
                       "  \"E_chem_initial\": %.12g,\n  \"E_chem_final\": %.12g,\n"
                       "  \"E_chem_drop\": %.12g,\n  \"E_chem_drop_minus_E_burn\": %.12g,\n"
                       "  \"E_release_baryon_ledger\": %.12g,\n"
                       "  \"E_burn_minus_E_release_coldcurve_rebasing\": %.12g,\n"
                       "  \"EA_bar_cold_MeV\": %.10g,\n  \"EA_th_per_baryon_MeV\": %.10g,\n"
                       // SPEC Sec. 25.5: the cold-E/A fall, split. Without the frozen-
                       // species counterfactual the PdV term reads as release.
                       "  \"EA_bar_cold_initial_MeV\": %.10g,\n"
                       "  \"EA_bar_cold_frozen_species_MeV\": %.10g,\n"
                       "  \"EA_fall_total_MeV\": %.10g,\n"
                       "  \"EA_fall_from_conversion_MeV\": %.10g,\n"
                       "  \"EA_fall_from_state_change_MeV\": %.10g,\n"
                       "  \"EA_zeroP_spec0_MeV\": %.10g,\n  \"EA_zeroP_spec1_MeV\": %.10g,\n"
                       "  \"nb_gap\": %.8g,\n  \"nb_gap_initial\": %.8g,\n"
                       "  \"NB_sub_surface_particles\": %lld,\n"
                       "  \"NB_sub_surface_massfrac\": %.8g,\n"
                       // The gravitational-mass keys are deliberately adjacent so none can
                       // be quoted alone. SPEC Sec. 25.6: the two sinks are DIFFERENT.
                       // M_grav_change_in_this_code is NOT zero on any run with the drag
                       // enabled — it is minus the drag work, which is energy that really
                       // left. Only the NEUTRINO channel is unmodelled.
                       "  \"neutrino_losses_modelled\": 0,\n"
                       "  \"M_grav_change_from_neutrinos_in_this_code\": 0,\n"
                       "  \"M_grav_change_in_this_code\": %.12g,\n"
                       "  \"M_grav_change_note\": \"= -gw_drag_energy_removed_Msun: the "
                       "GW radiation-reaction drag is a real, modelled energy sink and it "
                       "lowers M_grav. The conversion release is NOT a sink; it moves "
                       "energy between ledgers inside the system\",\n"
                       "  \"M_grav_deficit_if_all_release_radiated_Msun\": %.12g,\n"
                       "  \"M_grav_deficit_is_strict_upper_bound\": 1,\n"
                       "  \"ledger_shows_hydro_conserves_baryons\": 0,\n"
                       "  \"M_sph_is_currency_mixed_across_species\": %d\n}\n",
                    SRC[S.nb_source & 3], S.nb_mn, MEV_PER_CODE_MASS,
                    NB, NB0,
                    S.MB0 > 0 ? std::fabs(r.MB + S.MB_acc - S.MB0) / S.MB0 : 0.0,
                    r.MB, Mtot,
                    nb_count(S.burn_NB, S.nb_mn), S.MB0 > 0 ? S.burn_NB / S.MB0 : 0.0,
                    Mtot > 0 ? S.burn_M / Mtot : 0.0,
                    S.burn_NB > 0 ? S.burn_dEA_NB_sum / S.burn_NB : 0.0,
                    S.E_chem0, r.E_chem, S.E_chem_drop, S.E_chem_drop - S.burn_E,
                    S.burn_dEA_NB_sum / S.nb_mn,
                    S.burn_E - S.burn_dEA_NB_sum / S.nb_mn,
                    r.EA_bar, r.EA_th,
                    S.EA_bar0, r.EA_bar_frozen, S.EA_bar0 - r.EA_bar,
                    r.EA_bar_frozen - r.EA_bar, S.EA_bar0 - r.EA_bar_frozen,
                    S.EA0_spec[0], S.EA0_spec[1],
                    r.gap, S.nb_gap0, S.nb_subsurf, S.nb_subsurf_mfrac,
                    -S.E_rad, S.burn_E, (int)S.mixeos);
        } else {
            fprintf(f, "\n}\n");
        }
        fclose(f);
    }
    // Sec. 3 fix #4: verdict on stdout, then the hard CHECK (receipts are on disk).
    printf("[binary] m/mB BITWISE AUDIT (Sec. 3 fix #4): %s — %lld surviving particles "
           "matched by id; m and mB bit-identical to their t=0 copies\n",
           audit_pass ? "PASS" : "FAIL", audit_n);
    CHECK(audit_pass, "m/mB bitwise audit FAILED (first offending id %d, %lld survivors "
          "checked): a surviving particle's m or mB differs bit-for-bit from t=0, or its "
          "id is not in the t=0 baseline. Something WROTE the constant arrays during "
          "evolution (docs/NEWTONIAN_MASS_LEDGER.md Sec. 3, fix #4).", audit_bad, audit_n);
    if (S.thermal)
        printf("[binary] thermal: E_uclamp=%.6g  u clamps %lld / %lld kicks (%.4g%%)\n",
               S.E_uclamp, S.n_uclamp, S.n_ukick,
               S.n_ukick ? 100.0 * (double)S.n_uclamp / (double)S.n_ukick : 0.0);
    if (S.burning) {
        printf("[binary] BURNING (ROADMAP #7b): converted MASS %.6g / %.6g Msun = %.3f%% "
               "of the system (%lld particles), first conversion at t = %.6g\n",
               S.burn_M, Mtot, 100.0 * S.burn_M / Mtot, S.burn_n, S.burn_t0);
        if (S.burn_n)
            printf("[binary]   release Delta(E/A) = %.3f MeV/baryon mass-weighted mean "
                   "(range %.3f - %.3f); energy deposited into u: E_burn = %.6g code\n",
                   S.burn_dEA_sum / std::max(S.burn_M, 1e-300), S.burn_dEA_min,
                   S.burn_dEA_max, S.burn_E);
        if (S.burn_n_endo)
            printf("[binary]   %lld conversions REFUSED as locally endothermic "
                   "(Delta(E/A) <= 0 at that density): the quark state costs more per "
                   "baryon there, so it does not proceed spontaneously\n", S.burn_n_endo);
        printf("[binary]   E_burn is an UPPER BOUND on the retained release: this code has "
               "no neutrino losses, and matter at these temperatures cools by neutrinos on "
               "a timescale competitive with the dynamical one.\n");
        printf("[binary]   Energy closure must be quoted against E_tot - E_burn (the release "
               "is a source term, not a conservation violation); E_uclamp is the separate "
               "clamp injection.\n");
        if (S.burn_reslim)
            printf("[binary]   *** the front speed in this run was RESOLUTION-SET "
                   "(--burn-speed contact), not physical ***\n");
        if (S.burn_M <= 0.0)
            printf("[binary]   NOTE: nothing converted. Either the stars never touched, or "
                   "the front speed is too slow to cross a particle spacing within tmax.\n");
    }
    if (S.nbal) {   // SPEC Sec. 25
        NBReport r = nb_measure(S);
        printf("[binary] BARYON LEDGER (SPEC Sec. 25)\n");
        printf("[binary]   N_B = %.10g  (initial %.10g; relative change %.3e — this is a sum "
               "over a CONSTANT ARRAY, so it is a check on the bookkeeping, not on the "
               "hydrodynamics)\n", nb_count(r.MB, S.nb_mn), nb_count(S.MB0, S.nb_mn),
               S.MB0 > 0 ? std::fabs(r.MB + S.MB_acc - S.MB0) / S.MB0 : 0.0);
        if (S.burning)
            printf("[binary]   converted: f_B = %.6f of the BARYONS vs f_M = %.6f of M_sph. "
                   "They differ because the two species price mass in different currencies "
                   "(E/A^0 = %.2f vs %.2f MeV); f_M is the currency-mixed one.\n",
                   S.MB0 > 0 ? S.burn_NB / S.MB0 : 0.0, Mtot > 0 ? S.burn_M / Mtot : 0.0,
                   S.EA0_spec[S.burn_from & 1], S.EA0_spec[S.burn_to & 1]);
        // "total unchanged" was WRONG here and it is the one sentence a reader quotes:
        // the fall and the deposit price the SAME conversion at two different points
        // (zero pressure vs the local matching condition at the front, plus the
        // cold-curve rebasing term), so they differ by a structural residual of a few
        // percent that the next line quantifies.
        printf("[binary]   THE SPLIT (the physical result, and what was previously "
               "invisible): E_chem %.10g -> %.10g (fall %.10g); E_int catches E_burn = "
               "%.10g. The two differ by %.6g (%.2f%%) because they price the same "
               "conversion at ZERO PRESSURE and AT THE FRONT respectively — see the next "
               "line, and note that neither is an energy leaving the system.\n",
               S.E_chem0, r.E_chem, S.E_chem_drop, S.burn_E,
               S.E_chem_drop - S.burn_E,
               S.burn_E != 0.0 ? 100.0 * (S.E_chem_drop - S.burn_E) / S.burn_E : 0.0);
        // Three energies, all printed, and their residuals — because they are three
        // different quantities and quoting any one of them as "the release" is the
        // mistake this section exists to stop (T25-h).
        //   E_release  = sum_conv N_B Delta(E/A), the chemical release AT THE FRONT,
        //                evaluated with the run's matching condition. It is an
        //                IDENTITY given the invariant, not a measurement (T25-e).
        //   E_burn     = what actually landed in u, which also carries the cold-curve
        //                rebasing term of SPEC Sec. 24.3.
        //   E_chem_drop= the fall of the zero-pressure chemical ledger.
        const double E_release = S.burn_dEA_NB_sum / S.nb_mn;
        printf("[binary]   THREE ENERGIES, none of which is the others: E_release "
               "(sum N_B dEA at the front) = %.10g; E_burn (what landed in u) = %.10g, "
               "difference %.6g = the cold-curve rebasing term of SPEC Sec. 24.3; "
               "E_chem_drop (zero-pressure ledger) = %.10g, residual against E_burn "
               "%.6g.\n", E_release, S.burn_E, S.burn_E - E_release,
               S.E_chem_drop, S.E_chem_drop - S.burn_E);
        if (S.burn_NB > 0.0)
            printf("[binary]   dEA_mean_baryon = %.4f MeV/baryon (BARYON-weighted). The "
                   "pre-existing burn_dEA_mean_MeV = %.4f is MASS-weighted; the two are "
                   "algebraically identical for nuclear -> quark and are NOT for "
                   "quark-on-quark.\n", S.burn_dEA_NB_sum / S.burn_NB,
                   S.burn_M > 0 ? S.burn_dEA_sum / S.burn_M : 0.0);
        // The cold-E/A fall has TWO components and only one of them is the conversion.
        // Freezing each particle's species at its t=0 value and re-evaluating at the
        // CURRENT rho isolates the PdV/state-change part, which is not a release.
        printf("[binary]   E/A (cold, baryon-weighted) %.4f -> %.4f MeV/baryon, fall %.4f. "
               "DECOMPOSED: %.4f MeV/baryon is CONVERSION (species change at fixed rho) and "
               "%.4f MeV/baryon (%.1f%%) is the state change of the expanding remnant at "
               "frozen species — PdV, not release. Reading the whole fall as release "
               "over-states the conversion.\n",
               S.EA_bar0, r.EA_bar, S.EA_bar0 - r.EA_bar,
               r.EA_bar_frozen - r.EA_bar, S.EA_bar0 - r.EA_bar_frozen,
               (S.EA_bar0 - r.EA_bar) != 0.0
                   ? 100.0 * (S.EA_bar0 - r.EA_bar_frozen) / (S.EA_bar0 - r.EA_bar) : 0.0);
        printf("[binary]   nb_gap = %+.4f (was %+.4f at t=0): the EOS-derived baryon content "
               "against the invariant. NOT noise, and NOT mainly compression — it is a STEP "
               "injected at conversion by the density-convention reinterpretation of SPEC "
               "Sec. 24.1 (measured: ~98%% of the gap comes from converted material, ~2%% "
               "from compression of never-converted matter). It is the modelling error bar "
               "on every baryon number above; identically 0 only for the rest-mass kinds, "
               "and only ROADMAP #8 removes it.\n", r.gap, S.nb_gap0);
        printf("[binary]   GRAVITATIONAL MASS, the two sinks kept apart (SPEC Sec. 25.6). "
               "(1) MODELLED: the GW radiation-reaction drag removed %.6g Msun c^2 (%.3g erg) "
               "of orbital energy up to contact — energy DID leave, so M_grav fell by that "
               "much. The conversion release is NOT a sink: it moves energy from the chemical "
               "ledger into u, inside the system. (2) NOT MODELLED: there are no neutrino "
               "losses anywhere in this code. If the ENTIRE retained release escaped as "
               "neutrinos M_grav would fall by a further %.6g Msun (%.3g erg) — a "
               "counterfactual and a STRICT UPPER BOUND (the escape fraction is below 1, and "
               "the retained release is itself an upper bound, Sec. 24.8).\n",
               S.E_rad, S.E_rad * GMSUN_CGS / G_CGS * C_CGS * C_CGS,
               S.burn_E, S.burn_E * GMSUN_CGS / G_CGS * C_CGS * C_CGS);
    }
    printf("[binary] wrote %s (diag.csv, run_info.json, %d snapshots)\n", outdir, snap_idx + 1);
    return 0;
}

// =============================================================== testorbit mode
static int mode_testorbit(int argc, char** argv) {
    Pot pot;
    const char* pots = argval(argc, argv, "--pot", "pw");
    CHECK(!strcmp(pots, "pw") || !strcmp(pots, "kl"), "--pot must be pw|kl (got '%s')", pots);
    pot.kind = strcmp(pots, "kl") ? 0 : 1;
    double M = atof(argval(argc, argv, "--mbh", "6.6667"));
    double r0 = atof(argval(argc, argv, "--r0", "0"));
    double vfrac = atof(argval(argc, argv, "--vphi-frac", "1.0"));
    double tmax = atof(argval(argc, argv, "--tmax", "2000"));
    CHECK(r0 > 0, "testorbit: --r0 <code units> required");
    double rg = 2.0 * M;
    CHECK(r0 > rg, "r0 must exceed r_g = %g", rg);

    double vc = pot.vcirc(M, r0);
    double Om_th = pot.Omega(M, r0);
    double k2 = pot.kappa2(M, r0);
    double kap_th = (k2 > 0) ? std::sqrt(k2) : 0.0;
    double P_th = 2.0 * PI / Om_th;
    double dt = atof(argval(argc, argv, "--dt", "0"));
    if (dt <= 0) dt = P_th / 200000.0;

    printf("[testorbit] pot=%s M=%.6g r_g=%.6g  r0=%.6g (%.4g r_g)\n",
           pot.kind ? "KL" : "PW", M, rg, r0, r0 / rg);
    printf("[testorbit] v_circ=%.8g  v_phi=%.8g (frac %.6g)\n", vc, vc * vfrac, vfrac);
    printf("[testorbit] theory: Omega=%.8g  P=%.6g  kappa^2=%.6g  kappa=%.8g  kappa/Omega=%.6f\n",
           Om_th, P_th, k2, kap_th, kap_th / Om_th);
    printf("[testorbit] dt=%.6g  tmax=%.6g (%.3g orbits)\n", dt, tmax, tmax / P_th);

    double x = r0, y = 0, vx = 0, vy = vc * vfrac;
    auto acc = [&](double X, double Y, double& AX, double& AY) {
        double s = std::sqrt(X * X + Y * Y);
        double a = pot.amag(M, s) / s;
        AX = -a * X; AY = -a * Y;
    };
    double axc, ayc; acc(x, y, axc, ayc);
    double E0 = 0.5 * (vx * vx + vy * vy) + pot.phi(M, r0);
    double maxdE = 0;
    double rmin = r0, rmax = r0;
    double phi_acc = 0, xp = x, yp = y;
    double drdt_prev = 0;
    vector<double> t_peri, r_peri, t_apo, r_apo;
    double t = 0;
    bool plunged = false; double t_plunge = 0;
    long long nstep = (long long)std::ceil(tmax / dt);
    for (long long s = 0; s < nstep; ++s) {
        vx += 0.5 * dt * axc; vy += 0.5 * dt * ayc;
        x += dt * vx; y += dt * vy;
        acc(x, y, axc, ayc);
        vx += 0.5 * dt * axc; vy += 0.5 * dt * ayc;
        t += dt;
        double r = std::sqrt(x * x + y * y);
        if (r <= 1.02 * rg) { plunged = true; t_plunge = t; break; }
        double E = 0.5 * (vx * vx + vy * vy) + pot.phi(M, r);
        maxdE = std::max(maxdE, std::fabs(E - E0));
        rmin = std::min(rmin, r); rmax = std::max(rmax, r);
        // angle accumulation
        double cross = xp * y - yp * x, dot = xp * x + yp * y; // z of r_prev x r
        phi_acc += std::atan2(cross, dot); // ccw positive
        xp = x; yp = y;
        // apsis detection via radial velocity sign change
        double drdt = (x * vx + y * vy) / r;
        if (s > 0) {
            if (drdt_prev < 0 && drdt >= 0) { t_peri.push_back(t); r_peri.push_back(r); }
            if (drdt_prev > 0 && drdt <= 0) { t_apo.push_back(t); r_apo.push_back(r); }
        }
        drdt_prev = drdt;
    }
    printf("[testorbit] integrated to t=%.6g\n", t);
    if (plunged) {
        printf("[testorbit] PLUNGED through 1.02 r_g at t=%.6g  (%.4g orbits)\n", t_plunge, t_plunge / P_th);
    }
    printf("[testorbit] energy: E0=%.10g  max|dE|/|E0| = %.3e\n", E0, maxdE / std::fabs(E0));
    printf("[testorbit] r range: [%.8g, %.8g]  excursion (rmax-rmin)/r0 = %.3e\n", rmin, rmax, (rmax - rmin) / r0);
    double Om_meas = phi_acc / t;
    printf("[testorbit] measured Omega = %.8g  (theory %.8g, err %.2e)\n",
           Om_meas, Om_th, std::fabs(Om_meas - Om_th) / Om_th);
    if (t_peri.size() >= 3) {
        double Tr = (t_peri.back() - t_peri.front()) / (t_peri.size() - 1);
        double kap_m = 2.0 * PI / Tr;
        printf("[testorbit] apsides: %zu pericentres  r_peri[0]=%.6g  r_apo[0]=%.6g\n",
               t_peri.size(), r_peri.empty() ? 0.0 : r_peri[0], r_apo.empty() ? 0.0 : r_apo[0]);
        printf("[testorbit] measured kappa = %.8g  kappa/Omega = %.6f  (theory %.6f, err %.2e)\n",
               kap_m, kap_m / Om_meas, kap_th / Om_th,
               (kap_th > 0) ? std::fabs(kap_m / Om_meas - kap_th / Om_th) / (kap_th / Om_th) : 0.0);
    } else {
        printf("[testorbit] fewer than 3 pericentres detected (near-circular orbit)\n");
    }
    return 0;
}

// ================= ROADMAP #7b: burn_step() ITSELF on frozen positions ==========
// WHY THIS MODE EXISTS. Both existing measurements of the delivered front speed
// RE-IMPLEMENT the countdown rule: burn_calibrate() above re-implements it in C++ and
// the external validator re-implements it in Python. Both agree with each other and
// both say the rule delivers v_burn. NEITHER OF THEM CALLS burn_step(). So what was
// validated is the RULE, not the shipped code that is supposed to embody it — and the
// bug this whole item is about (v * H_m instead of v) lived in exactly that gap for
// weeks. A re-implementation that happens to be right cannot certify the original.
//
// WHAT THIS DOES. It runs the REAL burn_step(), on FROZEN positions, with gravity and
// hydrodynamics switched off by simply never calling compute_forces(), kick() or
// drift() again after the single initial pass that sets h and rho. One star is loaded;
// a half-space of it is tagged converted as the seed; burn_step() is then called at a
// fixed dt and S.t is recorded at every spec flip. The delivered speed is
// 1/|grad t_ignite|, least-squares over each particle's own kernel — the SAME local
// estimator burn_calibrate uses, so the two numbers are directly comparable and the
// only difference between them is which code advanced the front.
//
// The seed's bgap stays BURN_GAP_NONE, so it carries zero credit, exactly as the seed
// star does in a real run. Positions never move, so there is no advection channel here
// at all: this measures the front rule in isolation, which is the point.
static int mode_burnprobe(int argc, char** argv) {
    const char* f0 = argval(argc, argv, "--star0", nullptr);
    const char* f1 = argval(argc, argv, "--star1", nullptr);
    const char* out = argval(argc, argv, "--out", nullptr);
    CHECK(f0 && f1,
          "burnprobe: --star0 <consumed-species star> and --star1 <product-species star> "
          "are both required. Only star0's PARTICLES are used; star1 is read for its EOS "
          "sidecar, which supplies the material the front converts into.");
    const char* bspeed = argval(argc, argv, "--burn-speed", "9000");
    const char* bmatch = argval(argc, argv, "--burn-match", "p");
    CHECK(!strcmp(bmatch, "p") || !strcmp(bmatch, "nb"), "--burn-match must be p or nb");
    // dt as a fraction of (mean nearest-neighbour distance / v). The rule is dt-
    // independent by construction; this is exposed so that can be TESTED, not assumed.
    const double dtfrac = atof(argval(argc, argv, "--dt-frac", "0.25"));
    CHECK(dtfrac > 0.0 && dtfrac <= 2.0, "--dt-frac must be in (0,2] (got %g)", dtfrac);
    // ABSOLUTE dt, overriding --dt-frac. This is the axis that actually distinguishes
    // two prescribed speeds: with dt tied to d/v the sweep is EXACTLY invariant under
    // v -> k v, t -> t/k, so two speeds at fixed --dt-frac are the same computation in
    // rescaled time and carry no independent information (the same degeneracy
    // burn_calibrate has). A live run sets dt from the CFL condition, not from v, so
    // --dt is the setting under which the two speeds are genuinely different runs.
    const bool dt_abs_set = arghas(argc, argv, "--dt");
    const double dt_abs = atof(argval(argc, argv, "--dt", "0"));
    CHECK(!dt_abs_set || dt_abs > 0.0, "--dt must be a positive code time (got %g)", dt_abs);
    // Where the seeding plane sits along the sweep axis, in mean kernel diameters from
    // the low edge. Everything below it is the converted half-space.
    const double seedh = atof(argval(argc, argv, "--seed-h", "2.0"));
    CHECK(seedh > 0.0, "--seed-h must be positive (got %g)", seedh);
    const double gammath = atof(argval(argc, argv, "--gammath", "1.75"));
    const double burn_mN = atof(argval(argc, argv, "--burn-mN", "939.56542052"));

    Sim S;
    CHECK(read_snapshot(f0, S), "burnprobe: cannot read star file %s", f0);
    CHECK(S.N > 200, "burnprobe: need more than 200 particles (got %d)", S.N);
    EOS e0, e1; string w0, w1;
    CHECK(eos_from_sidecar(f0, e0, &w0), "burnprobe: no usable EOS from %s.json", f0);
    CHECK(eos_from_sidecar(f1, e1, &w1), "burnprobe: no usable EOS from %s.json", f1);
    CHECK(e1.is_quark(),
          "burnprobe: --star1 must supply a self-bound QUARK EOS (the product species); "
          "got '%s'. There is nothing for nuclear matter to convert into otherwise.",
          w1.c_str());
    printf("[burnprobe] body   : %s  N=%d  (%s)\n", f0, S.N, w0.c_str());
    printf("[burnprobe] product: %s        (%s)\n", f1, w1.c_str());

    S.binary = false; S.hasBH = false; S.nstar = 1;
    S.eos = e0; S.eos_b = e1; S.mixeos = true;
    S.spec.assign(S.N, 0); S.star.assign(S.N, 0);
    S.bgap.assign(S.N, BURN_GAP_NONE);
    S.burn_from = 0; S.burn_to = 1;
    S.thermal = true; S.gamma_th = gammath; S.gth_b = gammath;
    S.visc_td = false; S.balsara = false; S.cond_alpha = 0.0;
    S.alpha = 1.0; S.beta = 2.0; S.do_acc = false; S.do_rad = false;
    S.nbal = false;                       // the ledger is not what is being measured here
    S.mB.assign(S.N, 0.0);
    S.t = 0.0;
    S.burn_mN = burn_mN;
    S.burn_match = !strcmp(bmatch, "nb") ? 1 : 0;
    S.burning = true;
    S.burn_v_cs = false; S.burn_reslim = false;
    {
        double kms = atof(bspeed);
        CHECK(kms > 0.0 && std::isfinite(kms),
              "burnprobe: --burn-speed must be a positive speed in km/s (got '%s'). "
              "det/contact/defl are not accepted: there is no single prescribed speed to "
              "compare the delivered one against.", bspeed);
        S.burn_v = kms * 1.0e5 / C_CGS;
        CHECK(S.burn_v < 1.0, "burnprobe: --burn-speed %g km/s exceeds c", kms);
    }
    CHECK(e0.kind == 2,
          "burnprobe: the consumed species needs the piecewise-polytrope crust to give a "
          "neutron-drip threshold from the EOS itself (kind 2); got kind %d.", e0.kind);
    S.burn_thresh = e0.ppB[PP_IDRIP];

    // ---- ONE force pass, to get the h (hence the burn kernel) and rho the rule will
    // see. u is then set to u_cold(rho) from the SAME pass that produced rho, so
    // u_th = 0 exactly; after this nothing in the hydrodynamics is ever called again.
    compute_forces(S);
    for (int i = 0; i < S.N; ++i) S.u[i] = S.eos.ucold(S.rho[i]);
    compute_forces(S);
    for (int i = 0; i < S.N; ++i) { S.u[i] = S.eos.ucold(S.rho[i]); S.uth[i] = 0.0; }

    // ---- the control: the RE-IMPLEMENTED rule, on this same frozen particle set ----
    const BurnCalib C = burn_calibrate(S);

    // ---- seed a half-space along the longest axis --------------------------------
    double lo[3] = { 1e300, 1e300, 1e300 }, hi3[3] = { -1e300, -1e300, -1e300 };
    for (int i = 0; i < S.N; ++i) {
        const double p[3] = { S.x[i], S.y[i], S.z[i] };
        for (int d = 0; d < 3; ++d) { lo[d] = std::min(lo[d], p[d]); hi3[d] = std::max(hi3[d], p[d]); }
    }
    int ax = 0;
    for (int d = 1; d < 3; ++d) if (hi3[d] - lo[d] > hi3[ax] - lo[ax]) ax = d;
    auto coord = [&](int i) { return ax == 0 ? S.x[i] : (ax == 1 ? S.y[i] : S.z[i]); };
    double hsum = 0.0; for (int i = 0; i < S.N; ++i) hsum += S.h[i];
    const double hmean = hsum / (double)S.N;
    const double seed_edge = lo[ax] + seedh * hmean;
    long long nseed = 0;
    for (int i = 0; i < S.N; ++i)
        if (coord(i) < seed_edge) { S.spec[i] = S.burn_to; nseed++; }
    CHECK(nseed > 0 && nseed < S.N, "burnprobe: the seed half-space is degenerate "
          "(%lld of %d); move it with --seed-h", nseed, S.N);

    // mean nearest-neighbour distance among the particles that can still burn, used
    // only to pick dt and to report the sweep in resolution units.
    double dnn_sum = 0.0; long long dnn_cnt = 0;
    {
        static CellGrid cg; double hmax = 0;
        for (int i = 0; i < S.N; ++i) hmax = std::max(hmax, S.h[i]);
        cg.build(S, 2.0 * hmax);
        for (int i = 0; i < S.N; ++i) {
            const double xi = S.x[i], yi = S.y[i], zi = S.z[i], hi = S.h[i];
            const int cx = cg.clampi((int)((xi - cg.ox) / cg.cell), cg.nx);
            const int cy = cg.clampi((int)((yi - cg.oy) / cg.cell), cg.ny);
            const int cz = cg.clampi((int)((zi - cg.oz) / cg.cell), cg.nz);
            double rmin = 1e300;
            for (int dzc = -1; dzc <= 1; ++dzc) for (int dyc = -1; dyc <= 1; ++dyc) for (int dxc = -1; dxc <= 1; ++dxc) {
                const int ccx = cx + dxc, ccy = cy + dyc, ccz = cz + dzc;
                if (ccx < 0 || ccx >= cg.nx || ccy < 0 || ccy >= cg.ny || ccz < 0 || ccz >= cg.nz) continue;
                for (int j = cg.head[((size_t)ccz * cg.ny + ccy) * cg.nx + ccx]; j >= 0; j = cg.nxt[j]) {
                    if (j == i) continue;
                    const double dx = xi - S.x[j], dy = yi - S.y[j], dz = zi - S.z[j];
                    const double r2 = dx * dx + dy * dy + dz * dz;
                    const double hbar = 0.5 * (hi + S.h[j]);
                    if (r2 >= 4.0 * hbar * hbar) continue;
                    if (r2 < rmin) rmin = r2;
                }
            }
            if (rmin < 1e299) { dnn_sum += std::sqrt(rmin); dnn_cnt++; }
        }
    }
    CHECK(dnn_cnt > 0, "burnprobe: no neighbour statistics");
    const double dmean = dnn_sum / (double)dnn_cnt;
    const double dt = dt_abs_set ? dt_abs : dtfrac * dmean / S.burn_v;
    printf("[burnprobe] seed: %lld of %d particles below %s = %.6g (%.2f mean h from the "
           "low edge); mean nn spacing d = %.6g; dt = %.6g (= %.4g d/v)%s\n",
           nseed, S.N, ax == 0 ? "x" : (ax == 1 ? "y" : "z"), seed_edge, seedh,
           dmean, dt, dt * S.burn_v / dmean, dt_abs_set ? "  [--dt absolute]" : "");

    // ---- THE MEASUREMENT: call burn_step() and nothing else ----------------------
    vector<double> tarr(S.N, -1.0);
    vector<uint8_t> was(S.spec);
    for (int i = 0; i < S.N; ++i) if (S.spec[i] == S.burn_to) tarr[i] = 0.0;
    const long long maxstep = 400000, stall_max = 2000;
    long long nconv = nseed, last_fire = 0, st = 0;
    const long long nburnable = S.N - nseed;
    for (; st < maxstep; ++st) {
        burn_step(S, dt);
        S.t += dt;
        bool any = false;
        for (int i = 0; i < S.N; ++i) {
            if (S.spec[i] == was[i]) continue;
            was[i] = S.spec[i];
            // sub-step exact, exactly as burn_calibrate records it: bgap <= 0 at
            // ignition is the distance the front over-ran inside this step.
            tarr[i] = S.t + S.bgap[i] / S.burn_v;
            nconv++; any = true;
        }
        if (any) last_fire = st;
        else if (st - last_fire > stall_max) break;
        if (nconv >= nseed + (long long)(0.98 * nburnable)) break;
    }
    printf("[burnprobe] burn_step() ran %lld steps to t = %.6g; converted %lld of %lld "
           "burnable (%.2f%%); endothermic refusals %lld\n",
           st, S.t, nconv - nseed, nburnable,
           nburnable ? 100.0 * (nconv - nseed) / nburnable : 0.0, S.burn_n_endo);

    // ---- delivered speed = median of 1/|grad t_ignite| over each particle's kernel
    // Identical estimator to burn_calibrate's, so the ONLY difference between the two
    // reported ratios is which code produced the arrival times.
    vector<double> vr;
    {
        static CellGrid cg; double hmax = 0;
        for (int i = 0; i < S.N; ++i) hmax = std::max(hmax, S.h[i]);
        cg.build(S, 2.0 * hmax);
        const double margin = 2.0 * hmean;
        for (int i = 0; i < S.N; ++i) {
            if (tarr[i] <= 0.0) continue;                     // seed layer, or never lit
            if (coord(i) > hi3[ax] - margin) continue;        // far edge
            const double xi = S.x[i], yi = S.y[i], zi = S.z[i], hi = S.h[i];
            const int cx = cg.clampi((int)((xi - cg.ox) / cg.cell), cg.nx);
            const int cy = cg.clampi((int)((yi - cg.oy) / cg.cell), cg.ny);
            const int cz = cg.clampi((int)((zi - cg.oz) / cg.cell), cg.nz);
            double A[6] = { 0,0,0,0,0,0 }, b3[3] = { 0,0,0 };
            int used = 0;
            for (int dzc = -1; dzc <= 1; ++dzc) for (int dyc = -1; dyc <= 1; ++dyc) for (int dxc = -1; dxc <= 1; ++dxc) {
                const int ccx = cx + dxc, ccy = cy + dyc, ccz = cz + dzc;
                if (ccx < 0 || ccx >= cg.nx || ccy < 0 || ccy >= cg.ny || ccz < 0 || ccz >= cg.nz) continue;
                for (int j = cg.head[((size_t)ccz * cg.ny + ccy) * cg.nx + ccx]; j >= 0; j = cg.nxt[j]) {
                    if (j == i || tarr[j] < 0.0) continue;
                    const double dx = S.x[j] - xi, dy = S.y[j] - yi, dz = S.z[j] - zi;
                    const double r2 = dx * dx + dy * dy + dz * dz;
                    const double hbar = 0.5 * (hi + S.h[j]);
                    if (r2 >= 4.0 * hbar * hbar) continue;
                    const double dtv = tarr[j] - tarr[i];
                    A[0] += dx*dx; A[1] += dx*dy; A[2] += dx*dz;
                    A[3] += dy*dy; A[4] += dy*dz; A[5] += dz*dz;
                    b3[0] += dx*dtv; b3[1] += dy*dtv; b3[2] += dz*dtv;
                    used++;
                }
            }
            if (used < 6) continue;
            const double M[3][3] = { { A[0], A[1], A[2] }, { A[1], A[3], A[4] }, { A[2], A[4], A[5] } };
            const double det = M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])
                             - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
                             + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
            if (!(std::fabs(det) > 1e-30)) continue;
            const double inv[3][3] = {
                { (M[1][1]*M[2][2]-M[1][2]*M[2][1])/det, (M[0][2]*M[2][1]-M[0][1]*M[2][2])/det,
                  (M[0][1]*M[1][2]-M[0][2]*M[1][1])/det },
                { (M[1][2]*M[2][0]-M[1][0]*M[2][2])/det, (M[0][0]*M[2][2]-M[0][2]*M[2][0])/det,
                  (M[0][2]*M[1][0]-M[0][0]*M[1][2])/det },
                { (M[1][0]*M[2][1]-M[1][1]*M[2][0])/det, (M[0][1]*M[2][0]-M[0][0]*M[2][1])/det,
                  (M[0][0]*M[1][1]-M[0][1]*M[1][0])/det } };
            double g[3] = { 0,0,0 };
            for (int r = 0; r < 3; ++r) for (int c2 = 0; c2 < 3; ++c2) g[r] += inv[r][c2] * b3[c2];
            const double gn = std::sqrt(g[0]*g[0] + g[1]*g[1] + g[2]*g[2]);
            if (!(gn > 0.0) || !std::isfinite(gn)) continue;
            vr.push_back(1.0 / (gn * S.burn_v));
        }
    }
    CHECK(vr.size() >= 50,
          "burnprobe: only %zu particles produced a usable arrival-time gradient", vr.size());
    std::sort(vr.begin(), vr.end());
    const double med = vr[vr.size() / 2];
    const double p10 = vr[(size_t)(0.10 * vr.size())];
    const double p90 = vr[(size_t)(0.90 * vr.size())];
    const double vkms = S.burn_v * C_CGS / 1.0e5;
    printf("[burnprobe] SHIPPED burn_step(): DELIVERED / PRESCRIBED = %.4f  "
           "(10-90%%: %.3f-%.3f over %zu local fits)\n", med, p10, p90, vr.size());
    printf("[burnprobe]   prescribed %.4g km/s -> delivered %.4g km/s\n", vkms, med * vkms);
    if (C.ok)
        printf("[burnprobe]   CONTROL, burn_calibrate()'s re-implementation of the same rule "
               "on the same particles: %.4f (10-90%%: %.3f-%.3f). H_m = %.4f, "
               "nngb = %.2f, R/d = %.3f, m = %d.\n",
               C.ratio, C.ratio_p10, C.ratio_p90, C.H_m, C.nngb_mean, C.R_over_d, C.m_layers);
    else
        printf("[burnprobe]   CONTROL not available: %s\n", C.skipped ? C.skipped : "?");

    if (out) {
        FILE* f = fopen(out, "w");
        CHECK(f != nullptr, "burnprobe: cannot write %s", out);
        string s0 = f0, s1 = f1;
        std::replace(s0.begin(), s0.end(), '\\', '/');
        std::replace(s1.begin(), s1.end(), '\\', '/');
        fprintf(f, "{\n  \"mode\": \"burnprobe\",\n"
                   "  \"what\": \"the SHIPPED burn_step() advancing the front on FROZEN "
                   "positions with gravity and hydrodynamics never called again\",\n"
                   "  \"star\": \"%s\",\n  \"product_eos_from\": \"%s\",\n"
                   "  \"N\": %d,\n  \"n_seed\": %lld,\n  \"n_burnable\": %lld,\n"
                   "  \"n_converted\": %lld,\n  \"n_endothermic_refusals\": %lld,\n"
                   "  \"axis\": %d,\n  \"seed_h\": %.6g,\n  \"d_mean\": %.10g,\n"
                   "  \"dt\": %.10g,\n  \"dt_over_d_v\": %.6g,\n  \"dt_absolute\": %d,\n"
                   "  \"steps\": %lld,\n"
                   "  \"t_end\": %.10g,\n"
                   "  \"burn_speed_kms\": %.10g,\n  \"burn_speed_code\": %.10g,\n"
                   "  \"burn_match\": \"%s\",\n"
                   "  \"delivered_over_prescribed_burn_step\": %.6f,\n"
                   "  \"p10\": %.6f,\n  \"p90\": %.6f,\n  \"n_fits\": %zu,\n"
                   "  \"delivered_kms_burn_step\": %.8g,\n",
                s0.c_str(), s1.c_str(), S.N, nseed, nburnable, nconv - nseed,
                S.burn_n_endo, ax, seedh, dmean, dt, dt * S.burn_v / dmean,
                dt_abs_set ? 1 : 0, st, S.t,
                vkms, S.burn_v, bmatch, med, p10, p90, vr.size(), med * vkms);
        if (C.ok)
            fprintf(f, "  \"control_burn_calibrate_ratio\": %.6f,\n"
                       "  \"control_p10\": %.6f,\n  \"control_p90\": %.6f,\n"
                       "  \"nngb_mean\": %.4f,\n  \"R_over_d\": %.5f,\n"
                       "  \"m_layers\": %d,\n  \"H_m\": %.6f\n",
                    C.ratio, C.ratio_p10, C.ratio_p90, C.nngb_mean, C.R_over_d,
                    C.m_layers, C.H_m);
        else
            fprintf(f, "  \"control_burn_calibrate_ratio\": null\n");
        fprintf(f, "}\n");
        fclose(f);
        printf("[burnprobe] wrote %s\n", out);
    }
    return 0;
}

// ------------------------------------------------------------------------ main
int main(int argc, char** argv) {
    // --qm-cohesive: restore the self-bound EOS's negative-pressure branch
    // below the surface density (kind 0 only).  Scanned HERE, before any mode
    // constructs an EOS, so all construction sites agree.  Default OFF: with
    // the flag absent every kind-0 path is character-for-character the shipped
    // one.  See docs/fix_strange_eos.md and tests/report_qs_subsurface.json.
    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--qm-cohesive"))    g_qm_cohesive = true;   // now the default; kept for scripts
        if (!strcmp(argv[i], "--qm-no-cohesive")) g_qm_cohesive = false;  // shipped behaviour, for archived runs
        if (!strcmp(argv[i], "--qm-astress"))     g_qm_astress = true;    // Monaghan (2000) term, Sec. 4c
        if (!strcmp(argv[i], "--qm-no-astress"))  g_qm_astress = false;   // restore the shipped behaviour
    }
    if (g_qm_cohesive) {
        printf("[eos] --qm-cohesive: kind-0 quark matter keeps P = (rho-rho0)/3 "
               "below the surface (tension, bounded at -rho0/3), cs = 1/sqrt(3) "
               "throughout, and u_cold continued with a floor at 0.1 rho0.\n");
        if (!g_qm_astress)
            printf("[eos] UNCERTIFIED: SPH tensile instability is expected and is "
                   "NOT countered in THIS run — artificial stress is default ON "
                   "and was disabled here by --qm-no-astress. Watch for particle "
                   "pairing.\n");
    }
    if (g_qm_astress)
        printf("[eos] --qm-astress: Monaghan (2000) artificial stress ACTIVE — "
               "eps_AS = 0.2, n = 4, f = W(r)/W(dp), P < 0 pairs only. "
               "UNCERTIFIED pending the A/B of docs/fix_strange_eos.md Sec. 5.\n");
    if (argc < 2) {
        fprintf(stderr,
            "usage:\n"
            "  sph_newtonian star  --preset A|B|C [--n 17256] [--eos quark|poly|pp|qm --gamma 3 --M 1.4 --Rkm 12]\n"
            "            [--pp <name>] [--qm <preset>] [--B14 <MeV> --a4 <x> --gap <MeV> --ms <MeV>]\n"
            "            [--tov-match] [--rho0-cgs <g/cc>] [--baryons [--burn-mN <MeV>]]\n"
            "            [--threads N] --out <file>\n"
            "  global    [--qm-no-cohesive] restore shipped P=0 truncation below the quark surface\n"
            "            [--qm-no-astress]  DISABLE Monaghan (2000) artificial stress, which is\n"
            "                               DEFAULT ON as of 2026-08-07 and counters the tensile\n"
            "                               instability of the (default-ON) cohesive P<0 branch.\n"
            "                               Its coefficient eps_AS=0.2 is UNCALIBRATED. Use\n"
            "                               --qm-no-astress to reproduce pre-2026-08-07 runs.\n"
            "                               docs/fix_strange_eos.md 4c-ref\n"
            "            (--baryons: build the per-particle BARYON INVARIANT at construction\n"
            "             (SPEC Sec. 25) and write a v5 star file that carries it. Off by\n"
            "             default. This is the ONLY way to get NB_source = star_file in a\n"
            "             later merge/binary run; without it the invariant is derived at load\n"
            "             and graded lower. --burn-mN sets the mass per baryon, which is both\n"
            "             the rest-mass kinds' m_B and the unit the count is expressed in.)\n"
            "            (--tov-match: rescale the EOS so the Newtonian star reproduces the TOV\n"
            "             radius at the target mass — surface density for quark (SPEC Sec. 18),\n"
            "             a common scale lambda on all K_i for pp (SPEC Sec. 20b). Not for poly,\n"
            "             whose radius is already a free input.)\n"
            "            (--eos pp: piecewise polytrope, Read et al. 2009, fixed 4-piece SLy\n"
            "             crust + 3 core segments; --pp selects a Table III fit, --M the mass.\n"
            "             names: PAL6 SLy AP1 AP2 AP3 AP4 FPS WFF1 WFF2 WFF3 BBB2 BPAL12 ENG\n"
            "             MPA1 MS1 MS2 MS1b PS GS1 GS2 BGN1H1 GNH3 H1..H7 PCL2 ALF1..ALF4,\n"
            "             plus SFHoHD — not Read Table III but a local fit to the tabulated\n"
            "             SFHo+HD two-families hadronic EOS, see the PP_PRESETS comment)\n"
            "            (--eos qm: interacting quark matter from the Alford et al. grand\n"
            "             potential (arXiv:2010.01509), so the baryon density is a derivative\n"
            "             of Omega rather than a reconstruction — this is the EOS to use for\n"
            "             strange stars and the one that makes an equal-baryon-mass NS/QS\n"
            "             comparison well posed. --qm presets: ABPR (default, the paper's set),\n"
            "             free (a4=1, no gap, no m_s: reduces exactly to --eos quark), cfl90,\n"
            "             ms150. --B14/--a4/--gap/--ms override any preset field individually.\n"
            "             This builds a BARE strange star, which exists only if E/A < 930 MeV\n"
            "             (Witten); where that fails it is refused unless --allow-unstable-sqm.)\n"
            "  sph_newtonian merge --run A50|A30|B50|B30|C50|C30|NS30|custom --star <file> [--pot pw|kl]\n"
            "            [--racc 1.5]\n"
            "            (--run custom: no preset at all — you supply --mbh, --tmax and either\n"
            "             --auto-geom or --ri+--trad. Use it when you pick the masses, q and the\n"
            "             EOS yourself, so a Table-1 preset would only be a label.)\n"
            "            [--mbh <Msun>] [--auto-geom | --ri <code> | --sep-mult 1.0]\n"
            "            [--trad <code>] [--alpha 1 --beta 2] [--norad] [--noacc] [--tmax <code>]\n"
            "            (--auto-geom: derive r_i AND t_rad from the star's radius, the actual\n"
            "             masses and the Table-1 scaling rule (SPEC Sec. 7) — use it whenever\n"
            "             --mbh or the star differs from the preset. Mutually exclusive with\n"
            "             --ri/--sep-mult/--trad, which stay available for setting them by hand)\n"
            "            [--cold] [--gammath 1.75] [--visc const|td] [--alphamin 0.1] [--alphamax 1.5]\n"
            "            [--balsara] [--cond <alpha_u>] [--baryons] [--threads N]\n"
            "            --outdir runs/<RUN>\n"
            "            (--baryons: the BARYON LEDGER (SPEC Sec. 25) — N_B beside M_sph,\n"
            "             N_B_acc for what the BH ate, E_chem, EA_bar and nb_gap as extra\n"
            "             diag.csv columns, and v5 snapshots. OFF by default here; a v5 star\n"
            "             file's invariant is ignored without it.)\n"
            "            (thermal track ON by default; --cold = exact pre-thermal behavior;\n"
            "             --visc td = Morris-Monaghan alpha_i; --cond needs thermal)\n"
            "  sph_newtonian binary --star0 <file> --star1 <file> --outdir <dir>\n"
            "            [--ri-frac 2.0 | --ri <code>] [--trad <code>] [--tmax <code>]\n"
            "            [--visc td|const] [--no-balsara] [--cond <a_u>] [--gammath 1.75]\n"
            "            [--gammath-b <f>] [--cold] [--norad] [--threads N]\n"
            "            [--no-burning] [--burn-speed defl|det|contact|<km/s>]\n"
            "            [--burn-match p|nb] [--burn-mN <MeV>] [--burn-rho-cgs <g/cc>]\n"
            "            [--burn-diag <file.csv>] [--baryons | --no-baryons]\n"
            "            (--burn-diag: one row per converted particle saying WHY it ignited —\n"
            "             the countdown reaching zero (the modelled front) or a converted\n"
            "             neighbour arriving inside v_burn*dt (advection of the interface).\n"
            "             Also records, per particle, the gap it was first handed and how long\n"
            "             it took to close, so chi = v_burn*elapsed/gap says what FRACTION of\n"
            "             the closure --burn-speed actually supplied. Purely additive: a run\n"
            "             with it is bit-identical to a run without it.)\n"
            "            (--baryons/--no-baryons: the BARYON LEDGER of SPEC Sec. 25. ON by\n"
            "             default here whenever burning is live, because reporting only\n"
            "             sum(m_i) on a conversion run reports a currency-mixed energy\n"
            "             ledger; --no-baryons turns it off, --baryons turns it on for a\n"
            "             non-burning pair. It adds diag columns and makes snapshots v5.)\n"
            "            (two fluid stars, no BH. Dissipation defaults to the MODERN scheme\n"
            "             (--visc td + Balsara), unlike merge mode which is frozen to the\n"
            "             KL2002 contract. Geometry is measured from the particles (R99),\n"
            "             not from the sidecar radius.\n"
            "             STRANGE-MATTER CONVERSION (SPEC Sec. 24, ROADMAP #7b) is ON by\n"
            "             default whenever the two stars are different materials and one of\n"
            "             them is self-bound quark matter: matter above neutron drip converts\n"
            "             exothermically, the release computed from the EOS. --burn-speed is\n"
            "             the dominant uncertainty; --burn-speed contact is RESOLUTION-SET and\n"
            "             says so. --no-burning is the literature-comparison escape hatch\n"
            "             (Bucciantini et al. 2019 App. A). The gravitating-density objection of\n"
            "             SPEC Sec. 21 is NOT fixed by this and needs ROADMAP #8.)\n"
            "  sph_newtonian testorbit --pot pw|kl --mbh <M> --r0 <code> [--vphi-frac 1.0] [--tmax 2000] [--dt <code>]\n"
            "  sph_newtonian burnprobe --star0 <nuclear star> --star1 <quark star> [--burn-speed <km/s>]\n"
            "            [--dt <code> | --dt-frac 0.25] [--seed-h 2.0] [--burn-match p|nb]\n"
            "            [--out <file.json>]\n"
            "            (Runs the SHIPPED burn_step() on FROZEN positions with gravity and\n"
            "             hydrodynamics never called again: star0 supplies the particles, a\n"
            "             half-space of them is seeded converted, and the delivered front speed\n"
            "             is measured as the median of 1/|grad t_ignite|. star1 is read only for\n"
            "             its EOS sidecar, which is the material the front converts INTO.\n"
            "             This exists because burn_calibrate() and every external check\n"
            "             RE-IMPLEMENT the front rule; none of them calls burn_step, which is\n"
            "             the code that actually runs. The two ratios are printed side by side.)\n");
        return 1;
    }
    if (!strcmp(argv[1], "star")) return mode_star(argc - 1, argv + 1);
    if (!strcmp(argv[1], "binary")) return mode_binary(argc - 1, argv + 1);
    if (!strcmp(argv[1], "merge")) return mode_merge(argc - 1, argv + 1);
    if (!strcmp(argv[1], "testorbit")) return mode_testorbit(argc - 1, argv + 1);
    if (!strcmp(argv[1], "burnprobe")) return mode_burnprobe(argc - 1, argv + 1);
    fprintf(stderr, "unknown mode '%s'\n", argv[1]);
    return 1;
}
