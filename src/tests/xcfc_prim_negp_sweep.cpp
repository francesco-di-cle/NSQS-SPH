// =============================================================================
// xcfc_prim_negp_sweep — the PRE-REGISTERED FALSIFIER for Stage 2 of
// docs/XCFC_TWO_EOS_PLAN.md ("recovery under P < 0 + u_cold-centred clamps").
//
// WHAT IT MEASURES, AND WHY IT IS RUN BEFORE THE FIX
// -------------------------------------------------
// The plan asserts that xcfc::recover_core returns a SILENTLY WRONG answer on a
// cohesive (self-bound) cold branch: the proven root bracket [1, hi0] of
// xcfc_prim.hpp Sec. 3 rests on P >= 0, so where P < 0 the true root lies ABOVE
// hi0, f(hi) is never evaluated (the invariant is asserted, not checked), the
// iterate marches to the bound and convergence is declared with no failure flag.
//
// An assertion of that shape is worth nothing unless it can come back FALSE.
// So this driver is a round trip on states whose primitives are KNOWN:
//
//     (rho, u, v) --prim_to_cons--> (D, S_i, tau) --recover_core--> (rho', u', W')
//
// and it counts, per state, whether the answer came back right, came back wrong
// WITH a refusal flag (honest), or came back wrong with NO flag at all (the
// defect).  It is run on the code AS SHIPPED first.  IF THE SILENT-WRONG COUNT
// COMES BACK ZERO THE TRAP IS NOT REAL AND STAGE 2 IS UNNECESSARY -- that is the
// pre-registered stop rule, and it is the reason this file exists before the
// fix does.  The same binary, unchanged, is then re-run after the fix.
//
// THE GRID
// --------
// Two nested grids, both quoted separately in the summary:
//
//   PREREG   the COORDINATES of the plan's own counterexample table --
//            rho/rho_s in {0.05, 0.20, 0.50, 0.95} x |v| in {0.10, 0.30},
//            cold (u = u_cold) -- 8 states.  THE COORDINATES ARE REUSED; THE
//            PLAN'S ROWS ARE NOT REPRODUCED, and the difference matters.  The
//            plan's five (hi0 - 1) numbers were measured on the De Pietri quark
//            branch, which this repository does not implement (it is Stage 4).
//            This driver evaluates the same (rho/rho_s, |v|) points on the
//            cohesive bag, a different EOS, so the numbers differ -- at
//            rho/rho_s = 0.05 the plan has hi0 = 1.000398 and the bag has
//            1.0000000027403202, four orders of magnitude apart in hi0 - 1.
//            What carries over is the STRUCTURAL claim being falsified (the
//            true root lies outside the P >= 0 bound on a P < 0 branch), which
//            is a property of the sign of P and not of anyone's parameter fit.
//   FULL     the same sweep widened to cover the branch either side of the
//            surface and the thermal direction:
//            rho/rho_s in {0.05 .. 5.0} (15 values, 4 of them above rho_s),
//            |v| in {0, 0.01, 0.05, 0.10, 0.20, 0.30, 0.50, 0.70} (8),
//            u - u_cold in {0, 1e-6, 1e-3, 1e-1} (4)  ->  480 states.
//            The supra-surface and v = 0 rows are the CONTROL: P >= 0 there, so
//            nothing in Stage 2 may change them.
//   DENSE    --dense: the SAME REGION as FULL, resolved finely -- 46 densities
//            log-spaced over 0.05..5.0 rho_s x 25 velocities linearly spaced
//            over 0..0.70 x u - u_cold in {0, 1e-6, 1e-3} -> 3450 states.
//            IT EXISTS BECAUSE A COARSE GRID CANNOT SUPPORT A "NEVER" CLAIM.
//            The widening-budget table below was originally read off FULL and
//            concluded that max_widen = 4 never guesses; on DENSE, at the same
//            --pmin-scale 0.5 and the same EOS, max_widen = 4 produces silently
//            wrong answers.  Coarse grids do not disprove safety, they just
//            miss it.
//
// The velocity is deliberately not axis-aligned (a fixed unit direction with
// three unequal components) so that a bug in the S_i -> S2 contraction cannot
// hide behind a zero.
//
// THE VERDICT PER STATE
// ---------------------
// worst := max over (rho, W, u) of the round-trip discrepancy, u measured
// against 1 + |u| because u itself passes through zero.  Then
//
//   REFUSED       flags & PRIM_REFUSED, or PRIM_NO_CONVERGE.  The instrument
//                 said it could not do it.  NOT counted as a silent failure --
//                 refusing is the correct answer for a state the method cannot
//                 resolve, and a refusal is loud.
//   REPAIRED      flags & PRIM_REPAIRED.  The state was deliberately altered
//                 and the alteration is accounted in PrimStats.  Also loud.
//   SILENT_WRONG  worst > tol with NEITHER of the above.  This is the defect:
//                 a wrong answer that no caller can detect.  THE HEADLINE.
//   OK            worst <= tol.
//
// Independently of the solver, and therefore immune to any change in it, the
// driver also reports BRACKET_OUTSIDE: the count of states whose KNOWN Lorentz
// factor exceeds the bound the code would build.  Both bounds are reported --
// the shipped P >= 0 bound (P_min = 0) and the EOS's own P_min-aware bound --
// so the plan's table can be read straight off the receipt.
//
// NO PRODUCTION PHYSICS.  The EOS is xcfc::make_bag_cohesive, the closed-form
// desk vehicle: the SPEC Sec. 17 linearised bag with its truncation removed.
// It is nobody's calibrated quark EOS and this driver is the only caller.
// =============================================================================
#include "xcfc_prim.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

using namespace xcfc;

#define SWEEP_REFUSE(...) do { fprintf(stderr, "negp_sweep REFUSES: ");        \
    fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); return 2; } while (0)

// ---------------------------------------------------------------- the grid
static const double PREREG_X[] = { 0.05, 0.20, 0.50, 0.95 };
static const double PREREG_V[] = { 0.10, 0.30 };

static const double FULL_X[] = { 0.05, 0.10, 0.20, 0.35, 0.50, 0.70, 0.85,
                                 0.95, 1.00, 1.05, 1.25, 1.50, 2.00, 3.00, 5.00 };
static const double FULL_V[] = { 0.0, 0.01, 0.05, 0.10, 0.20, 0.30, 0.50, 0.70 };
static const double FULL_DU[] = { 0.0, 1.0e-6, 1.0e-3, 1.0e-1 };

// DENSE (--dense): same region, finer sampling.  46 x 25 x 3 = 3450 states.
// The densities are log-spaced because the branch's structure (P = 0 at rho0,
// h -> 0 at rho_valid_min) is multiplicative in rho; the velocities are linear
// because the failure is driven by W, which is smooth in |v| below 0.7.
static const int    DENSE_NX = 46, DENSE_NV = 25;
static const double DENSE_X_LO = 0.05, DENSE_X_HI = 5.00;
static const double DENSE_DU[] = { 0.0, 1.0e-6, 1.0e-3 };
// --dense-vmax retargets the velocity range without changing anything else.
// It exists for ONE question: with max_widen = 0 a state whose P_min-aware
// bound rounds to hi == 1.0 is refused rather than seeded, and that rounding
// happens at SMALL |v|.  Sweeping the near-rest region is how "the widening
// never fires on a correctly declared EOS" is checked where it is least
// obvious, rather than only where it is easy.
static double DENSE_V_HI = 0.70;
static double dense_x(int i) {
    return DENSE_X_LO * std::pow(DENSE_X_HI / DENSE_X_LO,
                                 (double)i / (double)(DENSE_NX - 1));
}
static double dense_v(int i) { return DENSE_V_HI * (double)i / (double)(DENSE_NV - 1); }

// Unit direction with three unequal components: 1/sqrt(14) * (1, 2, 3).
static const double NX = 1.0 / 3.7416573867739413;
static const double NY = 2.0 / 3.7416573867739413;
static const double NZ = 3.0 / 3.7416573867739413;

struct Verdict {
    long long n = 0, ok = 0, silent_wrong = 0, refused = 0, repaired = 0;
    long long bracket_outside_shipped = 0, bracket_outside_pmin = 0;
    long long no_bound_pmin = 0;
    double worst_ok = 0.0;              // largest discrepancy among OK states
    double worst_silent = 0.0;          // largest discrepancy among silent ones
};

struct Row {
    double x, v, du;
    double rho_in, u_in, W_in, P_in;
    double D, S2, tau;
    double hi_shipped, hi_pmin;
    double rho_out, u_out, W_out, P_out;
    double worst;
    int    flags;
    const char* verdict;
};

// Round-trip discrepancy.  u is compared against 1 + |u| because u crosses zero
// (a relaxed cold state has u_th = 0 exactly) and a bare relative error there is
// meaningless; rho and W are strictly positive and take honest relative errors.
static double round_trip_worst(const Prim& in, const Prim& out) {
    const double erho = std::fabs(out.rho - in.rho) / in.rho;
    const double eW   = std::fabs(out.W - in.W) / in.W;
    const double eu   = std::fabs(out.u - in.u) / (1.0 + std::fabs(in.u));
    double w = erho;
    if (eW > w) w = eW;
    if (eu > w) w = eu;
    return w;
}

static void run_state(const HybridEOS& eos, const PrimPolicy& pol,
                      double rho, double u, double v, double x, double du,
                      bool warm, double tol, Verdict& vd, std::vector<Row>* rows,
                      PrimStats& st) {
    Prim in;
    in.rho = rho; in.u = u;
    in.vx = v * NX; in.vy = v * NY; in.vz = v * NZ;
    in.P = eos.P(rho, u);
    in.W = 1.0 / std::sqrt(1.0 - v * v);

    const Cons c = prim_to_cons(eos, in, 1.0);   // psi = 1: S2 = Sx^2+Sy^2+Sz^2
    const double S2 = c.Sx * c.Sx + c.Sy * c.Sy + c.Sz * c.Sz;

    Prim out;
    out.W = warm ? in.W : 1.0;                   // warm start = the known answer
    const int flags = recover_core(eos, pol, c.D, S2, c.tau,
                                   warm ? in.W : -1.0, out, &st);

    const double worst = round_trip_worst(in, out);
    const bool refused  = (flags & (PRIM_REFUSED | PRIM_NO_CONVERGE)) != 0;
    const bool repaired = (flags & PRIM_REPAIRED) != 0;

    const char* verdict;
    ++vd.n;
    if (refused)                { verdict = "REFUSED";      ++vd.refused; }
    else if (worst <= tol)      { verdict = "OK";           ++vd.ok;
                                  if (worst > vd.worst_ok) vd.worst_ok = worst; }
    else if (repaired)          { verdict = "REPAIRED";     ++vd.repaired; }
    else                        { verdict = "SILENT_WRONG"; ++vd.silent_wrong;
                                  if (worst > vd.worst_silent) vd.worst_silent = worst; }

    // Solver-independent bracket audit.
    const double hi_ship = prim_W_upper_bound(c.D, S2, c.tau, 0.0);
    const double hi_pmin = prim_W_upper_bound(c.D, S2, c.tau, eos.P_min);
    if (S2 > 0.0) {
        if (!(hi_ship > 0.0) || in.W > hi_ship) ++vd.bracket_outside_shipped;
        if (!(hi_pmin > 0.0))                   ++vd.no_bound_pmin;
        else if (in.W > hi_pmin)                ++vd.bracket_outside_pmin;
    }

    if (rows) {
        Row r;
        r.x = x; r.v = v; r.du = du;
        r.rho_in = in.rho; r.u_in = in.u; r.W_in = in.W; r.P_in = in.P;
        r.D = c.D; r.S2 = S2; r.tau = c.tau;
        r.hi_shipped = hi_ship; r.hi_pmin = hi_pmin;
        r.rho_out = out.rho; r.u_out = out.u; r.W_out = out.W; r.P_out = out.P;
        r.worst = worst; r.flags = flags; r.verdict = verdict;
        rows->push_back(r);
    }
}

static void print_rows(const char* title, const std::vector<Row>& rows) {
    printf("\n%s\n", title);
    printf("  %-8s %-6s %-9s %-24s %-24s %-24s %-12s %s\n",
           "rho/rs", "|v|", "u-u_cold", "W_true", "hi(P_min=0)", "hi(P_min)",
           "worst", "verdict / flags");
    for (const Row& r : rows) {
        printf("  %-8.4g %-6.3g %-9.3g %-24.17g %-24.17g %-24.17g %-12.4g %s [%s]\n",
               r.x, r.v, r.du, r.W_in, r.hi_shipped, r.hi_pmin, r.worst,
               r.verdict, prim_flags_string(r.flags));
    }
}

static void json_verdict(FILE* f, const char* name, const Verdict& v) {
    fprintf(f, "    \"%s\": {\n", name);
    fprintf(f, "      \"n_states\": %lld,\n", v.n);
    fprintf(f, "      \"n_ok\": %lld,\n", v.ok);
    fprintf(f, "      \"n_silent_wrong\": %lld,\n", v.silent_wrong);
    fprintf(f, "      \"n_refused\": %lld,\n", v.refused);
    fprintf(f, "      \"n_repaired\": %lld,\n", v.repaired);
    fprintf(f, "      \"n_root_outside_shipped_bound\": %lld,\n",
            v.bracket_outside_shipped);
    fprintf(f, "      \"n_root_outside_pmin_bound\": %lld,\n",
            v.bracket_outside_pmin);
    fprintf(f, "      \"n_no_pmin_bound\": %lld,\n", v.no_bound_pmin);
    fprintf(f, "      \"worst_discrepancy_ok\": %.17g,\n", v.worst_ok);
    fprintf(f, "      \"worst_discrepancy_silent\": %.17g\n", v.worst_silent);
    fprintf(f, "    }");
}

int main(int argc, char** argv) {
    double rho0    = 6.5e-4;      // ~4.0e14 g/cc in code units: a bag surface
    double u_bind  = 0.0;
    double Gamma_th = 1.75;
    double tol     = 1.0e-8;
    bool   warm    = true;
    bool   cohesive = true;
    bool   verbose = false;
    bool   honour_domain = true;
    // DELIBERATE MIS-DECLARATION OF THE EOS's OWN BOUND, and the only reason
    // this knob exists.  The analytic P_min-aware bound is PROVEN, so on this
    // vehicle no physical state can make its explicit f(hi) <= 0 verification
    // fail -- which leaves the verification and the bounded geometric widening
    // behind it unexercised, and unexercised safety code is not safety code.
    // --pmin-scale s < 1 shrinks the DECLARED |P_min| below the true infimum of
    // P while leaving the EOS itself untouched, so the bound comes out too
    // tight and the widening is what has to recover a valid bracket.  A correct
    // implementation must still round-trip (or refuse) with s < 1; only the
    // widening-step count may change.  s = 1 is the honest EOS.
    double pmin_scale = 1.0;
    bool   dense = false;
    // -1 means "leave PrimPolicy::max_widen at its shipped default".  The knob
    // exists so the budget table quoted in xcfc_prim.hpp can be REPRODUCED from
    // the shipped binary rather than by editing the default and rebuilding --
    // an unreproducible table is how the previous one survived being wrong.
    int    max_widen_override = -1;
    const char* json = nullptr;

    for (int i = 1; i < argc; ++i) {
        const char* a = argv[i];
        auto need = [&](const char* what) -> const char* {
            if (i + 1 >= argc) { fprintf(stderr, "negp_sweep: %s needs a value\n", what);
                                 exit(2); }
            return argv[++i];
        };
        if      (!std::strcmp(a, "--rho0"))     rho0 = atof(need(a));
        else if (!std::strcmp(a, "--u-bind"))   u_bind = atof(need(a));
        else if (!std::strcmp(a, "--gamma-th")) Gamma_th = atof(need(a));
        else if (!std::strcmp(a, "--tol"))      tol = atof(need(a));
        else if (!std::strcmp(a, "--json"))     json = need(a);
        else if (!std::strcmp(a, "--cold-start")) warm = false;
        else if (!std::strcmp(a, "--warm-start")) warm = true;
        else if (!std::strcmp(a, "--pmin-scale")) pmin_scale = atof(need(a));
        else if (!std::strcmp(a, "--max-widen")) max_widen_override = atoi(need(a));
        else if (!std::strcmp(a, "--dense"))    dense = true;
        else if (!std::strcmp(a, "--dense-vmax")) DENSE_V_HI = atof(need(a));
        else if (!std::strcmp(a, "--truncated-bag")) cohesive = false;
        else if (!std::strcmp(a, "--no-domain-refuse")) honour_domain = false;
        else if (!std::strcmp(a, "--verbose"))  verbose = true;
        else { fprintf(stderr, "negp_sweep: unknown argument '%s'\n", a); return 2; }
    }

    // REFUSE RATHER THAN GUESS.  The whole point of the sweep is that the EOS
    // under it has P < 0 somewhere; if the EOS handed to it does not declare
    // that, the run would silently measure nothing.
    HybridEOS eos = cohesive ? make_bag_cohesive(rho0, u_bind, Gamma_th)
                             : make_bag(rho0, Gamma_th);
    if (cohesive && !eos.cohesive())
        SWEEP_REFUSE("--cohesive requested but the EOS reports P_min = %.17g >= 0",
                     eos.P_min);
    if (!cohesive && eos.cohesive())
        SWEEP_REFUSE("--truncated-bag requested but the EOS reports P_min = %.17g < 0",
                     eos.P_min);
    if (!(rho0 > 0.0) || !std::isfinite(rho0))
        SWEEP_REFUSE("rho0 = %.17g is not a usable surface density", rho0);
    if (!(pmin_scale > 0.0) || !(pmin_scale <= 1.0) || !std::isfinite(pmin_scale))
        SWEEP_REFUSE("--pmin-scale %.17g is outside (0, 1]: scaling ABOVE 1 would "
                     "declare a bound the EOS does not satisfy, which is a lie, "
                     "not a stress test", pmin_scale);
    if (pmin_scale != 1.0) {
        if (!cohesive)
            SWEEP_REFUSE("--pmin-scale is meaningless on a P >= 0 EOS (P_min = %.17g)",
                         eos.P_min);
        eos.P_min *= pmin_scale;
        printf("  NOTE: P_min DELIBERATELY understated by x%.17g -- the analytic "
               "bound is now too tight and the explicit f(hi) check plus the "
               "geometric widening are what must recover a valid bracket.\n",
               pmin_scale);
    }

    PrimPolicy pol;
    pol.warm_start = warm;
    pol.rho_valid_refuse = honour_domain && cohesive;
    if (!(DENSE_V_HI > 0.0) || !(DENSE_V_HI < 1.0) || !std::isfinite(DENSE_V_HI))
        SWEEP_REFUSE("--dense-vmax %.17g is outside (0,1)", DENSE_V_HI);
    if (max_widen_override >= 0) {
        pol.max_widen = max_widen_override;
        printf("  NOTE: max_widen OVERRIDDEN to %d (shipped default is %d).\n",
               pol.max_widen, PrimPolicy().max_widen);
    } else if (max_widen_override != -1) {
        SWEEP_REFUSE("--max-widen %d is negative", max_widen_override);
    }

    // The lowest grid density must stay inside the branch's domain, otherwise
    // the sweep would be measuring the EOS's edge rather than the recovery.
    const double x_lo = FULL_X[0] < PREREG_X[0] ? FULL_X[0] : PREREG_X[0];
    if (eos.rho_valid_min > 0.0 && x_lo * rho0 <= eos.rho_valid_min)
        SWEEP_REFUSE("grid floor rho = %.17g rho0 is at or below rho_valid_min = "
                     "%.17g (h <= 0 there); raise --u-bind or the grid",
                     x_lo, eos.rho_valid_min / rho0);
    if (!(x_lo * rho0 > pol.rho_atm))
        SWEEP_REFUSE("grid floor rho = %.17g is at or below rho_atm = %.17g",
                     x_lo * rho0, pol.rho_atm);

    printf("=== xcfc negative-pressure recovery sweep ===\n");
    printf("  eos              : %s bag, rho0 = %.17g, u_bind = %.17g, Gamma_th = %.17g\n",
           cohesive ? "COHESIVE" : "truncated", rho0, u_bind, Gamma_th);
    printf("  eos.P_min        : %.17g\n", eos.P_min);
    printf("  eos.rho_valid_min: %.17g  (= %.17g rho0)\n",
           eos.rho_valid_min, eos.rho_valid_min / rho0);
    printf("  start            : %s\n", warm ? "warm (W_guess = W_true)" : "cold");
    printf("  rho_valid_refuse : %s\n", pol.rho_valid_refuse ? "on" : "off");
    printf("  round-trip tol   : %.17g\n", tol);

    Verdict prereg, full, densev;
    PrimStats st_prereg, st_full, st_dense;
    std::vector<Row> rows_prereg, rows_full;

    for (double x : PREREG_X)
        for (double v : PREREG_V) {
            const double rho = x * rho0;
            run_state(eos, pol, rho, eos.u_cold(rho), v, x, 0.0, warm, tol,
                      prereg, &rows_prereg, st_prereg);
        }

    for (double x : FULL_X)
        for (double v : FULL_V)
            for (double du : FULL_DU) {
                const double rho = x * rho0;
                run_state(eos, pol, rho, eos.u_cold(rho) + du, v, x, du, warm,
                          tol, full, verbose ? &rows_full : nullptr, st_full);
            }

    if (dense) {
        for (int ix = 0; ix < DENSE_NX; ++ix)
            for (int iv = 0; iv < DENSE_NV; ++iv)
                for (double du : DENSE_DU) {
                    const double x = dense_x(ix), v = dense_v(iv);
                    const double rho = x * rho0;
                    run_state(eos, pol, rho, eos.u_cold(rho) + du, v, x, du,
                              warm, tol, densev, nullptr, st_dense);
                }
    }

    print_rows("PRE-REGISTERED GRID (plan's counterexample COORDINATES on the "
               "cohesive bag, cold):", rows_prereg);
    if (verbose) print_rows("FULL GRID:", rows_full);

    printf("\n--- SUMMARY -----------------------------------------------------\n");
    printf("  %-10s %8s %8s %8s %8s %8s\n",
           "grid", "states", "OK", "SILENT", "REFUSED", "REPAIR");
    printf("  %-10s %8lld %8lld %8lld %8lld %8lld\n", "PREREG",
           prereg.n, prereg.ok, prereg.silent_wrong, prereg.refused, prereg.repaired);
    printf("  %-10s %8lld %8lld %8lld %8lld %8lld\n", "FULL",
           full.n, full.ok, full.silent_wrong, full.refused, full.repaired);
    if (dense) {
        printf("  %-10s %8lld %8lld %8lld %8lld %8lld\n", "DENSE",
               densev.n, densev.ok, densev.silent_wrong, densev.refused,
               densev.repaired);
        printf("  DENSE: max_widen %d, widening steps %lld, worst silent "
               "discrepancy %.17g\n",
               pol.max_widen, st_dense.n_bracket_widen, densev.worst_silent);
    }
    printf("\n  root outside the SHIPPED (P>=0) bound : PREREG %lld / %lld,  FULL %lld / %lld\n",
           prereg.bracket_outside_shipped, prereg.n,
           full.bracket_outside_shipped, full.n);
    printf("  root outside the P_min-aware bound    : PREREG %lld,  FULL %lld\n",
           prereg.bracket_outside_pmin, full.bracket_outside_pmin);
    printf("  states with NO P_min-aware bound      : PREREG %lld,  FULL %lld\n",
           prereg.no_bound_pmin, full.no_bound_pmin);
    printf("  worst round-trip discrepancy, silent  : PREREG %.17g,  FULL %.17g\n",
           prereg.worst_silent, full.worst_silent);
    printf("  worst round-trip discrepancy, OK      : PREREG %.17g,  FULL %.17g\n",
           prereg.worst_ok, full.worst_ok);
    printf("  PrimStats(FULL): no_bracket %lld, rho_domain %lld, no_converge %lld,"
           " widen steps %lld,\n                   u_clamped %lld, u_roundoff %lld,"
           " subcold %lld, tau_floored %lld, S_rescaled %lld\n",
           st_full.n_no_bracket, st_full.n_rho_domain, st_full.n_no_converge,
           st_full.n_bracket_widen, st_full.n_u_clamped, st_full.n_u_roundoff,
           st_full.n_subcold, st_full.n_tau_floored, st_full.n_S_rescaled);
    printf("\n  HEADLINE (silent wrong answers, no flag set): PREREG %lld, FULL %lld\n",
           prereg.silent_wrong, full.silent_wrong);

    if (json) {
        FILE* f = fopen(json, "wb");
        if (!f) SWEEP_REFUSE("cannot open '%s' for writing", json);
        fprintf(f, "{\n");
        fprintf(f, "  \"instrument\": \"xcfc_prim_negp_sweep\",\n");
        fprintf(f, "  \"purpose\": \"pre-registered falsifier for docs/XCFC_TWO_EOS_PLAN.md Stage 2: conserved->primitive round trip on a cohesive (P<0) cold branch\",\n");
        fprintf(f, "  \"eos\": {\n");
        fprintf(f, "    \"kind\": \"bag\",\n");
        fprintf(f, "    \"cohesive\": %s,\n", cohesive ? "true" : "false");
        fprintf(f, "    \"rho0\": %.17g,\n", rho0);
        fprintf(f, "    \"u_bind\": %.17g,\n", u_bind);
        fprintf(f, "    \"Gamma_th\": %.17g,\n", Gamma_th);
        fprintf(f, "    \"P_min\": %.17g,\n", eos.P_min);
        fprintf(f, "    \"P_min_declared_scale\": %.17g,\n", pmin_scale);
        fprintf(f, "    \"rho_valid_min\": %.17g\n", eos.rho_valid_min);
        fprintf(f, "  },\n");
        // max_widen is receipted unconditionally: it is the single number that
        // decides whether a mis-declared P_min is refused or silently guessed
        // past, so a sweep result that does not say which budget produced it is
        // not reproducible.  (Receipts written before this key existed were all
        // produced at the then-default 4.)
        fprintf(f, "  \"policy\": { \"warm_start\": %s, \"rho_valid_refuse\": %s, \"tol\": %.17g, \"max_widen\": %d },\n",
                warm ? "true" : "false", pol.rho_valid_refuse ? "true" : "false",
                tol, pol.max_widen);
        fprintf(f, "  \"grids\": {\n");
        json_verdict(f, "prereg", prereg);
        fprintf(f, ",\n");
        json_verdict(f, "full", full);
        if (dense) { fprintf(f, ",\n"); json_verdict(f, "dense", densev); }
        fprintf(f, "\n  },\n");
        if (dense)
            fprintf(f, "  \"dense\": { \"n_x\": %d, \"n_v\": %d, \"n_du\": %d,"
                       " \"x_lo\": %.17g, \"x_hi\": %.17g, \"v_hi\": %.17g,"
                       " \"max_widen\": %d, \"n_bracket_widen\": %lld },\n",
                    DENSE_NX, DENSE_NV,
                    (int)(sizeof(DENSE_DU) / sizeof(DENSE_DU[0])),
                    DENSE_X_LO, DENSE_X_HI, DENSE_V_HI, pol.max_widen,
                    st_dense.n_bracket_widen);
        fprintf(f, "  \"prereg_rows\": [\n");
        for (size_t i = 0; i < rows_prereg.size(); ++i) {
            const Row& r = rows_prereg[i];
            fprintf(f, "    { \"rho_over_rho0\": %.17g, \"v\": %.17g, "
                       "\"W_true\": %.17g, \"hi_shipped\": %.17g, \"hi_pmin\": %.17g, "
                       "\"rho_in\": %.17g, \"rho_out\": %.17g, \"u_in\": %.17g, "
                       "\"u_out\": %.17g, \"W_out\": %.17g, \"P_in\": %.17g, "
                       "\"worst\": %.17g, \"flags\": \"%s\", \"verdict\": \"%s\" }%s\n",
                    r.x, r.v, r.W_in, r.hi_shipped, r.hi_pmin, r.rho_in, r.rho_out,
                    r.u_in, r.u_out, r.W_out, r.P_in, r.worst,
                    prim_flags_string(r.flags), r.verdict,
                    (i + 1 == rows_prereg.size()) ? "" : ",");
        }
        fprintf(f, "  ],\n");
        fprintf(f, "  \"primstats_full\": { \"n_no_bracket\": %lld, \"n_rho_domain\": %lld,"
                   " \"n_no_converge\": %lld, \"n_bracket_widen\": %lld,"
                   " \"n_u_clamped\": %lld, \"n_u_roundoff\": %lld,"
                   " \"n_subcold\": %lld, \"n_tau_floored\": %lld,"
                   " \"n_S_rescaled\": %lld, \"dE_uclamp\": %.17g },\n",
                st_full.n_no_bracket, st_full.n_rho_domain, st_full.n_no_converge,
                st_full.n_bracket_widen, st_full.n_u_clamped, st_full.n_u_roundoff,
                st_full.n_subcold, st_full.n_tau_floored, st_full.n_S_rescaled,
                st_full.dE_uclamp);
        fprintf(f, "  \"headline_silent_wrong\": { \"prereg\": %lld, \"full\": %lld }\n",
                prereg.silent_wrong, full.silent_wrong);
        fprintf(f, "}\n");
        fclose(f);
        printf("  receipt: %s\n", json);
    }

    return 0;
}
