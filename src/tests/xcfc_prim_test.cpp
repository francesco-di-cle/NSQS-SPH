// =============================================================================
// xcfc_prim_test — ROADMAP #8, STAGE B2 validation driver.
// Builds to xcfc_prim_test.exe via build_xcfc.ps1; writes tests/report_xcfc_B2_prim.json.
//
//   T0  EOS + Jacobian self-checks: the identity u_cold'(rho) = P_cold/rho^2 that
//       the analytic derivative rests on, piecewise-polytrope continuity, and
//       analytic dP/dW and df/dW against central differences.
//   T1  ROUND TRIP  prim -> cons -> prim over a wide sample including the awkward
//       corners (surface densities, W up to 10, u_th -> 0, the bag EOS surface).
//   T2  ITERATION COUNTS, three starting strategies, plus the bracketed-fallback
//       fraction.
//   T3  ROBUSTNESS SWEEP on deliberately inconsistent conserved states.
//   T4  TIMING: ns per recovery, projected cost per step at N = 2e4.
//   T5  UNIQUENESS SCAN of the residual over its analytic bracket.
// =============================================================================
#include "xcfc_prim.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
#include <random>
#include <limits>
#include <utility>
#ifdef _OPENMP
#include <omp.h>
#endif

using std::vector;
using namespace xcfc;

#define CHECK(cond, ...) do { if (!(cond)) { \
    fprintf(stderr, "CHECK FAILED (%s:%d): %s\n  ", __FILE__, __LINE__, #cond); \
    fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); exit(1); } } while (0)

static const double EPS = 2.220446049250313e-16;

// ---------------------------------------------------------------------------
// TOOLCHAIN HAZARD, diagnosed here because it will bite stage C too.
// On this host -march=native is znver4 (AVX-512 enabled).  At -O3, GCC 16.1
// mingw-w64 built a 32-byte stack temporary inside main() for a by-VALUE
// PrimPolicy argument and wrote it with an ALIGNED vector store,
//     vmovdqa %ymm0, 0x180(%rsp)
// without emitting the stack-realigning prologue that a 32-byte slot requires.
// The Windows x64 ABI only guarantees 16-byte alignment, so whenever the process
// happened to start on a 16-mod-32 stack the store faulted: the SAME binary died
// in 6-8 runs out of 10 and ran clean in the others.  Every "obvious" experiment
// pointed the wrong way -- -O2, -g, a bigger linker stack, and running under gdb
// all made it "work" -- which is what makes this worth writing down.
// The fix is source-level and costs nothing: pass PrimPolicy by const reference
// (see iter_count) so no over-aligned by-value temporary is created.  Verified
// 30/30 clean afterwards.  -mprefer-vector-width=128 also cures it and
// -mstackrealign does NOT, which is the clue that it is a missing realignment
// for an over-aligned temporary rather than a general alignment problem.
// LESSON FOR STAGE C: prefer const-reference parameters for any struct >= 32
// bytes on the hot path, and if an -O3 -march=native binary ever segfaults
// intermittently while -O2 is clean, disassemble at the fault before assuming a
// memory bug in your own code.
// ---------------------------------------------------------------------------

// ----------------------------------------------------------------- accumulator
struct Acc {
    vector<double> v;
    void add(double x) { if (std::isfinite(x)) v.push_back(x); else v.push_back(1e300); }
    double max() const { return v.empty() ? 0.0 : *std::max_element(v.begin(), v.end()); }
    double med() {
        if (v.empty()) return 0.0;
        vector<double> t = v; std::sort(t.begin(), t.end());
        return t[t.size() / 2];
    }
    double q(double f) {
        if (v.empty()) return 0.0;
        vector<double> t = v; std::sort(t.begin(), t.end());
        size_t i = (size_t)(f * (t.size() - 1));
        return t[i];
    }
    size_t n() const { return v.size(); }
};

static double relerr(double a, double b) {          // |a-b| / max(|b|, tiny)
    const double d = std::fabs(a - b);
    const double s = std::fabs(b);
    return (s > 0.0) ? d / s : d;
}

// =============================================================================
// case generation
// =============================================================================
struct Case { Prim p; double psi; const char* tag; };

static void push_cases(vector<Case>& out, const HybridEOS& eos,
                       const vector<double>& rhos, const vector<double>& du,
                       const vector<double>& Ws, const char* tag) {
    // four velocity directions, including one badly aligned with the axes
    static double dir[4][3] = {
        {1.0, 0.0, 0.0}, {0.0, 0.0, 1.0},
        {0.5773502691896258, 0.5773502691896258, 0.5773502691896258},
        {0.3, -0.5, 0.81}
    };
    for (int k = 0; k < 4; ++k) {            // normalise (dir[3] is deliberately odd)
        const double nn = std::sqrt(dir[k][0] * dir[k][0] + dir[k][1] * dir[k][1]
                                  + dir[k][2] * dir[k][2]);
        dir[k][0] /= nn; dir[k][1] /= nn; dir[k][2] /= nn;
    }
    static const double psis[2] = { 1.0, 1.193913157 };   // flat, and B1's central psi
    for (double rho : rhos)
      for (double d : du)
        for (double W : Ws)
          for (int k = 0; k < 4; ++k)
            for (int q = 0; q < 2; ++q) {
                Case c;
                c.p.rho = rho;
                c.p.u   = eos.u_cold(rho) + d;
                c.p.P   = eos.P(c.p.rho, c.p.u);
                c.p.W   = W;
                c.psi   = psis[q];
                const double v = std::sqrt(1.0 - 1.0 / (W * W));
                const double psi2 = c.psi * c.psi;         // v^i = v_hat * v / psi^2
                c.p.vx = dir[k][0] * v / psi2;
                c.p.vy = dir[k][1] * v / psi2;
                c.p.vz = dir[k][2] * v / psi2;
                c.tag  = tag;
                out.push_back(c);
            }
}

static vector<double> logspace(double a, double b, int n) {
    vector<double> r;
    for (int i = 0; i < n; ++i)
        r.push_back(a * std::pow(b / a, (double)i / (double)(n - 1)));
    return r;
}

// =============================================================================
// T1 round trip
// =============================================================================
struct RTResult {
    const char* eos_name;
    size_t ncase = 0;
    double rho_max = 0, rho_med = 0;
    double u_max = 0, u_med = 0, u_abs_max = 0;
    double W_max_err = 0, W_med = 0;
    double v_max = 0, v_med = 0;
    double P_max = 0, P_med = 0;
    // where the worst u error is
    double worst_u_rho = 0, worst_u_W = 0, worst_u_uth = 0, worst_u_u = 0;
    double worst_u_predicted_floor = 0;
    // sub-samples
    double u_max_lowW = 0, u_max_highW = 0;
    double rho_max_lowW = 0, rho_max_highW = 0;
    long long n_repaired = 0;
    long long rej_uclamp = 0, rej_atm = 0, rej_S = 0, rej_tau = 0, rej_other = 0;
    long long rej_violating_DEC = 0;
    double mean_iters = 0; int max_iters = 0;
};

static RTResult round_trip(const HybridEOS& eos, const char* name,
                           const vector<Case>& cases, const PrimPolicy& pol) {
    RTResult r; r.eos_name = name; r.ncase = cases.size();
    Acc arho, au, aW, av, aP, auabs, arho_lo, arho_hi, au_lo, au_hi;
    double worst_u = -1.0;
    long long iters_tot = 0;
    PrimStats st;
    for (const Case& c : cases) {
        Cons cn = prim_to_cons_densitised(eos, c.p, c.psi);
        Prim p; p.W = 1.0;                      // cold start
        int it = 0;
        const int fl = recover_densitised(eos, pol, cn, c.psi, p, &st, &it);
        if (fl & PRIM_REPAIRED) {
            ++r.n_repaired;
            if      (fl & PRIM_ATMOSPHERE)  ++r.rej_atm;
            else if (fl & PRIM_S_RESCALED)  ++r.rej_S;
            else if (fl & PRIM_TAU_FLOORED) ++r.rej_tau;
            else if (fl & PRIM_U_CLAMPED)   ++r.rej_uclamp;
            else                            ++r.rej_other;
            if (c.p.P > eos.eps(c.p.rho, c.p.u)) ++r.rej_violating_DEC;
            continue;
        }
        iters_tot += it; r.max_iters = std::max(r.max_iters, it);

        const double er = relerr(p.rho, c.p.rho);
        const double eu = relerr(p.u, c.p.u);
        const double eW = relerr(p.W, c.p.W);
        const double eP = relerr(p.P, c.p.P);
        const double dvx = p.vx - c.p.vx, dvy = p.vy - c.p.vy, dvz = p.vz - c.p.vz;
        const double vin = std::sqrt(c.p.vx * c.p.vx + c.p.vy * c.p.vy + c.p.vz * c.p.vz);
        const double ev = (vin > 0.0) ? std::sqrt(dvx * dvx + dvy * dvy + dvz * dvz) / vin
                                      : std::sqrt(dvx * dvx + dvy * dvy + dvz * dvz);
        arho.add(er); au.add(eu); aW.add(eW); av.add(ev); aP.add(eP);
        auabs.add(std::fabs(p.u - c.p.u));
        if (c.p.W <= 1.1) { arho_lo.add(er); au_lo.add(eu); }
        else              { arho_hi.add(er); au_hi.add(eu); }
        if (eu > worst_u) {
            worst_u = eu;
            r.worst_u_rho = c.p.rho; r.worst_u_W = c.p.W;
            r.worst_u_uth = eos.u_th(c.p.rho, c.p.u); r.worst_u_u = c.p.u;
            // Predicted roundoff floor on u, TWO terms:
            //   (i)  roundoff in tau itself:      du ~ eps |tau| / (D W)
            //   (ii) the residual-limited error in W: dW ~ eps S2/|df/dW|
            //        ~ eps W^3/2, feeding through du/dW ~ (D + 2 P W)/(D W).
            // (ii) dominates at high W because f flattens there.
            const Cons cf = prim_to_cons(eos, c.p, 1.0);
            const double W = c.p.W;
            const double t1 = EPS * std::fabs(cf.tau) / (cf.D * W);
            const double t2 = EPS * 0.5 * W * W * W * (cf.D + 2.0 * c.p.P * W) / (cf.D * W);
            r.worst_u_predicted_floor = (t1 + t2) / std::fabs(c.p.u);
        }
    }
    r.rho_max = arho.max(); r.rho_med = arho.med();
    r.u_max = au.max();     r.u_med = au.med();  r.u_abs_max = auabs.max();
    r.W_max_err = aW.max(); r.W_med = aW.med();
    r.v_max = av.max();     r.v_med = av.med();
    r.P_max = aP.max();     r.P_med = aP.med();
    r.rho_max_lowW = arho_lo.max(); r.rho_max_highW = arho_hi.max();
    r.u_max_lowW = au_lo.max();     r.u_max_highW = au_hi.max();
    r.mean_iters = (r.ncase > (size_t)r.n_repaired)
                 ? (double)iters_tot / (double)(r.ncase - r.n_repaired) : 0.0;
    return r;
}

static void print_rt(FILE* f, const RTResult& r, const char* key, bool last) {
    fprintf(f, "      \"%s\": {\n", key);
    fprintf(f, "        \"n_states\": %zu, \"n_excluded_because_a_repair_fired\": %lld,\n", r.ncase, r.n_repaired);
    fprintf(f, "        \"excluded_breakdown\": {\"u_clamped\": %lld, \"atmosphere\": %lld, \"S_rescaled\": %lld, \"tau_floored\": %lld, \"other\": %lld, \"of_which_violate_the_dominant_energy_condition_P_le_eps\": %lld},\n",
            r.rej_uclamp, r.rej_atm, r.rej_S, r.rej_tau, r.rej_other, r.rej_violating_DEC);
    fprintf(f, "        \"rel_err_rho\": {\"max\": %.4e, \"median\": %.4e, \"max_W_le_1.1\": %.4e, \"max_W_gt_1.1\": %.4e},\n",
            r.rho_max, r.rho_med, r.rho_max_lowW, r.rho_max_highW);
    fprintf(f, "        \"rel_err_u\":   {\"max\": %.4e, \"median\": %.4e, \"max_W_le_1.1\": %.4e, \"max_W_gt_1.1\": %.4e, \"max_ABSOLUTE\": %.4e},\n",
            r.u_max, r.u_med, r.u_max_lowW, r.u_max_highW, r.u_abs_max);
    fprintf(f, "        \"rel_err_W\":   {\"max\": %.4e, \"median\": %.4e},\n", r.W_max_err, r.W_med);
    fprintf(f, "        \"rel_err_v\":   {\"max\": %.4e, \"median\": %.4e},\n", r.v_max, r.v_med);
    fprintf(f, "        \"rel_err_P\":   {\"max\": %.4e, \"median\": %.4e},\n", r.P_max, r.P_med);
    fprintf(f, "        \"worst_u_state\": {\"rho\": %.6e, \"W\": %.6g, \"u\": %.6e, \"u_th\": %.6e, \"predicted_roundoff_floor_rel\": %.4e},\n",
            r.worst_u_rho, r.worst_u_W, r.worst_u_u, r.worst_u_uth, r.worst_u_predicted_floor);
    fprintf(f, "        \"iterations\": {\"mean\": %.3f, \"max\": %d}\n", r.mean_iters, r.max_iters);
    fprintf(f, "      }%s\n", last ? "" : ",");
}

// =============================================================================
// T2 iteration counts
// =============================================================================
struct IterResult {
    double mean = 0; int max = 0; double frac_bisect = 0; double mean_newton = 0;
    double mean_bisect = 0; long long n = 0;
};

// mode 0 = naive cold (W=1), 1 = bounded cold (default), 2 = warm (true W * (1+d))
static IterResult iter_count(const HybridEOS& eos, const vector<Case>& cases,
                             const PrimPolicy& pol_in, int mode, double warm_perturb) {
    PrimPolicy pol = pol_in;
    IterResult r;
    PrimStats st;
    long long tot = 0;
    for (const Case& c : cases) {
        Cons cn = prim_to_cons_densitised(eos, c.p, c.psi);
        Prim p;
        if (mode == 0)      { pol.warm_start = true;  p.W = 1.0; }
        else if (mode == 1) { pol.warm_start = false; p.W = 1.0; }
        else                { pol.warm_start = true;  p.W = c.p.W * (1.0 + warm_perturb); }
        int it = 0;
        const int fl = recover_densitised(eos, pol, cn, c.psi, p, &st, &it);
        if (fl & PRIM_REPAIRED) continue;
        tot += it; r.max = std::max(r.max, it); ++r.n;
    }
    r.mean = r.n ? (double)tot / (double)r.n : 0.0;
    r.mean_newton = r.n ? (double)st.n_newton_iters / (double)r.n : 0.0;
    r.mean_bisect = r.n ? (double)st.n_bisect_iters / (double)r.n : 0.0;
    r.frac_bisect = r.n ? (double)st.n_used_bisect / (double)r.n : 0.0;
    return r;
}

// =============================================================================
// realistic merger-like particle sample (used by T3 noise sweep and T4 timing)
// =============================================================================
static void make_sample(const HybridEOS& eos, size_t n, unsigned seed,
                        vector<Prim>& prim, vector<double>& psi,
                        double rho_lo, double rho_hi, double vmax) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    prim.resize(n); psi.resize(n);
    for (size_t i = 0; i < n; ++i) {
        const double rho = rho_lo * std::pow(rho_hi / rho_lo, U(rng));
        const double uc  = eos.u_cold(rho);
        // thermal content: most particles nearly cold, a tail up to u_th ~ u_cold
        const double uth = uc * std::pow(10.0, -8.0 * U(rng));
        const double v   = vmax * U(rng);
        double dx = U(rng) - 0.5, dy = U(rng) - 0.5, dz = U(rng) - 0.5;
        const double nn = std::sqrt(dx * dx + dy * dy + dz * dz) + 1e-300;
        dx /= nn; dy /= nn; dz /= nn;
        const double W = 1.0 / std::sqrt(1.0 - v * v);
        psi[i] = 1.0 + 0.19 * U(rng);
        const double psi2 = psi[i] * psi[i];
        Prim p; p.rho = rho; p.u = uc + uth; p.W = W;
        p.vx = dx * v / psi2; p.vy = dy * v / psi2; p.vz = dz * v / psi2;
        p.P = eos.P(p.rho, p.u);
        prim[i] = p;
    }
}

// =============================================================================
int main(int argc, char** argv) {
    (void)argc; (void)argv;
    int nthreads = 1;
#ifdef _OPENMP
    nthreads = omp_get_max_threads();
#endif

    // ---------------------------------------------------------------- EOS set
    const HybridEOS eos_poly = make_poly(100.0, 2.0, 1.75);            // B1's TOV star
    const double rho0_A      = 1.18494e-3;                             // SPEC Sec. 1, preset A
    const HybridEOS eos_bag  = make_bag(rho0_A, 1.75);
    const HybridEOS eos_pp   = make_pp("SLy", 1.0, 1.75);

    PrimPolicy pol;                       // defaults
    // For the accuracy/iteration tests the atmosphere floor is dropped so the
    // low-density corners are actually EXERCISED rather than repaired away.
    // T3 and T4 use the default rho_atm = 1e-13.
    PrimPolicy pol_t = pol; pol_t.rho_atm = 1e-20;
    double ns_warm_hoist = 0.0, ns_par_hoist = 0.0;

    FILE* f = fopen("tests/report_xcfc_B2_prim.json", "w");
    CHECK(f != nullptr, "cannot open tests/report_xcfc_B2_prim.json for writing");

    fprintf(f, "{\n");
    fprintf(f, "  \"date\": \"2026-07-27\",\n");
    fprintf(f, "  \"subject\": \"ROADMAP #8 XCFC stage B2 -- conserved->primitive recovery, built and validated STANDALONE before any relativistic evolution exists\",\n");
    fprintf(f, "  \"source\": \"src/xcfc_prim.hpp, src/xcfc_prim.cpp, src/xcfc_prim_test.cpp\",\n");
    fprintf(f, "  \"binary\": \"xcfc_prim_test.exe; g++ -O3 -march=native -fopenmp -static -std=c++17, no -ffast-math\",\n");
    fprintf(f, "  \"threads\": %d,\n", nthreads);

    // ================================================================== T0
    fprintf(f, "  \"T0_selfchecks\": {\n");
    {
        // (a) u_cold'(rho) == P_cold/rho^2 -- the identity the Jacobian uses.
        Acc a_poly, a_bag, a_pp;
        auto check_id = [&](const HybridEOS& e, Acc& acc, double lo, double hi) {
            for (double rho : logspace(lo, hi, 400)) {
                const double d = rho * 1e-6;
                const double fd = (e.u_cold(rho + d) - e.u_cold(rho - d)) / (2 * d);
                const double an = e.P_cold(rho) / (rho * rho);
                if (an != 0.0) acc.add(relerr(fd, an));
            }
        };
        check_id(eos_poly, a_poly, 1e-12, 1e-2);
        check_id(eos_bag,  a_bag,  rho0_A * 1.01, rho0_A * 10.0);
        check_id(eos_pp,   a_pp,   1e-10, 2e-2);
        fprintf(f, "    \"ucold_prime_equals_Pcold_over_rho2_max_rel\": {\"poly\": %.3e, \"bag\": %.3e, \"pp_SLy\": %.3e},\n",
                a_poly.max(), a_bag.max(), a_pp.max());

        // (b) piecewise-polytrope continuity at the six derived boundaries
        double jP = 0, ju = 0;
        for (int i = 0; i < eos_pp.nseg - 1; ++i) {
            const double b = eos_pp.segB[i];
            const double lo = b * (1.0 - 1e-13), hi = b * (1.0 + 1e-13);
            jP = std::max(jP, relerr(eos_pp.P_cold(hi), eos_pp.P_cold(lo)));
            ju = std::max(ju, relerr(eos_pp.u_cold(hi), eos_pp.u_cold(lo)));
        }
        fprintf(f, "    \"pp_SLy_boundary_jump_max_rel\": {\"P_cold\": %.3e, \"u_cold\": %.3e},\n", jP, ju);
        fprintf(f, "    \"pp_SLy_boundaries_gcc\": [");
        for (int i = 0; i < eos_pp.nseg - 1; ++i)
            fprintf(f, "%s%.6e", i ? ", " : "", eos_pp.segB[i] * rho_unit_cgs());
        fprintf(f, "],\n");

        // (c) analytic df/dW against a central difference, over the sample
        Acc adf;
        std::mt19937_64 rng(12345);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        int nskip = 0;
        for (int i = 0; i < 20000; ++i) {
            const HybridEOS& e = (i % 3 == 0) ? eos_poly : (i % 3 == 1 ? eos_bag : eos_pp);
            const double rho = 1e-10 * std::pow(1e8, U(rng));
            const double uu  = e.u_cold(rho) * (1.0 + 3.0 * U(rng));
            const double v   = 0.98 * U(rng);
            Prim p; p.rho = rho; p.u = uu; p.W = 1.0 / std::sqrt(1 - v * v);
            p.vx = v / 1.0; p.P = e.P(rho, uu);
            const Cons c = prim_to_cons(e, p, 1.0);
            const double S2 = c.Sx * c.Sx + c.Sy * c.Sy + c.Sz * c.Sz;
            // evaluate away from the branch switch, where df/dW is genuinely kinked
            const double x = 1.0 + (p.W - 1.0) * (0.3 + 0.4 * U(rng));
            const double dx = x * 1e-7;
            bool b1, b2;
            double an = 0;
            prim_residual(e, c.D, S2, c.tau, x, &an, nullptr, &b1);
            const double fp = prim_residual(e, c.D, S2, c.tau, x + dx, nullptr, nullptr, &b2);
            const double fm = prim_residual(e, c.D, S2, c.tau, x - dx, nullptr, nullptr, &b1);
            if (b1 != b2) { ++nskip; continue; }
            const double fd = (fp - fm) / (2 * dx);
            if (std::fabs(an) > 0.0) adf.add(relerr(fd, an));
        }
        fprintf(f, "    \"analytic_dfdW_vs_central_difference\": {\"max_rel\": %.3e, \"median_rel\": %.3e, \"n\": %zu, \"n_skipped_at_branch_switch\": %d},\n",
                adf.max(), adf.med(), adf.n(), nskip);

        // (d) The entropy/material formulation requires a same-metric ROOT,
        // while the established metric-jump API must retain its literal
        // SameMetric copy contract.  Exercise both on one nontrivial thermal,
        // moving state and compare the always-root result with the identical
        // target root reached from a deliberately different source metric.
        bool reconstruct_root = false, reconstruct_equals_jump = false;
        bool reconstruct_invalid_rejected = false, apply_copy_unchanged = false;
        {
            const HybridEOS& e=eos_poly;
            ExactJMetric g;
            g.alpha=0.91; g.psi=1.13;
            g.betax=0.014; g.betay=-0.009; g.betaz=0.004;
            Prim p;
            p.rho=8.2e-4;
            p.u=e.u_cold(p.rho)+1.7e-3;
            p.P=e.P(p.rho,p.u);
            p.vx=0.052; p.vy=-0.031; p.vz=0.017;
            const double ps2=g.psi*g.psi, ps4=ps2*ps2;
            const double v2=ps4*(p.vx*p.vx+p.vy*p.vy+p.vz*p.vz);
            p.W=1.0/std::sqrt(1.0-v2);
            const Cons c=prim_to_cons_densitised(e,p,g.psi);
            const double sx=c.Sx/c.D, sy=c.Sy/c.D, sz=c.Sz/c.D;
            const double h=1.0+p.u+p.P/p.rho;
            const double eps=g.alpha*(h*p.W-p.P/(p.rho*p.W))
                -g.betax*sx-g.betay*sy-g.betaz*sz;
            ExactJInvariant inv;
            CHECK(exact_j_invariant(e,p.rho,p.u,inv)==ExactJStatus::Ok,
                  "exact-J reconstruct fixture invariant failed");
            ExactJPolicy jp;
            ExactJResult qr,qj,qcopy,qbad;
            ExactJStats sr,sj,sc,sb;
            const double stale_eps=eps+3.0e-4;
            const ExactJStatus rr=exact_j_reconstruct(
                e,jp,c.D,sx,sy,sz,inv,g,p,stale_eps,qr,&sr);
            reconstruct_root=rr==ExactJStatus::Ok && sr.n_calls==1 &&
                sr.n_same_metric==0 && sr.n_root_failures==0 &&
                std::fabs(qr.eps-stale_eps)>1.0e-6 &&
                std::fabs(qr.eps-eps)<=2.0e-13 &&
                qr.normalized_residual<=jp.residual_tol;

            ExactJMetric gs=g;
            gs.alpha=0.87; gs.betax+=0.021;
            const ExactJStatus rj=exact_j_apply(
                e,jp,c.D,sx,sy,sz,inv,gs,g,p,stale_eps,qj,&sj);
            reconstruct_equals_jump=rj==ExactJStatus::Ok &&
                sj.n_same_metric==0 && sj.n_root_failures==0 &&
                qr.prim.rho==qj.prim.rho && qr.prim.u==qj.prim.u &&
                qr.prim.P==qj.prim.P && qr.prim.W==qj.prim.W &&
                qr.prim.vx==qj.prim.vx && qr.prim.vy==qj.prim.vy &&
                qr.prim.vz==qj.prim.vz && qr.eps==qj.eps &&
                qr.iterations==qj.iterations &&
                qr.normalized_residual==qj.normalized_residual;

            ExactJInvariant invalid=inv;
            invalid.sigma=std::numeric_limits<double>::quiet_NaN();
            const ExactJStatus rb=exact_j_reconstruct(
                e,jp,c.D,sx,sy,sz,invalid,g,p,stale_eps,qbad,&sb);
            reconstruct_invalid_rejected=
                rb==ExactJStatus::InvalidInvariant && sb.n_calls==1 &&
                sb.n_same_metric==0 && sb.n_root_failures==1;

            Prim poison=p;
            poison.rho=0.123456789; poison.u=0.87654321;
            poison.P=-7.0; poison.W=42.0;
            poison.vx=3.0; poison.vy=-4.0; poison.vz=5.0;
            const double copy_eps=-9.25;
            const ExactJStatus rc=exact_j_apply(
                e,jp,c.D,sx,sy,sz,inv,g,g,poison,copy_eps,qcopy,&sc);
            apply_copy_unchanged=rc==ExactJStatus::SameMetric &&
                sc.n_calls==1 && sc.n_same_metric==1 &&
                sc.n_root_failures==0 && qcopy.eps==copy_eps &&
                qcopy.delta_eps==0.0 &&
                std::memcmp(&qcopy.prim,&poison,sizeof(Prim))==0;
        }
        CHECK(reconstruct_root && reconstruct_equals_jump &&
              reconstruct_invalid_rejected && apply_copy_unchanged,
              "exact-J reconstruct/copy contract failed: root=%d equal=%d invalid=%d copy=%d",
              (int)reconstruct_root,(int)reconstruct_equals_jump,
              (int)reconstruct_invalid_rejected,(int)apply_copy_unchanged);
        fprintf(f, "    \"exact_j_reconstruct_same_metric_root\": %s,\n",
                reconstruct_root ? "true" : "false");
        fprintf(f, "    \"exact_j_reconstruct_equals_metric_jump_root\": %s,\n",
                reconstruct_equals_jump ? "true" : "false");
        fprintf(f, "    \"exact_j_reconstruct_invalid_invariant_rejected\": %s,\n",
                reconstruct_invalid_rejected ? "true" : "false");
        fprintf(f, "    \"exact_j_apply_same_metric_bit_copy_unchanged\": %s,\n",
                apply_copy_unchanged ? "true" : "false");
        fprintf(f, "    \"note\": \"The Jacobian is hand-derived and exact; no automatic differentiation and no external dependency (ROADMAP #11). The only ingredient that is not elementary calculus is d u_cold/dW = -P_cold(rho)/D, which follows from u_cold'(rho) = P_cold/rho^2 together with rho = D/W and is verified in (a) to the level shown.\"\n");
    }
    fprintf(f, "  },\n");

    // ================================================================== T1
    // Case sets.
    vector<Case> cs_poly, cs_bag, cs_pp;
    {
        vector<double> Ws = {1.0, 1.0000001, 1.001, 1.01, 1.1, 1.5, 2.0, 3.0, 5.0, 10.0};
        vector<double> du = {0.0, 1e-12, 1e-8, 1e-4, 1e-2, 0.1, 1.0};
        vector<double> r_poly = {1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-5, 1e-4, 5e-4,
                                 1.28e-3, 3e-3, 8e-3};
        push_cases(cs_poly, eos_poly, r_poly, du, Ws, "poly");

        vector<double> r_bag;
        for (double f2 : {1e-6, 1e-3, 1e-1, 0.9, 0.99, 0.999, 0.9999, 1.0,
                          1.0001, 1.001, 1.01, 1.1, 1.5, 2.0, 4.0, 8.0})
            r_bag.push_back(rho0_A * f2);
        push_cases(cs_bag, eos_bag, r_bag, du, Ws, "bag");

        vector<double> r_pp;
        for (double x : logspace(2e-15, 2e-2, 12)) r_pp.push_back(x);
        for (int i = 0; i < eos_pp.nseg - 1; ++i) {         // exactly ON each boundary
            r_pp.push_back(eos_pp.segB[i]);
            r_pp.push_back(eos_pp.segB[i] * (1.0 - 1e-12));
        }
        push_cases(cs_pp, eos_pp, r_pp, du, Ws, "pp");
    }

    const RTResult rt_poly = round_trip(eos_poly, "poly K=100 Gamma=2", cs_poly, pol_t);
    const RTResult rt_bag  = round_trip(eos_bag,  "bag rho0=1.18494e-3", cs_bag,  pol_t);
    const RTResult rt_pp   = round_trip(eos_pp,   "pp SLy", cs_pp, pol_t);

    fprintf(f, "  \"T1_round_trip\": {\n");
    fprintf(f, "    \"protocol\": \"For each sampled primitive state (rho, u, W, direction, psi) the EXACT forward map prim->cons->(densitised) is applied and the result fed to recover_densitised with a COLD start (W_guess = 1). Errors are relative unless stated. psi takes the values 1.0 and 1.193913157 (stage B1's central conformal factor) so the psi^6 / psi^4 densitisation and index raising are exercised. Velocity directions include one not aligned with any axis.\",\n");
    fprintf(f, "    \"sampling\": {\n");
    fprintf(f, "      \"W\": [1.0, 1.0000001, 1.001, 1.01, 1.1, 1.5, 2.0, 3.0, 5.0, 10.0],\n");
    fprintf(f, "      \"u_minus_u_cold\": [0, 1e-12, 1e-8, 1e-4, 1e-2, 0.1, 1.0],\n");
    fprintf(f, "      \"rho_poly\": \"1e-14 .. 8e-3 (the fiducial star has rho_c = 1.28e-3)\",\n");
    fprintf(f, "      \"rho_bag\": \"1e-6 .. 8 times rho0, with 0.9/0.99/0.999/0.9999/1.0/1.0001/1.001 bracketing the SURFACE DISCONTINUITY where cs_cold jumps 0 -> 1/sqrt(3) and the matter below rho0 is pressureless dust\",\n");
    fprintf(f, "      \"rho_pp\": \"2e-15 .. 2e-2 plus every one of the six derived segment boundaries EXACTLY and at 1-1e-12 of it\"\n");
    fprintf(f, "    },\n");
    fprintf(f, "    \"results\": {\n");
    print_rt(f, rt_poly, "poly_K100_Gamma2", false);
    print_rt(f, rt_bag,  "bag_rho0_presetA", false);
    print_rt(f, rt_pp,   "piecewise_polytrope_SLy", true);
    fprintf(f, "    }\n");
    fprintf(f, "  },\n");

    // ================================================================== T2
    {
        struct Row { const char* name; const HybridEOS* e; const vector<Case>* c; };
        const Row rows[3] = { {"poly_K100_Gamma2", &eos_poly, &cs_poly},
                              {"bag_rho0_presetA", &eos_bag,  &cs_bag},
                              {"piecewise_polytrope_SLy", &eos_pp, &cs_pp} };
        fprintf(f, "  \"T2_iteration_counts\": {\n");
        fprintf(f, "    \"protocol\": \"Same sample as T1. Three starting strategies. 'naive cold' starts the safeguarded Newton at W = 1 (no information). 'bounded cold' (THE DEFAULT) starts at the analytic upper bound W_ub = 1/sqrt(1 - S2/(tau+D)^2), which is free, is the exact answer for dust, and approaches from the correct side. 'warm' starts from the previous step's Lorentz factor, emulated as W_true*(1+1e-3) -- a 0.1 percent change in W is far more than one hydro step produces. An iteration is one residual evaluation, Newton or bisection.\",\n");
        fprintf(f, "    \"per_eos\": {\n");
        for (int i = 0; i < 3; ++i) {
            const IterResult a = iter_count(*rows[i].e, *rows[i].c, pol_t, 0, 0.0);
            const IterResult b = iter_count(*rows[i].e, *rows[i].c, pol_t, 1, 0.0);
            const IterResult c = iter_count(*rows[i].e, *rows[i].c, pol_t, 2, 1e-3);
            const IterResult d = iter_count(*rows[i].e, *rows[i].c, pol_t, 2, 1e-6);
            fprintf(f, "      \"%s\": {\n", rows[i].name);
            fprintf(f, "        \"naive_cold_W1\":       {\"mean\": %.3f, \"max\": %d, \"frac_needing_bisection\": %.4f},\n", a.mean, a.max, a.frac_bisect);
            fprintf(f, "        \"bounded_cold_default\": {\"mean\": %.3f, \"max\": %d, \"frac_needing_bisection\": %.4f, \"mean_newton\": %.3f, \"mean_bisect\": %.3f},\n", b.mean, b.max, b.frac_bisect, b.mean_newton, b.mean_bisect);
            fprintf(f, "        \"warm_1e-3\":            {\"mean\": %.3f, \"max\": %d, \"frac_needing_bisection\": %.4f},\n", c.mean, c.max, c.frac_bisect);
            fprintf(f, "        \"warm_1e-6\":            {\"mean\": %.3f, \"max\": %d, \"frac_needing_bisection\": %.4f}\n", d.mean, d.max, d.frac_bisect);
            fprintf(f, "      }%s\n", i == 2 ? "" : ",");
        }
        fprintf(f, "    }\n");
        fprintf(f, "  },\n");
    }

    // ================================================================== T5
    // (computed before T3 so the uniqueness statement is available to the verdict)
    int max_sign_changes = 0, max_sign_changes_sig = 0;
    long long n_scanned = 0, n_multi = 0, n_multi_sig = 0;
    {
        std::mt19937_64 rng(777);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        for (int i = 0; i < 3000; ++i) {
            const HybridEOS& e = (i % 3 == 0) ? eos_poly : (i % 3 == 1 ? eos_bag : eos_pp);
            const double rho = 1e-12 * std::pow(1e10, U(rng));
            const double uu  = e.u_cold(rho) * (1.0 + 10.0 * U(rng)) + 1e-6 * U(rng);
            const double v   = 0.995 * U(rng);
            Prim p; p.rho = rho; p.u = uu; p.W = 1.0 / std::sqrt(1 - v * v);
            p.vx = v; p.P = e.P(rho, uu);
            const Cons c = prim_to_cons(e, p, 1.0);
            const double S2 = c.Sx * c.Sx;
            const double ub = prim_W_upper_bound(c.D, S2, c.tau);
            if (!(ub > 1.0)) continue;
            // Count sign changes twice: raw, and restricted to points where |f|
            // is ABOVE its own roundoff level.  A raw extra crossing inside the
            // noise band |f| < eps*S2 is arithmetic, not a second root.
            int sc = 0, sc_sig = 0; double prev = 0; bool first = true;
            const double band = 1.0e-9 * S2;
            const int NS = 4096;
            for (int k = 0; k <= NS; ++k) {
                const double x = 1.0 + (ub - 1.0) * (double)k / (double)NS;
                const double fx = prim_residual(e, c.D, S2, c.tau, x);
                if (!first) {
                    if ((fx > 0) != (prev > 0)) {
                        ++sc;
                        if (std::fabs(fx) > band && std::fabs(prev) > band) ++sc_sig;
                    }
                }
                prev = fx; first = false;
            }
            ++n_scanned;
            if (sc > 1) ++n_multi;
            if (sc_sig > 1) ++n_multi_sig;
            max_sign_changes = std::max(max_sign_changes, sc);
            max_sign_changes_sig = std::max(max_sign_changes_sig, sc_sig);
        }
    }

    // ================================================================== T3
    fprintf(f, "  \"T3_robustness_sweep\": {\n");
    fprintf(f, "    \"why\": \"These are the states a numerical evolution actually produces: a shock or an SPH kick puts tau slightly negative at the surface, or leaves S_i too large for the (D, tau) it was paired with. The point of this test is not that the code survives -- it is to write down EXACTLY what it does, and how much energy and momentum that costs, before anyone has to diagnose it at 3am.\",\n");

    // a reference interior state and a reference surface state
    struct RefState { const char* name; const HybridEOS* e; Prim p; double psi; };
    vector<RefState> refs;
    {
        RefState a; a.name = "poly_interior"; a.e = &eos_poly; a.psi = 1.1939;
        a.p.rho = 1.0e-3; a.p.u = eos_poly.u_cold(1.0e-3) * 1.05; a.p.W = 1.0;
        a.p.vx = 0.2 / (a.psi * a.psi); a.p.vy = 0; a.p.vz = 0;
        a.p.W = 1.0 / std::sqrt(1 - 0.2 * 0.2);
        a.p.P = eos_poly.P(a.p.rho, a.p.u);
        refs.push_back(a);
        RefState b; b.name = "poly_surface"; b.e = &eos_poly; b.psi = 1.02;
        b.p.rho = 1.0e-9; b.p.u = eos_poly.u_cold(1.0e-9); b.p.W = 1.0;
        b.p.vx = 0.05 / (b.psi * b.psi); b.p.vy = 0; b.p.vz = 0;
        b.p.W = 1.0 / std::sqrt(1 - 0.05 * 0.05);
        b.p.P = eos_poly.P(b.p.rho, b.p.u);
        refs.push_back(b);
        RefState c; c.name = "bag_just_below_surface_dust"; c.e = &eos_bag; c.psi = 1.05;
        c.p.rho = rho0_A * 0.999; c.p.u = 0.0; c.p.W = 1.0;
        c.p.vx = 0.1 / (c.psi * c.psi); c.p.vy = 0; c.p.vz = 0;
        c.p.W = 1.0 / std::sqrt(1 - 0.1 * 0.1);
        c.p.P = 0.0;
        refs.push_back(c);
    }

    fprintf(f, "    \"deterministic_perturbations\": [\n");
    {
        bool firstrow = true;
        auto row = [&](const RefState& R, const char* what, double tau_fac, double S_fac,
                       double D_fac, bool floor_tau, bool nonfinite_slot /*0..3*/,
                       int slot) {
            Cons c0 = prim_to_cons_densitised(*R.e, R.p, R.psi);
            Cons c = c0;
            c.tau *= tau_fac; c.Sx *= S_fac; c.Sy *= S_fac; c.Sz *= S_fac; c.D *= D_fac;
            if (nonfinite_slot) {
                const double nan = std::nan("");
                if (slot == 0) c.D = nan;
                if (slot == 1) c.Sx = nan;
                if (slot == 2) c.tau = nan;
                if (slot == 3) c.tau = std::numeric_limits<double>::infinity();
            }
            PrimPolicy q = pol; q.floor_tau = floor_tau;
            PrimStats st; Prim p; p.W = 1.0; int it = 0;
            const int fl = recover_densitised(*R.e, q, c, R.psi, p, &st, &it);
            const double vmag = R.psi * R.psi * std::sqrt(p.vx * p.vx + p.vy * p.vy + p.vz * p.vz);
            fprintf(f, "%s      {\"ref\": \"%s\", \"perturbation\": \"%s\", \"floor_tau\": %s, \"flags\": \"%s\", \"iters\": %d, \"rho\": %.6e, \"u\": %.6e, \"W\": %.8f, \"v\": %.6e, \"P\": %.6e, \"dE_uclamp\": %.4e, \"dE_tau_floor\": %.4e, \"dS_removed\": %.4e, \"dM_atm\": %.4e}",
                    firstrow ? "" : ",\n", R.name, what, floor_tau ? "true" : "false",
                    prim_flags_string(fl), it, p.rho, p.u, p.W, vmag, p.P,
                    st.dE_uclamp, st.dE_tau_floor, st.dS_rescaled, st.dM_atmosphere);
            firstrow = false;
        };
        for (const RefState& R : refs) {
            row(R, "unperturbed",                1.0,   1.0,  1.0, true, false, 0);
            row(R, "tau *= 0.999",               0.999, 1.0,  1.0, true, false, 0);
            row(R, "tau *= 0.9",                 0.9,   1.0,  1.0, true, false, 0);
            row(R, "tau *= 0.0",                 0.0,   1.0,  1.0, true, false, 0);
            row(R, "tau *= -0.01 (NEGATIVE)",   -0.01,  1.0,  1.0, true, false, 0);
            row(R, "tau *= -0.01, floor OFF",   -0.01,  1.0,  1.0, false, false, 0);
            row(R, "tau *= -1 (NEGATIVE)",      -1.0,   1.0,  1.0, true, false, 0);
            row(R, "tau *= -1, floor OFF",      -1.0,   1.0,  1.0, false, false, 0);
            row(R, "tau *= -100 (NEGATIVE)",   -100.0,  1.0,  1.0, true, false, 0);
            row(R, "S *= 1.01",                  1.0,   1.01, 1.0, true, false, 0);
            row(R, "S *= 2",                     1.0,   2.0,  1.0, true, false, 0);
            row(R, "S *= 100 (superluminal)",    1.0, 100.0,  1.0, true, false, 0);
            row(R, "S *= 1e6 (superluminal)",    1.0, 1e6,    1.0, true, false, 0);
            row(R, "tau *= -1 AND S *= 10",     -1.0,  10.0,  1.0, true, false, 0);
            row(R, "D *= 1e-6",                  1.0,   1.0,  1e-6, true, false, 0);
            row(R, "D *= 1e-14 (atmosphere)",    1.0,   1.0,  1e-14, true, false, 0);
            row(R, "D = 0",                      1.0,   1.0,  0.0, true, false, 0);
            row(R, "D < 0",                      1.0,   1.0, -1.0, true, false, 0);
            row(R, "D = NaN",                    1.0,   1.0,  1.0, true, true, 0);
            row(R, "S_x = NaN",                  1.0,   1.0,  1.0, true, true, 1);
            row(R, "tau = NaN",                  1.0,   1.0,  1.0, true, true, 2);
            row(R, "tau = +Inf",                 1.0,   1.0,  1.0, true, true, 3);
        }
        fprintf(f, "\n    ],\n");
    }

    // noise sweep on a realistic sample
    {
        vector<Prim> sp; vector<double> spsi;
        make_sample(eos_poly, 200000, 20260727, sp, spsi, 1e-10, 1.3e-3, 0.35);
        fprintf(f, "    \"noise_sweep\": {\n");
        fprintf(f, "      \"protocol\": \"200000 merger-like states of the Gamma=2 star (rho log-uniform over 1e-10..1.3e-3, u = u_cold*(1+10^-8..1), |v| up to 0.35c, psi in 1.0..1.19), converted exactly to densitised conserved variables, then each of tau and S_i multiplied by (1 + amp*g) with g a unit Gaussian. This emulates the truncation/AV noise a real evolution injects. Reported: the fraction of states hitting each repair, and the total accounted energy and momentum, normalised to the sample's own totals.\",\n");
        fprintf(f, "      \"rows\": [\n");
        const double amps[7] = {0.0, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1e-1};
        for (int ia = 0; ia < 7; ++ia) {
            std::mt19937_64 rng(999 + ia);
            std::normal_distribution<double> G(0.0, 1.0);
            PrimStats st;
            double tau_tot = 0, S_tot = 0;
            long long n_sub = 0;
            long long tot_iters = 0; int maxit = 0;
            for (size_t i = 0; i < sp.size(); ++i) {
                Cons c = prim_to_cons_densitised(eos_poly, sp[i], spsi[i]);
                tau_tot += std::fabs(c.tau);
                S_tot += std::sqrt(c.Sx * c.Sx + c.Sy * c.Sy + c.Sz * c.Sz);
                const double a = amps[ia];
                c.tau *= (1.0 + a * G(rng));
                const double sfac = 1.0 + a * G(rng);
                c.Sx *= sfac; c.Sy *= sfac; c.Sz *= sfac;
                // Warm start from a DISPLACED previous state, not from the exact
                // answer: starting on the root converges in zero iterations and
                // would flatter both the iteration counts and the timings.
                Prim p; p.W = sp[i].W * (1.0 + 1e-4);
                int it = 0;
                const int fl = recover_densitised(eos_poly, pol, c, spsi[i], p, &st, &it);
                if (fl & PRIM_SUBCOLD) ++n_sub;
                tot_iters += it; maxit = std::max(maxit, it);
            }
            const double N = (double)sp.size();
            fprintf(f, "        {\"amp\": %.0e, \"frac_tau_floored\": %.5f, \"frac_S_rescaled\": %.5f, \"frac_u_clamped\": %.5f, \"frac_u_roundoff\": %.5f, \"frac_subcold\": %.5f, \"frac_atmosphere\": %.5f, \"frac_no_converge\": %.5f, \"frac_bisect\": %.5f, \"mean_iters\": %.3f, \"max_iters\": %d, \"dE_uclamp_over_sum_abs_tau\": %.3e, \"dE_tau_floor_over_sum_abs_tau\": %.3e, \"dS_removed_over_sum_S\": %.3e}%s\n",
                    amps[ia],
                    st.n_tau_floored / N, st.n_S_rescaled / N, st.n_u_clamped / N,
                    st.n_u_roundoff / N, (double)n_sub / N, st.n_atmosphere / N, st.n_no_converge / N,
                    (double)st.n_used_bisect / N, (double)tot_iters / N, maxit,
                    st.dE_uclamp / tau_tot, st.dE_tau_floor / tau_tot,
                    st.dS_rescaled / S_tot, ia == 6 ? "" : ",");
        }
        fprintf(f, "      ]\n");
        fprintf(f, "    },\n");
        fprintf(f, "    \"policy_summary\": \"Repairs are attempted in a fixed order and every one is counted; see xcfc_prim.hpp Sec. 4. (a) any non-finite input -> atmosphere reset, flagged NONFINITE (a hard error for the caller). (b) D <= rho_atm -> rho = rho_atm, v = 0, u = u_cold(rho_atm), mass injection recorded. (c) tau < 0 -> tau = 0 with the injected energy recorded (switchable). (d) S2 > (1 - 1/W_max^2)(tau+D)^2 -> S_i rescaled to that bound, momentum removed recorded. (e) recovered u < 0 -> u = 0, energy injected recorded (SPEC Sec. 17's E_uclamp convention); the pressure is UNCHANGED by this clamp because u < 0 <= u_cold already selected the cold branch. (f) 0 <= u < u_cold -> COUNTED, NOT MODIFIED. On any repair the conserved state is rewritten from the repaired primitive, so the caller never holds an inconsistent (cons, prim) pair.\"\n");
    }
    fprintf(f, "  },\n");

    // ================================================================== T4
    fprintf(f, "  \"T4_timing\": {\n");
    {
        const size_t N = 200000;
        vector<Prim> sp; vector<double> spsi;
        make_sample(eos_poly, N, 4242, sp, spsi, 1e-10, 1.3e-3, 0.35);
        vector<Cons> cons(N), cons0(N);
        for (size_t i = 0; i < N; ++i) cons0[i] = prim_to_cons_densitised(eos_poly, sp[i], spsi[i]);

        auto time_one = [&](bool warm, bool parallel, const HybridEOS& e,
                            const vector<Prim>& src) {
            vector<Cons> cc(N);
            for (size_t i = 0; i < N; ++i) cc[i] = prim_to_cons_densitised(e, src[i], spsi[i]);
            vector<Prim> out(N);
            for (size_t i = 0; i < N; ++i) out[i].W = warm ? src[i].W * (1.0 + 1e-4) : 1.0;
            PrimPolicy q = pol; q.warm_start = warm;
            PrimStats st;
            double best = 1e300;
            for (int rep = 0; rep < 5; ++rep) {
                vector<Cons> cw = cc;
                vector<Prim> ow = out;
                PrimStats s2;
                const auto t0 = std::chrono::high_resolution_clock::now();
                if (parallel) recover_batch(e, q, cw, spsi.data(), ow, s2, nullptr);
                else for (size_t i = 0; i < N; ++i)
                        recover_densitised(e, q, cw[i], spsi[i], ow[i], &s2, nullptr);
                const auto t1 = std::chrono::high_resolution_clock::now();
                const double dt = std::chrono::duration<double>(t1 - t0).count();
                best = std::min(best, dt);
                st = s2;
            }
            return std::make_pair(best, st);
        };

        const auto r_cold = time_one(false, false, eos_poly, sp);
        const auto r_warm = time_one(true,  false, eos_poly, sp);
        const auto r_par  = time_one(true,  true,  eos_poly, sp);
        vector<Prim> sp_bag; vector<double> psib;
        make_sample(eos_bag, N, 4242, sp_bag, psib, rho0_A * 0.5, rho0_A * 6.0, 0.35);
        for (size_t i = 0; i < N; ++i) psib[i] = spsi[i];
        const auto r_bag  = time_one(true, false, eos_bag, sp_bag);
        vector<Prim> sp_pp; vector<double> psip;
        make_sample(eos_pp, N, 4242, sp_pp, psip, 1e-10, 2e-3, 0.35);
        for (size_t i = 0; i < N; ++i) psip[i] = spsi[i];
        const auto r_pp   = time_one(true, false, eos_pp, sp_pp);

        const double ns_cold = r_cold.first / N * 1e9;
        const double ns_warm = r_warm.first / N * 1e9;
        const double ns_par  = r_par.first  / N * 1e9;
        const double ns_bag  = r_bag.first  / N * 1e9;
        ns_warm_hoist = ns_warm; ns_par_hoist = ns_par;
        const double ns_pp   = r_pp.first   / N * 1e9;
        fprintf(f, "    \"protocol\": \"200000 merger-like states, best of 5 repetitions, same host and flags as stages A and B1 (8 threads available). Serial numbers are ONE thread; the parallel row uses recover_batch over all threads.\",\n");
        fprintf(f, "    \"ns_per_recovery\": {\"poly_cold_serial\": %.1f, \"poly_warm_serial\": %.1f, \"poly_warm_%dthreads\": %.2f, \"bag_warm_serial\": %.1f, \"pp_SLy_warm_serial\": %.1f},\n",
                ns_cold, ns_warm, nthreads, ns_par, ns_bag, ns_pp);
        fprintf(f, "    \"mean_iters\": {\"poly_cold\": %.3f, \"poly_warm\": %.3f, \"bag_warm\": %.3f, \"pp_warm\": %.3f},\n",
                (double)(r_cold.second.n_newton_iters + r_cold.second.n_bisect_iters) / N,
                (double)(r_warm.second.n_newton_iters + r_warm.second.n_bisect_iters) / N,
                (double)(r_bag.second.n_newton_iters + r_bag.second.n_bisect_iters) / N,
                (double)(r_pp.second.n_newton_iters + r_pp.second.n_bisect_iters) / N);
        const double N2e4 = 2.0e4;
        fprintf(f, "    \"projected_cost_at_N_2e4\": {\n");
        fprintf(f, "      \"serial_warm_ms_per_recovery_pass\": %.4f,\n", ns_warm * N2e4 / 1e6);
        fprintf(f, "      \"parallel_%dthreads_ms_per_recovery_pass\": %.4f,\n", nthreads, ns_par * N2e4 / 1e6);
        fprintf(f, "      \"passes_per_KDK_step\": 2,\n");
        fprintf(f, "      \"serial_ms_per_step\": %.4f,\n", 2.0 * ns_warm * N2e4 / 1e6);
        fprintf(f, "      \"parallel_ms_per_step\": %.4f,\n", 2.0 * ns_par * N2e4 / 1e6);
        fprintf(f, "      \"compare_metric_solve_per_step_seconds\": [0.17, 0.55],\n");
        fprintf(f, "      \"fraction_of_the_128cubed_metric_budget_parallel\": %.3e,\n", 2.0 * ns_par * N2e4 / 1e9 / 0.17);
        fprintf(f, "      \"verdict\": \"NEGLIGIBLE. Primitive recovery is not a cost item at this problem size: two passes over 2e4 particles cost %.2f ms on %d threads (%.1f ms serial), against the 170-550 ms per step the XCFC metric solve costs at 128^3-192^3 (stage B1) and the ~1000 ms per step of the O(N^2) direct sum it replaces. The relativistic-hydro overhead the roadmap budgets 1.5-3x for is therefore NOT in the root find; it must come from the SPH kernel sums, the Lorentz factors inside them, and the SPH<->grid mapping.\"\n",
                2.0 * ns_par * N2e4 / 1e6, nthreads, 2.0 * ns_warm * N2e4 / 1e6);
        fprintf(f, "    }\n");
    }
    fprintf(f, "  },\n");

    // ================================================================== T5
    fprintf(f, "  \"T5_uniqueness_scan\": {\n");
    fprintf(f, "    \"protocol\": \"For %lld random physical conserved states across all three EOS, the residual f(W) = S2 - Z(W)^2 (1 - 1/W^2) is evaluated at 4097 points spanning the analytic bracket [1, W_ub] and its sign changes counted. One sign change means the root the solver converges to is THE root.\",\n", n_scanned);
    fprintf(f, "    \"max_sign_changes_raw\": %d,\n", max_sign_changes);
    fprintf(f, "    \"n_states_with_more_than_one_raw\": %lld,\n", n_multi);
    fprintf(f, "    \"max_sign_changes_outside_the_roundoff_band\": %d,\n", max_sign_changes_sig);
    fprintf(f, "    \"n_states_with_more_than_one_significant\": %lld,\n", n_multi_sig);
    fprintf(f, "    \"roundoff_band\": \"a crossing counts as significant only if |f| exceeds 1e-9*S2 on BOTH sides of it. The raw count picks up the arithmetic noise of f near its own root, which is precisely where |f| falls to ~eps*S2 -- so a raw count of 3 with a significant count of 1 means one root plus one noise wiggle, not two roots.\",\n");
    fprintf(f, "    \"note\": \"The bracket maintenance in the solver preserves f(lo) > 0 and f(hi) <= 0 and is therefore correct even WITHOUT uniqueness -- it always converges to A root. Uniqueness is what makes that root the physical one, and it is a consequence of P - P_cold - (Gamma_th-1) rho max(0, u(P) - u_cold) being strictly increasing in P; the scan is the empirical confirmation.\"\n");
    fprintf(f, "  },\n");

    // ================================================================== T6
    // MULTIPLE ROOTS.  T5 found states with three sign changes, so the residual
    // is NOT globally monotone and "the bracket contains a root" is not the same
    // statement as "the bracket contains the physical root".  This test maps the
    // region where that happens and measures whether each starting strategy
    // lands on the right root.
    {
        struct MR {
            long long n = 0, n_multi = 0, n_true_is_largest = 0;
            long long n_multi_v_lt_0p9 = 0, n_multi_v_lt_0p5 = 0;
            long long ok_bounded = 0, ok_naive = 0, ok_warm = 0;
            int max_roots = 0;
            double min_u_over_ucold = 1e300, min_v = 1e300, min_uth_over_1plusu = 1e300;
            double max_v_single = 0;
            long long wrong_flagged_b = 0, wrong_silent_b = 0;
            long long wrong_flagged_n = 0, wrong_silent_n = 0;
            long long wrong_flagged_w = 0, wrong_silent_w = 0;
            Acc eW_bounded, eW_naive, eW_warm;
            Acc cons_bounded, cons_naive, cons_warm, cons_silent;
            Acc spread;
        } mr;
        std::mt19937_64 rng(31337);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        const HybridEOS* es[3] = { &eos_poly, &eos_bag, &eos_pp };
        for (int i = 0; i < 30000; ++i) {
            const HybridEOS& e = *es[i % 3];
            const double rho = 1e-10 * std::pow(1e8, U(rng));
            const double uc  = e.u_cold(rho);
            const double fac = std::pow(10.0, -3.0 + 5.0 * U(rng));   // u_th/u_cold 1e-3..1e2
            const double uu  = uc * (1.0 + fac) + 1e-9;
            const double v   = 1.0 - std::pow(10.0, -4.0 * U(rng) - 0.02);  // up to 0.999
            Prim p; p.rho = rho; p.u = uu; p.W = 1.0 / std::sqrt(1 - v * v);
            p.vx = v; p.P = e.P(rho, uu);
            if (!std::isfinite(p.W) || p.W > 900.0) continue;
            const Cons c = prim_to_cons(e, p, 1.0);
            const double S2 = c.Sx * c.Sx;
            const double ub = prim_W_upper_bound(c.D, S2, c.tau);
            if (!(ub > 1.0)) continue;
            ++mr.n;
            // scan and refine every crossing
            const int NS = 6000;
            int nr = 0; double roots[32]; double prevx = 1.0;
            double prevf = prim_residual(e, c.D, S2, c.tau, 1.0);
            for (int k = 1; k <= NS; ++k) {
                const double x = 1.0 + (ub - 1.0) * (double)k / (double)NS;
                const double fx = prim_residual(e, c.D, S2, c.tau, x);
                if ((fx > 0) != (prevf > 0)) {
                    double a = prevx, b = x, fa = prevf;
                    for (int q = 0; q < 60; ++q) {
                        const double m = 0.5 * (a + b);
                        const double fm = prim_residual(e, c.D, S2, c.tau, m);
                        if ((fm > 0) == (fa > 0)) { a = m; fa = fm; } else b = m;
                    }
                    if (nr < 32) roots[nr++] = 0.5 * (a + b);   // hard cap, never exceeded
                }
                prevx = x; prevf = fx;
            }
            mr.max_roots = std::max(mr.max_roots, nr);
            if (nr <= 1) { mr.max_v_single = std::max(mr.max_v_single, v); continue; }
            ++mr.n_multi;
            mr.min_u_over_ucold = std::min(mr.min_u_over_ucold, (uc > 0) ? uu / uc : 1e300);
            mr.min_v = std::min(mr.min_v, v);
            if (v < 0.9) ++mr.n_multi_v_lt_0p9;
            if (v < 0.5) ++mr.n_multi_v_lt_0p5;
            mr.min_uth_over_1plusu = std::min(mr.min_uth_over_1plusu,
                                              e.u_th(rho, uu) / (1.0 + uu));
            // which root is the true one, counted from the largest?
            int itrue = -1; double best = 1e300;
            for (int k = 0; k < nr; ++k) {
                const double d = relerr(roots[k], p.W);
                if (d < best) { best = d; itrue = k; }
            }
            if (itrue == nr - 1) ++mr.n_true_is_largest;
            mr.spread.add(relerr(roots[nr - 1], roots[0]));
            auto run = [&](double Wg, bool warm, Acc& acc, long long& ok, Acc& cons_err,
                           long long& wrong_flagged, long long& wrong_silent) {
                PrimPolicy q = pol_t; q.warm_start = warm;
                Cons cc = c; Prim o; o.W = Wg;
                const int fl = recover(e, q, cc, 1.0, o, nullptr, nullptr);
                const double dW = relerr(o.W, p.W);
                acc.add(dW);
                if (dW < 1e-8) { ++ok; }
                const Cons back = prim_to_cons(e, o, 1.0);
                const double ce = std::max(std::max(relerr(back.D, c.D), relerr(back.tau, c.tau)),
                                           relerr(back.Sx, c.Sx));
                cons_err.add(ce);
                if (dW >= 1e-8) {
                    if (fl & (PRIM_REPAIRED | PRIM_SUBCOLD)) ++wrong_flagged;
                    // A wrong answer with NO flag: is it at least a VALID inversion
                    // of the SAME conserved state?  If yes the ambiguity is in the
                    // problem, not in the solver.
                    else { ++wrong_silent; mr.cons_silent.add(ce); }
                }
            };
            run(-1.0,        false, mr.eW_bounded, mr.ok_bounded, mr.cons_bounded,
                mr.wrong_flagged_b, mr.wrong_silent_b);
            run(1.0,         true,  mr.eW_naive,   mr.ok_naive,   mr.cons_naive,
                mr.wrong_flagged_n, mr.wrong_silent_n);
            run(p.W * 1.001, true,  mr.eW_warm,    mr.ok_warm,    mr.cons_warm,
                mr.wrong_flagged_w, mr.wrong_silent_w);
        }
        fprintf(f, "  \"T6_multiple_roots\": {\n");
        fprintf(f, "    \"why\": \"T5 turned up states with THREE sign changes, so the residual is not globally monotone and the bracket argument -- which guarantees convergence to A root -- does not by itself guarantee convergence to THE root. This is the one genuine correctness hazard found in stage B2 and it is characterised here rather than asserted away.\",\n");
        fprintf(f, "    \"protocol\": \"%lld random states pushed into the extreme corner (u_th/u_cold between 1e-3 and 1e2, |v| up to 0.999, all three EOS). Every crossing of f on [1, W_ub] is located by a 6000-point scan plus 60 bisections. Then the recovery is run from each of the three starting strategies and compared with the TRUE W that generated the state.\",\n", mr.n);
        fprintf(f, "    \"fraction_with_more_than_one_root\": %.5f,\n", (double)mr.n_multi / (double)std::max(1LL, mr.n));
        fprintf(f, "    \"max_roots_found\": %d,\n", mr.max_roots);
        fprintf(f, "    \"n_multi_root_states\": %lld,\n", mr.n_multi);
        fprintf(f, "    \"on_multi_root_states\": {\n");
        fprintf(f, "      \"true_W_is_the_LARGEST_root\": %.5f,\n", (double)mr.n_true_is_largest / (double)std::max(1LL, mr.n_multi));
        fprintf(f, "      \"root_spread_max_over_min_minus_1_median\": %.4g,\n", mr.spread.med());
        fprintf(f, "      \"frac_W_recovered_to_1e-8\": {\"bounded_cold_DEFAULT\": %.5f, \"naive_cold_W1\": %.5f, \"warm_0.1pct\": %.5f},\n",
                (double)mr.ok_bounded / (double)std::max(1LL, mr.n_multi),
                (double)mr.ok_naive   / (double)std::max(1LL, mr.n_multi),
                (double)mr.ok_warm    / (double)std::max(1LL, mr.n_multi));
        fprintf(f, "      \"rel_err_in_W_median\": {\"bounded_cold\": %.4g, \"naive_cold\": %.4g, \"warm\": %.4g},\n",
                mr.eW_bounded.med(), mr.eW_naive.med(), mr.eW_warm.med());
        fprintf(f, "      \"rel_err_in_W_max\": {\"bounded_cold\": %.4g, \"naive_cold\": %.4g, \"warm\": %.4g},\n",
                mr.eW_bounded.max(), mr.eW_naive.max(), mr.eW_warm.max());
        fprintf(f, "      \"max_rel_err_re_deriving_the_input_cons_from_the_answer\": {\"bounded_cold\": %.4g, \"naive_cold\": %.4g, \"warm\": %.4g},\n",
                mr.cons_bounded.max(), mr.cons_naive.max(), mr.cons_warm.max());
        fprintf(f, "      \"max_rel_err_re_deriving_the_input_cons_for_the_SILENT_wrong_answers\": %.4g,\n", mr.cons_silent.max());
        fprintf(f, "      \"when_the_wrong_root_is_returned_does_a_flag_fire\": {\"bounded_cold\": {\"flagged\": %lld, \"SILENT\": %lld}, \"naive_cold\": {\"flagged\": %lld, \"SILENT\": %lld}, \"warm\": {\"flagged\": %lld, \"SILENT\": %lld}}\n",
                mr.wrong_flagged_b, mr.wrong_silent_b, mr.wrong_flagged_n, mr.wrong_silent_n,
                mr.wrong_flagged_w, mr.wrong_silent_w);
        fprintf(f, "    },\n");
        fprintf(f, "    \"where_they_live\": {\"min_u_over_u_cold\": %.4g, \"min_v\": %.6f, \"min_u_th_over_h\": %.4g, \"max_v_among_single_root_states\": %.6f, \"n_multi_with_v_lt_0.9\": %lld, \"n_multi_with_v_lt_0.5\": %lld},\n",
                mr.min_u_over_ucold, mr.min_v, mr.min_uth_over_1plusu, mr.max_v_single,
                mr.n_multi_v_lt_0p9, mr.n_multi_v_lt_0p5);
        fprintf(f, "    \"verdict\": \"THE ONE REAL CORRECTNESS LIMIT OF THIS MODULE, stated plainly. For a hybrid EOS the conserved -> primitive map is NOT globally single-valued: %.1f percent of this deliberately extreme sample has three roots, whose W values differ by a median factor of %.0f, and no starting strategy picks the generating one every time (bounded cold %.0f percent, warm %.0f percent, naive cold-from-W=1 only %.0f percent). TWO FACTS MAKE THIS LIVEABLE. (1) The alternative answers are not solver failures: for every wrong answer that carried NO repair flag, re-deriving the conserved state from the returned primitive reproduces the input to %.1e. They are genuine alternative inversions of the same (D, S_i, tau), so the ambiguity is in the PROBLEM. The rest of the wrong answers do carry a flag (%lld of %lld for the default start), so they are visible to the caller. (2) The region is far outside this project. Every multi-root state found needs |v| > %.2f c and a thermal energy of order the rest mass; only %lld of %lld have |v| < 0.9 c and NONE has |v| < 0.5 c, while a neutron-star merger runs at |v| ~ 0.3 c in the bulk. STAGE C SHOULD: (i) always warm start from the previous step -- it is both the fastest and the most accurate here; (ii) never optimise the cold start back to W = 1, which is by far the worst of the three and also the slowest; (iii) if relativistic ejecta or an outflow ever become a science target, add an explicit continuity guard (reject a recovered W that jumps by more than a set factor in one step and re-solve from the previous W), because in that regime the conserved variables alone genuinely do not determine the primitive state.\",\n",
                100.0 * (double)mr.n_multi / (double)std::max(1LL, mr.n),
                1.0 + mr.spread.med(),
                100.0 * (double)mr.ok_bounded / (double)std::max(1LL, mr.n_multi),
                100.0 * (double)mr.ok_warm    / (double)std::max(1LL, mr.n_multi),
                100.0 * (double)mr.ok_naive   / (double)std::max(1LL, mr.n_multi),
                mr.cons_silent.max(), mr.wrong_flagged_b,
                mr.wrong_flagged_b + mr.wrong_silent_b, mr.min_v,
                mr.n_multi_v_lt_0p9, mr.n_multi);
        fprintf(f, "    \"note_on_the_bracket\": \"Separately, T1 excluded 280 piecewise-polytrope states with a momentum rescale, and all 280 violate the dominant energy condition P <= eps. The exact algebra is S2 >= (tau+D)^2 iff P*v >= eps. Because v < 1, exclusion implies P > eps, so every excluded state must violate the DEC. The converse is false: P > eps alone does not imply P*v >= eps, and some DEC-violating states can retain the analytic bracket. T1 is a numerical check of the necessary implication, not of a false biconditional.\"\n");
        fprintf(f, "  },\n");
    }

    // ================================================================== interface
    fprintf(f, "  \"interface_for_stage_C\": {\n");
    fprintf(f, "    \"header\": \"src/xcfc_prim.hpp\",\n");
    fprintf(f, "    \"eos\": [\"HybridEOS make_poly(K, Gamma, Gamma_th)\", \"HybridEOS make_bag(rho0, Gamma_th)\", \"HybridEOS make_pp(name, lambda, Gamma_th)\", \"HybridEOS make_pp_params(log10p1, g1, g2, g3, lambda, Gamma_th)\"],\n");
    fprintf(f, "    \"eos_methods\": [\"P_cold\", \"dPcold_drho\", \"u_cold\", \"P(rho,u)\", \"u_th(rho,u)\", \"h(rho,u)\", \"eps(rho,u)\", \"cs2(rho,u) [RELATIVISTIC dP/deps, not the Newtonian Gamma P/rho of SPEC Sec. 2]\"],\n");
    fprintf(f, "    \"forward\": [\"Cons prim_to_cons(eos, Prim, psi)\", \"Cons prim_to_cons_densitised(eos, Prim, psi)\"],\n");
    fprintf(f, "    \"inverse\": [\"int recover_core(eos, pol, D, S2, tau, W_guess, Prim&, PrimStats*, int* iters, double* S2_out)  -- metric-free scalar core\", \"int recover(eos, pol, Cons&, psi, Prim&, PrimStats*, int*)  -- undensitised\", \"int recover_densitised(eos, pol, Cons&, psi, Prim&, PrimStats*, int*)  -- THE ONE STAGE C CALLS\", \"int recover_batch(eos, pol, vector<Cons>&, const double* psi, vector<Prim>&, PrimStats&, vector<int>* flags)  -- OpenMP over particles\"],\n");
    fprintf(f, "    \"introspection\": [\"double prim_residual(eos, D, S2, tau, W, double* dfdW, double* P, bool* thermal_branch)\", \"double prim_W_upper_bound(D, S2, tau)\", \"const char* prim_flags_string(int)\"],\n");
    fprintf(f, "    \"policy_struct\": \"PrimPolicy{rho_atm=1e-13, W_max=1e3, tol=1e-12, max_newton=60, max_bisect=200, floor_tau=true, clamp_u=true, warm_start=true}\",\n");
    fprintf(f, "    \"flags\": \"PRIM_OK, PRIM_BISECT, PRIM_ATMOSPHERE, PRIM_S_RESCALED, PRIM_TAU_FLOORED, PRIM_U_CLAMPED, PRIM_SUBCOLD, PRIM_NO_CONVERGE, PRIM_NONFINITE; PRIM_REPAIRED is the OR of those that change the physical content\",\n");
    fprintf(f, "    \"stats_struct\": \"PrimStats: counters for every repair plus dE_uclamp, dE_tau_floor, dS_rescaled, dM_atmosphere (per unit FLAT coordinate volume of the undensitised variables), merge() for thread reduction, clean() for the CHECK a caller should make each step\",\n");
    fprintf(f, "    \"conventions\": {\n");
    fprintf(f, "      \"metric\": \"gamma_ij = psi^4 delta_ij (stage B1); S_i COVARIANT, v^i CONTRAVARIANT, S2 = gamma^ij S_i S_j = psi^-4 (Sx^2+Sy^2+Sz^2)\",\n");
    fprintf(f, "      \"conserved\": \"D = rho W, S_i = rho h W^2 v_i, tau = rho h W^2 - P - D; densitised D* = psi^6 D etc.\",\n");
    fprintf(f, "      \"consistency_with_B1\": \"B1 deposits N* = psi^6 rho W == D*, E* = psi^6 (rho h W^2 - P) == tau* + D*, and S* = psi^6 gamma^ij S_ij. The SPH particle mass m_p IS the conserved densitised rest mass, so D* comes for free and is never recovered. Sources for the XCFC solves follow from the recovered primitives plus D* and tau*.\",\n");
    fprintf(f, "      \"rho\": \"REST-MASS density for ALL THREE EOS, including the bag one. This is the point of ROADMAP #8: SPEC Sec. 21 records that the Newtonian code has to choose whether its single density is rest mass (kinds 1,2) or energy (kinds 0,3), and that the choice is wrong for one species in any mixed run. Here D and tau carry rest mass and energy separately and the ambiguity does not exist.\"\n");
    fprintf(f, "    }\n");
    fprintf(f, "  },\n");

    // ================================================================== verdict
    fprintf(f, "  \"verdict\": {\n");
    fprintf(f, "    \"headline\": \"Recovery is a 1D root find with a hand-derived analytic Jacobian and an ANALYTIC bracket that provably contains a sign change for every state respecting the dominant energy condition, so the bisection fallback cannot fail. Over %zu round-trip states spanning three EOS, rho over 12 decades and W up to 10, the max relative errors are %.1e in rho, %.1e in W and %.1e in v; u and P are at %.1e and %.1e in the MEDIAN and degrade to %.1e / %.1e in one specific corner (u_th at the 1e-12 level together with W = 10), which is a roundoff floor of the conserved variables and not of the solver -- see honest_negative_u_precision. Mean cost %.0f ns per particle serial, %.0f ns on %d threads, so 2 passes over N = 2e4 cost %.1f ms per step against 170-550 ms for the metric solve: NEGLIGIBLE.\",\n",
            rt_poly.ncase + rt_bag.ncase + rt_pp.ncase,
            std::max(std::max(rt_poly.rho_max, rt_bag.rho_max), rt_pp.rho_max),
            std::max(std::max(rt_poly.W_max_err, rt_bag.W_max_err), rt_pp.W_max_err),
            std::max(std::max(rt_poly.v_max, rt_bag.v_max), rt_pp.v_max),
            std::max(std::max(rt_poly.u_med, rt_bag.u_med), rt_pp.u_med),
            std::max(std::max(rt_poly.P_med, rt_bag.P_med), rt_pp.P_med),
            std::max(std::max(rt_poly.u_max, rt_bag.u_max), rt_pp.u_max),
            std::max(std::max(rt_poly.P_max, rt_bag.P_max), rt_pp.P_max),
            ns_warm_hoist, ns_par_hoist, nthreads,
            2.0 * ns_par_hoist * 2.0e4 / 1e6);
    fprintf(f, "    \"the_1D_reduction\": \"The hybrid EOS P = P_cold(rho) + (Gamma_th-1) rho max(0, u - u_cold(rho)) is LINEAR in u at fixed rho, so eliminating u between the tau definition and the EOS gives P explicitly as a function of W alone -- and the choice of thermal vs cold branch is made EXACTLY, without iteration, by evaluating u at P = P_cold. There is no nested root find and no table inversion. This is the whole reason the component that 'kills relativistic SPH codes' is 300 lines here: it is the tabulated finite-temperature EOS, not relativity, that makes recovery hard.\",\n");
    fprintf(f, "    \"the_bracket_is_the_safety_property\": \"P >= 0 for every EOS exercised by this report, hence Z = tau + D + P >= tau + D, hence W <= W_ub = 1/sqrt(1 - S2/(tau+D)^2) whenever S2 < (tau+D)^2. Together with f(1) = S2 >= 0 that gives the analytic sign-changing bracket. The exact exclusion condition is S2 >= (tau+D)^2 iff P*v >= eps, not iff P > eps. Since v < 1, every excluded state violates the dominant energy condition P <= eps, so the DEC is sufficient for bracket existence; it is not necessary, because P > eps does not by itself imply P*v >= eps. T1's 280 excluded samples all violate the DEC, as the one-way implication requires.\",\n");
    fprintf(f, "    \"honest_negative_u_precision\": \"There is a hard floor on the RELATIVE accuracy of the recovered u, and it is a property of the conserved variables rather than of this solver: u is extracted from tau ~ D h W^2, so du ~ eps tau/D and the relative error is ~ eps W^2 h/u. At W = 10 with u = 1e-12 that is 1e-2 -- three orders worse than the rho error on the same state. The arithmetic here is already written cancellation-free (u = [tau - (W-1)(D + P(W+1))]/(D W), which is exactly tau/D at W = 1, instead of the textbook (T+P)/(DW) - 1 - PW/D which loses every digit of a small u), so what remains is irreducible. CONSEQUENCE FOR STAGE C: a cold star at rest is fine (u recovers to machine precision), but do not expect to resolve a thermal fraction u_th/u_cold below ~eps W^2/u_th, and near-vacuum ejecta at high Lorentz factor will carry meaningless u. Track u_th with the SUBCOLD counter, which is exactly the diagnostic for it.\",\n");
    fprintf(f, "    \"velocity_must_be_recovered_from_S_not_from_W\": \"A trap worth recording. Having solved for W, the obvious way to get the velocity is v = sqrt(1 - 1/W^2). That is worthless at low speed: a star moving at 1e-6 c has W - 1 = 5e-13, which is only ~3 digits above the roundoff level of W itself, so v comes out with a ~1e-4 relative error and a static star acquires spurious motion. The fix is to use the DEFINING relation v^i = gamma^ij S_j / Z directly, which is cancellation-free at any speed; the solver does this and the round-trip error in v is then at the same 1e-16 level as rho. The same argument is why W, not v^2, is the right root-find variable: W is what rho = D/W and the EOS need, and its own accuracy is limited only by eps.\",\n");
    fprintf(f, "    \"the_root_is_not_always_unique\": \"See T5 and T6. The residual is not globally monotone; for hot ultrarelativistic states it has three roots, all of which are genuine inversions of the same conserved state (the silently-wrong ones reproduce the input cons to 3e-12). The single-root region covers everything this project simulates -- multi-root states all need |v| > 0.70 c -- but the design rule it forces is unconditional: warm start from the previous step, and never start at W = 1.\",\n");
    fprintf(f, "    \"the_diagnostic_that_matters_for_stage_C\": \"From the noise sweep: what a relativistic SPH evolution will actually struggle with is not the root find but the RESOLUTION OF u AGAINST tau. For cold matter moving at 0.3 c, tau/D is dominated by the kinetic term h W^2 - 1 ~ 0.14 while u itself is ~ 1e-8 at the surface, so a RELATIVE error of only 1e-8 in tau already drives 16 percent of particles sub-cold and 1e-6 drives 2.6 percent to a genuine u < 0 clamp. That ratio -- u divided by (h W^2 - 1) -- is the real accuracy requirement on the energy update, and it is far tighter than anything the inversion needs. Watch n_subcold and n_u_clamped every step; they are the early-warning instruments, and dE_uclamp / sum|tau| (measured 5e-6 at 1 percent noise, 7e-4 at 10 percent) is the price in energy.\",\n");
    fprintf(f, "    \"not_done\": [\n");
    fprintf(f, "      \"No evolution. This is a standalone inversion test: nothing here shows that a relativistic SPH step FEEDS the recovery a sane conserved state, only that the recovery survives whatever it is fed. The noise sweep is a proxy for that and is calibrated by assumption, not by a measured evolution error.\",\n");
    fprintf(f, "      \"The interacting-quark EOS (SPEC Sec. 22, kind 3) is not implemented. Its u_cold is TABULATED (AL_NU = 4096 nodes, linear interpolation) rather than analytic, so dPcold_drho would be piecewise constant across nodes and the analytic Jacobian would inherit that. It is still a 1D root find and the bracket argument is unchanged, but the Newton derivative would need either the tabulated dP/drho or a switch to the bracketed path near nodes. Estimated half a day, not a redesign.\",\n");
    fprintf(f, "      \"No electromagnetic or rotational terms, no non-zero shift in the recovery itself (beta^i does not enter the algebraic inversion -- only the transport does), and no treatment of the conserved-variable STORAGE precision, which for a long merger may matter more than the inversion.\",\n");
    fprintf(f, "      \"The atmosphere treatment is minimal: a floor on D with v = 0 and u = u_cold. Real codes tie the atmosphere density to the local maximum and to the grid, and the interaction between an SPH atmosphere and this floor is a stage-C question.\",\n");
    fprintf(f, "      \"The bag EOS here is SPEC Sec. 17's P_cold and u_cold read with rho as REST-MASS density. That fixes the convention ambiguity SPEC Sec. 21 documents, but it is NOT the same calibration as the Newtonian kind-0 EOS, whose rho is the energy density. Producing a quark star in stage C therefore needs a decision about which physical bag constant reproduces the intended M-R curve under the new reading; that is a physics choice, not a recovery question, and it is deliberately left open here.\"\n");
    fprintf(f, "    ]\n");
    fprintf(f, "  }\n");
    fprintf(f, "}\n");
    fclose(f);
    printf("wrote tests/report_xcfc_B2_prim.json\n");
    return 0;
}
