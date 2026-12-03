// =============================================================================
// xcfc_vector_test — L4 gate 3a, V1: manufactured solutions for the XCFC
// vector sector solved by exact divergence.  Owner GO 2026-07-31.
//
// THREE MANDATORY CASES (owner spec).  Built from ONE Gaussian g = exp(-r^2/a^2)
// about a centre c, so every source and every solution below is analytic:
//     d_i g        = -(2 xi_i / a^2) g
//     Lap g        = (4 r^2/a^4 - 6/a^2) g
//     d_i (Lap g)  = g xi_i (20/a^4 - 8 r^2/a^6)
//
//  T  PURE TRANSVERSE   X = (d_y g, -d_x g, 0).  div X == 0 identically, so the
//                       (1/3) coupling contributes NOTHING and S^i = Lap X^i.
//                       This is the case every other rung can already see.
//  L  PURE LONGITUDINAL X = grad g.  div X = Lap g, so
//                       S^i = (4/3) d_i(Lap g).  THE ONLY TEST THAT EVER
//                       EXERCISES THE (1/3) d^i D COUPLING: V2, V3 and V4 all
//                       have div S* = 0 in the continuum (static: S* = 0
//                       identically; axisymmetric rotation: Omega.(r x grad f)
//                       = 0), so on those the mixed term vanishes, every route
//                       converges in one sweep, and a wrong route would first
//                       show up as L4a's wall clock -- after the solver was
//                       written around it.
//  M  MIXED             L at centre c1 PLUS T at centre c2, c1 != c2 so the two
//                       parts cannot hide in a shared symmetry.  Sources add by
//                       linearity; catches cross-contamination between the
//                       longitudinal and transverse channels.
//
// EXIT MEASUREMENTS
//  1. solution error vs the analytic X, and its convergence order (expect 2);
//  2. the DISCRETE-COMPOSITION RESIDUAL of the converged numerical solution
//     against the COLLOCATED operator,
//         || Lap_7 X + (1/3) grad_c (div_c X) - S || / || S ||,
//     pre-registered in xcfc_vector.hpp at ~5e-4 to 1.2e-3 at 13 cells per
//     source width and falling as h^2.  MATCHING THAT PREDICTION IS PART OF THE
//     EXIT, NOT A FOOTNOTE.  Its own control is case T: with div X == 0 the
//     wide-vs-compact Laplacian discrepancy has nothing to act on, so T's
//     composition residual must collapse to solver tolerance while L's does
//     not.  If T and L show the same residual, the diagnostic is measuring
//     something else and neither number means what it says.
//
// All norms EXCLUDE a boundary layer of NB cells: laplacian7 has no ghost data
// at the outermost cell and the first differences fall back to one-sided there,
// so the commutation that makes the route exact is interior-only.
// =============================================================================
#include "xcfc_vector.hpp"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using namespace xcfc;

static const int NB = 2;   // excluded boundary layer, in cells

struct Vec3 { double x, y, z; };

// ------------------------------------------------------------ manufactured
struct Gauss {
    double a; Vec3 c;
    double g(double X, double Y, double Z, double& r2, Vec3& xi) const {
        xi.x = X - c.x; xi.y = Y - c.y; xi.z = Z - c.z;
        r2 = xi.x * xi.x + xi.y * xi.y + xi.z * xi.z;
        return std::exp(-r2 / (a * a));
    }
    // d_i (Lap g) = g xi_i (20/a^4 - 8 r^2/a^6)
    Vec3 dLap(double X, double Y, double Z) const {
        double r2; Vec3 xi; const double G = g(X, Y, Z, r2, xi);
        const double a2 = a * a, a4 = a2 * a2, a6 = a4 * a2;
        const double f = G * (20.0 / a4 - 8.0 * r2 / a6);
        return {f * xi.x, f * xi.y, f * xi.z};
    }
    // grad g
    Vec3 grad(double X, double Y, double Z) const {
        double r2; Vec3 xi; const double G = g(X, Y, Z, r2, xi);
        const double f = -2.0 * G / (a * a);
        return {f * xi.x, f * xi.y, f * xi.z};
    }
};

enum Case { CASE_T = 0, CASE_L = 1, CASE_M = 2 };
static const char* case_name(int c) {
    return c == CASE_T ? "T pure-transverse"
         : c == CASE_L ? "L pure-longitudinal" : "M mixed";
}

// Exact X and S for a case, evaluated at a point.
static void exact(int cs, const Gauss& gL, const Gauss& gT,
                  double X, double Y, double Z, Vec3& Xex, Vec3& S)
{
    Xex = {0, 0, 0}; S = {0, 0, 0};
    if (cs == CASE_L || cs == CASE_M) {              // X = grad g,  S = (4/3) d(Lap g)
        const Vec3 gr = gL.grad(X, Y, Z), dl = gL.dLap(X, Y, Z);
        Xex.x += gr.x; Xex.y += gr.y; Xex.z += gr.z;
        S.x += 4.0 / 3.0 * dl.x; S.y += 4.0 / 3.0 * dl.y; S.z += 4.0 / 3.0 * dl.z;
    }
    if (cs == CASE_T || cs == CASE_M) {              // X = (d_y g, -d_x g, 0)
        const Vec3 gr = gT.grad(X, Y, Z), dl = gT.dLap(X, Y, Z);
        Xex.x += gr.y; Xex.y += -gr.x;               // curl of (0,0,g)
        S.x += dl.y;   S.y += -dl.x;                 // Lap(d_y g) = d_y(Lap g)
    }
}

struct Result {
    int n; double h, cells_per_a;
    double err_l2, err_linf;     // solution error, relative
    double comp_res;             // composition residual, relative
    int cycles; double seconds; bool converged;
};

static Result run(int cs, int n, double L, const Gauss& gL, const Gauss& gT)
{
    Grid g; g.n = n; g.L = L; g.cx = g.cy = g.cz = 0.0;
    SolveOptions o; o.tol = 1e-10; o.max_cycles = 100; o.bc = OuterBC::Multipole;
    PoissonSolver ps(g, o);

    const size_t N = g.ncell();
    std::vector<double> Sx(N), Sy(N), Sz(N), Xx(N, 0), Xy(N, 0), Xz(N, 0);
    std::vector<double> Ex(N), Ey(N), Ez(N);

    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                Vec3 Xe, S; exact(cs, gL, gT, g.xc(i), g.yc(j), g.zc(k), Xe, S);
                const size_t c = g.idx(i, j, k);
                Sx[c] = S.x; Sy[c] = S.y; Sz[c] = S.z;
                Ex[c] = Xe.x; Ey[c] = Xe.y; Ez[c] = Xe.z;
            }

    const double* S[3] = {Sx.data(), Sy.data(), Sz.data()};
    double* X[3] = {Xx.data(), Xy.data(), Xz.data()};
    VectorSolveStats st = solve_vector_poisson(g, ps, S, X, nullptr);

    Result R; R.n = n; R.h = g.h(); R.cells_per_a = gL.a / g.h();
    R.cycles = st.cycles_total; R.seconds = st.seconds_total;
    R.converged = st.converged;

    // ---- (1) solution error, interior only
    double num = 0, den = 0, linf = 0, scale = 0;
    for (int i = NB; i < n - NB; ++i)
        for (int j = NB; j < n - NB; ++j)
            for (int k = NB; k < n - NB; ++k) {
                const size_t c = g.idx(i, j, k);
                const double dx = Xx[c] - Ex[c], dy = Xy[c] - Ey[c], dz = Xz[c] - Ez[c];
                num += dx * dx + dy * dy + dz * dz;
                den += Ex[c] * Ex[c] + Ey[c] * Ey[c] + Ez[c] * Ez[c];
                const double dm = std::sqrt(dx * dx + dy * dy + dz * dz);
                const double em = std::sqrt(Ex[c] * Ex[c] + Ey[c] * Ey[c] + Ez[c] * Ez[c]);
                if (dm > linf) linf = dm;
                if (em > scale) scale = em;
            }
    R.err_l2 = std::sqrt(num / den);
    R.err_linf = linf / scale;

    // ---- (2) composition residual against the COLLOCATED operator
    std::vector<double> D(N), gd(N), lap(N), res(N, 0.0);
    divergence(g, Xx.data(), Xy.data(), Xz.data(), D.data());
    double rnum = 0, rden = 0;
    for (int dir = 0; dir < 3; ++dir) {
        const double* Xc = dir == 0 ? Xx.data() : dir == 1 ? Xy.data() : Xz.data();
        const double* Sc = dir == 0 ? Sx.data() : dir == 1 ? Sy.data() : Sz.data();
        laplacian7(g, Xc, lap.data());
        gradient_component(g, D.data(), dir, gd.data());
        for (int i = NB; i < n - NB; ++i)
            for (int j = NB; j < n - NB; ++j)
                for (int k = NB; k < n - NB; ++k) {
                    const size_t c = g.idx(i, j, k);
                    const double r = lap[c] + gd[c] / 3.0 - Sc[c];
                    rnum += r * r; rden += Sc[c] * Sc[c];
                }
    }
    R.comp_res = std::sqrt(rnum / rden);
    return R;
}

// ------------------------------------------------- beta stage (owner rider 1)
// The full feed-forward chain one level deeper than V1:
//     manufactured X  ->  hatA (eq. 29)  ->  beta source d_j(2 alpha psi^-6
//     hatA^ij) (eq. 33)  ->  solve_vector_poisson  ->  composition residual
// Pre-registered in docs/L4_GATES_LOG.md BEFORE this was run: order 2, band
// 5e-4..3e-3 at 13 cells/a, amplification vs the X stage in [0.5, 3], and the
// T/L control must still discriminate.
//
// alpha and psi are given smooth analytic profiles rather than being solved,
// so the variable coefficient 2 alpha psi^-6 genuinely varies and the
// d_j(alpha psi^-6) part of the chain is exercised.
static double beta_stage_resid(int cs, int n, double L, const Gauss& gL,
                               const Gauss& gT, double* cells_per_a_out)
{
    Grid g; g.n = n; g.L = L; g.cx = g.cy = g.cz = 0.0;
    SolveOptions o; o.tol = 1e-10; o.max_cycles = 100; o.bc = OuterBC::Multipole;
    PoissonSolver ps(g, o);
    const size_t N = g.ncell();

    std::vector<double> Xx(N), Xy(N), Xz(N), al(N), psi(N);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                Vec3 Xe, S; exact(cs, gL, gT, g.xc(i), g.yc(j), g.zc(k), Xe, S);
                const size_t c = g.idx(i, j, k);
                Xx[c] = Xe.x; Xy[c] = Xe.y; Xz[c] = Xe.z;
                double r2; Vec3 xi; const double G = gL.g(g.xc(i), g.yc(j), g.zc(k), r2, xi);
                psi[c] = 1.0 + 0.20 * G;      // smooth, O(1), varying
                al[c]  = 1.0 - 0.30 * G;
            }
    const double* X[3] = {Xx.data(), Xy.data(), Xz.data()};
    std::vector<double> hA[6];
    double* hAp[6];
    for (int q = 0; q < 6; ++q) { hA[q].resize(N); hAp[q] = hA[q].data(); }
    build_hatA(g, X, hAp);

    std::vector<double> Sbx(N), Sby(N), Sbz(N);
    double* Sb[3] = {Sbx.data(), Sby.data(), Sbz.data()};
    beta_source(g, (const double* const*)hAp, al.data(), psi.data(), Sb);

    std::vector<double> bx(N, 0), by(N, 0), bz(N, 0);
    double* B[3] = {bx.data(), by.data(), bz.data()};
    const double* Sbc[3] = {Sbx.data(), Sby.data(), Sbz.data()};
    solve_vector_poisson(g, ps, Sbc, B, nullptr);

    // composition residual of the BETA solve against the collocated operator
    std::vector<double> D(N), gd(N), lap(N);
    divergence(g, bx.data(), by.data(), bz.data(), D.data());
    double rnum = 0, rden = 0;
    for (int dir = 0; dir < 3; ++dir) {
        laplacian7(g, B[dir], lap.data());
        gradient_component(g, D.data(), dir, gd.data());
        for (int i = NB; i < n - NB; ++i)
            for (int j = NB; j < n - NB; ++j)
                for (int k = NB; k < n - NB; ++k) {
                    const size_t c = g.idx(i, j, k);
                    const double r = lap[c] + gd[c] / 3.0 - Sb[dir][c];
                    rnum += r * r; rden += Sb[dir][c] * Sb[dir][c];
                }
    }
    if (cells_per_a_out) *cells_per_a_out = gL.a / g.h();
    return rden > 0 ? std::sqrt(rnum / rden) : 0.0;
}

int main(int argc, char** argv)
{
    const double L = 1.0, a = 0.15;
    Gauss gL{a, {0.10, -0.06, 0.04}};      // longitudinal centre
    Gauss gT{a, {-0.08, 0.05, -0.07}};     // transverse centre (different!)

    std::vector<int> ns = {48, 64, 96, 128, 192};
    if (argc > 1) { ns.clear(); for (int i = 1; i < argc; ++i) ns.push_back(atoi(argv[i])); }

    std::printf("V1 — XCFC vector sector, exact-divergence route\n");
    std::printf("box L=%.2f  gaussian a=%.3f  centres (%.2f,%.2f,%.2f)/(%.2f,%.2f,%.2f)"
                "  boundary layer excluded: %d cells\n\n",
                L, a, gL.c.x, gL.c.y, gL.c.z, gT.c.x, gT.c.y, gT.c.z, NB);

    std::vector<std::vector<Result>> all(3);
    for (int cs = 0; cs < 3; ++cs) {
        std::printf("=== %s ===\n", case_name(cs));
        std::printf("%5s %8s %7s  %11s %8s  %11s %8s  %6s %7s\n",
                    "n", "h", "cell/a", "errL2", "order", "compres", "order",
                    "cyc", "sec");
        for (size_t t = 0; t < ns.size(); ++t) {
            Result R = run(cs, ns[t], L, gL, gT);
            all[cs].push_back(R);
            double oe = 0, oc = 0;
            if (t > 0) {
                const Result& P = all[cs][t - 1];
                oe = std::log(P.err_l2 / R.err_l2) / std::log((double)R.n / P.n);
                oc = std::log(P.comp_res / R.comp_res) / std::log((double)R.n / P.n);
            }
            std::printf("%5d %8.5f %7.2f  %11.4e %8s  %11.4e %8s  %6d %7.2f%s\n",
                        R.n, R.h, R.cells_per_a, R.err_l2,
                        t ? (std::to_string(oe).substr(0, 5)).c_str() : "  -",
                        R.comp_res,
                        t ? (std::to_string(oc).substr(0, 5)).c_str() : "  -",
                        R.cycles, R.seconds, R.converged ? "" : "  NOT CONVERGED");
        }
        std::printf("\n");
    }

    // ---- exit assessment
    std::printf("=== EXIT ASSESSMENT ===\n");
    const auto& Lc = all[CASE_L]; const auto& Tc = all[CASE_T];
    // composition residual of L interpolated to 13 cells/a, in log-log
    double at13 = 0.0;
    for (size_t t = 1; t < Lc.size(); ++t) {
        if (Lc[t - 1].cells_per_a <= 13.0 && Lc[t].cells_per_a >= 13.0) {
            const double x0 = std::log(Lc[t - 1].cells_per_a), x1 = std::log(Lc[t].cells_per_a);
            const double y0 = std::log(Lc[t - 1].comp_res), y1 = std::log(Lc[t].comp_res);
            at13 = std::exp(y0 + (y1 - y0) * (std::log(13.0) - x0) / (x1 - x0));
        }
    }
    std::printf("composition residual (case L) at 13 cells/a : %.4e\n", at13);
    std::printf("  pre-registered band                       : 5.0e-04 .. 1.2e-03  -> %s\n",
                (at13 >= 5.0e-4 && at13 <= 1.2e-3) ? "INSIDE" : "OUTSIDE");
    const double ratio = Lc.back().comp_res > 0 ? Tc.back().comp_res / Lc.back().comp_res : 0;
    std::printf("control: T/L composition residual at n=%d   : %.3e  (must be << 1;"
                " equal would mean the diagnostic is measuring something else)\n",
                Tc.back().n, ratio);

    // ---- BETA STAGE (owner rider 1): the residual one level deeper
    std::printf("\n=== BETA STAGE — d_j(2 alpha psi^-6 hatA^ij), pre-registered ===\n");
    std::printf("%5s %7s  %11s %8s  %11s  %9s\n",
                "n", "cell/a", "comp_res(L)", "order", "comp_res(T)", "amp vs X");
    std::vector<double> bres_L, bres_T;
    double b_at13 = 0.0, amp13 = 0.0;
    for (size_t t = 0; t < ns.size(); ++t) {
        double cpa = 0;
        const double rL = beta_stage_resid(CASE_L, ns[t], L, gL, gT, &cpa);
        const double rT = beta_stage_resid(CASE_T, ns[t], L, gL, gT, nullptr);
        bres_L.push_back(rL); bres_T.push_back(rT);
        double ordb = 0;
        if (t > 0) ordb = std::log(bres_L[t - 1] / rL) / std::log((double)ns[t] / ns[t - 1]);
        const double amp = all[CASE_L][t].comp_res > 0 ? rL / all[CASE_L][t].comp_res : 0;
        std::printf("%5d %7.2f  %11.4e %8s  %11.4e  %9.3f\n", ns[t], cpa, rL,
                    t ? (std::to_string(ordb).substr(0, 5)).c_str() : "  -", rT, amp);
        if (t > 0 && cpa >= 13.0) {
            const double c0 = gL.a / (2.0 * L / ns[t - 1]);
            if (c0 <= 13.0 && b_at13 == 0.0) {
                const double x0 = std::log(c0), x1 = std::log(cpa);
                b_at13 = std::exp(std::log(bres_L[t - 1]) +
                    (std::log(rL) - std::log(bres_L[t - 1])) * (std::log(13.0) - x0) / (x1 - x0));
                amp13 = amp;
            }
        }
    }
    const bool b_inside = (b_at13 >= 5.0e-4 && b_at13 <= 3.0e-3);
    const double b_ord = bres_L.size() > 1
        ? std::log(bres_L[bres_L.size() - 2] / bres_L.back()) /
          std::log((double)ns.back() / ns[ns.size() - 2]) : 0.0;
    const double b_ctrl = bres_L.back() > 0 ? bres_T.back() / bres_L.back() : 0;
    std::printf("\nP1 order 2          : measured %.4f   -> %s\n", b_ord,
                (b_ord > 1.7) ? "HELD" : "FAILED (see the named failure mode)");
    std::printf("P2 band 5e-4..3e-3  : measured %.4e at 13 cells/a -> %s\n",
                b_at13, b_inside ? "INSIDE" : "OUTSIDE");
    std::printf("P3 amplification    : %.3f  -> %s (predicted 0.5..3)\n", amp13,
                (amp13 >= 0.5 && amp13 <= 3.0) ? "INSIDE" : "OUTSIDE");
    std::printf("P4 T/L control      : %.4e  -> %s\n", b_ctrl,
                (b_ctrl < 0.5) ? "DISCRIMINATES" : "DOES NOT DISCRIMINATE");

    // ---- machine-readable record (house rule: generated, never hand-typed)
    const bool inside = (at13 >= 5.0e-4 && at13 <= 1.2e-3);
    const double ord_sol = all[CASE_L].size() > 1
        ? std::log(Lc[Lc.size() - 2].err_l2 / Lc.back().err_l2) /
          std::log((double)Lc.back().n / Lc[Lc.size() - 2].n) : 0.0;
    const double ord_res = all[CASE_L].size() > 1
        ? std::log(Lc[Lc.size() - 2].comp_res / Lc.back().comp_res) /
          std::log((double)Lc.back().n / Lc[Lc.size() - 2].n) : 0.0;
    if (FILE* f = std::fopen("tests/report_xcfc_V1.json", "w")) {
        std::fprintf(f, "{\n \"_generated_by\": \"src/xcfc_vector_test.cpp\",\n");
        std::fprintf(f, " \"gate\": \"L4 3a / V1 — XCFC vector sector, exact-divergence route\",\n");
        std::fprintf(f, " \"route\": \"Lap D = (3/4) div S ; Lap X^i = S^i - (1/3) d^i D  "
                        "(2 exact steps, 4 certified-solver calls per vector equation, no outer loop)\",\n");
        std::fprintf(f, " \"manufactured\": {\"gaussian_a\": %.6g, \"box_L\": %.6g, "
                        "\"centre_L\": [%.3g,%.3g,%.3g], \"centre_T\": [%.3g,%.3g,%.3g], "
                        "\"boundary_cells_excluded\": %d},\n",
                     a, L, gL.c.x, gL.c.y, gL.c.z, gT.c.x, gT.c.y, gT.c.z, NB);
        std::fprintf(f, " \"cases\": {\n");
        for (int cs = 0; cs < 3; ++cs) {
            std::fprintf(f, "  \"%s\": [", cs == CASE_T ? "T_transverse"
                                        : cs == CASE_L ? "L_longitudinal" : "M_mixed");
            for (size_t t = 0; t < all[cs].size(); ++t) {
                const Result& R = all[cs][t];
                std::fprintf(f, "%s\n   {\"n\": %d, \"h\": %.8g, \"cells_per_a\": %.4g, "
                                "\"err_l2\": %.8g, \"comp_res\": %.8g, \"cycles\": %d, "
                                "\"seconds\": %.4g, \"converged\": %s}",
                             t ? "," : "", R.n, R.h, R.cells_per_a, R.err_l2,
                             R.comp_res, R.cycles, R.seconds,
                             R.converged ? "true" : "false");
            }
            std::fprintf(f, "\n  ]%s\n", cs < 2 ? "," : "");
        }
        std::fprintf(f, " },\n");
        std::fprintf(f, " \"exit\": {\n");
        std::fprintf(f, "  \"solution_order_expected\": 2, \"solution_order_measured\": %.4f,\n", ord_sol);
        std::fprintf(f, "  \"composition_residual_order_expected\": 2, "
                        "\"composition_residual_order_measured\": %.4f,\n", ord_res);
        std::fprintf(f, "  \"composition_residual_at_13_cells_per_a\": %.6g,\n", at13);
        std::fprintf(f, "  \"pre_registered_band\": [5.0e-4, 1.2e-3],\n");
        std::fprintf(f, "  \"band_check\": \"%s\",\n", inside ? "INSIDE" : "OUTSIDE");
        std::fprintf(f, "  \"control_T_over_L_comp_res\": %.6g,\n", ratio);
        std::fprintf(f, "  \"control_note\": \"case T has div X == 0 identically, so the "
                        "wide-vs-compact Laplacian discrepancy has nothing to act on; its "
                        "residual must collapse relative to L or the diagnostic is measuring "
                        "something else\",\n");
        std::fprintf(f, "  \"verdict\": \"%s\"\n },\n",
                     (inside && ratio < 0.05 && ord_sol > 1.9) ? "PASS" : "REVIEW");
        std::fprintf(f, " \"note\": \"V1 is the ONLY rung that exercises the (1/3) d^i D "
                        "coupling: V2/V3/V4 all have div S* = 0 in the continuum.\"\n}\n");
        std::fclose(f);
        std::printf("\nwrote tests/report_xcfc_V1.json\n");
    }
    return 0;
}
