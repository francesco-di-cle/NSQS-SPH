// =============================================================================
// xcfc_id_test — ROADMAP #8, STAGE B2 validation driver.
// Builds to xcfc_id_test.exe via build_xcfc.ps1; writes tests/report_xcfc_B2_id.json.
//
//   U1  unit checks: kernel normalisation, SPH density partition, primitive
//       recovery round trip (including a BOOSTED state, which is the piece
//       stage C actually has to make robust)
//   U2  fiducial self-consistent ID: how many particles->sources->metric->
//       primitives iterations, what residual, what drifts
//   U3  THE HEADLINE — discrete hydrostatic balance per particle vs radius
//   U4  balance vs GRID RESOLUTION (cells per stellar radius)
//   U5  balance vs PARTICLE COUNT at fixed grid
//   U6  error attribution: grid metric vs exact reference metric
//   U7  consistent primitives vs B1's analytic primitives (the A/B that
//       justifies the whole stage)
//   U8  SPH flavour: SPEC Sec. 4 hbar symmetrisation vs Lagrangian grad-h
//   U9  equal-mass vs equal-volume particles (what equal mass does to the
//       surface)
//   U10 optional damped relaxation towards discrete equilibrium
// =============================================================================
#include "xcfc.hpp"
#include "xcfc_tov.hpp"
#include "xcfc_id.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif

using std::vector;
using namespace xcfc;

static const double PI = 3.14159265358979323846;

#define CHECK(cond, ...) do { if (!(cond)) { \
    fprintf(stderr, "CHECK FAILED (%s:%d): %s\n  ", __FILE__, __LINE__, #cond); \
    fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); exit(1); } } while (0)

// --------------------------------------------------------------- json helpers
static void jnum(FILE* f, const char* k, double v, const char* end = ", ") {
    fprintf(f, "\"%s\": %.6e%s", k, v, end);
}
static void emit_balance(FILE* f, const BalanceReport& B, const char* indent,
                         bool with_bins) {
    fprintf(f, "%s{", indent);
    jnum(f, "l2_frac", B.l2);
    jnum(f, "l2_frac_r_lt_0.90R", B.l2_r090);
    jnum(f, "l2_frac_r_lt_0.95R", B.l2_r095);
    jnum(f, "l2_frac_r_lt_0.99R", B.l2_r099);
    jnum(f, "mass_weighted_mean_frac", B.mean_massw);
    jnum(f, "median_frac", B.median);
    jnum(f, "p90_frac", B.p90);
    jnum(f, "p99_frac", B.p99);
    jnum(f, "max_frac", B.max_frac);
    jnum(f, "max_frac_at_r_over_Rbar", B.max_frac_r);
    jnum(f, "spurious_dv_over_c_per_tdyn_l2", B.dv_over_c_l2);
    jnum(f, "spurious_dv_over_c_per_tdyn_massweighted", B.dv_over_c_massw);
    jnum(f, "spurious_dv_over_c_per_tdyn_max", B.dv_over_c_max);
    jnum(f, "spurious_dv_max_at_r_over_Rbar", B.dv_over_c_max_r);
    jnum(f, "t_dyn", B.t_dyn);
    jnum(f, "force_press_rms", B.fp_rms);
    jnum(f, "force_metric_rms", B.fm_rms);
    jnum(f, "residual_l2_radial", B.radial_l2);
    jnum(f, "residual_l2_tangential", B.tangential_l2);
    jnum(f, "residual_radial_signed_massweighted", B.radial_signed_massw);
    jnum(f, "residual_shell_averaged_radial_l2", B.shell_radial_l2);
    jnum(f, "residual_rms", B.res_rms, with_bins ? ", " : "");
    if (with_bins) {
        fprintf(f, "\n%s \"radial_profile\": [\n", indent);
        for (size_t i = 0; i < B.bins.size(); ++i) {
            const BalanceBin& b = B.bins[i];
            fprintf(f, "%s   {\"r_lo\": %.4g, \"r_hi\": %.4g, \"count\": %d, "
                       "\"mass_frac\": %.6e, \"frac_median\": %.6e, "
                       "\"frac_mean\": %.6e, \"frac_max\": %.6e, "
                       "\"frac_radial_signed\": %.6e, "
                       "\"force_press_rms\": %.6e, \"force_metric_rms\": %.6e, "
                       "\"residual_rms\": %.6e}%s\n",
                    indent, b.r_lo, b.r_hi, b.count, b.mass_frac, b.frac_med,
                    b.frac_mean, b.frac_max, b.frac_radial_signed,
                    b.fp_rms, b.fm_rms, b.res_rms,
                    (i + 1 < B.bins.size()) ? "," : "");
        }
        fprintf(f, "%s ]", indent);
    }
    fprintf(f, "}");
}
static void emit_stats(FILE* f, const IDStats& s, const char* indent) {
    fprintf(f, "%s{", indent);
    fprintf(f, "\"N_particles\": %llu, ", (unsigned long long)s.N);
    jnum(f, "cells_per_stellar_radius", s.cells_per_radius);
    fprintf(f, "\"consistency_iters\": %d, ", s.iters);
    jnum(f, "final_max_rel_change_psi", s.last_dpsi);
    jnum(f, "final_max_rel_change_rho", s.last_drho);
    fprintf(f, "\"outer_iters_psi_total\": %d, \"outer_iters_alphapsi_total\": %d, ",
            s.outer_psi, s.outer_ap);
    fprintf(f, "\"mg_cycles_psi_total\": %d, \"mg_cycles_alphapsi_total\": %d, ",
            s.cyc_psi, s.cyc_ap);
    jnum(f, "seconds_metric", s.sec_metric);
    jnum(f, "seconds_sph", s.sec_sph);
    jnum(f, "seconds_total", s.sec_total);
    jnum(f, "deposit_raw_mass_rel_err", s.dep_mass_err);
    jnum(f, "M0_particles", s.M0_particles);
    jnum(f, "M0_rel_err", s.M0_rel_err);
    jnum(f, "M_adm_grid", s.M_adm_grid);
    jnum(f, "M_adm_rel_err", s.M_adm_rel_err);
    jnum(f, "rho_max", s.rho_max);
    jnum(f, "rho_c_rel_shift", s.rho_c_rel_shift);
    fprintf(f, "\"n_h_clamped\": %d, ", s.n_h_clamped);
    jnum(f, "h_sph_over_h_grid_min", s.h_over_hgrid_min);
    jnum(f, "h_sph_over_h_grid_max", s.h_over_hgrid_max);
    jnum(f, "rhostar_vs_analytic_l2", s.rhostar_vs_analytic_l2);
    jnum(f, "psi_l2_vs_ref_inside", s.psi_l2_vs_ref);
    jnum(f, "alpha_l2_vs_ref_inside", s.alpha_l2_vs_ref);
    jnum(f, "omega_min", s.omega_min);
    jnum(f, "omega_max", s.omega_max);
    jnum(f, "r_outermost_over_Rbar", s.r_outermost_over_Rbar);
    jnum(f, "mass_contrast", s.mass_contrast, "");
    fprintf(f, "}");
}

struct Case {
    std::string tag;
    IDParams pr;
    IDStats st;
    BalanceReport B;        // grid metric
    BalanceReport Bref;     // exact reference metric
};

static Case run_case(const TOVStar& s, const std::string& tag,
                     const IDParams& pr, bool with_ref = true,
                     bool quiet = false) {
    Case c; c.tag = tag; c.pr = pr;
    IDResult R = build_static_id(s, pr);
    c.st = R.st;
    c.B = hydrostatic_balance(R.p, s, pr.flavor, 20, nullptr);
    if (with_ref) c.Bref = hydrostatic_balance(R.p, s, pr.flavor, 20, &s);
    if (!quiet)
        printf("  %-26s cpr=%5.2f N=%6llu it=%d  BALANCE L2 %.4e "
               "(r<0.9R %.4e)  dv/c/tdyn %.3e  worst %.3f at r/R=%.3f\n",
               tag.c_str(), c.st.cells_per_radius,
               (unsigned long long)c.st.N, c.st.iters, c.B.l2, c.B.l2_r090,
               c.B.dv_over_c_massw, c.B.max_frac, c.B.max_frac_r);
    return c;
}

int main(int argc, char** argv) {
    int threads = 8;
    bool do_relax = true;
    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--threads") && i + 1 < argc) threads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--norelax")) do_relax = false;
    }
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    printf("xcfc_id_test - ROADMAP #8 stage B2 (threads=%d)\n", threads);
    const auto twall0 = std::chrono::steady_clock::now();

    // fiducial star: same as B1 (K=100, Gamma=2, rho_c=1.28e-3)
    const HybridEOS eos = make_poly(100.0, 2.0, 2.0);
    TOVStar star;
    tov_build(star, eos, 1.28e-3, 1e-9, 16000);
    printf("[star] rho_c=%.6g R=%.6g Rbar=%.6g M=%.6g M0=%.6g M/R=%.5f "
           "t_dyn=%.4g\n", star.rhoc, star.R, star.Rbar, star.M, star.M0,
           star.M / star.R,
           std::sqrt(star.Rbar * star.Rbar * star.Rbar / star.M));

    // ================================================================== U1
    printf("[U1] unit checks\n");
    double kern_norm_err = 0.0, kern_grad_err = 0.0;
    {
        // integral of W over R^3 must be 1
        const double h = 1.3, dq = 1.0e-4;
        double acc = 0.0;
        for (int i = 0; i < (int)(2.0 * h / dq); ++i) {
            const double r = (i + 0.5) * dq;
            acc += 4.0 * PI * r * r * (kW(r / h) / (PI * h * h * h)) * dq;
        }
        kern_norm_err = std::fabs(acc - 1.0);
        // f'(q) vs a finite difference of f(q)
        for (int i = 1; i < 2000; ++i) {
            const double q = i * 0.001;
            if (std::fabs(q - 1.0) < 2e-3) continue;
            const double fd = (kW(q + 1e-6) - kW(q - 1e-6)) / 2e-6;
            kern_grad_err = std::max(kern_grad_err, std::fabs(fd - kdW(q)));
        }
        printf("     kernel norm err %.3e   dW/dq vs FD %.3e\n",
               kern_norm_err, kern_grad_err);
        CHECK(kern_norm_err < 1e-6, "kernel normalisation %.3e", kern_norm_err);
        CHECK(kern_grad_err < 1e-6, "kernel derivative %.3e", kern_grad_err);
    }
    // primitive recovery round trip, static and boosted
    double prim_static_err = 0.0, prim_boost_err = 0.0;
    int prim_boost_iters = 0;
    {
        for (int k = 0; k < 40; ++k) {
            const double rho = star.rhoc * std::pow(10.0, -0.15 * k);
            const double psi = 1.0 + 0.2 * (k % 5) * 0.1;
            const double u = eos.u_cold(rho), P = eos.P_cold(rho);
            const double hh = 1.0 + u + P / rho;
            // (a) static
            {
                const double p6 = std::pow(psi, 6.0);
                const double D = p6 * rho;
                double r2, u2, P2, W2; bool ok;
                recover_primitives_cold(eos, D, 0, 0, 0, psi, r2, u2, P2, W2, ok);
                prim_static_err = std::max(prim_static_err,
                                           std::fabs(r2 - rho) / rho);
                CHECK(ok, "static primitive recovery failed");
            }
            // (b) boosted: v = 0.05..0.6 c along a diagonal
            {
                const double vmag = 0.05 + 0.55 * (k / 39.0);
                const double vv[3] = {vmag / std::sqrt(3.0), vmag / std::sqrt(3.0),
                                      vmag / std::sqrt(3.0)};
                // v^i chosen so that the NORMAL-observer speed is vmag:
                //   v_i v^i = psi^4 |v^i|^2 = vmag^2  =>  |v^i| = vmag/psi^2
                const double sc = 1.0 / (psi * psi);
                const double vx = vv[0] * sc, vy = vv[1] * sc, vz = vv[2] * sc;
                const double v2 = psi * psi * psi * psi * (vx * vx + vy * vy + vz * vz);
                const double W = 1.0 / std::sqrt(1.0 - v2);
                const double p6 = std::pow(psi, 6.0), p4 = std::pow(psi, 4.0);
                const double D = p6 * rho * W;
                const double f = p6 * rho * hh * W * W * p4;
                const double Sx = f * vx, Sy = f * vy, Sz = f * vz;
                double r2, u2, P2, W2; bool ok;
                int it = recover_primitives_cold(eos, D, Sx, Sy, Sz, psi,
                                                 r2, u2, P2, W2, ok);
                prim_boost_iters = std::max(prim_boost_iters, it);
                prim_boost_err = std::max(prim_boost_err,
                    std::max(std::fabs(r2 - rho) / rho, std::fabs(W2 - W) / W));
                CHECK(ok, "boosted primitive recovery failed at v=%.3f", vmag);
            }
        }
        printf("     primitive recovery: static %.3e  boosted %.3e "
               "(<= %d iters, v up to 0.6c)\n",
               prim_static_err, prim_boost_err, prim_boost_iters);
        CHECK(prim_static_err < 1e-12, "static recovery %.3e", prim_static_err);
        CHECK(prim_boost_err  < 1e-10, "boosted recovery %.3e", prim_boost_err);
    }

    // ---- brute-force O(N^2) validation of the neighbour-list SPH sums.
    // The production sums use a cell list, a half-pair enumeration rule and
    // per-thread accumulation buffers; every one of those is a place to lose
    // pairs silently, and a lost pair looks exactly like a physics result.
    double bf_dens_err = 0.0, bf_force_err = 0.0, bf_omega_err = 0.0;
    {
        IDParams pr;
        pr.n = 64; pr.Lfac = 2.0; pr.Ntarget = 2000; pr.flavor = SphFlavor::GradH;
        pr.max_iters = 4; pr.tol = 1e-10;
        IDResult R = build_static_id(star, pr);
        const size_t N = R.p.n();
        const vector<double>& X = R.p.geom.x; const vector<double>& Y = R.p.geom.y;
        const vector<double>& Z = R.p.geom.z; const vector<double>& H = R.p.geom.h;
        const vector<double>& M = R.p.geom.m;
        // density + Omega
        vector<double> Dbf(N, 0.0), Obf(N, 0.0);
        for (size_t a = 0; a < N; ++a) {
            double sum = 0.0, sdh = 0.0;
            const double h = H[a], ih = 1.0 / h;
            for (size_t b = 0; b < N; ++b) {
                const double dx = X[a] - X[b], dy = Y[a] - Y[b], dz = Z[a] - Z[b];
                const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
                const double q = r * ih;
                if (q >= 2.0) continue;
                sum += M[b] * kW(q) * ih * ih * ih / PI;
                sdh -= M[b] * (3.0 * kW(q) + q * kdW(q)) * ih * ih * ih * ih / PI;
            }
            Dbf[a] = sum;
            Obf[a] = 1.0 + (h / (3.0 * sum)) * sdh;
        }
        double dn = 0, dd = 0, on = 0;
        for (size_t a = 0; a < N; ++a) {
            dn += (Dbf[a] - R.p.D[a]) * (Dbf[a] - R.p.D[a]); dd += Dbf[a] * Dbf[a];
            on = std::max(on, std::fabs(Obf[a] - R.p.Omega[a]));
        }
        bf_dens_err = std::sqrt(dn / dd);
        bf_omega_err = on;
        // pressure force, full double sum
        vector<double> A(N), Fx(N, 0.0), Fy(N, 0.0), Fz(N, 0.0);
        for (size_t a = 0; a < N; ++a) {
            const double p6 = std::pow(R.p.psi[a], 6.0);
            const double Q = R.p.alpha[a] * p6 * R.p.geom.Pp[a];
            A[a] = Q / (R.p.Omega[a] * R.p.D[a] * R.p.D[a]);
        }
        for (size_t a = 0; a < N; ++a) {
            double sx = 0, sy = 0, sz = 0;
            for (size_t b = 0; b < N; ++b) {
                if (b == a) continue;
                const double dx = X[a] - X[b], dy = Y[a] - Y[b], dz = Z[a] - Z[b];
                const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
                if (r <= 0.0) continue;
                const double ga = kdW(r / H[a]) / (PI * std::pow(H[a], 4.0));
                const double gb = kdW(r / H[b]) / (PI * std::pow(H[b], 4.0));
                const double cf = M[b] * (A[a] * ga + A[b] * gb) / r;
                sx -= cf * dx; sy -= cf * dy; sz -= cf * dz;
            }
            Fx[a] = sx; Fy[a] = sy; Fz[a] = sz;
        }
        vector<double> fpx, fpy, fpz, fmx, fmy, fmz;
        static_forces(R.p, SphFlavor::GradH, fpx, fpy, fpz, fmx, fmy, fmz, nullptr);
        double fn = 0, fd = 0;
        for (size_t a = 0; a < N; ++a) {
            fn += (fpx[a] - Fx[a]) * (fpx[a] - Fx[a]) +
                  (fpy[a] - Fy[a]) * (fpy[a] - Fy[a]) +
                  (fpz[a] - Fz[a]) * (fpz[a] - Fz[a]);
            fd += Fx[a] * Fx[a] + Fy[a] * Fy[a] + Fz[a] * Fz[a];
        }
        bf_force_err = std::sqrt(fn / fd);
        printf("     brute-force O(N^2) cross-check (N=%llu): density %.3e  "
               "Omega %.3e  pressure force %.3e\n",
               (unsigned long long)N, bf_dens_err, bf_omega_err, bf_force_err);
        CHECK(bf_dens_err < 1e-12, "cell-list density %.3e", bf_dens_err);
        CHECK(bf_force_err < 1e-11, "cell-list force %.3e", bf_force_err);
    }

    // ================================================================== U2/U3
    printf("[U2/U3] fiducial self-consistent ID (n=128, L=2 Rbar, N=30000, "
           "grad-h, equal mass)\n");
    IDParams base;
    base.n = 128; base.Lfac = 2.0; base.hfac = 1.0;
    base.Ntarget = 30000; base.nngb = 50.0;
    base.flavor = SphFlavor::GradH; base.mass_mode = MassMode::Equal;
    base.max_iters = 25; base.tol = 1e-12; base.verbose = true;
    Case fid = run_case(star, "fiducial", base);
    printf("     iters=%d  final dpsi=%.3e  drho=%.3e\n",
           fid.st.iters, fid.st.last_dpsi, fid.st.last_drho);
    printf("     rho_c shift %.3e   M_adm rel err %.3e   rho* vs analytic L2 %.3e\n",
           fid.st.rho_c_rel_shift, fid.st.M_adm_rel_err,
           fid.st.rhostar_vs_analytic_l2);
    printf("     BALANCE: L2 %.4e | r<0.90R %.4e | r<0.95R %.4e | r<0.99R %.4e\n",
           fid.B.l2, fid.B.l2_r090, fid.B.l2_r095, fid.B.l2_r099);
    printf("     median %.3e  p90 %.3e  p99 %.3e  max %.3e at r/R=%.3f\n",
           fid.B.median, fid.B.p90, fid.B.p99, fid.B.max_frac, fid.B.max_frac_r);
    printf("     spurious dv/c per t_dyn: mass-weighted %.3e  L2 %.3e  max %.3e "
           "(r/R=%.3f)\n", fid.B.dv_over_c_massw, fid.B.dv_over_c_l2,
           fid.B.dv_over_c_max, fid.B.dv_over_c_max_r);
    printf("     residual split: radial L2 %.4e  tangential L2 %.4e  "
           "shell-averaged radial L2 %.4e  signed radial (mass-w) %+.4e\n",
           fid.B.radial_l2, fid.B.tangential_l2, fid.B.shell_radial_l2,
           fid.B.radial_signed_massw);
    printf("     radial profile of |Fp+Fm|/max(|Fp|,|Fm|):\n");
    for (size_t i = 0; i < fid.B.bins.size(); ++i) {
        const BalanceBin& b = fid.B.bins[i];
        if (!b.count) continue;
        printf("       r/R %.2f-%.2f  n=%6d  m%%=%6.3f  med %.3e  mean %.3e  "
               "max %.3e  radial(signed) %+.3e\n", b.r_lo, b.r_hi, b.count,
               100.0 * b.mass_frac, b.frac_med, b.frac_mean, b.frac_max,
               b.frac_radial_signed);
    }

    // ================================================================== U4
    printf("[U4] balance vs GRID RESOLUTION (L = 2 Rbar so cpr = n/4)\n");
    vector<Case> u4;
    {
        const int ns[7] = {32, 48, 64, 96, 128, 160, 192};
        for (int i = 0; i < 7; ++i) {
            IDParams pr = base; pr.n = ns[i]; pr.verbose = false;
            char tag[64]; snprintf(tag, sizeof tag, "res_n%d", ns[i]);
            u4.push_back(run_case(star, tag, pr));
        }
    }

    // ================================================================== U5
    printf("[U5] balance vs PARTICLE COUNT (n=128 fixed, cpr=32)\n");
    vector<Case> u5;
    {
        const int Ns[5] = {4000, 10000, 30000, 60000, 100000};
        for (int i = 0; i < 5; ++i) {
            IDParams pr = base; pr.Ntarget = Ns[i]; pr.verbose = false;
            char tag[64]; snprintf(tag, sizeof tag, "npart_%d", Ns[i]);
            u5.push_back(run_case(star, tag, pr));
        }
    }

    // ================================================================== U6
    printf("[U6] error attribution at the fiducial config\n");
    printf("     grid metric      : L2 %.4e  (r<0.9R %.4e)  max %.3e\n",
           fid.B.l2, fid.B.l2_r090, fid.B.max_frac);
    printf("     EXACT ref metric : L2 %.4e  (r<0.9R %.4e)  max %.3e\n",
           fid.Bref.l2, fid.Bref.l2_r090, fid.Bref.max_frac);

    // ================================================================== U7
    printf("[U7] consistent primitives vs B1's ANALYTIC primitives\n");
    vector<Case> u7;
    {
        const int ns[4] = {64, 96, 128, 192};
        for (int i = 0; i < 4; ++i) {
            IDParams pr = base; pr.n = ns[i]; pr.verbose = false;
            pr.analytic_primitives = true;
            char tag[64]; snprintf(tag, sizeof tag, "analytic_prim_n%d", ns[i]);
            u7.push_back(run_case(star, tag, pr));
        }
    }

    // ================================================================== U8
    printf("[U8] SPH flavour: SPEC Sec. 4 hbar vs Lagrangian grad-h\n");
    vector<Case> u8;
    {
        const int ns[4] = {64, 96, 128, 192};
        for (int i = 0; i < 4; ++i) {
            IDParams pr = base; pr.n = ns[i]; pr.verbose = false;
            pr.flavor = SphFlavor::Hbar;
            char tag[64]; snprintf(tag, sizeof tag, "hbar_n%d", ns[i]);
            u8.push_back(run_case(star, tag, pr));
        }
    }

    // ================================================================== U8b
    printf("[U8b] neighbour number scan (noise amplification vs truncation)\n");
    vector<Case> u8b;
    {
        const double nn[5] = {25.0, 50.0, 80.0, 120.0, 200.0};
        for (int i = 0; i < 5; ++i) {
            IDParams pr = base; pr.nngb = nn[i]; pr.verbose = false;
            char tag[64]; snprintf(tag, sizeof tag, "nngb_%d", (int)nn[i]);
            u8b.push_back(run_case(star, tag, pr));
        }
    }

    // ================================================================== U9
    printf("[U9] equal-mass vs equal-volume particles\n");
    vector<Case> u9;
    {
        const int Ns[3] = {10000, 30000, 60000};
        for (int i = 0; i < 3; ++i) {
            IDParams pr = base; pr.Ntarget = Ns[i]; pr.verbose = false;
            pr.mass_mode = MassMode::EqualVolume;
            char tag[64]; snprintf(tag, sizeof tag, "equalvol_%d", Ns[i]);
            u9.push_back(run_case(star, tag, pr));
        }
    }

    // ================================================================== U10
    // Damped relaxation to DISCRETE equilibrium, then the premise test:
    // once the particle distribution is a discrete equilibrium, how much does
    // it then cost to (a) use the analytic primitives instead of recovering
    // them from D and the solved psi, and (b) use the analytic metric instead
    // of the one the solver produces from these very particles?
    printf("[U10] damped relaxation towards DISCRETE equilibrium\n");
    struct RelaxCase {
        std::string tag; double nngb; MassMode mm; int steps;
        RelaxStats rs; BalanceReport pre, post, post_refmetric, post_anaprim;
        double rho_c_shift = 0, M_adm_rel = 0, rho_profile_l2 = 0;
    };
    vector<RelaxCase> u10;
    if (do_relax) {
        RelaxCase specs[3];
        specs[0].tag = "relax_nngb50";  specs[0].nngb = 50;  specs[0].mm = MassMode::Equal;       specs[0].steps = 1000;
        specs[1].tag = "relax_nngb80";  specs[1].nngb = 80;  specs[1].mm = MassMode::Equal;       specs[1].steps = 1000;
        specs[2].tag = "relax_equalvol";specs[2].nngb = 50;  specs[2].mm = MassMode::EqualVolume; specs[2].steps = 1000;
        for (int ci = 0; ci < 3; ++ci) {
            RelaxCase C = specs[ci];
            IDParams pr = base; pr.verbose = false;
            pr.nngb = C.nngb; pr.mass_mode = C.mm;
            IDResult R = build_static_id(star, pr);
            C.pre = hydrostatic_balance(R.p, star, pr.flavor, 20, nullptr);
            RelaxParams rp;
            rp.steps = C.steps; rp.metric_every = 25; rp.courant = 0.2;
            rp.tau_over_tdyn = 0.5; rp.verbose = (ci == 0);
            C.rs = relax_to_equilibrium(R, star, pr, rp);
            C.post = hydrostatic_balance(R.p, star, pr.flavor, 20, nullptr);
            C.post_refmetric = hydrostatic_balance(R.p, star, pr.flavor, 20, &star);
            // (b) analytic primitives imposed on the relaxed configuration
            {
                RelParticles Q = R.p;
                for (size_t a = 0; a < Q.n(); ++a) {
                    const double rh = std::max(star.rho_at(Q.geom.rb[a]),
                                               1e-10 * star.rhoc);
                    Q.geom.rho[a] = rh;
                    Q.geom.u[a] = eos.u_cold(rh);
                    Q.geom.Pp[a] = eos.P_cold(rh);
                }
                C.post_anaprim = hydrostatic_balance(Q, star, pr.flavor, 20, nullptr);
            }
            // drift diagnostics
            {
                double rmax = 0, s2 = 0, n2 = 0, acc = 0;
                for (size_t a = 0; a < R.p.n(); ++a) {
                    rmax = std::max(rmax, R.p.geom.rho[a]);
                    const double re = star.rho_at(R.p.geom.rb[a]);
                    s2 += (R.p.geom.rho[a] - re) * (R.p.geom.rho[a] - re);
                    n2 += re * re;
                }
                const double rr = 0.8 * R.f.g.L;
                const double pts[6][3] = {{rr,0,0},{-rr,0,0},{0,rr,0},
                                          {0,-rr,0},{0,0,rr},{0,0,-rr}};
                for (int q = 0; q < 6; ++q)
                    acc += 2.0 * rr * (trilerp(R.f.g, R.f.psi, pts[q][0],
                                               pts[q][1], pts[q][2]) - 1.0);
                C.rho_c_shift = (rmax - star.rhoc) / star.rhoc;
                C.M_adm_rel = std::fabs(acc / 6.0 - star.M) / star.M;
                C.rho_profile_l2 = std::sqrt(s2 / std::max(n2, 1e-300));
            }
            printf("  %-16s N=%6llu  L2 %.4e -> %.4e  (r<0.9R %.4e -> %.4e)  "
                   "dv/c/tdyn %.3e -> %.3e\n", C.tag.c_str(),
                   (unsigned long long)R.p.n(), C.pre.l2, C.post.l2,
                   C.pre.l2_r090, C.post.l2_r090,
                   C.pre.dv_over_c_massw, C.post.dv_over_c_massw);
            printf("      %d steps / %.2f t_dyn / %d metric solves / %.1f s ; "
                   "max disp %.3f Rbar ; rho_c shift %+.3e ; M_adm rel %.3e ; "
                   "rho(r) vs TOV L2 %.3e\n", C.rs.steps,
                   C.rs.t_end / std::max(C.pre.t_dyn, 1e-300),
                   C.rs.metric_solves, C.rs.seconds, C.rs.max_disp_over_Rbar,
                   C.rho_c_shift, C.M_adm_rel, C.rho_profile_l2);
            printf("      PREMISE TEST on the relaxed star: consistent %.4e | "
                   "analytic METRIC %.4e | analytic PRIMITIVES %.4e\n",
                   C.post.l2, C.post_refmetric.l2, C.post_anaprim.l2);
            printf("      residual split after relax: radial %.4e  tangential "
                   "%.4e  shell-radial %.4e\n", C.post.radial_l2,
                   C.post.tangential_l2, C.post.shell_radial_l2);
            u10.push_back(C);
        }
    }

    // ================================================================== JSON
    FILE* f = fopen("tests/report_xcfc_B2_id.json", "w");
    CHECK(f, "cannot open tests/report_xcfc_B2_id.json for writing");
    fprintf(f, "{\n");
    fprintf(f, "  \"stage\": \"ROADMAP #8 stage B2 - relativistic initial data\",\n");
    fprintf(f, "  \"date\": \"2026-07-27\",\n");
    fprintf(f, "  \"binary\": \"xcfc_id_test.exe; g++ -O3 -march=native -fopenmp "
               "-static -std=c++17\",\n");
    fprintf(f, "  \"threads\": %d,\n", threads);
    fprintf(f, "  \"units\": \"G = c = M_sun = 1\",\n");
    fprintf(f, "  \"what_is_measured\": \"For a STATIC star the relativistic Euler "
               "equation reduces to ds_i/dt = F_press + F_metric with "
               "F_press = -sum_b m_b [Q_a/(Om_a rho*_a^2) dW_ab(h_a) + "
               "Q_b/(Om_b rho*_b^2) dW_ab(h_b)], Q = alpha psi^6 P, and "
               "F_metric = -(1+u) grad(alpha) + 6 alpha (P/rho) grad(psi)/psi. "
               "The reported balance fraction is |F_press+F_metric| / "
               "max(|F_press|,|F_metric|) per particle.\",\n");
    fprintf(f, "  \"star\": {\"K\": %.6g, \"Gamma\": %.6g, \"rho_c\": %.8g, "
               "\"R_schw\": %.8g, \"Rbar\": %.8g, \"M\": %.8g, \"M0\": %.8g, "
               "\"compactness\": %.6g, \"t_dyn\": %.6g},\n",
            eos.K, eos.Gamma, star.rhoc, star.R, star.Rbar, star.M, star.M0,
            star.M / star.R, std::sqrt(star.Rbar * star.Rbar * star.Rbar / star.M));

    fprintf(f, "  \"U1_unit_checks\": {");
    jnum(f, "kernel_norm_err", kern_norm_err);
    jnum(f, "kernel_grad_vs_fd", kern_grad_err);
    jnum(f, "primitive_recovery_static_rel_err", prim_static_err);
    jnum(f, "primitive_recovery_boosted_rel_err", prim_boost_err);
    jnum(f, "cell_list_vs_bruteforce_density_l2", bf_dens_err);
    jnum(f, "cell_list_vs_bruteforce_omega_max", bf_omega_err);
    jnum(f, "cell_list_vs_bruteforce_pressure_force_l2", bf_force_err);
    fprintf(f, "\"primitive_recovery_boosted_max_iters\": %d}", prim_boost_iters);
    fprintf(f, ",\n");

    fprintf(f, "  \"U2_fiducial\": {\n    \"params\": {\"n\": %d, "
               "\"L_over_Rbar\": %.4g, \"N_target\": %d, \"nngb\": %.4g, "
               "\"flavor\": \"%s\", \"mass_mode\": \"%s\", \"h_dep_factor\": %.3g},\n",
            base.n, base.Lfac, base.Ntarget, base.nngb,
            flavor_name(base.flavor), mass_mode_name(base.mass_mode), base.hfac);
    fprintf(f, "    \"stats\":\n"); emit_stats(f, fid.st, "      ");
    fprintf(f, ",\n    \"consistency_history_dpsi\": [");
    for (size_t i = 0; i < fid.st.hist_dpsi.size(); ++i)
        fprintf(f, "%.6e%s", fid.st.hist_dpsi[i],
                (i + 1 < fid.st.hist_dpsi.size()) ? ", " : "");
    fprintf(f, "],\n    \"consistency_history_drho\": [");
    for (size_t i = 0; i < fid.st.hist_drho.size(); ++i)
        fprintf(f, "%.6e%s", fid.st.hist_drho[i],
                (i + 1 < fid.st.hist_drho.size()) ? ", " : "");
    fprintf(f, "],\n    \"U3_balance_grid_metric\":\n");
    emit_balance(f, fid.B, "      ", true);
    fprintf(f, ",\n    \"U6_balance_exact_reference_metric\":\n");
    emit_balance(f, fid.Bref, "      ", true);
    fprintf(f, "\n  },\n");

    struct Grp { const char* name; const vector<Case>* v; };
    const Grp grps[6] = {
        {"U4_resolution_scan", &u4}, {"U5_particle_count_scan", &u5},
        {"U7_analytic_primitives", &u7}, {"U8_hbar_flavour", &u8},
        {"U8b_nngb_scan", &u8b}, {"U9_equal_volume", &u9}
    };
    for (int gi = 0; gi < 6; ++gi) {
        fprintf(f, "  \"%s\": [\n", grps[gi].name);
        const vector<Case>& V = *grps[gi].v;
        for (size_t i = 0; i < V.size(); ++i) {
            fprintf(f, "    {\"tag\": \"%s\", \"n\": %d, \"N_target\": %d, "
                       "\"nngb\": %.4g, \"flavor\": \"%s\", \"mass_mode\": \"%s\", "
                       "\"analytic_primitives\": %s,\n",
                    V[i].tag.c_str(), V[i].pr.n, V[i].pr.Ntarget, V[i].pr.nngb,
                    flavor_name(V[i].pr.flavor), mass_mode_name(V[i].pr.mass_mode),
                    V[i].pr.analytic_primitives ? "true" : "false");
            fprintf(f, "     \"stats\":\n"); emit_stats(f, V[i].st, "       ");
            fprintf(f, ",\n     \"balance_grid_metric\":\n");
            emit_balance(f, V[i].B, "       ", false);
            fprintf(f, ",\n     \"balance_exact_reference_metric\":\n");
            emit_balance(f, V[i].Bref, "       ", false);
            fprintf(f, "}%s\n", (i + 1 < V.size()) ? "," : "");
        }
        fprintf(f, "  ],\n");
    }

    fprintf(f, "  \"U10_relaxation\": [\n");
    for (size_t ci = 0; ci < u10.size(); ++ci) {
        const RelaxCase& C = u10[ci];
        fprintf(f, "    {\"tag\": \"%s\", \"nngb\": %.4g, \"mass_mode\": \"%s\", "
                   "\"steps\": %d, \"metric_solves\": %d, \"seconds\": %.3f, "
                   "\"t_end_over_tdyn\": %.4g, "
                   "\"max_displacement_over_Rbar\": %.4e, "
                   "\"rho_c_rel_shift_after\": %.4e, "
                   "\"M_adm_rel_err_after\": %.4e, "
                   "\"rho_profile_vs_TOV_l2_after\": %.4e,\n",
                C.tag.c_str(), C.nngb, mass_mode_name(C.mm), C.rs.steps,
                C.rs.metric_solves, C.rs.seconds,
                C.rs.t_end / std::max(C.pre.t_dyn, 1e-300),
                C.rs.max_disp_over_Rbar, C.rho_c_shift, C.M_adm_rel,
                C.rho_profile_l2);
        fprintf(f, "     \"balance_l2_history\": [");
        for (size_t i = 0; i < C.rs.balance_l2_history.size(); ++i)
            fprintf(f, "%.6e%s", C.rs.balance_l2_history[i],
                    (i + 1 < C.rs.balance_l2_history.size()) ? ", " : "");
        fprintf(f, "],\n     \"vrms_history\": [");
        for (size_t i = 0; i < C.rs.dv_history.size(); ++i)
            fprintf(f, "%.6e%s", C.rs.dv_history[i],
                    (i + 1 < C.rs.dv_history.size()) ? ", " : "");
        fprintf(f, "],\n     \"balance_before\":\n");
        emit_balance(f, C.pre, "       ", false);
        fprintf(f, ",\n     \"balance_after\":\n");
        emit_balance(f, C.post, "       ", true);
        fprintf(f, ",\n     \"balance_after_with_ANALYTIC_METRIC\":\n");
        emit_balance(f, C.post_refmetric, "       ", false);
        fprintf(f, ",\n     \"balance_after_with_ANALYTIC_PRIMITIVES\":\n");
        emit_balance(f, C.post_anaprim, "       ", false);
        fprintf(f, "}%s\n", (ci + 1 < u10.size()) ? "," : "");
    }
    fprintf(f, "  ]\n");
    fprintf(f, "}\n");
    fclose(f);
    printf("wrote tests/report_xcfc_B2_id.json\n");
    printf("total wall time %.1f s\n",
           std::chrono::duration<double>(
               std::chrono::steady_clock::now() - twall0).count());
    return 0;
}
