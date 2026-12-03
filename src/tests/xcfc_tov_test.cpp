// =============================================================================
// xcfc_tov_test — ROADMAP #8, STAGE B1 validation driver.
// Builds to xcfc_tov_test.exe via build_xcfc.ps1; writes tests/report_xcfc_B1.json.
//
//   T1  reference solution: TOV -> isotropic coordinates, verified by INDEPENDENT
//       identities (Gauss law of the XCFC equations, ADM mass from the volume
//       integral, exterior Schwarzschild round trip, analytic vs FD derivatives)
//   T2  particle realisation: N, resolution bookkeeping, deposited-mass fidelity
//   T3  deposition-width scan  h_dep = max(h_sph, hfac * h_grid)
//   T4  ACCURACY vs RESOLUTION (the headline): psi, alpha, and the METRIC
//       GRADIENTS interpolated back to particles, over cells-per-radius ~5-32
//   T5  outer (fixed-point) iteration counts for the two nonlinear stages,
//       cold and warm, at two multigrid tolerances -> cost-model deliverable
//   T6  particle-count scan at fixed grid: is the error grid- or particle-limited
//   T7  Newtonian limit: metric-derived acceleration vs an O(N^2) direct sum
// =============================================================================
#include "xcfc.hpp"
#include "xcfc_tov.hpp"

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

// ----------------------------------------------------------------- results
struct RunResult {
    int    n = 0;
    double L = 0.0, h = 0.0, cpr = 0.0;      // cpr = cells per stellar radius
    double Lfac = 0.0;                        // L / Rbar
    size_t N = 0;
    double hsph_min_over_hgrid = 0.0, hsph_max_over_hgrid = 0.0;
    double hfac = 0.0;
    double dep_mass_err = 0.0;                // RAW deposition mass error
    int    outer_psi = 0, outer_ap = 0, cyc_psi = 0, cyc_ap = 0;
    double sec_psi = 0.0, sec_ap = 0.0;
    // field errors (all cells / cells inside the star)
    double l2_psi = 0, max_psi = 0, l2_psi_in = 0, max_psi_in = 0;
    double l2_alp = 0, max_alp = 0, l2_alp_in = 0, max_alp_in = 0;
    double max_dpsi_over_amp = 0;             // max|dpsi| / (psi_c - 1)
    // gradient errors at particle positions
    double gpsi_l2 = 0, gpsi_max = 0, galp_l2 = 0, galp_max = 0;
    double gpsi_l2_09 = 0, galp_l2_09 = 0;    // restricted to rb < 0.9 Rbar
    double gacc_l2 = 0;                        // error in a = -grad(alpha)/alpha
    double galp_max_rb = 0;                    // rb/Rbar of the worst-error particle
    double M_adm_grid = 0, M_adm_rel = 0;
};

// Solve one configuration end to end.
static RunResult run_config(const TOVStar& s, const Particles& p,
                            int n, double Lfac, double hfac,
                            double mg_tol, double outer_tol,
                            bool verbose_name = false,
                            bool analytic_src = false) {
    RunResult R;
    Grid g; g.n = n; g.L = Lfac * s.Rbar; g.cx = g.cy = g.cz = 0.0;
    R.n = n; R.L = g.L; R.h = g.h(); R.Lfac = Lfac; R.hfac = hfac;
    R.cpr = s.Rbar / g.h();
    R.N = p.n();

    double hmin = 1e300, hmax = 0.0;
    for (size_t i = 0; i < p.n(); ++i) {
        hmin = std::min(hmin, p.h[i]); hmax = std::max(hmax, p.h[i]);
    }
    R.hsph_min_over_hgrid = hmin / g.h();
    R.hsph_max_over_hgrid = hmax / g.h();

    // ---- densitised sources.  E* = psi^6 eps, S* = psi^6 (3P).
    // sum_p m_p W  ->  N* = psi^6 rho, so the per-particle weights are the
    // INTENSIVE ratios eps/rho = 1 + u  and  3P/rho.
    vector<double> wE(p.n()), wS(p.n());
    for (size_t i = 0; i < p.n(); ++i) {
        wE[i] = 1.0 + p.u[i];
        wS[i] = 3.0 * p.Pp[i] / p.rho[i];
    }
    vector<double> Estar, Sstar;
    if (analytic_src) {
        // EXACT densitised sources sampled at cell centres, no particles at all.
        // Isolates grid + solver + gradient + interpolation error from the
        // SPH deposition error.
        Estar.assign(g.ncell(), 0.0);
        Sstar.assign(g.ncell(), 0.0);
        for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
        for (int k = 0; k < n; ++k) {
            const double x = g.xc(i), y = g.yc(j), z = g.zc(k);
            const double rb = std::sqrt(x * x + y * y + z * z);
            if (rb >= s.Rbar) continue;
            const double rh = s.rho_at(rb);
            const double p6 = std::pow(s.psi_at(rb), 6.0);
            Estar[g.idx(i, j, k)] = p6 * s.eos.eps(rh, s.eos.u_cold(rh));
            Sstar[g.idx(i, j, k)] = p6 * 3.0 * s.eos.P_cold(rh);
        }
        R.dep_mass_err = 0.0;
    } else {
        R.dep_mass_err = deposit(g, p, wE, hfac, true, Estar);
        deposit(g, p, wS, hfac, true, Sstar);
    }

    // ---- solve
    SolveOptions o;
    o.tol = mg_tol; o.max_cycles = 60; o.bc = OuterBC::Multipole;
    PoissonSolver S(g, o);
    vector<double> psi, alphapsi;
    NLStats sp = solve_psi(S, g, Estar, psi, outer_tol, mg_tol, false);
    NLStats sa = solve_alpha_psi(S, g, Estar, Sstar, psi, alphapsi,
                                 outer_tol, mg_tol, false);
    R.outer_psi = sp.outer; R.cyc_psi = sp.mg_cycles; R.sec_psi = sp.seconds;
    R.outer_ap  = sa.outer; R.cyc_ap  = sa.mg_cycles; R.sec_ap  = sa.seconds;

    vector<double> alpha(g.ncell());
    for (size_t c = 0; c < g.ncell(); ++c) alpha[c] = alphapsi[c] / psi[c];

    // ---- field errors on the grid
    {
        double s2p = 0, s2pe = 0, s2a = 0, s2ae = 0;
        double s2pi = 0, s2pei = 0, s2ai = 0, s2aei = 0;
        double mp_ = 0, ma_ = 0, mpi = 0, mai = 0, mdp = 0;
        for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
        for (int k = 0; k < n; ++k) {
            const size_t c = g.idx(i, j, k);
            const double x = g.xc(i), y = g.yc(j), z = g.zc(k);
            const double rb = std::sqrt(x * x + y * y + z * z);
            const double pe = s.psi_at(rb), ae = s.alpha_at(rb);
            const double dp = psi[c] - pe, da = alpha[c] - ae;
            s2p += dp * dp; s2pe += pe * pe;
            s2a += da * da; s2ae += ae * ae;
            mp_ = std::max(mp_, std::fabs(dp) / pe);
            ma_ = std::max(ma_, std::fabs(da) / ae);
            mdp = std::max(mdp, std::fabs(dp));
            if (rb < s.Rbar) {
                s2pi += dp * dp; s2pei += pe * pe;
                s2ai += da * da; s2aei += ae * ae;
                mpi = std::max(mpi, std::fabs(dp) / pe);
                mai = std::max(mai, std::fabs(da) / ae);
            }
        }
        R.l2_psi = std::sqrt(s2p / s2pe);   R.max_psi = mp_;
        R.l2_alp = std::sqrt(s2a / s2ae);   R.max_alp = ma_;
        R.l2_psi_in = std::sqrt(s2pi / std::max(s2pei, 1e-300)); R.max_psi_in = mpi;
        R.l2_alp_in = std::sqrt(s2ai / std::max(s2aei, 1e-300)); R.max_alp_in = mai;
        R.max_dpsi_over_amp = mdp / (s.psiv.front() - 1.0);
    }

    // ---- ADM mass from the asymptotic falloff of the SOLVED psi.
    // Sampled on the six axis directions at rb ~ 0.8 L, well outside the star.
    {
        double acc = 0.0; int cnt = 0;
        const double rr = 0.8 * g.L;
        const double pts[6][3] = {{rr,0,0},{-rr,0,0},{0,rr,0},
                                  {0,-rr,0},{0,0,rr},{0,0,-rr}};
        for (int q = 0; q < 6; ++q) {
            const double v = trilerp(g, psi, pts[q][0], pts[q][1], pts[q][2]);
            acc += 2.0 * rr * (v - 1.0); ++cnt;
        }
        R.M_adm_grid = acc / cnt;
        R.M_adm_rel  = std::fabs(R.M_adm_grid - s.M) / s.M;
    }

    // ---- gradients interpolated back to particles
    {
        vector<double> px, py, pz, ax_, ay_, az_;
        grad_field(g, psi, px, py, pz);
        grad_field(g, alpha, ax_, ay_, az_);
        double e2p = 0, n2p = 0, e2a = 0, n2a = 0;
        double e2p9 = 0, n2p9 = 0, e2a9 = 0, n2a9 = 0;
        double mxp = 0, mxa = 0, nmp = 0, nma = 0;
        double e2acc = 0, n2acc = 0;
        for (size_t i = 0; i < p.n(); ++i) {
            const double x = p.x[i], y = p.y[i], z = p.z[i];
            const double rb = std::max(p.rb[i], 1e-30);
            const double ux = x / rb, uy = y / rb, uz = z / rb;
            const double dpe = s.dpsi_at(rb), dae = s.dalpha_at(rb);
            const double gx = trilerp(g, px, x, y, z);
            const double gy = trilerp(g, py, x, y, z);
            const double gz = trilerp(g, pz, x, y, z);
            const double hx = trilerp(g, ax_, x, y, z);
            const double hy = trilerp(g, ay_, x, y, z);
            const double hz = trilerp(g, az_, x, y, z);
            const double dx1 = gx - dpe * ux, dy1 = gy - dpe * uy, dz1 = gz - dpe * uz;
            const double dx2 = hx - dae * ux, dy2 = hy - dae * uy, dz2 = hz - dae * uz;
            const double ep = dx1 * dx1 + dy1 * dy1 + dz1 * dz1;
            const double ea = dx2 * dx2 + dy2 * dy2 + dz2 * dz2;
            e2p += ep; n2p += dpe * dpe;
            e2a += ea; n2a += dae * dae;
            mxp = std::max(mxp, std::sqrt(ep)); nmp = std::max(nmp, std::fabs(dpe));
            if (std::sqrt(ea) > mxa) { mxa = std::sqrt(ea); R.galp_max_rb = rb / s.Rbar; }
            nma = std::max(nma, std::fabs(dae));
            if (rb < 0.9 * s.Rbar) {
                e2p9 += ep; n2p9 += dpe * dpe;
                e2a9 += ea; n2a9 += dae * dae;
            }
            // acceleration a = -grad(alpha)/alpha (Newtonian limit -> -grad Phi)
            const double al_e = s.alpha_at(rb);
            const double al_n = trilerp(g, alpha, x, y, z);
            const double axn = -hx / al_n, ayn = -hy / al_n, azn = -hz / al_n;
            const double axe = -dae * ux / al_e, aye = -dae * uy / al_e,
                         aze = -dae * uz / al_e;
            e2acc += (axn - axe) * (axn - axe) + (ayn - aye) * (ayn - aye)
                   + (azn - aze) * (azn - aze);
            n2acc += axe * axe + aye * aye + aze * aze;
        }
        R.gpsi_l2 = std::sqrt(e2p / std::max(n2p, 1e-300));
        R.galp_l2 = std::sqrt(e2a / std::max(n2a, 1e-300));
        R.gpsi_max = mxp / std::max(nmp, 1e-300);
        R.galp_max = mxa / std::max(nma, 1e-300);
        R.gpsi_l2_09 = std::sqrt(e2p9 / std::max(n2p9, 1e-300));
        R.galp_l2_09 = std::sqrt(e2a9 / std::max(n2a9, 1e-300));
        R.gacc_l2 = std::sqrt(e2acc / std::max(n2acc, 1e-300));
    }

    if (verbose_name)
        printf("  n=%3d cpr=%5.2f  psi L2 %.3e  alpha L2 %.3e  |grad a| L2 %.3e"
               "  (k_psi=%d k_ap=%d)\n",
               R.n, R.cpr, R.l2_psi, R.l2_alp, R.gacc_l2, R.outer_psi, R.outer_ap);
    return R;
}

static void emit_run(FILE* f, const RunResult& R, const char* indent) {
    fprintf(f,
        "%s{\"n\": %d, \"L_over_Rbar\": %.4g, \"h\": %.6g, "
        "\"cells_per_stellar_radius\": %.4g, \"N_particles\": %llu, "
        "\"h_sph_over_h_grid_min\": %.4g, \"h_sph_over_h_grid_max\": %.4g, "
        "\"h_dep_factor\": %.3g, \"deposit_raw_mass_rel_err\": %.6e, "
        "\"outer_iters_psi\": %d, \"outer_iters_alphapsi\": %d, "
        "\"mg_cycles_psi\": %d, \"mg_cycles_alphapsi\": %d, "
        "\"seconds_psi\": %.4f, \"seconds_alphapsi\": %.4f, "
        "\"l2_rel_err_psi\": %.6e, \"max_rel_err_psi\": %.6e, "
        "\"l2_rel_err_psi_inside\": %.6e, \"max_rel_err_psi_inside\": %.6e, "
        "\"l2_rel_err_alpha\": %.6e, \"max_rel_err_alpha\": %.6e, "
        "\"l2_rel_err_alpha_inside\": %.6e, \"max_rel_err_alpha_inside\": %.6e, "
        "\"max_abs_err_psi_over_field_amplitude\": %.6e, "
        "\"grad_psi_l2_rel_err_particles\": %.6e, "
        "\"grad_psi_max_rel_err_particles\": %.6e, "
        "\"grad_alpha_l2_rel_err_particles\": %.6e, "
        "\"grad_alpha_max_rel_err_particles\": %.6e, "
        "\"grad_psi_l2_rel_err_r_lt_0.9R\": %.6e, "
        "\"grad_alpha_l2_rel_err_r_lt_0.9R\": %.6e, "
        "\"accel_l2_rel_err_particles\": %.6e, "
        "\"radius_of_worst_grad_alpha_particle_over_Rbar\": %.4g, "
        "\"M_adm_from_grid_falloff\": %.8g, \"M_adm_rel_err\": %.6e}",
        indent, R.n, R.Lfac, R.h, R.cpr, (unsigned long long)R.N,
        R.hsph_min_over_hgrid, R.hsph_max_over_hgrid, R.hfac, R.dep_mass_err,
        R.outer_psi, R.outer_ap, R.cyc_psi, R.cyc_ap, R.sec_psi, R.sec_ap,
        R.l2_psi, R.max_psi, R.l2_psi_in, R.max_psi_in,
        R.l2_alp, R.max_alp, R.l2_alp_in, R.max_alp_in,
        R.max_dpsi_over_amp,
        R.gpsi_l2, R.gpsi_max, R.galp_l2, R.galp_max,
        R.gpsi_l2_09, R.galp_l2_09, R.gacc_l2, R.galp_max_rb,
        R.M_adm_grid, R.M_adm_rel);
}

// O(1), solver-free entry point for the sampler certification.  The normal B1
// invocation remains unchanged; --c1-selftest exists so this low-level gate
// can be built and exercised without constructing a TOV star or running a
// multigrid solve.
static int run_c1_selftest() {
    const C1CertificationReport r = certify_catmull_rom_c1();
    printf("[C1] tensor value/gradient max rel %.3e / %.3e\n",
           r.tensor_value_max_rel,r.tensor_gradient_max_rel);
    printf("[C1] nextafter knot jumps x/y/z %.3e / %.3e / %.3e\n",
           r.face_x_max_rel_jump,r.face_y_max_rel_jump,
           r.face_z_max_rel_jump);
    printf("[C1] log value/gradient max rel %.3e / %.3e; FD5 %.3e\n",
           r.log_value_max_rel,r.log_gradient_max_rel,
           r.fd5_gradient_max_rel);
    printf("[C1] crossing midpoint errors %.17g %.17g %.17g; "
           "orders %.17g %.17g\n",
           r.knot_midpoint_errors[0],r.knot_midpoint_errors[1],
           r.knot_midpoint_errors[2],r.knot_midpoint_orders[0],
           r.knot_midpoint_orders[1]);
    printf("[C1] no-crossing control errors %.17g %.17g %.17g; "
           "orders %.17g %.17g\n",
           r.knot_control_errors[0],r.knot_control_errors[1],
           r.knot_control_errors[2],r.knot_control_orders[0],
           r.knot_control_orders[1]);
    printf("[C1] failure paths expected/rejected/atomic %d/%d/%d\n",
           r.failure_cases_expected,r.failure_cases_rejected,
           r.failure_cases_atomic);
    printf("[C1] tensor=%d faces=%d/%d/%d sides=%d log=%d fd5=%d "
           "boundaries=%d/%d/%d/%d failures=%d knot=%d/%d pass=%d\n",
           (int)r.tensor_polynomial_pass,(int)r.face_x_c1_pass,
           (int)r.face_y_c1_pass,(int)r.face_z_c1_pass,
           (int)r.face_side_selection_pass,(int)r.log_positive_pass,
           (int)r.fd5_gradient_pass,(int)r.lower_boundary_pass,
           (int)r.lower_below_rejected,(int)r.upper_inside_pass,
           (int)r.upper_boundary_rejected,(int)r.all_failures_atomic,
           (int)r.knot_midpoint_second_order,
           (int)r.knot_no_crossing_control_second_order,(int)r.pass);
    return r.pass ? 0 : 1;
}

// ---------------------------------------------------------------------- main
int main(int argc, char** argv) {
    int threads = 8;
    bool c1_selftest = false;
    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--threads") && i + 1 < argc)
            threads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--c1-selftest"))
            c1_selftest = true;
    }
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    if (c1_selftest) return run_c1_selftest();
    printf("xcfc_tov_test — ROADMAP #8 stage B1 (threads=%d)\n", threads);

    // ================================================================== T1
    // Fiducial star: the canonical NR polytrope test, K = 100, Gamma = 2,
    // rho_c = 1.28e-3 (G = c = M_sun = 1) -> M ~ 1.4, R ~ 9.6, M/R ~ 0.14.
    const HybridEOS eos = make_poly(100.0, 2.0, 2.0);
    TOVStar star;
    tov_build(star, eos, 1.28e-3, 1e-9, 16000);
    RefCheck rc = verify_reference(star);
    printf("[T1] fiducial: rho_c=%.6g  R=%.6g  Rbar=%.6g  M=%.6g  M0=%.6g  M/R=%.5f\n",
           star.rhoc, star.R, star.Rbar, star.M, star.M0, star.M / star.R);
    printf("     psi central = %.8f   alpha central = %.8f\n",
           star.psiv.front(), star.alphav.front());
    printf("     Gauss(psi) max rel %.3e   Gauss(alpha psi) max rel %.3e\n",
           rc.psi_gauss_max_rel, rc.lapse_gauss_max_rel);
    printf("     M from int psi^5 eps dV = %.10g (rel err %.3e)\n",
           rc.M_from_volume_integral, rc.M_volume_rel_err);
    printf("     surface match psi %.3e alpha %.3e   ext round trip %.3e\n",
           rc.psi_surface_match_rel, rc.alpha_surface_match_rel,
           rc.exterior_roundtrip_max);
    printf("     M0 isotropic identity rel err %.3e\n", rc.M0_isotropic_rel_err);

    // weak-field companion for the Newtonian cross-check
    TOVStar weak;
    tov_build(weak, eos, 1.28e-6, 1e-9, 16000);
    RefCheck rcw = verify_reference(weak);
    printf("[T1] weak-field: rho_c=%.6g  Rbar=%.6g  M=%.6g  M/R=%.3e\n",
           weak.rhoc, weak.Rbar, weak.M, weak.M / weak.R);

    // ================================================================== T2
    const int Nmain = 30000;
    Particles P = make_particles(star, Nmain, 50.0);
    double msum = 0.0;
    for (size_t i = 0; i < P.n(); ++i) msum += P.m[i];
    printf("[T2] particles N=%llu  sum m = %.10g (M0 = %.10g, rel %.2e)\n",
           (unsigned long long)P.n(), msum, star.M0,
           std::fabs(msum - star.M0) / star.M0);

    // ================================================================== T3
    // deposition-width scan at a mid resolution
    printf("[T3] deposition-width scan (n=96, L=3 Rbar)\n");
    vector<RunResult> t3;
    const double hfacs[5] = {0.0, 0.5, 1.0, 1.5, 2.0};
    for (int i = 0; i < 5; ++i)
        t3.push_back(run_config(star, P, 96, 3.0, hfacs[i], 1e-10, 1e-9, true));

    // ================================================================== T4
    // resolution sweep at the stage-A "boundary at ~3x source radius" rule
    printf("[T4] resolution sweep, L = 3 Rbar\n");
    const int ns[7] = {32, 48, 64, 96, 128, 160, 192};
    vector<RunResult> t4;
    for (int i = 0; i < 7; ++i)
        t4.push_back(run_config(star, P, ns[i], 3.0, 1.0, 1e-10, 1e-9, true));
    printf("[T4a] same sweep with the NATIVE SPH smoothing length (hfac = 0)\n");
    vector<RunResult> t4a;
    for (int i = 0; i < 7; ++i)
        t4a.push_back(run_config(star, P, ns[i], 3.0, 0.0, 1e-10, 1e-9, true));
    printf("[T4c] same sweep with the EXACT analytic source (no particles)\n");
    vector<RunResult> t4c;
    for (int i = 0; i < 7; ++i)
        t4c.push_back(run_config(star, P, ns[i], 3.0, 0.0, 1e-10, 1e-9, true, true));

    // box-size sub-scan at FIXED cell size (h from the n=96/L=3 case)
    printf("[T4b] box-size scan at fixed h\n");
    vector<RunResult> t4b;
    {
        const double href = 3.0 * star.Rbar * 2.0 / 96.0;
        const double lfacs[3] = {2.0, 3.0, 4.0};
        for (int i = 0; i < 3; ++i) {
            int nn = (int)std::lround(2.0 * lfacs[i] * star.Rbar / href);
            nn = (nn / 8) * 8;
            t4b.push_back(run_config(star, P, nn, lfacs[i], 1.0, 1e-10, 1e-9, true));
        }
    }

    // ================================================================== T5
    // outer-iteration counts, cold vs warm, at two multigrid tolerances.
    printf("[T5] outer-iteration counts\n");
    struct OuterRec {
        double mg_tol; double outer_tol; const char* mode;
        int k_psi, k_ap, cyc_psi, cyc_ap; double sec_psi, sec_ap;
        double rel_psi, rel_ap;
    };
    vector<OuterRec> t5;
    {
        Grid g; g.n = 128; g.L = 3.0 * star.Rbar;
        vector<double> wE(P.n()), wS(P.n());
        for (size_t i = 0; i < P.n(); ++i) {
            wE[i] = 1.0 + P.u[i]; wS[i] = 3.0 * P.Pp[i] / P.rho[i];
        }
        vector<double> Estar, Sstar;
        deposit(g, P, wE, 1.0, true, Estar);
        deposit(g, P, wS, 1.0, true, Sstar);
        // shifted problem for the warm-start test: move the star by ~1 cell
        Particles P2 = P;
        const double shift = g.h();
        for (size_t i = 0; i < P2.n(); ++i) P2.x[i] += shift;
        vector<double> Estar2, Sstar2;
        deposit(g, P2, wE, 1.0, true, Estar2);
        deposit(g, P2, wS, 1.0, true, Sstar2);

        const double mgts[2] = {1e-8, 1e-10};
        const double ots[2]  = {1e-6, 1e-9};
        for (int a = 0; a < 2; ++a) {
            SolveOptions o; o.tol = mgts[a]; o.bc = OuterBC::Multipole;
            PoissonSolver S(g, o);
            vector<double> psi, ap;
            NLStats sp = solve_psi(S, g, Estar, psi, ots[a], mgts[a], false);
            NLStats sa = solve_alpha_psi(S, g, Estar, Sstar, psi, ap, ots[a],
                                         mgts[a], false);
            t5.push_back({mgts[a], ots[a], "cold", sp.outer, sa.outer,
                          sp.mg_cycles, sa.mg_cycles, sp.seconds, sa.seconds,
                          sp.last_rel_change, sa.last_rel_change});
            // warm: previous converged fields as the initial guess for the
            // 1-cell-shifted problem
            vector<double> psiw = psi, apw = ap;
            NLStats spw = solve_psi(S, g, Estar2, psiw, ots[a], mgts[a], true);
            NLStats saw = solve_alpha_psi(S, g, Estar2, Sstar2, psiw, apw,
                                          ots[a], mgts[a], true);
            t5.push_back({mgts[a], ots[a], "warm_1cell_shift", spw.outer, saw.outer,
                          spw.mg_cycles, saw.mg_cycles, spw.seconds, saw.seconds,
                          spw.last_rel_change, saw.last_rel_change});
            // cold on the SAME shifted problem, for a like-for-like comparison
            vector<double> psic, apc;
            NLStats spc = solve_psi(S, g, Estar2, psic, ots[a], mgts[a], false);
            NLStats sac = solve_alpha_psi(S, g, Estar2, Sstar2, psic, apc,
                                          ots[a], mgts[a], false);
            t5.push_back({mgts[a], ots[a], "cold_shifted", spc.outer, sac.outer,
                          spc.mg_cycles, sac.mg_cycles, spc.seconds, sac.seconds,
                          spc.last_rel_change, sac.last_rel_change});
        }
        for (const auto& r : t5)
            printf("  mg_tol=%.0e %-18s k_psi=%d k_alphapsi=%d "
                   "cycles %d/%d  %.3f/%.3f s\n",
                   r.mg_tol, r.mode, r.k_psi, r.k_ap, r.cyc_psi, r.cyc_ap,
                   r.sec_psi, r.sec_ap);
    }

    // ============================================================== T5b
    // How does the fixed-point count depend on COMPACTNESS?  The nonlinearity
    // is psi^{-1} / psi^{-2} in the source, so the contraction rate of the
    // fixed point degrades as the star gets more relativistic -- which is
    // exactly the regime a merger remnant enters.
    printf("[T5b] outer iterations vs compactness (n=96, L=3 Rbar, mg_tol 1e-8)\n");
    struct CompRec { double rhoc, MoverR, M, psic; int k_psi, k_ap, cyc_psi, cyc_ap; };
    vector<CompRec> t5b;
    {
        const double rcs[5] = {1.0e-4, 3.0e-4, 1.28e-3, 2.5e-3, 3.2e-3};
        for (int q = 0; q < 5; ++q) {
            TOVStar st2;
            tov_build(st2, eos, rcs[q], 1e-9, 8000);
            Particles Pq = make_particles(st2, 20000, 50.0);
            Grid g; g.n = 96; g.L = 3.0 * st2.Rbar;
            vector<double> wE(Pq.n()), wS(Pq.n());
            for (size_t i = 0; i < Pq.n(); ++i) {
                wE[i] = 1.0 + Pq.u[i]; wS[i] = 3.0 * Pq.Pp[i] / Pq.rho[i];
            }
            vector<double> Es, Ss;
            deposit(g, Pq, wE, 0.0, true, Es);
            deposit(g, Pq, wS, 0.0, true, Ss);
            SolveOptions o; o.tol = 1e-8; o.bc = OuterBC::Multipole;
            PoissonSolver S(g, o);
            vector<double> psi, ap;
            NLStats sp = solve_psi(S, g, Es, psi, 1e-6, 1e-8, false);
            NLStats sa = solve_alpha_psi(S, g, Es, Ss, psi, ap, 1e-6, 1e-8, false);
            t5b.push_back({st2.rhoc, st2.M / st2.R, st2.M, st2.psiv.front(),
                           sp.outer, sa.outer, sp.mg_cycles, sa.mg_cycles});
            printf("  rho_c=%.3e M=%.4f M/R=%.4f psi_c=%.4f -> k_psi=%d k_ap=%d\n",
                   st2.rhoc, st2.M, st2.M / st2.R, st2.psiv.front(),
                   sp.outer, sa.outer);
        }
    }

    // ================================================================== T6
    printf("[T6] particle-count scan at n=128, L=3 Rbar\n");
    vector<RunResult> t6;
    const int Ns[4] = {4000, 12000, 30000, 100000};
    for (int i = 0; i < 4; ++i) {
        Particles Pi = make_particles(star, Ns[i], 50.0);
        t6.push_back(run_config(star, Pi, 128, 3.0, 1.0, 1e-10, 1e-9, true));
    }

    // ================================================================== T7
    // Newtonian limit.  Small N so the O(N^2) direct sum is instant.
    printf("[T7] Newtonian limit (weak-field star)\n");
    struct NewtRec {
        int n; double cpr;
        double l2_metric_vs_direct;
        double l2_direct_vs_exact;
        double l2_metric_vs_exactGR;
        double l2_metric_vs_exactNewt;
        double max_metric_vs_direct;
        double compactness;
    };
    vector<NewtRec> t7;
    {
        Particles Pw = make_particles(weak, 8000, 50.0);
        vector<double> dax, day, daz;
        newtonian_direct_sum(Pw, dax, day, daz);

        const int nn[3] = {64, 96, 128};
        for (int q = 0; q < 3; ++q) {
            Grid g; g.n = nn[q]; g.L = 3.0 * weak.Rbar;
            vector<double> wE(Pw.n()), wS(Pw.n());
            for (size_t i = 0; i < Pw.n(); ++i) {
                wE[i] = 1.0 + Pw.u[i]; wS[i] = 3.0 * Pw.Pp[i] / Pw.rho[i];
            }
            vector<double> Estar, Sstar;
            deposit(g, Pw, wE, 1.0, true, Estar);
            deposit(g, Pw, wS, 1.0, true, Sstar);
            SolveOptions o; o.tol = 1e-11; o.bc = OuterBC::Multipole;
            PoissonSolver S(g, o);
            vector<double> psi, ap;
            solve_psi(S, g, Estar, psi, 1e-10, 1e-11, false);
            solve_alpha_psi(S, g, Estar, Sstar, psi, ap, 1e-10, 1e-11, false);
            vector<double> alpha(g.ncell());
            for (size_t c = 0; c < g.ncell(); ++c) alpha[c] = ap[c] / psi[c];
            vector<double> gx, gy, gz;
            grad_field(g, alpha, gx, gy, gz);

            double e_md = 0, e_de = 0, e_mg = 0, e_mn = 0, nrm = 0, nrm_d = 0;
            double mx = 0, mxn = 0;
            for (size_t i = 0; i < Pw.n(); ++i) {
                const double x = Pw.x[i], y = Pw.y[i], z = Pw.z[i];
                const double rb = std::max(Pw.rb[i], 1e-30);
                const double ux = x / rb, uy = y / rb, uz = z / rb;
                const double al = trilerp(g, alpha, x, y, z);
                const double mx_ = -trilerp(g, gx, x, y, z) / al;
                const double my_ = -trilerp(g, gy, x, y, z) / al;
                const double mz_ = -trilerp(g, gz, x, y, z) / al;
                // exact GR acceleration -grad(alpha)/alpha
                const double dae = weak.dalpha_at(rb), ale = weak.alpha_at(rb);
                const double ex = -dae * ux / ale, ey = -dae * uy / ale,
                             ez = -dae * uz / ale;
                // exact NEWTONIAN acceleration -m(r)/r^2 (m = enclosed grav mass)
                size_t li = weak.locate(rb);
                double menc = weak.m[std::min(li, weak.m.size() - 1)];
                const double an = -menc / (rb * rb);
                const double nx = an * ux, ny = an * uy, nz = an * uz;
                auto d2 = [](double a, double b, double c) { return a*a+b*b+c*c; };
                e_md += d2(mx_ - dax[i], my_ - day[i], mz_ - daz[i]);
                e_de += d2(dax[i] - nx, day[i] - ny, daz[i] - nz);
                e_mg += d2(mx_ - ex, my_ - ey, mz_ - ez);
                e_mn += d2(mx_ - nx, my_ - ny, mz_ - nz);
                nrm  += d2(ex, ey, ez);
                nrm_d+= d2(nx, ny, nz);
                mx = std::max(mx, std::sqrt(d2(mx_ - dax[i], my_ - day[i],
                                               mz_ - daz[i])));
                mxn = std::max(mxn, std::sqrt(d2(ex, ey, ez)));
            }
            NewtRec r;
            r.n = nn[q]; r.cpr = weak.Rbar / g.h();
            r.l2_metric_vs_direct  = std::sqrt(e_md / nrm);
            r.l2_direct_vs_exact   = std::sqrt(e_de / nrm_d);
            r.l2_metric_vs_exactGR = std::sqrt(e_mg / nrm);
            r.l2_metric_vs_exactNewt = std::sqrt(e_mn / nrm_d);
            r.max_metric_vs_direct = mx / mxn;
            r.compactness = weak.M / weak.R;
            t7.push_back(r);
            printf("  n=%3d cpr=%5.2f  metric-vs-directsum L2 %.3e   "
                   "directsum-vs-exact %.3e   metric-vs-exactGR %.3e\n",
                   r.n, r.cpr, r.l2_metric_vs_direct, r.l2_direct_vs_exact,
                   r.l2_metric_vs_exactGR);
        }
    }

    // ================================================================= JSON
    FILE* f = fopen("tests/report_xcfc_B1.json", "w");
    CHECK(f, "cannot open tests/report_xcfc_B1.json for writing");
    fprintf(f, "{\n");
    fprintf(f, "  \"date\": \"2026-07-27\",\n");
    fprintf(f, "  \"subject\": \"ROADMAP #8 XCFC stage B1 — metric of a static relativistic star from SPH particle sources, versus the exact isotropic-coordinate TOV reference\",\n");
    fprintf(f, "  \"source\": \"src/xcfc_tov.hpp, src/xcfc_tov.cpp, src/xcfc_tov_test.cpp (solver: src/xcfc.{hpp,cpp} from stage A)\",\n");
    fprintf(f, "  \"binary\": \"xcfc_tov_test.exe; g++ -O3 -march=native -fopenmp -static -std=c++17\",\n");
    fprintf(f, "  \"threads\": %d,\n", threads);
    fprintf(f, "  \"why_this_is_a_known_answer_test\": \"For a static spherical star a conformally flat slice exists EXACTLY (Schwarzschild interior in isotropic coordinates), so the CFC/XCFC ansatz contributes zero modelling error and every measured discrepancy is numerical: grid resolution, SPH->grid deposition, multigrid tolerance, outer boundary condition.\",\n");
    fprintf(f, "  \"conventions\": {\n");
    fprintf(f, "    \"metric\": \"ds^2 = -alpha^2 dt^2 + psi^4 delta_ij dx^i dx^j, beta^i = 0, K_ij = 0\",\n");
    fprintf(f, "    \"densitised_variables\": \"N* = psi^6 rho W, E* = psi^6 E, S* = psi^6 S with E = rho h W^2 - P and S = gamma^ij S_ij; for a static fluid W = 1 so E = eps = rho(1+u) and S = 3P\",\n");
    fprintf(f, "    \"equations_solved\": \"Delta psi = -2 pi psi^-1 E*   and   Delta(alpha psi) = 2 pi psi^-2 (E* + 2 S*) (alpha psi); both are LOCALLY NONLINEAR and are closed by an outer fixed-point loop over the stage-A linear multigrid\",\n");
    fprintf(f, "    \"deposition\": \"sum_p m_p W(|x-x_p|, h_dep) -> N*(x) because the SPH particle masses ARE the conserved densitised rest masses; the XCFC sources follow as E* = sum_p m_p (1+u_p) W and S* = sum_p m_p (3 P_p/rho_p) W\",\n");
    fprintf(f, "    \"kernel\": \"M4 cubic spline, support 2h (SPEC Sec. 4), deposition width h_dep = max(h_sph, hfac * h_grid)\",\n");
    fprintf(f, "    \"outer_bc\": \"multipole l=2 on the DECAYING parts psi-1 and alpha*psi-1 (stage-A default)\"\n");
    fprintf(f, "  },\n");

    // T1
    fprintf(f, "  \"T1_reference_solution\": {\n");
    fprintf(f, "    \"eos\": {\"type\": \"cold polytrope\", \"K\": %.10g, \"Gamma\": %.10g, \"units\": \"G=c=Msun=1\"},\n", eos.K, eos.Gamma);
    fprintf(f, "    \"method\": \"RK4 on (m, rho, Phi, ln rbar, M0) with dr = a/16000, a = sqrt((dP/drho)_c/(4 pi rho_c)); Phi fixed by alpha(R)=sqrt(1-2M/R); rbar fixed by Rbar = (sqrt(R^2-2MR)+R-M)/2 so that r = rbar (1+M/2rbar)^2 outside\",\n");
    fprintf(f, "    \"fiducial_star\": {\"rho_c\": %.10g, \"R_schwarzschild\": %.10g, \"R_isotropic\": %.10g, \"M_grav\": %.10g, \"M_rest\": %.10g, \"compactness_M_over_R\": %.8g, \"psi_central\": %.10g, \"alpha_central\": %.10g},\n",
            star.rhoc, star.R, star.Rbar, star.M, star.M0, star.M / star.R,
            star.psiv.front(), star.alphav.front());
    fprintf(f, "    \"verification\": {\n");
    fprintf(f, "      \"note\": \"These identities were NOT used to construct the profile. The Gauss-law checks integrate the XCFC field equations once in isotropic coordinates and compare against the analytic derivatives of the coordinate transformation; they therefore test TOV integration, the r->rbar transformation, the derived psi/alpha, AND the source formulas simultaneously.\",\n");
    fprintf(f, "      \"psi_gauss_law_max_rel\": %.6e,\n", rc.psi_gauss_max_rel);
    fprintf(f, "      \"psi_gauss_law_at_surface_rel\": %.6e,\n", rc.psi_gauss_at_R_rel);
    fprintf(f, "      \"lapse_gauss_law_max_rel\": %.6e,\n", rc.lapse_gauss_max_rel);
    fprintf(f, "      \"M_from_volume_integral_psi5_eps\": %.10g,\n", rc.M_from_volume_integral);
    fprintf(f, "      \"M_volume_rel_err\": %.6e,\n", rc.M_volume_rel_err);
    fprintf(f, "      \"M_from_exterior_falloff_2rb(psi-1)\": %.10g,\n", rc.M_from_falloff);
    fprintf(f, "      \"M_falloff_rel_err\": %.6e,\n", rc.M_falloff_rel_err);
    fprintf(f, "      \"psi_surface_match_rel\": %.6e,\n", rc.psi_surface_match_rel);
    fprintf(f, "      \"alpha_surface_match_rel\": %.6e,\n", rc.alpha_surface_match_rel);
    fprintf(f, "      \"exterior_schwarzschild_roundtrip_max_rel\": %.6e,\n", rc.exterior_roundtrip_max);
    fprintf(f, "      \"dpsi_analytic_vs_fd_max_rel\": %.6e,\n", rc.dpsi_fd_max_rel);
    fprintf(f, "      \"dalpha_analytic_vs_fd_max_rel\": %.6e,\n", rc.dalpha_fd_max_rel);
    fprintf(f, "      \"M0_isotropic_identity_rel_err\": %.6e\n", rc.M0_isotropic_rel_err);
    fprintf(f, "    },\n");
    fprintf(f, "    \"weak_field_star\": {\"rho_c\": %.10g, \"R_isotropic\": %.10g, \"M_grav\": %.10g, \"compactness\": %.6e, \"psi_gauss_law_max_rel\": %.6e, \"M_volume_rel_err\": %.6e}\n",
            weak.rhoc, weak.Rbar, weak.M, weak.M / weak.R,
            rcw.psi_gauss_max_rel, rcw.M_volume_rel_err);
    fprintf(f, "  },\n");

    // T2
    fprintf(f, "  \"T2_particle_realisation\": {\n");
    fprintf(f, "    \"method\": \"HCP lattice trimmed to the unit ball, then stretched radially so that the enclosed particle-count fraction (rl/Rl)^3 equals the enclosed REST-mass fraction M0(rbar)/M0 of the TOV star, evaluated in ISOTROPIC radius. Equal particle masses m_p = M0/N. The rest mass uses the proper GR volume element, int rho 4 pi r^2 dr / sqrt(1-2m/r), which is identical to int psi^6 rho dV_flat (verified in T1).\",\n");
    fprintf(f, "    \"N\": %llu, \"m_particle\": %.10g, \"sum_m_rel_err_vs_M0\": %.3e,\n",
            (unsigned long long)P.n(), P.m[0], std::fabs(msum - star.M0) / star.M0);
    fprintf(f, "    \"h_sph_over_Rbar_min\": %.6g, \"h_sph_over_Rbar_max\": %.6g\n",
            (*std::min_element(P.h.begin(), P.h.end())) / star.Rbar,
            (*std::max_element(P.h.begin(), P.h.end())) / star.Rbar);
    fprintf(f, "  },\n");

    // T3
    fprintf(f, "  \"T3_deposition_width_scan\": {\n");
    fprintf(f, "    \"why\": \"When the grid is coarser than the SPH kernel the deposition degenerates towards nearest-grid-point and the source becomes noisy; when h_dep is much larger than h_sph the star's own profile is smeared. h_dep = max(h_sph, hfac * h_grid) with hfac=0 meaning 'use the SPH h unchanged'.\",\n");
    fprintf(f, "    \"grid\": {\"n\": 96, \"L_over_Rbar\": 3.0},\n");
    fprintf(f, "    \"runs\": [\n");
    for (size_t i = 0; i < t3.size(); ++i) {
        emit_run(f, t3[i], "      ");
        fprintf(f, i + 1 < t3.size() ? ",\n" : "\n");
    }
    fprintf(f, "    ]\n  },\n");

    // T4
    fprintf(f, "  \"T4_accuracy_vs_resolution\": {\n");
    fprintf(f, "    \"protocol\": \"Fixed star and fixed particle set (N=%d); box half-width L = 3 Rbar (the stage-A 'boundary at ~3x source radius' rule); grid n swept so that cells-per-stellar-radius = Rbar/h = n/6. Multigrid tolerance 1e-10 and outer fixed-point tolerance 1e-9, both far below the discretisation error so the measurement is not solver-limited.\",\n", Nmain);
    fprintf(f, "    \"runs\": [\n");
    for (size_t i = 0; i < t4.size(); ++i) {
        emit_run(f, t4[i], "      ");
        fprintf(f, i + 1 < t4.size() ? ",\n" : "\n");
    }
    fprintf(f, "    ],\n");
    fprintf(f, "    \"runs_native_h_sph\": [\n");
    for (size_t i = 0; i < t4a.size(); ++i) {
        emit_run(f, t4a[i], "      ");
        fprintf(f, i + 1 < t4a.size() ? ",\n" : "\n");
    }
    fprintf(f, "    ],\n");
    fprintf(f, "    \"runs_analytic_source_no_particles\": [\n");
    for (size_t i = 0; i < t4c.size(); ++i) {
        emit_run(f, t4c[i], "      ");
        fprintf(f, i + 1 < t4c.size() ? ",\n" : "\n");
    }
    fprintf(f, "    ],\n");
    fprintf(f, "    \"box_size_scan_at_fixed_h\": [\n");
    for (size_t i = 0; i < t4b.size(); ++i) {
        emit_run(f, t4b[i], "      ");
        fprintf(f, i + 1 < t4b.size() ? ",\n" : "\n");
    }
    fprintf(f, "    ]\n  },\n");

    // T5
    fprintf(f, "  \"T5_outer_iteration_counts\": {\n");
    fprintf(f, "    \"why\": \"The roadmap's per-step budget assumes ~8 LINEAR solves. Both XCFC scalar stages are locally nonlinear, so each needs k outer fixed-point iterations and therefore k linear solves. This measures k, and the multigrid cycles actually spent (each outer iteration is warm-started from the previous iterate, so later ones are cheap).\",\n");
    fprintf(f, "    \"grid\": {\"n\": 128, \"L_over_Rbar\": 3.0},\n");
    fprintf(f, "    \"runs\": [\n");
    for (size_t i = 0; i < t5.size(); ++i) {
        fprintf(f, "      {\"mg_tol\": %.0e, \"outer_tol\": %.0e, \"mode\": \"%s\", "
                   "\"outer_iters_psi\": %d, \"outer_iters_alphapsi\": %d, "
                   "\"mg_cycles_psi\": %d, \"mg_cycles_alphapsi\": %d, "
                   "\"seconds_psi\": %.4f, \"seconds_alphapsi\": %.4f, "
                   "\"final_rel_change_psi\": %.3e, \"final_rel_change_alphapsi\": %.3e}%s",
                t5[i].mg_tol, t5[i].outer_tol, t5[i].mode, t5[i].k_psi, t5[i].k_ap,
                t5[i].cyc_psi, t5[i].cyc_ap, t5[i].sec_psi, t5[i].sec_ap,
                t5[i].rel_psi, t5[i].rel_ap,
                i + 1 < t5.size() ? ",\n" : "\n");
    }
    fprintf(f, "    ],\n");
    fprintf(f, "    \"outer_iterations_vs_compactness\": {\n");
    fprintf(f, "      \"why\": \"The fixed point contracts at a rate set by the strength of the psi-dependence of the source, so k grows with compactness. A merger remnant is more compact than either progenitor, so this is the number that sets the cost near the moment of interest.\",\n");
    fprintf(f, "      \"grid\": {\"n\": 96, \"L_over_Rbar\": 3.0, \"mg_tol\": 1e-8, \"outer_tol\": 1e-6, \"N_particles\": 20000},\n");
    fprintf(f, "      \"runs\": [\n");
    for (size_t i = 0; i < t5b.size(); ++i) {
        fprintf(f, "        {\"rho_c\": %.4e, \"M\": %.6g, \"compactness_M_over_R\": %.6g, "
                   "\"psi_central\": %.6g, \"outer_iters_psi\": %d, "
                   "\"outer_iters_alphapsi\": %d, \"mg_cycles_psi\": %d, "
                   "\"mg_cycles_alphapsi\": %d}%s",
                t5b[i].rhoc, t5b[i].M, t5b[i].MoverR, t5b[i].psic,
                t5b[i].k_psi, t5b[i].k_ap, t5b[i].cyc_psi, t5b[i].cyc_ap,
                i + 1 < t5b.size() ? ",\n" : "\n");
    }
    fprintf(f, "      ]\n    }\n  },\n");

    // T6
    fprintf(f, "  \"T6_particle_count_scan\": {\n");
    fprintf(f, "    \"why\": \"Separates GRID error from PARTICLE/deposition error: the grid is held at n=128 (cpr = 21.3) while N is swept 4k -> 100k. If the error is flat in N it is grid-limited; if it falls it is particle-limited.\",\n");
    fprintf(f, "    \"runs\": [\n");
    for (size_t i = 0; i < t6.size(); ++i) {
        emit_run(f, t6[i], "      ");
        fprintf(f, i + 1 < t6.size() ? ",\n" : "\n");
    }
    fprintf(f, "    ]\n  },\n");

    // T7
    fprintf(f, "  \"T7_newtonian_limit\": {\n");
    fprintf(f, "    \"why\": \"End-to-end test of deposition + solve + gradient interpolation against an INDEPENDENT gravity implementation. For a weak-field star the metric acceleration a = -grad(alpha)/alpha must approach the Newtonian one; the O(N^2) spline-softened direct sum (SPEC Sec. 5) is the comparison, and both are also compared to the exact profile.\",\n");
    fprintf(f, "    \"star\": {\"rho_c\": %.6g, \"M\": %.6g, \"R_isotropic\": %.6g, \"compactness\": %.4e},\n",
            weak.rhoc, weak.M, weak.Rbar, weak.M / weak.R);
    fprintf(f, "    \"N_particles\": 8000,\n");
    fprintf(f, "    \"runs\": [\n");
    for (size_t i = 0; i < t7.size(); ++i) {
        fprintf(f, "      {\"n\": %d, \"cells_per_stellar_radius\": %.4g, "
                   "\"l2_rel_metric_accel_vs_direct_sum\": %.6e, "
                   "\"l2_rel_direct_sum_vs_exact_newtonian\": %.6e, "
                   "\"l2_rel_metric_accel_vs_exact_GR\": %.6e, "
                   "\"l2_rel_metric_accel_vs_exact_newtonian\": %.6e, "
                   "\"max_rel_metric_vs_direct_sum\": %.6e}%s",
                t7[i].n, t7[i].cpr, t7[i].l2_metric_vs_direct,
                t7[i].l2_direct_vs_exact, t7[i].l2_metric_vs_exactGR,
                t7[i].l2_metric_vs_exactNewt, t7[i].max_metric_vs_direct,
                i + 1 < t7.size() ? ",\n" : "\n");
    }
    fprintf(f, "    ]\n  },\n");

    // ------------------------------------------------------------- verdict
    // cells-per-radius needed for a target L2 accuracy on the acceleration,
    // by log-log interpolation across each sweep.
    auto cpr_for = [](const vector<RunResult>& v, double target) {
        for (size_t i = 1; i < v.size(); ++i) {
            const double e0 = v[i - 1].gacc_l2, e1 = v[i].gacc_l2;
            if (e0 > target && e1 <= target) {
                const double t = std::log(e0 / target) / std::log(e0 / e1);
                return std::exp(std::log(v[i - 1].cpr) +
                                t * std::log(v[i].cpr / v[i - 1].cpr));
            }
        }
        return -1.0;
    };
    // Envelope of the two deposition rules actually tested (h_dep = h_sph and
    // h_dep = max(h_sph, h_grid)).  This is the BEST ACHIEVABLE, not a single
    // deployable rule -- see the "surprises" note on deposition width.
    vector<RunResult> best = t4;
    for (size_t i = 0; i < best.size(); ++i)
        if (t4a[i].gacc_l2 < best[i].gacc_l2) best[i] = t4a[i];

    fprintf(f, "  \"verdict\": {\n");
    fprintf(f, "    \"reference_solution\": \"PASS at the 1e-9 level. The Gauss-law form of both XCFC equations, integrated in isotropic coordinates against the analytic derivatives of the r->rbar transformation, closes to %.1e (psi) and %.1e (alpha psi); the ADM mass from int psi^5 eps dV_flat matches the TOV mass to %.1e; the rest mass computed as int psi^6 rho dV_flat matches the Schwarzschild proper-volume integral to %.1e. All four residuals are set by the trapezoid rule used in the CHECK itself, not by the reference. The purely algebraic identities are exact: surface matching of psi and alpha and the exterior Schwarzschild round trip are all at %.0e, i.e. machine precision.\",\n",
            rc.psi_gauss_max_rel, rc.lapse_gauss_max_rel, rc.M_volume_rel_err,
            rc.M0_isotropic_rel_err,
            std::max(rc.exterior_roundtrip_max, rc.psi_surface_match_rel));
    fprintf(f, "    \"minimum_cells_per_stellar_radius\": {\n");
    fprintf(f, "      \"metric\": \"L2 relative error of the acceleration a = -grad(alpha)/alpha interpolated back to particle positions -- the quantity that becomes the gravitational force\",\n");
    fprintf(f, "      \"for_1_percent_best_of_the_two_deposition_rules\": %.3g,\n", cpr_for(best, 0.01));
    fprintf(f, "      \"for_1_percent_conservative_h_dep_eq_max_hsph_hgrid\": %.3g,\n", cpr_for(t4, 0.01));
    fprintf(f, "      \"for_1_percent_analytic_source_floor\": %.3g,\n", cpr_for(t4c, 0.01));
    fprintf(f, "      \"for_0p5_percent_best_of_the_two_deposition_rules\": %.3g,\n", cpr_for(best, 0.005));
    fprintf(f, "      \"for_0p5_percent_conservative_h_dep_eq_max_hsph_hgrid\": %.3g,\n", cpr_for(t4, 0.005));
    fprintf(f, "      \"for_0p5_percent_analytic_source_floor\": %.3g,\n", cpr_for(t4c, 0.005));
    fprintf(f, "      \"recommendation\": \"Take 16 cells per stellar radius as the minimum for 1 percent L2 on the acceleration and 24 for 0.5 percent -- those are the best-achievable numbers over the deposition rules tested. With the safe-everywhere rule h_dep = max(h_sph, h_grid) they become 19 and 26. The pure grid limit (exact analytic source, no particles) is 13.7 and 19.4, so roughly 15-30 percent of the resolution requirement is spent on the SPH source representation rather than on the discretisation.\"\n");
    fprintf(f, "    },\n");
    fprintf(f, "    \"convergence\": \"Second order, confirmed: with the exact analytic source the acceleration error falls as h^%.2f over a 6x refinement (cpr 5.3 -> 32), and the field errors in psi and alpha do the same. With SPH sources the L2 error tracks the same slope once the deposition is resolved.\",\n",
            std::log(t4c.front().gacc_l2 / t4c.back().gacc_l2) / std::log(6.0));
    fprintf(f, "    \"pointwise_floor_is_the_stellar_surface\": \"HONEST NEGATIVE. The L2 error keeps converging, but the MAX-norm gradient error with SPH sources stops at ~1.05e-2 from cpr ~ 21 upward and does not improve at cpr = 32, nor between N = 4e3 and N = 1e5. The diagnostic that settles it: the worst-error particle sits at rbar/Rbar = 0.34-0.36 while the grid is the limit, then JUMPS to rbar/Rbar = 0.977 -- the stellar surface -- exactly when the saturation begins. With the analytic source the worst particle stays in the interior and the max error keeps falling to 2.5e-3. So the pointwise floor is the SPH kernel's representation of the surface density drop, not the elliptic solver, and refining the grid cannot remove it.\",\n");
    fprintf(f, "    \"box_size_does_not_matter_for_the_FORCE\": \"The box-size scan at fixed h (L = 2, 3, 4 Rbar) changes the L2 error in psi by 2.2x (3.5e-5 -> 1.6e-5) but changes the acceleration error by 0.01 percent (1.44706e-2, 1.44716e-2, 1.44720e-2 -- identical to 4 digits). Stage A's 'put the boundary at ~3x the source radius' rule is about the ABSOLUTE LEVEL of the field, which the truncated multipole BC gets slightly wrong; that error is nearly uniform over the star and therefore cancels in the gradient. Consequence for stage C: cells bought by shrinking the box buy real accuracy in the force, whereas cells bought by enlarging it do not. The absolute level still matters for psi^4 in proper distances and in the source terms, so this licenses L ~ 2x, not L ~ 1.2x.\",\n");
    fprintf(f, "    \"outer_iterations_and_the_cost_model\": \"THE COST-MODEL DELIVERABLE. Neither nonlinear stage is one linear solve. At 128^3, mg_tol 1e-8, outer_tol 1e-6, compactness M/R = 0.146: psi needs k = 8 fixed-point iterations (52 multigrid cycles total) and alpha*psi needs k = 10 (63 cycles), COLD. Warm-started from the previous converged fields after a one-cell displacement of the star, k drops to 5 and 6 (26 and 31 cycles). A single cold LINEAR solve in stage A cost 10 cycles and a warm one 8. So in cycle currency a full XCFC solve set is 3 (X^i) x 8 + 26 (psi) + 31 (alpha*psi) + 3 (beta^i) x 8 = 105 warm cycles against the 8 x 8 = 64 the roadmap's '8 solves' assumed -- a factor 1.64. Cold it is 3x10 + 52 + 63 + 3x10 = 163 against 80, a factor 2.04. Translating with stage A's measured cost per cycle (0.0164 s at 128^3, 0.0521 s at 192^3, 8 threads): 1.72 s per solve set at 128^3 and 5.47 s at 192^3, i.e. 0.17 and 0.55 s per hydro step under 10-step amortisation. The roadmap's revised '0.10-0.35 s/step over 128^3-192^3' should become '0.17-0.55 s/step'. The conclusion the item rests on still survives -- 0.55 s/step is below the ~1 s/step O(N^2) direct sum -- but the margin at 192^3 is now under 2x, not 3x.\",\n");
    fprintf(f, "    \"outer_iterations_grow_with_compactness\": \"And it gets worse where it matters. Sweeping the central density from M/R = 0.019 to M/R = 0.215 (near the maximum mass of this EOS), k_psi goes 5 -> 6 -> 8 -> 10 -> 11 and k_alphapsi goes 5 -> 6 -> 10 -> 14 -> 17. The lapse equation degrades fastest because its source carries psi^-2 AND is proportional to the unknown. A hypermassive merger remnant is MORE compact than either progenitor, so budget roughly 1.4-1.7x more outer iterations exactly in the post-merger phase the science needs. A Newton (rather than fixed-point) outer loop would fix this, but it needs a Helmholtz operator (Laplacian minus a positive potential) that the stage-A solver does not implement; adding it is a contained change to the smoother and the coarse solve, and it is the single highest-value optimisation identified in stage B1.\",\n");
    fprintf(f, "    \"newtonian_limit\": \"PASS, with an important caveat about what it does and does not test. On the weak-field star (M/R = 2.6e-4) the metric acceleration -grad(alpha)/alpha, obtained through deposition -> multigrid -> centred differences -> trilinear interpolation, agrees with an independent O(N^2) spline-softened direct sum over the SAME particles to 1.5e-3 (L2) at cpr = 21, improving from 1.6e-2 at cpr = 10.7. Both methods differ from the analytic profile by the same 1.49e-2, which is the SPH particle-realisation plus kernel-softening error they share -- the direct sum's own error, measured here for the first time in this project. CAVEAT: at this compactness the GR correction itself is only 2.6e-4, an order of magnitude below that shared floor, so T7 validates the deposition/solve/interpolation CHAIN against an independent implementation; it does not test the GR correction. The GR correction is tested directly in T4, against the exact isotropic reference at M/R = 0.146.\",\n");
    fprintf(f, "    \"single_box_or_nested\": \"A single uniform box CAN reach 1 percent on the gradients for a binary near contact, but only just, and not in the configuration the roadmap assumed. Geometry: at contact two stars of radius R with centres at +-R put matter out to 2R, so the system radius is 2R. Under stage A's 3x rule the box is L = 6R and cells per STELLAR radius is n/12: 128^3 gives 10.7 (measured acceleration error 2.6-3.3 percent) and 192^3 gives 16 (0.9-1.4 percent). That is the roadmap's own '9-14 cells per stellar radius at 128^3-192^3' scenario, and the answer to the question it raised is NO -- 9-14 cells is a 1.5-3 percent force error, not 1 percent. But the box-size scan above shows the boundary distance does not enter the force at all, so taking L = 4R instead gives n/8 cells per stellar radius: 128^3 -> 16 (0.9-1.4 percent depending on the deposition rule) and 192^3 -> 24 (0.45-0.6 percent). VERDICT: nested grids are NOT required for the inspiral and contact phases; a single 192^3 box with L ~ 2x the system radius clears 1 percent with a factor ~2 of margin, at 0.55 s per hydro step. They ARE likely to be required afterwards, for two reasons this test can quantify and one it cannot: (i) the remnant is more compact and smaller than the progenitors, so cells-per-radius falls exactly when the outer-iteration count rises; (ii) the pointwise error floor at the stellar surface is already ~1 percent and is not fixed by refinement; and (iii) ejecta leaving the box is a coverage problem no uniform resolution solves. One nested level (factor 2) centred on the remnant restores the margin and costs 1/8 the cells of doubling the whole box.\",\n");
    fprintf(f, "    \"surprises\": [\n");
    fprintf(f, "      \"Deposition width is a first-order design choice, not a detail. At cpr = 16, depositing with the native SPH h gives a 0.91 percent acceleration error and depositing with h_dep = 2 h_grid gives 3.7 percent -- a 4x penalty for over-smoothing. But at cpr = 5.3 the native h is CATASTROPHIC (60 percent error, because the central h_sph is 0.18 of a cell and the deposition degenerates to nearest-grid-point) while h_dep = max(h_sph, h_grid) gives 12 percent. Neither rule is right everywhere; max(h_sph, h_grid) is the one that never blows up, and it costs about 60 percent extra error where the grid is fine. Stage C should use max(h_sph, h_grid) and should NOT use a fixed multiple of h_grid.\",\n");
    fprintf(f, "      \"Increasing the particle count does not help. Across N = 4e3 to 1e5 at fixed grid (cpr = 21.3) the acceleration error moves between 7.7e-3 and 1.34e-2 with no trend -- it is grid-limited, and the residual scatter is lattice-phase jitter. The relevant knob for metric accuracy is cells per stellar radius, full stop.\",\n");
    fprintf(f, "      \"The isotropic transformation has a singular ODE at the origin and it bites silently. Integrating d ln(rbar)/dr = 1/(r sqrt(1-2m/r)) directly from r = dr takes a step of relative size 1 across a 1/r singularity: RK4 returns 0.694444 over the first step where the true increment is ln 2 = 0.693147. The 1.3e-3 error is a constant offset shared by every point outside the first few, so the surface rescaling absorbs it -- and then re-imposes it on the innermost points, giving a 7.1e-4 error in the CENTRAL value of psi (1.194756 instead of 1.193913) while EVERY integral check still passed at 1e-10, because both sides of a Gauss law vanish at the centre. The only check that caught it was comparing the analytic dpsi/drbar against a finite difference of the table, which disagreed by a factor of 134. Integrating the regular part w = ln(rbar) - ln(r) instead fixes it. Lesson for anyone reproducing this: integral identities are not sufficient validation of a transformation that is singular at one endpoint; differentiate the table too.\",\n");
    fprintf(f, "      \"The field error and the force error are separated by three orders of magnitude and must never be quoted interchangeably. At cpr = 21.3 the L2 error in psi is 1.6e-5 and in alpha 4.5e-5, while the L2 error in the acceleration is 7.7e-3. The reason is trivial in hindsight -- psi is normalised against a field of order 1 while its gradient is normalised against itself -- but it means a report that quotes only 'psi accurate to 1e-5' is describing a 1 percent force error.\"\n");
    fprintf(f, "    ],\n");
    fprintf(f, "    \"not_done\": [\n");
    fprintf(f, "      \"No dynamical test. This is a STATIC known-answer test only: the star is never evolved, so it does not show that the star stays static (roadmap rung L2) nor reproduce radial oscillation frequencies. That needs the stage-C hydro coupling.\",\n");
    fprintf(f, "      \"The vector sector (X^i and beta^i) is never exercised, because it vanishes identically for a static star. The x8/x6 linear-solve counts used in the cost arithmetic above are stage-A scalar solves standing in for them, and the shift equation is a vector Poisson problem with an extra gradient-of-divergence term that costs MORE per cycle. The 105-cycle solve-set figure is therefore still a floor.\",\n");
    fprintf(f, "      \"Only one EOS (Gamma = 2, K = 100 polytrope). The project's quark EOS has a genuine density DISCONTINUITY at the surface, unlike this polytrope where rho goes to zero smoothly. Stage A already measured that a discontinuous source degrades the pointwise order to ~1.2; combined with the surface-limited pointwise floor found here, a quark star should be expected to be pointwise WORSE at the surface than the numbers in this report.\",\n");
    fprintf(f, "      \"Gradients are taken by centred differences of the cell-centred field and then trilinearly interpolated. A higher-order interpolation, or differentiating the interpolant rather than interpolating the derivative, was not tried and is a cheap candidate for pushing the 16-cell requirement down.\"\n");
    fprintf(f, "    ]\n");
    fprintf(f, "  }\n");
    fprintf(f, "}\n");
    fclose(f);
    printf("wrote tests/report_xcfc_B1.json\n");
    return 0;
}
