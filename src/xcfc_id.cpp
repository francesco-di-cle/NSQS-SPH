// =============================================================================
// xcfc_id — implementation.  ROADMAP #8, STAGE B2.  See xcfc_id.hpp.
// =============================================================================
#include "xcfc_id.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <chrono>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace xcfc {

static const double PI = 3.14159265358979323846;

#define ICHECK(cond, ...) do { if (!(cond)) { \
    std::fprintf(stderr, "xcfc_id CHECK FAILED (%s:%d): %s\n  ", \
                 __FILE__, __LINE__, #cond); \
    std::fprintf(stderr, __VA_ARGS__); std::fprintf(stderr, "\n"); \
    std::exit(1); } } while (0)

const char* flavor_name(SphFlavor f) {
    return (f == SphFlavor::Hbar) ? "hbar_spec_sec4" : "gradh_lagrangian";
}
const char* mass_mode_name(MassMode m) {
    return (m == MassMode::Equal) ? "equal_mass" : "equal_volume";
}

// ------------------------------------------------------------------ kernels
// M4 cubic spline, support 2h.  W(r,h) = kW(q)/(pi h^3), q = r/h.
double kW(double q) {
    if (q < 1.0) return 1.0 - 1.5 * q * q + 0.75 * q * q * q;
    if (q < 2.0) { const double t = 2.0 - q; return 0.25 * t * t * t; }
    return 0.0;
}
double kdW(double q) {
    if (q < 1.0) return -3.0 * q + 2.25 * q * q;
    if (q < 2.0) { const double t = 2.0 - q; return -0.75 * t * t; }
    return 0.0;
}
// dW/dr = kdW(q)/(pi h^4)
static inline double Wof(double r, double h) {
    const double ih = 1.0 / h;
    return kW(r * ih) * ih * ih * ih / PI;
}
static inline double dWdr(double r, double h) {
    const double ih = 1.0 / h;
    return kdW(r * ih) * ih * ih * ih * ih / PI;
}
// dW/dh = -(1/(pi h^4)) (3 f(q) + q f'(q))
static inline double dWdh(double r, double h) {
    const double ih = 1.0 / h, q = r * ih;
    return -(3.0 * kW(q) + q * kdW(q)) * ih * ih * ih * ih / PI;
}

// eta such that the support 2h holds nngb neighbours: h = eta (m/rho*)^(1/3)
static inline double eta_of(double nngb) {
    return 0.5 * std::cbrt(3.0 * nngb / (4.0 * PI));
}

// ---------------------------------------------------------- neighbour grid
namespace {

struct NbrGrid {
    double x0 = 0, y0 = 0, z0 = 0, c = 1.0;
    int nx = 1, ny = 1, nz = 1;
    std::vector<int> start;      // ncell + 1
    std::vector<int> idx;        // N, particle indices sorted by cell
    size_t ncell() const { return (size_t)nx * (size_t)ny * (size_t)nz; }
    inline int cid(int i, int j, int k) const { return (i * ny + j) * nz + k; }

    void build(const std::vector<double>& X, const std::vector<double>& Y,
               const std::vector<double>& Z, double cell) {
        const size_t N = X.size();
        double xa = 1e300, xb = -1e300, ya = 1e300, yb = -1e300,
               za = 1e300, zb = -1e300;
        for (size_t i = 0; i < N; ++i) {
            xa = std::min(xa, X[i]); xb = std::max(xb, X[i]);
            ya = std::min(ya, Y[i]); yb = std::max(yb, Y[i]);
            za = std::min(za, Z[i]); zb = std::max(zb, Z[i]);
        }
        c = cell;
        // keep the cell count sane; the ring loops pay for a small cell
        for (int guard = 0; guard < 40; ++guard) {
            nx = std::max(1, (int)std::floor((xb - xa) / c) + 1);
            ny = std::max(1, (int)std::floor((yb - ya) / c) + 1);
            nz = std::max(1, (int)std::floor((zb - za) / c) + 1);
            if ((double)nx * ny * nz < 6.0e6) break;
            c *= 1.3;
        }
        x0 = xa; y0 = ya; z0 = za;
        start.assign(ncell() + 1, 0);
        idx.assign(N, 0);
        std::vector<int> cellof(N);
        for (size_t i = 0; i < N; ++i) {
            int a = std::min(nx - 1, std::max(0, (int)((X[i] - x0) / c)));
            int b = std::min(ny - 1, std::max(0, (int)((Y[i] - y0) / c)));
            int d = std::min(nz - 1, std::max(0, (int)((Z[i] - z0) / c)));
            cellof[i] = cid(a, b, d);
            ++start[(size_t)cellof[i] + 1];
        }
        for (size_t k = 0; k < ncell(); ++k) start[k + 1] += start[k];
        std::vector<int> cur(start.begin(), start.end() - 1);
        for (size_t i = 0; i < N; ++i) idx[cur[(size_t)cellof[i]]++] = (int)i;
    }

    inline void cell_of(double x, double y, double z, int& a, int& b, int& d) const {
        a = std::min(nx - 1, std::max(0, (int)((x - x0) / c)));
        b = std::min(ny - 1, std::max(0, (int)((y - y0) / c)));
        d = std::min(nz - 1, std::max(0, (int)((z - z0) / c)));
    }
};

// Half-pair enumeration rule: the pair (a,b) is visited from the particle with
// the LARGER smoothing length (ties broken by index).  Every pair whose
// separation is below max(2h_a, 2h_b) -- and a fortiori below h_a + h_b -- is
// then reached exactly once by a gather of radius 2h_a from the owner.
static inline bool owns_pair(int a, int b, double ha, double hb) {
    return (hb < ha) || (hb == ha && b < a);
}

} // anonymous namespace

// ---------------------------------------------------------- SPH density / h
void sph_density(RelParticles& p, SphFlavor fl, double nngb,
                 double hmax, int maxit, double tol, int* n_clamped,
                 size_t hmax_split, double hmax_A, double hmax_B,
                 GradHDensityStatus* gradh_status) {
    if (gradh_status) *gradh_status = GradHDensityStatus{};
    const size_t N = p.n();
    std::vector<double>& X = p.geom.x;
    std::vector<double>& Y = p.geom.y;
    std::vector<double>& Z = p.geom.z;
    std::vector<double>& H = p.geom.h;
    const std::vector<double>& M = p.geom.m;
    p.D.assign(N, 0.0);
    p.Omega.assign(N, 1.0);
    const double eta = eta_of(nngb);
    const double eta3 = eta * eta * eta;
    const bool finite_surface=p.surface_support.enabled();
    ICHECK(!finite_surface || fl==SphFlavor::GradH,
           "finite surface support requires GradH SPH");
    ICHECK(!finite_surface || hmax_split==0,
           "fixed finite surface support is isolated-only and is refused for "
           "a split/multiple-body particle set");
    ICHECK(!finite_surface ||
           (p.surface_support.size()==N &&
            p.surface_support.fnv1a64==surface_support_hash(p.surface_support)),
           "finite surface support sidecar is missing, malformed, or changed");
    const bool split_caps=hmax_split>0 && hmax_split<N &&
        std::isfinite(hmax_A) && hmax_A>0.0 &&
        std::isfinite(hmax_B) && hmax_B>0.0;
    const auto cap_for=[&](size_t a) {
        return split_caps ? (a<hmax_split?hmax_A:hmax_B) : hmax;
    };

    // cell size from a high quantile of h so most particles need one ring
    double cell;
    {
        std::vector<double> hs(H);
        std::sort(hs.begin(), hs.end());
        cell = 2.0 * hs[(size_t)(0.90 * (N - 1))];
        if (!(cell > 0.0)) cell = 2.0 * hs.back();
    }
    NbrGrid ng; ng.build(X, Y, Z, cell);

    int nthr = 1;
#ifdef _OPENMP
    nthr = omp_get_max_threads();
#endif

    if (fl == SphFlavor::GradH) {
        long long uncapped_exhausted = 0;
        int max_iterations_used = 0;
        // Pure gather with h_a: Newton on  f(h) = rho*(h) - m eta^3 / h^3.
#pragma omp parallel for schedule(dynamic, 64) \
    reduction(+:uncapped_exhausted) reduction(max:max_iterations_used)
        for (long long aa = 0; aa < (long long)N; ++aa) {
            const size_t a = (size_t)aa;
            double h = H[a];
            const double hcap=cap_for(a);
            double rs = 0.0, om = 1.0;
            int iterations_used = 0;
            bool met_dh_tol = false;
            for (int it = 0; it < maxit; ++it) {
                ++iterations_used;
                const double R = 2.0 * h;
                int ia, ja, ka; ng.cell_of(X[a], Y[a], Z[a], ia, ja, ka);
                const int ir = (int)std::ceil(R / ng.c);
                double sum = 0.0, sdh = 0.0;
                for (int i = std::max(0, ia - ir); i <= std::min(ng.nx - 1, ia + ir); ++i)
                for (int j = std::max(0, ja - ir); j <= std::min(ng.ny - 1, ja + ir); ++j) {
                    const int kb0 = std::max(0, ka - ir), kb1 = std::min(ng.nz - 1, ka + ir);
                    const int c0 = ng.cid(i, j, kb0), c1 = ng.cid(i, j, kb1);
                    for (int t = ng.start[c0]; t < ng.start[(size_t)c1 + 1]; ++t) {
                        const int b = ng.idx[t];
                        const double dx = X[a] - X[b], dy = Y[a] - Y[b], dz = Z[a] - Z[b];
                        const double r2 = dx * dx + dy * dy + dz * dz;
                        if (r2 >= R * R) continue;
                        const double r = std::sqrt(r2);
                        sum += M[b] * Wof(r, h);
                        sdh += M[b] * dWdh(r, h);
                    }
                }
                const double rt = M[a] * eta3 / (h * h * h);
                double f=0.0,fp=0.0;
                if (finite_surface) {
                    const double C=p.surface_support.factor[a];
                    rs=C*sum;
                    om=1.0+(h/(3.0*std::max(sum,1e-300)))*sdh;
                    f=rs-rt;
                    fp=C*sdh+3.0*rt/h;
                } else {
                    rs = sum;
                    om = 1.0 + (h / (3.0 * std::max(rs, 1e-300))) * sdh;
                    f  = rs - rt;
                    fp = sdh + 3.0 * rt / h;
                }
                double hn = (std::fabs(fp) > 0.0) ? h - f / fp : h;
                if (!(hn > 0.0) || hn > 1.3 * h) hn = 1.3 * h;
                if (hn < 0.7 * h) hn = 0.7 * h;
                if (hn > hcap) hn = hcap;
                const double dh = std::fabs(hn - h) / h;
                h = hn;
                if (dh < tol) { met_dh_tol = true; break; }
                if (h >= hcap) break;
            }
            max_iterations_used = std::max(max_iterations_used,
                                           iterations_used);
            const bool capped = h >= hcap * (1.0 - 1e-12);
            if (!met_dh_tol && !capped) ++uncapped_exhausted;
            H[a] = h;
            p.D[a] = rs;
            p.Omega[a] = om;
        }
        long long capped_count = 0;
        long long nonfinite_count = 0;
        double max_target_rel_resid = 0.0;
        double max_uncapped_target_rel_resid = 0.0;
        // final consistent pass at the converged h (Newton exits one step early)
#pragma omp parallel for schedule(dynamic, 64) reduction(+:capped_count) \
    reduction(+:nonfinite_count) reduction(max:max_target_rel_resid) \
    reduction(max:max_uncapped_target_rel_resid)
        for (long long aa = 0; aa < (long long)N; ++aa) {
            const size_t a = (size_t)aa;
            const double h = H[a], R = 2.0 * h;
            const double hcap=cap_for(a);
            int ia, ja, ka; ng.cell_of(X[a], Y[a], Z[a], ia, ja, ka);
            const int ir = (int)std::ceil(R / ng.c);
            double sum = 0.0, sdh = 0.0;
            for (int i = std::max(0, ia - ir); i <= std::min(ng.nx - 1, ia + ir); ++i)
            for (int j = std::max(0, ja - ir); j <= std::min(ng.ny - 1, ja + ir); ++j) {
                const int kb0 = std::max(0, ka - ir), kb1 = std::min(ng.nz - 1, ka + ir);
                const int c0 = ng.cid(i, j, kb0), c1 = ng.cid(i, j, kb1);
                for (int t = ng.start[c0]; t < ng.start[(size_t)c1 + 1]; ++t) {
                    const int b = ng.idx[t];
                    const double dx = X[a] - X[b], dy = Y[a] - Y[b], dz = Z[a] - Z[b];
                    const double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 >= R * R) continue;
                    const double r = std::sqrt(r2);
                    sum += M[b] * Wof(r, h);
                    sdh += M[b] * dWdh(r, h);
                }
            }
            const bool capped=H[a]>=hcap*(1.0-1e-12);
            if (finite_surface) {
                const bool ok=surface_density_terms(
                    p.surface_support,a,sum,sdh,H[a],capped,p.D[a],p.Omega[a]);
                ICHECK(ok,"finite surface density terms invalid at particle %llu",
                       (unsigned long long)a);
            } else {
                p.D[a] = sum;
                p.Omega[a] = 1.0 + (H[a] / (3.0 * std::max(sum, 1e-300))) * sdh;
            }
            if (capped) {
                p.Omega[a] = 1.0;
                ++capped_count;
            }
            if (gradh_status) {
                const double rt=M[a]*eta3;
                const double q=(rt>0.0)
                    ? p.D[a]*H[a]*H[a]*H[a]/rt
                    : std::numeric_limits<double>::quiet_NaN();
                const double resid=std::fabs(q-1.0);
                if (std::isfinite(p.D[a]) && std::isfinite(H[a]) &&
                    std::isfinite(p.Omega[a]) && std::isfinite(resid)) {
                    max_target_rel_resid=std::max(max_target_rel_resid,resid);
                    if (!capped)
                        max_uncapped_target_rel_resid=std::max(
                            max_uncapped_target_rel_resid,resid);
                } else {
                    ++nonfinite_count;
                }
            }
        }
        if (n_clamped) *n_clamped=(int)capped_count;
        if (gradh_status) {
            gradh_status->evaluated=true;
            gradh_status->max_iterations_used=max_iterations_used;
            gradh_status->capped=capped_count;
            gradh_status->uncapped_exhausted=uncapped_exhausted;
            gradh_status->nonfinite=nonfinite_count;
            gradh_status->max_target_rel_resid=max_target_rel_resid;
            gradh_status->max_uncapped_target_rel_resid=
                max_uncapped_target_rel_resid;
            gradh_status->all_uncapped_converged=
                uncapped_exhausted==0 && nonfinite_count==0;
        }
    } else {
        ICHECK(!finite_surface,
               "finite surface support has no conservative Hbar operator");
        // Hbar (SPEC Sec. 4): rho*_a = sum_b m_b W(r_ab, (h_a+h_b)/2).
        // Coupled through hbar, so iterate globally.
        std::vector<double> rs(N, 0.0);
        std::vector<std::vector<double> > buf((size_t)nthr);
        for (int t = 0; t < nthr; ++t) buf[(size_t)t].assign(N, 0.0);
        for (int it = 0; it < maxit; ++it) {
            for (int t = 0; t < nthr; ++t)
                std::fill(buf[(size_t)t].begin(), buf[(size_t)t].end(), 0.0);
#pragma omp parallel
            {
                int tid = 0;
#ifdef _OPENMP
                tid = omp_get_thread_num();
#endif
                std::vector<double>& acc = buf[(size_t)tid];
#pragma omp for schedule(dynamic, 64)
                for (long long aa = 0; aa < (long long)N; ++aa) {
                    const size_t a = (size_t)aa;
                    const double ha = H[a], R = 2.0 * ha;
                    acc[a] += M[a] * Wof(0.0, ha);          // self term
                    int ia, ja, ka; ng.cell_of(X[a], Y[a], Z[a], ia, ja, ka);
                    const int ir = (int)std::ceil(R / ng.c);
                    for (int i = std::max(0, ia - ir); i <= std::min(ng.nx - 1, ia + ir); ++i)
                    for (int j = std::max(0, ja - ir); j <= std::min(ng.ny - 1, ja + ir); ++j) {
                        const int kb0 = std::max(0, ka - ir), kb1 = std::min(ng.nz - 1, ka + ir);
                        const int c0 = ng.cid(i, j, kb0), c1 = ng.cid(i, j, kb1);
                        for (int t2 = ng.start[c0]; t2 < ng.start[(size_t)c1 + 1]; ++t2) {
                            const int b = ng.idx[t2];
                            if ((size_t)b == a) continue;
                            const double hb = H[(size_t)b];
                            if (!owns_pair((int)a, b, ha, hb)) continue;
                            const double dx = X[a] - X[b], dy = Y[a] - Y[b], dz = Z[a] - Z[b];
                            const double r2 = dx * dx + dy * dy + dz * dz;
                            const double hbar = 0.5 * (ha + hb);
                            const double sup = 2.0 * hbar;
                            if (r2 >= sup * sup) continue;
                            const double r = std::sqrt(r2);
                            const double w = Wof(r, hbar);
                            acc[a]          += M[(size_t)b] * w;
                            acc[(size_t)b]  += M[a] * w;
                        }
                    }
                }
            }
#pragma omp parallel for schedule(static)
            for (long long aa = 0; aa < (long long)N; ++aa) {
                double s = 0.0;
                for (int t = 0; t < nthr; ++t) s += buf[(size_t)t][(size_t)aa];
                rs[(size_t)aa] = s;
            }
            double dmax = 0.0;
#pragma omp parallel for schedule(static) reduction(max:dmax)
            for (long long aa = 0; aa < (long long)N; ++aa) {
                const size_t a = (size_t)aa;
                const double hcap=cap_for(a);
                double hn = eta * std::cbrt(M[a] / std::max(rs[a], 1e-300));
                hn = 0.5 * (H[a] + hn);                 // damped fixed point
                if (hn > hcap) hn = hcap;
                dmax = std::max(dmax, std::fabs(hn - H[a]) / H[a]);
                H[a] = hn;
            }
            if (dmax < tol) break;
        }
        p.D = rs;
        p.Omega.assign(N, 1.0);
    }

    if (fl != SphFlavor::GradH && n_clamped) {
        int nc = 0;
        for (size_t a = 0; a < N; ++a)
            if (H[a] >= cap_for(a) * (1.0 - 1e-12)) ++nc;
        *n_clamped = nc;
    }
}

// -------------------------------------------------- primitive recovery (cold)
// COLD-BRANCH mapping onto xcfc::HybridEOS (xcfc_tov.hpp states it once for the
// whole stage): P -> P_cold, u -> u_cold.  For EosKind::Poly these are the same
// closed forms, in the same float order, that the retired PolyEOS evaluated.
int recover_primitives_cold(const HybridEOS& eos,
                            double D, double Sx, double Sy, double Sz,
                            double psi,
                            double& rho, double& u, double& P, double& W,
                            bool& ok, double tol, int maxit) {
    ok = true;
    const double p2 = psi * psi;
    const double p6 = p2 * p2 * p2;
    const double d  = D / p6;                       // = rho W
    // s_i s^i with s_i = S_i / psi^6 and index raised by gamma^ij = psi^-4 d^ij
    const double s2 = (Sx * Sx + Sy * Sy + Sz * Sz) / (p6 * p6 * p2 * p2);
    if (d <= 0.0) { rho = u = P = 0.0; W = 1.0; return 0; }
    if (s2 <= 0.0) {
        W = 1.0; rho = d; u = eos.u_cold(rho); P = eos.P_cold(rho); return 0;
    }
    W = 1.0;
    int it = 0;
    for (; it < maxit; ++it) {
        rho = d / W;
        P   = eos.P_cold(rho);
        u   = eos.u_cold(rho);
        const double hh = 1.0 + u + ((rho > 0.0) ? P / rho : 0.0);
        const double Zv = rho * hh * W * W;          // = eps + P (Eulerian)
        double v2 = (Zv > 0.0) ? s2 / (Zv * Zv) : 0.0;
        if (v2 > 1.0 - 1e-14) v2 = 1.0 - 1e-14;
        const double Wn = 1.0 / std::sqrt(1.0 - v2);
        const double dW = std::fabs(Wn - W) / W;
        W = Wn;
        if (dW < tol) break;
    }
    if (it >= maxit) ok = false;
    rho = d / W;
    P   = eos.P_cold(rho);
    u   = eos.u_cold(rho);
    return it;
}

// -------------------------------------------------------------- lattice fill
static void hcp_ball(double d, double R, std::vector<double>& X,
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

// EqualVolume realisation: uniform lattice over the isotropic ball, mass from
// the local densitised rest-mass density psi^6 rho times the cell volume.
// Included only so the surface cost of the equal-mass convention can be MEASURED.
static Particles make_particles_equal_volume(const TOVStar& s, int Ntarget,
                                             double nngb) {
    std::vector<double> LX, LY, LZ;
    double d0 = std::cbrt(std::sqrt(2.0) * (4.0 * PI / 3.0) / Ntarget) * s.Rbar;
    double dlo = 0.80 * d0, dhi = 1.25 * d0;
    for (int it = 0; it < 50; ++it) {
        const double mid = 0.5 * (dlo + dhi);
        hcp_ball(mid, s.Rbar, LX, LY, LZ);
        if ((int)LX.size() > Ntarget) dlo = mid; else dhi = mid;
    }
    const double d = 0.5 * (dlo + dhi);
    hcp_ball(d, s.Rbar, LX, LY, LZ);
    const size_t N = LX.size();
    ICHECK(N > 0, "make_particles_equal_volume: empty lattice");
    const double vcell = d * d * d / std::sqrt(2.0);

    Particles p;
    p.x = LX; p.y = LY; p.z = LZ;
    p.m.resize(N); p.h.resize(N); p.rho.resize(N);
    p.u.resize(N); p.Pp.resize(N); p.rb.resize(N);
    double msum = 0.0;
    for (size_t i = 0; i < N; ++i) {
        const double rb = std::sqrt(LX[i] * LX[i] + LY[i] * LY[i] + LZ[i] * LZ[i]);
        p.rb[i] = rb;
        const double rh = std::max(s.rho_at(rb), 1e-10 * s.rhoc);
        const double psi = s.psi_at(rb);
        p.rho[i] = rh; p.u[i] = s.eos.u_cold(rh); p.Pp[i] = s.eos.P_cold(rh);
        p.m[i] = std::pow(psi, 6.0) * rh * vcell;
        msum += p.m[i];
    }
    const double sc = s.M0 / msum;
    for (size_t i = 0; i < N; ++i) {
        p.m[i] *= sc;
        const double nloc = std::pow(s.psi_at(p.rb[i]), 6.0) * p.rho[i] / p.m[i];
        p.h[i] = std::min(0.5 * std::cbrt(nngb / ((4.0 * PI / 3.0) * nloc)),
                          0.5 * s.Rbar);
    }
    return p;
}

// ------------------------------------------------------ discrete force split
void static_forces(const RelParticles& p, SphFlavor fl,
                   std::vector<double>& fpx, std::vector<double>& fpy,
                   std::vector<double>& fpz,
                   std::vector<double>& fmx, std::vector<double>& fmy,
                   std::vector<double>& fmz,
                   const TOVStar* ref) {
    const size_t N = p.n();
    const std::vector<double>& X = p.geom.x;
    const std::vector<double>& Y = p.geom.y;
    const std::vector<double>& Z = p.geom.z;
    const std::vector<double>& H = p.geom.h;
    const std::vector<double>& M = p.geom.m;
    const bool finite_surface=p.surface_support.enabled();
    ICHECK(!finite_surface || fl==SphFlavor::GradH,
           "finite surface support requires the GradH pressure operator");
    ICHECK(!finite_surface ||
           (p.surface_support.size()==N &&
            p.surface_support.fnv1a64==surface_support_hash(p.surface_support)),
           "finite surface support sidecar is missing, malformed, or changed");

    fpx.assign(N, 0.0); fpy.assign(N, 0.0); fpz.assign(N, 0.0);
    fmx.assign(N, 0.0); fmy.assign(N, 0.0); fmz.assign(N, 0.0);

    // metric at the particles: either the solved grid values or the analytic
    // reference (which isolates the SPH pressure-sum error from the grid error)
    std::vector<double> PSI(N), ALP(N), GPX(N), GPY(N), GPZ(N),
                        GAX(N), GAY(N), GAZ(N);
    for (size_t a = 0; a < N; ++a) {
        if (ref) {
            const double rb = std::max(p.geom.rb[a], 1e-30);
            const double ux = X[a] / rb, uy = Y[a] / rb, uz = Z[a] / rb;
            PSI[a] = ref->psi_at(rb);   ALP[a] = ref->alpha_at(rb);
            const double dp = ref->dpsi_at(rb), da = ref->dalpha_at(rb);
            GPX[a] = dp * ux; GPY[a] = dp * uy; GPZ[a] = dp * uz;
            GAX[a] = da * ux; GAY[a] = da * uy; GAZ[a] = da * uz;
        } else {
            PSI[a] = p.psi[a];   ALP[a] = p.alpha[a];
            GPX[a] = p.gpsix[a]; GPY[a] = p.gpsiy[a]; GPZ[a] = p.gpsiz[a];
            GAX[a] = p.galx[a];  GAY[a] = p.galy[a];  GAZ[a] = p.galz[a];
        }
    }

    // effective pressure Q = sqrt(-g) P = alpha psi^6 P, and A = Q/(Om rho*^2)
    std::vector<double> Q(N), A(N);
    for (size_t a = 0; a < N; ++a) {
        const double p6 = std::pow(PSI[a], 6.0);
        Q[a] = ALP[a] * p6 * p.geom.Pp[a];
        const double rs = std::max(p.D[a], 1e-300);
        const double om = (fl == SphFlavor::GradH) ? p.Omega[a] : 1.0;
        if (finite_surface)
            A[a] = p.surface_support.factor[a] * Q[a] / (om * rs * rs);
        else
            A[a] = Q[a] / (om * rs * rs);
    }

    // ---- metric term (local, no sums)
#pragma omp parallel for schedule(static)
    for (long long aa = 0; aa < (long long)N; ++aa) {
        const size_t a = (size_t)aa;
        const double c1 = -(1.0 + p.geom.u[a]);
        const double rho = std::max(p.geom.rho[a], 1e-300);
        const double c2 = 6.0 * ALP[a] * (p.geom.Pp[a] / rho) / PSI[a];
        fmx[a] = c1 * GAX[a] + c2 * GPX[a];
        fmy[a] = c1 * GAY[a] + c2 * GPY[a];
        fmz[a] = c1 * GAZ[a] + c2 * GPZ[a];
    }

    // ---- SPH pressure term, half-pair enumeration with thread buffers
    double cell;
    {
        std::vector<double> hs(H);
        std::sort(hs.begin(), hs.end());
        cell = 2.0 * hs[(size_t)(0.90 * (N - 1))];
        if (!(cell > 0.0)) cell = 2.0 * hs.back();
    }
    NbrGrid ng; ng.build(X, Y, Z, cell);

    int nthr = 1;
#ifdef _OPENMP
    nthr = omp_get_max_threads();
#endif
    std::vector<std::vector<double> > bx((size_t)nthr), by((size_t)nthr),
                                      bz((size_t)nthr);
    for (int t = 0; t < nthr; ++t) {
        bx[(size_t)t].assign(N, 0.0);
        by[(size_t)t].assign(N, 0.0);
        bz[(size_t)t].assign(N, 0.0);
    }

#pragma omp parallel
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        std::vector<double>& ax = bx[(size_t)tid];
        std::vector<double>& ay = by[(size_t)tid];
        std::vector<double>& az = bz[(size_t)tid];
#pragma omp for schedule(dynamic, 64)
        for (long long aa = 0; aa < (long long)N; ++aa) {
            const size_t a = (size_t)aa;
            const double ha = H[a], R = 2.0 * ha;
            int ia, ja, ka; ng.cell_of(X[a], Y[a], Z[a], ia, ja, ka);
            const int ir = (int)std::ceil(R / ng.c);
            for (int i = std::max(0, ia - ir); i <= std::min(ng.nx - 1, ia + ir); ++i)
            for (int j = std::max(0, ja - ir); j <= std::min(ng.ny - 1, ja + ir); ++j) {
                const int kb0 = std::max(0, ka - ir), kb1 = std::min(ng.nz - 1, ka + ir);
                const int c0 = ng.cid(i, j, kb0), c1 = ng.cid(i, j, kb1);
                for (int t2 = ng.start[c0]; t2 < ng.start[(size_t)c1 + 1]; ++t2) {
                    const int bi = ng.idx[t2];
                    const size_t b = (size_t)bi;
                    if (b == a) continue;
                    const double hb = H[b];
                    if (!owns_pair((int)a, bi, ha, hb)) continue;
                    const double dx = X[a] - X[b], dy = Y[a] - Y[b], dz = Z[a] - Z[b];
                    const double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 <= 0.0) continue;
                    const double r = std::sqrt(r2), ir_ = 1.0 / r;
                    double vx, vy, vz;
                    if (fl == SphFlavor::GradH) {
                        if (r >= 2.0 * ha) continue;    // pair set = 2 h_larger
                        const double ga = dWdr(r, ha);
                        const double gb = (r < 2.0 * hb) ? dWdr(r, hb) : 0.0;
                        const double cf = A[a] * ga + A[b] * gb;
                        vx = cf * dx * ir_; vy = cf * dy * ir_; vz = cf * dz * ir_;
                    } else {
                        const double hbar = 0.5 * (ha + hb);
                        if (r >= 2.0 * hbar) continue;
                        const double g = dWdr(r, hbar);
                        const double ra = std::max(p.D[a], 1e-300);
                        const double rb2 = std::max(p.D[b], 1e-300);
                        const double cf = (Q[a] / (ra * ra) + Q[b] / (rb2 * rb2)) * g;
                        vx = cf * dx * ir_; vy = cf * dy * ir_; vz = cf * dz * ir_;
                    }
                    // force on a: -m_b V ;  reaction on b: +m_a V
                    ax[a] -= M[b] * vx; ay[a] -= M[b] * vy; az[a] -= M[b] * vz;
                    ax[b] += M[a] * vx; ay[b] += M[a] * vy; az[b] += M[a] * vz;
                }
            }
        }
    }
#pragma omp parallel for schedule(static)
    for (long long aa = 0; aa < (long long)N; ++aa) {
        const size_t a = (size_t)aa;
        double sx = 0, sy = 0, sz = 0;
        for (int t = 0; t < nthr; ++t) {
            sx += bx[(size_t)t][a]; sy += by[(size_t)t][a]; sz += bz[(size_t)t][a];
        }
        fpx[a] = sx; fpy[a] = sy; fpz[a] = sz;
    }
}

// ------------------------------------------------- hydrostatic balance report
BalanceReport hydrostatic_balance(const RelParticles& p, const TOVStar& s,
                                  SphFlavor fl, int nbins,
                                  const TOVStar* ref) {
    BalanceReport B;
    const size_t N = p.n();
    std::vector<double> fpx, fpy, fpz, fmx, fmy, fmz;
    static_forces(p, fl, fpx, fpy, fpz, fmx, fmy, fmz, ref);

    B.t_dyn = std::sqrt(s.Rbar * s.Rbar * s.Rbar / s.M);

    std::vector<double> frac(N, 0.0), dvv(N, 0.0), radf(N, 0.0);
    double sres = 0, sscl = 0, sres9 = 0, sscl9 = 0, sres95 = 0, sscl95 = 0,
           sres99 = 0, sscl99 = 0;
    double sfp = 0, sfm = 0, sr = 0, srad = 0, stan = 0, mrad = 0;
    double mtot = 0, mfrac = 0, mdv = 0;
    for (size_t a = 0; a < N; ++a) {
        const double rx = fpx[a] + fmx[a], ry = fpy[a] + fmy[a],
                     rz = fpz[a] + fmz[a];
        const double rn = std::sqrt(rx * rx + ry * ry + rz * rz);
        const double fp = std::sqrt(fpx[a] * fpx[a] + fpy[a] * fpy[a] + fpz[a] * fpz[a]);
        const double fm = std::sqrt(fmx[a] * fmx[a] + fmy[a] * fmy[a] + fmz[a] * fmz[a]);
        const double sc = std::max(std::max(fp, fm), 1e-300);
        frac[a] = rn / sc;
        sfp += fp * fp; sfm += fm * fm; sr += rn * rn;
        sres += rn * rn; sscl += sc * sc;
        const double rb = p.geom.rb[a] / s.Rbar;
        {
            const double rr = std::max(p.geom.rb[a], 1e-30);
            const double rdot = (rx * p.geom.x[a] + ry * p.geom.y[a] +
                                 rz * p.geom.z[a]) / rr;
            radf[a] = rdot / sc;
            srad += rdot * rdot;
            stan += std::max(rn * rn - rdot * rdot, 0.0);
        }
        if (rb < 0.90) { sres9 += rn * rn; sscl9 += sc * sc; }
        if (rb < 0.95) { sres95 += rn * rn; sscl95 += sc * sc; }
        if (rb < 0.99) { sres99 += rn * rn; sscl99 += sc * sc; }
        // spurious speed gained in one dynamical time, in units of c:
        //   s_i = h u_i, |u_i| = psi^2 * (speed measured by the normal observer)
        const double rho = std::max(p.geom.rho[a], 1e-300);
        const double hent = 1.0 + p.geom.u[a] + p.geom.Pp[a] / rho;
        const double psi2 = p.psi[a] * p.psi[a];
        dvv[a] = rn * B.t_dyn / (hent * psi2);
        mtot += p.geom.m[a];
        mfrac += p.geom.m[a] * frac[a];
        mrad  += p.geom.m[a] * radf[a];
        mdv   += p.geom.m[a] * dvv[a];
        if (frac[a] > B.max_frac) { B.max_frac = frac[a]; B.max_frac_r = rb; }
        if (dvv[a] > B.dv_over_c_max) { B.dv_over_c_max = dvv[a]; B.dv_over_c_max_r = rb; }
    }
    B.l2      = std::sqrt(sres / std::max(sscl, 1e-300));
    B.l2_r090 = std::sqrt(sres9 / std::max(sscl9, 1e-300));
    B.l2_r095 = std::sqrt(sres95 / std::max(sscl95, 1e-300));
    B.l2_r099 = std::sqrt(sres99 / std::max(sscl99, 1e-300));
    B.mean_massw = mfrac / std::max(mtot, 1e-300);
    B.dv_over_c_massw = mdv / std::max(mtot, 1e-300);
    B.radial_l2     = std::sqrt(srad / std::max(sscl, 1e-300));
    B.tangential_l2 = std::sqrt(stan / std::max(sscl, 1e-300));
    B.radial_signed_massw = mrad / std::max(mtot, 1e-300);
    B.fp_rms = std::sqrt(sfp / N); B.fm_rms = std::sqrt(sfm / N);
    B.res_rms = std::sqrt(sr / N);
    {
        std::vector<double> f2(frac);
        std::sort(f2.begin(), f2.end());
        B.median = f2[N / 2];
        B.p90 = f2[(size_t)(0.90 * (N - 1))];
        B.p99 = f2[(size_t)(0.99 * (N - 1))];
        std::vector<double> d2(dvv);
        double sd = 0; for (size_t a = 0; a < N; ++a) sd += dvv[a] * dvv[a];
        B.dv_over_c_l2 = std::sqrt(sd / N);
    }

    // radial bins
    B.bins.assign((size_t)nbins, BalanceBin());
    std::vector<std::vector<double> > bf((size_t)nbins);
    for (int i = 0; i < nbins; ++i) {
        B.bins[(size_t)i].r_lo = (double)i / nbins;
        B.bins[(size_t)i].r_hi = (double)(i + 1) / nbins;
    }
    for (size_t a = 0; a < N; ++a) {
        const double rb = p.geom.rb[a] / s.Rbar;
        int i = (int)(rb * nbins);
        if (i < 0) i = 0;
        if (i >= nbins) i = nbins - 1;
        BalanceBin& b = B.bins[(size_t)i];
        ++b.count;
        b.mass_frac += p.geom.m[a];
        b.frac_mean += frac[a];
        b.frac_max = std::max(b.frac_max, frac[a]);
        const double fp = std::sqrt(fpx[a] * fpx[a] + fpy[a] * fpy[a] + fpz[a] * fpz[a]);
        const double fm = std::sqrt(fmx[a] * fmx[a] + fmy[a] * fmy[a] + fmz[a] * fmz[a]);
        const double rx = fpx[a] + fmx[a], ry = fpy[a] + fmy[a], rz = fpz[a] + fmz[a];
        b.fp_rms += fp * fp; b.fm_rms += fm * fm;
        b.res_rms += rx * rx + ry * ry + rz * rz;
        b.frac_radial_signed += radf[a];
        bf[(size_t)i].push_back(frac[a]);
    }
    {
        // shell-averaged radial residual: the component that survives averaging
        // over a spherical shell, i.e. the part that can drive a global mode
        double num = 0.0, den = 0.0;
        for (int i = 0; i < nbins; ++i) {
            const BalanceBin& b = B.bins[(size_t)i];
            if (b.count <= 0) continue;
            const double mean = b.frac_radial_signed / b.count;
            num += mean * mean * b.count;
            den += (double)b.count;
        }
        B.shell_radial_l2 = std::sqrt(num / std::max(den, 1e-300));
    }
    for (int i = 0; i < nbins; ++i) {
        BalanceBin& b = B.bins[(size_t)i];
        if (b.count > 0) {
            b.frac_mean /= b.count;
            b.frac_radial_signed /= b.count;
            b.fp_rms = std::sqrt(b.fp_rms / b.count);
            b.fm_rms = std::sqrt(b.fm_rms / b.count);
            b.res_rms = std::sqrt(b.res_rms / b.count);
            std::sort(bf[(size_t)i].begin(), bf[(size_t)i].end());
            b.frac_med = bf[(size_t)i][bf[(size_t)i].size() / 2];
        }
        b.mass_frac /= std::max(mtot, 1e-300);
    }
    return B;
}

// ======================================================= the main constructor
namespace {

// Deposit E*, S* from the current particle state and solve the two XCFC scalar
// stages; write psi, alpha and their gradients back to the particles.
struct MetricWork {
    std::vector<double> gpx, gpy, gpz, gax, gay, gaz;
};

bool sample_static_metric_impl(const MetricGrid& F, RelParticles& p,
                               MetricWork& mw) {
    const size_t nc=F.g.ncell(),N=p.n();
    if (F.g.n<2 || !(F.g.L>0.0) || F.psi.size()!=nc ||
        F.alpha.size()!=nc || p.geom.x.size()!=N || p.geom.y.size()!=N ||
        p.geom.z.size()!=N) return false;
    for (size_t c=0;c<nc;++c)
        if (!(std::isfinite(F.psi[c]) && F.psi[c]>0.0 &&
              std::isfinite(F.alpha[c]) && F.alpha[c]>0.0)) return false;
    grad_field(F.g, F.psi, mw.gpx, mw.gpy, mw.gpz);
    grad_field(F.g, F.alpha, mw.gax, mw.gay, mw.gaz);
    p.psi.resize(N); p.alpha.resize(N);
    p.gpsix.resize(N); p.gpsiy.resize(N); p.gpsiz.resize(N);
    p.galx.resize(N); p.galy.resize(N); p.galz.resize(N);
    bool ok=true;
#pragma omp parallel for schedule(static) reduction(&&:ok)
    for (long long aa = 0; aa < (long long)N; ++aa) {
        const size_t a = (size_t)aa;
        const double x=p.geom.x[a],y=p.geom.y[a],z=p.geom.z[a];
        if (!(std::isfinite(x)&&std::isfinite(y)&&std::isfinite(z) &&
              x>=F.g.cx-F.g.L && x<=F.g.cx+F.g.L &&
              y>=F.g.cy-F.g.L && y<=F.g.cy+F.g.L &&
              z>=F.g.cz-F.g.L && z<=F.g.cz+F.g.L)) {
            ok=false;
            continue;
        }
        p.psi[a]   = trilerp(F.g, F.psi,   x, y, z);
        p.alpha[a] = trilerp(F.g, F.alpha, x, y, z);
        p.gpsix[a] = trilerp(F.g, mw.gpx, x, y, z);
        p.gpsiy[a] = trilerp(F.g, mw.gpy, x, y, z);
        p.gpsiz[a] = trilerp(F.g, mw.gpz, x, y, z);
        p.galx[a]  = trilerp(F.g, mw.gax, x, y, z);
        p.galy[a]  = trilerp(F.g, mw.gay, x, y, z);
        p.galz[a]  = trilerp(F.g, mw.gaz, x, y, z);
        if (!(std::isfinite(p.psi[a])&&p.psi[a]>0.0&&
              std::isfinite(p.alpha[a])&&p.alpha[a]>0.0&&
              std::isfinite(p.gpsix[a])&&std::isfinite(p.gpsiy[a])&&
              std::isfinite(p.gpsiz[a])&&std::isfinite(p.galx[a])&&
              std::isfinite(p.galy[a])&&std::isfinite(p.galz[a]))) ok=false;
    }
    return ok;
}

bool solve_metric_and_interpolate(const IDParams& pr, RelParticles& p,
                                  MetricGrid& F, PoissonSolver& S,
                                  IDStats& st, bool warm, MetricWork& mw) {
    const size_t N = p.n();
    std::vector<double> wE(N), wS(N);
    for (size_t a = 0; a < N; ++a) {
        const double rho = std::max(p.geom.rho[a], 1e-300);
        const double W = p.Wlor[a];
        const double hent = 1.0 + p.geom.u[a] + p.geom.Pp[a] / rho;
        // E*/D = (rho h W^2 - P) / (rho W);  S*/D for v = 0 is 3P/(rho W)
        wE[a] = (rho * hent * W * W - p.geom.Pp[a]) / (rho * W);
        wS[a] = 3.0 * p.geom.Pp[a] / (rho * W);
    }
    st.dep_mass_err = deposit(F.g, p.geom, wE, pr.hfac, true, F.Estar);
    deposit(F.g, p.geom, wS, pr.hfac, true, F.Sstar);

    NLStats sp = solve_psi(S, F.g, F.Estar, F.psi, pr.outer_tol, pr.mg_tol, warm);
    NLStats sa = solve_alpha_psi(S, F.g, F.Estar, F.Sstar, F.psi, F.alphapsi,
                                 pr.outer_tol, pr.mg_tol, warm);
    st.outer_psi += sp.outer; st.outer_ap += sa.outer;
    st.cyc_psi   += sp.mg_cycles; st.cyc_ap += sa.mg_cycles;
    st.sec_metric += sp.seconds + sa.seconds;

    F.alpha.assign(F.g.ncell(), 0.0);
    for (size_t c = 0; c < F.g.ncell(); ++c) F.alpha[c] = F.alphapsi[c] / F.psi[c];
    const bool sampled=sample_static_metric_impl(F,p,mw);
    const bool ok=sp.converged && sa.converged && sampled;
    ++st.metric_solves;
    st.metric_solvers_converged=st.metric_solvers_converged && ok;
    return ok;
}

bool finite_vector(const std::vector<double>& v, size_t n) {
    if (v.size()!=n) return false;
    for (double x:v) if (!std::isfinite(x)) return false;
    return true;
}

// Validate the authoritative state without advancing any solve or fixed point.
// Positivity is required only for quantities whose downstream formulae divide
// by them; cohesive EOS pressure/internal energy may legitimately be negative.
bool finite_static_state(const IDResult& R) {
    const size_t N=R.p.n();
    if (N==0) return false;
    const Particles& g=R.p.geom;
    if (!(finite_vector(g.x,N)&&finite_vector(g.y,N)&&finite_vector(g.z,N)&&
          finite_vector(g.m,N)&&finite_vector(g.h,N)&&finite_vector(g.rho,N)&&
          finite_vector(g.u,N)&&finite_vector(g.Pp,N)&&finite_vector(g.rb,N)&&
          finite_vector(R.p.D,N)&&finite_vector(R.p.Sx,N)&&
          finite_vector(R.p.Sy,N)&&finite_vector(R.p.Sz,N)&&
          finite_vector(R.p.tau,N)&&finite_vector(R.p.Omega,N)&&
          finite_vector(R.p.Wlor,N)&&finite_vector(R.p.psi,N)&&
          finite_vector(R.p.alpha,N)&&finite_vector(R.p.gpsix,N)&&
          finite_vector(R.p.gpsiy,N)&&finite_vector(R.p.gpsiz,N)&&
          finite_vector(R.p.galx,N)&&finite_vector(R.p.galy,N)&&
          finite_vector(R.p.galz,N))) return false;
    for (size_t a=0;a<N;++a)
        if (!(g.m[a]>0.0 && g.h[a]>0.0 && g.rho[a]>0.0 && R.p.D[a]>0.0 &&
              R.p.Wlor[a]>=1.0 && R.p.psi[a]>0.0 && R.p.alpha[a]>0.0))
            return false;
    const size_t nc=R.f.g.ncell();
    if (nc==0 || !finite_vector(R.f.psi,nc) ||
        !finite_vector(R.f.alphapsi,nc) || !finite_vector(R.f.alpha,nc) ||
        !finite_vector(R.f.Estar,nc) || !finite_vector(R.f.Sstar,nc))
        return false;
    for (size_t c=0;c<nc;++c)
        if (!(R.f.psi[c]>0.0 && R.f.alpha[c]>0.0)) return false;
    return true;
}

} // anonymous namespace

bool sample_static_metric_from_grid(const MetricGrid& f, RelParticles& p) {
    MetricWork mw;
    return sample_static_metric_impl(f,p,mw);
}

IDResult build_static_id(const TOVStar& s, const IDParams& pr) {
    const auto t0 = std::chrono::steady_clock::now();
    IDResult R;
    IDStats& st = R.st;
    st.gradh_density_required=(pr.flavor==SphFlavor::GradH);
    auto finish_status=[&](bool reached_clean_end) {
        st.finite=finite_static_state(R);
        st.completed_cleanly=reached_clean_end && st.metric_solves>0 &&
            st.metric_solvers_converged &&
            (!st.gradh_density_required ||
             (st.gradh_density_evaluated && st.gradh_density_converged)) &&
            st.fixed_point_converged && st.n_recover_fail==0 &&
            st.primitive_recovery_converged && st.finite;
        st.sec_total=std::chrono::duration<double>(
            std::chrono::steady_clock::now()-t0).count();
    };

    // ---- particles
    if (pr.mass_mode == MassMode::Equal)
        R.p.geom = make_particles(s, pr.Ntarget, pr.nngb);
    else
        R.p.geom = make_particles_equal_volume(s, pr.Ntarget, pr.nngb);
    const size_t N = R.p.n();
    st.N = N;
    {
        double lo = 1e300, hi = 0.0, msum = 0.0, rmax = 0.0;
        for (size_t a = 0; a < N; ++a) {
            lo = std::min(lo, R.p.geom.m[a]); hi = std::max(hi, R.p.geom.m[a]);
            msum += R.p.geom.m[a];
            rmax = std::max(rmax, R.p.geom.rb[a]);
        }
        st.mass_contrast = hi / lo;
        st.M0_particles = msum;
        st.M0_rel_err = std::fabs(msum - s.M0) / s.M0;
        st.r_outermost_over_Rbar = rmax / s.Rbar;
    }

    R.p.psi.assign(N, 1.0); R.p.alpha.assign(N, 1.0);
    R.p.gpsix.assign(N, 0.0); R.p.gpsiy.assign(N, 0.0); R.p.gpsiz.assign(N, 0.0);
    R.p.galx.assign(N, 0.0);  R.p.galy.assign(N, 0.0);  R.p.galz.assign(N, 0.0);
    R.p.Wlor.assign(N, 1.0);
    R.p.Sx.assign(N, 0.0); R.p.Sy.assign(N, 0.0); R.p.Sz.assign(N, 0.0);
    R.p.tau.assign(N, 0.0);

    // A self-bound surface is a finite-density discontinuity.  Calibrate the
    // immutable reference-support volume before the first SPH sum, then seed
    // h at the compatible root.  No branch is entered for the historical
    // default, and no rho/P value is clipped on the enabled path.
    if (pr.finite_surface_support) {
        SurfaceSupportOptions so;
        so.enabled=true;
        so.nngb=pr.nngb;
        so.hmax=pr.hmax_over_Rbar*s.Rbar;
        const bool ok=calibrate_tov_surface_support(
            s,R.p.geom,so,R.p.surface_support,st.surface_support);
        ICHECK(ok && st.surface_support.valid,
               "finite-density surface support calibration failed");
        R.p.geom.h=R.p.surface_support.h_reference;
    }

    // ---- SPH density and smoothing length (metric-independent: rho* is the
    //      conserved density and is a pure sum over the fixed masses)
    {
        const auto ts = std::chrono::steady_clock::now();
        GradHDensityStatus density_status;
        sph_density(R.p, pr.flavor, pr.nngb, pr.hmax_over_Rbar * s.Rbar,
                    pr.h_iters, pr.h_tol, &st.n_h_clamped,0,0.0,0.0,
                    &density_status);
        st.sec_sph += std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - ts).count();
        st.gradh_density_evaluated=density_status.evaluated;
        st.gradh_density_converged=!st.gradh_density_required ||
            (density_status.evaluated &&
             density_status.all_uncapped_converged);
    }
    if (!st.gradh_density_converged) {
        finish_status(false);
        return R;
    }

    // ---- grid
    R.f.g.n = pr.n; R.f.g.L = pr.Lfac * s.Rbar;
    R.f.g.cx = R.f.g.cy = R.f.g.cz = 0.0;
    st.cells_per_radius = s.Rbar / R.f.g.h();
    {
        double lo = 1e300, hi = 0.0;
        for (size_t a = 0; a < N; ++a) {
            lo = std::min(lo, R.p.geom.h[a]); hi = std::max(hi, R.p.geom.h[a]);
        }
        st.h_over_hgrid_min = lo / R.f.g.h();
        st.h_over_hgrid_max = hi / R.f.g.h();
    }
    SolveOptions o; o.tol = pr.mg_tol; o.max_cycles = 80;
    o.bc = OuterBC::Multipole;
    PoissonSolver S(R.f.g, o);
    MetricWork mw;

    // ---- initial primitives: start from the analytic profile (a warm start
    //      for the fixed point, NOT the answer)
    for (size_t a = 0; a < N; ++a) {
        const double rh = std::max(s.rho_at(R.p.geom.rb[a]), 1e-10 * s.rhoc);
        R.p.geom.rho[a] = rh;
        R.p.geom.u[a] = s.eos.u_cold(rh);
        R.p.geom.Pp[a] = s.eos.P_cold(rh);
    }

    // ---- the consistency loop
    //  particles -> sources -> metric -> primitives -> ...
    std::vector<double> psi_prev(N, 0.0);
    std::vector<double> rho_next(N),u_next(N),P_next(N),W_next(N);
    for (int it = 0; it < pr.max_iters; ++it) {
        for (size_t a = 0; a < N; ++a) psi_prev[a] = R.p.psi[a];
        if (!solve_metric_and_interpolate(pr,R.p,R.f,S,st,it>0,mw)) break;

        double dpsi = 0.0, drho = 0.0;
        if (!pr.analytic_primitives) {
            // primitive recovery: static, so W = 1 and rho = D / psi^6
            for (size_t a = 0; a < N; ++a) {
                bool ok = true;
                double rho, u, P, W;
                recover_primitives_cold(s.eos, R.p.D[a], 0.0, 0.0, 0.0,
                                        R.p.psi[a], rho, u, P, W, ok);
                if (!(ok && std::isfinite(rho) && rho>0.0 &&
                      std::isfinite(u) && std::isfinite(P) &&
                      std::isfinite(W) && W>=1.0)) {
                    ++st.n_recover_fail;
                    st.primitive_recovery_converged=false;
                    continue;
                }
                rho_next[a]=rho; u_next[a]=u; P_next[a]=P; W_next[a]=W;
            }
            if (!st.primitive_recovery_converged) break;
            for (size_t a=0;a<N;++a) {
                drho=std::max(drho,std::fabs(rho_next[a]-R.p.geom.rho[a])/
                                    std::max(R.p.geom.rho[a],1e-300));
                R.p.geom.rho[a]=rho_next[a]; R.p.geom.u[a]=u_next[a];
                R.p.geom.Pp[a]=P_next[a]; R.p.Wlor[a]=W_next[a];
            }
        }
        for (size_t a = 0; a < N; ++a)
            dpsi = std::max(dpsi, std::fabs(R.p.psi[a] - psi_prev[a]) / R.p.psi[a]);

        if (!(std::isfinite(dpsi) && std::isfinite(drho))) break;

        st.iters = it + 1;
        st.last_dpsi = dpsi; st.last_drho = drho;
        st.hist_dpsi.push_back(dpsi); st.hist_drho.push_back(drho);
        if (pr.verbose)
            std::printf("    [ID] it %2d  dpsi %.3e  drho %.3e\n", it + 1, dpsi, drho);
        if (dpsi < pr.tol && (pr.analytic_primitives || drho < pr.tol)) {
            st.fixed_point_converged=true;
            break;
        }
    }

    // A failed metric/recovery or an exhausted consistency budget is not a
    // diagnostic primitive state.  Return the status immediately and never
    // derive conserved variables or artifact diagnostics from it.
    if (!st.metric_solvers_converged || !st.primitive_recovery_converged ||
        !st.fixed_point_converged) {
        finish_status(false);
        return R;
    }

    // ---- conserved variables
    for (size_t a = 0; a < N; ++a) {
        R.p.Sx[a] = R.p.Sy[a] = R.p.Sz[a] = 0.0;
        const double p6 = std::pow(R.p.psi[a], 6.0);
        const double rho = R.p.geom.rho[a], u = R.p.geom.u[a], P = R.p.geom.Pp[a];
        const double W = R.p.Wlor[a];
        const double hent = 1.0 + u + ((rho > 0.0) ? P / rho : 0.0);
        R.p.tau[a] = p6 * (rho * hent * W * W - P) - R.p.D[a];
    }

    // ---- diagnostics
    {
        double sd = 0, sn = 0, rmax = 0;
        for (size_t a = 0; a < N; ++a) {
            const double rb = R.p.geom.rb[a];
            const double ex = std::pow(s.psi_at(rb), 6.0) * s.rho_at(rb);
            sd += (R.p.D[a] - ex) * (R.p.D[a] - ex); sn += ex * ex;
            rmax = std::max(rmax, R.p.geom.rho[a]);
        }
        st.rhostar_vs_analytic_l2 = std::sqrt(sd / std::max(sn, 1e-300));
        st.rho_max = rmax;
        st.rho_c_rel_shift = (rmax - s.rhoc) / s.rhoc;
    }
    {
        // ADM mass from the falloff of the solved psi
        double acc = 0.0;
        const double rr = 0.8 * R.f.g.L;
        const double pts[6][3] = {{rr,0,0},{-rr,0,0},{0,rr,0},{0,-rr,0},{0,0,rr},{0,0,-rr}};
        for (int q = 0; q < 6; ++q)
            acc += 2.0 * rr * (trilerp(R.f.g, R.f.psi, pts[q][0], pts[q][1], pts[q][2]) - 1.0);
        st.M_adm_grid = acc / 6.0;
        st.M_adm_rel_err = std::fabs(st.M_adm_grid - s.M) / s.M;
    }
    {
        double s2p = 0, n2p = 0, s2a = 0, n2a = 0;
        const Grid& g = R.f.g;
        for (int i = 0; i < g.n; ++i)
        for (int j = 0; j < g.n; ++j)
        for (int k = 0; k < g.n; ++k) {
            const double x = g.xc(i), y = g.yc(j), z = g.zc(k);
            const double rb = std::sqrt(x * x + y * y + z * z);
            if (rb >= s.Rbar) continue;
            const size_t c = g.idx(i, j, k);
            const double pe = s.psi_at(rb), ae = s.alpha_at(rb);
            s2p += (R.f.psi[c] - pe) * (R.f.psi[c] - pe); n2p += pe * pe;
            s2a += (R.f.alpha[c] - ae) * (R.f.alpha[c] - ae); n2a += ae * ae;
        }
        st.psi_l2_vs_ref = std::sqrt(s2p / std::max(n2p, 1e-300));
        st.alpha_l2_vs_ref = std::sqrt(s2a / std::max(n2a, 1e-300));
    }
    {
        double lo = 1e300, hi = -1e300;
        for (size_t a = 0; a < N; ++a) {
            lo = std::min(lo, R.p.Omega[a]); hi = std::max(hi, R.p.Omega[a]);
        }
        st.omega_min = lo; st.omega_max = hi;
    }
    if (R.p.surface_support.enabled()) {
        // Same-coordinate, same-grid counterfactual.  This is intentionally
        // not a second ID solve and is never committed: it isolates what the
        // support construction changes from what the particle-grid metric
        // changes.  The corrected arm is the actual returned state.
        const BalanceReport corrected=hydrostatic_balance(
            R.p,s,pr.flavor,20,nullptr);
        st.surface_balance_corrected_l2=corrected.l2;
        st.surface_balance_corrected_shell_radial_l2=corrected.shell_radial_l2;
        double corrected_sub_m=0.0,m0=0.0;
        for (size_t a=0;a<N;++a) {
            m0+=R.p.geom.m[a];
            if (R.p.geom.Pp[a]<0.0) corrected_sub_m+=R.p.geom.m[a];
        }
        st.surface_corrected_subsurface_M0_fraction=corrected_sub_m/m0;

        RelParticles raw=R.p;
        raw.surface_support=SurfaceSupportState{};
        sph_density(raw,pr.flavor,pr.nngb,pr.hmax_over_Rbar*s.Rbar,
                    pr.h_iters,pr.h_tol,nullptr);
        double raw_sub_m=0.0;
        for (size_t a=0;a<N;++a) {
            bool ok=true;
            double rho=0.0,u=0.0,P=0.0,W=1.0;
            recover_primitives_cold(s.eos,raw.D[a],0.0,0.0,0.0,
                                    raw.psi[a],rho,u,P,W,ok);
            ICHECK(ok,"raw surface counterfactual recovery failed at %llu",
                   (unsigned long long)a);
            raw.geom.rho[a]=rho; raw.geom.u[a]=u; raw.geom.Pp[a]=P;
            raw.Wlor[a]=W;
            if (P<0.0) raw_sub_m+=raw.geom.m[a];
        }
        const BalanceReport raw_balance=hydrostatic_balance(
            raw,s,pr.flavor,20,nullptr);
        st.surface_balance_raw_counterfactual_l2=raw_balance.l2;
        st.surface_balance_raw_counterfactual_shell_radial_l2=
            raw_balance.shell_radial_l2;
        st.surface_raw_counterfactual_subsurface_M0_fraction=raw_sub_m/m0;
    }
    finish_status(true);
    return R;
}

// ------------------------------------------------------- static union reclose
namespace {

double vector_change_rel(const std::vector<double>& now,
                         const std::vector<double>& before) {
    if (now.size()!=before.size()) return std::numeric_limits<double>::infinity();
    long double num=0.0L,den=0.0L;
    for (size_t i=0;i<now.size();++i) {
        if (!std::isfinite(now[i]) || !std::isfinite(before[i]))
            return std::numeric_limits<double>::infinity();
        const long double d=(long double)now[i]-(long double)before[i];
        num+=d*d;
        den+=(long double)now[i]*(long double)now[i];
    }
    return std::sqrt((double)(num/std::max(den,1.0e-600L)));
}

double static_source_closure(const IDParams& pr,const RelParticles& p,
                             const MetricGrid& f) {
    const size_t N=p.n(),nc=f.g.ncell();
    if (N==0 || f.Estar.size()!=nc || f.Sstar.size()!=nc)
        return std::numeric_limits<double>::infinity();
    std::vector<double> wE(N),wS(N),E,S;
    for (size_t a=0;a<N;++a) {
        const double rho=p.geom.rho[a],W=p.Wlor[a];
        if (!(std::isfinite(rho)&&rho>0.0&&std::isfinite(W)&&W>0.0&&
              std::isfinite(p.geom.u[a])&&std::isfinite(p.geom.Pp[a])))
            return std::numeric_limits<double>::infinity();
        const double h=1.0+p.geom.u[a]+p.geom.Pp[a]/rho;
        wE[a]=(rho*h*W*W-p.geom.Pp[a])/(rho*W);
        wS[a]=3.0*p.geom.Pp[a]/(rho*W);
        if (!(std::isfinite(wE[a])&&std::isfinite(wS[a])))
            return std::numeric_limits<double>::infinity();
    }
    deposit(f.g,p.geom,wE,pr.hfac,true,E);
    deposit(f.g,p.geom,wS,pr.hfac,true,S);
    if (E.size()!=nc || S.size()!=nc)
        return std::numeric_limits<double>::infinity();
    long double num=0.0L,den=0.0L;
    for (size_t c=0;c<nc;++c) {
        if (!(std::isfinite(E[c])&&std::isfinite(S[c])&&
              std::isfinite(f.Estar[c])&&std::isfinite(f.Sstar[c])))
            return std::numeric_limits<double>::infinity();
        const long double de=(long double)E[c]-(long double)f.Estar[c];
        const long double ds=(long double)S[c]-(long double)f.Sstar[c];
        num+=de*de+ds*ds;
        den+=(long double)E[c]*(long double)E[c]+(long double)S[c]*(long double)S[c];
    }
    return std::sqrt((double)(num/std::max(den,1.0e-600L)));
}

bool recover_static_material(RelParticles& p,const HybridEOS& eos0,
                             const HybridEOS* eos1,
                             StaticRecloseStats& rs) {
    const size_t N=p.n();
    if (N==0 || (eos1 && p.species.size()!=N)) return false;
    if (eos1) for (unsigned char s:p.species) if (s>1) return false;
    p.Sx.assign(N,0.0); p.Sy.assign(N,0.0); p.Sz.assign(N,0.0);
    p.Wlor.assign(N,1.0); p.tau.resize(N);
    for (size_t a=0;a<N;++a) {
        const HybridEOS& eos=(eos1 && p.species[a]==1)?*eos1:eos0;
        bool ok=true; double rho=0.0,u=0.0,P=0.0,W=1.0;
        recover_primitives_cold(eos,p.D[a],0.0,0.0,0.0,
                                p.psi[a],rho,u,P,W,ok);
        if (!ok) ++rs.recover_failures;
        p.geom.rho[a]=rho; p.geom.u[a]=u; p.geom.Pp[a]=P;
        p.Wlor[a]=1.0;
        const double ps2=p.psi[a]*p.psi[a];
        const double ps6=ps2*ps2*ps2;
        const double h=eos.cohesive()?eos.h(rho,u)
            :1.0+u+((rho>0.0)?P/rho:0.0);
        p.tau[a]=ps6*(rho*h-P)-p.D[a];
        if (!(std::isfinite(rho)&&rho>0.0&&std::isfinite(u)&&
              std::isfinite(P)&&std::isfinite(h)&&h>0.0&&
              std::isfinite(p.tau[a]))) return false;
    }
    return rs.recover_failures==0;
}

bool reclose_material(IDResult& R,const HybridEOS& eos0,
                      const HybridEOS* eos1,const IDParams& pr,
                      double hmax_absolute,size_t hmax_split,
                      double hmax_A,double hmax_B,
                      StaticRecloseStats& rs) {
    const size_t N=R.p.n();
    if (N==0 || !std::isfinite(hmax_absolute) || !(hmax_absolute>0.0) ||
        (eos1 && R.p.species.size()!=N) ||
        (hmax_split>0 && (hmax_split>=N || !std::isfinite(hmax_A) ||
                          !(hmax_A>0.0) || !std::isfinite(hmax_B) ||
                          !(hmax_B>0.0)))) return false;
    const std::vector<double> rho_before=R.p.geom.rho;
    int nh=0;
    sph_density(R.p,pr.flavor,pr.nngb,hmax_absolute,
                pr.h_iters,pr.h_tol,&nh,hmax_split,hmax_A,hmax_B);
    rs.h_clamped=nh;
    if (!sample_static_metric_from_grid(R.f,R.p) ||
        !recover_static_material(R.p,eos0,eos1,rs)) return false;
    rs.density_change_rel=vector_change_rel(R.p.geom.rho,rho_before);
    rs.source_closure_rel=static_source_closure(pr,R.p,R.f);
    rs.passes=1;
    rs.metric_solvers_converged=true; // no solve; cached field was validated
    rs.finite=rs.recover_failures==0 &&
              std::isfinite(rs.density_change_rel) &&
              std::isfinite(rs.source_closure_rel);
    return rs.finite;
}

void finish_reclose_stats(const IDParams& pr,const std::vector<double>& psi0,
                          const std::vector<double>& rho0,IDResult& R,
                          StaticRecloseStats& rs) {
    rs.particle_metric_change_rel=vector_change_rel(R.p.psi,psi0);
    rs.density_change_rel=vector_change_rel(R.p.geom.rho,rho0);
    rs.source_closure_rel=static_source_closure(pr,R.p,R.f);
    rs.finite=rs.recover_failures==0 &&
              std::isfinite(rs.particle_metric_change_rel) &&
              std::isfinite(rs.density_change_rel) &&
              std::isfinite(rs.source_closure_rel);
}

} // namespace

StaticRecloseStats reclose_static_state(IDResult& R, const HybridEOS& eos,
                                        const IDParams& pr,
                                        double hmax_absolute, int passes,
                                        size_t hmax_split,
                                        double hmax_A, double hmax_B) {
    StaticRecloseStats rs;
    if (passes <= 0 || R.p.n() == 0 || !std::isfinite(hmax_absolute) ||
        !(hmax_absolute > 0.0)) return rs;
    if (hmax_split>0 &&
        (hmax_split>=R.p.n() || !std::isfinite(hmax_A) || !(hmax_A>0.0) ||
         !std::isfinite(hmax_B) || !(hmax_B>0.0))) return rs;
    SolveOptions o; o.tol = pr.mg_tol; o.max_cycles = 80;
    o.bc = OuterBC::Multipole;
    PoissonSolver S(R.f.g, o);
    MetricWork mw;
    IDStats dummy;
    StaticRecloseStats pre;
    if (!reclose_material(R,eos,nullptr,pr,hmax_absolute,hmax_split,
                          hmax_A,hmax_B,pre)) return rs;
    rs.h_clamped=pre.h_clamped;
    rs.recover_failures=pre.recover_failures;
    rs.metric_solvers_converged=true;
    for (int k=0;k<passes;++k) {
        const std::vector<double> psi_before=R.p.psi;
        const std::vector<double> rho_before=R.p.geom.rho;
        rs.metric_solvers_converged =
            solve_metric_and_interpolate(pr,R.p,R.f,S,dummy,k>0,mw) &&
            rs.metric_solvers_converged;
        ++rs.metric_solves;
        recover_static_material(R.p,eos,nullptr,rs);
        ++rs.passes;
        if (k==passes-1)
            finish_reclose_stats(pr,psi_before,rho_before,R,rs);
    }
    return rs;
}

StaticRecloseStats reclose_static_state_mixed(
        IDResult& R, const HybridEOS& eos0, const HybridEOS& eos1,
        const IDParams& pr, double hmax_absolute, int passes,
        size_t hmax_split, double hmax_A, double hmax_B) {
    StaticRecloseStats rs;
    const size_t N=R.p.n();
    if (passes <= 0 || N == 0 || !std::isfinite(hmax_absolute) ||
        !(hmax_absolute > 0.0) || R.p.species.size()!=N) return rs;
    for (size_t a=0;a<N;++a)
        if (R.p.species[a]>1) return rs;
    if (hmax_split>0 &&
        (hmax_split>=N || !std::isfinite(hmax_A) || !(hmax_A>0.0) ||
         !std::isfinite(hmax_B) || !(hmax_B>0.0))) return rs;

    SolveOptions o; o.tol = pr.mg_tol; o.max_cycles = 80;
    o.bc = OuterBC::Multipole;
    PoissonSolver S(R.f.g, o);
    MetricWork mw;
    IDStats dummy;
    StaticRecloseStats pre;
    if (!reclose_material(R,eos0,&eos1,pr,hmax_absolute,hmax_split,
                          hmax_A,hmax_B,pre)) return rs;
    rs.h_clamped=pre.h_clamped;
    rs.recover_failures=pre.recover_failures;
    rs.metric_solvers_converged=true;
    for (int k=0;k<passes;++k) {
        const std::vector<double> psi_before=R.p.psi;
        const std::vector<double> rho_before=R.p.geom.rho;
        rs.metric_solvers_converged =
            solve_metric_and_interpolate(pr,R.p,R.f,S,dummy,k>0,mw) &&
            rs.metric_solvers_converged;
        ++rs.metric_solves;
        recover_static_material(R.p,eos0,&eos1,rs);
        ++rs.passes;
        if (k==passes-1)
            finish_reclose_stats(pr,psi_before,rho_before,R,rs);
    }
    return rs;
}

StaticRecloseStats reclose_static_material_on_cached_metric(
    IDResult& R,const HybridEOS& eos,const IDParams& pr,
    double hmax_absolute,size_t hmax_split,double hmax_A,double hmax_B) {
    StaticRecloseStats rs;
    reclose_material(R,eos,nullptr,pr,hmax_absolute,hmax_split,hmax_A,hmax_B,rs);
    return rs;
}

StaticRecloseStats reclose_static_material_on_cached_metric_mixed(
    IDResult& R,const HybridEOS& eos0,const HybridEOS& eos1,
    const IDParams& pr,double hmax_absolute,size_t hmax_split,
    double hmax_A,double hmax_B) {
    StaticRecloseStats rs;
    reclose_material(R,eos0,&eos1,pr,hmax_absolute,hmax_split,hmax_A,hmax_B,rs);
    return rs;
}

// ---------------------------------------------------------------- relaxation
RelaxStats relax_to_equilibrium(IDResult& R, const TOVStar& s,
                                const IDParams& pr, const RelaxParams& rp) {
    RelaxStats rs;
    const auto t0 = std::chrono::steady_clock::now();
    const size_t N = R.p.n();
    rs.gradh_density_required=(pr.flavor==SphFlavor::GradH);
    if (rp.steps <= 0 || rp.metric_every <= 0 || N==0) {
        rs.finite=finite_static_state(R);
        return rs;
    }

    const double tdyn = std::sqrt(s.Rbar * s.Rbar * s.Rbar / s.M);
    const double tau  = rp.tau_over_tdyn * tdyn;

    std::vector<double> sx(N, 0.0), sy(N, 0.0), sz(N, 0.0);      // s_i = h u_i
    std::vector<double> x0(R.p.geom.x), y0(R.p.geom.y), z0(R.p.geom.z);
    std::vector<double> rho_next(N),u_next(N),P_next(N),W_next(N),tau_next(N);
    auto finish_status=[&](bool reached_clean_end) {
        double md=0.0;
        for (size_t a=0;a<N;++a) {
            const double dx=R.p.geom.x[a]-x0[a];
            const double dy=R.p.geom.y[a]-y0[a];
            const double dz=R.p.geom.z[a]-z0[a];
            md=std::max(md,std::sqrt(dx*dx+dy*dy+dz*dz));
        }
        rs.max_disp_over_Rbar=md/s.Rbar;
        rs.finite=finite_static_state(R);
        rs.completed_cleanly=reached_clean_end &&
            rs.requested_steps_completed && rs.final_reclosure_completed &&
            rs.metric_solves>0 && rs.metric_solvers_converged &&
            (!rs.gradh_density_required ||
             (rs.gradh_density_evaluated && rs.gradh_density_converged)) &&
            rs.n_recover_fail==0 && rs.primitive_recovery_converged &&
            rs.n_sound_speed_fail==0 && rs.sound_speeds_admissible &&
            rs.finite;
        rs.seconds=std::chrono::duration<double>(
            std::chrono::steady_clock::now()-t0).count();
    };

    SolveOptions o; o.tol = pr.mg_tol; o.max_cycles = 80; o.bc = OuterBC::Multipole;
    PoissonSolver S(R.f.g, o);
    MetricWork mw;
    IDStats dummy;

    std::vector<double> fpx, fpy, fpz, fmx, fmy, fmz;
    double t = 0.0;
    for (int step = 0; step < rp.steps; ++step) {
        if (step % rp.metric_every == 0) {
            const bool metric_ok=solve_metric_and_interpolate(
                pr,R.p,R.f,S,dummy,step>0,mw);
            ++rs.metric_solves;
            rs.metric_solvers_converged=
                rs.metric_solvers_converged && metric_ok;
            if (!metric_ok) break;
        }
        // density / h, then primitives from the current metric
        GradHDensityStatus density_status;
        sph_density(R.p, pr.flavor, pr.nngb, pr.hmax_over_Rbar * s.Rbar,
                    pr.h_iters, pr.h_tol, nullptr,0,0.0,0.0,
                    &density_status);
        rs.gradh_density_evaluated=
            rs.gradh_density_evaluated || density_status.evaluated;
        if (rs.gradh_density_required &&
            !(density_status.evaluated &&
              density_status.all_uncapped_converged)) {
            rs.gradh_density_converged=false;
            break;
        }
        for (size_t a = 0; a < N; ++a) {
            bool ok = true; double rho, u, P, W;
            recover_primitives_cold(s.eos, R.p.D[a], R.p.Sx[a], R.p.Sy[a],
                                    R.p.Sz[a], R.p.psi[a], rho, u, P, W, ok);
            if (!(ok && std::isfinite(rho) && rho>0.0 &&
                  std::isfinite(u) && std::isfinite(P) &&
                  std::isfinite(W) && W>=1.0)) {
                ++rs.n_recover_fail;
                rs.primitive_recovery_converged=false;
                continue;
            }
            {   // |v| = sqrt(1 - 1/W^2), the quantity the review's 0.65 c
                // divergence threshold refers to
                const double vv = (W > 1.0) ? std::sqrt(1.0 - 1.0 / (W * W)) : 0.0;
                if (vv > rs.max_v_over_c) rs.max_v_over_c = vv;
            }
            rho_next[a]=rho; u_next[a]=u; P_next[a]=P; W_next[a]=W;
        }
        if (!rs.primitive_recovery_converged) break;
        for (size_t a=0;a<N;++a) {
            R.p.geom.rho[a]=rho_next[a]; R.p.geom.u[a]=u_next[a];
            R.p.geom.Pp[a]=P_next[a]; R.p.Wlor[a]=W_next[a];
        }
        static_forces(R.p, pr.flavor, fpx, fpy, fpz, fmx, fmy, fmz, nullptr);

        // Timestep from the relativistic cold sound speed.  KIND-DISPATCHED,
        // and that is not cosmetic in either direction:
        //   Poly           cs^2 = Gamma P/(rho h) is the closed form, and it is
        //                  kept as this literal expression in this float order.
        //                  dt feeds a damped relaxation whose particle
        //                  trajectory depends on it, so a last-ulp change in
        //                  cs2 is a different (equally valid, but different)
        //                  relaxed configuration -- and the L2/L3/L5/BU
        //                  receipts and the shipped idcaches were produced with
        //                  this one.
        //   every other    Gamma is not a property of the EOS at all (for a
        //                  piecewise polytrope it is a per-segment exponent and
        //                  HybridEOS::Gamma is an unrelated leftover field), so
        //                  the closed form would be silently wrong.  Use the
        //                  EOS's own relativistic cs^2 at the recovered state,
        //                  which is the same quantity to roundoff on Poly.
        double dt = 1e300;
        for (size_t a = 0; a < N; ++a) {
            const double rho = std::max(R.p.geom.rho[a], 1e-300);
            const double hent = 1.0 + R.p.geom.u[a] + R.p.geom.Pp[a] / rho;
            const double cs2 = (s.eos.kind == EosKind::Poly)
                ? s.eos.Gamma * R.p.geom.Pp[a] / (rho * hent)
                : s.eos.cs2(rho, R.p.geom.u[a]);
            if (!valid_relativistic_cs2(cs2)) {
                ++rs.n_sound_speed_fail;
                rs.sound_speeds_admissible=false;
                break;
            }
            // A zero/sub-floor physical sound speed is valid.  The floor is
            // only a pseudo-timestep denominator after physical admission; an
            // acausal/nonfinite value is never projected back into range.
            const double cs2_dt=std::max(cs2,1e-8);
            dt=std::min(dt,rp.courant*R.p.geom.h[a]/std::sqrt(cs2_dt));
        }
        if (!rs.sound_speeds_admissible) break;
        double dvrms = 0.0;
        for (size_t a = 0; a < N; ++a) {
            sx[a] = (sx[a] + dt * (fpx[a] + fmx[a])) / (1.0 + dt / tau);
            sy[a] = (sy[a] + dt * (fpy[a] + fmy[a])) / (1.0 + dt / tau);
            sz[a] = (sz[a] + dt * (fpz[a] + fmz[a])) / (1.0 + dt / tau);
            const double rho = std::max(R.p.geom.rho[a], 1e-300);
            const double hent = 1.0 + R.p.geom.u[a] + R.p.geom.Pp[a] / rho;
            const double ux = sx[a] / hent, uy = sy[a] / hent, uz = sz[a] / hent;
            const double p4 = std::pow(R.p.psi[a], 4.0);
            const double u2 = (ux * ux + uy * uy + uz * uz) / p4;
            const double W = std::sqrt(1.0 + u2);
            const double vx = ux / (p4 * W), vy = uy / (p4 * W), vz = uz / (p4 * W);
            R.p.geom.x[a] += dt * vx;
            R.p.geom.y[a] += dt * vy;
            R.p.geom.z[a] += dt * vz;
            R.p.geom.rb[a] = std::sqrt(R.p.geom.x[a] * R.p.geom.x[a] +
                                       R.p.geom.y[a] * R.p.geom.y[a] +
                                       R.p.geom.z[a] * R.p.geom.z[a]);
            R.p.Sx[a] = R.p.D[a] * sx[a] * W;   // psi^6 rho h W^2 v_i
            R.p.Sy[a] = R.p.D[a] * sy[a] * W;
            R.p.Sz[a] = R.p.D[a] * sz[a] * W;
            dvrms += (vx * vx + vy * vy + vz * vz) * std::pow(R.p.psi[a], 4.0);
        }
        t += dt;
        ++rs.steps;
        if ((step % rp.metric_every) == rp.metric_every - 1 || step == rp.steps - 1) {
            BalanceReport B = hydrostatic_balance(R.p, s, pr.flavor, 20, nullptr);
            rs.balance_l2_history.push_back(B.l2);
            rs.dv_history.push_back(std::sqrt(dvrms / N));
            if (rp.verbose)
                std::printf("    [relax] step %4d  t/tdyn %.3f  balance L2 %.4e"
                            "  vrms %.3e\n", step + 1, t / tdyn, B.l2,
                            std::sqrt(dvrms / N));
        }
    }
    rs.requested_steps_completed=(rs.steps==rp.steps);
    if (!rs.requested_steps_completed || !rs.metric_solvers_converged ||
        !rs.gradh_density_converged || !rs.primitive_recovery_converged ||
        !rs.sound_speeds_admissible) {
        rs.t_end=t;
        finish_status(false);
        return rs;
    }
    // final metric + primitives so the returned state is consistent again
    const bool final_metric_ok=
        solve_metric_and_interpolate(pr,R.p,R.f,S,dummy,true,mw);
    ++rs.metric_solves;
    rs.metric_solvers_converged=
        rs.metric_solvers_converged && final_metric_ok;
    if (!final_metric_ok) {
        rs.t_end=t;
        finish_status(false);
        return rs;
    }
    GradHDensityStatus final_density_status;
    sph_density(R.p, pr.flavor, pr.nngb, pr.hmax_over_Rbar * s.Rbar,
                pr.h_iters, pr.h_tol, nullptr,0,0.0,0.0,
                &final_density_status);
    rs.gradh_density_evaluated=
        rs.gradh_density_evaluated || final_density_status.evaluated;
    if (rs.gradh_density_required &&
        !(final_density_status.evaluated &&
          final_density_status.all_uncapped_converged)) {
        rs.gradh_density_converged=false;
        rs.t_end=t;
        finish_status(false);
        return rs;
    }
    for (size_t a = 0; a < N; ++a) {
        bool ok = true; double rho, u, P, W;
        recover_primitives_cold(s.eos, R.p.D[a], 0.0, 0.0, 0.0, R.p.psi[a],
                                rho, u, P, W, ok);
        if (!(ok && std::isfinite(rho) && rho>0.0 &&
              std::isfinite(u) && std::isfinite(P) &&
              std::isfinite(W) && W>=1.0)) {
            ++rs.n_recover_fail;
            rs.primitive_recovery_converged=false;
            continue;
        }
        const double p6 = std::pow(R.p.psi[a], 6.0);
        const double hent = 1.0 + u + ((rho > 0.0) ? P / rho : 0.0);
        const double tau=p6*(rho*hent-P)-R.p.D[a];
        if (!std::isfinite(tau)) {
            ++rs.n_recover_fail;
            rs.primitive_recovery_converged=false;
            continue;
        }
        rho_next[a]=rho; u_next[a]=u; P_next[a]=P; W_next[a]=1.0;
        tau_next[a]=tau;
    }
    if (!rs.primitive_recovery_converged) {
        rs.t_end=t;
        finish_status(false);
        return rs;
    }
    for (size_t a = 0; a < N; ++a) {
        R.p.geom.rho[a]=rho_next[a]; R.p.geom.u[a]=u_next[a];
        R.p.geom.Pp[a]=P_next[a]; R.p.Wlor[a]=W_next[a];
        R.p.Sx[a]=R.p.Sy[a]=R.p.Sz[a]=0.0; R.p.tau[a]=tau_next[a];
    }
    rs.final_reclosure_completed=true;
    rs.t_end = t;
    finish_status(true);
    return rs;
}

} // namespace xcfc
