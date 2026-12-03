// =============================================================================
// xcfc_vector.cpp — implementation.  See xcfc_vector.hpp for the derivation,
// the route decision, and the pre-registered composition residual.
// =============================================================================
#include "xcfc_vector.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <vector>
#include <cstring>

namespace xcfc {

// --------------------------------------------------------------- operators
//
// Centred differences, one-sided in the outermost cell.  One-sided is the same
// fallback src/xcfc_tov.cpp:663-688 uses for grad_field, and it is why the
// commutation that makes the exact-divergence route exact is INTERIOR-ONLY:
// the composition residual is O(h^2) inside and O(h) in the single boundary
// cell, so every norm that judges the method must exclude that layer.

static inline double d1(const double* f, size_t im, size_t i0, size_t ip,
                        int lo_edge, int hi_edge, double h)
{
    if (lo_edge) return (f[ip] - f[i0]) / h;        // one-sided, low face
    if (hi_edge) return (f[i0] - f[im]) / h;        // one-sided, high face
    return (f[ip] - f[im]) / (2.0 * h);             // centred
}

void gradient_component(const Grid& g, const double* f, int dir, double* out)
{
    const int n = g.n;
    const double h = g.h();
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                const size_t c = g.idx(i, j, k);
                size_t im = c, ip = c;
                int lo = 0, hi = 0;
                if (dir == 0) {
                    lo = (i == 0); hi = (i == n - 1);
                    im = g.idx(lo ? i : i - 1, j, k);
                    ip = g.idx(hi ? i : i + 1, j, k);
                } else if (dir == 1) {
                    lo = (j == 0); hi = (j == n - 1);
                    im = g.idx(i, lo ? j : j - 1, k);
                    ip = g.idx(i, hi ? j : j + 1, k);
                } else {
                    lo = (k == 0); hi = (k == n - 1);
                    im = g.idx(i, j, lo ? k : k - 1);
                    ip = g.idx(i, j, hi ? k : k + 1);
                }
                out[c] = d1(f, im, c, ip, lo, hi, h);
            }
}

void divergence(const Grid& g, const double* const Vx,
                const double* Vy, const double* Vz, double* out)
{
    const int n = g.n;
    const double h = g.h();
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                const size_t c = g.idx(i, j, k);
                const int lox = (i == 0), hix = (i == n - 1);
                const int loy = (j == 0), hiy = (j == n - 1);
                const int loz = (k == 0), hiz = (k == n - 1);
                const double dx = d1(Vx, g.idx(lox ? i : i - 1, j, k), c,
                                     g.idx(hix ? i : i + 1, j, k), lox, hix, h);
                const double dy = d1(Vy, g.idx(i, loy ? j : j - 1, k), c,
                                     g.idx(i, hiy ? j : j + 1, k), loy, hiy, h);
                const double dz = d1(Vz, g.idx(i, j, loz ? k : k - 1), c,
                                     g.idx(i, j, hiz ? k : k + 1), loz, hiz, h);
                out[c] = dx + dy + dz;
            }
}

// Apply -G^T without scatter writes.  G is exactly the matrix implemented by
// d1 above: centred in the interior and first-order one-sided on the two outer
// rows.  Deriving this from the rows of G (rather than selecting another
// plausible boundary stencil for D) makes the volume inner-product identity
//     <G f,V> + <f,D V> = 0
// hold to roundoff on the complete finite grid.
static inline size_t axis_idx(const Grid& g, int dir, int q,
                              int i, int j, int k)
{
    return dir == 0 ? g.idx(q, j, k)
         : dir == 1 ? g.idx(i, q, k)
                    : g.idx(i, j, q);
}

static inline double minus_d1_transpose(const Grid& g, const double* v,
                                         int dir, int i, int j, int k)
{
    const int n = g.n;
    const int p = dir == 0 ? i : dir == 1 ? j : k;
    const double ih = 1.0 / g.h();
    double z = 0.0;

    // Diagonal entries occur only in G's two one-sided boundary rows.
    if (p == 0)     z += ih * v[axis_idx(g, dir, 0, i, j, k)];
    if (p == n - 1) z -= ih * v[axis_idx(g, dir, n - 1, i, j, k)];

    // Row q=p-1 differentiates through column p with a positive coefficient.
    if (p > 0) {
        const int q = p - 1;
        const double w = (q == 0) ? ih : 0.5 * ih;
        z -= w * v[axis_idx(g, dir, q, i, j, k)];
    }
    // Row q=p+1 differentiates through column p with a negative coefficient.
    if (p + 1 < n) {
        const int q = p + 1;
        const double w = (q == n - 1) ? -ih : -0.5 * ih;
        z -= w * v[axis_idx(g, dir, q, i, j, k)];
    }
    return z;
}

void divergence_adjoint(const Grid& g, const double* const Vx,
                        const double* Vy, const double* Vz, double* out)
{
    const int n = g.n;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                const size_t c = g.idx(i, j, k);
                out[c] = minus_d1_transpose(g, Vx, 0, i, j, k)
                       + minus_d1_transpose(g, Vy, 1, i, j, k)
                       + minus_d1_transpose(g, Vz, 2, i, j, k);
            }
}

// The COMPACT 7-point Laplacian — the operator src/xcfc.cpp actually inverts.
// Exposed so V1 can measure the composition residual against the collocated
// operator rather than against a reconstruction of it.  Outermost cells are
// left at zero and are excluded from the norms (no ghost data is available
// here; the solver keeps its own padded arrays privately).
void laplacian7(const Grid& g, const double* f, double* out)
{
    const int n = g.n;
    const double ih2 = 1.0 / (g.h() * g.h());
    std::memset(out, 0, g.ncell() * sizeof(double));
#pragma omp parallel for schedule(static)
    for (int i = 1; i < n - 1; ++i)
        for (int j = 1; j < n - 1; ++j)
            for (int k = 1; k < n - 1; ++k) {
                const size_t c = g.idx(i, j, k);
                out[c] = ih2 * (f[g.idx(i - 1, j, k)] + f[g.idx(i + 1, j, k)] +
                                f[g.idx(i, j - 1, k)] + f[g.idx(i, j + 1, k)] +
                                f[g.idx(i, j, k - 1)] + f[g.idx(i, j, k + 1)] -
                                6.0 * f[c]);
            }
}

static inline double homogeneous_ghost_multiplier(const Grid& g, OuterBC bc,
                                                   int dir, int side,
                                                   int i, int j, int k)
{
    if (bc != OuterBC::Robin) return -1.0;
    const double x = g.xc(i) - g.cx;
    const double y = g.yc(j) - g.cy;
    const double z = g.zc(k) - g.cz;
    double X[3] = {x, y, z};
    X[dir] = side == 0 ? -g.L : g.L;
    const double r2 = X[0] * X[0] + X[1] * X[1] + X[2] * X[2];
    const double c = r2 > 0.0 ? g.L * g.h() / (2.0 * r2) : 0.0;
    return (1.0 - c) / (1.0 + c);
}

void laplacian7_homogeneous(const Grid& g, const double* f, OuterBC bc,
                            double* out)
{
    const int n = g.n;
    const double ih2 = 1.0 / (g.h() * g.h());
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k) {
                const size_t c = g.idx(i, j, k);
                const double xm = i > 0 ? f[g.idx(i - 1, j, k)]
                    : homogeneous_ghost_multiplier(g, bc, 0, 0, i, j, k) * f[c];
                const double xp = i + 1 < n ? f[g.idx(i + 1, j, k)]
                    : homogeneous_ghost_multiplier(g, bc, 0, 1, i, j, k) * f[c];
                const double ym = j > 0 ? f[g.idx(i, j - 1, k)]
                    : homogeneous_ghost_multiplier(g, bc, 1, 0, i, j, k) * f[c];
                const double yp = j + 1 < n ? f[g.idx(i, j + 1, k)]
                    : homogeneous_ghost_multiplier(g, bc, 1, 1, i, j, k) * f[c];
                const double zm = k > 0 ? f[g.idx(i, j, k - 1)]
                    : homogeneous_ghost_multiplier(g, bc, 2, 0, i, j, k) * f[c];
                const double zp = k + 1 < n ? f[g.idx(i, j, k + 1)]
                    : homogeneous_ghost_multiplier(g, bc, 2, 1, i, j, k) * f[c];
                out[c] = ih2 * (xm + xp + ym + yp + zm + zp - 6.0 * f[c]);
            }
}

void apply_vector_operator_homogeneous(const Grid& g, OuterBC bc,
                                       const double* const X[3],
                                       double* const out[3])
{
    const size_t N = g.ncell();
    std::vector<double> D(N), gd(N);
    divergence_adjoint(g, X[0], X[1], X[2], D.data());
    for (int dir = 0; dir < 3; ++dir) {
        laplacian7_homogeneous(g, X[dir], bc, out[dir]);
        gradient_component(g, D.data(), dir, gd.data());
#pragma omp parallel for schedule(static)
        for (long long cc = 0; cc < (long long)N; ++cc)
            out[dir][(size_t)cc] += gd[(size_t)cc] / 3.0;
    }
}

// ------------------------------------------------------------------- solve
VectorSolveStats solve_vector_poisson(const Grid& g, PoissonSolver& ps,
                                      const double* const S[3],
                                      double* const X[3], double* Dout)
{
    VectorSolveStats st;
    const size_t N = g.ncell();
    std::vector<double> work(N), D(N, 0.0), rhs(N);

    // ---- step (1):  Lap D = (3/4) div S.
    // The source is a divergence, so its monopole vanishes identically and the
    // field decays faster than 1/r; this is the case OuterBC::Multipole's
    // explicit dipole was written for (src/xcfc.hpp:97-101).
    divergence(g, S[0], S[1], S[2], work.data());
    for (size_t c = 0; c < N; ++c) rhs[c] = 0.75 * work[c];
    st.d = ps.solve(rhs.data(), D.data());

    // ---- step (2):  Lap X^i = S^i - (1/3) d^i D,  three independent solves.
    st.converged = st.d.converged;
    for (int dir = 0; dir < 3; ++dir) {
        gradient_component(g, D.data(), dir, work.data());
        for (size_t c = 0; c < N; ++c) rhs[c] = S[dir][c] - work[c] / 3.0;
        st.comp[dir] = ps.solve(rhs.data(), X[dir]);
        st.converged = st.converged && st.comp[dir].converged;
    }

    st.cycles_total = st.d.cycles + st.comp[0].cycles + st.comp[1].cycles +
                      st.comp[2].cycles;
    st.seconds_total = st.d.seconds + st.comp[0].seconds + st.comp[1].seconds +
                       st.comp[2].seconds;
    if (Dout) std::memcpy(Dout, D.data(), N * sizeof(double));
    return st;
}

// ---------------------------------------------------------------- hatA
// Component order for the 6 independent entries: xx, yy, zz, xy, xz, yz.
static const int HA_XX = 0, HA_YY = 1, HA_ZZ = 2, HA_XY = 3, HA_XZ = 4, HA_YZ = 5;

void build_hatA(const Grid& g, const double* const X[3], double* const hatA[6])
{
    const size_t N = g.ncell();
    std::vector<double> d[3][3];               // d[i][j] = d_i X^j
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            d[i][j].resize(N);
            gradient_component(g, X[j], i, d[i][j].data());
        }
    for (size_t c = 0; c < N; ++c) {
        const double div = d[0][0][c] + d[1][1][c] + d[2][2][c];
        const double t = (2.0 / 3.0) * div;
        hatA[HA_XX][c] = 2.0 * d[0][0][c] - t;
        hatA[HA_YY][c] = 2.0 * d[1][1][c] - t;
        hatA[HA_ZZ][c] = 2.0 * d[2][2][c] - t;
        hatA[HA_XY][c] = d[0][1][c] + d[1][0][c];   // off-diagonals: no trace part
        hatA[HA_XZ][c] = d[0][2][c] + d[2][0][c];
        hatA[HA_YZ][c] = d[1][2][c] + d[2][1][c];
    }
}

void hatA_squared(const Grid& g, const double* const hatA[6], double* out)
{
    const size_t N = g.ncell();
#pragma omp parallel for schedule(static)
    for (long long cc = 0; cc < (long long)N; ++cc) {
        const size_t c = (size_t)cc;
        out[c] = hatA[HA_XX][c] * hatA[HA_XX][c]
               + hatA[HA_YY][c] * hatA[HA_YY][c]
               + hatA[HA_ZZ][c] * hatA[HA_ZZ][c]
               + 2.0 * (hatA[HA_XY][c] * hatA[HA_XY][c]     // off-diagonals twice:
                      + hatA[HA_XZ][c] * hatA[HA_XZ][c]     // the tensor is
                      + hatA[HA_YZ][c] * hatA[HA_YZ][c]);   // symmetric
    }
}

void beta_source(const Grid& g, const double* const hatA[6],
                 const double* alpha, const double* psi, double* const out[3])
{
    const size_t N = g.ncell();
    // 2 alpha psi^-6 hatA^ij, then d_j of it.  The coefficient is folded in
    // BEFORE differentiating, as eq. (33) writes it -- moving the derivative
    // inside would drop the d_j(alpha psi^-6) term entirely.
    static const int MAP[3][3] = {{HA_XX, HA_XY, HA_XZ},
                                  {HA_XY, HA_YY, HA_YZ},
                                  {HA_XZ, HA_YZ, HA_ZZ}};
    std::vector<double> tmp(N), dtmp(N);
    for (int i = 0; i < 3; ++i) {
        std::memset(out[i], 0, N * sizeof(double));
        for (int j = 0; j < 3; ++j) {
            for (size_t c = 0; c < N; ++c) {
                const double p = psi[c];
                const double p2 = p * p, p6 = p2 * p2 * p2;
                tmp[c] = 2.0 * alpha[c] / p6 * hatA[MAP[i][j]][c];
            }
            gradient_component(g, tmp.data(), j, dtmp.data());
            for (size_t c = 0; c < N; ++c) out[i][c] += dtmp[c];
        }
    }
}

VectorSolveStats solve_vector_X(const Grid& g, PoissonSolver& ps,
                                const double* const S[3], double* const X[3],
                                double* Dout)
{
    return solve_vector_poisson(g, ps, S, X, Dout);
}

VectorSolveStats solve_beta(const Grid& g, PoissonSolver& ps,
                            const double* const S[3], double* const beta[3],
                            double* Dout)
{
    return solve_vector_poisson(g, ps, S, beta, Dout);
}

} // namespace xcfc
