// =============================================================================
// xcfc.cpp — geometric multigrid for the flat-space scalar Poisson equation.
// ROADMAP #8, STAGE A.  Interface and rationale: src/xcfc.hpp.
//
// NUMERICS NOTES (the things a reader will want to check)
// -------------------------------------------------------
// * Operator.  The default is the 7-point stencil on a cell-centred grid with
//   one ghost layer:
//       (L_h u)_c = [ u_{i-1} + u_{i+1} + u_{j-1} + u_{j+1} + u_{k-1} + u_{k+1}
//                     - 6 u_c ] / h^2
//   Second-order accurate; the truncation error is (h^2/12) sum_d d^4u/dx_d^4.
//   The default-off Isotropic19 alternative is
//       [2 sum_faces u + sum_edges u - 24 u_c] / (6 h^2),
//   whose complete leading error is (h^2/12) Laplacian^2 u.  Its coefficients
//   are fixed by consistency plus rotational invariance of the fourth-order
//   Taylor tensor; no trajectory result or conservation residual is used.
//
// * Smoother.  The 7-point operator uses red-black Gauss-Seidel by the parity
//   of (i+j+k).  One "sweep" is a red pass followed by a black pass.  RB-GS is
//   the natural choice there:
//   it is a genuinely parallel Gauss-Seidel (no loop-carried dependence within
//   a colour), and for the 7-point Laplacian its smoothing factor is 0.25 per
//   sweep versus 0.6 for optimally damped Jacobi.  Damped Jacobi (omega = 6/7,
//   optimal in 3D) is retained as an option for cross-checking.
//
//   Isotropic19's edge neighbours can have the same red-black parity, so using
//   two colours would race and would not be Gauss-Seidel.  It uses four colour
//   classes, each pairing a parity vector with its bitwise complement.  A face
//   or edge displacement flips one or two parity bits, never zero or all three,
//   so no stencil edge joins cells in the same class.
//
//   NOTE ON DETERMINISM: both colourings are bitwise deterministic under OpenMP
//   because every update reads only OTHER colours, so the result does not
//   depend on thread scheduling.  The only reduction operations in this file are
//   the norm/moment REDUCTIONS, which are diagnostics and BC inputs, not part
//   of the iteration.  (They are computed with a deterministic serial
//   accumulation over per-thread partial sums, so they are reproducible for a
//   fixed thread count.)
//
// * Transfer operators, cell-centred.  Each coarse cell is exactly the union of
//   8 fine cells, so
//     - restriction  = the 8-child average.  Exact for linear functions (the 8
//       child centres average exactly to the parent centre), i.e. order 2.
//     - prolongation = trilinear interpolation from coarse cell centres.  A
//       fine cell sits a quarter of a coarse spacing off its parent's centre,
//       so the 1D weights are (3/4, 1/4) and the 3D stencil is
//       (27, 9, 9, 9, 3, 3, 3, 1)/64.  Order 2.
//   m_p + m_r = 4 > 2 = order of the PDE, which is the standard requirement.
//
// * Coarse levels carry the CORRECTION, so they use the homogeneous form of the
//   outer BC.  Every BC is written affinely, u_ghost = A + M u_interior, so the
//   homogeneous form is exactly "A = 0" with the SAME M -- see the long note in
//   xcfc.hpp on why an inconsistent homogenisation costs 2.4x in cycles.
//
// * OpenMP.  One parallel region per smooth() call, not one per sweep per
//   colour, and levels below SolveOptions::par_min_cells run serially.  With a
//   region per loop and no size threshold the coarse end of the V-cycle is pure
//   fork/join overhead: measured, the 128^3 solve was 2.5x slower on 8 threads
//   than on 1.  The boundary routine uses ORPHANED "omp for" so it can be
//   called either from inside a region (binds to it) or outside (runs serial).
//
// * Coarsening stops when n is odd or n/2 < min_coarse_n.  The coarsest level
//   is solved by brute-force Gauss-Seidel (coarse_sweeps sweeps); at <= 6^3
//   cells that is free and converges to well below any tolerance of interest.
// =============================================================================
#include "xcfc.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <chrono>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace xcfc {

static const double PI4 = 12.566370614359172954;   // 4 pi

const char* bc_name(OuterBC b) {
    switch (b) {
        case OuterBC::Zero:      return "zero";
        case OuterBC::Monopole:  return "monopole";
        case OuterBC::Multipole: return "multipole_l2";
        case OuterBC::Robin:     return "robin";
    }
    return "?";
}
const char* smoother_name(Smoother s) {
    return s == Smoother::RedBlackGS ? "red_black_gs" : "damped_jacobi";
}
const char* laplacian_stencil_name(LaplacianStencil s) {
    switch (s) {
        case LaplacianStencil::SevenPoint:  return "seven_point";
        case LaplacianStencil::Isotropic19: return "isotropic_19_point";
    }
    return "?";
}
int laplacian_smoother_colors(LaplacianStencil s) {
    switch (s) {
        case LaplacianStencil::SevenPoint:  return 2;
        case LaplacianStencil::Isotropic19: return 4;
    }
    return 0;
}

// ---------------------------------------------------------------- multipole
double Moments::phi(double x, double y, double z) const {
    const double X = x - cx, Y = y - cy, Z = z - cz;
    const double r2 = X * X + Y * Y + Z * Z;
    if (r2 <= 0.0) return 0.0;
    const double r  = std::sqrt(r2);
    const double ir = 1.0 / r;
    double s = q0 * ir;
    if (lmax >= 1) {
        const double ir3 = ir * ir * ir;
        s += (d[0] * X + d[1] * Y + d[2] * Z) * ir3;
    }
    if (lmax >= 2) {
        const double ir5 = ir * ir * ir * ir * ir;
        // q order: xx, yy, zz, xy, xz, yz  (traceless)
        const double xx = q[0] * X * X + q[1] * Y * Y + q[2] * Z * Z
                        + 2.0 * (q[3] * X * Y + q[4] * X * Z + q[5] * Y * Z);
        s += 1.5 * xx * ir5;
    }
    return -s / PI4;
}

Moments compute_moments(const Grid& g, const double* src, int lmax) {
    Moments M;
    M.cx = g.cx; M.cy = g.cy; M.cz = g.cz;
    M.lmax = lmax;
    const int n = g.n;
    const double h = g.h(), dV = h * h * h;

    // Deterministic reduction: per-i partial sums accumulated in index order.
    std::vector<double> px(n * 10, 0.0);
#pragma omp parallel for schedule(static) if ((size_t)n * n * n >= 65536)
    for (int i = 0; i < n; ++i) {
        const double X = g.xc(i) - g.cx;
        double a0 = 0, a1 = 0, a2 = 0, a3 = 0, a4 = 0, a5 = 0, a6 = 0, a7 = 0,
               a8 = 0, a9 = 0;
        for (int j = 0; j < n; ++j) {
            const double Y = g.yc(j) - g.cy;
            const double* s = src + ((size_t)i * n + j) * n;
            for (int k = 0; k < n; ++k) {
                const double Z = g.zc(k) - g.cz;
                const double w = s[k];
                if (w == 0.0) continue;
                a0 += w;
                a1 += w * X;  a2 += w * Y;  a3 += w * Z;
                a4 += w * X * X; a5 += w * Y * Y; a6 += w * Z * Z;
                a7 += w * X * Y; a8 += w * X * Z; a9 += w * Y * Z;
            }
        }
        double* p = &px[(size_t)i * 10];
        p[0]=a0; p[1]=a1; p[2]=a2; p[3]=a3; p[4]=a4;
        p[5]=a5; p[6]=a6; p[7]=a7; p[8]=a8; p[9]=a9;
    }
    double t[10] = {0,0,0,0,0,0,0,0,0,0};
    for (int i = 0; i < n; ++i)
        for (int c = 0; c < 10; ++c) t[c] += px[(size_t)i * 10 + c];

    M.q0   = t[0] * dV;
    M.d[0] = t[1] * dV; M.d[1] = t[2] * dV; M.d[2] = t[3] * dV;
    const double mxx = t[4] * dV, myy = t[5] * dV, mzz = t[6] * dV;
    const double tr3 = (mxx + myy + mzz) / 3.0;
    M.q[0] = mxx - tr3; M.q[1] = myy - tr3; M.q[2] = mzz - tr3;
    M.q[3] = t[7] * dV; M.q[4] = t[8] * dV; M.q[5] = t[9] * dV;
    return M;
}

// ------------------------------------------------------------------- setup
void PoissonSolver::setup(const Grid& g, const SolveOptions& o) {
    opt_ = o;
    const bool same = (!lev_.empty() && g_.n == g.n && g_.L == g.L &&
                       g_.cx == g.cx && g_.cy == g.cy && g_.cz == g.cz &&
                       (int)lev_.size() > 0 &&
                       lev_.front().n == g.n);
    g_ = g;
    if (same) {
        // Level hierarchy is still valid; only the smoother scratch may need to
        // appear or disappear.
        for (auto& L : lev_) {
            if (opt_.smoother == Smoother::DampedJacobi && L.tmp.empty())
                L.tmp.assign(L.np, 0.0);
        }
        return;
    }

    lev_.clear();
    int n = g.n;
    double h = g.h();
    while (true) {
        Level L;
        L.n = n; L.m = n + 2;
        L.np = (size_t)L.m * L.m * L.m;
        L.h = h;
        L.u.assign(L.np, 0.0);
        L.f.assign(L.np, 0.0);
        if (opt_.smoother == Smoother::DampedJacobi) L.tmp.assign(L.np, 0.0);
        for (int s = 0; s < 6; ++s) {
            L.stampM[s].assign((size_t)L.m * L.m, 0.0);
            L.stampA[s].assign((size_t)L.m * L.m, 0.0);
        }
        lev_.push_back(std::move(L));
        if (n % 2 != 0) break;
        if (n / 2 < opt_.min_coarse_n) break;
        n /= 2; h *= 2.0;
    }
    // Homogeneous stamps for every level (level 0's are overwritten per-solve
    // when the BC is of Dirichlet-multipole type).
    for (int l = 0; l < (int)lev_.size(); ++l) build_stamps(l);
}

// HOMOGENEOUS (multiplicative) ghost stamps for level l, i.e. the M in
//     u_ghost = A + M u_interior.
//   Zero / Monopole / Multipole -> reflection about the face, M = -1.
//   Robin -> M = (1-c)/(1+c), c = (X.nhat) h / (2 r_face^2), with X measured
//   from the box centre and r_face the distance from the box centre to the FACE
//   point directly outside the interior cell.
// Face order: 0 = x-low, 1 = x-high, 2 = y-low, 3 = y-high, 4 = z-low,
// 5 = z-high.  Each stamp is m*m, indexed by the two transverse PADDED indices
// (so index 0 corresponds to the ghost row -1).
void PoissonSolver::build_stamps(int l) {
    Level& L = lev_[l];
    L.has_add = false;
    const int m = L.m, n = L.n;
    const double h = L.h;
    for (int s = 0; s < 6; ++s)
        std::fill(L.stampA[s].begin(), L.stampA[s].end(), 0.0);

    if (opt_.bc != OuterBC::Robin) {
        for (int s = 0; s < 6; ++s)
            std::fill(L.stampM[s].begin(), L.stampM[s].end(), -1.0);
        return;
    }
    // Cell-centre coordinates on THIS level, relative to the box centre.
    auto crd = [&](int i) { return -g_.L + (i + 0.5) * h; };
    // Face position for the low/high face of the box in one direction.
    const double Fl = -g_.L, Fh = +g_.L;

    (void)n;
    for (int a = 0; a < m; ++a) {
        const double A = crd(a - 1);            // transverse coordinate 1
        for (int b = 0; b < m; ++b) {
            const double B = crd(b - 1);        // transverse coordinate 2
            const size_t p = (size_t)a * m + b;
            for (int face = 0; face < 6; ++face) {
                const int dir = face / 2;
                const double Fn = (face % 2 == 0) ? Fl : Fh;
                double X[3];
                if (dir == 0) { X[0] = Fn; X[1] = A; X[2] = B; }
                else if (dir == 1) { X[0] = A; X[1] = Fn; X[2] = B; }
                else { X[0] = A; X[1] = B; X[2] = Fn; }
                const double r2 = X[0]*X[0] + X[1]*X[1] + X[2]*X[2];
                // X . nhat  =  |Fn|  (outward normal points away from centre)
                const double xn = std::fabs(Fn);
                const double c  = (r2 > 0.0) ? xn * h / (2.0 * r2) : 0.0;
                L.stampM[face][p] = (1.0 - c) / (1.0 + c);
            }
        }
    }
}

// Level-0 ADDITIVE stamps for the requested BC.  Zero and Robin are purely
// homogeneous (A = 0, already correct from build_stamps).  Monopole/Multipole
// mirror about the analytic multipole field:
//     u_ghost = [phi_mp(x_ghost) + phi_mp(x_interior)] - u_interior,
// which returns u_ghost = phi_mp(x_ghost) exactly once the interior value has
// converged to phi_mp there, and whose homogeneous form is the same reflection
// the coarse levels use.
void PoissonSolver::build_fine_stamps() {
    Level& L = lev_[0];
    if (opt_.bc == OuterBC::Zero || opt_.bc == OuterBC::Robin) {
        L.has_add = false;
        return;
    }
    L.has_add = true;
    const int m = L.m;
    const double h = L.h;
    auto crd = [&](int i, double c0) { return c0 - g_.L + (i + 0.5) * h; };
    // ghost-centre and first-interior-centre coordinates on each face
    const double gx0 = g_.cx - g_.L - 0.5 * h, ix0 = g_.cx - g_.L + 0.5 * h;
    const double gx1 = g_.cx + g_.L + 0.5 * h, ix1 = g_.cx + g_.L - 0.5 * h;
    const double gy0 = g_.cy - g_.L - 0.5 * h, iy0 = g_.cy - g_.L + 0.5 * h;
    const double gy1 = g_.cy + g_.L + 0.5 * h, iy1 = g_.cy + g_.L - 0.5 * h;
    const double gz0 = g_.cz - g_.L - 0.5 * h, iz0 = g_.cz - g_.L + 0.5 * h;
    const double gz1 = g_.cz + g_.L + 0.5 * h, iz1 = g_.cz + g_.L - 0.5 * h;

#pragma omp parallel for schedule(static) if (par(L))
    for (int a = 0; a < m; ++a) {
        for (int b = 0; b < m; ++b) {
            const size_t p = (size_t)a * m + b;
            const double Ax = crd(a - 1, g_.cx), Ay = crd(a - 1, g_.cy);
            const double By = crd(b - 1, g_.cy), Bz = crd(b - 1, g_.cz);
            // face 0/1: ghost plane in x, transverse (y,z) = (a,b)
            L.stampA[0][p] = mom_.phi(gx0, Ay, Bz) + mom_.phi(ix0, Ay, Bz);
            L.stampA[1][p] = mom_.phi(gx1, Ay, Bz) + mom_.phi(ix1, Ay, Bz);
            // face 2/3: ghost plane in y, transverse (x,z) = (a,b)
            L.stampA[2][p] = mom_.phi(Ax, gy0, Bz) + mom_.phi(Ax, iy0, Bz);
            L.stampA[3][p] = mom_.phi(Ax, gy1, Bz) + mom_.phi(Ax, iy1, Bz);
            // face 4/5: ghost plane in z, transverse (x,y) = (a,b)
            L.stampA[4][p] = mom_.phi(Ax, By, gz0) + mom_.phi(Ax, By, iz0);
            L.stampA[5][p] = mom_.phi(Ax, By, gz1) + mom_.phi(Ax, By, iz1);
        }
    }
}

// Fill the ghost layer:  u_ghost = A + M u_interior, applied as three tensor
// passes (x, then y, then z) so that edge and corner ghosts are filled
// consistently from already-filled neighbours -- those corner ghosts ARE read,
// by the trilinear prolongation.
//
// The "omp for" directives here are ORPHANED on purpose: called from inside a
// parallel region (the smoother) they bind to it, called from outside they run
// serially.  Either way the implicit barrier at the end of each "omp for"
// enforces the pass ordering.
void PoissonSolver::apply_bc_inner(Level& L) const {
    const int n = L.n, m = L.m;
    const size_t m2 = (size_t)m * m;
    double* u = L.u.data();
    auto ix = [&](int i, int j, int k) {   // padded indices, -1..n
        return (size_t)(i + 1) * m2 + (size_t)(j + 1) * m + (size_t)(k + 1);
    };
    const bool add = L.has_add;

    // pass x : j,k interior
#pragma omp for schedule(static)
    for (int j = 0; j < n; ++j)
        for (int k = 0; k < n; ++k) {
            const size_t p = (size_t)(j + 1) * m + (size_t)(k + 1);
            u[ix(-1, j, k)] = L.stampM[0][p] * u[ix(0,     j, k)]
                            + (add ? L.stampA[0][p] : 0.0);
            u[ix( n, j, k)] = L.stampM[1][p] * u[ix(n - 1, j, k)]
                            + (add ? L.stampA[1][p] : 0.0);
        }
    // pass y : i over -1..n, k interior
#pragma omp for schedule(static)
    for (int i = -1; i <= n; ++i)
        for (int k = 0; k < n; ++k) {
            const size_t p = (size_t)(i + 1) * m + (size_t)(k + 1);
            u[ix(i, -1, k)] = L.stampM[2][p] * u[ix(i, 0,     k)]
                            + (add ? L.stampA[2][p] : 0.0);
            u[ix(i,  n, k)] = L.stampM[3][p] * u[ix(i, n - 1, k)]
                            + (add ? L.stampA[3][p] : 0.0);
        }
    // pass z : i,j over -1..n
#pragma omp for schedule(static)
    for (int i = -1; i <= n; ++i)
        for (int j = -1; j <= n; ++j) {
            const size_t p = (size_t)(i + 1) * m + (size_t)(j + 1);
            u[ix(i, j, -1)] = L.stampM[4][p] * u[ix(i, j, 0)]
                            + (add ? L.stampA[4][p] : 0.0);
            u[ix(i, j,  n)] = L.stampM[5][p] * u[ix(i, j, n - 1)]
                            + (add ? L.stampA[5][p] : 0.0);
        }
}

void PoissonSolver::apply_bc(Level& L) const {
    if (par(L)) {
#pragma omp parallel
        apply_bc_inner(L);
    } else {
        apply_bc_inner(L);
    }
}

// ---------------------------------------------------------- point operators
// `sx/sy/sz` are the three memory strides, so this single arithmetic kernel is
// used both on the solver's padded arrays and on the public unpadded interior
// diagnostic.  Keeping residual evaluation and smoothing on this one kernel is
// load-bearing: a mixed L7/L19 multigrid can report convergence to the wrong
// equation.
static inline double face_sum(const double* u, ptrdiff_t c,
                              ptrdiff_t sx, ptrdiff_t sy, ptrdiff_t sz) {
    return u[c-sx]+u[c+sx]+u[c-sy]+u[c+sy]+u[c-sz]+u[c+sz];
}

static inline double edge_sum(const double* u, ptrdiff_t c,
                              ptrdiff_t sx, ptrdiff_t sy, ptrdiff_t sz) {
    return u[c-sx-sy]+u[c-sx+sy]+u[c+sx-sy]+u[c+sx+sy]
         + u[c-sx-sz]+u[c-sx+sz]+u[c+sx-sz]+u[c+sx+sz]
         + u[c-sy-sz]+u[c-sy+sz]+u[c+sy-sz]+u[c+sy+sz];
}

static inline double laplacian_point(const double* u, ptrdiff_t c,
                                     ptrdiff_t sx, ptrdiff_t sy, ptrdiff_t sz,
                                     double inv_h2, LaplacianStencil stencil) {
    const double fs=face_sum(u,c,sx,sy,sz);
    if (stencil==LaplacianStencil::Isotropic19)
        return (2.0*fs+edge_sum(u,c,sx,sy,sz)-24.0*u[c])*
               (inv_h2/6.0);
    return (fs-6.0*u[c])*inv_h2;
}

static inline double gs_point(const double* u, ptrdiff_t c,
                              ptrdiff_t sx, ptrdiff_t sy, ptrdiff_t sz,
                              double h2, double rhs,
                              LaplacianStencil stencil) {
    const double fs=face_sum(u,c,sx,sy,sz);
    if (stencil==LaplacianStencil::Isotropic19)
        return (2.0*fs+edge_sum(u,c,sx,sy,sz)-6.0*h2*rhs)/24.0;
    return (fs-h2*rhs)/6.0;
}

void apply_laplacian_interior(const Grid& g, LaplacianStencil stencil,
                              const double* field, double* out) {
    const int n=g.n;
    std::fill(out,out+g.ncell(),0.0);
    if (n<3) return;
    const ptrdiff_t sx=(ptrdiff_t)n*n,sy=n,sz=1;
    const double inv_h2=1.0/(g.h()*g.h());
#pragma omp parallel for schedule(static)
    for (int i=1;i<n-1;++i)
        for (int j=1;j<n-1;++j)
            for (int k=1;k<n-1;++k) {
                const ptrdiff_t c=(ptrdiff_t)g.idx(i,j,k);
                out[c]=laplacian_point(field,c,sx,sy,sz,inv_h2,stencil);
            }
}

// ---------------------------------------------------------------- smoothing
// Body of smooth().  All "omp for" here are orphaned, so this runs correctly
// both inside a parallel region and serially.
void PoissonSolver::smooth_inner(Level& L, int nsweeps) const {
    const int n = L.n, m = L.m;
    const size_t m2 = (size_t)m * m;
    const double h2 = L.h * L.h;
    const LaplacianStencil stencil=opt_.laplacian;
    double* __restrict u = L.u.data();
    const double* __restrict f = L.f.data();

    if (opt_.smoother == Smoother::RedBlackGS) {
        for (int s = 0; s < nsweeps; ++s) {
            const int ncolor=laplacian_smoother_colors(stencil);
            for (int color = 0; color < ncolor; ++color) {
                apply_bc_inner(L);
#pragma omp for schedule(static)
                for (int i = 0; i < n; ++i) {
                    for (int j = 0; j < n; ++j) {
                        const size_t base =
                            (size_t)(i + 1) * m2 + (size_t)(j + 1) * m + 1;
                        int k0=0;
                        if (stencil==LaplacianStencil::Isotropic19) {
                            // Four independent classes on the parity cube:
                            // {000,111}, {001,110}, {010,101}, {011,100}.
                            // For fixed (i,j), either one k parity belongs to
                            // this colour or neither does.
                            const int p0=((i&1)<<2)|((j&1)<<1);
                            const int c0=std::min(p0,7-p0);
                            const int p1=p0|1;
                            const int c1=std::min(p1,7-p1);
                            if (c0==color) k0=0;
                            else if (c1==color) k0=1;
                            else continue;
                        } else {
                            k0=((i+j+color)&1);
                        }
                        for (int k = k0; k < n; k += 2) {
                            const size_t c = base + (size_t)k;
                            u[c]=gs_point(u,(ptrdiff_t)c,(ptrdiff_t)m2,
                                          (ptrdiff_t)m,1,h2,f[c],stencil);
                        }
                    }
                }
            }
        }
    } else {
        double* __restrict t = L.tmp.data();
        const double w = opt_.jacobi_omega;
        for (int s = 0; s < nsweeps; ++s) {
            apply_bc_inner(L);
#pragma omp for schedule(static)
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) {
                    const size_t base =
                        (size_t)(i + 1) * m2 + (size_t)(j + 1) * m + 1;
                    for (int k = 0; k < n; ++k) {
                        const size_t c = base + (size_t)k;
                        const double gs=gs_point(
                            u,(ptrdiff_t)c,(ptrdiff_t)m2,(ptrdiff_t)m,1,
                            h2,f[c],stencil);
                        t[c] = (1.0 - w) * u[c] + w * gs;
                    }
                }
#pragma omp for schedule(static)
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j) {
                    const size_t base =
                        (size_t)(i + 1) * m2 + (size_t)(j + 1) * m + 1;
                    for (int k = 0; k < n; ++k) u[base + k] = t[base + k];
                }
        }
    }
}

void PoissonSolver::smooth(Level& L, int nsweeps) const {
    if (nsweeps <= 0) return;
    if (par(L)) {
#pragma omp parallel
        smooth_inner(L, nsweeps);
    } else {
        smooth_inner(L, nsweeps);
    }
}

void PoissonSolver::coarse_solve(Level& L) const {
    smooth(L, opt_.coarse_sweeps);
}

// ------------------------------------------------------------------ norms
double PoissonSolver::residual_norm(const Level& L) const {
    const int n = L.n, m = L.m;
    const size_t m2 = (size_t)m * m;
    const double inv_h2 = 1.0 / (L.h * L.h);
    const double* __restrict u = L.u.data();
    const double* __restrict f = L.f.data();
    std::vector<double> part(n, 0.0);
#pragma omp parallel for schedule(static) if (par(L))
    for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) {
            const size_t base = (size_t)(i + 1) * m2 + (size_t)(j + 1) * m + 1;
            for (int k = 0; k < n; ++k) {
                const size_t c = base + (size_t)k;
                const double lu=laplacian_point(
                    u,(ptrdiff_t)c,(ptrdiff_t)m2,(ptrdiff_t)m,1,inv_h2,
                    opt_.laplacian);
                const double r = f[c] - lu;
                s += r * r;
            }
        }
        part[i] = s;
    }
    double tot = 0.0;
    for (int i = 0; i < n; ++i) tot += part[i];
    return std::sqrt(tot / ((double)n * n * n));
}

// ------------------------------------------------------- grid transfer ops
void PoissonSolver::restrict_residual(const Level& F, Level& C) const {
    const int nf = F.n, mf = F.m, nc = C.n, mc = C.m;
    const size_t mf2 = (size_t)mf * mf, mc2 = (size_t)mc * mc;
    const double inv_h2 = 1.0 / (F.h * F.h);
    const double* __restrict u = F.u.data();
    const double* __restrict f = F.f.data();
    double* __restrict fc = C.f.data();
    (void)nf;

#pragma omp parallel for schedule(static) if (par(F))
    for (int I = 0; I < nc; ++I) {
        for (int J = 0; J < nc; ++J) {
            for (int K = 0; K < nc; ++K) {
                double acc = 0.0;
                for (int a = 0; a < 2; ++a)
                    for (int b = 0; b < 2; ++b) {
                        const size_t base = (size_t)(2 * I + a + 1) * mf2
                                          + (size_t)(2 * J + b + 1) * mf
                                          + (size_t)(2 * K + 1);
                        for (int c2 = 0; c2 < 2; ++c2) {
                            const size_t c = base + (size_t)c2;
                            const double lu=laplacian_point(
                                u,(ptrdiff_t)c,(ptrdiff_t)mf2,(ptrdiff_t)mf,1,
                                inv_h2,opt_.laplacian);
                            acc += f[c] - lu;
                        }
                    }
                fc[(size_t)(I + 1) * mc2 + (size_t)(J + 1) * mc
                   + (size_t)(K + 1)] = 0.125 * acc;
            }
        }
    }
}

void PoissonSolver::prolong_add(Level& C, Level& F) const {
    const int nf = F.n, mf = F.m, mc = C.m;
    const size_t mf2 = (size_t)mf * mf, mc2 = (size_t)mc * mc;
    const double* __restrict uc = C.u.data();
    double* __restrict uf = F.u.data();
    const double W3 = 27.0 / 64.0, W2 = 9.0 / 64.0, W1 = 3.0 / 64.0,
                 W0 = 1.0 / 64.0;

    // C's ghosts (including edges/corners) must be valid: apply_bc was called
    // by the last smoothing pass on C, which is the homogeneous correction BC.
#pragma omp parallel for schedule(static) if (par(F))
    for (int i = 0; i < nf; ++i) {
        const int I = i >> 1, sx = (i & 1) ? 1 : -1;
        for (int j = 0; j < nf; ++j) {
            const int J = j >> 1, sy = (j & 1) ? 1 : -1;
            for (int k = 0; k < nf; ++k) {
                const int K = k >> 1, sz = (k & 1) ? 1 : -1;
                const ptrdiff_t c0 = (ptrdiff_t)(I + 1) * (ptrdiff_t)mc2
                                   + (ptrdiff_t)(J + 1) * mc + (ptrdiff_t)(K + 1);
                const ptrdiff_t dx = (ptrdiff_t)sx * (ptrdiff_t)mc2;
                const ptrdiff_t dy = (ptrdiff_t)sy * mc;
                const ptrdiff_t dz = (ptrdiff_t)sz;
                const double v =
                      W3 *  uc[c0]
                    + W2 * (uc[c0 + dx] + uc[c0 + dy] + uc[c0 + dz])
                    + W1 * (uc[c0 + dx + dy] + uc[c0 + dx + dz]
                            + uc[c0 + dy + dz])
                    + W0 *  uc[c0 + dx + dy + dz];
                uf[(size_t)(i + 1) * mf2 + (size_t)(j + 1) * mf
                   + (size_t)(k + 1)] += v;
            }
        }
    }
}

// ------------------------------------------------------------------ cycle
void PoissonSolver::cycle(int l) {
    Level& L = lev_[l];
    if (l == (int)lev_.size() - 1) { coarse_solve(L); return; }
    Level& C = lev_[l + 1];

    smooth(L, opt_.nu1);
    apply_bc(L);
    restrict_residual(L, C);

    std::fill(C.u.begin(), C.u.end(), 0.0);
    for (int g = 0; g < opt_.cycle_gamma; ++g) cycle(l + 1);

    apply_bc(C);
    prolong_add(C, L);
    smooth(L, opt_.nu2);
}

// ------------------------------------------------------------------ solve
SolveStats PoissonSolver::solve(const std::vector<double>& src,
                                std::vector<double>& phi) {
    if (phi.size() != g_.ncell()) phi.assign(g_.ncell(), 0.0);
    return solve(src.data(), phi.data());
}

SolveStats PoissonSolver::solve(const double* src, double* phi) {
    const auto t0 = std::chrono::steady_clock::now();
    SolveStats st;
    st.nlevels = (int)lev_.size();
    st.laplacian=opt_.laplacian;
    st.smoother_colors=opt_.smoother==Smoother::RedBlackGS
                       ? laplacian_smoother_colors(opt_.laplacian) : 0;

    Level& F = lev_[0];
    const int n = F.n, m = F.m;
    const size_t m2 = (size_t)m * m;

    // --- pack source into the padded rhs, and measure ||S||
    std::vector<double> part(n, 0.0);
#pragma omp parallel for schedule(static) if (par(F))
    for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int j = 0; j < n; ++j) {
            const double* sp = src + ((size_t)i * n + j) * n;
            double* fp = F.f.data() + (size_t)(i + 1) * m2
                                    + (size_t)(j + 1) * m + 1;
            for (int k = 0; k < n; ++k) { fp[k] = sp[k]; s += sp[k] * sp[k]; }
        }
        part[i] = s;
    }
    double sum = 0.0;
    for (int i = 0; i < n; ++i) sum += part[i];
    st.rhs_norm = std::sqrt(sum / ((double)n * n * n));

    // --- outer BC data (depends on the source, so recomputed each solve)
    if (opt_.bc == OuterBC::Monopole || opt_.bc == OuterBC::Multipole) {
        mom_ = compute_moments(g_, src, opt_.bc == OuterBC::Monopole ? 0 : 2);
    } else {
        mom_ = Moments();
        mom_.cx = g_.cx; mom_.cy = g_.cy; mom_.cz = g_.cz;
    }
    // Rebuild every level's homogeneous stamps (cheap, O(n^2) per level) so that
    // changing opt_.bc between solves is always honoured, then overwrite the
    // finest level's with the inhomogeneous Dirichlet values if applicable.
    for (int l = 0; l < (int)lev_.size(); ++l) build_stamps(l);
    build_fine_stamps();

    // --- initial guess
    if (opt_.warm_start) {
#pragma omp parallel for schedule(static) if (par(F))
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                const double* pp = phi + ((size_t)i * n + j) * n;
                double* up = F.u.data() + (size_t)(i + 1) * m2
                                        + (size_t)(j + 1) * m + 1;
                for (int k = 0; k < n; ++k) up[k] = pp[k];
            }
    } else {
        std::fill(F.u.begin(), F.u.end(), 0.0);
    }
    apply_bc(F);

    const double scale = (st.rhs_norm > 0.0) ? st.rhs_norm : 1.0;
    st.res0 = residual_norm(F);
    st.rel0 = st.res0 / scale;
    st.history.push_back(st.rel0);

    double rel = st.rel0;
    int c = 0;
    for (; c < opt_.max_cycles && rel > opt_.tol; ++c) {
        cycle(0);
        apply_bc(F);
        rel = residual_norm(F) / scale;
        st.history.push_back(rel);
        if (opt_.verbose)
            std::printf("  [xcfc] n=%d cycle %2d  rel=%.6e\n", n, c + 1, rel);
        if (!(rel == rel)) break;             // NaN guard
    }
    st.cycles = c;
    st.res = rel * scale;
    st.rel = rel;
    st.converged = (rel <= opt_.tol);
    st.conv_factor = (c > 0 && st.rel0 > 0.0)
                   ? std::pow(rel / st.rel0, 1.0 / c) : 0.0;

    // --- unpack
#pragma omp parallel for schedule(static) if (par(F))
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double* pp = phi + ((size_t)i * n + j) * n;
            const double* up = F.u.data() + (size_t)(i + 1) * m2
                                          + (size_t)(j + 1) * m + 1;
            for (int k = 0; k < n; ++k) pp[k] = up[k];
        }

    const auto t1 = std::chrono::steady_clock::now();
    st.seconds = std::chrono::duration<double>(t1 - t0).count();
    return st;
}

} // namespace xcfc
