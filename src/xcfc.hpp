// =============================================================================
// xcfc — flat-space elliptic solver for the XCFC metric hierarchy.
// ROADMAP #8, STAGE A.  Standalone module: nothing here includes or is included
// by src/main.cpp, and nothing here knows about SPH, relativity, or XCFC itself.
//
// WHY THIS FILE EXISTS
// -------------------
// XCFC (Cordero-Carrion, Cerda-Duran, Dimmelmeier, Jaramillo, Novak & Gourgoulhon
// 2009, PRD 79, 024017) reformulates the conformally-flat metric problem, using
// conserved (densitised) hydro variables in the sources, into a HIERARCHY of
// decoupled, LINEAR, flat-space elliptic problems solved in sequence:
//
//     X^i  ->  psi  ->  (alpha psi)  ->  beta^i
//
// Each stage is a flat-space Poisson (or Poisson-like) problem with guaranteed
// local uniqueness, and the whole update is ~8-10 scalar solves of
//
//     Laplacian(phi) = S                                              (*)
//
// So the entire elliptic sector of XCFC is ONE solver for (*), called eight
// times.  This module is that solver.
//
// DISCRETISATION
// --------------
// Uniform CELL-CENTRED Cartesian grid, n^3 cells on the cube
// [c-L, c+L]^3, spacing h = 2L/n, cell centres at c - L + (i+1/2) h.
// Cell-centred (rather than vertex-centred) because (a) the eventual SPH ->
// grid deposition is a volume/mass assignment, which is naturally cell-centred,
// (b) every coarse cell is the union of exactly 8 fine cells with no shared
// points, which makes the multigrid transfer operators trivial and exact, and
// (c) outer boundary conditions are imposed on a single ghost layer with the
// same second-order accuracy for Dirichlet and Robin alike.
//
// Operator: the standard 7-point stencil by default.  A default-off isotropic
// 19-point stencil is also available as a controlled spatial-discretisation
// experiment; its complete O(h^2) truncation term is (h^2/12) Laplacian^2,
// rather than the direction-dependent sum of fourth derivatives carried by
// the 7-point stencil.  Solver: geometric multigrid, V- or W-cycle, coloured
// Gauss-Seidel (two colours for 7-point, four for 19-point) or damped-Jacobi
// smoothing, 8-point averaging restriction, trilinear prolongation.
// Correction scheme, so coarse levels carry the correction and use the
// HOMOGENEOUS form of the outer BC.
//
// OUTER BOUNDARY CONDITION — THE THING THAT IS EASY TO GET WRONG
// --------------------------------------------------------------
// The physical problem is an ISOLATED system: phi -> 0 at infinity like
// -Q0/(4 pi r), not phi = 0 on the face of a finite box.  Imposing phi = 0 on
// the box face makes an O(Q0/(4 pi L)) error that DOES NOT CONVERGE with h --
// refining the grid does not help at all, which is why it can hide for a long
// time.  Four choices are offered (see OuterBC); the default is Multipole.
// tests/report_xcfc_A.json quantifies all four on an off-centre source.
//
// Sign convention for (*): with G = 1 and Laplacian(phi) = 4 pi rho, the source
// is S = 4 pi rho and the far field is phi -> -Q0/(4 pi r) with Q0 = int S dV.
// The multipole BC below is written for that convention and is therefore also
// correct for any other source normalisation, since Q0 is measured from S.
//
// ARRAY LAYOUT (public interface)
// -------------------------------
// Source and solution are plain n^3 arrays, NO ghost cells, index
//     idx(i,j,k) = (i*n + j)*n + k,      i -> x, j -> y, k -> z, k fastest.
// The solver keeps its own ghost-padded work arrays internally.
//
// WARM START
// ----------
// XCFC amortises the metric solve over ~10 hydro steps, so the operating
// regime is "re-solve a slightly changed problem starting from the previous
// answer", not a cold start.  Set SolveOptions::warm_start and pass the
// previous solution in `phi`.
// =============================================================================
#ifndef XCFC_HPP
#define XCFC_HPP

#include <vector>
#include <cstddef>

namespace xcfc {

// --------------------------------------------------------------------- grid
struct Grid {
    int    n  = 64;                      // cells per dimension (cubic)
    double L  = 1.0;                     // half-width: domain is [c-L, c+L]^3
    double cx = 0.0, cy = 0.0, cz = 0.0; // box centre

    double h()  const { return 2.0 * L / n; }
    double xc(int i) const { return cx - L + (i + 0.5) * h(); }
    double yc(int j) const { return cy - L + (j + 0.5) * h(); }
    double zc(int k) const { return cz - L + (k + 0.5) * h(); }
    size_t ncell() const { return (size_t)n * (size_t)n * (size_t)n; }
    size_t idx(int i, int j, int k) const {
        return ((size_t)i * n + (size_t)j) * n + (size_t)k;
    }
};

// ------------------------------------------------------------ outer BC menu
//
//  Zero       phi = 0 on the box FACE (ghost = -phi_interior).  Wrong for an
//             isolated system; provided only so the error it makes can be
//             measured.  Do not use in production.
//  Monopole   Dirichlet from the monopole moment, -Q0/(4 pi r).  Exact for a
//             spherically symmetric source centred on the expansion point.
//  Multipole  Dirichlet from monopole + dipole + traceless quadrupole,
//             expanded about the BOX CENTRE (the dipole is kept explicitly
//             rather than absorbed by re-centring, so the expansion is well
//             defined even when Q0 -> 0, which happens for the vector-sector
//             sources X^i and beta^i).  DEFAULT.
//  Robin      r dphi/dr + phi = 0, i.e. dphi/dn = -(X.n) phi / r^2 imposed at
//             the face centre.  Exact for pure -A/r falloff for ANY A, so it
//             needs no moments at all and is self-consistent; but it enforces
//             monopole falloff only, so it is inferior to Multipole when the
//             source has significant l>=1 structure near the boundary.
//
// EVERY BC is imposed in the AFFINE form
//     u_ghost = A + M * u_interior
// with A nonzero only on the finest level.  This matters for multigrid, not
// just tidiness: the coarse levels carry the CORRECTION and must use the
// HOMOGENISATION of the fine-level condition, which for this form is simply
// "drop A".  Imposing the multipole condition instead as a fixed ghost value
// (u_ghost = phi_multipole, homogenised as u_ghost = 0) while coarse levels
// reflect (u_ghost = -u_interior) is inconsistent: the two conditions place
// the effective Dirichlet surface a full cell apart, the coarse-grid
// correction degrades, and the measured V(2,2) convergence factor goes from
// 0.117 to 0.275 -- i.e. the solver silently costs 2.4x more cycles.  The
// Monopole/Multipole variants therefore use
//     A = phi_mp(x_ghost) + phi_mp(x_interior),   M = -1,
// which reproduces u_ghost = phi_mp(x_ghost) exactly wherever the interior
// value has converged to the multipole field, and homogenises to the same
// reflection the coarse levels use.
enum class OuterBC { Zero = 0, Monopole = 1, Multipole = 2, Robin = 3 };
const char* bc_name(OuterBC b);

enum class Smoother { RedBlackGS = 0, DampedJacobi = 1 };
const char* smoother_name(Smoother s);

// --------------------------------------------------------- scalar operator
// SevenPoint is the established/default operator.  Isotropic19 is the unique
// smallest-support member of the cubic face/edge/corner family whose complete
// leading truncation error is rotationally invariant:
//
//   L19 u = [2 sum_faces u + sum_edges u - 24 u_c] / (6 h^2)
//         = Lap u + (h^2/12) Lap^2 u + O(h^4).
//
// No measured trajectory or conservation residual enters these coefficients.
// In particular, this is not a momentum correction or projection.
enum class LaplacianStencil { SevenPoint = 0, Isotropic19 = 1 };
const char* laplacian_stencil_name(LaplacianStencil s);

// Number of independent Gauss-Seidel colours required by a stencil.  Exposed
// for immutable run receipts and tests; it is 2 for SevenPoint and 4 for
// Isotropic19.
int laplacian_smoother_colors(LaplacianStencil s);

// Apply the selected translation-invariant stencil where every neighbour is
// an in-array cell.  The outermost cell layer is set to zero because this
// diagnostic API has no boundary-condition object.  PoissonSolver uses the
// same point operator internally with its ghost values.  This entry point is
// intended for Fourier-symbol and manufactured-operator certification.
void apply_laplacian_interior(const Grid& g, LaplacianStencil stencil,
                              const double* field, double* out);

// ---------------------------------------------------------------- multipole
// Moments of the source S about (cx,cy,cz), all volume-integrated:
//   q0    = int S dV
//   d[i]  = int S X_i dV
//   q[..] = int S (X_i X_j - delta_ij |X|^2 / 3) dV,  order xx,yy,zz,xy,xz,yz
// Far field (see header comment for the sign convention):
//   phi(X) = -(1/4pi) [ q0/r + d.X/r^3 + (3/2) X_i X_j q_ij / r^5 ] + O(r^-4)
struct Moments {
    double q0 = 0.0;
    double d[3] = {0.0, 0.0, 0.0};
    double q[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double cx = 0.0, cy = 0.0, cz = 0.0;
    int    lmax = 2;                       // 0 = monopole only, 2 = through l=2
    double phi(double x, double y, double z) const;   // absolute coordinates
};

Moments compute_moments(const Grid& g, const double* src, int lmax);

// ----------------------------------------------------------------- options
struct SolveOptions {
    double   tol         = 1e-8;   // stop when ||r||_rms / ||S||_rms < tol
    int      max_cycles  = 60;
    int      nu1         = 2;      // pre-smoothing sweeps  (1 sweep = red+black)
    int      nu2         = 2;      // post-smoothing sweeps
    int      cycle_gamma = 1;      // 1 = V-cycle, 2 = W-cycle
    int      coarse_sweeps = 80;   // sweeps on the coarsest level
    int      min_coarse_n  = 2;    // stop coarsening below this many cells/dim
    // 6/7 is the established optimum for the 3D 7-point operator.  It remains
    // a stable user-selectable damping for Isotropic19, but the production
    // Isotropic19 route uses the coefficient-free four-colour GS smoother.
    double   jacobi_omega  = 6.0 / 7.0;
    // Levels with fewer cells than this run SERIALLY.  On a 7-point stencil the
    // per-level work falls by 8x per level, so the coarse end of the hierarchy
    // is all OpenMP fork/join overhead and no work; leaving it parallel made
    // the 128^3 solve 2.5x SLOWER on 8 threads than on 1.
    size_t   par_min_cells = 65536;
    OuterBC  bc          = OuterBC::Multipole;
    Smoother smoother    = Smoother::RedBlackGS;
    LaplacianStencil laplacian = LaplacianStencil::SevenPoint;
    bool     warm_start  = false;  // use the incoming contents of phi as guess
    bool     verbose     = false;
};

// -------------------------------------------------------------- diagnostics
struct SolveStats {
    int    cycles     = 0;      // V/W cycles actually performed
    bool   converged  = false;
    double rhs_norm   = 0.0;    // ||S||_rms
    double res0       = 0.0;    // ||r||_rms of the initial guess
    double res        = 0.0;    // ||r||_rms at exit
    double rel0       = 0.0;    // res0 / rhs_norm
    double rel        = 0.0;    // res  / rhs_norm
    double conv_factor= 0.0;    // geometric mean residual reduction per cycle
    double seconds    = 0.0;    // wall time of solve() including setup of BC
    int    nlevels    = 0;
    LaplacianStencil laplacian = LaplacianStencil::SevenPoint;
    int    smoother_colors = 2;
    std::vector<double> history;  // rel residual before each cycle, then final
};

// ------------------------------------------------------------------ solver
class PoissonSolver {
public:
    PoissonSolver() {}
    PoissonSolver(const Grid& g, const SolveOptions& o) { setup(g, o); }

    // Allocates the level hierarchy.  Safe to call repeatedly; reallocates only
    // when the grid changes, so a solver object can be reused across steps
    // (which is what the warm-start regime wants).
    void setup(const Grid& g, const SolveOptions& o);

    // Options may be changed between solves without reallocating, as long as
    // the grid is unchanged.
    void set_options(const SolveOptions& o) { opt_ = o; }
    const SolveOptions& options() const { return opt_; }
    const Grid& grid() const { return g_; }
    int nlevels() const { return (int)lev_.size(); }
    const Moments& moments() const { return mom_; }

    // src : n^3 source array S (input, unmodified)
    // phi : n^3 solution array.  On entry, the initial guess if
    //       opt.warm_start, otherwise ignored (zeroed).  On exit, the solution.
    SolveStats solve(const double* src, double* phi);
    SolveStats solve(const std::vector<double>& src, std::vector<double>& phi);

private:
    struct Level {
        int    n = 0;
        int    m = 0;         // n + 2 (padded extent)
        size_t np = 0;        // m^3
        double h = 0.0;
        std::vector<double> u;    // solution / correction (padded)
        std::vector<double> f;    // right-hand side       (padded interior)
        std::vector<double> tmp;  // scratch, damped-Jacobi only
        // Affine ghost stamps, 6 faces (x-, x+, y-, y+, z-, z+), each m*m and
        // indexed by the two transverse PADDED indices:
        //     u_ghost = stampA + stampM * u_interior
        // stampA is nonzero only on the finest level (see the header note).
        std::vector<double> stampA[6], stampM[6];
        bool   has_add = false;
    };

    Grid         g_;
    SolveOptions opt_;
    Moments      mom_;
    std::vector<Level> lev_;

    bool par(const Level& L) const {
        return (size_t)L.n * L.n * L.n >= opt_.par_min_cells;
    }
    void build_stamps(int l);            // homogeneous (stampM) part, all levels
    void build_fine_stamps();            // level-0 stampA for the chosen BC
    void apply_bc_inner(Level& L) const; // orphaned "omp for"; serial if outside
    void apply_bc(Level& L) const;       // wraps apply_bc_inner in a region
    void smooth_inner(Level& L, int nsweeps) const;
    void smooth(Level& L, int nsweeps) const;
    void coarse_solve(Level& L) const;
    double residual_norm(const Level& L) const;
    void restrict_residual(const Level& F, Level& C) const;
    void prolong_add(Level& C, Level& F) const;
    void cycle(int l);
};

} // namespace xcfc

#endif // XCFC_HPP
