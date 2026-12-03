// =============================================================================
// xcfc_vector — the XCFC VECTOR (shift) sector, by EXACT DIVERGENCE.
// L4 gate 3a, V1.  Owner GO 2026-07-31.
//
// WHAT THIS SOLVES
// ----------------
//     Lap X^i + (1/3) d^i (d_j X^j) = S^i                                  (V)
//
// which is the operator BOTH vector stages of XCFC carry: the auxiliary vector
// X^i (momentum-constraint sources) and the shift beta^i.  They differ only in
// their source, so one routine serves both; solve_vector_X and solve_beta are
// thin named wrappers over solve_vector_poisson.
//
// WHY EXACT DIVERGENCE AND NOT A FIXED POINT
// ------------------------------------------
// docs/L4_DESIGN.md Sec. 1 (route settled 2026-07-31, after a refereed cost
// pass).  Lagging the mixed term and iterating has spectral radius exactly 1/3
// on longitudinal modes and 0 on transverse, i.e. 2.0959 sweeps per decade of
// tolerance -- a real outer loop, with a tolerance that then has to be chosen
// and defended.  Taking the divergence of (V) removes it outright:
//
//     d_i of (V):   Lap D + (1/3) Lap D = div S,      D = d_j X^j
//                => (4/3) Lap D = div S
//                => Lap D = (3/4) div S                                    (1)
//     back in (V):    Lap X^i = S^i - (1/3) d^i D                          (2)
//
// TWO EXACT STEPS, FOUR CALLS to the certified scalar solver per vector
// equation (one for D, three for the components), NO outer loop, NO sweep
// count, NO convergence criterion of its own.  Nothing in src/xcfc.cpp changes:
// this module only CALLS PoissonSolver, so the certified solver stays
// byte-identical.  Both (1) and (2) are already in that solver's own form,
// Lap phi = S (src/xcfc.hpp:18, :48-51) -- no sign or 4pi rescaling anywhere.
//
// TAKE THE DIVERGENCE OF THE *SOURCE*, NOT OF A SOLVED FIELD.  The tempting
// alternative -- solve Lap Y^i = S^i then correct with X = Y - (1/3) grad W,
// Lap W = (3/4) div Y -- gives W ~ ln r, which has NO Dirichlet multipole
// condition on a finite box.  (1) as written has a source that is a divergence,
// so its monopole vanishes and it decays fast; src/xcfc.hpp:97-101 records that
// OuterBC::Multipole keeps the dipole explicitly "even when Q0 -> 0, which
// happens for the vector-sector sources X^i and beta^i" -- i.e. the certified
// BC was written for exactly this case.
//
// THE PRICE, STATED UP FRONT AND MEASURED BY V1
// ---------------------------------------------
// (1)+(2) are exact in the CONTINUUM, and exact for the discrete operators only
// if they commute.  Constant-coefficient difference operators do commute, so
// div_h(Lap_h X) = Lap_h(div_h X) holds identically -- but div_c(grad_c D),
// built from centred first differences, is the WIDE Laplacian
// (symbol -sum sin^2(k_i h)/h^2), NOT the compact 7-point operator
// (-(4/h^2) sum sin^2(k_i h/2)) that src/xcfc.cpp:432,468 implements.  The
// composed solution therefore leaves a residual against the COLLOCATED discrete
// operator, PRE-REGISTERED at ~5e-4 to 1.2e-3 relative at 13 cells per source
// width and falling as h^2 -- roughly 1/10 to 1/7 of the 7-point operator's own
// truncation error, so it costs no accuracy, but it is NOT mg_tol and will be
// chased as a bug by anyone who has not read this.  V1 MEASURES it against that
// band; matching the prediction is part of the exit test, not a footnote.
//
// Two riders on the same point.  The composite operator (Lap_7 + (1/3)Lap_wide)
// is NONSINGULAR -- the 7-point part is -12/h^2 exactly where the wide part
// vanishes -- so there is no checkerboard null space.  And the commutation is
// INTERIOR-ONLY, because the first differences fall back to one-sided at the
// box faces; norms below therefore exclude a boundary layer, and report what
// they excluded.
//
// OPTIONAL COLLOCATED DEFECT CORRECTION
// --------------------------------------
// The exact-divergence route remains the default.  VectorSolveRoute::Collocated
// instead uses it as a four-Poisson preconditioner and iterates the residual of
// the operator that is actually used by the finite-difference force chain,
//
//     A_h X = Lap_7 X + (1/3) G_h D_h X.
//
// The initial split solve supplies the inhomogeneous outer-boundary lift.
// Every correction has the homogeneous form of that boundary condition.  On
// this correction space D_h is constructed as -G_h^T, including the boundary
// rows, rather than by independently choosing another one-sided stencil.  This
// makes the mixed term reciprocal and negative semidefinite without changing a
// source, projecting momentum, or fitting a coefficient.
// =============================================================================
#ifndef XCFC_VECTOR_HPP
#define XCFC_VECTOR_HPP

#include "xcfc.hpp"

namespace xcfc {

enum class VectorSolveRoute {
    ExactDivergence = 0,          // historical four-Poisson split (default)
    CollocatedDefectCorrection = 1
};

struct VectorSolveOptions {
    VectorSolveRoute route = VectorSolveRoute::ExactDivergence;
    // <= 0 inherits PoissonSolver::options().tol.  The residual is the vector
    // RMS ||S-A_h X|| / ||S|| over all three components and all cells.
    double residual_tol = 0.0;
    // A safety bound, not a prescribed iteration count.  Convergence is always
    // decided by residual_tol and a hit is reported as non-convergence.
    int max_defect_iterations = 24;
};

// Per-call diagnostics.  The four scalar solves are reported individually
// because they are not interchangeable: the D solve (1) sets the longitudinal
// part and the three component solves (2) inherit it, so a D solve that failed
// to converge poisons all three components while their own stats look clean.
struct VectorSolveStats {
    SolveStats d;             // the divergence solve, Lap D = (3/4) div S
    SolveStats comp[3];       // the three component solves, Lap X^i = ...
    int    cycles_total = 0;
    double seconds_total = 0.0;
    bool   converged = false; // all four converged

    VectorSolveRoute route = VectorSolveRoute::ExactDivergence;
    int    preconditioner_calls = 1;
    int    defect_iterations = 0;
    double vector_rhs_norm = 0.0;
    double collocated_res0 = 0.0;
    double collocated_res = 0.0;
    double collocated_rel0 = 0.0;
    double collocated_rel = 0.0;
    double defect_seconds = 0.0; // includes residual/operator work and solves
    std::vector<double> defect_history; // initial relative residual, then each iterate
};

// --------------------------------------------------------------- operators
// Centred second-order differences, one-sided in the outermost cell.  These are
// the operators whose non-commutation with the 7-point Laplacian produces the
// composition residual documented above; they are exposed so that V1 can
// measure that residual with the SAME operators the solve used.
void divergence(const Grid& g, const double* const Vx,
                const double* Vy, const double* Vz, double* out);
void gradient_component(const Grid& g, const double* f, int dir, double* out);
void laplacian7(const Grid& g, const double* f, double* out);

// Finite-domain correction operators.  divergence_adjoint is the exact
// negative transpose of gradient_component in the ordinary cell-volume inner
// product, including its one-sided boundary rows.  laplacian7_homogeneous uses
// the homogeneous form of `bc` on every face.  Together these define the
// reciprocal operator used by the opt-in defect correction.
void divergence_adjoint(const Grid& g, const double* const Vx,
                        const double* Vy, const double* Vz, double* out);
void laplacian7_homogeneous(const Grid& g, const double* f, OuterBC bc,
                            double* out);
void apply_vector_operator_homogeneous(const Grid& g, OuterBC bc,
                                       const double* const X[3],
                                       double* const out[3]);

// ------------------------------------------------------------------- solve
// Solves (V).  S[0..2] and X[0..2] are n^3 arrays in the solver's own layout
// (src/xcfc.hpp:53-57, idx = (i*n + j)*n + k).  X is output; its incoming
// contents are used as the initial guess only if ps.options().warm_start.
// If Dout is non-null it receives D = d_j X^j from step (1) -- the momentum
// constraint's own field, which the L4 instrument will want.
VectorSolveStats solve_vector_poisson(const Grid& g, PoissonSolver& ps,
                                      const double* const S[3], double* const X[3],
                                      double* Dout = nullptr);

// Selector overload.  The overload above and a default-constructed `options`
// both select ExactDivergence.  CollocatedDefectCorrection freezes the initial
// split solve's affine boundary lift and iterates homogeneous corrections to
// the actual A_h residual.
VectorSolveStats solve_vector_poisson(const Grid& g, PoissonSolver& ps,
                                      const double* const S[3], double* const X[3],
                                      const VectorSolveOptions& options,
                                      double* Dout = nullptr);

// XCFC entry points.  Same operator, different sources; named separately
// because the call sites and the sources are what a reader needs to find.
//
//   solve_vector_X : source is  8 pi f^ij S*_j             (eq. 30)
//   solve_beta     : source is  d_j (2 alpha psi^-6 hatA^ij)  (eq. 33)
//
// THE ORDER IS XCFC'S WHOLE POINT and is feed-forward with NO outer iteration:
//     X (from the METRIC-INDEPENDENT S*_i)  ->  hatA  ->  psi  ->  alpha psi
//     ->  beta
// X's source does not contain the metric, which is exactly what removes the
// local-uniqueness problem CFC had; nothing downstream feeds back into it.
VectorSolveStats solve_vector_X(const Grid& g, PoissonSolver& ps,
                                const double* const S[3], double* const X[3],
                                double* Dout = nullptr);
VectorSolveStats solve_vector_X(const Grid& g, PoissonSolver& ps,
                                const double* const S[3], double* const X[3],
                                const VectorSolveOptions& options,
                                double* Dout = nullptr);
VectorSolveStats solve_beta(const Grid& g, PoissonSolver& ps,
                            const double* const S[3], double* const beta[3],
                            double* Dout = nullptr);
VectorSolveStats solve_beta(const Grid& g, PoissonSolver& ps,
                            const double* const S[3], double* const beta[3],
                            const VectorSolveOptions& options,
                            double* Dout = nullptr);

// ---------------------------------------------------------------- hatA
// hatA^ij = (L X)^ij = d^i X^j + d^j X^i - (2/3) delta^ij d_k X^k   (eq. 29),
// the flat-space conformal Killing (longitudinal) operator.  Symmetric and
// trace-free by construction; stored as the 6 independent components in the
// order xx, yy, zz, xy, xz, yz.  Built with the SAME centred differences the
// solve used, so the composition residual V1 pre-registered is the one that
// recurs here rather than a second, unmeasured one.
void build_hatA(const Grid& g, const double* const X[3], double* const hatA[6]);

// hatA_ij hatA^ij, the scalar that sources eqs. (31) and (32).  Flat conformal
// metric, so raising costs nothing: the contraction is the sum of squares with
// the off-diagonals counted TWICE.
void hatA_squared(const Grid& g, const double* const hatA[6], double* out);

// The beta source, d_j (2 alpha psi^-6 hatA^ij), one component per call.
// `alpha` and `psi` are grid fields.  This is where the derivative chain of
// owner rider 1 lives: hatA is already one discrete derivative of X, and this
// takes a second.
void beta_source(const Grid& g, const double* const hatA[6],
                 const double* alpha, const double* psi, double* const out[3]);

} // namespace xcfc
#endif
