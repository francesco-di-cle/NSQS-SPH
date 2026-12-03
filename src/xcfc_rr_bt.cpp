#include "xcfc_rr_bt.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <type_traits>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace xcfc::rr_bt {
namespace {

constexpr double ONE_FIFTH = 1.0 / 5.0;

bool finite(double x) { return std::isfinite(x); }
bool finite(const Vec3& a) { return finite(a.x) && finite(a.y) && finite(a.z); }
bool finite(const Stf3& a) {
    return finite(a.xx) && finite(a.yy) && finite(a.zz) && finite(a.xy) &&
           finite(a.xz) && finite(a.yz);
}
bool finite(const Sym3& a) {
    return finite(a.xx) && finite(a.yy) && finite(a.zz) && finite(a.xy) &&
           finite(a.xz) && finite(a.yz);
}

Vec3 add(const Vec3& a, const Vec3& b) {
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}
Vec3 sub(const Vec3& a, const Vec3& b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}
Vec3 mul(double s, const Vec3& a) { return {s * a.x, s * a.y, s * a.z}; }
double dot(const Vec3& a, const Vec3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y,
            a.z * b.x - a.x * b.z,
            a.x * b.y - a.y * b.x};
}
double norm(const Vec3& a) { return std::sqrt(std::max(0.0, dot(a, a))); }

Stf3 sub(const Stf3& a, const Stf3& b) {
    return {a.xx - b.xx, a.yy - b.yy, a.zz - b.zz,
            a.xy - b.xy, a.xz - b.xz, a.yz - b.yz};
}

Stf3 add(const Stf3& a, const Stf3& b) {
    return {a.xx + b.xx, a.yy + b.yy, a.zz + b.zz,
            a.xy + b.xy, a.xz + b.xz, a.yz + b.yz};
}

Stf3 mul(double s, const Stf3& a) {
    return {s*a.xx,s*a.yy,s*a.zz,s*a.xy,s*a.xz,s*a.yz};
}

double contraction(const Stf3& a, const Stf3& b) {
    return a.xx * b.xx + a.yy * b.yy + a.zz * b.zz +
           2.0 * (a.xy * b.xy + a.xz * b.xz + a.yz * b.yz);
}
double norm(const Stf3& a) {
    return std::sqrt(std::max(0.0, contraction(a, a)));
}
Vec3 apply(const Stf3& a, const Vec3& x) {
    return {a.xx * x.x + a.xy * x.y + a.xz * x.z,
            a.xy * x.x + a.yy * x.y + a.yz * x.z,
            a.xz * x.x + a.yz * x.y + a.zz * x.z};
}

// C(A,B)_i = eps_ijk A_jm B_km.
Vec3 epsilon_product(const Stf3& a, const Stf3& b) {
    const Vec3 ar0{a.xx, a.xy, a.xz}, ar1{a.xy, a.yy, a.yz},
               ar2{a.xz, a.yz, a.zz};
    const Vec3 br0{b.xx, b.xy, b.xz}, br1{b.xy, b.yy, b.yz},
               br2{b.xz, b.yz, b.zz};
    return {dot(ar1, br2) - dot(ar2, br1),
            dot(ar2, br0) - dot(ar0, br2),
            dot(ar0, br1) - dot(ar1, br0)};
}

double inertia_quadratic(const Sym3& inertia, const Vec3& v) {
    const Vec3 iv{
        inertia.xx*v.x+inertia.xy*v.y+inertia.xz*v.z,
        inertia.xy*v.x+inertia.yy*v.y+inertia.yz*v.z,
        inertia.xz*v.x+inertia.yz*v.y+inertia.zz*v.z};
    return dot(v,iv);
}

// Sum_a m_a |R (x_a-X_cm)|^2 = tr(R I R) using only the exact
// rest-mass inertia.  This is the source-level counterpart of the independent
// particle sum in evaluate().
double reaction_response_sq(const Stf3& r, const Sym3& inertia) {
    const Vec3 row0{r.xx,r.xy,r.xz};
    const Vec3 row1{r.xy,r.yy,r.yz};
    const Vec3 row2{r.xz,r.yz,r.zz};
    return std::max(0.0,inertia_quadratic(inertia,row0)+
                         inertia_quadratic(inertia,row1)+
                         inertia_quadratic(inertia,row2));
}

Vec3 epsilon_product(const Sym3& a, const Stf3& b) {
    const Vec3 ar0{a.xx, a.xy, a.xz}, ar1{a.xy, a.yy, a.yz},
               ar2{a.xz, a.yz, a.zz};
    const Vec3 br0{b.xx, b.xy, b.xz}, br1{b.xy, b.yy, b.yz},
               br2{b.xz, b.yz, b.zz};
    return {dot(ar1, br2) - dot(ar2, br1),
            dot(ar2, br0) - dot(ar0, br2),
            dot(ar0, br1) - dot(ar1, br0)};
}

struct Compensated {
    double sum = 0.0, corr = 0.0;
    void put(double x) {
        const double n = sum + x;
        corr += (std::fabs(sum) >= std::fabs(x))
              ? (sum - n) + x : (x - n) + sum;
        sum = n;
    }
    double value() const { return sum + corr; }
};

struct BlockSums {
    // work box/frame; torque box xyz; torque frame xyz; P xyz
    std::array<Compensated, 11> q{};
};

bool config_valid(const Config& c) {
    return c.primary_points >= 7 && c.control_points >= 6 &&
           c.primary_points > c.control_points &&
           finite(c.max_relative_derivative_disagreement) &&
           c.max_relative_derivative_disagreement >= 0.0 &&
           finite(c.absolute_derivative_floor_factor) &&
           c.absolute_derivative_floor_factor > 0.0 &&
           finite(c.max_dt_ratio) && c.max_dt_ratio >= 1.0 &&
           finite(c.max_input_trace_relative) &&
           c.max_input_trace_relative >= 0.0 &&
           finite(c.max_source_moment_relative) &&
           c.max_source_moment_relative >= 0.0 &&
           finite(c.max_kinematic_moment_relative) &&
           c.max_kinematic_moment_relative >= 0.0 &&
           finite(c.max_dipole_noninertial_relative) &&
           c.max_dipole_noninertial_relative >= 0.0 &&
           finite(c.max_adjoint_partition_error) &&
           c.max_adjoint_partition_error >= 0.0 &&
           finite(c.max_adjoint_position_relative) &&
           c.max_adjoint_position_relative >= 0.0 &&
           finite(c.max_canonical_identity_relative) &&
           c.max_canonical_identity_relative >= 0.0 &&
           c.reduction_block_size > 0;
}

// Fornberg's recursion for finite-difference weights at u=0.  This avoids the
// badly conditioned monomial/Vandermonde solve that is especially damaging to
// a causal fifth derivative.  u is scaled to [-1,0]; the caller restores the
// physical span below.
bool derivative_weights(const std::vector<long double>& u, int order,
                        std::vector<long double>& w) {
    const std::size_t n = u.size();
    if (order < 0 || static_cast<std::size_t>(order) >= n) return false;
    std::vector<std::vector<long double>> c(
        n, std::vector<long double>(static_cast<std::size_t>(order) + 1,
                                    0.0L));
    c[0][0] = 1.0L;
    long double c1 = 1.0L;
    long double c4 = u[0];
    for (std::size_t i = 1; i < n; ++i) {
        const int mn = std::min<int>(static_cast<int>(i), order);
        long double c2 = 1.0L;
        const long double c5 = c4;
        c4 = u[i];
        for (std::size_t j = 0; j < i; ++j) {
            const long double c3 = u[i] - u[j];
            if (!(std::fabs(c3) > 1.0e-30L)) return false;
            c2 *= c3;
            if (j + 1 == i) {
                for (int k = mn; k >= 1; --k) {
                    c[i][static_cast<std::size_t>(k)] =
                        c1 * (static_cast<long double>(k) *
                              c[i-1][static_cast<std::size_t>(k-1)] -
                              c5 * c[i-1][static_cast<std::size_t>(k)]) / c2;
                }
                c[i][0] = -c1 * c5 * c[i-1][0] / c2;
            }
            for (int k = mn; k >= 1; --k) {
                c[j][static_cast<std::size_t>(k)] =
                    (c4 * c[j][static_cast<std::size_t>(k)] -
                     static_cast<long double>(k) *
                     c[j][static_cast<std::size_t>(k-1)]) / c3;
            }
            c[j][0] = c4 * c[j][0] / c3;
        }
        c1 = c2;
    }
    w.resize(n);
    for (std::size_t i = 0; i < n; ++i)
        w[i] = c[i][static_cast<std::size_t>(order)];
    return true;
}

template<class Getter, class Value>
bool differentiate(const std::deque<Module::HistoryRow>& history,
                   std::size_t points, int order, Getter get, Value& out) {
    if (history.size() < points || points <= static_cast<std::size_t>(order))
        return false;
    const std::size_t begin = history.size() - points;
    const long double tn = static_cast<long double>(history.back().t);
    const long double span = tn - static_cast<long double>(history[begin].t);
    if (!(span > 0.0L)) return false;
    std::vector<long double> u(points);
    for (std::size_t i = 0; i < points; ++i)
        u[i] = (static_cast<long double>(history[begin + i].t) - tn) / span;
    std::vector<long double> w;
    if (!derivative_weights(u, order, w)) return false;
    long double scale = 1.0L;
    for (int k = 0; k < order; ++k) scale /= span;

    // Value is either Vec3 or Stf3; accumulate through its public fields.
    out = Value{};
    auto put = [&](double& dst, auto member) {
        long double s = 0.0L;
        for (std::size_t i = 0; i < points; ++i)
            s += w[i] * static_cast<long double>(member(get(history[begin+i])));
        dst = static_cast<double>(s * scale);
    };
    if constexpr (std::is_same<Value, Vec3>::value) {
        put(out.x, [](const Vec3& v){ return v.x; });
        put(out.y, [](const Vec3& v){ return v.y; });
        put(out.z, [](const Vec3& v){ return v.z; });
    } else {
        put(out.xx, [](const Stf3& v){ return v.xx; });
        put(out.yy, [](const Stf3& v){ return v.yy; });
        put(out.zz, [](const Stf3& v){ return v.zz; });
        put(out.xy, [](const Stf3& v){ return v.xy; });
        put(out.xz, [](const Stf3& v){ return v.xz; });
        put(out.yz, [](const Stf3& v){ return v.yz; });
    }
    return finite(out);
}

bool seam_finite(const FluxSeam& s) {
    return finite(s.energy_out_extra) && finite(s.angular_out_extra) &&
           finite(s.linear_out);
}

Vec3 trapezoid(const Vec3& a, const Vec3& b, double half_dt) {
    return mul(half_dt, add(a, b));
}

Vec3 nan_vec() {
    const double q = std::numeric_limits<double>::quiet_NaN();
    return {q, q, q};
}

Stf3 project_stf(Stf3 a) {
    const double tr = (a.xx + a.yy + a.zz) / 3.0;
    a.xx -= tr; a.yy -= tr; a.zz -= tr;
    return a;
}

const std::array<Stf3,5>& stf_basis() {
    static const double is2 = 1.0/std::sqrt(2.0);
    static const double is6 = 1.0/std::sqrt(6.0);
    static const std::array<Stf3,5> b{{
        { is2,-is2, 0.0, 0.0,0.0,0.0},
        { is6, is6,-2.0*is6,0.0,0.0,0.0},
        { 0.0,0.0,0.0,is2,0.0,0.0},
        { 0.0,0.0,0.0,0.0,is2,0.0},
        { 0.0,0.0,0.0,0.0,0.0,is2}
    }};
    return b;
}

std::array<double,5> stf_coordinates(const Stf3& a) {
    std::array<double,5> c{};
    const auto& b=stf_basis();
    for (std::size_t k=0;k<c.size();++k) c[k]=contraction(a,b[k]);
    return c;
}

Stf3 stf_from_coordinates(const std::array<double,5>& c) {
    Stf3 a{};
    const auto& b=stf_basis();
    for (std::size_t k=0;k<c.size();++k) a=add(a,mul(c[k],b[k]));
    return project_stf(a);
}

double array_norm(const std::array<double,5>& a) {
    long double s=0.0L;
    for (double v:a) s+=(long double)v*(long double)v;
    return std::sqrt(std::max(0.0,(double)s));
}

double array_dot(const std::array<double,5>& a,
                 const std::array<double,5>& b) {
    long double s=0.0L;
    for (std::size_t k=0;k<a.size();++k)
        s+=(long double)a[k]*(long double)b[k];
    return (double)s;
}

// Weighted, causal local-polynomial fit in scaled time.  Modified
// Gram--Schmidt with a re-orthogonalisation pass is used deliberately: forming
// the normal equations squares the condition number precisely where the
// endpoint second derivative is most vulnerable.
bool local_qdot_fit(const std::vector<double>& t,
                    const std::vector<Stf3>& qdot, int degree,
                    Stf3& first, Stf3& second,
                    std::array<Stf3,6>* coefficients=nullptr) {
    const std::size_t n=t.size();
    const std::size_t p=static_cast<std::size_t>(degree+1);
    if (degree < 2 || degree > 5 || n < p || qdot.size()!=n ||
        !(t.back()>t.front()))
        return false;
    const long double tn=(long double)t.back();
    const long double span=tn-(long double)t.front();
    if (!(span>0.0L)) return false;
    std::vector<long double> u(n), sw(n);
    for (std::size_t i=0;i<n;++i) {
        u[i]=((long double)t[i]-tn)/span;
        const long double z=std::min(1.0L,std::fabs(u[i]));
        const long double k=1.0L-z*z*z;
        sw[i]=std::sqrt(std::max(0.0L,k*k*k));
    }
    std::vector<std::vector<long double>> q(p,std::vector<long double>(n));
    std::vector<std::vector<long double>> r(p,std::vector<long double>(p));
    for (std::size_t j=0;j<p;++j) {
        std::vector<long double> v(n);
        long double raw2=0.0L;
        for (std::size_t i=0;i<n;++i) {
            long double uj=1.0L;
            for (std::size_t k=0;k<j;++k) uj*=u[i];
            v[i]=sw[i]*uj; raw2+=v[i]*v[i];
        }
        for (int pass=0;pass<2;++pass) {
            for (std::size_t k=0;k<j;++k) {
                long double z=0.0L;
                for (std::size_t i=0;i<n;++i) z+=q[k][i]*v[i];
                r[k][j]+=z;
                for (std::size_t i=0;i<n;++i) v[i]-=z*q[k][i];
            }
        }
        long double v2=0.0L;
        for (long double z:v) v2+=z*z;
        const long double vn=std::sqrt(std::max(0.0L,v2));
        const long double raw=std::sqrt(std::max(0.0L,raw2));
        if (!(vn>256.0L*std::numeric_limits<long double>::epsilon()*
                       std::max(raw,1.0L))) return false;
        r[j][j]=vn;
        for (std::size_t i=0;i<n;++i) q[j][i]=v[i]/vn;
    }

    if (coefficients) *coefficients={};
    auto fit_component=[&](double Stf3::*member, double& d1, double& d2) {
        std::vector<long double> z(p,0.0L),c(p,0.0L);
        for (std::size_t j=0;j<p;++j)
            for (std::size_t i=0;i<n;++i)
                z[j]+=q[j][i]*sw[i]*(long double)(qdot[i].*member);
        for (std::size_t jj=p;jj-->0;) {
            long double s=z[jj];
            for (std::size_t k=jj+1;k<p;++k) s-=r[jj][k]*c[k];
            if (!(std::fabs(r[jj][jj])>0.0L)) return false;
            c[jj]=s/r[jj][jj];
        }
        if (coefficients)
            for (std::size_t j=0;j<p;++j)
                ((*coefficients)[j].*member)=(double)c[j];
        d1=(double)(c[1]/span);
        d2=(double)(2.0L*c[2]/(span*span));
        return finite(d1) && finite(d2);
    };
    first={}; second={};
    bool ok=true;
    ok=ok&&fit_component(&Stf3::xx,first.xx,second.xx);
    ok=ok&&fit_component(&Stf3::yy,first.yy,second.yy);
    ok=ok&&fit_component(&Stf3::zz,first.zz,second.zz);
    ok=ok&&fit_component(&Stf3::xy,first.xy,second.xy);
    ok=ok&&fit_component(&Stf3::xz,first.xz,second.xz);
    ok=ok&&fit_component(&Stf3::yz,first.yz,second.yz);
    first=project_stf(first); second=project_stf(second);
    if (coefficients)
        for (Stf3& c:*coefficients) c=project_stf(c);
    return ok&&finite(first)&&finite(second);
}

struct TorqueSvdResult {
    std::array<double,5> x{};
    std::array<std::array<double,5>,3> rowspace{};
    std::array<double,3> singular{{0.0,0.0,0.0}};
    // `rank` applies the configured reporting cutoff.  `algebra_rank` keeps
    // every numerically resolved nonzero mode for bounded KKT operations,
    // which never divide directly by a small singular value.
    int rank=0;
    int algebra_rank=0;
    bool correction_limited=false;
    double correction_norm=0.0;
    double correction_limit=0.0;
};

// One-sided Jacobi SVD for the fixed 3x5 torque map.  If the unconstrained
// pseudoinverse would exceed max_solution_norm, solve the rotationally
// invariant trust-region problem with one Tikhonov multiplier chosen by
// bisection.  Thus a nearly axisymmetric inertia cannot turn a tiny torque
// component into an unbounded force, while well-conditioned small modes are
// retained.  No A^T A normal equations are formed.
bool torque_svd_solve(const std::array<std::array<double,5>,3>& ain,
                      const Vec3& bin, double relative_cutoff,
                      double max_solution_norm,
                      TorqueSvdResult& out) {
    constexpr std::size_t m=3,n=5;
    std::array<std::array<long double,n>,m> a{};
    std::array<std::array<long double,n>,n> v{};
    for (std::size_t i=0;i<m;++i)
        for (std::size_t j=0;j<n;++j) a[i][j]=(long double)ain[i][j];
    for (std::size_t i=0;i<n;++i) v[i][i]=1.0L;
    for (int sweep=0;sweep<80;++sweep) {
        bool changed=false;
        for (std::size_t p=0;p<n;++p) for (std::size_t q=p+1;q<n;++q) {
            long double aa=0.0L,bb=0.0L,ab=0.0L;
            for (std::size_t i=0;i<m;++i) {
                aa+=a[i][p]*a[i][p]; bb+=a[i][q]*a[i][q];
                ab+=a[i][p]*a[i][q];
            }
            if (!(aa>0.0L&&bb>0.0L)) continue;
            if (std::fabs(ab)<=32.0L*std::numeric_limits<long double>::epsilon()*
                                  std::sqrt(aa*bb)) continue;
            const long double theta=0.5L*std::atan2(2.0L*ab,bb-aa);
            const long double c=std::cos(theta),s=std::sin(theta);
            for (std::size_t i=0;i<m;++i) {
                const long double ap=a[i][p],aq=a[i][q];
                a[i][p]=c*ap-s*aq; a[i][q]=s*ap+c*aq;
            }
            for (std::size_t i=0;i<n;++i) {
                const long double vp=v[i][p],vq=v[i][q];
                v[i][p]=c*vp-s*vq; v[i][q]=s*vp+c*vq;
            }
            changed=true;
        }
        if (!changed) break;
    }
    std::array<long double,n> sigma{};
    for (std::size_t j=0;j<n;++j) {
        long double s=0.0L;
        for (std::size_t i=0;i<m;++i) s+=a[i][j]*a[i][j];
        sigma[j]=std::sqrt(std::max(0.0L,s));
    }
    std::array<std::size_t,n> order{{0,1,2,3,4}};
    std::sort(order.begin(),order.end(),[&](std::size_t i,std::size_t j){
        return sigma[i]>sigma[j];
    });
    const long double smax=sigma[order[0]];
    const long double cutoff=(long double)relative_cutoff*smax;
    const std::array<long double,m> b{{(long double)bin.x,(long double)bin.y,
                                       (long double)bin.z}};
    out={};
    std::array<std::size_t,3> kept{};
    std::array<long double,3> ub{};
    const long double numerical_cutoff=
        256.0L*std::numeric_limits<long double>::epsilon()*smax;
    for (std::size_t kk=0;kk<n && out.algebra_rank<3;++kk) {
        const std::size_t j=order[kk];
        if (!(sigma[j]>numerical_cutoff) || !(sigma[j]>0.0L)) continue;
        for (std::size_t i=0;i<n;++i)
            out.rowspace[(std::size_t)out.algebra_rank][i]=(double)v[i][j];
        out.singular[(std::size_t)out.algebra_rank]=(double)sigma[j];
        ++out.algebra_rank;
        if (sigma[j]>cutoff) {
            long double abd=0.0L;
            for (std::size_t i=0;i<m;++i) abd+=a[i][j]*b[i];
            kept[(std::size_t)out.rank]=j;
            ub[(std::size_t)out.rank]=abd/sigma[j];
            ++out.rank;
        }
    }
    auto norm_at=[&](long double lambda) {
        long double z=0.0L;
        for (int k=0;k<out.rank;++k) {
            const long double sk=sigma[kept[(std::size_t)k]];
            const long double c=sk*ub[(std::size_t)k]/(sk*sk+lambda*lambda);
            z+=c*c;
        }
        return std::sqrt(std::max(0.0L,z));
    };
    long double lambda=0.0L;
    const long double limit=(long double)max_solution_norm;
    const long double raw_norm=norm_at(0.0L);
    if (raw_norm>limit && limit==0.0L) {
        out.correction_limited=true;
        out.correction_norm=0.0;
        out.correction_limit=0.0;
        return finite((double)smax);
    }
    if (raw_norm>limit) {
        out.correction_limited=true;
        long double lo=0.0L,hi=std::max(smax,1.0e-300L);
        for (int k=0;k<80&&norm_at(hi)>limit;++k) hi*=2.0L;
        for (int k=0;k<100;++k) {
            const long double mid=0.5L*(lo+hi);
            if (norm_at(mid)>limit) lo=mid; else hi=mid;
        }
        lambda=hi;
    }
    for (int k=0;k<out.rank;++k) {
        const std::size_t j=kept[(std::size_t)k];
        const long double sk=sigma[j];
        const long double coeff=sk*ub[(std::size_t)k]/
            (sk*sk+lambda*lambda);
        for (std::size_t i=0;i<n;++i)
            out.x[i]+=(double)(v[i][j]*coeff);
    }
    out.correction_norm=array_norm(out.x);
    out.correction_limit=max_solution_norm;
    for (double z:out.x) if (!finite(z)) return false;
    return finite((double)smax);
}

Vec3 torque_map_apply(const std::array<std::array<double,5>,3>& a,
                      const std::array<double,5>& r) {
    double z[3]={0.0,0.0,0.0};
    for (int i=0;i<3;++i)
        for (int j=0;j<5;++j) z[i]+=a[(std::size_t)i][(std::size_t)j]*r[(std::size_t)j];
    return {z[0],z[1],z[2]};
}

struct JointBudgetResult {
    bool feasible=false;
    bool energy_boundary_active=false;
    bool model_radius_exceeded=false;
    int failure_stage=0;
    std::array<double,5> r{};
    std::array<double,5> correction{};
    double correction_norm=0.0;
    double rowspace_correction_norm=0.0;
    double nullspace_correction_norm=0.0;
};

// Minimum Euclidean-STF correction to the monochromatic reference that lies
// inside BOTH the torque ball and energy slab.  The torque map is already
// scaled to O(1).  The convex projection has only two possible active sets:
// torque alone, or torque plus the nearer energy-slab boundary.  For either
// set the KKT system diagonalises in the resolved right-singular vectors, so
// only a scalar multiplier is bisected; no normal equations or generic
// optimiser are used.  The reference-relative radius is telemetry only;
// physical acceptance is decided from the exact inertia-weighted force below.
bool joint_budget_project(
    const std::array<std::array<double,5>,3>& amap,
    const TorqueSvdResult& geom,
    const Vec3& torque_residual_at_reference,
    const std::array<double,5>& energy_row,
    const std::array<double,5>& reference,
    double torque_budget,double energy_budget,double correction_radius,
    JointBudgetResult& out) {
    out={};
    if (!finite(torque_residual_at_reference)||
        !finite(torque_budget)||torque_budget<0.0||
        !finite(energy_budget)||energy_budget<0.0||
        !finite(correction_radius)||correction_radius<0.0)
        return false;

    auto add_scaled=[](std::array<double,5>& a,
                       const std::array<double,5>& b,double s) {
        for (std::size_t k=0;k<a.size();++k) a[k]+=s*b[k];
    };
    auto residual=[&](const std::array<double,5>& d) {
        return add(torque_residual_at_reference,torque_map_apply(amap,d));
    };
    std::array<double,5> btq{};
    const double qv[3]={torque_residual_at_reference.x,
                        torque_residual_at_reference.y,
                        torque_residual_at_reference.z};
    for (int i=0;i<3;++i) for (int k=0;k<5;++k)
        btq[(std::size_t)k]+=amap[(std::size_t)i][(std::size_t)k]*qv[i];
    // Discarded singular directions are never inverted.  Their true residual
    // remains in residual() and must fit inside the declared torque budget.
    std::array<double,5> btq_retained{};
    for (int j=0;j<geom.algebra_rank;++j) {
        const auto& v=geom.rowspace[(std::size_t)j];
        add_scaled(btq_retained,v,array_dot(v,btq));
    }

    auto torque_only_at=[&](double mu) {
        std::array<double,5> d{};
        if (!(mu>0.0)) return d;
        const double invmu=1.0/mu;
        for (int j=0;j<geom.algebra_rank;++j) {
            const auto& v=geom.rowspace[(std::size_t)j];
            const double sigma=geom.singular[(std::size_t)j];
            const double z=array_dot(v,btq_retained);
            add_scaled(d,v,-z/(invmu+sigma*sigma));
        }
        return d;
    };
    auto find_torque_projection=[&](std::array<double,5>& d) {
        d={};
        if (norm(torque_residual_at_reference)<=torque_budget) return true;
        double lo=0.0,hi=1.0;
        for (int k=0;k<160 &&
                norm(residual(torque_only_at(hi)))>torque_budget;++k)
            hi*=2.0;
        if (!finite(hi)||
            norm(residual(torque_only_at(hi)))>
                torque_budget*(1.0+2.0e-12)+1.0e-300)
            return false;
        for (int k=0;k<100;++k) {
            const double mid=0.5*(lo+hi);
            if (norm(residual(torque_only_at(mid)))>torque_budget) lo=mid;
            else hi=mid;
        }
        d=torque_only_at(hi);
        return true;
    };

    auto energy_torque_at=[&](double mu,double delta,
                              std::array<double,5>& d) {
        std::array<double,5> a=energy_row,mu_b{};
        if (mu>0.0) {
            const double invmu=1.0/mu;
            for (int j=0;j<geom.algebra_rank;++j) {
                const auto& v=geom.rowspace[(std::size_t)j];
                const double sigma=geom.singular[(std::size_t)j];
                const double den=invmu+sigma*sigma;
                const double ep=array_dot(v,energy_row);
                const double bp=array_dot(v,btq_retained);
                add_scaled(a,v,(invmu/den-1.0)*ep);
                add_scaled(mu_b,v,bp/den);
            }
        }
        const double leverage=array_dot(energy_row,a);
        const double lev_floor=128.0*std::numeric_limits<double>::epsilon()*
            std::max(array_dot(energy_row,energy_row),1.0e-300);
        if (!(leverage>lev_floor)||!finite(leverage)) return false;
        const double lambda=(delta+array_dot(energy_row,mu_b))/leverage;
        d=mu_b;
        for (double& z:d) z=-z;
        add_scaled(d,a,lambda);
        for (double z:d) if (!finite(z)) return false;
        return true;
    };
    auto find_energy_torque_projection=[&](double delta,
                                            std::array<double,5>& d) {
        if (!energy_torque_at(0.0,delta,d)) return false;
        if (norm(residual(d))<=torque_budget) return true;
        double lo=0.0,hi=1.0;
        std::array<double,5> trial{};
        bool reached=false;
        for (int k=0;k<160;++k) {
            if (!energy_torque_at(hi,delta,trial)) return false;
            if (norm(residual(trial))<=torque_budget) { reached=true;break; }
            hi*=2.0;
            if (!finite(hi)) return false;
        }
        if (!reached) return false;
        for (int k=0;k<100;++k) {
            const double mid=0.5*(lo+hi);
            if (!energy_torque_at(mid,delta,trial)) return false;
            if (norm(residual(trial))>torque_budget) lo=mid; else hi=mid;
        }
        return energy_torque_at(hi,delta,d);
    };

    std::array<double,5> d{};
    if (!find_torque_projection(d)) { out.failure_stage=1;return false; }
    const double energy_change=array_dot(energy_row,d);
    if (std::fabs(energy_change)>energy_budget) {
        out.energy_boundary_active=true;
        const double boundary=std::copysign(energy_budget,energy_change);
        if (!find_energy_torque_projection(boundary,d)) {
            out.failure_stage=2;return false;
        }
    }
    out.correction_norm=array_norm(d);
    std::array<double,5> row{};
    for (int j=0;j<geom.algebra_rank;++j) {
        const auto& v=geom.rowspace[(std::size_t)j];
        add_scaled(row,v,array_dot(v,d));
    }
    std::array<double,5> nul=d;
    add_scaled(nul,row,-1.0);
    out.rowspace_correction_norm=array_norm(row);
    out.nullspace_correction_norm=array_norm(nul);
    out.model_radius_exceeded=out.correction_norm>
        correction_radius*(1.0+2.0e-11)+1.0e-300;
    out.correction=d;
    out.r=reference;
    add_scaled(out.r,d,1.0);
    const double efinal=array_dot(energy_row,out.r);
    const double eref=array_dot(energy_row,reference);
    if (!finite(efinal)||std::fabs(efinal-eref)>energy_budget*(1.0+2.0e-11)+
                                               1.0e-300 ||
        norm(residual(d))>torque_budget*(1.0+2.0e-11)+1.0e-300)
        { out.failure_stage=4;return false; }
    for (double z:out.r) if (!finite(z)) return false;
    out.feasible=true;
    return true;
}

bool flux_config_valid(const FluxMatchConfig& c) {
    return c.min_fit_points>=static_cast<std::size_t>(c.primary_degree+2) &&
        c.min_multiscale_fit_points>=
            static_cast<std::size_t>(c.control_degree+2) &&
        c.min_multiscale_fit_points<=c.min_fit_points &&
        c.q3_min_fit_points>=static_cast<std::size_t>(c.q3_degree+2) &&
        c.max_history_points>=std::max(c.min_fit_points,
                                       c.q3_min_fit_points) &&
        c.primary_degree==5 && c.control_degree==5 && c.q3_degree==2 &&
        finite(c.q3_target_period_fraction)&&
            c.q3_target_period_fraction>0.0&&
        finite(c.q3_min_history_span)&&c.q3_min_history_span>0.0&&
        finite(c.q3_max_history_span)&&
            c.q3_max_history_span>=c.q3_min_history_span&&
        finite(c.q3_control_span_fraction)&&
            std::abs(c.q3_control_span_fraction-0.80)<=1.0e-12&&
        finite(c.q3_validation_span_fraction)&&
            std::abs(c.q3_validation_span_fraction-0.60)<=1.0e-12&&
        finite(c.q3_holdout_fraction)&&
            std::abs(c.q3_holdout_fraction-0.40)<=1.0e-12&&
        finite(c.q3_max_gap_fraction)&&c.q3_max_gap_fraction>0.0&&
        finite(c.max_history_gap_fraction)&&
            c.max_history_gap_fraction>0.0&&
        finite(c.q3_calibrated_passband_omegaH)&&
            c.q3_calibrated_passband_omegaH>0.0&&
        finite(c.q3_tested_envelope_omegaH)&&
            c.q3_tested_envelope_omegaH>=
                c.q3_calibrated_passband_omegaH&&
        finite(c.target_period_fraction)&&c.target_period_fraction>0.0&&
        finite(c.min_history_span)&&c.min_history_span>0.0&&
        finite(c.max_history_span)&&c.max_history_span>=c.min_history_span&&
        finite(c.span_smoothing)&&c.span_smoothing>0.0&&c.span_smoothing<=1.0&&
        finite(c.max_derivative_disagreement)&&c.max_derivative_disagreement>=0.0&&
        finite(c.max_q3_span_spread)&&c.max_q3_span_spread>=0.0&&
        finite(c.derivative_floor_factor)&&c.derivative_floor_factor>0.0&&
        // These three fractions define one calibrated estimator, rather than
        // independent tuning knobs.  Reject unvalidated variants explicitly.
        finite(c.derivative_control_span_fraction)&&
            std::abs(c.derivative_control_span_fraction-0.80)<=1.0e-12&&
        finite(c.derivative_validation_span_fraction)&&
            std::abs(c.derivative_validation_span_fraction-0.65)<=1.0e-12&&
        finite(c.max_q3_holdout_relative_error)&&
            c.max_q3_holdout_relative_error>0.0&&
        finite(c.min_q3_signal_to_control)&&c.min_q3_signal_to_control>=0.0&&
        finite(c.svd_relative_cutoff)&&c.svd_relative_cutoff>0.0&&
        finite(c.max_torque_correction_factor)&&
            c.max_torque_correction_factor>=0.0&&
        finite(c.max_torque_relative_residual)&&c.max_torque_relative_residual>=0.0&&
        finite(c.max_torque_projection_fraction)&&c.max_torque_projection_fraction>=0.0&&
        finite(c.min_energy_null_fraction)&&c.min_energy_null_fraction>=0.0&&
        finite(c.max_energy_correction_factor)&&c.max_energy_correction_factor>=0.0&&
        finite(c.max_joint_correction_factor)&&c.max_joint_correction_factor>=0.0&&
        finite(c.max_energy_relative_residual)&&c.max_energy_relative_residual>=0.0&&
        finite(c.max_reaction_to_pattern_acceleration)&&
            c.max_reaction_to_pattern_acceleration>0.0&&
        finite(c.max_harmonicity_residual)&&c.max_harmonicity_residual>=0.0&&
        finite(c.max_q3_conditioning_relative_change)&&
            c.max_q3_conditioning_relative_change>=0.0&&
        finite(c.startup_qualification_support_factor)&&
            std::abs(c.startup_qualification_support_factor-
                (1.0+c.q3_holdout_fraction))<=1.0e-12&&
        finite(c.activation_history_spans)&&c.activation_history_spans>=0.0&&
        c.period_median_samples>0;
}

} // namespace

const char* accept_code_name(AcceptCode c) {
    switch (c) {
    case AcceptCode::ready: return "ready";
    case AcceptCode::warming_up: return "warming_up";
    case AcceptCode::invalid_configuration: return "invalid_configuration";
    case AcceptCode::wrong_source_model: return "wrong_source_model";
    case AcceptCode::invalid_frame: return "invalid_frame";
    case AcceptCode::nonfinite_source: return "nonfinite_source";
    case AcceptCode::nonpositive_mass: return "nonpositive_mass";
    case AcceptCode::non_stf_source: return "non_stf_source";
    case AcceptCode::stale_source: return "stale_source";
    case AcceptCode::inconsistent_source: return "inconsistent_source";
    case AcceptCode::noncontiguous_step: return "noncontiguous_step";
    case AcceptCode::nonmonotone_time: return "nonmonotone_time";
    case AcceptCode::timestep_ratio_exceeded: return "timestep_ratio_exceeded";
    case AcceptCode::derivative_failure: return "derivative_failure";
    case AcceptCode::derivative_error_exceeded:
        return "derivative_error_exceeded";
    case AcceptCode::eligibility_latched: return "eligibility_latched";
    }
    return "unknown";
}

const char* ledger_code_name(LedgerCode c) {
    switch (c) {
    case LedgerCode::accepted: return "accepted";
    case LedgerCode::initialized: return "initialized";
    case LedgerCode::invalid_evaluation: return "invalid_evaluation";
    case LedgerCode::evaluation_frame_mismatch:
        return "evaluation_frame_mismatch";
    case LedgerCode::seam_not_declared: return "seam_not_declared";
    case LedgerCode::seam_frame_mismatch: return "seam_frame_mismatch";
    case LedgerCode::nonfinite_seam: return "nonfinite_seam";
    case LedgerCode::noncontiguous_step: return "noncontiguous_step";
    case LedgerCode::nonmonotone_time: return "nonmonotone_time";
    }
    return "unknown";
}

const char* action_code_name(ActionCode c) {
    switch (c) {
    case ActionCode::same_source_action_valid:
        return "same_source_action_valid";
    case ActionCode::source_not_ready: return "source_not_ready";
    case ActionCode::wrong_action_model: return "wrong_action_model";
    case ActionCode::wrong_source_model: return "wrong_source_model";
    case ActionCode::wrong_frame: return "wrong_frame";
    case ActionCode::stale_action: return "stale_action";
    case ActionCode::inconsistent_action: return "inconsistent_action";
    case ActionCode::invalid_sizes: return "invalid_sizes";
    case ActionCode::nonfinite_action: return "nonfinite_action";
    case ActionCode::nonpositive_source_weight:
        return "nonpositive_source_weight";
    case ActionCode::invalid_adjoint_index: return "invalid_adjoint_index";
    case ActionCode::adjoint_partition_failure:
        return "adjoint_partition_failure";
    case ActionCode::adjoint_first_moment_failure:
        return "adjoint_first_moment_failure";
    case ActionCode::source_mass_mismatch: return "source_mass_mismatch";
    case ActionCode::source_dipole_mismatch:
        return "source_dipole_mismatch";
    case ActionCode::source_quadrupole_mismatch:
        return "source_quadrupole_mismatch";
    case ActionCode::source_dipole_rate_mismatch:
        return "source_dipole_rate_mismatch";
    case ActionCode::source_quadrupole_rate_mismatch:
        return "source_quadrupole_rate_mismatch";
    case ActionCode::canonical_identity_failure:
        return "canonical_identity_failure";
    }
    return "unknown";
}

const char* flux_match_code_name(FluxMatchCode c) {
    switch (c) {
    case FluxMatchCode::ready: return "ready";
    case FluxMatchCode::ready_zero_flux: return "ready_zero_flux";
    case FluxMatchCode::warming_up: return "warming_up";
    case FluxMatchCode::startup_qualifying: return "startup_qualifying";
    case FluxMatchCode::startup_qualification_exceeded:
        return "startup_qualification_exceeded";
    case FluxMatchCode::invalid_configuration: return "invalid_configuration";
    case FluxMatchCode::invalid_source: return "invalid_source";
    case FluxMatchCode::inconsistent_source: return "inconsistent_source";
    case FluxMatchCode::particle_set_changed: return "particle_set_changed";
    case FluxMatchCode::noncontiguous_step: return "noncontiguous_step";
    case FluxMatchCode::nonmonotone_time: return "nonmonotone_time";
    case FluxMatchCode::fit_failure: return "fit_failure";
    case FluxMatchCode::derivative_error_exceeded:
        return "derivative_error_exceeded";
    case FluxMatchCode::derivative_signal_unresolved:
        return "derivative_signal_unresolved";
    case FluxMatchCode::torque_incompatible: return "torque_incompatible";
    case FluxMatchCode::energy_incompatible: return "energy_incompatible";
    case FluxMatchCode::joint_budget_incompatible:
        return "joint_budget_incompatible";
    case FluxMatchCode::force_cap_exceeded: return "force_cap_exceeded";
    case FluxMatchCode::action_mismatch: return "action_mismatch";
    case FluxMatchCode::nonfinite_action: return "nonfinite_action";
    }
    return "unknown";
}

bool accumulate_rest_mass_source(
    long long accepted_step, double t,
    const std::vector<Vec3>& position,
    const std::vector<Vec3>& velocity,
    const std::vector<double>& mass,
    RestMassSource& source) {
    source={};
    const std::size_t n=position.size();
    if (n==0 || velocity.size()!=n || mass.size()!=n || accepted_step<0 ||
        !finite(t)) return false;
    std::array<Compensated,7> first{}; // M, Mx, Mw
    for (std::size_t a=0;a<n;++a) {
        if (!(finite(mass[a])&&mass[a]>0.0&&finite(position[a])&&
              finite(velocity[a]))) return false;
        const double m=mass[a];
        first[0].put(m);
        first[1].put(m*position[a].x); first[2].put(m*position[a].y);
        first[3].put(m*position[a].z);
        first[4].put(m*velocity[a].x); first[5].put(m*velocity[a].y);
        first[6].put(m*velocity[a].z);
    }
    const double mt=first[0].value();
    if (!(finite(mt)&&mt>0.0)) return false;
    const Vec3 com{first[1].value()/mt,first[2].value()/mt,
                   first[3].value()/mt};
    const Vec3 vel{first[4].value()/mt,first[5].value()/mt,
                   first[6].value()/mt};
    if (!finite(com)||!finite(vel)) return false;

    // Ixx,Iyy,Izz,Ixy,Ixz,Iyz; Qdot in the same order; r2,u2.
    std::array<Compensated,14> s{};
    for (std::size_t a=0;a<n;++a) {
        const double m=mass[a];
        const Vec3 y=sub(position[a],com),u=sub(velocity[a],vel);
        const double yu=dot(y,u);
        s[0].put(m*y.x*y.x); s[1].put(m*y.y*y.y);
        s[2].put(m*y.z*y.z); s[3].put(m*y.x*y.y);
        s[4].put(m*y.x*y.z); s[5].put(m*y.y*y.z);
        s[6].put(m*(2.0*y.x*u.x-2.0*yu/3.0));
        s[7].put(m*(2.0*y.y*u.y-2.0*yu/3.0));
        s[8].put(m*(2.0*y.z*u.z-2.0*yu/3.0));
        s[9].put(m*(y.x*u.y+y.y*u.x));
        s[10].put(m*(y.x*u.z+y.z*u.x));
        s[11].put(m*(y.y*u.z+y.z*u.y));
        s[12].put(m*dot(y,y)); s[13].put(m*dot(u,u));
    }
    const Sym3 inertia{s[0].value(),s[1].value(),s[2].value(),
                       s[3].value(),s[4].value(),s[5].value()};
    const double itr=(inertia.xx+inertia.yy+inertia.zz)/3.0;
    const Stf3 q{inertia.xx-itr,inertia.yy-itr,inertia.zz-itr,
                 inertia.xy,inertia.xz,inertia.yz};
    const Stf3 qdot=project_stf({s[6].value(),s[7].value(),s[8].value(),
                                s[9].value(),s[10].value(),s[11].value()});
    const double rr=std::sqrt(std::max(0.0,s[12].value()/mt));
    const double ur=std::sqrt(std::max(0.0,s[13].value()/mt));
    if (!finite(inertia)||!finite(q)||!finite(qdot)||!finite(rr)||!finite(ur))
        return false;
    constexpr double TWO_PI=6.283185307179586476925286766559;
    const double qn=norm(q),qdn=norm(qdot);
    double period=std::numeric_limits<double>::infinity();
    if (qdn>std::numeric_limits<double>::min()&&finite(qn/qdn))
        period=TWO_PI*qn/qdn;
    source.valid=true;
    source.accepted_step=accepted_step;
    source.particle_count=n;
    source.t=t; source.mass=mt; source.com=com; source.com_velocity=vel;
    source.inertia=inertia; source.quadrupole=q;
    source.quadrupole_rate=qdot; source.rms_radius=rr;
    source.rms_speed=ur; source.characteristic_period=period;
    return true;
}

FluxMatchedModule::FluxMatchedModule(const FluxMatchConfig& config)
    : config_(config), configuration_valid_(flux_config_valid(config)) {}

FluxMatchAcceptResult FluxMatchedModule::accept_endpoint(
    const RestMassSource& source, bool source_consistent) {
    FluxMatchAcceptResult out;
    if (!configuration_valid_) return out;
    if (!source_consistent) {
        out.code=FluxMatchCode::inconsistent_source; return out;
    }
    if (!source.valid || source.accepted_step<0 || source.particle_count==0 ||
        !finite(source.t) || !(finite(source.mass)&&source.mass>0.0) ||
        !finite(source.com)||!finite(source.com_velocity)||
        !finite(source.inertia)||!finite(source.quadrupole)||
        !finite(source.quadrupole_rate)||!finite(source.rms_radius)||
        !finite(source.rms_speed)) {
        out.code=FluxMatchCode::invalid_source; return out;
    }
    const double tr=source.quadrupole.xx+source.quadrupole.yy+
                    source.quadrupole.zz;
    const double trd=source.quadrupole_rate.xx+source.quadrupole_rate.yy+
                     source.quadrupole_rate.zz;
    if (std::fabs(tr)>2.0e-12*std::max(norm(source.quadrupole),1.0e-300)||
        std::fabs(trd)>2.0e-12*std::max(norm(source.quadrupole_rate),1.0e-300)) {
        out.code=FluxMatchCode::invalid_source; return out;
    }
    if (!history_.empty()) {
        if (source.particle_count!=history_particle_count_ ||
            source.mass!=history_mass_) {
            out.code=FluxMatchCode::particle_set_changed; return out;
        }
        if (history_.back().step==std::numeric_limits<long long>::max() ||
            source.accepted_step!=history_.back().step+1) {
            out.code=FluxMatchCode::noncontiguous_step; return out;
        }
        if (!(source.t>history_.back().t)) {
            out.code=FluxMatchCode::nonmonotone_time; return out;
        }
    }
    if (history_.empty()) {
        history_particle_count_=source.particle_count;
        history_mass_=source.mass;
    }
    history_.push_back({source.accepted_step,source.t,
                        source.quadrupole_rate,
                        source.characteristic_period});
    while (history_.size()>config_.max_history_points) history_.pop_front();
    out.history_mutated=true;
    accepted_source_=source;
    ready_=false; reaction_tensor_={}; q2_={}; q3_={};
    control_q2_={}; control_q3_={}; quality_={};
    quality_.primary_degree=config_.primary_degree;
    quality_.control_degree=config_.control_degree;
    quality_.q3_degree=config_.q3_degree;
    auto record_activation=[&]() {
        if (!activation_started_) return;
        double a=1.0;
        if (activation_span_>0.0) {
            const double u=std::clamp(
                (source.t-activation_start_time_)/activation_span_,0.0,1.0);
            a=u*u*u*(10.0+u*(-15.0+6.0*u));
        }
        quality_.reaction_activation=a;
        quality_.activation_start_time=activation_start_time_;
        quality_.activation_span=activation_span_;
    };
    record_activation();

    auto record_startup_qualification=[&]() {
        quality_.startup_qualifying=
            startup_qualification_streak_started_ &&
            !startup_qualification_complete_;
        quality_.startup_qualification_complete=
            startup_qualification_complete_;
        quality_.startup_qualification_consecutive_rows=
            startup_qualification_consecutive_rows_;
        quality_.startup_qualification_resets=
            startup_qualification_resets_;
        quality_.startup_qualification_deadline_start_time=
            startup_qualification_deadline_started_
                ? startup_qualification_deadline_start_time_
                : std::numeric_limits<double>::quiet_NaN();
        quality_.startup_qualification_start_time=
            (startup_qualification_streak_started_ ||
             startup_qualification_complete_)
                ? startup_qualification_start_time_
                : std::numeric_limits<double>::quiet_NaN();
        quality_.startup_qualification_duration=
            startup_qualification_complete_
                ? startup_qualification_completed_duration_
                : (startup_qualification_streak_started_
                    ? std::max(0.0,
                        source.t-startup_qualification_start_time_)
                    : 0.0);
        quality_.startup_qualification_required=
            startup_qualification_required_;
        quality_.startup_qualification_limit=config_.max_history_span;
    };
    auto start_startup_deadline=[&]() {
        if (!startup_qualification_deadline_started_) {
            startup_qualification_deadline_started_=true;
            startup_qualification_deadline_start_time_=source.t;
        }
    };
    auto reset_startup_streak=[&]() {
        if (startup_qualification_streak_started_) {
            startup_qualification_streak_started_=false;
            startup_qualification_consecutive_rows_=0;
            startup_qualification_required_=0.0;
            ++startup_qualification_resets_;
        }
    };
    auto startup_deadline_exceeded=[&]() {
        // The bounded deadline exists to stop a vacuous STARTUP.  During a
        // bridge-driven post-activation re-qualification episode it is
        // suspended: the fade is receipted and bounded by the run end.
        // requalification_mode_ is false unless the fade-enabled bridge
        // called rearm_startup_qualification(), so the flag-off predicate is
        // unchanged.
        return !requalification_mode_ &&
            startup_qualification_deadline_started_ &&
            source.t-startup_qualification_deadline_start_time_>
                config_.max_history_span;
    };
    auto note_derivative_refusal=[&]() {
        if (!startup_qualification_complete_) {
            start_startup_deadline();
            reset_startup_streak();
        }
        record_startup_qualification();
        return !startup_qualification_complete_&&
               startup_deadline_exceeded();
    };
    auto qualify_startup_candidate=[&]() {
        if (startup_qualification_complete_) {
            record_startup_qualification();
            return FluxMatchCode::ready;
        }
        start_startup_deadline();
        if (startup_deadline_exceeded()) {
            record_startup_qualification();
            return FluxMatchCode::startup_qualification_exceeded;
        }
        if (!startup_qualification_streak_started_) {
            startup_qualification_streak_started_=true;
            startup_qualification_start_time_=source.t;
            startup_qualification_consecutive_rows_=0;
            startup_qualification_required_=0.0;
        }
        ++startup_qualification_consecutive_rows_;
        startup_qualification_required_=std::max(
            startup_qualification_required_,
            config_.startup_qualification_support_factor*
                quality_.q3_selected_span);
        const double duration=std::max(
            0.0,source.t-startup_qualification_start_time_);
        const double scale=std::max({std::fabs(source.t),
            startup_qualification_required_,1.0});
        const double tol=64.0*std::numeric_limits<double>::epsilon()*scale;
        if (duration+tol<startup_qualification_required_ ||
            startup_qualification_consecutive_rows_<
                config_.q3_min_fit_points) {
            record_startup_qualification();
            return FluxMatchCode::startup_qualifying;
        }
        startup_qualification_complete_=true;
        startup_qualification_completed_duration_=duration;
        startup_qualification_streak_started_=false;
        // A completed interval closes any open re-qualification episode and
        // restores the normal bounded-deadline contract for later episodes.
        requalification_mode_=false;
        record_startup_qualification();
        return FluxMatchCode::ready;
    };
    // Every row, including an early warm-up/cadence refusal after readiness,
    // carries the persistent qualification state in schema-5 telemetry.
    record_startup_qualification();

    std::vector<double> periods;
    std::size_t period_rows_inspected=0;
    for (auto it=history_.rbegin();it!=history_.rend()&&
            period_rows_inspected<config_.period_median_samples;
            ++it,++period_rows_inspected)
        if (finite(it->characteristic_period)&&it->characteristic_period>0.0)
            periods.push_back(it->characteristic_period);
    double measured=std::numeric_limits<double>::infinity();
    if (!periods.empty()) {
        std::sort(periods.begin(),periods.end());
        measured=periods[periods.size()/2];
    }
    const double target=finite(measured)
        ? std::clamp(config_.target_period_fraction*measured,
                     config_.min_history_span,config_.max_history_span)
        : config_.max_history_span;
    const double q3_target=finite(measured)
        ? std::clamp(config_.q3_target_period_fraction*measured,
                     config_.q3_min_history_span,config_.q3_max_history_span)
        : config_.q3_max_history_span;
    selected_span_=(selected_span_>0.0)
        ? (1.0-config_.span_smoothing)*selected_span_+
            config_.span_smoothing*target : target;
    selected_q3_span_=(selected_q3_span_>0.0)
        ? (1.0-config_.span_smoothing)*selected_q3_span_+
            config_.span_smoothing*q3_target : q3_target;
    // Keep the period-only EMA separate from the sampling floor.  Feeding the
    // floor back into the EMA would make a single coarse row bias later
    // physical-period windows.  Nine rows in the nominal .60H validation
    // support require H >= (t_n-t_{n-8})/.60.
    const double period_selected_q3_span=selected_q3_span_;
    double cadence_required_q3_span=0.0;
    if (history_.size()>=config_.q3_min_fit_points) {
        const std::size_t cadence_begin=
            history_.size()-config_.q3_min_fit_points;
        cadence_required_q3_span=(source.t-history_[cadence_begin].t)/
            config_.q3_validation_span_fraction;
    }
    const double cadence_scale=std::max({std::fabs(source.t),
        std::fabs(cadence_required_q3_span),config_.q3_max_history_span,1.0});
    const double cadence_tol=64.0*std::numeric_limits<double>::epsilon()*
                             cadence_scale;
    const bool cadence_cap_conflict=cadence_required_q3_span>
        config_.q3_max_history_span+cadence_tol;
    const double effective_q3_span=std::min(config_.q3_max_history_span,
        std::max(period_selected_q3_span,cadence_required_q3_span));
    quality_.characteristic_period=measured;
    quality_.selected_span=selected_span_;
    quality_.q3_period_selected_span=period_selected_q3_span;
    quality_.q3_cadence_required_span=cadence_required_q3_span;
    quality_.q3_cadence_floor_active=
        cadence_required_q3_span>period_selected_q3_span+cadence_tol;
    quality_.q3_cadence_cap_conflict=cadence_cap_conflict;
    quality_.q3_selected_span=effective_q3_span;
    if (finite(measured)&&measured>0.0) {
        constexpr double two_pi=
            6.283185307179586476925286766559005768;
        quality_.q3_omega_times_H=two_pi*effective_q3_span/measured;
        quality_.q3_in_calibrated_passband=
            quality_.q3_omega_times_H<=
                config_.q3_calibrated_passband_omegaH;
    }
    out.quality=quality_;
    if (cadence_cap_conflict ||
        (finite(quality_.q3_omega_times_H)&&
         quality_.q3_omega_times_H>
            config_.q3_tested_envelope_omegaH)) {
        out.code=FluxMatchCode::fit_failure;return out;
    }

    const std::size_t last=history_.size()-1;
    auto window_begin=[&](std::size_t end,double wanted_span) {
        std::size_t b=0;
        const double scale=std::max(
            {std::fabs(history_[end].t),std::fabs(wanted_span),1.0});
        const double boundary_tol=64.0*std::numeric_limits<double>::epsilon()*
                                  scale;
        const double lower=history_[end].t-wanted_span-boundary_tol;
        while (b<end&&history_[b].t<lower) ++b;
        return b;
    };
    std::size_t begin=window_begin(last,selected_span_);
    if (history_.size()-begin<config_.min_fit_points)
        begin=(history_.size()>config_.min_fit_points)
            ? history_.size()-config_.min_fit_points : 0;
    const std::size_t points=history_.size()-begin;
    quality_.fit_points=points;
    quality_.actual_span=(points>1)?source.t-history_[begin].t:0.0;
    const double lower_boundary_dt=(begin>0)
        ? history_[begin].t-history_[begin-1].t : 0.0;
    double max_history_gap=std::max(0.0,lower_boundary_dt);
    for (std::size_t i=begin+1;i<=last;++i)
        max_history_gap=std::max(
            max_history_gap,history_[i].t-history_[i-1].t);
    quality_.max_history_gap_fraction=max_history_gap/std::max(
        quality_.actual_span,1.0e-300);
    out.quality=quality_;
    if (points<config_.min_fit_points ||
        quality_.actual_span+std::max(0.0,lower_boundary_dt)<
            0.98*selected_span_) {
        out.code=FluxMatchCode::warming_up; return out;
    }
    if (!finite(quality_.max_history_gap_fraction) ||
        quality_.max_history_gap_fraction>config_.max_history_gap_fraction) {
        out.quality=quality_;out.code=FluxMatchCode::fit_failure;return out;
    }
    const double span=quality_.actual_span;
    const std::size_t control_begin=window_begin(
        last,config_.derivative_control_span_fraction*span);
    const std::size_t validation_begin=window_begin(
        last,config_.derivative_validation_span_fraction*span);
    const std::size_t control_points=history_.size()-control_begin;
    const std::size_t validation_points=history_.size()-validation_begin;
    const double control_span=source.t-history_[control_begin].t;
    const double validation_span=source.t-history_[validation_begin].t;
    const double control_boundary_dt=(control_begin>0)
        ? history_[control_begin].t-history_[control_begin-1].t : 0.0;
    const double validation_boundary_dt=(validation_begin>0)
        ? history_[validation_begin].t-history_[validation_begin-1].t : 0.0;
    quality_.control_fit_points=control_points;
    quality_.validation_fit_points=validation_points;
    quality_.control_span=control_span;
    quality_.validation_span=validation_span;
    quality_.control_span_fraction=control_span/std::max(span,1.0e-300);
    quality_.validation_span_fraction=
        validation_span/std::max(span,1.0e-300);
    if (control_points<config_.min_multiscale_fit_points ||
        validation_points<config_.min_multiscale_fit_points ||
        control_span+control_boundary_dt<
            0.98*config_.derivative_control_span_fraction*span ||
        validation_span+validation_boundary_dt<
            0.98*config_.derivative_validation_span_fraction*span) {
        out.quality=quality_; out.code=FluxMatchCode::warming_up; return out;
    }

    // Q3 is force-facing through a separate short degree-two estimator.  The
    // long degree-five fit above is deliberately retained only for Q2: live
    // exact-rest-mass histories showed a converged Q2 while their long-window
    // Q3 was dominated by endpoint model bias.  The period-only span is widened
    // only when the newest nine rows require it to preserve the calibrated
    // H3/.8H3/.6H3 evidence geometry, and never beyond the calibrated H3 cap.
    const std::size_t q3_begin=window_begin(last,effective_q3_span);
    const std::size_t q3_points=history_.size()-q3_begin;
    const double q3_span=(q3_points>1)
        ? source.t-history_[q3_begin].t : 0.0;
    const double q3_boundary_dt=(q3_begin>0)
        ? history_[q3_begin].t-history_[q3_begin-1].t : 0.0;
    const std::size_t q3_control_begin=window_begin(
        last,config_.q3_control_span_fraction*effective_q3_span);
    const std::size_t q3_validation_begin=window_begin(
        last,config_.q3_validation_span_fraction*effective_q3_span);
    const std::size_t q3_control_points=history_.size()-q3_control_begin;
    const std::size_t q3_validation_points=history_.size()-q3_validation_begin;
    const double q3_control_span=source.t-history_[q3_control_begin].t;
    const double q3_validation_span=source.t-history_[q3_validation_begin].t;
    const double q3_control_boundary_dt=(q3_control_begin>0)
        ? history_[q3_control_begin].t-history_[q3_control_begin-1].t : 0.0;
    const double q3_validation_boundary_dt=(q3_validation_begin>0)
        ? history_[q3_validation_begin].t-
              history_[q3_validation_begin-1].t : 0.0;
    quality_.q3_fit_points=q3_points;
    quality_.q3_control_fit_points=q3_control_points;
    quality_.q3_validation_fit_points=q3_validation_points;
    quality_.q3_actual_span=q3_span;
    quality_.q3_control_span=q3_control_span;
    quality_.q3_validation_span=q3_validation_span;
    quality_.q3_control_span_fraction=
        q3_control_span/std::max(q3_span,1.0e-300);
    quality_.q3_validation_span_fraction=
        q3_validation_span/std::max(q3_span,1.0e-300);
    if (q3_points<config_.q3_min_fit_points ||
        q3_control_points<config_.q3_min_fit_points ||
        q3_validation_points<config_.q3_min_fit_points ||
        q3_span+q3_boundary_dt<0.98*effective_q3_span ||
        q3_control_span+q3_control_boundary_dt<
            0.98*config_.q3_control_span_fraction*effective_q3_span ||
        q3_validation_span+q3_validation_boundary_dt<
            0.98*config_.q3_validation_span_fraction*effective_q3_span) {
        out.quality=quality_;out.code=FluxMatchCode::warming_up;return out;
    }

    // The holdout is a genuinely older full-H3 quadratic fit.  Its endpoint
    // is the newest observed row no later than t-.40H3, and it predicts every
    // subsequently observed exact Qdot row.
    const double nominal_cutoff=
        source.t-config_.q3_holdout_fraction*effective_q3_span;
    std::size_t holdout_end=last;
    while (holdout_end>0&&history_[holdout_end].t>nominal_cutoff)
        --holdout_end;
    if (holdout_end==last) {
        out.quality=quality_; out.code=FluxMatchCode::warming_up; return out;
    }
    const std::size_t holdout_begin=window_begin(
        holdout_end,effective_q3_span);
    const std::size_t holdout_fit_points=holdout_end-holdout_begin+1;
    const std::size_t holdout_points=last-holdout_end;
    const double holdout_fit_span=
        history_[holdout_end].t-history_[holdout_begin].t;
    const double holdout_boundary_dt=(holdout_begin>0)
        ? history_[holdout_begin].t-history_[holdout_begin-1].t : 0.0;
    quality_.holdout_fit_points=holdout_fit_points;
    quality_.holdout_points=holdout_points;
    quality_.holdout_fit_span=holdout_fit_span;
    quality_.holdout_duration=source.t-history_[holdout_end].t;
    if (holdout_fit_points<config_.q3_min_fit_points ||
        holdout_points<static_cast<std::size_t>(config_.q3_degree+1) ||
        holdout_fit_span+holdout_boundary_dt<0.98*effective_q3_span) {
        out.quality=quality_; out.code=FluxMatchCode::warming_up; return out;
    }

    double max_q3_gap=std::max({q3_boundary_dt,q3_control_boundary_dt,
        q3_validation_boundary_dt,holdout_boundary_dt,0.0});
    for (std::size_t i=holdout_begin+1;i<=last;++i)
        max_q3_gap=std::max(max_q3_gap,history_[i].t-history_[i-1].t);
    quality_.q3_actual_gap_fraction=
        max_q3_gap/std::max(q3_span,1.0e-300);
    quality_.q3_prefloor_gap_fraction=
        max_q3_gap/std::max(period_selected_q3_span,1.0e-300);
    quality_.q3_max_gap_fraction=std::max(
        quality_.q3_actual_gap_fraction,
        quality_.q3_prefloor_gap_fraction);
    if (!finite(quality_.q3_max_gap_fraction) ||
        quality_.q3_max_gap_fraction>config_.q3_max_gap_fraction) {
        out.quality=quality_;out.code=FluxMatchCode::fit_failure;return out;
    }

    auto copy_window=[&](std::size_t b,std::size_t e,
                         std::vector<double>& t,std::vector<Stf3>& q) {
        t.clear();q.clear();t.reserve(e-b+1);q.reserve(e-b+1);
        for (std::size_t i=b;i<=e;++i) {
            t.push_back(history_[i].t);q.push_back(history_[i].qdot);
        }
    };
    std::vector<double> ft,ct,vt,q3t,q3ct,q3vt,ht;
    std::vector<Stf3> fq,cq,vq,q3q,q3cq,q3vq,hq;
    copy_window(begin,last,ft,fq);
    copy_window(control_begin,last,ct,cq);
    copy_window(validation_begin,last,vt,vq);
    copy_window(q3_begin,last,q3t,q3q);
    copy_window(q3_control_begin,last,q3ct,q3cq);
    copy_window(q3_validation_begin,last,q3vt,q3vq);
    copy_window(holdout_begin,holdout_end,ht,hq);
    Stf3 validation_q2{},long_q3{},control_long_q3{},
         validation_long_q3{},unused_fast_q2{},unused_fast_control_q2{},
         unused_fast_validation_q2{},holdout_q2{},holdout_q3{};
    Stf3 validation_q3{};
    std::array<Stf3,6> holdout_coefficients{};
    if (!local_qdot_fit(ft,fq,config_.primary_degree,q2_,long_q3) ||
        !local_qdot_fit(ct,cq,config_.control_degree,
                        control_q2_,control_long_q3) ||
        !local_qdot_fit(vt,vq,config_.control_degree,
                        validation_q2,validation_long_q3) ||
        !local_qdot_fit(q3t,q3q,config_.q3_degree,unused_fast_q2,q3_) ||
        !local_qdot_fit(q3ct,q3cq,config_.q3_degree,
                        unused_fast_control_q2,control_q3_) ||
        !local_qdot_fit(q3vt,q3vq,config_.q3_degree,
                        unused_fast_validation_q2,validation_q3) ||
        !local_qdot_fit(ht,hq,config_.q3_degree,
                        holdout_q2,holdout_q3,&holdout_coefficients)) {
        out.quality=quality_;out.code=FluxMatchCode::fit_failure;return out;
    }

    long double holdout_residual_sq=0.0L,holdout_time4=0.0L;
    for (std::size_t i=holdout_end+1;i<=last;++i) {
        const long double dt=(long double)history_[i].t-
                             (long double)history_[holdout_end].t;
        const long double u=dt/(long double)holdout_fit_span;
        long double up=1.0L;
        Stf3 prediction{};
        for (const Stf3& c:holdout_coefficients) {
            prediction=add(prediction,mul((double)up,c));up*=u;
        }
        const Stf3 residual=project_stf(sub(prediction,history_[i].qdot));
        holdout_residual_sq+=(long double)contraction(residual,residual);
        const long double dt2=dt*dt;
        holdout_time4+=dt2*dt2;
    }
    if (!(holdout_time4>0.0L)) {
        out.quality=quality_;out.code=FluxMatchCode::fit_failure;return out;
    }
    const double holdout_q3_error=2.0*std::sqrt(std::max(
        0.0,(double)(holdout_residual_sq/holdout_time4)));
    quality_.q3_holdout_error=holdout_q3_error;

    constexpr double TWO_PI=6.283185307179586476925286766559;
    if (norm(q2_)>1.0e-300) {
        const double fitted_period=TWO_PI*norm(source.quadrupole_rate)/norm(q2_);
        if (finite(fitted_period)&&fitted_period>0.0)
            quality_.q2_fitted_period=fitted_period;
    }
    double qdn=norm(source.quadrupole_rate),fast_qdn=qdn;
    for (std::size_t i=begin;i<=last;++i)
        qdn=std::max(qdn,norm(history_[i].qdot));
    for (std::size_t i=holdout_begin;i<=last;++i)
        fast_qdn=std::max(fast_qdn,norm(history_[i].qdot));
    const double f2=config_.derivative_floor_factor*qdn/
                     std::max(span,1.0e-300);
    const double f3=config_.derivative_floor_factor*fast_qdn/
                     std::max(q3_span*q3_span,1.0e-300);
    const double rho_control=quality_.control_span_fraction;
    const double rho_validation=quality_.validation_span_fraction;
    const double q2_control_den=1.0-std::pow(rho_control,5.0);
    const double q2_validation_den=1.0-std::pow(rho_validation,5.0);
    if (!(rho_validation>0.0&&rho_validation<rho_control&&
          rho_control<1.0&&
          q2_control_den>0.0&&q2_validation_den>0.0)) {
        out.quality=quality_;out.code=FluxMatchCode::fit_failure;return out;
    }

    const Stf3 raw_q2=q2_,raw_control_q2=control_q2_,
               raw_validation_q2=validation_q2;
    const Stf3 raw_q3=q3_,raw_control_q3=control_q3_,
               raw_validation_q3=validation_q3;
    auto q2_evidence=[&](const Stf3& primary,const Stf3& control,
                         const Stf3& validation,double& bias,
                         double& relative) {
        const double cp=1.0-std::pow(rho_control,5.0);
        const double vp=1.0-std::pow(rho_validation,5.0);
        const double ec=norm(sub(control,primary))/cp;
        const double ev=norm(sub(validation,primary))/vp;
        // Both are estimates of the delivered long fit's leading bias.  A
        // control--validation quotient is deliberately not added: its much
        // smaller denominator amplified the calibrated irregular-grid noise
        // enough to reject almost every slow clean rotating fixture.
        bias=std::max(ec,ev);
        const double np=norm(primary),nc=norm(control),nv=norm(validation);
        const double largest=std::max({np,nc,nv,f2,1.0e-300});
        relative=bias/largest;
    };
    auto q3_evidence=[&](const Stf3& primary,const Stf3& control,
                         const Stf3& validation,double floor,
                         double holdout_error,double& spread,double& relative,
                         double& signal_to_spread,double& holdout_relative,
                         double& holdout_signal) {
        spread=std::max({norm(sub(primary,control)),
                         norm(sub(primary,validation)),
                         norm(sub(control,validation))});
        const double np=norm(primary),nc=norm(control),nv=norm(validation);
        const double largest=std::max({np,nc,nv,floor,1.0e-300});
        const double smallest=std::min({np,nc,nv});
        relative=spread/largest;
        signal_to_spread=smallest/std::max({spread,floor,1.0e-300});
        holdout_relative=holdout_error/largest;
        holdout_signal=smallest/
            std::max({holdout_error,floor,1.0e-300});
    };
    q2_evidence(raw_q2,raw_control_q2,raw_validation_q2,
        quality_.raw_q2_bias_estimate,
        quality_.raw_q2_relative_disagreement);
    q3_evidence(raw_q3,raw_control_q3,raw_validation_q3,f3,
        holdout_q3_error,quality_.raw_q3_bias_estimate,
        quality_.raw_q3_relative_disagreement,
        quality_.raw_q3_signal_to_control,
        quality_.raw_q3_holdout_relative_error,
        quality_.raw_q3_holdout_signal_to_error);
    quality_.long_to_short_q3_relative_difference=
        norm(sub(long_q3,raw_q3))/std::max(
            {norm(long_q3),norm(raw_q3),f3,1.0e-300});

    auto exactly_zero=[](const Stf3& a) {
        return a.xx==0.0&&a.yy==0.0&&a.zz==0.0&&a.xy==0.0&&
               a.xz==0.0&&a.yz==0.0;
    };
    const bool resolved_zero=exactly_zero(source.quadrupole_rate)&&
        exactly_zero(raw_q2)&&exactly_zero(raw_control_q2)&&
        exactly_zero(raw_validation_q2)&&exactly_zero(holdout_q2)&&
        exactly_zero(raw_q3)&&exactly_zero(raw_control_q3)&&
        exactly_zero(raw_validation_q3)&&exactly_zero(holdout_q3)&&
        holdout_q3_error==0.0;
    if (resolved_zero) {
        quality_.q2_bias_estimate=quality_.raw_q2_bias_estimate;
        quality_.q2_relative_disagreement=
            quality_.raw_q2_relative_disagreement;
        quality_.q3_bias_estimate=quality_.raw_q3_bias_estimate;
        quality_.q3_relative_disagreement=
            quality_.raw_q3_relative_disagreement;
        quality_.q3_signal_to_control=quality_.raw_q3_signal_to_control;
        quality_.q3_holdout_relative_error=
            quality_.raw_q3_holdout_relative_error;
        quality_.q3_holdout_signal_to_error=
            quality_.raw_q3_holdout_signal_to_error;
        const FluxMatchCode qualification=qualify_startup_candidate();
        if (qualification!=FluxMatchCode::ready) {
            quality_.zero_flux=true;
            ready_=false;reaction_tensor_={};
            out.quality=quality_;out.code=qualification;
            return out;
        }
        quality_.ready=true;quality_.zero_flux=true;
        quality_.energy_matched=true;
        ready_=true;reaction_tensor_={};
        out.quality=quality_;out.code=FluxMatchCode::ready_zero_flux;
        return out;
    }

    if (!finite(quality_.raw_q2_relative_disagreement)||
        !finite(quality_.raw_q3_relative_disagreement)||
        !finite(quality_.raw_q3_holdout_relative_error)||
        quality_.raw_q2_relative_disagreement>
            config_.max_derivative_disagreement ||
        quality_.raw_q3_relative_disagreement>
            config_.max_q3_span_spread ||
        quality_.raw_q3_holdout_relative_error>
            config_.max_q3_holdout_relative_error) {
        out.quality=quality_;
        out.code=note_derivative_refusal()
            ? FluxMatchCode::startup_qualification_exceeded
            : FluxMatchCode::derivative_error_exceeded;
        out.quality=quality_;return out;
    }
    const double min_holdout_evidence=
        1.0/config_.max_q3_holdout_relative_error;
    if (!(quality_.raw_q3_signal_to_control>=
              config_.min_q3_signal_to_control) ||
        !(quality_.raw_q3_holdout_signal_to_error>=
              min_holdout_evidence)) {
        out.quality=quality_;
        out.code=note_derivative_refusal()
            ? FluxMatchCode::startup_qualification_exceeded
            : FluxMatchCode::derivative_signal_unresolved;
        out.quality=quality_;return out;
    }

    // A constant-norm, single-frequency rotating tensor obeys
    // Q3_parallel = -omega^2 Qdot and omega^2=|Qdd|^2/|Qdot|^2.  This is not
    // true for a generic linearly polarised, damped, chirping or multimode
    // history.  Blend it smoothly only to the degree that two independent
    // differential identities are satisfied by both fits; otherwise retain
    // the unconditioned causal Q3.  The smooth fade avoids force chatter when
    // a slightly deformed rotating source crosses a hard model boundary.
    const double qdot2=contraction(source.quadrupole_rate,
                                   source.quadrupole_rate);
    auto harmonicity=[&](const Stf3& q2,const Stf3& q3) {
        const double q2n=norm(q2),qdotn=std::sqrt(std::max(0.0,qdot2));
        const double radial=std::fabs(contraction(source.quadrupole_rate,q2))/
            std::max(qdotn*q2n,1.0e-300);
        const double q2sq=contraction(q2,q2);
        const double qdq3=contraction(source.quadrupole_rate,q3);
        const double curvature=std::fabs(q2sq+qdq3)/
            std::max({std::fabs(q2sq),std::fabs(qdq3),1.0e-300});
        return std::max(radial,curvature);
    };
    quality_.harmonicity_residual=std::max({
        harmonicity(q2_,q3_),harmonicity(control_q2_,control_q3_),
        harmonicity(validation_q2,validation_q3)});
    auto harmonic_parts=[&](const Stf3& q2, const Stf3& q3,
                            Stf3& harmonic, Stf3& perpendicular) {
        harmonic={};perpendicular=q3;
        if (!(qdot2>1.0e-300)) return;
        const double parallel=contraction(q3,source.quadrupole_rate)/qdot2;
        const double omega2=contraction(q2,q2)/qdot2;
        if (!finite(parallel)||!finite(omega2)||omega2<0.0) return;
        perpendicular=project_stf(sub(q3,mul(parallel,
                                              source.quadrupole_rate)));
        harmonic=mul(-omega2,source.quadrupole_rate);
    };
    double harmonic_weight=0.0;
    if (finite(quality_.harmonicity_residual) &&
        config_.max_harmonicity_residual>0.0 && qdot2>1.0e-300) {
        const double full=0.5*config_.max_harmonicity_residual;
        const double zero=2.0*config_.max_harmonicity_residual;
        if (quality_.harmonicity_residual<=full) harmonic_weight=1.0;
        else if (quality_.harmonicity_residual<zero) {
            const double u=(zero-quality_.harmonicity_residual)/(zero-full);
            harmonic_weight=u*u*(3.0-2.0*u);
        }
    }
    if (harmonic_weight>0.0) {
        // Constant norm also gives Qdot:Qdd=0.  Remove only this fitted radial
        // component after the independent residual gate has established that
        // the rotating-mode model is appropriate.
        const std::array<Stf3,3> rq2{{raw_q2,raw_control_q2,
                                      raw_validation_q2}};
        const std::array<Stf3,3> rq3{{raw_q3,raw_control_q3,
                                      raw_validation_q3}};
        std::array<Stf3,3> cq2{},harmonic{},perpendicular{};
        for (std::size_t i=0;i<rq2.size();++i) {
            cq2[i]=project_stf(sub(rq2[i],mul(
                contraction(source.quadrupole_rate,rq2[i])/qdot2,
                source.quadrupole_rate)));
            harmonic_parts(cq2[i],rq3[i],harmonic[i],perpendicular[i]);
        }
        const double perp=std::max({norm(perpendicular[0]),
            norm(perpendicular[1]),norm(perpendicular[2])});
        const double perp_noise=std::max({
            norm(sub(perpendicular[0],perpendicular[1])),
            norm(sub(perpendicular[0],perpendicular[2])),
            norm(sub(perpendicular[1],perpendicular[2]))});
        const double harmonic_norm=std::max({norm(harmonic[0]),
            norm(harmonic[1]),norm(harmonic[2]),1.0e-300});
        double keep=1.0;
        if (perp<=0.05*harmonic_norm) {
            keep=0.0;
        } else if (perp>0.0&&perp_noise>0.0) {
            const double z=2.0*perp_noise/perp;
            keep=std::max(0.0,1.0-z*z);
        }
        std::array<Stf3,3> cq3{};
        for (std::size_t i=0;i<rq3.size();++i) {
            cq3[i]=project_stf(add(harmonic[i],mul(keep,perpendicular[i])));
            cq2[i]=project_stf(add(mul(1.0-harmonic_weight,rq2[i]),
                                      mul(harmonic_weight,cq2[i])));
            cq3[i]=project_stf(add(mul(1.0-harmonic_weight,rq3[i]),
                                      mul(harmonic_weight,cq3[i])));
        }
        double max_q3_change=0.0;
        for (std::size_t i=0;i<rq3.size();++i)
            max_q3_change=std::max(max_q3_change,
                norm(sub(cq3[i],rq3[i]))/std::max(
                    {norm(cq3[i]),norm(rq3[i]),f3,1.0e-300}));
        quality_.q3_conditioning_relative_change=max_q3_change;
        double cq2_bias=0.0,cq2_relative=0.0,cq3_spread=0.0,
               cq3_relative=0.0,cq3_signal=0.0,unused_holdout_rel=0.0,
               unused_holdout_signal=0.0;
        q2_evidence(cq2[0],cq2[1],cq2[2],cq2_bias,cq2_relative);
        q3_evidence(cq3[0],cq3[1],cq3[2],f3,holdout_q3_error,
            cq3_spread,cq3_relative,cq3_signal,unused_holdout_rel,
            unused_holdout_signal);
        const bool conditioned_safe=finite(max_q3_change)&&
            max_q3_change<=config_.max_q3_conditioning_relative_change&&
            finite(cq2_relative)&&
            cq2_relative<=config_.max_derivative_disagreement&&
            finite(cq3_relative)&&
            cq3_relative<=config_.max_q3_span_spread&&
            cq3_signal>=config_.min_q3_signal_to_control;
        if (conditioned_safe) {
            q2_=cq2[0];control_q2_=cq2[1];validation_q2=cq2[2];
            q3_=cq3[0];control_q3_=cq3[1];validation_q3=cq3[2];
            quality_.q2_bias_estimate=cq2_bias;
            quality_.q2_relative_disagreement=cq2_relative;
            quality_.q3_bias_estimate=cq3_spread;
            quality_.q3_relative_disagreement=cq3_relative;
            quality_.q3_signal_to_control=cq3_signal;
            quality_.harmonic_conditioning_applied=true;
            quality_.harmonic_conditioning_weight=harmonic_weight;
        } else {
            quality_.harmonic_conditioning_fallback=true;
        }
    }

    if (!quality_.harmonic_conditioning_applied) {
        q2_=raw_q2;control_q2_=raw_control_q2;
        validation_q2=raw_validation_q2;
        q3_=raw_q3;control_q3_=raw_control_q3;
        validation_q3=raw_validation_q3;
        quality_.q2_bias_estimate=quality_.raw_q2_bias_estimate;
        quality_.q2_relative_disagreement=
            quality_.raw_q2_relative_disagreement;
        quality_.q3_bias_estimate=quality_.raw_q3_bias_estimate;
        quality_.q3_relative_disagreement=
            quality_.raw_q3_relative_disagreement;
        quality_.q3_signal_to_control=quality_.raw_q3_signal_to_control;
    }
    // The causal holdout validates only the raw quadratic estimator.  These
    // compatibility fields intentionally repeat that raw evidence rather than
    // inventing a conditioned prediction error by changing its denominator.
    quality_.q3_holdout_relative_error=
        quality_.raw_q3_holdout_relative_error;
    quality_.q3_holdout_signal_to_error=
        quality_.raw_q3_holdout_signal_to_error;

    if (!finite(q2_)||!finite(q3_)||
        !finite(quality_.q2_relative_disagreement)||
        !finite(quality_.q3_relative_disagreement)) {
        out.quality=quality_;out.code=FluxMatchCode::fit_failure;return out;
    }
    if (norm(source.quadrupole_rate)<=1.0e-6*std::max(qdn,1.0e-300)) {
        out.quality=quality_; out.code=FluxMatchCode::energy_incompatible;
        return out;
    }

    const double energy_target=contraction(q3_,q3_);
    const double qdot_sq=contraction(source.quadrupole_rate,
                                     source.quadrupole_rate);
    const double reference_scale=(qdot_sq>1.0e-300)
        ? energy_target/qdot_sq : 0.0;
    const Stf3 reference=mul(reference_scale,source.quadrupole_rate);
    const std::array<double,5> reference_coordinates=stf_coordinates(reference);
    std::array<double,5> r=reference_coordinates;
    const double reference_norm=array_norm(r);
    const double physical_reaction_scale=reference_norm;
    const double joint_correction_limit=std::min({
        config_.max_joint_correction_factor,
        config_.max_torque_correction_factor,
        config_.max_energy_correction_factor})*
        std::max(physical_reaction_scale,1.0e-300);
    std::array<std::array<double,5>,3> bmap{};
    const auto& basis=stf_basis();
    for (std::size_t k=0;k<5;++k) {
        const Vec3 z=epsilon_product(source.inertia,basis[k]);
        bmap[0][k]=z.x; bmap[1][k]=z.y; bmap[2][k]=z.z;
    }
    const Vec3 target_torque=epsilon_product(q2_,q3_);
    const Vec3 ref_torque=torque_map_apply(bmap,r);
    const Vec3 reference_torque_residual=sub(ref_torque,target_torque);
    long double bm2=0.0L;
    for (const auto& row:bmap) for (double z:row) bm2+=(long double)z*z;
    const double bmn=std::sqrt(std::max(0.0,(double)bm2));
    std::array<std::array<double,5>,3> scaled=bmap;
    const double map_scale=(bmn>0.0)?bmn:1.0;
    for (auto& row:scaled) for (double& z:row) z/=map_scale;
    const Vec3 scaled_reference_residual=mul(
        1.0/map_scale,reference_torque_residual);
    TorqueSvdResult svd;
    if (!torque_svd_solve(scaled,{},config_.svd_relative_cutoff,0.0,svd)) {
        out.quality=quality_; out.code=FluxMatchCode::fit_failure; return out;
    }
    quality_.torque_rank=svd.rank;
    for (int k=0;k<3;++k)
        quality_.torque_singular_values[(std::size_t)k]=
            svd.singular[(std::size_t)k]*map_scale;
    const std::array<double,5> erow=stf_coordinates(source.quadrupole_rate);
    const double energy_row_norm=array_norm(erow);
    const double torque_projection_scale=std::max(
        norm(target_torque),norm(q2_)*norm(q3_)*1.0e-14+1.0e-300);
    const double torque_budget=config_.max_torque_projection_fraction*
        torque_projection_scale/map_scale;
    const double energy_scale=std::max({std::fabs(energy_target),
        energy_row_norm*reference_norm*1.0e-14,1.0e-300});
    const double energy_budget=config_.max_energy_relative_residual*
        energy_scale;
    JointBudgetResult joint;
    if (!joint_budget_project(scaled,svd,scaled_reference_residual,erow,
            reference_coordinates,torque_budget,energy_budget,
            joint_correction_limit,joint)) {
        quality_.joint_failure_stage=joint.failure_stage;
        quality_.joint_correction_norm=joint.correction_norm;
        quality_.joint_correction_limit=joint_correction_limit;
        quality_.torque_correction_norm=joint.rowspace_correction_norm;
        quality_.torque_correction_limit=joint_correction_limit;
        quality_.energy_correction_norm=joint.nullspace_correction_norm;
        quality_.energy_correction_limit=joint_correction_limit;
        out.quality=quality_;
        out.code=FluxMatchCode::joint_budget_incompatible;
        return out;
    }
    r=joint.r;
    quality_.joint_budget_active=joint.correction_norm>0.0;
    quality_.joint_model_radius_exceeded=joint.model_radius_exceeded;
    quality_.joint_correction_norm=joint.correction_norm;
    quality_.joint_correction_limit=joint_correction_limit;
    quality_.torque_correction_norm=joint.rowspace_correction_norm;
    quality_.torque_correction_limit=joint_correction_limit;
    quality_.energy_correction_norm=joint.nullspace_correction_norm;
    quality_.energy_correction_limit=joint_correction_limit;
    quality_.energy_correction_limited=joint.energy_boundary_active;
    quality_.torque_correction_limited=joint.model_radius_exceeded;
    Vec3 achieved_torque=torque_map_apply(bmap,r);
    Vec3 tres=sub(achieved_torque,target_torque);
    const double torque_scale=std::max({norm(target_torque),
        bmn*array_norm(r),norm(q2_)*norm(q3_)*1.0e-14,1.0e-300});
    quality_.torque_relative_residual=norm(tres)/torque_scale;
    const double projection_fraction=norm(tres)/std::max(
        norm(target_torque),norm(q2_)*norm(q3_)*1.0e-14+1.0e-300);
    quality_.torque_projection_fraction=projection_fraction;
    quality_.torque_projected=
        projection_fraction>config_.max_torque_relative_residual;
    if (!finite(quality_.torque_relative_residual)||
        projection_fraction>config_.max_torque_projection_fraction*
            (1.0+2.0e-10)+1.0e-300) {
        out.quality=quality_; out.code=FluxMatchCode::torque_incompatible;
        return out;
    }

    const Stf3 normalized_reaction=stf_from_coordinates(r);
    achieved_torque=epsilon_product(source.inertia,normalized_reaction);
    tres=sub(achieved_torque,target_torque);
    quality_.torque_relative_residual=norm(tres)/torque_scale;
    const double final_projection_fraction=norm(tres)/std::max(
        norm(target_torque),norm(q2_)*norm(q3_)*1.0e-14+1.0e-300);
    quality_.torque_projection_fraction=final_projection_fraction;
    quality_.torque_projected=
        final_projection_fraction>config_.max_torque_relative_residual;
    if (!finite(quality_.torque_relative_residual)||
        final_projection_fraction>config_.max_torque_projection_fraction*
            (1.0+2.0e-10)+1.0e-300) {
        out.quality=quality_; out.code=FluxMatchCode::torque_incompatible;
        reaction_tensor_={}; return out;
    }
    const double matched_energy=contraction(normalized_reaction,
                                             source.quadrupole_rate);
    quality_.energy_relative_residual=std::fabs(matched_energy-energy_target)/
        std::max({std::fabs(energy_target),std::fabs(matched_energy),
                  energy_row_norm*array_norm(r)*1.0e-14,1.0e-300});
    quality_.energy_matched=quality_.energy_relative_residual<=2.0e-2;
    if (!finite(quality_.energy_relative_residual) ||
        quality_.energy_relative_residual>
            config_.max_energy_relative_residual*(1.0+2.0e-10)+1.0e-300) {
        out.quality=quality_; out.code=FluxMatchCode::energy_incompatible;
        reaction_tensor_={}; return out;
    }
    constexpr double PI=3.141592653589793238462643383279502884;
    const double pattern_omega=PI/std::max(
        quality_.characteristic_period,1.0e-300);
    const double pattern_acc=source.rms_radius*pattern_omega*pattern_omega;
    const double full_response_sq=reaction_response_sq(normalized_reaction,
                                                        source.inertia);
    const double full_source_arms=BURKE_THORNE_COEFFICIENT*std::sqrt(
        full_response_sq/std::max(source.mass,1.0e-300));
    quality_.unactivated_reaction_to_pattern_acceleration=
        (full_source_arms==0.0)?0.0:
        full_source_arms/std::max(pattern_acc,1.0e-300);
    // The full command, not its startup-homotopy fraction, is the operational
    // safety certificate.  Otherwise an intrinsically over-cap tensor could
    // anchor at activation zero and fail only after the reaction had begun.
    if (!finite(quality_.unactivated_reaction_to_pattern_acceleration) ||
        quality_.unactivated_reaction_to_pattern_acceleration>
            config_.max_reaction_to_pattern_acceleration) {
        out.quality=quality_; out.code=FluxMatchCode::force_cap_exceeded;
        reaction_tensor_={}; return out;
    }

    // A single early passing row is not enough to anchor the physical
    // trapezoid.  Keep activation disarmed until the complete current H3 fit
    // and its older .4H3 holdout have remained continuously eligible.  The
    // total qualification deadline never resets.
    const FluxMatchCode qualification=qualify_startup_candidate();
    if (qualification!=FluxMatchCode::ready) {
        ready_=false;reaction_tensor_={};
        quality_.reaction_activation=0.0;
        quality_.reaction_tensor_norm=0.0;
        quality_.reaction_to_pattern_acceleration=0.0;
        out.quality=quality_;out.code=qualification;
        return out;
    }

    if (!activation_started_) {
        activation_started_=true;
        activation_start_time_=source.t;
        activation_span_=config_.activation_history_spans*
            std::max(quality_.actual_span,1.0e-300);
    }
    // Quintic smootherstep: value plus its first two derivatives vanish at
    // startup/end, matching the two causal derivatives taken from Qdot.
    record_activation();
    const double activation=quality_.reaction_activation;
    quality_.physical_torque_projection_fraction=norm(sub(
        mul(activation,achieved_torque),target_torque))/std::max(
            norm(target_torque),norm(q2_)*norm(q3_)*1.0e-14+1.0e-300);
    quality_.physical_energy_relative_residual=std::fabs(
        activation*matched_energy-energy_target)/std::max({
            std::fabs(energy_target),
            std::fabs(activation*matched_energy),1.0e-300});
    reaction_tensor_=mul(activation,normalized_reaction);
    quality_.reaction_tensor_norm=norm(reaction_tensor_);
    const double response_sq=reaction_response_sq(reaction_tensor_,
                                                   source.inertia);
    const double source_arms=BURKE_THORNE_COEFFICIENT*std::sqrt(
        response_sq/std::max(source.mass,1.0e-300));
    quality_.reaction_to_pattern_acceleration=(source_arms==0.0)?0.0:
        source_arms/std::max(pattern_acc,1.0e-300);
    quality_.ready=true;
    ready_=true;
    out.quality=quality_; out.code=FluxMatchCode::ready;
    return out;
}

FluxMatchedEvaluation FluxMatchedModule::evaluate(
    const RestMassAction& action) const {
    FluxMatchedEvaluation out;
    out.code=FluxMatchCode::action_mismatch;
    if (!ready_) return out;
    if (action.accepted_step!=accepted_source_.accepted_step ||
        action.t!=accepted_source_.t || action.position.size()!=
            accepted_source_.particle_count ||
        action.velocity.size()!=action.position.size() ||
        action.mass.size()!=action.position.size()) return out;
    RestMassSource check;
    if (!accumulate_rest_mass_source(action.accepted_step,action.t,
            action.position,action.velocity,action.mass,check)) {
        out.code=FluxMatchCode::nonfinite_action; return out;
    }
    const double mscale=std::max(std::fabs(accepted_source_.mass),1.0e-300);
    const double qscale=std::max(norm(accepted_source_.quadrupole),1.0e-300);
    const double qdscale=std::max(norm(accepted_source_.quadrupole_rate),1.0e-300);
    if (std::fabs(check.mass-accepted_source_.mass)>2.0e-13*mscale ||
        norm(sub(check.com,accepted_source_.com))>
            2.0e-13*std::max(accepted_source_.rms_radius,1.0) ||
        norm(sub(check.quadrupole,accepted_source_.quadrupole))>
            2.0e-13*qscale ||
        norm(sub(check.quadrupole_rate,accepted_source_.quadrupole_rate))>
            2.0e-13*qdscale) return out;

    out.accepted_step=action.accepted_step; out.t=action.t;
    out.source=check; out.q2=q2_; out.q3=q3_;
    out.reaction_tensor=reaction_tensor_;
    out.flux=quality_.zero_flux?QuadrupoleFlux{}:quadrupole_flux(q2_,q3_);
    out.zero_flux=quality_.zero_flux;
    out.quality=quality_;
    const std::size_t n=action.position.size();
    out.specific_momentum_rate.resize(n);
    Compensated work,tx,ty,tz,px,py,pz,amag;
    for (std::size_t a=0;a<n;++a) {
        const Vec3 y=sub(action.position[a],check.com);
        const Vec3 u=sub(action.velocity[a],check.com_velocity);
        const Vec3 rate=mul(-BURKE_THORNE_COEFFICIENT,
                            apply(reaction_tensor_,y));
        if (!finite(rate)) { out.code=FluxMatchCode::nonfinite_action; return out; }
        out.specific_momentum_rate[a]=rate;
        const Vec3 force=mul(action.mass[a],rate);
        const Vec3 torque=cross(y,force);
        work.put(dot(force,u)); tx.put(torque.x); ty.put(torque.y);
        tz.put(torque.z); px.put(force.x); py.put(force.y); pz.put(force.z);
        amag.put(action.mass[a]*dot(rate,rate));
    }
    out.matter_work=work.value();
    out.matter_torque={tx.value(),ty.value(),tz.value()};
    out.matter_linear_rate={px.value(),py.value(),pz.value()};
    const double expected_work=-ONE_FIFTH*contraction(
        reaction_tensor_,check.quadrupole_rate);
    const Vec3 expected_torque=mul(-BURKE_THORNE_COEFFICIENT,
        epsilon_product(check.inertia,reaction_tensor_));
    out.quality.direct_work_relative_error=std::fabs(
        out.matter_work-expected_work)/std::max({std::fabs(out.matter_work),
        std::fabs(expected_work),1.0e-300});
    out.quality.direct_torque_relative_error=norm(sub(
        out.matter_torque,expected_torque))/std::max({norm(out.matter_torque),
        norm(expected_torque),1.0e-300});
    double force_abs=0.0;
    for (std::size_t a=0;a<n;++a)
        force_abs+=action.mass[a]*norm(out.specific_momentum_rate[a]);
    out.quality.direct_linear_relative_error=norm(out.matter_linear_rate)/
        std::max(force_abs,1.0e-300);
    constexpr double TWO_PI=6.283185307179586476925286766559;
    const double omega=TWO_PI/std::max(quality_.characteristic_period,1.0e-300);
    const double arms=std::sqrt(std::max(0.0,amag.value()/check.mass));
    // Q is dominated by m=2, so its tensor frequency is twice the material
    // pattern frequency.  Compare to Omega_pattern^2 r, not omega_Q^2 r.
    const double pattern_omega=0.5*omega;
    const double pattern_acc=check.rms_radius*pattern_omega*pattern_omega;
    const double source_force_ratio=
        out.quality.reaction_to_pattern_acceleration;
    out.quality.reaction_to_pattern_acceleration=(arms==0.0)?0.0:
        arms/std::max(pattern_acc,1.0e-300);
    out.quality.source_particle_force_relative_error=std::fabs(
        out.quality.reaction_to_pattern_acceleration-source_force_ratio)/
        std::max({std::fabs(out.quality.reaction_to_pattern_acceleration),
                  std::fabs(source_force_ratio),1.0e-300});
    if (!finite(out.quality.reaction_to_pattern_acceleration) ||
        out.quality.reaction_to_pattern_acceleration>
            config_.max_reaction_to_pattern_acceleration) {
        out.code=FluxMatchCode::force_cap_exceeded; return out;
    }
    if (out.quality.source_particle_force_relative_error>2.0e-11 ||
        out.quality.direct_work_relative_error>2.0e-11 ||
        out.quality.direct_torque_relative_error>2.0e-11 ||
        out.quality.direct_linear_relative_error>2.0e-11) {
        out.code=FluxMatchCode::nonfinite_action; return out;
    }
    out.quality.reaction_tensor_norm=norm(reaction_tensor_);
    out.valid=true;
    out.code=quality_.zero_flux?FluxMatchCode::ready_zero_flux:
                                FluxMatchCode::ready;
    return out;
}

Vec3 frame_origin(const InertialFrame& f, double t) {
    return add(f.x_ref_t0, mul(t - f.t0, f.v_ref));
}

Vec3 translate_dipole(double m, const Vec3& d, const Vec3& a) {
    return sub(d, mul(m, a));
}

Stf3 translate_quadrupole(const Stf3& q, double m, const Vec3& d,
                          const Vec3& a) {
    const double ad = dot(a, d), aa = dot(a, a);
    const double two_ad3 = 2.0 * ad / 3.0;
    const double maa3 = m * aa / 3.0;
    return {
        q.xx - (2.0*a.x*d.x - two_ad3) + m*a.x*a.x - maa3,
        q.yy - (2.0*a.y*d.y - two_ad3) + m*a.y*a.y - maa3,
        q.zz - (2.0*a.z*d.z - two_ad3) + m*a.z*a.z - maa3,
        q.xy - (a.x*d.y + a.y*d.x) + m*a.x*a.y,
        q.xz - (a.x*d.z + a.z*d.x) + m*a.x*a.z,
        q.yz - (a.y*d.z + a.z*d.y) + m*a.y*a.z
    };
}

QuadrupoleFlux quadrupole_flux(const Stf3& q2, const Stf3& q3) {
    QuadrupoleFlux f;
    f.energy_out = ONE_FIFTH * contraction(q3, q3);
    f.angular_out = mul(BURKE_THORNE_COEFFICIENT,
                        epsilon_product(q2, q3));
    f.linear_out = {};
    return f;
}

SchottTerms schott_terms(const Derivatives& d, double timescale,
                         double max_noninertial) {
    SchottTerms s;
    s.energy = ONE_FIFTH *
        (contraction(d.q[1], d.q[4]) - contraction(d.q[2], d.q[3]));
    s.angular = mul(BURKE_THORNE_COEFFICIENT,
        sub(epsilon_product(d.q[0], d.q[4]),
            epsilon_product(d.q[1], d.q[3])));
    s.linear = mul(BURKE_THORNE_COEFFICIENT,
        sub(apply(d.q[4], d.d[0]), apply(d.q[3], d.d[1])));
    s.dipole_noninertial_control =
        std::numeric_limits<double>::infinity();
    if (finite(timescale) && timescale > 0.0 && finite(max_noninertial) &&
        max_noninertial >= 0.0) {
        s.dipole_noninertial_control = 0.0;
        double tk = timescale; // T^(k-1) at k=2 after the first multiply below
        for (int k = 2; k <= 5; ++k) {
            const double tkm1 = tk;
            tk *= timescale;
            if (!(finite(tkm1) && tkm1 > 0.0 && finite(tk) && tk > 0.0)) {
                s.dipole_noninertial_control =
                    std::numeric_limits<double>::infinity();
                break;
            }
            const double dimensional_scale = std::max(
                norm(d.d[0])/std::max(tk,1.0e-300),
                norm(d.d[1])/std::max(tkm1,1.0e-300));
            const double numerator = norm(d.d[static_cast<std::size_t>(k)]);
            const double control = (numerator == 0.0 &&
                                    dimensional_scale == 0.0)
                ? 0.0 : numerator/std::max(dimensional_scale,1.0e-300);
            s.dipole_noninertial_control =
                std::max(s.dipole_noninertial_control,control);
        }
    }
    s.linear_valid = finite(s.dipole_noninertial_control) &&
        s.dipole_noninertial_control <= max_noninertial;
    return s;
}

FluxSeam FluxSeam::quadrupole_only(std::uint64_t id) {
    FluxSeam s;
    s.declared = true;
    s.frame_id = id;
    return s;
}

Module::Module(const InertialFrame& frame)
    : frame_(frame) {
    configuration_valid_ = config_valid(config_) && frame_.id != 0 &&
        frame_.model == FrameModel::launch_com_inertial_tangent &&
        finite(frame_.t0) && finite(frame_.x_ref_t0) && finite(frame_.v_ref);
}

Module::Module(const InertialFrame& frame, const Config& config)
    : frame_(frame), config_(config) {
    configuration_valid_ = config_valid(config_) && frame_.id != 0 &&
        frame_.model == FrameModel::launch_com_inertial_tangent &&
        finite(frame_.t0) && finite(frame_.x_ref_t0) && finite(frame_.v_ref);
}

AcceptResult Module::accept_endpoint(const AcceptedSource& s) {
    AcceptResult r;
    r.code = AcceptCode::invalid_configuration;
    if (!configuration_valid_) return r;
    if (failure_latched_) {
        r.code = AcceptCode::eligibility_latched;
        r.quality = quality_;
        return r;
    }
    if (s.model != SourceModel::cfc_slow_motion_constraint_source_stf_quadrupole)
        { r.code = AcceptCode::wrong_source_model; return r; }
    if (!finite(frame_.t0) || !finite(frame_.x_ref_t0) || !finite(frame_.v_ref))
        { r.code = AcceptCode::invalid_frame; return r; }
    if (!finite(s.t) || !finite(s.mass) || !finite(s.dipole_box) ||
        !finite(s.quadrupole_box))
        { r.code = AcceptCode::nonfinite_source; return r; }
    if (!(s.mass > 0.0)) { r.code = AcceptCode::nonpositive_mass; return r; }
    const double qs = std::max(norm(s.quadrupole_box), 1.0e-300);
    if (std::fabs(s.quadrupole_box.xx + s.quadrupole_box.yy +
                  s.quadrupole_box.zz) > config_.max_input_trace_relative * qs)
        { r.code = AcceptCode::non_stf_source; return r; }
    if (s.source_age_steps != 0 || s.source_step != s.accepted_step)
        { r.code = AcceptCode::stale_source; return r; }
    if (!s.source_consistent)
        { r.code = AcceptCode::inconsistent_source; return r; }
    if (!history_.empty()) {
        if (history_.back().step == std::numeric_limits<long long>::max() ||
            s.accepted_step != history_.back().step + 1)
            { r.code = AcceptCode::noncontiguous_step; return r; }
        if (!(s.t > history_.back().t))
            { r.code = AcceptCode::nonmonotone_time; return r; }
    }

    const Vec3 a = frame_origin(frame_, s.t);
    HistoryRow row;
    row.step = s.accepted_step;
    row.t = s.t;
    row.mass = s.mass;
    row.dipole_frame = translate_dipole(s.mass, s.dipole_box, a);
    row.quadrupole_frame =
        translate_quadrupole(s.quadrupole_box, s.mass, s.dipole_box, a);
    if (!finite(row.dipole_frame) || !finite(row.quadrupole_frame))
        { r.code = AcceptCode::nonfinite_source; return r; }

    history_.push_back(row);
    while (history_.size() > config_.primary_points) history_.pop_front();
    accepted_source_ = s;
    accepted_step_ = s.accepted_step;
    accepted_time_ = s.t;
    ready_ = false;
    r.history_mutated = true;
    quality_ = {};
    quality_.source_age_steps = 0;
    quality_.derivative_age_steps = 0;
    quality_.primary_points = config_.primary_points;
    quality_.control_points = config_.control_points;
    r.quality = quality_;
    if (history_.size() < config_.primary_points) {
        r.code = AcceptCode::warming_up;
        return r;
    }

    double mindt = std::numeric_limits<double>::infinity(), maxdt = 0.0;
    for (std::size_t i = 1; i < history_.size(); ++i) {
        const double dt = history_[i].t - history_[i-1].t;
        mindt = std::min(mindt, dt); maxdt = std::max(maxdt, dt);
    }
    quality_.dt_ratio = maxdt / mindt;
    quality_.history_span = history_.back().t - history_.front().t;
    if (!(finite(quality_.dt_ratio) &&
          quality_.dt_ratio <= config_.max_dt_ratio)) {
        quality_.ready = false; r.quality = quality_;
        failure_latched_ = true;
        r.code = AcceptCode::timestep_ratio_exceeded;
        return r;
    }

    derivatives_.q[0] = history_.back().quadrupole_frame;
    derivatives_.d[0] = history_.back().dipole_frame;
    bool ok = true;
    std::array<Stf3, 6> control_q{};
    for (int k = 1; k <= 5; ++k) {
        ok = ok && differentiate(history_, config_.primary_points, k,
            [](const HistoryRow& h){ return h.quadrupole_frame; },
            derivatives_.q[static_cast<std::size_t>(k)]);
        ok = ok && differentiate(history_, config_.control_points, k,
            [](const HistoryRow& h){ return h.quadrupole_frame; },
            control_q[static_cast<std::size_t>(k)]);
        ok = ok && differentiate(history_, config_.primary_points, k,
            [](const HistoryRow& h){ return h.dipole_frame; },
            derivatives_.d[static_cast<std::size_t>(k)]);
    }
    if (!ok) {
        quality_.ready = false; r.quality = quality_;
        failure_latched_ = true;
        r.code = AcceptCode::derivative_failure;
        return r;
    }

    quality_.worst_relative_disagreement = 0.0;
    const double q0 = norm(derivatives_.q[0]);
    for (int k = 1; k <= 5; ++k) {
        double spanpow = 1.0;
        for (int j = 0; j < k; ++j) spanpow *= quality_.history_span;
        const double floor = config_.absolute_derivative_floor_factor *
                             q0 / std::max(spanpow, 1.0e-300);
        const double delta = norm(sub(derivatives_.q[k], control_q[k]));
        const double den = std::max({norm(derivatives_.q[k]),
                                     norm(control_q[k]), floor, 1.0e-300});
        quality_.relative_disagreement[static_cast<std::size_t>(k-1)] =
            (delta <= floor) ? 0.0 : delta / den;
        quality_.worst_relative_disagreement = std::max(
            quality_.worst_relative_disagreement,
            quality_.relative_disagreement[static_cast<std::size_t>(k-1)]);
    }
    if (!(finite(quality_.worst_relative_disagreement) &&
          quality_.worst_relative_disagreement <=
              config_.max_relative_derivative_disagreement)) {
        quality_.ready = false; r.quality = quality_;
        failure_latched_ = true;
        r.code = AcceptCode::derivative_error_exceeded;
        return r;
    }
    quality_.ready = true;
    ready_ = true;
    r.quality = quality_;
    r.code = AcceptCode::ready;
    return r;
}

Evaluation Module::evaluate_same_source(const SameSourceAction& a,
                                        int thread_count) const {
    Evaluation e;
    e.action_code = ActionCode::source_not_ready;
    if (!ready_ || thread_count < 1) return e;
    e.accepted_step = accepted_step_;
    e.frame_id = frame_.id;
    e.t = accepted_time_;
    e.frame_origin = frame_origin(frame_, accepted_time_);
    e.frame_velocity = frame_.v_ref;
    e.derivative_quality = quality_;
    e.flux = quadrupole_flux(derivatives_.q[2], derivatives_.q[3]);
    e.schott = schott_terms(derivatives_,quality_.history_span,
                            config_.max_dipole_noninertial_relative);

    if (a.model != ActionModel::same_constraint_source_affine_adjoint) {
        e.action_code = ActionCode::wrong_action_model; return e;
    }
    if (a.source_model != accepted_source_.model) {
        e.action_code = ActionCode::wrong_source_model; return e;
    }
    if (a.frame_id != frame_.id) {
        e.action_code = ActionCode::wrong_frame; return e;
    }
    if (a.accepted_step != accepted_step_ ||
        a.source_step != accepted_source_.source_step ||
        a.source_age_steps != 0) {
        e.action_code = ActionCode::stale_action; return e;
    }
    if (!a.source_consistent) {
        e.action_code = ActionCode::inconsistent_action; return e;
    }
    const std::size_t ng = a.source_weight.size();
    const std::size_t np = a.canonical_position_box.size();
    if (ng == 0 || np == 0 || a.source_position_box.size() != ng ||
        a.canonical_velocity_box.size() != np ||
        a.row_offset.size() != ng + 1 || a.row_offset.front() != 0 ||
        a.row_offset.back() != a.entry.size()) {
        e.action_code = ActionCode::invalid_sizes; return e;
    }
    for (std::size_t g = 0; g < ng; ++g) {
        if (a.row_offset[g] > a.row_offset[g+1] ||
            a.row_offset[g+1] > a.entry.size()) {
            e.action_code = ActionCode::invalid_sizes; return e;
        }
        if (!finite(a.source_weight[g]) ||
            !finite(a.source_position_box[g])) {
            e.action_code = ActionCode::nonfinite_action; return e;
        }
        if (!(a.source_weight[g] > 0.0)) {
            e.action_code = ActionCode::nonpositive_source_weight; return e;
        }
    }
    for (std::size_t p = 0; p < np; ++p) {
        if (!finite(a.canonical_position_box[p]) ||
            !finite(a.canonical_velocity_box[p])) {
            e.action_code = ActionCode::nonfinite_action; return e;
        }
    }
    for (const AdjointEntry& z : a.entry) {
        if (z.canonical_index >= np) {
            e.action_code = ActionCode::invalid_adjoint_index; return e;
        }
        if (!finite(z.coefficient)) {
            e.action_code = ActionCode::nonfinite_action; return e;
        }
    }

    // Recompute the accepted source moments from the exact rho_Q quadrature.
    // All accumulation orders below are fixed and compensated.
    std::array<Compensated, 11> moment{}; // M,D,Q,r2
    for (std::size_t g = 0; g < ng; ++g) {
        const double wg = a.source_weight[g];
        const Vec3 y = sub(a.source_position_box[g], e.frame_origin);
        const double y2 = dot(y, y), tr = y2 / 3.0;
        moment[0].put(wg);
        moment[1].put(wg*y.x); moment[2].put(wg*y.y);
        moment[3].put(wg*y.z);
        moment[4].put(wg*(y.x*y.x-tr));
        moment[5].put(wg*(y.y*y.y-tr));
        moment[6].put(wg*(y.z*y.z-tr));
        moment[7].put(wg*y.x*y.y); moment[8].put(wg*y.x*y.z);
        moment[9].put(wg*y.y*y.z); moment[10].put(wg*y2);
    }
    const double amass = moment[0].value();
    const Vec3 adip{moment[1].value(),moment[2].value(),moment[3].value()};
    const Stf3 aquad{moment[4].value(),moment[5].value(),moment[6].value(),
                     moment[7].value(),moment[8].value(),moment[9].value()};
    if (!(finite(amass) && amass > 0.0 && finite(adip) && finite(aquad))) {
        e.action_code = ActionCode::nonfinite_action; return e;
    }
    const double rr = std::sqrt(std::max(0.0, moment[10].value()/amass));
    const double mscale = std::max(std::fabs(accepted_source_.mass), 1.0e-300);
    const double dscale = std::max({norm(adip), norm(derivatives_.d[0]),
                                    amass*rr, 1.0e-300});
    const double qscale = std::max({norm(aquad), norm(derivatives_.q[0]),
                                    amass*rr*rr, 1.0e-300});
    e.action_quality.source_mass_relative_error =
        std::fabs(amass-accepted_source_.mass)/mscale;
    e.action_quality.source_dipole_relative_error =
        norm(sub(adip,derivatives_.d[0]))/dscale;
    e.action_quality.source_quadrupole_relative_error =
        norm(sub(aquad,derivatives_.q[0]))/qscale;
    if (e.action_quality.source_mass_relative_error >
            config_.max_source_moment_relative) {
        e.action_code = ActionCode::source_mass_mismatch; return e;
    }
    if (e.action_quality.source_dipole_relative_error >
            config_.max_source_moment_relative) {
        e.action_code = ActionCode::source_dipole_mismatch; return e;
    }
    if (e.action_quality.source_quadrupole_relative_error >
            config_.max_source_moment_relative) {
        e.action_code = ActionCode::source_quadrupole_mismatch; return e;
    }

    // Build the quadrature transport velocity with A and check that the same
    // rows reproduce constants and positions.  These two properties make A^T
    // preserve total force and torque, in addition to preserving work by
    // construction.
    std::vector<Vec3> transport(ng);
    e.action_quality.max_adjoint_partition_error = 0.0;
    e.action_quality.max_adjoint_position_relative_error = 0.0;
    const double xscale = std::max(rr, 1.0e-300);
    for (std::size_t g = 0; g < ng; ++g) {
        Compensated sa,sx,sy,sz,su,sv,sw;
        for (std::size_t k = a.row_offset[g]; k < a.row_offset[g+1]; ++k) {
            const AdjointEntry& z = a.entry[k];
            const Vec3 xp = sub(a.canonical_position_box[z.canonical_index],
                                e.frame_origin);
            const Vec3 vp = sub(a.canonical_velocity_box[z.canonical_index],
                                e.frame_velocity);
            sa.put(z.coefficient);
            sx.put(z.coefficient*xp.x); sy.put(z.coefficient*xp.y);
            sz.put(z.coefficient*xp.z);
            su.put(z.coefficient*vp.x); sv.put(z.coefficient*vp.y);
            sw.put(z.coefficient*vp.z);
        }
        const Vec3 xm{sx.value(),sy.value(),sz.value()};
        transport[g] = {su.value(),sv.value(),sw.value()};
        e.action_quality.max_adjoint_partition_error = std::max(
            e.action_quality.max_adjoint_partition_error,
            std::fabs(sa.value()-1.0));
        e.action_quality.max_adjoint_position_relative_error = std::max(
            e.action_quality.max_adjoint_position_relative_error,
            norm(sub(xm,sub(a.source_position_box[g],e.frame_origin)))/xscale);
    }
    if (e.action_quality.max_adjoint_partition_error >
            config_.max_adjoint_partition_error) {
        e.action_code = ActionCode::adjoint_partition_failure; return e;
    }
    if (e.action_quality.max_adjoint_position_relative_error >
            config_.max_adjoint_position_relative) {
        e.action_code = ActionCode::adjoint_first_moment_failure; return e;
    }

    // The advected-source kinematic identities must match Q1 and D1 measured
    // from the same accepted history.  rho_Q field/self-energy terms that
    // cannot be represented by this transport fail here rather than being
    // silently forced through baryon masses.
    std::array<Compensated, 10> rate{}; // D1,Q1,u2
    for (std::size_t g = 0; g < ng; ++g) {
        const double wg = a.source_weight[g];
        const Vec3 y = sub(a.source_position_box[g],e.frame_origin);
        const Vec3 u = transport[g];
        const double yu = dot(y,u), tr = 2.0*yu/3.0;
        rate[0].put(wg*u.x); rate[1].put(wg*u.y); rate[2].put(wg*u.z);
        rate[3].put(wg*(2.0*y.x*u.x-tr));
        rate[4].put(wg*(2.0*y.y*u.y-tr));
        rate[5].put(wg*(2.0*y.z*u.z-tr));
        rate[6].put(wg*(y.x*u.y+y.y*u.x));
        rate[7].put(wg*(y.x*u.z+y.z*u.x));
        rate[8].put(wg*(y.y*u.z+y.z*u.y));
        rate[9].put(wg*dot(u,u));
    }
    const Vec3 ad1{rate[0].value(),rate[1].value(),rate[2].value()};
    const Stf3 aq1{rate[3].value(),rate[4].value(),rate[5].value(),
                   rate[6].value(),rate[7].value(),rate[8].value()};
    const double urms = std::sqrt(std::max(0.0,rate[9].value()/amass));
    const double d1scale = std::max({norm(ad1),norm(derivatives_.d[1]),
                                     amass*urms,1.0e-300});
    const double q1scale = std::max({norm(aq1),norm(derivatives_.q[1]),
                                     amass*rr*urms,1.0e-300});
    e.action_quality.source_dipole_rate_relative_error =
        norm(sub(ad1,derivatives_.d[1]))/d1scale;
    e.action_quality.source_quadrupole_rate_relative_error =
        norm(sub(aq1,derivatives_.q[1]))/q1scale;
    if (e.action_quality.source_dipole_rate_relative_error >
            config_.max_kinematic_moment_relative) {
        e.action_code = ActionCode::source_dipole_rate_mismatch; return e;
    }
    if (e.action_quality.source_quadrupole_rate_relative_error >
            config_.max_kinematic_moment_relative) {
        e.action_code = ActionCode::source_quadrupole_rate_mismatch; return e;
    }

    const Stf3 q5 = derivatives_.q[5];
    e.source_work_identity_frame = -ONE_FIFTH *
        contraction(derivatives_.q[1],q5);
    e.source_linear_identity = mul(-BURKE_THORNE_COEFFICIENT,
        apply(q5,derivatives_.d[0]));
    e.source_torque_identity_frame = mul(-BURKE_THORNE_COEFFICIENT,
        epsilon_product(derivatives_.q[0],q5));
    e.source_work_identity_box = e.source_work_identity_frame +
        dot(e.frame_velocity,e.source_linear_identity);
    e.source_torque_identity_box = add(e.source_torque_identity_frame,
        cross(e.frame_origin,e.source_linear_identity));

    e.source_specific_force.resize(ng);
    e.source_canonical_force.resize(ng);
    e.canonical_force.assign(np,Vec3{});
    Compensated force_mag,work_mag,torque_mag;
    for (std::size_t g = 0; g < ng; ++g) {
        const Vec3 y = sub(a.source_position_box[g],e.frame_origin);
        const Vec3 b = mul(-BURKE_THORNE_COEFFICIENT,apply(q5,y));
        const Vec3 fg = mul(a.source_weight[g],b);
        e.source_specific_force[g] = b;
        e.source_canonical_force[g] = fg;
        const Vec3 ur = transport[g];
        force_mag.put(norm(fg));
        work_mag.put(std::fabs(dot(fg,ur)));
        torque_mag.put(norm(cross(y,fg)));
        for (std::size_t k = a.row_offset[g]; k < a.row_offset[g+1]; ++k) {
            const AdjointEntry& z = a.entry[k];
            Vec3& fp = e.canonical_force[z.canonical_index];
            fp = add(fp,mul(z.coefficient,fg));
        }
    }

    const std::size_t bs = config_.reduction_block_size;
    const std::size_t nb = (np + bs - 1) / bs;
    std::vector<BlockSums> blocks(nb);
    const int nth = std::max(1,thread_count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nth)
#endif
    for (long long ib = 0; ib < static_cast<long long>(nb); ++ib) {
        const std::size_t lo = static_cast<std::size_t>(ib)*bs;
        const std::size_t hi = std::min(np,lo+bs);
        BlockSums& b = blocks[static_cast<std::size_t>(ib)];
        for (std::size_t p = lo; p < hi; ++p) {
            const Vec3& fp = e.canonical_force[p];
            const Vec3& xp = a.canonical_position_box[p];
            const Vec3& vp = a.canonical_velocity_box[p];
            const Vec3 y = sub(xp,e.frame_origin);
            const Vec3 vr = sub(vp,e.frame_velocity);
            const Vec3 tb = cross(xp,fp), tf = cross(y,fp);
            b.q[0].put(dot(fp,vp)); b.q[1].put(dot(fp,vr));
            b.q[2].put(tb.x); b.q[3].put(tb.y); b.q[4].put(tb.z);
            b.q[5].put(tf.x); b.q[6].put(tf.y); b.q[7].put(tf.z);
            b.q[8].put(fp.x); b.q[9].put(fp.y); b.q[10].put(fp.z);
        }
    }
    std::array<Compensated,11> total{};
    for (const BlockSums& b : blocks)
        for (std::size_t k = 0; k < total.size(); ++k)
            total[k].put(b.q[k].value());
    e.canonical_work_box=total[0].value();
    e.canonical_work_frame=total[1].value();
    e.canonical_torque_box={total[2].value(),total[3].value(),total[4].value()};
    e.canonical_torque_frame={total[5].value(),total[6].value(),total[7].value()};
    e.canonical_linear_rate={total[8].value(),total[9].value(),total[10].value()};

    const double ws = std::max({work_mag.value(),
        std::fabs(e.source_work_identity_frame),
        std::fabs(e.canonical_work_frame),
        ONE_FIFTH*std::max(norm(aq1),norm(derivatives_.q[1]))*norm(q5),
        1.0e-300});
    const double ts = std::max({torque_mag.value(),
        norm(e.source_torque_identity_frame),norm(e.canonical_torque_frame),
        BURKE_THORNE_COEFFICIENT*
            std::max(norm(aquad),norm(derivatives_.q[0]))*norm(q5),
        1.0e-300});
    const double ps = std::max({force_mag.value(),
        norm(e.source_linear_identity),norm(e.canonical_linear_rate),
        BURKE_THORNE_COEFFICIENT*
            std::max(norm(adip),norm(derivatives_.d[0]))*norm(q5),
        1.0e-300});
    e.action_quality.work_identity_relative_error =
        std::fabs(e.canonical_work_frame-e.source_work_identity_frame)/ws;
    e.action_quality.torque_identity_relative_error =
        norm(sub(e.canonical_torque_frame,e.source_torque_identity_frame))/ts;
    e.action_quality.linear_identity_relative_error =
        norm(sub(e.canonical_linear_rate,e.source_linear_identity))/ps;
    const bool finite_result = finite(e.canonical_work_box) &&
        finite(e.canonical_work_frame) && finite(e.canonical_torque_box) &&
        finite(e.canonical_torque_frame) && finite(e.canonical_linear_rate) &&
        finite(e.source_work_identity_box) &&
        finite(e.source_work_identity_frame) &&
        finite(e.source_torque_identity_box) &&
        finite(e.source_torque_identity_frame) &&
        finite(e.source_linear_identity) && finite(e.flux.energy_out) &&
        finite(e.flux.angular_out) && finite(e.schott.energy) &&
        finite(e.schott.angular) && finite(e.schott.linear);
    if (!finite_result ||
        e.action_quality.work_identity_relative_error >
            config_.max_canonical_identity_relative ||
        e.action_quality.torque_identity_relative_error >
            config_.max_canonical_identity_relative ||
        e.action_quality.linear_identity_relative_error >
            config_.max_canonical_identity_relative) {
        e.action_code = ActionCode::canonical_identity_failure;
        return e;
    }
    e.action_code = ActionCode::same_source_action_valid;
    e.valid = true;
    return e;
}

void FluxMatchedModule::rearm_startup_qualification() {
    // Post-activation evidence fade (owner decision 2026-08-18, recorded in
    // OPEN_PROBLEMS.md): the certified signal has decayed, the bridge cuts
    // the force to exact zero, and recovery must re-earn the same continuous
    // evidence interval startup demanded, then re-ramp C2 from zero.  The
    // history buffer, span EMAs, period statistics and particle-set identity
    // are deliberately NOT touched: they are the re-qualification evidence.
    // Monotone reset telemetry is preserved; episodes are counted separately.
    ready_ = false;
    reaction_tensor_ = {};
    startup_qualification_complete_ = false;
    startup_qualification_deadline_started_ = false;
    startup_qualification_deadline_start_time_ = 0.0;
    startup_qualification_streak_started_ = false;
    startup_qualification_start_time_ = 0.0;
    startup_qualification_required_ = 0.0;
    startup_qualification_consecutive_rows_ = 0;
    activation_started_ = false;
    activation_start_time_ = 0.0;
    activation_span_ = 0.0;
    requalification_mode_ = true;
    ++requalification_episodes_;
}

void FluxMatchedModule::reset_for_source_change() {
    // Removal + reaction composition v2 (owner decision 2026-08-19): the
    // bridge reports an escaper-removal compaction and the operator must
    // forget every row that was accumulated on the pre-removal particle
    // set.  Re-construct from the same configuration so the fresh state is
    // the t=0 state by definition, then restore only the monotone telemetry
    // counters and an open fade episode's deadline suspension.
    const FluxMatchConfig config=config_;
    const long long startup_resets=startup_qualification_resets_;
    const bool requalification_mode=requalification_mode_;
    const long long requalification_episodes=requalification_episodes_;
    const long long source_change_resets=source_change_resets_;
    *this=FluxMatchedModule(config);
    startup_qualification_resets_=startup_resets;
    requalification_mode_=requalification_mode;
    requalification_episodes_=requalification_episodes;
    source_change_resets_=source_change_resets+1;
}

void Ledger::rebase_for_gap() {
    // See the header note: totals are preserved; only the trapezoid endpoint
    // is dropped so the post-fade anchor re-initializes instead of
    // integrating the zero-force gap as if it had radiated.
    have_previous_ = false;
}

LedgerResult Ledger::accept(const Evaluation& v, const FluxSeam& seam) {
    LedgerResult out;
    out.totals = totals_;
    if (!v.valid) { out.code = LedgerCode::invalid_evaluation; return out; }
    if (v.frame_id != frame_id_)
        { out.code = LedgerCode::evaluation_frame_mismatch; return out; }
    if (!seam.declared) { out.code = LedgerCode::seam_not_declared; return out; }
    if (seam.frame_id != frame_id_)
        { out.code = LedgerCode::seam_frame_mismatch; return out; }
    if (!seam_finite(seam)) { out.code = LedgerCode::nonfinite_seam; return out; }
    if (!have_previous_) {
        have_previous_ = true;
        previous_ = v;
        previous_seam_ = seam;
        schott0_ = v.schott;
        totals_.initialized = true;
        totals_.accepted_step = v.accepted_step;
        totals_.t = v.t;
        totals_.linear_schott_valid = v.schott.linear_valid;
        out.code = LedgerCode::initialized;
        out.totals = totals_;
        return out;
    }
    if (previous_.accepted_step == std::numeric_limits<long long>::max() ||
        v.accepted_step != previous_.accepted_step + 1)
        { out.code = LedgerCode::noncontiguous_step; return out; }
    if (!(v.t > previous_.t))
        { out.code = LedgerCode::nonmonotone_time; return out; }
    const double h = 0.5 * (v.t - previous_.t);
    totals_.matter_energy_box +=
        h * (previous_.canonical_work_box + v.canonical_work_box);
    totals_.matter_energy_frame +=
        h * (previous_.canonical_work_frame + v.canonical_work_frame);
    totals_.energy_out += h *
        (previous_.flux.energy_out + previous_seam_.energy_out_extra +
         v.flux.energy_out + seam.energy_out_extra);
    totals_.matter_angular_box = add(totals_.matter_angular_box,
        trapezoid(previous_.canonical_torque_box,
                  v.canonical_torque_box, h));
    totals_.matter_angular_frame = add(totals_.matter_angular_frame,
        trapezoid(previous_.canonical_torque_frame,
                  v.canonical_torque_frame, h));
    totals_.angular_out = add(totals_.angular_out,
        trapezoid(add(previous_.flux.angular_out,
                      previous_seam_.angular_out_extra),
                  add(v.flux.angular_out, seam.angular_out_extra), h));
    totals_.matter_linear = add(totals_.matter_linear,
        trapezoid(previous_.canonical_linear_rate,
                  v.canonical_linear_rate, h));
    totals_.linear_out = add(totals_.linear_out,
        trapezoid(previous_seam_.linear_out, seam.linear_out, h));

    totals_.energy_schott_change = v.schott.energy - schott0_.energy;
    totals_.energy_balance_frame = totals_.matter_energy_frame +
        totals_.energy_out + totals_.energy_schott_change;
    totals_.angular_schott_change = sub(v.schott.angular, schott0_.angular);
    totals_.angular_balance_frame = add(
        add(totals_.matter_angular_frame, totals_.angular_out),
        totals_.angular_schott_change);
    totals_.linear_schott_valid =
        totals_.linear_schott_valid && v.schott.linear_valid;
    if (totals_.linear_schott_valid) {
        totals_.linear_schott_change = sub(v.schott.linear, schott0_.linear);
        totals_.linear_balance_frame = add(
            add(totals_.matter_linear, totals_.linear_out),
            totals_.linear_schott_change);
    } else {
        totals_.linear_schott_change = nan_vec();
        totals_.linear_balance_frame = nan_vec();
    }
    totals_.accepted_step = v.accepted_step;
    totals_.t = v.t;
    previous_ = v;
    previous_seam_ = seam;
    out.code = LedgerCode::accepted;
    out.totals = totals_;
    return out;
}

} // namespace xcfc::rr_bt
