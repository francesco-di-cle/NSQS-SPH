#include "xcfc_binary_relax.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <utility>

namespace xcfc {
namespace {

bool finite_number(double x) { return std::isfinite(x); }

bool same_bits(double a, double b) {
    static_assert(sizeof(double) == sizeof(unsigned long long),
                  "binary64 receipt requires 64-bit double");
    unsigned long long ua = 0, ub = 0;
    std::memcpy(&ua, &a, sizeof ua);
    std::memcpy(&ub, &b, sizeof ub);
    return ua == ub;
}

bool vector_bit_identity(const std::vector<double>& a,
                         const std::vector<double>& b) {
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (!same_bits(a[i], b[i])) return false;
    return true;
}

bool layout_valid(const BinaryRelaxParticles& p) {
    const std::size_t n = p.size();
    if (n < 2 || p.nA == 0 || p.nA >= n || p.y.size() != n ||
        p.z.size() != n || p.m.size() != n || p.support.size() != n)
        return false;
    for (std::size_t a = 0; a < n; ++a) {
        if (!finite_number(p.x[a]) || !finite_number(p.y[a]) ||
            !finite_number(p.z[a]) || !finite_number(p.m[a]) ||
            !finite_number(p.support[a]) || !(p.m[a] > 0.0) ||
            !(p.support[a] > 0.0)) return false;
    }
    return true;
}

void group_centroid(const BinaryRelaxParticles& p, std::size_t lo,
                    std::size_t hi, double c[3], double& mass) {
    long double sm = 0.0L, sx = 0.0L, sy = 0.0L, sz = 0.0L;
    for (std::size_t a = lo; a < hi; ++a) {
        const long double m = static_cast<long double>(p.m[a]);
        sm += m;
        sx += m * static_cast<long double>(p.x[a]);
        sy += m * static_cast<long double>(p.y[a]);
        sz += m * static_cast<long double>(p.z[a]);
    }
    mass = static_cast<double>(sm);
    c[0] = static_cast<double>(sx / sm);
    c[1] = static_cast<double>(sy / sm);
    c[2] = static_cast<double>(sz / sm);
}

void constrain_group_centroid(BinaryRelaxParticles& p, std::size_t lo,
                              std::size_t hi, const double target[3]) {
    // Repeated uniform translations are the numerical realization of the
    // group-centroid Lagrange constraint.  They do not alter any separation
    // within a star.  A second pass removes the first pass's summation roundoff.
    for (int pass = 0; pass < 2; ++pass) {
        double c[3], mass = 0.0;
        group_centroid(p, lo, hi, c, mass);
        (void)mass;
        const double d[3] = {target[0]-c[0], target[1]-c[1], target[2]-c[2]};
        for (std::size_t a = lo; a < hi; ++a) {
            p.x[a] += d[0]; p.y[a] += d[1]; p.z[a] += d[2];
        }
    }
}

void remove_group_mean(std::vector<double>& vx, std::vector<double>& vy,
                       std::vector<double>& vz,
                       const BinaryRelaxParticles& p,
                       std::size_t lo, std::size_t hi) {
    for (int pass = 0; pass < 2; ++pass) {
        long double sm=0.0L, sx=0.0L, sy=0.0L, sz=0.0L;
        for (std::size_t a=lo; a<hi; ++a) {
            const long double m=p.m[a]; sm+=m;
            sx+=m*vx[a]; sy+=m*vy[a]; sz+=m*vz[a];
        }
        const double mx=static_cast<double>(sx/sm);
        const double my=static_cast<double>(sy/sm);
        const double mz=static_cast<double>(sz/sm);
        for (std::size_t a=lo; a<hi; ++a) {
            vx[a]-=mx; vy[a]-=my; vz[a]-=mz;
        }
    }
}

bool evaluation_valid(const BinaryRelaxEvaluation& e, std::size_t n) {
    if (!e.finite || !e.domain_valid || e.ax.size()!=n || e.ay.size()!=n ||
        e.az.size()!=n || e.scale.size()!=n) return false;
    for (std::size_t a=0; a<n; ++a)
        if (!finite_number(e.ax[a]) || !finite_number(e.ay[a]) ||
            !finite_number(e.az[a]) || !finite_number(e.scale[a]) ||
            !(e.scale[a]>0.0)) return false;
    return true;
}

struct Defect {
    std::vector<double> x,y,z;
    BinaryRelaxSample sample;
};

Defect constrained_defect(const BinaryRelaxParticles& p,
                          const BinaryRelaxEvaluation& e,
                          int iteration, bool fresh, double dt,
                          const double targetA[3], const double targetB[3]) {
    const std::size_t n=p.size();
    Defect d;
    d.x=e.ax; d.y=e.ay; d.z=e.az;
    d.sample.iteration=iteration;
    d.sample.fresh_common_metric=fresh;
    d.sample.dt=dt;

    auto remove_accel = [&](std::size_t lo, std::size_t hi, double out[3]) {
        long double sm=0.0L,sx=0.0L,sy=0.0L,sz=0.0L;
        for (std::size_t a=lo;a<hi;++a) {
            const long double m=p.m[a]; sm+=m;
            sx+=m*d.x[a]; sy+=m*d.y[a]; sz+=m*d.z[a];
        }
        out[0]=static_cast<double>(sx/sm);
        out[1]=static_cast<double>(sy/sm);
        out[2]=static_cast<double>(sz/sm);
        for (std::size_t a=lo;a<hi;++a) {
            d.x[a]-=out[0]; d.y[a]-=out[1]; d.z[a]-=out[2];
        }
    };
    remove_accel(0,p.nA,d.sample.group_accel_A);
    remove_accel(p.nA,n,d.sample.group_accel_B);

    long double num=0.0L,den=0.0L,sm=0.0L,srad=0.0L;
    double maxrel=0.0;
    for (std::size_t a=0;a<n;++a) {
        const double q2=d.x[a]*d.x[a]+d.y[a]*d.y[a]+d.z[a]*d.z[a];
        const double q=std::sqrt(q2);
        const double rel=q/e.scale[a];
        maxrel=std::max(maxrel,rel);
        num+=static_cast<long double>(p.m[a])*q2;
        den+=static_cast<long double>(p.m[a])*e.scale[a]*e.scale[a];
        sm+=p.m[a];
        const double* c=(a<p.nA)?targetA:targetB;
        const double rx=p.x[a]-c[0], ry=p.y[a]-c[1], rz=p.z[a]-c[2];
        const double rr=std::sqrt(rx*rx+ry*ry+rz*rz);
        if (rr>0.0)
            srad+=static_cast<long double>(p.m[a])*
                  (d.x[a]*rx+d.y[a]*ry+d.z[a]*rz)/(rr*e.scale[a]);
    }
    d.sample.residual_abs=std::sqrt(static_cast<double>(num/sm));
    d.sample.residual_rel=std::sqrt(static_cast<double>(num/den));
    d.sample.radial_signed_rel=static_cast<double>(srad/sm);
    d.sample.max_particle_rel=maxrel;

    double ca[3],cb[3],ma=0.0,mb=0.0;
    group_centroid(p,0,p.nA,ca,ma);
    group_centroid(p,p.nA,n,cb,mb);
    (void)ma; (void)mb;
    double cerr=0.0;
    for (int k=0;k<3;++k) {
        cerr=std::max(cerr,std::abs(ca[k]-targetA[k]));
        cerr=std::max(cerr,std::abs(cb[k]-targetB[k]));
    }
    d.sample.centroid_error_max=cerr;

    const double rx=cb[0]-ca[0],ry=cb[1]-ca[1],rz=cb[2]-ca[2];
    const double arx=d.sample.group_accel_B[0]-d.sample.group_accel_A[0];
    const double ary=d.sample.group_accel_B[1]-d.sample.group_accel_A[1];
    const double arz=d.sample.group_accel_B[2]-d.sample.group_accel_A[2];
    const double r2=rx*rx+ry*ry+rz*rz;
    if (r2>0.0) {
        d.sample.orbital_omega2=-(arx*rx+ary*ry+arz*rz)/r2;
        const double tx=arx+d.sample.orbital_omega2*rx;
        const double ty=ary+d.sample.orbital_omega2*ry;
        const double tz=arz+d.sample.orbital_omega2*rz;
        const double amag=std::sqrt(arx*arx+ary*ary+arz*arz);
        d.sample.orbital_tangential_rel=
            std::sqrt(tx*tx+ty*ty+tz*tz)/std::max(amag,1e-300);
    }
    return d;
}

bool options_valid(const BinaryRelaxOptions& o) {
    return o.max_iterations>0 && o.fresh_metric_every>0 &&
           o.required_fresh_passes>0 && finite_number(o.dt_initial) &&
           finite_number(o.dt_max) && o.dt_initial>0.0 &&
           o.dt_max>=o.dt_initial && o.dt_growth>=1.0 &&
           o.dt_shrink>0.0 && o.dt_shrink<1.0 &&
           o.alpha_initial>=0.0 && o.alpha_initial<=1.0 &&
           o.alpha_decay>0.0 && o.alpha_decay<=1.0 &&
           o.positive_power_before_growth>=0 &&
           o.max_displacement_over_support>0.0 &&
           o.max_total_displacement_over_support>0.0 &&
           o.residual_tol>=0.0 && o.absolute_acceleration_tol>=0.0;
}

} // namespace

bool canonical_force_to_coordinate_acceleration(
    double psi, double alpha, double enthalpy, double cs2,
    const double vhat[3], const double dsdt[3], double dwdt[3]) {
    const double zero[3]={0.0,0.0,0.0};
    return canonical_force_to_coordinate_acceleration_advected(
        psi,alpha,enthalpy,cs2,vhat,dsdt,0.0,0.0,0.0,zero,dwdt);
}

bool canonical_force_to_coordinate_acceleration_advected(
    double psi, double alpha, double enthalpy, double cs2,
    const double vhat[3], const double dsdt[3],
    double dlnDdt, double dlnpsidt, double dalphadt,
    const double dbetadt[3], double dwdt[3]) {
    if (!(finite_number(psi) && finite_number(alpha) &&
          finite_number(enthalpy) && finite_number(cs2) &&
          psi>0.0 && alpha>0.0 && enthalpy>0.0 &&
          cs2>=0.0 && cs2<1.0 && finite_number(dlnDdt) &&
          finite_number(dlnpsidt) && finite_number(dalphadt)) ||
          !vhat || !dsdt || !dbetadt || !dwdt)
        return false;
    double u2=0.0;
    for (int k=0;k<3;++k) {
        if (!finite_number(vhat[k]) || !finite_number(dsdt[k]) ||
            !finite_number(dbetadt[k])) return false;
        u2+=vhat[k]*vhat[k];
    }
    if (!(u2>=0.0 && u2<1.0)) return false;
    const double W=1.0/std::sqrt(1.0-u2);
    const double base=psi*psi*enthalpy*W;
    // At fixed u, d ln(psi^2 h W) =
    // (2-6cs2)d ln psi + cs2 d ln D.  Subtract that known part from ds.
    const double known=(2.0-6.0*cs2)*dlnpsidt+cs2*dlnDdt;
    double rhs[3],udots=0.0;
    for(int k=0;k<3;++k) {
        rhs[k]=dsdt[k]-base*vhat[k]*known;
        udots+=vhat[k]*rhs[k];
    }
    const double denom=1.0+(1.0-cs2)*W*W*u2;
    if (!(finite_number(base) && finite_number(denom) &&
          base>0.0 && denom>0.0)) return false;
    const double rank=(1.0-cs2)*W*W/denom;
    const double inverse_base=1.0/base;
    for (int k=0;k<3;++k) {
        const double dudt=inverse_base*(rhs[k]-rank*vhat[k]*udots);
        dwdt[k]=alpha/(psi*psi)*dudt+
                 vhat[k]/(psi*psi)*dalphadt-
                 2.0*alpha*vhat[k]/(psi*psi)*dlnpsidt-dbetadt[k];
        if (!finite_number(dwdt[k])) return false;
    }
    return true;
}

BinaryRelaxResult relax_binary_common_metric(
    BinaryRelaxParticles& p, const BinaryRelaxEvaluator& evaluator,
    const BinaryRelaxOptions& o) {
    BinaryRelaxResult r;
    const BinaryRelaxParticles original=p;
    r.mass_bit_identity=true;
    r.group_membership_identity=true;
    if (!layout_valid(p) || !options_valid(o) || !evaluator) {
        r.stop_reason="invalid_input";
        return r;
    }
    r.input_valid=true;

    double targetA[3],targetB[3],mA=0.0,mB=0.0;
    group_centroid(p,0,p.nA,targetA,mA);
    group_centroid(p,p.nA,p.size(),targetB,mB);
    (void)mA; (void)mB;

    BinaryRelaxParticles q=p;
    std::vector<double> vx(q.size(),0.0),vy(q.size(),0.0),vz(q.size(),0.0);
    double dt=o.dt_initial,alpha=o.alpha_initial;
    int npositive=0;
    bool evaluator_ever_valid=false;

    for (int it=0;it<o.max_iterations;++it) {
        const bool scheduled_fresh=(it==0)||(it%o.fresh_metric_every==0);
        const bool fresh=scheduled_fresh || r.consecutive_fresh_passes>0;
        BinaryRelaxEvaluation e;
        ++r.evaluations;
        if (fresh) ++r.fresh_evaluations;
        if (!evaluator(q,fresh,e) || !evaluation_valid(e,q.size())) {
            r.stop_reason=e.failure.empty()?"evaluator_failed":e.failure;
            r.evaluator_valid=false;
            p=original;
            return r;
        }
        evaluator_ever_valid=true;
        Defect d=constrained_defect(q,e,it,fresh,dt,targetA,targetB);
        if (it==0) r.initial=d.sample;
        r.final=d.sample;
        r.history.push_back(d.sample);
        r.iterations=it+1;

        const bool pass=d.sample.residual_rel<=o.residual_tol &&
                        d.sample.residual_abs<=o.absolute_acceleration_tol;
        if (pass && fresh) {
            ++r.consecutive_fresh_passes;
            if (r.consecutive_fresh_passes>=o.required_fresh_passes) {
                r.converged=true;
                r.committed=true;
                r.evaluator_valid=true;
                r.finite=true;
                r.stop_reason="converged";
                p=q;
                r.mass_bit_identity=vector_bit_identity(p.m,original.m);
                r.group_membership_identity=(p.nA==original.nA);
                return r;
            }
            // Re-evaluate the identical state with a fresh common metric.  No
            // pseudo step is allowed between certification passes.
            continue;
        }
        r.consecutive_fresh_passes=0;

        for (std::size_t a=0;a<q.size();++a) {
            vx[a]+=dt*d.x[a]; vy[a]+=dt*d.y[a]; vz[a]+=dt*d.z[a];
        }
        remove_group_mean(vx,vy,vz,q,0,q.nA);
        remove_group_mean(vx,vy,vz,q,q.nA,q.size());

        long double power=0.0L,v2=0.0L,a2=0.0L;
        for (std::size_t a=0;a<q.size();++a) {
            power+=static_cast<long double>(q.m[a])*
                   (vx[a]*d.x[a]+vy[a]*d.y[a]+vz[a]*d.z[a]);
            v2+=static_cast<long double>(q.m[a])*
                (vx[a]*vx[a]+vy[a]*vy[a]+vz[a]*vz[a]);
            a2+=static_cast<long double>(q.m[a])*
                (d.x[a]*d.x[a]+d.y[a]*d.y[a]+d.z[a]*d.z[a]);
        }
        if (power>0.0L && a2>0.0L) {
            ++npositive;
            const double ratio=std::sqrt(static_cast<double>(v2/a2));
            for (std::size_t a=0;a<q.size();++a) {
                vx[a]=(1.0-alpha)*vx[a]+alpha*ratio*d.x[a];
                vy[a]=(1.0-alpha)*vy[a]+alpha*ratio*d.y[a];
                vz[a]=(1.0-alpha)*vz[a]+alpha*ratio*d.z[a];
            }
            if (npositive>o.positive_power_before_growth) {
                dt=std::min(o.dt_max,dt*o.dt_growth);
                alpha*=o.alpha_decay;
            }
        } else {
            std::fill(vx.begin(),vx.end(),0.0);
            std::fill(vy.begin(),vy.end(),0.0);
            std::fill(vz.begin(),vz.end(),0.0);
            dt*=o.dt_shrink;
            alpha=o.alpha_initial;
            npositive=0;
            if (!(dt>std::numeric_limits<double>::min())) {
                r.stop_reason="pseudo_timestep_underflow";
                r.evaluator_valid=evaluator_ever_valid;
                p=original;
                return r;
            }
        }

        double limiter=1.0;
        for (std::size_t a=0;a<q.size();++a) {
            const double dx=dt*vx[a],dy=dt*vy[a],dz=dt*vz[a];
            const double dl=std::sqrt(dx*dx+dy*dy+dz*dz);
            const double cap=o.max_displacement_over_support*q.support[a];
            if (dl>cap) limiter=std::min(limiter,cap/dl);
        }
        BinaryRelaxParticles trial=q;
        for (std::size_t a=0;a<q.size();++a) {
            trial.x[a]+=limiter*dt*vx[a];
            trial.y[a]+=limiter*dt*vy[a];
            trial.z[a]+=limiter*dt*vz[a];
        }
        constrain_group_centroid(trial,0,trial.nA,targetA);
        constrain_group_centroid(trial,trial.nA,trial.size(),targetB);

        bool finite=true;
        for (std::size_t a=0;a<trial.size();++a) {
            const double dx=trial.x[a]-original.x[a];
            const double dy=trial.y[a]-original.y[a];
            const double dz=trial.z[a]-original.z[a];
            const double total=std::sqrt(dx*dx+dy*dy+dz*dz);
            finite=finite_number(trial.x[a])&&finite_number(trial.y[a])&&
                   finite_number(trial.z[a]);
            if (!finite || total>o.max_total_displacement_over_support*
                                 original.support[a]) {
                r.stop_reason=finite?"displacement_admission_bound":"nonfinite_trial";
                r.evaluator_valid=evaluator_ever_valid;
                p=original;
                return r;
            }
        }
        q=std::move(trial);
    }
    r.stop_reason="max_iterations";
    r.evaluator_valid=evaluator_ever_valid;
    p=original;
    return r;
}

} // namespace xcfc
