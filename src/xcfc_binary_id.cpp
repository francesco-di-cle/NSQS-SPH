#include "xcfc_binary_id.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <utility>
#include <vector>

namespace xcfc {
namespace {

bool finite_number(double x) { return std::isfinite(x); }

bool vector_bit_identity(const std::vector<double>& a,
                         const std::vector<double>& b) {
    return a.size()==b.size() &&
           (a.empty() || std::memcmp(a.data(),b.data(),a.size()*sizeof(double))==0);
}

bool vector_bit_identity(const std::vector<unsigned char>& a,
                         const std::vector<unsigned char>& b) {
    return a.size()==b.size() &&
           (a.empty() || std::memcmp(a.data(),b.data(),a.size())==0);
}

bool layout_valid(const IDResult& R,std::size_t nA,bool mixed,
                  const BinaryStaticIDOptions& o) {
    const std::size_t n=R.p.n();
    if (n<2 || nA==0 || nA>=n || R.f.g.n<=0 || !(R.f.g.L>0.0) ||
        o.reclose_passes<3 || !(finite_number(o.hmax_A) && o.hmax_A>0.0) ||
        !(finite_number(o.hmax_B) && o.hmax_B>0.0) ||
        !(finite_number(o.source_closure_tolerance) &&
          o.source_closure_tolerance>0.0) ||
        !(finite_number(o.particle_change_tolerance) &&
          o.particle_change_tolerance>0.0) ||
        !(finite_number(o.canonical_force_torque_tolerance) &&
          o.canonical_force_torque_tolerance>0.0) ||
        !(finite_number(o.orbital_tangential_tolerance) &&
          o.orbital_tangential_tolerance>0.0)) return false;
    const Particles& g=R.p.geom;
    const auto nd=[n](const std::vector<double>& v){ return v.size()==n; };
    if (!nd(g.x)||!nd(g.y)||!nd(g.z)||!nd(g.m)||!nd(g.h)||
        !nd(g.rho)||!nd(g.u)||!nd(g.Pp)||!nd(R.p.D)||!nd(R.p.Sx)||
        !nd(R.p.Sy)||!nd(R.p.Sz)||!nd(R.p.tau)||!nd(R.p.Omega)||
        !nd(R.p.Wlor)||!nd(R.p.psi)||!nd(R.p.alpha)) return false;
    for (std::size_t a=0;a<n;++a) {
        if (!(finite_number(g.x[a])&&finite_number(g.y[a])&&
              finite_number(g.z[a])&&finite_number(g.m[a])&&g.m[a]>0.0&&
              finite_number(g.h[a])&&g.h[a]>0.0)) return false;
    }
    if (mixed) {
        if (R.p.species.size()!=n) return false;
        for (unsigned char s:R.p.species) if (s>1) return false;
    }
    return true;
}

bool complete_deposit_support(const IDResult& R,const IDParams& idp,
                              const BinaryStaticIDOptions& /*o*/,
                              std::size_t /*nA*/) {
    const Grid& g=R.f.g;
    const double hg=g.h();
    const double margin=256.0*std::numeric_limits<double>::epsilon()*
        std::max({1.0,g.L,std::fabs(g.cx),std::fabs(g.cy),std::fabs(g.cz)});
    for (std::size_t a=0;a<R.p.n();++a) {
        const double hd=std::max(R.p.geom.h[a],idp.hfac*hg);
        const double support=2.0*hd;
        if (!(finite_number(hd)&&hd>0.0&&
              std::fabs(R.p.geom.x[a]-g.cx)+support<=g.L-margin&&
              std::fabs(R.p.geom.y[a]-g.cy)+support<=g.L-margin&&
              std::fabs(R.p.geom.z[a]-g.cz)+support<=g.L-margin))
            return false;
    }
    return true;
}

StaticRecloseStats reclose(IDResult& trial,bool mixed,
                           const HybridEOS& eosA,const HybridEOS& eosB,
                           const IDParams& idp,const BinaryStaticIDOptions& o,
                           std::size_t nA) {
    const double hmax=std::max(o.hmax_A,o.hmax_B);
    if (mixed)
        return reclose_static_state_mixed(trial,eosA,eosB,idp,hmax,
                                          o.reclose_passes,nA,
                                          o.hmax_A,o.hmax_B);
    return reclose_static_state(trial,eosA,idp,hmax,o.reclose_passes,nA,
                                o.hmax_A,o.hmax_B);
}

StaticRecloseStats reclose_cached(IDResult& trial,bool mixed,
                                  const HybridEOS& eosA,
                                  const HybridEOS& eosB,
                                  const IDParams& idp,
                                  const BinaryStaticIDOptions& o,
                                  std::size_t nA) {
    const double hmax=std::max(o.hmax_A,o.hmax_B);
    if (mixed)
        return reclose_static_material_on_cached_metric_mixed(
            trial,eosA,eosB,idp,hmax,nA,o.hmax_A,o.hmax_B);
    return reclose_static_material_on_cached_metric(
        trial,eosA,idp,hmax,nA,o.hmax_A,o.hmax_B);
}

bool reclose_ok(const StaticRecloseStats& s,int passes,double source_tol,
                double particle_tol) {
    return s.passes==passes && s.metric_solves==passes &&
           s.recover_failures==0 && s.metric_solvers_converged && s.finite &&
           s.source_closure_rel<=source_tol &&
           s.particle_metric_change_rel<=particle_tol &&
           s.density_change_rel<=particle_tol;
}

BinaryStaticIDResult run(IDResult& R,std::size_t nA,
                         const HybridEOS& eosA,const HybridEOS& eosB,
                         bool mixed,const IDParams& idp,
                         const BinaryStaticIDOptions& o) {
    BinaryStaticIDResult out;
    out.mixed_eos=mixed;
    const IDResult original=R;
    if (!layout_valid(R,nA,mixed,o)) {
        out.stop_reason="invalid_input";
        return out;
    }
    out.input_valid=true;

    // A reference missing-support factor is a one-free-surface quadrature.
    // It cannot be carried into a union/contact state without double counting
    // newly supplied neighbours.  Refuse; never silently strip or fade it.
    out.multiple_body_surface_admissible=surface_support_admissible(
        R.p.surface_support,SurfaceSupportUse::MultipleBodyOrContact);
    if (!out.multiple_body_surface_admissible) {
        out.stop_reason="isolated_surface_support_inadmissible_for_binary";
        return out;
    }

    BinaryRelaxParticles bp;
    bp.x=R.p.geom.x; bp.y=R.p.geom.y; bp.z=R.p.geom.z;
    bp.m=R.p.geom.m; bp.support=R.p.geom.h; bp.nA=nA;

    // Use the exact same material warm start for each candidate.  Scheduled
    // fresh calls perform a complete common-metric fixed point and update the
    // private cache; intervening calls rebuild density/material and resample
    // that immutable common grid.  Only consecutive fresh calls may commit.
    const IDResult seed=R;
    MetricGrid cached_metric;
    bool cached_metric_valid=false;
    BinaryRelaxEvaluator evaluator=[&](const BinaryRelaxParticles& q,
                                       bool fresh_requested,
                                       BinaryRelaxEvaluation& e)->bool {
        IDResult trial=seed;
        trial.p.geom.x=q.x; trial.p.geom.y=q.y; trial.p.geom.z=q.z;
        for (std::size_t a=0;a<q.size();++a) {
            trial.p.geom.rb[a]=std::sqrt(q.x[a]*q.x[a]+q.y[a]*q.y[a]+
                                         q.z[a]*q.z[a]);
        }
        if (!complete_deposit_support(trial,idp,o,nA)) {
            e.finite=false; e.domain_valid=false;
            e.failure="incomplete_particle_deposit_support";
            return false;
        }
        if (cached_metric_valid) trial.f=cached_metric;
        StaticRecloseStats rs;
        if (fresh_requested || !cached_metric_valid) {
            rs=reclose(trial,mixed,eosA,eosB,idp,o,nA);
        } else {
            rs=reclose_cached(trial,mixed,eosA,eosB,idp,o,nA);
            ++out.evaluator_cached_material_calls;
        }
        ++out.evaluator_reclose_calls;
        out.evaluator_metric_solves+=rs.metric_solves;
        out.evaluator_recover_failures+=rs.recover_failures;
        if (!complete_deposit_support(trial,idp,o,nA)) {
            e.finite=false; e.domain_valid=false;
            e.failure="updated_incomplete_particle_deposit_support";
            return false;
        }
        if (fresh_requested || !cached_metric_valid) {
            out.evaluator_last_fresh_source_closure_rel=
                rs.source_closure_rel;
            out.evaluator_last_fresh_particle_metric_change_rel=
                rs.particle_metric_change_rel;
            out.evaluator_last_fresh_density_change_rel=
                rs.density_change_rel;
            out.evaluator_max_fresh_source_closure_rel=std::max(
                out.evaluator_max_fresh_source_closure_rel,
                rs.source_closure_rel);
            if (!reclose_ok(rs,o.reclose_passes,
                            o.source_closure_tolerance,
                            o.particle_change_tolerance)) {
                e.finite=false; e.domain_valid=false;
                e.failure="common_metric_reclose_failed_source_closure";
                return false;
            }
            cached_metric=trial.f;
            cached_metric_valid=true;
        } else if (!(rs.passes==1 && rs.metric_solves==0 &&
                     rs.recover_failures==0 && rs.finite)) {
            e.finite=false; e.domain_valid=false;
            e.failure="cached_metric_material_reclose_failed";
            return false;
        }

        std::vector<double> fpx,fpy,fpz,fmx,fmy,fmz;
        static_forces(trial.p,idp.flavor,fpx,fpy,fpz,fmx,fmy,fmz,nullptr);
        const std::size_t n=q.size();
        e.ax.resize(n); e.ay.resize(n); e.az.resize(n); e.scale.resize(n);
        for (std::size_t a=0;a<n;++a) {
            const HybridEOS& eos=(mixed && trial.p.species[a]==1)?eosB:eosA;
            const double rho=trial.p.geom.rho[a];
            const double u=trial.p.geom.u[a];
            const double h=eos.cohesive()?eos.h(rho,u)
                :1.0+u+trial.p.geom.Pp[a]/rho;
            const double cs2=eos.cs2(rho,u);
            const double v0[3]={0.0,0.0,0.0};
            const double fp[3]={fpx[a],fpy[a],fpz[a]};
            const double fm[3]={fmx[a],fmy[a],fmz[a]};
            const double ft[3]={fp[0]+fm[0],fp[1]+fm[1],fp[2]+fm[2]};
            double ap[3],am[3],at[3];
            if (!(finite_number(rho)&&rho>0.0&&finite_number(h)&&h>0.0&&
                  valid_relativistic_cs2(cs2)&&
                  canonical_force_to_coordinate_acceleration(
                      trial.p.psi[a],trial.p.alpha[a],h,cs2,v0,fp,ap)&&
                  canonical_force_to_coordinate_acceleration(
                      trial.p.psi[a],trial.p.alpha[a],h,cs2,v0,fm,am)&&
                  canonical_force_to_coordinate_acceleration(
                      trial.p.psi[a],trial.p.alpha[a],h,cs2,v0,ft,at))) {
                e.finite=false; e.domain_valid=false;
                e.failure="canonical_force_conversion_failed";
                return false;
            }
            e.ax[a]=at[0]; e.ay[a]=at[1]; e.az[a]=at[2];
            const double np=std::sqrt(ap[0]*ap[0]+ap[1]*ap[1]+ap[2]*ap[2]);
            const double nm=std::sqrt(am[0]*am[0]+am[1]*am[1]+am[2]*am[2]);
            e.scale[a]=std::max({np,nm,1.0e-300});
            if (!(finite_number(e.ax[a])&&finite_number(e.ay[a])&&
                  finite_number(e.az[a])&&finite_number(e.scale[a])&&
                  e.scale[a]>0.0)) {
                e.finite=false; e.failure="nonfinite_static_acceleration";
                return false;
            }
        }
        e.finite=true; e.domain_valid=true;
        return true;
    };

    BinaryRelaxOptions ro=o.relax;
    out.common_metric_sampled_every_evaluation=true;
    out.cached_common_metric_between_refreshes=ro.fresh_metric_every>1;
    out.full_metric_solve_every_evaluation=ro.fresh_metric_every==1;
    out.fresh_metric_final_gate=true;
    out.relaxation=relax_binary_common_metric(bp,evaluator,ro);
    if (!out.relaxation.committed) {
        R=original;
        out.stop_reason=out.relaxation.stop_reason;
        return out;
    }

    IDResult accepted=seed;
    accepted.p.geom.x=bp.x; accepted.p.geom.y=bp.y; accepted.p.geom.z=bp.z;
    for (std::size_t a=0;a<bp.size();++a)
        accepted.p.geom.rb[a]=std::sqrt(bp.x[a]*bp.x[a]+bp.y[a]*bp.y[a]+
                                        bp.z[a]*bp.z[a]);
    const StaticRecloseStats final_rs=reclose(
        accepted,mixed,eosA,eosB,idp,o,nA);
    out.final_source_closure_rel=final_rs.source_closure_rel;
    out.final_particle_metric_change_rel=
        final_rs.particle_metric_change_rel;
    out.final_density_change_rel=final_rs.density_change_rel;
    out.final_reclose_valid=complete_deposit_support(accepted,idp,o,nA) &&
        reclose_ok(
        final_rs,o.reclose_passes,o.source_closure_tolerance,
        o.particle_change_tolerance);
    if (!out.final_reclose_valid) {
        R=original;
        out.stop_reason="final_common_metric_reclose_failed";
        return out;
    }
    out.mass_bit_identity=vector_bit_identity(accepted.p.geom.m,
                                              original.p.geom.m);
    out.species_bit_identity=vector_bit_identity(accepted.p.species,
                                                 original.p.species);
    if (!(out.mass_bit_identity&&out.species_bit_identity)) {
        R=original;
        out.stop_reason="immutable_particle_data_changed";
        return out;
    }

    // Measure the literal canonical static force ledger at the accepted
    // fresh-metric state.  Do not alter it.  This separates "breathing defect
    // reduced" from "post-boost vector-sector/J certified", which this
    // scalar zero-velocity adapter does not claim.
    {
        std::vector<double> fpx,fpy,fpz,fmx,fmy,fmz;
        static_forces(accepted.p,idp.flavor,fpx,fpy,fpz,fmx,fmy,fmz,nullptr);
        const std::size_t n=accepted.p.n();
        long double mt[2]={0.0L,0.0L},cx[2]={0.0L,0.0L},
                    cy[2]={0.0L,0.0L},cz[2]={0.0L,0.0L};
        for (std::size_t a=0;a<n;++a) {
            const int g=a<nA?0:1; const long double m=accepted.p.geom.m[a];
            mt[g]+=m; cx[g]+=m*accepted.p.geom.x[a];
            cy[g]+=m*accepted.p.geom.y[a]; cz[g]+=m*accepted.p.geom.z[a];
        }
        for (int g=0;g<2;++g) { cx[g]/=mt[g]; cy[g]/=mt[g]; cz[g]/=mt[g]; }
        const long double mtot=mt[0]+mt[1];
        const long double cxt=(mt[0]*cx[0]+mt[1]*cx[1])/mtot;
        const long double cyt=(mt[0]*cy[0]+mt[1]*cy[1])/mtot;
        const long double czt=(mt[0]*cz[0]+mt[1]*cz[1])/mtot;
        long double F[2][3]={{0,0,0},{0,0,0}};
        long double Agroup[2][3]={{0,0,0},{0,0,0}};
        long double J[3]={0,0,0},spin[2][3]={{0,0,0},{0,0,0}};
        long double fs=0.0L,js=0.0L,ss[2]={0.0L,0.0L};
        std::vector<double> ax(n),ay(n),az(n),ascale(n);
        bool coordinate_force_valid=true;
        for (std::size_t a=0;a<n;++a) {
            const int g=a<nA?0:1; const long double m=accepted.p.geom.m[a];
            const HybridEOS& eos=(mixed && accepted.p.species[a]==1)?eosB:eosA;
            const double rho=accepted.p.geom.rho[a],u=accepted.p.geom.u[a];
            const double h=eos.cohesive()?eos.h(rho,u)
                :1.0+u+accepted.p.geom.Pp[a]/rho;
            const double cs2=eos.cs2(rho,u),v0[3]={0.0,0.0,0.0};
            const double fp[3]={fpx[a],fpy[a],fpz[a]};
            const double fm[3]={fmx[a],fmy[a],fmz[a]};
            const double ft[3]={fp[0]+fm[0],fp[1]+fm[1],fp[2]+fm[2]};
            double ap[3],am[3],at[3];
            coordinate_force_valid=coordinate_force_valid &&
                valid_relativistic_cs2(cs2) &&
                canonical_force_to_coordinate_acceleration(
                    accepted.p.psi[a],accepted.p.alpha[a],h,cs2,v0,fp,ap) &&
                canonical_force_to_coordinate_acceleration(
                    accepted.p.psi[a],accepted.p.alpha[a],h,cs2,v0,fm,am) &&
                canonical_force_to_coordinate_acceleration(
                    accepted.p.psi[a],accepted.p.alpha[a],h,cs2,v0,ft,at);
            if (coordinate_force_valid) {
                ax[a]=at[0]; ay[a]=at[1]; az[a]=at[2];
                const double np=std::sqrt(ap[0]*ap[0]+ap[1]*ap[1]+ap[2]*ap[2]);
                const double nm=std::sqrt(am[0]*am[0]+am[1]*am[1]+am[2]*am[2]);
                ascale[a]=std::max({np,nm,1.0e-300});
                Agroup[g][0]+=m*at[0]; Agroup[g][1]+=m*at[1];
                Agroup[g][2]+=m*at[2];
            }
            const long double fx=m*(fpx[a]+fmx[a]);
            const long double fy=m*(fpy[a]+fmy[a]);
            const long double fz=m*(fpz[a]+fmz[a]);
            const long double x=accepted.p.geom.x[a],y=accepted.p.geom.y[a],
                              z=accepted.p.geom.z[a];
            const long double rx=x-cx[g],ry=y-cy[g],rz=z-cz[g];
            const long double rxt=x-cxt,ryt=y-cyt,rzt=z-czt;
            F[g][0]+=fx; F[g][1]+=fy; F[g][2]+=fz;
            // The acceptance torque is about the total baryon centroid.
            // Unlike an origin torque, it is invariant under a translation
            // even when the diagnostic matter-only net force is nonzero.
            J[0]+=ryt*fz-rzt*fy; J[1]+=rzt*fx-rxt*fz;
            J[2]+=rxt*fy-ryt*fx;
            spin[g][0]+=ry*fz-rz*fy; spin[g][1]+=rz*fx-rx*fz;
            spin[g][2]+=rx*fy-ry*fx;
            const long double fn=std::sqrt(fx*fx+fy*fy+fz*fz);
            const long double rn=std::sqrt(rxt*rxt+ryt*ryt+rzt*rzt);
            const long double sr=std::sqrt(rx*rx+ry*ry+rz*rz);
            fs+=fn; js+=rn*fn; ss[g]+=sr*fn;
        }
        auto n3=[](const long double v[3]) {
            return std::sqrt((double)(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]));
        };
        const long double Ft[3]={F[0][0]+F[1][0],F[0][1]+F[1][1],
                                 F[0][2]+F[1][2]};
        out.final_net_canonical_force_rel=n3(Ft)/std::max((double)fs,1e-300);
        out.final_total_canonical_torque_rel=n3(J)/std::max((double)js,1e-300);
        out.final_spin_torque_A_rel=n3(spin[0])/
            std::max((double)ss[0],1e-300);
        out.final_spin_torque_B_rel=n3(spin[1])/
            std::max((double)ss[1],1e-300);
        if (coordinate_force_valid) {
            for (int g=0;g<2;++g)
                for (int k=0;k<3;++k) Agroup[g][k]/=mt[g];
            long double rnum=0.0L,rden=0.0L,ms=0.0L;
            for (std::size_t a=0;a<n;++a) {
                const int g=a<nA?0:1; const long double m=accepted.p.geom.m[a];
                const long double dx=ax[a]-Agroup[g][0];
                const long double dy=ay[a]-Agroup[g][1];
                const long double dz=az[a]-Agroup[g][2];
                rnum+=m*(dx*dx+dy*dy+dz*dz);
                rden+=m*(long double)ascale[a]*(long double)ascale[a];
                ms+=m;
            }
            out.final_force_residual_rel=
                std::sqrt((double)(rnum/std::max(rden,1.0e-600L)));
            out.final_force_residual_abs=
                std::sqrt((double)(rnum/std::max(ms,1.0e-600L)));
            const double rx=(double)(cx[1]-cx[0]);
            const double ry=(double)(cy[1]-cy[0]);
            const double rz=(double)(cz[1]-cz[0]);
            const double arx=(double)(Agroup[1][0]-Agroup[0][0]);
            const double ary=(double)(Agroup[1][1]-Agroup[0][1]);
            const double arz=(double)(Agroup[1][2]-Agroup[0][2]);
            const double r2=rx*rx+ry*ry+rz*rz;
            if (r2>0.0) {
                out.final_orbital_omega2=-(arx*rx+ary*ry+arz*rz)/r2;
                const double tx=arx+out.final_orbital_omega2*rx;
                const double ty=ary+out.final_orbital_omega2*ry;
                const double tz=arz+out.final_orbital_omega2*rz;
                const double an=std::sqrt(arx*arx+ary*ary+arz*arz);
                out.final_orbital_tangential_rel=
                    std::sqrt(tx*tx+ty*ty+tz*tz)/std::max(an,1.0e-300);
            } else coordinate_force_valid=false;
        } else {
            out.final_force_residual_rel=
                std::numeric_limits<double>::infinity();
            out.final_force_residual_abs=
                std::numeric_limits<double>::infinity();
        }
    }
    out.raw_canonical_ledger_gate=
        finite_number(out.final_net_canonical_force_rel) &&
        finite_number(out.final_total_canonical_torque_rel) &&
        finite_number(out.final_spin_torque_A_rel) &&
        finite_number(out.final_spin_torque_B_rel) &&
        finite_number(out.final_force_residual_rel) &&
        finite_number(out.final_force_residual_abs) &&
        finite_number(out.final_orbital_tangential_rel) &&
        finite_number(out.final_orbital_omega2) &&
        // Matter-only canonical force excludes the elliptic field/ADM
        // momentum and is therefore a diagnostic, not a zero-total gate.
        out.final_total_canonical_torque_rel<=
            o.canonical_force_torque_tolerance &&
        out.final_spin_torque_A_rel<=o.canonical_force_torque_tolerance &&
        out.final_spin_torque_B_rel<=o.canonical_force_torque_tolerance &&
        out.final_force_residual_rel<=o.relax.residual_tol &&
        out.final_force_residual_abs<=o.relax.absolute_acceleration_tol &&
        out.final_orbital_tangential_rel<=o.orbital_tangential_tolerance &&
        out.final_orbital_omega2>0.0;
    if (!out.raw_canonical_ledger_gate) {
        R=original;
        out.stop_reason="raw_canonical_force_torque_gate_failed";
        return out;
    }
    R=std::move(accepted);
    out.committed=true; out.finite=true; out.stop_reason="converged";
    return out;
}

} // namespace

BinaryStaticIDResult relax_binary_static_id(
    IDResult& R,std::size_t nA,const HybridEOS& eos,
    const IDParams& id_options,const BinaryStaticIDOptions& options) {
    return run(R,nA,eos,eos,false,id_options,options);
}

BinaryStaticIDResult relax_binary_static_id_mixed(
    IDResult& R,std::size_t nA,const HybridEOS& eosA,const HybridEOS& eosB,
    const IDParams& id_options,const BinaryStaticIDOptions& options) {
    return run(R,nA,eosA,eosB,true,id_options,options);
}

} // namespace xcfc
