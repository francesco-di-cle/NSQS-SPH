#include "xcfc_binary_id.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

using namespace xcfc;

#define CHECK(c, ...) do { if (!(c)) {                                      \
    std::fprintf(stderr,"CHECK FAILED %s:%d: ",__FILE__,__LINE__);          \
    std::fprintf(stderr,__VA_ARGS__); std::fprintf(stderr,"\n");           \
    std::exit(1);                                                            \
} } while (0)

static std::vector<double> join(const std::vector<double>& a,
                                const std::vector<double>& b) {
    std::vector<double> q; q.reserve(a.size()+b.size());
    q.insert(q.end(),a.begin(),a.end()); q.insert(q.end(),b.begin(),b.end());
    return q;
}

static IDResult make_union(const IDResult& A,const IDResult& B,double sep,
                           int ngrid,double L) {
    const std::size_t nA=A.p.n(),nB=B.p.n(),n=nA+nB;
    IDResult R;
    R.p.geom.x.resize(n);
    for (std::size_t a=0;a<nA;++a) R.p.geom.x[a]=A.p.geom.x[a]-0.5*sep;
    for (std::size_t b=0;b<nB;++b) R.p.geom.x[nA+b]=B.p.geom.x[b]+0.5*sep;
    R.p.geom.y=join(A.p.geom.y,B.p.geom.y);
    R.p.geom.z=join(A.p.geom.z,B.p.geom.z);
    R.p.geom.m=join(A.p.geom.m,B.p.geom.m);
    R.p.geom.h=join(A.p.geom.h,B.p.geom.h);
    R.p.geom.rho=join(A.p.geom.rho,B.p.geom.rho);
    R.p.geom.u=join(A.p.geom.u,B.p.geom.u);
    R.p.geom.Pp=join(A.p.geom.Pp,B.p.geom.Pp);
    R.p.geom.rb.resize(n);
    for (std::size_t a=0;a<n;++a)
        R.p.geom.rb[a]=std::sqrt(R.p.geom.x[a]*R.p.geom.x[a]+
                                 R.p.geom.y[a]*R.p.geom.y[a]+
                                 R.p.geom.z[a]*R.p.geom.z[a]);
    R.p.D=join(A.p.D,B.p.D); R.p.Sx=join(A.p.Sx,B.p.Sx);
    R.p.Sy=join(A.p.Sy,B.p.Sy); R.p.Sz=join(A.p.Sz,B.p.Sz);
    R.p.tau=join(A.p.tau,B.p.tau); R.p.Omega=join(A.p.Omega,B.p.Omega);
    R.p.Wlor=join(A.p.Wlor,B.p.Wlor); R.p.psi=join(A.p.psi,B.p.psi);
    R.p.alpha=join(A.p.alpha,B.p.alpha);
    R.p.gpsix=join(A.p.gpsix,B.p.gpsix);
    R.p.gpsiy=join(A.p.gpsiy,B.p.gpsiy);
    R.p.gpsiz=join(A.p.gpsiz,B.p.gpsiz);
    R.p.galx=join(A.p.galx,B.p.galx);
    R.p.galy=join(A.p.galy,B.p.galy);
    R.p.galz=join(A.p.galz,B.p.galz);
    R.f.g.n=ngrid; R.f.g.L=L; R.f.g.cx=R.f.g.cy=R.f.g.cz=0.0;
    const std::size_t nc=R.f.g.ncell();
    R.f.psi.assign(nc,1.0); R.f.alphapsi.assign(nc,1.0);
    R.f.alpha.assign(nc,1.0); R.f.Estar.assign(nc,0.0);
    R.f.Sstar.assign(nc,0.0); R.st=A.st; R.st.N=n;
    return R;
}

static bool bits(const std::vector<double>& a,const std::vector<double>& b) {
    return a.size()==b.size() &&
        (a.empty() || std::memcmp(a.data(),b.data(),a.size()*sizeof(double))==0);
}

int main() {
    const HybridEOS eos=make_strange_bag(135.0,0.7,100.0,80.0);
    TOVStar sA,sB;
    tov_build(sA,eos,0.00070086539229175719,1.0e-9,3000);
    tov_build(sB,eos,0.00074073144136108169,1.0e-9,3000);
    IDParams p;
    p.Ntarget=96; p.n=16; p.Lfac=2.0; p.nngb=24.0;
    p.hmax_over_Rbar=0.5; p.max_iters=8;
    p.mg_tol=1.0e-7; p.outer_tol=1.0e-7; p.tol=1.0e-8;
    p.finite_surface_support=false;
    IDResult A=build_static_id(sA,p),B=build_static_id(sB,p);
    CHECK(A.p.n()>20 && B.p.n()>20,"tiny ID realization failed");
    IDResult R=make_union(A,B,19.0,16,32.0);
    const std::size_t nA=A.p.n();

    BinaryStaticIDOptions o;
    o.reclose_passes=8;
    o.hmax_A=p.hmax_over_Rbar*sA.Rbar;
    o.hmax_B=p.hmax_over_Rbar*sB.Rbar;
    o.relax.max_iterations=2; o.relax.required_fresh_passes=2;
    // This arm is an adapter/transaction smoke, not a force-balance claim.
    o.relax.residual_tol=1.0e100;
    o.relax.absolute_acceleration_tol=1.0e100;
    const std::vector<double> m0=R.p.geom.m;
    const BinaryStaticIDResult ok=relax_binary_static_id(R,nA,eos,p,o);
    CHECK(ok.committed && ok.final_reclose_valid && ok.mass_bit_identity &&
          ok.species_bit_identity &&
          ok.common_metric_sampled_every_evaluation &&
          ok.fresh_metric_final_gate && ok.raw_canonical_ledger_gate &&
          ok.relaxation.evaluations==2 && bits(m0,R.p.geom.m),
          "homogeneous common-grid adapter failed: %s source=%.17g psi=%.17g rho=%.17g",
          ok.stop_reason.c_str(),ok.evaluator_last_fresh_source_closure_rel,
          ok.evaluator_last_fresh_particle_metric_change_rel,
          ok.evaluator_last_fresh_density_change_rel);
    CHECK(std::isfinite(ok.relaxation.initial.residual_rel) &&
          std::isfinite(ok.relaxation.initial.residual_abs),
          "raw common-grid residual was not finite");

    // A deliberately modest tiny-N force-reduction arm.  The tolerances are
    // loose because this 210-particle/n=16 fixture is not a physical star,
    // but unlike the adapter smoke above it must actually reduce the raw
    // constrained acceleration before it can commit.
    IDResult reduced=make_union(A,B,19.0,16,32.0);
    const std::vector<double> reduced_x0=reduced.p.geom.x,
                              reduced_y0=reduced.p.geom.y,
                              reduced_z0=reduced.p.geom.z;
    BinaryStaticIDOptions ro=o;
    ro.relax.max_iterations=240;
    ro.relax.required_fresh_passes=2;
    ro.relax.residual_tol=0.25;
    ro.relax.absolute_acceleration_tol=0.02;
    ro.relax.dt_initial=0.02; ro.relax.dt_max=0.35;
    ro.relax.max_displacement_over_support=0.04;
    const BinaryStaticIDResult red=relax_binary_static_id(
        reduced,nA,eos,p,ro);
    CHECK(!red.committed && red.relaxation.committed &&
          red.stop_reason=="raw_canonical_force_torque_gate_failed" &&
          red.relaxation.final.residual_rel<
              0.5*red.relaxation.initial.residual_rel &&
          red.relaxation.final.residual_abs<
              0.5*red.relaxation.initial.residual_abs &&
          bits(reduced_x0,reduced.p.geom.x) &&
          bits(reduced_y0,reduced.p.geom.y) &&
          bits(reduced_z0,reduced.p.geom.z),
          "real common-grid force refusal/rollback failed: stop=%s rel %g -> %g abs %g -> %g "
          "net=%g J=%g spin=%g/%g tang=%g omega2=%g",
          red.stop_reason.c_str(),red.relaxation.initial.residual_rel,
          red.relaxation.final.residual_rel,red.relaxation.initial.residual_abs,
          red.relaxation.final.residual_abs,
          red.final_net_canonical_force_rel,
          red.final_total_canonical_torque_rel,
          red.final_spin_torque_A_rel,red.final_spin_torque_B_rel,
          red.final_orbital_tangential_rel,red.final_orbital_omega2);

    // A nonconverged physical gate must restore the entire position state.
    IDResult strict=make_union(A,B,19.0,16,32.0);
    const std::vector<double> x0=strict.p.geom.x,y0=strict.p.geom.y,
                              z0=strict.p.geom.z;
    BinaryStaticIDOptions so=o;
    so.relax.max_iterations=1; so.relax.required_fresh_passes=2;
    so.relax.residual_tol=0.0; so.relax.absolute_acceleration_tol=0.0;
    const BinaryStaticIDResult no=relax_binary_static_id(strict,nA,eos,p,so);
    CHECK(!no.committed && bits(x0,strict.p.geom.x)&&bits(y0,strict.p.geom.y)&&
          bits(z0,strict.p.geom.z),"nonconverged adapter did not roll back");

    // An isolated reference-support sidecar is never silently stripped from a
    // multiple-body state.  It is refused before the first metric evaluation.
    IDResult refused=make_union(A,B,19.0,16,32.0);
    refused.p.surface_support.mode=SurfaceSupportMode::ReferenceKernel;
    const std::vector<double> rx=refused.p.geom.x;
    const BinaryStaticIDResult bad=relax_binary_static_id(refused,nA,eos,p,o);
    CHECK(!bad.committed && !bad.multiple_body_surface_admissible &&
          bad.evaluator_reclose_calls==0 && bits(rx,refused.p.geom.x),
          "isolated surface support was admitted to a binary");

    // Mixed dispatch uses particle material tags without changing masses.
    IDResult mixed=make_union(A,B,19.0,16,32.0);
    mixed.p.species.assign(mixed.p.n(),0);
    std::fill(mixed.p.species.begin()+static_cast<std::ptrdiff_t>(nA),
              mixed.p.species.end(),static_cast<unsigned char>(1));
    const std::vector<double> mm=mixed.p.geom.m;
    const std::vector<unsigned char> spec=mixed.p.species;
    const BinaryStaticIDResult mx=relax_binary_static_id_mixed(
        mixed,nA,eos,eos,p,o);
    CHECK(mx.committed && mx.mixed_eos && bits(mm,mixed.p.geom.m) &&
          mixed.p.species==spec,"mixed common-grid adapter failed: %s",
          mx.stop_reason.c_str());

    std::printf("binary_static_id_N=%llu initial_rel=%.17g initial_abs=%.17g "
                "reduced_rel=%.17g reduced_abs=%.17g reduced_iterations=%d "
                "metric_solves=%d source=%.17g psi_change=%.17g rho_change=%.17g "
                "Jrel=%.17g spinA=%.17g spinB=%.17g tang=%.17g omega2=%.17g "
                "mixed=%d rollback=%d surface_refusal=%d\n",
                static_cast<unsigned long long>(R.p.n()),
                ok.relaxation.initial.residual_rel,
                ok.relaxation.initial.residual_abs,
                red.relaxation.final.residual_rel,
                red.relaxation.final.residual_abs,red.relaxation.iterations,
                ok.evaluator_metric_solves,
                ok.evaluator_last_fresh_source_closure_rel,
                ok.evaluator_last_fresh_particle_metric_change_rel,
                ok.evaluator_last_fresh_density_change_rel,
                ok.final_total_canonical_torque_rel,
                ok.final_spin_torque_A_rel,ok.final_spin_torque_B_rel,
                ok.final_orbital_tangential_rel,ok.final_orbital_omega2,
                mx.committed,!no.committed,
                !bad.multiple_body_surface_admissible);
    std::printf("XCFC_BINARY_ID_ADAPTER PASS scope=operator_and_transaction_smoke_"
                "not_equilibrium_or_hold_certificate\n");
    return 0;
}
