// Focused production-state-builder regression for a cohesive StrangeBag EOS.
// Include the implementation deliberately: the three cold builders are
// translation-unit-private production helpers, and this desk test must exercise
// the exact binary helper that previously rejected u_cold<0 or P_cold<0.
#include "xcfc_evolve.cpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

using namespace xcfc;

#define CHECK(c, ...) do { if (!(c)) {                                      \
    std::fprintf(stderr, "CHECK FAILED %s:%d: ", __FILE__, __LINE__);       \
    std::fprintf(stderr, __VA_ARGS__); std::fprintf(stderr, "\n");          \
    std::exit(1);                                                            \
} } while (0)

static RelParticles fixture(const HybridEOS& eos,
                            const std::vector<double>& rho,
                            size_t nA,
                            const double UA[3], const double UB[3]) {
    const size_t N=rho.size();
    RelParticles p;
    p.geom.x.resize(N); p.geom.y.resize(N); p.geom.z.resize(N);
    p.geom.rb.resize(N); p.geom.h.assign(N,0.2); p.geom.m.assign(N,1.0/N);
    p.geom.rho.resize(N); p.geom.u.resize(N); p.geom.Pp.resize(N);
    p.D.resize(N); p.Sx.assign(N,0.0); p.Sy.assign(N,0.0);
    p.Sz.assign(N,0.0); p.tau.assign(N,0.0); p.Omega.assign(N,1.0);
    p.Wlor.assign(N,1.0);
    p.psi.assign(N,1.07); p.alpha.assign(N,0.91);
    p.betax.assign(N,0.006); p.betay.assign(N,-0.004);
    p.betaz.assign(N,0.002);
    for (size_t a=0;a<N;++a) {
        p.geom.x[a]=-0.3+0.2*(double)a;
        p.geom.y[a]= 0.1-0.07*(double)a;
        p.geom.z[a]= 0.02*(double)a;
        p.geom.rb[a]=std::sqrt(p.geom.x[a]*p.geom.x[a]+
                               p.geom.y[a]*p.geom.y[a]+
                               p.geom.z[a]*p.geom.z[a]);
        p.geom.rho[a]=rho[a];
        p.geom.u[a]=eos.u_cold(rho[a]);
        p.geom.Pp[a]=eos.P_cold(rho[a]);
        const double* U=(a<nA)?UA:UB;
        const double vx=(U[0]+p.betax[a])/p.alpha[a];
        const double vy=(U[1]+p.betay[a])/p.alpha[a];
        const double vz=(U[2]+p.betaz[a])/p.alpha[a];
        const double ps2=p.psi[a]*p.psi[a], ps4=ps2*ps2, ps6=ps4*ps2;
        const double v2=ps4*(vx*vx+vy*vy+vz*vz);
        CHECK(v2<1.0,"fixture is superluminal");
        const double W=1.0/std::sqrt(1.0-v2);
        p.D[a]=ps6*rho[a]*W;
    }
    return p;
}

static void check_strange_binary() {
    const HybridEOS eos=make_strange_bag(135.0,0.7,100.0,80.0);
    const double rs=eos.surface_rho();
    const std::vector<double> rho={0.50*rs,0.80*rs,1.20*rs,2.00*rs};
    const double UA[3]={0.025,-0.018,0.006};
    const double UB[3]={-0.020,0.016,-0.004};
    RelParticles p=fixture(eos,rho,2,UA,UB);
    long long nnegP=0,nnegu=0;
    for (double r:rho) {
        if (eos.P_cold(r)<0.0) ++nnegP;
        if (eos.u_cold(r)<0.0) ++nnegu;
    }
    CHECK(nnegP>0 && nnegu>0,
          "fixture did not exercise negative cold pressure and energy");
    {
        const double uneg=eos.u_cold(rho[0]);
        const double next=std::nextafter(uneg,
            -std::numeric_limits<double>::infinity());
        unsigned long long d=99;
        CHECK(uneg<0.0 && verified_cold_signed_ulp_distance(uneg,next,d) &&
              d==1,"signed cohesive ULP ordering failed (d=%llu)",d);
        CHECK(!verified_cold_positive_ulp_distance(uneg,next,d),
              "legacy positive-only ULP receipt accepted negative values");
    }

    PrimPolicy pol; pol.rho_atm=rs*1.0e-10; pol.tol=2.0e-13;
    Work wk; wk.alloc(rho.size(),1);
    std::vector<double> sx,sy,sz,eps;
    const char* why=nullptr;
    CHECK(init_binary_w_cold_state(p,eos,pol,wk,2,
              UA[0],UA[1],UA[2],UB[0],UB[1],UB[2],
              sx,sy,sz,eps,&why),"StrangeBag binary init refused: %s",
              why?why:"(none)");

    for (size_t a=0;a<rho.size();++a) {
        const double h=eos.h(wk.rho[a],wk.u[a]);
        CHECK(std::isfinite(h) && h>0.0,"non-positive enthalpy at %zu",a);
        CHECK(wk.u[a]>=eos.u_floor(wk.rho[a]),"u below EOS floor at %zu",a);
        CHECK(wk.Pp[a]>=eos.P_min,"P below EOS bound at %zu",a);
        const bool inA=a<2; const double* U=inA?UA:UB;
        const double vx=(U[0]+p.betax[a])/p.alpha[a];
        const double ps2=p.psi[a]*p.psi[a],ps4=ps2*ps2;
        const double sxwant=h*wk.W[a]*ps4*vx;
        CHECK(sx[a]==sxwant,"binary builder did not use EOS enthalpy at %zu",a);
    }

    PrimStats st; st.reset(); long long it=0;
    CHECK(recover_all(eos,pol,p,wk,sx,sy,sz,eps,st,&it,nullptr,true).ok,
          "cohesive cold batch recovery was rejected");
    const long long repairs=st.n_atmosphere+st.n_S_rescaled+
        st.n_tau_floored+st.n_u_clamped+st.n_no_converge+st.n_nonfinite+
        st.n_no_bracket+st.n_rho_domain;
    CHECK(repairs==0,"cohesive cold round trip repaired/refused %lld states",
          repairs);
    const ConstantWStateReport q=measure_binary_w_state(
        p,eos,wk,2,UA[0],UA[1],UA[2],UB[0],UB[1],UB[2],
        sx,sy,sz,eps,pol.W_max);
    CHECK(q.identity_rel<3.0e-10,"cohesive binary identity %.3e",q.identity_rel);

    HybridEOS bad=eos;
    const double Pprobe=eos.P_cold(rho[0]);
    CHECK(Pprobe<0.0,"bad-bound probe is not below the surface");
    bad.P_min=0.5*Pprobe; // still cohesive, but deliberately not a lower bound
    RelParticles pb=fixture(bad,rho,2,UA,UB);
    Work wb; wb.alloc(rho.size(),1);
    why=nullptr;
    CHECK(!init_binary_w_cold_state(pb,bad,pol,wb,2,
              UA[0],UA[1],UA[2],UB[0],UB[1],UB[2],
              sx,sy,sz,eps,&why),"invalid P_min declaration was accepted");
    CHECK(why && std::strcmp(why,
              "binary_cold_state_outside_cohesive_eos")==0,
          "wrong fail-closed reason: %s",why?why:"(none)");

    std::printf("cohesive_binary negP=%lld negu=%lld identity=%.17g "
                "roundtrip_iters=%lld fail_closed=%s\n",
                nnegP,nnegu,q.identity_rel,it,why);
}

static void check_legacy_arithmetic() {
    const HybridEOS eos=make_poly(100.0,2.0,1.75);
    const std::vector<double> rho={1.0e-4,1.3e-4,1.7e-4,2.1e-4};
    const double UA[3]={0.025,-0.018,0.006};
    const double UB[3]={-0.020,0.016,-0.004};
    RelParticles p=fixture(eos,rho,2,UA,UB);
    PrimPolicy pol; pol.rho_atm=1.0e-13;
    Work wk; wk.alloc(rho.size(),1);
    std::vector<double> sx,sy,sz,eps;
    const char* why=nullptr;
    CHECK(init_binary_w_cold_state(p,eos,pol,wk,2,
              UA[0],UA[1],UA[2],UB[0],UB[1],UB[2],
              sx,sy,sz,eps,&why),"legacy binary init refused: %s",
              why?why:"(none)");
    for (size_t a=0;a<rho.size();++a) {
        const double* U=(a<2)?UA:UB;
        const double vx=(U[0]+p.betax[a])/p.alpha[a];
        const double vy=(U[1]+p.betay[a])/p.alpha[a];
        const double vz=(U[2]+p.betaz[a])/p.alpha[a];
        const double ps2=p.psi[a]*p.psi[a],ps4=ps2*ps2,ps6=ps4*ps2;
        const double v2=ps4*(vx*vx+vy*vy+vz*vz);
        const double W=1.0/std::sqrt(1.0-v2);
        const double r=p.D[a]/(ps6*W);
        const double u=eos.u_cold(r),P=eos.P_cold(r);
        const double h=1.0+u+P/r;
        const double x=h*W*ps4*vx,y=h*W*ps4*vy,z=h*W*ps4*vz;
        const double bs=p.betax[a]*x+p.betay[a]*y+p.betaz[a]*z;
        const double B=h*W-P/(r*W);
        CHECK(sx[a]==x && sy[a]==y && sz[a]==z,
              "legacy momentum arithmetic changed at %zu",a);
        CHECK(eps[a]==p.alpha[a]*B-bs && p.tau[a]==p.D[a]*(B-1.0),
              "legacy energy arithmetic changed at %zu",a);
    }
    std::printf("legacy_binary arithmetic=BITWISE_IDENTICAL particles=%zu\n",
                rho.size());
}

static bool vector_bits(const std::vector<double>& a,
                        const std::vector<double>& b) {
    return a.size()==b.size() &&
           (a.empty() || std::memcmp(a.data(),b.data(),
                                     a.size()*sizeof(double))==0);
}

static void check_recovery_batch_transaction() {
    const HybridEOS eos=make_poly(100.0,2.0,1.75);
    const std::vector<double> rho={2.0e-4,1.0e-4};
    const double U0[3]={0.0,0.0,0.0};
    RelParticles p=fixture(eos,rho,1,U0,U0);
    PrimPolicy pol; pol.rho_atm=1.0e-13; pol.rho_valid_refuse=true;
    Work wk; wk.alloc(rho.size(),1);
    std::vector<double> sx,sy,sz,eps;
    const char* why=nullptr;
    CHECK(init_binary_w_cold_state(p,eos,pol,wk,1,
              0.0,0.0,0.0,0.0,0.0,0.0,sx,sy,sz,eps,&why),
          "transaction fixture init refused: %s",why?why:"(none)");

    // Particle 0 requests an admissible energy-floor repair.  Particle 1 is
    // an exact cold state but will be refused by the deliberately raised EOS
    // density-domain edge.  The former implementation committed particle 0
    // before discovering particle 1; the batch must now remain bit-identical.
    eps[0]=-(p.betax[0]*sx[0]+p.betay[0]*sy[0]+p.betaz[0]*sz[0]);
    HybridEOS refusing=eos;
    refusing.rho_valid_min=1.5e-4;

    const RelParticles p0=p;
    const Work w0=wk;
    const std::vector<double> sx0=sx,sy0=sy,sz0=sz,eps0=eps;
    PrimStats stats; stats.reset(); stats.n_calls=11; stats.dE_atmosphere=4.5;
    long long iterations=23;
    double repair_ledger=7.25;
    const RecoveryBatchResult rejected=recover_all(
        refusing,pol,p,wk,sx,sy,sz,eps,stats,&iterations,&repair_ledger,true);
    CHECK(rejected.layout_ok && !rejected.ok && rejected.n_rejected==1 &&
          rejected.first_rejected==1 &&
          (rejected.reject_flags_or&PRIM_RHO_DOMAIN),
          "wrong transaction refusal: layout=%d ok=%d n=%zu first=%zu flags=%d",
          rejected.layout_ok?1:0,rejected.ok?1:0,rejected.n_rejected,
          rejected.first_rejected,rejected.reject_flags_or);
    CHECK(vector_bits(sx,sx0)&&vector_bits(sy,sy0)&&vector_bits(sz,sz0)&&
          vector_bits(eps,eps0)&&vector_bits(wk.rho,w0.rho)&&
          vector_bits(wk.u,w0.u)&&vector_bits(wk.Pp,w0.Pp)&&
          vector_bits(wk.W,w0.W)&&vector_bits(wk.uth,w0.uth)&&
          vector_bits(wk.vx,w0.vx)&&vector_bits(wk.vy,w0.vy)&&
          vector_bits(wk.vz,w0.vz)&&vector_bits(wk.wx,w0.wx)&&
          vector_bits(wk.wy,w0.wy)&&vector_bits(wk.wz,w0.wz)&&
          vector_bits(wk.cs,w0.cs)&&vector_bits(p.D,p0.D)&&
          vector_bits(p.Sx,p0.Sx)&&vector_bits(p.Sy,p0.Sy)&&
          vector_bits(p.Sz,p0.Sz)&&vector_bits(p.tau,p0.tau)&&
          vector_bits(p.Wlor,p0.Wlor)&&vector_bits(p.geom.rho,p0.geom.rho)&&
          vector_bits(p.geom.u,p0.geom.u)&&vector_bits(p.geom.Pp,p0.geom.Pp),
          "rejected recovery transaction partially committed state");
    CHECK(stats.n_calls==11 && stats.dE_atmosphere==4.5 &&
          iterations==23 && repair_ledger==7.25,
          "rejected recovery transaction committed accounting");

    pol.rho_valid_refuse=false;
    const RecoveryBatchResult accepted=recover_all(
        eos,pol,p,wk,sx,sy,sz,eps,stats,&iterations,&repair_ledger,true);
    CHECK(accepted.ok && accepted.n_rejected==0 &&
          (accepted.flags_or&PRIM_REPAIRED) && eps[0]!=eps0[0] &&
          stats.n_calls>11 && iterations>=23 && repair_ledger!=7.25,
          "accepted recovery transaction did not commit atomically");
    std::printf("recovery_transaction rejected_first=%zu accepted_calls=%lld\n",
                rejected.first_rejected,stats.n_calls);
}

static void check_sound_speed_fail_closed() {
    const double below_one=std::nextafter(1.0,0.0);
    CHECK(valid_relativistic_cs2(0.0) &&
          valid_relativistic_cs2(below_one) &&
          !valid_relativistic_cs2(1.0) &&
          !valid_relativistic_cs2(-std::numeric_limits<double>::min()) &&
          !valid_relativistic_cs2(std::numeric_limits<double>::infinity()) &&
          !valid_relativistic_cs2(
              std::numeric_limits<double>::quiet_NaN()),
          "relativistic cs2 boundary predicate is not strict");

    HybridEOS malformed=make_poly(100.0,2.0,1.75);
    malformed.K=-100.0;
    const double malformed_rho=1.0e-4;
    CHECK(std::isnan(malformed.cs2(
              malformed_rho,malformed.u_cold(malformed_rho))),
          "negative EOS cs2 was silently mapped to vacuum");

    const HybridEOS acausal=make_poly(100.0,3.0,1.75);
    const std::vector<double> rho={1.0,1.1};
    const double U0[3]={0.0,0.0,0.0};
    RelParticles p=fixture(acausal,rho,1,U0,U0);
    Work wk; wk.alloc(rho.size(),1);
    PrimPolicy pol; pol.rho_atm=1.0e-13;
    std::vector<double> sx,sy,sz,eps;
    const char* why=nullptr;
    CHECK(!init_binary_w_cold_state(p,acausal,pol,wk,1,
              0.0,0.0,0.0,0.0,0.0,0.0,sx,sy,sz,eps,&why),
          "acausal cold EOS was accepted by production state builder");
    CHECK(why && std::strcmp(why,"binary_cold_sound_speed_invalid")==0,
          "wrong acausal EOS rejection: %s",why?why:"(none)");
    std::printf("sound_speed strict_boundary=PASS producer_nan=PASS "
                "builder_fail_closed=%s\n",why);
}

static void check_metric_hierarchy_fail_closed() {
    // Force every multigrid solve to return its finite initial iterate without
    // taking a cycle.  This is the exact failure shape that used to be accepted
    // by the ordinary live-cadence call: finite fields, converged=false.
    const HybridEOS eos=make_poly(100.0,2.0,1.75);
    const std::vector<double> rho={8.0e-4,9.0e-4,1.0e-3,1.1e-3};
    const double UA[3]={0.01,0.0,0.0};
    const double UB[3]={-0.01,0.0,0.0};
    RelParticles p=fixture(eos,rho,2,UA,UB);
    const size_t N=p.n();
    p.gpsix.assign(N,0.0); p.gpsiy.assign(N,0.0);
    p.gpsiz.assign(N,0.0); p.galx.assign(N,0.0);
    p.galy.assign(N,0.0); p.galz.assign(N,0.0);
    for (int i=0;i<3;++i)
        for (int j=0;j<3;++j) p.dbeta[i][j].assign(N,0.0);

    MetricGrid F;
    F.g.n=8; F.g.L=2.0;
    const size_t NC=F.g.ncell();
    F.psi.assign(NC,1.0); F.alpha.assign(NC,1.0);
    F.alphapsi.assign(NC,1.0);

    Work wk; wk.alloc(N,1);
    wk.rho=rho;
    for (size_t a=0;a<N;++a) {
        wk.u[a]=eos.u_cold(rho[a]);
        wk.Pp[a]=eos.P_cold(rho[a]);
        wk.W[a]=p.Wlor[a];
    }
    std::vector<double> sx={0.02,-0.018,0.014,-0.012};
    std::vector<double> sy={-0.01,0.013,-0.009,0.011};
    std::vector<double> sz={0.006,-0.004,0.005,-0.003};
    std::vector<double> eps(N,1.05);

    EvoParams ep;
    ep.vector_sector=true;
    ep.consistent_grad=true;
    ep.metric_inner=1;
    ep.dt_metric_source=false;
    ep.hfac=1.0;
    ep.outer_tol=1.0e-9;
    ep.mg_tol=1.0e-12;
    SolveOptions opt;
    opt.tol=ep.mg_tol;
    opt.max_cycles=0;
    opt.bc=OuterBC::Multipole;
    PoissonSolver solver(F.g,opt);

    bool solves_ok=true;
    metric_update(ep,p,F,solver,wk,true,eps,sx,sy,sz,
                  nullptr,nullptr,nullptr,nullptr,
                  /*resample_only=*/false,nullptr,nullptr,
                  /*skip_impulsive_src=*/false,
                  nullptr,nullptr,nullptr,nullptr,nullptr,nullptr,
                  nullptr,nullptr,/*initial_beta_sync=*/false,
                  nullptr,nullptr,&solves_ok);
    CHECK(!solves_ok,
          "zero-cycle finite hierarchy was reported converged");

    EvoStats rejected;
    CHECK(!accept_live_metric_hierarchy(solves_ok,rejected) &&
          rejected.blew_up &&
          std::strcmp(rejected.stop_reason,
                      "metric_hierarchy_nonconverged")==0,
          "live hierarchy exhaustion did not fail closed: %s",
          rejected.stop_reason ? rejected.stop_reason : "(null)");
    EvoStats accepted;
    CHECK(accept_live_metric_hierarchy(true,accepted) &&
          !accepted.blew_up &&
          std::strcmp(accepted.stop_reason,"t_end")==0,
          "successful live hierarchy changed acceptance state");
    std::printf("metric_hierarchy zero_cycle_converged=%d fail_closed=%s\n",
                solves_ok?1:0,rejected.stop_reason);
}

int main() {
    check_strange_binary();
    check_legacy_arithmetic();
    check_recovery_batch_transaction();
    check_sound_speed_fail_closed();
    check_metric_hierarchy_fail_closed();
    std::printf("XCFC_COHESIVE_EVOLVE PASS\n");
    return 0;
}
