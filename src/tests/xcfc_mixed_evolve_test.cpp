// Focused two-EOS production-seam test.  Include the implementation so the
// translation-unit-private binary builders and atomic recovery views are the
// exact functions exercised by evolve(), not reimplementations.
#include "xcfc_evolve.cpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

using namespace xcfc;

#define CHECK(c, ...) do { if (!(c)) {                                      \
    std::fprintf(stderr,"CHECK FAILED %s:%d: ",__FILE__,__LINE__);          \
    std::fprintf(stderr,__VA_ARGS__); std::fprintf(stderr,"\n");           \
    std::exit(1);                                                            \
} } while (0)

namespace {

template<class T>
bool bytes_equal(const std::vector<T>& a,const std::vector<T>& b) {
    return a.size()==b.size() && (a.empty() ||
        std::memcmp(a.data(),b.data(),a.size()*sizeof(T))==0);
}

RelParticles base_particles(size_t N) {
    RelParticles p;
    p.geom.x.resize(N); p.geom.y.resize(N); p.geom.z.resize(N);
    p.geom.rb.resize(N); p.geom.h.assign(N,0.25);
    p.geom.m.assign(N,1.0/(double)N);
    p.geom.rho.resize(N); p.geom.u.resize(N); p.geom.Pp.resize(N);
    p.D.resize(N); p.Sx.assign(N,0.0); p.Sy.assign(N,0.0);
    p.Sz.assign(N,0.0); p.tau.assign(N,0.0);
    p.Omega.assign(N,1.0); p.Wlor.assign(N,1.0);
    p.psi.resize(N); p.alpha.resize(N);
    p.gpsix.assign(N,0.0); p.gpsiy.assign(N,0.0);
    p.gpsiz.assign(N,0.0); p.galx.assign(N,0.0);
    p.galy.assign(N,0.0); p.galz.assign(N,0.0);
    p.betax.resize(N); p.betay.resize(N); p.betaz.resize(N);
    for (int i=0;i<3;++i) for (int j=0;j<3;++j)
        p.dbeta[i][j].assign(N,0.0);
    for (size_t a=0;a<N;++a) {
        p.geom.x[a]=-0.45+0.3*(double)a;
        p.geom.y[a]=0.04*(double)((int)a-1);
        p.geom.z[a]=0.01*(double)a;
        p.geom.rb[a]=std::sqrt(p.geom.x[a]*p.geom.x[a]+p.geom.y[a]*p.geom.y[a]+
                               p.geom.z[a]*p.geom.z[a]);
        p.psi[a]=1.07+0.01*(double)a;
        p.alpha[a]=0.86-0.015*(double)a;
        p.betax[a]=0.004*(double)((int)a-1);
        p.betay[a]=-0.006+0.003*(double)a;
        p.betaz[a]=0.001*(double)a;
    }
    return p;
}

void set_D_constant_w(RelParticles& p,const std::vector<double>& rho,size_t nA,
                      const double A[3],const double B[3]) {
    for (size_t a=0;a<p.n();++a) {
        const double* U=a<nA?A:B;
        const double vx=(U[0]+p.betax[a])/p.alpha[a];
        const double vy=(U[1]+p.betay[a])/p.alpha[a];
        const double vz=(U[2]+p.betaz[a])/p.alpha[a];
        const double ps2=p.psi[a]*p.psi[a],ps4=ps2*ps2,ps6=ps4*ps2;
        const double v2=ps4*(vx*vx+vy*vy+vz*vz);
        CHECK(v2<1.0,"constant-w fixture acausal at %zu",a);
        p.D[a]=ps6*rho[a]/std::sqrt(1.0-v2);
    }
}

void set_D_eulerian(RelParticles& p,const std::vector<double>& rho,size_t nA,
                    const double A[3],const double B[3]) {
    for (size_t a=0;a<p.n();++a) {
        const double* v=a<nA?A:B;
        const double v2=v[0]*v[0]+v[1]*v[1]+v[2]*v[2];
        CHECK(v2<1.0,"Eulerian fixture acausal at %zu",a);
        const double ps2=p.psi[a]*p.psi[a],ps6=ps2*ps2*ps2;
        p.D[a]=ps6*rho[a]/std::sqrt(1.0-v2);
    }
}

bool work_thermo_equal(const Work& a,const Work& b) {
    return bytes_equal(a.rho,b.rho) && bytes_equal(a.u,b.u) &&
           bytes_equal(a.Pp,b.Pp) && bytes_equal(a.W,b.W) &&
           bytes_equal(a.uth,b.uth) && bytes_equal(a.vx,b.vx) &&
           bytes_equal(a.vy,b.vy) && bytes_equal(a.vz,b.vz) &&
           bytes_equal(a.wx,b.wx) && bytes_equal(a.wy,b.wy) &&
           bytes_equal(a.wz,b.wz) && bytes_equal(a.cs,b.cs);
}

void test_same_eos_binary_bit_identity() {
    const HybridEOS e=make_poly(100.0,2.0,1.75);
    const double A[3]={0.025,-0.032,0.004};
    const double B[3]={-0.021,0.029,-0.003};
    const std::vector<double> rho={9e-4,1.1e-3,1.3e-3,1.5e-3};
    RelParticles p0=base_particles(4); p0.species={0,1,1,0};
    set_D_constant_w(p0,rho,2,A,B);
    RelParticles p1=p0;
    Work w0,w1; w0.alloc(4,1); w1.alloc(4,1);
    PrimPolicy pol; pol.rho_atm=1e-12;
    std::vector<double> x0,y0,z0,q0,x1,y1,z1,q1;
    const char *why0=nullptr,*why1=nullptr;
    CHECK(init_binary_w_cold_state(
        p0,e,pol,w0,2,A[0],A[1],A[2],B[0],B[1],B[2],
        x0,y0,z0,q0,&why0),"one-EOS builder refused: %s",why0?why0:"");
    CHECK(init_binary_w_cold_state_mixed(
        p1,e,e,pol,w1,2,A[0],A[1],A[2],B[0],B[1],B[2],
        x1,y1,z1,q1,&why1),"same-EOS mixed builder refused: %s",why1?why1:"");
    CHECK(bytes_equal(x0,x1)&&bytes_equal(y0,y1)&&bytes_equal(z0,z1)&&
          bytes_equal(q0,q1)&&bytes_equal(p0.Sx,p1.Sx)&&
          bytes_equal(p0.Sy,p1.Sy)&&bytes_equal(p0.Sz,p1.Sz)&&
          bytes_equal(p0.tau,p1.tau)&&bytes_equal(p0.geom.rho,p1.geom.rho)&&
          bytes_equal(p0.geom.u,p1.geom.u)&&bytes_equal(p0.geom.Pp,p1.geom.Pp)&&
          work_thermo_equal(w0,w1),"same-EOS binary builder lost bit identity");
    const ConstantWStateReport r0=measure_binary_w_state(
        p0,e,w0,2,A[0],A[1],A[2],B[0],B[1],B[2],x0,y0,z0,q0,pol.W_max);
    const ConstantWStateReport r1=measure_binary_w_state_mixed(
        p1,e,e,w1,2,A[0],A[1],A[2],B[0],B[1],B[2],x1,y1,z1,q1,pol.W_max);
    CHECK(std::memcmp(&r0,&r1,sizeof r0)==0,
          "same-EOS fixed-point receipt changed");
}

void test_eulerian_causality() {
    const HybridEOS e=make_poly(100.0,2.0,1.75);
    RelParticles p=base_particles(2);
    p.species={0,1};
    for (size_t a=0;a<2;++a) {
        p.alpha[a]=0.329; p.psi[a]=1.488;
        p.betax[a]=p.betaz[a]=0.0;
        p.betay[a]=a==0?0.361:-0.361;
    }
    const double A[3]={0.0,-0.193,0.0};
    const double B[3]={0.0, 0.193,0.0};
    set_D_eulerian(p,{1.2e-3,1.2e-3},1,A,B);
    PrimPolicy pol; pol.rho_atm=1e-12;
    Work wbad; wbad.alloc(2,1);
    std::vector<double> sx,sy,sz,eps;
    const char* why=nullptr;
    CHECK(!init_binary_w_cold_state(
        p,e,pol,wbad,1,A[0],A[1],A[2],B[0],B[1],B[2],
        sx,sy,sz,eps,&why),"acausal ConstantW control was accepted");
    CHECK(why&&std::strcmp(why,"binary_target_superluminal")==0,
          "wrong ConstantW refusal: %s",why?why:"");

    RelParticles pe=base_particles(2); pe.species={0,1};
    for (size_t a=0;a<2;++a) {
        pe.alpha[a]=0.329; pe.psi[a]=1.488;
        pe.betax[a]=pe.betaz[a]=0.0;
        pe.betay[a]=a==0?0.361:-0.361;
    }
    set_D_eulerian(pe,{1.2e-3,1.2e-3},1,A,B);
    Work we; we.alloc(2,1); why=nullptr;
    CHECK(init_binary_eulerian_cold_state(
        pe,e,nullptr,pol,we,1,A[0],A[1],A[2],B[0],B[1],B[2],
        sx,sy,sz,eps,&why),"Eulerian target refused: %s",why?why:"");
    const ConstantWStateReport r=measure_binary_eulerian_state(
        pe,e,nullptr,we,1,A[0],A[1],A[2],B[0],B[1],B[2],
        sx,sy,sz,eps,pol.W_max);
    CHECK(r.w_abs<1e-14 && r.identity_rel<1e-12 &&
          r.vhat_max<0.194 && r.causal_margin_min>0.9,
          "Eulerian receipt invalid Rtarget %.3e Rid %.3e vhat %.3e margin %.3e",
          r.w_abs,r.identity_rel,r.vhat_max,r.causal_margin_min);

    const std::vector<double> D0=pe.D,m0=pe.geom.m;
    const double badA[3]={1.01,0.0,0.0};
    why=nullptr; sx={7.0}; sy={8.0}; sz={9.0}; eps={10.0};
    CHECK(!init_binary_eulerian_cold_state(
        pe,e,nullptr,pol,we,1,badA[0],badA[1],badA[2],
        B[0],B[1],B[2],sx,sy,sz,eps,&why),
        "superluminal Eulerian target was accepted");
    CHECK(why&&std::strcmp(why,"binary_eulerian_target_superluminal")==0 &&
          bytes_equal(D0,pe.D)&&bytes_equal(m0,pe.geom.m)&&
          sx==std::vector<double>({7.0})&&eps==std::vector<double>({10.0}),
          "Eulerian causality refusal mutated state");
}

void test_true_mixed_eulerian() {
    const HybridEOS e0=make_poly(100.0,2.0,1.75);
    const HybridEOS e1=make_strange_bag(135.0,0.7,100.0,80.0);
    const double A[3]={0.03,-0.04,0.005};
    const double B[3]={-0.02,0.035,-0.004};
    RelParticles p=base_particles(4); p.species={0,1,1,0};
    const std::vector<double> rho={1.0e-3,2.0*e1.surface_rho(),
                                   3.0*e1.surface_rho(),1.4e-3};
    set_D_eulerian(p,rho,2,A,B);
    Work w; w.alloc(4,1);
    PrimPolicy pol; pol.rho_atm=1e-12;
    std::vector<double> sx,sy,sz,eps;
    const char* why=nullptr;
    CHECK(init_binary_eulerian_cold_state(
        p,e0,&e1,pol,w,2,A[0],A[1],A[2],B[0],B[1],B[2],
        sx,sy,sz,eps,&why),"mixed Eulerian builder refused: %s",why?why:"");
    for (size_t a=0;a<4;++a) {
        const HybridEOS& e=p.species[a]?e1:e0;
        const double cs2=e.cs2(w.rho[a],w.u[a]);
        CHECK(valid_relativistic_cs2(cs2) &&
              w.u[a]==e.u_cold(w.rho[a]) && w.Pp[a]==e.P_cold(w.rho[a]) &&
              w.cs[a]==std::sqrt(cs2),
              "particle %zu used the wrong EOS",a);
    }
    PrimStats st; st.reset(); long long it=0;
    CHECK(recover_all_mixed(
              e0,e1,pol,p,w,sx,sy,sz,eps,st,&it,nullptr,true).ok,
          "mixed cold batch recovery was rejected");
    CHECK(st.clean(),"mixed cold recovery repaired/refused states");
    const ConstantWStateReport r=measure_binary_eulerian_state(
        p,e0,&e1,w,2,A[0],A[1],A[2],B[0],B[1],B[2],
        sx,sy,sz,eps,pol.W_max);
    CHECK(r.w_abs<2e-12 && r.identity_rel<2e-10,
          "mixed Eulerian round trip failed %.3e %.3e",r.w_abs,r.identity_rel);
}

struct HotFixture {
    RelParticles p;
    Work w;
    std::vector<double> sx,sy,sz,eps;
};

HotFixture hot_fixture(const HybridEOS& e0,const HybridEOS& e1,bool mixed) {
    HotFixture f; f.p=base_particles(2); f.p.species={0,1}; f.w.alloc(2,1);
    for (size_t a=0;a<2;++a) {
        const HybridEOS& e=mixed&&a==1?e1:e0;
        Prim q; q.rho=a==0?1.2e-3:std::max(1.5e-3,2.5*e.surface_rho());
        q.u=e.u_cold(q.rho)+0.04+0.01*(double)a;
        q.P=e.P(q.rho,q.u);
        q.vx=0.01*(double)(a+1); q.vy=a==0?0.025:-0.02; q.vz=-0.004;
        const double ps2=f.p.psi[a]*f.p.psi[a],ps4=ps2*ps2;
        q.W=1.0/std::sqrt(1.0-ps4*(q.vx*q.vx+q.vy*q.vy+q.vz*q.vz));
        const Cons c=prim_to_cons_densitised(e,q,f.p.psi[a]);
        f.p.D[a]=c.D; f.p.Sx[a]=c.Sx; f.p.Sy[a]=c.Sy;
        f.p.Sz[a]=c.Sz; f.p.tau[a]=c.tau;
        f.p.geom.rho[a]=q.rho; f.p.geom.u[a]=q.u; f.p.geom.Pp[a]=q.P;
        f.p.Wlor[a]=q.W; f.w.W[a]=q.W;
        f.sx.push_back(c.Sx/c.D); f.sy.push_back(c.Sy/c.D);
        f.sz.push_back(c.Sz/c.D);
        const double bs=f.p.betax[a]*f.sx[a]+f.p.betay[a]*f.sy[a]+
                        f.p.betaz[a]*f.sz[a];
        f.eps.push_back(f.p.alpha[a]*(c.tau/c.D+1.0)-bs);
    }
    return f;
}

void test_atomic_mixed_views() {
    const HybridEOS e0=make_poly(100.0,2.0,1.75);
    const HybridEOS e1=make_strange_bag(135.0,0.7,100.0,80.0);
    PrimPolicy pol; pol.rho_atm=1e-12;
    HotFixture a=hot_fixture(e0,e1,false),b=a;
    const CenteredRecoveryViewResult ra=recover_centered_view(
        e0,pol,a.p,a.w,a.sx,a.sy,a.sz,a.eps);
    const CenteredRecoveryViewResult rb=recover_centered_view_mixed(
        e0,e0,pol,b.p,b.w,b.sx,b.sy,b.sz,b.eps);
    CHECK(ra.accepted&&rb.accepted&&work_thermo_equal(a.w,b.w)&&
          bytes_equal(a.p.geom.rho,b.p.geom.rho)&&
          bytes_equal(a.p.Sx,b.p.Sx)&&bytes_equal(a.p.tau,b.p.tau),
          "same-EOS atomic view lost bit identity");

    HotFixture m=hot_fixture(e0,e1,true);
    const CenteredRecoveryViewResult rm=recover_centered_view_mixed(
        e0,e1,pol,m.p,m.w,m.sx,m.sy,m.sz,m.eps);
    CHECK(rm.accepted,"true mixed atomic view refused flags=%d first=%zu",
          rm.reject_flags_or,rm.first_rejected);
    for (size_t i=0;i<2;++i) {
        const HybridEOS& e=i?e1:e0;
        const double cs2=e.cs2(m.w.rho[i],m.w.u[i]);
        CHECK(valid_relativistic_cs2(cs2) &&
              std::fabs(m.w.Pp[i]-e.P(m.w.rho[i],m.w.u[i]))<1e-13 &&
              std::fabs(m.w.cs[i]-std::sqrt(cs2))<1e-13,
              "mixed view EOS dispatch failed at %zu",i);
    }
}

void test_public_fail_closed_gate() {
    const HybridEOS e0=make_poly(100.0,2.0,1.75);
    const HybridEOS e1=make_strange_bag(135.0,0.7,100.0,80.0);
    IDResult R; R.p=base_particles(2); R.p.species={0,1};
    const std::vector<double> x0=R.p.geom.x,m0=R.p.geom.m;
    TOVStar s; EvoParams ep; // None is outside the admitted mixed envelope.
    const EvoResult q=evolve(R,s,e0,e1,ep);
    CHECK(q.st.blew_up &&
          std::strcmp(q.st.stop_reason,"mixed_eos_requires_binary_initial_data")==0 &&
          bytes_equal(x0,R.p.geom.x)&&bytes_equal(m0,R.p.geom.m),
          "public mixed gate failed or mutated input: %s",q.st.stop_reason);
}

void test_public_auxiliary_mode_gates() {
    const HybridEOS eos=make_poly(100.0,2.0,1.75);
    TOVStar star;

    // A negative direct-API coefficient used to be silently inactive because
    // the pair loop tests cond_alpha > 0.  The public evolution entry must
    // refuse it before inspecting particle or grid state.
    IDResult conductivity_state;
    EvoParams conductivity_ep;
    conductivity_ep.cond_alpha=-0.25;
    const EvoResult conductivity=evolve(
        conductivity_state,star,eos,conductivity_ep);
    CHECK(conductivity.st.blew_up &&
          std::strcmp(conductivity.st.stop_reason,
                      "conductivity_alpha_invalid")==0,
          "negative conductivity was not refused: %s",
          conductivity.st.stop_reason);

    // The surface sidecar is complete only for static ID/damped relaxation.
    // Use a deliberately otherwise-empty state to prove the evolve refusal is
    // the central first-use gate and leaves the sidecar untouched.
    IDResult surface_state;
    surface_state.p.surface_support.mode=
        SurfaceSupportMode::ReferenceKernel;
    surface_state.p.surface_support.factor={1.25};
    const std::vector<double> factor0=surface_state.p.surface_support.factor;
    EvoParams surface_ep;
    const EvoResult surface=evolve(surface_state,star,eos,surface_ep);
    CHECK(surface.st.blew_up &&
          std::strcmp(surface.st.stop_reason,
                      "finite_surface_support_refuses_evolution")==0 &&
          surface_state.p.surface_support.enabled() &&
          bytes_equal(factor0,surface_state.p.surface_support.factor),
          "finite-surface evolve gate failed or mutated state: %s",
          surface.st.stop_reason);
}

} // namespace

int main() {
    test_same_eos_binary_bit_identity();
    test_eulerian_causality();
    test_true_mixed_eulerian();
    test_atomic_mixed_views();
    test_public_fail_closed_gate();
    test_public_auxiliary_mode_gates();
    std::printf("{\n"
                "  \"same_eos_binary_bit_identity\": true,\n"
                "  \"constant_eulerian_causality\": true,\n"
                "  \"true_mixed_binary_dispatch\": true,\n"
                "  \"atomic_mixed_recovery_view\": true,\n"
                "  \"unsupported_mode_atomic_refusal\": true,\n"
                "  \"negative_conductivity_atomic_refusal\": true,\n"
                "  \"finite_surface_evolve_atomic_refusal\": true,\n"
                "  \"verdict\": \"PASS\"\n"
                "}\n");
    return 0;
}
