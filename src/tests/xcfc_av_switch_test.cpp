// Focused public-API regression for the covariant Balsara limiter and the
// Morris-Monaghan per-particle AV coefficient.  No implementation file is
// included: evo_rhs() and advance_time_dependent_av_alpha() are the contract.
#include "xcfc_evolve.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace xcfc;

namespace {

int failures=0;
void check(bool ok,const char* what) {
    if (!ok) { ++failures; std::fprintf(stderr,"FAIL: %s\n",what); }
}

enum class Flow { Compression,Expansion,ShearCompression,UniformVhat,Rest };
const std::array<std::array<double,3>,6> xyz={{
    {{-0.60,-0.20, 0.10}},{{ 0.55, 0.25,-0.15}},
    {{-0.15, 0.55, 0.20}},{{ 0.20,-0.55,-0.25}},
    {{ 0.50,-0.15, 0.35}},{{-0.45, 0.10,-0.40}}
}};
const std::array<double,6> masses={{0.11,0.17,0.13,0.23,0.19,0.29}};

struct State {
    RelParticles p;
    std::vector<double> sx,sy,sz,eps;
};

State make_state(const HybridEOS& eos,Flow flow,bool curved=false) {
    const size_t N=xyz.size(); State q; RelParticles& p=q.p;
    p.geom.x.resize(N); p.geom.y.resize(N); p.geom.z.resize(N);
    p.geom.rb.resize(N); p.geom.h.assign(N,1.0);
    p.geom.m.assign(masses.begin(),masses.end());
    p.geom.rho.resize(N); p.geom.u.resize(N); p.geom.Pp.resize(N);
    p.D.resize(N); p.Sx.resize(N); p.Sy.resize(N); p.Sz.resize(N);
    p.tau.resize(N); p.Omega.assign(N,1.0); p.Wlor.resize(N);
    p.psi.assign(N,curved ? 1.2 : 1.0); p.alpha.assign(N,1.0);
    p.betax.assign(N,0.0); p.betay.assign(N,0.0); p.betaz.assign(N,0.0);
    p.gpsix.assign(N,curved ? 0.012 : 0.0);
    p.gpsiy.assign(N,curved ? -0.018 : 0.0);
    p.gpsiz.assign(N,curved ? 0.009 : 0.0);
    p.galx.assign(N,0.0); p.galy.assign(N,0.0); p.galz.assign(N,0.0);
    q.sx.resize(N); q.sy.resize(N); q.sz.resize(N); q.eps.resize(N);
    for (size_t a=0;a<N;++a) {
        const double x=xyz[a][0],y=xyz[a][1],z=xyz[a][2];
        p.geom.x[a]=x; p.geom.y[a]=y; p.geom.z[a]=z;
        p.geom.rb[a]=std::sqrt(x*x+y*y+z*z);
        const double rho=eos.surface_rho()*(1.18+0.025*(double)a);
        const double u=eos.u_cold(rho)+0.025*
            std::pow(rho,eos.Gamma_th-1.0);
        const double P=eos.P(rho,u),enthalpy=eos.h(rho,u);
        const double psi=p.psi[a],ps2=psi*psi,ps4=ps2*ps2,ps6=ps4*ps2;
        double vhx=0.0,vhy=0.0,vhz=0.0;
        if (flow==Flow::Compression || flow==Flow::Expansion) {
            const double rate=flow==Flow::Compression ? -0.20 : 0.20;
            vhx=rate*x; vhy=rate*y; vhz=rate*z;
        } else if (flow==Flow::ShearCompression) {
            const double rate=-0.02,omega=0.45;
            vhx=rate*x-omega*y; vhy=rate*y+omega*x; vhz=rate*z;
        } else if (flow==Flow::UniformVhat) {
            vhx=0.08; vhy=-0.03; vhz=0.02;
        }
        const double vx=vhx/ps2,vy=vhy/ps2,vz=vhz/ps2;
        const double vhat2=vhx*vhx+vhy*vhy+vhz*vhz;
        check(vhat2<1.0,"fixture is causal");
        const double W=1.0/std::sqrt(1.0-vhat2);
        q.sx[a]=enthalpy*W*ps4*vx;
        q.sy[a]=enthalpy*W*ps4*vy;
        q.sz[a]=enthalpy*W*ps4*vz;
        q.eps[a]=enthalpy*W-P/(rho*W);
        p.D[a]=ps6*rho*W;
        p.Sx[a]=p.D[a]*q.sx[a]; p.Sy[a]=p.D[a]*q.sy[a];
        p.Sz[a]=p.D[a]*q.sz[a]; p.tau[a]=p.D[a]*(q.eps[a]-1.0);
        p.Wlor[a]=W; p.geom.rho[a]=rho; p.geom.u[a]=u; p.geom.Pp[a]=P;
    }
    return q;
}

EvoParams params(bool balsara,bool td) {
    EvoParams ep; ep.flavor=SphFlavor::GradH; ep.av_on=true;
    ep.av_alpha=1.0; ep.av_beta=2.0; ep.av_eps=0.01;
    ep.av_balsara=balsara; ep.av_time_dependent_alpha=td;
    ep.av_alpha_min=0.1; ep.av_alpha_max=1.5;
    ep.av_alpha_decay_signal_fraction=0.2;
    ep.av_balsara_eps=1.0e-4; ep.av_sound_floor=1.0e-3;
    ep.cohesive_material_av_entropy=true; ep.cond_alpha=0.0;
    ep.vector_sector=false; ep.binary_rr=false; ep.rho_atm=1.0e-15;
    return ep;
}

struct Run { State s; EvoRHS r; PrimStats ps; };
Run run(const State& in,const HybridEOS& eos,const EvoParams& ep,
        const std::vector<double>* alpha,int threads) {
#ifdef _OPENMP
    omp_set_dynamic(0); omp_set_num_threads(threads);
#else
    (void)threads;
#endif
    Run q; q.s=in; q.ps.reset();
    q.r=evo_rhs(ep,q.s.p,eos,q.s.sx,q.s.sy,q.s.sz,q.s.eps,q.ps,alpha);
    return q;
}

bool same_bits(const std::vector<double>& a,const std::vector<double>& b) {
    return a.size()==b.size() && (a.empty() ||
        std::memcmp(a.data(),b.data(),a.size()*sizeof(double))==0);
}
double relvec(const std::vector<double>& a,const std::vector<double>& b) {
    if (a.size()!=b.size()) return std::numeric_limits<double>::infinity();
    double z=0.0;
    for (size_t i=0;i<a.size();++i) z=std::max(z,std::fabs(a[i]-b[i])/
        std::max({1.0e-300,std::fabs(a[i]),std::fabs(b[i])}));
    return z;
}
double heat_total(const State& s,const EvoRHS& r) {
    double z=0.0;
    for (size_t a=0;a<s.p.n();++a) z+=s.p.geom.m[a]*r.Hav[a];
    return z;
}

struct Closure { double p=0,j=0,e=0,h=0; };
Closure closure(const State& s,const EvoRHS& on,const EvoRHS& off) {
    Closure q; double px=0,py=0,pz=0,ps=0,tx=0,ty=0,tz=0,ts=0;
    double ee=0,es=0;
    for (size_t a=0;a<s.p.n();++a) {
        const double m=s.p.geom.m[a];
        const double fx=on.Fx[a]-off.Fx[a],fy=on.Fy[a]-off.Fy[a],
                     fz=on.Fz[a]-off.Fz[a],dg=on.G[a]-off.G[a];
        const double want=dg-on.wx[a]*fx-on.wy[a]*fy-on.wz[a]*fz;
        const double hs=std::max({1.0e-300,std::fabs(want),
                                  std::fabs(on.Hav[a])});
        q.h=std::max(q.h,std::fabs(on.Hav[a]-want)/hs);
        px+=m*fx; py+=m*fy; pz+=m*fz;
        ps+=m*std::sqrt(fx*fx+fy*fy+fz*fz);
        const double x=s.p.geom.x[a],y=s.p.geom.y[a],z=s.p.geom.z[a];
        const double cx=y*fz-z*fy,cy=z*fx-x*fz,cz=x*fy-y*fx;
        tx+=m*cx; ty+=m*cy; tz+=m*cz;
        ts+=m*std::sqrt(cx*cx+cy*cy+cz*cz);
        ee+=m*dg; es+=std::fabs(m*dg);
        check(on.Hav[a]>=0.0,"AV entropy heat is non-negative");
    }
    q.p=std::sqrt(px*px+py*py+pz*pz)/std::max(ps,1.0e-300);
    q.j=std::sqrt(tx*tx+ty*ty+tz*tz)/std::max(ts,1.0e-300);
    q.e=std::fabs(ee)/std::max(es,1.0e-300);
    return q;
}

void test_compression_and_shear(const HybridEOS& eos) {
    const State comp=make_state(eos,Flow::Compression);
    EvoParams base=params(false,false),bal=params(true,false);
    const Run r0=run(comp,eos,base,nullptr,1);
    const Run rb=run(comp,eos,bal,nullptr,1);
    bool comp_sign=rb.r.av_div.size()==comp.p.n(),curl_zero=comp_sign;
    double fmin=1.0,curlmax=0.0;
    for (size_t a=0;a<rb.r.av_div.size();++a) {
        comp_sign=comp_sign && rb.r.av_div[a]<0.0;
        curlmax=std::max(curlmax,std::fabs(rb.r.av_curl[a]));
        curl_zero=curl_zero && std::fabs(rb.r.av_curl[a])<2.0e-12;
        fmin=std::min(fmin,rb.r.av_balsara[a]);
    }
    check(comp_sign,"homologous compression has negative covariant divergence");
    check(curl_zero,"homologous compression has zero curl");
    check(fmin>0.99,"Balsara retains bulk compression");
    check(heat_total(comp,rb.r)>0.0,"compression produces heat");
    check(heat_total(comp,rb.r)<=heat_total(comp,r0.r),
          "Balsara cannot amplify AV heat");

    const State shear=make_state(eos,Flow::ShearCompression);
    const Run s0=run(shear,eos,base,nullptr,1);
    const Run sb=run(shear,eos,bal,nullptr,1);
    const double ratio=heat_total(shear,sb.r)/heat_total(shear,s0.r);
    check(ratio<0.20,"Balsara suppresses rotation-dominated compression");
    std::printf("compression fmin=%.6e curlmax=%.3e shear_heat_ratio=%.6e\n",
                fmin,curlmax,ratio);
}

void test_connection_terms(const HybridEOS& eos) {
    const State s=make_state(eos,Flow::UniformVhat,true);
    const Run q=run(s,eos,params(true,false),nullptr,1);
    const double psi=1.2,ps2=psi*psi;
    const double vx=0.08,vy=-0.03,vz=0.02;
    const double gx=0.012/psi,gy=-0.018/psi,gz=0.009/psi;
    const double want_div=4.0*(vx*gx+vy*gy+vz*gz)/ps2;
    const double cx=2.0*(gy*vz-gz*vy)/ps2;
    const double cy=2.0*(gz*vx-gx*vz)/ps2;
    const double cz=2.0*(gx*vy-gy*vx)/ps2;
    const double want_curl=std::sqrt(cx*cx+cy*cy+cz*cz);
    double dr=0.0,cr=0.0;
    for (size_t a=0;a<s.p.n();++a) {
        dr=std::max(dr,std::fabs(q.r.av_div[a]-want_div)/
                       std::max(std::fabs(want_div),1.0e-300));
        cr=std::max(cr,std::fabs(q.r.av_curl[a]-want_curl)/
                       std::max(std::fabs(want_curl),1.0e-300));
    }
    check(dr<2.0e-12,"conformal divergence connection term");
    check(cr<2.0e-12,"conformal curl connection term");
    std::printf("connection div_rel=%.3e curl_rel=%.3e\n",dr,cr);
}

void test_td_pair_and_closure(const HybridEOS& eos) {
    const State s=make_state(eos,Flow::Compression);
    std::vector<double> alpha={0.10,0.25,0.45,0.70,1.05,1.40};
    EvoParams td=params(true,true),off=td; off.av_on=false;
    off.av_balsara=false; off.av_time_dependent_alpha=false;
    off.cohesive_material_av_entropy=false;
    const Run on=run(s,eos,td,&alpha,1),zero=run(s,eos,off,nullptr,1);
    const Closure c=closure(s,on.r,zero.r);
    check(c.p<2.0e-14,"unequal-alpha pair linear momentum closure");
    check(c.j<2.0e-14,"unequal-alpha pair canonical J closure");
    check(c.e<2.0e-14,"unequal-alpha pair energy closure");
    check(c.h<2.0e-14,"Hav equals dG-w.dF per particle");
    check(same_bits(alpha,on.r.av_alpha_used),"pair operator uses supplied alpha");
    std::printf("unequal_alpha P=%.3e J=%.3e E=%.3e H=%.3e\n",
                c.p,c.j,c.e,c.h);
}

void test_expansion_and_ode(const HybridEOS& eos) {
    const State s=make_state(eos,Flow::Expansion);
    std::vector<double> alpha(s.p.n(),0.8);
    const EvoParams ep=params(true,true);
    const Run q=run(s,eos,ep,&alpha,1);
    bool heat_zero=q.r.Hav.size()==s.p.n(),div_pos=true;
    for (size_t a=0;a<s.p.n();++a) {
        heat_zero=heat_zero && q.r.Hav[a]==0.0;
        div_pos=div_pos && q.r.av_div[a]>0.0;
    }
    check(heat_zero,"expansion has exactly zero AV heat");
    check(div_pos,"expansion has positive divergence");
    const State rest=make_state(eos,Flow::Rest);
    EvoParams rest_ep=params(true,true),rest_off=rest_ep;
    rest_off.av_on=false; rest_off.av_balsara=false;
    rest_off.av_time_dependent_alpha=false;
    rest_off.cohesive_material_av_entropy=false;
    std::vector<double> rest_alpha(rest.p.n(),0.8);
    const Run rest_on=run(rest,eos,rest_ep,&rest_alpha,1);
    const Run rest_zero=run(rest,eos,rest_off,nullptr,1);
    bool rest_exact=rest_on.r.Hav.size()==rest.p.n();
    for (size_t i=0;i<rest.p.n();++i)
        rest_exact=rest_exact && rest_on.r.Hav[i]==0.0 &&
            rest_on.r.av_div[i]==0.0 && rest_on.r.av_curl[i]==0.0;
    rest_exact=rest_exact && same_bits(rest_on.r.Fx,rest_zero.r.Fx) &&
        same_bits(rest_on.r.Fy,rest_zero.r.Fy) &&
        same_bits(rest_on.r.Fz,rest_zero.r.Fz) &&
        same_bits(rest_on.r.G,rest_zero.r.G);
    check(rest_exact,"equal Eulerian velocity is exact AV zero");
    const std::vector<double> input=alpha;
    std::vector<double> full,half,tmp,zero;
    const AvAlphaAdvanceResult a=advance_time_dependent_av_alpha(
        ep,q.s.p,q.r.W,q.r.cs,q.r.av_div,0.4,input,full);
    const AvAlphaAdvanceResult h1=advance_time_dependent_av_alpha(
        ep,q.s.p,q.r.W,q.r.cs,q.r.av_div,0.2,input,tmp);
    const AvAlphaAdvanceResult h2=advance_time_dependent_av_alpha(
        ep,q.s.p,q.r.W,q.r.cs,q.r.av_div,0.2,tmp,half);
    const AvAlphaAdvanceResult z=advance_time_dependent_av_alpha(
        ep,q.s.p,q.r.W,q.r.cs,q.r.av_div,0.0,input,zero);
    check(a.ok && h1.ok && h2.ok && z.ok,"alpha exponential maps accepted");
    check(same_bits(input,alpha),"alpha advance leaves input bit-identical");
    check(same_bits(input,zero),"zero-time alpha map is bit identity");
    bool decays=true,bounded=true;
    for (double v:full) { decays=decays && v<0.8; bounded=bounded &&
        v>=ep.av_alpha_min && v<=ep.av_alpha_max; }
    check(decays,"alpha decays in expansion");
    check(bounded,"alpha exponential map remains clamped");
    const double semigroup=relvec(full,half);
    check(semigroup<5.0e-15,"frozen-rate alpha exponential semigroup");

    std::vector<double> divc(q.r.av_div.size(),-2.0),raised;
    std::vector<double> low(q.r.av_div.size(),ep.av_alpha_min);
    const AvAlphaAdvanceResult c=advance_time_dependent_av_alpha(
        ep,q.s.p,q.r.W,q.r.cs,divc,0.4,low,raised);
    bool rises=c.ok;
    for (double v:raised) rises=rises && v>ep.av_alpha_min &&
        v<=ep.av_alpha_max;
    check(rises,"compression source raises alpha within bounds");
    std::printf("alpha semigroup_rel=%.3e source_max=%.6e proper_dt_max=%.6e\n",
                semigroup,c.source_max,c.proper_dt_max);
}

void test_flag_off_and_threads(const HybridEOS& eos) {
    const State s=make_state(eos,Flow::ShearCompression);
    EvoParams legacy=params(false,false);
    std::vector<double> poison(s.p.n(),1.37);
    const Run a=run(s,eos,legacy,nullptr,1);
    const Run b=run(s,eos,legacy,&poison,1);
    const bool bit=same_bits(a.r.Fx,b.r.Fx)&&same_bits(a.r.Fy,b.r.Fy)&&
        same_bits(a.r.Fz,b.r.Fz)&&same_bits(a.r.G,b.r.G)&&
        same_bits(a.r.Hav,b.r.Hav);
    check(bit,"new alpha pointer is inert when selectors are off");

    EvoParams ep=params(true,true);
    std::vector<double> alpha={0.10,0.25,0.45,0.70,1.05,1.40};
    const Run t1=run(s,eos,ep,&alpha,1),t4=run(s,eos,ep,&alpha,4);
    const double tr=std::max({relvec(t1.r.Fx,t4.r.Fx),
        relvec(t1.r.Fy,t4.r.Fy),relvec(t1.r.Fz,t4.r.Fz),
        relvec(t1.r.G,t4.r.G),relvec(t1.r.Hav,t4.r.Hav),
        relvec(t1.r.av_div,t4.r.av_div),relvec(t1.r.av_curl,t4.r.av_curl)});
    check(tr<2.0e-14,"OMP1/4 enhanced AV agreement");
    std::printf("flag_off_bit_identity=%d threads_rel=%.3e\n",(int)bit,tr);
}

} // namespace

int main() {
    const HybridEOS eos=make_strange_bag(135.0,0.7,100.0,80.0);
    test_compression_and_shear(eos);
    test_connection_terms(eos);
    test_td_pair_and_closure(eos);
    test_expansion_and_ode(eos);
    test_flag_off_and_threads(eos);
    if (failures) {
        std::fprintf(stderr,"XCFC_AV_SWITCH FAIL count=%d\n",failures);
        return 1;
    }
    std::printf("XCFC_AV_SWITCH PASS\n");
    return 0;
}
