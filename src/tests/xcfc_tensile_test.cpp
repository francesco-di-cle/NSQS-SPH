#include "xcfc_evolve.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace xcfc;

namespace {

constexpr double PI = 3.14159265358979323846;

template<class T>
bool bit_equal(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() &&
           (a.empty() || std::memcmp(a.data(), b.data(),
                                     a.size() * sizeof(T)) == 0);
}

bool rhs_bit_equal(const EvoRHS& a, const EvoRHS& b) {
    return bit_equal(a.Fx,b.Fx) && bit_equal(a.Fy,b.Fy) &&
           bit_equal(a.Fz,b.Fz) && bit_equal(a.G,b.G) &&
           bit_equal(a.rho,b.rho) && bit_equal(a.u,b.u) &&
           bit_equal(a.P,b.P) && bit_equal(a.W,b.W) &&
           bit_equal(a.vx,b.vx) && bit_equal(a.vy,b.vy) &&
           bit_equal(a.vz,b.vz) && bit_equal(a.wx,b.wx) &&
           bit_equal(a.wy,b.wy) && bit_equal(a.wz,b.wz) &&
           bit_equal(a.cs,b.cs) &&
           std::memcmp(&a.tensile_potential,&b.tensile_potential,
                       sizeof(double))==0 &&
           std::memcmp(&a.tensile_power,&b.tensile_power,
                       sizeof(double))==0;
}

double kw(double q) {
    if (q < 1.0) return 1.0 - 1.5*q*q + 0.75*q*q*q;
    if (q < 2.0) {
        const double z=2.0-q;
        return 0.25*z*z*z;
    }
    return 0.0;
}

double dwdr(double r, double h) {
    const double q=r/h;
    double dk=0.0;
    if (q < 1.0) dk=-3.0*q+2.25*q*q;
    else if (q < 2.0) {
        const double z=2.0-q;
        dk=-0.75*z*z;
    }
    const double ih=1.0/h;
    return dk*ih*ih*ih*ih/PI;
}

struct Fixture {
    RelParticles p;
    std::vector<double> sx,sy,sz,eps;
};

Fixture pair_fixture(const HybridEOS& e0, const HybridEOS& e1,
                     const double rho[2], bool tagged) {
    Fixture f;
    constexpr size_t N=2;
    // Translation-offset, non-axis-aligned pair: a central-force test that is
    // not made trivial by placing the line of centres through the origin.
    const double centre[3]={0.21,-0.13,0.07};
    const double d[3]={0.84,-0.56,0.28};
    f.p.geom.x={centre[0]-0.5*d[0],centre[0]+0.5*d[0]};
    f.p.geom.y={centre[1]-0.5*d[1],centre[1]+0.5*d[1]};
    f.p.geom.z={centre[2]-0.5*d[2],centre[2]+0.5*d[2]};
    f.p.geom.rb.resize(N);
    f.p.geom.h.assign(N,0.75);
    // Deliberately large coordinate volume per particle: d_ab > 1.5 hbar,
    // exercising the finite-reference-kernel cap rather than merely checking
    // the ordinary branch.
    f.p.geom.m={1.0e-3,1.3e-3};
    f.p.geom.rho.resize(N); f.p.geom.u.resize(N); f.p.geom.Pp.resize(N);
    if (tagged) f.p.species={0,1};
    f.p.D.resize(N); f.p.Sx.resize(N); f.p.Sy.resize(N);
    f.p.Sz.resize(N); f.p.tau.resize(N);
    f.p.Omega.assign(N,1.0); f.p.Wlor.resize(N);
    f.p.psi.assign(N,1.0); f.p.alpha.assign(N,1.0);
    f.p.gpsix.assign(N,0.0); f.p.gpsiy.assign(N,0.0);
    f.p.gpsiz.assign(N,0.0); f.p.galx.assign(N,0.0);
    f.p.galy.assign(N,0.0); f.p.galz.assign(N,0.0);
    f.p.betax.assign(N,0.0); f.p.betay.assign(N,0.0);
    f.p.betaz.assign(N,0.0);
    for (int i=0;i<3;++i) for (int j=0;j<3;++j)
        f.p.dbeta[i][j].assign(N,0.0);
    f.sx.resize(N); f.sy.resize(N); f.sz.resize(N); f.eps.resize(N);

    const double vel[2][3]={{0.031,-0.017,0.009},
                            {-0.022,0.026,-0.006}};
    for (size_t a=0;a<N;++a) {
        const HybridEOS& e=(tagged && a==1)?e1:e0;
        Prim q;
        q.rho=rho[a]; q.u=e.u_cold(q.rho); q.P=e.P(q.rho,q.u);
        q.vx=vel[a][0]; q.vy=vel[a][1]; q.vz=vel[a][2];
        const double v2=q.vx*q.vx+q.vy*q.vy+q.vz*q.vz;
        q.W=1.0/std::sqrt(1.0-v2);
        const Cons c=prim_to_cons_densitised(e,q,1.0);
        f.p.D[a]=c.D; f.p.Sx[a]=c.Sx; f.p.Sy[a]=c.Sy;
        f.p.Sz[a]=c.Sz; f.p.tau[a]=c.tau;
        f.p.Wlor[a]=q.W; f.p.geom.rho[a]=q.rho;
        f.p.geom.u[a]=q.u; f.p.geom.Pp[a]=q.P;
        f.sx[a]=c.Sx/c.D; f.sy[a]=c.Sy/c.D;
        f.sz[a]=c.Sz/c.D; f.eps[a]=c.tau/c.D+1.0;
        f.p.geom.rb[a]=std::sqrt(f.p.geom.x[a]*f.p.geom.x[a]+
                                  f.p.geom.y[a]*f.p.geom.y[a]+
                                  f.p.geom.z[a]*f.p.geom.z[a]);
    }
    return f;
}

struct Run {
    Fixture f;
    EvoRHS rhs;
    PrimStats stats;
};

Run run_one(const Fixture& seed, const EvoParams& ep,
            const HybridEOS& eos) {
    Run r; r.f=seed; r.stats.reset();
    r.rhs=evo_rhs(ep,r.f.p,eos,r.f.sx,r.f.sy,r.f.sz,r.f.eps,r.stats);
    return r;
}

Run run_mixed(const Fixture& seed, const EvoParams& ep,
              const HybridEOS& e0, const HybridEOS& e1) {
    Run r; r.f=seed; r.stats.reset();
    r.rhs=evo_rhs(ep,r.f.p,e0,e1,r.f.sx,r.f.sy,r.f.sz,r.f.eps,r.stats);
    return r;
}

double max_rel(double got, double want) {
    return std::fabs(got-want)/
           std::max(1.0e-300,std::max(std::fabs(got),std::fabs(want)));
}

double norm3(double x,double y,double z) {
    return std::sqrt(x*x+y*y+z*z);
}

} // namespace

int main() {
    EvoParams base;
    base.flavor=SphFlavor::GradH;
    base.av_on=false;
    base.cond_alpha=0.0;
    base.vector_sector=false;
    base.rho_atm=1.0e-12;

    const HybridEOS cohesive=make_bag_cohesive(6.5e-4,-0.03,1.75);
    const double nrho[2]={0.55*cohesive.rho0,0.75*cohesive.rho0};
    const Fixture neg=pair_fixture(cohesive,cohesive,nrho,false);

    // Flag-off proof: default is off; an explicitly disabled copy is bytewise
    // identical, and the result independently matches the pre-existing XCFC
    // pressure pair formula below.
    const bool default_is_off=!base.cohesive_tensile;
    const Run default_run=run_one(neg,base,cohesive);
    EvoParams explicit_off=base; explicit_off.cohesive_tensile=false;
    const Run off=run_one(neg,explicit_off,cohesive);
    const bool flag_off_bit_identity=rhs_bit_equal(default_run.rhs,off.rhs);

    const double dx=neg.p.geom.x[0]-neg.p.geom.x[1];
    const double dy=neg.p.geom.y[0]-neg.p.geom.y[1];
    const double dz=neg.p.geom.z[0]-neg.p.geom.z[1];
    const double rr=norm3(dx,dy,dz), ex=dx/rr,ey=dy/rr,ez=dz/rr;
    const double g0=dwdr(rr,neg.p.geom.h[0]);
    const double g1=dwdr(rr,neg.p.geom.h[1]);
    const double A0=off.rhs.P[0]/(neg.p.D[0]*neg.p.D[0]);
    const double A1=off.rhs.P[1]/(neg.p.D[1]*neg.p.D[1]);
    const double cold_cf=A0*g0+A1*g1;
    const double ework=A0*g0*(off.rhs.wx[1]*ex+off.rhs.wy[1]*ey+
                              off.rhs.wz[1]*ez)+
                       A1*g1*(off.rhs.wx[0]*ex+off.rhs.wy[0]*ey+
                              off.rhs.wz[0]*ez);
    const double m0=neg.p.geom.m[0],m1=neg.p.geom.m[1];
    const double legacy_F[2][3]={{-m1*cold_cf*ex,-m1*cold_cf*ey,-m1*cold_cf*ez},
                                 { m0*cold_cf*ex, m0*cold_cf*ey, m0*cold_cf*ez}};
    const double legacy_G[2]={-m1*ework,m0*ework};
    double legacy_rel=0.0;
    for (size_t a=0;a<2;++a) {
        legacy_rel=std::max(legacy_rel,max_rel(off.rhs.Fx[a],legacy_F[a][0]));
        legacy_rel=std::max(legacy_rel,max_rel(off.rhs.Fy[a],legacy_F[a][1]));
        legacy_rel=std::max(legacy_rel,max_rel(off.rhs.Fz[a],legacy_F[a][2]));
        legacy_rel=std::max(legacy_rel,max_rel(off.rhs.G[a],legacy_G[a]));
    }

    EvoParams enabled=base; enabled.cohesive_tensile=true;
    const Run on=run_one(neg,enabled,cohesive);
    double dF[2][3],dG[2];
    for (size_t a=0;a<2;++a) {
        dF[a][0]=on.rhs.Fx[a]-off.rhs.Fx[a];
        dF[a][1]=on.rhs.Fy[a]-off.rhs.Fy[a];
        dF[a][2]=on.rhs.Fz[a]-off.rhs.Fz[a];
        dG[a]=on.rhs.G[a]-off.rhs.G[a];
    }

    // Independent Monaghan oracle, including the coordinate-spacing cap and
    // the fixed 0.2 coefficient (there is no runtime calibration parameter).
    const double hbar=0.5*(neg.p.geom.h[0]+neg.p.geom.h[1]);
    const double spacing=0.5*(std::cbrt(m0/neg.p.D[0])+
                              std::cbrt(m1/neg.p.D[1]));
    const double qref=std::min(spacing/hbar,1.5);
    const double f=kw(rr/hbar)/kw(qref),f2=f*f,f4=f2*f2;
    const double R0=-0.2*A0,R1=-0.2*A1;
    const double tensile_cf=f4*(R0*g0+R1*g1);
    const double tensile_ework=f4*(
        R0*g0*(off.rhs.wx[1]*ex+off.rhs.wy[1]*ey+off.rhs.wz[1]*ez)+
        R1*g1*(off.rhs.wx[0]*ex+off.rhs.wy[0]*ey+off.rhs.wz[0]*ez));
    const double want_dF[2][3]={{-m1*tensile_cf*ex,
                                 -m1*tensile_cf*ey,
                                 -m1*tensile_cf*ez},
                                { m0*tensile_cf*ex,
                                  m0*tensile_cf*ey,
                                  m0*tensile_cf*ez}};
    const double want_dG[2]={-m1*tensile_ework,m0*tensile_ework};
    double bracket_rel=0.0;
    for (size_t a=0;a<2;++a) {
        for (int k=0;k<3;++k)
            bracket_rel=std::max(bracket_rel,max_rel(dF[a][k],want_dF[a][k]));
        bracket_rel=std::max(bracket_rel,max_rel(dG[a],want_dG[a]));
    }

    const double sep_work=(-dx)*(dF[1][0]-dF[0][0])+
                          (-dy)*(dF[1][1]-dF[0][1])+
                          (-dz)*(dF[1][2]-dF[0][2]);
    const bool repulsive_sign=sep_work>0.0;
    const double px=m0*dF[0][0]+m1*dF[1][0];
    const double py=m0*dF[0][1]+m1*dF[1][1];
    const double pz=m0*dF[0][2]+m1*dF[1][2];
    const double pscale=m0*norm3(dF[0][0],dF[0][1],dF[0][2])+
                        m1*norm3(dF[1][0],dF[1][1],dF[1][2]);
    const double momentum_rel=norm3(px,py,pz)/std::max(pscale,1e-300);
    double tx=0.0,ty=0.0,tz=0.0,tscale=0.0;
    for (size_t a=0;a<2;++a) {
        const double x=neg.p.geom.x[a],y=neg.p.geom.y[a],z=neg.p.geom.z[a];
        const double cx=y*dF[a][2]-z*dF[a][1];
        const double cy=z*dF[a][0]-x*dF[a][2];
        const double cz=x*dF[a][1]-y*dF[a][0];
        tx+=neg.p.geom.m[a]*cx; ty+=neg.p.geom.m[a]*cy;
        tz+=neg.p.geom.m[a]*cz;
        tscale+=neg.p.geom.m[a]*norm3(cx,cy,cz);
    }
    const double torque_rel=norm3(tx,ty,tz)/std::max(tscale,1e-300);
    const double esum=m0*dG[0]+m1*dG[1];
    const double escale=m0*std::fabs(dG[0])+m1*std::fabs(dG[1]);
    const double energy_rel=std::fabs(esum)/std::max(escale,1e-300);

    // A two-material, positive-pressure pair must receive no artificial
    // interface stress: enabling the option is byte-neutral for this pair.
    const HybridEOS normal0=make_poly(100.0,2.0,1.75);
    const HybridEOS normal1=make_poly(45.0,2.35,1.55);
    const double prho[2]={1.2e-3,1.4e-3};
    const Fixture mixed=pair_fixture(normal0,normal1,prho,true);
    const Run mixed_off=run_mixed(mixed,base,normal0,normal1);
    const Run mixed_on=run_mixed(mixed,enabled,normal0,normal1);
    const bool mixed_positive=mixed_off.rhs.P.size()==2 &&
        mixed_off.rhs.P[0]>0.0 && mixed_off.rhs.P[1]>0.0;
    const bool mixed_normal_noop=mixed_positive &&
        rhs_bit_equal(mixed_off.rhs,mixed_on.rhs);

    // ---- potential ledger (the derived material potential).  Three
    // independent checks: (a) the engine's E_AS matches a fine composite-
    // Simpson oracle of V(r) = m0 m1 INT_r^{2 hbar} -cf_t dr'; (b) the coded
    // pair force is -dV/dr, verified by central-differencing the ENGINE's
    // own potential across a separation scan (the fixture's coefficients are
    // position-independent, so they are exactly frozen); (c) the reported
    // spring power matches -m0 m1 cf_t (dw.e).  The flag-off value is
    // exactly zero.
    const bool potential_off_zero =
        off.rhs.tensile_potential==0.0 && off.rhs.tensile_power==0.0;
    const bool potential_positive = on.rhs.tensile_potential>0.0;
    auto integrand = [&](double rp) {
        const double ff=kw(rp/hbar)/kw(qref);
        const double ff2=ff*ff,ff4=ff2*ff2;
        const double ga_=dwdr(rp,neg.p.geom.h[0]);
        const double gb_=(rp<2.0*neg.p.geom.h[1])?dwdr(rp,neg.p.geom.h[1])
                                                  :0.0;
        return -(ff4*(R0*ga_+R1*gb_));
    };
    double vsimp=0.0;
    {
        const double rmax=2.0*hbar;
        const int nseg=1<<15;
        const double hstep=(rmax-rr)/nseg;
        for (int q=0;q<nseg;++q) {
            const double x0=rr+q*hstep,x1=x0+hstep,xm=0.5*(x0+x1);
            vsimp+=(hstep/6.0)*(integrand(x0)+4.0*integrand(xm)+
                                integrand(x1));
        }
        vsimp*=m0*m1;
    }
    const double quadrature_oracle_rel=
        max_rel(on.rhs.tensile_potential,vsimp);
    // (b) force = -dV/dr from the engine's own potential
    double potential_force_rel;
    {
        const double delta=1.0e-5*rr;
        auto scaled=[&](double scale) {
            Fixture g=neg;
            const double c0[3]={0.21,-0.13,0.07};
            const double d0[3]={0.84,-0.56,0.28};
            for (int k=0;k<2;++k) {
                const double sgn=(k==0)?-0.5:0.5;
                g.p.geom.x[k]=c0[0]+sgn*scale*d0[0];
                g.p.geom.y[k]=c0[1]+sgn*scale*d0[1];
                g.p.geom.z[k]=c0[2]+sgn*scale*d0[2];
                g.p.geom.rb[k]=std::sqrt(g.p.geom.x[k]*g.p.geom.x[k]+
                                         g.p.geom.y[k]*g.p.geom.y[k]+
                                         g.p.geom.z[k]*g.p.geom.z[k]);
            }
            return g;
        };
        const double sp=(rr+delta)/rr,sm=(rr-delta)/rr;
        const Run rp_=run_one(scaled(sp),enabled,cohesive);
        const Run rm_=run_one(scaled(sm),enabled,cohesive);
        const double dVdr=(rp_.rhs.tensile_potential-
                           rm_.rhs.tensile_potential)/(2.0*delta);
        potential_force_rel=max_rel(dVdr,m0*m1*tensile_cf);
    }
    // (c) power oracle in the drift velocity w
    const double dwe_=(on.rhs.wx[0]-on.rhs.wx[1])*ex+
                      (on.rhs.wy[0]-on.rhs.wy[1])*ey+
                      (on.rhs.wz[0]-on.rhs.wz[1])*ez;
    const double power_oracle_rel=
        max_rel(on.rhs.tensile_power,-m0*m1*tensile_cf*dwe_);

    // ---- generalized arms: unequal h (with the gb window crossing INSIDE
    // the integration range), one-sided negative pressure (R1 == 0), and
    // the Hbar flavor — each validated against the same three independent
    // oracles: pair-force delta, Simpson potential, and power.
    struct ArmOut { double force_rel, quad_rel, power_rel; bool fired; };
    auto tensile_arm=[&](double rho0f, double rho1f, double h0, double h1,
                         double scale, SphFlavor flavor) {
        const double arho[2]={rho0f*cohesive.rho0, rho1f*cohesive.rho0};
        Fixture fx=pair_fixture(cohesive,cohesive,arho,false);
        fx.p.geom.h[0]=h0; fx.p.geom.h[1]=h1;
        const double c0[3]={0.21,-0.13,0.07};
        const double d0[3]={0.84,-0.56,0.28};
        for (int k=0;k<2;++k) {
            const double sgn=(k==0)?-0.5:0.5;
            fx.p.geom.x[k]=c0[0]+sgn*scale*d0[0];
            fx.p.geom.y[k]=c0[1]+sgn*scale*d0[1];
            fx.p.geom.z[k]=c0[2]+sgn*scale*d0[2];
            fx.p.geom.rb[k]=std::sqrt(fx.p.geom.x[k]*fx.p.geom.x[k]+
                                      fx.p.geom.y[k]*fx.p.geom.y[k]+
                                      fx.p.geom.z[k]*fx.p.geom.z[k]);
        }
        EvoParams poff=base; poff.flavor=flavor;
        const Run aoff=run_one(fx,poff,cohesive);
        EvoParams pon=poff; pon.cohesive_tensile=true;
        const Run aon=run_one(fx,pon,cohesive);
        const double adx=fx.p.geom.x[0]-fx.p.geom.x[1];
        const double ady=fx.p.geom.y[0]-fx.p.geom.y[1];
        const double adz=fx.p.geom.z[0]-fx.p.geom.z[1];
        const double ar=norm3(adx,ady,adz);
        const double aex=adx/ar,aey=ady/ar,aez=adz/ar;
        const double ahbar=0.5*(h0+h1);
        const bool agradh=(flavor==SphFlavor::GradH);
        const double ag0=agradh?dwdr(ar,h0):dwdr(ar,ahbar);
        const double ag1=agradh?((ar<2.0*h1)?dwdr(ar,h1):0.0)
                               :dwdr(ar,ahbar);
        const double aA0=aoff.rhs.P[0]/(fx.p.D[0]*fx.p.D[0]);
        const double aA1=aoff.rhs.P[1]/(fx.p.D[1]*fx.p.D[1]);
        const double aR0=aoff.rhs.P[0]<0.0?-0.2*aA0:0.0;
        const double aR1=aoff.rhs.P[1]<0.0?-0.2*aA1:0.0;
        const double asp=0.5*(std::cbrt(fx.p.geom.m[0]/fx.p.D[0])+
                              std::cbrt(fx.p.geom.m[1]/fx.p.D[1]));
        const double aqref=std::min(asp/ahbar,1.5);
        const double af=kw(ar/ahbar)/kw(aqref);
        const double af2=af*af,af4=af2*af2;
        const double acf=af4*(aR0*ag0+aR1*ag1);
        const double am0=fx.p.geom.m[0],am1=fx.p.geom.m[1];
        ArmOut o; o.force_rel=0.0;
        const double wantAF[2][3]={{-am1*acf*aex,-am1*acf*aey,-am1*acf*aez},
                                   { am0*acf*aex, am0*acf*aey, am0*acf*aez}};
        for (size_t a=0;a<2;++a) {
            o.force_rel=std::max(o.force_rel,
                max_rel(aon.rhs.Fx[a]-aoff.rhs.Fx[a],wantAF[a][0]));
            o.force_rel=std::max(o.force_rel,
                max_rel(aon.rhs.Fy[a]-aoff.rhs.Fy[a],wantAF[a][1]));
            o.force_rel=std::max(o.force_rel,
                max_rel(aon.rhs.Fz[a]-aoff.rhs.Fz[a],wantAF[a][2]));
        }
        auto aint=[&](double rp) {
            const double ff=kw(rp/ahbar)/kw(aqref);
            const double ff2=ff*ff,ff4=ff2*ff2;
            const double g0_=agradh?dwdr(rp,h0):dwdr(rp,ahbar);
            const double g1_=agradh?((rp<2.0*h1)?dwdr(rp,h1):0.0)
                                   :dwdr(rp,ahbar);
            return -(ff4*(aR0*g0_+aR1*g1_));
        };
        double avs=0.0;
        {
            const double armax=2.0*ahbar;
            if (ar<armax) {
                const int nseg=1<<15;
                const double hstep=(armax-ar)/nseg;
                for (int q=0;q<nseg;++q) {
                    const double x0=ar+q*hstep,x1=x0+hstep,xm=0.5*(x0+x1);
                    avs+=(hstep/6.0)*(aint(x0)+4.0*aint(xm)+aint(x1));
                }
                avs*=am0*am1;
            }
        }
        o.quad_rel=max_rel(aon.rhs.tensile_potential,avs);
        const double adwe=(aon.rhs.wx[0]-aon.rhs.wx[1])*aex+
                          (aon.rhs.wy[0]-aon.rhs.wy[1])*aey+
                          (aon.rhs.wz[0]-aon.rhs.wz[1])*aez;
        o.power_rel=max_rel(aon.rhs.tensile_power,-am0*am1*acf*adwe);
        o.fired=aon.rhs.tensile_potential>0.0;
        return o;
    };
    // gb window 2 h1 = 1.04 sits INSIDE [r, 2 hbar] = [0.838, 1.27]:
    // breakpoint insertion, segment sorting and the window cutoff all act.
    const ArmOut arm_uneqh=tensile_arm(0.55,0.75,0.75,0.52,0.8,
                                       SphFlavor::GradH);
    // one-sided: P1 > 0 so R1 == 0 — a swapped branch predicate or a
    // mis-attached gradient produces a wrong magnitude under unequal h.
    const ArmOut arm_onesided=tensile_arm(0.55,1.05,0.75,0.45,1.0,
                                          SphFlavor::GradH);
    // Hbar flavor: ga = gb = dW/dr(r, hbar) in force AND potential.
    const ArmOut arm_hbar=tensile_arm(0.55,0.75,0.75,0.75,1.0,
                                      SphFlavor::Hbar);
    // The one-sided arm's force check extracts a delta ~1e-10 of the base
    // pressure force (f^4 is tiny at its separation), so the ON-minus-OFF
    // cancellation floor is ~1e-12 relative; its bound is set accordingly.
    // A mis-attached gradient or swapped predicate is an O(1) error and
    // still trips it by two orders of magnitude.
    const bool arms_pass=
        arm_uneqh.fired && arm_onesided.fired && arm_hbar.fired &&
        arm_uneqh.force_rel<2.0e-12 && arm_uneqh.quad_rel<5.0e-10 &&
        arm_uneqh.power_rel<2.0e-12 &&
        arm_onesided.force_rel<5.0e-11 && arm_onesided.quad_rel<5.0e-10 &&
        arm_onesided.power_rel<2.0e-12 &&
        arm_hbar.force_rel<2.0e-12 && arm_hbar.quad_rel<5.0e-10 &&
        arm_hbar.power_rel<2.0e-12;

    // One pair is deliberately enough here: it makes different OpenMP thread
    // counts exercise the production thread buffers without allowing a
    // reduction-order tolerance to hide a result change.
    bool thread_bit_identity=true;
#ifdef _OPENMP
    const int old_dynamic=omp_get_dynamic();
    const int old_threads=omp_get_max_threads();
    omp_set_dynamic(0);
    omp_set_num_threads(1);
    const Run t1=run_one(neg,enabled,cohesive);
    omp_set_num_threads(4);
    const Run t4=run_one(neg,enabled,cohesive);
    thread_bit_identity=rhs_bit_equal(t1.rhs,t4.rhs);
    omp_set_num_threads(old_threads);
    omp_set_dynamic(old_dynamic);
#endif

    const bool cap_exercised=spacing/hbar>1.5 && qref==1.5;
    const bool pass=default_is_off && flag_off_bit_identity &&
        legacy_rel<2.0e-12 && cap_exercised && repulsive_sign &&
        bracket_rel<2.0e-12 && momentum_rel<2.0e-14 &&
        torque_rel<2.0e-14 && energy_rel<2.0e-14 &&
        mixed_normal_noop && thread_bit_identity &&
        potential_off_zero && potential_positive &&
        quadrature_oracle_rel<5.0e-10 &&
        potential_force_rel<1.0e-6 &&
        power_oracle_rel<2.0e-12 && arms_pass;

    std::printf("{\n");
    std::printf("  \"selector_default_off\": %s,\n",default_is_off?"true":"false");
    std::printf("  \"flag_off_bit_identity\": %s,\n",flag_off_bit_identity?"true":"false");
    std::printf("  \"legacy_pair_formula_rel\": %.17g,\n",legacy_rel);
    std::printf("  \"spacing_over_hbar\": %.17g,\n",spacing/hbar);
    std::printf("  \"reference_q_cap\": %.17g,\n",qref);
    std::printf("  \"cap_exercised\": %s,\n",cap_exercised?"true":"false");
    std::printf("  \"repulsive_delta_work\": %.17g,\n",sep_work);
    std::printf("  \"fixed_0p2_pair_oracle_rel\": %.17g,\n",bracket_rel);
    std::printf("  \"linear_momentum_closure_rel\": %.17g,\n",momentum_rel);
    std::printf("  \"canonical_J_closure_rel\": %.17g,\n",torque_rel);
    std::printf("  \"energy_bracket_closure_rel\": %.17g,\n",energy_rel);
    std::printf("  \"mixed_positive_pair_bit_noop\": %s,\n",
                mixed_normal_noop?"true":"false");
    std::printf("  \"thread_1_vs_4_bit_identity\": %s,\n",
                thread_bit_identity?"true":"false");
    std::printf("  \"potential_off_zero\": %s,\n",
                potential_off_zero?"true":"false");
    std::printf("  \"potential_positive\": %s,\n",
                potential_positive?"true":"false");
    std::printf("  \"potential_value\": %.17g,\n",on.rhs.tensile_potential);
    std::printf("  \"potential_quadrature_oracle_rel\": %.17g,\n",
                quadrature_oracle_rel);
    std::printf("  \"potential_force_consistency_rel\": %.17g,\n",
                potential_force_rel);
    std::printf("  \"power_oracle_rel\": %.17g,\n",power_oracle_rel);
    std::printf("  \"arm_unequal_h_rels\": [%.3g, %.3g, %.3g],\n",
                arm_uneqh.force_rel,arm_uneqh.quad_rel,arm_uneqh.power_rel);
    std::printf("  \"arm_one_sided_rels\": [%.3g, %.3g, %.3g],\n",
                arm_onesided.force_rel,arm_onesided.quad_rel,
                arm_onesided.power_rel);
    std::printf("  \"arm_hbar_rels\": [%.3g, %.3g, %.3g],\n",
                arm_hbar.force_rel,arm_hbar.quad_rel,arm_hbar.power_rel);
    std::printf("  \"arms_pass\": %s,\n",arms_pass?"true":"false");
    std::printf("  \"interpretation\": \"numerical_stabilization_not_surface_tension\",\n");
    std::printf("  \"verdict\": \"%s\"\n",pass?"PASS":"FAIL");
    std::printf("}\n");
    return pass?0:1;
}
