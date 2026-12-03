// Focused certification for the conservative finite-density surface sidecar.
#include "xcfc_surface.hpp"

#include <algorithm>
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

struct LadderRow {
    double mass=0.0;
    int target=0;
    std::size_t realized=0;
    double m0_rel=0.0;
    double raw_sub_m0=0.0;
    double corrected_sub_m0=0.0;
    double raw_l2=0.0;
    double corrected_l2=0.0;
    double factor_min=0.0,factor_max=0.0;
    double surface_factor_min=0.0,surface_factor_max=0.0;
};

struct StaticBalance {
    double l2=0.0;
    double radial_signed_mass_weighted=0.0;
};

struct ContactRow {
    double gap_over_h=0.0;
    std::size_t affected=0;
    double affected_M0_fraction=0.0;
    double over10_M0_fraction=0.0;
    double ratio_mass_weighted_mean=1.0;
    double ratio_mass_weighted_median=1.0;
    double ratio_mass_weighted_p90=1.0;
    double ratio_max=1.0;
};

double relerr(double a,double b) {
    return std::fabs(a-b)/std::max({std::fabs(a),std::fabs(b),1.0e-300});
}

double compensated_sum(const std::vector<double>& v) {
    double s=0.0,c=0.0;
    for (double x:v) {
        const double y=x-c,t=s+y;
        c=(t-s)-y;
        s=t;
    }
    return s;
}

bool state_bits_equal(const SurfaceSupportState& a,const SurfaceSupportState& b) {
    if (a.mode!=b.mode || a.fnv1a64!=b.fnv1a64 ||
        a.factor.size()!=b.factor.size() ||
        a.D_reference.size()!=b.D_reference.size() ||
        a.h_reference.size()!=b.h_reference.size() ||
        a.Omega_reference.size()!=b.Omega_reference.size()) return false;
    const auto eq=[](const std::vector<double>& x,const std::vector<double>& y) {
        return x.empty() || std::memcmp(x.data(),y.data(),x.size()*sizeof(double))==0;
    };
    return eq(a.factor,b.factor) && eq(a.D_reference,b.D_reference) &&
           eq(a.h_reference,b.h_reference) &&
           eq(a.Omega_reference,b.Omega_reference);
}

double raw_sum_at(const Particles& p,std::size_t a,double scale) {
    const double xa=scale*p.x[a],ya=scale*p.y[a],za=scale*p.z[a];
    const double h=scale*p.h[a],support=2.0*h;
    double sum=0.0;
    for (std::size_t b=0;b<p.n();++b) {
        const double dx=xa-scale*p.x[b],dy=ya-scale*p.y[b],
                     dz=za-scale*p.z[b];
        const double r=std::sqrt(dx*dx+dy*dy+dz*dz);
        if (r<support) sum+=p.m[b]*kernelW(r/h,h);
    }
    return sum;
}

SurfacePairClosure certify_pairs(const Particles& source,
                                 const SurfaceSupportState& state,
                                 const TOVStar& star) {
    Particles p=source;
    p.h=state.h_reference;
    const std::size_t n=p.n();
    std::vector<double> Q(n),wx(n),wy(n),wz(n);
    for (std::size_t a=0;a<n;++a) {
        const double psi=star.psi_at(p.rb[a]);
        const double rho=star.rho_at(p.rb[a]);
        Q[a]=star.alpha_at(p.rb[a])*std::pow(psi,6.0)*star.eos.P_cold(rho);
        const double k=static_cast<double>(a+1);
        wx[a]=2.0e-3*std::sin(0.37*k);
        wy[a]=2.0e-3*std::cos(0.23*k);
        wz[a]=1.0e-3*std::sin(0.11*k+0.2);
    }
    SurfacePairRates rates;
    SurfacePairClosure closure;
    CHECK(surface_pressure_pair_reference(p,state,state.D_reference,
                                          state.Omega_reference,Q,wx,wy,wz,
                                          rates,closure),
          "reference pressure-pair evaluation failed");
    CHECK(closure.valid && closure.pairs>0,"empty/invalid pair closure");
    CHECK(closure.linear_rel<2.0e-15 && closure.angular_rel<2.0e-15 &&
          closure.energy_rel<2.0e-15 &&
          closure.max_pair_radial_torque_rel<2.0e-15,
          "pair closure failed P=%g J=%g E=%g radial=%g",
          closure.linear_rel,closure.angular_rel,closure.energy_rel,
          closure.max_pair_radial_torque_rel);
    return closure;
}

StaticBalance corrected_static_balance(const Particles& source,
                                       const SurfaceSupportState& state,
                                       const TOVStar& star) {
    Particles p=source;
    p.h=state.h_reference;
    const std::size_t n=p.n();
    std::vector<double> Q(n),zero(n,0.0);
    for (std::size_t a=0;a<n;++a) {
        const double rb=p.rb[a],psi=star.psi_at(rb),rho=star.rho_at(rb);
        Q[a]=star.alpha_at(rb)*std::pow(psi,6.0)*star.eos.P_cold(rho);
    }
    SurfacePairRates rates;
    SurfacePairClosure closure;
    CHECK(surface_pressure_pair_reference(p,state,state.D_reference,
                                          state.Omega_reference,Q,
                                          zero,zero,zero,rates,closure),
          "static pair evaluation failed");
    long double sr2=0.0L,ss2=0.0L,srad=0.0L,m0=0.0L;
    for (std::size_t a=0;a<n;++a) {
        const double rb=std::max(p.rb[a],1.0e-300);
        const double ux=p.x[a]/rb,uy=p.y[a]/rb,uz=p.z[a]/rb;
        const double rho=star.rho_at(rb),u=star.eos.u_cold(rho);
        const double P=star.eos.P_cold(rho),psi=star.psi_at(rb);
        const double alpha=star.alpha_at(rb);
        const double c1=-(1.0+u);
        const double c2=6.0*alpha*(P/rho)/psi;
        const double fmrad=c1*star.dalpha_at(rb)+c2*star.dpsi_at(rb);
        const double fpx=rates.dpx[a]/p.m[a];
        const double fpy=rates.dpy[a]/p.m[a];
        const double fpz=rates.dpz[a]/p.m[a];
        const double fmx=fmrad*ux,fmy=fmrad*uy,fmz=fmrad*uz;
        const double rx=fpx+fmx,ry=fpy+fmy,rz=fpz+fmz;
        const double fp=std::sqrt(fpx*fpx+fpy*fpy+fpz*fpz);
        const double fm=std::fabs(fmrad),scale=std::max({fp,fm,1.0e-300});
        const long double m=p.m[a];
        sr2+=m*(rx*rx+ry*ry+rz*rz);
        ss2+=m*scale*scale;
        srad+=m*(rx*ux+ry*uy+rz*uz)/scale;
        m0+=m;
    }
    StaticBalance b;
    b.l2=static_cast<double>(std::sqrt(sr2/ss2));
    b.radial_signed_mass_weighted=static_cast<double>(srad/m0);
    return b;
}

SurfacePairClosure certify_unequal_pair_closure() {
    Particles p;
    p.x={-0.8,0.1,0.9,-0.2}; p.y={0.2,-0.7,0.3,0.8};
    p.z={-0.1,0.4,-0.6,0.5}; p.m={0.3,0.7,1.1,1.9};
    p.h.assign(4,1.2);
    SurfaceSupportState s;
    s.mode=SurfaceSupportMode::ReferenceKernel;
    s.factor={1.7,0.9,1.2,1.05};
    s.D_reference={0.8,1.1,1.4,0.95};
    s.h_reference=p.h; s.Omega_reference={0.81,0.93,1.07,0.88};
    s.fnv1a64=surface_support_hash(s);
    const std::vector<double> Q={0.03,-0.01,0.07,0.02};
    const std::vector<double> wx={0.01,-0.02,0.03,-0.01};
    const std::vector<double> wy={-0.04,0.01,0.02,0.03};
    const std::vector<double> wz={0.02,0.03,-0.01,-0.02};
    SurfacePairRates rates;
    SurfacePairClosure c;
    CHECK(surface_pressure_pair_reference(p,s,s.D_reference,s.Omega_reference,
                                          Q,wx,wy,wz,rates,c),
          "unequal-mass pair closure evaluation failed");
    CHECK(c.linear_rel<2.0e-15 && c.angular_rel<2.0e-15 &&
          c.energy_rel<2.0e-15 && c.max_pair_radial_torque_rel<2.0e-15,
          "unequal pair closure failed P=%g J=%g E=%g radial=%g",
          c.linear_rel,c.angular_rel,c.energy_rel,c.max_pair_radial_torque_rel);
    return c;
}

std::vector<double> fixed_h_density(const Particles& p,
                                    const SurfaceSupportState& s) {
    std::vector<double> D(p.n(),0.0);
    for (std::size_t a=0;a<p.n();++a) {
        for (std::size_t b=0;b<p.n();++b) {
            const double dx=p.x[a]-p.x[b],dy=p.y[a]-p.y[b],dz=p.z[a]-p.z[b];
            const double r=std::sqrt(dx*dx+dy*dy+dz*dz);
            if (r<2.0*p.h[a]) D[a]+=p.m[b]*kernelW(r/p.h[a],p.h[a]);
        }
        D[a]*=s.factor[a];
    }
    return D;
}

double fixed_h_internal_energy(const Particles& p,const SurfaceSupportState& s,
                               const HybridEOS& eos) {
    const std::vector<double> D=fixed_h_density(p,s);
    double U=0.0;
    for (std::size_t a=0;a<p.n();++a) U+=p.m[a]*eos.u_cold(D[a]);
    return U;
}

double certify_variational_force_fd() {
    Particles p;
    p.x={-0.8,0.1,0.9,-0.2}; p.y={0.2,-0.7,0.3,0.8};
    p.z={-0.1,0.4,-0.6,0.5}; p.m={3e-4,7e-4,1.1e-3,1.9e-3};
    p.h.assign(4,1.2);
    SurfaceSupportState s;
    s.mode=SurfaceSupportMode::ReferenceKernel;
    s.factor={1.7,0.9,1.2,1.05};
    s.D_reference=fixed_h_density(p,s);
    s.h_reference=p.h; s.Omega_reference.assign(4,1.0);
    s.fnv1a64=surface_support_hash(s);
    const HybridEOS eos=make_poly(100.0,2.0,2.0);
    std::vector<double> Q(4),zero(4,0.0);
    for (std::size_t a=0;a<4;++a) Q[a]=eos.P_cold(s.D_reference[a]);
    SurfacePairRates rates;
    SurfacePairClosure closure;
    CHECK(surface_pressure_pair_reference(p,s,s.D_reference,
                                          s.Omega_reference,Q,zero,zero,zero,
                                          rates,closure),
          "variational reference force failed");
    const double eps=2.0e-6;
    double worst=0.0;
    for (std::size_t a=0;a<4;++a) {
        for (int d=0;d<3;++d) {
            Particles pp=p,pm=p;
            std::vector<double>* vp[3]={&pp.x,&pp.y,&pp.z};
            std::vector<double>* vm[3]={&pm.x,&pm.y,&pm.z};
            (*vp[d])[a]+=eps; (*vm[d])[a]-=eps;
            const double fd=-(fixed_h_internal_energy(pp,s,eos)-
                              fixed_h_internal_energy(pm,s,eos))/(2.0*eps);
            const double force=d==0?rates.dpx[a]:(d==1?rates.dpy[a]:rates.dpz[a]);
            worst=std::max(worst,std::fabs(fd-force)/
                std::max({std::fabs(fd),std::fabs(force),1.0e-14}));
        }
    }
    CHECK(worst<2.0e-8,"discrete-action force FD mismatch %g",worst);
    return worst;
}

double weighted_quantile(std::vector<std::pair<double,double>> v,double q) {
    CHECK(!v.empty() && q>=0.0 && q<=1.0,"bad weighted quantile input");
    std::sort(v.begin(),v.end(),[](const auto& a,const auto& b) {
        return a.first<b.first;
    });
    double total=0.0;
    for (const auto& x:v) total+=x.second;
    const double target=q*total;
    double acc=0.0;
    for (const auto& x:v) {
        acc+=x.second;
        if (acc>=target) return x.first;
    }
    return v.back().first;
}

std::vector<ContactRow> contact_ladder(
        const Particles& A,const SurfaceSupportState& SA,const TOVStar& starA,
        const Particles& B,const SurfaceSupportState& SB,const TOVStar& starB) {
    std::vector<double> face_h;
    for (std::size_t a=0;a<A.n();++a)
        if (A.rb[a]>starA.Rbar-2.0*SA.h_reference[a] &&
            A.x[a]/std::max(A.rb[a],1.0e-300)>0.8)
            face_h.push_back(SA.h_reference[a]);
    for (std::size_t b=0;b<B.n();++b)
        if (B.rb[b]>starB.Rbar-2.0*SB.h_reference[b] &&
            B.x[b]/std::max(B.rb[b],1.0e-300)<-0.8)
            face_h.push_back(SB.h_reference[b]);
    CHECK(!face_h.empty(),"no facing surface particles for contact arm");
    std::sort(face_h.begin(),face_h.end());
    const double hface=face_h[face_h.size()/2];
    const double gap_h[4]={2.0,1.0,0.0,-1.0};
    const double mt=compensated_sum(A.m)+compensated_sum(B.m);
    std::vector<ContactRow> out;
    for (double gh:gap_h) {
        const double sep=starA.Rbar+starB.Rbar+gh*hface;
        std::vector<std::pair<double,double>> ratios;
        double maffected=0.0,mover10=0.0,weighted=0.0,rmax=1.0;
        for (std::size_t a=0;a<A.n();++a) {
            const double h=SA.h_reference[a],support=2.0*h;
            double other=0.0;
            for (std::size_t b=0;b<B.n();++b) {
                const double dx=A.x[a]-B.x[b]-sep;
                const double dy=A.y[a]-B.y[b],dz=A.z[a]-B.z[b];
                const double r=std::sqrt(dx*dx+dy*dy+dz*dz);
                if (r<support) other+=B.m[b]*kernelW(r/h,h);
            }
            if (other>0.0) {
                const double ratio=1.0+SA.factor[a]*other/SA.D_reference[a];
                ratios.emplace_back(ratio,A.m[a]);
                maffected+=A.m[a]; weighted+=A.m[a]*ratio;
                if (ratio>1.10) mover10+=A.m[a];
                rmax=std::max(rmax,ratio);
            }
        }
        for (std::size_t b=0;b<B.n();++b) {
            const double h=SB.h_reference[b],support=2.0*h;
            double other=0.0;
            for (std::size_t a=0;a<A.n();++a) {
                const double dx=B.x[b]+sep-A.x[a];
                const double dy=B.y[b]-A.y[a],dz=B.z[b]-A.z[a];
                const double r=std::sqrt(dx*dx+dy*dy+dz*dz);
                if (r<support) other+=A.m[a]*kernelW(r/h,h);
            }
            if (other>0.0) {
                const double ratio=1.0+SB.factor[b]*other/SB.D_reference[b];
                ratios.emplace_back(ratio,B.m[b]);
                maffected+=B.m[b]; weighted+=B.m[b]*ratio;
                if (ratio>1.10) mover10+=B.m[b];
                rmax=std::max(rmax,ratio);
            }
        }
        ContactRow row;
        row.gap_over_h=gh; row.affected=ratios.size();
        row.affected_M0_fraction=maffected/mt;
        row.over10_M0_fraction=mover10/mt;
        if (!ratios.empty()) {
            row.ratio_mass_weighted_mean=weighted/maffected;
            row.ratio_mass_weighted_median=weighted_quantile(ratios,0.5);
            row.ratio_mass_weighted_p90=weighted_quantile(ratios,0.9);
            row.ratio_max=rmax;
        }
        out.push_back(row);
    }
    return out;
}

} // anonymous namespace

int main() {
    const HybridEOS eos=make_strange_bag(135.0,0.7,100.0,80.0);
    const double rhoc[2]={0.00070086539229175719,0.00074073144136108169};
    const double mass_expected[2]={1.2,1.4};
    TOVStar stars[2];
    for (int s=0;s<2;++s) {
        tov_build(stars[s],eos,rhoc[s],1.0e-9,8000);
        CHECK(relerr(stars[s].M,mass_expected[s])<2.0e-8,
              "TOV mass arm %d changed: %.17g",s,stars[s].M);
    }

    // Disabled calls are transactional even with deliberately unusable input.
    SurfaceSupportState poison;
    poison.mode=SurfaceSupportMode::ReferenceKernel;
    poison.factor={-7.0,std::numeric_limits<double>::quiet_NaN()};
    poison.D_reference={3.0}; poison.h_reference={4.0};
    poison.Omega_reference={5.0}; poison.fnv1a64=UINT64_C(0x123456789abcdef0);
    const SurfaceSupportState before=poison;
    SurfaceSupportOptions disabled;
    SurfaceSupportCalibration off_report;
    Particles empty;
    CHECK(calibrate_surface_support(empty,{}, {},eos,disabled,poison,off_report),
          "disabled calibration rejected");
    CHECK(off_report.default_off_noop && off_report.valid &&
          state_bits_equal(poison,before),"default-off state was touched");

    const int targets[4]={512,1000,2000,4000};
    std::vector<LadderRow> ladder;
    SurfaceSupportState production_state[2];
    Particles production_particles[2];
    SurfaceSupportCalibration production_report[2];
    SurfaceSupportState contact_state[2];
    Particles contact_particles[2];
    for (int s=0;s<2;++s) {
        for (int ni=0;ni<4;++ni) {
            Particles p=make_particles(stars[s],targets[ni],50.0);
            SurfaceSupportOptions opt;
            opt.enabled=true; opt.nngb=50.0; opt.hmax=0.5*stars[s].Rbar;
            SurfaceSupportState state;
            SurfaceSupportCalibration report;
            CHECK(calibrate_tov_surface_support(stars[s],p,opt,state,report),
                  "surface calibration failed M=%g target=%d",mass_expected[s],targets[ni]);
            CHECK(report.valid && report.baryon_mass_exact &&
                  report.particle_state_immutable &&
                  report.corrected_pressure_nonnegative &&
                  report.corrected_negative_pressure_particles==0 &&
                  report.corrected_D_reference_l2<4.0e-16 &&
                  report.corrected_D_reference_linf<4.0e-16,
                  "corrected reference gate failed M=%g target=%d: sub=%zu l2=%g linf=%g",
                  mass_expected[s],targets[ni],
                  report.corrected_negative_pressure_particles,
                  report.corrected_D_reference_l2,
                  report.corrected_D_reference_linf);
            CHECK(report.raw_negative_pressure_particles>0 &&
                  report.raw_negative_pressure_M0_fraction>0.05,
                  "test did not expose raw surface deficit M=%g target=%d",
                  mass_expected[s],targets[ni]);
            const double m0=compensated_sum(p.m);
            CHECK(relerr(m0,stars[s].M0)<3.0e-15,
                  "baryon quadrature changed M=%g target=%d rel=%g",
                  mass_expected[s],targets[ni],relerr(m0,stars[s].M0));
            CHECK(state.fnv1a64==surface_support_hash(state),
                  "surface state hash mismatch");

            LadderRow row;
            row.mass=mass_expected[s]; row.target=targets[ni]; row.realized=p.n();
            row.m0_rel=relerr(m0,stars[s].M0);
            row.raw_sub_m0=report.raw_negative_pressure_M0_fraction;
            row.corrected_sub_m0=report.corrected_negative_pressure_M0_fraction;
            row.raw_l2=report.raw_D_reference_l2;
            row.corrected_l2=report.corrected_D_reference_l2;
            row.factor_min=report.factor_min; row.factor_max=report.factor_max;
            row.surface_factor_min=report.surface_factor_min;
            row.surface_factor_max=report.surface_factor_max;
            ladder.push_back(row);
            if (ni==1) {
                contact_state[s]=state;
                contact_particles[s]=p;
            }
            if (ni==3) {
                production_state[s]=state;
                production_particles[s]=p;
                production_report[s]=report;
            }
        }
    }

    // A fixed support factor is not a floor: homogeneous expansion changes
    // the kernel sum by lambda^-3 and must expose the cohesive EOS branch.
    std::size_t expanded_negative=0,compressed_nonpositive=0;
    double expanded_min_ratio=1.0e300;
    const double expansion=1.10,compression=0.95;
    Particles deform=production_particles[0];
    deform.h=production_state[0].h_reference;
    for (std::size_t a=0;a<deform.n();++a) {
        const double psi=stars[0].psi_at(deform.rb[a]);
        const double ps2=psi*psi,ps6=ps2*ps2*ps2;
        double De=0.0,Oe=0.0,Dc=0.0,Oc=0.0;
        const double raw_e=raw_sum_at(deform,a,expansion);
        const double raw_c=raw_sum_at(deform,a,compression);
        CHECK(surface_density_terms(production_state[0],a,raw_e,0.0,
                                    expansion*deform.h[a],true,De,Oe) &&
              surface_density_terms(production_state[0],a,raw_c,0.0,
                                    compression*deform.h[a],true,Dc,Oc),
              "deformation density evaluation failed");
        const double rhoe=De/ps6,rhocmp=Dc/ps6;
        expanded_min_ratio=std::min(expanded_min_ratio,rhoe/eos.surface_rho());
        if (eos.P_cold(rhoe)<0.0) ++expanded_negative;
        if (!(eos.P_cold(rhocmp)>eos.P_cold(stars[0].rho_at(deform.rb[a]))))
            ++compressed_nonpositive;
    }
    CHECK(expanded_negative>0 && expanded_min_ratio<1.0,
          "negative-pressure branch was hidden after expansion");
    CHECK(compressed_nonpositive==0,
          "homogeneous compression failed to raise cold pressure for %zu particles",
          compressed_nonpositive);

    const SurfacePairClosure pair_closure=
        certify_pairs(production_particles[0],production_state[0],stars[0]);
    const SurfacePairClosure unequal_pair_closure=certify_unequal_pair_closure();
    const double variational_force_fd_rel=certify_variational_force_fd();
    const StaticBalance balance[2]={
        corrected_static_balance(production_particles[0],production_state[0],stars[0]),
        corrected_static_balance(production_particles[1],production_state[1],stars[1])};

    // Artifact payload is sufficient by itself; no recalibration from a later
    // common/binary metric is permitted.  Corruption must fail atomically.
    std::vector<unsigned char> payload;
    CHECK(serialize_surface_support(production_state[0],payload) && !payload.empty(),
          "surface sidecar serialization failed");
    SurfaceSupportState roundtrip;
    CHECK(deserialize_surface_support(payload.data(),payload.size(),roundtrip) &&
          state_bits_equal(roundtrip,production_state[0]),
          "surface sidecar round trip changed state");
    std::vector<unsigned char> corrupt=payload;
    corrupt[corrupt.size()/2]^=0x01;
    SurfaceSupportState atomic=roundtrip,before_atomic=atomic;
    CHECK(!deserialize_surface_support(corrupt.data(),corrupt.size(),atomic) &&
          state_bits_equal(atomic,before_atomic),
          "corrupt surface payload was accepted or changed destination");

    const std::vector<ContactRow> contact=contact_ladder(
        contact_particles[0],contact_state[0],stars[0],
        contact_particles[1],contact_state[1],stars[1]);
    // The HCP boundary phase can move a handful of exactly-on-support pairs
    // when -march=native enables FMA.  Require the invariant signal instead:
    // nonzero overcount at geometric touch and a large mass-weighted overcount
    // after one smoothing length of overlap.  The admission verdict is not
    // based on a particular lattice particle landing just above 10% at touch.
    CHECK(contact.size()==4 && contact[2].affected>0 &&
          contact[2].ratio_max>1.05 &&
          contact[3].ratio_mass_weighted_p90>1.20,
          "manufactured contact did not expose fixed-support overcount: size=%zu affected=%zu touch_p90=%.17g touch_max=%.17g overlap_p90=%.17g",
          contact.size(),contact.size()>2?contact[2].affected:0,
          contact.size()>2?contact[2].ratio_mass_weighted_p90:0.0,
          contact.size()>2?contact[2].ratio_max:0.0,
          contact.size()>3?contact[3].ratio_mass_weighted_p90:0.0);
    CHECK(!surface_support_admissible(
              production_state[0],SurfaceSupportUse::MultipleBodyOrContact) &&
          surface_support_admissible(
              production_state[0],SurfaceSupportUse::IsolatedSingleFreeSurface),
          "surface admission gate has wrong scope");

    std::printf("{\n");
    std::printf("  \"status\": \"PASS_ISOLATED_ONLY\",\n");
    std::printf("  \"method\": \"immutable_reference_kernel_support_variational_gradh\",\n");
    std::printf("  \"module_default_off_transactional\": true,\n");
    std::printf("  \"rho_or_pressure_clipping\": false,\n");
    std::printf("  \"rho_surface\": %.17g,\n",eos.surface_rho());
    std::printf("  \"resolution_ladder\": [\n");
    for (std::size_t i=0;i<ladder.size();++i) {
        const LadderRow& r=ladder[i];
        std::printf("    {\"M\": %.1f, \"N_target\": %d, \"N\": %zu, "
                    "\"M0_rel\": %.17g, \"raw_subsurface_M0_fraction\": %.17g, "
                    "\"corrected_subsurface_M0_fraction\": %.17g, "
                    "\"raw_D_l2\": %.17g, \"corrected_D_l2\": %.17g, "
                    "\"factor_min\": %.17g, \"factor_max\": %.17g, "
                    "\"surface_factor_min\": %.17g, \"surface_factor_max\": %.17g}%s\n",
                    r.mass,r.target,r.realized,r.m0_rel,r.raw_sub_m0,
                    r.corrected_sub_m0,r.raw_l2,r.corrected_l2,
                    r.factor_min,r.factor_max,r.surface_factor_min,
                    r.surface_factor_max,(i+1==ladder.size())?"":",");
    }
    std::printf("  ],\n");
    std::printf("  \"metastable_branch\": {\"expansion\": %.17g, "
                "\"negative_particles\": %zu, \"min_rho_over_rho_surface\": %.17g},\n",
                expansion,expanded_negative,expanded_min_ratio);
    std::printf("  \"pair_closure\": {\"pairs\": %llu, "
                "\"linear_rel\": %.17g, \"angular_rel\": %.17g, "
                "\"energy_rel\": %.17g, \"max_pair_radial_torque_rel\": %.17g},\n",
                static_cast<unsigned long long>(pair_closure.pairs),
                pair_closure.linear_rel,pair_closure.angular_rel,
                pair_closure.energy_rel,pair_closure.max_pair_radial_torque_rel);
    std::printf("  \"unequal_mass_pair_closure\": {\"pairs\": %llu, "
                "\"linear_rel\": %.17g, \"angular_rel\": %.17g, "
                "\"energy_rel\": %.17g, \"max_pair_radial_torque_rel\": %.17g},\n",
                static_cast<unsigned long long>(unequal_pair_closure.pairs),
                unequal_pair_closure.linear_rel,unequal_pair_closure.angular_rel,
                unequal_pair_closure.energy_rel,
                unequal_pair_closure.max_pair_radial_torque_rel);
    std::printf("  \"fixed_h_discrete_action_force_fd_rel\": %.17g,\n",
                variational_force_fd_rel);
    std::printf("  \"corrected_static_balance\": ["
                "{\"M\": 1.2, \"l2\": %.17g, \"radial_signed_mass_weighted\": %.17g}, "
                "{\"M\": 1.4, \"l2\": %.17g, \"radial_signed_mass_weighted\": %.17g}],\n",
                balance[0].l2,balance[0].radial_signed_mass_weighted,
                balance[1].l2,balance[1].radial_signed_mass_weighted);
    std::printf("  \"artifact_sidecar_roundtrip_bit_identity\": true,\n");
    std::printf("  \"artifact_sidecar_corruption_rejected_atomically\": true,\n");
    std::printf("  \"manufactured_two_surface_contact\": [\n");
    for (std::size_t i=0;i<contact.size();++i) {
        const ContactRow& r=contact[i];
        std::printf("    {\"gap_over_h_surface\": %.17g, \"affected_particles\": %zu, "
                    "\"affected_M0_fraction\": %.17g, \"over_10pct_M0_fraction\": %.17g, "
                    "\"D_over_isolated_mean\": %.17g, \"D_over_isolated_median\": %.17g, "
                    "\"D_over_isolated_p90\": %.17g, \"D_over_isolated_max\": %.17g}%s\n",
                    r.gap_over_h,r.affected,r.affected_M0_fraction,
                    r.over10_M0_fraction,r.ratio_mass_weighted_mean,
                    r.ratio_mass_weighted_median,r.ratio_mass_weighted_p90,
                    r.ratio_max,(i+1==contact.size())?"":",");
    }
    std::printf("  ],\n");
    std::printf("  \"merger_production_admission\": \"REFUSED\",\n");
    std::printf("  \"merger_refusal_reason\": "
                "\"fixed isolated C_a double-counts support filled by the other body; dynamic C(x) with all action derivatives is required\",\n");
    std::printf("  \"production_default_off_bit_identity_certified\": false,\n");
    std::printf("  \"production_hold_certified\": false,\n");
    std::printf("  \"production_hold_reason\": "
                "\"requires default-off driver/state integration and >=2 radial periods\"\n");
    std::printf("}\n");
    return 0;
}
