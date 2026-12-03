#include "xcfc_binary_relax.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <vector>

namespace {

using xcfc::BinaryRelaxEvaluation;
using xcfc::BinaryRelaxOptions;
using xcfc::BinaryRelaxParticles;

bool bits(double a,double b) {
    unsigned long long x=0,y=0;
    std::memcpy(&x,&a,sizeof x); std::memcpy(&y,&b,sizeof y);
    return x==y;
}

BinaryRelaxParticles fixture(double angle,double tx,double ty,bool perturb) {
    BinaryRelaxParticles p;
    p.nA=4;
    const std::array<std::array<double,3>,8> base={{
        {{-2.4,-.4,0}},{{-1.6,-.4,0}},{{-2.4,.4,0}},{{-1.6,.4,0}},
        {{ 1.6,-.4,0}},{{ 2.4,-.4,0}},{{ 1.6,.4,0}},{{ 2.4,.4,0}} }};
    const double c=std::cos(angle),s=std::sin(angle);
    for (std::size_t a=0;a<base.size();++a) {
        double x=base[a][0],y=base[a][1];
        if (perturb) {
            const double sign=(a%2)?1.0:-1.0;
            x+=sign*(.12+.01*a); y-=sign*(.07-.004*a);
        }
        p.x.push_back(c*x-s*y+tx); p.y.push_back(s*x+c*y+ty);
        p.z.push_back(perturb?.015*static_cast<double>(static_cast<int>(a%3)-1):0.0);
        p.m.push_back(1.0+.1*static_cast<double>(a%2));
        p.support.push_back(.6);
    }
    return p;
}

struct Manufactured {
    BinaryRelaxParticles target;
    int calls=0;
    int fail_after=-1;
    bool operator()(const BinaryRelaxParticles& p,bool,
                    BinaryRelaxEvaluation& e) {
        ++calls;
        if (fail_after>0 && calls>=fail_after) { e.failure="injected"; return false; }
        const std::size_t n=p.size();
        e.ax.resize(n);e.ay.resize(n);e.az.resize(n);e.scale.assign(n,1.0);
        // Uniform group accelerations are intentionally present.  The target
        // has the same mass centroids, so only internal offsets are relaxed.
        for (std::size_t a=0;a<n;++a) {
            const double bx=(a<p.nA)?+.031:-.027;
            const double by=(a<p.nA)?-.017:+.013;
            e.ax[a]=-(p.x[a]-target.x[a])+bx;
            e.ay[a]=-(p.y[a]-target.y[a])+by;
            e.az[a]=-(p.z[a]-target.z[a]);
        }
        return true;
    }
};

double shape_error(const BinaryRelaxParticles& p,const BinaryRelaxParticles& q) {
    double v=0.0;
    for (std::size_t a=0;a<p.size();++a) {
        const double dx=p.x[a]-q.x[a],dy=p.y[a]-q.y[a],dz=p.z[a]-q.z[a];
        v=std::max(v,std::sqrt(dx*dx+dy*dy+dz*dz));
    }
    return v;
}

void rigid_transform(BinaryRelaxParticles& p,double angle,
                     const double axis_in[3],const double shift[3]) {
    const double an=std::sqrt(axis_in[0]*axis_in[0]+axis_in[1]*axis_in[1]+
                              axis_in[2]*axis_in[2]);
    const double k[3]={axis_in[0]/an,axis_in[1]/an,axis_in[2]/an};
    const double c=std::cos(angle),s=std::sin(angle);
    for(std::size_t a=0;a<p.size();++a) {
        const double q[3]={p.x[a],p.y[a],p.z[a]};
        const double kd=k[0]*q[0]+k[1]*q[1]+k[2]*q[2];
        const double kx[3]={k[1]*q[2]-k[2]*q[1],
                            k[2]*q[0]-k[0]*q[2],
                            k[0]*q[1]-k[1]*q[0]};
        p.x[a]=c*q[0]+s*kx[0]+(1.0-c)*kd*k[0]+shift[0];
        p.y[a]=c*q[1]+s*kx[1]+(1.0-c)*kd*k[1]+shift[1];
        p.z[a]=c*q[2]+s*kx[2]+(1.0-c)*kd*k[2]+shift[2];
    }
}

BinaryRelaxParticles swap_equal_groups(const BinaryRelaxParticles& p) {
    BinaryRelaxParticles q;
    q.nA=p.size()-p.nA;
    auto take=[&](std::size_t a) {
        q.x.push_back(p.x[a]);q.y.push_back(p.y[a]);q.z.push_back(p.z[a]);
        q.m.push_back(p.m[a]);q.support.push_back(p.support[a]);
    };
    for(std::size_t a=p.nA;a<p.size();++a)take(a);
    for(std::size_t a=0;a<p.nA;++a)take(a);
    return q;
}

bool object_bits(const BinaryRelaxParticles& a,const BinaryRelaxParticles& b) {
    if (a.nA!=b.nA || a.size()!=b.size()) return false;
    for (std::size_t i=0;i<a.size();++i)
        if (!bits(a.x[i],b.x[i])||!bits(a.y[i],b.y[i])||
            !bits(a.z[i],b.z[i])||!bits(a.m[i],b.m[i])||
            !bits(a.support[i],b.support[i])) return false;
    return true;
}

} // namespace

int main() {
    std::cout<<std::setprecision(17);
    BinaryRelaxOptions o;
    o.max_iterations=4000; o.fresh_metric_every=7; o.required_fresh_passes=2;
    o.dt_initial=.02; o.dt_max=.25; o.residual_tol=2e-11;
    o.absolute_acceleration_tol=2e-11;

    BinaryRelaxParticles target=fixture(0.0,0.0,0.0,false);
    BinaryRelaxParticles p=fixture(0.0,0.0,0.0,true);
    // Give target the exact perturbed mass centroids: the constrained problem
    // has a unique shape target without translating either star.
    auto match_centroid=[](BinaryRelaxParticles& q,const BinaryRelaxParticles& ref,
                           std::size_t lo,std::size_t hi) {
        auto c=[&](const BinaryRelaxParticles& z,double out[3]) {
            long double m=0,x=0,y=0,w=0;
            for (std::size_t a=lo;a<hi;++a) { m+=z.m[a];x+=z.m[a]*z.x[a];
                y+=z.m[a]*z.y[a];w+=z.m[a]*z.z[a]; }
            out[0]=x/m;out[1]=y/m;out[2]=w/m;
        };
        double a[3],b[3];c(q,a);c(ref,b);
        for (std::size_t i=lo;i<hi;++i) {q.x[i]+=b[0]-a[0];q.y[i]+=b[1]-a[1];q.z[i]+=b[2]-a[2];}
    };
    match_centroid(target,p,0,p.nA);match_centroid(target,p,p.nA,p.size());
    const std::vector<double> mass0=p.m;
    Manufactured eval{target};
    const auto r=xcfc::relax_binary_common_metric(p,std::ref(eval),o);
    const double err=shape_error(p,target);
    bool massbits=true;for(std::size_t i=0;i<p.size();++i)massbits&=bits(p.m[i],mass0[i]);

    // Rotation + translation covariance of the complete nonlinear relaxer.
    const double ang=.371,axis[3]={.3,.4,.8660254037844386};
    const double shift[3]={3.125,-1.75,.625};
    BinaryRelaxParticles qt=fixture(0.0,0.0,0.0,false);
    BinaryRelaxParticles pr=fixture(0.0,0.0,0.0,true);
    rigid_transform(qt,ang,axis,shift);rigid_transform(pr,ang,axis,shift);
    match_centroid(qt,pr,0,pr.nA);match_centroid(qt,pr,pr.nA,pr.size());
    Manufactured er{qt};
    const auto rr=xcfc::relax_binary_common_metric(pr,std::ref(er),o);
    const double err_rot=shape_error(pr,qt);

    // Equal-size A/B label swap.  Group bulk acceleration changes with the
    // label in the manufactured evaluator, but the internal root must not.
    BinaryRelaxParticles ps=swap_equal_groups(fixture(0.0,0.0,0.0,true));
    BinaryRelaxParticles qs=swap_equal_groups(target);
    match_centroid(qs,ps,0,ps.nA);match_centroid(qs,ps,ps.nA,ps.size());
    Manufactured es{qs};
    const auto rs=xcfc::relax_binary_common_metric(ps,std::ref(es),o);
    const double err_swap=shape_error(ps,qs);

    // Transactional rollback after a nontrivial attempted trajectory.
    BinaryRelaxParticles bad=fixture(0.0,0.0,0.0,true),bad0=bad;
    BinaryRelaxParticles badtarget=target;
    Manufactured ef{badtarget,0,4};
    const auto rf=xcfc::relax_binary_common_metric(bad,std::ref(ef),o);
    const bool rollback=object_bits(bad,bad0);

    // Malformed input also refuses without mutation.
    BinaryRelaxParticles invalid=bad0,invalid0=invalid;
    invalid.support.pop_back();
    const BinaryRelaxParticles malformed=invalid;
    Manufactured ei{target};
    const auto ri=xcfc::relax_binary_common_metric(invalid,std::ref(ei),o);
    const bool invalid_rollback=(invalid.support.size()==malformed.support.size() &&
                                 invalid.x==malformed.x);

    // Independent finite-difference Jacobian check for the canonical-force
    // adapter.  Choose a cold law with constant c_s^2:
    // h(W)=h_ref W^{-cs2}, so s=psi^2 h_ref W^(1-cs2) vhat exactly.
    const double psi=1.31,al=.77,href=1.18,cs2=.37;
    const double u[3]={.21,-.13,.08},du[3]={.031,.017,-.023};
    const double epsfd=1e-6;
    auto canonical=[&](const double q[3],double s[3]) {
        const double q2=q[0]*q[0]+q[1]*q[1]+q[2]*q[2];
        const double W=1.0/std::sqrt(1.0-q2);
        const double h=href*std::pow(W,-cs2);
        for(int k=0;k<3;++k)s[k]=psi*psi*h*W*q[k];
    };
    double up[3],um[3],sp[3],sm[3],ds[3],dw[3];
    for(int k=0;k<3;++k){up[k]=u[k]+epsfd*du[k];um[k]=u[k]-epsfd*du[k];}
    canonical(up,sp);canonical(um,sm);
    for(int k=0;k<3;++k)ds[k]=(sp[k]-sm[k])/(2.0*epsfd);
    const double W0=1.0/std::sqrt(1.0-(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]));
    const double h0=href*std::pow(W0,-cs2);
    const bool adapter_ok=xcfc::canonical_force_to_coordinate_acceleration(
        psi,al,h0,cs2,u,ds,dw);
    double adapter_rel=0.0;
    for(int k=0;k<3;++k) {
        const double truth=al/(psi*psi)*du[k];
        adapter_rel=std::max(adapter_rel,std::abs(dw[k]-truth)/
            std::max(1e-14,std::abs(truth)));
    }

    // Full advected derivative against an independently differenced trajectory
    // with evolving D*, psi, alpha, beta and vhat.
    const double dlnD=.023,dlnpsi=-.017,dal=.011;
    const double db[3]={.007,-.005,.003};
    auto state_at=[&](double t,double sout[3],double wout[3]) {
        const double psit=psi*std::exp(dlnpsi*t);
        const double alt=al+dal*t;
        const double Dt=std::exp(dlnD*t);
        double ut[3];for(int k=0;k<3;++k)ut[k]=u[k]+du[k]*t;
        const double q2=ut[0]*ut[0]+ut[1]*ut[1]+ut[2]*ut[2];
        const double W=1.0/std::sqrt(1.0-q2);
        const double rho=Dt/(std::pow(psit,6)*W);
        const double rho0=1.0/(std::pow(psi,6)*W0);
        const double h=h0*std::pow(rho/rho0,cs2);
        for(int k=0;k<3;++k) {
            const double beta=db[k]*t;
            sout[k]=psit*psit*h*W*ut[k];
            wout[k]=alt/(psit*psit)*ut[k]-beta;
        }
    };
    double sap[3],sam[3],wap[3],wam[3],dsa[3],dwa[3];
    state_at(epsfd,sap,wap);state_at(-epsfd,sam,wam);
    for(int k=0;k<3;++k)dsa[k]=(sap[k]-sam[k])/(2*epsfd);
    const bool adv_ok=xcfc::canonical_force_to_coordinate_acceleration_advected(
        psi,al,h0,cs2,u,dsa,dlnD,dlnpsi,dal,db,dwa);
    double adv_rel=0.0;
    for(int k=0;k<3;++k) {
        const double truth=(wap[k]-wam[k])/(2*epsfd);
        adv_rel=std::max(adv_rel,std::abs(dwa[k]-truth)/
            std::max(1e-14,std::abs(truth)));
    }

    const bool pass=r.converged&&r.committed&&massbits&&r.mass_bit_identity&&
        r.group_membership_identity&&err<5e-10&&rr.converged&&err_rot<5e-10&&
        rs.converged&&err_swap<5e-10&&
        !rf.converged&&!rf.committed&&rollback&&!ri.input_valid&&invalid_rollback&&
        adapter_ok&&adapter_rel<2e-9&&adv_ok&&adv_rel<3e-9;
    std::cout<<"binary_relax_converged="<<r.converged
             <<" iterations="<<r.iterations<<" residual="<<r.final.residual_rel
             <<" shape_error="<<err<<" mass_bit_identity="<<massbits<<"\n";
    std::cout<<"binary_relax_covariant="<<rr.converged
             <<" rotated_shape_error="<<err_rot
             <<" residual="<<rr.final.residual_rel
             <<" label_swap="<<rs.converged
             <<" label_swap_error="<<err_swap<<"\n";
    std::cout<<"binary_relax_failure_rollback="<<rollback
             <<" injected_stop="<<rf.stop_reason
             <<" invalid_rollback="<<invalid_rollback<<"\n";
    std::cout<<"binary_relax_canonical_adapter="<<adapter_ok
             <<" fd_rel="<<adapter_rel
             <<" advected="<<adv_ok<<" advected_fd_rel="<<adv_rel<<"\n";
    std::cout<<"XCFC_BINARY_RELAX "<<(pass?"PASS":"FAIL")<<"\n";
    return pass?0:1;
}
