#include "xcfc_rr_bt.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace xcfc::rr_bt;

namespace {

constexpr double PI = 3.141592653589793238462643383279502884;

Vec3 add(Vec3 a,Vec3 b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
Vec3 sub(Vec3 a,Vec3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
Vec3 mul(double s,Vec3 a){return {s*a.x,s*a.y,s*a.z};}
double dot(Vec3 a,Vec3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
Vec3 cross(Vec3 a,Vec3 b){return {a.y*b.z-a.z*b.y,
    a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
double norm(Vec3 a){return std::sqrt(std::max(0.0,dot(a,a)));}
double rel(double a,double b,double floor=1e-300){return std::fabs(a-b)/
    std::max({floor,std::fabs(a),std::fabs(b)});}
double rel(Vec3 a,Vec3 b,double floor=1e-300){return norm(sub(a,b))/
    std::max({floor,norm(a),norm(b)});}

struct Checks {
    int failed=0;
    void check(bool ok,const std::string& name,double value=0.0,
               double limit=0.0){
        std::cout<<(ok?"PASS ":"FAIL ")<<name;
        if(value!=0.0||limit!=0.0)
            std::cout<<" value="<<std::setprecision(12)<<value
                     <<" limit="<<limit;
        std::cout<<"\n";
        if(!ok)++failed;
    }
};

struct Orbit {
    double m1=.7,m2=1.1,a=5.0,e=0.0;
    double M()const{return m1+m2;}
    double mu()const{return m1*m2/M();}
    double omega()const{return std::sqrt(M()/(a*a*a));}
    double period()const{return 2.0*PI/omega();}
};

struct OrbitState {std::vector<double> weight;std::vector<Vec3> x,w;Stf3 q{};};

Stf3 point_quadrupole(double mu,Vec3 r){
    const double r2=dot(r,r),tr=mu*r2/3.0;
    return {mu*r.x*r.x-tr,mu*r.y*r.y-tr,mu*r.z*r.z-tr,
            mu*r.x*r.y,mu*r.x*r.z,mu*r.y*r.z};
}

OrbitState orbit_state(const Orbit& o,double t){
    const double n=o.omega();
    double E=n*t;
    if(o.e!=0.0){
        const double mean=n*t;
        for(int k=0;k<24;++k){
            const double f=E-o.e*std::sin(E)-mean;
            E-=f/(1.0-o.e*std::cos(E));
        }
    }
    const double ce=std::cos(E),se=std::sin(E);
    const double fac=std::sqrt(1.0-o.e*o.e);
    const Vec3 r{o.a*(ce-o.e),o.a*fac*se,0.0};
    const double Edot=n/(1.0-o.e*ce);
    const Vec3 v{-o.a*se*Edot,o.a*fac*ce*Edot,0.0};
    OrbitState s;
    s.weight={o.m1,o.m2};
    s.x={mul(-o.m2/o.M(),r),mul(o.m1/o.M(),r)};
    s.w={mul(-o.m2/o.M(),v),mul(o.m1/o.M(),v)};
    s.q=point_quadrupole(o.mu(),r);
    return s;
}

AcceptedSource source(long long step,double t,double mass,Vec3 dip,Stf3 q){
    AcceptedSource s;s.accepted_step=step;s.source_step=step;
    s.source_age_steps=0;s.source_consistent=true;s.t=t;s.mass=mass;
    s.dipole_box=dip;s.quadrupole_box=q;return s;
}

AcceptedSource source_from_points(long long step,double t,
                                  const std::vector<double>& w,
                                  const std::vector<Vec3>& x){
    long double m=0,dx=0,dy=0,dz=0,xx=0,yy=0,zz=0,xy=0,xz=0,yz=0;
    for(std::size_t i=0;i<w.size();++i){
        const long double wi=w[i],px=x[i].x,py=x[i].y,pz=x[i].z;
        const long double r2=px*px+py*py+pz*pz,tr=r2/3;
        m+=wi;dx+=wi*px;dy+=wi*py;dz+=wi*pz;
        xx+=wi*(px*px-tr);yy+=wi*(py*py-tr);zz+=wi*(pz*pz-tr);
        xy+=wi*px*py;xz+=wi*px*pz;yz+=wi*py*pz;
    }
    return source(step,t,double(m),{double(dx),double(dy),double(dz)},
        {double(xx),double(yy),double(zz),double(xy),double(xz),double(yz)});
}

SameSourceAction identity_action(std::uint64_t frame_id,long long step,
                                 const std::vector<double>& weight,
                                 const std::vector<Vec3>& x,
                                 const std::vector<Vec3>& w){
    SameSourceAction a;a.frame_id=frame_id;a.accepted_step=step;
    a.source_step=step;a.source_age_steps=0;a.source_consistent=true;
    a.source_weight=weight;a.source_position_box=x;
    a.canonical_position_box=x;a.canonical_velocity_box=w;
    a.row_offset.resize(weight.size()+1);a.entry.resize(weight.size());
    for(std::size_t i=0;i<weight.size();++i){a.row_offset[i]=i;
        a.entry[i]={i,1.0};}
    a.row_offset.back()=weight.size();return a;
}

Stf3 stf_aa(Vec3 a,double mass){
    const double tr=mass*dot(a,a)/3.0;
    return {mass*a.x*a.x-tr,mass*a.y*a.y-tr,mass*a.z*a.z-tr,
            mass*a.x*a.y,mass*a.x*a.z,mass*a.y*a.z};
}
Stf3 qadd(Stf3 a,Stf3 b){return {a.xx+b.xx,a.yy+b.yy,a.zz+b.zz,
    a.xy+b.xy,a.xz+b.xz,a.yz+b.yz};}

using Mat=std::array<std::array<double,3>,3>;
Vec3 rot(const Mat& r,Vec3 a){return {
    r[0][0]*a.x+r[0][1]*a.y+r[0][2]*a.z,
    r[1][0]*a.x+r[1][1]*a.y+r[1][2]*a.z,
    r[2][0]*a.x+r[2][1]*a.y+r[2][2]*a.z};}
Stf3 rot(const Mat& r,const Stf3& q){
    double a[3][3]={{q.xx,q.xy,q.xz},{q.xy,q.yy,q.yz},{q.xz,q.yz,q.zz}};
    double b[3][3]{};
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)
        for(int k=0;k<3;++k)for(int l=0;l<3;++l)
            b[i][j]+=r[i][k]*a[k][l]*r[j][l];
    return {b[0][0],b[1][1],b[2][2],b[0][1],b[0][2],b[1][2]};
}
Mat rotation(){
    Vec3 n{.3,-.4,.8660254037844386};n=mul(1.0/norm(n),n);
    const double a=.713,c=std::cos(a),s=std::sin(a),v=1-c;
    return {{{c+n.x*n.x*v,n.x*n.y*v-n.z*s,n.x*n.z*v+n.y*s},
             {n.y*n.x*v+n.z*s,c+n.y*n.y*v,n.y*n.z*v-n.x*s},
             {n.z*n.x*v-n.y*s,n.z*n.y*v+n.x*s,c+n.z*n.z*v}}};
}
bool same_bits(double a,double b){return std::memcmp(&a,&b,sizeof(double))==0;}
bool same_bits(Vec3 a,Vec3 b){return same_bits(a.x,b.x)&&same_bits(a.y,b.y)&&same_bits(a.z,b.z);}

void test_fail_closed(Checks& c){
    InertialFrame f;f.id=1001;Module m(f);Orbit o;auto z=orbit_state(o,0);
    AcceptedSource bad=source(0,0,o.M(),{},z.q);bad.source_age_steps=1;
    c.check(m.accept_endpoint(bad).code==AcceptCode::stale_source,
            "stale source refused");
    bad=source(0,0,o.M(),{},z.q);bad.source_consistent=false;
    c.check(m.accept_endpoint(bad).code==AcceptCode::inconsistent_source,
            "inconsistent source refused");
    bad=source(0,0,o.M(),{},z.q);bad.quadrupole_box.zz+=1e-3;
    c.check(m.accept_endpoint(bad).code==AcceptCode::non_stf_source,
            "non-STF source refused");
    c.check(m.accept_endpoint(source(0,0,o.M(),{},z.q)).code==
            AcceptCode::warming_up,"valid source accepted after refusals");
    c.check(m.accept_endpoint(source(2,1,o.M(),{},z.q)).code==
            AcceptCode::noncontiguous_step,"noncontiguous source refused");
    InertialFrame fo;fo.id=1005;Module overflow(fo);
    c.check(overflow.accept_endpoint(source(
                std::numeric_limits<long long>::max(),0,o.M(),{},z.q)).code==
                AcceptCode::warming_up &&
            overflow.accept_endpoint(source(
                std::numeric_limits<long long>::min(),1,o.M(),{},z.q)).code==
                AcceptCode::noncontiguous_step,
            "accepted-step overflow refused without arithmetic overflow");

    Config cr;cr.max_dt_ratio=1.5;InertialFrame fr;fr.id=1002;Module ratio(fr,cr);
    AcceptCode rc=AcceptCode::warming_up;double t=0;
    for(int i=0;i<13;++i){if(i)t+=(i==7?2.0:1.0);auto s=orbit_state(o,t);
        rc=ratio.accept_endpoint(source(i,t,o.M(),{},s.q)).code;
        if(rc==AcceptCode::timestep_ratio_exceeded)break;}
    c.check(rc==AcceptCode::timestep_ratio_exceeded,
            "accepted-time ratio fail-closed");

    Config ce;ce.max_relative_derivative_disagreement=1e-12;
    InertialFrame fe;fe.id=1003;Module noisy(fe,ce);AcceptCode ec=AcceptCode::warming_up;
    t=0;int noisy_step=-1;
    for(int i=0;i<13;++i){t+=.7;Stf3 q{std::sin(1.7*t)+.01*(i%2),
        std::cos(1.1*t),0,.2*std::sin(.9*t),0,0};q.zz=-q.xx-q.yy;
        ec=noisy.accept_endpoint(source(i,t,2,{},q)).code;
        if(ec==AcceptCode::derivative_error_exceeded){noisy_step=i;break;}}
    c.check(ec==AcceptCode::derivative_error_exceeded,
            "Q5 control disagreement fail-closed");
    Stf3 qnext{std::sin(1.7*(t+.7)),std::cos(1.1*(t+.7)),0,
               .2*std::sin(.9*(t+.7)),0,0};qnext.zz=-qnext.xx-qnext.yy;
    c.check(noisy.accept_endpoint(source(noisy_step+1,t+.7,2,{},qnext)).code==
            AcceptCode::eligibility_latched,
            "derivative failure permanently latches eligibility");
    std::vector<double> one{1};std::vector<Vec3> x1{{1,0,0}},w1{{0,1,0}};
    c.check(!noisy.evaluate_same_source(identity_action(fe.id,12,one,x1,w1)).valid,
            "force unavailable after derivative refusal");

    InertialFrame fg;fg.id=1004;Module gate(fg);AcceptResult ar;
    const double dt=o.period()/128.0;OrbitState os;
    for(int i=0;i<24;++i){os=orbit_state(o,i*dt);
        ar=gate.accept_endpoint(source(i,i*dt,o.M(),{},os.q));}
    auto good=identity_action(fg.id,23,os.weight,os.x,os.w);
    auto eg=gate.evaluate_same_source(good);
    c.check(ar.code==AcceptCode::ready&&eg.valid,
            "same-source identity action certified");
    auto baryon=good;baryon.source_weight={1.0,1.0};
    c.check(gate.evaluate_same_source(baryon).action_code==
            ActionCode::source_mass_mismatch,
            "unrelated baryon weights refused");
    auto nonadj=good;nonadj.entry[0].coefficient=.9;
    c.check(gate.evaluate_same_source(nonadj).action_code==
            ActionCode::adjoint_partition_failure,
            "non-adjoint constant reproduction refused");
    auto badv=good;badv.canonical_velocity_box[0].x+=.1;
    const auto ev=gate.evaluate_same_source(badv);
    c.check(ev.action_code==ActionCode::source_dipole_rate_mismatch||
            ev.action_code==ActionCode::source_quadrupole_rate_mismatch,
            "source-current inconsistency refused");
}

void test_circular(Checks& c){
    Orbit o;const int nper=360,nstep=3*nper;const double dt=o.period()/nper;
    InertialFrame f;f.id=2001;Module m(f);
    double max_fe=0,max_fj=0,max_wid=0,max_tid=0,max_pid=0,max_qerr=0;
    int warm=0,reject=0,action_reject=0;Evaluation last;
    const double fe=(32.0/5.0)*o.mu()*o.mu()*std::pow(o.a,4)*std::pow(o.omega(),6);
    const double fj=fe/o.omega();
    for(int i=0;i<=nstep;++i){const double t=i*dt;auto s=orbit_state(o,t);
        auto ar=m.accept_endpoint(source(i,t,o.M(),{},s.q));
        if(ar.code==AcceptCode::warming_up){++warm;continue;}
        if(ar.code!=AcceptCode::ready){++reject;continue;}
        auto e=m.evaluate_same_source(identity_action(f.id,i,s.weight,s.x,s.w),1);
        if(!e.valid){++action_reject;continue;}last=e;
        max_fe=std::max(max_fe,rel(e.flux.energy_out,fe));
        max_fj=std::max(max_fj,rel(e.flux.angular_out.z,fj));
        max_wid=std::max(max_wid,e.action_quality.work_identity_relative_error);
        max_tid=std::max(max_tid,e.action_quality.torque_identity_relative_error);
        max_pid=std::max(max_pid,e.action_quality.linear_identity_relative_error);
        max_qerr=std::max(max_qerr,ar.quality.worst_relative_disagreement);
    }
    c.check(warm==8&&reject==0,"circular accepted-endpoint continuity",reject,0);
    c.check(action_reject==0&&last.valid,"circular same-source action continuity",
            action_reject,0);
    c.check(max_fe<3e-5,"circular analytic energy flux",max_fe,3e-5);
    c.check(max_fj<3e-5,"circular analytic angular flux",max_fj,3e-5);
    c.check(max_wid<2e-11,"circular canonical work identity",max_wid,2e-11);
    c.check(max_tid<2e-11,"circular canonical torque identity",max_tid,2e-11);
    c.check(max_pid<2e-11,"circular canonical linear identity",max_pid,2e-11);
    c.check(max_qerr<5e-2,"circular derivative control",max_qerr,5e-2);
    c.check(last.schott.linear_valid,"circular analytic P_Schott eligibility");
}

void test_eccentric(Checks& c){
    Orbit o;o.m1=.6;o.m2=1.0;o.a=8;o.e=.35;
    const int nper=600,norb=6;const double dt=o.period()/nper;
    InertialFrame f;f.id=3001;Module m(f);Ledger led(f.id);
    const auto seam=FluxSeam::quadrupole_only(f.id);
    double eout=0,jout=0;Evaluation first,last,prev;bool have=false;
    double esmin=1e300,esmax=-1e300,jsmin=1e300,jsmax=-1e300,maxq=0;
    int derivative_reject=0,action_reject=0,ledger_reject=0;
    for(int i=0;i<=norb*nper;++i){const double t=i*dt;auto s=orbit_state(o,t);
        auto ar=m.accept_endpoint(source(i,t,o.M(),{},s.q));
        if(ar.code==AcceptCode::warming_up)continue;
        if(ar.code!=AcceptCode::ready){++derivative_reject;continue;}
        maxq=std::max(maxq,ar.quality.worst_relative_disagreement);
        auto e=m.evaluate_same_source(identity_action(f.id,i,s.weight,s.x,s.w));
        if(!e.valid){++action_reject;continue;}
        if(i>=2*nper){
            if(!have){first=e;prev=e;have=true;
                if(led.accept(e,seam).code!=LedgerCode::initialized)++ledger_reject;}
            else {const double h=.5*(e.t-prev.t);
                eout+=h*(e.flux.energy_out+prev.flux.energy_out);
                jout+=h*(e.flux.angular_out.z+prev.flux.angular_out.z);prev=e;
                if(led.accept(e,seam).code!=LedgerCode::accepted)++ledger_reject;}
            esmin=std::min(esmin,e.schott.energy);esmax=std::max(esmax,e.schott.energy);
            jsmin=std::min(jsmin,e.schott.angular.z);jsmax=std::max(jsmax,e.schott.angular.z);
            last=e;
        }
    }
    c.check(derivative_reject==0,"eccentric accepted-endpoint continuity",
            derivative_reject,0);
    c.check(action_reject==0,"eccentric same-source action continuity",
            action_reject,0);
    c.check(ledger_reject==0,"eccentric ledger continuity",ledger_reject,0);
    const double duration=last.t-first.t,ee=o.e*o.e;
    const double fe=(32.0/5.0)*o.mu()*o.mu()*std::pow(o.M(),3)/std::pow(o.a,5)*
        (1+73*ee/24+37*ee*ee/96)/std::pow(1-ee,3.5);
    const double fj=(32.0/5.0)*o.mu()*o.mu()*std::pow(o.M(),2.5)/std::pow(o.a,3.5)*
        (1+7*ee/8)/std::pow(1-ee,2);
    c.check(rel(eout/duration,fe)<8e-4,"eccentric Peters energy flux",
            rel(eout/duration,fe),8e-4);
    c.check(rel(jout/duration,fj)<8e-4,"eccentric Peters angular flux",
            rel(jout/duration,fj),8e-4);
    c.check(maxq<.05,"eccentric derivative control",maxq,.05);
    const double escale=std::max(esmax-esmin,1e-300);
    const double jscale=std::max(jsmax-jsmin,1e-300);
    c.check(std::fabs(last.schott.energy-first.schott.energy)/escale<2e-3,
            "eccentric bounded periodic E_Schott",
            std::fabs(last.schott.energy-first.schott.energy)/escale,2e-3);
    c.check(std::fabs(last.schott.angular.z-first.schott.angular.z)/jscale<2e-3,
            "eccentric bounded periodic J_Schott",
            std::fabs(last.schott.angular.z-first.schott.angular.z)/jscale,2e-3);
    const auto totals=led.totals();
    c.check(std::fabs(totals.energy_balance_frame)/std::max(totals.energy_out,1e-300)<2e-3,
            "eccentric E+Eout+ES ledger",
            std::fabs(totals.energy_balance_frame)/std::max(totals.energy_out,1e-300),2e-3);
    c.check(std::fabs(totals.angular_balance_frame.z)/
            std::max(std::fabs(totals.angular_out.z),1e-300)<2e-3,
            "eccentric J+Jout+JS ledger",
            std::fabs(totals.angular_balance_frame.z)/
            std::max(std::fabs(totals.angular_out.z),1e-300),2e-3);
    c.check(rel(-totals.matter_energy_frame/duration,fe)<2e-3,
            "eccentric secular matter-energy loss",
            rel(-totals.matter_energy_frame/duration,fe),2e-3);
    c.check(rel(-totals.matter_angular_frame.z/duration,fj)<2e-3,
            "eccentric secular matter-J loss",
            rel(-totals.matter_angular_frame.z/duration,fj),2e-3);
    c.check(totals.linear_schott_valid&&norm(totals.linear_balance_frame)<1e-10,
            "eccentric P/Pout/PS ledger",norm(totals.linear_balance_frame),1e-10);
}

void test_covariance(Checks& c){
    Orbit o;const int n=48;const double dt=o.period()/80.0;
    InertialFrame f0;f0.id=4001;
    InertialFrame ft;ft.id=4002;ft.x_ref_t0={1.2,-.8,.35};ft.v_ref={.014,-.009,.006};
    InertialFrame fr;fr.id=4003;const Mat R=rotation();
    Module a(f0),b(ft),d(fr);OrbitState s;int status_bad=0;
    for(int i=0;i<=n;++i){const double t=i*dt;s=orbit_state(o,t);
        const Vec3 shift=frame_origin(ft,t);const Stf3 qr=qadd(s.q,stf_aa(shift,o.M()));
        auto aa=a.accept_endpoint(source(i,t,o.M(),{},s.q));
        auto bb=b.accept_endpoint(source(i,t,o.M(),mul(o.M(),shift),qr));
        auto cc=d.accept_endpoint(source(i,t,o.M(),{},rot(R,s.q)));
        if(aa.code!=bb.code||aa.code!=cc.code)++status_bad;
    }
    std::vector<Vec3> xt=s.x,wt=s.w,xr=s.x,wr=s.w;
    const Vec3 shift=frame_origin(ft,n*dt);
    for(std::size_t i=0;i<s.x.size();++i){xt[i]=add(s.x[i],shift);
        wt[i]=add(s.w[i],ft.v_ref);xr[i]=rot(R,s.x[i]);wr[i]=rot(R,s.w[i]);}
    auto ea=a.evaluate_same_source(identity_action(f0.id,n,s.weight,s.x,s.w),1);
    auto eb=b.evaluate_same_source(identity_action(ft.id,n,s.weight,xt,wt),3);
    auto er=d.evaluate_same_source(identity_action(fr.id,n,s.weight,xr,wr),4);
    c.check(status_bad==0,"covariant accepted-source status",status_bad,0);
    c.check(ea.valid&&eb.valid&&er.valid,"covariance evaluations certified");
    double terr=0,rerr=0;
    for(std::size_t i=0;i<s.x.size();++i){
        terr=std::max(terr,rel(ea.canonical_force[i],eb.canonical_force[i]));
        rerr=std::max(rerr,rel(rot(R,ea.canonical_force[i]),er.canonical_force[i]));}
    c.check(terr<1e-8,"translation/boost force covariance",terr,1e-8);
    c.check(rerr<1e-8,"rotation force covariance",rerr,1e-8);
    c.check(rel(ea.flux.energy_out,eb.flux.energy_out)<1e-8,
            "translation flux covariance");
    c.check(rel(ea.flux.energy_out,er.flux.energy_out)<1e-8,
            "rotation scalar-flux covariance");
    c.check(rel(rot(R,ea.flux.angular_out),er.flux.angular_out)<1e-8,
            "rotation Jout covariance");
    const double rjs=rel(rot(R,ea.schott.angular),er.schott.angular);
    c.check(rjs<1e-6,"rotation J_Schott covariance",rjs,1e-6);
    c.check(rel(ea.canonical_work_frame,eb.canonical_work_frame)<1e-8,
            "boost-frame canonical work covariance");
    c.check(rel(ea.canonical_torque_frame,eb.canonical_torque_frame)<1e-8,
            "translated canonical torque covariance");
    const Vec3 tbox=add(eb.canonical_torque_frame,
        cross(eb.frame_origin,eb.canonical_linear_rate));
    c.check(rel(tbox,eb.canonical_torque_box,1e-25)<2e-12,
            "box/frame torque identity");
    const double wbox=eb.canonical_work_frame+
        dot(eb.frame_velocity,eb.canonical_linear_rate);
    c.check(rel(wbox,eb.canonical_work_box,1e-25)<2e-12,
            "box/frame work identity");

    Ledger seamtest(f0.id);FluxSeam none;
    c.check(seamtest.accept(ea,none).code==LedgerCode::seam_not_declared,
            "undeclared Jout/Pout seam refused");
    auto wrong=FluxSeam::quadrupole_only(9999);
    c.check(seamtest.accept(ea,wrong).code==LedgerCode::seam_frame_mismatch,
            "mismatched seam frame refused");
    Ledger wrong_eval_frame(ft.id);auto seam_ft=FluxSeam::quadrupole_only(ft.id);
    c.check(wrong_eval_frame.accept(ea,seam_ft).code==
            LedgerCode::evaluation_frame_mismatch,
            "mismatched evaluation frame refused");
    Ledger overflow_ledger(f0.id);Evaluation emax=ea,ewrap=ea;
    emax.accepted_step=std::numeric_limits<long long>::max();
    ewrap.accepted_step=std::numeric_limits<long long>::min();ewrap.t=emax.t+.1;
    auto seam_f0=FluxSeam::quadrupole_only(f0.id);
    c.check(overflow_ledger.accept(emax,seam_f0).code==LedgerCode::initialized&&
            overflow_ledger.accept(ewrap,seam_f0).code==LedgerCode::noncontiguous_step,
            "ledger-step overflow refused without arithmetic overflow");
    FluxSeam s0=FluxSeam::quadrupole_only(f0.id),s1=s0;
    s0.angular_out_extra={.1,-.2,.3};s1.angular_out_extra={.2,.1,-.1};
    s0.linear_out={-.03,.02,.01};s1.linear_out={.01,.04,-.02};
    Evaluation e0=ea,e1=ea;e1.accepted_step=e0.accepted_step+1;e1.t=e0.t+.125;
    Ledger explicit_seam(f0.id);
    c.check(explicit_seam.accept(e0,s0).code==LedgerCode::initialized&&
            explicit_seam.accept(e1,s1).code==LedgerCode::accepted,
            "explicit vector flux seam accepted");
    const auto st=explicit_seam.totals();
    const Vec3 je=mul(.125,add(ea.flux.angular_out,mul(.5,add(s0.angular_out_extra,s1.angular_out_extra))));
    const Vec3 pe=mul(.0625,add(s0.linear_out,s1.linear_out));
    c.check(rel(st.angular_out,je)<2e-15,"vector J_out seam ledger");
    c.check(rel(st.linear_out,pe)<2e-15,"vector P_out seam ledger");
}

void test_distributed_adjoint_and_threads(Checks& c){
    const std::size_t ng=4097;std::vector<double> weight(ng);
    std::vector<Vec3> base(ng);long double mt=0,cx=0,cy=0,cz=0;
    for(std::size_t i=0;i<ng;++i){const double u=double(i+1);
        weight[i]=1e-3*(1+.3*(i%7));
        base[i]={std::sin(.13*u),std::cos(.17*u),.4*std::sin(.07*u)};
        mt+=weight[i];cx+=weight[i]*base[i].x;
        cy+=weight[i]*base[i].y;cz+=weight[i]*base[i].z;}
    const Vec3 com{double(cx/mt),double(cy/mt),double(cz/mt)};
    for(Vec3& x:base)x=sub(x,com);
    InertialFrame f;f.id=5001;Module m(f);const double om=.17,dt=.15;
    std::vector<Vec3> x(ng),v(ng);AcceptResult ar;
    for(int k=0;k<36;++k){const double ang=om*k*dt,ca=std::cos(ang),sa=std::sin(ang);
        for(std::size_t i=0;i<ng;++i){x[i]={ca*base[i].x-sa*base[i].y,
            sa*base[i].x+ca*base[i].y,base[i].z};
            v[i]={-om*x[i].y,om*x[i].x,0};}
        ar=m.accept_endpoint(source_from_points(k,k*dt,weight,x));
    }
    SameSourceAction act;act.frame_id=f.id;act.accepted_step=35;act.source_step=35;
    act.source_age_steps=0;act.source_consistent=true;act.source_weight=weight;
    act.source_position_box=x;act.row_offset.resize(ng+1);act.entry.resize(2*ng);
    act.canonical_position_box.resize(2*ng);act.canonical_velocity_box.resize(2*ng);
    for(std::size_t g=0;g<ng;++g){
        const Vec3 dx{1e-3*std::sin(double(g)),1e-3*std::cos(double(g)),0};
        const Vec3 dv{2e-4*std::cos(double(g)),0,1e-4*std::sin(double(g))};
        act.canonical_position_box[2*g]=add(x[g],dx);
        act.canonical_position_box[2*g+1]=sub(x[g],dx);
        act.canonical_velocity_box[2*g]=add(v[g],dv);
        act.canonical_velocity_box[2*g+1]=sub(v[g],dv);
        act.row_offset[g]=2*g;act.entry[2*g]={2*g,.5};
        act.entry[2*g+1]={2*g+1,.5};
    }
    act.row_offset.back()=2*ng;
    auto e1=m.evaluate_same_source(act,1),e4=m.evaluate_same_source(act,4);
    c.check(ar.code==AcceptCode::ready&&e1.valid&&e4.valid,
            "distributed post-contact same-source action certified");
    std::size_t active=0;bool bits=e1.canonical_force.size()==e4.canonical_force.size();
    for(std::size_t i=0;i<e1.canonical_force.size();++i){
        if(norm(e1.canonical_force[i])>0)++active;
        bits=bits&&same_bits(e1.canonical_force[i],e4.canonical_force[i]);}
    bits=bits&&same_bits(e1.canonical_work_box,e4.canonical_work_box)&&
        same_bits(e1.canonical_torque_box,e4.canonical_torque_box)&&
        same_bits(e1.canonical_linear_rate,e4.canonical_linear_rate);
    c.check(active>e1.canonical_force.size()*99/100,
            "full-matter force has no tag/contact cutoff",
            double(active)/e1.canonical_force.size(),.99);
    c.check(bits,"1/4-thread bit covariance");
    double work=0,fscale=0;Vec3 torque{},pdot{};
    for(std::size_t i=0;i<e1.canonical_force.size();++i){
        work+=dot(e1.canonical_force[i],act.canonical_velocity_box[i]);
        torque=add(torque,cross(act.canonical_position_box[i],e1.canonical_force[i]));
        pdot=add(pdot,e1.canonical_force[i]);fscale+=norm(e1.canonical_force[i]);}
    c.check(rel(work,e1.canonical_work_box)<5e-13,
            "direct canonical work sum",rel(work,e1.canonical_work_box),5e-13);
    c.check(rel(torque,e1.canonical_torque_box)<5e-13,
            "direct canonical torque sum",rel(torque,e1.canonical_torque_box),5e-13);
    const double perr=norm(sub(pdot,e1.canonical_linear_rate))/std::max(fscale,1e-300);
    c.check(perr<5e-13,"direct canonical P sum",perr,5e-13);
}

double tcontract(Stf3 a,Stf3 b){return a.xx*b.xx+a.yy*b.yy+a.zz*b.zz+
    2.0*(a.xy*b.xy+a.xz*b.xz+a.yz*b.yz);}
double tnorm(Stf3 a){return std::sqrt(std::max(0.0,tcontract(a,a)));}
Stf3 tsub(Stf3 a,Stf3 b){return {a.xx-b.xx,a.yy-b.yy,a.zz-b.zz,
    a.xy-b.xy,a.xz-b.xz,a.yz-b.yz};}
Stf3 tmul(double s,Stf3 a){return {s*a.xx,s*a.yy,s*a.zz,s*a.xy,s*a.xz,
    s*a.yz};}

Stf3 stf_sym(Vec3 a,Vec3 b,double scale){
    const double tr=2.0*scale*dot(a,b)/3.0;
    return {scale*2.0*a.x*b.x-tr,scale*2.0*a.y*b.y-tr,
            scale*2.0*a.z*b.z-tr,
            scale*(a.x*b.y+a.y*b.x),
            scale*(a.x*b.z+a.z*b.x),
            scale*(a.y*b.z+a.z*b.y)};
}

void orbit_exact_q23(const Orbit& o,const OrbitState& s,Stf3& q2,Stf3& q3){
    const Vec3 r=sub(s.x[1],s.x[0]),v=sub(s.w[1],s.w[0]);
    const double rnorm=norm(r),r3=rnorm*rnorm*rnorm;
    const Vec3 a=mul(-o.M()/r3,r);
    const Vec3 j=mul(-o.M()/r3,
        sub(v,mul(3.0*dot(r,v)/(rnorm*rnorm),r)));
    q2=qadd(stf_sym(a,r,o.mu()),stf_sym(v,v,o.mu()));
    q3=qadd(stf_sym(j,r,o.mu()),tmul(3.0,stf_sym(a,v,o.mu())));
}

OrbitState weak_axis_state(double t){
    // Three equal-mass antipodal pairs.  At t=0 the two yz eigenvalues are
    // nearly equal, but the unequal rotations of the yz pairs make the
    // requested x torque nonzero.  Positions and velocities come from the
    // same analytic trajectories, so Q and Qdot are exact rest-mass moments.
    constexpr double ax=3.5,a=3.0,b=2.9995,w1=.075,w2=.120;
    const double c1=std::cos(w1*t),s1=std::sin(w1*t);
    const double c2=std::cos(w2*t),s2=std::sin(w2*t);
    const Vec3 p0{ax,0.0,0.0},u0{};
    const Vec3 p1{0.0,a*c1,a*s1};
    const Vec3 u1{0.0,-a*w1*s1,a*w1*c1};
    const Vec3 p2{0.0,-b*s2,b*c2};
    const Vec3 u2{0.0,-b*w2*c2,-b*w2*s2};
    OrbitState s;s.weight.assign(6,.5);
    s.x={p0,mul(-1.0,p0),p1,mul(-1.0,p1),p2,mul(-1.0,p2)};
    s.w={u0,mul(-1.0,u0),u1,mul(-1.0,u1),u2,mul(-1.0,u2)};
    return s;
}

void test_rest_mass_eccentric_and_trust_covariance(Checks& c){
    // A genuine eccentric two-body source checks the fitted Qdd/Q3 against
    // independent analytic Newtonian derivatives, not another discretisation.
    Orbit o;o.m1=.43;o.m2=.71;o.a=12.0;o.e=.22;
    FluxMatchConfig eccentric_cfg;
    eccentric_cfg.activation_history_spans=0.0;
    FluxMatchedModule eccentric(eccentric_cfg);FluxMatchAcceptResult ear;
    RestMassSource ers;OrbitState es;
    constexpr int steps=240;constexpr double dt=.05;
    const double endpoint=.17*o.period();
    bool accumulated=true;
    for(int k=0;k<=steps;++k){
        const double t=endpoint+(k-steps)*dt;es=orbit_state(o,t);
        accumulated=accumulate_rest_mass_source(k,t,es.x,es.w,es.weight,ers)&&
                    accumulated;
        ear=eccentric.accept_endpoint(ers,true);
    }
    RestMassAction ea;ea.accepted_step=steps;ea.t=endpoint;
    ea.position=es.x;ea.velocity=es.w;ea.mass=es.weight;
    const FluxMatchedEvaluation eev=eccentric.evaluate(ea);
    Stf3 exact2{},exact3{};orbit_exact_q23(o,es,exact2,exact3);
    const double q2err=tnorm(tsub(eccentric.q2(),exact2)) / tnorm(exact2);
    const double q3err=tnorm(tsub(eccentric.q3(),exact3)) / tnorm(exact3);
    const QuadrupoleFlux exact_flux=quadrupole_flux(exact2,exact3);
    c.check(accumulated&&ear.code==FluxMatchCode::ready&&eev.valid,
            "eccentric rest-mass operator remains eligible");
    c.check(q2err<1.2e-2,"eccentric rest-mass analytic Qdd",q2err,1.2e-2);
    c.check(q3err<5e-2,"eccentric rest-mass analytic Q3",q3err,5e-2);
    if(eev.valid){
        c.check(rel(eev.flux.energy_out,exact_flux.energy_out)<.04,
                "eccentric rest-mass instantaneous energy flux",
                rel(eev.flux.energy_out,exact_flux.energy_out),.04);
        c.check(rel(eev.flux.angular_out.z,exact_flux.angular_out.z)<.04,
                "eccentric rest-mass instantaneous angular flux",
                rel(eev.flux.angular_out.z,exact_flux.angular_out.z),.04);
    }

    // Exercise the invariant trust-region solve in its difficult direction.
    // Operational projection/energy/trust caps are deliberately disabled for
    // this covariance stress fixture.  The separate incompatibility test below
    // verifies that the default global trust radius refuses this amplification.
    FluxMatchConfig cfg;cfg.activation_history_spans=0.0;
    cfg.max_torque_projection_fraction=.25;
    cfg.max_energy_relative_residual=1.0e6;
    cfg.max_joint_correction_factor=1000.0;
    cfg.max_torque_correction_factor=1000.0;
    cfg.max_energy_correction_factor=1000.0;
    cfg.max_reaction_to_pattern_acceleration=1e6;
    // This fixture isolates the bounded KKT covariance solve.  Its artificial
    // two-frequency weak-axis motion has a 0.345 holdout ratio, just outside
    // the production 0.325 estimator gate tested separately below.
    cfg.max_q3_holdout_relative_error=.35;
    FluxMatchConfig cutoff_cfg=cfg;cutoff_cfg.svd_relative_cutoff=1.5e-3;
    FluxMatchedModule base(cfg),turned(cfg),cutoff(cutoff_cfg);
    FluxMatchAcceptResult bar,rar,car;
    RestMassSource bs,rs;OrbitState ws,rws;const Mat R=rotation();
    bool sources_ok=true;
    for(int k=0;k<=160;++k){
        const double t=(k-160)*.1;ws=weak_axis_state(t);rws=ws;
        for(std::size_t i=0;i<rws.x.size();++i){
            rws.x[i]=rot(R,ws.x[i]);rws.w[i]=rot(R,ws.w[i]);
        }
        sources_ok=accumulate_rest_mass_source(k,t,ws.x,ws.w,ws.weight,bs)&&
            accumulate_rest_mass_source(k,t,rws.x,rws.w,rws.weight,rs)&&
            sources_ok;
        bar=base.accept_endpoint(bs,true);rar=turned.accept_endpoint(rs,true);
        car=cutoff.accept_endpoint(bs,true);
    }
    RestMassAction ba;ba.accepted_step=160;ba.t=0.0;ba.position=ws.x;
    ba.velocity=ws.w;ba.mass=ws.weight;
    RestMassAction ra;ra.accepted_step=160;ra.t=0.0;ra.position=rws.x;
    ra.velocity=rws.w;ra.mass=rws.weight;
    const FluxMatchedEvaluation bev=base.evaluate(ba),rev=turned.evaluate(ra),
                                cev=cutoff.evaluate(ba);
    const double weak_ratio=bar.quality.torque_singular_values[2]/
        std::max(bar.quality.torque_singular_values[0],1e-300);
    c.check(sources_ok&&bar.code==FluxMatchCode::ready&&
            rar.code==FluxMatchCode::ready&&car.code==FluxMatchCode::ready&&
            bev.valid&&rev.valid&&cev.valid,
            "near-axisymmetric rest-mass trust solve remains evaluable");
    c.check(bar.quality.torque_rank==3&&weak_ratio<2e-3,
            "near-axisymmetric torque mode is actually resolved",
            weak_ratio,2e-3);
    c.check(car.quality.torque_rank==2&&
            tnorm(tsub(cev.reaction_tensor,bev.reaction_tensor))<
                2e-11*std::max(tnorm(bev.reaction_tensor),1e-300),
            "SVD reporting cutoff does not alter bounded KKT tensor",
            tnorm(tsub(cev.reaction_tensor,bev.reaction_tensor)) /
                std::max(tnorm(bev.reaction_tensor),1e-300),2e-11);
    c.check(bar.quality.joint_budget_active&&
            rar.quality.joint_budget_active&&
            bar.quality.joint_correction_norm<=
                bar.quality.joint_correction_limit*(1.0+2e-12),
            "near-axisymmetric joint correction respects invariant trust bound",
            bar.quality.joint_correction_norm/
                std::max(bar.quality.joint_correction_limit,1e-300),1.0);
    if(bev.valid&&rev.valid){
        const double q2cov=tnorm(tsub(rot(R,bev.q2),rev.q2)) /
            std::max(tnorm(bev.q2),1e-300);
        const double q3cov=tnorm(tsub(rot(R,bev.q3),rev.q3)) /
            std::max(tnorm(bev.q3),1e-300);
        const double rcov=tnorm(tsub(rot(R,bev.reaction_tensor),
                                     rev.reaction_tensor)) /
            std::max(tnorm(bev.reaction_tensor),1e-300);
        double force_error=0.0,force_scale=0.0;
        for(std::size_t i=0;i<bev.specific_momentum_rate.size();++i){
            force_error=std::max(force_error,norm(sub(
                rot(R,bev.specific_momentum_rate[i]),
                rev.specific_momentum_rate[i])));
            force_scale=std::max(force_scale,
                norm(bev.specific_momentum_rate[i]));
        }
        const double fcov=force_error/std::max(force_scale,1e-300);
        c.check(q2cov<2e-10&&q3cov<2e-9,
                "trust fixture derivative rotation covariance",
                std::max(q2cov,q3cov),2e-9);
        c.check(rcov<2e-7,"trust-limited reaction rotation covariance",
                rcov,2e-7);
        c.check(fcov<2e-7,"trust-limited force rotation covariance",
                fcov,2e-7);
        c.check(rel(bev.quality.torque_projection_fraction,
                    rev.quality.torque_projection_fraction)<2e-8,
                "trust projection scalar rotation covariance",
                rel(bev.quality.torque_projection_fraction,
                    rev.quality.torque_projection_fraction),2e-8);
        c.check(rel(rot(R,bev.flux.angular_out),rev.flux.angular_out)<2e-8,
                "trust fixture angular-flux rotation covariance",
                rel(rot(R,bev.flux.angular_out),rev.flux.angular_out),2e-8);
    }
}

void test_rest_mass_flux_operator(Checks& c){
    Orbit o;o.m1=.4;o.m2=.6;o.a=12.0;o.e=0.0;
    FluxMatchConfig active_cfg;active_cfg.activation_history_spans=0.0;
    FluxMatchedModule m(active_cfg);
    FluxMatchAcceptResult ar;
    OrbitState s;
    RestMassSource rs;
    const double dt=.1;
    bool accumulated=true;
    for(int k=0;k<=140;++k){
        const double t=(k-140)*dt;
        s=orbit_state(o,t);
        accumulated=accumulate_rest_mass_source(k,t,s.x,s.w,s.weight,rs)&&
                    accumulated;
        ar=m.accept_endpoint(rs,true);
    }
    c.check(accumulated,"rest-mass Q/Qdot accumulator accepts circular particles");
    c.check(ar.code==FluxMatchCode::ready&&m.ready(),
            "rest-mass causal operator becomes ready");
    RestMassSource changed=rs;changed.accepted_step=141;changed.t=.1;
    ++changed.particle_count;
    const FluxMatchAcceptResult changed_result=m.accept_endpoint(changed,true);
    c.check(changed_result.code==FluxMatchCode::particle_set_changed&&
            !changed_result.history_mutated,
            "particle-set change is refused during established history");
    RestMassAction action;action.accepted_step=140;action.t=0.0;
    action.position=s.x;action.velocity=s.w;action.mass=s.weight;
    const FluxMatchedEvaluation ev=m.evaluate(action);
    c.check(ev.valid,"rank-deficient circular flux solve accepted");
    c.check(ev.quality.torque_rank==2,"circular torque map has rank two",
            ev.quality.torque_rank,2.0);
    const double M=o.M(),mu=o.mu(),a=o.a;
    const double eflux=32.0/5.0*mu*mu*M*M*M/std::pow(a,5);
    const double jflux=32.0/5.0*mu*mu*std::pow(M,2.5)/std::pow(a,3.5);
    c.check(rel(ev.flux.energy_out,eflux)<.02,
            "rest-mass circular Peters energy flux",
            rel(ev.flux.energy_out,eflux),.02);
    c.check(rel(ev.flux.angular_out.z,jflux)<.02,
            "rest-mass circular Peters angular flux",
            rel(ev.flux.angular_out.z,jflux),.02);
    c.check(ev.specific_momentum_rate.size()==2&&
            ev.specific_momentum_rate[1].y<0.0,
            "circular body at +x receives drag against +y");
    c.check(ev.matter_work<0.0&&ev.matter_torque.z<0.0,
            "rest-mass reaction removes energy and Jz");
    c.check(ev.quality.direct_linear_relative_error<2e-13,
            "instantaneous COM centering closes net force",
            ev.quality.direct_linear_relative_error,2e-13);
    c.check(ev.quality.reaction_to_pattern_acceleration<.01,
            "circular reaction remains perturbative",
            ev.quality.reaction_to_pattern_acceleration,.01);
    c.check(ev.quality.source_particle_force_relative_error<2e-13,
            "analytic inertia force cap matches particle sum",
            ev.quality.source_particle_force_relative_error,2e-13);

    // Translation and boost leave centered moments and specific rates intact.
    FluxMatchedModule moved(active_cfg);
    FluxMatchAcceptResult mar;
    OrbitState ms;
    RestMassSource mrs;
    const Vec3 shift{19.0,-7.0,3.0},boost{.17,-.09,.04};
    for(int k=0;k<=140;++k){
        const double t=(k-140)*dt;ms=orbit_state(o,t);
        for(std::size_t i=0;i<ms.x.size();++i){
            ms.x[i]=add(ms.x[i],add(shift,mul(t,boost)));
            ms.w[i]=add(ms.w[i],boost);
        }
        accumulate_rest_mass_source(k,t,ms.x,ms.w,ms.weight,mrs);
        mar=moved.accept_endpoint(mrs,true);
    }
    RestMassAction ma;ma.accepted_step=140;ma.t=0.0;ma.position=ms.x;
    ma.velocity=ms.w;ma.mass=ms.weight;
    const FluxMatchedEvaluation mev=moved.evaluate(ma);
    double rate_error=0.0,rate_scale=0.0;
    for(std::size_t i=0;i<ev.specific_momentum_rate.size();++i){
        rate_error=std::max(rate_error,norm(sub(ev.specific_momentum_rate[i],
                                               mev.specific_momentum_rate[i])));
        rate_scale=std::max(rate_scale,norm(ev.specific_momentum_rate[i]));
    }
    c.check(mar.code==FluxMatchCode::ready&&mev.valid&&
            rate_error/std::max(rate_scale,1e-300)<2e-10,
            "rest-mass reaction is translation/boost invariant",
            rate_error/std::max(rate_scale,1e-300),2e-10);
}

void test_reaction_activation(Checks& c){
    auto smoother=[](double u){
        u=std::clamp(u,0.0,1.0);
        return u*u*u*(10.0+u*(-15.0+6.0*u));
    };
    c.check(smoother(0.0)==0.0&&smoother(1.0)==1.0&&
            smoother(.5)==.5&&
            std::fabs(smoother(.23)+smoother(.77)-1.0)<2e-15,
            "C2 activation has exact endpoints and complement symmetry");
    const auto d1=[](double u){return 30.0*u*u*(1.0-u)*(1.0-u);};
    const auto d2=[](double u){return 60.0*u*(1.0-u)*(1.0-2.0*u);};
    c.check(d1(0.0)==0.0&&d1(1.0)==0.0&&
            d2(0.0)==0.0&&d2(1.0)==0.0,
            "activation splice is C2 at both endpoints");

    FluxMatchConfig ramp_cfg;ramp_cfg.max_reaction_to_pattern_acceleration=1e6;
    FluxMatchConfig full_cfg=ramp_cfg;full_cfg.activation_history_spans=0.0;
    FluxMatchedModule ramp(ramp_cfg),full(full_cfg);
    Orbit o;o.m1=.4;o.m2=.6;o.a=12.0;o.e=0.0;
    bool saw_zero=false,saw_mid=false,saw_full=false,timing_frozen=true;
    double t0=0.0,span=0.0,max_homogeneity=0.0;
    for(int k=0;k<=330;++k){
        const double t=.1*k;const OrbitState s=orbit_state(o,t);
        RestMassSource rs;
        accumulate_rest_mass_source(k,t,s.x,s.w,s.weight,rs);
        const FluxMatchAcceptResult ar=ramp.accept_endpoint(rs,true);
        const FluxMatchAcceptResult af=full.accept_endpoint(rs,true);
        if(ar.code!=FluxMatchCode::ready||af.code!=FluxMatchCode::ready)
            continue;
        if(!saw_zero){t0=ar.quality.activation_start_time;
            span=ar.quality.activation_span;}
        timing_frozen=timing_frozen&&
            ar.quality.activation_start_time==t0&&
            ar.quality.activation_span==span;
        const double expected=smoother((t-t0)/span);
        const double scale=std::max(tnorm(full.reaction_tensor()),1e-300);
        max_homogeneity=std::max(max_homogeneity,
            tnorm(tsub(ramp.reaction_tensor(),
                       tmul(expected,full.reaction_tensor())))/scale);
        if(expected==0.0){
            RestMassAction action;action.accepted_step=k;action.t=t;
            action.position=s.x;action.velocity=s.w;action.mass=s.weight;
            const FluxMatchedEvaluation ev=ramp.evaluate(action);
            double max_rate=0.0;
            for(const Vec3& z:ev.specific_momentum_rate)
                max_rate=std::max(max_rate,norm(z));
            saw_zero=ev.valid&&!ev.zero_flux&&ev.flux.energy_out>0.0&&
                max_rate==0.0;
        }
        if(expected>.45&&expected<.55) saw_mid=true;
        if(expected==1.0) saw_full=true;
    }
    c.check(saw_zero,"activation hold has zero action and physical flux");
    c.check(saw_mid&&saw_full&&timing_frozen,
            "activation reaches half/full without restarting");
    c.check(max_homogeneity<3e-12,
            "activated tensor is homogeneous in the full command",
            max_homogeneity,3e-12);
}

void test_rest_mass_derivative_and_incompatibility(Checks& c){
    FluxMatchConfig cfg;cfg.min_history_span=6.0;cfg.max_history_span=6.0;
    cfg.target_period_fraction=.06;cfg.min_fit_points=33;
    cfg.activation_history_spans=0.0;
    cfg.max_reaction_to_pattern_acceleration=1.0e6;
    FluxMatchConfig cap_cfg=cfg;
    cap_cfg.activation_history_spans=1.0;
    cap_cfg.max_reaction_to_pattern_acceleration=1.0e-6;
    FluxMatchConfig raw_cfg=cfg;
    raw_cfg.max_harmonicity_residual=0.0;
    raw_cfg.max_torque_projection_fraction=1.1;
    raw_cfg.max_energy_relative_residual=1.1;
    FluxMatchConfig fallback_cfg=raw_cfg;
    fallback_cfg.max_harmonicity_residual=cfg.max_harmonicity_residual;
    fallback_cfg.max_q3_conditioning_relative_change=0.0;
    FluxMatchedModule m(cfg),capped(cap_cfg),raw(raw_cfg),fallback(fallback_cfg);
    const double A=26.7,T=80.0,w=2.0*PI/T,dt=.1;
    RestMassSource s;s.valid=true;s.mass=1.0;s.particle_count=2;
    s.rms_radius=1.0;s.rms_speed=1.0;s.characteristic_period=T;
    s.inertia={2.0,1.0,.5,.1,.05,-.02};
    Stf3 truth2{},truth3{};
    FluxMatchAcceptResult ar,cap_ar,raw_ar,fallback_ar;
    for(int k=0;k<=90;++k){
        const double t=(k-90)*dt,ph=w*t;
        s.accepted_step=k;s.t=t;
        s.quadrupole={A*std::cos(ph),-A*std::cos(ph),0.0,
                      A*std::sin(ph),0.0,0.0};
        s.quadrupole_rate={-A*w*std::sin(ph),A*w*std::sin(ph),0.0,
                           A*w*std::cos(ph),0.0,0.0};
        truth2={-A*w*w*std::cos(ph),A*w*w*std::cos(ph),0.0,
                -A*w*w*std::sin(ph),0.0,0.0};
        truth3={A*w*w*w*std::sin(ph),-A*w*w*w*std::sin(ph),0.0,
                -A*w*w*w*std::cos(ph),0.0,0.0};
        ar=m.accept_endpoint(s,true);
        cap_ar=capped.accept_endpoint(s,true);
        raw_ar=raw.accept_endpoint(s,true);
        fallback_ar=fallback.accept_endpoint(s,true);
    }
    const double e2=tnorm(tsub(m.q2(),truth2))/tnorm(truth2);
    const double e3=tnorm(tsub(m.q3(),truth3))/tnorm(truth3);
    c.check(ar.code==FluxMatchCode::ready,
            "analytic Qdot history reaches independently checked derivatives");
    c.check(ar.quality.joint_model_radius_exceeded&&
            ar.quality.joint_correction_norm>
                ar.quality.joint_correction_limit,
            "large reference deviation is receipted without an arbitrary veto",
            ar.quality.joint_correction_norm/
                std::max(ar.quality.joint_correction_limit,1e-300),1.0);
    c.check(cap_ar.code==FluxMatchCode::force_cap_exceeded&&
            !cap_ar.quality.startup_qualifying&&
            !cap_ar.quality.startup_qualification_complete&&
            cap_ar.quality.reaction_activation==0.0,
            "full response force cap refuses before ramp qualification");
    c.check(ar.quality.harmonic_conditioning_applied&&
            ar.quality.harmonicity_residual<cfg.max_harmonicity_residual,
            "constant-norm rotating history earns harmonic conditioning",
            ar.quality.harmonicity_residual,cfg.max_harmonicity_residual);
    const double raw_twin_error=std::max(
        tnorm(tsub(fallback.q2(),raw.q2()))/
            std::max(tnorm(raw.q2()),1e-300),
        tnorm(tsub(fallback.q3(),raw.q3()))/
            std::max(tnorm(raw.q3()),1e-300));
    c.check(raw_ar.code==FluxMatchCode::ready&&
            fallback_ar.code==raw_ar.code&&
            fallback_ar.quality.harmonic_conditioning_fallback&&
            !fallback_ar.quality.harmonic_conditioning_applied&&
            fallback_ar.quality.q3_conditioning_relative_change>0.0,
            "zero conditioning-change budget takes explicit raw fallback",
            fallback_ar.quality.q3_conditioning_relative_change,0.0);
    c.check(!raw_ar.quality.harmonic_conditioning_applied&&
            !raw_ar.quality.harmonic_conditioning_fallback&&
            raw_twin_error<2e-14,
            "conditioning fallback preserves force-facing raw Qdd/Q3",
            raw_twin_error,2e-14);
    c.check(e2<2e-3,"causal QR Qdd accuracy",e2,2e-3);
    c.check(e3<1.5e-2,"short quadratic Q3 accuracy",e3,1.5e-2);

    // Qdot=t^2 H has Qdot=0 and Q3=2H at the newest endpoint.  No momentum
    // force can supply the requested nonzero work there; it must refuse rather
    // than invert a vanishing work direction into a force spike.
    FluxMatchedModule bad(cfg);FluxMatchAcceptResult br;
    const Stf3 h{1.0,-1.0,0.0,.2,0.0,0.0};
    for(int k=0;k<=90;++k){
        const double t=(k-90)*dt;
        RestMassSource z=s;z.accepted_step=k;z.t=t;
        z.quadrupole={1.0,-1.0,0.0,0.0,0.0,0.0};
        z.quadrupole_rate={t*t*h.xx,t*t*h.yy,0.0,t*t*h.xy,0.0,0.0};
        z.characteristic_period=T;
        br=bad.accept_endpoint(z,true);
    }
    c.check(br.code==FluxMatchCode::energy_incompatible,
            "vanishing-work/nonzero-flux state refuses boundedly");

    // A linearly polarised mode does not have constant |Qdot|.  At t=0 its
    // Qdd vanishes while Q3=-omega^2 Qdot, precisely where the old algebraic
    // replacement would have erased the physical Q3.  The rigidity test must
    // leave the independently fitted derivative untouched.
    FluxMatchedModule linear(cfg);FluxMatchAcceptResult lr;
    const Stf3 lh{1.0,-1.0,0.0,.25,.08,-.03};
    Stf3 linear_truth3{};
    for(int k=0;k<=90;++k){
        const double t=(k-90)*dt,ph=w*t;
        RestMassSource z=s;z.accepted_step=k;z.t=t;
        z.quadrupole_rate={std::cos(ph)*lh.xx,std::cos(ph)*lh.yy,
            std::cos(ph)*lh.zz,std::cos(ph)*lh.xy,
            std::cos(ph)*lh.xz,std::cos(ph)*lh.yz};
        z.quadrupole={std::sin(ph)/w*lh.xx,std::sin(ph)/w*lh.yy,
            std::sin(ph)/w*lh.zz,std::sin(ph)/w*lh.xy,
            std::sin(ph)/w*lh.xz,std::sin(ph)/w*lh.yz};
        z.inertia={30.0+z.quadrupole.xx,30.0+z.quadrupole.yy,
            30.0+z.quadrupole.zz,z.quadrupole.xy,
            z.quadrupole.xz,z.quadrupole.yz};
        linear_truth3={-w*w*std::cos(ph)*lh.xx,
            -w*w*std::cos(ph)*lh.yy,-w*w*std::cos(ph)*lh.zz,
            -w*w*std::cos(ph)*lh.xy,-w*w*std::cos(ph)*lh.xz,
            -w*w*std::cos(ph)*lh.yz};
        lr=linear.accept_endpoint(z,true);
    }
    const double linear_e3=tnorm(tsub(linear.q3(),linear_truth3))/
                           tnorm(linear_truth3);
    c.check(!lr.quality.harmonic_conditioning_applied&&
            lr.quality.harmonicity_residual>cfg.max_harmonicity_residual,
            "linearly polarised history refuses rotating-mode conditioning",
            lr.quality.harmonicity_residual,cfg.max_harmonicity_residual);
    c.check(linear_e3<1.5e-2,
            "linearly polarised causal Q3 remains unbiased",
            linear_e3,1.5e-2);

    // Two incommensurate STF modes exercise a basic post-merger-like history.
    FluxMatchedModule multimode(cfg);FluxMatchAcceptResult mr;
    const Stf3 mh{.3,.1,-.4,-.15,.12,.07};
    const double w2=1.7*w,b=.65,phase=.7;
    Stf3 multi_truth3{};
    for(int k=0;k<=90;++k){
        const double t=(k-90)*dt,p1=w*t,p2=w2*t+phase;
        RestMassSource z=s;z.accepted_step=k;z.t=t;
        z.quadrupole_rate={
            std::cos(p1)*lh.xx+b*std::cos(p2)*mh.xx,
            std::cos(p1)*lh.yy+b*std::cos(p2)*mh.yy,
            std::cos(p1)*lh.zz+b*std::cos(p2)*mh.zz,
            std::cos(p1)*lh.xy+b*std::cos(p2)*mh.xy,
            std::cos(p1)*lh.xz+b*std::cos(p2)*mh.xz,
            std::cos(p1)*lh.yz+b*std::cos(p2)*mh.yz};
        z.quadrupole={
            std::sin(p1)/w*lh.xx+b*std::sin(p2)/w2*mh.xx,
            std::sin(p1)/w*lh.yy+b*std::sin(p2)/w2*mh.yy,
            std::sin(p1)/w*lh.zz+b*std::sin(p2)/w2*mh.zz,
            std::sin(p1)/w*lh.xy+b*std::sin(p2)/w2*mh.xy,
            std::sin(p1)/w*lh.xz+b*std::sin(p2)/w2*mh.xz,
            std::sin(p1)/w*lh.yz+b*std::sin(p2)/w2*mh.yz};
        z.inertia={30.0+z.quadrupole.xx,30.0+z.quadrupole.yy,
            30.0+z.quadrupole.zz,z.quadrupole.xy,
            z.quadrupole.xz,z.quadrupole.yz};
        multi_truth3={
            -w*w*std::cos(p1)*lh.xx-b*w2*w2*std::cos(p2)*mh.xx,
            -w*w*std::cos(p1)*lh.yy-b*w2*w2*std::cos(p2)*mh.yy,
            -w*w*std::cos(p1)*lh.zz-b*w2*w2*std::cos(p2)*mh.zz,
            -w*w*std::cos(p1)*lh.xy-b*w2*w2*std::cos(p2)*mh.xy,
            -w*w*std::cos(p1)*lh.xz-b*w2*w2*std::cos(p2)*mh.xz,
            -w*w*std::cos(p1)*lh.yz-b*w2*w2*std::cos(p2)*mh.yz};
        mr=multimode.accept_endpoint(z,true);
    }
    const double multi_e3=tnorm(tsub(multimode.q3(),multi_truth3))/
                          tnorm(multi_truth3);
    c.check(!mr.quality.harmonic_conditioning_applied,
            "multimode history bypasses single-mode conditioning",
            mr.quality.harmonicity_residual,cfg.max_harmonicity_residual);
    c.check(multi_e3<4e-2,"multimode causal Q3 remains within calibrated band",
            multi_e3,4e-2);
}

void test_rest_mass_derivative_gate_contract(Checks& c){
    // The force-facing Q3 is a genuinely short quadratic fit, independently
    // of the long degree-five Q2 fit.  An exact quadratic Qdot therefore gives
    // an exact endpoint Q3 and zero multiscale/holdout residual to roundoff.
    FluxMatchConfig cfg;cfg.min_history_span=6.0;cfg.max_history_span=6.0;
    cfg.target_period_fraction=.06;cfg.min_fit_points=33;
    cfg.derivative_floor_factor=1.0e-14;
    cfg.min_q3_signal_to_control=10.0;
    cfg.max_harmonicity_residual=0.0;
    cfg.activation_history_spans=0.0;
    cfg.max_torque_projection_fraction=1.1;
    cfg.max_energy_relative_residual=1.1;
    cfg.max_reaction_to_pattern_acceleration=1.0e12;
    c.check(cfg.q3_calibrated_passband_omegaH==.30&&
            cfg.q3_tested_envelope_omegaH==2.0&&
            cfg.q3_calibrated_passband_omegaH<
                cfg.q3_tested_envelope_omegaH,
            "fast-Q3 accuracy passband and tested envelope stay explicit");
    const Stf3 h=tmul(1.0/std::sqrt(2.0),
                      Stf3{1.0,-1.0,0.0,0.0,0.0,0.0});
    const Stf3 k=tmul(1.0/std::sqrt(6.0),
                      Stf3{1.0,1.0,-2.0,0.0,0.0,0.0});

    auto source_at=[&](long long step,double t,Stf3 rate){
        RestMassSource s;s.valid=true;s.accepted_step=step;
        s.particle_count=4;s.t=t;s.mass=1.0;
        s.inertia={10.0,10.0,10.0,0.0,0.0,0.0};
        s.quadrupole=h;s.quadrupole_rate=rate;
        s.rms_radius=1.0;s.rms_speed=1.0;
        s.characteristic_period=100.0;
        return s;
    };
    auto exact_rate=[&](double t){
        return qadd(tmul(4.0+.5*t*t,h),tmul(.25*t,k));
    };

    FluxMatchedModule exact(cfg);FluxMatchAcceptResult er;
    bool saw_qualifying=false,qualification_leaked_activation=false;
    double qualifying_duration=0.0,qualifying_required=0.0;
    constexpr int samples=160;constexpr double dt=.05;
    for(int i=0;i<=samples;++i){
        const double t=(i-samples)*dt;
        er=exact.accept_endpoint(source_at(i,t,exact_rate(t)),true);
        if(er.code==FluxMatchCode::startup_qualifying){
            saw_qualifying=true;
            qualification_leaked_activation=
                qualification_leaked_activation||er.quality.ready||
                er.quality.reaction_activation!=0.0||
                exact.ready()||tnorm(exact.reaction_tensor())!=0.0;
            qualifying_duration=er.quality.startup_qualification_duration;
            qualifying_required=er.quality.startup_qualification_required;
        }
    }
    const Stf3 exact_q2=tmul(.25,k),exact_q3=h;
    const double exact_error=std::max(
        tnorm(tsub(exact.q2(),exact_q2))/tnorm(exact_q2),
        tnorm(tsub(exact.q3(),exact_q3))/tnorm(exact_q3));
    c.check(er.code==FluxMatchCode::ready&&er.quality.q3_degree==2&&
            er.quality.q3_fit_points<er.quality.fit_points,
            "separate long-Q2/short-Q3 estimators become ready");
    c.check(saw_qualifying&&!qualification_leaked_activation&&
            er.quality.startup_qualification_complete&&
            qualifying_duration<qualifying_required,
            "startup qualification stays disarmed until continuous evidence");
    c.check(exact_error<2e-10,
            "quadratic Qdot has exact analytic endpoint Qdd/Q3",
            exact_error,2e-10);
    c.check(er.quality.raw_q3_relative_disagreement<2e-10&&
            er.quality.raw_q3_holdout_relative_error<2e-10,
            "quadratic Q3 has independent span and holdout agreement",
            std::max(er.quality.raw_q3_relative_disagreement,
                     er.quality.raw_q3_holdout_relative_error),2e-10);

    // A sampled physical H3 is generally shortened by the first-row-at-or-
    // after-cutoff rule.  Nested supports must still be requested from nominal
    // H3, not recursively from that shortened span.  At dt=.143 and H3=2 the
    // old recursive .60*actual construction contained only eight rows.
    FluxMatchConfig staircase_cfg=cfg;
    staircase_cfg.q3_min_history_span=2.0;
    staircase_cfg.q3_max_history_span=2.0;
    staircase_cfg.period_median_samples=1;
    staircase_cfg.span_smoothing=1.0;
    FluxMatchedModule staircase(staircase_cfg);
    FluxMatchAcceptResult staircase_result;
    constexpr double staircase_dt=.143;
    for(int i=0;i<=100;++i){
        const double t=(i-100)*staircase_dt;
        RestMassSource z=source_at(i,t,exact_rate(t));
        z.characteristic_period=2.0/staircase_cfg.q3_target_period_fraction;
        staircase_result=staircase.accept_endpoint(z,true);
    }
    c.check(staircase_result.code==FluxMatchCode::ready&&
            staircase_result.quality.q3_fit_points==14&&
            staircase_result.quality.q3_control_fit_points==12&&
            staircase_result.quality.q3_validation_fit_points==9,
            "nominal short support avoids recursive point-count staircase",
            staircase_result.quality.q3_validation_fit_points,9.0);

    // At the calibrated minimum physical H3, cadence may require a wider
    // support to retain nine rows in .60H3.  The floor is applied after the
    // period EMA and is not fed back into it.
    FluxMatchConfig floor_span_cfg=cfg;
    floor_span_cfg.period_median_samples=1;
    floor_span_cfg.span_smoothing=1.0;
    FluxMatchedModule floor_span(floor_span_cfg);
    FluxMatchAcceptResult floor_span_result;
    constexpr double floor_dt=.14;
    for(int i=0;i<=100;++i){
        const double t=(i-100)*floor_dt;
        RestMassSource z=source_at(i,t,exact_rate(t));
        z.characteristic_period=53.0;
        floor_span_result=floor_span.accept_endpoint(z,true);
    }
    const double expected_cadence_span=8.0*floor_dt/
        floor_span_cfg.q3_validation_span_fraction;
    c.check(floor_span_result.code==FluxMatchCode::ready&&
            floor_span_result.quality.q3_cadence_floor_active&&
            !floor_span_result.quality.q3_cadence_cap_conflict&&
            floor_span_result.quality.q3_validation_fit_points>=9&&
            std::fabs(floor_span_result.quality.q3_period_selected_span-1.5)<
                2e-12&&
            std::fabs(floor_span_result.quality.q3_selected_span-
                      expected_cadence_span)<2e-12,
            "cadence floor preserves nine-point short-window evidence",
            floor_span_result.quality.q3_selected_span,
            expected_cadence_span);
    c.check(floor_span_result.quality.q3_in_calibrated_passband&&
            floor_span_result.quality.q3_omega_times_H<
                floor_span_cfg.q3_calibrated_passband_omegaH,
            "cadence-adjusted short support remains in calibrated passband",
            floor_span_result.quality.q3_omega_times_H,
            floor_span_cfg.q3_calibrated_passband_omegaH);

    // A cadence that would need H3 beyond the calibrated maximum is a hard fit
    // failure, not an endless warm-up or a reason to lower the nine-row gate.
    FluxMatchedModule cap_conflict(floor_span_cfg);
    FluxMatchAcceptResult cap_result;
    constexpr double coarse_dt=.20;
    for(int i=0;i<9;++i){
        const double t=(i-8)*coarse_dt;
        RestMassSource z=source_at(i,t,exact_rate(t));
        z.characteristic_period=53.0;
        cap_result=cap_conflict.accept_endpoint(z,true);
    }
    c.check(cap_result.code==FluxMatchCode::fit_failure&&
            cap_result.quality.q3_cadence_cap_conflict&&
            cap_result.quality.q3_cadence_required_span>
                floor_span_cfg.q3_max_history_span,
            "cadence requirement beyond calibrated H3 cap fails closed",
            cap_result.quality.q3_cadence_required_span,
            floor_span_cfg.q3_max_history_span);

    // Widening for point count must not launder a large gap.  These newest
    // eight intervals span 1.01, so the cadence floor grows to 1.6833; the
    // delivered-span gap ratio would pass, while .31/period_H3 correctly fails.
    FluxMatchedModule laundering(floor_span_cfg);
    FluxMatchAcceptResult laundering_result;
    long long laundering_step=0;
    for(double t=-12.0;t<=-1.11+1e-12;t+=.10){
        RestMassSource z=source_at(
            laundering_step++,t,exact_rate(t));
        z.characteristic_period=53.0;
        laundering_result=laundering.accept_endpoint(z,true);
    }
    const double tail_times[]={-1.01,-.91,-.81,-.71,-.61,
                               -.51,-.41,-.31,0.0};
    for(double t:tail_times){
        RestMassSource z=source_at(
            laundering_step++,t,exact_rate(t));
        z.characteristic_period=53.0;
        laundering_result=laundering.accept_endpoint(z,true);
    }
    c.check(laundering_result.code==FluxMatchCode::fit_failure&&
            laundering_result.quality.q3_actual_gap_fraction<=
                floor_span_cfg.q3_max_gap_fraction&&
            laundering_result.quality.q3_prefloor_gap_fraction>
                floor_span_cfg.q3_max_gap_fraction&&
            laundering_result.quality.q3_max_gap_fraction==
                laundering_result.quality.q3_prefloor_gap_fraction,
            "cadence floor cannot launder a pre-floor sampling gap",
            laundering_result.quality.q3_prefloor_gap_fraction,
            floor_span_cfg.q3_max_gap_fraction);

    // A smooth pulse confined to the last H3 disturbs the force-facing fit,
    // unlike the obsolete fixture whose impulses lived only in the long-Q2
    // window.  At least one independent raw-Q3 evidence gate must refuse it.
    FluxMatchedModule disturbed(cfg);FluxMatchAcceptResult pr;
    for(int i=0;i<=samples;++i){
        const double t=(i-samples)*dt;
        const double z=(t+.75)/.08;
        const Stf3 pulse=tmul(5.0*std::exp(-z*z),k);
        pr=disturbed.accept_endpoint(
            source_at(i,t,qadd(exact_rate(t),pulse)),true);
    }
    const bool pulse_evidence_failed=
        pr.quality.raw_q3_relative_disagreement>cfg.max_q3_span_spread||
        pr.quality.raw_q3_holdout_relative_error>
            cfg.max_q3_holdout_relative_error;
    c.check(pr.code==FluxMatchCode::derivative_error_exceeded&&
            pulse_evidence_failed,
            "localized fast-window disturbance is refused independently",
            std::max(pr.quality.raw_q3_relative_disagreement,
                     pr.quality.raw_q3_holdout_relative_error),
            cfg.max_q3_span_spread);

    // A gap larger than the declared fraction of H3 cannot be repaired by
    // adding many well-spaced rows elsewhere in the long history.
    FluxMatchedModule gapped(cfg);FluxMatchAcceptResult gr;
    long long gap_step=0;
    for(int i=0;i<=samples;++i){
        const double t=(i-samples)*dt;
        if(t>-.50&&t<0.0)continue;
        gr=gapped.accept_endpoint(
            source_at(gap_step++,t,exact_rate(t)),true);
    }
    c.check(gr.code==FluxMatchCode::fit_failure&&
            gr.quality.q3_max_gap_fraction>cfg.q3_max_gap_fraction,
            "under-resolved fast-window cadence gap is refused",
            gr.quality.q3_max_gap_fraction,cfg.q3_max_gap_fraction);

    // A separate old gap can lie outside every short-Q3/holdout window while
    // still corrupting the long Q2 fit.  The long-window cadence gate must
    // reject it independently rather than borrowing the excluded interval as
    // nominal support.
    FluxMatchedModule long_gapped(cfg);FluxMatchAcceptResult lgr;
    long long long_gap_step=0;
    for(int i=0;i<=samples;++i){
        const double t=(i-samples)*dt;
        if(t>-5.5&&t<-3.7)continue;
        lgr=long_gapped.accept_endpoint(
            source_at(long_gap_step++,t,exact_rate(t)),true);
    }
    c.check(lgr.code==FluxMatchCode::fit_failure&&
            lgr.quality.max_history_gap_fraction>
                cfg.max_history_gap_fraction,
            "under-resolved long-Q2 cadence gap is refused",
            lgr.quality.max_history_gap_fraction,
            cfg.max_history_gap_fraction);

    // The calibrated span fractions, polynomial order, and declared bandwidth
    // are one estimator schema.  Unvalidated variants must not silently run.
    std::vector<FluxMatchConfig> invalid;
    FluxMatchConfig bad=cfg;bad.q3_degree=3;invalid.push_back(bad);
    bad=cfg;bad.q3_control_span_fraction=.79;invalid.push_back(bad);
    bad=cfg;bad.q3_validation_span_fraction=.61;invalid.push_back(bad);
    bad=cfg;bad.q3_holdout_fraction=.39;invalid.push_back(bad);
    bad=cfg;bad.q3_min_history_span=2.6;invalid.push_back(bad);
    bad=cfg;bad.q3_calibrated_passband_omegaH=0.0;invalid.push_back(bad);
    bad=cfg;bad.q3_tested_envelope_omegaH=
        .5*bad.q3_calibrated_passband_omegaH;invalid.push_back(bad);
    bad=cfg;bad.max_history_gap_fraction=0.0;invalid.push_back(bad);
    bad=cfg;bad.startup_qualification_support_factor=.99;
    invalid.push_back(bad);
    int invalid_count=0;
    for(const FluxMatchConfig& ic:invalid){
        FluxMatchedModule m(ic);
        const FluxMatchAcceptResult ir=m.accept_endpoint(
            source_at(0,0.0,exact_rate(0.0)),true);
        if(ir.code==FluxMatchCode::invalid_configuration&&
           !ir.history_mutated)++invalid_count;
    }
    c.check(invalid_count==static_cast<int>(invalid.size()),
            "uncalibrated fast-Q3 schemas are invalid configurations",
            invalid_count,static_cast<double>(invalid.size()));

    FluxMatchConfig floor_cfg=cfg;
    floor_cfg.derivative_floor_factor=1.0e-2;
    auto constant=[&](double rate){
        FluxMatchedModule m(floor_cfg);FluxMatchAcceptResult out;
        for(int i=0;i<=samples;++i){
            const double t=(i-samples)*dt;
            RestMassSource s;s.valid=true;s.accepted_step=i;
            s.particle_count=4;s.t=t;s.mass=1.0;
            s.inertia={10.0,10.0,10.0,0.0,0.0,0.0};
            s.quadrupole=tmul(rate*t,h);
            s.quadrupole_rate=tmul(rate,h);
            s.rms_radius=1.0;s.rms_speed=1.0;
            s.characteristic_period=100.0;
            out=m.accept_endpoint(s,true);
        }
        return out;
    };
    const FluxMatchAcceptResult stationary=constant(0.0);
    c.check(stationary.code==FluxMatchCode::ready_zero_flux&&
            stationary.quality.zero_flux,
            "stationary sub-floor derivatives resolve as zero flux");
    const FluxMatchAcceptResult drifting=constant(1.0);
    c.check(drifting.code==FluxMatchCode::derivative_signal_unresolved&&
            !drifting.quality.zero_flux,
            "nonstationary sub-floor derivatives remain unresolved");
    const FluxMatchAcceptResult tiny=constant(1.0e-200);
    const bool tiny_refused=
        tiny.code==FluxMatchCode::derivative_signal_unresolved||
        tiny.code==FluxMatchCode::derivative_error_exceeded;
    c.check(tiny_refused&&tiny.code!=FluxMatchCode::ready_zero_flux&&
            !tiny.quality.zero_flux,
            "nonzero underflow-scale Qdot is never classified exact zero",
            static_cast<double>(tiny.code),
            static_cast<double>(FluxMatchCode::derivative_signal_unresolved));
}

void test_chirp_and_damping_derivative_evidence(Checks& c){
    FluxMatchConfig cfg;cfg.min_history_span=6.0;cfg.max_history_span=6.0;
    cfg.target_period_fraction=.06;cfg.min_fit_points=33;
    cfg.derivative_floor_factor=1.0e-12;
    cfg.max_harmonicity_residual=0.0;
    cfg.activation_history_spans=0.0;
    cfg.max_torque_projection_fraction=1.1;
    cfg.max_energy_relative_residual=1.1;
    cfg.max_reaction_to_pattern_acceleration=1.0e12;
    const Stf3 h=tmul(1.0/std::sqrt(2.0),
                      Stf3{1.0,-1.0,0.0,0.0,0.0,0.0});
    const Stf3 k=tmul(1.0/std::sqrt(2.0),
                      Stf3{0.0,0.0,0.0,1.0,0.0,0.0});
    constexpr int steps=480;constexpr double dt=.05,A=3.0;

    // An accelerating rotating phase has independently analytic derivatives:
    // y=A(cos(phi)H+sin(phi)K), phi'=omega, phi''=chirp.
    FluxMatchedModule chirped(cfg);FluxMatchAcceptResult cr;
    Stf3 chirp_truth3{};
    constexpr double final_omega=.10,chirp=.0015;
    for(int i=0;i<=steps;++i){
        const double t=(i-steps)*dt;
        const double phase=final_omega*t+.5*chirp*t*t;
        const double omega=final_omega+chirp*t;
        const double co=std::cos(phase),si=std::sin(phase);
        RestMassSource s;s.valid=true;s.accepted_step=i;
        s.particle_count=4;s.t=t;s.mass=1.0;
        s.inertia={10.0,10.0,10.0,0.0,0.0,0.0};s.quadrupole=h;
        s.quadrupole_rate=qadd(tmul(A*co,h),tmul(A*si,k));
        s.rms_radius=1.0;s.rms_speed=1.0;
        s.characteristic_period=2.0*PI/omega;
        cr=chirped.accept_endpoint(s,true);
    }
    chirp_truth3=qadd(tmul(-A*final_omega*final_omega,h),
                      tmul(A*chirp,k));
    const double chirp_error=tnorm(tsub(chirped.q3(),chirp_truth3)) /
                             tnorm(chirp_truth3);
    c.check(cr.code==FluxMatchCode::ready&&
            cr.quality.raw_q3_holdout_relative_error<
                cfg.max_q3_holdout_relative_error,
            "smooth analytic chirp passes separated-span and holdout evidence",
            cr.quality.raw_q3_holdout_relative_error,
            cfg.max_q3_holdout_relative_error);
    c.check(chirp_error<8e-2,
            "accepted chirp Q3 remains within calibrated accuracy band",
            chirp_error,8e-2);

    // A mode that decays by exp(-gamma t) changes by over thirtyfold across the
    // live window.  It is perfectly finite and analytic, but the short
    // quadratic model cannot predict its withheld newest samples reliably. The
    // operator must hold rather than emit a confident force from that fit.
    FluxMatchedModule damped(cfg);FluxMatchAcceptResult dr;
    constexpr double omega=.10,gamma=.60;
    for(int i=0;i<=steps;++i){
        const double t=(i-steps)*dt,phase=omega*t;
        const double envelope=std::exp(-gamma*t);
        RestMassSource s;s.valid=true;s.accepted_step=i;
        s.particle_count=4;s.t=t;s.mass=1.0;
        s.inertia={10.0,10.0,10.0,0.0,0.0,0.0};s.quadrupole=h;
        s.quadrupole_rate=qadd(tmul(A*envelope*std::cos(phase),h),
            tmul(A*envelope*std::sin(phase),k));
        s.rms_radius=1.0;s.rms_speed=1.0;
        s.characteristic_period=2.0*PI/omega;
        dr=damped.accept_endpoint(s,true);
    }
    c.check(dr.code==FluxMatchCode::startup_qualification_exceeded&&
            dr.code!=FluxMatchCode::ready,
            "persistent startup derivative failure hits bounded deadline",
            dr.quality.raw_q3_holdout_relative_error,
            cfg.max_q3_holdout_relative_error);
}

void test_noisy_irregular_qdot(Checks& c){
    struct Result {
        double e2=0,e3=0,max_e3=0,span=0,acceptance=0;
        int samples=0,opportunities=0,accepted=0,holds=0,unexpected=0;
    };
    auto run=[&](double T,unsigned long long seed){
        const double A=26.7,w=2.0*PI/T,base_dt=.102;
        std::vector<double> time;std::vector<Stf3> noise;
        double t=0.0;long double raw2=0.0L;
        const int n=(int)std::ceil((T+18.0)/base_dt);
        auto unit=[&](){seed=seed*6364136223846793005ULL+
            1442695040888963407ULL;return double((seed>>16)&0xffffffffULL)/
            4294967296.0-.5;};
        for(int k=0;k<n;++k){
            if(k)t+=base_dt*(1.0+.04*std::sin(.37*k));
            time.push_back(t);
            const double nx=unit(),ny=unit();
            Stf3 z{nx,ny,-nx-ny,unit(),unit(),unit()};
            noise.push_back(z);raw2+=tcontract(z,z);
        }
        const double signal2=2.0*A*A*w*w;
        const double scale=1.9e-5*std::sqrt(
            signal2/(double(raw2)/noise.size()));
        FluxMatchConfig fit_cfg;
        fit_cfg.max_reaction_to_pattern_acceleration=1.0e12;
        FluxMatchedModule m(fit_cfg);Result out;
        long double e2sum=0.0L,e3sum=0.0L;
        for(int k=0;k<n;++k){
            const double ph=w*time[k],co=std::cos(ph),si=std::sin(ph);
            RestMassSource s;s.valid=true;s.accepted_step=k;
            s.particle_count=4;s.t=time[k];s.mass=1.0;
            s.rms_radius=8.0;s.rms_speed=1.0;s.characteristic_period=T;
            s.quadrupole={A*co,-A*co,0.0,A*si,0.0,0.0};
            const double C=2.0*A;
            s.inertia={C+s.quadrupole.xx,C+s.quadrupole.yy,C,
                       s.quadrupole.xy,0.0,0.0};
            const Stf3 clean1{-A*w*si,A*w*si,0.0,A*w*co,0.0,0.0};
            s.quadrupole_rate={clean1.xx+scale*noise[k].xx,
                clean1.yy+scale*noise[k].yy,clean1.zz+scale*noise[k].zz,
                clean1.xy+scale*noise[k].xy,scale*noise[k].xz,
                scale*noise[k].yz};
            const Stf3 truth2{-A*w*w*co,A*w*w*co,0.0,-A*w*w*si,0.0,0.0};
            const Stf3 truth3{A*w*w*w*si,-A*w*w*w*si,0.0,
                              -A*w*w*w*co,0.0,0.0};
            const FluxMatchAcceptResult ar=m.accept_endpoint(s,true);
            if(time[k]>12.0){
                ++out.opportunities;
                if(ar.code==FluxMatchCode::ready||
                   ar.code==FluxMatchCode::ready_zero_flux)++out.accepted;
                else if(ar.code==FluxMatchCode::derivative_error_exceeded||
                        ar.code==FluxMatchCode::derivative_signal_unresolved||
                        ar.code==FluxMatchCode::startup_qualifying)
                    ++out.holds;
                else ++out.unexpected;
            }
            if(time[k]>time.back()-T&&ar.code==FluxMatchCode::ready){
                const double a2=tnorm(tsub(m.q2(),truth2))/tnorm(truth2);
                const double a3=tnorm(tsub(m.q3(),truth3))/tnorm(truth3);
                e2sum+=(long double)a2*a2;e3sum+=(long double)a3*a3;
                out.max_e3=std::max(out.max_e3,a3);
                ++out.samples;out.span=ar.quality.q3_actual_span;
            }
        }
        if(out.samples){out.e2=std::sqrt((double)(e2sum/out.samples));
            out.e3=std::sqrt((double)(e3sum/out.samples));}
        if(out.opportunities)
            out.acceptance=double(out.accepted)/out.opportunities;
        return out;
    };
    const Result slow=run(170.0,0x170ULL),mid=run(80.0,0x80ULL),
                 fast=run(53.0,0x53ULL);
    c.check(slow.samples>100&&mid.samples>100&&fast.samples>100&&
            slow.unexpected==0&&mid.unexpected==0&&fast.unexpected==0,
            "noisy irregular histories only enter calibrated derivative holds",
            slow.unexpected+mid.unexpected+fast.unexpected,0.0);
    c.check(slow.acceptance>.80,"T170 noisy derivative acceptance fraction",
            slow.acceptance,.80);
    c.check(mid.acceptance>.80,"T80 noisy derivative acceptance fraction",
            mid.acceptance,.80);
    c.check(fast.acceptance>.80,"T53 noisy derivative acceptance fraction",
            fast.acceptance,.80);
    const double worst2=std::max({slow.e2,mid.e2,fast.e2});
    const double worst3=std::max({slow.e3,mid.e3,fast.e3});
    c.check(worst2<2e-3,"noisy irregular causal Qdd RMS accuracy",worst2,2e-3);
    c.check(worst3<4e-2,"noisy irregular conditioned Q3 RMS accuracy",worst3,4e-2);
    c.check(std::max({slow.max_e3,mid.max_e3,fast.max_e3})<8e-2,
            "every accepted noisy Q3 stays within truth bound",
            std::max({slow.max_e3,mid.max_e3,fast.max_e3}),8e-2);
    c.check(fast.span<slow.span,"adaptive fast-Q3 window shortens with period",
            fast.span/slow.span,1.0);
}


void test_source_change_reset(Checks& c){
    // Removal + reaction composition v2 (owner decision 2026-08-19): an
    // escaper-removal compaction is a particle-set change that the bridge
    // reports through reset_for_source_change().  Unlike
    // rearm_startup_qualification() the derivative history is DROPPED (it
    // is not evidence across the jump), so the survivor set is accepted and
    // the operator re-enters the startup contract from nothing: fresh
    // warm-up, re-earned readiness, C2 ramp from zero.
    Orbit o;o.m1=.4;o.m2=.6;o.a=12.0;o.e=0.0;
    FluxMatchConfig cfg;
    FluxMatchedModule m(cfg);
    FluxMatchAcceptResult ar;
    OrbitState s;RestMassSource rs;
    const double dt=.1;
    int k=0;
    bool became_ready=false;
    for(;k<=600&&!became_ready;++k){
        const double t=(k-140)*dt;s=orbit_state(o,t);
        accumulate_rest_mass_source(k,t,s.x,s.w,s.weight,rs);
        ar=m.accept_endpoint(rs,true);
        became_ready=ar.code==FluxMatchCode::ready&&m.ready();
    }
    bool fully_active=false;
    for(;k<=2400&&became_ready&&!fully_active;++k){
        const double t=(k-140)*dt;s=orbit_state(o,t);
        accumulate_rest_mass_source(k,t,s.x,s.w,s.weight,rs);
        ar=m.accept_endpoint(rs,true);
        if(ar.code!=FluxMatchCode::ready){became_ready=false;break;}
        RestMassAction a;a.accepted_step=k;a.t=t;a.position=s.x;
        a.velocity=s.w;a.mass=s.weight;
        const FluxMatchedEvaluation ev=m.evaluate(a);
        fully_active=ev.valid&&ev.quality.reaction_activation>=1.0;
    }
    c.check(became_ready&&fully_active,
            "source-change fixture reaches full activation");
    const long long resets_before=m.source_change_resets();
    const long long episodes_before=m.requalification_episodes();
    // Established contract, untouched: a changed particle set is refused
    // while the history stands.
    RestMassSource changed=rs;changed.accepted_step=k;changed.t=(k-140)*dt;
    ++changed.particle_count;
    const FluxMatchAcceptResult refused=m.accept_endpoint(changed,true);
    c.check(refused.code==FluxMatchCode::particle_set_changed&&
            !refused.history_mutated,
            "particle-set change stays refused without a source-change reset");
    m.reset_for_source_change();
    c.check(!m.ready()&&m.source_change_resets()==resets_before+1&&
                m.requalification_episodes()==episodes_before,
            "source-change reset drops readiness, counts itself, and leaves "
            "fade episodes alone");
    // The survivor set -- a different identity: the same orbit with body 1
    // carried as two half-mass particles at one state (identical Q/Qdot,
    // count 3, and an evaluation action consistent with it) -- is accepted
    // as a FRESH warm-up and must re-earn readiness through the startup
    // contract; the first ready evaluation ramps from zero, not from the
    // pre-reset full activation.
    bool warm_first=false,ready_again=false,ramp_from_zero=false,
         unexpected=false;
    int rows=0;
    for(;k<=6000&&!ready_again&&!unexpected;++k){
        const double t=(k-140)*dt;s=orbit_state(o,t);
        std::vector<Vec3> x3=s.x,w3=s.w;std::vector<double> m3=s.weight;
        x3.push_back(s.x[0]);w3.push_back(s.w[0]);
        m3[0]*=.5;m3.push_back(m3[0]);
        accumulate_rest_mass_source(k,t,x3,w3,m3,rs);
        ar=m.accept_endpoint(rs,true);
        if(rows==0) warm_first=ar.code==FluxMatchCode::warming_up&&
                               ar.history_mutated;
        ++rows;
        if(ar.code==FluxMatchCode::ready){
            ready_again=true;
            RestMassAction a;a.accepted_step=k;a.t=t;a.position=x3;
            a.velocity=w3;a.mass=m3;
            const FluxMatchedEvaluation ev=m.evaluate(a);
            ramp_from_zero=ev.valid&&ev.quality.reaction_activation<1.0;
        } else if(ar.code!=FluxMatchCode::warming_up&&
                  ar.code!=FluxMatchCode::startup_qualifying){
            unexpected=true;
        }
    }
    c.check(warm_first,
            "post-reset first row is a fresh warm-up on the survivor set");
    c.check(ready_again&&!unexpected,
            "post-reset operator re-earns readiness through the startup "
            "contract",(double)rows,1.0);
    c.check(ramp_from_zero,
            "post-reset first ready evaluation ramps C2 from zero");
}

} // namespace

int main(){
    Checks c;
    c.check(BURKE_THORNE_COEFFICIENT==.4,
            "fixed 2/5 coefficient; no normalization knob");
    test_fail_closed(c);
    test_circular(c);
    test_eccentric(c);
    test_covariance(c);
    test_distributed_adjoint_and_threads(c);
    test_rest_mass_flux_operator(c);
    test_reaction_activation(c);
    test_rest_mass_eccentric_and_trust_covariance(c);
    test_rest_mass_derivative_and_incompatibility(c);
    test_rest_mass_derivative_gate_contract(c);
    test_chirp_and_damping_derivative_evidence(c);
    test_noisy_irregular_qdot(c);
    test_source_change_reset(c);
    std::cout<<"SUMMARY failures="<<c.failed<<"\n";
    return c.failed?1:0;
}
