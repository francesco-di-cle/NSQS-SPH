// Focused public-API regression for the cohesive material artificial-
// viscosity heat split.  This deliberately does not include implementation
// files: evo_rhs() and the ExactJ API are the contract under test.
#include "xcfc_evolve.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace xcfc;

namespace {

int failures = 0;

void check(bool ok, const char* what) {
    if (!ok) {
        ++failures;
        std::fprintf(stderr, "FAIL: %s\n", what);
    }
}

enum class Flow { Compression, Expansion, EqualVelocity };

struct State {
    RelParticles p;
    std::vector<double> sx, sy, sz, eps;
};

struct Run {
    RelParticles p;
    std::vector<double> sx, sy, sz, eps;
    EvoRHS rhs;
    PrimStats stats;
};

const std::array<std::array<double,3>,6> xyz = {{
    {{-0.60, -0.20,  0.10}},
    {{ 0.55,  0.25, -0.15}},
    {{-0.15,  0.55,  0.20}},
    {{ 0.20, -0.55, -0.25}},
    {{ 0.50, -0.15,  0.35}},
    {{-0.45,  0.10, -0.40}}
}};

const std::array<double,6> masses = {{0.11, 0.17, 0.13, 0.23, 0.19, 0.29}};

State make_state(const HybridEOS& eos0, const HybridEOS* eos1,
                 Flow flow) {
    const size_t N = xyz.size();
    State q;
    RelParticles& p = q.p;
    p.geom.x.resize(N); p.geom.y.resize(N); p.geom.z.resize(N);
    p.geom.rb.resize(N); p.geom.h.assign(N, 1.0);
    p.geom.m.assign(masses.begin(), masses.end());
    p.geom.rho.resize(N); p.geom.u.resize(N); p.geom.Pp.resize(N);
    p.D.resize(N); p.Sx.resize(N); p.Sy.resize(N); p.Sz.resize(N);
    p.tau.resize(N); p.Omega.assign(N, 1.0); p.Wlor.resize(N);
    p.psi.assign(N, 1.0); p.alpha.assign(N, 1.0);
    p.gpsix.assign(N, 0.0); p.gpsiy.assign(N, 0.0);
    p.gpsiz.assign(N, 0.0); p.galx.assign(N, 0.0);
    p.galy.assign(N, 0.0); p.galz.assign(N, 0.0);
    q.sx.resize(N); q.sy.resize(N); q.sz.resize(N); q.eps.resize(N);
    if (eos1) {
        p.species.resize(N);
        for (size_t a = 0; a < N; ++a)
            p.species[a] = static_cast<unsigned char>(a & 1u);
    }

    // Rest is the exact equal-velocity control.  A common nonzero primitive
    // velocity carried by particles with different enthalpies has different
    // rounded canonical momenta and can recover a last-bit relative velocity;
    // that is a recovery-roundoff probe, not an exact dormant-AV oracle.
    const std::array<double,3> common = flow == Flow::EqualVelocity
        ? std::array<double,3>{{0.0,0.0,0.0}}
        : std::array<double,3>{{0.017,-0.011,0.006}};
    const double rate = flow == Flow::Compression ? -0.11
                      : flow == Flow::Expansion   ?  0.11 : 0.0;
    for (size_t a = 0; a < N; ++a) {
        p.geom.x[a] = xyz[a][0]; p.geom.y[a] = xyz[a][1];
        p.geom.z[a] = xyz[a][2];
        p.geom.rb[a] = std::sqrt(xyz[a][0]*xyz[a][0] +
                                 xyz[a][1]*xyz[a][1] +
                                 xyz[a][2]*xyz[a][2]);
        const HybridEOS& eos = eos1 && p.species[a] ? *eos1 : eos0;
        const double rho = eos.kind == EosKind::StrangeBag
                         ? eos.surface_rho() * (1.15 + 0.03*(double)a)
                         : 8.0e-4 * (1.0 + 0.07*(double)a);
        const double kappa = 0.025 + 0.002*(double)a;
        const double u = eos.u_cold(rho) +
                         kappa*std::pow(rho, eos.Gamma_th - 1.0);
        const double P = eos.P(rho, u);
        const double h = eos.h(rho, u);
        const double vx = common[0] + rate*xyz[a][0];
        const double vy = common[1] + rate*xyz[a][1];
        const double vz = common[2] + rate*xyz[a][2];
        const double v2 = vx*vx + vy*vy + vz*vz;
        check(std::isfinite(rho) && rho > 0.0 && std::isfinite(u) &&
              std::isfinite(P) && std::isfinite(h) && h > 0.0 && v2 < 1.0,
              "fixture thermodynamics are admissible");
        const double W = 1.0/std::sqrt(1.0-v2);
        q.sx[a] = h*W*vx; q.sy[a] = h*W*vy; q.sz[a] = h*W*vz;
        q.eps[a] = h*W - P/(rho*W);
        p.D[a] = rho*W;
        p.Sx[a] = p.D[a]*q.sx[a]; p.Sy[a] = p.D[a]*q.sy[a];
        p.Sz[a] = p.D[a]*q.sz[a];
        p.tau[a] = p.D[a]*(q.eps[a]-1.0);
        p.Wlor[a] = W;
        p.geom.rho[a] = rho; p.geom.u[a] = u; p.geom.Pp[a] = P;
    }
    return q;
}

EvoParams params(bool av, bool heat) {
    EvoParams ep;
    ep.flavor = SphFlavor::Hbar;
    ep.av_on = av;
    ep.av_alpha = 1.0;
    ep.av_beta = 2.0;
    ep.av_eps = 0.01;
    ep.cohesive_material_av_entropy = heat;
    ep.cond_alpha = 0.0;
    ep.cohesive_tensile = false;
    ep.vector_sector = false;
    ep.binary_rr = false;
    ep.rho_atm = 1.0e-15;
    ep.prim_tol = 1.0e-13;
    return ep;
}

Run run_rhs(const State& s, const HybridEOS& eos0, const HybridEOS* eos1,
            bool av, bool heat, int threads) {
#ifdef _OPENMP
    omp_set_dynamic(0);
    omp_set_num_threads(threads);
#else
    (void)threads;
#endif
    Run r;
    r.p = s.p; r.sx = s.sx; r.sy = s.sy; r.sz = s.sz; r.eps = s.eps;
    r.stats.reset();
    const EvoParams ep = params(av, heat);
    r.rhs = eos1
          ? evo_rhs(ep, r.p, eos0, *eos1,
                    r.sx, r.sy, r.sz, r.eps, r.stats)
          : evo_rhs(ep, r.p, eos0,
                    r.sx, r.sy, r.sz, r.eps, r.stats);
    return r;
}

long long rejected(const PrimStats& s) {
    return s.n_atmosphere + s.n_S_rescaled + s.n_tau_floored +
           s.n_u_clamped + s.n_no_converge + s.n_nonfinite +
           s.n_no_bracket + s.n_rho_domain;
}

bool same_bits(const std::vector<double>& a,
               const std::vector<double>& b) {
    return a.size() == b.size() &&
           (a.empty() || std::memcmp(a.data(), b.data(),
                                     a.size()*sizeof(double)) == 0);
}

double relative_difference(const std::vector<double>& a,
                           const std::vector<double>& b) {
    if (a.size() != b.size()) return std::numeric_limits<double>::infinity();
    double d = 0.0;
    for (size_t i = 0; i < a.size(); ++i) {
        const double scale = std::max(1.0e-300,
            std::max(std::fabs(a[i]), std::fabs(b[i])));
        d = std::max(d, std::fabs(a[i]-b[i])/scale);
    }
    return d;
}

struct IdentityReceipt {
    double heat_min = 1.0e300, heat_sum = 0.0;
    double local_rel = 0.0, momentum_rel = 0.0, torque_rel = 0.0;
    double energy_rel = 0.0;
};

IdentityReceipt check_identity(const State& state, const Run& on,
                               const Run& off) {
    IdentityReceipt z;
    const size_t N = state.p.n();
    check(on.rhs.Hav.size() == N, "material AV heat has particle layout");
    check(off.rhs.Hav.empty(), "AV-off public RHS leaves Hav empty");
    double px=0.0, py=0.0, pz=0.0, pscale=0.0;
    double tx=0.0, ty=0.0, tz=0.0, tscale=0.0;
    double e=0.0, escale=0.0;
    if (on.rhs.Hav.size() != N) return z;
    for (size_t a = 0; a < N; ++a) {
        const double m = state.p.geom.m[a];
        const double fx = on.rhs.Fx[a]-off.rhs.Fx[a];
        const double fy = on.rhs.Fy[a]-off.rhs.Fy[a];
        const double fz = on.rhs.Fz[a]-off.rhs.Fz[a];
        const double dg = on.rhs.G[a]-off.rhs.G[a];
        const double wf = on.rhs.wx[a]*fx + on.rhs.wy[a]*fy +
                          on.rhs.wz[a]*fz;
        const double want = dg-wf;
        const double hav = on.rhs.Hav[a];
        const double lscale = std::max(1.0e-300,
            std::fabs(hav)+std::fabs(dg)+std::fabs(wf));
        z.local_rel = std::max(z.local_rel, std::fabs(hav-want)/lscale);
        z.heat_min = std::min(z.heat_min, hav);
        z.heat_sum += m*hav;
        px += m*fx; py += m*fy; pz += m*fz;
        pscale += m*std::sqrt(fx*fx+fy*fy+fz*fz);
        const double x=state.p.geom.x[a], y=state.p.geom.y[a],
                     zz=state.p.geom.z[a];
        const double cx=y*fz-zz*fy, cy=zz*fx-x*fz, cz=x*fy-y*fx;
        tx += m*cx; ty += m*cy; tz += m*cz;
        tscale += m*std::sqrt(cx*cx+cy*cy+cz*cz);
        e += m*dg; escale += std::fabs(m*dg);
    }
    z.momentum_rel=std::sqrt(px*px+py*py+pz*pz)/
                   std::max(pscale,1.0e-300);
    z.torque_rel=std::sqrt(tx*tx+ty*ty+tz*tz)/
                 std::max(tscale,1.0e-300);
    z.energy_rel=std::fabs(e)/std::max(escale,1.0e-300);
    return z;
}

void require_zero_av(const State& state, const HybridEOS& eos0,
                     const HybridEOS* eos1, const char* label) {
    const Run on=run_rhs(state,eos0,eos1,true,true,1);
    const Run off=run_rhs(state,eos0,eos1,false,false,1);
    bool hz=on.rhs.Hav.size()==state.p.n();
    bool dfz=on.rhs.Fx.size()==off.rhs.Fx.size();
    if (hz) for (double h:on.rhs.Hav) hz=hz && h==0.0;
    if (dfz) {
        dfz=same_bits(on.rhs.Fx,off.rhs.Fx) &&
            same_bits(on.rhs.Fy,off.rhs.Fy) &&
            same_bits(on.rhs.Fz,off.rhs.Fz) &&
            same_bits(on.rhs.G,off.rhs.G);
    }
    std::printf("%s Hav_exact_zero=%d av_delta_bit_zero=%d\n",
                label,(int)hz,(int)dfz);
    check(hz,"non-compressive flow has exactly zero AV heat");
    check(dfz,"non-compressive AV-on minus AV-off is bit zero");
}

double exact_j_derivative_error(const HybridEOS& eos, double rho) {
    const double kappa=0.03;
    ExactJInvariant q; q.tag=ExactJTag::Thermal; q.sigma=kappa;
    const double u=eos.u_cold(rho)+kappa*std::pow(rho,eos.Gamma_th-1.0);
    const double P=eos.P(rho,u), h=eos.h(rho,u);
    const double vx=0.12,vy=-0.04,vz=0.02;
    const double W=1.0/std::sqrt(1.0-vx*vx-vy*vy-vz*vz);
    const double D=rho*W, sx=h*W*vx,sy=h*W*vy,sz=h*W*vz;
    ExactJMetric g;
    Prim src; src.rho=rho;src.u=u;src.P=P;src.W=W;
    src.vx=vx;src.vy=vy;src.vz=vz;
    const double eps=h*W-P/(rho*W);
    ExactJPolicy pol;
    ExactJResult c;
    const ExactJStatus sc=exact_j_reconstruct(
        eos,pol,D,sx,sy,sz,q,g,src,eps,c,nullptr);
    if (sc!=ExactJStatus::Ok) return std::numeric_limits<double>::infinity();
    const double dk=kappa*1.0e-3;
    ExactJInvariant qm=q,qp=q; qm.sigma-=dk; qp.sigma+=dk;
    ExactJResult m,p;
    const ExactJStatus sm=exact_j_reconstruct(
        eos,pol,D,sx,sy,sz,qm,g,c.prim,c.eps,m,nullptr);
    const ExactJStatus sp=exact_j_reconstruct(
        eos,pol,D,sx,sy,sz,qp,g,c.prim,c.eps,p,nullptr);
    if (sm!=ExactJStatus::Ok || sp!=ExactJStatus::Ok)
        return std::numeric_limits<double>::infinity();
    const double measured=(p.eps-m.eps)/(2.0*dk);
    const double expected=std::pow(c.prim.rho,eos.Gamma_th-1.0)/c.prim.W;
    return std::fabs(measured-expected)/std::max(std::fabs(expected),1e-300);
}

void compression_suite(const HybridEOS& eos0, const HybridEOS* eos1,
                       const char* label) {
    const State state=make_state(eos0,eos1,Flow::Compression);
    const Run off=run_rhs(state,eos0,eos1,false,false,1);
    const Run legacy=run_rhs(state,eos0,eos1,true,false,1);
    const Run on1=run_rhs(state,eos0,eos1,true,true,1);
    const Run on4=run_rhs(state,eos0,eos1,true,true,4);
    check(rejected(off.stats)==0 && rejected(legacy.stats)==0 &&
          rejected(on1.stats)==0 && rejected(on4.stats)==0,
          "canonical fixtures recover without repairs/refusals");
    const bool instrument_neutral=
        same_bits(legacy.rhs.Fx,on1.rhs.Fx) &&
        same_bits(legacy.rhs.Fy,on1.rhs.Fy) &&
        same_bits(legacy.rhs.Fz,on1.rhs.Fz) &&
        same_bits(legacy.rhs.G,on1.rhs.G);
    check(instrument_neutral,"Hav collection does not alter AV force/G");
    const IdentityReceipt z=check_identity(state,on1,off);
    check(z.heat_min>=0.0 && z.heat_sum>0.0,
          "compression produces non-negative non-vacuous heat");
    check(z.local_rel<3.0e-12,"per-particle Hav=dG-w.dF identity");
    check(z.momentum_rel<3.0e-12,"unequal-mass AV linear momentum closure");
    check(z.torque_rel<3.0e-12,"unequal-mass AV angular momentum closure");
    check(z.energy_rel<3.0e-12,"AV pair canonical-energy closure");
    const double thread_rel=std::max({
        relative_difference(on1.rhs.Fx,on4.rhs.Fx),
        relative_difference(on1.rhs.Fy,on4.rhs.Fy),
        relative_difference(on1.rhs.Fz,on4.rhs.Fz),
        relative_difference(on1.rhs.G,on4.rhs.G),
        relative_difference(on1.rhs.Hav,on4.rhs.Hav)});
    check(thread_rel<3.0e-13,"one/four-thread AV ladder");
    std::printf("%s heat_min=%.17g heat_sum=%.17g local_rel=%.3e "
                "P_rel=%.3e J_rel=%.3e E_rel=%.3e threads_rel=%.3e "
                "instrument_bit_identity=%d\n",
                label,z.heat_min,z.heat_sum,z.local_rel,z.momentum_rel,
                z.torque_rel,z.energy_rel,thread_rel,(int)instrument_neutral);
}

} // namespace

int main() {
    const HybridEOS hadron=make_poly(100.0,2.0,1.75);
    const HybridEOS strange=make_strange_bag(135.0,0.7,100.0,80.0);

    compression_suite(hadron,nullptr,"homogeneous_compression");
    compression_suite(hadron,&strange,"mixed_compression");
    require_zero_av(make_state(hadron,nullptr,Flow::Expansion),
                    hadron,nullptr,"homogeneous_expansion");
    require_zero_av(make_state(hadron,nullptr,Flow::EqualVelocity),
                    hadron,nullptr,"homogeneous_equal_velocity");
    require_zero_av(make_state(hadron,&strange,Flow::Expansion),
                    hadron,&strange,"mixed_expansion");

    // AV off must not allocate or expose the material heat channel.  The
    // collector-only control also proves its dormant arithmetic is neutral.
    {
        const State s=make_state(hadron,nullptr,Flow::Compression);
        const Run plain=run_rhs(s,hadron,nullptr,false,false,1);
        const Run collector=run_rhs(s,hadron,nullptr,false,true,1);
        const bool neutral=plain.rhs.Hav.empty() &&
            collector.rhs.Hav.size()==s.p.n() &&
            std::all_of(collector.rhs.Hav.begin(),collector.rhs.Hav.end(),
                        [](double x){ return x==0.0; }) &&
            same_bits(plain.rhs.Fx,collector.rhs.Fx) &&
            same_bits(plain.rhs.Fy,collector.rhs.Fy) &&
            same_bits(plain.rhs.Fz,collector.rhs.Fz) &&
            same_bits(plain.rhs.G,collector.rhs.G);
        std::printf("av_off collector_neutral=%d\n",(int)neutral);
        check(neutral,"AV-off collector identity");
    }

    const double dh=exact_j_derivative_error(hadron,9.0e-4);
    const double ds=exact_j_derivative_error(
        strange,1.35*strange.surface_rho());
    std::printf("exactJ_material_derivative hadron_rel=%.3e strange_rel=%.3e\n",
                dh,ds);
    check(dh<2.0e-6 && ds<2.0e-6,
          "ExactJ material derivative alpha*rho^(Gamma-1)/W");

    // The public API exposes the semi-discrete heat and ExactJ reconstruction,
    // but not the private transactional entropy-advance helper.  Trajectory
    // kick ordering and cold->thermal commit are therefore intentionally left
    // to the production smoke tests rather than mirrored here.
    if (failures==0) {
        std::printf("XCFC_MATERIAL_AV PASS entropy_advance_api=INACCESSIBLE\n");
        return 0;
    }
    std::printf("XCFC_MATERIAL_AV FAIL failures=%d "
                "entropy_advance_api=INACCESSIBLE\n",failures);
    return 1;
}
