#include "xcfc_surface.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <utility>

namespace xcfc {
namespace {

constexpr double PI = 3.141592653589793238462643383279502884;

double kernel_shape(double q) {
    if (q < 0.0) return std::numeric_limits<double>::quiet_NaN();
    if (q < 1.0) return 1.0 - 1.5*q*q + 0.75*q*q*q;
    if (q < 2.0) {
        const double t=2.0-q;
        return 0.25*t*t*t;
    }
    return 0.0;
}

double kernel_shape_derivative(double q) {
    if (q < 0.0) return std::numeric_limits<double>::quiet_NaN();
    if (q < 1.0) return -3.0*q + 2.25*q*q;
    if (q < 2.0) {
        const double t=2.0-q;
        return -0.75*t*t;
    }
    return 0.0;
}

double kernel_W(double r,double h) {
    const double ih=1.0/h;
    return kernel_shape(r*ih)*ih*ih*ih/PI;
}

double kernel_dWdr(double r,double h) {
    const double ih=1.0/h;
    return kernel_shape_derivative(r*ih)*ih*ih*ih*ih/PI;
}

double kernel_dWdh(double r,double h) {
    const double ih=1.0/h;
    const double q=r*ih;
    return -(3.0*kernel_shape(q)+q*kernel_shape_derivative(q))
           *ih*ih*ih*ih/PI;
}

double eta_from_nngb(double nngb) {
    return 0.5*std::cbrt(3.0*nngb/(4.0*PI));
}

bool finite_particle_layout(const Particles& p) {
    const std::size_t n=p.n();
    if (n==0 || p.y.size()!=n || p.z.size()!=n || p.m.size()!=n) return false;
    for (std::size_t a=0;a<n;++a) {
        if (!(std::isfinite(p.x[a]) && std::isfinite(p.y[a]) &&
              std::isfinite(p.z[a]) && std::isfinite(p.m[a]) && p.m[a]>0.0))
            return false;
    }
    return true;
}

double norm3(long double x,long double y,long double z) {
    return static_cast<double>(std::sqrt(x*x+y*y+z*z));
}

void fnv_byte(std::uint64_t& h,unsigned char v) {
    h^=static_cast<std::uint64_t>(v);
    h*=UINT64_C(1099511628211);
}

void fnv_u64(std::uint64_t& h,std::uint64_t v) {
    for (unsigned k=0;k<8;++k) fnv_byte(h,static_cast<unsigned char>(v>>(8*k)));
}

void fnv_vector(std::uint64_t& h,const std::vector<double>& v) {
    fnv_u64(h,static_cast<std::uint64_t>(v.size()));
    for (double x:v) {
        std::uint64_t bits=0;
        static_assert(sizeof bits==sizeof x,"binary64 hash size mismatch");
        std::memcpy(&bits,&x,sizeof bits);
        fnv_u64(h,bits);
    }
}

std::uint64_t fnv_bytes(const unsigned char* p,std::size_t n) {
    std::uint64_t h=UINT64_C(14695981039346656037);
    for (std::size_t i=0;i<n;++i) fnv_byte(h,p[i]);
    return h;
}

template<class T>
void append_scalar(std::vector<unsigned char>& b,const T& v) {
    const std::size_t q=b.size();
    b.resize(q+sizeof(T));
    std::memcpy(b.data()+q,&v,sizeof(T));
}

void append_data(std::vector<unsigned char>& b,const void* p,std::size_t n) {
    const std::size_t q=b.size();
    b.resize(q+n);
    if (n) std::memcpy(b.data()+q,p,n);
}

template<class T>
bool take_scalar(const unsigned char* b,std::size_t limit,std::size_t& q,T& v) {
    if (q>limit || sizeof(T)>limit-q) return false;
    std::memcpy(&v,b+q,sizeof(T));
    q+=sizeof(T);
    return true;
}

} // anonymous namespace

std::uint64_t surface_support_hash(const SurfaceSupportState& state) {
    std::uint64_t h=UINT64_C(14695981039346656037);
    fnv_byte(h,static_cast<unsigned char>(state.mode));
    fnv_vector(h,state.factor);
    fnv_vector(h,state.D_reference);
    fnv_vector(h,state.h_reference);
    fnv_vector(h,state.Omega_reference);
    return h;
}

bool surface_support_admissible(const SurfaceSupportState& state,
                                SurfaceSupportUse use) {
    if (!state.enabled()) return true;
    return use==SurfaceSupportUse::IsolatedSingleFreeSurface;
}

bool serialize_surface_support(const SurfaceSupportState& state,
                               std::vector<unsigned char>& bytes) {
    const std::size_t n=state.size();
    if (!state.enabled() || n==0 || state.D_reference.size()!=n ||
        state.h_reference.size()!=n || state.Omega_reference.size()!=n ||
        state.fnv1a64!=surface_support_hash(state)) return false;
    for (std::size_t a=0;a<n;++a) {
        if (!(std::isfinite(state.factor[a]) && state.factor[a]>0.0 &&
              std::isfinite(state.D_reference[a]) && state.D_reference[a]>0.0 &&
              std::isfinite(state.h_reference[a]) && state.h_reference[a]>0.0 &&
              std::isfinite(state.Omega_reference[a]) &&
              state.Omega_reference[a]>0.0)) return false;
    }
    std::vector<unsigned char> candidate;
    candidate.reserve(48+4*n*sizeof(double));
    append_data(candidate,"XCSURF01",8);
    const std::uint32_t version=1;
    const std::uint32_t mode=static_cast<std::uint32_t>(state.mode);
    const std::uint64_t endian=UINT64_C(0x0102030405060708);
    const std::uint64_t nn=static_cast<std::uint64_t>(n);
    append_scalar(candidate,version); append_scalar(candidate,mode);
    append_scalar(candidate,endian); append_scalar(candidate,nn);
    append_scalar(candidate,state.fnv1a64);
    append_data(candidate,state.factor.data(),n*sizeof(double));
    append_data(candidate,state.D_reference.data(),n*sizeof(double));
    append_data(candidate,state.h_reference.data(),n*sizeof(double));
    append_data(candidate,state.Omega_reference.data(),n*sizeof(double));
    const std::uint64_t checksum=fnv_bytes(candidate.data(),candidate.size());
    append_scalar(candidate,checksum);
    bytes.swap(candidate);
    return true;
}

bool deserialize_surface_support(const unsigned char* bytes,std::size_t size,
                                 SurfaceSupportState& state) {
    if (!bytes || size<48 || std::memcmp(bytes,"XCSURF01",8)!=0) return false;
    std::uint64_t stored_checksum=0;
    std::memcpy(&stored_checksum,bytes+size-sizeof(stored_checksum),
                sizeof(stored_checksum));
    if (stored_checksum!=fnv_bytes(bytes,size-sizeof(stored_checksum))) return false;
    const std::size_t limit=size-sizeof(stored_checksum);
    std::size_t q=8;
    std::uint32_t version=0,mode=0;
    std::uint64_t endian=0,n64=0,stored_hash=0;
    if (!take_scalar(bytes,limit,q,version) ||
        !take_scalar(bytes,limit,q,mode) ||
        !take_scalar(bytes,limit,q,endian) ||
        !take_scalar(bytes,limit,q,n64) ||
        !take_scalar(bytes,limit,q,stored_hash) || version!=1 ||
        mode!=static_cast<std::uint32_t>(SurfaceSupportMode::ReferenceKernel) ||
        endian!=UINT64_C(0x0102030405060708) || n64==0 || n64>100000000 ||
        n64>static_cast<std::uint64_t>(
            std::numeric_limits<std::size_t>::max()/sizeof(double))) return false;
    const std::size_t n=static_cast<std::size_t>(n64),array_bytes=n*sizeof(double);
    if (q>limit || array_bytes>(limit-q)/4 || q+4*array_bytes!=limit) return false;
    SurfaceSupportState candidate;
    candidate.mode=SurfaceSupportMode::ReferenceKernel;
    candidate.factor.resize(n); candidate.D_reference.resize(n);
    candidate.h_reference.resize(n); candidate.Omega_reference.resize(n);
    std::memcpy(candidate.factor.data(),bytes+q,array_bytes); q+=array_bytes;
    std::memcpy(candidate.D_reference.data(),bytes+q,array_bytes); q+=array_bytes;
    std::memcpy(candidate.h_reference.data(),bytes+q,array_bytes); q+=array_bytes;
    std::memcpy(candidate.Omega_reference.data(),bytes+q,array_bytes); q+=array_bytes;
    candidate.fnv1a64=stored_hash;
    if (q!=limit || candidate.fnv1a64!=surface_support_hash(candidate)) return false;
    for (std::size_t a=0;a<n;++a) {
        if (!(std::isfinite(candidate.factor[a]) && candidate.factor[a]>0.0 &&
              std::isfinite(candidate.D_reference[a]) &&
              candidate.D_reference[a]>0.0 &&
              std::isfinite(candidate.h_reference[a]) &&
              candidate.h_reference[a]>0.0 &&
              std::isfinite(candidate.Omega_reference[a]) &&
              candidate.Omega_reference[a]>0.0)) return false;
    }
    state=std::move(candidate);
    return true;
}

bool calibrate_surface_support(
    const Particles& particles,
    const std::vector<double>& psi_reference,
    const std::vector<double>& rho_reference,
    const HybridEOS& eos,
    const SurfaceSupportOptions& options,
    SurfaceSupportState& out,
    SurfaceSupportCalibration& report) {
    report=SurfaceSupportCalibration{};
    if (!options.enabled) {
        report.default_off_noop=true;
        report.particle_state_immutable=true;
        report.valid=true;
        return true;
    }
    report.attempted=true;
    const std::size_t n=particles.n();
    report.particles=n;
    const double rho_surface=eos.surface_rho();
    report.rho_surface=rho_surface;
    report.finite_density_surface=
        eos.kind==EosKind::StrangeBag && eos.cohesive() &&
        std::isfinite(rho_surface) && rho_surface>0.0;
    if (!finite_particle_layout(particles) || psi_reference.size()!=n ||
        rho_reference.size()!=n || !report.finite_density_surface ||
        !(std::isfinite(options.nngb) && options.nngb>0.0) ||
        !(std::isfinite(options.hmax) && options.hmax>0.0) ||
        !(std::isfinite(options.pressure_roundoff_ulps) &&
          options.pressure_roundoff_ulps>=0.0))
        return false;

    SurfaceSupportState candidate;
    candidate.mode=SurfaceSupportMode::ReferenceKernel;
    candidate.factor.resize(n);
    candidate.D_reference.resize(n);
    candidate.h_reference.resize(n);
    candidate.Omega_reference.resize(n);

    const double eta=eta_from_nngb(options.nngb);
    double m0=0.0;
    for (double m:particles.m) m0+=m;
    report.M0_baryon=m0;
    report.baryon_mass_exact=true; // inputs are const; no mass is reconstructed
    report.particle_state_immutable=true;
    report.input_valid=true;

    report.factor_min=std::numeric_limits<double>::infinity();
    report.factor_max=0.0;
    report.surface_factor_min=std::numeric_limits<double>::infinity();
    report.surface_factor_max=0.0;
    report.corrected_pressure_min=std::numeric_limits<double>::infinity();
    report.omega_min=std::numeric_limits<double>::infinity();
    report.omega_max=-std::numeric_limits<double>::infinity();
    double factor_msum=0.0;
    long double raw_err2=0.0L,corr_err2=0.0L,ref2=0.0L;

    for (std::size_t a=0;a<n;++a) {
        const double psi=psi_reference[a],rho=rho_reference[a];
        if (!(std::isfinite(psi) && psi>0.0 && std::isfinite(rho) &&
              rho>=rho_surface))
            return false;
        const double ps2=psi*psi,ps6=ps2*ps2*ps2;
        const double Dref=ps6*rho;
        if (!(std::isfinite(Dref) && Dref>0.0)) return false;
        double h=eta*std::cbrt(particles.m[a]/Dref);
        if (h>options.hmax) h=options.hmax;
        if (!(std::isfinite(h) && h>0.0)) return false;

        double raw=0.0,sdh=0.0;
        const double support=2.0*h;
        for (std::size_t b=0;b<n;++b) {
            const double dx=particles.x[a]-particles.x[b];
            const double dy=particles.y[a]-particles.y[b];
            const double dz=particles.z[a]-particles.z[b];
            const double r2=dx*dx+dy*dy+dz*dz;
            if (r2>=support*support) continue;
            const double r=std::sqrt(std::max(r2,0.0));
            raw+=particles.m[b]*kernel_W(r,h);
            sdh+=particles.m[b]*kernel_dWdh(r,h);
        }
        if (!(std::isfinite(raw) && raw>0.0 && std::isfinite(sdh))) return false;
        const double factor=Dref/raw;
        const bool capped=h>=options.hmax*(1.0-1.0e-12);
        const double omega=capped ? 1.0 : 1.0+h*sdh/(3.0*raw);
        if (!(std::isfinite(factor) && factor>0.0 &&
              std::isfinite(omega) && omega>0.0))
            return false;

        candidate.factor[a]=factor;
        candidate.D_reference[a]=Dref;
        candidate.h_reference[a]=h;
        candidate.Omega_reference[a]=omega;

        const double corrected=factor*raw;
        const double rho_raw=raw/ps6;
        const double rho_corrected=corrected/ps6;
        const double Praw=eos.P_cold(rho_raw);
        const double Pcorr=eos.P_cold(rho_corrected);
        if (!(std::isfinite(Praw) && std::isfinite(Pcorr))) return false;
        if (Praw<0.0) {
            ++report.raw_negative_pressure_particles;
            report.raw_negative_pressure_M0+=particles.m[a];
        }
        if (Pcorr<0.0) {
            ++report.corrected_negative_pressure_particles;
            report.corrected_negative_pressure_M0+=particles.m[a];
        }
        report.corrected_pressure_min=std::min(report.corrected_pressure_min,Pcorr);
        report.factor_min=std::min(report.factor_min,factor);
        report.factor_max=std::max(report.factor_max,factor);
        factor_msum+=particles.m[a]*factor;
        report.omega_min=std::min(report.omega_min,omega);
        report.omega_max=std::max(report.omega_max,omega);
        if (rho<=1.05*rho_surface) {
            ++report.surface_shell_particles;
            report.surface_factor_min=std::min(report.surface_factor_min,factor);
            report.surface_factor_max=std::max(report.surface_factor_max,factor);
        }
        const long double er=static_cast<long double>(raw)-Dref;
        const long double ec=static_cast<long double>(corrected)-Dref;
        raw_err2+=static_cast<long double>(particles.m[a])*er*er;
        corr_err2+=static_cast<long double>(particles.m[a])*ec*ec;
        ref2+=static_cast<long double>(particles.m[a])*Dref*Dref;
        report.corrected_D_reference_linf=std::max(
            report.corrected_D_reference_linf,
            std::fabs(corrected-Dref)/Dref);
    }

    if (report.surface_shell_particles==0) {
        report.surface_factor_min=report.factor_min;
        report.surface_factor_max=report.factor_max;
    }
    report.factor_mass_weighted_mean=factor_msum/m0;
    report.raw_D_reference_l2=static_cast<double>(std::sqrt(raw_err2/ref2));
    report.corrected_D_reference_l2=static_cast<double>(std::sqrt(corr_err2/ref2));
    report.raw_negative_pressure_M0_fraction=
        report.raw_negative_pressure_M0/m0;
    report.corrected_negative_pressure_M0_fraction=
        report.corrected_negative_pressure_M0/m0;
    report.corrected_pressure_nonnegative=
        report.corrected_negative_pressure_particles==0;

    // Do not silently accept a negative state as "roundoff".  The tolerance
    // is recorded in the API for diagnostics/integration, but the equilibrium
    // certification itself is the strict P>=0 requirement above.
    const double pressure_tol=options.pressure_roundoff_ulps*
        std::numeric_limits<double>::epsilon()*
        std::max(std::fabs(eos.strange.eps_surface),1.0);
    if (report.corrected_pressure_min < -pressure_tol) return false;
    if (!report.corrected_pressure_nonnegative) return false;

    candidate.fnv1a64=surface_support_hash(candidate);
    report.valid=true;
    out=std::move(candidate);
    return true;
}

bool calibrate_tov_surface_support(
    const TOVStar& star,
    const Particles& particles,
    const SurfaceSupportOptions& options,
    SurfaceSupportState& out,
    SurfaceSupportCalibration& report) {
    if (!options.enabled)
        return calibrate_surface_support(particles,{}, {},star.eos,options,out,report);
    const std::size_t n=particles.n();
    if (particles.rb.size()!=n) {
        report=SurfaceSupportCalibration{};
        report.attempted=true;
        return false;
    }
    std::vector<double> psi(n),rho(n);
    for (std::size_t a=0;a<n;++a) {
        if (!(std::isfinite(particles.rb[a]) && particles.rb[a]>=0.0 &&
              particles.rb[a]<star.Rbar)) {
            report=SurfaceSupportCalibration{};
            report.attempted=true;
            return false;
        }
        psi[a]=star.psi_at(particles.rb[a]);
        rho[a]=star.rho_at(particles.rb[a]);
    }
    return calibrate_surface_support(
        particles,psi,rho,star.eos,options,out,report);
}

bool surface_density_terms(
    const SurfaceSupportState& state,std::size_t a,
    double raw_sum,double sum_dWdh,double h,bool h_is_capped,
    double& D,double& Omega) {
    if (!state.enabled() || a>=state.factor.size() ||
        !(std::isfinite(raw_sum) && raw_sum>0.0 &&
          std::isfinite(sum_dWdh) && std::isfinite(h) && h>0.0))
        return false;
    const double d=state.factor[a]*raw_sum;
    const double om=h_is_capped ? 1.0 : 1.0+h*sum_dWdh/(3.0*raw_sum);
    if (!(std::isfinite(d) && d>0.0 && std::isfinite(om) && om>0.0))
        return false;
    D=d;
    Omega=om;
    return true;
}

bool surface_pressure_pair_reference(
    const Particles& particles,
    const SurfaceSupportState& state,
    const std::vector<double>& D,
    const std::vector<double>& Omega,
    const std::vector<double>& Q,
    const std::vector<double>& wx,
    const std::vector<double>& wy,
    const std::vector<double>& wz,
    SurfacePairRates& rates,
    SurfacePairClosure& closure) {
    closure=SurfacePairClosure{};
    const std::size_t n=particles.n();
    if (!state.enabled() || state.size()!=n || particles.y.size()!=n ||
        particles.z.size()!=n || particles.m.size()!=n || particles.h.size()!=n ||
        D.size()!=n || Omega.size()!=n || Q.size()!=n || wx.size()!=n ||
        wy.size()!=n || wz.size()!=n || state.fnv1a64!=surface_support_hash(state))
        return false;

    SurfacePairRates candidate;
    candidate.dpx.assign(n,0.0); candidate.dpy.assign(n,0.0);
    candidate.dpz.assign(n,0.0); candidate.denergy.assign(n,0.0);
    std::vector<double> A(n);
    for (std::size_t a=0;a<n;++a) {
        if (!(std::isfinite(particles.x[a]) && std::isfinite(particles.y[a]) &&
              std::isfinite(particles.z[a]) && std::isfinite(particles.m[a]) &&
              particles.m[a]>0.0 && std::isfinite(particles.h[a]) &&
              particles.h[a]>0.0 && std::isfinite(D[a]) && D[a]>0.0 &&
              std::isfinite(Omega[a]) && Omega[a]>0.0 && std::isfinite(Q[a]) &&
              std::isfinite(wx[a]) && std::isfinite(wy[a]) &&
              std::isfinite(wz[a]) && std::isfinite(state.factor[a]) &&
              state.factor[a]>0.0))
            return false;
        A[a]=state.factor[a]*Q[a]/(Omega[a]*D[a]*D[a]);
        if (!std::isfinite(A[a])) return false;
    }

    double max_pair_torque=0.0;
    for (std::size_t a=0;a<n;++a) {
        for (std::size_t b=a+1;b<n;++b) {
            const double dx=particles.x[a]-particles.x[b];
            const double dy=particles.y[a]-particles.y[b];
            const double dz=particles.z[a]-particles.z[b];
            const double r2=dx*dx+dy*dy+dz*dz;
            if (!(std::isfinite(r2) && r2>0.0)) continue;
            const double hmax=std::max(particles.h[a],particles.h[b]);
            if (r2>=4.0*hmax*hmax) continue;
            const double r=std::sqrt(r2),invr=1.0/r;
            const double ex=dx*invr,ey=dy*invr,ez=dz*invr;
            const double ga=(r<2.0*particles.h[a])
                ? kernel_dWdr(r,particles.h[a]) : 0.0;
            const double gb=(r<2.0*particles.h[b])
                ? kernel_dWdr(r,particles.h[b]) : 0.0;
            const double cf=A[a]*ga+A[b]*gb;
            const double pair_scalar=-particles.m[a]*particles.m[b]*cf;
            const double fx=pair_scalar*ex,fy=pair_scalar*ey,fz=pair_scalar*ez;
            candidate.dpx[a]+=fx; candidate.dpy[a]+=fy; candidate.dpz[a]+=fz;
            candidate.dpx[b]-=fx; candidate.dpy[b]-=fy; candidate.dpz[b]-=fz;

            const double wb=wx[b]*ex+wy[b]*ey+wz[b]*ez;
            const double wa=wx[a]*ex+wy[a]*ey+wz[a]*ez;
            const double ecom=A[a]*ga*wb+A[b]*gb*wa;
            const double de=-particles.m[a]*particles.m[b]*ecom;
            candidate.denergy[a]+=de;
            candidate.denergy[b]-=de;

            const long double tx=static_cast<long double>(dy)*fz-
                                 static_cast<long double>(dz)*fy;
            const long double ty=static_cast<long double>(dz)*fx-
                                 static_cast<long double>(dx)*fz;
            const long double tz=static_cast<long double>(dx)*fy-
                                 static_cast<long double>(dy)*fx;
            const long double denom=static_cast<long double>(r)*
                std::sqrt(static_cast<long double>(fx)*fx+
                          static_cast<long double>(fy)*fy+
                          static_cast<long double>(fz)*fz);
            if (denom>0.0L)
                max_pair_torque=std::max(max_pair_torque,
                    static_cast<double>(std::sqrt(tx*tx+ty*ty+tz*tz)/denom));
            ++closure.pairs;
        }
    }

    long double px=0.0L,py=0.0L,pz=0.0L,p_scale=0.0L;
    long double jx=0.0L,jy=0.0L,jz=0.0L,j_scale=0.0L;
    long double es=0.0L,e_scale=0.0L;
    for (std::size_t a=0;a<n;++a) {
        const long double fx=candidate.dpx[a],fy=candidate.dpy[a],
                          fz=candidate.dpz[a];
        px+=fx; py+=fy; pz+=fz;
        p_scale+=std::sqrt(fx*fx+fy*fy+fz*fz);
        const long double tx=static_cast<long double>(particles.y[a])*fz-
                             static_cast<long double>(particles.z[a])*fy;
        const long double ty=static_cast<long double>(particles.z[a])*fx-
                             static_cast<long double>(particles.x[a])*fz;
        const long double tz=static_cast<long double>(particles.x[a])*fy-
                             static_cast<long double>(particles.y[a])*fx;
        jx+=tx; jy+=ty; jz+=tz;
        const long double rr=std::sqrt(
            static_cast<long double>(particles.x[a])*particles.x[a]+
            static_cast<long double>(particles.y[a])*particles.y[a]+
            static_cast<long double>(particles.z[a])*particles.z[a]);
        j_scale+=rr*std::sqrt(fx*fx+fy*fy+fz*fz);
        es+=candidate.denergy[a];
        e_scale+=std::fabs(static_cast<long double>(candidate.denergy[a]));
    }
    closure.linear_abs=norm3(px,py,pz);
    closure.linear_rel=closure.linear_abs/
        std::max(static_cast<double>(p_scale),std::numeric_limits<double>::min());
    closure.angular_abs=norm3(jx,jy,jz);
    closure.angular_rel=closure.angular_abs/
        std::max(static_cast<double>(j_scale),std::numeric_limits<double>::min());
    closure.energy_abs=static_cast<double>(std::fabs(es));
    closure.energy_rel=closure.energy_abs/
        std::max(static_cast<double>(e_scale),std::numeric_limits<double>::min());
    closure.max_pair_radial_torque_rel=max_pair_torque;
    closure.valid=std::isfinite(closure.linear_rel) &&
                  std::isfinite(closure.angular_rel) &&
                  std::isfinite(closure.energy_rel) && closure.pairs>0;
    if (!closure.valid) return false;
    rates=std::move(candidate);
    return true;
}

} // namespace xcfc
