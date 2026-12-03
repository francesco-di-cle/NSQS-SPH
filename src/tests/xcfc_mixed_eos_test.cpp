#include "xcfc_evolve.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <vector>

using namespace xcfc;

namespace {

template<class T>
bool bytes_equal(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() &&
           (a.empty() || std::memcmp(a.data(), b.data(),
                                     a.size() * sizeof(T)) == 0);
}

bool finite_vector(const std::vector<double>& a) {
    for (double x : a) if (!std::isfinite(x)) return false;
    return true;
}

struct Fixture {
    RelParticles p;
    std::vector<double> sx, sy, sz, eps;
};

Fixture make_fixture(const HybridEOS& e0, const HybridEOS& e1,
                     bool mixed_cons) {
    Fixture f;
    const size_t N = 2;
    f.p.geom.x = {-0.45, 0.45};
    f.p.geom.y.assign(N, 0.0); f.p.geom.z.assign(N, 0.0);
    f.p.geom.rb = {0.45, 0.45};
    f.p.geom.m = {0.25, 0.25};
    f.p.geom.h = {0.65, 0.65};
    f.p.geom.rho.resize(N); f.p.geom.u.resize(N); f.p.geom.Pp.resize(N);
    f.p.species = {0, 1};
    f.p.D.resize(N); f.p.Sx.resize(N); f.p.Sy.resize(N);
    f.p.Sz.resize(N); f.p.tau.resize(N);
    f.p.Omega.assign(N, 1.0); f.p.Wlor.resize(N);
    f.p.psi.assign(N, 1.0); f.p.alpha.assign(N, 1.0);
    f.p.gpsix.assign(N, 0.0); f.p.gpsiy.assign(N, 0.0);
    f.p.gpsiz.assign(N, 0.0); f.p.galx.assign(N, 0.0);
    f.p.galy.assign(N, 0.0); f.p.galz.assign(N, 0.0);

    f.sx.resize(N); f.sy.resize(N); f.sz.resize(N); f.eps.resize(N);
    for (size_t a = 0; a < N; ++a) {
        const HybridEOS& e = mixed_cons && a == 1 ? e1 : e0;
        Prim q;
        q.rho = 1.2e-3 + 2.0e-4 * (double)a;
        q.u = e.u_cold(q.rho) + 0.035 + 0.005 * (double)a;
        q.P = e.P(q.rho, q.u);
        q.vx = 0.0;
        q.vy = a == 0 ? 0.035 : -0.025;
        q.vz = 0.0;
        const double v2 = q.vy * q.vy;
        q.W = 1.0 / std::sqrt(1.0 - v2);
        const Cons c = prim_to_cons_densitised(e, q, 1.0);
        f.p.D[a] = c.D; f.p.Sx[a] = c.Sx; f.p.Sy[a] = c.Sy;
        f.p.Sz[a] = c.Sz; f.p.tau[a] = c.tau;
        f.p.geom.rho[a] = q.rho; f.p.geom.u[a] = q.u;
        f.p.geom.Pp[a] = q.P; f.p.Wlor[a] = q.W;
        f.sx[a] = c.Sx / c.D; f.sy[a] = c.Sy / c.D;
        f.sz[a] = c.Sz / c.D; f.eps[a] = c.tau / c.D + 1.0;
    }
    return f;
}

bool rhs_equal(const EvoRHS& a, const EvoRHS& b) {
    return bytes_equal(a.Fx,b.Fx) && bytes_equal(a.Fy,b.Fy) &&
           bytes_equal(a.Fz,b.Fz) && bytes_equal(a.G,b.G) &&
           bytes_equal(a.rho,b.rho) && bytes_equal(a.u,b.u) &&
           bytes_equal(a.P,b.P) && bytes_equal(a.W,b.W) &&
           bytes_equal(a.vx,b.vx) && bytes_equal(a.vy,b.vy) &&
           bytes_equal(a.vz,b.vz) && bytes_equal(a.wx,b.wx) &&
           bytes_equal(a.wy,b.wy) && bytes_equal(a.wz,b.wz) &&
           bytes_equal(a.cs,b.cs);
}

} // namespace

int main() {
    const HybridEOS e0 = make_poly(100.0, 2.0, 1.75);
    const HybridEOS e1 = make_poly(45.0, 2.35, 1.55);
    EvoParams ep;
    ep.flavor = SphFlavor::GradH;
    ep.nngb = 50.0;
    ep.rho_atm = 1.0e-12;

    // The tagged two-reference path must collapse to the existing one-EOS
    // oracle byte-for-byte when both references denote the same EOS.
    Fixture a = make_fixture(e0, e1, false), b = a;
    const std::vector<double> m0 = a.p.geom.m;
    const std::vector<unsigned char> tag0 = a.p.species;
    PrimStats sa, sb; sa.reset(); sb.reset();
    const EvoRHS ra = evo_rhs(ep,a.p,e0,a.sx,a.sy,a.sz,a.eps,sa);
    const EvoRHS rb = evo_rhs(ep,b.p,e0,e0,b.sx,b.sy,b.sz,b.eps,sb);
    const bool same_eos_identity = rhs_equal(ra,rb) &&
        bytes_equal(a.sx,b.sx) && bytes_equal(a.sy,b.sy) &&
        bytes_equal(a.sz,b.sz) && bytes_equal(a.eps,b.eps) &&
        bytes_equal(a.p.geom.rho,b.p.geom.rho) &&
        bytes_equal(a.p.geom.u,b.p.geom.u) &&
        bytes_equal(a.p.geom.Pp,b.p.geom.Pp) &&
        bytes_equal(a.p.Sx,b.p.Sx) && bytes_equal(a.p.Sy,b.p.Sy) &&
        bytes_equal(a.p.Sz,b.p.Sz) && bytes_equal(a.p.tau,b.p.tau);

    // A genuinely mixed conservative state must recover each particle with
    // its tagged EOS, including EOS-dependent pressure and sound speed.
    Fixture q = make_fixture(e0,e1,true);
    const std::vector<double> qm = q.p.geom.m;
    const std::vector<unsigned char> qt = q.p.species;
    const std::vector<double> rho_expected = q.p.geom.rho;
    const std::vector<double> u_expected = q.p.geom.u;
    PrimStats sm; sm.reset();
    const EvoRHS rm = evo_rhs(ep,q.p,e0,e1,q.sx,q.sy,q.sz,q.eps,sm);
    bool mixed_thermo = rm.rho.size() == 2 && rm.u.size() == 2 &&
                        rm.P.size() == 2 && rm.cs.size() == 2;
    for (size_t i=0; mixed_thermo && i<2; ++i) {
        const HybridEOS& e = i == 0 ? e0 : e1;
        const double sc = std::max(1.0,std::fabs(rho_expected[i]));
        const double su = std::max(1.0,std::fabs(u_expected[i]));
        const double pc = e.P(rm.rho[i],rm.u[i]);
        const double cs2 = e.cs2(rm.rho[i],rm.u[i]);
        const double cc = valid_relativistic_cs2(cs2)
                        ? std::sqrt(cs2)
                        : std::numeric_limits<double>::quiet_NaN();
        mixed_thermo = std::fabs(rm.rho[i]-rho_expected[i]) <= 2e-11*sc &&
                         std::fabs(rm.u[i]-u_expected[i]) <= 2e-11*su &&
                         std::fabs(rm.P[i]-pc) <=
                             2e-11*std::max(1.0,std::fabs(pc)) &&
                         std::fabs(rm.cs[i]-cc) <=
                             2e-11*std::max(1.0,std::fabs(cc));
    }
    const bool finite_rhs = finite_vector(rm.Fx) && finite_vector(rm.Fy) &&
                            finite_vector(rm.Fz) && finite_vector(rm.G);
    const bool baryon_mass_immutable = bytes_equal(qm,q.p.geom.m) &&
                                       bytes_equal(m0,a.p.geom.m);
    const bool species_immutable = bytes_equal(qt,q.p.species) &&
                                   bytes_equal(tag0,a.p.species);

    int nstar=0, flags=0;
    std::vector<unsigned char> snap_spec,snap_star;
    const char* snap_error=rel_snapshot_tags_v4(
        q.p,1,nstar,flags,snap_spec,snap_star);
    const bool snapshot_species_preserved = snap_error == nullptr &&
        nstar == 2 && flags == 6 && bytes_equal(snap_spec,qt) &&
        snap_star == std::vector<unsigned char>({0,1});

    RelParticles invalid = q.p;
    invalid.species[1] = 2;
    const bool invalid_rejected =
        rel_species_layout_error(invalid,true) != nullptr;
    PrimStats si; si.reset();
    std::vector<double> isx=q.sx,isy=q.sy,isz=q.sz,ie=q.eps;
    const EvoRHS ri=evo_rhs(ep,invalid,e0,e1,isx,isy,isz,ie,si);
    const bool invalid_rhs_empty=ri.rho.empty() && ri.Fx.empty();

    RelParticles legacy=q.p; legacy.species.clear();
    const bool legacy_contract =
        rel_species_layout_error(legacy,false) == nullptr &&
        rel_species_layout_error(legacy,true) != nullptr;
    int legacy_nstar=0,legacy_flags=0;
    std::vector<unsigned char> legacy_spec,legacy_star;
    const bool legacy_snapshot_tags = rel_snapshot_tags_v4(
        legacy,1,legacy_nstar,legacy_flags,legacy_spec,legacy_star)==nullptr &&
        legacy_nstar==2 && legacy_flags==2 &&
        legacy_spec==std::vector<unsigned char>({0,0}) &&
        legacy_star==std::vector<unsigned char>({0,1});

    const bool pass = same_eos_identity && mixed_thermo && finite_rhs &&
                      baryon_mass_immutable && species_immutable &&
                      snapshot_species_preserved && invalid_rejected &&
                      invalid_rhs_empty && legacy_contract &&
                      legacy_snapshot_tags;
    std::printf("{\n");
    std::printf("  \"same_eos_bit_identity\": %s,\n",
                same_eos_identity?"true":"false");
    std::printf("  \"mixed_thermo_dispatch\": %s,\n",
                mixed_thermo?"true":"false");
    std::printf("  \"finite_rhs\": %s,\n",finite_rhs?"true":"false");
    std::printf("  \"baryonic_mass_bit_immutable\": %s,\n",
                baryon_mass_immutable?"true":"false");
    std::printf("  \"species_bit_immutable\": %s,\n",
                species_immutable?"true":"false");
    std::printf("  \"snapshot_species_preserved\": %s,\n",
                snapshot_species_preserved?"true":"false");
    std::printf("  \"invalid_species_rejected\": %s,\n",
                (invalid_rejected&&invalid_rhs_empty)?"true":"false");
    std::printf("  \"legacy_empty_tag_contract\": %s,\n",
                (legacy_contract&&legacy_snapshot_tags)?"true":"false");
    std::printf("  \"verdict\": \"%s\"\n",pass?"PASS":"FAIL");
    std::printf("}\n");
    return pass ? 0 : 1;
}
