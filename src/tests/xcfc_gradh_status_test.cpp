// Focused P-03 test: GradH status must not perturb h/D/Omega arithmetic, must
// distinguish intentional caps from uncapped exhaustion, and must be inert for
// the historical Hbar branch.

#include "xcfc_id.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace xcfc;

#define CHECK(c, ...) do { if (!(c)) {                                      \
    std::fprintf(stderr, "CHECK FAILED %s:%d: ", __FILE__, __LINE__);      \
    std::fprintf(stderr, __VA_ARGS__); std::fprintf(stderr, "\n");         \
    std::exit(1);                                                            \
} } while (0)

namespace {

RelParticles lattice_fixture(double h) {
    RelParticles p;
    constexpr int side=4;
    constexpr double dx=0.2;
    const std::size_t n=(std::size_t)side*side*side;
    p.geom.x.resize(n); p.geom.y.resize(n); p.geom.z.resize(n);
    p.geom.h.assign(n,h);
    p.geom.m.assign(n,1.0);
    std::size_t a=0;
    for (int i=0;i<side;++i)
        for (int j=0;j<side;++j)
            for (int k=0;k<side;++k,++a) {
                p.geom.x[a]=dx*((double)i-1.5);
                p.geom.y[a]=dx*((double)j-1.5);
                p.geom.z[a]=dx*((double)k-1.5);
            }
    return p;
}

template<class T>
bool bytes_equal(const std::vector<T>& a,const std::vector<T>& b) {
    return a.size()==b.size() &&
        (a.empty() || std::memcmp(a.data(),b.data(),a.size()*sizeof(T))==0);
}

bool density_bytes_equal(const RelParticles& a,const RelParticles& b) {
    return bytes_equal(a.geom.h,b.geom.h) && bytes_equal(a.D,b.D) &&
           bytes_equal(a.Omega,b.Omega);
}

} // namespace

int main() {
    constexpr double nngb=32.0;

    // Optional instrumentation must leave the complete GradH result bitwise
    // unchanged on identical input.
    RelParticles plain=lattice_fixture(0.35);
    RelParticles measured=plain;
    int plain_caps=-1,measured_caps=-1;
    sph_density(plain,SphFlavor::GradH,nngb,2.0,128,1.0e-10,
                &plain_caps);
    GradHDensityStatus success;
    sph_density(measured,SphFlavor::GradH,nngb,2.0,128,1.0e-10,
                &measured_caps,0,0.0,0.0,&success);
    CHECK(density_bytes_equal(plain,measured),
          "status changed GradH h/D/Omega bytes");
    CHECK(success.evaluated && success.all_uncapped_converged &&
          success.uncapped_exhausted==0 && success.nonfinite==0,
          "converged status malformed exhausted=%lld nonfinite=%lld",
          success.uncapped_exhausted,success.nonfinite);
    CHECK(success.capped==measured_caps && measured_caps==plain_caps,
          "cap count mismatch status=%lld measured=%d plain=%d",
          success.capped,measured_caps,plain_caps);
    CHECK(success.max_iterations_used>0 &&
          success.max_iterations_used<=128,
          "iteration telemetry invalid: %d",success.max_iterations_used);

    // One deliberately insufficient update, with an unreachable cap and a
    // zero tolerance, must surface every particle as uncapped exhaustion.
    RelParticles exhausted=lattice_fixture(0.15);
    GradHDensityStatus exhaustion;
    int exhaustion_caps=-1;
    sph_density(exhausted,SphFlavor::GradH,nngb,2.0,1,0.0,
                &exhaustion_caps,0,0.0,0.0,&exhaustion);
    CHECK(exhaustion.evaluated && !exhaustion.all_uncapped_converged &&
          exhaustion.uncapped_exhausted==(long long)exhausted.n() &&
          exhaustion.capped==0 && exhaustion_caps==0 &&
          exhaustion.max_iterations_used==1 && exhaustion.nonfinite==0,
          "uncapped exhaustion not surfaced: n=%zu exhausted=%lld caps=%lld/%d "
          "iters=%d nonfinite=%lld",exhausted.n(),
          exhaustion.uncapped_exhausted,exhaustion.capped,exhaustion_caps,
          exhaustion.max_iterations_used,exhaustion.nonfinite);

    // A deliberately small ceiling is an admitted cap, not nonconvergence.
    RelParticles capped=lattice_fixture(0.35);
    GradHDensityStatus cap_status;
    int cap_count=-1;
    sph_density(capped,SphFlavor::GradH,nngb,0.1,1,0.0,&cap_count,
                0,0.0,0.0,&cap_status);
    CHECK(cap_status.evaluated && cap_status.all_uncapped_converged &&
          cap_status.capped==(long long)capped.n() &&
          cap_count==(int)capped.n() &&
          cap_status.uncapped_exhausted==0 && cap_status.nonfinite==0,
          "intentional cap misclassified: caps=%lld/%d exhausted=%lld",
          cap_status.capped,cap_count,cap_status.uncapped_exhausted);
    for (double om:capped.Omega)
        CHECK(om==1.0,"capped GradH particle did not retain Omega=1");

    // Hbar does not consume or populate GradH status.  Pin one thread because
    // its historical thread-local pair buffers are intentionally outside this
    // test's determinism claim.
#ifdef _OPENMP
    const int old_threads=omp_get_max_threads();
    omp_set_num_threads(1);
#endif
    RelParticles hbar_plain=lattice_fixture(0.35);
    RelParticles hbar_measured=hbar_plain;
    int hbar_caps_plain=-1,hbar_caps_measured=-1;
    sph_density(hbar_plain,SphFlavor::Hbar,nngb,2.0,4,1.0e-10,
                &hbar_caps_plain);
    GradHDensityStatus hbar_status;
    sph_density(hbar_measured,SphFlavor::Hbar,nngb,2.0,4,1.0e-10,
                &hbar_caps_measured,0,0.0,0.0,&hbar_status);
#ifdef _OPENMP
    omp_set_num_threads(old_threads);
#endif
    CHECK(density_bytes_equal(hbar_plain,hbar_measured) &&
          hbar_caps_plain==hbar_caps_measured,
          "GradH status parameter changed Hbar behavior");
    CHECK(!hbar_status.evaluated && !hbar_status.all_uncapped_converged &&
          hbar_status.max_iterations_used==0 && hbar_status.capped==0 &&
          hbar_status.uncapped_exhausted==0 && hbar_status.nonfinite==0 &&
          hbar_status.max_target_rel_resid==0.0 &&
          hbar_status.max_uncapped_target_rel_resid==0.0,
          "Hbar populated GradH-only status");

    std::printf("xcfc_gradh_status_test PASS iterations=%d caps=%lld "
                "exhausted=%lld residual=%.17g\n",
                success.max_iterations_used,cap_status.capped,
                exhaustion.uncapped_exhausted,
                success.max_uncapped_target_rel_resid);
    return 0;
}
