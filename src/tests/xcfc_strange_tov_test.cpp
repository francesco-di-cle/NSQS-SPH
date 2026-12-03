// Focused finite-density-surface TOV/particle test for the generic strange EOS.
#include "xcfc_tov.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

using namespace xcfc;

#define CHECK(c, ...) do { if (!(c)) {                                      \
    std::fprintf(stderr,"CHECK FAILED %s:%d: ",__FILE__,__LINE__);          \
    std::fprintf(stderr,__VA_ARGS__); std::fprintf(stderr,"\n");           \
    std::exit(1);                                                            \
} } while (0)

static double relerr(double a, double b) {
    return std::fabs(a-b)/std::max({std::fabs(a),std::fabs(b),1.0e-300});
}

int main() {
    // An ABPR-like, absolutely stable arm.  This is a numerical known-answer
    // test, not a claim that these parameters are preferred astrophysically.
    const HybridEOS eos=make_strange_bag(135.0,0.7,100.0,80.0);
    const double rs=eos.surface_rho();
    CHECK(rs>0.0 && eos.P_cold(rs)==eos.P_cold(rs),"invalid EOS surface");

    TOVStar coarser,coarse,fine;
    tov_build(coarser,eos,4.0*rs,1e-9,2000);
    tov_build(coarse,eos,4.0*rs,1e-9,4000);
    tov_build(fine,eos,4.0*rs,1e-9,8000);
    CHECK(fine.rho.back()==rs,"finite surface was not landed exactly");
    CHECK(std::fabs(fine.Pr.back()) <=
          512.0*std::numeric_limits<double>::epsilon()*
          std::max(fine.epsv.back(),1.0),
          "surface pressure is not zero: %.17g",fine.Pr.back());
    CHECK(fine.M>0.0 && fine.M0>0.0 && fine.R>2.0*fine.M && fine.Rbar>0.0,
          "unphysical TOV result M=%g M0=%g R=%g Rbar=%g",
          fine.M,fine.M0,fine.R,fine.Rbar);
    CHECK(fine.M<fine.M0,"test arm has no net mass defect: M=%g M0=%g",
          fine.M,fine.M0);
    CHECK(relerr(coarse.M,fine.M)<2.0e-5 &&
          relerr(coarse.M0,fine.M0)<2.0e-5 &&
          relerr(coarse.Rbar,fine.Rbar)<2.0e-5,
          "TOV dr ladder did not converge: dM=%g dM0=%g dRbar=%g",
          relerr(coarse.M,fine.M),relerr(coarse.M0,fine.M0),
          relerr(coarse.Rbar,fine.Rbar));
    const double dM24=relerr(coarser.M,coarse.M);
    const double dM48=relerr(coarse.M,fine.M);
    CHECK(dM24>dM48 && dM24/dM48>2.0,
          "TOV dr ladder is not converging: dM(2k,4k)=%g dM(4k,8k)=%g",
          dM24,dM48);

    // Surface-event edge and a more compact arm: neither may be mistaken for
    // the low-density atmosphere event or accepted after a non-finite step.
    TOVStar near_surface,dense;
    tov_build(near_surface,eos,1.01*rs,1e-9,4000);
    tov_build(dense,eos,8.0*rs,1e-9,4000);
    CHECK(near_surface.M>0.0 && near_surface.M0>0.0 &&
          near_surface.rho.back()==rs &&
          dense.M>0.0 && dense.R>2.0*dense.M && dense.rho.back()==rs,
          "near-surface/dense TOV arm failed");

    // In the massless free-bag limit at fixed rhoc/rho_s, the TOV equations
    // give M,R proportional to B^{-1/2}, hence to B14^{-2}.
    const HybridEOS fb1=make_strange_bag(140.0,1.0,0.0,0.0);
    const HybridEOS fb2=make_strange_bag(160.0,1.0,0.0,0.0);
    TOVStar fs1,fs2;
    tov_build(fs1,fb1,4.0*fb1.surface_rho(),1e-9,4000);
    tov_build(fs2,fb2,4.0*fb2.surface_rho(),1e-9,4000);
    const double scale_ref=(160.0/140.0)*(160.0/140.0);
    CHECK(relerr(fs1.M/fs2.M,scale_ref)<2.0e-7 &&
          relerr(fs1.R/fs2.R,scale_ref)<2.0e-7,
          "free-bag B^-1/2 scaling failed: M ratio=%g R ratio=%g ref=%g",
          fs1.M/fs2.M,fs1.R/fs2.R,scale_ref);

    const double rb_in=std::nextafter(fine.Rbar,0.0);
    CHECK(fine.rho_at(rb_in)>0.5*rs && fine.rho_at(fine.Rbar)==0.0,
          "matter/vacuum surface convention failed: in=%g out=%g rs=%g",
          fine.rho_at(rb_in),fine.rho_at(fine.Rbar),rs);

    const RefCheck ref=verify_reference(fine);
    CHECK(ref.M_volume_rel_err<5.0e-5 && ref.M0_isotropic_rel_err<5.0e-5 &&
          ref.psi_gauss_at_R_rel<5.0e-5,
          "reference identities fail at discontinuous surface: M=%g M0=%g psi=%g",
          ref.M_volume_rel_err,ref.M0_isotropic_rel_err,
          ref.psi_gauss_at_R_rel);

    const Particles p=make_particles(fine,1000);
    double mb=0.0,mb_kahan=0.0,mb_corr=0.0;
    for (double m:p.m) {
        mb+=m;
        const double y=m-mb_corr, t=mb_kahan+y;
        mb_corr=(t-mb_kahan)-y; mb_kahan=t;
    }
    // The stored equal particle weight is one rounded M0/N.  A naive sum may
    // accumulate O(N eps) without any mass changing; the compensated receipt
    // separates that reduction error from the physical baryon ledger.
    CHECK(p.n()>=100 && relerr(mb,fine.M0)<5.0e-13 &&
          relerr(mb_kahan,fine.M0)<2.0e-15,
          "particle baryon mass does not close: N=%zu naive=%.17g "
          "compensated=%.17g M0=%.17g",p.n(),mb,mb_kahan,fine.M0);
    for (size_t a=0;a<p.n();++a) {
        CHECK(p.m[a]>0.0 && p.rho[a]>=rs &&
              relerr(p.u[a],eos.u_cold(p.rho[a]))<2.0e-14,
              "particle %zu is not on the strange cold branch",a);
    }

    std::printf("{\n");
    std::printf("  \"status\": \"PASS\",\n");
    std::printf("  \"rho_surface\": %.17g,\n",rs);
    std::printf("  \"surface_energy_per_baryon_MeV\": %.17g,\n",
                3.0*eos.strange.mu_surface_MeV);
    std::printf("  \"M_grav\": %.17g,\n",fine.M);
    std::printf("  \"M0_baryon\": %.17g,\n",fine.M0);
    std::printf("  \"mass_defect_fraction\": %.17g,\n",1.0-fine.M/fine.M0);
    std::printf("  \"R_areal\": %.17g,\n",fine.R);
    std::printf("  \"R_isotropic\": %.17g,\n",fine.Rbar);
    std::printf("  \"dr_ladder_M_rel\": %.17g,\n",relerr(coarse.M,fine.M));
    std::printf("  \"dr_ladder_ratio_2k4k_over_4k8k\": %.17g,\n",
                dM24/dM48);
    std::printf("  \"near_surface_M\": %.17g,\n",near_surface.M);
    std::printf("  \"dense_compactness\": %.17g,\n",dense.compactness());
    std::printf("  \"free_bag_mass_scaling_rel\": %.17g,\n",
                relerr(fs1.M/fs2.M,scale_ref));
    std::printf("  \"reference_M_rel\": %.17g,\n",ref.M_volume_rel_err);
    std::printf("  \"reference_M0_rel\": %.17g,\n",ref.M0_isotropic_rel_err);
    std::printf("  \"particles\": %zu,\n",p.n());
    std::printf("  \"particle_baryon_mass_naive_rel\": %.17g,\n",
                relerr(mb,fine.M0));
    std::printf("  \"particle_baryon_mass_compensated_rel\": %.17g\n",
                relerr(mb_kahan,fine.M0));
    std::printf("}\n");
    return 0;
}
