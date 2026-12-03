// Initial-data/relaxation seam test for the conservative strange-star surface.
#include "xcfc_id.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

using namespace xcfc;

#define CHECK(c, ...) do { if (!(c)) {                                      \
    std::fprintf(stderr,"CHECK FAILED %s:%d: ",__FILE__,__LINE__);          \
    std::fprintf(stderr,__VA_ARGS__); std::fprintf(stderr,"\n");           \
    std::exit(1);                                                            \
} } while (0)

struct Phase {
    std::size_t negative=0;
    double negative_m0_fraction=0.0;
    double rho_min_over_surface=1.0e300;
    double rho_max=0.0;
    BalanceReport balance;
};

static Phase phase(const IDResult& R,const TOVStar& star) {
    Phase q;
    double mt=0.0,mn=0.0;
    for (std::size_t a=0;a<R.p.n();++a) {
        mt+=R.p.geom.m[a];
        if (R.p.geom.Pp[a]<0.0) {
            ++q.negative;
            mn+=R.p.geom.m[a];
        }
        q.rho_min_over_surface=std::min(
            q.rho_min_over_surface,R.p.geom.rho[a]/star.eos.surface_rho());
        q.rho_max=std::max(q.rho_max,R.p.geom.rho[a]);
    }
    q.negative_m0_fraction=mn/mt;
    q.balance=hydrostatic_balance(R.p,star,SphFlavor::GradH,20,nullptr);
    return q;
}

int main() {
    const HybridEOS eos=make_strange_bag(135.0,0.7,100.0,80.0);
    const double rhoc[2]={0.00070086539229175719,0.00074073144136108169};
    const double mass[2]={1.2,1.4};
    Phase initial[2],relaxed[2];
    RelaxStats relax[2];
    SurfaceSupportCalibration support[2];
    IDStats idstats[2];
    for (int k=0;k<2;++k) {
        TOVStar star;
        tov_build(star,eos,rhoc[k],1.0e-9,8000);
        IDParams p;
        p.Ntarget=512; p.n=48; p.Lfac=2.0; p.nngb=50.0;
        p.hmax_over_Rbar=0.5; p.max_iters=20;
        p.mg_tol=1.0e-9; p.outer_tol=1.0e-8; p.tol=1.0e-10;
        p.finite_surface_support=true;
        IDResult R=build_static_id(star,p);
        idstats[k]=R.st;
        support[k]=R.st.surface_support;
        initial[k]=phase(R,star);
        CHECK(R.p.surface_support.enabled() && support[k].valid &&
              support[k].corrected_negative_pressure_particles==0,
              "reference support did not calibrate for M=%.1f",mass[k]);
        CHECK(initial[k].negative_m0_fraction<0.02,
              "post-metric fixed point put bulk matter below surface: M=%.1f frac=%g",
              mass[k],initial[k].negative_m0_fraction);
        CHECK(idstats[k].surface_corrected_subsurface_M0_fraction==0.0 &&
              idstats[k].surface_raw_counterfactual_subsurface_M0_fraction>0.05,
              "same-grid raw/corrected surface A/B was not discriminating M=%.1f",
              mass[k]);

        RelaxParams rp;
        rp.steps=400; rp.metric_every=25; rp.courant=0.15;
        rp.tau_over_tdyn=0.5; rp.verbose=false;
        relax[k]=relax_to_equilibrium(R,star,p,rp);
        relaxed[k]=phase(R,star);
        CHECK(relax[k].n_recover_fail==0 && relax[k].max_v_over_c<0.65,
              "surface relaxation recovery gate failed M=%.1f fail=%lld vmax=%g",
              mass[k],relax[k].n_recover_fail,relax[k].max_v_over_c);
        CHECK(relaxed[k].negative_m0_fraction<0.05,
              "relaxed configuration has bulk tensile matter M=%.1f frac=%g",
              mass[k],relaxed[k].negative_m0_fraction);
    }

    std::printf("{\n  \"status\": \"PASS\",\n");
    std::printf("  \"scope\": \"production_grid_static_id_and_damped_relaxation_not_dynamical_hold\",\n");
    std::printf("  \"rows\": [\n");
    for (int k=0;k<2;++k) {
        std::printf("    {\"M\": %.1f, \"reference_raw_subsurface_M0_fraction\": %.17g, "
                    "\"reference_corrected_subsurface_M0_fraction\": %.17g, "
                    "\"post_grid_subsurface_M0_fraction\": %.17g, "
                    "\"same_grid_raw_counterfactual_subsurface_M0_fraction\": %.17g, "
                    "\"post_grid_rho_min_over_surface\": %.17g, "
                    "\"post_grid_balance_l2\": %.17g, "
                    "\"same_grid_raw_counterfactual_balance_l2\": %.17g, "
                    "\"same_grid_raw_counterfactual_shell_radial_l2\": %.17g, "
                    "\"relax_steps\": %d, \"relax_t_end\": %.17g, "
                    "\"relax_max_v_over_c\": %.17g, "
                    "\"relaxed_subsurface_M0_fraction\": %.17g, "
                    "\"relaxed_rho_min_over_surface\": %.17g, "
                    "\"relaxed_balance_l2\": %.17g, "
                    "\"relaxed_shell_radial_l2\": %.17g}%s\n",
                    mass[k],support[k].raw_negative_pressure_M0_fraction,
                    support[k].corrected_negative_pressure_M0_fraction,
                    initial[k].negative_m0_fraction,
                    idstats[k].surface_raw_counterfactual_subsurface_M0_fraction,
                    initial[k].rho_min_over_surface,initial[k].balance.l2,
                    idstats[k].surface_balance_raw_counterfactual_l2,
                    idstats[k].surface_balance_raw_counterfactual_shell_radial_l2,
                    relax[k].steps,relax[k].t_end,relax[k].max_v_over_c,
                    relaxed[k].negative_m0_fraction,
                    relaxed[k].rho_min_over_surface,relaxed[k].balance.l2,
                    relaxed[k].balance.shell_radial_l2,k==1?"":",");
    }
    std::printf("  ],\n");
    std::printf("  \"dynamical_hold_certified\": false,\n");
    std::printf("  \"dynamical_hold_reason\": "
                "\"evolve pressure/work wiring and >=2 radial periods are pending\"\n}\n");
    return 0;
}
