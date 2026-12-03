// =============================================================================
// xcfc_isotropy_test -- focused certification for the default-off L19 scalar
// Poisson operator.  This test contains no particle dynamics and performs no
// fit to a conservation result.  It pins:
//   1. the selected finite-difference Fourier symbols;
//   2. the reduction of fixed-|k| cubic shell spread from O((kh)^2) to
//      O((kh)^4);
//   3. second-order convergence on a smooth cube-Dirichlet manufactured solve;
//   4. the L7 default and explicit-L7 bit identity;
//   5. the four-colour L19 solver's thread-count bit identity.
// =============================================================================
#include "xcfc.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using xcfc::Grid;
using xcfc::LaplacianStencil;
using xcfc::OuterBC;
using xcfc::PoissonSolver;
using xcfc::SolveOptions;
using xcfc::SolveStats;
using std::vector;

static const double PI=3.14159265358979323846;

static double symbol_exact(LaplacianStencil s,double qx,double qy,double qz,
                           double h) {
    const double cx=std::cos(qx),cy=std::cos(qy),cz=std::cos(qz);
    if (s==LaplacianStencil::Isotropic19)
        return (4.0*(cx+cy+cz)+4.0*(cx*cy+cx*cz+cy*cz)-24.0)/
               (6.0*h*h);
    return 2.0*(cx+cy+cz-3.0)/(h*h);
}

static double symbol_measured(LaplacianStencil s,double qx,double qy,double qz) {
    Grid g; g.n=24; g.L=12.0; // h=1; enough interior phase samples
    vector<double> f(g.ncell()),lf(g.ncell());
    for (int i=0;i<g.n;++i)
        for (int j=0;j<g.n;++j)
            for (int k=0;k<g.n;++k)
                f[g.idx(i,j,k)]=std::cos(qx*g.xc(i)+qy*g.yc(j)+qz*g.zc(k));
    xcfc::apply_laplacian_interior(g,s,f.data(),lf.data());
    double num=0.0,den=0.0;
    for (int i=1;i<g.n-1;++i)
        for (int j=1;j<g.n-1;++j)
            for (int k=1;k<g.n-1;++k) {
                const size_t c=g.idx(i,j,k);
                num+=f[c]*lf[c]; den+=f[c]*f[c];
            }
    return num/den;
}

struct SymbolResult {
    double effective[3]={0,0,0};
    double formula_rel_max=0.0;
    double shell_spread=0.0;
};

static SymbolResult symbol_shell(LaplacianStencil s,double q) {
    const double r2=std::sqrt(2.0),r3=std::sqrt(3.0);
    const double dir[3][3]={{q,0,0},{q/r2,q/r2,0},{q/r3,q/r3,q/r3}};
    SymbolResult r;
    for (int d=0;d<3;++d) {
        const double lm=symbol_measured(s,dir[d][0],dir[d][1],dir[d][2]);
        const double le=symbol_exact(s,dir[d][0],dir[d][1],dir[d][2],1.0);
        r.formula_rel_max=std::max(r.formula_rel_max,
            std::fabs(lm-le)/std::max(std::fabs(le),1e-300));
        r.effective[d]=-lm/(q*q);
    }
    const double lo=*std::min_element(r.effective,r.effective+3);
    const double hi=*std::max_element(r.effective,r.effective+3);
    const double mean=(r.effective[0]+r.effective[1]+r.effective[2])/3.0;
    r.shell_spread=(hi-lo)/mean;
    return r;
}

// Smooth exact solution on [-L,L]^3.  It vanishes on every box face, and its
// continuation into the cell-centred ghost layer is exactly the odd reflection
// used by OuterBC::Zero, including edge ghosts required by L19.
static double manufactured_u(double x,double y,double z,double L) {
    const double k=PI/(2.0*L);
    return std::cos(k*x)*std::cos(k*y)*std::cos(k*z);
}

struct ManufacturedResult {
    int n=0;
    double h=0.0,error_l2_rel=0.0,final_rel_residual=0.0;
    int cycles=0,colors=0;
    bool converged=false,selector_echo=false;
    vector<double> phi;
};

static ManufacturedResult manufactured_solve(int n,LaplacianStencil stencil) {
    Grid g; g.n=n; g.L=1.0;
    const double k=PI/(2.0*g.L),lambda=-3.0*k*k;
    vector<double> rhs(g.ncell()),phi(g.ncell(),0.0);
    for (int i=0;i<n;++i)
        for (int j=0;j<n;++j)
            for (int l=0;l<n;++l)
                rhs[g.idx(i,j,l)]=lambda*manufactured_u(
                    g.xc(i),g.yc(j),g.zc(l),g.L);
    SolveOptions o; o.tol=1e-11; o.max_cycles=100; o.bc=OuterBC::Zero;
    o.laplacian=stencil;
    PoissonSolver ps(g,o);
    const SolveStats st=ps.solve(rhs,phi);
    double num=0.0,den=0.0;
    for (int i=0;i<n;++i)
        for (int j=0;j<n;++j)
            for (int l=0;l<n;++l) {
                const size_t c=g.idx(i,j,l);
                const double ex=manufactured_u(g.xc(i),g.yc(j),g.zc(l),g.L);
                const double d=phi[c]-ex;
                num+=d*d; den+=ex*ex;
            }
    ManufacturedResult r;
    r.n=n; r.h=g.h(); r.error_l2_rel=std::sqrt(num/den);
    r.final_rel_residual=st.rel; r.cycles=st.cycles;
    r.colors=st.smoother_colors; r.converged=st.converged;
    r.selector_echo=st.laplacian==stencil; r.phi.swap(phi);
    return r;
}

static double conv_order(const ManufacturedResult& a,
                         const ManufacturedResult& b) {
    return std::log(a.error_l2_rel/b.error_l2_rel)/std::log(a.h/b.h);
}

static int parity_color(int parity_bits) {
    return std::min(parity_bits,7-parity_bits);
}

static bool four_color_graph_pass() {
    // Face masks flip one parity bit; edge masks flip two.  Neither may join a
    // parity vector to the same complement-paired colour.
    const int masks[6]={1,2,4,1|2,1|4,2|4};
    for (int p=0;p<8;++p)
        for (int m:masks)
            if (parity_color(p)==parity_color(p^m)) return false;
    return true;
}

int main(int argc,char** argv) {
    std::string out="tests/report_xcfc_isotropic19.json";
    int requested_threads=3;
    for (int i=1;i<argc;++i) {
        if (!std::strcmp(argv[i],"--out") && i+1<argc) out=argv[++i];
        else if (!std::strcmp(argv[i],"--threads") && i+1<argc)
            requested_threads=std::atoi(argv[++i]);
        else {
            std::fprintf(stderr,"unknown argument: %s\n",argv[i]);
            return 2;
        }
    }
    requested_threads=std::max(1,requested_threads);
#ifdef _OPENMP
    omp_set_num_threads(requested_threads);
#endif

    const bool default_is_l7=
        SolveOptions{}.laplacian==LaplacianStencil::SevenPoint;
    const bool names_pass=
        std::strcmp(xcfc::laplacian_stencil_name(LaplacianStencil::SevenPoint),
                    "seven_point")==0 &&
        std::strcmp(xcfc::laplacian_stencil_name(LaplacianStencil::Isotropic19),
                    "isotropic_19_point")==0 &&
        xcfc::laplacian_smoother_colors(LaplacianStencil::SevenPoint)==2 &&
        xcfc::laplacian_smoother_colors(LaplacianStencil::Isotropic19)==4;

    const double q=0.5;
    const SymbolResult s7=symbol_shell(LaplacianStencil::SevenPoint,q);
    const SymbolResult s19=symbol_shell(LaplacianStencil::Isotropic19,q);
    const bool symbol_pass=s7.formula_rel_max<2e-13 &&
                           s19.formula_rel_max<2e-13 &&
                           s19.shell_spread<1e-4 &&
                           s19.shell_spread<0.01*s7.shell_spread;

    vector<ManufacturedResult> ladder;
    for (int n:{32,64,128})
        ladder.push_back(manufactured_solve(n,LaplacianStencil::Isotropic19));
    const double order_32_64=conv_order(ladder[0],ladder[1]);
    const double order_64_128=conv_order(ladder[1],ladder[2]);
    bool manufactured_pass=order_32_64>1.8 && order_64_128>1.8;
    for (const auto& r:ladder)
        manufactured_pass=manufactured_pass && r.converged &&
            r.final_rel_residual<=1e-11 && r.colors==4 && r.selector_echo;

    // Default preservation: default-constructed options and an explicitly
    // selected SevenPoint solve must remain bit-identical.
    Grid gd; gd.n=24; gd.L=1.0;
    const double kd=PI/(2.0*gd.L),ld=-3.0*kd*kd;
    vector<double> rhs(gd.ncell()),pd(gd.ncell(),0.0),pe(gd.ncell(),0.0);
    for (int i=0;i<gd.n;++i)
        for (int j=0;j<gd.n;++j)
            for (int l=0;l<gd.n;++l)
                rhs[gd.idx(i,j,l)]=ld*manufactured_u(
                    gd.xc(i),gd.yc(j),gd.zc(l),gd.L);
    SolveOptions od; od.tol=1e-11; od.max_cycles=100; od.bc=OuterBC::Zero;
    SolveOptions oe=od; oe.laplacian=LaplacianStencil::SevenPoint;
    PoissonSolver psd(gd,od),pse(gd,oe);
    const SolveStats stdflt=psd.solve(rhs,pd),stexpl=pse.solve(rhs,pe);
    const bool default_bit_identity=std::memcmp(
        pd.data(),pe.data(),pd.size()*sizeof(double))==0 &&
        stdflt.cycles==stexpl.cycles && stdflt.rel==stexpl.rel &&
        stdflt.laplacian==LaplacianStencil::SevenPoint &&
        stdflt.smoother_colors==2;

    // Four-colour determinism across thread counts.  The per-i moment and norm
    // reductions are deterministic too, so the complete field should agree
    // bit-for-bit, not just within a tolerance.
#ifdef _OPENMP
    omp_set_num_threads(1);
#endif
    const ManufacturedResult one=manufactured_solve(
        32,LaplacianStencil::Isotropic19);
#ifdef _OPENMP
    omp_set_num_threads(requested_threads);
#endif
    const ManufacturedResult many=manufactured_solve(
        32,LaplacianStencil::Isotropic19);
    const bool thread_bit_identity=one.phi.size()==many.phi.size() &&
        std::memcmp(one.phi.data(),many.phi.data(),
                    one.phi.size()*sizeof(double))==0 &&
        one.cycles==many.cycles && one.final_rel_residual==many.final_rel_residual;

    const bool graph_pass=four_color_graph_pass();
    const bool pass=default_is_l7 && names_pass && symbol_pass &&
        manufactured_pass && default_bit_identity && thread_bit_identity &&
        graph_pass;

    FILE* f=std::fopen(out.c_str(),"w");
    if (!f) {
        std::fprintf(stderr,"cannot open %s\n",out.c_str());
        return 2;
    }
    std::fprintf(f,"{\n");
    std::fprintf(f,"  \"generated_by\": \"src/xcfc_isotropy_test.cpp\",\n");
    std::fprintf(f,"  \"default_stencil\": \"%s\",\n",
        xcfc::laplacian_stencil_name(SolveOptions{}.laplacian));
    std::fprintf(f,"  \"selected_stencil\": \"%s\",\n",
        xcfc::laplacian_stencil_name(LaplacianStencil::Isotropic19));
    std::fprintf(f,"  \"selected_smoother_colors\": %d,\n",
        xcfc::laplacian_smoother_colors(LaplacianStencil::Isotropic19));
    std::fprintf(f,"  \"coefficient_origin\": \"consistency_plus_rotational_invariance_of_the_complete_fourth_order_Taylor_tensor_no_trajectory_fit\",\n");
    std::fprintf(f,"  \"default_is_seven_point\": %s,\n",default_is_l7?"true":"false");
    std::fprintf(f,"  \"default_explicit_bit_identity\": %s,\n",
        default_bit_identity?"true":"false");
    std::fprintf(f,"  \"four_color_graph_pass\": %s,\n",graph_pass?"true":"false");
    std::fprintf(f,"  \"thread_bit_identity_1_vs_%d\": %s,\n",
        requested_threads,thread_bit_identity?"true":"false");
    std::fprintf(f,"  \"symbol_qh\": %.17g,\n",q);
    std::fprintf(f,"  \"symbol\": {\n");
    std::fprintf(f,"    \"seven_point\": {\"effective_k2\": [%.17g, %.17g, %.17g], \"shell_spread\": %.17g, \"formula_rel_max\": %.17g},\n",
        s7.effective[0],s7.effective[1],s7.effective[2],s7.shell_spread,
        s7.formula_rel_max);
    std::fprintf(f,"    \"isotropic_19_point\": {\"effective_k2\": [%.17g, %.17g, %.17g], \"shell_spread\": %.17g, \"formula_rel_max\": %.17g}\n",
        s19.effective[0],s19.effective[1],s19.effective[2],s19.shell_spread,
        s19.formula_rel_max);
    std::fprintf(f,"  },\n");
    std::fprintf(f,"  \"manufactured_zero_dirichlet\": [\n");
    for (size_t i=0;i<ladder.size();++i) {
        const auto& r=ladder[i];
        std::fprintf(f,"    {\"n\": %d, \"h\": %.17g, \"l2_rel_error\": %.17g, \"cycles\": %d, \"final_rel_residual\": %.17g, \"converged\": %s, \"selector_echo\": %s, \"smoother_colors\": %d}%s\n",
            r.n,r.h,r.error_l2_rel,r.cycles,r.final_rel_residual,
            r.converged?"true":"false",r.selector_echo?"true":"false",
            r.colors,i+1==ladder.size()?"":",");
    }
    std::fprintf(f,"  ],\n");
    std::fprintf(f,"  \"order_32_64\": %.17g,\n",order_32_64);
    std::fprintf(f,"  \"order_64_128\": %.17g,\n",order_64_128);
    std::fprintf(f,"  \"symbol_pass\": %s,\n",symbol_pass?"true":"false");
    std::fprintf(f,"  \"manufactured_pass\": %s,\n",
        manufactured_pass?"true":"false");
    std::fprintf(f,"  \"verdict\": \"%s\"\n",pass?"PASS":"FAIL");
    std::fprintf(f,"}\n");
    std::fclose(f);

    std::printf("L7 shell spread(qh=0.5)  %.6e\n",s7.shell_spread);
    std::printf("L19 shell spread(qh=0.5) %.6e\n",s19.shell_spread);
    std::printf("L19 manufactured orders  %.6f  %.6f\n",
                order_32_64,order_64_128);
    std::printf("default bit identity=%s, thread bit identity=%s, verdict=%s\n",
        default_bit_identity?"yes":"no",thread_bit_identity?"yes":"no",
        pass?"PASS":"FAIL");
    std::printf("wrote %s\n",out.c_str());
    return pass?0:1;
}
