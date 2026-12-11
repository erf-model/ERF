#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Reduce.H>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>

namespace {

using amrex::Box;
using amrex::MFIter;
using amrex::MultiFab;
using amrex::PlotFileData;
using amrex::Real;
using amrex::ReduceData;
using amrex::ReduceOps;
using amrex::ReduceOpSum;
using amrex::TilingIfNotGPU;

bool has_variable (const PlotFileData& plotfile, const std::string& name)
{
    const auto& names = plotfile.varNames();
    return std::find(names.begin(), names.end(), name) != names.end();
}

Real scaled_tolerance (Real scale, Real factor)
{
    return factor * std::numeric_limits<Real>::epsilon() *
           std::max(Real(1.0), std::abs(scale));
}

struct FieldStats
{
    Real mean_rho = Real(0.0);
    Real mean_theta = Real(0.0);
    Real mean_scalar = Real(0.0);
    Real tke = Real(0.0);
    Real var_theta = Real(0.0);
    Real var_scalar = Real(0.0);
    Real max_divu = Real(0.0);
};

bool compute_stats (PlotFileData& plt, FieldStats& out)
{
    const std::string required[] = {
        "density", "theta", "scalar",
        "x_velocity", "y_velocity", "z_velocity", "divU"
    };
    for (const auto& name : required) {
        if (!has_variable(plt, name)) {
            std::cerr << "HITAnelasticForcingCheck: missing plot variable " << name << "\n";
            return false;
        }
    }

    MultiFab rho  = plt.get(0, "density");
    MultiFab th   = plt.get(0, "theta");
    MultiFab sc   = plt.get(0, "scalar");
    MultiFab u    = plt.get(0, "x_velocity");
    MultiFab v    = plt.get(0, "y_velocity");
    MultiFab w    = plt.get(0, "z_velocity");
    MultiFab divu = plt.get(0, "divU");

    if (!rho.is_finite() || !th.is_finite() || !sc.is_finite() ||
        !u.is_finite() || !v.is_finite() || !w.is_finite() || !divu.is_finite()) {
        std::cerr << "HITAnelasticForcingCheck: non-finite field in plotfile\n";
        return false;
    }

    const Box domain = plt.probDomain(0);
    const Real npts  = static_cast<Real>(domain.d_numPts());
    out.mean_rho    = rho.sum(0) / npts;
    out.mean_theta  = th.sum(0) / npts;
    out.mean_scalar = sc.sum(0) / npts;
    out.max_divu    = divu.norm0(0, 0, false);

    const Real mean_th = out.mean_theta;
    const Real mean_sc = out.mean_scalar;

    ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum> reduce_op;
    ReduceData<Real, Real, Real> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    for (MFIter mfi(rho, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const auto u_arr  = u.const_array(mfi);
        const auto v_arr  = v.const_array(mfi);
        const auto w_arr  = w.const_array(mfi);
        const auto th_arr = th.const_array(mfi);
        const auto sc_arr = sc.const_array(mfi);
        reduce_op.eval(bx, reduce_data, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple {
            const Real ke  = Real(0.5) * (u_arr(i,j,k)*u_arr(i,j,k) +
                                          v_arr(i,j,k)*v_arr(i,j,k) +
                                          w_arr(i,j,k)*w_arr(i,j,k));
            const Real dth = th_arr(i,j,k) - mean_th;
            const Real dsc = sc_arr(i,j,k) - mean_sc;
            return {ke, dth * dth, dsc * dsc};
        });
    }

    auto hv = reduce_data.value(reduce_op);
    Real sums[3] = {amrex::get<0>(hv), amrex::get<1>(hv), amrex::get<2>(hv)};
    amrex::ParallelDescriptor::ReduceRealSum(sums, 3);

    out.tke        = sums[0] / npts;
    out.var_theta  = sums[1] / npts;
    out.var_scalar = sums[2] / npts;
    return true;
}

int fail (const std::string& message)
{
    std::cerr << "HITAnelasticForcingCheck: " << message << "\n";
    return 1;
}

} // namespace

int main (int argc, char** argv)
{
    if (argc != 5) {
        std::cerr << "usage: checker plt_init plt_forced plt_unforced div_tol\n";
        return 2;
    }

    amrex::Initialize(argc, argv, false);
    int exit_code = 0;
    {
        PlotFileData plt_init(argv[1]);
        PlotFileData plt_forced(argv[2]);
        PlotFileData plt_unforced(argv[3]);
        const Real div_tol = static_cast<Real>(std::atof(argv[4]));

        FieldStats st_init, st_forced, st_unforced;
        if (!compute_stats(plt_init, st_init) ||
            !compute_stats(plt_forced, st_forced) ||
            !compute_stats(plt_unforced, st_unforced)) {
            exit_code = 1;
        } else {
            const Real rho_tol = scaled_tolerance(st_init.mean_rho, Real(128.0));
            const Real th_tol  = scaled_tolerance(st_init.mean_theta, Real(512.0));
            const Real sc_tol  = scaled_tolerance(Real(1.0), Real(512.0));
            const Real eff_div_tol = std::max(div_tol, scaled_tolerance(Real(1.0), Real(512.0)));

            std::cout << "tke_init=" << st_init.tke
                      << " tke_forced=" << st_forced.tke
                      << " tke_unforced=" << st_unforced.tke
                      << " var_theta_forced=" << st_forced.var_theta
                      << " var_theta_unforced=" << st_unforced.var_theta
                      << " var_scalar_forced=" << st_forced.var_scalar
                      << " var_scalar_unforced=" << st_unforced.var_scalar
                      << " max_divu_forced=" << st_forced.max_divu << "\n";

            if (std::abs(st_forced.mean_rho - st_init.mean_rho) > rho_tol) {
                exit_code = fail("mean density drifted under custom forcing");
            } else if (std::abs(st_forced.mean_theta - st_init.mean_theta) > th_tol) {
                exit_code = fail("mean theta drifted under zero-mean custom forcing");
            } else if (std::abs(st_forced.mean_scalar - st_init.mean_scalar) > sc_tol) {
                exit_code = fail("mean passive scalar drifted under zero-mean custom forcing");
            } else if (st_forced.max_divu > eff_div_tol || st_unforced.max_divu > eff_div_tol) {
                exit_code = fail("anelastic divergence exceeded tolerance");
            } else if (!(st_forced.tke > st_unforced.tke * Real(1.05))) {
                exit_code = fail("custom momentum forcing did not increase TKE above unforced control");
            } else if (!(st_forced.var_scalar > st_unforced.var_scalar * Real(1.05))) {
                exit_code = fail("custom scalar forcing did not increase scalar variance above unforced control");
            } else if (!(st_forced.var_theta > st_unforced.var_theta * Real(1.05))) {
                exit_code = fail("custom rhotheta forcing did not increase theta variance above unforced control");
            }
        }
    }
    amrex::Finalize();
    return exit_code;
}
